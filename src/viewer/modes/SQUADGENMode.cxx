// SQUADGENMode.cxx -- SQuadGen: the layout a trained SQ-Diffuse generates for
// the model, through the ONNX graphs `python -m squadgen2d export-onnx` writes
// (best_models/onnx, or $CROSSGEN_SQUADGEN).
//
// One stage for each of the SQUADGEN class's (src/SQUADGEN/SQUADGEN.hxx), the
// one TestSQUADGEN runs, and then the two every method with blocks ends with:
//
//   Tokens     Stage 1, Sec. 4 steps 1-3: the N token points the Geom-AE's
//              code is computed at, farthest-point samples of the model's
//              area in the networks' frame, each a disk coloured by the
//              truncated SDF it is given (the colour of the background at dS,
//              the far end of the ramp tau or more inside), and the 4N
//              key/value points as dots. The code and the SiT's conditioning
//              are made from them and not drawn: 256 numbers a token have no
//              picture.
//
//   Noise      Stage 2, Appendix C: the initial latent -- white noise, Taubin-
//              smoothed over the tokens with pairs across dS blocked -- as one
//              of its channels on the tokens ('[' and ']' step through them),
//              on the diverging ramp at +-2.5, about the spread a normalised
//              data latent has, so that the noise reads muted and the latent
//              it becomes does not. The sampling dialog opens on the way in:
//              the seed, the noise, the solver.
//
//   Diffusion  Stage 3, the ODE, drawn while it runs. Split screen: the latent
//              x_t on the tokens on the left, and on the right the CDF of the
//              latent the flow predicts at t = 1 from where it is, x_t +
//              (1 - t) v -- decoded on the model's own triangles after every
//              accepted step, so the layout is seen coming out of the noise.
//              'p' puts that predicted latent on the left in place of x_t.
//
//   Fields     Stage 4: the final latent decoded at every centroid of the
//              extraction mesh (h_rel 0.002 of the diagonal), the CDF filled
//              per triangle ('p' for the DCDF): what QUARRY reads, before it
//              reads it.
//
//   Blocks     Stage 5, QUARRY: its charts tinted over the model, a chart that
//              made no block in red, and the blocks drawn as every mode draws
//              its blocks -- light-blue sides, green macrovertices ('p' puts
//              the CDF under them instead of the charts).
//
//   Mesh       BlockQuadMesh on the blocks.
//
//   Smoothed   mesh::TMOP on that mesh.
//
// 'n' draws another sample from the Noise stage on: the next seed, back to
// Noise, Stage 1's tokens kept. Generating is not judged here: generate and
// TestSQUADGEN keep the best of several seeds, and here the next one is a key.
//
// The model is read as it is loaded, its materials ignored: the networks know
// none.

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <iomanip>
#include <iostream>
#include <memory>
#include <mutex>
#include <optional>
#include <sstream>
#include <thread>

#include <QComboBox>
#include <QSpinBox>

#include "SQUADGEN/SQUADGEN.hxx"
#include "viewer/MeshingMode.hxx"
#include "viewer/Render.hxx"
#include "viewer/SettingsDialog.hxx"

namespace viewer {
namespace {

using Method = squadgen::Sampler::Method;

// The latent's ramp runs from minus to plus this.
constexpr double kLatentSpread = 2.5;

const Legend::Row kContextPoint{0.55f, 0.55f, 0.58f, "key/value point", Legend::Mark::Disk};

// "4.2 s", and from ten on without the tenth: what these stages take is told in
// seconds.
std::string inSeconds(double s) {
    std::ostringstream oss;
    oss << std::fixed << std::setprecision(s < 10.0 ? 1 : 0) << s << " s";
    return oss.str();
}

// ── the settings ─────────────────────────────────────────────────────────────

struct SQUADGENSettings {
    // The sampling dialog's.
    int    seed    = 0;
    int    taubin  = SQUADGEN::Options().taubin;      // 0: white noise
    int    method  = static_cast<int>(squadgen::Sampler::Options().method);
    int    steps   = squadgen::Sampler::Options().steps;
    int    atolExp = -6;                              // dopri5's tolerances, as powers of ten
    int    rtolExp = -3;
    double hRel    = SQUADGEN::Options().hRel;        // Stage 4's extraction mesh
    bool   preview = true;                            // decode the prediction after every step
    // The latent's channel the tokens are coloured by.
    int    channel = 0;
    // Kept with them because reading them takes seconds, and no model is a part
    // of them.
    std::shared_ptr<const squadgen::Networks> networks;
};

// ── Stage 3 on a thread of its own ───────────────────────────────────────────
//
// Every other stage takes what it takes on the worker thread. This one is a
// minute or more at N = 2048 and is there to be watched, so the ODE runs beside
// the worker, and compute() only asks it how far it has come. The observer turns
// every accepted step into what the picture shows, the decoding of the
// prediction included.
//
// It ends with the object: the destructor stops the ODE and waits for it, which
// is one evaluation and one decoding at most. Whatever SQUADGEN makes after
// Stage 2 is the thread's while running(), and nobody else's to look at.
class Diffusion {
public:
    struct Step {
        double t = 0.0, seconds = 0.0;
        int steps = 0, rejected = 0, evaluations = 0;
        std::vector<float> x, predicted;   // normalised latents at the tokens
        std::vector<float> cdf;            // the prediction decoded, where that was asked for
    };

    // `preview` is where the prediction is decoded after every step, in the
    // frame; empty to leave that out.
    Diffusion(SQUADGEN &squadgen, std::vector<float> preview)
        : squadgen_(squadgen), preview_(std::move(preview)) {
        step_.x = step_.predicted = squadgen_.initialNoise();
        thread_ = std::thread([this] { integrate(); });
    }
    ~Diffusion() {
        stop_ = true;
        if (running()) thread_.join();
    }

    bool running() const { return thread_.joinable(); }

    // Takes the newest step, waiting for one that has not been taken yet, but no
    // longer than this. False while there are more to come.
    bool poll(std::chrono::milliseconds patience) {
        if (!running()) return true;
        {
            std::unique_lock<std::mutex> lock(mutex_);
            news_.wait_for(lock, patience, [this] { return next_ || ended_; });
            if (next_) step_ = std::move(*next_);
            next_.reset();
            if (!ended_) return false;
            step_.seconds = seconds_;
        }
        thread_.join();
        return true;
    }

    // As of the last poll().
    const Step &step() const { return step_; }
    // Why it did not reach t = 1, once it has ended without; or empty.
    const std::string &error() const { return error_; }

private:
    void integrate() {
        const Stopwatch watch;
        std::string error;
        try {
            squadgen_.sample(
                [&](const squadgen::Sampler::Progress &p) {
                    Step s;
                    s.t           = p.t;
                    s.steps       = p.steps;
                    s.rejected    = p.rejected;
                    s.evaluations = p.evaluations;
                    s.x = s.predicted = *p.x;
                    const float rest = static_cast<float>(1.0 - p.t);
                    for (size_t i = 0; i < s.predicted.size(); ++i) s.predicted[i] += rest * (*p.v)[i];
                    if (!preview_.empty() && !stop_) s.cdf = squadgen_.decodeAt(s.predicted, preview_).cdf;
                    s.seconds = watch.ms() / 1000.0;
                    {
                        const std::lock_guard<std::mutex> lock(mutex_);
                        next_ = std::move(s);
                    }
                    news_.notify_one();
                    return !stop_;
                },
                &stop_);
        } catch (const std::exception &e) {
            error = e.what();
        }
        {
            const std::lock_guard<std::mutex> lock(mutex_);
            error_   = error;
            seconds_ = watch.ms() / 1000.0;
            ended_   = true;
        }
        news_.notify_one();
    }

    SQUADGEN &squadgen_;
    const std::vector<float> preview_;
    Step step_;

    std::atomic<bool> stop_{false};
    std::mutex mutex_;                     // over what follows, until the thread has been joined
    std::condition_variable news_;
    std::optional<Step> next_;
    bool ended_ = false;
    double seconds_ = 0.0;
    std::string error_;

    std::thread thread_;
};

// ── the mode ─────────────────────────────────────────────────────────────────

enum class SQUADGENPhase { MeshOnly = 1, Tokens, Noise, Diffusion, Fields, Blocks, Mesh, Smoothed };

class SQUADGENMode : public StagedMode<SQUADGENPhase, BlockMode> {
public:
    using StagedMode::StagedMode;

    // Straight to Stage 1, whose picture is the first that says anything.
    bool start() override {
        enter(Phase::Tokens);
        return true;
    }

    void advance() override;
    std::string nextLabel() const override;
    std::vector<Action> actions() override;

    bool animating() const override { return phase_ == Phase::Diffusion && sampling(); }
    std::optional<double> ownSeconds() const override {
        if (phase_ != Phase::Diffusion || !diffusion_) return std::nullopt;
        return diffusion_->step().seconds;
    }
    void draw() override;
    Split split() const override { return shown() == Phase::Diffusion ? Split::Together : Split::None; }
    std::vector<Legend> legends() const override;
    std::string caption(bool rightHalf) const override;
    std::optional<Progress> progress() const override;

    const BlockDecomposition *decomposition() const override {
        return phase_ >= Phase::Blocks && squadgen_ && squadgen_->hasBlocks() ? &squadgen_->decomposition() : nullptr;
    }
    std::string runName() const override { return info().name + " (seed " + std::to_string(settings_.seed) + ")"; }

protected:
    void computeBlocks() override;
    std::string meshTitle() const override { return info().name + " — quadrilateral mesh on QUARRY's blocks"; }
    // BlockQuadMesh's own defaults past the target, as quarry.py meshes QUARRY's
    // blocks.
    BlockQuadMesh::Options blockMeshOptions() const override {
        BlockQuadMesh::Options o;
        o.targetEdgeLength = meshSettings_.target;
        o.minIntervals     = meshSettings_.minEdges;
        o.maxIntervals     = meshSettings_.maxEdges;
        return o;
    }

private:
    bool askSampling();

    void readNetworks();
    void makeCondition();
    void makeNoise();
    void startDiffusion();
    bool diffusionOver(std::chrono::milliseconds patience);
    void decode();
    void extract();

    bool sampling() const { return diffusion_ && diffusion_->running(); }
    bool ready() const;
    Phase shown() const;
    int channels() const { return squadgen_->networks().description().latentDim; }

    SQUADGENSettings &settings_ = ws_.settings<SQUADGENSettings>();

    // Every stage of the model, with Stage 1 done; null when that could not be.
    std::unique_ptr<SQUADGEN> squadgen_;
    // The tokens and the key/value points in the model's units, and the radius
    // the tokens are drawn at.
    std::vector<Point> tokens_, context_;
    double diskRadius_ = 0.0;
    // The triangles the live prediction is decoded on, and their centroids in
    // the frame.
    squadgen::Model preview_;
    std::vector<float> previewPoints_;

    bool wantNoise_ = false;
    // Kept when it has ended, for its last picture. Below squadgen_, so as to be
    // gone before it.
    std::optional<Diffusion> diffusion_;

    // QUARRY's charts' colours, and which of them made no block.
    std::vector<int>  chartColour_;
    std::vector<char> chartFailed_;

    bool showPredicted_ = false, showDCDF_ = false, showCDFUnder_ = false;
};

// ── commands ─────────────────────────────────────────────────────────────────

// Whether the stage on screen has what the next one is made from.
bool SQUADGENMode::ready() const {
    switch (phase_) {
        case Phase::Tokens:    return squadgen_ != nullptr;
        case Phase::Noise:     return squadgen_->hasNoise();
        case Phase::Diffusion: return !sampling() && squadgen_->hasLatent();
        case Phase::Fields:    return squadgen_->hasFields();
        default:               return true;   // or the bases find out
    }
}

void SQUADGENMode::advance() {
    if (phase_ == Phase::Diffusion && !diffusionOver(std::chrono::milliseconds(0))) {
        std::ostringstream oss;
        oss << "[SQuadGen] still sampling (t = " << std::fixed << std::setprecision(2) << diffusion_->step().t
            << "); 'c' once it reaches t = 1, 'n' to stop it and draw the next seed";
        console_.log(oss.str());
        return;
    }
    if (!ready()) {
        // The reason is over the picture already, and what there is to do about
        // it is another seed, or the networks and a restart.
        if (phase_ == Phase::Tokens) console_.log("[SQuadGen] " + blocked());
        if (phase_ == Phase::Diffusion)
            console_.log("[SQuadGen] the diffusion did not reach t = 1: press 'n' to draw another sample");
        return;
    }
    if (phase_ == Phase::Tokens) {
        if (!askSampling()) return;
        wantNoise_ = true;
    }
    BlockMode::advance();
}

std::string SQUADGENMode::nextLabel() const {
    // While it samples the button says where it will lead, and when it is
    // pressed too early the log says how far there is to go.
    if (!ready() && !sampling()) return {};
    return phase_ == Phase::Tokens ? "Draw the Noise…" : BlockMode::nextLabel();
}

std::vector<Action> SQUADGENMode::actions() {
    std::vector<Action> all = BlockMode::actions();
    if (!squadgen_ || phase_ < Phase::Noise) return all;

    if (phase_ == Phase::Noise || phase_ == Phase::Diffusion) {
        auto step = [this](int by) {
            return [this, by] { settings_.channel = (settings_.channel + by) % channels(); };
        };
        const std::string tip =
            "The tokens coloured by another of the latent's " + std::to_string(channels()) + " channels.";
        all.push_back({Qt::Key_BracketRight, "Next Channel", tip, step(1), {}});
        all.push_back({Qt::Key_BracketLeft, "Previous Channel", tip, step(channels() - 1), {}});
    }
    if (phase_ == Phase::Diffusion)
        all.push_back(toggle(Qt::Key_P, "Predicted latent on the left", showPredicted_,
                             "The latent the flow predicts at t = 1, x_t + (1 - t) v, in place of x_t\n"
                             "where the ODE is: what the right half is decoded from."));
    if (phase_ == Phase::Fields)
        all.push_back(toggle(Qt::Key_P, "DCDF in place of the CDF", showDCDF_,
                             "The same distance on the dual charts, one around every vertex of the layout."));
    if (phase_ == Phase::Blocks)
        all.push_back(toggle(Qt::Key_P, "CDF under the blocks", showCDFUnder_,
                             "The decoded field QUARRY read, in place of the charts it found in it."));
    all.push_back({Qt::Key_N, "Next Seed",
                   "Another sample: back to the noise, drawn with the next seed. The tokens are kept.",
                   [this] {
                       ++settings_.seed;
                       wantNoise_ = true;
                       rewind(Phase::Noise);
                   },
                   {}});
    return all;
}

// What the noise and the ODE are.
bool SQUADGENMode::askSampling() {
    SettingsDialog d(ws_, QString::fromStdString(info().name + " — sampling"), "Draw the noise");
    d.integer("seed", settings_, &SQUADGENSettings::seed, 0, 999999,
              "The seed of the white noise. 'n' later draws the next one.\n"
              "squadgen::Random, not torch's generator: the same number gives\n"
              "another sample than python -m squadgen2d generate's.");
    d.choice("initial noise", settings_, &SQUADGENSettings::taubin,
             {{1, "Taubin-smoothed (the release's inference)"}, {0, "white (as trained)"}}, {});
    const QComboBox *method = d.choice("ODE solver", settings_, &SQUADGENSettings::method,
                                       {{static_cast<int>(Method::Dopri5), "dopri5, adaptive (the release's)"},
                                        {static_cast<int>(Method::Heun), "Heun, fixed steps"},
                                        {static_cast<int>(Method::Euler), "Euler, fixed steps"}},
                                       {});
    QSpinBox *steps = d.integer("fixed steps", settings_, &SQUADGENSettings::steps, 1, 1000,
                                "Steps of Heun (two evaluations each) or Euler (one).");
    QSpinBox *atol = d.integer("dopri5 atol", settings_, &SQUADGENSettings::atolExp, -12, -1, {});
    QSpinBox *rtol = d.integer("dopri5 rtol", settings_, &SQUADGENSettings::rtolExp, -9, -1, {});
    atol->setPrefix("1e");
    rtol->setPrefix("1e");
    d.number("extraction mesh h_rel", settings_, &SQUADGENSettings::hRel, {0.0005, 0.05, 4, 0.0005, {}},
             "The extraction mesh the final latent is decoded on and QUARRY reads:\n"
             "the model split until its median edge is about this fraction of\n"
             "the diagonal. 0.002 is the release's and squadgen2d's.");
    d.toggle("decode the predicted latent after every step", settings_, &SQUADGENSettings::preview,
             "The right half of the diffusion phase: about half a second a step,\n"
             "on the sampling thread.");
    d.note("About 0.6 s an evaluation on the CPU at N = 2048: dopri5 takes 100-150 of them, Heun 2 a step.");
    d.onChange([=] {
        const bool adaptive = method->currentData().toInt() == static_cast<int>(Method::Dopri5);
        steps->setEnabled(!adaptive);
        atol->setEnabled(adaptive);
        rtol->setEnabled(adaptive);
    });
    return d.ask();
}

// ── the stages ───────────────────────────────────────────────────────────────

void SQUADGENMode::computeBlocks() {
    // A stage that failed says so until something before it is made again, and is
    // not tried a second time meanwhile.
    auto missing = [this](Phase p, bool have) { return phase_ >= p && !have && blocked().empty(); };

    if (missing(Phase::Tokens, squadgen_ != nullptr)) makeCondition();
    if (!squadgen_) return;
    if (wantNoise_) makeNoise();
    if (phase_ >= Phase::Diffusion && !diffusion_ && squadgen_->hasNoise()) startDiffusion();
    // While its stage is on screen every call waits for news of the ODE: the
    // same picture again, as fast as it can be drawn, would only take cores from
    // the networks. Not for the 200 ms, though, after which the window says that
    // it is busy.
    const std::chrono::milliseconds patience(phase_ == Phase::Diffusion ? 100 : 0);
    if (!diffusionOver(patience)) return;
    if (missing(Phase::Fields, squadgen_->hasFields())) decode();
    if (missing(Phase::Blocks, squadgen_->hasBlocks())) extract();
}

void SQUADGENMode::readNetworks() {
    const Stopwatch watch;
    settings_.networks = std::make_shared<const squadgen::Networks>(squadgen::Networks::defaultDirectory());
    const squadgen::Networks::Description &d = settings_.networks->description();
    std::ostringstream oss;
    oss << "[SQuadGen] networks: " << d.model << ", step " << d.step << ", N = " << d.tokens << " tokens of "
        << d.latentDim << " channels, read in " << inSeconds(watch.ms() / 1000.0);
    console_.log(oss.str());
    std::cerr << "[Viewer] " << oss.str() << " from " << d.directory << "\n";
}

// Stage 1, and the networks the first time.
void SQUADGENMode::makeCondition() {
    try {
        if (!settings_.networks) readNetworks();
        // The token sets with seed 0: one pair per model, as generate draws them
        // with its first seed; the dialog's seed is the noise's.
        SQUADGEN::Options o;
        o.seed = 0;
        auto made = std::make_unique<SQUADGEN>(settings_.networks, squadgen::modelOf(*mesh_), o);
        made->condition();
        squadgen_ = std::move(made);
    } catch (const std::exception &e) {
        block("SQuadGen could not start", e.what());
        return;
    }

    const SQUADGEN::Report &r = squadgen_->getReport();
    const squadgen::Frame &f = squadgen_->frame();
    auto inModel = [&f](const std::vector<Point> &framePoints) {
        std::vector<Point> out;
        out.reserve(framePoints.size());
        for (const Point &p : framePoints) out.push_back(f.fromFrame(p));
        return out;
    };
    tokens_  = inModel(squadgen_->tokens());
    context_ = inModel(squadgen_->contextPoints());
    // A disk per token, nearly tiling the model: the token spacing, sqrt(area /
    // N), is about a diameter.
    const double area = squadgen_->domain().area() / (f.scale * f.scale);
    diskRadius_ = 0.42 * std::sqrt(area / std::max(1, r.tokens));
    // The live prediction is decoded on the model's own triangles, split as the
    // extraction mesh is but to 0.01 of the diagonal: enough to read the layout
    // from, and a fifth of a second a decode on the corpus' models.
    preview_ = squadgen::extractionMesh(squadgen::modelOf(*mesh_), 0.01);
    previewPoints_ = squadgen::centroidsInFrame(preview_, f);

    std::ostringstream oss;
    oss << "[SQuadGen] frame: centroid (" << std::setprecision(4) << f.centre[0] << ", " << f.centre[1]
        << ") at the origin, scale " << f.scale << "; " << r.tokens << " tokens and " << r.contextPoints
        << " key/value points, farthest-point samples of the area, " << r.segments << " edges of dS";
    console_.log(oss.str());
    console_.log("[SQuadGen] the truncated SDF at each point, the Geom-AE's code at the tokens and the SiT's "
                 "conditioning from it: " + inSeconds(r.conditionSeconds) +
                 ". Disks: the tokens; dots: the key/value points. Press 'c' for the noise");
}

// Stage 2 at the dialog's settings; everything after it is gone with it.
void SQUADGENMode::makeNoise() {
    wantNoise_ = false;
    if (!diffusionOver(std::chrono::milliseconds(0))) {
        std::ostringstream oss;
        oss << "[SQuadGen] the diffusion was stopped at t = " << std::fixed << std::setprecision(3)
            << diffusion_->step().t;
        console_.log(oss.str());
    }
    diffusion_.reset();
    unblock();
    dropBlockMesh();
    smoothMesh_.reset();

    const SQUADGENSettings &s = settings_;
    SQUADGEN::Options &o = squadgen_->options();
    o.taubin         = s.taubin != 0;
    o.sampler.method = static_cast<Method>(s.method);
    o.sampler.steps  = s.steps;
    o.sampler.atol   = std::pow(10.0, s.atolExp);
    o.sampler.rtol   = std::pow(10.0, s.rtolExp);
    o.hRel           = s.hRel;
    try {
        squadgen_->noise(static_cast<unsigned>(s.seed));
    } catch (const std::exception &e) {
        block("the noise failed", e.what());
        return;
    }
    const SQUADGEN::Report &r = squadgen_->getReport();
    std::ostringstream oss;
    oss << "[SQuadGen] seed " << s.seed << ": white noise per token and channel";
    if (o.taubin)
        oss << ", Taubin-smoothed over each token's 32 nearest (" << r.blockedPairs << " pairs across dS blocked)";
    oss << ", std " << std::fixed << std::setprecision(2) << r.noiseStd << ". Press 'c' to integrate it";
    console_.log(oss.str());
    std::cerr << "[Viewer] " << oss.str() << "\n";
}

// Stage 3.
void SQUADGENMode::startDiffusion() {
    const squadgen::Sampler::Options &o = squadgen_->options().sampler;
    std::ostringstream oss;
    oss << "[SQuadGen] the ODE from t = 0 to 1 by " << squadgen::Sampler::name(o.method);
    if (o.method == Method::Dopri5) oss << " (atol " << o.atol << ", rtol " << o.rtol << ")";
    else                            oss << " (" << o.steps << " steps)";
    oss << ", on a thread of its own";
    if (settings_.preview) oss << "; right: the CDF of the latent it predicts at t = 1";
    console_.log(oss.str());
    diffusion_.emplace(*squadgen_, settings_.preview ? previewPoints_ : std::vector<float>());
}

// What the ODE has come to since it was last asked, and whether that is the end
// of it, which is reported once.
bool SQUADGENMode::diffusionOver(std::chrono::milliseconds patience) {
    if (!sampling()) return true;
    if (!diffusion_->poll(patience)) return false;
    if (!diffusion_->error().empty()) {
        block("the diffusion failed", diffusion_->error());
        return true;
    }
    const SQUADGEN::Report &r = squadgen_->getReport();
    std::ostringstream oss;
    oss << "[SQuadGen] t = 1 after " << r.steps << " steps";
    if (r.rejected) oss << " (" << r.rejected << " rejected)";
    oss << ", " << r.evaluations << " evaluations, " << inSeconds(diffusion_->step().seconds)
        << ": the latent SQ-Diffuse generated. Press 'c' to decode it on the extraction mesh";
    console_.log(oss.str());
    std::cerr << "[Viewer] " << oss.str() << "\n";
    return true;
}

// Stage 4.
void SQUADGENMode::decode() {
    try {
        squadgen_->decode();
    } catch (const std::exception &e) {
        block("the decoder failed", e.what());
        return;
    }
    const SQUADGEN::Report &r = squadgen_->getReport();
    std::ostringstream oss;
    oss << "[SQuadGen] the latent decoded at the " << r.triangles << " centroids of the extraction mesh (the model "
        << "split " << r.levels << " times, h_rel " << squadgen_->options().hRel << "), "
        << inSeconds(r.decodeSeconds) << ": the CDF, 1 at a chart's centre and 0 on its sides";
    console_.log(oss.str());
    console_.log("[SQuadGen] press 'p' for the DCDF, 'c' for the blocks QUARRY reads off them");
}

// Stage 5, and what of it the picture needs: a colour per chart, and which made
// no block.
void SQUADGENMode::extract() {
    try {
        squadgen_->extract();
    } catch (const std::exception &e) {
        block("QUARRY failed", e.what());
        return;
    }
    const QUARRY &q = squadgen_->quarry();
    const QUARRY::Report &qr = q.getReport();
    const SQUADGEN::Report &r = squadgen_->getReport();
    chartColour_ = colourLabels(*squadgen_->extractionMesh(), q.chartLabels());
    chartFailed_.clear();
    std::string firstProblem;
    for (const QUARRY::ChartStatus &c : q.chartStatus()) {
        chartFailed_.push_back(!c.block && !c.dissolved);
        if (chartFailed_.back() && firstProblem.empty()) firstProblem = c.problem;
    }
    {
        std::ostringstream oss;
        oss << "[QUARRY] " << qr.charts.regions << " charts from the CDF, " << qr.duals.regions
            << " layout vertices from the DCDF; " << qr.junctions << " junctions, " << qr.collapsedArcs
            << " arcs collapsed, " << qr.addedCorners << " corners taken on dS, " << qr.dissolvedCharts
            << " charts dissolved, " << inSeconds(r.extractSeconds);
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[QUARRY] " << r.blocks << " blocks covering " << std::fixed << std::setprecision(1)
            << 100.0 * r.coverage << "% of the model ";
        if (r.valid) {
            oss << "-- a decomposition of it [PASS]";
        } else {
            oss << "-- not a decomposition of it [FAIL]: " << qr.failedCharts << " charts made no block";
            if (!firstProblem.empty()) oss << " (" << firstProblem << ")";
        }
        console_.log(oss.str());
        std::cerr << "[Viewer] " << oss.str() << "\n";
    }
    console_.log(std::string("[SQuadGen] block sides in light blue, macrovertices in green, each chart a tint") +
                 (r.valid ? "" : ", the ones that made no block red") +
                 (r.blocks > 0 ? ". Press 'c' to mesh them" : ". Press 'n' for another sample"));
}

// ── the picture ──────────────────────────────────────────────────────────────

// The stage whose picture is on screen: the current one's, or where that one
// had nothing to show the last before it that did.
SQUADGENPhase SQUADGENMode::shown() const {
    if (!squadgen_ || phase_ < Phase::Tokens) return Phase::MeshOnly;
    if (phase_ >= Phase::Mesh && haveFinishedMesh()) return phase_;
    if (phase_ >= Phase::Blocks && squadgen_->hasBlocks()) return Phase::Blocks;
    if (phase_ >= Phase::Fields && squadgen_->hasFields()) return Phase::Fields;
    if (phase_ >= Phase::Diffusion && diffusion_) return Phase::Diffusion;
    if (phase_ >= Phase::Noise && squadgen_->hasNoise()) return Phase::Noise;
    return Phase::Tokens;
}

void SQUADGENMode::draw() {
    auto latentOnTokens = [this](const std::vector<float> &latent) {
        drawTokenDisks(tokens_, latent, channels(), settings_.channel, true, kLatentSpread, diskRadius_);
        drawBoundaryEdges(*mesh_);
    };

    switch (shown()) {
        case Phase::MeshOnly: drawMesh(*mesh_); return;

        case Phase::Tokens: {
            drawPointSet(context_, 2.0f, kContextPoint.r, kContextPoint.g, kContextPoint.b);
            std::vector<float> depth = squadgen_->tokenSDF();
            for (float &d : depth) d = -d;
            drawTokenDisks(tokens_, depth, 1, 0, false, 1.0, diskRadius_);
            drawBoundaryEdges(*mesh_);
            return;
        }

        case Phase::Noise: latentOnTokens(squadgen_->initialNoise()); return;

        case Phase::Diffusion: {
            const Diffusion::Step &s = diffusion_->step();
            drawHalf(false, view_, [&] { latentOnTokens(showPredicted_ ? s.predicted : s.x); });
            drawHalf(true, view_, [&] {
                if (s.cdf.empty()) drawMesh(*mesh_);
                else               drawTriangleField(preview_.vertices, preview_.triangles, s.cdf);
                drawBoundaryEdges(*mesh_);
            });
            return;
        }

        case Phase::Fields: {
            const squadgen::Model &m = squadgen_->extractionModel();
            const squadgen::Networks::Fields &f = squadgen_->fields();
            drawTriangleField(m.vertices, m.triangles, showDCDF_ ? f.dcdf : f.cdf);
            drawBoundaryEdges(*mesh_);
            return;
        }

        case Phase::Blocks: {
            const squadgen::Model &m = squadgen_->extractionModel();
            const std::vector<int> &charts = squadgen_->quarry().chartLabels();
            if (showCDFUnder_) drawTriangleField(m.vertices, m.triangles, squadgen_->fields().cdf);
            else               drawLabelFill(m.vertices, m.triangles, charts, chartColour_, chartFailed_, 0.8f);
            drawBoundaryEdges(*mesh_);
            drawBlockDecomposition(squadgen_->decomposition(), 0.30 * avgEdge_, 3.0f);
            return;
        }

        case Phase::Mesh:
        case Phase::Smoothed: drawMeshStages(false); return;
    }
}

std::vector<Legend> SQUADGENMode::legends() const {
    auto latent = [this](const std::string &what) {
        return rampLegend(-kLatentSpread, kLatentSpread,
                          what + ", channel " + std::to_string(settings_.channel) + " of " +
                              std::to_string(channels()) + " (normalised)",
                          true);
    };
    switch (shown()) {
        case Phase::Tokens:
            return {rampLegend(0.0, 1.0, "token depth, -sdf / tau", false), {"points", {kContextPoint}}};
        case Phase::Noise:  return {latent("initial noise")};
        case Phase::Diffusion: {
            std::vector<Legend> keys = {latent(showPredicted_ ? "predicted latent" : "x_t")};
            if (!diffusion_->step().cdf.empty()) {
                keys.push_back(rampLegend(0.0, 1.0, "CDF of the predicted latent", false));
                keys.back().rightHalf = true;
            }
            return keys;
        }
        case Phase::Fields: return {rampLegend(0.0, 1.0, showDCDF_ ? "decoded DCDF" : "decoded CDF", false)};
        case Phase::Blocks: {
            std::vector<Legend> keys;
            if (haveBlocks()) keys.push_back(blockLegend());
            if (showCDFUnder_) {
                keys.push_back(rampLegend(0.0, 1.0, "decoded CDF", false));
            } else if (std::find(chartFailed_.begin(), chartFailed_.end(), 1) != chartFailed_.end()) {
                keys.push_back({"charts", {{0.95f, 0.30f, 0.28f, "made no block"}}});      // drawLabelFill()'s red
                keys.back().adapts = false;
            }
            return keys;
        }
        default: return BlockMode::legends();
    }
}

std::string SQUADGENMode::caption(bool rightHalf) const {
    switch (shown()) {
        case Phase::Diffusion:
            if (!rightHalf) return showPredicted_ ? "the latent predicted at t = 1" : "the latent x_t";
            return diffusion_->step().cdf.empty() ? "the model" : "the CDF predicted at t = 1";
        case Phase::Fields:
            return showDCDF_ ? "DCDF: 1 at a layout vertex, 0 on the mid-lines"
                             : "CDF: 1 at a chart's centre, 0 on its sides";
        case Phase::Blocks:
            return showCDFUnder_ ? "the decoded CDF under the blocks" : "QUARRY's charts under the blocks";
        default: return {};
    }
}

std::optional<Progress> SQUADGENMode::progress() const {
    if (shown() != Phase::Diffusion) return std::nullopt;
    const Diffusion::Step &s = diffusion_->step();
    std::ostringstream oss;
    oss << "t = " << std::fixed << std::setprecision(3) << s.t << "   step " << s.steps;
    if (s.rejected) oss << " (" << s.rejected << " rejected)";
    oss << "   " << s.evaluations << " evaluations   " << std::setprecision(0) << s.seconds << " s";
    return Progress{s.t, oss.str()};
}

const RegisterMode<SQUADGENMode> registered(
    {"0", "SQuadGen", "the layout a trained SQ-Diffuse generates",
     "SQuadGen's inference on a planar domain (docs/squadgen_2d.md, Sec. 4): a diffusion\n"
     "model turns noise on points of the model into the chart distance field of a quad\n"
     "layout, and QUARRY reads the blocks off it. Every seed is another layout.\n"
     "Any planar domain, its materials ignored. Needs the trained networks that\n"
     "python -m squadgen2d export-onnx writes, in best_models/onnx or in the directory\n"
     "$CROSSGEN_SQUADGEN names.",
     {"mesh", "tokens and geometry code (Sec. 4 steps 1-3)", "initial noise (Appendix C)",
      "diffusion, the SQ-Diffuse ODE (Sec. 4 step 4)", "decoded CDF (Sec. 4 steps 5-7)",
      "QUARRY blocks (Sec. 4 step 8)", "quadrilateral mesh", "TMOP smoothing (mesh::TMOP)"}});

} // namespace
} // namespace viewer
