// BLOOMMode.cxx -- quad meshing by frontal parallelogram packing
// (src/BLOOM/BLOOM.hxx).
//
// The one method here that makes no blocks: it puts the vertices of the mesh
// down directly, so its stages are the steps of that and not blocks and a mesh
// on them. CrossField and Stepping are ZIPLINE's first two, on an object of that
// class, since that is the field BLOOM runs on; the rest are the BLOOM class's
// stages, run together -- all but the last take milliseconds -- on the way into
// Nodes, where its dialog asks for the size, and looked at one by one:
//
//   Nodes          Step 2: the nodes dS and the interfaces are cut at, the
//                  packing's seeds blue, the ends of curves orange
//   Packing        Step 3: the points in the order the front put them down,
//                  joined to the ones that proposed them, drawn as it grows
//   Triangulation  Step 4: their constrained Delaunay triangulation
//   Paired         Step 5: its triangles paired into quads, those left over
//                  filled orange. Where the quad-dominant mode ends
//   Split          Step 7, quads only: every element cut into quads, back at h.
//                  Nodes with three quads orange, with five or more blue
//   Smoothed       mesh::TMOP, on the dialog every mode shares, at BLOOM's own
//                  settings unless they are changed there
//
// 'e' re-opens the size dialog from Nodes on and runs them all again, and the
// size is the target edge length every mesh dialog shares.
//
// There is no Stage 0c here: a circular inclusion is a region like any other to
// BLOOM, with a front on either side of its rim.

#include <QCheckBox>
#include <QDoubleSpinBox>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <memory>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "BLOOM/BLOOM.hxx"
#include "viewer/FieldStages.hxx"
#include "viewer/MeshingMode.hxx"
#include "viewer/Render.hxx"
#include "viewer/SettingsDialog.hxx"

namespace viewer {
namespace {

enum class BLOOMPhase {
    MeshOnly = 1,
    CrossField,
    Stepping,
    Nodes,
    Packing,
    Triangulation,
    Paired,
    Split,
    Smoothed
};

// Quads only to begin with, and not BLOOM::Options' quad-dominant: what every
// other method ends with is a mesh of quads, and only that one is smoothed. The
// size is not here but in MeshSettings::target.
struct BLOOMSettings {
    bool   allQuad   = true;
    double exclusion = BLOOM::Options().packing.k;
};

// What the colours stand for: of drawBoundaryNodes(), of the triangles
// drawElements() fills, and of the irregular nodes drawn here.
const Legend::Row kSeed{0.2f, 0.45f, 0.95f, "seed of the packing", Legend::Mark::Disk};
const Legend::Row kBetween{0.55f, 0.55f, 0.6f, "between two seeds", Legend::Mark::Disk};
const Legend::Row kCurveEnd{0.95f, 0.45f, 0.15f, "end of a curve", Legend::Mark::Disk};
const Legend::Row kLeftOver{0.95f, 0.45f, 0.15f, "triangle left over", Legend::Mark::Fill};
const Legend::Row kThree{0.95f, 0.45f, 0.15f, "three quads", Legend::Mark::Disk};
const Legend::Row kFive{0.2f, 0.45f, 0.95f, "five or more", Legend::Mark::Disk};

class BLOOMMode : public StagedMode<BLOOMPhase, SmoothingMode> {
public:
    using StagedMode::StagedMode;

    void advance() override {
        // Every stage after the field at once, on the way into Nodes. The dialog
        // comes before the stage and not after it, so that cancelling stays at
        // the field; and it is what 'c' asks again after a run that failed.
        if (phase_ >= Phase::Stepping && !bloom_) {
            if (!askRun()) return;
            wantRun_ = true;
            enter(Phase::Nodes);
        } else if (phase_ == Phase::Paired && !bloom_->hasSplit()) {
            console_.log("[BLOOM] the quad-dominant mode ends here; 'e' and \"quads only\" for the split and TMOP");
        } else {
            SmoothingMode::advance();
        }
    }

    std::string nextLabel() const override {
        if (phase_ >= Phase::Stepping && !bloom_) return "Mesh at a Size…";
        if (phase_ == Phase::Paired && !bloom_->hasSplit()) return {};
        return SmoothingMode::nextLabel();
    }

    std::vector<Action> actions() override {
        std::vector<Action> all;
        // There is no mesh apart from the stages: another size is all of them
        // again, looked at from the same one where the new run has it.
        if (phase_ >= Phase::Nodes)
            all.push_back({Qt::Key_E, "Mesh Again…", "Every step after the field again, at another target edge length.",
                           [this] {
                               if (!askRun()) return;
                               wantRun_ = true;
                               rewind(std::min(phase_, settings_.allQuad ? Phase::Split : Phase::Paired), Phase::Nodes);
                           }});
        if (phase_ <= Phase::Stepping && network()) all.push_back(interfaceToggle());
        if (phase_ >= Phase::Paired && multiMaterial_) all.push_back(materialToggle());
        return all;
    }

    bool animating() const override {
        // A step that failed has said so, and is not tried again at every frame.
        if (phase_ == Phase::Stepping) return zipline_ && !zipline_->fieldFinished() && blocked().empty();
        return phase_ == Phase::Packing && bloom_ && out_ < bloom_->getPacking().report().interior;
    }

    std::optional<Progress> progress() const override {
        if (phase_ != Phase::Packing || !animating()) return std::nullopt;
        const int all = bloom_->getPacking().report().interior;
        return Progress{static_cast<double>(out_) / all,
                        std::to_string(out_) + " of " + std::to_string(all) + " points"};
    }

    void draw() override {
        if (onField()) return drawFieldStages();
        const bool fill = showMaterialFill_ && multiMaterial_;
        switch (phase_) {
            case Phase::Nodes:
                drawMeshOverlay(*mesh_, 0.7f, 0.7f, 0.72f, 0.35f, 1.0f);
                drawBoundaryNodes(bloom_->getBoundary(), bloom_->getSeeds());
                break;
            case Phase::Packing: {
                const bloom::FrontalPacking &P = bloom_->getPacking();
                drawBoundaryNodes(bloom_->getSeeds(), bloom_->getSeeds());
                drawPackedPoints(P.nodes(), P.report().boundary + out_, P.report().layers);
                break;
            }
            case Phase::Triangulation:
                drawMesh(*triangles_);
                break;
            case Phase::Paired: {
                const bloom::Recombination &R = bloom_->getRecombination();
                drawElements(bloom_->getTriangulation().points(), R.quads(), R.triangles(),
                             bloom_->materialsOf(R.regions()), 1.0f, fill);
                break;
            }
            default:
                if (phase_ == Phase::Smoothed && smoothMesh_) {
                    drawQuadMesh(*smoothMesh_, nullptr, nullptr, 1.0f, 0.0f, fill);
                    drawIrregular(smoothMesh_->vertices);
                } else {
                    const bloom::Split &S = bloom_->getSplit();
                    drawElements(S.vertices(), S.quads(), {}, bloom_->materialsOf(S.regions()), 1.0f, fill);
                    drawIrregular(S.vertices());
                }
                break;
        }
    }

    std::vector<Legend> legends() const override {
        if (onField()) {
            std::vector<Legend> keys;
            if (stepped()) keys.push_back(singularityLegend());
            if (network() && showInterfaces_) keys.push_back(interfaceLegend(*network()));
            return keys;
        }
        switch (phase_) {
            case Phase::Nodes: {
                Legend key{"boundary nodes", {kSeed}};
                if (bloom_->hasSplit()) key.rows.push_back(kBetween);   // quad-dominant, every node is a seed
                if (curvesEnd()) key.rows.push_back(kCurveEnd);
                return {key};
            }
            case Phase::Packing: {
                // drawPackedPoints()'s ramp: strongest at the walls.
                Legend key;
                key.title  = "layer of the front";
                key.ramp   = [](double t, float &r, float &g, float &b) { sequentialColor(1.0 - 0.65 * t, r, g, b); };
                key.high   = std::max(1, bloom_->getPacking().report().layers);
                key.adapts = false;
                if (!curvesEnd()) return {key};
                return {key, {"boundary nodes", {kCurveEnd}}};
            }
            case Phase::Triangulation:
                return {};
            case Phase::Paired:
                if (bloom_->getRecombination().triangles().empty()) return {};
                return {{"pairing", {kLeftOver}}};
            default:
                return {{"irregular nodes", {kThree, kFive}}};
        }
    }

    // Why there is nothing further here, with two more stages in the list.
    std::string caption(bool) const override {
        if (phase_ != Phase::Paired || !bloom_ || bloom_->hasSplit()) return {};
        return "the finished quad-dominant mesh: no split, no smoothing";
    }

protected:
    void computeStages() override {
        // Taken before the field is begun: where that fails the run has failed
        // with it, and is not to start on its own at a later command.
        const bool wanted = std::exchange(wantRun_, false);
        if (phase_ >= Phase::CrossField && !zipline_) {
            unblock();
            zipline_ = beginVertexField(mesh_, console_);
            // Kept for its own stage: the steps are taken in place.
            start_.emplace(mesh_);
            start_->u_k_prev = zipline_->getField().u_k_prev;
        }
        if (phase_ == Phase::Stepping && !zipline_->fieldFinished()) {
            unblock();
            stepVertexField(*zipline_, console_);
        }
        if (wanted) run();
        if (!bloom_) return;
        grow();
        if (reported_.insert(phase_).second) report();
    }

    // ── the smoothing ────────────────────────────────────────────────────────

    bool haveFinishedMesh() const override { return bloom_ && bloom_->hasSplit(); }
    mesh::QuadMesh finishedMesh(const mesh::QuadMesh::Options &o) const override { return bloom_->smootherInput(o); }
    std::string finishedMeshName() const override { return "split mesh"; }
    // Two rows of the dialog say nothing here. The corners are the ends of the
    // curves BLOOM cut dS and the interfaces into, whatever the polygon turns by
    // elsewhere (BLOOM::smootherInput); and its pairing leaves no element flat
    // along a wall for a pillow to repair, while the nodes one would add have no
    // size in the target below.
    bool tmopFindsCorners() const override { return false; }
    // BLOOM's own Stage 8, which the dialog left as it opens is then exactly: no
    // test on the energy, and where the sizes vary each quad's own for a target
    // in place of the mean edge.
    void adjustTMOP(mesh::TMOP::Options &o, const mesh::QuadMesh &input) const override {
        o.energyTolerance = BLOOM::Options().tmop.energyTolerance;
        if (o.target == mesh::TMOP::TargetUniformSquare && o.targetSize <= 0.0) bloom_->smootherTarget(o, input);
    }
    std::string smoothedHint() const override {
        return "[TMOP] nodes with three quads orange, with five or more blue. Press 'c' to "
               "smooth the split mesh again at other settings";
    }

private:
    bool askRun() {
        double area = 0.0;
        for (const Triangle &t : mesh_->triangles) {
            const Point a = mesh_->vertices[t[1]] - mesh_->vertices[t[0]];
            const Point b = mesh_->vertices[t[2]] - mesh_->vertices[t[0]];
            area += 0.5 * std::fabs(a[0] * b[1] - a[1] * b[0]);
        }
        const double diagonal = std::hypot(bounds_.maxx - bounds_.minx, bounds_.maxy - bounds_.miny);

        SettingsDialog d(ws_, "BLOOM — quads by frontal packing", "Mesh");
        QDoubleSpinBox *target = d.length(
            "target edge length", meshSettings_.target, MeshSettings().target, {0.001, 10.0, 4, 0.01, {}},
            "Target length of a mesh edge, in the units of the model: the number the\n"
            "other modes' mesh dialogs take, and shared with them. Where a curve bends\n"
            "too fast for it, or two walls are too close, the size comes down by itself\n"
            "and grows back away from there.");
        QCheckBox *quads = d.toggle(
            "quads only", settings_, &BLOOMSettings::allQuad,
            "On, the points are packed and paired at twice the edge length and every\n"
            "element is then split into quads, which TMOP smooths. Off, they are packed\n"
            "at the edge length itself and the triangles no pair was found for stay in\n"
            "the mesh, which is where that mode ends.");
        d.number("exclusion factor k", settings_, &BLOOMSettings::exclusion, {0.50, 0.70, 2, 0.01, {}},
                 "How near another point may be, in edge lengths, in the norm whose ball is\n"
                 "a square along the cross. It decides how the fronts close up on each other.\n"
                 "Much below 0.6 the seams fill with short edges.");
        d.readout("implied mesh", [target, quads, area, diagonal] {
            const double h = target->value();
            std::ostringstream oss;
            oss << "about " << std::llround(area / (h * h)) << " quads\n"
                << std::fixed << std::setprecision(2) << "h = " << 100.0 * h / diagonal << "% of the diagonal\n"
                << std::defaultfloat << std::setprecision(4) << "points packed at " << (quads->isChecked() ? 2.0 * h : h);
            return QString::fromStdString(oss.str());
        });
        return d.ask();
    }

    // src/BLOOM with its own defaults, up to the smoothing, on the field the
    // first two stages make -- the one BLOOM::run() solves for itself. The
    // smoothing is runTMOP()'s, as it is for every mode.
    void run() {
        bloom_.reset();
        triangles_.reset();
        three_.clear();
        five_.clear();
        smoothMesh_.reset();
        growth_.reset();
        out_ = 0;
        reported_.clear();
        unblock();

        BLOOM::Options o;
        o.allQuad        = settings_.allQuad;
        o.packing.k      = settings_.exclusion;
        o.tmop.maxSweeps = 0;   // runTMOP()'s, from its dialog
        o.sizes.assign(mesh_->vertices.size(), meshSettings_.target);
        Stopwatch watch;
        try {
            // 'c' during the stepping animation: a field still moving is not the
            // one TestBLOOM meshes with.
            if (!zipline_->fieldFinished()) {
                catchUp(Phase::Stepping, [this] { zipline_->finishField(); });
                watch = {};
            }
            auto b = std::make_unique<BLOOM>(mesh_, o);
            b->run(zipline_->getField().u_k);
            const bloom::Triangulation &T = b->getTriangulation();
            triangles_.emplace(T.points(), T.triangles(), b->materialsOf(T.regions()));
            bloom_ = std::move(b);
        } catch (const std::exception &e) {
            triangles_.reset();
            rewind(Phase::Nodes);
            block("BLOOM failed", e.what());
            return;
        }
        console_.log("[BLOOM] Steps 2 to " + std::string(settings_.allQuad ? "7" : "5") + " at h = " +
                     std::to_string(meshSettings_.target) + ": " + watch.text());
        if (!bloom_->hasSplit()) return;

        const bloom::Split &S = bloom_->getSplit();
        std::vector<int> valence(S.vertices().size(), 0);
        for (const auto &q : S.quads())
            for (const int v : q) ++valence[v];
        const auto &walls = bloom_->getBoundary().nodes();
        for (size_t v = 0; v < valence.size(); ++v) {
            if (v < walls.size() && walls[v].onBoundary) continue;
            if (valence[v] < 4) three_.push_back(static_cast<int>(v));
            if (valence[v] > 4) five_.push_back(static_cast<int>(v));
        }
    }

    // The packing is done; this only lets its points out in the order it took
    // them, three seconds for all of them whatever their number, the first time
    // they are looked at. From then on they are all there.
    void grow() {
        if (phase_ == Phase::Packing && !growth_) growth_.emplace();
        if (!growth_) return;
        const double t = phase_ == Phase::Packing ? std::min(1.0, growth_->ms() / 3000.0) : 1.0;
        out_ = std::max(out_, static_cast<int>(t * bloom_->getPacking().report().interior));
    }

    // What the step on screen did, said the first time it is there.
    void report() {
        std::ostringstream oss;
        oss << "[BLOOM] ";
        switch (phase_) {
            case Phase::Nodes: {
                const bloom::BoundaryNodes &B = bloom_->getBoundary();
                oss << "Step 2: " << B.curves().size() << " curve(s) of dS and the interfaces cut at "
                    << B.nodes().size() << " node(s)";
                if (bloom_->hasSplit()) oss << ", every other one of them a seed (blue)";
                const std::vector<double> &sizes = bloom_->getSizes();
                const double least = *std::min_element(sizes.begin(), sizes.end());
                if (least < (1.0 - 1e-9) * meshSettings_.target)
                    oss << "; the size brought down to " << std::setprecision(3) << least << " where walls are close";
                break;
            }
            case Phase::Packing: {
                const bloom::FrontalPacking::Report &r = bloom_->getPacking().report();
                oss << "Step 3: " << r.interior << " point(s) in " << r.layers << " layer(s) from " << r.boundary
                    << " seed(s), each joined to the one that proposed it";
                break;
            }
            case Phase::Triangulation: {
                const bloom::Triangulation &T = bloom_->getTriangulation();
                oss << "Step 4: " << T.triangles().size() << " triangle(s) in " << T.report().regions << " region(s)";
                if (T.report().outside > 0)
                    oss << ", " << T.report().outside << " point(s) outside the chords left out";
                break;
            }
            case Phase::Paired: {
                const bloom::Recombination &R = bloom_->getRecombination();
                oss << "Step 5: " << R.quads().size() << " quad(s) and " << R.triangles().size()
                    << " triangle(s) (orange), by "
                    << (R.report().optimal ? "a matching proved cheapest" : "matching");
                break;
            }
            case Phase::Split:
                oss << "Step 7: " << bloom_->getSplit().quads().size() << " quad(s); off dS, " << three_.size()
                    << " node(s) with three (orange) and " << five_.size() << " with five or more (blue)";
                break;
            default: return;
        }
        console_.log(oss.str());
    }

    // ── the picture ──────────────────────────────────────────────────────────

    // The field's own stages, and a run that failed, which has nothing of its
    // own to show.
    bool onField() const { return phase_ <= Phase::Stepping || !bloom_; }

    // The interfaces the field is aligned to, where the field is on screen.
    const Interfaces *network() const {
        return phase_ >= Phase::CrossField && onField() && zipline_ && zipline_->hasInterfaces()
                   ? &zipline_->getInterfaces()
                   : nullptr;
    }

    // Whether it is the field after some steps that is on screen, and with it the
    // singularities, which are found from the first one on.
    bool stepped() const { return phase_ >= Phase::Stepping && zipline_ && zipline_->getStatus().fieldSteps > 0; }

    void drawFieldStages() const {
        drawMesh(*mesh_);
        if (phase_ < Phase::CrossField || !zipline_) return;
        if (network() && showInterfaces_) drawInterfaceNetwork(*network(), 0.3 * avgEdge_, 3.0f);
        if (!stepped()) return drawVertexCrossField(*mesh_, *start_, scale_);
        drawVertexCrossFieldUK(*mesh_, zipline_->getField(), scale_);
        drawSingularities(*mesh_, zipline_->getField(), 0.5 * avgEdge_);
    }

    // Whether drawBoundaryNodes() has an end to mark: a circle that nothing meets
    // has none.
    bool curvesEnd() const {
        const std::vector<bloom::BoundaryNodes::Curve> &curves = bloom_->getBoundary().curves();
        return std::any_of(curves.begin(), curves.end(), [](const auto &c) { return !c.closed; });
    }

    // The nodes off dS that are not on four quads, among the vertices of the
    // split mesh or of the smoothed one, which are the same ones moved.
    void drawIrregular(const std::vector<Point> &V) const {
        auto mark = [&V](const std::vector<int> &nodes, const Legend::Row &key) {
            std::vector<Point> at;
            for (const int v : nodes) at.push_back(V[v]);
            drawPointSet(at, 7.0f, key.r, key.g, key.b);
        };
        mark(three_, kThree);
        mark(five_, kFive);
    }

    BLOOMSettings &settings_ = ws_.settings<BLOOMSettings>();

    // The field, and the one it started from, of which only u_k_prev is set.
    std::unique_ptr<ZIPLINE> zipline_;
    std::optional<CrossField> start_;

    // Every stage up to the split: null until the dialog has been answered, and
    // after a run that failed.
    bool wantRun_ = false;
    std::unique_ptr<BLOOM> bloom_;
    std::optional<Mesh> triangles_;         // Step 4, with its materials
    std::vector<int> three_, five_;         // the irregular nodes of the split mesh, off dS
    // When the packing was first looked at, and how many of its points are out.
    std::optional<Stopwatch> growth_;
    int out_ = 0;
    std::set<Phase> reported_;              // the stages of this run that have had their line
};

const RegisterMode<BLOOMMode> registered(
    {"-", "BLOOM", "frontal packing: quads without blocks",
     "The vertices of the mesh are put down one by one, on a square lattice that\n"
     "follows ZIPLINE's cross field inward from the walls (Baudouin et al. 2014), and\n"
     "their Delaunay triangles paired into quads (Blossom-Quad, Remacle et al. 2012).\n"
     "Any model: every material region is packed on its own, on the interface nodes\n"
     "it shares with its neighbours.",
     {"mesh", "MBO crossfield", "MBO stepping", "boundary nodes (Step 2)", "frontal packing (Step 3)",
      "Delaunay triangulation (Step 4)", "triangles paired into quads (Step 5)", "split into quads (Step 7)",
      "TMOP smoothing"}});

} // namespace
} // namespace viewer
