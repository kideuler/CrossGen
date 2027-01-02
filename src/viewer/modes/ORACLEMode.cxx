// ORACLEMode.cxx -- ORACLE: the blocks of whichever method a trained selector
// picks for the model.
//
// src/ORACLE/ORACLE.hxx has no stages of its own to step through: it runs the
// other methods as black boxes -- the ZIPLINE probe, then whichever of ZIPLINE,
// UMBER, MERIDIAN, TORSION and ATLAS the selector py/train_classifier.py
// exported (py/selector.onnx) ranks first, the better of the two kept -- so
// choosing the mode goes straight to the blocks, and the two stages after them
// are every other mode's:
//
//   Blocks     ORACLE::run(). None of the methods' own stages is drawn, since
//              ORACLE never sees them, so it is the log that carries what was
//              decided and why: the probe, the ranking, the run after it, and
//              the decomposition kept. The picture is that decomposition, drawn
//              as every mode draws its blocks.
//   Mesh       the kept method's own mesher -- BlockQuadMesh for ZIPLINE and
//              UMBER, Stage 10 on the spline patches for MERIDIAN and TORSION,
//              BlockMesh through the charts for ATLAS -- at the target edge
//              length every mode shares.
//   Smoothed   mesh::TMOP, with the settings the kept method's own mode
//              smooths with.
//
// There is no Stage 0c, as there is none in ATLAS: crossgen runs every method on
// the model as it is loaded, and the selector was trained on those runs.

#include <cctype>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>

#include "ORACLE/ORACLE.hxx"
#include "viewer/MeshingMode.hxx"
#include "viewer/Render.hxx"

namespace viewer {
namespace {

enum class ORACLEPhase { MeshOnly = 1, Blocks, Mesh, Smoothed };

std::string number(double v, int digits) {
    if (std::isnan(v)) return "--";
    std::ostringstream oss;
    oss << std::fixed << std::setprecision(digits) << v;
    return oss.str();
}

// In the colour of drawBoundaryEdges().
const Legend::Row kBoundary{0.7f, 0.7f, 0.7f, "boundary of the model", Legend::Mark::Line};

class ORACLEMode : public StagedMode<ORACLEPhase, MeshingMode> {
public:
    using StagedMode::StagedMode;

    // Straight to the blocks.
    bool start() override {
        enter(Phase::Blocks);
        return true;
    }

    void draw() override {
        const bool fill = showMaterialFill_ && multiMaterial_;
        switch (shown()) {
            case Phase::Smoothed:
            case Phase::Mesh: drawKeptMesh(fill); return;
            case Phase::Blocks:
                // A kept run that is not a decomposition of the model leaves
                // part of it uncovered, and dS underneath is what shows how
                // much.
                if (!oracle_->getReport().valid) drawBoundaryEdges(*mesh_);
                drawBlockDecomposition(oracle_->getDecomposition(), 0.30 * avgEdge_, 3.0f);
                return;
            case Phase::MeshOnly: break;
        }
        if (fill) drawMaterialFill(*mesh_, 0.28f);
        drawMesh(*mesh_);
    }

    std::vector<Legend> legends() const override {
        switch (shown()) {
            case Phase::MeshOnly: break;
            case Phase::Blocks: {
                Legend key = blockLegend();
                if (!oracle_->getReport().valid) key.rows.push_back(kBoundary);
                return {key};
            }
            case Phase::Mesh:
            case Phase::Smoothed: return {quadMeshLegend(!multiMaterial_)};
        }
        return {};
    }

    // Whose blocks these are is the one thing the picture cannot say.
    std::string caption(bool) const override {
        if (shown() == Phase::MeshOnly) return {};
        return "kept: " + keptName() +
               (oracle_->getReport().valid ? "" : ", not a decomposition of the model");
    }

    std::string runName() const override {
        return haveBlocks() ? info().name + " (" + keptName() + ")" : info().name;
    }

    std::vector<Action> actions() override {
        std::vector<Action> all = MeshingMode::actions();
        // The blocks are drawn alone, and have nothing in them to fill.
        if (multiMaterial_ && shown() != Phase::Blocks) all.push_back(materialToggle());
        return all;
    }

    const BlockDecomposition *decomposition() const override {
        return phase_ >= Phase::Blocks && haveBlocks() ? &oracle_->getDecomposition() : nullptr;
    }

protected:
    void computeBlocks() override {
        if (phase_ < Phase::Blocks || asked_) return;
        asked_ = true;      // once: a selector that cannot be read now cannot be at the next command
        run();
    }

    bool haveBlocks() const override { return oracle_ && oracle_->hasChoice(); }
    bool askMesh() override;
    void buildMesh() override;
    bool haveFinishedMesh() const override { return quads_ != nullptr; }
    // Stage 11's merged mesh where there is one, and ZIPLINE's open sides held.
    mesh::QuadMesh finishedMesh(const mesh::QuadMesh::Options &o) const override { return quads_->quadMesh(o); }

    // The settings of the mode whose method was kept, since that is the mesh
    // handed over: a transfinite grid on blocks for three of them, a Stage 10
    // mesh for MERIDIAN and TORSION, which share one and pillow first.
    TMOPSettings &tmopSettings() override {
        switch (kept().method()) {
            case oracle::Method::ZIPLINE: return ws_.tmop("ZIPLINE", tmopDefaults());
            case oracle::Method::UMBER:   return ws_.tmop("UMBER", tmopDefaults());
            case oracle::Method::ATLAS:   return ws_.tmop("ATLAS", tmopDefaults());
            case oracle::Method::MERIDIAN:
            case oracle::Method::TORSION: break;
        }
        return ws_.tmop("MERIDIAN", tmopDefaults());
    }
    TMOPSettings tmopDefaults() const override {
        TMOPSettings t;
        t.pillow = kept().pillows();
        return t;
    }
    std::string tmopTitle() const override { return runName() + " — TMOP smoothing"; }

private:
    const oracle::Candidate &kept() const { return oracle_->getChoice(); }
    // Its name as the method's own mode has it: a Candidate goes by the Python
    // module's, in lower case.
    std::string keptName() const {
        std::string name = kept().name();
        for (char &c : name) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
        return name;
    }

    // The stage whose picture is on screen: the current one's, or where that one
    // had nothing to show the last before it that did.
    Phase shown() const {
        if (phase_ >= Phase::Mesh && quads_)
            return phase_ == Phase::Smoothed && smoothMesh_ ? Phase::Smoothed : Phase::Mesh;
        return phase_ >= Phase::Blocks && haveBlocks() ? Phase::Blocks : Phase::MeshOnly;
    }

    void run();
    void drawKeptMesh(bool fill) const;

    bool asked_ = false;
    // The run it kept, with that method's pipeline, and the mesh on its blocks.
    // A Stage 10 mesh holds a reference into the pipeline, so the mesh is
    // declared after the run and destroyed before it.
    std::unique_ptr<ORACLE> oracle_;
    std::unique_ptr<oracle::CandidateMesh> quads_;
};

void ORACLEMode::run() {
    unblock();
    console_.log("[ORACLE] reading the boundary features, running the selector's probe, then the "
                 "method it ranks first");
    try {
        oracle_ = std::make_unique<ORACLE>(mesh_);
        oracle_->run();
    } catch (const std::exception &e) {
        oracle_.reset();
        block("ORACLE failed", e.what());
        return;
    }
    const ORACLE::Report &r = oracle_->getReport();
    if (r.utility.empty()) {
        // The selector was never asked: it could not be read, or it asks for
        // an input ORACLE cannot compute.
        const std::string why = r.messages.empty() ? std::string("no reason given") : r.messages.front();
        oracle_.reset();
        block("ORACLE could not ask its selector", why);
        return;
    }

    {
        std::ostringstream oss;
        oss << "[ORACLE] selector " << r.selector.substr(r.selector.find_last_of('/') + 1) << ": ";
        for (size_t i = 0; i < r.methods.size(); ++i) oss << (i ? ", " : "") << r.methods[i];
        oss << " on " << r.metric;
        if (!r.described) oss << " (the file names no columns: the trainer's defaults)";
        console_.log(oss.str());
    }
    auto logRun = [&](const ORACLE::Run &run) {
        std::ostringstream oss;
        oss << "[ORACLE] ran " << run.method << " (" << run.why << "): ";
        if (run.raised)
            oss << "failed: " << run.error;
        else
            oss << (run.valid ? "valid, " : "not valid, ") << run.blocks << " block(s), "
                << number(100.0 * run.coverage, 1) << "% covered, " << r.metric << " " << number(run.metric, 3);
        oss << ", " << number(run.seconds, 2) << " s";
        console_.log(oss.str());
    };
    // In the order it happened: the probe, the ranking it fed, what ran after.
    size_t next = 0;
    if (!r.runs.empty() && r.runs.front().why == "probe") logRun(r.runs[next++]);
    {
        std::ostringstream oss, full;
        oss << "[ORACLE] ranking:";
        full << "[Viewer] ORACLE ranking on " << r.metric << ":";
        for (size_t k = 0; k < r.ranking.size(); ++k) {
            const int i = r.ranking[k];
            oss << (k ? " >" : "") << " " << r.methods[i] << " " << number(r.utility[i], 2);
            full << (k ? " >" : "") << " " << r.methods[i] << " " << number(r.utility[i], 3) << " ("
                 << number(100.0 * r.pValid[i], 0) << "% valid, " << number(r.quality[i], 3) << ")";
        }
        console_.log(oss.str());
        std::cerr << full.str() << "\n";
    }
    for (; next < r.runs.size(); ++next) logRun(r.runs[next]);
    console_.log("[ORACLE] " + r.decision);
    std::cerr << "[Viewer] ORACLE: " << r.decision << "\n";

    if (!oracle_->hasChoice()) {
        block("ORACLE kept nothing", "no method it ran produced any blocks");
        return;
    }
    const ORACLE::Run &run = r.runs[r.chosen];
    {
        std::ostringstream oss;
        oss << "[ORACLE] kept " << run.method << ": " << run.blocks << " block(s), "
            << number(100.0 * run.coverage, 1) << "% covered, " << r.metric << " " << number(run.metric, 3) << ", "
            << number(r.seconds, 1) << " s in all "
            << (r.valid ? "[PASS]" : "-- not a decomposition of the model [FAIL]");
        console_.log(oss.str());
        std::cerr << "[Viewer] " << oss.str() << "\n";
    }
    console_.log("[ORACLE] block sides in light blue, macrovertices in green. Press 'c' to mesh them with " +
                 run.method + "'s mesher");
}

// The dialog every block mode shares, saying which mesher the kept method has.
bool ORACLEMode::askMesh() {
    std::string note;   // BlockQuadMesh's, for ZIPLINE and UMBER
    switch (kept().method()) {
        case oracle::Method::MERIDIAN:
        case oracle::Method::TORSION:
            note = "Stage 10: transfinite interpolation of the fitted spline patches. Only a block that folds is "
                   "smoothed, by Stage 10's Winslow pass.";
            break;
        case oracle::Method::ATLAS:
            note = "BlockMesh: transfinite interpolation through each block's certified chart. Only a block that "
                   "folds is smoothed, by Stage 10's Winslow pass.";
            break;
        case oracle::Method::ZIPLINE:
        case oracle::Method::UMBER: break;
    }
    return askBlockMesh(oracle_->getDecomposition(),
                        runName() + " — quadrilateral mesh on the blocks", note);
}

// The kept method's mesher at the dialog's settings, every other setting its
// own default -- what crossgen's BlockDecomposition.mesh(h) builds -- and the
// mesher's own verdict on it.
void ORACLEMode::buildMesh() {
    quads_.reset();

    oracle::Candidate::MeshSettings s;
    s.target       = meshSettings_.target;
    s.minIntervals = meshSettings_.minEdges;
    s.maxIntervals = meshSettings_.maxEdges;
    const Stopwatch watch;
    mesh::QuadMesh q;
    try {
        quads_ = kept().mesh(s);
        q = quads_->quadMesh(mesh::QuadMesh::Options());
    } catch (const std::exception &e) {
        quads_.reset();
        block("the mesh failed", e.what());
        return;
    }
    const std::string took = watch.text();

    const oracle::CandidateMesh &m = *quads_;
    std::string mesher;
    bool conforming = false, valid = false;
    if (m.stage10) {
        mesher = m.stage11 ? "Stage 10, and Stage 11's O-grids" : "Stage 10 on the spline patches";
        conforming = m.stage11 ? m.stage11->getReport().conforming : m.stage10->getReport().conforming;
        valid = m.stage10->getReport().valid && (!m.stage11 || m.stage11->getReport().valid);
    } else if (m.blockMesh) {
        mesher = "BlockMesh through the charts";
        conforming = m.blockMesh->getReport().conforming;
        valid = m.blockMesh->getReport().valid;
    } else if (m.blockQuadMesh) {
        mesher = "BlockQuadMesh";
        conforming = m.blockQuadMesh->getReport().conforming;
        valid = m.blockQuadMesh->getReport().valid;
    }
    const mesh::QuadMesh::Quality &qq = q.quality;
    {
        std::ostringstream oss;
        oss << "[Mesh] " << kept().name() << "'s mesher, " << mesher << ": " << qq.quads << " quad(s) on "
            << qq.vertices << " vertices at target " << s.target << ", " << took;
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[Mesh] scaled Jacobian " << std::fixed << std::setprecision(4) << qq.minScaledJacobian << " worst, "
            << qq.meanScaledJacobian << " mean";
        if (qq.invertedQuads > 0) oss << " -- " << qq.invertedQuads << " element(s) fold";
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[Mesh] " << (conforming ? "conforming [PASS]" : "not conforming [FAIL]") << "; the mesh "
            << (valid ? "validates [PASS]" : "does not validate [FAIL]");
        console_.log(oss.str());
        std::cerr << "[Viewer] " << oss.str() << "\n";
    }
    console_.log("[Mesh] grey is a mesh edge, blue a block wall, red a folded element. Press 'c' to smooth it, "
                 "'e' to mesh again at another target");
}

// The mesh and its smoothed self as every mode draws them, by the routine for
// the kept method's mesher, because the block walls are that mesher's blocks.
void ORACLEMode::drawKeptMesh(bool fill) const {
    const oracle::CandidateMesh &m = *quads_;
    const mesh::QuadMesh *smoothed = shown() == Phase::Smoothed ? &*smoothMesh_ : nullptr;
    if (m.stage10) {
        if (smoothed) drawQuadMesh(*smoothed, m.stage10.get(), m.stage11.get(), 1.0f, 2.5f, fill);
        else if (m.stage11) drawQuadMesh(*m.stage11, m.stage10.get(), 1.0f, 2.5f, fill);
        else drawQuadMesh(*m.stage10, 1.0f, 2.5f, fill);
    } else if (m.blockMesh) {
        if (smoothed) drawQuadMesh(*smoothed, *m.blockMesh, 1.0f, 2.5f, fill);
        else drawQuadMesh(*m.blockMesh, 1.0f, 2.5f, fill);
    } else if (m.blockQuadMesh) {
        if (smoothed) drawQuadMesh(*smoothed, *m.blockQuadMesh, 1.0f, 2.5f, fill);
        else drawQuadMesh(*m.blockQuadMesh, 1.0f, 2.5f, fill);
    }
}

const RegisterMode<ORACLEMode> registered(
    {"9", "ORACLE", "the method a trained selector picks",
     "Runs ZIPLINE, asks the selector (py/selector.onnx, or the file $CROSSGEN_SELECTOR\n"
     "names) which of ZIPLINE, UMBER, MERIDIAN, TORSION and ATLAS does best on this model,\n"
     "runs that one and keeps the better of the two; then meshes and smooths its blocks as\n"
     "that method's own mode does. Any planar domain. On one of several materials, which the\n"
     "selector was not trained on, it weighs ZIPLINE against ATLAS instead.",
     {"mesh", "block decomposition", "quadrilateral mesh", "TMOP smoothing (mesh::TMOP)"}});

} // namespace
} // namespace viewer
