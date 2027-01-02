#include "viewer/MeshingMode.hxx"

#include "TORSION/TORSION.hxx"
#include "mesh/Pillow.hxx"
#include "viewer/Render.hxx"
#include "viewer/SettingsDialog.hxx"

#include <QCheckBox>
#include <QComboBox>
#include <QDoubleSpinBox>

#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>

namespace viewer {

namespace {

mesh::QuadMesh::Options quadMeshOptions(double cornerAngle, bool pinFeatures, int curveSource) {
    mesh::QuadMesh::Options o;
    o.cornerAngle        = cornerAngle;
    o.fixAllFeatureNodes = pinFeatures;
    o.curveSource        = static_cast<mesh::QuadMesh::Options::CurveSource>(curveSource);
    return o;
}

} // namespace

// ── SmoothingMode ────────────────────────────────────────────────────────────

void SmoothingMode::compute() {
    computeStages();
    if (!wantSmooth_) return;
    wantSmooth_ = false;
    unblock();
    runTMOP();
}

void SmoothingMode::advance() {
    if (stage() < smoothStage() - 1) return Mode::advance();
    if (!haveFinishedMesh() || !askTMOP()) return;
    wantSmooth_ = true;
    enter(smoothStage());
}

std::string SmoothingMode::nextLabel() const {
    if (stage() < smoothStage() - 1) return Mode::nextLabel();
    if (!haveFinishedMesh()) return {};
    return stage() == smoothStage() ? "Smooth Again…" : "Smooth with TMOP…";
}

mesh::QuadMesh SmoothingMode::quadMesh() const {
    return stage() == smoothStage() && smoothMesh_ ? *smoothMesh_ : finishedMesh({});
}

std::string SmoothingMode::smoothedHint() const {
    return "[TMOP] the same picture as the " + finishedMeshName() + ", with the nodes where the solve left them";
}

// The dialog. Three of its rows are the decision and the rest are safety
// catches, so they are ordered that way: the metric, the exponent and the sweep
// cap first, then which nodes are allowed to move, then the target and the
// quadrature, then the two switches -- untangling and the thread count -- that
// only ever answer "is this a defect of the smoother or of the mesh?".
//
// The counts at the bottom are the reason this is a dialog and not a constant.
// Every barrier metric is infinite on an inverted element, and a transfinite
// grid has folds on exactly the models where they are hardest to look at, so
// what a given metric can even be started on is a fact about *this* mesh.
bool SmoothingMode::askTMOP() {
    TMOPSettings &ts = tmopSettings();
    const TMOPSettings def = tmopDefaults();

    SettingsDialog d(ws_, QString::fromStdString(tmopTitle()), "Smooth");
    // Paired with the enum value rather than with the row, so that reordering
    // this list cannot silently change what the viewer runs.
    d.choice("metric", ts.metric, def.metric,
             {{mesh::TMOP::Shape002, "002  shape, barrier  (|T|² / 2τ − 1)"},
              {mesh::TMOP::Shape004, "004  shape, no barrier  (|T|² − 2τ)"},
              {mesh::TMOP::ShapeSize007, "007  shape and size, barrier"},
              {mesh::TMOP::Size055, "055  size only, no barrier"},
              {mesh::TMOP::Size056, "056  size only, barrier"},
              {mesh::TMOP::ShapeSizeCombo, "100  (1 − γ) 002 + γ 056"},
              {mesh::TMOP::Untangle022, "022  untangler, on its own"}},
             "What mu measures. 002 is pure shape: it asks every element to be square\n"
             "and says nothing about how big it is, which is what a mesh coming out of\n"
             "transfinite interpolation at an already-chosen element count wants.\n"
             "A barrier metric is +inf on a folded element, so a mesh with one has to\n"
             "be untangled before it can be started on — see the switch below.");
    d.number("size weight γ (metric 100)", ts.gamma, def.gamma, {0.0, 1.0, 2, 0.05, {}},
             "Weight on the size term of metric 100. Ignored by every other metric.");
    d.number("exponent p", ts.exponent, def.exponent, {1.0, 8.0, 1, 1.0, {}},
             "Minimise the integral of mu^p rather than of mu.\n"
             "1 optimises the average, and an average can be lowered by making most\n"
             "elements better and the worst one worse — which is the wrong trade for a\n"
             "mesh, whose usable timestep is set by its worst element. 2 is the default\n"
             "and measurably the better of the two on every model in data/meshes.\n"
             "Values between 1 and 2 are raised to 2: there mu^p has a singular second\n"
             "derivative exactly where a good element sits.");
    d.integer("sweeps at most", ts.sweeps, def.sweeps, 1, 100000,
              "Most Gauss-Seidel sweeps over the movable nodes. The solve stops before\n"
              "this when a sweep stops moving anything, and says which of the two it was.");
    QCheckBox *pillow = d.toggle(
        "pillow the flat feature corners first", ts.pillow, def.pillow,
        "A block corner on a straight stretch of dS or of an interface is one\n"
        "element spanning 180 degrees at a feature node. No move the smoother is\n"
        "allowed changes that angle: the node is fixed, or slides along the line\n"
        "both sides lie on. This puts one layer of quads along that stretch first\n"
        "(mesh::Pillow), so the node has two elements and the corner is half an\n"
        "element inside, where TMOP can move it. The layer runs on to the next\n"
        "corners and its chord to dS, so the element count goes up a little.");
    QCheckBox *pin = d.toggle(
        "pin every feature node instead of sliding it", ts.pinFeatures, def.pinFeatures,
        "On, only interior nodes move and the boundary and the material interfaces\n"
        "stay exactly where the mesh has them. Off, a node on a smooth stretch of\n"
        "either slides along the chord through its two feature neighbours, which\n"
        "redistributes the boundary without moving the domain: that chord is\n"
        "parallel to the base of the only triangle the enclosed area depends on\n"
        "that node through, so the area is conserved to rounding either way.\n"
        "Pinning is the isolation knob — it is what tells an interior defect from\n"
        "a boundary one.");
    QDoubleSpinBox *corner = d.number(
        "corner if the feature turns by", ts.cornerAngle, def.cornerAngle, {0.0, 90.0, 1, 5.0, {}},
        "A feature node whose two incident feature edges meet at less than\n"
        "(180 - this) degrees is a corner and is fixed; anything straighter slides.\n"
        "Generous on purpose: a node on a discretised circle turns by 360/nSeg,\n"
        "and none of those may be mistaken for corners.");
    pillow->setEnabled(tmopFindsCorners());
    corner->setEnabled(tmopFindsCorners());
    QComboBox *curve = d.choice(
        "a feature node slides on", ts.curveSource, def.curveSource,
        {{mesh::QuadMesh::Options::CurveSpline, "the interpolant of its smooth run"},
         {mesh::QuadMesh::Options::CurvePolyline, "the run's own polyline, exactly"},
         {mesh::QuadMesh::Options::CurveChord, "the chord through its two neighbours"}},
        "What a sliding feature node moves along, and so where it is after a step.\n"
        "The chord leaves it one sagitta inside the feature every time, always on\n"
        "the inside of a turn, so a discretised circle relaxes towards its own\n"
        "inscribed polygon. The other two make the node's degree of freedom the\n"
        "parameter of a curve it cannot leave: the polyline itself, which changes\n"
        "no geometry, or the C2 interpolant through the run's nodes, which rounds\n"
        "that circle back out towards the circle.");
    d.choice("target", ts.target, def.target,
             {{mesh::TMOP::TargetUniformSquare, "uniform square, side h"},
              {mesh::TMOP::TargetCurrentShape, "each element's own current shape"}},
             "Where W comes from. The uniform square is the ordinary choice for shape\n"
             "optimisation. The current shape starts every element at T = I, so the\n"
             "solve removes only the variation of shape *within* an element and cannot\n"
             "introduce a size mismatch of its own — which is what to use when the\n"
             "question is whether the node mobility is behaving.");
    d.length("target size h", ts.targetSize, def.targetSize, {0.0, 10.0, 4, 0.01, "mean edge"},
             "h for the uniform-square target. Zero takes the mesh's own mean edge length.");
    d.toggle("sample μ at the corners instead of 2×2 Gauss", ts.corners, def.corners,
             "The corner Jacobians are the ones the scaled-Jacobian report reads, so\n"
             "this drives exactly the number the result is judged by. 2x2 Gauss sees the\n"
             "interior of the element and not only its rim.");
    d.toggle("untangle first where an element is folded", ts.untangle, def.untangle,
             "Run metric 022 first, whose barrier sits below the worst determinant on\n"
             "the mesh rather than at zero, until nothing is inverted. Without it a\n"
             "barrier metric cannot be started on a mesh with a fold at all — which is\n"
             "what turning this off is for: it shows which folds the mesh was left with.");
    d.integer("threads", ts.threads, def.threads, 0, 256,
              "OpenMP threads. The mesh that comes out is bit-identical whatever this\n"
              "is — the sweep is coloured, so two nodes updated together never share an\n"
              "element — so this changes how long the stage takes and nothing else.",
              "auto");
    // What the settings come to on this mesh: the metric and the exponent decide
    // what is minimised, but the node types how much of it may move at all.
    d.readout("this mesh", [this, pin, corner, curve]() -> QString {
        const mesh::QuadMesh m = finishedMesh(
            quadMeshOptions(corner->value(), pin->isChecked(), curve->currentData().toInt()));
        const mesh::QuadMesh::Quality &q = m.quality;
        std::ostringstream oss;
        oss << q.quads << " element(s) on " << q.vertices << " node(s)\n"
            << q.freeNodes << " free, " << q.slidingNodes << " sliding, " << q.fixedNodes << " fixed\n"
            << "scaled Jacobian " << std::fixed << std::setprecision(4) << q.minScaledJacobian << " worst, "
            << q.meanScaledJacobian << " mean";
        if (q.invertedQuads > 0)
            oss << "\n" << q.invertedQuads << " element(s) folded: a barrier metric needs the untangler";
        const std::size_t flat = mesh::Pillow::findDefects(m, mesh::Pillow::Options().flatAngle).size();
        if (flat > 0)
            oss << "\n" << flat << " element(s) spanning a flat feature corner: only a pillow repairs those";
        return QString::fromStdString(oss.str());
    });
    d.note(QString::fromStdString("Always run on the " + finishedMeshName() +
                                  ", never on the last smoothed one, so a second setting is a fresh attempt."));
    return d.ask();
}

void SmoothingMode::runTMOP() {
    const TMOPSettings &ts = tmopSettings();
    const std::string stage = tmopStage();
    const std::string numbered = stage == "TMOP" ? std::string() : stage + ": ";
    smoothMesh_.reset();

    mesh::QuadMesh::Options mopts = quadMeshOptions(ts.cornerAngle, ts.pinFeatures, ts.curveSource);
    mopts.keepOrientation = mopts.keepOrientation || keepOrientation();

    const Stopwatch watch;
    mesh::Pillow::Report pillowReport;
    try {
        smoothMesh_.emplace(finishedMesh(mopts));
        // The pillow comes first, on the mesh the smoother is about to be
        // handed: an element spanning 180 degrees at a feature node is a
        // corner no admissible move changes, so it has to be given a second
        // element before TMOP starts rather than after. New nodes are appended
        // and old ones keep their indices, so the block walls drawn off the
        // finished mesh's vertex lists still land where they did.
        if (ts.pillow && tmopFindsCorners()) {
            mesh::Pillow pillow(*smoothMesh_);
            pillow.run();
            pillowReport = pillow.getReport();
        }
    } catch (const std::exception &e) {
        smoothMesh_.reset();
        block(stage + " failed", e.what());
        return;
    }
    if (pillowReport.ran) {
        std::ostringstream oss;
        oss << "[TMOP] pillow: " << pillowReport.defectsBefore << " element(s) spanning a flat feature corner, "
            << pillowReport.layers << " layer(s), " << pillowReport.quadsBefore << " -> "
            << pillowReport.quadsAfter << " element(s)";
        if (pillowReport.defectsAfter > 0) oss << ", " << pillowReport.defectsAfter << " left";
        console_.log(oss.str());
        for (const std::string &m : pillowReport.messages) console_.log("[TMOP] pillow: " + m);
    }

    mesh::TMOP::Options topt;
    topt.metric     = static_cast<mesh::TMOP::Metric>(ts.metric);
    topt.gamma      = ts.gamma;
    topt.exponent   = ts.exponent;
    topt.target     = static_cast<mesh::TMOP::Target>(ts.target);
    topt.targetSize = ts.targetSize;
    topt.quadrature = ts.corners ? mesh::TMOP::Corners : mesh::TMOP::Gauss2x2;
    topt.maxSweeps  = ts.sweeps;
    topt.untangle   = ts.untangle;
    topt.threads    = ts.threads;
    adjustTMOP(topt, *smoothMesh_);

    mesh::TMOP smoother(*smoothMesh_, topt);
    bool ok = false;
    try {
        ok = smoother.run();
    } catch (const std::exception &e) {
        smoothMesh_.reset();
        block(stage + " failed", e.what());
        return;
    }
    const double ms = watch.ms();
    const mesh::TMOP::Report &tr = smoother.getReport();

    {
        std::ostringstream oss;
        oss << "[TMOP] " << numbered << tr.sweeps << " sweep(s)";
        if (tr.untangleSweeps > 0) oss << " after " << tr.untangleSweeps << " untangling";
        oss << " over " << tr.colors << " colour(s) on " << tr.threads << " thread(s)"
            << (tr.openMP ? "" : " (no OpenMP)") << ", " << formatMs(ms)
            << (tr.converged ? "" : " -- stopped on the sweep cap");
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[TMOP] nodes: " << tr.freeNodes << " free, " << tr.slidingNodes << " sliding, " << tr.fixedNodes
            << " fixed";
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        if (tr.featureCurves == 0) {
            oss << "[TMOP] feature nodes slide along the chord through their two neighbours";
        } else {
            oss << "[TMOP] " << tr.curveNodes << " feature node(s) on " << tr.featureCurves << " curve(s), "
                << tr.fittedCurves << " of them interpolants; bow " << std::scientific << std::setprecision(2)
                << tr.curveBow << ", off-curve " << tr.curveDeviation;
        }
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[TMOP] scaled Jacobian " << std::fixed << std::setprecision(4) << tr.minScaledJacobianBefore
            << " -> " << tr.minScaledJacobianAfter << " worst, " << tr.meanScaledJacobianBefore << " -> "
            << tr.meanScaledJacobianAfter << " mean";
        if (tr.invertedBefore > 0 || tr.invertedAfter > 0)
            oss << ", folds " << tr.invertedBefore << " -> " << tr.invertedAfter;
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[TMOP] worst aspect ratio " << std::fixed << std::setprecision(2) << tr.worstAspectBefore << " -> "
            << tr.worstAspectAfter << ", energy " << std::scientific << std::setprecision(3) << tr.energyBefore
            << " -> " << tr.energyAfter;
        console_.log(oss.str());
    }
    {
        // Sliding moves a node along the chord through its two feature
        // neighbours, which leaves the triangle they span -- and so the
        // polygon's area -- unchanged. A difference here is the domain itself
        // moving, which no amount of smoothing is worth, so it is reported
        // whether it happened or not rather than only when it did.
        const double drift = std::fabs(tr.areaAfter - tr.areaBefore);
        const bool held = drift <= 1e-9 * std::fabs(tr.areaBefore);
        std::ostringstream oss;
        oss << "[TMOP] nodes moved " << std::fixed << std::setprecision(3) << tr.meanDisplacement
            << " mean edge(s) on average, " << tr.maxDisplacement << " at most; area "
            << (held ? "unchanged [PASS]" : "changed [FAIL]");
        console_.log(oss.str());
    }
    for (const std::string &m : tr.messages) console_.log("[TMOP] " + m);
    {
        std::ostringstream oss;
        oss << "[TMOP] " << (numbered.empty() ? "the smoother" : stage)
            << (ok ? " left the mesh better than it found it [PASS]" : " did not improve the mesh [FAIL]");
        console_.log(oss.str());
        std::cerr << "[Viewer] " << oss.str() << "\n";
    }
    console_.log(smoothedHint());
}

// ── MeshingMode ──────────────────────────────────────────────────────────────

void MeshingMode::computeStages() {
    computeBlocks();
    if (!wantMesh_) return;
    wantMesh_ = false;
    // TMOP stood on the mesh that is about to be replaced.
    smoothMesh_.reset();
    unblock();
    buildMesh();
}

void MeshingMode::advance() {
    if (stage() != meshStage() - 1) return SmoothingMode::advance();
    if (!haveBlocks() || !askMesh()) return;
    wantMesh_ = true;
    enter(meshStage());
}

std::string MeshingMode::nextLabel() const {
    if (stage() != meshStage() - 1) return SmoothingMode::nextLabel();
    return haveBlocks() ? "Mesh the Blocks…" : std::string();
}

std::vector<Action> MeshingMode::actions() {
    if (stage() < meshStage() || !haveBlocks()) return {};
    return {{Qt::Key_E, "Mesh Again…", "The blocks at another target edge length.", [this] {
                 if (!askMesh()) return;
                 wantMesh_ = true;
                 rewind(meshStage());
             }}};
}

bool MeshingMode::askBlockMesh(const BlockDecomposition &decomp, const std::string &title, const std::string &note,
                               const std::function<void(SettingsDialog &)> &rows) {
    if (decomp.blocks.empty()) return false;
    const double diagonal = std::hypot(bounds_.maxx - bounds_.minx, bounds_.maxy - bounds_.miny);
    const double extent = diagonal > 0.0 ? diagonal : 1.0;

    SettingsDialog d(ws_, QString::fromStdString(title), "Mesh");
    QDoubleSpinBox *h = d.length("target edge length", meshSettings_.target, MeshSettings().target,
                                 {1e-4, 10.0, 4, 0.01, {}},
                                 "Target length of a mesh edge, in the units of the model.\n"
                                 "One number for every method's mesh dialog, so that the\n"
                                 "layouts can be meshed alike.");
    const int blocks = static_cast<int>(decomp.blocks.size()), edges = static_cast<int>(decomp.edges.size());
    d.readout("implied sizing", [h, extent, blocks, edges] {
        return QString("%1 edges across the diagonal of %2\n%3 block(s) and %4 macro edge(s) to mesh")
            .arg(extent / h->value(), 0, 'f', 1)
            .arg(extent, 0, 'f', 4)
            .arg(blocks)
            .arg(edges);
    });
    d.integer("fewest edges per chord", meshSettings_, &MeshSettings::minEdges, 1, 64,
              "Fewest edges any chord may be given.");
    d.integer("most edges per chord", meshSettings_, &MeshSettings::maxEdges, 0, 4096,
              "Most edges any chord may be given. 0 for no ceiling.", "none");
    if (rows) rows(d);
    d.note(QString::fromStdString(!note.empty() ? note
                                                : "Transfinite interpolation of the four sides per block. Only a "
                                                  "block that folds is smoothed, by Stage 10's Winslow pass."));
    return d.ask();
}

// The report of a BlockQuadMesh, line for line as ATLAS's mesh and Stage 10's
// are.
void MeshingMode::reportBlockQuadMesh(const BlockQuadMesh &bqm, double ms) {
    const BlockQuadMesh::Report &r = bqm.getReport();
    {
        std::ostringstream oss;
        oss << "[Mesh] " << r.quads << " quad(s) on " << r.vertices << " vertices over " << r.blocks
            << " block(s), " << formatMs(ms);
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[Mesh] " << r.chords << " chord(s) over " << r.edgesAssigned << " macro edge(s), " << r.minIntervals
            << " to " << r.maxIntervals << " edges each (mean " << std::fixed << std::setprecision(2)
            << r.meanIntervals << ")";
        if (r.clampedChords > 0) oss << ", " << r.clampedChords << " clamped by a bound";
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[Mesh] edges " << std::fixed << std::setprecision(4) << r.minEdge << " to " << r.maxEdge
            << " against a target of " << r.target << " (worst " << std::setprecision(2) << r.worstEdgeRatio
            << "x, rms log ratio " << std::setprecision(3) << r.edgeRatioRms << ")";
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[Mesh] scaled Jacobian " << std::fixed << std::setprecision(4) << r.minScaledJacobian << " worst, "
            << r.meanScaledJacobian << " mean";
        if (r.smoothedBlocks > 0) {
            oss << " (Winslow on " << r.smoothedBlocks << " folded block(s): " << r.invertedBefore << " fold(s), "
                << r.minScaledJacobianBefore << " worst before)";
        }
        if (r.invertedQuads > 0) oss << " -- " << r.invertedQuads << " element(s) fold";
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[Mesh] every boundary node on dS, the edges between them within " << std::fixed
            << std::setprecision(4) << r.boundaryDeviation << " of it (" << std::setprecision(3)
            << (r.target > 0.0 ? r.boundaryDeviation / r.target : 0.0) << " of the target)";
        if (r.materials > 1) {
            oss << "; " << r.materials << " materials meeting on " << r.interfaceEdges
                << " element edge(s), within " << std::setprecision(4) << r.interfaceDeviation
                << " of the interfaces";
        }
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[Mesh] " << r.interiorEdges << " interior and " << r.boundaryEdges << " boundary edge(s), "
            << r.nonManifoldEdges << " used a third time, " << r.cracks
            << " crack(s): " << (r.conforming ? "conforming [PASS]" : "not conforming [FAIL]");
        console_.log(oss.str());
    }
    for (const std::string &m : r.messages) console_.log("[Mesh] " + m);
    {
        std::ostringstream oss;
        oss << "[Mesh] the mesh " << (r.valid ? "validates [PASS]" : "does not validate [FAIL]");
        console_.log(oss.str());
        std::cerr << "[Viewer] " << oss.str() << "\n";
    }
    console_.log("[Mesh] transfinite grid: grey is a mesh edge, blue a block wall, red a folded element");
}

// ── BlockMode ────────────────────────────────────────────────────────────────

BlockQuadMesh::Options BlockMode::blockMeshOptions() const {
    BlockQuadMesh::Options o;
    o.targetEdgeLength = meshSettings_.target;
    o.minIntervals     = meshSettings_.minEdges;
    o.maxIntervals     = meshSettings_.maxEdges;
    // Stage 10's selective Winslow pass at the pipelines' setting, so that the
    // mesh TMOP is handed and the quality reported for it are the same kind of
    // thing for every method.
    o.smoothingPasses    = TORSION::Options().quadSmoothingPasses;
    o.smoothingThreshold = TORSION::Options().quadSmoothingThreshold;
    return o;
}

void BlockMode::buildMesh() {
    dropBlockMesh();
    const Stopwatch watch;
    try {
        makeBlockMesh(blockMeshOptions());
    } catch (const std::exception &e) {
        dropBlockMesh();
        block("the mesh failed", e.what());
        return;
    }
    if (!blockMesh()) return;
    reportBlockQuadMesh(*blockMesh(), watch.ms());
    reportMesh();
}

std::vector<Legend> BlockMode::legends() const {
    if (stage() < meshStage() || !blockMesh()) return {};
    return {quadMeshLegend(blockMesh()->getReport().materials < 2)};
}

bool BlockMode::drawMeshStages(bool materialFill) const {
    if (stage() < meshStage() || !blockMesh()) return false;
    if (stage() == smoothStage() && smoothMesh_)
        drawQuadMesh(*smoothMesh_, *blockMesh(), 1.0f, 2.5f, materialFill);
    else
        drawQuadMesh(*blockMesh(), 1.0f, 2.5f, materialFill);
    return true;
}

} // namespace viewer
