#include "viewer/modes/PipelineMode.hxx"

#include <algorithm>
#include <cmath>
#include <exception>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <utility>

#include "TORSION/TORSION.hxx"
#include "viewer/Render.hxx"

namespace viewer {
namespace {

// The materials under the wireframe: faint, so that a line over them keeps its colour.
constexpr float kFillAlpha = 0.28f;

} // namespace

// ── Stage 0c: the circular inclusions, taken out before anything is built ────
//
// What it buys is in DiskTemplate's header: eight cones per inclusion that the
// penalty continuation of Sec. 3.3 does not have to place, which on
// data/geometry/multimat/bubbles is the difference between a layout and 57% of the
// model left unmeshed.
//
// Every stage is written on mesh_, so the one moment for it is before the first of
// them runs: the question here, where a dialog can be opened and the method still
// be left unchosen, and the excision itself at the first stage.
bool PipelineMode::start() {
    std::vector<std::string> messages;
    std::vector<DiskTemplate::Inclusion> found = DiskTemplate::detect(*mesh_, messages);
    // detect() says why it refused a component that looked like a candidate -- the
    // model itself being one circle, a disk touching dS -- and those are worth
    // reading even though the answer is "nothing to do".
    for (const std::string &m : messages) console_.log("[Disks] Stage 0c: " + m);
    if (found.empty()) return true;

    if (!askExcision(found)) return false;
    if (disks_.excise) {
        inclusions_ = std::move(found);
        return true;
    }
    std::ostringstream oss;
    oss << "[Disks] Stage 0c declined: the " << found.size()
        << " circular inclusion(s) stay in the layout problem, cones and all";
    console_.log(oss.str());
    return true;
}

// From here on mesh_ is this mode's own: the matrix, with a hole where each
// inclusion was.
void PipelineMode::exciseInclusions() {
    if (inclusions_.empty()) return;
    std::shared_ptr<Mesh> excised = DiskTemplate::excise(*mesh_, inclusions_);
    if (!excised || excised->triangles.empty()) {
        inclusions_.clear();
        console_.log("[Disks] Stage 0c: excising the inclusions would leave no mesh "
                     "behind, so they are laid out like any other region");
        return;
    }
    size_t triangles = 0;
    for (const DiskTemplate::Inclusion &inclusion : inclusions_) triangles += inclusion.triangles.size();
    std::ostringstream oss;
    oss << "[Disks] Stage 0c: excised " << inclusions_.size() << " circular inclusion(s), " << triangles << " of "
        << mesh_->triangles.size()
        << " triangle(s). The layout is asked for the matrix with holes; Stage 11 puts each O-grid back from a "
           "template.";
    console_.log(oss.str());
    std::cerr << "[Viewer] " << oss.str() << "\n";
    mesh_ = std::move(excised);
}

// ── the order of the stages ──────────────────────────────────────────────────

// Whether stage `p` has been reached and was not run yet. One that failed has been
// run: it is not tried again at every command after it.
bool PipelineMode::due(Phase p) {
    if (phase_ < p || ran_ >= p) return false;
    ran_ = p;
    return true;
}

void PipelineMode::computeBlocks() {
    if (due(Phase::MeshOnly)) {
        exciseInclusions();
        // Stage 0b. It needs the tags and nothing else, and its picture is under
        // every stage from the first.
        interfaces_ = findInterfaces(mesh_, console_);
        if (interfaces_) interfaceMessages_ = interfaces_->getReport().messages.size();
    }
    if (due(Phase::CrossField)) {
        field_.begin(mesh_, network(), fieldLevels(), console_);
        start_.emplace(mesh_);
        start_->u_k = field_.field().u_k;
    }
    if (animating()) field_.step(console_);
    if (due(Phase::Cones) && field_.begun()) makeCones();
    if (due(Phase::Cut)) makeCut();
    if (due(Phase::Flow)) makeFlow();
    if (due(Phase::Metric)) makeMetric();
    if (due(Phase::Layout)) makeLayout();
    if (due(Phase::Separatrices)) makeSeparatrices();
    if (reconnect_) {
        reconnect_ = false;
        rerunConnectivity();
        ran_ = Phase::Separatrices;
    }
    if (due(Phase::Patches)) makePatches();
    refitRightHalf();
}

void PipelineMode::dropAfterField() {
    smoothMesh_.reset();
    diskFill_.reset();
    quadMesh_.reset();
    blocks_.reset();
    splines_.reset();
    arrangement_.reset();
    separatrices_.reset();
    layoutLabels_.reset();
    layoutMap_.clear();
    layout_.reset();
    labels_.reset();
    psi0_.clear();
    immersion_.reset();
    cut_.reset();
    cones_.reset();
    fieldIndex_.clear();
    connectivityAsked_ = retried_ = showPsi0_ = false;
    tightened_.reset();
    framed_.clear();
    // Stage 1 may have put corners on the interfaces for the cones it had then.
    if (networkRead_) {
        *interfaces_ = std::move(*networkRead_);   // in place: field_ points to it
        networkRead_.reset();
        interfaceMessages_ = interfaces_->getReport().messages.size();
    }
    unblock();
    ran_ = std::min(ran_, Phase::Stepping);
    const int here = stage();
    rewind(Phase::Stepping, Phase::Cones);
    setStage(here);
}

// ── Stage 1, Sec. 3.1 ────────────────────────────────────────────────────────
//
// The cone indices: interior ones from the holonomy of the field around a vertex,
// boundary ones from the field's rotation across each boundary star against the
// interior angle there; then Eq. (4) is checked, and repaired from the boundary
// cones if the rounding on them cost it.
//
// This is the gate for everything after. sum(Kbar) = 2 pi chi is the solvability
// condition of the Newton system in Stage 3 -- the Laplacian's kernel is the
// constants, so the residual has to be orthogonal to them -- and an inadmissible
// set does not converge slowly, it has no solution at all.
void PipelineMode::makeCones() {
    unblock();

    // Cone indices are read off a *converged* field: an interior winding number is
    // an exact integer only once the field has stopped moving, and a boundary one is
    // measured against a field that is supposed to be aligned with the boundary.
    // Going on from the stepping early therefore finishes the solve here rather than
    // reading a field still in motion.
    if (!field_.converged()) {
        const Stopwatch watch;
        catchUp(Phase::Stepping, [this] { field_.finish(console_); });
        std::ostringstream oss;
        oss << "[MERIDIAN] finished the DualMBO solve first, error " << std::scientific << std::setprecision(3)
            << field_.field().error << ", " << watch.text();
        console_.log(oss.str());
    }

    const Stopwatch watch;
    try {
        cones_.emplace(field_.field());
    } catch (const std::exception &e) {
        cones_.reset();
        block("Cones", std::string("FAILED: ") + e.what());
        return;
    }
    // The snapshot Stage 3F's audit is run against, taken here because this is the
    // last moment at which the indices are the ones the *field* read.
    fieldIndex_ = cones_->getIndices();

    // The material region each vertex is inside of, or -1.
    std::vector<int> region;
    if (network()) {
        const int nV = static_cast<int>(mesh_->vertices.size());
        region.resize(nV);
        for (int v = 0; v < nV; ++v) region[v] = interfaces_->regionAt(v);
    }

    if (network()) {
        // The interface network's own indices, before Eq. (4) is checked: they are
        // fixed by the geometry and rebalance() may not move them, so the check and
        // the rebalance below have to see them already in place.
        cones_->prescribe(interfaces_->prescription());
        std::ostringstream oss;
        oss << "[Cones] " << interfaces_->getReport().prescribedCones
            << " index/-ices taken from the interface network, " << cones_->prescriptionShift()
            << " unit(s) away from what the field read there -- the field is "
               "boundary-aligned and has no boundary condition on an interface, so at a "
               "junction or a landing it reports whatever propagated in";
        console_.log(oss.str());

        // The pairs the aligned field puts on a curved interface, which no region
        // asked for: a smoothest field hard-aligned to a strongly curved feature
        // carries a +1/-1 dipole on the concave side. Before Eq. (4) is checked (a
        // pair sums to zero and cannot change it) and before Stage 2, which would
        // otherwise cut to each of them. A pair spanning two regions -- the one a
        // region boundary genuinely needs -- is left alone; only a pair that landed
        // inside a single region's own count is cancelled.
        if (const int cancelled = cones_->cancelDipoles(region); cancelled > 0) {
            std::ostringstream pairs;
            pairs << "[Cones] cancelled " << cancelled
                  << " +1/-1 cone pair(s) the field put inside a single material region";
            console_.log(pairs.str());
        }
    }

    auto gb = cones_->gaussBonnet();
    if (!gb.admissible) {
        const int moved = cones_->rebalance();
        gb = cones_->gaussBonnet();
        if (moved > 0) {
            std::ostringstream oss;
            oss << "[Cones] rebalanced " << moved << " index unit(s) onto boundary cones at a cost of " << std::fixed
                << std::setprecision(2) << gb.rebalanceCost << " quarter turns";
            console_.log(oss.str());
        } else if (moved < 0) {
            console_.log("[Cones] could not restore Eq. (4): no boundary cone left within "
                         "the allowed index range");
        }
    }
    // The pipelines' own step after the rebalance (MERIDIAN::Options::
    // relocateFlatCones, on by default in both): a +1 on a stretch of dS that runs
    // straight is a patch corner of pi, which Stage 10 meshes as one element with a
    // node in the middle of a side.
    if (gb.admissible && MERIDIAN::Options().relocateFlatCones) {
        const int moved = cones_->relocateFlatCones(region, MERIDIAN::Options().flatConeAngle);
        if (moved > 0) {
            int inside = 0;
            for (const ConeSingularities::Relocation &r : cones_->getRelocations()) inside += r.inside;
            std::ostringstream oss;
            oss << "[Cones] moved " << moved << " +1 cone(s) off straight dS: " << (moved - inside)
                << " to the corner at the end of the side, " << inside << " inside";
            console_.log(oss.str());
        }
        gb = cones_->gaussBonnet();
    }

    {
        std::ostringstream oss;
        oss << "[Cones] " << cones_->interiorCones().size() << " interior, " << cones_->boundaryCones().size()
            << " boundary; V-E+F = " << gb.eulerCharacteristic;
        if (gb.isolatedVertices > 0) oss << " (" << gb.isolatedVertices << " isolated v. excluded)";
        oss << ", " << watch.text();
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[Cones] Eq. (4): sum I(v) = " << gb.indexSum << ", 4 chi = " << gb.indexTarget << " -- "
            << (gb.admissible ? "admissible [PASS]" : "NOT admissible [FAIL]");
        console_.log(oss.str());
        std::cerr << "[Viewer] " << oss.str() << "\n";
    }
    {
        std::ostringstream oss;
        oss << "[Cones] Eq. (7): sum K_v - 2 pi chi = " << std::scientific << std::setprecision(2)
            << (gb.curvatureSum - gb.curvatureTarget) << (gb.metricConsistent ? " [PASS]" : " [FAIL]");
        console_.log(oss.str());
    }
    if (!gb.admissible) {
        console_.log("[Cones] the flat cone metric asked for does not exist; Ricci flow "
                     "will refuse to start");
    }
    if (network()) balanceRegions();
}

// The second half of Stage 0b: each material region's own Gauss-Bonnet count. It
// runs here because the cones on dS are half of that count and they are not known
// until Stage 1 has placed them. Where a region is short a quarter turn, this is
// what puts one somewhere it can go -- and without it E3 and E6 spend the whole
// continuation asking for a map that does not exist.
void PipelineMode::balanceRegions() {
    networkRead_ = interfaces_;
    interfaces_->balance(cones_->getIndices());
    const Interfaces::Report &r = interfaces_->getReport();
    {
        std::ostringstream oss;
        oss << "[Interfaces] regions: " << r.regionsBalanced << " of " << r.regions
            << " satisfy sum I + sum (2 - q) = 4 chi";
        if (r.quartersMoved > 0 || r.cornersInserted > 0) {
            oss << ", after moving " << r.quartersMoved << " quarter turn(s) across a node and inserting "
                << r.cornersInserted << " corner(s) on a smooth interface";
        }
        if (r.regionsBalanced < r.regions) oss << "; the worst is " << r.worstRegionDeficit << " quarter(s) out";
        console_.log(oss.str());
    }
    if (r.cornersInserted > 0) {
        // The counts the picture now shows: inserting a corner splits the branch it
        // went on, so the network drawn from here on is not the one reported above.
        std::ostringstream oss;
        oss << "[Interfaces] the network is now " << r.branches << " branch(es) and " << r.nodes << " node(s)";
        console_.log(oss.str());
    }
    for (; interfaceMessages_ < r.messages.size(); ++interfaceMessages_)
        console_.log("[Interfaces] " + r.messages[interfaceMessages_]);
    if (r.regionsBalanced < r.regions) {
        console_.log("[Interfaces] a region that cannot be a whole number of "
                     "quadrilaterals is a contradiction and not a slack constraint; "
                     "the remedy is upstream, in where Stage 1 put the boundary cones");
    }
}

// ── Stage 2, Sec. 3.2.2 ──────────────────────────────────────────────────────
//
// HarmonicCut opens the voids and the cone arcs drag every interior cone out to the
// boundary, leaving S - G a disk with P in G union dS.
void PipelineMode::makeCut() {
    if (!cones_) return;
    const Stopwatch watch;
    try {
        // The interface network goes in with the cones: on a multi-material mesh the
        // cut has to be routed around it, or the seam lands on a curve the layout is
        // meant to keep. See ConeCut's class comment.
        cut_.emplace(mesh_, *cones_, ConeCut::Options(), anyNetwork());
    } catch (const std::exception &e) {
        cut_.reset();
        // Everything from Stage 4 on is built on the cut, so the banner stays over
        // the stages after this one as well.
        block("Stage 2 failed", e.what());
        return;
    }

    const ConeCut::Report &r = cut_->getReport();
    {
        std::ostringstream oss;
        oss << "[Cut] " << r.harmonicCuts << "/" << r.voids << " void arc(s), " << r.conesRouted << "/"
            << r.interiorCones << " cone arc(s), " << cut_->getCutEdges().size() << " edges, " << watch.text();
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[Cut] Omega: chi = " << r.eulerCharacteristic << ", " << r.boundaryComponents
            << " boundary component(s) -- " << (r.isDisk ? "disk [PASS]" : "not a disk [FAIL]") << "; P in G u dS "
            << (r.allConesOnBoundary ? "[PASS]" : "[FAIL]");
        console_.log(oss.str());
        std::cerr << "[Viewer] " << oss.str() << "\n";
    }
    if (r.conesSplitByCut > 0) {
        std::ostringstream oss;
        oss << "[Cut] " << r.conesSplitByCut
            << " cone(s) the graph runs across rather than stopping at -- legal, but "
               "Sec. 3.2.2 prefers otherwise";
        console_.log(oss.str());
    }
    console_.log("[Cut] magenta = void arcs (one per hole), amber = cone arcs "
                 "(one per interior cone)");
}

// ── Stages 4, 5 and 6, Secs. 3.2.2 and 3.3 ───────────────────────────────────
//
// The longest wait of either pipeline: the continuation is sixteen outer steps of
// up to sixty inner Newton-like solves each.
//
// The three stages fail differently and are handled differently. A fold out of
// Stage 4 is terminal: E1's barrier keeps local injectivity and cannot restore it, so
// the continuation is not started at all and the immersion is left on screen as the
// thing to look at. A continuation that runs but does not converge is not terminal --
// what it produced is still a map, still worth drawing, and its residuals are what
// say which property it failed.
void PipelineMode::makeLayout() {
    if (!cut_) return;
    // The one place the two routes part company. MERIDIAN unfolds the flat cone
    // metric here, triangle by triangle; TORSION has no metric to unfold and built
    // its immersion at the stage before, out of the map the integration produced.
    // Everything below reads immersion_ and cannot tell which of the two filled it,
    // which is the whole point of Sec. 6.2 of docs/cf_flow_pipeline.md calling the
    // Immersion the hub.
    const bool sound = immerse();
    fitRightHalf();
    if (!sound) return;
    unblock();

    // The connectivity settings are asked for here rather than when the method is
    // chosen: every number in them is a fraction of something psi_0 measures -- the
    // spacing of the cones, the extent of the image -- and none of those exist until
    // Stage 4 has run. Cancelling keeps whatever was last used, so the pipeline runs
    // either way.
    connectivityAsked_ = true;
    ask([this] { return askConnectivity(); });

    const Stopwatch labelling;
    if (!labelSubdomains()) return;
    reportLabels(labelling.ms());

    const Stopwatch solving;
    if (!solveLayout()) return;
    const double ms = solving.ms();
    fitRightHalf();

    const LayoutEnergy::Report &r = layout_->getReport();
    {
        std::ostringstream oss;
        oss << "[Layout] " << r.outerSteps << " outer step(s), " << r.innerIterations << " inner iteration(s), "
            << r.referenceSwitches << " reference switch(es), " << r.relabels << " relabel(s), " << formatMs(ms);
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[Layout] Q3 boundary " << std::scientific << std::setprecision(2) << r.initialBoundaryResidual << " -> "
            << r.maxBoundaryResidual << ", Q4 seam " << r.initialSeamResidual << " -> " << r.maxSeamResidual
            << ", Q5 topo " << r.initialTopoResidual << " -> " << r.maxTopoResidual;
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[Layout] Q1 det J >= " << std::fixed << std::setprecision(4) << r.minDetJ << " (" << r.invertedTriangles
            << " inverted) " << (r.injective ? "[PASS]" : "[FAIL]") << "; Q2 cone angles off by " << std::scientific
            << std::setprecision(2) << r.maxConeAngleResidual << " rad " << (r.anglesHeld ? "[PASS]" : "[FAIL]");
        if (r.coneValenceChanges > 0) oss << ", " << r.coneValenceChanges << " changed valence";
        console_.log(oss.str());
    }
    if (r.interfaceCorners > 0) {
        std::ostringstream oss;
        oss << "[Layout] E6: the worst interface sector is " << std::scientific << std::setprecision(2)
            << r.maxInterfaceResidual << " rad from the quarter turns the model has there";
        if (r.interfaceCornerChanges > 0) {
            oss << "; " << r.interfaceCornerChanges
                << " turned a different whole number of quarters, which is a layout the material regions do not have";
        }
        oss << " " << (r.interfaceCornerChanges == 0 && r.maxInterfaceResidual < 1e-3 ? "[PASS]" : "[FAIL]");
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[Layout] Psi "
            << (r.valid ? "satisfies Q1-Q5: a quadrilateral layout in the sense of Definition 2.1 [PASS]"
                        : "is not yet a layout; see the residuals above [FAIL]");
        console_.log(oss.str());
        std::cerr << "[Viewer] " << oss.str() << "\n";
    }
    for (const std::string &m : r.messages) console_.log("[Layout] " + m);
    console_.log(std::string("[Layout] right panel = Psi; press 'p' for ") + startMap() +
                 ", the map it started from. Blue = Gamma_u, green = Gamma_v, amber/magenta = the two banks of each "
                 "seam, a line with a core = a feature chain (on a multi-material model, an interface)");
}

// Stage 5: dS and the interfaces sorted into Gamma_u and Gamma_v, and the first
// paths of Gamma_topo.
bool PipelineMode::labelSubdomains() {
    SubdomainLabels::Options seeding = connectivity_.labels;
    seeding.nearMissTolerance = nearMissTolerance();
    try {
        labels_.emplace(*immersion_, seeding, anyNetwork());
    } catch (const std::exception &e) {
        labels_.reset();
        block("Labels", std::string("FAILED: ") + e.what());
        return false;
    }
    return true;
}

void PipelineMode::reportLabels(double ms) {
    const SubdomainLabels::Report &r = labels_->getReport();
    {
        std::ostringstream oss;
        oss << "[Labels] dS: " << r.boundaryEdges << " edge(s) -> Gamma_u " << r.boundaryEdgesU << ", Gamma_v "
            << r.boundaryEdgesV << " in " << r.boundaryChains << " chain(s)";
        if (r.ambiguousBoundaryEdges > 0) oss << " (" << r.ambiguousBoundaryEdges << " near-tied)";
        oss << ", " << formatMs(ms);
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[Labels] features: " << r.featureEdges << " edge(s) in " << r.featureChains
            << " chain(s); Gamma_topo: " << r.topoPaths << " path(s) from " << r.separatrices << " separatrix/-ces ("
            << r.separatricesToCone << " to a cone, " << r.separatricesCapped << " unresolved)";
        console_.log(oss.str());
    }
    {
        // The two kinds of constraint that are easy to leave out, counted, so that
        // turning either of them off in the dialog shows in the log rather than only
        // in the layout two stages later.
        std::ostringstream oss;
        oss << "[Labels] of those paths, " << r.topoSelfReturns
            << " return to the cone they left (Q5's \"possibly identical\" case, Fig. 9) and " << r.topoExtraPerPair
            << " are a second curve between a pair already joined; near-miss tolerance " << std::fixed
            << std::setprecision(3) << nearMissTolerance()
            << " of the mean cone spacing = " << std::scientific << std::setprecision(2) << r.seedSnapTolerance
            << " in image units, searched over " << r.seedSnapRings << " ring(s)";
        console_.log(oss.str());
    }
    if (r.interfaceCorners > 0 || r.featureChainsPropagated > 0) {
        // What Stage 6 will be holding the interfaces to. The corrected count is the
        // one worth watching: a chain the flux of psi_0 would have labelled the other
        // way is one where the node quantisation and the map disagree, and E3 alone
        // would have taken the map's word for it.
        std::ostringstream oss;
        oss << "[Labels] interfaces: " << r.featureChainsPropagated << " chain(s) labelled from the node quantisation ("
            << r.featureLabelsCorrected << " against what their flux said), " << r.interfaceCorners
            << " sector(s) handed to E6";
        if (r.interfaceCornersSpanningCut > 0) {
            oss << ", " << r.interfaceCornersSpanningCut
                << " dropped where the cutting graph runs through the sector";
        }
        console_.log(oss.str());
    }
    for (const std::string &m : r.messages) console_.log("[Labels] " + m);
}

// Stage 6: the penalty continuation on the layout-inducing energies, Eq. (13).
bool PipelineMode::solveLayout() {
    try {
        layout_.emplace(*immersion_, *labels_, layoutOptions());
        layout_->run();
    } catch (const std::exception &e) {
        layout_.reset();
        block("Layout", std::string("FAILED: ") + e.what());
        return false;
    }
    layoutMap_    = layout_->getUV();
    layoutLabels_ = labels_;
    return true;
}

// ── Stage 7, Sec. 4 ──────────────────────────────────────────────────────────
//
// The separatrices are what Q5 is actually about -- every integral curve of Psi out
// of a cone is finite -- and Stage 6 can only assert that through the residual of
// E5, which is a statement about the Gamma_topo paths Stage 5 happened to seed. This
// traces every curve there is and reads the property off all of them.
//
// It runs on Psi rather than on psi_0 even when the continuation fell short, and it
// is worth running then: a curve that reaches the step cap names the pair of cones
// whose connectivity constraint is missing, which is the diagnosis Sec. 3.3 asks for
// when the layout is not yet a layout.
void PipelineMode::makeSeparatrices() {
    if (!layout_) return;
    unblock();
    const Stopwatch watch;

    MERIDIAN::RepairOptions repair;
    repair.passes      = connectivity_.repairPasses;
    repair.maxPerPass  = connectivity_.repairMaxPerPass;
    repair.gapLimit    = connectivity_.repairGapLimit;
    repair.lambdaBoost = connectivity_.repairLambdaBoost;
    repair.outerSteps  = connectivity_.repairOuterSteps;

    Separatrices::Options trace = connectivity_.trace;
    trace.nearMissWindow = connectivity_.repairGapLimit;
    // The nodes of the interface network emit as well as the cones -- but only the
    // ones with spare sector capacity. A node with a sector three quarters wide needs
    // two layout edges into it that no cone emits, and without them the region
    // outside the corner comes back as one face with five corners that Stage 9 cannot
    // fit and Stage 10 cannot mesh. A node with no spare sector (every quarter
    // already accounted for) has no ray to receive a curve, so it must not be a
    // termination target either -- the same rule Stage 5's own seeding uses
    // (Interfaces::emitterNodes()), shared here so Stage 5 and Stage 7 never disagree
    // about which nodes are live. The rays that would run *along* an interface are
    // suppressed by the tracer itself: the interface is already an arc of the layout.
    if (network()) {
        const std::vector<int> emitters = interfaces_->emitterNodes();
        trace.extraEmitters.insert(trace.extraEmitters.end(), emitters.begin(), emitters.end());
    }

    // "Stage 5: ..." and friends, under the names the log already has for those
    // stages.
    auto report = [this](const std::string &m) {
        static const char *const tags[3] = {"[Labels] ", "[Layout] ", "[Separatrices] "};
        const size_t colon = m.find(": ");
        if (colon == std::string::npos || m.size() < 7) {
            console_.log(m);
            return;
        }
        const int stage = m[6] - '5';
        console_.log((stage >= 0 && stage < 3 ? tags[stage] : "[MERIDIAN] ") + m.substr(colon + 2));
    };

    MERIDIAN::RepairResult result;
    try {
        result = MERIDIAN::traceAndRepair(*labels_, *layout_, trace, repair, report);
    } catch (const std::exception &e) {
        block("Stages 7-11 not run", e.what());
        return;
    }
    if (!result.separatrices) {
        block("Stages 7-11 not run", "the curves could not be traced");
        return;
    }
    separatrices_.emplace(std::move(*result.separatrices));
    const double ms = watch.ms();

    // The repair moves Psi, so a camera fitted to the map Stage 6 first returned is
    // fitted to the wrong one.
    fitRightHalf();

    const Separatrices::Report &r = separatrices_->getReport();
    {
        std::ostringstream oss;
        oss << "[Separatrices] " << r.emitted << " curve(s) from " << r.cones << " cone(s), the indices prescribe "
            << r.prescribed << " (4 - I interior, 1 - I on dS), " << formatMs(ms);
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[Separatrices] ends: " << r.endedAtCone << " at a cone, " << r.endedAtBoundary << " out through dS, "
            << r.cycled << " on a closed orbit, " << r.capped << " at the step cap";
        if (r.stuck > 0 || r.degenerate > 0) oss << ", " << r.stuck << " stuck, " << r.degenerate << " degenerate";
        oss << "; " << r.triangleSteps << " triangle crossing(s), " << r.seamCrossings << " seam crossing(s)";
        console_.log(oss.str());
    }
    {
        // The two numbers that say the tracing itself is sound, independently of
        // whether the layout is: how far a snap had to reach compared with the
        // tolerance it was allowed, and whether the pullback of each curve is
        // continuous where it crosses the cut, which is the only place a wrong
        // transition would show.
        std::ostringstream oss;
        oss << "[Separatrices] snap tolerance " << std::scientific << std::setprecision(2) << r.snapTolerance
            << " of the image, worst snap taken " << r.maxSnapGap << "; pullback continuity " << r.maxPullbackGap
            << " of the model";
        console_.log(oss.str());
    }
    if (result.passesTaken > 0 || result.constraintsAdded > 0 || result.rolledBack > 0) {
        {
            std::ostringstream oss;
            oss << "[Repair] " << result.passesTaken << " round(s) of Sec. 3.3's remedy added "
                << result.constraintsAdded
                << " connectivity constraint(s) and re-ran Stage 6 from the current phi; Gamma_topo now has "
                << labels_->getReport().topoPaths << " path(s)";
            if (result.rolledBack > 0) oss << " (" << result.rolledBack << " round taken back as worse)";
            console_.log(oss.str());
        }
        const LayoutEnergy::Report &er = layout_->getReport();
        std::ostringstream oss;
        oss << "[Repair] Q3 " << std::scientific << std::setprecision(2) << er.maxBoundaryResidual << ", Q4 "
            << er.maxSeamResidual << ", Q5 " << er.maxTopoResidual << ", det J >= " << std::fixed
            << std::setprecision(4) << er.minDetJ << "; Psi "
            << (er.valid ? "satisfies Q1-Q5 [PASS]" : "is not yet a layout [FAIL]");
        console_.log(oss.str());
    }
    if (r.nearMisses + r.grazes > 0) {
        // The thing the eye cannot pick out of the picture on its own. These are the
        // amber curves.
        std::ostringstream oss;
        oss << "[Separatrices] " << r.nearMisses << " unterminated and " << r.grazes
            << " boundary-bound curve(s) passed within " << std::scientific << std::setprecision(2) << r.nearMissWindow
            << " of the image extent of a cone without stopping at it -- each is a quadrilateral of poor aspect ratio "
               "(Remark 3.1). Press 'n' at the patches to re-open the connectivity dialog and try a wider near-miss "
               "window or more repair rounds";
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[Separatrices] Q5 "
            << (r.valid ? "holds on every curve traced [PASS]" : "not yet verified; see the ends above [FAIL]");
        console_.log(oss.str());
        std::cerr << "[Viewer] " << oss.str() << "\n";
    }
    console_.log("[Separatrices] left = the curves on the model (Fig. 9), right = the same "
                 "curves on Psi. Green ends at a cone, blue leaves through dS, amber grazed "
                 "a cone and went on, red ended nowhere");
}

// ── Stages 8 and 9, Secs. 4 and 5 ────────────────────────────────────────────
//
// The curves become a planar subdivision of S, and each arc of that subdivision
// becomes the one cubic B-spline both of its faces share.
//
// The two run together because the second is only meaningful on the first and neither
// is worth a picture of its own: Stage 9 moves the lines of Stage 8 by less than the
// width they are drawn at, which is the point -- the fit is a reconstruction of the
// layout, not a change to it. The numbers are where they differ, so both reports are
// printed in full.
void PipelineMode::makePatches() {
    if (!separatrices_) return;
    unblock();
    if (!arrange()) return;
    if (!retried_ && !seedTighter()) return;

    double ms = 0.0;
    if (!fitSplines(ms)) return;
    const SplineFit::Report &r = splines_->getReport();
    {
        std::ostringstream oss;
        oss << "[Patches] Stage 9: " << r.curves << " cubic B-spline(s) of " << r.controlPointsPerArc
            << " control points and " << r.patches << " bicubic patch(es) of " << r.controlPointsPerArc << "x"
            << r.controlPointsPerArc << ", " << formatMs(ms);
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[Patches] the fit is off the traced curves by at most " << std::scientific << std::setprecision(2)
            << r.maxDeviation << " of the model (rms " << r.rmsDeviation << ")";
        console_.log(oss.str());
    }
    {
        // The watertightness rule of Sec. 5, measured: an arc is fitted once and both
        // of its patches are handed the same control points, so the gap between the
        // two copies is zero exactly or the rule was broken.
        std::ostringstream oss;
        oss << "[Patches] shared control points apart by " << std::scientific << std::setprecision(3) << r.maxSeamGap
            << " over " << r.sharedArcs << " shared arc(s): "
            << (r.watertight ? "watertight [PASS]" : "not watertight [FAIL]");
        console_.log(oss.str());
    }
    if (r.foldedPatches > 0) {
        std::ostringstream oss;
        oss << "[Patches] " << r.foldedPatches
            << " patch(es) fold: the Coons blend of Sec. 5 is bilinear in its four sides and a layout face whose sides "
               "bow outwards has no such surface. More Bezier segments do not fix it";
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[Patches] Stage 9 " << (r.valid ? "validates [PASS]" : "does not validate [FAIL]");
        console_.log(oss.str());
        std::cerr << "[Viewer] " << oss.str() << "\n";
    }
    console_.log("[Patches] the blocks on the model: light blue is a patch side -- the fitted "
                 "spline where there is one, the traced arc where the fit was skipped -- and "
                 "green is a node of the arrangement");
}

// Why Stage 7 did not come back with something a layout can be read off, or empty:
// every curve it traced has to have terminated the way Q5 allows, and Psi to be still
// injective. Which of the two it was is said, because their remedies differ: curves
// that never closed are what the connectivity dialog can do something about, and a
// folded Psi is not.
//
// Stage 8's own validation is a different question -- it asks whether the partition is
// four-sided everywhere -- and it is allowed to fail and be reported. What is not
// allowed is to build the partition out of curves that never closed, or on a map that
// folded.
//
// LayoutEnergy::Report::valid is deliberately *not* the test, though it looks like the
// obvious one. It is Q1, Q2 and `constraintsMet`, and that last is the continuation's
// own residual on the Gamma_topo paths Stage 5 seeded -- a statement about how far E5
// got, not about the curves. Q5 itself is what Stage 7 measures, on every separatrix
// there is rather than on the seeded subset, and that is the verdict here. Requiring
// `valid` on top of it means a model whose residual stops just short has its
// arrangement, its splines and its mesh refused over a number that says nothing about
// whether the curves partition S: data/meshes/multimat/bubbles with its inclusions
// excised is exactly that, Q5 passing on all 200 traced curves with the E5 residual at
// 4e-6 against a tolerance of 1e-6, in a run TestMERIDIAN takes all the way to the
// templates.
//
// MERIDIAN::run says why in as many words at its own Stage 8: run it even when Stage 6
// fell short, because the arrangement is where the failure becomes a *place* -- this
// face has three corners, that cone is one arc short -- rather than a residual. Q2
// likewise: cone angles a little off make some sectors something other than quarters,
// which Stage 8 counts and reports face by face. The one thing that cannot be allowed
// is what this still refuses: curves that never closed, and a Psi that folded, on which
// an arrangement is not a partition of anything.
std::string PipelineMode::traceRefused() const {
    const Separatrices::Report &r = separatrices_->getReport();
    // None at all is not a failure by itself: interfaces that cut the model into
    // rectangles leave no cone to trace from (data/meshes/multimat/tartan). Where the
    // cones prescribe some and none came out, Q5 has failed.
    if (r.emitted == 0 && r.prescribed > 0) return "Stage 7 emitted no separatrices";
    if (!r.valid)
        return "Q5 failed on the curves Stage 7 traced, so they do not partition S -- "
               "press 'n' to re-open the connectivity dialog and trace again";
    if (!layout_->getReport().injective)
        return "Psi folded (" + std::to_string(layout_->getReport().invertedTriangles) +
               " inverted triangle(s)), and an arrangement of curves on a map that is "
               "not injective is not a partition";
    return {};
}

// Stage 8 on the curves there are.
bool PipelineMode::arrange() {
    // Refusing rather than drawing a partition that is not one.
    if (const std::string why = traceRefused(); !why.empty()) {
        block("Stage 8 not built", why);
        return false;
    }

    // Built, but on a layout that fell short: said here rather than left to be
    // inferred from Stage 8's own counts, because the picture that follows looks
    // exactly like one from a layout that did not.
    if (const LayoutEnergy::Report &r = layout_->getReport(); !r.constraintsMet || !r.anglesHeld) {
        std::ostringstream oss;
        oss << "[Patches] built on a layout Stage 6 did not close out -- " << std::scientific << std::setprecision(2);
        if (!r.constraintsMet) oss << "the E5 residual stopped at " << r.maxTopoResidual << " of the image extent";
        if (!r.constraintsMet && !r.anglesHeld) oss << ", and ";
        if (!r.anglesHeld) oss << "a cone is " << r.maxConeAngleResidual << " rad off the angle Stage 1 prescribed";
        oss << ". Every curve Stage 7 traced still satisfies Q5, so the partition is there to look at; where it went "
               "wrong is a face with the wrong number of corners below, not a residual";
        console_.log(oss.str());
    }

    const Stopwatch watch;
    try {
        arrangement_.emplace(*separatrices_, *labels_);
    } catch (const std::exception &e) {
        arrangement_.reset();
        block("Stage 8 failed", e.what());
        return false;
    }

    const Arrangement::Report &r = arrangement_->getReport();
    {
        std::ostringstream oss;
        oss << "[Patches] Stage 8: " << r.nodes << " node(s) (" << r.coneNodes << " cone, " << r.crossingNodes
            << " crossing, " << r.boundaryHitNodes << " on dS, " << r.boundaryCornerNodes << " corner) and " << r.arcs
            << " arc(s) (" << r.separatrixArcs << " traced, " << r.boundaryArcs << " of dS), " << watch.text();
        console_.log(oss.str());
    }
    if (r.interfaceArcs > 0 || r.interfaceNodes > 0) {
        // mixedPatches is the property the whole multi-material path exists to
        // produce, so it is reported whether it is zero or not: a patch whose interior
        // is not all one material is one every element of which will straddle the
        // interface.
        std::ostringstream oss;
        oss << "[Patches] interfaces: " << r.interfaceArcs << " arc(s) and " << r.interfaceNodes
            << " node(s) of the network in the arrangement, " << r.interfaceHitNodes
            << " separatrix/-ces landed on one; " << r.mixedPatches << " patch(es) of mixed material "
            << (r.mixedPatches == 0 ? "[PASS]" : "[FAIL]");
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[Patches] " << r.patches << " patch(es), " << r.quads << " with four corners, " << r.simpleQuads
            << " with one arc per side; they cover " << std::fixed << std::setprecision(6) << r.areaCoverage
            << " of S";
        console_.log(oss.str());
    }
    if (r.tJunctions > 0 || r.wrongCornerFaces > 0 || r.coneValenceErrors > 0 || r.danglingArcs > 0 ||
        r.unsharedArcs > 0) {
        std::ostringstream oss;
        oss << "[Patches] Sec. 4's validation: " << r.tJunctions << " T-junction(s), " << r.wrongCornerFaces
            << " face(s) without four corners, " << r.coneValenceErrors << " cone(s) of the wrong valence, "
            << r.danglingArcs << " dangling arc(s), " << r.unsharedArcs
            << " unshared arc(s) -- the quantisation of Stage 6 has not finished on this model";
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[Patches] Stage 8 " << (r.valid ? "validates [PASS]" : "does not validate [FAIL]");
        console_.log(oss.str());
        std::cerr << "[Viewer] " << oss.str() << "\n";
    }
    return true;
}

// The one number that decides whether the model comes out meshed: the area of S in
// faces Stage 10 has no grid for. MERIDIAN::run answers it by seeding Gamma_topo again,
// tighter, and keeping whichever attempt leaves less. The same retry is run here, once --
// a tolerance that over-seeds is not recoverable by the repair loop, which can only add
// constraints, and a tighter one is, which is why it runs downward. What is not done
// here is to keep the first attempt: Stage 8 holds pointers into Stages 5 to 7 and
// putting those back would mean holding two of each, so the second is reported against
// the first and 'n' is the way back.
//
// False when the second attempt did not get as far as an arrangement.
bool PipelineMode::seedTighter() {
    const double before  = MERIDIAN::unmeshableFraction(*arrangement_);
    const double loose   = nearMissTolerance();
    const double tighter = MERIDIAN::Options().topoNearMissRetry;
    if (!(before > 0.0) || !(tighter > 0.0) || loose <= tighter) return true;
    retried_ = true;
    {
        std::ostringstream oss;
        oss << "[Patches] " << std::fixed << std::setprecision(2) << 100.0 * before
            << "% of S is in faces Stage 10 has no grid for. Seeding Gamma_topo again at " << std::setprecision(3)
            << tighter << " and tracing from there";
        console_.log(oss.str());
        std::cerr << "[Viewer] " << oss.str() << "\n";
    }
    // For this run alone. In the settings it would be where every later one starts, on any
    // model and by either pipeline, and none of them would try the looser one first.
    tightened_ = tighter;
    rerunConnectivity();
    if (!separatrices_ || !arrange()) return false;

    const double after = MERIDIAN::unmeshableFraction(*arrangement_);
    std::ostringstream oss;
    oss << "[Patches] re-seeded: " << std::fixed << std::setprecision(2) << 100.0 * before
        << "% of S had no grid at a near-miss tolerance of " << std::setprecision(3) << loose << ", "
        << std::setprecision(2) << 100.0 * after << "% at " << std::setprecision(3) << tighter;
    // More by what the two percentages can show, and not by the last bit of a sum.
    if (after - before > 5e-5) {
        oss << " -- the retry left more of S uncovered, so press 'n' and set the tolerance back to " << loose;
    }
    console_.log(oss.str());
    return true;
}

// Stages 5 to 7 again from the immersion already computed, at whatever the connectivity
// dialog was last left at.
//
// Stage 4 is not repeated: psi_0 comes from what is before the dialog, and nothing in it
// touches that. What is repeated is the labelling, the continuation and the tracing --
// which is the expensive part, and the point: how near a separatrix has to pass a cone
// before the pair is said to be connected is a judgement about the model, and the only
// way to settle one is to try a number and look.
void PipelineMode::rerunConnectivity() {
    unblock();
    smoothMesh_.reset();
    diskFill_.reset();
    quadMesh_.reset();
    blocks_.reset();
    splines_.reset();
    arrangement_.reset();
    separatrices_.reset();
    layoutLabels_.reset();
    layoutMap_.clear();
    layout_.reset();
    labels_.reset();

    const Stopwatch watch;
    if (!labelSubdomains()) return;
    {
        const SubdomainLabels::Report &r = labels_->getReport();
        std::ostringstream oss;
        oss << "[Labels] Gamma_topo re-seeded: " << r.topoPaths << " path(s) (" << r.topoSelfReturns
            << " back to their own cone, " << r.topoExtraPerPair
            << " a second curve of a pair) at a near-miss tolerance of " << std::fixed << std::setprecision(3)
            << nearMissTolerance() << " of the mean cone spacing";
        console_.log(oss.str());
    }
    if (!solveLayout()) return;
    {
        const LayoutEnergy::Report &r = layout_->getReport();
        std::ostringstream oss;
        oss << "[Layout] re-run: " << r.outerSteps << " outer step(s), Q3 " << std::scientific << std::setprecision(2)
            << r.maxBoundaryResidual << ", Q4 " << r.maxSeamResidual << ", Q5 " << r.maxTopoResidual << "; Psi "
            << (r.valid ? "satisfies Q1-Q5 [PASS]" : "is not yet a layout [FAIL]") << ", " << watch.text();
        console_.log(oss.str());
    }
    makeSeparatrices();
}

// Stage 9 on the arrangement, and the blocks of the two together: each side the fitted
// spline where there is one and the traced arc where the fit failed.
bool PipelineMode::fitSplines(double &ms) {
    const Stopwatch watch;
    try {
        splines_.emplace(*arrangement_);
    } catch (const std::exception &e) {
        splines_.reset();
        block("Stage 9 failed", e.what());
    }
    ms = watch.ms();
    blocks_ = arrangement_->blockDecomposition(splines_ ? &*splines_ : nullptr, 16, info().name);
    return splines_.has_value();
}

// ── Stage 10, Sec. 5, and Stage 11 on top of it ──────────────────────────────

void PipelineMode::buildMesh() {
    diskFill_.reset();
    quadMesh_.reset();

    ::QuadMesh::Options o;
    o.targetEdgeLength = meshSettings_.target;
    o.minIntervals     = meshSettings_.minEdges;
    o.maxIntervals     = meshSettings_.maxEdges;
    o.useSplines       = meshSettings_.useSplines;
    o.collapseSpan     = meshSettings_.collapseSpan;
    // Stage 10's own selective smoothing, at the pipeline's setting. It is not Stage
    // 12: this is the Winslow pass QuadMesh runs on the blocks that fold, and both
    // pipelines read their scaled Jacobian off the mesh *after* it. Zeroing it here
    // would mean the element quality reported below, and the mesh Stage 12 is then
    // handed, are not the ones the pipelines' own drivers report.
    o.smoothingPasses      = TORSION::Options().quadSmoothingPasses;
    o.smoothingThreshold   = TORSION::Options().quadSmoothingThreshold;
    o.featuresOnTracedArcs = TORSION::Options().quadFeaturesOnTracedArcs;

    // Which arcs lie on each excised rim. Wanted here rather than at Stage 11 because
    // the interval assignment has to know: a rim with an odd number of edges cannot be
    // quadrangulated by any template at all, so the counts are chosen with that parity
    // constraint in them.
    std::vector<std::vector<int>> rims;
    if (!inclusions_.empty()) {
        rims = DiskTemplate::rimArcs(*arrangement_, inclusions_);
        for (const std::vector<int> &rim : rims)
            if (!rim.empty()) o.evenLoops.push_back(rim);
    }

    const Stopwatch watch;
    try {
        quadMesh_.emplace(*splines_, o);
    } catch (const std::exception &e) {
        quadMesh_.reset();
        block("Stage 10 failed", e.what());
        return;
    }

    const ::QuadMesh::Report &r = quadMesh_->getReport();
    {
        std::ostringstream oss;
        oss << "[Mesh] Stage 10: " << r.quads << " quad(s) on " << r.vertices << " vertices over " << r.blocks
            << " block(s), " << watch.text();
        console_.log(oss.str());
    }
    {
        // The assignment, and what it bought, read back off the finished mesh rather
        // than asserted: the chords are what was chosen, the edge lengths are what
        // came out.
        std::ostringstream oss;
        oss << "[Mesh] " << r.chords << " chord(s) over " << r.arcsAssigned << " arc(s), " << r.minIntervals << " to "
            << r.maxIntervals << " edges each (mean " << std::fixed << std::setprecision(2) << r.meanIntervals << ")";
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
        if (r.invertedQuads > 0) {
            oss << " -- " << r.invertedQuads << " element(s) fold";
            if (r.reflexCorners > 0)
                oss << " at " << r.reflexCorners
                    << " block corner(s) whose angle on the model is more than pi, which no grid can cover unreversed";
        }
        console_.log(oss.str());
    }
    if (r.unmeshedPatches > 0) {
        std::ostringstream oss;
        oss << "[Mesh] " << r.unmeshedPatches
            << " patch(es) not meshed -- Stage 8 did not close them as quadrilaterals of one arc a side; they are "
            << std::fixed << std::setprecision(4) << r.unmeshedArea << " of S and are left blank";
        console_.log(oss.str());
    }
    if (r.collapsedChords > 0) {
        std::ostringstream oss;
        oss << "[Mesh] " << r.collapsedChords << " chord(s) contracted, merging " << r.collapsedPatches
            << " face(s) -- " << std::fixed << std::setprecision(4) << r.collapsedArea
            << " of S -- into their neighbours on " << r.weldedVertices
            << " welded vertex/vertices. Those faces were thinner than the elements asked for, so no interval "
               "assignment could have covered them at the target size; the dialog's \"contract chords thinner than\" "
               "is what to turn off to see it";
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[Mesh] " << r.interiorEdges << " interior and " << r.boundaryEdges << " boundary edge(s), "
            << r.nonManifoldEdges << " used a third time, " << r.cracks << " crack(s): "
            << (r.conforming ? "conforming [PASS]" : "not conforming [FAIL]");
        console_.log(oss.str());
    }
    if (r.materials > 1) {
        std::ostringstream oss;
        oss << "[Mesh] materials: " << r.materials << " over " << r.interfaceEdges
            << " element edge(s) on an interface, " << r.mixedQuads << " element(s) straddling one "
            << (r.materialsPure ? "[PASS]" : "[FAIL]");
        if (r.unlocatedQuads > 0) oss << " (" << r.unlocatedQuads << " element(s) located off the triangulation)";
        console_.log(oss.str());
    }
    for (const std::string &m : r.messages) console_.log("[Mesh] " + m);
    {
        std::ostringstream oss;
        oss << "[Mesh] Stage 10 " << (r.valid ? "validates [PASS]" : "does not validate [FAIL]");
        console_.log(oss.str());
        std::cerr << "[Viewer] " << oss.str() << "\n";
    }
    if (!o.evenLoops.empty()) {
        std::ostringstream oss;
        oss << "[Mesh] rim parity: " << r.oddLoops << " of " << o.evenLoops.size() << " rim(s) came out odd, "
            << r.parityChordsMoved << " chord(s) moved by one edge to fix it, " << r.oddLoopsLeft << " left odd";
        console_.log(oss.str());
    }
    console_.log("[Mesh] transfinite grid, unsmoothed: grey is a mesh edge, blue a block "
                 "wall, red a folded element. Press 'e' to mesh again at another target");

    if (!rims.empty()) fillDisks(rims);
}

// Stage 11: the O-grid templates. Straight after Stage 10 and off the same rim arcs it
// was given, because the two are one decision: the fill exists only if the rim carries
// an even number of edges, and that is a property of the interval assignment.
void PipelineMode::fillDisks(const std::vector<std::vector<int>> &rims) {
    DiskTemplate::Options o;
    o.coreSquareness  = disks_.squareness;
    o.ringDepth       = disks_.ringDepth;
    o.smoothingPasses = disks_.smoothing;

    const Stopwatch watch;
    try {
        diskFill_.emplace(quadMesh_->vertices(), quadMesh_->quads(), quadMesh_->quadMaterials(),
                          DiskTemplate::rimVertexLoops(*arrangement_, *quadMesh_, rims), inclusions_, o);
    } catch (const std::exception &e) {
        diskFill_.reset();
        console_.log(std::string("[Disks] Stage 11 FAILED: ") + e.what());
        return;
    }

    const DiskTemplate::Report &r = diskFill_->getReport();
    {
        std::ostringstream oss;
        oss << "[Disks] Stage 11: " << r.filled << " of " << r.inclusions << " inclusion(s) templated -- " << r.blocks
            << " block(s), " << r.quads << " element(s), " << r.vertices << " new vertex/vertices, " << watch.text();
        console_.log(oss.str());
    }
    if (r.refusedOdd || r.refusedShort || r.refusedOpen) {
        std::ostringstream oss;
        oss << "[Disks] refused: " << r.refusedOdd << " rim(s) with an odd edge count, " << r.refusedShort
            << " too short to hold a ring and a core, " << r.refusedOpen
            << " Stage 10 did not close -- each is left as a hole";
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[Disks] merged mesh: " << r.mergedVertices << " vertices, " << r.mergedQuads
            << " quad(s); scaled Jacobian " << std::fixed << std::setprecision(4) << r.minScaledJacobian << " worst, "
            << r.meanScaledJacobian << " mean (" << r.templateMinScaledJacobian << " worst on the templates)";
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[Disks] " << r.interiorEdges << " interior and " << r.boundaryEdges << " boundary edge(s), "
            << r.nonManifoldEdges << " used a third time, " << r.cracks << " crack(s): "
            << (r.conforming ? "conforming [PASS]" : "not conforming [FAIL]");
        console_.log(oss.str());
    }
    for (const std::string &m : r.messages) console_.log("[Disks] " + m);
    {
        std::ostringstream oss;
        oss << "[Disks] Stage 11 " << (r.valid ? "validates [PASS]" : "does not validate [FAIL]");
        console_.log(oss.str());
        std::cerr << "[Viewer] " << oss.str() << "\n";
    }
}

// ── the right half of a divided window ───────────────────────────────────────

bool PipelineMode::haveRightHalf() const {
    return (phase_ == Phase::Layout || phase_ == Phase::Separatrices) && immersion_.has_value();
}

// The map on it. At the Layout stage it is Psi once the continuation has run and the
// map it started from before it -- or after it, on 'p', which is the only way to see
// what Stage 6 actually did. At the separatrices it is not a choice: the curves were
// marched over Psi, and drawing them over any other map would be drawing them over one
// they are not the integral curves of.
const std::vector<Point> &PipelineMode::mapShown() const {
    if (phase_ == Phase::Separatrices && layout_) return layout_->getUV();
    return showPsi0_ || layoutMap_.empty() ? psi0_ : layoutMap_;
}

std::string PipelineMode::rightHalfCaption() const {
    return std::string("parameter domain, ") + (&mapShown() == &psi0_ ? startMap() : "Psi");
}

void PipelineMode::rightHalfBounds(double &cx, double &cy, double &w, double &h) const {
    computeLayoutBounds(mapShown(), cx, cy, w, h);
}

void PipelineMode::fitRightHalf() {
    if (!haveRightHalf()) return;
    rightHalfBounds(uvView_.cx, uvView_.cy, uvView_.baseW, uvView_.baseH);
    uvView_.zoom = 1.0;
}

// A stage that makes a map fits the camera to it. But the window keeps one camera for
// every stage, and by the time a stage is looked at again there may be something else on
// its right half than what it was fitted to: 'p' and the regions change which map that
// is, and 'n' makes another one.
void PipelineMode::refitRightHalf() {
    if (!haveRightHalf()) return;
    std::array<double, 4> box{};
    rightHalfBounds(box[0], box[1], box[2], box[3]);
    const auto [last, first] = framed_.try_emplace(phase_, box);
    if (first || last->second == box) return;
    last->second = box;
    fitRightHalf();
}

// ── the pictures ─────────────────────────────────────────────────────────────

void PipelineMode::draw() {
    if (haveRightHalf()) {
        // A map is only readable against the thing it is a map of, so it gets half the
        // window and the model keeps the other.
        drawHalf(false, view_, [this] { drawLeftHalf(); });
        drawHalf(true, uvView_, [this] { drawRightHalf(); });
        return;
    }
    if (phase_ < Phase::Cones || !haveCones()) {
        drawFieldStage();
        return;
    }
    // At the patches and the meshes nothing of the model underneath is drawn at all --
    // not the wireframe, not dS, not the cones. The block decomposition is the whole
    // picture there: every patch side is already a curve of S drawn in full, and a
    // triangulation or a boundary loop under it is clutter that it was the point of the
    // stage to get past. It is worse at the mesh than at the patches, where the
    // quadrilaterals are near the size of the triangles beneath them and the two grids
    // read as one.
    //
    // Unless there is no decomposition to draw. A stage that refused has nothing of its
    // own, and dropping the model as well would turn that into an empty window. So the
    // model is kept whenever the picture that was to replace it is not there.
    if (meshShown()) drawMeshes();
    else if (blocksShown()) drawBlockDecomposition(*blocks_, 0.30 * avgEdge_, 3.0f);
    else drawModel();
    // Over the finished picture, and this is where it earns its place: an element or a
    // patch side that crosses one of these curves rather than running along it is
    // exactly the defect the whole multi-material path exists to prevent, and nothing
    // else in the picture shows it.
    if (phase_ >= Phase::Patches && showInterfaces_ && network())
        drawInterfaceNetwork(*interfaces_, 0.25 * avgEdge_, 2.0f);
    // The excised circles, until Stage 11 has put the O-grids back: after that the
    // elements are the picture and a circle over them says nothing the rim does not.
    if (!meshShown() || !diskFill_) drawInclusionCircles(inclusions_, 1.5f);
}

// The stages both pipelines start from: the interface network, which needs no field and
// is there from the first, the field whose holonomy Sec. 3.1 is about to turn into cone
// indices, and the interior singularities it already found.
void PipelineMode::drawFieldStage() const {
    if (showMaterialFill_ && network()) drawMaterialFill(*mesh_, kFillAlpha);
    drawMesh(*mesh_);
    if (showInterfaces_ && network())
        drawInterfaceNetwork(networkRead_ ? *networkRead_ : *interfaces_, 0.4 * avgEdge_, 3.0f);
    // Stage 0c's circles over the holes it left, so that the holes read as something
    // taken out on purpose rather than as a gap in the input.
    drawInclusionCircles(inclusions_, 1.5f);
    if (phase_ == Phase::CrossField && start_) {
        drawTriangleCrossField(*mesh_, *start_, scale_);
    } else if (phase_ > Phase::CrossField && field_.begun()) {
        drawTriangleCrossField(*mesh_, field_.field(), scale_);
        drawSingularities(*mesh_, field_.field(), 0.5 * avgEdge_);
    }
}

// The model at whichever stage is on screen: the mesh, or what the stage draws in its
// place, then the cutting graph once it exists, and the cones on top. Shared by every
// stage from the cones on and by the left half of a divided window, so that the cones
// stay in the same place and the same colours throughout.
void PipelineMode::drawModel() const {
    drawGround();
    // The cross field stays under the cones: the indices were read off its holonomy, and
    // a cone sitting where the field turns is the whole argument for putting one there.
    // It goes once the cutting graph arrives, which would otherwise be lost among the
    // arrows.
    if (phase_ == Phase::Cones) drawTriangleCrossField(*mesh_, field_.field(), scale_);
    drawFrames();
    if (phase_ >= Phase::Cut) drawCuts();
    drawBoundaryEdges(*mesh_);
    // The interface network over all of it and under the cones. It is an input rather
    // than a result, so it is drawn at every stage: what each of them is to be judged on
    // is whether its own picture still respects these curves.
    if (showInterfaces_ && network())
        drawInterfaceNetwork(*interfaces_, 0.4 * avgEdge_, colouredEdges() ? 2.0f : 3.0f);
    drawConeDisks();
}

// The material fill goes under the wireframe, so the edges the tags separate stay
// readable over it.
void PipelineMode::drawGround() const {
    if (showMaterialFill_ && network()) drawMaterialFill(*mesh_, kFillAlpha);
    drawMesh(*mesh_);
}

void PipelineMode::drawCuts() const {
    if (cut_) drawCuttingGraph(*cut_, colouredEdges() ? 2.0f : 3.5f);
}

void PipelineMode::drawConeDisks() const {
    if (cones_) drawCones(*mesh_, *cones_, 0.5 * avgEdge_);
}

std::vector<const ConeSingularities *> PipelineMode::conesShown() const {
    if (!cones_) return {};
    return {&*cones_};
}

// The pullback of the curves goes over the model they are a layout of -- the left half
// of Fig. 9. Barycentric coordinates are the same numbers in both worlds, so this is the
// same curve as on the right half and not a second trace of it.
void PipelineMode::drawLeftHalf() const {
    drawModel();
    if (phase_ == Phase::Separatrices && separatrices_)
        drawSeparatrices(*separatrices_, Separatrices::Space::Model, 0.35 * avgEdge_, 2.5f);
}

void PipelineMode::drawRightHalf() const {
    const bool psi = phase_ == Phase::Separatrices;
    const std::optional<SubdomainLabels> &labels = psi || !layoutLabels_ ? labels_ : layoutLabels_;
    drawMap(*immersion_, labels ? &*labels : nullptr, psi && separatrices_ ? &*separatrices_ : nullptr);
}

// The map, and the curves over it. On Psi every segment of these is axis-parallel --
// that is what being an integral curve of the map means -- and every gap in one is a
// seam crossing, where Q4 moves the image to the far bank of the cut while the pullback
// on the left walks straight on.
//
// The disks are sized by the image rather than by the mesh, so the cones stay visible on
// a finely triangulated model, and scaled by the zoom so they keep their size on screen.
void PipelineMode::drawMap(const Immersion &immersion, const SubdomainLabels *labels,
                           const Separatrices *curves) const {
    const double size = std::hypot(uvView_.baseW, uvView_.baseH) * uvView_.zoom;
    drawLayoutUV(immersion, labels, mapShown(), 0.010 * size);
    if (curves) drawSeparatrices(*curves, Separatrices::Space::Image, 0.007 * size, 2.5f);
}

// Whether the elements on screen are of more than one material. Not the same question as
// whether there is a network: with every inclusion taken out by Stage 0c the matrix has
// no interface left in it, and Stage 11 puts the other material back.
bool PipelineMode::meshHasMaterials() const {
    const std::vector<int> &of = phase_ == Phase::Smoothed && smoothMesh_ ? smoothMesh_->quadMatId
                                 : diskFill_                              ? diskFill_->quadMaterials()
                                                                          : quadMesh_->quadMaterials();
    return std::any_of(of.begin(), of.end(), [&](int material) { return material != of.front(); });
}

// Stage 10 draws its own block walls off the blocks it built, so the decomposition under
// it would only be a second, differently sourced copy of them. A face Stage 10 could not
// mesh has no wall here, which is the point: the blank is where the mesh is not.
//
// Where Stage 11 ran it is the merged mesh that is drawn, not Stage 10's: the templates
// are elements of that one mesh, and an inclusion the fill refused stays a hole here,
// which is exactly what the report says of it.
//
// Stage 12 is the same picture drawn by the same routine off the same block walls, with
// the nodes where TMOP left them: the two are meant to be comparable by flipping between
// them, and a second way of drawing would put its own differences into that comparison.
void PipelineMode::drawMeshes() const {
    const bool fill = showMaterialFill_ && meshHasMaterials();
    if (phase_ == Phase::Smoothed && smoothMesh_)
        drawQuadMesh(*smoothMesh_, &*quadMesh_, diskFill_ ? &*diskFill_ : nullptr, 1.0f, 2.5f, fill);
    else if (diskFill_)
        drawQuadMesh(*diskFill_, &*quadMesh_, 1.0f, 2.5f, fill);
    else
        drawQuadMesh(*quadMesh_, 1.0f, 2.5f, fill);
}

// ── what the window says about them ──────────────────────────────────────────

std::string PipelineMode::caption(bool rightHalf) const {
    if (!haveRightHalf()) return {};
    return rightHalf ? rightHalfCaption() : "model";
}

std::vector<Legend> PipelineMode::legends() const {
    using Mark = Legend::Mark;
    std::vector<Legend> keys;
    if (phase_ < Phase::Cones || !haveCones()) {
        if (phase_ >= Phase::Stepping && field_.begun()) keys.push_back(singularityLegend());
    } else if (meshShown()) {
        keys.push_back(quadMeshLegend(!meshHasMaterials()));
    } else if (blocksShown()) {
        // In drawBlockDecomposition()'s.
        keys.push_back({"blocks",
                        {{0.42f, 0.74f, 1.0f, "patch side", Mark::Line},
                         {0.15f, 0.88f, 0.30f, "node of the arrangement", Mark::Disk}}});
    } else {
        // In drawCuttingGraph()'s.
        if (phase_ >= Phase::Cut && haveCuts())
            keys.push_back({"cutting graph",
                            {{1.0f, 0.2f, 0.9f, "void arc, one per hole", Mark::Line},
                             {1.0f, 0.65f, 0.1f, "cone arc, one per interior cone", Mark::Line}}});
        groundLegends(keys);
        keys.push_back(coneLegend(conesShown()));
    }
    if (haveRightHalf()) rightHalfLegends(keys);
    // drawFieldStage()'s is the network as it was read.
    const bool asRead = (phase_ < Phase::Cones || !haveCones()) && networkRead_;
    if (showInterfaces_ && network()) keys.push_back(interfaceLegend(asRead ? *networkRead_ : *interfaces_));
    return keys;
}

void PipelineMode::groundLegends(std::vector<Legend> &keys) const {
    if (phase_ == Phase::Separatrices && separatrices_) keys.push_back(separatrixLegend({&*separatrices_}));
}

void PipelineMode::rightHalfLegends(std::vector<Legend> &keys) const {
    keys.push_back(mapLegend(labels_ ? &*labels_ : nullptr));
}

// In drawLayoutUV()'s colours. Before Stage 5 there is no labelling, and everything the
// cut left on the boundary of Omega is the one grey, the banks of the seams included.
Legend PipelineMode::mapLegend(const SubdomainLabels *labels) const {
    using Mark = Legend::Mark;
    Legend key;
    key.title     = "parameter domain";
    key.rightHalf = true;
    if (labels) {
        key.rows = {{0.35f, 0.55f, 0.95f, "Gamma_u, should be vertical", Mark::Line},
                    {0.20f, 0.85f, 0.40f, "Gamma_v, should be horizontal", Mark::Line}};
        if (!labels->featureChains().empty())
            key.rows.push_back({0.97f, 0.97f, 0.99f, "core of an interface", Mark::Line});
        key.rows.push_back({0.98f, 0.70f, 0.15f, "seam, one bank", Mark::Line});
        key.rows.push_back({0.90f, 0.25f, 0.90f, "seam, the other", Mark::Line});
    } else {
        key.rows = {{0.70f, 0.70f, 0.72f, "dS and the seams, not labelled yet", Mark::Line}};
    }
    key.rows.push_back({0.9f, 0.1f, 0.1f, "inverted triangle", Mark::Fill});
    return key;
}

// ── the commands ─────────────────────────────────────────────────────────────

std::string PipelineMode::nextLabel() const {
    const std::string label = MeshingMode::nextLabel();
    const bool asks = phase_ == Phase::Metric && asksConnectivity() && !connectivityAsked_;
    return asks && !label.empty() ? label + "…" : label;
}

std::vector<Action> PipelineMode::actions() {
    std::vector<Action> all = MeshingMode::actions();
    // Which pairs of cones are meant to be joined is a judgement about the model that
    // only trying a number settles. Also where the layout has failed on the numbers.
    if (connectivityAsked_ && (phase_ >= Phase::Patches || !blocked().empty()))
        all.push_back({Qt::Key_N, "Cone Connectivity…",
                       "Stages 5 to 7 again at other settings: which cones are to be joined, and how\n"
                       "hard the separatrices that missed one are pulled to it. The patches are built\n"
                       "again on what they trace, and a mesh that stood on them is gone.",
                       [this] {
                           if (!askConnectivity()) return;
                           reconnect_ = true;
                           rewind(std::min(phase_, Phase::Patches), Phase::Layout);
                       }});
    if (phase_ == Phase::Layout && haveRightHalf() && haveLayoutMap())
        all.push_back(toggle(Qt::Key_P, std::string("Show ") + startMap(), showPsi0_,
                             "The map Stage 6 started from in place of Psi, the one it ended on.\n"
                             "What the continuation did is the difference between the two."));
    if (network()) all.push_back(interfaceToggle());
    // Nothing of the model is under the blocks, and a coloured ground has no room for the
    // fill.
    if (meshShown() ? meshHasMaterials() : network() && !blocksShown() && wireframe())
        all.push_back(materialToggle());
    return all;
}

} // namespace viewer
