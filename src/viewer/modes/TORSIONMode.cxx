// TORSIONMode.cxx -- TORSION: the same layout as MERIDIAN's, from a map that the cross
// field is integrated to instead of one unfolded from a Ricci flow's metric
// (docs/cf_flow_pipeline.md).
//
// The two stages that are this pipeline's own; PipelineMode.hxx has the other ten:
//
//   Flow       Stage 3F, Sec. 5: the field combed to one branch over Omega, drawn as the
//              frame J*_t it defines on every triangle, coloured by the integer a_f the
//              comb assigned. The picture is the thing the stage is judged on -- a_f
//              constant over a patch and stepping only across an arc of G is what "one
//              branch over a disk" looks like, and a step anywhere else is the combing
//              defect the report counts.
//
//   Metric     Stages 4F and 4R, Secs. 6 and 7.2: psi_0 itself. The integration produces a
//              map straight away rather than a metric, so the right half of the window is
//              that map, one stage earlier than MERIDIAN has one, and what it is judged on
//              is not what it looks like but whether it inverted anything. Red triangles
//              there are the whole cost of substituting an integration for a flow. 'p'
//              puts the least-squares map in place of the untangled one, which is the only
//              way to see what Stage 4R did.
//
// ### One material region at a time
//
// On a model of more than one material the pipeline goes another way by default
// (MaterialLayout, Sec. 15): every material region is laid out by Stages 1 to 8 on its own,
// the layouts are matched across the interfaces, and they are glued into the one
// arrangement Stages 9 to 11 take as they take any other. That is one computation, at the
// cone stage, and the stages after it show what it produced -- each region's cones, cuts
// and frames on the model, one region's psi_0 and Psi on the right, every region's
// separatrices with the layout vertices the matching joined -- up to the patches, where
// Stage 9 is fitted to the glued arrangement exactly as it is to a traced one.
//
// 'w' chooses between the two routes, before the cone stage.

#include <cmath>
#include <exception>
#include <iomanip>
#include <iostream>
#include <memory>
#include <optional>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "TORSION/ConeMetric.hxx"
#include "TORSION/FieldFrames.hxx"
#include "TORSION/MaterialLayout.hxx"
#include "TORSION/TORSION.hxx"
#include "viewer/Render.hxx"
#include "viewer/modes/PipelineMode.hxx"

namespace viewer {
namespace {

// Which route a multi-material model takes; the pipeline's own choice to begin with.
struct TORSIONSettings {
    bool perMaterial = TORSION::Options().perMaterial;
};

// A layout vertex the matching put on an interface, as the picture and its key have it.
const Legend::Row kMatched{0.15f, 0.65f, 0.25f, "shared by both regions", Legend::Mark::Disk};
const Legend::Row kSingle{0.95f, 0.1f, 0.1f, "left single, a T-junction", Legend::Mark::Disk};

class TORSIONMode : public PipelineMode {
public:
    using PipelineMode::PipelineMode;

    std::string stageName(int s) const override;
    std::vector<Action> actions() override;
    std::string runName() const override { return info().name + (network() && !perMaterial() ? " (whole model)" : ""); }

protected:
    DualMBOSolve::Levels fieldLevels() const override { return DualMBOSolve::Levels::TauContinuation; }
    const char *startMap() const override { return "psi_0"; }
    LayoutEnergy::Options layoutOptions() const override;
    bool asksConnectivity() const override { return !perMaterial(); }

    // Per material everything up to Stage 8 is the first of these, and the others have
    // nothing left to make.
    void makeCones() override { perMaterial() ? layOutRegions() : PipelineMode::makeCones(); }
    void makeCut() override { if (!perMaterial()) PipelineMode::makeCut(); }
    void makeFlow() override { if (!perMaterial()) combField(); }
    void makeMetric() override { if (!perMaterial()) integrateField(); }
    void makeLayout() override { if (!perMaterial()) PipelineMode::makeLayout(); }
    void makeSeparatrices() override { if (!perMaterial()) PipelineMode::makeSeparatrices(); }
    void makePatches() override { perMaterial() ? fitGlued() : PipelineMode::makePatches(); }
    bool immerse() override;
    void dropAfterField() override;

    bool haveCones() const override { return regions_ || PipelineMode::haveCones(); }
    bool haveCuts() const override { return regions_ || PipelineMode::haveCuts(); }
    void drawFrames() const override;
    void drawCuts() const override;
    void drawConeDisks() const override;
    std::vector<const ConeSingularities *> conesShown() const override;
    void groundLegends(std::vector<Legend> &keys) const override;

    bool haveRightHalf() const override;
    bool haveLayoutMap() const override;
    const std::vector<Point> &mapShown() const override;
    std::string rightHalfCaption() const override;
    void drawLeftHalf() const override;
    void drawRightHalf() const override;
    void rightHalfLegends(std::vector<Legend> &keys) const override;

private:
    // Whether this model is laid out a region at a time: the switch, and more than one
    // material to do it over.
    bool perMaterial() const { return settings_.perMaterial && network(); }
    bool mapStage() const { return phase_ >= Phase::Metric && phase_ <= Phase::Separatrices; }

    void combField();
    void integrateField();
    void layOutRegions();
    void fitGlued();

    // The region on the right half, when it got as far as a map.
    const MaterialLayout::Region &region() const { return regions_->getRegions()[regionShown_]; }
    const TORSION *regionLayout() const {
        const TORSION *t = regions_ ? region().layout.get() : nullptr;
        return t && t->hasImmersion() ? t : nullptr;
    }
    void stepRegion(int step);
    void drawStations() const;

    TORSIONSettings &settings_ = ws_.settings<TORSIONSettings>();

    // Sec. 4's flat cone metric: the conformal factor the frames are scaled by, and the
    // reference E1 is measured against.
    std::optional<ConeMetric>  coneMetric_;
    std::optional<FieldFrames> frames_;
    // An Immersion over a throwaway map, built only for the arcs of G, their (e+, e-)
    // pairing and their quarter turns -- all three come off ConeCut and the frames rather
    // than off the map -- which are what the integration's constraint rows are written
    // against.
    std::optional<Immersion> scaffold_;
    // psi_0 as the least-squares solve returned it, kept beside the map that survived
    // Stage 4R so that what the substitution actually cost is on screen rather than only in
    // the report.
    std::vector<Point> integratedMap_;
    bool showIntegrated_ = false;

    // The regions, each a TORSION of its own, and the matching between them.
    std::unique_ptr<MaterialLayout> regions_;
    int regionShown_ = 0;
};

std::string TORSIONMode::stageName(int s) const {
    if (perMaterial()) {
        switch (static_cast<Phase>(s)) {
            case Phase::Cones:        return "cone singularities, one material region at a time (Sec. 15)";
            case Phase::Cut:          return "cutting graphs, one per region";
            case Phase::Flow:         return "combed field and matchings, per region";
            case Phase::Metric:       return "psi_0 per region (Stages 4F, 4R)";
            case Phase::Layout:       return "layout Psi per region, matched across the interfaces";
            case Phase::Separatrices: return "separatrices per region, and where they were matched";
            case Phase::Patches:      return "the glued arrangement and its splines (Secs. 4, 5, 15)";
            default:                  break;
        }
    }
    return PipelineMode::stageName(s);
}

void TORSIONMode::dropAfterField() {
    regions_.reset();
    regionShown_ = 0;
    scaffold_.reset();
    frames_.reset();
    coneMetric_.reset();
    integratedMap_.clear();
    showIntegrated_ = false;
    PipelineMode::dropAfterField();
}

// ── Stage 3F, Sec. 5: the combed field ───────────────────────────────────────
//
// What the flow does in MERIDIAN, by other means: turning the field into the structure the
// layout will have. DualMBO stores u_k[t] = exp(4 i theta_t) in the global frame, so on a
// planar model parallel transport is identically zero, the matching across an interior edge
// is the integer p_fg the two representatives differ by, and combing is a BFS over the faces
// of Omega carrying an integer a_f.
//
// What it produces that nothing downstream can do without is the branch: the quarter turn
// across each arc of G is read off the frames either side of it, which is what makes C2 hold
// by construction instead of by a fit and a rounding.
void TORSIONMode::combField() {
    if (!cut_) return;
    const TORSION::Options defaults;

    // Sec. 4, and C4. A frame of (1/h) R(-theta) asks the map to be an isometry of the model
    // everywhere and so is not integrable at a cone whatever the field does; the conformal
    // factor of the flat cone metric is what it is missing, and the same u is the reference
    // metric Stage 6 needs. One Newton solve answers both.
    try {
        coneMetric_.emplace(*mesh_, *cones_, ConeMetric::Options());
        const ConeMetric::Report &r = coneMetric_->getReport();
        std::ostringstream oss;
        oss << "[Frames] Sec. 4 cone metric: ||K - Kbar||_inf " << std::scientific << std::setprecision(2)
            << r.initialError << " -> " << r.finalError << " rad in " << r.newtonIterations
            << " Newton step(s), exp(u) in [" << std::fixed << std::setprecision(3) << r.minScale << ", " << r.maxScale
            << "], " << r.nonRealisable << " face(s) not realisable " << (r.solved ? "[PASS]" : "[FAIL]");
        console_.log(oss.str());
        for (const std::string &m : r.messages) console_.log("[Frames] " + m);
        if (!r.solved) coneMetric_.reset();
    } catch (const std::exception &e) {
        coneMetric_.reset();
        console_.log(std::string("[Frames] cone metric FAILED: ") + e.what());
    }

    FieldFrames::Options o;
    o.referenceIndex = fieldIndex_;
    if (coneMetric_) {
        o.sizing = coneMetric_->sizingField(defaults.targetEdge);
        o.metricLengths = coneMetric_->edgeLengths();
        if (defaults.targetEdge > 0.0) {
            for (double &l : o.metricLengths) l /= defaults.targetEdge;
        }
    }
    const Stopwatch watch;
    try {
        // The interfaces go in for Sec. 6.4's alignment: an interface branch is a curve of
        // the layout in exactly the way a chain of dS is, and the field is pinned tangent to
        // it in the same way.
        frames_.emplace(field_.field(), *cut_, *cones_, o, anyNetwork());
    } catch (const std::exception &e) {
        frames_.reset();
        block("Frames", std::string("FAILED: ") + e.what());
        return;
    }

    const FieldFrames::Report &r = frames_->getReport();
    {
        std::ostringstream oss;
        oss << "[Frames] combed " << r.combedFaces << "/" << r.faces << " face(s) of Omega from face " << r.seedFace
            << " (" << r.unreachedFaces << " unreached), " << r.combingDefects << " loop defect(s) "
            << (r.combingDefects == 0 ? "[PASS]" : "[FAIL]") << ", " << watch.text();
        console_.log(oss.str());
        std::cerr << "[Viewer] " << oss.str() << "\n";
    }
    {
        // The roughness of the field, which is what predicts where Stage 4F will invert
        // triangles: delta is the field's own variation across a dual edge once the quarter
        // turn is taken out, and it is bounded by pi/4 by construction, so a value near it
        // is a face where the two representatives were nearly a coin toss apart.
        std::ostringstream oss;
        oss << "[Frames] worst |delta| across a dual edge " << std::fixed << std::setprecision(3) << r.maxFrameJump
            << " rad of the pi/4 = 0.785 the matching leaves; this is where Stage 4F's flips will be";
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[Frames] Sec. 5.1: I from the matchings agrees with the field at all but " << r.indexMismatches
            << " interior vertex/-ices " << (r.indexMismatches == 0 ? "[PASS]" : "[FAIL]") << "; sum I = "
            << r.indexSum << " against 4 chi = " << r.indexTarget << " " << (r.admissible ? "[PASS]" : "[FAIL]");
        if (r.highIndexCones > 0) oss << ", " << r.highIndexCones << " with |I| > 2";
        console_.log(oss.str());
    }
    if (r.boundaryTurnMismatches > 0) {
        // The one place a field-integrated layout is asked for two different things at one
        // point, and it is not a bug in anything here: MERIDIAN gives Stage 6 a geodesic
        // boundary because Stage 1 prescribes zero curvature at every non-cone boundary
        // vertex and the flow drives it there. The field has no such stage -- it follows a
        // curving boundary and quantises it into a staircase -- so every step of that
        // staircase away from a cone is a corner the arrangement will find and Q2 will
        // report. It is why the two routes' arrangements differ.
        std::ostringstream oss;
        oss << "[Frames] the frame turns at " << r.boundaryTurns << " vertex/-ices of dS, " << r.boundaryTurnMismatches
            << " of them disagreeing with the cone set (worst at vertex " << r.worstBoundaryTurnVertex
            << ", rounding residual " << std::fixed << std::setprecision(3) << r.maxBoundaryTurnResidual
            << " rad) -- these are the corners Q2 will find at vertices Stage 1 called regular";
        console_.log(oss.str());
    }
    if (r.leftHandedFrames > 0 || r.sizingFallbacks > 0) {
        std::ostringstream oss;
        oss << "[Frames] " << r.leftHandedFrames << " frame(s) with det J* <= 0 and " << r.sizingFallbacks
            << " face(s) whose h_t was not positive -- both make Stage 6's flip cap meaningless where they occur";
        console_.log(oss.str());
    }
    for (const std::string &m : r.messages) console_.log("[Frames] " + m);

    console_.log(std::string("[Frames] the branch ") +
                 (r.valid ? "is single valued over Omega [PASS]" : "is not single valued over Omega [FAIL]") +
                 "; colour = a_f, and a step in a_f anywhere but across an arc of G is a "
                 "leak in the comb");
}

// ── Stages 4F, 4R and 4, Secs. 6, 7.2 and 6.2: psi_0 ─────────────────────────
//
// One sparse saddle solve, and when it inverted something, a whole continuation after it:
// TORSION::buildPsi0(), which is what the pipeline itself runs -- Sec. 6.4's attempts at the
// alignment, Sec. 7.2a-c's ladder, the Tutte pass behind it and Sec. 7.2b's pull back onto
// the alignment.
void TORSIONMode::integrateField() {
    if (!frames_) return;
    if (const FieldFrames::Report &r = frames_->getReport(); r.unreachedFaces > 0 || r.combingDefects > 0) {
        block("psi_0", "stopping before the integration: the branch of the field over "
                       "Omega is not single valued, so the seam transitions it would be "
                       "constrained by are not defined");
        return;
    }

    // It is handed Omega's own coordinates as a placeholder map, which nothing read from it
    // depends on.
    try {
        scaffold_.emplace(*cut_, *cones_, cut_->getCutMesh().vertices, frames_->fieldEdgeLengths(),
                          frames_->combedAngle());
    } catch (const std::exception &e) {
        scaffold_.reset();
        block("psi_0", std::string("could not build the seam pairing: ") + e.what());
        return;
    }

    const Stopwatch watch;
    TORSION::Status status;
    TORSION::Psi0 built;
    bool found = false;
    try {
        found = TORSION::buildPsi0(TORSION::MapStage{*mesh_, *cut_, *cones_, *frames_, *scaffold_, anyNetwork(),
                                                     coneMetric_ ? &*coneMetric_ : nullptr},
                                   TORSION::Options(), status, built);
    } catch (const std::exception &e) {
        block("psi_0", std::string("FAILED: ") + e.what());
        return;
    }
    if (!built.integration) {
        block("psi_0", "the integration could not be built");
        return;
    }

    const FieldIntegration::Report &r = built.integration->getReport();
    {
        std::ostringstream oss;
        oss << "[psi_0] Stages 4F and 4R: " << r.constraintRows << " constraint row(s) over " << r.seamPairs
            << " seam pair(s), " << (r.solvedWithLDLT ? "LDL^T" : "LU fallback") << ", seam " << std::scientific
            << std::setprecision(2) << r.maxSeamResidual << " of the extent, " << watch.text();
        console_.log(oss.str());
        std::cerr << "[Viewer] " << oss.str() << "\n";
    }
    if (!r.solved) {
        block("psi_0", "the field could not be integrated on Omega");
        return;
    }
    {
        // The non-integrability, which is the thing being measured here. A discrete cross
        // field generically has curl X != 0, so the closest map in L^2 inverts triangles;
        // where the per-face fit residual is large is where they are.
        std::ostringstream oss;
        oss << "[psi_0] fit residual mean " << std::fixed << std::setprecision(4) << r.meanFitResidual << ", worst "
            << r.maxFitResidual << " at face " << r.worstFitFace
            << " (0 = the field realised exactly, 1 = a gradient the size of the target pointing the wrong way)";
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[psi_0] the solve kept inverted " << r.flippedFaces << " face(s), " << std::fixed
            << std::setprecision(2) << (r.totalArea > 0.0 ? 100.0 * r.flippedArea / r.totalArea : 0.0)
            << "% of the area, " << r.flipsAdjacentToCone << " of them in the one ring of a cone; nearest flip "
            << std::scientific << std::setprecision(2) << r.nearestFlipToCone << " of the diagonal from one";
        console_.log(oss.str());
    }
    for (const std::string &m : status.messages) {
        if (m.rfind("Stage 4F: ", 0) == 0) console_.log("[psi_0] " + m.substr(10));
        else if (m.rfind("Stage 4R: ", 0) == 0) console_.log("[Untangle] " + m.substr(10));
    }
    integratedMap_ = std::move(built.integratedMap);
    if (!found || built.psi0.empty()) {
        block("psi_0", "Stage 4R left no map to hand on");
        return;
    }

    // Stage 4, the immersion both routes end at.
    try {
        immersion_.emplace(*cut_, *cones_, built.psi0, frames_->fieldEdgeLengths(), frames_->combedAngle());
    } catch (const std::exception &e) {
        immersion_.reset();
        block("psi_0", std::string("Stage 4 could not accept psi_0: ") + e.what());
        return;
    }
    psi0_ = immersion_->getUV();
    fitRightHalf();

    const Immersion::Report &ir = immersion_->getReport();
    {
        std::ostringstream oss;
        oss << "[psi_0] " << ir.arcs << " arc(s), " << ir.seamEdgePairs << " seam pair(s), " << ir.frameKConflicts
            << " arc(s) whose frames disagree about their own quarter turn "
            << (ir.frameKConflicts == 0 ? "[PASS]" : "[FAIL]");
        console_.log(oss.str());
    }
    {
        // Q4 read as a check rather than as a rounding, which is what the field route buys:
        // k came off the matchings, so this number is how far the geometry disagrees with
        // them instead of how much it had to be snapped.
        std::ostringstream oss;
        oss << "[psi_0] Q4 the geometry is " << std::scientific << std::setprecision(2) << ir.maxSnapError
            << " rad from the quarter turns the matchings prescribe; the field metric is realised to "
            << ir.maxMetricResidual << " relative, which is the non-integrability per edge and not an error";
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[psi_0] Q1 " << (ir.flippedFaces == 0 ? "[PASS]" : "[FAIL]") << " (" << ir.flippedFaces
            << " flipped face(s))";
        console_.log(oss.str());
        std::cerr << "[Viewer] " << oss.str() << "\n";
    }
    for (const std::string &m : ir.messages) console_.log("[psi_0] " + m);
    if (ir.flippedFaces > 0) {
        console_.log("[psi_0] Q1 does not hold, and Sec. 3.3's barrier can only preserve it, "
                     "never repair it, so the continuation will not be run. This is the cost "
                     "of the substitution: Sec. 7.3 is the list of what to try");
    }
    console_.log("[psi_0] right panel = psi_0 as Stage 4 accepted it; press 'p' for the "
                 "Stage 4F least-squares map it came from, red where that inverted");
}

// Stage 4 has happened. The same gate the flow's map has to pass: the barrier of Sec. 3.3
// preserves Q1 and cannot repair it, so a psi_0 with a flipped face is not something to
// start a continuation from. Stage 4R is what stands in front of this.
bool TORSIONMode::immerse() {
    if (!immersion_) return false;
    if (immersion_->getReport().flippedFaces == 0) return true;
    block("Stages 5-11 not run", "psi_0 does not satisfy Q1, and Sec. 3.3's barrier can only "
                                 "preserve Q1, never repair it; see the Stage 4F and 4R reports "
                                 "at the stage before");
    return false;
}

// C4, and the second and last place the routes differ. E1 measures J against a reference
// metric, and a field-integrated map has no flat metric to be measured against; leaving it
// Euclidean is the failure LayoutEnergy.hxx documents on geom003, where a reference with no
// cones and Q2 are contradictory statements about the same vertex.
//
// psi_0's own induced metric is not the answer either, though it looks like one: the seam
// constraints are exact rotations, so its angle sum at each cone is already 2 pi - (pi/2) I,
// and C4 reads 1e-10 on it. The cone angles are only the part of the reference that lives at
// the cones, and the rest of it is the shape of every other triangle -- E1 against psi_0's
// lengths says "reproduce psi_0", shear and all, so the cone fans stay however the
// least-squares fit distributed them and the patch at a cone comes out with a reflex corner.
// What is used is Sec. 4's flat cone metric, built from the model's own triangles by
// ConeMetric.
LayoutEnergy::Options TORSIONMode::layoutOptions() const {
    const TORSION::Options defaults;
    LayoutEnergy::Options o;
    o.reference = LayoutEnergy::Reference::Induced;
    o.referenceLengths = coneMetric_ ? coneMetric_->edgeLengths()
                                     : TORSION::inducedLengths(*mesh_, *cut_, immersion_->getUV());
    // Sec. 9's closing note: the field is already aligned to dS and to the interfaces, so E2
    // and E3 start small and over-penalising them early only fights E1; E4 starts higher
    // because the untangling introduced seam error, and Q4 is not free to trade away.
    o.lambdaFactor[2] = defaults.lambdaAlignmentFactor;
    o.lambdaFactor[3] = defaults.lambdaAlignmentFactor;
    o.lambdaFactor[4] = defaults.lambdaSeamFactor;
    return o;
}

// ── one material region at a time, Sec. 15 ───────────────────────────────────

// Stages 1 to 8 of every region, and the matching. The options are the ones
// TORSION::run() hands MaterialLayout, from the pipeline's defaults, so the glued layout is
// the one TestTORSION and the Python module come to. What they do after that is not done
// here: where the glued layout fails they lay out the whole model as well and keep the
// better of the two. On screen that is the other route, one switch away, and the log says so.
void TORSIONMode::layOutRegions() {
    unblock();
    // On the finished field, for the reason Stage 1 reads its cones off one.
    if (!field_.converged()) catchUp(Phase::Stepping, [this] { field_.finish(console_); });

    const TORSION::Options defaults;
    const Stopwatch watch;
    regions_ = std::make_unique<MaterialLayout>(mesh_, field_.field().u_k_prev,
                                                MaterialLayout::regionOptionsFor(defaults),
                                                MaterialLayout::optionsFor(defaults));
    bool glued = false;
    try {
        glued = regions_->run();
    } catch (const std::exception &e) {
        regions_.reset();
        block("Per-material layout failed", e.what());
        return;
    }

    const MaterialLayout::Report &report = regions_->getReport();
    {
        std::ostringstream oss;
        oss << "[Per material] " << report.regions << " region(s) laid out on their own, " << report.rounds
            << " round(s) of matching; " << report.emitters << " layout edge(s) asked across the interfaces, "
            << report.matched << " vertex/vertices matched, " << report.unmatched << " left single, " << watch.text();
        console_.log(oss.str());
        std::cerr << "[Viewer] " << oss.str() << "\n";
    }
    const std::vector<MaterialLayout::Region> &regions = regions_->getRegions();
    for (size_t r = 0; r < regions.size(); ++r) {
        const MaterialLayout::Region &R = regions[r];
        std::ostringstream oss;
        oss << "[Per material] r" << r << ", material " << R.material << ", " << R.triangles.size()
            << " triangle(s): ";
        if (!R.laidOut()) {
            oss << "no layout";
        } else {
            const TORSION::Status &s = R.layout->getStatus();
            const Arrangement::Report &a = R.layout->getArrangement().getReport();
            oss << s.interiorCones << " + " << s.boundaryCones << " cone(s), " << a.patches << " patch(es), "
                << a.simpleQuads << " simple, " << R.emitters.size() << " emitter(s)"
                << (R.dipolesKept ? ", +1/-1 pairs kept" : "")
                << (s.layoutValid ? "" : ", Stage 6 short of Definition 2.1");
        }
        std::cerr << "[Viewer] " << oss.str() << "\n";
    }
    for (const std::string &m : report.messages) console_.log("[Per material] " + m);
    console_.log(std::string("[Per material] the glued layout ") +
                 (glued ? "validates [PASS]"
                        : "does not validate [FAIL]. The other route, the whole model at once, is the switch "
                          "'w' at the stages before this one"));

    // The region on the right is the largest one to begin with: it is most of the model, and
    // usually where the cones are.
    regionShown_ = 0;
    for (size_t r = 1; r < regions.size(); ++r)
        if (regions[r].triangles.size() > region().triangles.size()) regionShown_ = static_cast<int>(r);
    if (const TORSION *t = regionLayout()) {
        computeLayoutBounds(t->hasLayout() ? t->getLayout().getUV() : t->getImmersion().getUV(), uvView_.cx,
                            uvView_.cy, uvView_.baseW, uvView_.baseH);
        uvView_.zoom = 1.0;
    }
}

// Stages 8 and 9 on the glued arrangement. It was built with the regions; here it is moved to
// where the traced route keeps its own, and Stage 9 is fitted to it the same way, so the mesh
// and the smoothing cannot tell which route produced it.
void TORSIONMode::fitGlued() {
    if (!regions_) return;
    unblock();
    if (!regions_->hasArrangement()) {
        std::string why = "the regions could not be glued";
        for (const std::string &m : regions_->getReport().messages) {
            if (m.rfind("could not glue", 0) == 0) {
                why = m;
                break;
            }
        }
        block("Stage 8 not built", why);
        return;
    }
    arrangement_.emplace(std::move(*regions_->takeArrangement()));

    const Arrangement::Report &a = arrangement_->getReport();
    {
        std::ostringstream oss;
        oss << "[Patches] Stage 8, glued: " << a.nodes << " node(s), " << a.arcs << " arc(s) (" << a.separatrixArcs
            << " traced, " << a.interfaceArcs << " on an interface, " << a.boundaryArcs << " of dS); " << a.patches
            << " patch(es), " << a.simpleQuads << " with four corners and one arc per side, covering " << std::fixed
            << std::setprecision(6) << a.areaCoverage << " of S";
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[Patches] Stage 8 " << (a.valid ? "validates [PASS]" : "does not validate [FAIL]");
        console_.log(oss.str());
        std::cerr << "[Viewer] " << oss.str() << "\n";
    }

    double ms = 0.0;
    if (!fitSplines(ms)) return;
    const SplineFit::Report &s = splines_->getReport();
    std::ostringstream oss;
    oss << "[Patches] Stage 9: " << s.curves << " cubic B-spline(s) and " << s.patches << " bicubic patch(es), "
        << formatMs(ms) << "; " << (s.watertight ? "watertight" : "not watertight") << ", "
        << (s.valid ? "validates [PASS]" : "does not validate [FAIL]");
    console_.log(oss.str());
    std::cerr << "[Viewer] " << oss.str() << "\n";
}

// To the next region that has a map to show.
void TORSIONMode::stepRegion(int step) {
    const int n = static_cast<int>(regions_->getRegions().size());
    for (int tries = 0; tries < n; ++tries) {
        regionShown_ = (regionShown_ + step + n) % n;
        if (regionLayout()) return;
    }
}

std::vector<Action> TORSIONMode::actions() {
    std::vector<Action> all = PipelineMode::actions();
    if (phase_ == Phase::Metric && haveRightHalf() &&
        !(regions_ ? regionLayout()->getIntegratedMap() : integratedMap_).empty())
        all.push_back(toggle(Qt::Key_P, "Show the least-squares map", showIntegrated_,
                             "The field integrated as it is, by Stage 4F, in place of psi_0, which is\n"
                             "what Stage 4R made of it. The whole cost of integrating instead of\n"
                             "flowing is the red triangles on it."));
    // Each region has its own psi_0 and its own Psi, in a plane of its own, and there is no
    // one picture of them that is not a gallery of unrelated scales.
    if (regions_ && mapStage() && regions_->getRegions().size() > 1) {
        all.push_back({Qt::Key_BracketLeft, "Previous Region", "The region before this one on the right half.",
                       [this] { stepRegion(-1); }});
        all.push_back({Qt::Key_BracketRight, "Next Region", "The region after this one on the right half.",
                       [this] { stepRegion(1); }});
    }
    // Only before the cone stage: from there on the two routes have built different things.
    if (network() && phase_ < Phase::Cones)
        all.push_back({Qt::Key_W, "Each material on its own",
                       "On, every material region is laid out on its own, matched across the\n"
                       "interfaces and glued (Sec. 15). Off, the whole model is laid out at once.",
                       [this] {
                           settings_.perMaterial = !settings_.perMaterial;
                           if (furthest() >= static_cast<int>(Phase::Cones)) dropAfterField();
                       },
                       settings_.perMaterial});
    return all;
}

// ── the pictures ─────────────────────────────────────────────────────────────

// The combed frames, over a plain wireframe rather than over a filled field: what is being
// looked at is where a_f *steps*, and that is a comparison between two adjacent triangles
// which a fill under them would flood. The field comes back here as one branch of itself
// rather than as four indistinguishable arms, and the cutting graph is drawn over it on
// purpose: the arcs of G are exactly where a_f is allowed to step, so the two pictures only
// mean anything together.
//
// A region's own are on its own mesh, whose vertices are the model's, so they are drawn
// straight over it; and its cut and its cones the same.
void TORSIONMode::drawFrames() const {
    if (phase_ != Phase::Flow) return;
    if (frames_) drawCombedFrames(*mesh_, *frames_, scale_);
    if (!regions_) return;
    for (const MaterialLayout::Region &R : regions_->getRegions())
        if (R.layout && R.layout->hasFrames()) drawCombedFrames(*R.mesh, R.layout->getFrames(), scale_);
}

void TORSIONMode::drawCuts() const {
    PipelineMode::drawCuts();
    if (!regions_) return;
    for (const MaterialLayout::Region &R : regions_->getRegions())
        if (R.layout && R.layout->hasCut()) drawCuttingGraph(R.layout->getCut(), 3.0f);
}

void TORSIONMode::drawConeDisks() const {
    PipelineMode::drawConeDisks();
    if (!regions_) return;
    for (const MaterialLayout::Region &R : regions_->getRegions())
        if (R.layout && R.layout->hasCones()) drawCones(*R.mesh, R.layout->getCones(), 0.5 * avgEdge_);
}

std::vector<const ConeSingularities *> TORSIONMode::conesShown() const {
    std::vector<const ConeSingularities *> all = PipelineMode::conesShown();
    if (!regions_) return all;
    for (const MaterialLayout::Region &R : regions_->getRegions())
        if (R.layout && R.layout->hasCones()) all.push_back(&R.layout->getCones());
    return all;
}

void TORSIONMode::groundLegends(std::vector<Legend> &keys) const {
    if (phase_ == Phase::Flow) {
        std::vector<const FieldFrames *> all;
        if (frames_) all.push_back(&*frames_);
        if (regions_)
            for (const MaterialLayout::Region &R : regions_->getRegions())
                if (R.layout && R.layout->hasFrames()) all.push_back(&R.layout->getFrames());
        keys.push_back(combedFrameLegend(all));
    } else if (phase_ == Phase::Separatrices && regions_) {
        std::vector<const Separatrices *> all;
        for (const MaterialLayout::Region &R : regions_->getRegions())
            if (R.layout && R.layout->hasSeparatrices()) all.push_back(&R.layout->getSeparatrices());
        keys.push_back(separatrixLegend(all));
        Legend vertices{"layout vertices on the interfaces", {}};
        if (regions_->getStations().size() > regions_->getUnmatched().size()) vertices.rows.push_back(kMatched);
        if (!regions_->getUnmatched().empty()) vertices.rows.push_back(kSingle);
        keys.push_back(std::move(vertices));
    } else {
        PipelineMode::groundLegends(keys);
    }
}

bool TORSIONMode::haveRightHalf() const {
    if (regions_) return mapStage() && regionLayout();
    return phase_ == Phase::Metric ? immersion_.has_value() : PipelineMode::haveRightHalf();
}

bool TORSIONMode::haveLayoutMap() const {
    if (!regions_) return PipelineMode::haveLayoutMap();
    return regionLayout() && regionLayout()->hasLayout();
}

// At the Metric stage the pair is Stage 4F's least-squares map and what Stage 4R made of it,
// and after it the map Stage 6 started from and the one it ended on. Per material both are the
// shown region's own.
const std::vector<Point> &TORSIONMode::mapShown() const {
    const TORSION *t = regionLayout();
    if (phase_ == Phase::Metric) {
        const std::vector<Point> &integrated = t ? t->getIntegratedMap() : integratedMap_;
        if (showIntegrated_ && !integrated.empty()) return integrated;
        return t ? t->getImmersion().getUV() : psi0_;
    }
    if (!t) return PipelineMode::mapShown();
    const bool start = !t->hasLayout() || (showPsi0_ && phase_ == Phase::Layout);
    return start ? t->getImmersion().getUV() : t->getLayout().getUV();
}

std::string TORSIONMode::rightHalfCaption() const {
    const TORSION *t = regionLayout();
    const std::vector<Point> *map = &mapShown();
    const std::string name = map == (t ? &t->getIntegratedMap() : &integratedMap_) ? "the least-squares map"
                             : map == (t ? &t->getImmersion().getUV() : &psi0_)    ? "psi_0"
                                                                                   : "Psi";
    if (!t) return "parameter domain, " + name;
    return "region " + std::to_string(regionShown_) + ", material " + std::to_string(region().material) + ", " +
           std::to_string(region().triangles.size()) + " triangles: " + name;
}

// Per material the region on the right is tinted on the model. At the separatrices the left
// half has every region's curves, and the layout vertices the matching put on the interfaces.
void TORSIONMode::drawLeftHalf() const {
    PipelineMode::drawLeftHalf();
    if (!regions_) return;
    drawMeshOverlay(*region().mesh, 0.95f, 0.6f, 0.1f, 0.30f, 1.0f);
    if (phase_ != Phase::Separatrices) return;
    for (const MaterialLayout::Region &R : regions_->getRegions())
        if (R.layout && R.layout->hasSeparatrices())
            drawSeparatrices(R.layout->getSeparatrices(), Separatrices::Space::Model, 0.35 * avgEdge_, 2.5f);
    drawStations();
}

// Green where one region's vertex met the other's, and red, and larger, where one was left
// single and the face across from it has a T-junction.
void TORSIONMode::drawStations() const {
    const std::vector<MaterialLayout::Station> &stations = regions_->getStations();
    std::vector<char> single(stations.size(), 0);
    for (const int i : regions_->getUnmatched())
        if (i >= 0 && i < static_cast<int>(stations.size())) single[i] = 1;
    const double radius = 0.22 * avgEdge_;
    for (size_t i = 0; i < stations.size(); ++i) {
        const Legend::Row &c = single[i] ? kSingle : kMatched;
        drawDisk3D(stations[i].p, single[i] ? 1.8 * radius : radius, c.r, c.g, c.b);
    }
}

// Without labels at the Metric stage, where Stage 5 is still to come: dS comes out grey rather
// than in Gamma_u and Gamma_v.
void TORSIONMode::drawRightHalf() const {
    const TORSION *t = regionLayout();
    if (phase_ == Phase::Metric) {
        drawMap(t ? t->getImmersion() : *immersion_, nullptr, nullptr);
    } else if (!t) {
        PipelineMode::drawRightHalf();
    } else {
        drawMap(t->getImmersion(), t->hasLayout() && t->hasLabels() ? &t->getLabels() : nullptr,
                phase_ == Phase::Separatrices && t->hasSeparatrices() ? &t->getSeparatrices() : nullptr);
    }
}

void TORSIONMode::rightHalfLegends(std::vector<Legend> &keys) const {
    const TORSION *t = regionLayout();
    if (phase_ == Phase::Metric) keys.push_back(mapLegend(nullptr));
    else if (!t) PipelineMode::rightHalfLegends(keys);
    else keys.push_back(mapLegend(t->hasLayout() && t->hasLabels() ? &t->getLabels() : nullptr));
}

const RegisterMode<TORSIONMode> registered(
    {"4", "TORSION", "a quadrilateral layout by integrating the field",
     "MERIDIAN's layout (Shepherd, Gu and Hughes 2022) from a map that the cross field itself\n"
     "is integrated to, with no flat metric on the way.\n"
     "Any planar domain, with holes, of one material or several. Several are laid out one\n"
     "region at a time and matched across the interfaces.\n"
     "docs/cf_flow_pipeline.md has the stages.",
     {"mesh", "DualMBO crossfield", "DualMBO stepping", "cone singularities (Sec. 3.1)",
      "cutting graph (Sec. 3.2.2)", "combed field and matchings (Stage 3F)", "psi_0 by integration (Stages 4F, 4R)",
      "layout Psi (Secs. 3.2.2, 3.3)", "separatrices (Sec. 4, Q5)", "arrangement and splines (Secs. 4, 5)",
      "quadrilateral mesh (Sec. 5)", "TMOP smoothing (mesh::TMOP)"}});

} // namespace
} // namespace viewer
