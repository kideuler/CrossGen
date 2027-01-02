// UMBERMode.cxx -- UMBER: a frame field with its singularities pushed out to the
// boundary, the polysquare the model is deformed into under it, and the blocks
// that the polysquare's iso-lines cut.
//
// Wang, Ren, Fang, Lin, Xu, Bao and Huang, "IGA-suitable planar parameterization
// with patch structure simplification of closed-form polysquare", CMAME 392
// (2022) 114678, Secs. 4 and 5. Its input *is* a converged DualMBO cross field, so
// it begins with the pipelines' own stages (FieldStages.hxx), and the paper's
// come on top of them:
//
//   Frames         Sec. 4.2: the cross field with its four-fold symmetry dropped
//                  and smoothed as the plain vector field that leaves, which is
//                  what pushes the singularities out. Where they end up on dS is
//                  where the polysquare has its corners.
//
//   Polysquare     Sec. 4.3: the model deformed along that frame until its
//                  boundary lies on the axes. From here the window is divided,
//                  the model on the left and the parameter domain on the right,
//                  the way the pipelines show psi_R and Psi.
//
//   Blocks         Sec. 5: the iso-lines out of the reflex corners, in both
//                  domains at once, which is where a ray that went somewhere it
//                  should not have is visible.
//
//   Decomposition  The same structure a second time, and the pair is the point.
//                  This takes the whole window and draws what survived being read
//                  as the shared BlockDecomposition
//                  (BlockLayout::blockDecompositionOf), by the routine every
//                  method's blocks are drawn with, over the whole layout in grey.
//                  Anywhere the grey shows through is a face that did not become
//                  a block, and that is exactly the part of the model the mesh
//                  will be missing, so the two colours together are the coverage
//                  the log gives as a number.
//
//   Mesh,          BlockMode's two (MeshingMode.hxx), at the target edge length
//   Smoothed       every method's dialog takes, so that meshing a UMBER layout and
//                  a MERIDIAN one at one number is a comparison of the layouts.
//
// Neither solve of Sec. 4 is animated. Each is one L-BFGS run, and an iterate from
// the middle of a quartic energy is not a field worth drawing.

#include <algorithm>
#include <exception>
#include <iomanip>
#include <iostream>
#include <optional>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "Parameterization/HarmonicCut.hxx"
#include "UMBER/BlockLayout.hxx"
#include "UMBER/MotorcycleGraph.hxx"
#include "UMBER/Polysquare.hxx"
#include "UMBER/UMBER.hxx"
#include "viewer/FieldStages.hxx"
#include "viewer/MeshingMode.hxx"
#include "viewer/Render.hxx"

namespace viewer {
namespace {

enum class UMBERPhase {
    MeshOnly = 1, CrossField, Stepping, Frames, Polysquare, Blocks, Decomposition, Mesh, Smoothed
};

// L-BFGS iterations per continuation stage of Eq. (1). The paper stops on the
// gradient tolerance and so does every mesh in data/meshes at a few hundred to a
// couple of thousand iterations, so this is headroom rather than a target; the
// log gives the count, so that a run that hits it is visible.
constexpr int kIterations = 3000;

// What this file draws in a colour that means something, as its key has it.
const Legend::Row kConvex{0.2f, 0.2f, 0.95f, "convex corner", Legend::Mark::Disk};
const Legend::Row kReflex{0.95f, 0.2f, 0.2f, "reflex corner", Legend::Mark::Disk};
const Legend::Row kHigherOrder{0.95f, 0.85f, 0.1f, "corner of higher order", Legend::Mark::Disk};
const Legend::Row kInside{0.1f, 0.9f, 0.2f, "singularity left inside", Legend::Mark::Disk};
const Legend::Row kNoBlock = uncoveredRow("no block there");

// A corner by the quarter turns the boundary makes there.
const Legend::Row &cornerRow(int quarters) {
    return quarters == 1 ? kConvex : quarters == -1 ? kReflex : kHigherOrder;
}

class UMBERMode : public StagedMode<UMBERPhase, BlockMode> {
public:
    using StagedMode::StagedMode;

    // A step that failed has said so and would fail again at every frame.
    bool animating() const override { return phase_ == Phase::Stepping && field_.moving() && blocked().empty(); }

    void draw() override;
    std::vector<Legend> legends() const override;

    Split split() const override {
        return shown() == Phase::Polysquare || shown() == Phase::Blocks ? Split::Separate : Split::None;
    }

    std::string caption(bool rightHalf) const override {
        if (split() == Split::None) return {};
        return rightHalf ? "parameter domain, the polysquare" : "model";
    }

    std::vector<Action> actions() override {
        std::vector<Action> all = BlockMode::actions();
        if (shown() == Phase::Decomposition && network()) all.push_back(interfaceToggle());
        if (shown() >= Phase::Mesh && report_.materials > 1) all.push_back(materialToggle());
        return all;
    }

    const BlockDecomposition *decomposition() const override {
        return phase_ >= Phase::Decomposition && decomp_ ? &*decomp_ : nullptr;
    }

protected:
    void computeBlocks() override {
        // Before the field and not at the first stage that draws it: the field,
        // the frame, the deformation and the block structure all have to know the
        // interfaces are there, and every one of them is built from this.
        if (due(Phase::MeshOnly)) interfaces_ = findInterfaces(mesh_, console_);
        if (due(Phase::CrossField)) {
            field_.begin(mesh_, network(), DualMBOSolve::Levels::Single, console_);
            start_.emplace(mesh_);
            start_->u_k = field_.field().u_k;
        }
        if (animating()) field_.step(console_);
        if (due(Phase::Frames) && start_) solveFrame();
        if (due(Phase::Polysquare) && umber_) solvePolysquare();
        if (due(Phase::Blocks) && polysquare_) traceIsoLines();
        if (due(Phase::Decomposition) && blocks_) readBlocks();
    }

private:
    // True once for every stage, the first time it is reached. One that fails is
    // thereby not tried again at every command after it.
    bool due(Phase p) {
        if (phase_ < p || tried_ >= p) return false;
        tried_ = p;
        return true;
    }

    // The stage whose picture is on screen: the current one's, or where a solve
    // failed and left that one nothing to show, the last before it that has.
    // Everything that describes the picture asks this.
    Phase shown() const {
        if (phase_ >= Phase::Mesh && blockMesh()) return phase_;
        if (phase_ >= Phase::Decomposition && decomp_) return Phase::Decomposition;
        if (phase_ >= Phase::Blocks && blocks_) return Phase::Blocks;
        if (phase_ >= Phase::Polysquare && polysquare_) return Phase::Polysquare;
        if (phase_ >= Phase::Frames && umber_) return Phase::Frames;
        if (phase_ >= Phase::CrossField && start_) return std::min(phase_, Phase::Stepping);
        return Phase::MeshOnly;
    }

    // The interfaces, on a model that has any.
    const Interfaces *network() const { return interfaces_ && interfaces_->multiMaterial() ? &*interfaces_ : nullptr; }

    // The share of the model that the blocks cover. BlockLayout::coverageOf()
    // divides by the faces of the layout, and a part of the model that the layout
    // has no face on is in neither number.
    double coverage() const { return modelArea_ > 0.0 ? report_.coveredArea / modelArea_ : 1.0; }
    // Whether they are blocks of the whole model, to rounding.
    bool covered() const { return coverage() >= 0.999; }

    void solveFrame();
    void solvePolysquare();
    void traceIsoLines();
    void readBlocks();

    void drawFrame() const;
    void drawCuts(float lineWidth) const;
    void drawParameterDomain() const;
    void drawIsoLines(bool parameterDomain, double markerScale) const;

    Phase tried_{};      // the last stage due() let run

    // Every one of these points into the ones before it, so they are declared in
    // the order they are made in, and each is made once.
    std::optional<Interfaces>         interfaces_;
    DualMBOSolve                      field_;
    std::optional<HarmonicCut>        cut_;
    std::optional<UMBER>              umber_;
    std::optional<Polysquare>         polysquare_;
    std::optional<MotorcycleGraph>    blocks_;
    std::optional<BlockLayout>        layout_;
    std::optional<BlockDecomposition> decomp_;
    BlockLayout::DecompositionReport  report_;
    double                            modelArea_ = 0.0;
    std::vector<int>                  uncovered_;     // triangles of the model with no block on them

    // The crosses as the solve was started on them, for looking at that stage
    // again after the stepping. Only u_k is filled in: it is all that is drawn.
    std::optional<DualMBO> start_;
    // The frame's corners on dS, (vertex, quarter turns), and the singularities
    // that did not get there, (vertex, winding). Kept, since asking UMBER for them
    // walks every vertex star.
    std::vector<std::pair<int, int>>    corners_;
    std::vector<std::pair<int, double>> internal_;
};

// ── the stages ───────────────────────────────────────────────────────────────

// The cuts of Sec. 4.1, then Eq. (1) over its whole l1 continuation schedule.
void UMBERMode::solveFrame() {
    unblock();

    // Eq. (1) starts from a *converged* cross field: the comb in
    // UMBER::initialize() assumes that neighbouring triangles already agree up to
    // a k*90-degree turn, and in a half-solved MBO field they do not. Going on
    // from the stepping early therefore finishes the solve here rather than
    // optimizing a field that is still moving. By DualMBO's own loop, which is the
    // one TestUMBER runs, and not by the pipelines'.
    if (!field_.converged()) {
        const Stopwatch watch;
        catchUp(Phase::Stepping, [this] {
            field_.field().runMBO();
            field_.field().computeSingularities();
            field_.setConverged();
        });
        std::ostringstream oss;
        oss << "[UMBER] finished the DualMBO solve first, error " << std::scientific << std::setprecision(3)
            << field_.field().error << ", " << watch.text();
        console_.log(oss.str());
    }

    const Stopwatch cutting;
    try {
        // No cuts: the holes stay holes and the parameterization is a common
        // polysquare. See the HarmonicCut constructor for why a block
        // decomposition wants that and the closed form of Sec. 4.1 costs it the
        // ring it cannot represent.
        cut_.emplace(mesh_, /*openVoids=*/false);
    } catch (const std::exception &e) {
        block("UMBER", std::string("cutting FAILED: ") + e.what());
        return;
    }
    {
        const HarmonicCut::Report &r = cut_->getReport();
        std::ostringstream oss;
        oss << "[UMBER] " << r.voids << " hole(s), left uncut, chi " << r.eulerCharacteristic << ", "
            << cutting.text();
        console_.log(oss.str());
    }

    UMBER::EnergyTerms before;
    size_t internalBefore = 0;
    const Stopwatch solving;
    try {
        umber_.emplace(field_.field(), *cut_);
        // The interfaces are features of Eq. (4) in exactly the sense dS is.
        // Everything after this -- the deformation, the iso-lines, the blocks --
        // reads them back off the frame field rather than being told again.
        if (network()) umber_->setFeatureEdges(network()->interfaceEdges());
        umber_->setMaxIterations(kIterations);
        umber_->initialize();
        before = umber_->energy();
        internalBefore = umber_->internalSingularities().size();
        umber_->optimize();
    } catch (const std::exception &e) {
        umber_.reset();
        block("UMBER", std::string("FAILED: ") + e.what());
        return;
    }
    const double ms = solving.ms();
    corners_  = umber_->boundarySingularities();
    internal_ = umber_->internalSingularities();

    const UMBER::EnergyTerms after = umber_->energy();
    {
        std::ostringstream oss;
        oss << "[UMBER] E_total " << std::scientific << std::setprecision(3) << before.total << " -> " << after.total
            << " (smooth " << before.smooth << " -> " << after.smooth << ", align " << after.align << ")";
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[UMBER] L-BFGS " << umber_->iterations() << " iters (cap " << kIterations << "/stage), |grad| "
            << std::scientific << std::setprecision(2) << umber_->gradientNorm() << ", " << formatMs(ms);
        console_.log(oss.str());
    }
    {
        // The two numbers Sec. 4.2 is judged on: what left the interior, and what
        // it turned into on the boundary.
        int convex = 0, reflex = 0, other = 0;
        for (const auto &[vertex, quarters] : corners_) ++(quarters == 1 ? convex : quarters == -1 ? reflex : other);
        std::ostringstream oss;
        oss << "[UMBER] internal singularities " << internalBefore << " -> " << internal_.size()
            << "; boundary corners " << convex << " convex, " << reflex << " reflex";
        if (other > 0) oss << ", " << other << " higher order";
        console_.log(oss.str());
        std::cerr << "[Viewer] " << oss.str() << "\n";
    }
}

// Sec. 4.3's deformation under that frame, and the longest of the solves: Eq. (6)
// is one factorization, but the continuation of Eq. (9) runs to some ten thousand
// L-BFGS iterations.
void UMBERMode::solvePolysquare() {
    unblock();
    const Stopwatch watch;
    try {
        polysquare_.emplace(*umber_, *cut_);
        polysquare_->solve();
    } catch (const std::exception &e) {
        polysquare_.reset();
        block("Polysquare", std::string("FAILED: ") + e.what());
        return;
    }
    const double ms = watch.ms();

    const Polysquare::Report &r = polysquare_->getReport();
    {
        std::ostringstream oss;
        oss << "[Polysquare] " << r.iterations << " L-BFGS iterations, transitions";
        for (const int k : polysquare_->getTransitions()) oss << " " << k * 90 << "deg";
        if (polysquare_->getTransitions().empty()) oss << " none";
        oss << ", " << formatMs(ms);
        console_.log(oss.str());
    }
    {
        // The turn count is what says whether this is a polysquare at all: the
        // boundary should turn once per corner of the frame field and nowhere
        // else. Alignment cannot tell -- a staircase is axis aligned too.
        std::ostringstream oss;
        oss << "[Polysquare] boundary turns " << r.turns << " (field asked for " << r.expectedTurns
            << "), alignment " << std::fixed << std::setprecision(2) << r.meanAlignDeg << " deg mean / "
            << r.maxAlignDeg << " worst";
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[Polysquare] scaled Jacobian min " << std::fixed << std::setprecision(3) << r.minScaledJacobian
            << ", avg " << r.avgScaledJacobian << ", flipped triangles " << r.flips;
        console_.log(oss.str());
    }

    computePolysquareBounds(*polysquare_, uvView_.cx, uvView_.cy, uvView_.baseW, uvView_.baseH);
    uvView_.zoom = 1.0;
}

// Sec. 5's iso-lines, and the blocks between them. Milliseconds.
void UMBERMode::traceIsoLines() {
    unblock();
    const Stopwatch watch;
    try {
        blocks_.emplace(*polysquare_);
        blocks_->build();
    } catch (const std::exception &e) {
        blocks_.reset();
        block("Blocks", std::string("FAILED: ") + e.what());
        return;
    }
    const MotorcycleGraph::Report &r = blocks_->getReport();
    std::ostringstream oss;
    oss << "[Blocks] " << r.blocks << " block(s) from " << r.motorcycles << " iso-line(s), " << r.crossings
        << " crossing(s), " << r.nodes << " node(s), " << watch.text();
    console_.log(oss.str());
    console_.log("[Blocks] yellow = polysquare corner, green = line leaving the model, cyan = crossing");
}

// The blocks as a graph rather than a colouring of the triangles -- the nodes, the
// arcs between them and the faces they bound -- and that graph read as the one
// representation every method shares. What comes after reads the decomposition and
// not the layout: the picture, the mesh and the smoothed mesh are then all of the
// same structure by construction rather than by three routines agreeing about it.
void UMBERMode::readBlocks() {
    unblock();
    const Stopwatch watch;
    try {
        layout_.emplace(*blocks_);
        layout_->build();
    } catch (const std::exception &e) {
        layout_.reset();
        block("BlockLayout", std::string("FAILED: ") + e.what());
        return;
    }
    const QuadLayout::Report &r = layout_->getLayout().getReport();
    {
        std::ostringstream oss;
        oss << "[BlockLayout] " << r.faces << " block(s), " << r.arcs << " side(s), " << r.nodes << " node(s), "
            << r.quadFaces << " four-sided, " << watch.text();
        console_.log(oss.str());
    }
    // A block that did not come out four-sided is a place the tracing left open:
    // it cannot become a block of the decomposition, so the part of the model it
    // covers is the part the mesh will be missing.
    if (r.badFaces > 0 || r.arcCrossings > 0) {
        std::ostringstream oss;
        oss << "[BlockLayout] " << r.badFaces << " block(s) not four-sided, " << r.arcCrossings << " side(s) crossing";
        console_.log(oss.str());
    }

    decomp_.emplace(BlockLayout::blockDecompositionOf(layout_->getLayout(), *mesh_, &report_, "UMBER"));
    modelArea_ = 0.0;
    for (const Triangle &t : mesh_->triangles) {
        const Point a = mesh_->vertices[t[1]] - mesh_->vertices[t[0]], b = mesh_->vertices[t[2]] - mesh_->vertices[t[0]];
        modelArea_ += 0.5 * std::fabs(a[0] * b[1] - a[1] * b[0]);
    }
    {
        std::ostringstream oss;
        oss << "[Decomposition] " << report_.blocks << " block(s) of " << report_.faces << " face(s), "
            << decomp_->edges.size() << " macro edge(s), " << decomp_->vertices.size() << " macrovertex/-ices, "
            << report_.materials << " material(s)";
        if (report_.notFourSided > 0) oss << ", " << report_.notFourSided << " not four-sided";
        if (report_.multiArcSides > 0) oss << ", " << report_.multiArcSides << " with a split side";
        console_.log(oss.str());
    }
    {
        // The one number that says whether the picture is of the model or of part
        // of it. A refused face is a piece of the model with no block on it, and
        // the mesh will have a hole exactly there, so this is said every time,
        // and said loudly when it is not all of the model.
        std::ostringstream oss;
        oss << std::fixed << std::setprecision(1) << "[Decomposition] covering "
            << 100.0 * coverage() << "% of the model";
        if (!covered()) {
            uncovered_ = trianglesWithoutBlock(*mesh_, *decomp_);
            oss << (uncovered_.empty() ? " -- the rest is slivers thinner than a triangle, and they get no elements"
                                       : " -- what is shaded is the rest, and it gets no elements");
        }
        console_.log(oss.str());
    }
    // A block that straddles an interface is an element no analysis code can
    // integrate, so it is said plainly rather than left in a count: it is the one
    // thing about a multi-material layout that the picture will not show.
    if (report_.straddlingBlocks > 0) {
        std::ostringstream oss;
        oss << "[Decomposition] " << report_.straddlingBlocks
            << " block(s) sit in more than one material -- the layout does not follow the "
               "interfaces there, and the elements in them will straddle one";
        console_.log(oss.str());
    }
    if (decomp_->blocks.empty()) block("the mesh not built", "the tracing left no four-sided block to mesh");
}

// ── the pictures ─────────────────────────────────────────────────────────────

void UMBERMode::draw() {
    switch (shown()) {
        case Phase::MeshOnly:
            drawMesh(*mesh_);
            return;
        // The field Sec. 4.2 starts from, and the singularities it is about to
        // move.
        case Phase::CrossField:
            drawMesh(*mesh_);
            drawTriangleCrossField(*mesh_, *start_, scale_);
            return;
        case Phase::Stepping:
            drawMesh(*mesh_);
            drawTriangleCrossField(*mesh_, field_.field(), scale_);
            drawSingularities(*mesh_, field_.field(), 0.5 * avgEdge_);
            return;
        case Phase::Frames:
            drawFrame();
            return;
        // The frame again beside the polysquare, so that a corner can be found on
        // the model and in the parameter domain at the same time, at one size in
        // both.
        case Phase::Polysquare:
            drawHalf(false, view_, [this] { drawFrame(); });
            drawHalf(true, uvView_, [this] {
                drawParameterDomain();
                drawPolysquareCorners(*polysquare_, *cut_, corners_, 0.5 * avgEdge_ * rightHalfScale());
            });
            return;
        // The iso-lines take the frame's place, over the mesh they curve through:
        // the arrows underneath would only crowd them.
        case Phase::Blocks:
            drawHalf(false, view_, [this] {
                drawMesh(*mesh_);
                drawCuts(2.0f);
                drawIsoLines(false, 1.0);
            });
            drawHalf(true, uvView_, [this] {
                drawParameterDomain();
                drawIsoLines(true, rightHalfScale());
            });
            return;
        case Phase::Decomposition:
            drawMesh(*mesh_);
            drawUncovered(*mesh_, uncovered_, kNoBlock);
            drawCuts(2.0f);
            // An input rather than a result, so the question this answers is
            // whether the blue sides still run along these curves.
            if (showInterfaces_ && network()) drawInterfaceNetwork(*network(), 0.4 * avgEdge_, 3.0f);
            // In grey, and under the blocks: what stays grey is the side of none.
            drawBoundaryEdges(*mesh_, 0.45f, 0.45f, 0.5f);
            drawQuadLayoutArcs(layout_->getLayout(), 2.0f, 0.45f, 0.45f, 0.5f);
            // view_.zoom is 1 at fit and shrinks as the view zooms in, so scaling
            // the radius by it keeps the markers the same size on screen instead
            // of swallowing a block once you zoom in on one.
            drawBlockDecomposition(*decomp_, 0.12 * avgEdge_ * view_.zoom, 4.0f);
            return;
        case Phase::Mesh:
        case Phase::Smoothed:
            drawUncovered(*mesh_, uncovered_, kNoBlock);
            drawMeshStages(showMaterialFill_ && report_.materials > 1);
            return;
    }
}

// The mesh under the optimized frame. Both of its directions are drawn, because
// the field is non-symmetric here: u and v can be told apart, unlike the four arms
// of the cross it came from. Over them the corners the field put on the boundary,
// and any singularity that did not leave the interior.
void UMBERMode::drawFrame() const {
    drawMesh(*mesh_);
    drawUField(*mesh_, umber_->getUField(), scale_);
    drawVField(*mesh_, umber_->getVField(), scale_);
    drawCuts(3.5f);
    drawBoundaryEdges(*mesh_);

    auto disk = [this](int vertex, const Legend::Row &c) {
        drawDisk3D(mesh_->vertices[vertex], 0.5 * avgEdge_, c.r, c.g, c.b);
    };
    for (const auto &[vertex, quarters] : corners_) disk(vertex, cornerRow(quarters));
    for (const auto &[vertex, winding] : internal_) disk(vertex, kInside);
}

// The cuts whose transitions the polysquare uses: none, as long as solveFrame()
// leaves the holes shut.
void UMBERMode::drawCuts(float lineWidth) const {
    if (!cut_->getCutEdges().empty())
        drawEdgeSetOnMesh(*mesh_, cut_->getCutEdges(), 1.0f, 0.2f, 0.9f, lineWidth);
}

// The deformed mesh and its boundary, over whatever triangle came out turned over.
void UMBERMode::drawParameterDomain() const {
    drawFlippedPolysquareTriangles(*polysquare_);
    drawPolysquare(*polysquare_);
    drawPolysquareStructure(*polysquare_, *cut_);
}

// The sides of the blocks in either domain -- dS closes the ones along it -- and
// the nodes where they meet.
void UMBERMode::drawIsoLines(bool parameterDomain, double markerScale) const {
    drawBlockBoundary(*polysquare_, *cut_, parameterDomain, 4.0f);
    drawBlockEdges(*blocks_, parameterDomain, 4.0f);
    drawBlockNodes(*blocks_, parameterDomain, 0.3 * avgEdge_ * markerScale);
}

std::vector<Legend> UMBERMode::legends() const {
    std::vector<Legend> keys;
    auto key = [&keys](const std::string &title, std::vector<Legend::Row> rows) -> Legend & {
        Legend &l = keys.emplace_back();
        l.title = title;
        l.rows  = std::move(rows);
        return l;
    };

    switch (shown()) {
        case Phase::Stepping:
            return {singularityLegend()};
        case Phase::Frames:
        case Phase::Polysquare: {
            // The arrows in drawUField()'s and drawVField()'s colours. The last
            // two rows are there when the picture has any of them.
            Legend &frame = key("frame field", {{0.2f, 0.7f, 0.2f, "u", Legend::Mark::Line},
                                                {0.9f, 0.2f, 0.2f, "v", Legend::Mark::Line},
                                                kConvex,
                                                kReflex});
            const auto higher = [](const std::pair<int, int> &c) { return &cornerRow(c.second) == &kHigherOrder; };
            if (std::any_of(corners_.begin(), corners_.end(), higher)) frame.rows.push_back(kHigherOrder);
            if (!internal_.empty()) frame.rows.push_back(kInside);
            break;
        }
        case Phase::Blocks:
            // In drawBlockEdges()'s and drawBlockNodes()'s.
            key("block structure", {{1.0f, 0.75f, 0.15f, "iso-line or boundary", Legend::Mark::Line},
                                    {0.95f, 0.85f, 0.1f, "polysquare corner", Legend::Mark::Disk},
                                    {0.1f, 0.9f, 0.3f, "line leaving the model", Legend::Mark::Disk},
                                    {0.1f, 0.85f, 0.95f, "crossing", Legend::Mark::Disk}});
            break;
        case Phase::Decomposition:
            keys.push_back(blockLegend());
            if (!uncovered_.empty()) keys.back().rows.push_back(kNoBlock);
            if (showInterfaces_ && network()) keys.push_back(interfaceLegend(*network()));
            break;
        default:
            keys = BlockMode::legends();
            if (shown() >= Phase::Mesh && !uncovered_.empty()) key("not meshed", {kNoBlock});
            break;
    }
    // drawFlippedPolysquareTriangles()'s, which a valid map has none of.
    if (split() != Split::None && polysquare_->getReport().flips > 0)
        key("polysquare", {{0.9f, 0.1f, 0.1f, "flipped triangle", Legend::Mark::Fill}}).rightHalf = true;
    return keys;
}

const RegisterMode<UMBERMode> registered(
    {"6", "UMBER", "a polysquare and the blocks it cuts into",
     "Wang et al. 2022 (CMAME 392, 114678): a frame field whose singularities are pushed\n"
     "out to the boundary, the polysquare the model is deformed into along it, and the\n"
     "iso-lines from its reflex corners, which cut the model into blocks.\n"
     "Any planar domain, with holes, of one material or several. A face that does not come\n"
     "out four-sided gets no block, and the mesh leaves it out.",
     {"mesh", "DualMBO crossfield", "DualMBO stepping", "UMBER frame field", "polysquare (Sec. 4.3)",
      "block structure (Sec. 5)", "block decomposition", "quad mesh", "TMOP smoothing"}});

} // namespace
} // namespace viewer
