// ZIPLINEMode.cxx -- Viertel, Osting and Staten (IMR 2019): the P1 MBO cross
// field, its separatrices (Sec. 3), the quad layout with T-junctions they cut
// out, the partition simplification of Sec. 4, and the blocks that leaves.
//
// The stages are those of class ZIPLINE (ZIPLINE/ZIPLINE.hxx), which runs them
// one at a time here and all at once in TestZIPLINE, with two more in between.
// Quantization and Quantized block decomposition run the Campen et al. 2015
// quantizer on the simplified layout: a QuadLayout's faces are its blocks,
// T-junctions and all, so this is the solve of SKELETON's Step 9, on the T-mesh
// a QuadLayout converts to directly. They are two, so that the solve is reported
// before the picture that depends on it, and they are a detour: the stages after
// them read the simplified layout and not the quantized grid, so a model the
// quantizer refuses still has its blocks.
//
// The last three finish the method the way every other one is finished:
//
//   Blocks     the simplified layout as the shared BlockDecomposition, on
//              spline geometry (ZIPLINE/LayoutBlocks.hxx): each shared side
//              fitted once as a cubic B-spline, each block its Coons patch.
//              Drawn as every method's blocks are -- light-blue sides, green
//              macrovertices -- over the whole layout in grey. A component
//              with a T-junction on a side is not a block, since T-junctions
//              are not meshed yet: the junction is a red disk and the
//              component is shaded, and the shading is the part of the model
//              with no block on it, which the log prints as a coverage.
//   Mesh       mesh/BlockQuadMesh on those blocks. The refused components stay
//              shaded and the T-junctions red.
//   Smoothed   mesh::TMOP, with mu at the element corners for the reason every
//              transfinite grid on blocks has it there (TMOPSettings::corners).
//
// A stage that is looked at again shows what it made, also where a later one
// has put something else in its place. Three do: the field's own iteration
// overwrites what it started from, the growth of the separatrices overwrites
// their first steps, and Stage 5b -- the pattern repair in Stage 5, where the
// blocks would leave part of the model uncovered (ZIPLINE::buildBlocks()) --
// puts an edited pattern's field, trace and layouts in the place of the ones
// the stages before it drew. What those need is kept, and it is little: one
// vector, and some polylines.

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <memory>
#include <optional>
#include <sstream>
#include <string>
#include <vector>

#include "ZIPLINE/ConformalField.hxx"
#include "ZIPLINE/ZIPLINE.hxx"
#include "quantization/QuantTMeshConvert.hxx"
#include "quantization/TMeshQuantizer.hxx"
#include "viewer/Export.hxx"
#include "viewer/FieldStages.hxx"
#include "viewer/GL.hxx"
#include "viewer/Geometry.hxx"
#include "viewer/MeshingMode.hxx"
#include "viewer/Render.hxx"

namespace viewer {
namespace {

enum class ZIPLINEPhase {
    MeshOnly = 1,
    CrossField,
    Stepping,
    Separatrices,
    Trace,
    Layout,
    Simplified,
    Quantize,
    Quantized,
    Blocks,
    Mesh,
    Smoothed
};

// ── the colours that mean something ──────────────────────────────────────────

const Legend::Row kGrowing{0.95f, 0.1f, 0.1f, "still growing", Legend::Mark::Line};
const Legend::Row kEnded{0.1f, 0.9f, 0.2f, "ended", Legend::Mark::Line};
const Legend::Row kHanging{0.95f, 0.1f, 0.1f, "T-junction left hanging", Legend::Mark::Disk};
const Legend::Row kTJunction{0.95f, 0.1f, 0.1f, "T-junction on a side", Legend::Mark::Disk};
const Legend::Row kUncovered{1.0f, 0.55f, 0.5f, "component that is not a block", Legend::Mark::Fill};
// drawQuantizedLayout()'s.
const Legend::Row kGridVertex{0.98f, 0.85f, 0.1f, "vertex of the grid", Legend::Mark::Disk};

// The nodes of a layout in the colours drawQuadLayoutNodes() gives them, those
// of its kinds that are there.
Legend layoutNodeLegend(const QuadLayout &layout) {
    using Kind = QuadLayout::NodeKind;
    static const std::vector<std::pair<Kind, Legend::Row>> kinds = {
        {Kind::Singularity, {0.95f, 0.85f, 0.1f, "irregular node", Legend::Mark::Disk}},
        {Kind::BoundaryCorner, {0.95f, 0.55f, 0.1f, "corner of the model", Legend::Mark::Disk}},
        {Kind::BoundaryHit, {0.1f, 0.9f, 0.3f, "separatrix ends on dS", Legend::Mark::Disk}},
        {Kind::Crossing, {0.1f, 0.85f, 0.95f, "two separatrices cross", Legend::Mark::Disk}},
        {Kind::Heteroclinic, {0.85f, 0.1f, 0.85f, "two joined head-on", Legend::Mark::Disk}},
        {Kind::TJunction, {0.2f, 0.4f, 0.95f, "T-junction", Legend::Mark::Disk}},
        {Kind::Dangling, {0.9f, 0.1f, 0.1f, "loose end", Legend::Mark::Disk}},
        {Kind::InterfaceNode, {0.55f, 0.25f, 0.85f, "node of the interfaces", Legend::Mark::Disk}},
        {Kind::InterfaceHit, {0.75f, 0.55f, 0.95f, "separatrix crosses an interface", Legend::Mark::Disk}}};
    Legend l;
    l.title = "nodes of the layout";
    for (const auto &[kind, row] : kinds)
        if (std::any_of(layout.getNodes().begin(), layout.getNodes().end(),
                        [k = kind](const QuadLayout::Node &n) { return n.kind == k; }))
            l.rows.push_back(row);
    return l;
}

// ── small things the stages need ─────────────────────────────────────────────

void drawLineStrip(const std::vector<Point> &pts) {
    glBegin(GL_LINE_STRIP);
    for (const Point &p : pts) glVertex2d(p[0], p[1]);
    glEnd();
}

void drawSeparatrixPaths(const std::vector<Separatrix> &separatrices) {
    lineWidth(3.0f);
    for (const Separatrix &sep : separatrices) {
        if (sep.path.size() < 2) continue;
        const Legend::Row &c = sep.active ? kGrowing : kEnded;
        color3f(c.r, c.g, c.b);
        glBegin(GL_LINE_STRIP);
        for (const TracePoint &tp : sep.path) glVertex2d(tp.global_pos[0], tp.global_pos[1]);
        glEnd();
    }
    lineWidth(1.0f);
}

// The outline of a component, its arcs in the order its darts run in.
std::vector<Point> outlineOf(const QuadLayout &layout, const QuadLayout::Face &face) {
    std::vector<Point> outline;
    for (const int d : face.darts) {
        std::vector<Point> pts = layout.getArcs()[QuadLayout::arcOfDart(d)].pts;
        if (d & 1) std::reverse(pts.begin(), pts.end());
        outline.insert(outline.end(), pts.begin(), pts.end() - 1);
    }
    return outline;
}

// By the winding number, since the outline of a component that is not a disk
// can touch itself.
bool encloses(const std::vector<Point> &outline, const Point &c) {
    int wind = 0;
    for (size_t i = 0; i < outline.size(); ++i) {
        const Point &a = outline[i], &b = outline[(i + 1) % outline.size()];
        if (a[1] <= c[1]) {
            if (b[1] > c[1] && cross2(b - a, c - a) > 0.0) ++wind;
        } else if (b[1] <= c[1] && cross2(b - a, c - a) < 0.0) {
            --wind;
        }
    }
    return wind != 0;
}

// The T-junctions of a simplified layout that its quantization did not resolve.
//
// A T-junction is found structurally -- three arcs meeting in the interior at
// something that is not a singularity, the test of the layout's own report
// (QuadLayout::finish) -- since the stored kind can be stale once chord
// collapses have merged nodes. One that welds is not returned: with every
// incident edge quantized >= 1 the grids on both sides place a tick on the
// junction, and it is a regular vertex of the result. What is left hanging is a
// junction with an incident edge forced to zero, where no tick lands on it and
// no grid line leaves it, or with an arc that never became a T-mesh edge at all:
// it borders a skipped component, where there is no grid to weld with.
std::vector<Point> hangingTJunctions(const QuadLayout &layout, const QuadLayoutQuant &quant) {
    std::vector<Point> hanging;
    for (const QuadLayout::Node &node : layout.getNodes()) {
        if (node.darts.size() != 3 || node.kind == QuadLayout::NodeKind::Singularity) continue;
        bool boundary = false, resolved = true;
        for (const int d : node.darts) {
            const int arc = QuadLayout::arcOfDart(d), e = quant.edgeOfArc[arc];
            boundary = boundary || layout.getArcs()[arc].onBoundary;
            resolved = resolved && e >= 0 && quant.tmesh.edges[e].x > 0;
        }
        if (!boundary && !resolved) hanging.push_back(node.pos);
    }
    return hanging;
}

// ─────────────────────────────────────────────────────────────────────────────

class ZIPLINEMode : public StagedMode<ZIPLINEPhase, BlockMode> {
public:
    using StagedMode::StagedMode;

    // Both the field and its separatrices are shown on the way to where they
    // end. Not past a step that failed, which another frame would only repeat.
    bool animating() const override {
        return growing() || (phase_ == Phase::Stepping && zipline_ && !zipline_->fieldFinished() && blocked().empty());
    }

    std::optional<Progress> progress() const override {
        if (!growing()) return std::nullopt;
        const int all = static_cast<int>(zipline_->getTrace().separatrices.size());
        const int ended = all - zipline_->getTrace().countActive();
        return Progress{static_cast<double>(ended) / std::max(1, all),
                        std::to_string(ended) + " of " + std::to_string(all) + " separatrices ended"};
    }

    void draw() override {
        if (blocksShown()) drawBlocksAndMesh();
        else drawLayout();
    }

    std::vector<Legend> legends() const override;
    std::string caption(bool rightHalf) const override;

    std::vector<Action> actions() override {
        std::vector<Action> all = BlockMode::actions();
        if (networkDrawn()) all.push_back(interfaceToggle());
        if (meshShown() && multiMaterial()) all.push_back(materialToggle());
        return all;
    }

    const BlockDecomposition *decomposition() const override {
        return blocksShown() ? &zipline_->getBlocks().decomposition() : nullptr;
    }
    const geom::Shape *blockShape() const override {
        return blocksShown() ? &zipline_->getBlocks().shape() : nullptr;
    }

protected:
    void computeBlocks() override;
    void reportMesh() override;

    // ZIPLINE has a mesh of its own, and drops the old one itself before it
    // makes another: a mesh that fails leaves none.
    const BlockQuadMesh *blockMesh() const override {
        return zipline_ && zipline_->hasBlockMesh() ? &zipline_->getBlockMesh() : nullptr;
    }
    void makeBlockMesh(const BlockQuadMesh::Options &o) override { zipline_->buildMesh(o); }
    void dropBlockMesh() override {}

private:
    void startTrace();
    void growTrace();
    void buildLayout();
    void simplify();
    void quantize();
    void buildBlocks();
    void reportRepair();
    void findUncovered();

    void drawLayout() const;
    void drawField() const;
    void drawBlocksAndMesh() const;

    // ── what is on screen ────────────────────────────────────────────────────
    bool growing() const {
        return phase_ == Phase::Trace && zipline_ && zipline_->hasTrace() && !grown_ && blocked().empty();
    }
    bool blocksShown() const { return phase_ >= Phase::Blocks && zipline_ && zipline_->hasBlocks(); }
    bool meshShown() const { return phase_ >= Phase::Mesh && blockMesh(); }
    bool multiMaterial() const { return zipline_->getBlocks().getReport().materials > 1; }
    bool gridShown() const { return phase_ >= Phase::Quantized && !blocksShown() && quant_ && quant_->ok; }
    // The network goes under everything up to the quantized grid: it is the
    // input the field was aligned to and the layout has to keep, so the question
    // every one of those pictures answers is whether the curves drawn over it
    // follow it. And over the blocks, for the same question, but not over the
    // elements.
    bool networkDrawn() const {
        return zipline_ && zipline_->hasInterfaces() &&
               ((phase_ >= Phase::CrossField && phase_ < Phase::Quantized) ||
                (phase_ == Phase::Blocks && blocksShown()));
    }

    // ── what the stages before Stage 5b made ─────────────────────────────────
    // The field the separatrices follow: Stage 1b's corrected one where it was
    // built, and the first one where not.
    const CrossField &traceField() const {
        if (!unrepaired_) return zipline_->getTraceField();
        return unrepaired_->corrected ? *unrepaired_->corrected : zipline_->getField();
    }
    const std::vector<Separatrix> &separatrices() const {
        return unrepaired_ ? unrepaired_->separatrices : zipline_->getTrace().separatrices;
    }
    const QuadLayout &layout() const { return unrepaired_ ? unrepaired_->layout : zipline_->getLayout(); }
    const QuadLayout &simplified() const {
        return unrepaired_ ? unrepaired_->simplified : zipline_->getSimplifiedLayout();
    }

    double diagonal() const { return std::hypot(bounds_.maxx - bounds_.minx, bounds_.maxy - bounds_.miny); }

    std::unique_ptr<ZIPLINE> zipline_;
    std::unique_ptr<CrossField> initialField_;   // only what drawVertexCrossField() reads
    std::vector<Separatrix> ports_;              // the separatrices as they were launched
    bool grown_ = false;                         // and have been followed to where they end

    std::optional<QuadLayoutQuant> quant_;       // of simplified()
    std::vector<Point> hanging_;

    bool blocksTried_ = false;
    std::vector<int> uncovered_;                 // triangles of the model with no block on them

    // What Stages 1b to 4 had made before Stage 5b replaced it, and nothing
    // where it had nothing to repair. The layouts are for drawing alone: the
    // trace they were read off is gone.
    struct Pattern {
        std::shared_ptr<const CrossField> corrected;   // null where the first field was traced
        std::vector<Separatrix> separatrices;
        QuadLayout layout, simplified;
    };
    std::optional<Pattern> unrepaired_;
};

// ── the stages ───────────────────────────────────────────────────────────────

void ZIPLINEMode::computeBlocks() {
    if (phase_ >= Phase::CrossField && !zipline_) {
        unblock();
        zipline_ = beginVertexField(mesh_, console_);
        initialField_ = std::make_unique<CrossField>(mesh_);
        initialField_->u_k_prev = zipline_->getField().u_k_prev;
    }
    if (phase_ == Phase::Stepping && !zipline_->fieldFinished()) {
        unblock();
        stepVertexField(*zipline_, console_);
    }
    if (phase_ >= Phase::Separatrices && !zipline_->hasTrace()) startTrace();
    if (phase_ == Phase::Trace && !grown_) growTrace();
    if (phase_ >= Phase::Layout && !zipline_->hasLayout()) buildLayout();
    if (phase_ >= Phase::Simplified && !zipline_->hasSimplification()) simplify();
    if ((phase_ == Phase::Quantize || phase_ == Phase::Quantized) && !quant_) quantize();
    if (phase_ >= Phase::Blocks && !blocksTried_) buildBlocks();
}

// Stage 1b, and Stage 2's ports. The field is finished first
// (ZIPLINE::startTrace()): a 'c' pressed during its iteration would otherwise
// have a field traced that is still moving. The log says so when that is what
// happened.
void ZIPLINEMode::startTrace() {
    unblock();
    const int stepsBefore = zipline_->getStatus().fieldSteps;
    const bool finishing = !zipline_->fieldFinished();
    const Stopwatch watch;
    zipline_->startTrace();
    const std::string took = watch.text();

    const ZIPLINE::Status &st = zipline_->getStatus();
    const SeparatrixTrace &trace = zipline_->getTrace();
    ports_ = trace.separatrices;
    if (finishing) {
        std::ostringstream oss;
        oss << "[MBO] finished the field before tracing it: steps " << stepsBefore << " -> " << st.fieldSteps
            << (st.fieldConverged ? ", converged" : ", out of steps") << ", error " << st.fieldError;
        console_.log(oss.str());
    }
    if (const ConformalField *cf = zipline_->getConformalField(); cf && cf->valid()) {
        const ConformalField::Report &c = cf->getReport();
        std::ostringstream oss;
        oss << "[Second field] the corrected field of docs/quad_layout_pipeline.md Sec. 6: " << c.singularities
            << " singularities (" << c.relocated << " moved off a corner, " << c.dipolesCancelled
            << " dipole(s) cancelled), " << c.holes << " hole(s)";
        for (const double d : c.holeOffsets) oss << " " << std::lround(d * 1800.0 / M_PI) / 10.0;
        if (c.holes) oss << " deg off tangent before alignment";
        console_.log(oss.str());
    } else if (!st.conformalFailure.empty()) {
        console_.log("[Second field] not used: " + st.conformalFailure);
    }
    console_.log("[Separatrices] Initialized " + std::to_string(trace.separatrices.size()) + " separatrices from " +
                 std::to_string(trace.singularities.size()) + " singularities: " + took);
    const SeparatrixTrace::Report &tr = trace.getReport();
    if (tr.interfaceNodes > 0 || trace.getInterfaces()) {
        std::ostringstream oss;
        oss << "[Separatrices] " << tr.interfaceEmitted << " of them from " << tr.interfaceNodes
            << " interface node(s), which absorbed " << tr.absorbedSingularities
            << " singular triangle(s) of the field";
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[Separatrices] Poincare-Hopf: sum of indices "
            << (tr.interiorIndexSum4 + tr.boundaryIndexSum4 + tr.interfaceIndexSum4) << "/4 against "
            << tr.eulerCharacteristic << (tr.poincareHopf ? " [ok]" : " [FAILS]");
        console_.log(oss.str());
    }
}

// Stage 2. A round takes every separatrix that is still going one mean edge
// further, and a frame is a round, or as many of them as take it a hundredth of
// the model further: a fine mesh is not to be watched for longer than a coarse one.
void ZIPLINEMode::growTrace() {
    if (zipline_->getTrace().steps == 0) console_.log("[Trace] Starting separatrix tracing...");
    const long rounds = std::max(1L, std::lround(0.01 * diagonal() / avgEdge_));
    for (long i = 0; i < rounds && !grown_; ++i) grown_ = zipline_->stepTrace();
    if (grown_) console_.log("[Trace] Tracing complete.");
}

// Stage 3: the quad layout the separatrices cut out.
void ZIPLINEMode::buildLayout() {
    unblock();
    // 'c' may be pressed before the last of them has ended.
    if (!grown_) zipline_->finishTrace();
    grown_ = true;

    const Stopwatch watch;
    zipline_->buildLayout();
    const QuadLayout::Report &r = zipline_->getLayout().getReport();
    {
        std::ostringstream oss;
        oss << "[Layout] " << r.faces << " component(s), " << r.quadFaces << " four-sided, " << r.nodes << " node(s), "
            << r.arcs << " arc(s), " << r.tJunctions << " T-junction(s), " << watch.text();
        console_.log(oss.str());
    }
    if (r.arcCrossings || r.danglingEnds) {
        std::ostringstream oss;
        oss << "[Layout] not a valid layout: " << r.arcCrossings << " arc crossing(s) with no node, " << r.danglingEnds
            << " loose end(s)";
        console_.log(oss.str());
    }
}

// Stage 4: Sec. 4, the chords the layout does not need collapsed.
void ZIPLINEMode::simplify() {
    unblock();
    const Stopwatch watch;
    zipline_->simplifyLayout();
    const PartitionSimplify::Report &r = zipline_->getSimplification().getReport();
    const QuadLayout::Report &sl = zipline_->getSimplifiedLayout().getReport();
    {
        std::ostringstream oss;
        oss << "[Simplify] " << r.componentsBefore << " -> " << sl.faces << " component(s) (" << sl.quadFaces
            << " four-sided), " << r.tJunctionsBefore << " -> " << sl.tJunctions << " T-junction(s), over "
            << r.collapses << " chord collapse(s): " << watch.text();
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[Simplify] " << r.blockedByConditions << " chord(s) blocked by Sec. 4's conditions, "
            << r.blockedByEnergy << " by the energy, " << r.rolledBack
            << " collapse(s) undone for breaking Proposition 2";
        console_.log(oss.str());
    }
    if (r.stems.attempted > 0) {
        std::ostringstream oss;
        oss << "[Simplify] Sec. 12: " << r.stems.extended << " of " << r.stems.attempted
            << " T-junction stem(s) traced on to the boundary, " << r.tJunctionsBeforeStems << " -> " << sl.tJunctions
            << " T-junction(s)";
        if (r.stems.attempted > r.stems.extended)
            oss << "; the rest " << r.stems.noBoundary << " never reached it, " << r.stems.tangential
                << " ran alongside a separatrix, " << r.stems.throughNode << " ran into a node, "
                << r.stems.tooManyCrossings << " crossed too many, " << r.stems.invalid << " left a worse layout";
        console_.log(oss.str());
    }
}

// The simplified layout's faces are already the blocks -- Sec. 4 of Viertel et
// al. is a block decomposition in the same sense Sec. 4 of Campen et al. is --
// and its arcs are already shared edges, so the conversion is a relabeling
// rather than the geometric welding the medial axis blocks need. xIdeal is 1 on
// every edge, as it is there: Stage II drives each edge to its minimum and acts
// as an automatic block-merging operator on top of what the chord collapses
// already did.
void ZIPLINEMode::quantize() {
    unblock();
    const QuadLayout &sl = simplified();
    const Stopwatch convert;
    quant_.emplace(makeQuantTMesh(sl));
    QuantTMesh &tmesh = quant_->tmesh;
    {
        std::ostringstream oss;
        oss << "[Trace] T-mesh: " << tmesh.edges.size() << " edges, " << tmesh.faces.size() << " faces, "
            << tmesh.rows.size() << " constraints, from " << sl.getFaces().size() << " components: " << convert.text();
        console_.log(oss.str());
    }
    if (quant_->skippedFaces > 0)
        console_.log("[Trace] " + std::to_string(quant_->skippedFaces) +
                     " component(s) not four-sided, drawn unquantized rather than left as a gap");
    // The report's count is structural (QuadLayout::finish), so it can be
    // trusted after the collapses; the node kinds cannot.
    if (const int tJunctions = sl.getReport().tJunctions; tJunctions > 0)
        console_.log("[Trace] " + std::to_string(tJunctions) +
                     " T-junction(s) in the block structure; the quantized grids weld across a T-junction, so "
                     "each becomes a regular vertex of the result");
    if (!quant_->ok) {
        console_.log("[Trace] Quantization aborted: " + quant_->error);
        return;
    }

    const Stopwatch solve;
    const TMeshQuantizer::Report r = TMeshQuantizer(tmesh).run();
    const std::string took = solve.text();
    int total = 0, longest = 0;
    for (const auto &e : tmesh.edges) {
        total += e.x;
        longest = std::max(longest, e.x);
    }
    {
        std::ostringstream oss;
        oss << "[Trace] Quantized: " << r.stage1Vectors << " stage-I strips, " << r.stage2Moves << "/" << r.stage2Tried
            << " stage-II moves, objective " << std::fixed << std::setprecision(3) << r.objective << ", " << total
            << " quads across the boundary (longest edge " << longest << "): " << took;
        console_.log(oss.str());
    }
    if (r.forcedZeroEdges > 0)
        console_.log("[Trace] " + std::to_string(r.forcedZeroEdges) +
                     " edges are forced to zero by the decomposition itself: no consistent assignment can lift them");
    hanging_ = hangingTJunctions(sl, *quant_);
    if (!hanging_.empty())
        console_.log("[Trace] WARNING: " + std::to_string(hanging_.size()) +
                     " T-junction(s) left hanging by zero edges or skipped components -- shown in red");
    if (!r.consistent) console_.log("[Trace] WARNING: quantization violates the consistency system Ax = 0");
}

// Stage 5, and Stage 5b where its blocks leave part of the model uncovered:
// Sec. 4's partition read as the shared BlockDecomposition on spline geometry
// (ZIPLINE/LayoutBlocks.hxx). A component with a T-junction on a side is not a
// block, since T-junctions are not meshed yet, and the coverage in the log is
// how much of the model is left once those are taken out.
void ZIPLINEMode::buildBlocks() {
    blocksTried_ = true;
    unblock();
    {
        std::shared_ptr<const CrossField> corrected;
        if (zipline_->getStatus().conformalTraced) corrected = zipline_->getConformalField()->crossField();
        unrepaired_.emplace(Pattern{std::move(corrected), zipline_->getTrace().separatrices, zipline_->getLayout(),
                                    zipline_->getSimplifiedLayout()});
    }
    const Stopwatch watch;
    try {
        zipline_->buildBlocks();
    } catch (const std::exception &e) {
        block("Blocks", std::string("FAILED: ") + e.what());
    }
    const std::string took = watch.text();
    const bool repaired = !zipline_->getStatus().repairEdits.empty();
    if (!repaired) unrepaired_.reset();
    if (!blocked().empty()) return;
    if (repaired) reportRepair();
    findUncovered();

    const LayoutBlocks &blocks = zipline_->getBlocks();
    const LayoutBlocks::Report &r = blocks.getReport();
    {
        std::ostringstream oss;
        oss << "[Blocks] " << r.blocks << " block(s) of " << r.faces << " component(s), "
            << blocks.decomposition().edges.size() << " macro edge(s), " << blocks.decomposition().vertices.size()
            << " macrovertex/-ices: " << took;
        console_.log(oss.str());
    }
    if (r.blocks < r.faces) {
        std::ostringstream oss;
        oss << "[Blocks] not blocks: " << r.tJunctionFaces << " with a T-junction on a side (" << r.tJunctions
            << " T-junction(s), in red)";
        if (r.notFourSided > 0) oss << ", " << r.notFourSided << " not four-sided";
        if (r.notDisks > 0) oss << ", " << r.notDisks << " not a disk";
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << std::fixed << std::setprecision(3) << "[Blocks] splines: " << r.fittedArcs
            << " side(s) fitted as cubic B-splines (up to " << r.maxSegmentsUsed << " segments; " << r.meanDeviation
            << " mean, " << r.maxDeviation << " worst deviation, in mean mesh edges), " << r.exactArcs
            << " on the boundary carried exactly";
        if (r.foldedPatches > 0) oss << "; " << r.foldedPatches << " Coons patch(es) fold";
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[Blocks] B-rep: " << r.brepFaces << " face(s), " << r.brepEdges << " edge(s) (" << r.brepSharedEdges
            << " shared, " << r.brepFreeEdges << " free), " << (r.brepValid ? "valid" : "NOT valid");
        if (r.brepFailures > 0) oss << ", " << r.brepFailures << " refused by the kernel";
        console_.log(oss.str());
    }
    for (const std::string &m : r.messages) console_.log("[Blocks] " + m);
    {
        // The number to read the method by, said every time and loudly when it
        // is short: what is not covered is not meshed.
        std::ostringstream oss;
        oss << std::fixed << std::setprecision(1) << "[Blocks] covering " << 100.0 * blocks.coverage()
            << "% of the model";
        if (blocks.coverage() < 0.999)
            oss << " -- the shaded components outlined in grey are the rest, and they get no elements";
        console_.log(oss.str());
        std::cerr << "[Viewer] " << oss.str() << "\n";
    }
    if (r.straddlingBlocks > 0) {
        std::ostringstream oss;
        oss << "[Blocks] " << r.straddlingBlocks << " block(s) sit in more than one of the " << r.materials
            << " material(s): the separatrices follow a cross field that is not aligned to the interfaces, and the "
               "elements in those blocks will straddle one";
        console_.log(oss.str());
    }
    if (blocks.blocks().empty()) block("the mesh not built", "the tracing left no conforming block to mesh");
}

void ZIPLINEMode::reportRepair() {
    const ZIPLINE::Status &st = zipline_->getStatus();
    std::ostringstream oss;
    oss << std::fixed << std::setprecision(2) << "[Stage 5b] pattern repaired: coverage "
        << 100.0 * st.coverageBeforeRepair << "% -> " << 100.0 * zipline_->getBlocks().coverage() << "% with "
        << st.repairEdits.size() << " edit(s) of " << st.repairCandidates << " tried"
        << (st.repairLeftFirstField ? " (they are what built the second field)" : "")
        << "; the blocks are of the repaired trace and layout, and the stages before show the ones it replaced";
    console_.log(oss.str());
    for (const std::string &e : st.repairEdits) console_.log("[Stage 5b]   " + e);
}

// The uncovered area as triangles of the model, by centroid: what the picture
// fills so that it reads as a region rather than as an outline.
void ZIPLINEMode::findUncovered() {
    const QuadLayout &sl = zipline_->getSimplifiedLayout();
    const std::vector<char> &isBlock = zipline_->getBlocks().faceIsBlock();
    for (size_t f = 0; f < sl.getFaces().size(); ++f) {
        if (f < isBlock.size() && isBlock[f]) continue;
        const std::vector<Point> outline = outlineOf(sl, sl.getFaces()[f]);
        if (outline.size() < 3) continue;
        Point lo = outline[0], hi = outline[0];
        for (const Point &p : outline)
            for (int k = 0; k < 2; ++k) {
                lo[k] = std::min(lo[k], p[k]);
                hi[k] = std::max(hi[k], p[k]);
            }
        for (size_t t = 0; t < mesh_->triangles.size(); ++t) {
            const Point c = triangleCentroid(*mesh_, mesh_->triangles[t]);
            if (c[0] < lo[0] || c[0] > hi[0] || c[1] < lo[1] || c[1] > hi[1]) continue;
            if (encloses(outline, c)) uncovered_.push_back(static_cast<int>(t));
        }
    }
}

void ZIPLINEMode::reportMesh() {
    const double coverage = zipline_->getBlocks().coverage();
    if (coverage >= 0.999) return;
    std::ostringstream oss;
    oss << std::fixed << std::setprecision(1) << "[Mesh] " << 100.0 * coverage
        << "% of the model meshed: the shaded components carry a T-junction or are not four-sided";
    console_.log(oss.str());
}

// ── the pictures ─────────────────────────────────────────────────────────────

// Everything up to the blocks: the model, the field on it and, over them, the
// furthest thing the separatrices have been made into.
void ZIPLINEMode::drawLayout() const {
    // The quantized grid is the payoff of its two stages, and the triangulation
    // underneath would only bury it.
    if (phase_ < Phase::Quantized) drawMesh(*mesh_);
    if (!zipline_ || phase_ == Phase::MeshOnly) return;
    if (networkDrawn() && showInterfaces_) drawInterfaceNetwork(zipline_->getInterfaces(), 0.3 * avgEdge_, 3.0f);
    // The crosses answer "why did the separatrices go where they went"; once the
    // grid is up that question is moot, and they too would only clutter it.
    if (phase_ < Phase::Quantized) drawField();

    // Once the layout exists it replaces the separatrices: its arcs are the same
    // curves cut at the nodes, plus the pieces of the boundary that close the
    // components, so drawing both would only double the interior lines and still
    // leave the outline out.
    if (gridShown()) {
        // The integer edge lengths as the quad grid they prescribe: transfinite
        // curves through each component's four sides, and a yellow disk on every
        // vertex of it, interior cell corners included, since after the
        // quantization every crossing of two grid lines is a vertex of the
        // finished decomposition. That covers the block structure's T-junctions
        // too: with every edge quantized >= 1 the grids meeting at one weld
        // flush, and it is a regular vertex of the result and not a defect to
        // flag. Red is only for the ones the quantization could not resolve.
        //
        // Sized by the model and not by the mesh: vertices are as far apart as
        // cells are, and cells scale with the model, so a radius in mesh edges
        // would vanish on any finely meshed one. view_.zoom is 1 at the fitted
        // view and shrinks as the view zooms in, so scaling by it keeps the
        // disks the same size on screen.
        const double radius = 0.010 * diagonal() * view_.zoom;
        drawQuantizedLayout(*quant_, radius);
        for (const Point &p : hanging_) drawDisk3D(p, 1.3 * radius, kHanging.r, kHanging.g, kHanging.b);
    } else if (phase_ >= Phase::Simplified && zipline_->hasSimplification()) {
        drawQuadLayoutArcs(simplified(), 3.0f, 0.95f, 0.2f, 0.2f);
        drawQuadLayoutNodes(simplified(), 0.12 * avgEdge_ * view_.zoom);
    } else if (phase_ >= Phase::Layout && zipline_->hasLayout()) {
        drawQuadLayoutArcs(layout(), 3.0f, 0.95f, 0.2f, 0.2f);
    } else if (phase_ >= Phase::Separatrices && zipline_->hasTrace()) {
        drawSeparatrixPaths(phase_ == Phase::Separatrices ? ports_ : separatrices());
    }
}

// From the separatrices on, the field they follow. The crosses are left out
// while those are growing: the curves are what there is to watch then.
void ZIPLINEMode::drawField() const {
    if (phase_ == Phase::CrossField || zipline_->getStatus().fieldSteps == 0) {
        drawVertexCrossField(*mesh_, *initialField_, scale_);
    } else if (phase_ == Phase::Stepping) {
        drawVertexCrossFieldUK(*mesh_, zipline_->getField(), scale_);
        drawSingularities(*mesh_, zipline_->getField(), 0.5 * avgEdge_);
    } else if (!growing()) {
        drawVertexCrossFieldUK(*mesh_, traceField(), scale_);
    }
}

// What is not a block is shaded and outlined in grey, so that in every one of
// the three stages the shading is exactly the part of the model with no block on
// it -- the coverage in the log, as a picture -- and a red disk sits on every
// T-junction that put a component there.
void ZIPLINEMode::drawBlocksAndMesh() const {
    const LayoutBlocks &blocks = zipline_->getBlocks();
    const QuadLayout &sl = zipline_->getSimplifiedLayout();
    const auto fillUncovered = [&] {
        if (uncovered_.empty()) return;
        glEnable(GL_BLEND);
        glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
        color4f(kUncovered.r, kUncovered.g, kUncovered.b, 0.35f);
        glBegin(GL_TRIANGLES);
        for (const int t : uncovered_)
            for (const int v : mesh_->triangles[t]) glVertex2d(mesh_->vertices[v][0], mesh_->vertices[v][1]);
        glEnd();
    };

    if (meshShown()) {
        fillUncovered();
        color3f(0.55f, 0.55f, 0.6f);
        lineWidth(2.5f);
        for (size_t f = 0; f < sl.getFaces().size(); ++f) {
            if (f < blocks.faceIsBlock().size() && blocks.faceIsBlock()[f]) continue;
            for (const int d : sl.getFaces()[f].darts) drawLineStrip(sl.getArcs()[QuadLayout::arcOfDart(d)].pts);
        }
        lineWidth(1.0f);
        drawMeshStages(showMaterialFill_ && multiMaterial());
    } else {
        // The blocks over the layout in grey, so that the grey showing through
        // is what has no block. The triangulation light, and not in the
        // wireframe colour the earlier stages give it: here it is background,
        // and the blocks and the uncovered fill are what the picture is for.
        drawMeshOverlay(*mesh_, 0.7f, 0.7f, 0.72f, 0.35f, 1.0f);
        drawBoundaryEdges(*mesh_);
        fillUncovered();
        drawQuadLayoutArcs(sl, 2.0f, 0.55f, 0.55f, 0.6f);
        drawBlockDecomposition(blocks.decomposition(), 0.12 * avgEdge_ * view_.zoom, 4.0f);
    }
    if (networkDrawn() && showInterfaces_) drawInterfaceNetwork(zipline_->getInterfaces(), 0.3 * avgEdge_, 2.0f);
    const double radius = std::max(0.25 * avgEdge_, 0.007 * diagonal()) * view_.zoom;
    for (const Point &p : blocks.tJunctionPoints())
        drawDisk3D(p, radius, kTJunction.r, kTJunction.g, kTJunction.b);
}

std::vector<Legend> ZIPLINEMode::legends() const {
    if (!zipline_) return {};
    std::vector<Legend> keys;
    if (blocksShown()) {
        keys = BlockMode::legends();
        Legend rest = meshShown() ? Legend{"not meshed", {}} : blockLegend();
        if (!uncovered_.empty()) rest.rows.push_back(kUncovered);
        if (!zipline_->getBlocks().tJunctionPoints().empty()) rest.rows.push_back(kTJunction);
        if (!rest.rows.empty()) keys.push_back(std::move(rest));
    } else if (gridShown()) {
        if (!hanging_.empty()) keys.push_back({"quantized grid", {kGridVertex, kHanging}});
    } else if (phase_ >= Phase::Simplified && zipline_->hasSimplification()) {
        keys.push_back(layoutNodeLegend(simplified()));
    } else if ((phase_ == Phase::Separatrices || phase_ == Phase::Trace) && zipline_->hasTrace()) {
        keys.push_back({"separatrices", {kGrowing, kEnded}});
    } else if (phase_ == Phase::Stepping) {
        keys.push_back(singularityLegend());
    }
    if (networkDrawn() && showInterfaces_) keys.push_back(interfaceLegend(zipline_->getInterfaces()));
    return keys;
}

std::string ZIPLINEMode::caption(bool) const {
    if (phase_ >= Phase::Quantized && !blocksShown() && quant_ && !quant_->ok)
        return "the partition, not quantized: " + quant_->error;
    if (unrepaired_ && phase_ >= Phase::Separatrices && phase_ < Phase::Blocks)
        return "before Stage 5b repaired the pattern";
    return {};
}

const RegisterMode<ZIPLINEMode> registered(
    {"2", "ZIPLINE", "blocks from the separatrices of an MBO field",
     "Viertel, Osting and Staten (IMR 2019): the separatrices of an MBO cross field cut\n"
     "the model into a quad layout with T-junctions, and collapsing its chords leaves the\n"
     "coarse one. They are traced on a corrected field with the same singularities, and\n"
     "the pattern is repaired where the blocks would leave part of the model uncovered.\n"
     "Any planar model; the interfaces between materials are kept.",
     {"mesh", "MBO crossfield", "MBO stepping", "separatrices", "trace", "quad layout", "simplified partition",
      "Quantization", "Quantized block decomposition", "block decomposition", "quad mesh", "TMOP smoothing"}});

} // namespace
} // namespace viewer
