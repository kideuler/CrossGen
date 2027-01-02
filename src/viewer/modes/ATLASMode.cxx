// ATLASMode.cxx -- ATLAS: blocks by square transport, with no cross field
// integrated anywhere on the way to them.
//
// docs/square_transport_2d_theory_and_implementation.md, Stages 1 to 6, and then
// the two stages every method ends with. Each stage is ATLAS's library code with
// its own defaults; what is decided here is when it runs and what of it is drawn:
//
//   Domain     Stage 1, PlanarDomain: the input validated and tagged, every
//              protected vertex drawn in the colour of the quarter turns its
//              corner takes out of Sec. 4's identity -- which is the cone
//              index the pipelines would give a boundary cone there.
//
//   Field      Stage 1b, ReferenceField: the DualMBO cross field of either
//              pipeline's Stage 0, solved on the input with TORSION's
//              settings, drawn as they draw theirs -- a cross per triangle and
//              a disk at every cone. Nothing is integrated from it: it is the
//              prior the searches are scored against
//              (docs/atlas_crossfield_guidance.md), so this is the one stage
//              that shows what the layout is being asked for before any of it
//              has been decided. ATLAS::run() solves it again for itself.
//
//   Carrier    Stage 2, SquareCarrier: the three-quad split of the input,
//              valid by construction, with every vertex whose valence is not
//              the regular one drawn as a disk in the cones' colours. On any
//              real mesh that is thousands of them, and the picture is the
//              argument for everything after it (CoarseDomain's header).
//
//   Search     Stages 3 to 6: ATLAS::run(), every search in a thread of its
//              own. What is drawn is the search that won, on the carrier it
//              searched -- for a coarse search the coarse re-triangulation of
//              the domain, with the input's own dS under it -- together with
//              the blocks it found there. 'p' swaps in the carrier the search
//              started from, since what Stages 3 and 6 did is the difference
//              between the two.
//
//   Blocks     Stages 4 and 5 on the input: the winning layout realised on
//              the input domain and certified there, drawn as MERIDIAN's
//              patches are -- block sides in light blue, macrovertices as
//              green disks, nothing of the model beneath.
//
//   Mesh       BlockMesh: Sec. 11.2's counts and transfinite interpolation per
//              block, through the block's own certified chart.
//
//   Smoothed   mesh::TMOP on that mesh.
//
// There is no Stage 0c: ATLAS lays a circular inclusion out like any other
// region (Sec. 7.4's annulus is one of its templates), so the mesh is taken as
// it is.

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <optional>
#include <set>
#include <sstream>

#include <QDoubleSpinBox>

#include "ATLAS/ATLAS.hxx"
#include "ATLAS/BlockMesh.hxx"
#include "TORSION/TORSION.hxx"
#include "viewer/MeshingMode.hxx"
#include "viewer/Render.hxx"
#include "viewer/SettingsDialog.hxx"

namespace viewer {
namespace {

enum class ATLASPhase { MeshOnly = 1, Domain, Field, Carrier, Search, Blocks, Mesh, Smoothed };

// The one row of the mesh dialog that is not every method's.
struct ATLASSettings {
    // Whether the interior nodes come through the block's certified chart or
    // from the Coons blend of its sides: the counterpart of the pipelines'
    // spline switch.
    bool useChart = BlockMesh::Options().useChart;
};

// In the colour of drawBoundaryEdges().
const Legend::Row kBoundary{0.7f, 0.7f, 0.7f, "boundary of the model", Legend::Mark::Line};

class ATLASMode : public StagedMode<ATLASPhase, MeshingMode> {
public:
    using StagedMode::StagedMode;

    // The later a stage, the more of the model its picture replaces: the blocks
    // and the meshes are drawn alone, as the pipelines draw theirs.
    void draw() override {
        const bool fill = showMaterialFill_ && multiMaterial_;
        switch (shown()) {
            // After TMOP the same mesh, by the same routine and off the same
            // block walls: what differs between the two pictures is what moved.
            case Phase::Smoothed: drawQuadMesh(*smoothMesh_, *blockMesh_, 1.0f, 2.5f, fill); return;
            case Phase::Mesh:     drawQuadMesh(*blockMesh_, 1.0f, 2.5f, fill); return;
            case Phase::Blocks:   drawBlockDecomposition(*blocks_, 0.30 * avgEdge_, 3.0f); return;
            case Phase::Search: {
                // A coarse carrier's boundary is a polygon inscribed in the
                // input's, so the input's own dS goes under it: what Realisation
                // carries the layout onto.
                const SquareCarrier &C = *searched();
                drawBoundaryEdges(*mesh_);
                drawSquareCarrier(C, 1.25f, 0.0, fill);
                if (ended() && found_) drawBlockDecomposition(*found_, 0.0, 2.5f);
                drawCarrierDefects(C, 0.3 * C.meanEdgeLength());
                return;
            }
            case Phase::Carrier: drawSquareCarrier(*carrier_, 1.0f, 0.3 * carrier_->meanEdgeLength(), fill); return;
            case Phase::Field:
            case Phase::Domain:
            case Phase::MeshOnly: break;
        }

        if (fill) drawMaterialFill(*mesh_, 0.28f);
        drawMesh(*mesh_);
        if (shown() == Phase::MeshOnly) return;
        drawBoundaryEdges(*mesh_);
        // Stage 1's corners are left off while the field is drawn, and that is
        // deliberate rather than tidiness: a protected convex corner and a +1/4
        // cone are both a blue disk -- they are the same index, and the layout
        // has to put a block corner at both -- so with the two layers on top of
        // each other there is no reading which disk came from which stage. The
        // crosses go first and the cones over them, so that a cone is not hidden
        // by the arms of the crosses around it.
        if (shown() == Phase::Field) {
            drawReferenceField(*mesh_, *field_, scale_);
            drawReferenceCones(*field_, 0.5 * avgEdge_);
        } else {
            drawPlanarDomain(*domain_, 0.5 * avgEdge_);
        }
    }

    std::vector<Legend> legends() const override {
        switch (shown()) {
            case Phase::MeshOnly: break;
            case Phase::Domain:   return {cornerLegend(*domain_)};
            case Phase::Field:    return {referenceFieldLegend(*field_)};
            case Phase::Carrier:  return {defectLegend(*carrier_)};
            case Phase::Search: {
                // dS is a line of its own only under a coarse carrier.
                Legend key{"winning search", {}};
                if (ended() && found_) key.rows.push_back(blockLegend().rows.front());
                if (atlas_->getChosen().coarse) key.rows.push_back(kBoundary);
                return {defectLegend(*searched()), key};
            }
            case Phase::Blocks:   return {blockLegend()};
            case Phase::Mesh:
            case Phase::Smoothed: return {quadMeshLegend(!multiMaterial_)};
        }
        return {};
    }

    std::string caption(bool) const override {
        if (shown() != Phase::Search) return {};
        return ended() ? "the carrier the search ended on, with its blocks" : "the carrier the search started from";
    }

    std::vector<Action> actions() override {
        std::vector<Action> all = MeshingMode::actions();
        if (shown() == Phase::Search && atlas_->getChosen().initial && atlas_->getChosen().best)
            all.push_back(toggle(Qt::Key_P, "Carrier it started from", showInitial_,
                                 "Stage 2's carrier on the domain the winning search ran on, before\n"
                                 "Stages 3 and 6 rewrote it, in place of the one the search ended on."));
        // The blocks are drawn alone, and have nothing in them to fill.
        if (multiMaterial_ && shown() != Phase::Blocks) all.push_back(materialToggle());
        return all;
    }

    const BlockDecomposition *decomposition() const override {
        return phase_ >= Phase::Blocks && blocks_ ? &*blocks_ : nullptr;
    }

protected:
    void computeBlocks() override {
        if (phase_ >= Phase::Domain && first(Phase::Domain)) tagDomain();
        // Stage 1b is the one stage that nothing after it reads -- the searches
        // solve their own -- so it is for its picture, and waits until that is
        // the one asked for.
        if (phase_ == Phase::Field && first(Phase::Field)) solveField();
        if (phase_ >= Phase::Carrier && first(Phase::Carrier)) splitTriangles();
        if (phase_ >= Phase::Search && first(Phase::Search)) search();
        if (phase_ >= Phase::Blocks && haveBlocks() && first(Phase::Blocks)) reportBlocks();
    }

    bool haveBlocks() const override { return atlas_ && atlas_->hasCover(); }
    bool askMesh() override;
    void buildMesh() override;
    bool haveFinishedMesh() const override { return blockMesh_.has_value(); }
    mesh::QuadMesh finishedMesh(const mesh::QuadMesh::Options &o) const override {
        return mesh::QuadMesh::from(*blockMesh_, o);
    }

private:
    // The stage whose picture is on screen: the current one's, or where that one
    // had nothing to show the last before it that did, so that the window is
    // never blank. Everything that describes the picture asks this.
    Phase shown() const {
        if (phase_ >= Phase::Mesh && blockMesh_)
            return phase_ == Phase::Smoothed && smoothMesh_ ? Phase::Smoothed : Phase::Mesh;
        if (phase_ >= Phase::Blocks && blocks_) return Phase::Blocks;
        if (phase_ == Phase::Search && searched()) return Phase::Search;
        if (phase_ >= Phase::Carrier && carrier_) return Phase::Carrier;
        if (phase_ == Phase::Field && field_) return Phase::Field;
        return phase_ >= Phase::Domain && domain_ ? Phase::Domain : Phase::MeshOnly;
    }

    // The winning search's carrier, as it ended or, by 'p', as it began; the
    // other one where that does not exist, and null before there is a winner.
    const SquareCarrier *searched() const {
        if (!haveBlocks()) return nullptr;
        const ATLAS::Search &s = atlas_->getChosen();
        const SquareCarrier *C = showInitial_ ? s.initial.get() : s.best.get();
        return C ? C : s.best ? s.best.get() : s.initial.get();
    }
    bool ended() const { return searched() == atlas_->getChosen().best.get(); }

    // True once for every stage: one that failed has said so, and is not tried
    // again at each command after it.
    bool first(Phase p) { return tried_.insert(p).second; }

    void tagDomain();
    void solveField();
    void splitTriangles();
    void search();
    void reportBlocks();

    ATLASSettings &settings_ = ws_.settings<ATLASSettings>();
    std::set<Phase> tried_;
    bool showInitial_ = false;

    // The carrier points at the domain and the mesh at the cover's carrier,
    // which atlas_ owns along with its own copies of everything before it, so
    // they are declared in that order and destroyed the other way round.
    std::optional<PlanarDomain>   domain_;
    std::optional<ReferenceField> field_;
    std::optional<SquareCarrier>  carrier_;
    std::optional<ATLAS>          atlas_;
    // The winning layout as the shared BlockDecomposition: on the input, and on
    // the carrier it was found on.
    std::optional<BlockDecomposition> blocks_, found_;
    std::optional<BlockMesh>      blockMesh_;
};

// Stage 1 on its own: validate and tag the domain.
void ATLASMode::tagDomain() {
    unblock();
    const Stopwatch watch;
    try {
        domain_.emplace(*mesh_, ATLAS::Options().domain);
    } catch (const std::exception &e) {
        domain_.reset();
        block("Stage 1 failed", e.what());
        return;
    }
    const PlanarDomain::Report &r = domain_->getReport();
    {
        std::ostringstream oss;
        oss << "[Domain] Stage 1: " << r.vertices << " vertices, " << r.triangles << " triangles; " << r.components
            << " component(s), " << r.loops << " boundary loop(s), " << r.holes << " hole(s), " << watch.text();
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[Domain] protected: " << r.boundaryCorners << " boundary corner(s)";
        if (r.materials > 1) {
            oss << ", " << r.interfaceJunctions << " junction(s), " << r.interfaceLandings << " landing(s), "
                << r.interfaceKinks << " kink(s) on " << r.interfaceEdges << " interface edge(s) between "
                << r.materials << " materials";
        }
        console_.log(oss.str());
    }
    for (const std::string &m : r.messages) console_.log("[Domain] " + m);
    {
        std::ostringstream oss;
        oss << "[Domain] Stage 1 "
            << (r.valid ? "validates: a planar domain as Sec. 1.1 asks [PASS]" : "does not validate [FAIL]");
        console_.log(oss.str());
        std::cerr << "[Viewer] " << oss.str() << "\n";
    }
    if (!r.valid) {
        block("Stage 1 failed", "the mesh is not a domain Sec. 1.1 accepts");
        return;
    }
    console_.log("[Domain] a disk at every protected vertex, coloured by the quarter turns its corner "
                 "takes out of Sec. 4's identity -- a cone's index, in the cones' colours");
}

// Stage 1b on its own: the reference cross field
// (docs/atlas_crossfield_guidance.md, Sec. 3). The solve is either pipeline's
// Stage 0 -- DualMBO with the orthogonal penalty, gamma = 10 and the
// tau-continuation -- on the input mesh with the domain's interfaces as
// aligned edges, and it is the same solve ATLAS::run() does for itself at this
// stage. It is made here so that the stage has something to draw, and so that
// the log says what the search is about to be asked for before it is asked.
void ATLASMode::solveField() {
    if (!domain_ || !domain_->getReport().valid) {
        block("Stage 1b not built", "Stage 1 did not validate the domain");
        return;
    }
    unblock();
    const ATLAS::Options o;
    if (o.field.reference != ATLAS::Options::Field::Reference::DualMBO) {
        console_.log("[Field] Stage 1b: ATLAS is configured for the harmonic reference, so there is "
                     "no DualMBO field to show; the searches score their layouts against "
                     "CoarseDomain::crossAngle");
        return;
    }
    console_.log("[Field] Stage 1b: solving the reference cross field (DualMBO, TORSION's Stage 0 settings)");

    std::vector<int> interfaceEdges;
    for (int e = 0; e < static_cast<int>(domain_->interfaceEdge.size()); ++e)
        if (domain_->interfaceEdge[e]) interfaceEdges.push_back(e);
    // Without the field the searches still run, unguided, so a failure here is
    // said and does not stop the stages after it.
    try {
        field_.emplace(mesh_, interfaceEdges, o.field.solve);
    } catch (const std::exception &e) {
        field_.reset();
        console_.log(std::string("[Field] Stage 1b failed: ") + e.what() +
                     "; the searches would run without a field");
        return;
    }

    const ReferenceField::Report &r = field_->getReport();
    for (const std::string &m : r.messages) console_.log("[Field] " + m);
    if (!r.built) {
        console_.log("[Field] Stage 1b: no reference field (" + r.reason + "); the searches would run without one");
        field_.reset();
        return;
    }
    {
        std::ostringstream oss;
        oss << "[Field] Stage 1b: DualMBO on " << r.triangles << " triangles, " << r.levels << " tau level(s), "
            << r.steps << " step(s), " << (r.converged ? "converged" : "not converged") << ", "
            << formatMs(1000.0 * r.seconds);
        console_.log(oss.str());
    }
    {
        // The dipole count is worth its line: a +1/-1 pair the smoothest field
        // happens to carry leaves every region's index where it was, and a
        // carrier asked to reproduce it would have to carry a dislocation --
        // the defect v1 of ATLAS stalled on (CavityRewrite's header).
        std::ostringstream oss;
        oss << "[Field] cones: +" << r.rawPlus << " / -" << r.rawMinus << " found";
        if (r.dipoleUnits > 0)
            oss << ", " << r.dipoleUnits << " cancelled as dipoles -> +" << r.conesPlus << " / -" << r.conesMinus;
        console_.log(oss.str());
    }
    {
        // The scale the two terms are read on, said once here rather than at
        // every search: E_dir is area-normalised so that the coarse carriers,
        // their realisations and the fine one are comparable, and w_dir turns
        // it into the annealer's unit, which is blocks.
        std::ostringstream oss;
        oss << "[Field] lookup grid " << r.gridNx << " x " << r.gridNy
            << "; E_dir is area-normalised (0.01 is the whole domain about 3 degrees off) and weighted "
            << "by w_dir = " << std::fixed << std::setprecision(1) << o.field.wDir << " block(s)";
        console_.log(oss.str());
    }
    console_.log("[Field] a cross per triangle, and a disk at every cone the layout is asked to "
                 "reproduce: blue where a valence-3 vertex belongs, red where a valence-5 one does. "
                 "A +1/4 that ends up on the boundary instead is a block corner on a smooth arc, "
                 "which is what E_sing's weights exist to stop. Stage 1's corners are off while "
                 "this is drawn: a convex corner is a blue disk too, and the two would not be "
                 "tellable apart");
    std::cerr << "[Viewer] [Field] Stage 1b: +" << r.conesPlus << " / -" << r.conesMinus << " cone(s)\n";
}

// Stage 2 on its own: the three-quad split, which is the guaranteed incumbent.
void ATLASMode::splitTriangles() {
    if (!domain_ || !domain_->getReport().valid) {
        block("Stage 2 not built", "Stage 1 did not validate the domain");
        return;
    }
    unblock();
    const Stopwatch watch;
    carrier_.emplace(*domain_, ATLAS::Options().carrier);
    const SquareCarrier::Report &r = carrier_->validate();
    {
        std::ostringstream oss;
        oss << "[Carrier] Stage 2: " << r.cells << " cells from " << r.sourceTriangles << " triangles, three each, on "
            << r.vertices << " vertices, " << watch.text();
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[Carrier] Sec. 3.1: every corner determinant / 2A_T in [" << std::fixed << std::setprecision(4)
            << r.minCornerDetRatio << ", " << r.maxCornerDetRatio << "], " << r.jacobianBoundViolations
            << " outside (1/12, 1/4); scaled Jacobian " << r.minScaledJacobian << " worst";
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[Carrier] irregular: " << r.irregularInterior << " inside, " << r.irregularBoundary
            << " on dS, total valence defect " << r.totalDefect << "; Sec. 4: " << r.eulerLHS << " = " << r.eulerRHS
            << (r.eulerHolds ? " [PASS]" : " [FAIL]");
        console_.log(oss.str());
    }
    for (const std::string &m : r.messages) console_.log("[Carrier] " + m);
    {
        std::ostringstream oss;
        oss << "[Carrier] Stage 2 " << (r.valid ? "validates" : "does not validate") << ": the singleton "
            << "blocking, " << r.cells << " blocks, is the incumbent " << (r.valid ? "[PASS]" : "[FAIL]");
        console_.log(oss.str());
        std::cerr << "[Viewer] " << oss.str() << "\n";
    }
    if (!r.valid) {
        block("Stage 2 failed", "the three-quad carrier does not validate");
        return;
    }
    console_.log("[Carrier] a disk at every vertex of the wrong valence for where it is: the "
                 "singularities the carrier inherits from the triangulation (Sec. 8.1)");
}

// Stages 1 to 6 in one call: ATLAS::run() and all of its searches.
void ATLASMode::search() {
    if (!carrier_ || !carrier_->getReport().valid) {
        block("Stages 3-6 not run", "Stage 2 did not validate the carrier");
        return;
    }
    unblock();
    const ATLAS::Options o;
    {
        // The searches ATLAS::run() sets up: one on the fine carrier, and one
        // for every spacing and seed of the coarse ones, whatever the number of
        // materials.
        const int coarse = o.coarse ? static_cast<int>(o.coarseSpacings.size()) * std::max(1, o.coarseSeeds) : 0;
        std::ostringstream oss;
        oss << "[Search] running Stages 3-6: the fine search";
        if (coarse > 0) oss << " and " << coarse << " coarse one(s), in parallel threads";
        console_.log(oss.str());
    }
    const Stopwatch watch;
    bool ok = false;
    try {
        atlas_.emplace(mesh_, o);
        ok = atlas_->run();
    } catch (const std::exception &e) {
        atlas_.reset();
        block("Stages 3-6 failed", e.what());
        return;
    }
    const double seconds = watch.ms() / 1000.0;

    // One line per search, the winner marked: which kind of carrier the layout
    // came from is the first thing to know about it.
    const ATLAS::Status &st = atlas_->getStatus();
    for (int i = 0; i < atlas_->numSearches(); ++i) {
        const ATLAS::Search &sr = atlas_->getSearch(i);
        std::ostringstream oss;
        oss << "[Search] " << sr.name << ": ";
        if (sr.succeeded()) oss << sr.finalCover()->getReport().blocks << " block(s)";
        else oss << "no valid cover";
        if (sr.coarse && sr.coarseDomain) {
            oss << " from a coarse domain of " << sr.coarseDomain->getReport().triangles << " triangles";
            if (sr.realised) oss << (sr.realisedReport.valid ? ", realised on the input" : ", did not realise");
        }
        // A safety cap that only a busy machine runs into, and then the layout
        // no longer depends on the seed alone.
        if (sr.rewrite && sr.annealed && sr.rewrite->getAnnealReport().timedOut) oss << ", cut short by its time limit";
        if (i == st.chosen) oss << "  <- chosen";
        console_.log(oss.str());
    }
    // A run that passed none of Sec. 13.2's gates can still hand back the fine
    // search's cover, and then there are blocks to look at, and to mesh, under
    // the line that says what is wrong with them.
    if (atlas_->hasCover()) {
        blocks_ = atlas_->getCover().blockDecomposition();
        if (const auto &cover = atlas_->getChosen().bestCover) found_ = cover->blockDecomposition();
    }
    if (!ok || !atlas_->hasCover()) {
        block("Stages 3-6 found no cover", "no search produced a valid conforming blocking");
        return;
    }
    const ATLAS::Search &s = atlas_->getChosen();
    if (s.rewrite && s.annealed) {
        const CavityRewrite::AnnealReport &ar = s.rewrite->getAnnealReport();
        std::ostringstream oss;
        oss << "[Search] Stage 6 annealed: " << ar.moves << " move(s), " << ar.accepted << " accepted; base patches "
            << ar.blocksBefore << " -> " << ar.blocksAfter;
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[Search] the " << s.name << " search wins with " << st.bestBlocks << " block(s) (objective "
            << std::fixed << std::setprecision(2) << st.bestObjective << "), " << std::setprecision(1) << seconds
            << " s in all";
        console_.log(oss.str());
        std::cerr << "[Viewer] " << oss.str() << "\n";
    }
    console_.log(s.coarse ? "[Search] drawn: its coarse carrier, the input's dS in grey, block sides in blue. "
                            "Press 'p' for where it started"
                          : "[Search] drawn: its carrier, block sides in blue. Press 'p' for where it started");
}

// The chosen cover on the input.
void ATLASMode::reportBlocks() {
    const ATLAS::Search &s = atlas_->getChosen();
    const SquareCarrier &C = atlas_->getCarrier();
    const BlockCover::Report &br = atlas_->getCover().getReport();
    {
        std::ostringstream oss;
        oss << "[Blocks] " << br.blocks << " block(s) over " << C.numCells() << " cell(s) of the "
            << (s.coarse ? "realised" : "fine") << " carrier; " << br.macroVertices << " macrovertices ("
            << br.irregularMacroVertices << " irregular), " << br.macroEdges << " macro edges";
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[Blocks] the carrier " << (C.getReport().valid ? "passes" : "fails")
            << " Stage 2's validate() on the input; scaled Jacobian " << std::fixed << std::setprecision(4)
            << C.getReport().minScaledJacobian << " worst " << (C.getReport().valid ? "[PASS]" : "[FAIL]");
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[Blocks] Sec. 13.2: every cell in one block, every side dS or one neighbour's, no T-junction, "
            << "every protected vertex a corner, Sec. 4 " << br.eulerLHS << " = " << br.eulerRHS << ": "
            << (br.valid ? "a conforming blocking [PASS]" : "not conforming [FAIL]");
        console_.log(oss.str());
        std::cerr << "[Viewer] " << oss.str() << "\n";
    }
    console_.log("[Blocks] block sides in light blue, macrovertices in green. Press 'c' to mesh the blocks");
}

// The rows every mesh dialog has, and the chart switch where Stage 10's has its
// splines.
bool ATLASMode::askMesh() {
    return askBlockMesh(*blocks_, "ATLAS — quadrilateral mesh on the blocks",
                        "Transfinite interpolation per block. Only a block that folds is smoothed, by Stage 10's "
                        "Winslow pass.",
                        [this](SettingsDialog &d) {
        d.toggle("place the interior nodes through the blocks' charts", settings_, &ATLASSettings::useChart,
                 "On, the four sides' chart coordinates are blended by transfinite\n"
                 "interpolation and each block's certified chart -- its carrier cells, a\n"
                 "valid piecewise-bilinear map (Sec. 5.3) -- is evaluated there, as Stage 10\n"
                 "evaluates its spline patches. Off, the interior is the Coons blend of the\n"
                 "four sides' points, with no chart trusted inside the block.");
    });
}

// BlockMesh at the dialog's settings, reported line for line as Stage 10 is.
void ATLASMode::buildMesh() {
    blockMesh_.reset();

    BlockMesh::Options mo;
    mo.targetEdgeLength = meshSettings_.target;
    mo.minIntervals     = meshSettings_.minEdges;
    mo.maxIntervals     = meshSettings_.maxEdges;
    mo.useChart         = settings_.useChart;
    // Stage 10's selective Winslow pass at the pipelines' setting, so that the
    // mesh TMOP is handed, and the quality reported for it, are the same kind of
    // thing for every method.
    mo.smoothingPasses    = TORSION::Options().quadSmoothingPasses;
    mo.smoothingThreshold = TORSION::Options().quadSmoothingThreshold;

    const Stopwatch watch;
    try {
        blockMesh_.emplace(atlas_->getCover(), mo);
    } catch (const std::exception &e) {
        blockMesh_.reset();
        block("the mesh failed", e.what());
        return;
    }

    const BlockMesh::Report &r = blockMesh_->getReport();
    {
        std::ostringstream oss;
        oss << "[Mesh] " << r.quads << " quad(s) on " << r.vertices << " vertices over " << r.blocks
            << " block(s), " << watch.text();
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[Mesh] " << r.chords << " chord(s) over " << r.arcsAssigned << " macro edge(s), " << r.minIntervals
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
        oss << "[Mesh] Sec. 11.3: every boundary node on dS, the edges between them within " << std::fixed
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
    console_.log("[Mesh] transfinite grid: grey is a mesh edge, blue a block wall, red a folded element. "
                 "Press 'c' to smooth it, 'e' to mesh again at another target");
}

const RegisterMode<ATLASMode> registered(
    {"8", "ATLAS", "square-transport blocks, found by search",
     "Every triangle split into three quads is a valid blocking already; ATLAS rewrites\n"
     "it, cavity by cavity, until few blocks are left, and certifies what it ends on\n"
     "(docs/square_transport_2d_theory_and_implementation.md, Stages 1 to 6). No field is\n"
     "integrated: a cross field only scores the searches. Any planar domain, of one\n"
     "material or several.",
     {"mesh", "planar domain (Stage 1, Sec. 1.1)", "reference cross field (Stage 1b, guidance note Sec. 3)",
      "three-quad carrier (Stage 2, Sec. 3)", "search and rewrite (Stages 3-6, Secs. 7, 8)",
      "blocks on the input (Stages 4-5, Secs. 5, 6)", "quadrilateral mesh (Secs. 11.2, 11.3)",
      "TMOP smoothing (mesh::TMOP)"}});

} // namespace
} // namespace viewer
