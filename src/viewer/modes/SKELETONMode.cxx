// SKELETONMode.cxx -- quad meshing from the medial axis: Cheny et al., "Planar
// quad meshing with guarantees", as docs/medial_axis.md specifies it.
//
// One stage for each of the SKELETON class's (SKELETON/SKELETON.hxx), which is
// what TestSKELETON runs too, so that a model comes out the same here as on the
// command line:
//
//   Triangulation  Steps 1-2: dS's own vertices, constrained Delaunay
//   MedialAxis     Steps 3-4: the polygonal dual complex, simplified; sharp
//                  convex corners red, concave ones orange
//   Map            Step 5: phi drawn as its medial radii, blue where it is
//                  bijective, magenta on the polar sections
//   TMesh          Steps 6-8: each zone tinted by the template its coarse edge
//                  took (Fig. 17), the template walls, the downsampled axis
//   Quantized      Steps 9-10: the T-mesh quantized with Prop. 1's
//                  requirements, and the quad mesh at the target size h those
//                  lengths prescribe -- where the paper ends
//
// and then the three every other method is finished with:
//
//   Blocks     that mesh's base complex as the shared BlockDecomposition
//              (SKELETON/BaseComplex.hxx): its singular vertices and the
//              model's corners, and the grid lines through them, read off the
//              Step 10 mesh refined 4 x 4 and smoothed by TMOP so that the
//              sides are smooth curves (SKELETON::Options::blockSmoothing).
//              Drawn as every method's blocks are -- light-blue sides, green
//              macrovertices -- over that smoothed grid in grey, with any
//              patch that did not come out as a block shaded, as ZIPLINE
//              shades the components it refuses.
//   Mesh       mesh/BlockQuadMesh on those blocks, at the target edge length
//              every method shares
//   Smoothed   mesh::TMOP, with mu at the element corners as for every
//              transfinite grid on blocks. Not SKELETON::smooth(), but the
//              dialog and the solve every method shares.

#include <algorithm>
#include <array>
#include <iomanip>
#include <iostream>
#include <optional>
#include <sstream>
#include <string>
#include <vector>

#include "SKELETON/SKELETON.hxx"
#include "viewer/Export.hxx"
#include "viewer/GL.hxx"
#include "viewer/MeshingMode.hxx"
#include "viewer/Render.hxx"

namespace viewer {
namespace {

enum class SKELETONPhase { MeshOnly = 1, Triangulation, MedialAxis, Map, TMesh, Quantized, Blocks, Mesh, Smoothed };

// The colours of the pictures below that mean something, each one a row of its
// key and what the drawing takes the colour from.
const Legend::Row kSharpCorner{0.95f, 0.2f, 0.2f, "sharp convex corner, below 135°", Legend::Mark::Disk};
const Legend::Row kConcaveCorner{0.95f, 0.5f, 0.1f, "concave, above 180°", Legend::Mark::Disk};
const Legend::Row kRadius{0.35f, 0.55f, 0.95f, "bijective", Legend::Mark::Line};
const Legend::Row kPolarRadius{0.9f, 0.25f, 0.9f, "polar section, at an axis endpoint", Legend::Mark::Line};
const Legend::Row kUncovered = uncoveredRow("patch that is not a block");
// drawMedialAxis()'s own, for a circumcentre that is not on the axis at all.
const Legend::Row kOutside{0.95f, 0.1f, 0.1f, "vertex outside the model", Legend::Mark::Disk};

// The four templates of Fig. 17 in the colours drawMedialTMesh() tints their
// faces with. A coarse edge takes its template by the medial angle, or by the
// kind of endpoint it ends in (Step 7).
const Legend kTemplates{"templates",
                        {{0.15f, 0.85f, 0.25f, "medial angle 135° or more, 2 faces"},
                         {0.95f, 0.25f, 0.20f, "medial angle below 135°, 3 faces"},
                         {0.30f, 0.50f, 0.95f, "axis ends in a corner, 4 faces"},
                         {0.80f, 0.30f, 0.95f, "axis ends in a round cap, 3 faces"}}};

class SKELETONMode : public StagedMode<SKELETONPhase, BlockMode> {
public:
    using StagedMode::StagedMode;

    void draw() override {
        switch (shown()) {
            case Phase::MeshOnly:      return drawMesh(*mesh_);
            case Phase::Triangulation: return drawMesh(skeleton_.getTriangulation());
            case Phase::MedialAxis:    return drawCorneredAxis();
            case Phase::Map:           return drawMap();
            case Phase::TMesh:         return drawTMesh();
            // By the routine every other method's mesh is drawn with. A T-mesh
            // face whose length collapsed to zero is gone from it, welded into
            // its neighbours, so the mesh -- not the per-face grids -- is the
            // thing to look at.
            case Phase::Quantized:     return drawQuadMesh(*quads_, nullptr, nullptr, 1.0f, 2.5f);
            case Phase::Blocks:        return drawBlocks();
            case Phase::Mesh:
            case Phase::Smoothed:
                fillUncovered();
                drawMeshStages(false);
        }
    }

    std::vector<Legend> legends() const override {
        std::vector<Legend> keys;
        switch (shown()) {
            case Phase::MedialAxis:
                keys.push_back({"boundary vertices", {kSharpCorner, kConcaveCorner}});
                if (axisLeavesModel()) keys.push_back({"medial axis", {kOutside}});
                break;
            case Phase::Map:
                keys.push_back({"medial radii", {kRadius, kPolarRadius}});
                if (axisLeavesModel()) keys.push_back({"medial axis", {kOutside}});
                break;
            case Phase::TMesh: keys.push_back(kTemplates); break;
            case Phase::Blocks:
                keys.push_back(blockLegend());
                if (uncovered()) keys.back().rows.push_back(kUncovered);
                break;
            case Phase::Mesh:
            case Phase::Smoothed:
                keys = BlockMode::legends();
                if (uncovered()) keys.push_back({"not meshed", {kUncovered}});
                break;
            default: break;
        }
        return keys;
    }

    const BlockDecomposition *decomposition() const override {
        return phase_ >= Phase::Blocks && skeleton_.hasBlocks() ? &skeleton_.getDecomposition() : nullptr;
    }
    // The Step 10 mesh as well, which is what the paper hands over.
    bool hasQuadMesh() const override {
        return phase_ == Phase::Quantized ? quads_.has_value() : BlockMode::hasQuadMesh();
    }
    mesh::QuadMesh quadMesh() const override {
        return phase_ == Phase::Quantized && quads_ ? *quads_ : BlockMode::quadMesh();
    }

protected:
    // Each stage once, and only on what the one before it left.
    void computeBlocks() override {
        if (due(Phase::Triangulation)) triangulate();
        if (due(Phase::MedialAxis) && skeleton_.hasTriangulation()) buildAxis();
        if (due(Phase::Map) && skeleton_.hasAxis()) buildMap();
        if (due(Phase::TMesh) && skeleton_.hasMap()) buildTMesh();
        if (due(Phase::Quantized) && skeleton_.hasTMesh()) quantize();
        if (due(Phase::Blocks) && skeleton_.hasQuadMesh()) buildBlocks();
    }

    // The mesh on the blocks is the class's own stage as well; running it again
    // discards the one before.
    const BlockQuadMesh *blockMesh() const override {
        return skeleton_.hasBlockMesh() ? &skeleton_.getBlockMesh() : nullptr;
    }
    void makeBlockMesh(const BlockQuadMesh::Options &o) override {
        if (!skeleton_.buildMesh(o)) block("the mesh not built", "there was no block to mesh");
    }
    void dropBlockMesh() override {}

    // That mesh is counter-clockwise by construction, so an element of negative
    // area is folded, and has to reach TMOP folded rather than turned round
    // (SKELETON::smooth() says why). The same goes for the folds TMOP's dialog
    // counts and for the file the mesh is written to, which are finishedMesh()'s.
    bool keepOrientation() const override { return true; }
    mesh::QuadMesh finishedMesh(const mesh::QuadMesh::Options &o) const override {
        mesh::QuadMesh::Options kept = o;
        kept.keepOrientation = true;
        return BlockMode::finishedMesh(kept);
    }

private:
    // Whether the stage is to be run now: once it is reached, and one time only,
    // since one that refused would refuse again at every command.
    bool due(Phase p) {
        if (phase_ < p || tried_ >= p) return false;
        tried_ = p;
        return true;
    }

    // What there is a picture of: the stage on screen, or where that one has
    // left nothing the last one before it that did.
    Phase shown() const {
        if (phase_ >= Phase::Mesh && skeleton_.hasBlockMesh()) return phase_;
        if (phase_ >= Phase::Blocks && skeleton_.hasBlocks()) return Phase::Blocks;
        if (phase_ >= Phase::Quantized && quads_) return Phase::Quantized;
        if (phase_ >= Phase::TMesh && skeleton_.hasTMesh()) return Phase::TMesh;
        if (phase_ >= Phase::Map && skeleton_.hasMap()) return Phase::Map;
        if (phase_ >= Phase::MedialAxis && skeleton_.hasAxis()) return Phase::MedialAxis;
        if (phase_ >= Phase::Triangulation && skeleton_.hasTriangulation()) return Phase::Triangulation;
        return Phase::MeshOnly;
    }
    bool axisLeavesModel() const {
        const auto &vertices = skeleton_.getAxis().medialVertices;
        return std::any_of(vertices.begin(), vertices.end(), [](const auto &v) { return !v.insideDomain; });
    }
    bool uncovered() const { return skeleton_.getBlocks().getReport().badPatches > 0; }

    // ── Steps 1-2 ────────────────────────────────────────────────────────────
    void triangulate() {
        const Stopwatch watch;
        try {
            skeleton_.triangulate();
        } catch (const std::exception &e) {
            block("SKELETON", std::string("Steps 1-2 FAILED: ") + e.what());
            return;
        }
        const std::string took = watch.text();
        const Mesh &tri = skeleton_.getTriangulation();
        std::ostringstream oss;
        oss << "[SKELETON] Delaunay triangulation of dS: " << tri.triangles.size() << " triangles, "
            << tri.vertices.size() << " vertices, " << skeleton_.getStatus().boundaryLoops << " boundary loop(s), "
            << skeleton_.getStatus().corners << " corner(s): " << took;
        console_.log(oss.str());
        if (ws_.model.multiMaterial())
            console_.log("[SKELETON] the material interfaces are not honoured: Steps 1-2 see dS only, and the "
                         "model is meshed as one material");
    }

    // ── Steps 3-4 ────────────────────────────────────────────────────────────
    void buildAxis() {
        const Stopwatch watch;
        skeleton_.buildAxis();
        const std::string took = watch.text();
        const MedialAxis &ma = skeleton_.getAxis();
        const SKELETON::Status &status = skeleton_.getStatus();
        {
            std::ostringstream oss;
            oss << "[SKELETON] Medial axis: " << status.rawMedialVertices << " -> " << ma.medialVertices.size()
                << " vertices, " << status.rawMedialEdges << " -> " << ma.medialEdges.size()
                << " edges, target size h " << std::fixed << std::setprecision(3) << status.targetSize << ": " << took;
            console_.log(oss.str());
        }
        {
            // Step 4 of docs/medial_axis.md: the topological noise pruned and
            // flattened by moving boundary vertices within delta_max.
            const auto &ss = ma.simplifyStats;
            std::ostringstream oss;
            oss << "[SKELETON] Simplification: " << ss.cocircularMerges << " cocircular merges, "
                << ss.endpointMerges << " endpoints pruned (" << ss.endpointsKept << " kept), " << ss.flattenedChains
                << " arcs flattened (" << ss.removedVertices << " boundary vertices removed), largest move "
                << std::fixed << std::setprecision(4) << ss.maxDisplacement << " of delta_max " << ss.budget;
            console_.log(oss.str());
        }
        const auto &st = ma.stats;
        if (st.degenerateCells || st.centersOutsideDomain || st.edgesCrossingBoundary ||
            st.nonManifoldBoundaryVertices) {
            std::ostringstream oss;
            oss << "[SKELETON] Sampling warnings: " << st.degenerateCells << " degenerate cells, "
                << st.centersOutsideDomain << " centers outside, " << st.edgesCrossingBoundary
                << " edges crossing the boundary, " << st.nonManifoldBoundaryVertices << " pinched boundary vertices";
            console_.log(oss.str());
        }
    }

    // ── Step 5 ───────────────────────────────────────────────────────────────
    void buildMap() {
        const Stopwatch watch;
        skeleton_.buildMap();
        const std::string took = watch.text();
        const auto &st = skeleton_.getMap().stats();
        std::ostringstream oss;
        oss << "[SKELETON] Map phi: " << st.fans << " boundary fans (" << st.collapsedFans << " collapsed), "
            << skeleton_.getMap().spokes().size() << " medial radii: " << took;
        console_.log(oss.str());
        if (st.skippedVertices || st.fallbackProjections)
            console_.log("[SKELETON] Map warnings: " + std::to_string(st.skippedVertices) +
                         " boundary vertices skipped, " + std::to_string(st.fallbackProjections) +
                         " polar rays missed (closest-point fallback)");
        console_.log("[SKELETON] blue = bijective radii, magenta = polar sections (axis endpoints)");
    }

    // ── Steps 6-8 ────────────────────────────────────────────────────────────
    void buildTMesh() {
        const Stopwatch watch;
        skeleton_.buildTMesh();
        const std::string took = watch.text();
        const MedialAxisTMesh &tm = skeleton_.getTMesh();
        const auto &st = tm.stats();
        {
            std::ostringstream oss;
            oss << "[SKELETON] T-mesh: " << st.blocks << " faces from " << st.zones << " zones (" << st.capZones
                << " caps) over " << st.coarseEdges << " coarse edges, target size " << std::fixed
                << std::setprecision(3) << tm.targetSize() << ": " << took;
            console_.log(oss.str());
        }
        {
            std::ostringstream oss;
            oss << "[SKELETON] templates: " << st.colorCounts[0] << " green (2 faces), " << st.colorCounts[1]
                << " red (3), " << st.colorCounts[2] << " blue (4), " << st.colorCounts[3] << " purple (3)";
            console_.log(oss.str());
        }
        {
            std::ostringstream oss;
            oss << "[SKELETON] downsampling: " << st.keptVertices << " axis vertices kept, " << st.insertedVertices
                << " samples inserted, " << st.midpointCuts << " polar sections cut at their midpoint, "
                << st.dissolvedVertices << " valence-2 vertices dissolved";
            console_.log(oss.str());
        }
        // Step 8.6: a folded or badly non-convex cell, with h already halved
        // locally as often as that helped.
        if (st.badFaces > 0 || st.refinements > 0)
            console_.log("[SKELETON] geometry check: " + std::to_string(st.badFaces) + " bad faces after " +
                         std::to_string(st.refinements) + " local refinements");
        if (st.skippedLoops || st.unpairedEdges)
            console_.log("[SKELETON] T-mesh warnings: " + std::to_string(st.skippedLoops) + " loops skipped, " +
                         std::to_string(st.unpairedEdges) + " unpaired edges");
    }

    // ── Steps 9-10 ───────────────────────────────────────────────────────────
    //
    // The faces carry no shared-edge identifiers, so the converter welds them
    // geometrically first: corners become nodes, sides are split where another
    // face's corner lands on them, and the T-junctions the red, blue and
    // purple templates leave on the radii are recovered that way. Each edge
    // then aims at l(e) / h quads, and lengths may drop to zero as long as no
    // radius chain, boundary feature or boundary loop does -- the linear
    // surrogates of Prop. 1 -- so the templates' slivers collapse rather than
    // costing an element each. Step 10 cuts every edge into its quads, fills
    // every face with a Coons grid and welds what the zero lengths collapse.
    void quantize() {
        const Stopwatch watch;
        const bool solved = skeleton_.quantize();
        const std::string took = watch.text();
        const BlockQuant &bq = skeleton_.getQuantization();
        {
            std::ostringstream oss;
            oss << "[SKELETON] T-mesh welded: " << bq.nodes.size() << " nodes, " << bq.tmesh.edges.size()
                << " edges, " << bq.tmesh.faces.size() << " faces, " << bq.tmesh.rows.size() << " constraints, "
                << bq.requirements.size() << " validity requirements (" << bq.radiusRequirements
                << " radius chains, " << bq.featureRequirements << " features, " << bq.loopRequirements << " loops)";
            console_.log(oss.str());
        }
        if (bq.skippedBlocks > 0) {
            std::ostringstream oss;
            oss << "[SKELETON] " << bq.skippedBlocks << " faces dropped as unusable cells: " << bq.skippedNonQuad
                << " not four-sided, " << bq.skippedUnlocatable << " with a corner off their outline, "
                << bq.skippedDegenerate << " with two sides on one curve, " << bq.skippedOverlapping
                << " overlapping a pair already in place";
            console_.log(oss.str());
        }
        if (!bq.ok) {
            block("SKELETON", "Quantization aborted: " + bq.error);
            return;
        }
        const TMeshQuantizer::Report &qr = skeleton_.getQuantReport();
        {
            int collapsed = 0;
            for (const auto &e : bq.tmesh.edges) collapsed += e.x == 0;
            std::ostringstream oss;
            oss << "[SKELETON] Quantized: " << qr.stage1Vectors << " stage-I strips, " << qr.stage2Moves << "/"
                << qr.stage2Tried << " stage-II moves, objective " << std::fixed << std::setprecision(3)
                << qr.objective << ", " << collapsed << " edges collapsed: " << took;
            console_.log(oss.str());
        }
        if (qr.unmetRequirements > 0)
            console_.log("[SKELETON] WARNING: " + std::to_string(qr.unmetRequirements) +
                         " validity requirements no strip can meet");
        if (!solved) {
            block("SKELETON", "WARNING: quantization violates the consistency system Ax = 0");
            return;
        }
        if (!skeleton_.extractQuads()) return;
        const QuadExtraction &qe = skeleton_.getQuadMesh();
        std::ostringstream oss;
        oss << "[SKELETON] Quad mesh: " << qe.vertices.size() << " vertices, " << qe.quads.size() << " quads, "
            << qe.collapsedFaces << " faces collapsed, " << qe.droppedQuads
            << " degenerate quads dropped, Euler characteristic " << qe.eulerCharacteristic << ", "
            << qe.boundaryLoops << " boundary loops";
        console_.log(oss.str());
        if (!qe.ok) console_.log("[SKELETON] WARNING: quad mesh is not a manifold: " + qe.error);
        quads_.emplace(qe.vertices, std::vector<mesh::Quad>(qe.quads.begin(), qe.quads.end()));
    }

    // ── the blocks ───────────────────────────────────────────────────────────
    //
    // The Step 10 mesh's base complex, which is then meshed and smoothed by the
    // classes ZIPLINE and UMBER use. A patch that did not come out as a block is
    // shaded, and the coverage the log gives is how much of the model is left
    // once those are taken out.
    void buildBlocks() {
        const Stopwatch watch;
        try {
            skeleton_.buildBlocks();
        } catch (const std::exception &e) {
            block("Blocks", std::string("FAILED: ") + e.what());
            return;
        }
        const std::string took = watch.text();
        if (!skeleton_.hasBlocks()) {
            block("Blocks", "Step 10 left no quad to read blocks off");
            return;
        }
        const BaseComplex::Report &r = skeleton_.getBlocks().getReport();
        const BlockDecomposition &decomp = skeleton_.getDecomposition();
        {
            std::ostringstream oss;
            oss << "[Blocks] " << r.blocks << " block(s) of " << r.patches << " patch(es), " << decomp.edges.size()
                << " macro edge(s), " << decomp.vertices.size() << " macrovertex/-ices: " << took;
            console_.log(oss.str());
        }
        {
            std::ostringstream oss;
            oss << "[Blocks] base complex of the Step 10 mesh, traced at " << skeleton_.getOptions().blockSubdivisions
                << "x its resolution (" << r.quads << " quads): " << r.interiorSingular << " interior and "
                << r.boundarySingular << " boundary singular vertices, " << r.corners
                << " model corner(s) on a vertex";
            if (r.missedCorners > 0) oss << " (" << r.missedCorners << " with none: a side runs through them)";
            oss << ", " << r.separatrices << " separatrices";
            if (r.cuts > 0) oss << ", " << r.cuts << " cut(s) through patches that were not disks";
            console_.log(oss.str());
        }
        if (skeleton_.getBlockSmoothingReport().ran) {
            // The trace mesh smoothed before the blocks were read off it, so
            // that their sides are smooth curves and not Step 10's per-face
            // Coons grid lines (SKELETON::Options::blockSmoothing) -- with its
            // boundary laid onto dS in stages first where a side crossed dS
            // otherwise (Options::boundaryStages).
            const mesh::TMOP::Report &sr = skeleton_.getBlockSmoothingReport();
            std::ostringstream oss;
            oss << std::fixed << std::setprecision(3) << "[Blocks] trace mesh "
                << SKELETON::name(skeleton_.blockGeometry()) << " first: " << sr.sweeps << " TMOP sweep(s), folds "
                << sr.invertedBefore << " -> " << sr.invertedAfter << ", worst scaled Jacobian "
                << sr.minScaledJacobianBefore << " -> " << sr.minScaledJacobianAfter;
            console_.log(oss.str());
        }
        if (r.snappedVertices > 0) {
            std::ostringstream oss;
            oss << std::setprecision(2) << "[Blocks] " << r.snappedVertices
                << " boundary vertices moved onto dS, up to " << r.maxSnap
                << " of the diagonal (Step 4's moves, and boundary edges quantized to zero)";
            console_.log(oss.str());
        }
        if (r.chordSides > 0)
            console_.log("[Blocks] " + std::to_string(r.chordSides) + " of " + std::to_string(r.boundarySides) +
                         " side(s) on dS not found on it, left as chords");
        // What laying the boundary onto dS could not mend: a hole the trace mesh
        // has only a few vertices on, or a concave corner it rounds off.
        if (r.sidesCrossingBoundary > 0)
            console_.log("[Blocks] WARNING: " + std::to_string(r.sidesCrossingBoundary) +
                         " interior side(s) cross dS (a hole with few vertices, or a concave corner)");
        std::ostringstream oss;
        oss << std::fixed << std::setprecision(1) << "[Blocks] covering " << 100.0 * r.coverage << "% of the model";
        if (r.badPatches > 0)
            oss << " -- the " << r.badPatches << " shaded patch(es) are not blocks, and they get no elements";
        console_.log(oss.str());
        std::cerr << "[Viewer] " << oss.str() << "\n";
        if (decomp.blocks.empty()) block("Blocks", "the Step 10 mesh left no block to mesh");
    }

    // ── the pictures ─────────────────────────────────────────────────────────

    // The axis over its own copy of the triangulation, since Step 4 moved that
    // one's boundary vertices, and the corners that decide how it ends.
    void drawCorneredAxis() const {
        const MedialAxis &ma = skeleton_.getAxis();
        const double radius = avgEdge_ / 5.0;
        drawMesh(*ma.mesh);
        drawMedialAxis(ma, radius);
        for (int v = 0; v < static_cast<int>(ma.interiorAngle.size()); ++v) {
            if (!ma.isConcaveCorner(v) && !ma.isSharpCorner(v)) continue;
            const Legend::Row &c = ma.isConcaveCorner(v) ? kConcaveCorner : kSharpCorner;
            drawDisk3D(ma.mesh->vertices[v], radius, c.r, c.g, c.b);
        }
    }

    // The map phi drawn as its medial radii (Figs. 7 and 8 of the paper): each
    // boundary point joined to its image on the axis. Radii first, the axis on
    // top of them, and nothing but the boundary under them: the triangulation
    // would bury them. Blue radii are the bijective sections; magenta ones belong
    // to a polar section, where a run of boundary collapses onto a single medial
    // vertex (a discrete axis endpoint).
    void drawMap() const {
        const MedialAxis &ma = skeleton_.getAxis();
        drawBoundaryEdges(*ma.mesh);
        lineWidth(1.0f);
        glBegin(GL_LINES);
        for (const MedialSpoke &s : skeleton_.getMap().spokes()) {
            if (s.collapsed) color4f(kPolarRadius.r, kPolarRadius.g, kPolarRadius.b, 0.85f);
            else             color4f(kRadius.r, kRadius.g, kRadius.b, 0.55f);
            glVertex2d(s.boundary[0], s.boundary[1]);
            glVertex2d(s.medial[0], s.medial[1]);
        }
        glEnd();
        drawMedialAxis(ma, avgEdge_ / 6.0);
    }

    // The coarse block decomposition (Fig. 1, left, and Fig. 3c): zones filled
    // with a translucent tint of the class colour that picks their template,
    // their walls over the fill, and the downsampled axis in full colour on top.
    void drawTMesh() const {
        drawMedialTMesh(skeleton_.getTMesh(), avgEdge_ / 4.0);
        drawBoundaryEdges(*skeleton_.getAxis().mesh);
    }

    void drawBlocks() const {
        // Over the grid the blocks were read off, light, as background: the
        // Step 10 mesh refined and smoothed, whose grid lines the sides are.
        const BaseComplex &bc = skeleton_.getBlocks();
        color4f(0.6f, 0.6f, 0.62f, 0.35f);
        lineWidth(1.0f);
        glBegin(GL_LINES);
        for (const std::array<int, 4> &q : bc.quads()) {
            for (int k = 0; k < 4; ++k) {
                const Point &a = bc.vertices()[q[k]], &b = bc.vertices()[q[(k + 1) % 4]];
                glVertex2d(a[0], a[1]);
                glVertex2d(b[0], b[1]);
            }
        }
        glEnd();
        drawBoundaryEdges(*mesh_);
        fillUncovered();
        drawBlockDecomposition(bc.decomposition(), 0.12 * avgEdge_ * view_.zoom, 4.0f);
    }

    // The quads of that grid in no block: the part of the model the
    // decomposition leaves out.
    void fillUncovered() const {
        if (!uncovered()) return;
        const BaseComplex &bc = skeleton_.getBlocks();
        color4f(kUncovered.r, kUncovered.g, kUncovered.b, kUncovered.alpha);
        glBegin(GL_TRIANGLES);
        for (size_t q = 0; q < bc.quads().size(); ++q) {
            if (bc.quadInBlock()[q]) continue;
            for (const int k : {0, 1, 2, 0, 2, 3}) {
                const Point &p = bc.vertices()[bc.quads()[q][k]];
                glVertex2d(p[0], p[1]);
            }
        }
        glEnd();
    }

    // Every stage up to the mesh on the blocks; the smoothing is the base's.
    SKELETON skeleton_{mesh_};
    // Step 10's mesh in the form drawQuadMesh() draws and a file is written from.
    std::optional<mesh::QuadMesh> quads_;
    Phase tried_ = Phase::MeshOnly;      // the last stage due() let run
};

const RegisterMode<SKELETONMode> registered(
    {"3", "SKELETON", "quad mesh from the medial axis",
     "Planar quad meshing with guarantees (Cheny et al., docs/medial_axis.md): the\n"
     "medial axis of the model cuts it into the faces of a T-mesh, those are\n"
     "quantized to a quad mesh, and that mesh's base complex is the blocks.\n"
     "Material interfaces are not honoured: the model is meshed as one material.",
     {"mesh", "Delaunay triangulation (Steps 1-2)", "medial axis (Steps 3-4)", "boundary map (Step 5)",
      "T-mesh (Steps 6-8)", "quad mesh at h (Steps 9-10)", "block decomposition", "quad mesh", "TMOP smoothing"}});

} // namespace
} // namespace viewer
