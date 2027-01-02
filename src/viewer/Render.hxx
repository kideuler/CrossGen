#pragma once

#include "viewer/ViewerTypes.hxx"
#include "viewer/Geometry.hxx"
#include "viewer/GL.hxx"

#include <array>
#include <string>
#include <vector>
#include <unordered_map>
#include <unordered_set>

#include "ATLAS/BlockCover.hxx"
#include "ATLAS/BlockMesh.hxx"
#include "ATLAS/PlanarDomain.hxx"
#include "ATLAS/ReferenceField.hxx"
#include "ATLAS/SquareCarrier.hxx"
#include "BLOOM/BoundaryNodes.hxx"
#include "BLOOM/FrontalPacking.hxx"
#include "MERIDIAN/Arrangement.hxx"
#include "MERIDIAN/DiskTemplate.hxx"
#include "MERIDIAN/ConeCut.hxx"
#include "MERIDIAN/ConeSingularities.hxx"
#include "MERIDIAN/Immersion.hxx"
#include "MERIDIAN/Interfaces.hxx"
#include "MERIDIAN/RicciFlow.hxx"
#include "MERIDIAN/Separatrices.hxx"
#include "MERIDIAN/QuadMesh.hxx"
#include "MERIDIAN/SplineFit.hxx"
#include "MERIDIAN/SubdomainLabels.hxx"
#include "mesh/BlockQuadMesh.hxx"
#include "mesh/QuadMesh.hxx"
#include "Parameterization/CutMesh.hxx"
#include "Parameterization/UVGParam.hxx"
#include "polyvector/PolyVectors.hxx"
#include "crossfield/CrossField.hxx"
#include "dualmbo/DualMBO.hxx"
#include "SKELETON/MedialAxis.hxx"
#include "SKELETON/MedialAxisTMesh.hxx"
#include "quantization/QuantTMeshConvert.hxx"
#include "ZIPLINE/QuadLayout.hxx"
#include "UMBER/MotorcycleGraph.hxx"
#include "UMBER/Polysquare.hxx"
#include "TORSION/FieldFrames.hxx"

namespace viewer {

// Simple on-screen console for displaying log messages
class Console {
public:
    // Add a message to the console
    void log(const std::string &msg);

    // Clear all messages
    void clear();

    // Draw the console at the top of the screen.
    // fbw/fbh are the physical framebuffer dimensions (widget size × devicePixelRatio).
    void draw(int fbw, int fbh, float startY = 50.0f) const;

    // Set maximum number of lines to display (default 10)
    void setMaxLines(int n) { maxLines_ = n; }

private:
    std::vector<std::string> lines_;
    int maxLines_ = 10;
};

void drawMesh(const Mesh &m);

// The curves of a STEP model before it is meshed, in the colours drawMesh()
// gives the mesh's edges along them: dS in its region's material, an interface
// in the highlight.
void drawDomainCurves(const std::vector<DomainCurve> &curves);

// Draw the mesh wireframe as a translucent overlay, for laying edges over
// filled geometry (a scalar field) without burying it. Relies on the blending
// enabled in initializeGL.
void drawMeshOverlay(const Mesh &m, float r, float g, float b, float a, float lineWidth);

void drawEdgeSetOnMesh(const Mesh &m,
                       const std::unordered_set<CutMesh::EdgeKey, CutMesh::EdgeKeyHash> &edges,
                       float r, float g, float b,
                       float lineWidth);

void drawArrow(const Point &p, const Point &dir, double scale, float r, float g, float b);

void drawField(const Mesh &m, const PolyField &field, double scale);

// Draw only the U field (single direction per triangle) from a CutMesh
void drawUField(const Mesh &m, const std::vector<Point> &uField, double scale);

// Draw only the V field (single direction per triangle) from a CutMesh
void drawVField(const Mesh &m, const std::vector<Point> &vField, double scale);

// Draw crossfield on mesh vertices from CrossField u_k_prev (MBO method)
// Each cross direction is (u_k_prev[i])^(1/4)
void drawVertexCrossField(const Mesh &m, const CrossField &cf, double scale);

// Draw crossfield on mesh vertices from CrossField u_k (MBO method, during stepping)
// Each cross direction is (u_k[i])^(1/4)
void drawVertexCrossFieldUK(const Mesh &m, const CrossField &cf, double scale);

// Draw DualMBO p=0 cross field: one cross per triangle centroid from DualMBO u_k.
void drawTriangleCrossField(const Mesh &m, const DualMBO &dualMBO, double scale);

void drawDisk3D(const Point &center, double radius, float baseR, float baseG, float baseB, int segments = 96);

// Draw simple text overlay in screen coordinates (top-left origin).
// fbw/fbh are the physical framebuffer dimensions.
void drawTextOverlay(int fbw, int fbh, const char *text, float x, float y, float r, float g, float b);

// Draw the medial axis (Voronoi edges + vertices) on top of a mesh.
void drawMedialAxis(const MedialAxis &ma, double vertexRadius);

// The coarse block decomposition of the medial axis: every zone filled with a
// translucent tint of its class colour so the blocking reads at a glance, the
// zone walls (boundary run and the two spokes) over the fill, the downsampled
// axis chains in full class colour on top, and the kept medial vertices as
// block corners. `cornerRadius` sizes the corner disks.
void drawMedialTMesh(const MedialAxisTMesh &tm, double cornerRadius);

// The quantized T-mesh a QuadLayout converts to directly (see
// QuantTMeshConvert.hxx): the block decomposition tracing leaves after
// separatrix tracing and chord collapse, with the integer edge lengths the
// QGP quantizer settled on drawn as the quad grid they prescribe -- edges
// only, no fill.
//
// Every grid line is a transfinite (Coons) curve through the four sides of
// its block, evaluated against their real geometry rather than chords
// between the corners, so the cells follow the block's curvature and the
// outermost lines reproduce the curved sides exactly. Cell corners sit on
// the quantization ticks, so the grids of two faces meet flush along the
// edge they share exactly when the quantization is consistent -- a
// violated constraint shows up as a visible mismatch.
//
// `vertexRadius` > 0 marks every grid vertex with a disk of that radius --
// block corners and interior cell corners alike, since after quantization
// every crossing of two grid lines is a vertex of the final decomposition.
void drawQuantizedLayout(const QuadLayoutQuant &lq, double vertexRadius = 0.0);

// Draw X/Y coordinate axes through the origin, with tick marks spaced at a
// "nice" round interval, so the mesh's scale stays readable no matter what
// mode or phase is on screen. `vs` is the ViewState whose ortho is currently
// bound (the panel's world box sizes the axis extent and tick spacing).
void drawAxis(const ViewState &vs);

// Draw only the boundary edges of a mesh.
void drawBoundaryEdges(const Mesh &m);

// Fill the mesh with a per-vertex scalar field using a diverging blue/red ramp
// with a neutral midpoint. The field is a signed quantity oscillating about
// zero (a quasi-eigenfunction), so the range is taken symmetric: `vmax` should
// be max|f| and zero always lands on the neutral midpoint.
void drawScalarField(const Mesh &m, const Eigen::VectorXd &f, double vmax);

// Screen-space legend for drawScalarField, drawn bottom-left with the field
// extents labelled. fbw/fbh are the physical framebuffer dimensions.
void drawScalarFieldLegend(int fbw, int fbh, double vmin, double vmax, const char *title);

// Compute view bounds for a UVGParam parametrization.
void computeUVGParamBounds(const UVGParam &uvp, double &cx, double &cy, double &baseW, double &baseH);

// Draw UV mesh from UVGParam parametrization (2D view of UV coordinates).
// Does not modify the view state - call computeUVGParamBounds first to set up the view.
void drawUVGParam(const UVGParam &uvp);
void drawFlippedUVTriangles(const UVGParam &uvp);

// Draw DualMBO singularities on the UVGParam view.
// singularVertices: (original-mesh vertex index, cross-index) pairs from DualMBO.
void drawSingularitiesOnUVG(const UVGParam &uvp,
                             const std::vector<std::pair<int, double>> &singularVertices,
                             double radius);

// ── UMBER polysquare, in the parameter domain ────────────────────────────────

// View bounds for the polysquare (call once, before drawing it).
void computePolysquareBounds(const Polysquare &ps, double &cx, double &cy,
                             double &baseW, double &baseH);

// The deformed mesh as a wireframe at its (u, v) coordinates.
void drawPolysquare(const Polysquare &ps);

// Fill any triangle whose image is inverted. Nothing drawn on a valid map.
void drawFlippedPolysquareTriangles(const Polysquare &ps);

// The two kinds of edge on the boundary of the cut mesh, which look alike in
// the parameter domain and mean opposite things: the boundary of the model,
// which is what the axis alignment applies to, and the banks of the cuts,
// which are interior seams identified by a transition and are free to wander.
void drawPolysquareStructure(const Polysquare &ps, const HarmonicCut &hc);

// The frame field's boundary corners at their images, coloured as on the mesh.
// Every copy of a corner vertex is drawn, so a corner at the end of a cut
// appears once on each bank.
void drawPolysquareCorners(const Polysquare &ps, const HarmonicCut &hc,
                           const std::vector<std::pair<int, int>> &corners, double radius);

// ── UMBER block structure ────────────────────────────────────────────────────

// The edges of the block decomposition: the iso-lines, which are straight in
// the parameter domain and curved on the model. `parameterDomain` picks which
// of the two each segment is drawn in; the segments carry both, so the same
// call serves either half of a split screen.
void drawBlockEdges(const MotorcycleGraph &mg, bool parameterDomain, float lineWidth);

// The boundary of the model is an edge of the block decomposition too -- the
// blocks along it are closed by it -- so it is drawn in the same colour and
// weight as the traced lines. The banks of the cuts are skipped: those are
// interior seams that the blocks run straight through.
void drawBlockBoundary(const Polysquare &ps, const HarmonicCut &hc,
                       bool parameterDomain, float lineWidth);

// The nodes where those edges meet, coloured by what kind of node it is:
// yellow for a corner of the polysquare, green where a line leaves the model,
// cyan where two lines cross.
void drawBlockNodes(const MotorcycleGraph &mg, bool parameterDomain, double radius);

// The arcs of a quad layout: the separatrices cut at the nodes they meet, plus
// the pieces of the boundary that close the components. They are polylines
// following the streamlines of the cross field, so they are drawn as they are
// rather than as chords between their nodes -- the curvature between two nodes
// is the shape of the component's side, and straightening it would show a
// different layout from the one that was built.
void drawQuadLayoutArcs(const QuadLayout &layout, float lineWidth, float r, float g, float b);

// The nodes of a quad layout -- the corners of its blocks -- coloured by what
// kind of node each is: yellow for an irregular node of the field, orange for
// a corner of the model, green where a separatrix ran into the boundary
// squarely, cyan where two separatrices cross, magenta where two were joined
// head-on, and blue for a T-junction.
void drawQuadLayoutNodes(const QuadLayout &layout, double radius);

// ── MERIDIAN Stage 0b: the material interface network ────────────────────────
//
// On a multi-material model the interfaces are an input, not a result: they are
// the curves the tags already put on the triangulation, and the whole of the
// multi-material path is the pipeline being made to keep them. So they are
// drawn from the first MERIDIAN phase, before there is a field or a cone or a
// layout to draw them against, and they stay under every phase after it.
//
// Two pictures, because they answer two different questions.

// The triangles filled by material, translucently, so the regions read as
// regions rather than as a wireframe that happens to change colour. This is the
// domain the layout has to be compatible with, and on a model whose tags are
// wrong it is the picture that says so before anything else has run. Uniform on
// a single-material mesh, which is why the viewer only turns it on when there
// is more than one material.
void drawMaterialFill(const Mesh &m, float alpha);

// The network itself: every branch as the polyline of mesh edges it is, and
// every node as a disk coloured by what kind of node it is.
//
//   white     a junction -- three or more branches meet inside S
//   green     a landing -- a branch reaches dS
//   orange    a kink -- the interface turns by more than the threshold, and the
//             layout has to turn with it or an element straddles the corner
//   violet    a loop split -- a closed interface carries no node of its own, so
//             it is cut into arcs that the faces inside it can have corners at
//   cyan      a corner Stage 0b's balance() put on a smooth interface to make
//             the region's own Gauss-Bonnet count come out
//   red       a dangling branch: one interface edge ending nowhere, which is a
//             tag error and not a feature
//
// A node whose sectors are more than Options::wellPosedAngle from whole quarter
// turns carries a dark halo. That is not an error either -- an oblique junction
// is a property of the domain, and the corpus has several on purpose -- but it
// is where the layout has the most turning to absorb, so it is worth being able
// to find by eye.
void drawInterfaceNetwork(const Interfaces &itf, double nodeRadius, float lineWidth);

// Screen-space key for those node colours. `separatrixLegendShown` lifts it
// clear of the separatrix legend when both are on screen.
void drawInterfaceLegend(int fbw, int fbh, bool separatrixLegendShown);

// ── MERIDIAN: cones, the cutting graph, and the flat cone metric ─────────────
//
// Shepherd, Gu and Hughes (2022), Secs. 3.1 and 3.2. Everything here is drawn
// over the model at its own coordinates -- the metric Ricci flow produces is a
// set of edge lengths, not a set of positions, so there is no second geometry
// to draw until the immersion of Stage 4 exists. What can be shown is where the
// metric differs from the one the model came with, and what the cone angles it
// was driven to actually came out as; drawConeFans() is the second of those.

// The prescribed cones, one disk each, coloured by index: blue at +1 (a
// valence-three corner), red at -1 (valence five), cyan at -2 (valence six, the
// colour Fig. 11 of the paper uses for them), yellow for anything larger. An
// interior cone carries a pale halo, because it is the kind that needs an arc
// of the cutting graph run out to the boundary; a boundary cone is already
// there and gets none.
void drawCones(const Mesh &m, const ConeSingularities &cones, double radius);

// Screen-space key for those colours, bottom-left, above the scalar legend.
void drawConeLegend(int fbw, int fbh);

// The cutting graph G, with its two kinds of arc kept apart: magenta for the
// void arcs (HarmonicCut's, one per hole) and amber for the cone arcs (Sec.
// 3.2.2's, one per interior cone). The distinction is not cosmetic -- a void
// arc has both ends on the boundary and a cone arc has one end at a
// singularity, which is what makes it a leaf of G.
void drawCuttingGraph(const ConeCut &cut, float lineWidth);

// ── the flat cone metric ─────────────────────────────────────────────────────

// The metric prepared for drawing: one entry per edge of the *flow*
// triangulation (which is the thing that carries the metric, and which the
// weighted-Delaunay flipping may have changed), carrying how far the flow
// stretched that edge.
//
// The stretch is measured as log(l_flat / l_input) with its mean removed. Both
// halves of that matter. The log makes a halving and a doubling symmetric
// about the neutral midpoint of the ramp, and removing the mean throws away the
// global scale -- which is arbitrary, since the Ricci energy is invariant under
// u -> u + c and only one vertex being pinned fixes it at all. What is left is
// the part of the metric change that is real: where the surface had to be
// stretched relative to everywhere else to flatten it.
struct FlatMetric {
    struct Edge {
        int a = -1, b = -1;
        double t = 0.0;             // log(l_flat / l_input), mean removed
        bool newDiagonal = false;   // an edge the flipping introduced
    };
    std::vector<Edge> edges;
    std::vector<std::array<int, 2>> replaced; // input edges the flipping removed
    double absMax = 1.0;                      // max |t|, the symmetric ramp range
    double minRatio = 1.0, maxRatio = 1.0;    // exp of the extremes, for the console
};

FlatMetric buildFlatMetric(const RicciFlow &flow);

// The flow triangulation coloured by that stretch, with the flips called out:
// the input edges the flipping removed in dim slate underneath, the diagonals
// it put in their place in green on top. Everything else is the diverging ramp
// drawScalarField uses, so blue reads "shrunk" and red "stretched".
void drawFlatMetric(const Mesh &m, const FlatMetric &fm, float lineWidth);

// ── the cone angles, unfolded ────────────────────────────────────────────────
//
// The single thing Stage 3 is for is that the angle sum at a cone comes out at
// exactly 2pi - (pi/2) I(v), and nowhere else is it anything but 2pi. That is a
// statement about a metric, so no drawing of the model can show it -- the
// triangles on screen still carry the angles they came with. Laying one cone's
// one-ring out in the plane *under the new metric* can: walk the fan, opening
// each triangle by the angle the flat metric gives it, and the total is the
// cone angle.
//
// A cone of index +1 then closes 90 degrees early and leaves a visible wedge of
// gap; one of index -1 overshoots by 90 and laps itself; one of index -4 wraps
// twice round. The first spoke is drawn white and the last yellow, so the
// discrepancy between them is the cone angle's excess over 2pi, read straight
// off the picture. For an interior cone those two spokes are the *same* mesh
// edge, arrived at from both sides of the fan.
struct ConeFan {
    int vertex = -1;
    int index = 0;
    bool onBoundary = false;
    bool closed = false;                     // interior: the last spoke returns to the first
    double angleSum = 0.0;                   // Theta, the cone angle in the flat metric
    std::array<double, 2> center{{0.0, 0.0}}; // where it sits in the gallery
    std::vector<std::array<double, 2>> ring;  // unfolded one-ring, largest radius 1
};

// One fan per cone, laid out in a grid. Empty if the flow has no cones, or for
// any cone whose star could not be walked (a pinch, or a vertex the flipping
// left with a broken link).
std::vector<ConeFan> buildConeFans(const RicciFlow &flow, const ConeSingularities &cones);

// View bounds for the gallery (call once, before drawing it).
void computeConeFanBounds(const std::vector<ConeFan> &fans,
                          double &cx, double &cy, double &baseW, double &baseH);

void drawConeFans(const std::vector<ConeFan> &fans);

// ── TORSION: the combed field (Stage 3F) ─────────────────────────────────────
//
// The cross field again, but as one branch of it rather than as four
// indistinguishable arms: theta_hat_t = theta_t + (pi/2) a_t, drawn as the
// frame J*_t it defines -- X_t in warm colour, Y_t in cool -- so that the
// picture shows which arm the comb chose and not merely where the cross points.
//
// The colour is the integer a_t, cycled through a fixed palette. That is the
// whole of what the stage is judged on and it is judged by eye: a_t is constant
// over a patch and steps only where an arc of G is crossed, because Omega is a
// disk and the branch is path-independent on it. A step in the middle of a
// patch is the combing defect Report::combingDefects counts, seen at the place
// it happened rather than as a number.
//
// Faces outside Omega -- the ones the cut removed nothing of but the comb was
// never asked about -- carry a_t = 0 like the seed and are drawn as such; the
// count that says whether any such face exists is Report::unreachedFaces, and
// it is zero on every model the cut left a disk.
void drawCombedFrames(const Mesh &m, const FieldFrames &ff, double scale);

// Screen-space key for the branch palette above, under the cone legend.
void drawCombedFrameLegend(int fbw, int fbh, const FieldFrames &ff);

// ── MERIDIAN: the layout Psi on Omega ────────────────────────────────────────
//
// Stages 4 to 6 are the first ones that produce a *map*, so unlike everything
// above they have a second geometry of their own to draw: Omega laid out in the
// plane, at psi_R out of Stage 4 and at Psi out of Stage 6. Both are drawn by
// the same routine, since the difference between them is what the picture is
// for -- the same triangulation, the same seams and the same cones, moved.
//
// What each colour is answering, in the order Definition 2.1 asks it:
//
//   red fill      a triangle with det J < 0. Q1 has failed there, and E1's
//                 barrier cannot repair it, so one is a defect and not a
//                 blemish.
//   blue / green  the boundary edges of Gamma_u and Gamma_v out of Stage 5.
//                 Q3 says each is on a constant-coordinate line, so once the
//                 continuation has converged every blue run is vertical and
//                 every green one horizontal, and a run that is neither is
//                 exactly where the Q3 residual lives.
//   amber/magenta the two banks of each arc of G. Q4 says they are the same
//                 curve up to R_k, so they are drawn apart: an arc whose two
//                 banks are not congruent has not met E4.
//   white-cored   the feature chains, which on a multi-material model are the
//   blue / green  material interfaces. Same rule as dS -- a chain labelled u is
//                 vertical, one labelled v horizontal -- and the angle between
//                 two of them at a node of the network is what E6 holds at a
//                 whole number of right angles.
//   cone disks    the same index colours drawCones() uses on the model, at
//                 every child of the cone in Omega. An interior cone that the
//                 cut opened appears once per child.

// View bounds for the layout panel (call once, when the map lands).
void computeLayoutBounds(const std::vector<Point> &uv,
                         double &cx, double &cy, double &baseW, double &baseH);

// `labels` may be null, which drops the Gamma_u / Gamma_v colouring and leaves
// the boundary in grey -- what psi_R looks like before Stage 5 has run.
void drawLayoutUV(const Immersion &imm, const SubdomainLabels *labels,
                  const std::vector<Point> &uv, double coneRadius);

// ── MERIDIAN: the separatrices of Psi ────────────────────────────────────────
//
// Sec. 4. Stage 7 stores each curve as a list of (triangle, barycentric entry,
// barycentric exit), and barycentric coordinates are the same numbers in the
// image and on S, so the *same* curve can be drawn in either world without
// re-projecting it: Separatrices::polyline() evaluates the same steps against
// Psi or against the model. That is why both halves of this phase are drawn by
// one routine with a Space argument -- they are not two computations, they are
// one curve seen from its two ends, which is the whole point of the picture.
//
// The colour is the end the curve came to, because that is what Q5 asks:
//
//   green    terminated at a cone. The case Q5 wants, and the one that closes
//            a patch of the layout.
//   blue     left transversely through dS. Also allowed, and what happens to
//            the rays of a boundary cone that point out of the model.
//   red      still running when the step cap was reached. Not a failure of the
//            tracer: away from the cones these are geodesics of a flat cone
//            metric, so a direction no Gamma_topo constraint quantised does
//            not close. A red curve names the pair of cones whose connectivity
//            constraint Sec. 3.3 is missing.
//   orange   stuck or degenerate -- a ray that could not be marched at all.
//
// A curve is drawn broken in the image and unbroken on the model, and that
// asymmetry is Q4 rather than a defect: crossing an arc of G jumps the image to
// the other bank of the cut while the pullback walks straight on. `breaks` out
// of polyline() is what puts the gaps in.
//
// The terminus of anything that did not reach a cone gets a disk, since a green
// curve already ends on a cone disk and the other three are the ones worth
// finding.
void drawSeparatrices(const Separatrices &sep, Separatrices::Space space,
                      double endRadius, float lineWidth);

// Screen-space key for those four colours, under the cone legend.
void drawSeparatrixLegend(int fbw, int fbh);

// ── The block decomposition, however it was built ───────────────────────────
//
// ATLAS, MERIDIAN and TORSION each reach a quadrilateral block decomposition
// by a different route -- Sec. 6's exact cover over a square-transport
// carrier for ATLAS, Stage 8's planar arrangement of the traced separatrices,
// shared, for MERIDIAN and TORSION -- and hand it back as one
// BlockDecomposition (mesh/BlockDecomposition.hxx), so there is one routine
// to draw it: every macro edge in light blue, every macrovertex as a green
// disk (no disks when nodeRadius <= 0). This is the picture the paper's
// Fig. 12 shows for a layout and Sec. 13.1 shows for a macro complex --
// the same picture either way, because by the time it is a
// BlockDecomposition it is the same kind of object either way.
void drawBlockDecomposition(const BlockDecomposition &decomp, double nodeRadius, float lineWidth);

// MERIDIAN Stage 10: the quadrilateral mesh the interval assignment and the
// transfinite interpolation produced, drawn on S as edges only.
//
// A quad whose signed area is not positive is filled first, in red, before any
// edge goes down. A folded element is not visible from its wireframe -- the
// four edges of a bowtie look like the four edges of a quad -- and the whole
// reason to look at this picture rather than read the report is to see where
// the folds are, so they are given the one thing the rest of the mesh has not
// got: a fill.
//
// `blockLineWidth` > 0 draws the block walls over the interior edges in a
// second, heavier pass, which is what makes the structure legible: the interior
// of a block is a regular grid, and where two of them meet the rows either
// match or they do not.
// `materialFill` tints every element with the material of the region its
// centroid landed in, which is the one way to see the property the
// multi-material path exists for: an element that straddles an interface is one
// no analysis code can integrate, and with the network drawn over the fill a
// straddling element is a cell the interface runs through rather than along.
void drawQuadMesh(const QuadMesh &qm, float lineWidth, float blockLineWidth,
                  bool materialFill = false);

// MERIDIAN Stage 11: the same picture of the merged mesh -- Stage 10's mesh of
// the matrix with each excised inclusion filled back in from its O-grid
// template.
//
// Drawn by the one routine above and not by a second one, because the whole
// claim of the stage is that the join is not visible: the templates' elements
// are elements of the same mesh, their edges are counted with the rest, and a
// crack at a rim would show here as a boundary edge in the middle of the model
// rather than as a differently coloured patch.
//
// `qm` may be null, and where it is non-null its blocks are drawn alongside the
// templates' own. The template's vertex array extends Stage 10's rather than
// replacing it, so a Stage 10 block indexes the merged mesh unchanged; the two
// sets of walls together are the block structure of the whole mesh, and the
// rims are where they meet.
void drawQuadMesh(const DiskTemplate &dt, const QuadMesh *qm, float lineWidth,
                  float blockLineWidth, bool materialFill = false);

// Stage 12: the same mesh again after TMOP has moved its nodes.
//
// Drawn by the same routine as the two above, and deliberately so -- the whole
// question at this phase is what moved, and a picture drawn by different code
// would put its own differences into that answer. `sm` supplies the positions,
// the elements and the materials; `qm` and `dt` supply nothing but the block
// vertex lists, which still index `sm` because mesh::QuadMesh::from copies the
// vertex array without renumbering it. So the walls are drawn where the
// smoothed nodes are, and a block whose interior rows have straightened is
// visibly the same block.
//
// Either pointer may be null: `qm` is null when there is no Stage 10 mesh to
// take walls from, `dt` when nothing was excised.
void drawQuadMesh(const mesh::QuadMesh &sm, const QuadMesh *qm, const DiskTemplate *dt,
                  float lineWidth, float blockLineWidth, bool materialFill = false);

// The circular inclusions Stage 0c took out of the layout problem, as the
// circles that were fitted to them: what the holes in the model *are*, drawn
// where the triangles used to be. Under every phase, because from the field on
// there is nothing else in the frame that says the holes were put there on
// purpose rather than found in the input.
void drawInclusionCircles(const std::vector<DiskTemplate::Inclusion> &inclusions,
                          float lineWidth, int samples = 96);

// ── ATLAS: the domain, the carrier, the blocks and the mesh ─────────────────
//
// ATLAS has no cross field and no cones. What stands in for both is the
// valence of the carrier's vertices (Sec. 4 of
// docs/square_transport_2d_theory_and_implementation.md): a vertex of valence
// q carries 4 - q quarter turns of curvature inside and t - q on dS, t the
// regular valence its angle asks for. That is the index a cone of the same
// valence has in the two pipelines, so it is drawn in their colours -- blue
// for +1 (valence 3), red for -1 (valence 5), cyan for -2 -- and a picture of
// the carrier reads the same way as a picture of their cones.

// Stage 1: every protected vertex, coloured by the quarter turns 2 - t the
// corner takes out of Sec. 4's identity -- a convex right angle +1, a reflex
// one -1, a straight protected vertex (an interface landing, say) 0 in grey.
void drawPlanarDomain(const PlanarDomain &D, double radius);

// Stage 1b, the one thing in ATLAS that *is* a cross field: the reference
// DualMBO solve the searches are scored against
// (docs/atlas_crossfield_guidance.md, Sec. 3). Drawn exactly as either
// pipeline draws its own Stage 0 field, since it is the same solve on the same
// mesh: a cross per triangle from u = exp(4i phi), and the cones as disks in
// the cones' colours (+1/4 blue, -1/4 red). A cell of the carrier that ends up
// across one of these crosses is what E_dir charges for, and a block corner
// that ends up away from one of these disks is what E_sing charges for, so
// this picture is the whole of what the field contributes, before any of it
// has been spent.
void drawReferenceField(const Mesh &m, const ReferenceField &F, double scale);
void drawReferenceCones(const ReferenceField &F, double radius);
// Its key, in the place the other legends take.
void drawReferenceFieldLegend(int fbw, int fbh);

// A carrier as the quad mesh it is -- edges in the colours drawQuadMesh gives
// a mesh, a non-convex cell filled red -- and every vertex whose valence is
// not the regular one as a disk of its defect's colour.
void drawSquareCarrier(const SquareCarrier &C, float lineWidth, double radius,
                       bool materialFill = false);
// The disks alone, for drawing over something laid on the carrier's edges.
void drawCarrierDefects(const SquareCarrier &C, double radius);

// Stages 4 and 5's cover, drawn as its BlockDecomposition
// (BlockCover::blockDecomposition()) by drawBlockDecomposition above.

// The key for drawPlanarDomain (corners) or drawSquareCarrier (defects), where
// drawConeLegend puts the cones' key.
void drawATLASLegend(int fbw, int fbh, bool corners);

// ATLAS's TFI mesh, and the same mesh after TMOP with the walls still taken
// off its blocks: drawn by the one routine Stage 10, Stage 11 and Stage 12 use,
// so the three methods' meshes are pictured identically.
void drawQuadMesh(const BlockMesh &bm, float lineWidth, float blockLineWidth,
                  bool materialFill = false);
void drawQuadMesh(const mesh::QuadMesh &sm, const BlockMesh &bm, float lineWidth,
                  float blockLineWidth, bool materialFill = false);

// UMBER's mesh, built on the shared decomposition (mesh/BlockQuadMesh.hxx),
// and the same mesh after TMOP with the walls still taken off its blocks:
// drawn by the one routine Stage 10, Stage 11, Stage 12 and ATLAS's two mesh
// phases use, so that every method's mesh is pictured identically.
void drawQuadMesh(const BlockQuadMesh &bm, float lineWidth, float blockLineWidth,
                  bool materialFill = false);
void drawQuadMesh(const mesh::QuadMesh &sm, const BlockQuadMesh &bm, float lineWidth,
                  float blockLineWidth, bool materialFill = false);

// ── BLOOM (mode '-') ─────────────────────────────────────────────────────────
//
// What its phases draw that is on no blocks: the nodes the walls are cut at,
// the points as the front puts them down, and elements without block walls.

// The polygons dS and the interfaces are cut into, and their nodes: `seeds`,
// the ones the packing starts from, in blue, and under them in grey the nodes of
// `all` -- the same boundary in the quad-dominant mode, with a node between
// every two seeds in the all-quad one. The ends of curves, which are the
// model's corners and the junctions of its interfaces, in orange: those stay
// where they are through the smoothing.
void drawBoundaryNodes(const bloom::BoundaryNodes &all, const bloom::BoundaryNodes &seeds);

// The first `shown` nodes of a packing, each joined to the one that proposed
// it. Coloured by layer on sequentialColor, strongest at the walls, so that the
// fronts read as contours and the seams where two of them met as the lines
// across which the layers stop matching.
void drawPackedPoints(const std::vector<bloom::FrontalPacking::Node> &nodes, size_t shown, int layers);

// Quads and triangles drawn as drawQuadMesh draws a mesh, by the same routine,
// with no block walls; the triangles are filled orange. `materials` has one per
// element, the quads first.
void drawElements(const std::vector<Point> &V, const std::vector<std::array<int, 4>> &quads,
                  const std::vector<Triangle> &triangles, const std::vector<int> &materials,
                  float lineWidth, bool materialFill = false);

// ── SQuadGen (mode 0) ────────────────────────────────────────────────────────
//
// What its phases draw: values at the tokens, the decoded fields on a fine
// triangulation, QUARRY's charts, and how far the ODE has come.

// The sequential ramp the [0, 1] fields are filled with, squadgen2d's
// FIELD_RAMP (sq_vae.py, the dataviz skill's blue): light to dark on the white
// background and dark to light on the dark one, so that a larger value always
// stands further from the surface it is drawn on. A wall of the CDF (0) is
// then the colour nearest the background and a chart centre the farthest.
// Already right for either background, so it is drawn raw, not through
// adaptForLight.
void sequentialColor(double t, float &r, float &g, float &b);

// Every triangle of (V, T) filled by values[t] through sequentialColor,
// clamped to [0, 1]; `alpha` below 1 lets what is under it show. Drawn from
// vertex arrays: SQuadGen's extraction mesh is 10^5 triangles.
void drawTriangleField(const std::vector<Point> &V, const std::vector<Triangle> &T,
                       const std::vector<float> &values, float alpha = 1.0f);

// Every triangle with a label >= 0 tinted by the categorical colour
// colourOf[label] indexes (a palette of six, squadgen2d roundtrip's
// REGION_FILLS), at `alpha`: QUARRY's charts, coloured so that no two that
// touch share a colour. `shade` triangles (labels of charts that made no
// block) are filled red instead.
void drawLabelFill(const std::vector<Point> &V, const std::vector<Triangle> &T,
                   const std::vector<int> &labels, const std::vector<int> &colourOf,
                   const std::vector<char> &shade, float alpha);
// A colour of that palette per label, greedily, from which labels touch:
// labels[t] for every triangle and the triangles' edge neighbours.
std::vector<int> colourLabels(const Mesh &m, const std::vector<int> &labels);

// The diverging ramp the latent is drawn on: a neutral grey at 0 and blue and
// red at -1 and +1, stepped for each background (drawScalarField's, adapted
// for the white one, is darker half-way than at its ends). Drawn raw.
void tokenDivergingColor(double t, float &r, float &g, float &b);

// A disk of radius `radius` at every point, coloured by values[i * stride +
// channel]: on tokenDivergingColor at +-vmax when `diverging`, on
// sequentialColor over [0, vmax] otherwise.
void drawTokenDisks(const std::vector<Point> &P, const std::vector<float> &values, int stride,
                    int channel, bool diverging, double vmax, double radius);

// Points as round dots of `size` pixels.
void drawPointSet(const std::vector<Point> &P, float size, float r, float g, float b);

// The colour key of either ramp above, at the bottom of the window `x` pixels
// from its left edge, labelled in fixed point.
void drawRampLegend(int fbw, int fbh, double vmin, double vmax, const char *title,
                    bool diverging, float x = 20.0f);

// A thin bar along the bottom of the window filled to `fraction`, with a label
// above its right end: how far an ODE solve has come in t.
void drawProgressBar(int fbw, int fbh, double fraction, const char *label);

} // namespace viewer
