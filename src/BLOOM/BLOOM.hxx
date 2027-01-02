#ifndef __BLOOM_HXX__
#define __BLOOM_HXX__

#include <memory>
#include <vector>

#include "BLOOM/BoundaryNodes.hxx"
#include "BLOOM/FrameField.hxx"
#include "BLOOM/FrontalPacking.hxx"
#include "BLOOM/Recombination.hxx"
#include "BLOOM/Split.hxx"
#include "BLOOM/Triangulation.hxx"
#include "crossfield/CrossField.hxx"
#include "mesh/Mesh.hxx"
#include "mesh/QuadMesh.hxx"
#include "mesh/TMOP.hxx"

// BLOOM: quad meshing by frontal parallelogram packing, after Baudouin et al.
// 2014 (the points) and Remacle et al. 2012, Blossom-Quad (the pairing), as
// "Quad meshing of planar domains by frontal parallelogram packing" sets it
// out. Unlike the other methods it makes no blocks: it places the vertices of
// the mesh directly, on a square lattice that follows the cross field.
//
//   Stage 0  CrossField       the P1 MBO cross field, exactly ZIPLINE's Stage 1
//   Stage 1  FrameField       the frame and the size at any point
//   Stage 2  BoundaryNodes    dS and the interfaces cut at the target size
//   Stage 3  FrontalPacking   the points, grown inward from those nodes
//   Stage 4  Triangulation    their constrained Delaunay triangulation
//   Stage 5  Recombination    triangles paired into quads, by an exact
//                             minimum-cost matching (MinCostMatching)
//   Stage 7  Split            quads only: every element cut into quads
//   Stage 8  mesh::TMOP       the quads smoothed, with ZIPLINE's settings
//
// numbered as the guide's steps, except that it folds the smoothing into 7.
//
// There are two modes. By default the mesh is quad-dominant: Stages 1 to 5 at
// the target size, with the triangles the matching could not pair left in it.
// With Options::allQuad, Stages 1 to 5 run at twice the target size, on every
// other node of dS, and Stages 7 and 8 follow; the mesh has quads only.
//
// On a multi-material model every material region (Mesh::materialComponents) is
// packed, triangulated and paired as a domain of its own, with nodes on the
// interfaces that both sides share. So the mesh conforms to the interfaces and
// no element has two materials; ZIPLINE's field is aligned to them already. All
// of it is done in one pass over the whole model, an interface being a wall with
// something on both sides: FrameField has what that means for a walk and for the
// cross at a junction, BoundaryNodes for the nodes and for parity.
//
// The guide's step 6, local optimisation, is not implemented: the irregular
// nodes at the seams where fronts met stay where the matching left them, and
// Stage 8 moves nodes but not connectivity.
class BLOOM {
public:
    struct Options {
        // The target edge length: `spacing` times the diagonal of the bounding
        // box everywhere, or, when `sizes` is not empty, one length per mesh
        // vertex in the model's units. Where that is too long for the curves of
        // the model, where BoundaryNodes finds them crowded, the size is brought
        // down until it is not, and grows back at `grading` per unit of length.
        double spacing = 0.02;
        std::vector<double> sizes;
        double grading = 0.3;
        // Quads only, by packing and pairing at twice that and splitting. Takes
        // boundary.parity for EvenCurves, which this needs, and a negative
        // recombination.triangleCost for 1: a triangle left over is one node
        // with three quads here and no longer an element of the wrong kind, so
        // it is worth leaving two where pairing them would cost more than two
        // quads of quality 0 do.
        bool allQuad = false;
        // Below this |u| the interpolated cross is too short to have a
        // direction, and a point there takes its parent's.
        double rhoMin = 0.15;
        bloom::BoundaryNodes::Options boundary;
        bloom::FrontalPacking::Options packing;
        bloom::Recombination::Options recombination;
        // Stage 8, all-quad mode only. ZIPLINE's metric, quadrature and sweeps,
        // which are ATLAS's and UMBER's too, so that meshes of different methods
        // differ in the method and not in the smoothing. The one difference is
        // that the test on the energy is off. It is relative to the energy at
        // the start, and a split mesh can start with a quad so flat that next to
        // it all there is to gain later looks like nothing. Where `sizes` varies
        // the target is each quad's own size and not one for all, whatever
        // tmop.target says. maxSweeps = 0 to skip the stage.
        mesh::TMOP::Options tmop = [] {
            mesh::TMOP::Options t;
            t.metric = mesh::TMOP::ShapeSize007;
            t.quadrature = mesh::TMOP::Corners;
            t.maxSweeps = 1000;
            t.energyTolerance = -1.0;
            return t;
        }();
    };

    explicit BLOOM(std::shared_ptr<Mesh> mesh);
    BLOOM(std::shared_ptr<Mesh> mesh, const Options &options);

    // All the stages. The first form solves for the field, with ZIPLINE's own
    // options so that both start from the same one; the second takes any cross
    // field with one u = exp(4 i theta) per vertex, aligned to dS and to the
    // interfaces.
    void run();
    void run(const Eigen::VectorXcd &u);

    const Eigen::VectorXcd &getField() const { return u; }
    // The size at every vertex of the background mesh, brought down where that
    // was needed.
    const std::vector<double> &getSizes() const { return sizes; }
    const bloom::FrameField &getFrameField() const { return *frames; }
    // dS and the interfaces as the packing was seeded with them and the
    // triangulation constrained to them: at the target size, or in all-quad mode
    // every other node of that.
    const bloom::BoundaryNodes &getSeeds() const { return coarse ? *coarse : *boundary; }
    // The same at the target size: what the mesh has of them, in either mode.
    const bloom::BoundaryNodes &getBoundary() const { return *boundary; }
    const bloom::FrontalPacking &getPacking() const { return *packing; }
    const bloom::Triangulation &getTriangulation() const { return *triangulation; }
    const bloom::Recombination &getRecombination() const { return *recombination; }
    // The material ids of a stage's elements, from its regions().
    std::vector<int> materialsOf(const std::vector<int> &regions) const;
    // All-quad mode only. The mesh as split, and as smoothed; the vertices of
    // both start with getBoundary()'s nodes, in the same order.
    bool hasSplit() const { return split != nullptr; }
    bool hasSmoothedMesh() const { return smoothedMesh != nullptr; }
    const bloom::Split &getSplit() const { return *split; }
    const mesh::QuadMesh &getSmoothedMesh() const { return *smoothedMesh; }
    const mesh::TMOP::Report &getTMOPReport() const { return tmopReport; }

    // Stage 8 in its two halves, for a caller that runs TMOP itself, as the
    // viewer does from its dialog. The split mesh as the smoother has to be
    // given it: the ends of BoundaryNodes' curves are its corners, whatever
    // `mo.cornerAngle` says, and it is not turned round where it is folded. Then
    // the target, where the sizes vary: each quad its own, in `to`, which is
    // left alone where one size does for all.
    mesh::QuadMesh smootherInput(mesh::QuadMesh::Options mo = mesh::QuadMesh::Options()) const;
    void smootherTarget(mesh::TMOP::Options &to, const mesh::QuadMesh &input) const;
    const Mesh &getMesh() const { return *mesh; }

private:
    void discretise(const bloom::BoundaryNodes::Options &options);
    void smooth();

    std::shared_ptr<Mesh> mesh;
    Options options;
    Eigen::VectorXcd u;
    std::vector<double> wanted, sizes;   // before and after discretise()
    std::unique_ptr<bloom::FrameField> frames;
    std::unique_ptr<bloom::BoundaryNodes> boundary, coarse;
    std::unique_ptr<bloom::FrontalPacking> packing;
    std::unique_ptr<bloom::Triangulation> triangulation;
    std::unique_ptr<bloom::Recombination> recombination;
    std::unique_ptr<bloom::Split> split;
    std::unique_ptr<mesh::QuadMesh> smoothedMesh;
    mesh::TMOP::Report tmopReport;
};

#endif // __BLOOM_HXX__
