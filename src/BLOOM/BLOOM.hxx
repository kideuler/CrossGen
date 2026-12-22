#ifndef __BLOOM_HXX__
#define __BLOOM_HXX__

#include <memory>
#include <vector>

#include "BLOOM/BoundaryNodes.hxx"
#include "BLOOM/FrameField.hxx"
#include "BLOOM/FrontalPacking.hxx"
#include "BLOOM/Recombination.hxx"
#include "BLOOM/Triangulation.hxx"
#include "crossfield/CrossField.hxx"
#include "mesh/Mesh.hxx"

// BLOOM: quad meshing by frontal parallelogram packing, after Baudouin et al.
// 2014 (the points) and Remacle et al. 2012, Blossom-Quad (the pairing), as
// "Quad meshing of planar domains by frontal parallelogram packing" sets it
// out. Unlike the other methods it makes no blocks: it places the vertices of
// the mesh directly, on a square lattice that follows the cross field.
//
//   Stage 0  CrossField       the P1 MBO cross field, exactly ZIPLINE's Stage 1
//   Stage 1  FrameField       the frame and the size at any point
//   Stage 2  BoundaryNodes    dS discretised at the target size
//   Stage 3  FrontalPacking   the points, grown inward from those nodes
//   Stage 4  Triangulation    their constrained Delaunay triangulation
//   Stage 5  Recombination    triangles paired into quads, by an exact
//                             minimum-cost matching (MinCostMatching)
//
// The guide's steps 6 and 7 -- the local optimisation and the all-quad split --
// are not implemented; what comes out is a quad-dominant mesh, its seams and
// singularities as the matching left them. Material interfaces are not honoured: the field is aligned to
// them, since ZIPLINE's is, but no node is placed on them.
class BLOOM {
public:
    struct Options {
        // The target edge length: `spacing` times the diagonal of the bounding
        // box everywhere, or, when `sizes` is not empty, one length per mesh
        // vertex in the model's units.
        double spacing = 0.02;
        std::vector<double> sizes;
        // Below this |u| the interpolated cross is too short to have a
        // direction, and a point there takes its parent's.
        double rhoMin = 0.15;
        bloom::BoundaryNodes::Options boundary;
        bloom::FrontalPacking::Options packing;
        bloom::Recombination::Options recombination;
    };

    explicit BLOOM(std::shared_ptr<Mesh> mesh);
    BLOOM(std::shared_ptr<Mesh> mesh, const Options &options);

    // All the stages. The first form solves for the field, with ZIPLINE's own
    // options so that both start from the same one; the second takes any cross
    // field with one u = exp(4 i theta) per vertex, aligned to dS.
    void run();
    void run(const Eigen::VectorXcd &u);

    const Eigen::VectorXcd &getField() const { return u; }
    const std::vector<double> &getSizes() const { return sizes; }
    const bloom::FrameField &getFrameField() const { return *frames; }
    const bloom::BoundaryNodes &getBoundary() const { return *boundary; }
    const bloom::FrontalPacking &getPacking() const { return *packing; }
    const bloom::Triangulation &getTriangulation() const { return *triangulation; }
    const bloom::Recombination &getRecombination() const { return *recombination; }
    const Mesh &getMesh() const { return *mesh; }

private:
    std::shared_ptr<Mesh> mesh;
    Options options;
    Eigen::VectorXcd u;
    std::vector<double> sizes;
    std::unique_ptr<bloom::FrameField> frames;
    std::unique_ptr<bloom::BoundaryNodes> boundary;
    std::unique_ptr<bloom::FrontalPacking> packing;
    std::unique_ptr<bloom::Triangulation> triangulation;
    std::unique_ptr<bloom::Recombination> recombination;
};

#endif // __BLOOM_HXX__
