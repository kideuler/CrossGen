#ifndef __BLOOM_SPLIT_HXX__
#define __BLOOM_SPLIT_HXX__

#include <array>
#include <vector>

#include "BLOOM/BoundaryNodes.hxx"
#include "BLOOM/Recombination.hxx"
#include "BLOOM/Triangulation.hxx"
#include "mesh/Mesh.hxx"

namespace bloom {

// Step 7 of the frontal packing guide: a mesh of quads only, out of quads and
// triangles made at twice the size. A node goes on every edge and one inside
// every element, joined to the nodes on its edges; a quad becomes four quads
// and a triangle three, so what the matching left over is no longer a triangle
// but one node with three quads around it.
//
// Every edge is halved, which is why the packing and the pairing run at 2 h: the
// elements come out at h, about as many as a mesh made at h would have. All the
// nodes this adds are regular but the ones inside triangles, and every coarse
// node keeps the number of elements it had, so the irregular nodes of the mesh
// are the coarse ones and one per triangle.
//
// The node on a coarse segment of dS or an interface is not its midpoint. It is
// the node that BoundaryNodes::halved() left out there, so the walls of the mesh
// are the ones that were cut at h in the first place, and come back out of the
// chords they were packed on. Where it was cut coarsely for its curvature that
// node can be far enough inside the element for one of its quads to fold;
// putting that right is the smoother's work.
class Split {
public:
    struct Report {
        int fromQuads = 0, fromTriangles = 0;   // coarse elements
        double seconds = 0.0;
    };

    // `coarse` is `boundary` halved, and what `triangulation` was made on.
    Split(const Triangulation &triangulation, const Recombination &recombination, const BoundaryNodes &boundary,
          const BoundaryNodes &coarse);

    // The nodes of `boundary` first, in its numbering, then the interior ones.
    const std::vector<Point> &vertices() const { return vertices_; }
    // Counter-clockwise, each starting at the coarse node it is at. In order:
    // the four of every coarse quad, node by node, then the three of every
    // coarse triangle.
    const std::vector<std::array<int, 4>> &quads() const { return quads_; }
    // The region each is in, Mesh::materialComponents' index.
    const std::vector<int> &regions() const { return regions_; }
    const Report &report() const { return report_; }

private:
    std::vector<Point> vertices_;
    std::vector<std::array<int, 4>> quads_;
    std::vector<int> regions_;
    Report report_;
};

} // namespace bloom

#endif // __BLOOM_SPLIT_HXX__
