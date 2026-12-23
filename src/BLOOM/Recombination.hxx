#ifndef __BLOOM_RECOMBINATION_HXX__
#define __BLOOM_RECOMBINATION_HXX__

#include <array>
#include <vector>

#include "BLOOM/BoundaryNodes.hxx"
#include "BLOOM/Triangulation.hxx"
#include "mesh/Mesh.hxx"

namespace bloom {

// Blossom-Quad's rating of a quad by its worst angle (Remacle et al. 2012):
// 1 for a rectangle, 0 when an angle reaches 0 or 180 degrees or the quad is
// not strictly convex. Corners counter-clockwise.
double quadQuality(const std::array<Point, 4> &q);

// The least sine over the corners, negative at a reflex one: the validity
// margin of the guide's step 6.
double scaledJacobian(const std::array<Point, 4> &q);

// Step 5 of the frontal packing guide: triangles fused in pairs into quads, by
// an exact minimum-cost matching on the dual graph. A pair costs one minus the
// quality of its quad. It is no edge of the graph if its quad
//
//   - is not strictly convex;
//   - is in two materials, one triangle on either side of an interface;
//   - or leaves its region with one element at a boundary node, instead of the
//     two triangles, where by the guide's step 6 there should be two or more,
//     round(angle / 90 degrees). A quad laid flat along a wall is one: its
//     corner there is the wall's angle, and no smoothing can change that, while
//     a flat corner inside a region is a node off its place. (A node with only
//     one triangle to begin with has that corner paired or not.)
//
// Two right isosceles triangles cost nothing across the hypotenuse and a half
// across a leg, so on the lattice the optimum is the diagonals Delaunay drew,
// and everything it has to decide is at the seams.
//
// The matching is the cheapest of maximum size. Triangles it leaves out stay
// triangles: at least one per region with an odd number of them, and otherwise
// only where no perfect matching exists. The guide's other way, dear extra edges
// between triangles on neighbouring boundary segments, is not used: such a pair
// is no quad, and it needs a repair afterwards.
class Recombination {
public:
    struct Options {
        // What leaving a triangle out costs, in the same units (a pair costs
        // from 0 to 1). Below zero, more than any quad: as few triangles as
        // possible, however bad the quads that takes. 0.5, say, leaves two
        // triangles wherever that is cheaper than a pair of cost 1 would be.
        double triangleCost = -1.0;
    };

    struct Report {
        double cost = 0.0;            // sum of 1 - quality over the quads
        int pairs = 0;                // edges of the dual graph
        int startUnmatched = 0;       // triangles the exact searches had to place
        bool optimal = false;         // proved by the matching's dual certificate
        double seconds = 0.0;
    };

    // `seeds` is the boundary the triangulation was constrained to, whose nodes
    // are its first points.
    Recombination(const Triangulation &triangulation, const BoundaryNodes &seeds, const Options &options);

    // Counter-clockwise, in the triangulation's point numbering.
    const std::vector<std::array<int, 4>> &quads() const { return quads_; }
    const std::vector<Triangle> &triangles() const { return triangles_; }
    const std::vector<double> &quality() const { return quality_; }   // per quad
    // The region of each element, the quads first: Mesh::materialComponents' index.
    const std::vector<int> &regions() const { return regions_; }
    const Report &report() const { return report_; }

private:
    std::vector<std::array<int, 4>> quads_;
    std::vector<Triangle> triangles_;
    std::vector<double> quality_;
    std::vector<int> regions_;
    Report report_;
};

} // namespace bloom

#endif // __BLOOM_RECOMBINATION_HXX__
