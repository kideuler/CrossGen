#ifndef __BLOOM_TRIANGULATION_HXX__
#define __BLOOM_TRIANGULATION_HXX__

#include <array>
#include <vector>

#include "BLOOM/BoundaryNodes.hxx"
#include "mesh/Mesh.hxx"

namespace bloom {

// Step 4 of the frontal packing guide: the constrained Delaunay triangulation
// of the packed points, the segments between consecutive boundary nodes its
// constraints. No point is added: a Steiner point would be off the lattice and
// spoil the pairing around it.
//
// Shewchuk's Triangle does the work, on exact predicates. That matters here
// more than usual, since the four corners of every cell of a square lattice are
// as good as cocircular: whichever diagonal rounding picks is fine (step 5
// removes it), but an inconsistent pick is not.
//
// Which triangles are in the domain is read off the segments, not off seed
// points in the holes: a boundary curve runs with the domain on its left, so
// the triangle left of a segment is in, and so is everything reached from it
// without crossing one.
//
// The segments are chords of dS. Where a wall bends within one spacing, or two
// walls are closer than the chords' sagitta, chords can cross each other or cut
// off a packed point. The first has no triangulation without a new point and
// throws; the second leaves the point out, and is counted.
class Triangulation {
public:
    struct Report {
        int outside = 0;      // packed points the chords left out of the domain
        int components = 0;   // connected pieces of the triangulation
        int euler = 0;        // V - E + F: components - holes
        double seconds = 0.0;
    };

    Triangulation(std::vector<Point> points, const std::vector<BoundaryNodes::Curve> &curves);

    // The points as given, in the same numbering, those left out included.
    const std::vector<Point> &points() const { return points_; }
    // Counter-clockwise; neighbours()[t][k] is across the edge k -> k + 1, -1 on dS.
    const std::vector<Triangle> &triangles() const { return triangles_; }
    const std::vector<std::array<int, 3>> &neighbours() const { return neighbours_; }
    const Report &report() const { return report_; }

private:
    std::vector<Point> points_;
    std::vector<Triangle> triangles_;
    std::vector<std::array<int, 3>> neighbours_;
    Report report_;
};

} // namespace bloom

#endif // __BLOOM_TRIANGULATION_HXX__
