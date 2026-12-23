#ifndef __BLOOM_BOUNDARY_NODES_HXX__
#define __BLOOM_BOUNDARY_NODES_HXX__

#include <vector>

#include "mesh/Mesh.hxx"

namespace bloom {

// Step 2 of the frontal packing guide: the boundary cut into curves at its
// corners, and each curve into segments about h long. The nodes never move
// afterwards; they are the seeds of the front, and their segments the
// constraints of the triangulation to come.
//
// ### Which boundary
//
// That of every material region (Mesh::materialComponents), dS and the
// interfaces both: an element that straddles an interface has two materials, so
// each region is a domain of its own, and all it shares with its neighbours is
// the nodes on the interfaces between them. An interface is therefore one curve
// with a region on either side of it, and dS is the case where one side is
// empty. In the guide this is the variant "internal curves".
//
// ### Curves and corners
//
// A curve ends where more or fewer than two edges of the network of dS and the
// interfaces meet, which is a junction or an interface reaching dS, and at the
// corners. Those are BoundaryFeatures' (turning by more than cornerAngle), so a
// curve here is what every other method in the code base calls a side of the
// model, with one exception: the vertices of a curve the background mesh samples
// so coarsely that it turns by more than that at each of them are not corners. A
// loop with neither is a single closed curve.
//
// A curve C gets n_C = round(int_C ds / h) segments, each carrying the same
// share of that integral. The curves are polylines of the background mesh and
// log h is linear along each of its edges, so the integral and its inverse are
// both closed forms and the nodes sit exactly where the rule puts them.
//
// ### Where chords do not do
//
// The mesh is made on the polygons these nodes span, so those have to be drawn
// like the curves are. A segment stands for a stretch of curve, and what lies
// between the two, the cap, changes sides. If no other wall reaches into a cap,
// no two segments cross and every region's polygon has the region's topology;
// if one does, where a thin layer bends or two walls leave a corner almost
// together, segments cross or a layer turns inside out. A wall just clear of a
// cap leaves a layer that is sound but next to nothing thick in places, and in
// all-quad mode folded over once Split has put its nodes back on the curves. So
// a cap's mirror image in its segment is to be clear as well: no wall nearer the
// curve than twice as far as the segment is.
//
// crowded() names the stretches where one is. The remedy is a smaller size there
// (the height of a cap goes with its square), which is BLOOM's to choose.
class BoundaryNodes {
public:
    // What to do about parity. A triangulation with n_b boundary segments has an
    // even number of triangles exactly when n_b is even (the guide's step 4),
    // and only an even number of triangles can all be paired into quads. No quad
    // has a triangle from either side of an interface, so with materials this is
    // a condition on each region's own boundary, and an interface counts for both
    // the regions it separates. The cheapest set of curves to give a segment more
    // or less is then a T-join of the graph with the regions and the outside as
    // vertices and the curves as edges: exactly the regions that are odd want an
    // odd number of theirs changed. It is found exactly, by shortest paths
    // between the odd ones and MinCostMatching over those. With one region it is
    // one curve.
    enum class Parity {
        Free,        // n_C as rounded
        EvenTotal,   // n_b even in every region
        // Every n_C even, so that halved() keeps both ends of every curve, and
        // the halves by EvenTotal's rule: what the all-quad mode needs. The
        // guide asks for the first only. Without the second one region in two
        // starts the coarse pairing with an odd number of triangles, and the
        // one that is bound to be left over is an irregular node for nothing.
        EvenCurves
    };

    struct Options {
        double cornerAngle = 20.0;   // degrees, BoundaryFeatures' rule
        Parity parity = Parity::EvenTotal;
    };

    struct Node {
        Point p{0.0, 0.0};
        int triangle = -1;       // a background triangle holding it
        int across = -1;         // inside an edge of an interface, the triangle on its other side
        int vertex = -1;         // the background vertex it is on, -1 inside an edge
        bool onBoundary = true;  // on dS, and not only on interfaces
    };

    // Nodes in order along the curve with region `left` on the left, both ends
    // included; a closed curve does not repeat its first.
    struct Curve {
        std::vector<int> nodes;
        bool closed = false;
        double measure = 0.0;       // int ds / h: the segments it would like
        int segments = 0;
        int left = -1, right = -1;  // the region on either side, -1 for none: right is, on dS
    };

    // One closed loop of one region's boundary: the polygon these nodes cut it
    // into, walked with the region on the left.
    struct Loop {
        int region = -1;
        std::vector<int> nodes;     // does not repeat its first
        // The interior angle at each, in radians: what the region's elements at
        // the node have to share between them.
        std::vector<double> angle;
    };

    BoundaryNodes(const Mesh &mesh, const std::vector<double> &sizes, const Options &options);

    // Every other node of every curve, both its ends kept: the boundary at twice
    // the spacing, the coarse one of the guide's step 7. Segment s of a curve
    // here stands for segments 2 s and 2 s + 1 of the same curve there, and
    // passes by its node 2 s + 1. The angles are the ones the nodes have there,
    // which are those of the split mesh. Needs Parity::EvenCurves.
    BoundaryNodes halved() const;

    const std::vector<Node> &nodes() const { return nodes_; }
    const std::vector<Curve> &curves() const { return curves_; }
    const std::vector<Loop> &loops() const { return loops_; }
    // The background vertices of every stretch of curve with another wall too
    // near for its segment; under Parity::EvenCurves, for halved()'s segment.
    // Empty means the polygons are sound.
    const std::vector<int> &crowded() const { return crowded_; }
    // What halved() was taken of: the number each node had there. Empty on a
    // boundary that is not one.
    const std::vector<int> &origin() const { return origin_; }

private:
    BoundaryNodes() = default;

    std::vector<Node> nodes_;
    std::vector<Curve> curves_;
    std::vector<Loop> loops_;
    std::vector<int> crowded_;
    std::vector<int> origin_;
};

} // namespace bloom

#endif // __BLOOM_BOUNDARY_NODES_HXX__
