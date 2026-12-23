#ifndef __BLOOM_BOUNDARY_NODES_HXX__
#define __BLOOM_BOUNDARY_NODES_HXX__

#include <vector>

#include "mesh/Mesh.hxx"

namespace bloom {

// Step 2 of the frontal packing guide: dS cut into curves at its corners, and
// each curve into segments about h long. The nodes never move afterwards; they
// are the seeds of the front, and their segments the constraints of the
// triangulation to come.
//
// A curve C gets n_C = round(int_C ds / h) segments, each carrying the same
// share of that integral. dS is the polyline of the background mesh and log h
// is linear along each of its edges, so the integral and its inverse are both
// closed forms and the nodes sit exactly where the rule puts them.
//
// Corners are BoundaryFeatures' (turning by more than cornerAngle), so a curve
// here is what every other method in the code base calls a side of the model,
// with one exception: the vertices of a curve the background mesh samples so
// coarsely that it turns by more than that at each of them are not corners. A
// loop without a corner is a single closed curve.
//
// Material interfaces are not honoured: only dS is discretised.
class BoundaryNodes {
public:
    // What to do about parity. A triangulation with n_b boundary nodes has an
    // even number of triangles exactly when n_b is even (the guide's step 4),
    // and only an even number of triangles can all be paired into quads.
    enum class Parity {
        Free,        // n_C as rounded
        EvenTotal,   // n_b even: at most one curve gets one segment more or less
        // Every n_C even, so that halved() keeps both ends of every curve, and
        // the halves by EvenTotal's rule: what the all-quad mode needs. The
        // guide asks for the first only. Without the second one model in two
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
        int triangle = -1;   // a background triangle holding it
        int vertex = -1;     // the background vertex it is on, -1 inside an edge of dS
        // The interior angle, in radians, of the polygon these nodes cut dS
        // into: what the elements at the node have to share between them.
        double angle = 0.0;
    };

    // Nodes in order along the curve with the domain on the left, both ends
    // included; a closed curve does not repeat its first.
    struct Curve {
        std::vector<int> nodes;
        bool closed = false;
        double measure = 0.0;   // int ds / h: the segments it would like
        int segments = 0;
    };

    BoundaryNodes(const Mesh &mesh, const std::vector<double> &sizes, const Options &options);

    // Every other node of every curve, both its ends kept: dS at twice the
    // spacing, the coarse boundary of the guide's step 7. Segment s of a curve
    // here stands for segments 2 s and 2 s + 1 of the same curve there, and
    // passes by its node 2 s + 1. Its nodes keep the angle they have there, the
    // one the split mesh will have. Needs Parity::EvenCurves.
    BoundaryNodes halved() const;

    const std::vector<Node> &nodes() const { return nodes_; }
    const std::vector<Curve> &curves() const { return curves_; }
    // What halved() was taken of: the number each node had there. Empty on a
    // boundary that is not one.
    const std::vector<int> &origin() const { return origin_; }

private:
    BoundaryNodes() = default;

    std::vector<Node> nodes_;
    std::vector<Curve> curves_;
    std::vector<int> origin_;
};

} // namespace bloom

#endif // __BLOOM_BOUNDARY_NODES_HXX__
