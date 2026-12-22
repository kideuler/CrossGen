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
// here is what every other method in the code base calls a side of the model.
// A loop without one is a single closed curve.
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
        EvenCurves   // every n_C even, what the all-quad mode needs
    };

    struct Options {
        double cornerAngle = 20.0;   // degrees, BoundaryFeatures' rule
        Parity parity = Parity::EvenTotal;
    };

    struct Node {
        Point p{0.0, 0.0};
        int triangle = -1;   // a background triangle holding it
        int vertex = -1;     // the background vertex it is on, -1 inside an edge of dS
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

    const std::vector<Node> &nodes() const { return nodes_; }
    const std::vector<Curve> &curves() const { return curves_; }

private:
    std::vector<Node> nodes_;
    std::vector<Curve> curves_;
};

} // namespace bloom

#endif // __BLOOM_BOUNDARY_NODES_HXX__
