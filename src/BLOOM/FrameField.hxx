#ifndef __BLOOM_FRAME_FIELD_HXX__
#define __BLOOM_FRAME_FIELD_HXX__

#include <array>
#include <vector>

#include <Eigen/Dense>

#include "mesh/Mesh.hxx"

namespace bloom {

// The cross and the target size at one point.
//
// Which of the four branches theta comes out on is arbitrary, and nothing
// that reads a Frame may depend on it: a quarter turn permutes the four
// candidates p +- h d1, p +- h d2 and leaves the L-infinity length alone. That
// is why the field is never combed.
struct Frame {
    Point d1{1.0, 0.0};
    double h = 0.0;
    bool reliable = false;   // |u| at least rhoMin: false next to a singularity
    int triangle = -1;       // the background triangle the point is in

    Point d2() const { return {-d1[1], d1[0]}; }
};

// The L-infinity length of `delta` in the frame of d1.
inline double linf(const Point &delta, const Point &d1) {
    return std::max(std::fabs(dotP(delta, d1)), std::fabs(cross2(d1, delta)));
}

// Step 1 of "Quad meshing of planar domains by frontal parallelogram packing":
// the frame and the size at any point of the domain, read off a cross field
// that is P1 on the background mesh (one u = exp(4 i theta) per vertex, what
// CrossField leaves) and a size per vertex.
//
// u is interpolated linearly and normalised afterwards; h is interpolated
// through log h, so a size field grades geometrically and stays positive.
//
// ### Walking, and what a failed walk means
//
// Every query starts from a triangle near its answer, so points are located by
// walking and not by a search structure: a candidate is one spacing from its
// parent, and the parent knows its triangle. The guide lets the walk go
// whichever way brings it nearer and reads "left through dS" as "outside".
// That is only true of a convex domain. Behind a reflex corner or a hole such
// a walk can leave through dS on its way to a point that is inside, or
// arrive at one the parent cannot see.
//
// walk() therefore follows the segment itself, triangle by triangle, and
// succeeds exactly when the whole segment is in the domain. Its two callers
// want precisely that: a candidate on the far side of a slot continues no
// lattice of its parent's, and is left to the front of the wall it is behind
// (every wall starts one); and a clearance probe that crosses a thin hole has
// found a wall, though its end is inside.
class FrameField {
public:
    FrameField(const Mesh &mesh, const Eigen::VectorXcd &u, const std::vector<double> &sizes, double rhoMin);

    // The triangle holding b if the segment a -> b stays in the domain, else
    // -1. `t` must hold a (closed).
    int walk(int t, const Point &a, const Point &b) const;

    // The same from background vertex v, which is in many triangles: the one
    // of its fan that the segment leaves into is found first. A corner of dS
    // needs this, because from the wrong triangle of a reflex fan the walk can
    // turn about the corner the wrong way and leave the domain.
    int walkFromVertex(int v, const Point &b) const;

    // Frame and size at x, in triangle t.
    Frame at(int t, const Point &x) const;

    double minSize() const { return hMin; }
    double maxSize() const { return hMax; }
    const Mesh &getMesh() const { return *mesh; }

private:
    // Everything a step of a walk and an interpolation read, in one place and
    // counter-clockwise whatever the mesh's own orientation. nb[k] is across
    // the edge p[k] -> p[k + 1].
    struct Cell {
        std::array<Point, 3> p;
        std::array<int, 3> nb;
        std::array<int, 3> v;
        double tolerance;    // the cross product below which a point is on an edge
    };

    const Mesh *mesh;
    std::vector<Cell> cells;
    std::vector<Point> u;
    std::vector<double> logH;
    double rhoMin;
    double hMin = 0.0, hMax = 0.0;
};

} // namespace bloom

#endif // __BLOOM_FRAME_FIELD_HXX__
