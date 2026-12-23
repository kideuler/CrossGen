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
//
// ### Material interfaces
//
// are walls like dS: a walk does not cross one, so "the domain" above is the
// material region the segment starts in. They differ from dS in that there is
// something to see on both sides, and the two sides need not agree. On a smooth
// stretch they do, the cross there being the interface's own tangent. Where
// interfaces meet one another or dS at an odd angle, no single cross is along
// all of them, and the field's value at that vertex is a compromise or free. So
// each side of an interface vertex, a sector of the triangles round it, gets a
// value of its own: the one CrossField gives a corner of dS of the same angle
// (Table 1 of Viertel, Osting and Staten, IMR 2019), whose arms lie the same way
// to both its walls.
class FrameField {
public:
    FrameField(const Mesh &mesh, const Eigen::VectorXcd &u, const std::vector<double> &sizes, double rhoMin);

    // The triangle holding b if the segment a -> b stays in the region, else
    // -1. `t` must hold a (closed).
    int walk(int t, const Point &a, const Point &b) const;

    // The triangles round background vertex v, in the runs that walls cut them
    // into: one run on dS or inside a region, one for every side of an
    // interface.
    std::vector<std::vector<int>> sectors(int v) const;

    // The same as walk() from background vertex v into one of its sectors, of
    // whose triangles the one that the segment leaves into is found first. A
    // corner needs this, because from the wrong triangle of a reflex fan the
    // walk can turn about the corner the wrong way and leave the region.
    int walkFromVertex(int v, const std::vector<int> &sector, const Point &b) const;

    // Frame and size at x, in triangle t.
    Frame at(int t, const Point &x) const;

    double minSize() const { return hMin; }
    double maxSize() const { return hMax; }
    const Mesh &getMesh() const { return *mesh; }

private:
    // Everything a step of a walk and an interpolation read, in one place and
    // counter-clockwise whatever the mesh's own orientation. nb[k] is across
    // the edge p[k] -> p[k + 1], -1 if that is a wall.
    struct Cell {
        std::array<Point, 3> p;
        std::array<Point, 3> u;
        std::array<int, 3> nb;
        std::array<int, 3> v;
        double tolerance;    // the cross product below which a point is on an edge

        int cornerAt(int vertex) const { return v[0] == vertex ? 0 : v[1] == vertex ? 1 : 2; }
    };

    const Mesh *mesh;
    std::vector<Cell> cells;
    std::vector<double> logH;
    double rhoMin;
    double hMin = 0.0, hMax = 0.0;
};

} // namespace bloom

#endif // __BLOOM_FRAME_FIELD_HXX__
