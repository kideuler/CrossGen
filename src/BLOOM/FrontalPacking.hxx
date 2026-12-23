#ifndef __BLOOM_FRONTAL_PACKING_HXX__
#define __BLOOM_FRONTAL_PACKING_HXX__

#include <vector>

#include "BLOOM/BoundaryNodes.hxx"
#include "BLOOM/FrameField.hxx"
#include "mesh/Mesh.hxx"

namespace bloom {

// Step 3 of the frontal packing guide: a near-square lattice grown inward from
// the boundary nodes, a layer at a time (Baudouin et al. 2014).
//
// The oldest point p of a first-in-first-out queue proposes the four points one
// spacing away along +-d1 and +-d2. A candidate c is accepted, and queued,
// unless
//
//   - the segment p -> c leaves the domain (FrameField::walk);
//   - an accepted point q is within k h(c) of it in the L-infinity norm of the
//     frame at c. The square is what makes the lattice square: a disk lets a
//     point in diagonally and packs triangles;
//   - one of the four probes c +- (h/2) d1, c +- (h/2) d2 leaves the domain,
//     which means a wall within half a spacing.
//
// The spacing is the mean of the sizes at p and at p + h(p) s, so a graded size
// field grades the lattice.
//
// A material interface is a wall like dS (FrameField), with a front to either
// side of it: a boundary node proposes once from every side of the interfaces it
// is on, with the frame of that side. The lattices of two regions meet at the
// nodes they share and have nothing else to do with each other.
//
// Departures from the guide's listing, both next to a singularity: a point
// accepted where the field is unreliable *keeps* the frame it inherited, and
// proposes with it (the listing recomputes the frame when the point is popped,
// and so gets back the meaningless angle it had just set aside); and the
// exclusion test comes before the probes, which changes nothing in the result
// and saves four walks on the three candidates in four that land on a
// neighbour.
class FrontalPacking {
public:
    struct Options {
        // The exclusion factor. Up to 1/sqrt(2) a point one spacing away is
        // never rejected however its frame is turned; much below 0.6 the seams
        // where fronts meet fill with short edges.
        double k = 0.65;
    };

    struct Node {
        Point p{0.0, 0.0};
        // The frame it proposes with, inherited next to a singularity. At a
        // node with several sides, that of the first.
        Frame frame;
        int parent = -1;   // -1 for a boundary node
        int layer = 0;     // steps from the boundary
    };

    struct Report {
        int boundary = 0, interior = 0, layers = 0;
        int inherited = 0;         // accepted with their parent's frame
        // The candidates, by what became of them.
        long outside = 0, excluded = 0, nearWall = 0;
    };

    FrontalPacking(const FrameField &field, const std::vector<BoundaryNodes::Node> &seeds, const Options &options);

    // The boundary nodes first, in BoundaryNodes' numbering, then the interior
    // points in the order they were accepted.
    const std::vector<Node> &nodes() const { return nodes_; }
    const Report &report() const { return report_; }

private:
    std::vector<Node> nodes_;
    Report report_;
};

} // namespace bloom

#endif // __BLOOM_FRONTAL_PACKING_HXX__
