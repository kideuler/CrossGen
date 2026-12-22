#ifndef __BLOOM_POINT_INDEX_HXX__
#define __BLOOM_POINT_INDEX_HXX__

#include <algorithm>
#include <cmath>
#include <vector>

#include "mesh/Mesh.hxx"

namespace bloom {

// The accepted points, for the one question packing asks: does any of them in
// this box pass a test? Points are only ever added, one at a time, between
// questions.
//
// A uniform grid whose cells are bucket quadtrees. The guide asks for a hash
// grid with cells of the smallest exclusion width, or a quadtree when h spans
// more than a factor of ten; this is both at once. Its cells are sized by the
// *largest* exclusion width (the caller's choice of `cell`), so
//
//   - on a uniform size field no cell ever holds more than a handful of points,
//     none is split, and a query is a plain grid lookup of a few cells;
//   - where h is small a cell fills up and splits into quarters until each
//     holds at most kBucket points, so a coarse query over a fine region and a
//     fine query in a coarse cell both touch cells of the size of the local
//     spacing. A grid sized by the smallest h would have the coarse query scan
//     (h_max / h_min)^2 empty cells instead.
//
// A leaf's points are a linked list through `next`, so a leaf at the depth
// limit (coincident points, which only a degenerate boundary can give) simply
// grows longer.
class PointIndex {
public:
    PointIndex(const Point &low, const Point &high, double cell) : lo(low) {
        const double w = std::max(high[0] - low[0], 0.0), h = std::max(high[1] - low[1], 0.0);
        // At most about a million cells: past that they are empty at every
        // size a mesh is wanted at, and the quadtrees take up the difference.
        size = std::max({cell, std::sqrt(w * h / 1e6), std::max(w, h) / 1e6});
        nx = static_cast<int>(w / size) + 1;
        ny = static_cast<int>(h / size) + 1;
        nodes.resize(static_cast<size_t>(nx) * ny);
    }

    // Returns the new point's index, which counts up from 0.
    int insert(const Point &p) {
        const int id = static_cast<int>(pts.size());
        pts.push_back(p);
        next.push_back(-1);
        const int i = cellOf(p[0] - lo[0], nx), j = cellOf(p[1] - lo[1], ny);
        int n = j * nx + i;
        Point c{lo[0] + (i + 0.5) * size, lo[1] + (j + 0.5) * size};
        double half = 0.5 * size;
        int depth = 0;
        for (;;) {
            if (nodes[n].child < 0) {
                if (nodes[n].count < kBucket || depth == kMaxDepth) break;
                split(n, c);
            }
            descend(p, n, c, half);
            ++depth;
        }
        next[id] = nodes[n].head;
        nodes[n].head = id;
        ++nodes[n].count;
        return id;
    }

    // Whether test(index) holds for any point within `r` of c along both axes.
    template <class Test>
    bool any(const Point &c, double r, Test &&test) const {
        const int i0 = cellOf(c[0] - r - lo[0], nx), i1 = cellOf(c[0] + r - lo[0], nx);
        const int j0 = cellOf(c[1] - r - lo[1], ny), j1 = cellOf(c[1] + r - lo[1], ny);
        for (int j = j0; j <= j1; ++j)
            for (int i = i0; i <= i1; ++i)
                if (anyIn(j * nx + i, {lo[0] + (i + 0.5) * size, lo[1] + (j + 0.5) * size}, 0.5 * size, c, r, test))
                    return true;
        return false;
    }

    const std::vector<Point> &points() const { return pts; }

private:
    static constexpr int kBucket = 8;
    static constexpr int kMaxDepth = 32;

    struct Node {
        int head = -1;    // a leaf's points, through next[]
        int count = 0;
        int child = -1;   // the first of four consecutive children, -1 for a leaf
    };

    int cellOf(double x, int n) const {
        return static_cast<int>(std::min(std::max(x / size, 0.0), static_cast<double>(n - 1)));
    }

    // From node n, centred at c, to its child holding p.
    void descend(const Point &p, int &n, Point &c, double &half) const {
        const int right = p[0] >= c[0], up = p[1] >= c[1];
        half *= 0.5;
        c = {c[0] + (right ? half : -half), c[1] + (up ? half : -half)};
        n = nodes[n].child + 2 * up + right;
    }

    void split(int n, const Point &c) {
        const int first = static_cast<int>(nodes.size());
        nodes.resize(nodes.size() + 4);
        for (int q = nodes[n].head; q >= 0;) {
            const int after = next[q];
            Node &k = nodes[first + 2 * (pts[q][1] >= c[1]) + (pts[q][0] >= c[0])];
            next[q] = k.head;
            k.head = q;
            ++k.count;
            q = after;
        }
        nodes[n].head = -1;
        nodes[n].child = first;
    }

    template <class Test>
    bool anyIn(int n, const Point &m, double half, const Point &c, double r, Test &test) const {
        const Node &node = nodes[n];
        if (node.child < 0) {
            for (int q = node.head; q >= 0; q = next[q])
                if (std::fabs(pts[q][0] - c[0]) <= r && std::fabs(pts[q][1] - c[1]) <= r && test(q)) return true;
            return false;
        }
        const double k = 0.5 * half;
        for (int s = 0; s < 4; ++s) {
            // A point is right of (above) the centre line when it is on it.
            if ((s & 1) ? c[0] + r < m[0] : c[0] - r >= m[0]) continue;
            if ((s & 2) ? c[1] + r < m[1] : c[1] - r >= m[1]) continue;
            if (anyIn(node.child + s, {m[0] + ((s & 1) ? k : -k), m[1] + ((s & 2) ? k : -k)}, k, c, r, test))
                return true;
        }
        return false;
    }

    Point lo;
    double size = 1.0;
    int nx = 1, ny = 1;
    std::vector<Node> nodes;
    std::vector<Point> pts;
    std::vector<int> next;
};

} // namespace bloom

#endif // __BLOOM_POINT_INDEX_HXX__
