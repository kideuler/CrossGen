#include "BLOOM/Triangulation.hxx"

#include <algorithm>
#include <chrono>
#include <stdexcept>
#include <unordered_set>

#include "TriangleMesher.hpp"

namespace bloom {

Triangulation::Triangulation(std::vector<Point> points, const std::vector<BoundaryNodes::Curve> &curves)
    : points_(std::move(points)) {
    const auto start = std::chrono::steady_clock::now();
    using Mesher = triangle_wrapper::TriangleMesher2D;
    Mesher::MeshInput in;
    in.vertlist = points_;
    // Directed segments, the domain on the left.
    auto key = [](int a, int b) { return (static_cast<long long>(a) << 32) | static_cast<unsigned>(b); };
    std::unordered_set<long long> segments;
    for (const auto &c : curves) {
        std::vector<std::array<int, 2>> chain;
        const size_t n = c.nodes.size();
        for (size_t i = 0; i + 1 < n + (c.closed ? 1 : 0); ++i) {
            chain.push_back({c.nodes[i], c.nodes[(i + 1) % n]});
            segments.insert(key(chain.back()[0], chain.back()[1]));
        }
        in.segment_loops.push_back(std::move(chain));
        in.type.push_back(static_cast<int>(Mesher::LoopType::Open));
    }
    Mesher::Options options;
    options.just_delaunay = true;
    options.output_neighbors = true;
    const Mesher::MeshOutput out = Mesher(options).triangulate(in);
    if (out.verts.size() != points_.size())
        throw std::runtime_error("bloom::Triangulation: the boundary's segments cross each other or run through a "
                                 "point at this size; use a smaller one");

    // Triangle's neighbour k is opposite corner k, across the edge k + 1 -> k + 2.
    const int n = static_cast<int>(out.triangles.size());
    std::vector<int> id(n, -1), kept;
    auto edge = [&](int t, int k) { return key(out.triangles[t][k], out.triangles[t][(k + 1) % 3]); };
    auto reversed = [&](int t, int k) { return key(out.triangles[t][(k + 1) % 3], out.triangles[t][k]); };
    for (int s = 0; s < n; ++s) {
        if (id[s] >= 0) continue;
        bool in = false;
        for (int k = 0; k < 3; ++k) in = in || segments.count(edge(s, k));
        if (!in) continue;
        ++report_.components;
        id[s] = static_cast<int>(kept.size());
        kept.push_back(s);
        for (size_t head = kept.size() - 1; head < kept.size(); ++head) {
            const int t = kept[head];
            for (int k = 0; k < 3; ++k) {
                const int nb = out.neighbors[t][(k + 2) % 3];
                if (nb < 0 || id[nb] >= 0 || segments.count(edge(t, k)) || segments.count(reversed(t, k))) continue;
                id[nb] = static_cast<int>(kept.size());
                kept.push_back(nb);
            }
        }
    }

    std::vector<char> used(points_.size(), 0);
    int boundary = 0;
    for (const int t : kept) {
        triangles_.push_back(out.triangles[t]);
        std::array<int, 3> nb;
        for (int k = 0; k < 3; ++k) {
            used[out.triangles[t][k]] = 1;
            const int o = out.neighbors[t][(k + 2) % 3];
            const bool wall = segments.count(edge(t, k)) || segments.count(reversed(t, k));
            nb[k] = (o < 0 || wall) ? -1 : id[o];
            boundary += nb[k] < 0;
        }
        neighbours_.push_back(nb);
    }
    const int vertices = static_cast<int>(std::count(used.begin(), used.end(), 1));
    const int faces = static_cast<int>(triangles_.size());
    report_.outside = static_cast<int>(points_.size()) - vertices;
    report_.euler = vertices - (3 * faces + boundary) / 2 + faces;
    report_.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
}

} // namespace bloom
