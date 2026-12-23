#include "BLOOM/Triangulation.hxx"

#include <algorithm>
#include <chrono>
#include <stdexcept>
#include <unordered_map>

#include "TriangleMesher.hpp"

namespace bloom {

Triangulation::Triangulation(std::vector<Point> points, const BoundaryNodes &seeds) : points_(std::move(points)) {
    const auto start = std::chrono::steady_clock::now();
    const std::runtime_error crossing("bloom::Triangulation: the boundary's segments cross each other or run through a "
                                      "point at this size; use a smaller one");
    using Mesher = triangle_wrapper::TriangleMesher2D;
    Mesher::MeshInput in;
    in.vertlist = points_;
    for (const auto &c : seeds.curves()) {
        std::vector<std::array<int, 2>> chain;
        for (int i = 0; i < c.segments; ++i) chain.push_back({c.nodes[i], c.nodes[(i + 1) % c.nodes.size()]});
        in.segment_loops.push_back(std::move(chain));
        in.type.push_back(static_cast<int>(Mesher::LoopType::Open));
    }
    Mesher::Options options;
    options.just_delaunay = true;
    options.output_neighbors = true;
    const Mesher::MeshOutput out = Mesher(options).triangulate(in);
    if (out.verts.size() != points_.size()) throw crossing;

    // The region on the left of each segment, by the segment's direction.
    auto key = [](int a, int b) { return (static_cast<long long>(a) << 32) | static_cast<unsigned>(b); };
    std::unordered_map<long long, int> left;
    for (const auto &loop : seeds.loops())
        for (size_t i = 0; i < loop.nodes.size(); ++i)
            left[key(loop.nodes[i], loop.nodes[(i + 1) % loop.nodes.size()])] = loop.region;

    // Triangle's neighbour k is opposite corner k, across the edge k + 1 -> k + 2.
    // regionAt(t, k) is the region the edge k -> k + 1 says triangle t is in: -1
    // on the far side of dS, and -2 if the edge is not a wall.
    const int n = static_cast<int>(out.triangles.size());
    std::vector<int> id(n, -1), kept;
    auto regionAt = [&](int t, int k) {
        const int a = out.triangles[t][k], b = out.triangles[t][(k + 1) % 3];
        const auto here = left.find(key(a, b));
        return here != left.end() ? here->second : left.count(key(b, a)) ? -1 : -2;
    };
    for (int s = 0; s < n; ++s) {
        if (id[s] >= 0) continue;
        int region = -1;
        for (int k = 0; k < 3; ++k) region = std::max(region, regionAt(s, k));
        if (region < 0) continue;
        ++report_.regions;
        id[s] = static_cast<int>(kept.size());
        kept.push_back(s);
        for (size_t head = kept.size() - 1; head < kept.size(); ++head) {
            const int t = kept[head];
            regions_.push_back(region);
            for (int k = 0; k < 3; ++k) {
                const int nb = out.neighbors[t][(k + 2) % 3], wall = regionAt(t, k);
                // Chords that do not cross can still pass each other by, where
                // two walls leave a corner at a small angle.
                if (wall == -2 ? nb < 0 : wall != region) throw crossing;
                if (wall != -2 || id[nb] >= 0) continue;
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
            const int a = out.triangles[t][k], b = out.triangles[t][(k + 1) % 3];
            used[a] = 1;
            nb[k] = regionAt(t, k) != -2 ? -1 : id[out.neighbors[t][(k + 2) % 3]];
            boundary += nb[k] < 0 && !left.count(key(b, a));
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
