#include "BLOOM/Split.hxx"

#include <chrono>
#include <unordered_map>

namespace bloom {

Split::Split(const Triangulation &T, const Recombination &R, const BoundaryNodes &boundary, const BoundaryNodes &coarse) {
    const auto start = std::chrono::steady_clock::now();
    for (const auto &n : boundary.nodes()) vertices_.push_back(n.p);

    // The coarse points that are in an element, in the new numbering.
    std::vector<int> id(T.points().size(), -1);
    for (size_t i = 0; i < coarse.nodes().size(); ++i) id[i] = coarse.origin()[i];
    for (const Triangle &t : T.triangles())
        for (const int v : t) {
            if (id[v] >= 0) continue;
            id[v] = static_cast<int>(vertices_.size());
            vertices_.push_back(T.points()[v]);
        }

    // The node on each edge, those of the walls first.
    std::unordered_map<MeshEdgeKey, int, MeshEdgeKeyHash> middle;
    for (size_t c = 0; c < coarse.curves().size(); ++c) {
        const std::vector<int> &n = coarse.curves()[c].nodes;
        for (int s = 0; s < coarse.curves()[c].segments; ++s)
            middle[MeshEdgeKey(n[s], n[(s + 1) % n.size()])] = boundary.curves()[c].nodes[2 * s + 1];
    }
    auto onEdge = [&](int a, int b) {
        const auto found = middle.emplace(MeshEdgeKey(a, b), static_cast<int>(vertices_.size()));
        if (found.second) vertices_.push_back((T.points()[a] + T.points()[b]) * 0.5);
        return found.first->second;
    };

    auto split = [&](const int *v, int n, int region) {
        Point c{0.0, 0.0};
        for (int k = 0; k < n; ++k) c = c + T.points()[v[k]] / n;
        const int centre = static_cast<int>(vertices_.size());
        vertices_.push_back(c);
        int before = onEdge(v[n - 1], v[0]);
        for (int k = 0; k < n; ++k) {
            const int after = onEdge(v[k], v[(k + 1) % n]);
            quads_.push_back({id[v[k]], after, centre, before});
            regions_.push_back(region);
            before = after;
        }
    };
    for (size_t q = 0; q < R.quads().size(); ++q) split(R.quads()[q].data(), 4, R.regions()[q]);
    for (size_t t = 0; t < R.triangles().size(); ++t)
        split(R.triangles()[t].data(), 3, R.regions()[R.quads().size() + t]);

    report_.fromQuads = static_cast<int>(R.quads().size());
    report_.fromTriangles = static_cast<int>(R.triangles().size());
    report_.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
}

} // namespace bloom
