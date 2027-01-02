#include "BLOOM/BLOOM.hxx"

#include <algorithm>
#include <cmath>
#include <functional>
#include <queue>
#include <stdexcept>

#include "ZIPLINE/ZIPLINE.hxx"

BLOOM::BLOOM(std::shared_ptr<Mesh> m) : BLOOM(std::move(m), Options()) {}

BLOOM::BLOOM(std::shared_ptr<Mesh> m, const Options &opts) : mesh(std::move(m)), options(opts) {
    if (mesh->triangles.empty()) throw std::invalid_argument("BLOOM: the mesh has no triangles");
    if (!(options.packing.k > 0.0)) throw std::invalid_argument("BLOOM: the exclusion factor must be positive");
    wanted = options.sizes;
    if (wanted.empty()) {
        Point lo = mesh->vertices[mesh->triangles[0][0]], hi = lo;
        for (const Triangle &t : mesh->triangles)
            for (const int v : t)
                for (int a = 0; a < 2; ++a) {
                    lo[a] = std::min(lo[a], mesh->vertices[v][a]);
                    hi[a] = std::max(hi[a], mesh->vertices[v][a]);
                }
        wanted.assign(mesh->vertices.size(), options.spacing * normP(hi - lo));
    }
}

void BLOOM::run() {
    ZIPLINE zipline(mesh);
    zipline.finishField();
    run(zipline.getField().u_k);
}

void BLOOM::run(const Eigen::VectorXcd &field) {
    u = field;
    coarse.reset();
    split.reset();
    smoothedMesh.reset();
    tmopReport = mesh::TMOP::Report();

    bloom::BoundaryNodes::Options bo = options.boundary;
    bloom::Recombination::Options ro = options.recombination;
    if (options.allQuad) {
        bo.parity = bloom::BoundaryNodes::Parity::EvenCurves;
        if (ro.triangleCost < 0.0) ro.triangleCost = 1.0;
    }
    discretise(bo);
    std::vector<double> packed = sizes;
    if (options.allQuad) {
        for (double &h : packed) h *= 2.0;
        coarse = std::make_unique<bloom::BoundaryNodes>(boundary->halved());
    }

    frames = std::make_unique<bloom::FrameField>(*mesh, u, packed, options.rhoMin);
    packing = std::make_unique<bloom::FrontalPacking>(*frames, getSeeds().nodes(), options.packing);
    std::vector<Point> points;
    for (const auto &n : packing->nodes()) points.push_back(n.p);
    triangulation = std::make_unique<bloom::Triangulation>(std::move(points), getSeeds());
    recombination = std::make_unique<bloom::Recombination>(*triangulation, getSeeds(), ro);
    if (!options.allQuad) return;

    split = std::make_unique<bloom::Split>(*triangulation, *recombination, *boundary, *coarse);
    if (options.tmop.maxSweeps > 0) smooth();
}

void BLOOM::discretise(const bloom::BoundaryNodes::Options &bo) {
    sizes = wanted;
    // Each round halves the height of the caps in the way. A stretch no longer
    // than an edge of the background mesh is straight, so there is an end to it.
    for (int round = 0;; ++round) {
        boundary = std::make_unique<bloom::BoundaryNodes>(*mesh, sizes, bo);
        std::vector<int> crowded = boundary->crowded();
        if (crowded.empty() || round == 40) return;
        std::sort(crowded.begin(), crowded.end());
        crowded.erase(std::unique(crowded.begin(), crowded.end()), crowded.end());

        // From there outwards, nearest size first, no faster than the grading.
        using Entry = std::pair<double, int>;
        std::priority_queue<Entry, std::vector<Entry>, std::greater<Entry>> queue;
        for (const int v : crowded) queue.push({sizes[v] *= M_SQRT1_2, v});
        while (!queue.empty()) {
            const auto [h, v] = queue.top();
            queue.pop();
            if (h > sizes[v]) continue;
            const auto fan = mesh->vertexTriangles.trianglesForVertex(v);
            for (const int *t = fan.first; t != fan.second; ++t)
                for (const int w : mesh->triangles[*t]) {
                    const double most = h + options.grading * normP(mesh->vertices[w] - mesh->vertices[v]);
                    if (most < sizes[w]) queue.push({sizes[w] = most, w});
                }
        }
    }
}

std::vector<int> BLOOM::materialsOf(const std::vector<int> &regions) const {
    std::vector<int> materials;
    for (const int r : regions) materials.push_back(mesh->materialComponents[r].matId);
    return materials;
}

void BLOOM::smooth() {
    smoothedMesh = std::make_unique<mesh::QuadMesh>(smootherInput());
    mesh::TMOP::Options to = options.tmop;
    smootherTarget(to, *smoothedMesh);
    mesh::TMOP smoother(*smoothedMesh, to);
    smoother.run();
    tmopReport = smoother.getReport();
}

mesh::QuadMesh BLOOM::smootherInput(mesh::QuadMesh::Options mo) const {
    // The corners of the model are the ends of BoundaryNodes' curves, so they
    // are pinned as such, and every other node of dS and the interfaces slides:
    // how far the polygon happens to turn at one says how small a hole is, not
    // that it has a corner there.
    mo.cornerAngle = 180.0;
    mo.keepOrientation = true;   // a quad folded right over is TMOP's to untangle
    mesh::QuadMesh input(split->vertices(), split->quads(), materialsOf(split->regions()), mo);
    for (const auto &c : boundary->curves())
        if (!c.closed) { input.pinVertex(c.nodes.front()); input.pinVertex(c.nodes.back()); }
    input.classifyNodes();
    input.buildFeatureCurves();
    input.computeSlideTangents();
    input.computeQuality();   // whose counts of fixed and sliding nodes were from before the pins
    return input;
}

void BLOOM::smootherTarget(mesh::TMOP::Options &to, const mesh::QuadMesh &input) const {
    if (*std::max_element(sizes.begin(), sizes.end()) <= (1.0 + 1e-9) * *std::min_element(sizes.begin(), sizes.end()))
        return;
    // h at the centre of each quad, a quarter of the way into its element, all
    // scaled so that the squares would cover the domain exactly. The packing's
    // nodes carry the size they were placed with.
    to.target = mesh::TMOP::TargetPerQuadSize;
    to.perQuadSize.clear();
    double squares = 0.0, area = 0.0;
    auto sizesIn = [&](const int *v, int n) {
        auto at = [&](int k) { return packing->nodes()[v[(k + n) % n]].frame.h; };
        double mean = 0.0;
        for (int k = 0; k < n; ++k) mean += at(k) / n;
        for (int k = 0; k < n; ++k) {
            to.perQuadSize.push_back(0.25 * (at(k) + 0.5 * (at(k) + at(k + 1)) + mean + 0.5 * (at(k) + at(k - 1))));
            squares += to.perQuadSize.back() * to.perQuadSize.back();
        }
    };
    for (const auto &q : recombination->quads()) sizesIn(q.data(), 4);
    for (const Triangle &t : recombination->triangles()) sizesIn(t.data(), 3);
    for (size_t q = 0; q < split->quads().size(); ++q) area += input.signedArea(static_cast<int>(q));
    for (double &h : to.perQuadSize) h *= std::sqrt(area / squares);
}
