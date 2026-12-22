#include "BLOOM/BLOOM.hxx"

#include <algorithm>
#include <stdexcept>

#include "ZIPLINE/ZIPLINE.hxx"

BLOOM::BLOOM(std::shared_ptr<Mesh> m) : BLOOM(std::move(m), Options()) {}

BLOOM::BLOOM(std::shared_ptr<Mesh> m, const Options &opts) : mesh(std::move(m)), options(opts) {
    if (mesh->triangles.empty()) throw std::invalid_argument("BLOOM: the mesh has no triangles");
    if (!(options.packing.k > 0.0)) throw std::invalid_argument("BLOOM: the exclusion factor must be positive");
    sizes = options.sizes;
    if (sizes.empty()) {
        Point lo = mesh->vertices[mesh->triangles[0][0]], hi = lo;
        for (const Triangle &t : mesh->triangles)
            for (const int v : t)
                for (int a = 0; a < 2; ++a) {
                    lo[a] = std::min(lo[a], mesh->vertices[v][a]);
                    hi[a] = std::max(hi[a], mesh->vertices[v][a]);
                }
        sizes.assign(mesh->vertices.size(), options.spacing * normP(hi - lo));
    }
}

void BLOOM::run() {
    ZIPLINE zipline(mesh);
    zipline.finishField();
    run(zipline.getField().u_k);
}

void BLOOM::run(const Eigen::VectorXcd &field) {
    u = field;
    frames = std::make_unique<bloom::FrameField>(*mesh, u, sizes, options.rhoMin);
    boundary = std::make_unique<bloom::BoundaryNodes>(*mesh, sizes, options.boundary);
    packing = std::make_unique<bloom::FrontalPacking>(*frames, boundary->nodes(), options.packing);
    std::vector<Point> points;
    for (const auto &n : packing->nodes()) points.push_back(n.p);
    triangulation = std::make_unique<bloom::Triangulation>(std::move(points), boundary->curves());
    recombination = std::make_unique<bloom::Recombination>(*triangulation, options.recombination);
}
