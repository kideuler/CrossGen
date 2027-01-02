#include "viewer/Workspace.hxx"

#include <QFileInfo>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <map>
#include <sstream>
#include <stdexcept>

namespace viewer {

namespace {

// Mesh's reader trusts its file: a face that names a vertex the file has not
// given yet reads past the end of an array. That is fair for a corpus the same
// repository wrote and not for a file picked in a dialog, so the faces are
// checked here first.
void checkOBJ(const std::string &path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("the file cannot be read");
    long vertices = 0, faces = 0, number = 0;
    for (std::string line; std::getline(in, line);) {
        ++number;
        std::istringstream words(line);
        std::string tag;
        words >> tag;
        if (tag == "v") ++vertices;
        if (tag != "f") continue;
        for (std::string word; words >> word;) {
            char *end = nullptr;
            const long i = std::strtol(word.c_str(), &end, 10);
            if (end == word.c_str()) continue;   // as the reader skips it
            if (i == 0 || i > vertices || -i > vertices)
                throw std::runtime_error("line " + std::to_string(number) + " has a face on vertex " +
                                         std::to_string(i) + ", and there are " + std::to_string(vertices) +
                                         " before it");
        }
        ++faces;
    }
    if (faces == 0) throw std::runtime_error("there are no faces in the file");
}

} // namespace

double Model::unit() const {
    const double half = 0.5 * std::max(bounds.maxx - bounds.minx, bounds.maxy - bounds.miny);
    return half > 0.0 && std::isfinite(half) ? std::pow(10.0, std::round(std::log10(half))) : 1.0;
}

bool Model::multiMaterial() const {
    if (!mesh) return false;
    for (size_t t = 1; t < mesh->triangleMatId.size(); ++t)
        if (mesh->triangleMatId[t] != mesh->triangleMatId[0]) return true;
    return false;
}

Model Model::read(const std::string &path) {
    Model m;
    const QFileInfo file(QString::fromStdString(path));
    if (!file.isReadable() || file.isDir()) throw std::runtime_error("the file cannot be read");

    const QString suffix = file.suffix().toLower();
    if (suffix == "step" || suffix == "stp") {
        m.domain = geom::PlanarDomain::readSTEP(path).normalised();
        m.curves = domainCurves(*m.domain);
        const std::array<geom::Vec<2>, 2> box = m.domain->bounds();
        m.bounds.minx = box[0][0]; m.bounds.miny = box[0][1];
        m.bounds.maxx = box[1][0]; m.bounds.maxy = box[1][1];
    } else {
        checkOBJ(path);
        m.mesh = std::make_shared<Mesh>(path);
        if (m.mesh->triangles.empty()) throw std::runtime_error("there are no triangles in the file");
        m.bounds     = computeBounds(*m.mesh);
        m.avgEdge    = averageTriangleEdgeLength(*m.mesh);
        m.glyphScale = 0.7 * m.avgEdge;
    }
    m.path = path;
    m.name = file.completeBaseName().toStdString();
    if (m.name.empty()) m.name = "model";
    return m;
}

void Model::triangulate(double size) {
    const geom::PlanarMesh pm = domain->triangulate(size);
    std::vector<Point> points;
    points.reserve(pm.points.size());
    for (const geom::Vec<2> &p : pm.points) points.push_back(Point{p[0], p[1]});
    mesh = std::make_shared<Mesh>(points, pm.triangles, pm.materials);
    h    = size;
    // What the glyphs and the defaults of the dialogs are scaled by. The view
    // is the model's, not the mesh's, and stays where it is.
    avgEdge    = averageTriangleEdgeLength(*mesh);
    glyphScale = 0.7 * avgEdge;
}

bool Model::writeOBJ(const std::string &file) const {
    std::map<int, std::vector<Triangle>> faces;
    for (size_t t = 0; t < mesh->triangles.size(); ++t) faces[mesh->triangleMatId[t]].push_back(mesh->triangles[t]);
    std::ofstream out(file);
    out << std::fixed << std::setprecision(17);
    for (const Point &p : mesh->vertices) out << "v " << p[0] << ' ' << p[1] << ' ' << 0.0 << '\n';
    for (const auto &[material, triangles] : faces) {
        out << "usemtl mat" << material << '\n';
        for (const Triangle &t : triangles) out << "f " << t[0] + 1 << ' ' << t[1] + 1 << ' ' << t[2] + 1 << '\n';
    }
    return static_cast<bool>(out.flush());
}

} // namespace viewer
