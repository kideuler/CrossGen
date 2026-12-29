#include "geom/PlanarDomain.hxx"

#include <APIHeaderSection_MakeHeader.hxx>
#include <BRepBndLib.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRep_Builder.hxx>
#include <Bnd_Box.hxx>
#include <IFSelect_ReturnStatus.hxx>
#include <Interface_InterfaceModel.hxx>
#include <Interface_Static.hxx>
#include <STEPConstruct.hxx>
#include <STEPControl_Reader.hxx>
#include <STEPControl_Writer.hxx>
#include <StepBasic_Product.hxx>
#include <StepData_StepModel.hxx>
#include <StepRepr_RepresentationItem.hxx>
#include <StepShape_FaceSurface.hxx>
#include <TCollection_HAsciiString.hxx>
#include <TopExp.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TransferBRep.hxx>
#include <Transfer_FinderProcess.hxx>
#include <Transfer_TransientProcess.hxx>
#include <XSControl_TransferReader.hxx>
#include <XSControl_TransferWriter.hxx>
#include <XSControl_WorkSession.hxx>
#include <gp_Trsf.hxx>

#include <adelaide/occt.hpp>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <utility>

#include "geom/detail/Occ.hxx"

namespace geom {

using detail::Access;
using detail::QuietKernel;

namespace {

const char kMaterialPrefix[] = "mat";

// The material a face's name says, or 1 where it says none.
int materialOf(const std::string &name) {
    const std::string prefix(kMaterialPrefix);
    if (name.size() <= prefix.size() || name.size() > prefix.size() + 9 ||
        name.compare(0, prefix.size(), prefix) != 0) {
        return 1;
    }
    int id = 0;
    for (std::size_t i = prefix.size(); i < name.size(); ++i) {
        if (name[i] < '0' || name[i] > '9') return 1;
        id = 10 * id + (name[i] - '0');
    }
    return std::max(id, 1);
}

// The regions' faces in one compound, in order. A compound holds handles, so
// faces that share an edge still do.
TopoDS_Compound compoundOf(const std::vector<PlanarDomain::Region> &regions) {
    BRep_Builder builder;
    TopoDS_Compound all;
    builder.MakeCompound(all);
    for (const PlanarDomain::Region &r : regions) builder.Add(all, Access::shape(r.face));
    return all;
}

// Text that can stand between /* and */ in a Part 21 file, whose basic alphabet
// is printable ASCII.
std::string commentText(const std::string &text) {
    std::string out;
    bool inSequence = false;   // inside a multi-byte UTF-8 character already written as '?'
    for (const char c : text) {
        const unsigned char u = static_cast<unsigned char>(c);
        if (u >= 0x80) {
            if (!inSequence || u >= 0xC0) out += '?';
            inSequence = true;
            continue;
        }
        inSequence = false;
        if (c == '/' && !out.empty() && out.back() == '*') out += ' ';
        if (c == '\n' || (u >= 0x20 && u < 0x7F)) out += c;
        else if (c == '\t') out += ' ';
    }
    return out;
}

} // namespace

PlanarDomain::PlanarDomain(std::vector<Region> regions) : parts(std::move(regions)) {
    for (std::size_t k = 0; k < parts.size(); ++k) {
        const std::string which = "PlanarDomain: face " + std::to_string(k + 1);
        if (parts[k].face.isNull()) throw std::invalid_argument(which + " is null");
        if (parts[k].material < 1) throw std::invalid_argument(which + " has a material id below 1");
        const std::optional<Plane> plane = parts[k].face.plane();
        if (!plane) throw std::invalid_argument(which + " is not planar");
        const double off = std::fabs(dot(plane->origin, plane->normal));
        if (std::fabs(std::fabs(plane->normal[2]) - 1.0) > 1e-9 || off > 1e-6) {
            throw std::invalid_argument(which + " does not lie in the plane z = 0");
        }
    }
}

PlanarDomain PlanarDomain::readSTEP(const std::string &filename) {
    std::vector<Region> regions = detail::guard("PlanarDomain::readSTEP", [&] {
        const QuietKernel quiet;
        std::vector<Region> out;
        STEPControl_Reader reader;
        if (reader.ReadFile(filename.c_str()) != IFSelect_RetDone) {
            throw std::runtime_error("PlanarDomain::readSTEP: could not read " + filename);
        }
        reader.TransferRoots();
        const TopoDS_Shape shape = reader.OneShape();
        if (shape.IsNull()) return out;
        TopTools_IndexedMapOfShape faces;
        TopExp::MapShapes(shape, TopAbs_FACE, faces);

        // The names are on the file's entities, and the transfer remembers which
        // face each of them became.
        std::vector<int> material(static_cast<std::size_t>(faces.Extent()), 1);
        const Handle(Transfer_TransientProcess) transfer = reader.WS()->TransferReader()->TransientProcess();
        const Handle(Interface_InterfaceModel) model = reader.WS()->Model();
        for (int i = 1; i <= model->NbEntities(); ++i) {
            const Handle(StepShape_FaceSurface) entity = Handle(StepShape_FaceSurface)::DownCast(model->Value(i));
            if (entity.IsNull() || entity->Name().IsNull()) continue;
            const TopoDS_Shape face = TransferBRep::ShapeResult(transfer, entity);
            const int k = face.IsNull() ? 0 : faces.FindIndex(face);
            if (k > 0) material[static_cast<std::size_t>(k - 1)] = materialOf(entity->Name()->ToCString());
        }
        for (int k = 1; k <= faces.Extent(); ++k) {
            out.push_back({Access::wrap<Face>(faces(k)), material[static_cast<std::size_t>(k - 1)]});
        }
        return out;
    });
    if (regions.empty()) throw std::runtime_error("PlanarDomain::readSTEP: no face in " + filename);
    return PlanarDomain(std::move(regions));
}

bool PlanarDomain::writeSTEP(const std::string &filename, const std::string &name,
                             const std::string &comment) const {
    if (parts.empty()) return false;
    try {
        const QuietKernel quiet;
        // Through Shape, which gathers the faces into shells: loose in a
        // compound, each would be written with edges of its own.
        std::vector<Face> faces;
        for (const Region &r : parts) faces.push_back(r.face);
        const Shape shape(faces);

        STEPControl_Writer writer;
        {
            // The curves as they lie on the plane as well would double the file
            // and say nothing the plane does not.
            const int before = Interface_Static::IVal("write.surfacecurve.mode");
            Interface_Static::SetIVal("write.surfacecurve.mode", 0);
            const IFSelect_ReturnStatus status = writer.Transfer(Access::shape(shape), STEPControl_AsIs);
            Interface_Static::SetIVal("write.surfacecurve.mode", before);
            if (status != IFSelect_RetDone) return false;
        }

        const Handle(Transfer_FinderProcess) transfer = writer.WS()->TransferWriter()->FinderProcess();
        for (const Region &r : parts) {
            const Handle(StepRepr_RepresentationItem) item =
                STEPConstruct::FindEntity(transfer, Access::shape(r.face));
            if (item.IsNull()) return false;
            item->SetName(new TCollection_HAsciiString((kMaterialPrefix + std::to_string(r.material)).c_str()));
        }

        const Handle(TCollection_HAsciiString) title = new TCollection_HAsciiString(name.c_str());
        const Handle(StepData_StepModel) model = writer.Model();
        for (int i = 1; i <= model->NbEntities(); ++i) {
            const Handle(StepBasic_Product) product = Handle(StepBasic_Product)::DownCast(model->Value(i));
            if (product.IsNull()) continue;
            product->SetId(title);
            product->SetName(title);
        }
        const Handle(TCollection_HAsciiString) nobody = new TCollection_HAsciiString("");
        APIHeaderSection_MakeHeader header(model);
        header.SetName(title);
        header.SetAuthorValue(1, nobody);
        header.SetOrganizationValue(1, nobody);
        header.SetOriginatingSystem(new TCollection_HAsciiString("CrossGen"));
        header.SetAuthorisation(nobody);

        std::ostringstream text;
        if (writer.WriteStream(text) != IFSelect_RetDone) return false;
        std::string file = text.str();
        if (!comment.empty()) {
            // After the line that says what the file is, which readers look for first.
            const std::size_t line = file.find('\n');
            if (line == std::string::npos) return false;
            file.insert(line + 1, "/*\n" + commentText(comment) + "\n*/\n");
        }
        std::ofstream out(filename, std::ios::binary);
        out << file;
        return static_cast<bool>(out.flush());
    } catch (const Standard_Failure &) {
        return false;
    }
}

std::array<Vec<2>, 2> PlanarDomain::bounds() const {
    if (parts.empty()) return {zero<2>(), zero<2>()};
    return detail::guard("PlanarDomain::bounds", [&] {
        // From the curves themselves: neither a B-spline's poles nor the
        // tolerance around an edge is part of the domain.
        Bnd_Box box;
        BRepBndLib::AddOptimal(compoundOf(parts), box, Standard_False, Standard_False);
        box.SetGap(0.0);
        double x0, y0, z0, x1, y1, z1;
        box.Get(x0, y0, z0, x1, y1, z1);
        return std::array<Vec<2>, 2>{Vec<2>{x0, y0}, Vec<2>{x1, y1}};
    });
}

PlanarDomain PlanarDomain::normalised() const {
    if (parts.empty()) return *this;
    const auto [lo, hi] = bounds();
    const double longer = std::max(hi[0] - lo[0], hi[1] - lo[1]);
    if (!(longer > 0.0)) throw std::runtime_error("PlanarDomain: the domain has no extent");
    std::vector<Region> out = detail::guard("PlanarDomain::normalised", [&, lo = lo, hi = hi] {
        gp_Trsf centre, resize;
        centre.SetTranslation(gp_Vec(-0.5 * (lo[0] + hi[0]), -0.5 * (lo[1] + hi[1]), 0.0));
        resize.SetScale(gp_Pnt(0.0, 0.0, 0.0), 2.0 / longer);
        // All the faces in one go. Moved one at a time, each would come back
        // with its own copy of the edges it shares.
        BRepBuilderAPI_Transform move(compoundOf(parts), resize.Multiplied(centre), Standard_True);
        std::vector<Region> moved;
        for (const Region &r : parts) {
            moved.push_back({Access::wrap<Face>(move.ModifiedShape(Access::shape(r.face))), r.material});
        }
        return moved;
    });
    return PlanarDomain(std::move(out));
}

PlanarMesh PlanarDomain::triangulate(double h) const {
    std::vector<adelaide::MaterialFace> faces;
    for (const Region &r : parts) faces.push_back({TopoDS::Face(Access::shape(r.face)), r.material});
    adelaide::TriMesh mesh;
    try {
        mesh = adelaide::triangulate(faces, h);
    } catch (const adelaide::Error &e) {
        throw std::runtime_error(std::string("PlanarDomain::triangulate: ") + e.what());
    }

    PlanarMesh out;
    out.points.reserve(mesh.points.size());
    for (const adelaide::Point3 &p : mesh.points) out.points.push_back({p.x, p.y});
    out.triangles = std::move(mesh.triangles);
    out.materials = std::move(mesh.matID);
    // Counter-clockwise about the first face's normal, which may point down.
    double area = 0.0;
    for (const std::array<int, 3> &t : out.triangles) {
        const Vec<2> a = out.points[t[1]] - out.points[t[0]], b = out.points[t[2]] - out.points[t[0]];
        area += a[0] * b[1] - a[1] * b[0];
    }
    if (area < 0.0) {
        for (std::array<int, 3> &t : out.triangles) std::swap(t[1], t[2]);
    }

    std::vector<std::size_t> order(out.triangles.size());
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
        return out.materials[a] < out.materials[b];
    });
    PlanarMesh sorted;
    sorted.points = std::move(out.points);
    sorted.triangles.reserve(order.size());
    sorted.materials.reserve(order.size());
    for (const std::size_t t : order) {
        sorted.triangles.push_back(out.triangles[t]);
        sorted.materials.push_back(out.materials[t]);
    }
    return sorted;
}

} // namespace geom
