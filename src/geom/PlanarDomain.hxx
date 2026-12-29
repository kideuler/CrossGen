#ifndef __GEOM_PLANARDOMAIN_HXX__
#define __GEOM_PLANARDOMAIN_HXX__

#include <array>
#include <string>
#include <vector>

#include "geom/Topology.hxx"
#include "geom/Vec.hxx"

// A planar multi-material domain as CAD, and its triangulation.
//
// The domains of data/geometry are STEP files: planar faces in z = 0, one per
// region, each with the material it is made of. Two regions that touch hold the
// same edge (see Topology.hxx), which is what makes the triangulation conform
// across a material interface: the edge is sampled once and both sides use the
// points on it.
//
// ### Where a STEP file keeps the material
//
// In the name of the face. ADVANCED_FACE('mat3',...) is material 3, the same
// word an .obj has in its `usemtl mat3` line, and a face with any other name, or
// none, is material 1 -- so a single-material model drawn in any CAD system
// needs nothing done to it, and a multi-material one needs its faces named. The
// name is part of the geometry's own entity, so it survives where colours and
// layers, which are separate records, depend on what reads the file.
//
// ### The mesher
//
// Adelaide (extern/Adelaide), an advancing front on a constrained Delaunay
// triangulation. It takes OpenCASCADE faces, which is why it is called from
// here and linked PRIVATE to this library: nothing outside src/geom sees either.
// Its contract is a valid mesh or an exception that says why, never a broken
// mesh.
namespace geom {

// Triangles counter-clockwise, every point used by one, and one material id per
// triangle. The triangles come material by material, in the order of the ids:
// the order an .obj written with one `usemtl` block per material has, so a mesh
// used straight from here and the same mesh through a file are one mesh, triangle
// for triangle, and a method that depends on the numbering gives one answer.
struct PlanarMesh {
    std::vector<Vec<2>> points;
    std::vector<std::array<int, 3>> triangles;
    std::vector<int> materials;
};

class PlanarDomain {
public:
    struct Region {
        Face face;
        int material = 1;
    };

    PlanarDomain() = default;
    // Throws std::invalid_argument on a null face, one that does not lie in
    // z = 0, or a material id below 1.
    explicit PlanarDomain(std::vector<Region> regions);

    // Every face of a STEP file, in the file's order. Throws std::runtime_error
    // if the file cannot be read or holds no face, std::invalid_argument if a
    // face is not in z = 0.
    static PlanarDomain readSTEP(const std::string &filename);

    // The regions as one surface model, faces named by material. `name` is the
    // product's, and `comment`, if there is one, goes at the top of the file as
    // a Part 21 comment: the place for what a model is there to test. (Anything
    // outside ASCII is written as '?'.) False if the file could not be written.
    bool writeSTEP(const std::string &filename, const std::string &name,
                   const std::string &comment = "") const;

    const std::vector<Region> &regions() const { return parts; }
    // The lower-left and upper-right corners of the box around the faces.
    std::array<Vec<2>, 2> bounds() const;
    // Moved and scaled so that the box is centred on the origin and its longer
    // side spans [-1, 1]: the frame every mesh in data/meshes is in. Regions
    // that share an edge still share it.
    PlanarDomain normalised() const;

    // Triangles with edges about h long, none on the boundary or an interface
    // longer. Throws std::runtime_error, with the mesher's reason, if there is
    // no such mesh -- faces that overlap, or that touch without sharing the edge.
    PlanarMesh triangulate(double h) const;

private:
    std::vector<Region> parts;
};

} // namespace geom

#endif // __GEOM_PLANARDOMAIN_HXX__
