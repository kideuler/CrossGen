#ifndef __VIEWER_WORKSPACE_HXX__
#define __VIEWER_WORKSPACE_HXX__

// Workspace.hxx -- what every mode works on and shares.
//
// The open model, the two cameras, the log, and the settings of the dialogs. A
// Mode is made when its method is chosen and destroyed when it is left, so
// nothing it computed can outlive it; what should -- an edge length or a lambda
// that took three tries to find -- is kept here, in settings<T>().

#include <functional>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <typeindex>
#include <vector>

#include "geom/PlanarDomain.hxx"
#include "mesh/Mesh.hxx"
#include "mesh/QuadMesh.hxx"
#include "mesh/TMOP.hxx"
#include "MERIDIAN/QuadMesh.hxx"
#include "viewer/Geometry.hxx"
#include "viewer/Log.hxx"
#include "viewer/ViewerTypes.hxx"

class QWidget;

namespace viewer {

// The open model. A STEP file is a planar domain, drawn by its curves until a
// size h makes the triangle mesh every method starts from; an OBJ is that mesh
// already, for the models that exist as nothing else (data/meshes/mechanism,
// MAMBO's faces).
struct Model {
    std::string path;    // as it was opened; empty when nothing is
    std::string name;    // the file's base name: window title, figure names

    // The STEP model in the frame of data/meshes (centred, the longer side
    // spanning [-1, 1]), and its curves for drawing. Empty for an OBJ.
    std::optional<geom::PlanarDomain> domain;
    std::vector<DomainCurve> curves;
    // The h it was last meshed at, or would be: the corpus's own to begin with.
    double h = 0.02;

    // Null until the domain is meshed, which is before any method can be chosen.
    std::shared_ptr<Mesh> mesh;

    Bounds bounds;
    double avgEdge = 1.0;      // mean edge of the mesh: what markers are sized by
    double glyphScale = 1.0;   // arm of a cross: 0.7 of it

    bool open() const { return !path.empty(); }
    bool multiMaterial() const;
    // The power of ten nearest to half its longer side. 1 for every model in the
    // frame above, which an OBJ need not be in: 1000 for a part of two metres in
    // millimetres. The lengths in the dialogs go by it.
    double unit() const;

    // Both throw, a failed triangulate() with the mesh that was there in place.
    static Model read(const std::string &path);
    void triangulate(double h);

    // The triangle mesh as Mesh2D writes it, one `usemtl mat<id>` block per
    // material: what the Test programs read. False when it cannot be written.
    bool writeOBJ(const std::string &file) const;
};

// What the mesh dialogs ask for. One object for every method, so that meshing a
// UMBER layout and a MERIDIAN one at one target is a comparison of the layouts.
// The defaults are MERIDIAN's Stage 10 class's own (QuadMesh::Options).
struct MeshSettings {
    double target     = 0.05;
    int    minEdges   = 1;
    int    maxEdges   = 0;      // 0 = no ceiling
    bool   useSplines = true;
    // QuadMesh::Options::collapseSpan. Its own default, because a layout finer
    // than the elements asked for is the common case rather than the exception
    // and the contraction is what the target edge length means there; 0 in the
    // dialog turns it off and shows what it was doing.
    double collapseSpan = ::QuadMesh::Options().collapseSpan;
};

// The TMOP stage's settings. Every default is mesh::TMOP::Options' own -- they
// were measured over the corpus and nothing about running in a window changes
// what they should be -- except the sweep cap, raised because this is a picture
// rather than a test and 200 sweeps stops most models short of where they were
// going, and the metric, 007 (shape and size) here since the viewer is where a
// per-model size field is actually visible.
struct TMOPSettings {
    int    metric      = mesh::TMOP::ShapeSize007;
    double gamma       = mesh::TMOP::Options().gamma;
    double exponent    = mesh::TMOP::Options().exponent;
    int    target      = mesh::TMOP::Options().target;
    double targetSize  = mesh::TMOP::Options().targetSize;  // 0 = the mean edge
    // Quadrature: the element corners, or 2x2 Gauss. At the Gauss points a
    // corner can turn over without the barrier seeing it, and on these meshes
    // it did: over the multimat corpus at 0.05, per material, TMOP left 25
    // elements inverted that it had made itself or failed to clear, and sampled
    // at the corners 4 (singlemat: 16 -> 5 through TORSION, 7 -> 0 through
    // MERIDIAN). On a transfinite grid of blocks the same: singlemat/geom012's
    // worst scaled Jacobian goes 0.033 -> 0.162 at the corners and 0.033 ->
    // 0.012 at the Gauss points.
    bool   corners     = true;
    int    sweeps      = 1000;
    bool   untangle    = mesh::TMOP::Options().untangle;
    int    threads     = mesh::TMOP::Options().threads;     // 0 = the runtime's own
    // mesh::QuadMesh::Options, not TMOP's: they decide which nodes are allowed
    // to move before the smoother is handed the mesh at all, which is why
    // changing either of them rebuilds it.
    bool   pinFeatures = mesh::QuadMesh::Options().fixAllFeatureNodes;
    double cornerAngle = mesh::QuadMesh::Options().cornerAngle;
    int    curveSource = mesh::QuadMesh::Options().curveSource;
    // Pillow the flat feature corners before smoothing (mesh::Pillow): one
    // layer of quads along each stretch of dS or interface on which an element
    // spans 180 degrees, so that TMOP is handed a corner it can move. On for
    // the pipelines, whose layouts put block corners on straight features:
    // over the multimat corpus at 0.05 that was basin's worst element going
    // 0.000 -> 0.515 and artery's 0.136 -> 0.256, and no model worse
    // (docs/cf_flow_pipeline.md Sec. 15.10).
    bool   pillow      = false;
};

struct Workspace {
    Model model;
    Log   log;

    // The model's camera and the parameter domain's, the right half of a split
    // window. The canvas moves them and puts the framebuffer's size in them.
    ViewState view, uvView;

    MeshSettings mesh;
    // One per method, by name, except that MERIDIAN and TORSION share one and
    // ORACLE borrows that of the method it kept. `defaults` is what it starts
    // out as the first time it is asked for.
    TMOPSettings &tmop(const std::string &method, const TMOPSettings &defaults = {}) {
        return tmop_.try_emplace(method, defaults).first->second;
    }
    // For a model of another Model::unit(): the lengths set for the last one, as
    // long in this one as they were in that.
    void changeUnit(double from, double to) {
        if (from == to) return;
        mesh.target = mesh.target * to / from;
        for (auto &[method, t] : tmop_) t.targetSize = t.targetSize * to / from;
    }

    // Whether the interface network and the material fill are drawn, where a
    // mode has them. The network is on: it is the input the multi-material path
    // is about, and every stage after it is to be judged against it. The fill
    // is off, because it competes with the ramps for the same triangles.
    bool showInterfaces   = true;
    bool showMaterialFill = false;

    // A mode's own settings, one object per type for as long as the viewer
    // runs: default-constructed the first time they are asked for, and there
    // again with whatever they were left at the next time the mode is entered.
    template <class T> T &settings() {
        std::shared_ptr<void> &slot = settings_[std::type_index(typeid(T))];
        if (!slot) slot = std::make_shared<T>();
        return *static_cast<T *>(slot.get());
    }

    // What a dialog is opened over.
    QWidget *window = nullptr;
    // "Run All": dialogs are not shown and count as accepted at the
    // settings they would have opened on.
    bool unattended = false;
    // Runs a function on the GUI thread and waits for it, from either thread
    // (Session sets it): how a stage in the middle of its run opens a dialog.
    std::function<void(const std::function<void()> &)> onGuiThread = [](const std::function<void()> &f) { f(); };

private:
    std::map<std::string, TMOPSettings> tmop_;
    std::map<std::type_index, std::shared_ptr<void>> settings_;
};

} // namespace viewer

#endif // __VIEWER_WORKSPACE_HXX__
