#ifndef __VIEWER_PIPELINEMODE_HXX__
#define __VIEWER_PIPELINEMODE_HXX__

// PipelineMode.hxx -- what the two quadrilateral-layout pipelines, MERIDIAN and
// TORSION, have in common, which is nearly all of both.
//
// They are Stages 0b to 10 of Shepherd, Gu and Hughes (2022) either way, they
// take the same input -- a converged DualMBO cross field, whose holonomy Sec. 3.1
// reads the cone indices off -- and they differ in exactly two rows:
//
//                MERIDIAN                       TORSION
//   Flow         Stage 3, discrete Ricci flow   Stage 3F, comb the field and read
//                                               the matchings
//   Metric       the flat cone metric it        Stages 4F and 4R, integrate the
//                produced                       field and untangle what it
//                                               inverted -- psi_0
//
// Everything before them (the interfaces, the field, the cones, the cut) and
// everything after them (the labelling, the continuation, the separatrices, the
// arrangement, the splines, the mesh) is one body of code, and it is this class.
// The two rows, and the map they end in, are the pure virtual functions below.
// Each is in its own mode's file, with TORSION's other route, which lays a
// multi-material model out one region at a time.
//
// Every stage is a picture of the thing it is judged on rather than just of what
// it computed:
//
//   Cones      the cone set and the discrete Gauss-Bonnet condition of Eq. (4).
//              This is the gate: sum I(v) = 4 chi(S) is the solvability condition
//              of the Newton system two stages later, so if it does not hold the
//              flat metric being asked for does not exist and nothing downstream
//              means anything.
//
//   Cut        the cutting graph G and the disk it leaves. The two kinds of arc
//              are drawn apart because they come from different places -- the void
//              arcs from HarmonicCut, the cone arcs from Sec. 3.2.2 -- and behave
//              differently at their ends.
//
//   Flow       In MERIDIAN, the conformal factor u of Eq. (8), the actual unknown
//              of the flow, as a scalar field. In TORSION, the field combed to one
//              branch over Omega, as the frame it defines on every triangle.
//
//   Metric     In MERIDIAN, what the flow produced: every edge of the model by how
//              far it was stretched, and beside it each cone's one-ring unfolded in
//              the flat metric, which is the only place the cone angles can be
//              seen. In TORSION, psi_0 itself, beside the model: there is no metric
//              on the way to it.
//
//   Layout     Stages 4, 5 and 6 together -- the immersion psi_0, the subdomain
//              labelling, and the penalty continuation that turns the first into
//              Psi. They are one stage here rather than three because only the
//              first and the last have a picture, and the first is the last's
//              starting point: the two are the same triangulation in the same
//              plane, and what Stage 6 did is the difference between them, which is
//              only visible once the continuation has run. The model is on the left
//              and the parameter domain on the right, because a map is a thing with
//              two ends.
//
//   Separatrices  Stage 7, Sec. 4. The integral curves out of the cones, marched
//              over Psi and continued across the cutting graph, and the stage the
//              divided window is really for: Stage 7 stores each curve as
//              barycentric coordinates in a list of triangles, and those are the
//              same numbers in the image and on S, so the left half is the very
//              same curve as the right half and not a second computation of it.
//              What each half answers is different, though. The right is where the
//              curve is straight -- every segment axis-parallel, which is what being
//              an integral curve of Psi means -- and where the seam jumps are, since
//              Q4 moves the image to the other bank of the cut while the model walks
//              on. The left is where the layout it induces actually is: this is the
//              left half of the paper's Fig. 9 and what Stages 8 to 10 partition and
//              fit.
//
//   Patches    Stages 8 and 9 together, Secs. 4 and 5. One stage here rather than
//              two because neither has a picture the other does not: Stage 8 turns
//              the bundle of curves into a planar subdivision of S -- nodes, arcs,
//              faces -- and Stage 9 replaces each arc by the one cubic B-spline both
//              of its faces share, which moves the same lines by less than the width
//              they are drawn at. What is worth seeing is the partition, and it is
//              the same partition either way. So the blocks are drawn as the paper's
//              Fig. 12 draws them, on the model and not in the image: each patch
//              outlined along its four sides, and every node of the arrangement --
//              the cones, the crossings, the boundary hits -- as a disk. A block
//              that is missing a corner is a block whose outline runs straight
//              through a disk without turning, which is the T-junction the
//              validation counts.
//
//              It is only run when Stage 7 finished cleanly. An arrangement of
//              curves that did not close is not a layout, and drawing one as though
//              it were is the one thing this picture must not do.
//
//   Mesh       Stage 10, and Stage 11 with it where Stage 0c took circular
//              inclusions out: the quadrilaterals, at the target edge length its
//              dialog asks for.
//
//   Smoothed   Stage 12, TMOP (mesh::TMOP). Not a stage of the paper: the mesh
//              Stage 10 hands over is transfinite interpolation, smoothed only where
//              a block folded, and its element quality is whatever the interval
//              assignment and the patch shapes happened to give. It is drawn exactly
//              as the stage before it is, materials and folds and block walls
//              included, because the whole question is what moved: two pictures that
//              differ in how they were drawn cannot answer it. The block walls come
//              from Stage 10's own blocks and still index the smoothed vertex array,
//              so a wall is drawn where the smoothing left it.

#include <array>
#include <map>
#include <optional>
#include <string>
#include <vector>

#include "MERIDIAN/Arrangement.hxx"
#include "MERIDIAN/ConeCut.hxx"
#include "MERIDIAN/ConeSingularities.hxx"
#include "MERIDIAN/DiskTemplate.hxx"
#include "MERIDIAN/Immersion.hxx"
#include "MERIDIAN/Interfaces.hxx"
#include "MERIDIAN/LayoutEnergy.hxx"
#include "MERIDIAN/MERIDIAN.hxx"
#include "MERIDIAN/QuadMesh.hxx"
#include "MERIDIAN/Separatrices.hxx"
#include "MERIDIAN/SplineFit.hxx"
#include "MERIDIAN/SubdomainLabels.hxx"
#include "viewer/FieldStages.hxx"
#include "viewer/MeshingMode.hxx"

namespace viewer {

enum class PipelinePhase {
    MeshOnly = 1, CrossField, Stepping, Cones, Cut, Flow, Metric, Layout, Separatrices, Patches, Mesh, Smoothed
};

// The connectivity settings of Stages 5 to 7, one set for both pipelines. Every
// default is the library's own, so the dialog opens on the recommended values and
// this only records departures from them.
struct ConnectivitySettings {
    SubdomainLabels::Options labels;
    Separatrices::Options    trace;
    int    repairPasses      = MERIDIAN::Options().repairPasses;
    int    repairMaxPerPass  = MERIDIAN::Options().repairMaxPerPass;
    double repairGapLimit    = MERIDIAN::Options().repairGapLimit;
    double repairLambdaBoost = MERIDIAN::Options().repairLambdaBoost;
    int    repairOuterSteps  = MERIDIAN::Options().repairOuterSteps;
};

// Stages 0c and 11, likewise shared. `excise` is what the Stage 0c dialog was last
// left at and is only ever asked about on a model that has circular inclusions at
// all; the other three are offered in the Stage 10 dialog, because Stage 11 is run
// with the mesh and trying a squareness means meshing again.
struct DiskSettings {
    bool   excise     = true;
    double squareness = DiskTemplate::Options().coreSquareness;
    int    ringDepth  = DiskTemplate::Options().ringDepth;
    int    smoothing  = DiskTemplate::Options().smoothingPasses;
};

class PipelineMode : public StagedMode<PipelinePhase, MeshingMode> {
public:
    using StagedMode::StagedMode;

    // Stage 0c: whether the circular inclusions are to be taken out.
    bool start() override;

    // A step that failed has said so and would fail again at every frame.
    bool animating() const override { return phase_ == Phase::Stepping && field_.moving() && blocked().empty(); }

    std::string nextLabel() const override;
    std::vector<Action> actions() override;

    void draw() override;
    std::vector<Legend> legends() const override;
    Split split() const override { return haveRightHalf() ? Split::Separate : Split::None; }
    std::string caption(bool rightHalf) const override;

    const BlockDecomposition *decomposition() const override {
        return phase_ >= Phase::Patches && blocks_ ? &*blocks_ : nullptr;
    }
    const geom::Shape *blockShape() const override {
        return phase_ >= Phase::Patches && splines_ ? &splines_->shape() : nullptr;
    }

protected:
    // ── what the two rows come down to ───────────────────────────────────────
    virtual DualMBOSolve::Levels fieldLevels() const = 0;
    virtual void makeFlow() = 0;
    virtual void makeMetric() = 0;
    // Stage 4: immersion_ and psi0_ filled in. False when that is not a map the
    // continuation can start from, and then it has said why.
    virtual bool immerse() = 0;
    // What that map is called: the paper's psi_R, or the psi_0 of an integration.
    virtual const char *startMap() const = 0;
    // What E1 measures against, and how fast the other terms are turned up.
    virtual LayoutEnergy::Options layoutOptions() const { return {}; }

    // ── the stages they share ────────────────────────────────────────────────
    // Each is run once, when it is first reached. One whose input is not there does
    // nothing, and the banner of the stage that failed stays.
    virtual void makeCones();
    virtual void makeCut();
    virtual void makeLayout();
    virtual void makeSeparatrices();
    virtual void makePatches();
    // Stage 9 on arrangement_, and blocks_ from the two. False when it failed, which
    // leaves the blocks on the traced arcs.
    bool fitSplines(double &ms);
    // Whether makeLayout() is going to ask for the connectivity settings.
    virtual bool asksConnectivity() const { return true; }

    // Everything from Stage 1 on gone, for a switch that is about what follows the
    // field. The stages before it stay, and so does the one on screen.
    virtual void dropAfterField();

    // ── the model, back to front ─────────────────────────────────────────────
    // drawModel() has the order, and these are the layers of it that a pipeline has
    // something of its own in.
    void drawModel() const;
    virtual void drawGround() const;       // the wireframe, or what takes its place
    virtual void drawFrames() const {}     // directions on the triangles
    virtual void drawCuts() const;
    virtual void drawConeDisks() const;
    // Whether the ground is the wireframe, under which the material fill can be seen,
    // and whether it is edges in colours that the lines over them have to leave visible.
    virtual bool wireframe() const { return true; }
    virtual bool colouredEdges() const { return false; }
    virtual bool haveCones() const { return cones_.has_value(); }
    virtual std::vector<const ConeSingularities *> conesShown() const;
    virtual bool haveCuts() const { return cut_.has_value(); }
    // The keys of what is drawn under the cones.
    virtual void groundLegends(std::vector<Legend> &keys) const;

    // ── the two halves of a divided window ───────────────────────────────────
    virtual bool haveRightHalf() const;
    // Whether Stage 6 has made a map of the one it started from, for 'p' to go between.
    virtual bool haveLayoutMap() const { return !layoutMap_.empty(); }
    virtual void drawLeftHalf() const;
    virtual void drawRightHalf() const;
    virtual std::string rightHalfCaption() const;
    virtual void rightHalfLegends(std::vector<Legend> &keys) const;
    // The map on the right half, and the box its camera is fitted to.
    virtual const std::vector<Point> &mapShown() const;
    virtual void rightHalfBounds(double &cx, double &cy, double &w, double &h) const;
    void fitRightHalf();
    void drawMap(const Immersion &immersion, const SubdomainLabels *labels, const Separatrices *curves) const;
    Legend mapLegend(const SubdomainLabels *labels) const;

    // ── what the base classes ask for ────────────────────────────────────────
    void computeBlocks() final;
    bool haveBlocks() const override { return splines_.has_value(); }
    bool askMesh() override;
    void buildMesh() override;
    // Stage 11's merged mesh where there is one, Stage 10's otherwise. The two are the
    // same mesh to what comes after -- the templates' elements are elements of it -- and
    // DiskTemplate's vertex array extends Stage 10's rather than replacing it, so the
    // blocks the drawing takes its walls from still index what comes back.
    bool haveFinishedMesh() const override { return quadMesh_.has_value(); }
    mesh::QuadMesh finishedMesh(const mesh::QuadMesh::Options &o) const override {
        return diskFill_ ? mesh::QuadMesh::from(*diskFill_, o) : mesh::QuadMesh::from(*quadMesh_, o);
    }
    std::string finishedMeshName() const override { return "Stage 10 mesh"; }
    // One set for both pipelines, which ORACLE asks for under the same name.
    TMOPSettings &tmopSettings() override { return ws_.tmop("MERIDIAN", tmopDefaults()); }
    TMOPSettings tmopDefaults() const override {
        TMOPSettings t;
        t.pillow = true;
        return t;
    }
    std::string tmopTitle() const override { return "Stage 12 — TMOP smoothing"; }
    std::string tmopStage() const override { return "Stage 12"; }
    std::string smoothedHint() const override {
        return "[TMOP] the same picture as Stage 10, with the nodes where the solve left them";
    }

    // The interfaces, on a model that has any. The stages from the cut on take the
    // network of a model of one material as well, which is an empty one.
    const Interfaces *network() const { return interfaces_ && interfaces_->multiMaterial() ? &*interfaces_ : nullptr; }
    const Interfaces *anyNetwork() const { return interfaces_ ? &*interfaces_ : nullptr; }

    // ── what the stages have made ────────────────────────────────────────────
    // Most of these hold a reference to the ones before them, so they are declared in
    // the order they are made in, and one is never replaced with those after it still
    // there.

    // Stage 0c: the inclusions that were taken out of mesh_. Stage 10 wants their rims
    // and Stage 11 their circles.
    std::vector<DiskTemplate::Inclusion> inclusions_;
    std::optional<Interfaces> interfaces_;
    DualMBOSolve field_;

    std::optional<ConeSingularities> cones_;
    // The indices the cross field itself read, from before Stage 1's prescribe() and
    // rebalance() move any of them on purpose.
    std::vector<int> fieldIndex_;
    std::optional<ConeCut> cut_;
    std::optional<Immersion> immersion_;
    // The map Stage 6 starts from, kept beside Psi: LayoutEnergy moves its own copy in
    // place, and there would be nothing left to compare Psi with.
    std::vector<Point> psi0_;
    bool showPsi0_ = false;
    std::optional<SubdomainLabels> labels_;
    std::optional<LayoutEnergy> layout_;
    std::optional<Separatrices> separatrices_;
    std::optional<Arrangement> arrangement_;
    std::optional<SplineFit> splines_;
    std::optional<BlockDecomposition> blocks_;
    std::optional<::QuadMesh> quadMesh_;
    // Copies of the arrays it was handed rather than a reference to quadMesh_, but
    // meaningless without it.
    std::optional<DiskTemplate> diskFill_;

private:
    bool due(Phase p);

    void exciseInclusions();
    void balanceRegions();
    bool labelSubdomains();
    void reportLabels(double ms);
    bool solveLayout();
    std::string traceRefused() const;
    bool arrange();
    bool seedTighter();
    void rerunConnectivity();
    void fillDisks(const std::vector<std::vector<int>> &rims);
    void refitRightHalf();

    // The dialogs (PipelineDialogs.cxx), with askMesh().
    bool askExcision(const std::vector<DiskTemplate::Inclusion> &found);
    bool askConnectivity();

    bool blocksShown() const { return phase_ >= Phase::Patches && blocks_; }
    bool meshShown() const { return phase_ >= Phase::Mesh && quadMesh_; }
    void drawFieldStage() const;
    void drawMeshes() const;
    bool meshHasMaterials() const;

    ConnectivitySettings &connectivity_ = ws_.settings<ConnectivitySettings>();
    DiskSettings &disks_ = ws_.settings<DiskSettings>();

    Phase ran_{};
    bool connectivityAsked_ = false;   // once a run, and after that on 'n' only
    bool reconnect_ = false;           // 'n' was answered: Stages 5 to 7 again
    bool retried_ = false;             // and the one time they run again by themselves
    // The near-miss tolerance they ran again at, which is this run's only.
    std::optional<double> tightened_;
    double nearMissTolerance() const { return tightened_.value_or(connectivity_.labels.nearMissTolerance); }
    // How far the log has got in the network's own messages: its two halves are written
    // at different stages.
    size_t interfaceMessages_ = 0;

    // ── for looking back at a stage that a later one changed something of ────
    // The field as the solve was started on it; only u_k is filled in, which is all that
    // is drawn.
    std::optional<DualMBO> start_;
    // The network as it was read, before Stage 1 may have put a corner on an interface.
    std::optional<Interfaces> networkRead_;
    // Psi and its labels as Stage 6 left them: the repair of Stage 7 goes on from there.
    std::vector<Point> layoutMap_;
    std::optional<SubdomainLabels> layoutLabels_;
    // What the right half's camera was last fitted to, stage by stage.
    std::map<Phase, std::array<double, 4>> framed_;
};

} // namespace viewer

#endif // __VIEWER_PIPELINEMODE_HXX__
