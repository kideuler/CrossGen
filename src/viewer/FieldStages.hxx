#ifndef __VIEWER_FIELDSTAGES_HXX__
#define __VIEWER_FIELDSTAGES_HXX__

// FieldStages.hxx -- what more than one method starts from: Stage 0b's material
// interfaces, and the two MBO cross fields.
//
// Both fields take two stages of the mode that uses them: one shows the field as
// it is set up, and one steps it, two iterations to a frame, until it stops. The
// mode's compute() begins it at the first and steps it at the second, and
// animating() is whether it is still moving there. Whatever stage comes next
// finishes the field before it reads it: 'c' may have been pressed halfway
// through the animation, and a field that is still moving is not the one the
// method's own driver computes.

#include <memory>
#include <optional>
#include <vector>

#include "MERIDIAN/Interfaces.hxx"
#include "ZIPLINE/ZIPLINE.hxx"
#include "dualmbo/DualMBO.hxx"
#include "viewer/Log.hxx"

namespace viewer {

// ── Stage 0b ─────────────────────────────────────────────────────────────────
//
// The interface network, and in the log everything it asks of the stages after
// it: a cone index at every node for Stage 1, a sector constraint at each of them
// for Stage 6, an emitter for Stage 7 and an arc for Stage 8. It needs the tags
// and nothing else, so it comes before the field. Empty when it failed; on one
// material it is a network with nothing in it (Interfaces::multiMaterial()).
std::optional<Interfaces> findInterfaces(const std::shared_ptr<Mesh> &mesh, Log &log);

// ── the P1 field of ZIPLINE, which BLOOM takes as well ───────────────────────
//
// Crosses on vertices, singularities on triangles. The object holds the network
// it was aligned to, when there is one, and is what ZIPLINE goes on with.
std::unique_ptr<ZIPLINE> beginVertexField(const std::shared_ptr<Mesh> &mesh, Log &log);
// One frame of it: two MBO steps. Nothing once ZIPLINE::fieldFinished().
void stepVertexField(ZIPLINE &zipline, Log &log);

// ── the DualMBO field of UMBER and the pipelines ─────────────────────────────
//
// Crosses on triangles, singularities on vertices, at the pipelines' gamma and
// step cap, with a multi-material model's interfaces as Dirichlet data in
// exactly the way dS is: a curve the layout has to keep needs the field tangent
// to it, or neither region either side gets the interior cones its own
// Gauss-Bonnet count demands.
class DualMBOSolve {
public:
    // One level, the heuristic tau, is the field of MERIDIAN and UMBER.
    // TauContinuation is TORSION's own Stage 0, through the same calls
    // TORSION::runField() makes: the two-point weight, and a ladder of levels
    // read off the first one, each started from the field the last one left.
    // The two are different fields, and a layout is only the pipeline's own on
    // the pipeline's own.
    enum class Levels { Single, TauContinuation };

    // `network` is null on one material.
    void begin(const std::shared_ptr<Mesh> &mesh, const Interfaces *network, Levels levels, Log &log);
    bool begun() const { return field_.has_value(); }

    // One frame: two MBO steps, and the singularities of what they left.
    void step(Log &log);
    // Whether step() has anything left to do. A single level that reaches the
    // step cap has not, and is not converged() either, which is what
    // finish() is for.
    bool moving() const { return begun() && !converged_ && !capped_; }

    // All the steps that are left, in the pipeline's own loop rather than
    // DualMBO::runMBO(), which stops at a tolerance of its own (1e-7): the cone
    // indices are read off the field this leaves. converged() from here on.
    void finish(Log &log);
    bool converged() const { return converged_; }
    // The mode has finished the field by a loop of its own.
    void setConverged() { converged_ = true; }

    DualMBO       &field()       { return *field_; }
    const DualMBO &field() const { return *field_; }

private:
    void advance(int budget, Log &log);

    std::shared_ptr<Mesh> mesh_;
    const Interfaces *network_ = nullptr;
    Levels levels_ = Levels::Single;
    std::optional<DualMBO> field_;
    std::vector<double> ladder_{1.0};        // tau / tau_0 of each level
    int  level_ = 0, levelSteps_ = 0, steps_ = 0;
    bool started_ = false, converged_ = false, capped_ = false;
};

} // namespace viewer

#endif // __VIEWER_FIELDSTAGES_HXX__
