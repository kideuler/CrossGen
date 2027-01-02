// MERIDIANMode.cxx -- MERIDIAN: the quadrilateral layout of Shepherd, Gu and Hughes
// (2022), by discrete Ricci flow.
//
// The two stages that are this pipeline's own; PipelineMode.hxx has the other ten:
//
//   Flow       Stage 3, Sec. 3.2.1. The conformal factor u of Eq. (8), the actual unknown
//              of the flow, drawn as a scalar field. On a planar model the interior
//              starts flat and all the curvature sits on the boundary, so what u shows is
//              the transport: the factor swells around the cones that had to absorb it.
//
//   Metric     What the flow produced. The window is divided, because the flat cone
//              metric is a set of edge lengths rather than a set of positions and neither
//              half alone says what it is. On the left the model with every edge coloured
//              by how far the flow stretched it, which is where the metric differs from
//              the one the model came with and so the whole of what the flow changed. On
//              the right each cone's one-ring unfolded *in that metric* (ConeFan,
//              Render.hxx): the cone angles are what the flow was for, and they are
//              invisible on the model, whose triangles still have the angles they were
//              built with.
//
// The metric stays under the map that is unfolded from it, and goes again at the
// separatrices: what that stage is about is the curves, and a wireframe in the diverging
// ramp underneath competes with them for exactly the colours they are drawn in.

#include <algorithm>
#include <cmath>
#include <exception>
#include <iomanip>
#include <iostream>
#include <optional>
#include <sstream>
#include <string>
#include <vector>

#include <Eigen/Dense>

#include "MERIDIAN/RicciFlow.hxx"
#include "viewer/Render.hxx"
#include "viewer/modes/PipelineMode.hxx"

namespace viewer {
namespace {

class MERIDIANMode : public PipelineMode {
public:
    using PipelineMode::PipelineMode;

protected:
    // One tau, the heuristic one.
    DualMBOSolve::Levels fieldLevels() const override { return DualMBOSolve::Levels::Single; }
    const char *startMap() const override { return "psi_R"; }

    void makeFlow() override;
    void makeMetric() override { fitRightHalf(); }
    bool immerse() override;

    void drawGround() const override;
    bool wireframe() const override { return !factorShown() && !metricShown(); }
    bool colouredEdges() const override { return metricShown(); }
    void groundLegends(std::vector<Legend> &keys) const override;

    bool haveRightHalf() const override {
        return phase_ == Phase::Metric ? !fans_.empty() : PipelineMode::haveRightHalf();
    }
    void drawRightHalf() const override {
        if (phase_ == Phase::Metric) drawConeFans(fans_);
        else PipelineMode::drawRightHalf();
    }
    std::string rightHalfCaption() const override {
        return phase_ == Phase::Metric ? "the cones' one-rings, unfolded in the flat metric"
                                       : PipelineMode::rightHalfCaption();
    }
    void rightHalfBounds(double &cx, double &cy, double &w, double &h) const override {
        if (phase_ == Phase::Metric) computeConeFanBounds(fans_, cx, cy, w, h);
        else PipelineMode::rightHalfBounds(cx, cy, w, h);
    }
    void rightHalfLegends(std::vector<Legend> &keys) const override;

private:
    bool factorShown() const { return phase_ == Phase::Flow && u_.size() > 0; }
    bool metricShown() const {
        return (phase_ == Phase::Metric || phase_ == Phase::Layout) && !metric_.edges.empty();
    }

    std::optional<RicciFlow> ricci_;   // kept only where it reached the metric
    // What is drawn of it, derived once: each is a walk over every edge or every cone
    // star. u is only defined up to an additive constant -- pinning one vertex is what
    // fixes it at all -- so its mean is the honest zero to draw about, not the pinned
    // vertex's value.
    Eigen::VectorXd u_;
    double uMax_ = 1.0;
    FlatMetric metric_;
    std::vector<ConeFan> fans_;
};

// Stage 3: the Newton solve on Eq. (10).
void MERIDIANMode::makeFlow() {
    if (!cones_) return;
    const Stopwatch watch;
    bool reached = false;
    try {
        ricci_.emplace(mesh_, *cones_);
        reached = ricci_->solve();
    } catch (const std::exception &e) {
        ricci_.reset();
        block("Ricci", std::string("FAILED: ") + e.what());
        return;
    }

    const RicciFlow::Report &r = ricci_->getReport();
    {
        std::ostringstream oss;
        oss << "[Ricci] ||K - Kbar||_inf " << std::scientific << std::setprecision(2) << r.initialError << " -> "
            << r.finalError << " in " << r.newtonIterations << " Newton step(s), " << r.flips << " flip(s), "
            << watch.text();
        console_.log(oss.str());
        std::cerr << "[Viewer] " << oss.str() << "\n";
    }
    {
        std::ostringstream oss;
        oss << "[Ricci] flat cone metric " << (reached ? "reached [PASS]" : "NOT reached [FAIL]") << "; cos(phi) in ["
            << std::fixed << std::setprecision(2) << r.minInversiveDistance << ", " << r.maxInversiveDistance << "]";
        if (r.minInversiveDistance >= 1.0) oss << " (all >= 1: the generalised flow of [87])";
        console_.log(oss.str());
    }
    for (const std::string &m : r.messages) console_.log("[Ricci] " + m);
    if (!reached) {
        // Said here and not at the map: the two stages before that one have nothing of
        // their own to show without the metric.
        ricci_.reset();
        block("Stages 4-11 not run", "Stage 3 did not reach the flat cone metric, and psi_R is the unfolding of one");
        return;
    }

    const std::vector<double> &u = ricci_->getU();
    const std::vector<char> &active = cones_->getActiveVertices();
    double sum = 0.0;
    int n = 0;
    for (size_t v = 0; v < u.size(); ++v)
        if (active[v]) { sum += u[v]; ++n; }
    const double mean = n > 0 ? sum / n : 0.0;
    u_.resize(static_cast<Eigen::Index>(u.size()));
    for (size_t v = 0; v < u.size(); ++v) u_[static_cast<Eigen::Index>(v)] = active[v] ? u[v] - mean : 0.0;
    uMax_ = std::max(1e-12, u_.cwiseAbs().maxCoeff());

    metric_ = buildFlatMetric(*ricci_);
    fans_   = buildConeFans(*ricci_, *cones_);

    {
        std::ostringstream oss;
        oss << "[Ricci] conformal factor gamma = e^u spans " << std::fixed << std::setprecision(2)
            << std::exp(2.0 * uMax_) << "x; edge lengths " << metric_.minRatio << "x to " << metric_.maxRatio
            << "x about the mean";
        console_.log(oss.str());
    }
    if (!metric_.replaced.empty()) {
        std::ostringstream oss;
        oss << "[Ricci] " << metric_.replaced.size()
            << " input edge(s) replaced by flipping (grey underneath, green on top)";
        console_.log(oss.str());
    }
}

// Stage 4, Sec. 3.2.2: the flat cone metric unfolded into the plane, triangle by triangle.
bool MERIDIANMode::immerse() {
    if (!ricci_) return false;
    const Stopwatch watch;
    try {
        immersion_.emplace(*cut_, *ricci_, *cones_);
    } catch (const std::exception &e) {
        immersion_.reset();
        block("Immersion", std::string("FAILED: ") + e.what());
        return false;
    }
    psi0_ = immersion_->getUV();

    const Immersion::Report &r = immersion_->getReport();
    {
        std::ostringstream oss;
        oss << "[Immersion] " << r.placedVertices << "/" << r.cutVertices << " vertices placed, image " << std::fixed
            << std::setprecision(3) << (r.uvMax[0] - r.uvMin[0]) << " x " << (r.uvMax[1] - r.uvMin[1])
            << (r.mirrored ? " (reflected)" : "") << ", " << watch.text();
        console_.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[Immersion] metric realised to " << std::scientific << std::setprecision(2) << r.maxMetricResidual
            << " relative, closure gap " << r.maxClosureGap << "; Q1 " << (r.flippedFaces == 0 ? "[PASS]" : "[FAIL]")
            << " (" << r.flippedFaces << " flipped face(s))";
        console_.log(oss.str());
        std::cerr << "[Viewer] " << oss.str() << "\n";
    }
    {
        std::ostringstream oss;
        oss << "[Immersion] " << r.arcs << " arc(s), " << r.seamEdgePairs
            << " seam pair(s); Gamma_Hol_0..3 = " << r.holonomyCount[0] << ", " << r.holonomyCount[1] << ", "
            << r.holonomyCount[2] << ", " << r.holonomyCount[3] << "; Q4 snap " << std::scientific
            << std::setprecision(2) << r.maxSnapError << " rad";
        console_.log(oss.str());
    }
    if (r.clusteredConePairs > 0) {
        std::ostringstream oss;
        oss << "[Immersion] " << r.clusteredConePairs << " clustered cone pair(s), closest " << std::scientific
            << std::setprecision(2) << r.minConeSeparation
            << " of the model apart -- Q2 usually ends up limited by this";
        console_.log(oss.str());
    }
    for (const std::string &m : r.messages) console_.log("[Immersion] " + m);

    if (r.flippedFaces > 0 || r.unplacedVertices > 0) {
        block("Stages 5-11 not run", "psi_R does not satisfy Q1 (" + std::to_string(r.flippedFaces) +
                                         " flipped face(s), " + std::to_string(r.unplacedVertices) +
                                         " unplaced vertex/vertices); the continuation can only preserve "
                                         "Q1, never repair it");
        return false;
    }
    return true;
}

// ── the pictures ─────────────────────────────────────────────────────────────

void MERIDIANMode::drawGround() const {
    if (factorShown()) {
        // The factor as a filled field, with the wireframe kept translucent over it so the
        // triangulation stays readable against the saturated ends of the ramp.
        drawScalarField(*mesh_, u_, uMax_);
        drawMeshOverlay(*mesh_, 0.85f, 0.85f, 0.85f, 0.22f, 1.0f);
    } else if (metricShown()) {
        // The metric replaces the wireframe rather than covering it: every edge is drawn,
        // just coloured by what the flow did to it.
        drawFlatMetric(*mesh_, metric_, 1.6f);
    } else {
        PipelineMode::drawGround();
    }
}

void MERIDIANMode::groundLegends(std::vector<Legend> &keys) const {
    if (factorShown()) {
        keys.push_back(rampLegend(-uMax_, uMax_, "conformal factor u, mean removed", true));
    } else if (metricShown()) {
        keys.push_back(rampLegend(-metric_.absMax, metric_.absMax, "log(l_flat / l_input), mean removed", true));
        // In drawFlatMetric()'s colours.
        if (!metric_.replaced.empty())
            keys.push_back({"flips",
                            {{0.15f, 0.95f, 0.35f, "edge put in", Legend::Mark::Line},
                             {0.40f, 0.45f, 0.55f, "edge taken out", Legend::Mark::Line}}});
    } else {
        PipelineMode::groundLegends(keys);
    }
}

void MERIDIANMode::rightHalfLegends(std::vector<Legend> &keys) const {
    if (phase_ != Phase::Metric) return PipelineMode::rightHalfLegends(keys);
    // In drawConeFans()'s colours. A fan that closes early or laps itself is the cone.
    Legend fan{"cone angle",
               {{0.95f, 0.95f, 0.95f, "first spoke", Legend::Mark::Line},
                {0.98f, 0.85f, 0.15f, "last spoke", Legend::Mark::Line},
                {0.45f, 0.45f, 0.50f, "a full turn", Legend::Mark::Line}}};
    fan.rightHalf = true;
    keys.push_back(std::move(fan));
}

const RegisterMode<MERIDIANMode> registered(
    {"7", "MERIDIAN", "a quadrilateral layout by Ricci flow",
     "Shepherd, Gu and Hughes 2022, Stages 0b to 12: the cross field's cones, the flat metric\n"
     "that has its curvature at them and nowhere else, that metric unfolded into the plane,\n"
     "and the map made into a layout, whose separatrices cut the model into blocks.\n"
     "Any planar domain, with holes, of one material or several.\n"
     "docs/ricci_flow_pipeline.md has the stages.",
     {"mesh", "DualMBO crossfield", "DualMBO stepping", "cone singularities (Sec. 3.1)",
      "cutting graph (Sec. 3.2.2)", "discrete Ricci flow (Sec. 3.2.1)", "flat cone metric",
      "layout Psi (Secs. 3.2.2, 3.3)", "separatrices (Sec. 4, Q5)", "arrangement and splines (Secs. 4, 5)",
      "quadrilateral mesh (Sec. 5)", "TMOP smoothing (mesh::TMOP)"}});

} // namespace
} // namespace viewer
