// PolyVectorMode.cxx -- baseline B2: a polyvector cross field, its
// singularities, and the cut that opens the model along them.

#include <iostream>
#include <optional>

#include "Parameterization/CutMesh.hxx"
#include "polyvector/PolyVectors.hxx"
#include "viewer/Mode.hxx"
#include "viewer/Render.hxx"

namespace viewer {
namespace {

enum class PolyVectorPhase { MeshOnly = 1, CrossField, Singularities, CutSeams };

// The key of the cut model, the first two in drawUField()'s and drawVField()'s colours.
const Legend::Row kU{0.2f, 0.7f, 0.2f, "u", Legend::Mark::Line};
const Legend::Row kV{0.9f, 0.2f, 0.2f, "v", Legend::Mark::Line};
const Legend::Row kCut{1.0f, 0.75f, 0.1f, "cut", Legend::Mark::Line};

class PolyVectorMode : public StagedMode<PolyVectorPhase> {
public:
    using StagedMode::StagedMode;

    void compute() override {
        if (phase_ >= Phase::CrossField && !field_) {
            unblock();
            Stopwatch solve;
            field_.emplace(mesh_);
            field_->solveForPolyCoeffs();
            console_.log("[CrossField] Solved poly-coeffs: " + solve.text());
            Stopwatch convert;
            field_->convertToFieldVectors();
            console_.log("[CrossField] Converted to field vectors: " + convert.text());
        }
        if (phase_ >= Phase::Singularities && !haveSingularities_) {
            unblock();
            Stopwatch watch;
            field_->computeUSingularities();
            haveSingularities_ = true;
            console_.log("[Singularities] Found " + std::to_string(field_->uSingularities.size()) +
                         " singularities: " + watch.text());
        }
        if (phase_ >= Phase::CutSeams && !cut_) {
            unblock();
            Stopwatch watch;
            cut_.emplace(*field_);
            console_.log("[CutSeams] Generated " + std::to_string(cut_->getCutEdges().size()) +
                         " cut edges: " + watch.text());
            std::cerr << "[Viewer] #tri=" << mesh_->triangles.size() << " #vtx=" << mesh_->vertices.size()
                      << " | uSingularities=" << field_->uSingularities.size()
                      << " | cutEdges=" << cut_->getCutEdges().size()
                      << " | singularityPathCutEdges=" << cut_->getSingularityPathCutEdges().size() << "\n";
        }
    }

    void draw() override {
        drawMesh(*mesh_);
        if (phase_ >= Phase::CrossField && phase_ < Phase::CutSeams && field_) drawField(*mesh_, *field_, scale_);
        if (phase_ >= Phase::Singularities && haveSingularities_) drawSingularities(*mesh_, *field_, 0.5 * avgEdge_);
        if (phase_ >= Phase::CutSeams && cut_) {
            drawUField(*mesh_, cut_->getUField(), scale_);
            drawVField(*mesh_, cut_->getVField(), scale_);
            drawEdgeSetOnMesh(*mesh_, cut_->getCutEdges(), kCut.r, kCut.g, kCut.b, 4.0f);
        }
    }

    std::vector<Legend> legends() const override {
        if (phase_ < Phase::Singularities || !haveSingularities_) return {};
        if (phase_ < Phase::CutSeams || !cut_) return {singularityLegend()};
        return {singularityLegend(), {"cut mesh", {kU, kV, kCut}}};
    }

private:
    std::optional<PolyField> field_;
    bool haveSingularities_ = false;
    std::optional<CutMesh> cut_;
};

const RegisterMode<PolyVectorMode> registered(
    {"1", "PolyVector", "polyvector cross field and its cut",
     "Baseline B2: a smooth polyvector field per triangle (Diamanti et al. 2014),\n"
     "its singularities, and the seams that cut the model open along them.",
     {"mesh", "crossfield", "singularities", "cut seams"}});

} // namespace
} // namespace viewer
