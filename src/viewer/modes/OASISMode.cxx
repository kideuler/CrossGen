// OASISMode.cxx -- a boundary-aligned quasi-eigenfunction: Ling, Huang, Juttler,
// Sun, Bao and Wang, "Spectral Quadrangulation with Feature Curve Alignment and
// Element Size Control", ACM TOG 34(1), 2014, as far as OASIS/OASIS.hxx takes
// it. The Morse-Smale complex the paper reads its quads off is not extracted.
//
// A one-shot solve driven by a parameter dialog rather than a sequence of
// stages, so there is only a before and an after. Without a lambda there is
// nothing to solve, so the dialog opens as the method is chosen, and backing out
// of it leaves the method unchosen; it opens again on 'c', so that lambda can be
// swept without a restart.

#include <QCheckBox>
#include <QDoubleSpinBox>
#include <QSpinBox>

#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <iomanip>
#include <iostream>
#include <memory>
#include <optional>
#include <sstream>
#include <string>
#include <vector>

#include "OASIS/OASIS.hxx"
#include "crossfield/CrossField.hxx"
#include "viewer/Mode.hxx"
#include "viewer/Render.hxx"
#include "viewer/SettingsDialog.hxx"

namespace viewer {
namespace {

enum class OASISPhase { MeshOnly = 1, Field };

// Kept from one run to the next, so that the dialog opens on the lambda it was
// last left at.
struct OASISSettings {
    // The Helmholtz parameter of Eq. 1, negative. 0 until the dialog has been
    // answered once: what it proposes depends on the mesh.
    double lambda = 0.0;
    double unit   = 1.0;      // Model::unit() of the model it was set for

    // Vibration enhancement (Sec. 3.4). It is a second, nonlinear pass, so it
    // costs time and buys nothing on a field whose amplitudes are already
    // balanced -- but where it matters (a rotationally symmetric region, which
    // vibrates radially and shows rings rather than isolated critical points)
    // the Morse-Smale complex is unusable without it.
    bool vibration = true;
    int  vibrationIterations = 10;

    // Orientation control (Sec. 5.1): an MBO solve before the KKT one, a
    // fraction of its cost on the meshes here. Off, no guiding field is
    // computed at all and what is left is the plain 2014 system, which is what
    // the boundary conditions alone give.
    bool   orientation = true;
    double orientationWeight = 10.0;     // gamma
    // Iteration cap for the MBO solve that produces the guiding field. MBO
    // stops early on convergence, so this only bounds the wait.
    int    mboIterations = 100;
    // How far the guiding field is kept clear of the boundary, in quad cells.
    // 0 guides everywhere, which the boundary conditions will fight; see the
    // note on OASIS::setOrientationMask().
    double clearanceQuads = 2.0;
};

// drawVertexCrossFieldUK()'s own.
const Legend::Row kGuide{0.2f, 0.2f, 0.95f, "cross of the MBO field", Legend::Mark::Line};

// A quasi-eigenfunction oscillates like cos(u sqrt(-lambda)), so its critical
// points -- and hence the quad cells of the Morse-Smale complex -- sit this far
// apart: its half period.
double quadEdge(double lambda) { return M_PI / std::sqrt(-lambda); }

class OASISMode : public StagedMode<OASISPhase> {
public:
    using StagedMode::StagedMode;

    bool start() override { return solveAgain(); }
    void advance() override { solveAgain(); }
    std::string nextLabel() const override { return "Change λ…"; }

    void compute() override {
        if (!wanted_) return;
        wanted_ = false;
        unblock();
        solve();
    }

    void draw() override {
        if (phase_ < Phase::Field || !oasis_) return drawMesh(*mesh_);
        // Field first, then the wireframe over it. The wireframe is kept
        // translucent and light: at these mesh densities an opaque one buries
        // the structure it is drawn over, and a light tint stays visible against
        // both the saturated lobes and the near-black neutral around the zero
        // level. The boundary goes on top last, since the alignment claim is
        // about it: the extrema should run square to the boundary.
        drawScalarField(*mesh_, oasis_->f, absMax_);
        drawMeshOverlay(*mesh_, 0.85f, 0.85f, 0.85f, 0.22f, 1.0f);
        // The guiding crosses go over the field, since the whole claim of the
        // orientation term is that the two line up: the lobes should run along
        // the crosses wherever the guiding field is active.
        if (guide_) drawVertexCrossFieldUK(*mesh_, *guide_, scale_);
        drawBoundaryEdges(*mesh_);
    }

    std::vector<Legend> legends() const override {
        if (phase_ < Phase::Field || !oasis_) return {};
        std::vector<Legend> keys{rampLegend(-absMax_, absMax_, "quasi-eigenfunction", true)};
        if (guide_) keys.push_back({"guiding field", {kGuide}});
        return keys;
    }

private:
    bool solveAgain() {
        if (!askParameters()) return false;
        wanted_ = true;
        enter(Phase::Field);
        return true;
    }

    // lambda is the only genuinely required input. The density field r of Eq. 8
    // is left uniform: a *constant* r is redundant with lambda, since the
    // modulated operator is grad^2/r and only the product lambda*r sets the
    // local wavelength. A spatially varying r is the real feature, and needs a
    // field editor rather than a spin box.
    //
    // What one actually cares about is the quad's edge that lambda comes to, so
    // the dialog shows it, alongside its ratio to the background triangle size,
    // which the paper needs at 0.25 or below for the critical points to be
    // resolved at all (Sec. 3.3). It opens on half of that, a quad as long as
    // eight triangles.
    bool askParameters() {
        const double wave = M_PI / (8.0 * avgEdge_), size = wave * wave;
        // Two decimals, or as many as give it three figures on a model so large
        // that its lambda is a small fraction of one.
        const int decimals = std::max(2, 2 - static_cast<int>(std::floor(std::log10(size))));
        const double scale = std::pow(10.0, decimals), step = std::pow(10.0, std::floor(std::log10(size)) - 1.0);
        const double largest = -1.0 / scale;
        const double proposed = std::min(largest, -std::round(scale * size) / scale);
        OASISSettings s = settings_;
        // One that was set for a model of another size says nothing about this one.
        if (!(s.lambda < 0.0) || s.unit != ws_.model.unit()) s.lambda = proposed;
        s.unit = ws_.model.unit();

        SettingsDialog d(ws_, "OASIS quasi-eigenfunction", "Solve");
        QDoubleSpinBox *lambda = d.number("lambda", s.lambda, proposed,
                                          {std::min(-1e9, 1e3 * proposed), largest, decimals, step, {}},
                                          "Helmholtz parameter of Eq. 1. Must be negative.\n"
                                          "It does not have to be an eigenvalue.");
        d.readout("implied sizing", [lambda, edge = avgEdge_] {
            const double quad = quadEdge(lambda->value()), ratio = edge / quad;
            std::ostringstream oss;
            oss << std::fixed << std::setprecision(4) << "quad edge  pi/sqrt(-lambda) = " << quad << "\n"
                << "mesh edge / quad edge       = " << std::setprecision(3) << ratio;
            if (ratio > 0.25) oss << "   <-- too coarse (want <= 0.25)";
            return QString::fromStdString(oss.str());
        });
        QCheckBox *vibration = d.toggle("run vibration enhancement (Sec. 3.4)", s, &OASISSettings::vibration,
                                        "Equalizes the two local vibration amplitudes.\n"
                                        "Worth it when the field vibrates in one direction only —\n"
                                        "the paper's example is a disk-like, rotationally symmetric region.\n"
                                        "Trades exact boundary alignment for a penalty, so |Bf-C| grows.");
        QSpinBox *iterations = d.integer("iterations", s, &OASISSettings::vibrationIterations, 1, 200, {});
        QCheckBox *orientation = d.toggle("guide orientation with an MBO cross field (Sec. 5.1)", s,
                                          &OASISSettings::orientation,
                                          "Adds gamma * E_Orient to the objective, so the principal directions\n"
                                          "of the field — and with them the arcs of the Morse-Smale complex —\n"
                                          "follow a cross field computed by MBO on this mesh.");
        QDoubleSpinBox *gamma = d.number("gamma", s, &OASISSettings::orientationWeight, {0.01, 1e6, 2, 1.0, {}},
                                         "Weight of the orientation energy against the Helmholtz term,\n"
                                         "after both have been normalized by operator magnitude.\n"
                                         "10 follows the guiding field closely; below ~1 it barely turns,\n"
                                         "and far above it the cells stop being square.");
        QSpinBox *mbo = d.integer("MBO max iterations", s, &OASISSettings::mboIterations, 1, 5000,
                                  "Iteration cap for the MBO cross-field solve.\n"
                                  "It exits early once the field converges.");
        QDoubleSpinBox *clearance =
            d.number("boundary clearance (quads)", s, &OASISSettings::clearanceQuads, {0.0, 50.0, 1, 0.5, {}},
                     "Keeps the guiding field this many quad cells clear of the boundary,\n"
                     "as the paper does. Within the band the Eq. 11 conditions already fix\n"
                     "the orientation, and a guiding direction that disagrees with them is\n"
                     "paid for in cell shape. 0 guides everywhere.");
        d.onChange([=] {
            iterations->setEnabled(vibration->isChecked());
            for (QWidget *w : std::initializer_list<QWidget *>{gamma, mbo, clearance})
                w->setEnabled(orientation->isChecked());
        });
        d.note(QString("mesh: %1 vertices, mean edge %2").arg(mesh_->vertices.size()).arg(avgEdge_, 0, 'f', 4));
        if (!d.ask()) return false;
        settings_ = s;
        return true;
    }

    // The guiding field is a full MBO run: the KKT solve that follows needs the
    // finished field, and there is nothing useful to draw in between.
    void solveGuide() {
        const Stopwatch watch;
        try {
            guide_ = std::make_shared<CrossField>(mesh_, settings_.mboIterations);
            guide_->initialize(1);
            guide_->runMBO();
            guide_->computeSingularities();
        } catch (const std::exception &e) {
            guide_.reset();
            console_.log(std::string("[OASIS] guiding field FAILED: ") + e.what());
            std::cerr << "[Viewer] MBO for the OASIS guiding field failed: " << e.what() << "\n";
            // On without orientation rather than leaving the user with nothing:
            // the unguided field is still the paper's result.
            console_.log("[OASIS] continuing without orientation control");
            return;
        }
        std::ostringstream oss;
        oss << "[OASIS] guiding field: MBO <=" << settings_.mboIterations << " iters, error " << std::scientific
            << std::setprecision(2) << guide_->error << ", " << guide_->singularTriangles.size() << " singularities, "
            << watch.text();
        console_.log(oss.str());
    }

    // The Eq. 13 KKT system at the dialog's lambda, with the orientation term of
    // Sec. 5.1 when a guiding field was asked for, and the vibration pass of
    // Sec. 3.4 on what it gives.
    void solve() {
        // The solution goes before the field it points into.
        oasis_.reset();
        guide_.reset();
        const OASISSettings &s = settings_;
        if (s.orientation) solveGuide();

        const double quad = quadEdge(s.lambda);
        double vibrationBefore = 0.0;
        const Stopwatch watch;
        try {
            if (guide_) {
                oasis_.emplace(guide_, s.lambda);
                oasis_->setOrientationWeight(s.orientationWeight);
                oasis_->setOrientationMask(oasis_->boundaryClearanceMask(s.clearanceQuads * quad));
            } else {
                oasis_.emplace(mesh_, s.lambda);
            }
            oasis_->assemble();
            oasis_->solve();
            if (s.vibration) {
                vibrationBefore = oasis_->vibrationEnergy();
                oasis_->enhanceVibration(s.vibrationIterations);
            }
        } catch (const std::exception &e) {
            oasis_.reset();
            block("OASIS", std::string("FAILED: ") + e.what());
            return;
        }
        const std::string took = watch.text();
        if (oasis_->numConstraints() == 0) {
            oasis_.reset();
            block("OASIS", "the boundary of this mesh is too short for the conditions of Eq. 11");
            return;
        }

        // The ramp is diverging, so its range has to be symmetric about zero.
        const Eigen::VectorXd &f = oasis_->f;
        absMax_ = std::max(std::fabs(f.minCoeff()), std::fabs(f.maxCoeff()));
        if (!(absMax_ > 0.0)) absMax_ = 1.0;

        {
            std::ostringstream oss;
            oss << "[OASIS] lambda=" << s.lambda << ", " << oasis_->numConstraints() << " constraints, solved in "
                << took;
            console_.log(oss.str());
        }
        {
            const double bcErr =
                (oasis_->getConstraintMatrix() * f - oasis_->getConstraintRhs()).cwiseAbs().maxCoeff();
            std::ostringstream oss;
            oss << std::scientific << std::setprecision(2) << "[OASIS] |Bf-C|inf=" << bcErr
                << "  |Lf-lambda f|=" << oasis_->residual() << "  quad edge ~" << std::fixed << std::setprecision(4)
                << quad;
            console_.log(oss.str());
        }
        if (guide_) {
            // The misalignment against the guiding field, which is what the
            // orientation term is there to reduce. A guiding field that agrees
            // with the boundary conditions -- an MBO one does -- lands well
            // under a degree; several degrees means the two are pulling against
            // each other.
            std::ostringstream oss;
            if (oasis_->getOrientationMatrix().rows() == 0) {
                oss << "[OASIS] orientation off: no vertex is far enough from the boundary to be guided; a smaller "
                       "boundary clearance or a lambda further from zero leaves some";
            } else {
                oss << std::fixed << std::setprecision(2) << "[OASIS] orientation gamma=" << s.orientationWeight
                    << ", misalignment " << oasis_->orientationError() << " deg (0 = aligned, 45 = worst)";
            }
            console_.log(oss.str());
        }
        if (s.vibration) {
            // Mean E_a is the quantity Sec. 3.4 minimizes, so it is reported
            // either side of the pass: that is the direct readout of whether it
            // helped.
            std::ostringstream oss;
            oss << std::fixed << std::setprecision(4) << "[OASIS] vibration " << s.vibrationIterations
                << " iters, mean E_a " << vibrationBefore << " -> " << oasis_->vibrationEnergy() << " (0 = isotropic)";
            console_.log(oss.str());
        }
    }

    OASISSettings &settings_ = ws_.settings<OASISSettings>();
    bool wanted_ = false;                // the dialog has been answered
    // The guiding field of the orientation term, null without one. OASIS keeps a
    // reference to it for as long as it lives.
    std::shared_ptr<CrossField> guide_;
    std::optional<OASIS> oasis_;
    double absMax_ = 1.0;                // max |f|, the range of the ramp
};

const RegisterMode<OASISMode> registered(
    {"5", "OASIS", "boundary-aligned quasi-eigenfunction",
     "Spectral quadrangulation (Ling et al. 2014): the smoothest oscillation at a\n"
     "wavelength of your choosing whose extrema run square to the boundary. Each of\n"
     "its cells would be a quad; extracting them is not implemented.\n"
     "Material interfaces are not honoured.",
     {"mesh", "quasi-eigenfunction"}});

} // namespace
} // namespace viewer
