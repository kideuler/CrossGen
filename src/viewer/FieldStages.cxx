#include "viewer/FieldStages.hxx"

#include "TORSION/TORSION.hxx"
#include "viewer/Mode.hxx"

#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>

namespace viewer {

// ── Stage 0b ─────────────────────────────────────────────────────────────────

// The report is printed in full rather than summarised: what the network asks
// for is visible here before its consequences are anywhere else.
std::optional<Interfaces> findInterfaces(const std::shared_ptr<Mesh> &mesh, Log &log) {
    const Stopwatch watch;
    std::optional<Interfaces> interfaces;
    try {
        interfaces.emplace(mesh);
    } catch (const std::exception &e) {
        log.log(std::string("[Interfaces] FAILED: ") + e.what());
        std::cerr << "[Viewer] Interfaces failed: " << e.what() << "\n";
        return std::nullopt;
    }
    const Interfaces::Report &fr = interfaces->getReport();
    if (!interfaces->multiMaterial()) {
        // Said once, and not as a warning: the single-material pipeline is
        // exactly what it was, and this is the line that says why nothing else
        // about interfaces appears below.
        log.log("[Interfaces] Stage 0b: one material, so there are no interfaces "
                "and the pipeline is the single-material one throughout");
        return interfaces;
    }

    {
        std::ostringstream oss;
        oss << "[Interfaces] Stage 0b: " << fr.materials << " material(s), " << fr.interfaceEdges
            << " interface edge(s) in " << fr.branches << " branch(es)";
        if (fr.closedLoops > 0) oss << " (" << fr.closedLoops << " closed loop(s))";
        oss << ", " << watch.text();
        log.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[Interfaces] " << fr.nodes << " node(s): " << fr.junctions << " junction, " << fr.landings
            << " on dS, " << fr.kinks << " kink, " << fr.loopSplits << " loop split";
        if (fr.dangling > 0) oss << ", " << fr.dangling << " dangling";
        log.log(oss.str());
    }
    {
        // The residual is the whole of what "ill-posed" means here, so it is
        // reported as an angle and not as a flag: a junction 28 degrees off the
        // quarter turns is a property of the domain, and the corpus has several
        // on purpose.
        std::ostringstream oss;
        oss << "[Interfaces] sectors: " << fr.illPosedNodes << " of " << fr.nodes
            << " node(s) more than 10 degrees from whole quarter turns, worst " << std::fixed
            << std::setprecision(1) << (fr.worstSectorResidual * 180.0 / M_PI) << " deg";
        if (fr.worstSectorNode >= 0 && fr.worstSectorNode < static_cast<int>(interfaces->nodes().size()))
            oss << " at vertex " << interfaces->nodes()[fr.worstSectorNode].vertex;
        log.log(oss.str());
    }
    {
        std::ostringstream oss;
        oss << "[Interfaces] " << fr.prescribedCones << " cone(s) prescribed from the geometry, summing to "
            << std::showpos << fr.prescribedIndexSum << std::noshowpos
            << "; Stage 1 will be told them rather than reading them off the field";
        log.log(oss.str());
    }
    if (fr.dangling > 0 || fr.nonManifoldVertices > 0) {
        std::ostringstream oss;
        oss << "[Interfaces] " << fr.dangling << " dangling branch(es) and " << fr.nonManifoldVertices
            << " vertex/-ices where the network is neither a path nor a node -- these are "
            << "tag errors in the input, not something a later stage can repair";
        log.log(oss.str());
    }
    for (const std::string &m : fr.messages) log.log("[Interfaces] " + m);
    log.log("[Interfaces] the disks on the curves between the materials are the nodes of the "
            "network, coloured by kind (see the key)");
    return interfaces;
}

// ── the P1 field of ZIPLINE ──────────────────────────────────────────────────

std::unique_ptr<ZIPLINE> beginVertexField(const std::shared_ptr<Mesh> &mesh, Log &log) {
    // Stage 0b first, as TestZIPLINE runs it (ZIPLINE::findInterfaces): the
    // field is aligned to the material interfaces and each disk inclusion's
    // centre is pinned, and the tracing emits from the network's nodes and cuts
    // its branches where separatrices cross them. A network that cannot be
    // built is reported and the model traced as one material.
    auto zipline = std::make_unique<ZIPLINE>(mesh);
    try {
        zipline->findInterfaces();
    } catch (const std::exception &e) {
        log.log(std::string("[Interfaces] FAILED: ") + e.what());
        ZIPLINE::Options single;
        single.materialInterfaces = false;
        zipline = std::make_unique<ZIPLINE>(mesh, single);
        zipline->findInterfaces();
    }
    if (zipline->hasInterfaces()) {
        const Interfaces::Report &ir = zipline->getInterfaces().getReport();
        std::ostringstream oss;
        oss << "[Interfaces] " << ir.materials << " material(s), " << ir.interfaceEdges << " interface edge(s) in "
            << ir.branches << " branch(es) (" << ir.closedLoops << " closed), " << ir.nodes << " node(s): "
            << ir.junctions << " junction(s), " << ir.landings << " landing(s), " << ir.kinks << " kink(s)";
        if (ir.illPosedNodes > 0) oss << ", " << ir.illPosedNodes << " ill-posed";
        log.log(oss.str());
    }
    const Stopwatch watch;
    zipline->startField();
    log.log("[MBO] Initialized CrossField: " + watch.text());
    return zipline;
}

void stepVertexField(ZIPLINE &zipline, Log &log) {
    if (zipline.fieldFinished()) return;
    const std::string most = std::to_string(zipline.getOptions().fieldMaxSteps);
    if (zipline.getStatus().fieldSteps == 0) log.log("[MBO] Starting " + most + " iterations...");
    zipline.stepField(2);
    const ZIPLINE::Status &st = zipline.getStatus();
    if (st.fieldConverged)
        log.log("[MBO] Convergence at step " + std::to_string(st.fieldSteps) +
                " error=" + std::to_string(st.fieldError));
    log.log("[MBO] Step " + std::to_string(st.fieldSteps) + "/" + most);
}

// ── the DualMBO field ────────────────────────────────────────────────────────

void DualMBOSolve::begin(const std::shared_ptr<Mesh> &mesh, const Interfaces *network, Levels levels, Log &log) {
    field_.reset();
    ladder_.assign(1, 1.0);
    level_ = levelSteps_ = steps_ = 0;
    started_ = converged_ = capped_ = false;
    mesh_ = mesh;
    network_ = network;
    levels_ = levels;

    const Stopwatch watch;
    // gamma and the step cap are the pipeline's, not DualMBO's constructor
    // defaults: the cap in particular is 100 there and 500 in both pipelines.
    const TORSION::Options pipe;
    field_.emplace(mesh_, pipe.dualMBOMaxSteps, pipe.dualMBOGamma);
    if (levels_ == Levels::TauContinuation) {
        // MERIDIAN's single tau at the default weight is a different field,
        // and the per-material layout and the traced route laid it out until
        // this was put right -- with folds along the interfaces of rt_mushroom
        // that TestTORSION's do not have.
        TORSION::prepareFieldLevel(*field_, network_, pipe, 1.0, Eigen::VectorXcd());
        ladder_ = TORSION::fieldTauLadder(*mesh_, *field_, pipe);
    } else {
        // Before initialize(), which does the first assembly.
        if (network_) field_->setAlignedInteriorEdges(network_->interfaceEdges());
        field_->initialize();
    }

    std::ostringstream oss;
    oss << "[DualMBO] Initialized: " << watch.text();
    if (ladder_.size() > 1)
        oss << "; tau-continuation over " << ladder_.size() << " level(s) down to tau/tau_0 = " << ladder_.back();
    log.log(oss.str());
}

void DualMBOSolve::step(Log &log) {
    if (!moving()) return;
    if (!started_) {
        started_ = true;
        log.log("[DualMBO] Starting MBO iterations (" + std::to_string(mesh_->triangles.size()) + " tris)...");
    }
    advance(2, log);
    field_->computeSingularities();

    std::ostringstream oss;
    oss << "[DualMBO] Step " << steps_;
    if (ladder_.size() > 1) oss << " (tau level " << level_ + 1 << " of " << ladder_.size() << ")";
    oss << "  error=" << std::scientific << std::setprecision(3) << field_->error;
    log.log(oss.str());
}

void DualMBOSolve::finish(Log &log) {
    advance(std::numeric_limits<int>::max(), log);
    field_->computeSingularities();
    converged_ = true;
}

// At most `budget` MBO steps. A level of the continuation that converges or
// reaches its cap hands its field on to the next, which is built and started
// exactly as TORSION::runField() builds it; the solve is finished when the last
// level stops.
void DualMBOSolve::advance(int budget, Log &log) {
    const TORSION::Options pipe;
    const int cap = TORSION::fieldLevelCap(pipe, ladder_.size());
    while (budget > 0 && moving()) {
        bool levelDone = levelSteps_ >= cap;
        if (!levelDone) {
            field_->step();
            ++steps_;
            ++levelSteps_;
            --budget;
            levelDone = TORSION::fieldLevelConverged(*field_) || levelSteps_ >= cap;
        }
        if (!levelDone) continue;
        if (level_ + 1 < static_cast<int>(ladder_.size())) {
            const Eigen::VectorXcd carried = field_->u_k_prev;
            ++level_;
            levelSteps_ = 0;
            field_.emplace(mesh_, pipe.dualMBOMaxSteps, pipe.dualMBOGamma);
            TORSION::prepareFieldLevel(*field_, network_, pipe, ladder_[level_], carried);
            std::ostringstream oss;
            oss << "[DualMBO] tau level " << level_ + 1 << " of " << ladder_.size() << ", tau/tau_0 = "
                << ladder_[level_] << ", after step " << steps_;
            log.log(oss.str());
            continue;
        }
        // The last level stopped. TORSION::runField() moves on from a level at
        // its cap whether or not it converged; a single one is left
        // unconverged there, which is what the solves that finish it read.
        const bool done = TORSION::fieldLevelConverged(*field_);
        if (!done && levels_ == Levels::Single) {
            capped_ = true;
            return;
        }
        converged_ = true;
        std::ostringstream oss;
        oss << "[DualMBO] " << (done ? "Converged" : "Stopped at the cap") << " at step " << steps_
            << " error=" << std::scientific << std::setprecision(3) << field_->error;
        log.log(oss.str());
    }
}

} // namespace viewer
