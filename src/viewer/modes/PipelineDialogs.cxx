// PipelineDialogs.cxx -- the three questions the pipelines ask: which inclusions to
// take out before the first stage, which cones are to be joined, and how fine the mesh
// is to be.
//
// The last two are judgements about the model rather than constants of the method, so
// each of them comes with what its numbers amount to on this model beside it, and can be
// asked again once the answer has been looked at.

#include "viewer/modes/PipelineMode.hxx"

#include <QCheckBox>
#include <QDoubleSpinBox>
#include <QLabel>
#include <QSpinBox>

#include <algorithm>
#include <cmath>
#include <limits>

#include "viewer/SettingsDialog.hxx"

namespace viewer {

// ── Stage 0c ─────────────────────────────────────────────────────────────────
//
// Opened only when there is something to decide, so a model with no circular inclusion
// never sees it and the pipeline is unchanged for every model that had none.
//
// The list is the point of opening a dialog rather than assuming: whether these
// components are the inclusions the model is about, or something the fit happened to
// accept, is a question about this model, and the radii and the deviation of each fit
// are how it is answered.
bool PipelineMode::askExcision(const std::vector<DiskTemplate::Inclusion> &found) {
    QString list = QString("%1 circular inclusion(s) found:").arg(found.size());
    const size_t listed = std::min<size_t>(found.size(), 12);
    for (size_t i = 0; i < listed; ++i) {
        const DiskTemplate::Inclusion &inclusion = found[i];
        list += QString("\n  material %1  r = %2  at (%3, %4)  fit %5%")
                    .arg(inclusion.matId)
                    .arg(inclusion.circle.radius, 0, 'f', 4)
                    .arg(inclusion.circle.center[0], 0, 'f', 4)
                    .arg(inclusion.circle.center[1], 0, 'f', 4)
                    .arg(100.0 * inclusion.circle.maxRelDev, 0, 'f', 1);
    }
    if (listed < found.size()) list += QString("\n  ... and %1 more").arg(found.size() - listed);

    SettingsDialog d(ws_, "Stage 0c — circular inclusions", "Start");
    d.note(list);
    d.note("Excising them asks the layout for the matrix with a hole where each disk was, and fills the holes back in "
           "from an O-grid template after Stage 10. A disk carries eight cones — four +1 inside, four −1 in the matrix "
           "— and it is placing those, many times over, that the Sec. 3.3 continuation cannot do. Declining lays them "
           "out like any other region.");
    d.toggle("take them out, and fill each back in from a template after Stage 10", disks_, &DiskSettings::excise,
             "Off, they stay in the layout problem like any other region, cones and all.");
    return d.ask();
}

// ── Stages 5 to 7 ────────────────────────────────────────────────────────────
//
// Sec. 3.3's Gamma_topo, Sec. 3.4's snap tolerance and Sec. 3.3's repair, in one place,
// because they are one decision made three times.
//
// The decision is which pairs of cones are meant to be joined by an integral curve. E5
// makes the curves that are told to close, close; a direction it was not told about is a
// geodesic of a flat cone metric, which does not end -- it winds until the step cap. So
// which connections were found is what decides whether a model comes out with a layout or
// with a handful of curves running forever, and it is a judgement about the model rather
// than a constant of the method. The paper agrees: Gamma_topo is an input there, its
// automatic generation is listed as future work, and the cones of the reference figure
// were placed by hand.
//
// Every field here has a default that the whole of data/meshes settles on, and the lines
// under them say what each comes to in image units for *this* model, which is the only
// form in which any of them can be judged.
bool PipelineMode::askConnectivity() {
    SubdomainLabels::Options &seeding = connectivity_.labels;
    // Opens on what the curves on screen were seeded at, which after a retry is not what was
    // last set here. Left as it is found, it goes on being this run's alone.
    const double set = seeding.nearMissTolerance;
    seeding.nearMissTolerance = nearMissTolerance();
    Separatrices::Options &tracing = connectivity_.trace;
    using Seeding = SubdomainLabels::Options;
    using Tracing = Separatrices::Options;
    using Repair = ConnectivitySettings;

    SettingsDialog d(ws_, QString::fromStdString(info().name) + " — cone connectivity (Sec. 3.3, Gamma_topo)");

    d.heading("Stage 5 — seeding Gamma_topo on psi_R");
    QDoubleSpinBox *nearMiss = d.number(
        "near-miss tolerance (of cone spacing)", seeding, &Seeding::nearMissTolerance, {0.005, 0.60, 3, 0.01, {}},
        "How near a separatrix of psi_R has to pass a cone for the pair to be\n"
        "seeded as a connectivity constraint, as a fraction of the mean spacing\n"
        "between cones.\n\n"
        "0.15 (recommended) is the largest value at which every model in\n"
        "data/meshes still converges. Too small and Remark 3.1's sliver problem\n"
        "survives, because the constraints that would have pinned the layout\n"
        "together were never seeded. Too large and paths are seeded between cones\n"
        "that were never meant to be joined: E5 then asks for a set of integral\n"
        "curves that no map has, and the continuation does not converge slowly --\n"
        "the barrier fights a penalty it cannot satisfy and det J is driven to 0.");
    d.toggle("seed curves that return to their own cone", seeding, &Seeding::seedSelfReturns,
             "Q5 allows a separatrix to terminate at a \"possibly identical\"\n"
             "singularity, and the paper's Fig. 9 is exactly that curve: out of a cone\n"
             "along -du, across the cut, back along -dv to where it started.\n\n"
             "Recommended on. With it off, the one direction that most often needs\n"
             "quantising has nothing constraining it, and the curve winds instead of\n"
             "closing.");
    d.toggle("keep every distinct curve between a pair of cones", seeding, &Seeding::seedAllConnections,
             "Two separatrices can join the same two cones in different directions,\n"
             "and they are two constraints, not one. With this off, only the nearer\n"
             "of the two is kept and the other is free to miss.\n\n"
             "The same curve found from both of its ends still collapses to one\n"
             "either way -- the deduplication is on the pair of ends, not the pair of\n"
             "cones.");

    // The two switches that decide how much of the interface network the layout is
    // actually made to respect. Both are on, and both are here for the same reason the
    // tolerances are: what each of them buys is a question about the model, and the only
    // way to settle it is to turn one off and look.
    if (network()) {
        d.heading("Stage 0b — the material interfaces");
        d.toggle("hold the sector at each interface node (E6)", seeding, &Seeding::interfaceCorners,
                 "Sec. 3.3's E3 already asks that each interface be a coordinate line, and\n"
                 "it is a statement about one curve at a time. What it cannot say is what\n"
                 "the map does where two of them meet: a junction whose sectors are one,\n"
                 "one and two quarter turns is a condition on a *pair* of tangents, and\n"
                 "nothing in E1-E5 asks for it.\n\n"
                 "Off is the pipeline as it was before Stage 0b existed, and is what to\n"
                 "compare against: the interfaces stay straight and the corners between\n"
                 "them turn wherever the rest of the energy finds cheapest.");
        d.toggle("label interface chains from the node quantisation", seeding, &Seeding::propagateInterfaceLabels,
                 "Whether an interface chain is Gamma_u or Gamma_v is decided by walking\n"
                 "the network from its nodes, quarter turn by quarter turn, rather than by\n"
                 "reading the flux of psi_R along the chain.\n\n"
                 "The flux is a measurement of a map that is not yet a layout, and at a\n"
                 "triple point it can label all three branches u -- which asks E3 for a map\n"
                 "holding u constant on three curves leaving one point in three directions.\n"
                 "There is no such map, and the continuation spends every outer step\n"
                 "failing to reach it.");
    }

    d.heading("Stage 7 — tracing the separatrices of Psi");
    QDoubleSpinBox *snap = d.number(
        "snap tolerance (of image extent)", tracing, &Tracing::coneSnapTolerance, {1e-9, 1e-2, 9, 1e-6, {}},
        "Sec. 3.4's snap tolerance, as a fraction of the image extent. The\n"
        "paper's table value is 1e-6 and it is the recommended one.\n\n"
        "It is tempting to raise this when curves miss, and it is the wrong\n"
        "knob. Stage 6 stops when its residuals are under 1e-6 of the extent, so\n"
        "a curve whose connection E5 was actually told about arrives well inside\n"
        "1e-6, while one it was not told about arrives wherever the geometry puts\n"
        "it. Raising the tolerance makes the second kind terminate at the price of\n"
        "a patch corner visibly off its cone. The repair below gives E5 the\n"
        "missing constraint instead, which is Sec. 3.3's own remedy.");
    d.integer("snap search radius (triangles)", tracing, &Tracing::coneSnapRings, 0, 32,
              "How far from the curve a cone may be, counted in triangles, and still be\n"
              "a candidate to snap to.\n\n"
              "0 is the paper's rule exactly: only the cones at the corners of the\n"
              "triangle being crossed. The restriction is not an optimisation -- Psi\n"
              "overlaps itself, so a cone matched by image distance alone can be one the\n"
              "curve is nowhere near on S -- but it is tighter than it needs to be, and\n"
              "on a fine mesh a one-ring can be narrower than the tolerance. 2 is\n"
              "recommended; the distance test still gates every candidate.");
    d.integer("step cap", tracing, &Tracing::maxSteps, 1000, 2000000,
              "Sec. 3.4's cap on triangle crossings. A curve that reaches it is\n"
              "reported, not truncated silently.")
        ->setSingleStep(10000);
    d.toggle("stop a curve once it is provably winding", tracing, &Tracing::detectCycles,
             "Away from its cones Psi is flat and a separatrix is one of its\n"
             "geodesics, so a curve Q5 does not close does not wander off -- it winds,\n"
             "and it winds until the step cap. Stopping it when it re-enters a triangle\n"
             "it has already crossed, in the same direction and on the same isoline to\n"
             "within the snap tolerance, reaches the same conclusion in a few hundred\n"
             "steps instead of fifty thousand, and reports it as a closed orbit rather\n"
             "than as \"ran out of budget\".\n\nRecommended on.");

    d.heading("Sec. 3.3 — repair from the traced curves");
    QSpinBox *rounds = d.integer(
        "repair rounds", connectivity_, &Repair::repairPasses, 0, 20,
        "Rounds of Sec. 3.3's remedy: take the separatrices of Psi that ended\n"
        "nowhere, and the ones that slipped past a cone on their way out through\n"
        "dS, give E5 the constraint each of them names, raise lambda_5, and\n"
        "re-run Stage 6 from the current phi -- never from psi_R.\n\n"
        "This is what the seeding on psi_R cannot do by itself: Stage 6 moves the\n"
        "map a long way, and a connection that is plain on the finished layout\n"
        "need never have been visible on the map it started from.\n\n"
        "0 disables the repair. A round that comes back worse is taken back\n"
        "whole, map and constraints together, so more rounds cannot make the\n"
        "result worse than fewer -- only slower.");
    QSpinBox *most = d.integer(
        "constraints per round (0 = all)", connectivity_, &Repair::repairMaxPerPass, 0, 64,
        "How many constraints one round may add, nearest miss first; 0 for all\n"
        "of them.\n\n"
        "4 is recommended. On a model whose cones Stage 1 left clustered, a dozen\n"
        "constraints switched on at once move the map somewhere none of them is\n"
        "satisfied, while the nearest few are satisfiable -- and once satisfied\n"
        "they change which of the rest are still wanted.");
    QDoubleSpinBox *window = d.number(
        "near-miss window (of image extent)", connectivity_, &Repair::repairGapLimit, {1e-7, 1e-1, 7, 1e-4, {}},
        "How near a separatrix of Psi has to have passed a cone, as a fraction of\n"
        "the image extent, before the repair counts the pair as one that was meant\n"
        "to be joined. 1e-3 recommended.\n\n"
        "This is also the window the report's near-miss count is taken over, and\n"
        "the threshold at which the viewer colours a curve amber rather than blue.");
    QDoubleSpinBox *growth = d.number(
        "lambda growth per round", connectivity_, &Repair::repairLambdaBoost, {1.0, 1000.0, 1, 1.0, {}},
        "Sec. 3.3's \"raise lambda_5\": the factor the penalties are\n"
        "multiplied by before each repair round. 10 is the paper's\n"
        "growth factor and the recommended value.");
    QSpinBox *steps = d.integer("outer steps per round", connectivity_, &Repair::repairOuterSteps, 1, 40,
                                "Outer penalty steps per repair round.");
    d.onChange([=] {
        for (QWidget *box : std::initializer_list<QWidget *>{most, window, growth, steps})
            box->setEnabled(rounds->value() > 0);
    });

    // ── what they come to ────────────────────────────────────────────────────
    const Immersion::Report &r = immersion_->getReport();
    const double extent  = std::hypot(r.uvMax[0] - r.uvMin[0], r.uvMax[1] - r.uvMin[1]);
    const double spacing = SubdomainLabels::meanConeSpacing(*immersion_, psi0_);
    // How near the closest two *distinct* cones come in the image. It is the number the
    // widened tolerances have to stay under, and on a model where Stage 1 left a cluster
    // it is very much smaller than the mean spacing.
    double closest = std::numeric_limits<double>::infinity();
    const auto &children = immersion_->getConeChildren();
    for (size_t i = 0; i < children.size(); ++i)
        for (size_t j = i + 1; j < children.size(); ++j)
            for (const int a : children[i])
                for (const int b : children[j]) closest = std::min(closest, normP(psi0_[a] - psi0_[b]));

    const auto length = [](double x) { return QString::number(x, 'e', 3); };
    d.heading("This model");
    d.readout("image extent", [=] { return length(extent); });
    d.readout("mean cone spacing", [=] { return length(spacing); });
    d.readout("closest cone pair",
              [=] { return std::isfinite(closest) ? length(closest) : QString("n/a (fewer than two cones)"); });
    d.readout("seeding tolerance (Stage 5)", [=] { return length(nearMiss->value() * spacing); });
    d.readout("snap tolerance (Stage 7)", [=] { return length(snap->value() * extent); });
    d.readout("near-miss window (repair)", [=] { return length(window->value() * extent); });

    // The one arithmetic mistake this dialog exists to prevent: a tolerance wider than
    // the cones are apart, which hands curves to whichever of a clustered pair happens to
    // be a hair nearer. The separation cap in Separatrices stops it doing damage; saying
    // so is better than letting it be silently clamped.
    const int clustered = r.clusteredConePairs;
    QLabel *warning = d.readout(QString(), [=] {
        QStringList lines;
        if (nearMiss->value() * spacing > 0.5 * closest)
            lines += "The seeding tolerance is more than half the distance between the two closest cones. Constraints "
                     "will be capped at a quarter of that distance; consider a smaller fraction of the mean spacing.";
        if (window->value() * extent > 0.5 * closest)
            lines += "The near-miss window is more than half the distance between the two closest cones, so the repair "
                     "may propose a pair that was never meant to be joined.";
        if (clustered > 0)
            lines += QString::number(clustered) +
                     " pair(s) of cones are clustered (Sec. 3.1). Q2 -- the cone angles -- is what will limit this "
                     "model, not the connectivity: Eq. (15)'s 1/l_e weighting leaves the largest angular error on the "
                     "shortest edges, which are the ones between clustered cones. The remedy is Stage 1's, to merge "
                     "the cluster into one cone of the summed index.";
        return lines.join("\n\n");
    });
    warning->setWordWrap(true);
    d.onChange([=] { warning->setVisible(!warning->text().isEmpty()); });

    const bool accepted = d.ask();
    if (!accepted || (tightened_ && seeding.nearMissTolerance == *tightened_)) seeding.nearMissTolerance = set;
    else tightened_.reset();
    if (!accepted) return false;
    // One number each for two stages that have to agree on it.
    seeding.maxTraceSteps  = tracing.maxSteps;
    tracing.nearMissWindow = connectivity_.repairGapLimit;
    return true;
}

// ── Stages 10 and 11 ─────────────────────────────────────────────────────────
//
// One number matters here and the dialog says so: the target edge length, in the units
// the model is in. Everything else on it is either a bound that is almost never wanted or
// a switch for telling a meshing artefact apart from a fitting one.
//
// The line under the target is the point of opening a dialog at all rather than
// hard-coding 0.05. A target is an absolute length, and whether it is a sensible one is a
// question about this model's size -- so the diagonal of S and the number of edges that
// target puts across it are shown next to it, and they move as the number does.
bool PipelineMode::askMesh() {
    SettingsDialog d(ws_, QString::fromStdString(info().name) + " — Stage 10, quadrilateral mesh", "Mesh");
    QDoubleSpinBox *h = d.length("target edge length", meshSettings_.target, MeshSettings().target,
                                 {1e-4, 10.0, 4, 0.01, {}},
                                 "Target length of a mesh edge, in the units of the model.\n"
                                 "A length, not a fraction of the model: the line below says\n"
                                 "what it means here.");
    const double diagonal = std::hypot(bounds_.maxx - bounds_.minx, bounds_.maxy - bounds_.miny);
    const size_t patches = splines_->patches().size();
    d.readout("implied sizing", [=] {
        return QString("%1 edges across the diagonal of %2\n%3 patch(es) to mesh")
            .arg(diagonal / h->value(), 0, 'f', 1)
            .arg(diagonal, 0, 'f', 4)
            .arg(patches);
    });
    // The floor is what keeps a chord across a thin sliver from vanishing; the ceiling is
    // a guard against a target so fine the mesh will not fit in memory. Neither is
    // normally touched, and a chord that hits one is reported as clamped, because the
    // interval assignment did not choose it.
    d.integer("fewest edges per chord", meshSettings_, &MeshSettings::minEdges, 1, 64,
              "Fewest edges any chord may be given.");
    d.integer("most edges per chord", meshSettings_, &MeshSettings::maxEdges, 0, 4096,
              "Most edges any chord may be given. 0 for no ceiling.", "none");
    d.number("contract chords thinner than", meshSettings_, &MeshSettings::collapseSpan, {0.0, 2.0, 2, 0.05, "off"},
             "Contract a chord every patch of which is thinner than this many target\n"
             "edge lengths, and let the blocks either side of it meet.\n"
             "No integer assignment can make an element bigger than the block it sits\n"
             "in, so where the layout is finer than the target it is the layout, and\n"
             "not the target, that sets the element size — on bubbles a tenth of the\n"
             "faces are under a sixteenth of one element in area. At 0.5 the trade is\n"
             "even: keeping the chord puts every element on it below half the target,\n"
             "contracting it moves the mesh by less than half an element. Off keeps\n"
             "every chord and is what shows the difference.");
    d.toggle("place the nodes on the Stage 9 splines", meshSettings_, &MeshSettings::useSplines,
             "On, the sides are sampled along the fitted B-splines and the interiors\n"
             "come from the bicubic patch, so every node lies on the reconstructed\n"
             "surface. Off, the traced polylines are used instead and the interiors\n"
             "are a discrete Coons blend of them — the layout with no fit trusted\n"
             "anywhere, which is what tells a meshing artefact from a fitting one.");
    d.note("The grid is transfinite interpolation. Only a block that folds is smoothed, by Stage 10's Winslow pass.");

    // Stage 11's three settings are asked for with Stage 10's, because Stage 11 is run
    // with the mesh and never on its own: the fill is built on the rim the interval
    // assignment produced, so trying another squareness means meshing again. Only where
    // something was excised.
    if (!inclusions_.empty()) {
        d.heading(QString("Stage 11 — the O-grid on %1 excised inclusion(s)").arg(inclusions_.size()));
        d.number("core squareness", disks_, &DiskSettings::squareness, {0.0, 1.0, 2, 0.05, {}},
                 "How square the core block's boundary is.\n"
                 "0 is a scaled copy of the rim, which puts a straight angle at each of\n"
                 "the four core corners — the very defect meshing the disk as one patch\n"
                 "has. 1 is the straight chords between them, which makes the ring 1.6x\n"
                 "deeper at the middle of a side than at its ends.");
        d.integer("ring rows", disks_, &DiskSettings::ringDepth, 0, 64,
                  "Rows of elements between the rim and the core.\n"
                  "Auto takes it from the rim spacing, so a ring element is about as\n"
                  "deep as it is wide.",
                  "auto");
        d.integer("template smoothing sweeps", disks_, &DiskSettings::smoothing, 0, 5000,
                  "Laplacian sweeps over the nodes the template placed, the rim held.\n"
                  "A move is taken only where it does not lower the worst scaled\n"
                  "Jacobian around the node, so this cannot fold an element.\n"
                  "Unlike Stage 10's smoothing, which only a folded block gets, it is\n"
                  "what takes the transfinite start to the O-grid picture.");
    }
    return d.ask();
}

} // namespace viewer
