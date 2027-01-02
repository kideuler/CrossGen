#include "viewer/Results.hxx"

#include <QDir>
#include <QFileInfo>
#include <QHeaderView>
#include <QLabel>
#include <QStackedLayout>
#include <QTableWidget>

#include <algorithm>
#include <cmath>
#include <functional>

#include "mesh/BlockDecomposition.hxx"
#include "mesh/QuadMesh.hxx"
#include "viewer/Mode.hxx"

namespace viewer {

// ── grading ──────────────────────────────────────────────────────────────────

const FeatureFrame &Grader::frameOf(const std::shared_ptr<Mesh> &mesh) {
    for (const Frame &f : frames_)
        if (f.mesh == mesh) return *f.frame;
    frames_.push_back({mesh, std::make_unique<FeatureFrame>(*mesh)});
    return *frames_.back().frame;
}

bool Grader::grade(const Mode &mode, const std::shared_ptr<Mesh> &model, Result &r) {
    const BlockDecomposition *blocks = mode.decomposition();
    if (blocks && blocks->blocks.empty()) blocks = nullptr;
    if (!blocks && !mode.hasQuadMesh()) return false;

    const std::shared_ptr<Mesh> &laidOut = mode.mesh();
    frames_.erase(std::remove_if(frames_.begin(), frames_.end(),
                                 [&](const Frame &f) { return f.mesh != model && f.mesh != laidOut; }),
                  frames_.end());
    if (blocks) {
        r.blocks     = static_cast<int>(blocks->blocks.size());
        r.regularity = blocks->regularity(BoundaryFeatures(*laidOut));
        r.alignment  = blocks->alignmentQuality(frameOf(laidOut));
        r.angles     = blocks->angleQuality();
        r.chords     = blocks->chordQuality();
    }
    if (mode.hasQuadMesh()) {
        mesh::QuadMesh m = mode.quadMesh();
        m.computeQuality();
        r.quads         = m.quality.quads;
        r.inverted      = m.quality.invertedQuads;
        r.worstJacobian = m.quality.minScaledJacobian;
        r.meanJacobian  = m.quality.meanScaledJacobian;
        r.quadAlignment = m.alignmentQuality(frameOf(model));
    }
    return true;
}

// ── the table ────────────────────────────────────────────────────────────────

namespace {

struct Column {
    const char *name;       // in the table
    const char *field;      // in a file
    QString tip;
    // What it shows, or empty where the run has nothing there yet.
    std::function<QString(const Result &)> show;
    // The number itself, for the columns where higher is better.
    std::function<double(const Result &)> score{};
    // Whether the best on a model is pointed out.
    bool ranks = true;
};

QString number(double v, int decimals) { return std::isnan(v) ? QString() : QString::number(v, 'f', decimals); }
QString count(int n) { return n < 0 ? QString() : QString::number(n); }

Column quality(const char *name, const char *field, const QString &tip, double Result::*value, bool ranks = true) {
    return {name, field, tip, [value](const Result &r) { return number(r.*value, 3); },
            [value](const Result &r) { return r.*value; }, ranks};
}

const std::vector<Column> &columns() {
    const QString covering = ResultsPanel::tr("\nEmpty where the blocks leave part of the model out.");
    static const std::vector<Column> all = {
        {"Model", "model", {}, [](const Result &r) { return QString::fromStdString(r.model); }},
        {"h", "h", ResultsPanel::tr("The size the model was meshed at, before any method."),
         [](const Result &r) { return r.h > 0.0 ? QString::number(r.h) : QString(); }},
        {"Method", "method", {}, [](const Result &r) { return QString::fromStdString(r.method); }},
        {"Up to", "stage", ResultsPanel::tr("The last stage the run has reached."),
         [](const Result &r) { return QString::fromStdString(r.stage); }},
        {"Time, s", "seconds", ResultsPanel::tr("What the stages took to compute."),
         [](const Result &r) { return number(r.seconds, 2); }},
        {"Blocks", "blocks", {}, [](const Result &r) { return count(r.blocks); }},
        quality("Regularity", "regularity",
                ResultsPanel::tr("How few irregular vertices the blocks have, against the fewest the model allows:\n"
                                 "1 is as regular as it can be.") + covering,
                &Result::regularity),
        quality("Alignment", "alignment",
                ResultsPanel::tr("How closely the blocks' grids run along or across the walls and interfaces:\n"
                                 "1 everywhere, 0.5 for a grid at a random angle.") + covering,
                &Result::alignment),
        // Not ranked: the smoother moves it, so it says how finished the method
        // left its blocks and not which are the better ones
        // (BlockDecomposition::angleQuality()).
        quality("Angles", "angles",
                ResultsPanel::tr("How evenly the blocks at a vertex share the angle there. Smoothing changes\n"
                                 "this one, so it says how finished the blocks are, not how good.") + covering,
                &Result::angles, false),
        quality("Chords", "chords",
                ResultsPanel::tr("How equal the sides are that have to take the same number of elements:\n"
                                 "0.5 where the longest is typically twice the shortest.") + covering,
                &Result::chords),
        {"Quads", "quads", {}, [](const Result &r) { return count(r.quads); }},
        {"Inverted", "inverted", ResultsPanel::tr("Quads that are folded over at a corner."),
         [](const Result &r) { return r.quads < 0 ? QString() : QString::number(r.inverted); }},
        quality("Worst SJ", "min_scaled_jacobian",
                ResultsPanel::tr("The worst scaled Jacobian at any corner of any quad. 1 is a right angle's."),
                &Result::worstJacobian),
        quality("Mean SJ", "mean_scaled_jacobian",
                ResultsPanel::tr("The mean over the quads of the worst scaled Jacobian in each."), &Result::meanJacobian),
        quality("Quad align.", "quad_alignment", ResultsPanel::tr("The alignment of the quads themselves, as the blocks' is measured."),
                &Result::quadAlignment),
    };
    return all;
}

// Whether no other run on the same mesh scored higher, and some run scored
// lower: a column of equal numbers has no winner.
bool best(const std::vector<Result> &all, const Result &r, const Column &c) {
    if (!c.score || !c.ranks) return false;
    const double mine = c.score(r);
    if (std::isnan(mine)) return false;
    bool beaten = false, beats = false;
    for (const Result &o : all) {
        if (o.path != r.path || o.h != r.h || std::isnan(c.score(o))) continue;
        beaten |= c.score(o) > mine + 5e-4;
        beats  |= c.score(o) < mine - 5e-4;
    }
    return beats && !beaten;
}

// As folder and file where another model has the same name: the corpus has a
// geom002 in singlemat and one in multimat, and each as a STEP and as an OBJ.
std::vector<Result> toldApart(std::vector<Result> all) {
    std::vector<std::string> names;
    for (const Result &r : all) {
        const bool shared = std::any_of(all.begin(), all.end(),
                                        [&r](const Result &o) { return o.model == r.model && o.path != r.path; });
        const QFileInfo file(QString::fromStdString(r.path));
        names.push_back(shared ? (file.dir().dirName() + QLatin1Char('/') + file.fileName()).toStdString() : r.model);
    }
    for (size_t i = 0; i < all.size(); ++i) all[i].model = names[i];
    return all;
}

} // namespace

ResultsPanel::ResultsPanel(QWidget *parent) : QWidget(parent) {
    table_ = new QTableWidget(0, static_cast<int>(columns().size()), this);
    table_->setObjectName(QStringLiteral("results"));
    table_->setEditTriggers(QAbstractItemView::NoEditTriggers);
    table_->setSelectionMode(QAbstractItemView::NoSelection);
    table_->setFocusPolicy(Qt::NoFocus);
    table_->setShowGrid(false);
    table_->setWordWrap(false);
    table_->setFrameShape(QFrame::NoFrame);
    table_->verticalHeader()->hide();
    table_->verticalHeader()->setDefaultSectionSize(24);
    table_->horizontalHeader()->setHighlightSections(false);
    table_->horizontalHeader()->setSectionResizeMode(QHeaderView::ResizeToContents);
    table_->setHorizontalScrollMode(QAbstractItemView::ScrollPerPixel);
    for (int c = 0; c < table_->columnCount(); ++c) {
        auto *head = new QTableWidgetItem(tr(columns()[c].name));
        head->setToolTip(columns()[c].tip);
        head->setTextAlignment((c == 0 || c == 2 || c == 3 ? Qt::AlignLeft : Qt::AlignRight) | Qt::AlignVCenter);
        table_->setHorizontalHeaderItem(c, head);
    }
    auto *nothing = new QLabel(tr("The blocks and quads of every method you run are graded here, a row for each run."), this);
    nothing->setObjectName(QStringLiteral("hint"));
    nothing->setAlignment(Qt::AlignCenter);
    nothing->setWordWrap(true);
    auto *pages = new QStackedLayout(this);
    pages->addWidget(nothing);
    pages->addWidget(table_);
}

void ResultsPanel::setResults(const std::vector<Result> &all) {
    const std::vector<Result> results = toldApart(all);
    table_->setRowCount(static_cast<int>(results.size()));
    for (int row = 0; row < table_->rowCount(); ++row) {
        const Result &r = results[row];
        for (int c = 0; c < table_->columnCount(); ++c) {
            const Column &column = columns()[c];
            auto *item = new QTableWidgetItem(column.show(r));
            item->setTextAlignment(Qt::Alignment(table_->horizontalHeaderItem(c)->textAlignment()));
            if (best(results, r, column)) {
                QFont bold = table_->font();
                bold.setBold(true);
                item->setFont(bold);
                item->setToolTip(tr("The best on this model"));
            }
            table_->setItem(row, c, item);
        }
    }
    static_cast<QStackedLayout *>(layout())->setCurrentIndex(results.empty() ? 0 : 1);
    if (!results.empty()) table_->scrollToBottom();
}

QString ResultsPanel::text(const std::vector<Result> &all, QChar separator) {
    const std::vector<Result> results = toldApart(all);
    QStringList lines, cells;
    for (const Column &c : columns()) cells << QLatin1String(c.field);
    lines << cells.join(separator);
    for (const Result &r : results) {
        cells.clear();
        for (const Column &c : columns()) {
            QString cell = c.score ? number(c.score(r), 6) : c.show(r);
            if (cell.contains(separator) || cell.contains(QLatin1Char('"')))
                cell = QLatin1Char('"') + cell.replace(QLatin1Char('"'), QLatin1String("\"\"")) + QLatin1Char('"');
            cells << cell;
        }
        lines << cells.join(separator);
    }
    return lines.join(QLatin1Char('\n')) + QLatin1Char('\n');
}

} // namespace viewer
