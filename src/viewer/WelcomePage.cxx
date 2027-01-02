#include "viewer/WelcomePage.hxx"

#include "viewer/Theme.hxx"

#include <QFileInfo>
#include <QHBoxLayout>
#include <QHelpEvent>
#include <QLabel>
#include <QMouseEvent>
#include <QPainter>
#include <QPushButton>
#include <QScrollArea>
#include <QToolTip>
#include <QVBoxLayout>

#include <algorithm>
#include <cmath>
#include <exception>

namespace viewer {

namespace {

constexpr double kCard = 128.0, kName = 24.0, kGap = 12.0;

int perRow(int width) { return std::max(1, static_cast<int>((width + kGap) / (kCard + kGap))); }

Outline readOutline(const QString &file) {
    Outline out;
    try {
        Model m = Model::read(file.toStdString());
        if (m.mesh) {
            // An OBJ has no curves: the edges with one triangle on them, and
            // those with two materials.
            for (size_t t = 0; t < m.mesh->triangles.size(); ++t) {
                for (int k = 0; k < 3; ++k) {
                    const int other = m.mesh->triangleAdjacency[t][k];
                    const bool wall = other < 0;
                    if (!wall && (other < static_cast<int>(t) || m.mesh->triangleMatId[other] == m.mesh->triangleMatId[t]))
                        continue;
                    DomainCurve c;
                    // Edge k is the one across from vertex k.
                    c.points = {m.mesh->vertices[m.mesh->triangles[t][(k + 1) % 3]],
                                m.mesh->vertices[m.mesh->triangles[t][(k + 2) % 3]]};
                    c.otherMaterial = wall ? 0 : 1;
                    m.curves.push_back(std::move(c));
                }
            }
        }
        const Bounds &b = m.bounds;
        const double size = std::max({b.maxx - b.minx, b.maxy - b.miny, 1e-12});
        const double cx = 0.5 * (b.minx + b.maxx), cy = 0.5 * (b.miny + b.maxy);
        for (const DomainCurve &c : m.curves) {
            QPolygonF line;
            for (const Point &p : c.points) line << QPointF(0.5 + (p[0] - cx) / size, 0.5 - (p[1] - cy) / size);
            (c.otherMaterial ? out.interfaces : out.boundary).push_back(std::move(line));
        }
    } catch (const std::exception &) {
        out.failed = true;
    }
    return out;
}

} // namespace

// ── ModelGrid ────────────────────────────────────────────────────────────────

ModelGrid::ModelGrid(QHash<QString, std::shared_ptr<Outline>> &outlines, QWidget *parent)
    : QWidget(parent), outlines_(outlines) {
    setMouseTracking(true);
    QSizePolicy policy(QSizePolicy::Expanding, QSizePolicy::Minimum);
    policy.setHeightForWidth(true);
    setSizePolicy(policy);
}

void ModelGrid::setFiles(const QStringList &files) {
    files_ = files;
    hover_ = -1;
    updateGeometry();
    update();
}

int ModelGrid::heightForWidth(int w) const {
    const int rows = (static_cast<int>(files_.size()) + perRow(w) - 1) / perRow(w);
    return static_cast<int>(rows * (kCard + kName + kGap));
}

QRectF ModelGrid::cardAt(int i) const {
    const int n = perRow(width());
    return {(i % n) * (kCard + kGap) + 1.0, (i / n) * (kCard + kName + kGap) + 1.0, kCard - 2.0, kCard + kName - 2.0};
}

int ModelGrid::indexAt(const QPointF &p) const {
    for (int i = 0; i < files_.size(); ++i)
        if (cardAt(i).contains(p)) return i;
    return -1;
}

void ModelGrid::paintEvent(QPaintEvent *event) {
    const theme::Colours &c = theme::colours();
    QPainter p(this);
    p.setRenderHint(QPainter::Antialiasing);
    QFont f = font();
    f.setPixelSize(11);
    p.setFont(f);
    for (int i = 0; i < files_.size(); ++i) {
        const QRectF card = cardAt(i);
        if (!card.intersects(event->rect())) continue;
        p.setPen(QPen(i == hover_ ? c.accent : c.border, i == hover_ ? 1.6 : 1.0));
        p.setBrush(c.panel);
        p.drawRoundedRect(card, 8.0, 8.0);

        const QRectF picture = card.adjusted(14.0, 14.0, -14.0, -kName - 10.0);
        const auto it = outlines_.constFind(files_[i]);
        if (it != outlines_.constEnd()) {
            p.save();
            p.translate(picture.topLeft());
            p.scale(picture.width(), picture.height());
            auto draw = [&](const std::vector<QPolygonF> &lines, const QColor &colour, double w) {
                QPen pen(colour, w, Qt::SolidLine, Qt::RoundCap, Qt::RoundJoin);
                pen.setCosmetic(true);
                p.setPen(pen);
                for (const QPolygonF &line : lines) p.drawPolyline(line);
            };
            draw((*it)->interfaces, c.accent, 1.1);
            draw((*it)->boundary, c.text, 1.3);
            p.restore();
            if ((*it)->failed) {
                p.setPen(c.fail);
                p.drawText(picture, Qt::AlignCenter, tr("cannot be read"));
            }
        }
        p.setPen(i == hover_ ? c.text : c.muted);
        const QRectF name(card.left() + 8.0, card.bottom() - kName, card.width() - 16.0, kName - 4.0);
        p.drawText(name, Qt::AlignCenter,
                   QFontMetricsF(f).elidedText(QFileInfo(files_[i]).completeBaseName(), Qt::ElideMiddle, name.width()));
    }
}

void ModelGrid::mouseMoveEvent(QMouseEvent *event) {
    const int i = indexAt(event->position());
    if (i == hover_) return;
    hover_ = i;
    if (i >= 0) setCursor(Qt::PointingHandCursor);
    else unsetCursor();
    update();
}

void ModelGrid::mouseReleaseEvent(QMouseEvent *event) {
    const int i = indexAt(event->position());
    if (event->button() == Qt::LeftButton && i >= 0) emit chosen(files_[i]);
}

void ModelGrid::leaveEvent(QEvent *) {
    hover_ = -1;
    update();
}

bool ModelGrid::event(QEvent *event) {
    if (event->type() == QEvent::ToolTip) {
        auto *help = static_cast<QHelpEvent *>(event);
        const int i = indexAt(help->pos());
        if (i >= 0) QToolTip::showText(help->globalPos(), files_[i], this);
        else QToolTip::hideText();
        return true;
    }
    return QWidget::event(event);
}

// ── WelcomePage ──────────────────────────────────────────────────────────────

WelcomePage::WelcomePage(Session &session, QWidget *parent) : QWidget(parent), session_(session) {
    setObjectName(QStringLiteral("welcome"));
    setAttribute(Qt::WA_StyledBackground);

    auto *content = new QWidget;
    content->setObjectName(QStringLiteral("welcome"));
    groups_ = new QVBoxLayout(content);
    groups_->setContentsMargins(48, 40, 48, 32);
    groups_->setSpacing(10);

    auto *head = new QHBoxLayout;
    head->setSpacing(22);
    head->addWidget(mark_ = new QLabel(content), 0, Qt::AlignTop);
    mark_->setPixmap(theme::appPixmap(92, devicePixelRatioF()));
    auto *words = new QVBoxLayout;
    words->setSpacing(4);
    auto *title = new QLabel(QStringLiteral("CrossGen"), content);
    title->setObjectName(QStringLiteral("welcomeTitle"));
    auto *line = new QLabel(tr("Cross fields, block decompositions and quad meshes of planar multi-material models"), content);
    line->setObjectName(QStringLiteral("welcomeLine"));
    line->setWordWrap(true);
    words->addWidget(title);
    words->addWidget(line);
    auto *row = new QHBoxLayout;
    auto *open = new QPushButton(tr("Open a Model…"), content);
    open->setObjectName(QStringLiteral("primary"));
    connect(open, &QPushButton::clicked, this, &WelcomePage::openRequested);
    auto *drop = new QLabel(tr("or drop a STEP or OBJ file on the window"), content);
    drop->setObjectName(QStringLiteral("hint"));
    row->addWidget(open);
    row->addSpacing(8);
    row->addWidget(drop);
    row->addStretch(1);
    words->addSpacing(8);
    words->addLayout(row);
    head->addLayout(words, 1);
    groups_->addLayout(head);
    groups_->addSpacing(18);

    recent_ = addGroup(tr("RECENT"), {});
    recentTitle_ = qobject_cast<QLabel *>(groups_->itemAt(groups_->count() - 2)->widget());

    auto *scroll = new QScrollArea(this);
    scroll->setObjectName(QStringLiteral("welcomeScroll"));
    scroll->setFrameShape(QFrame::NoFrame);
    scroll->setWidgetResizable(true);
    scroll->setHorizontalScrollBarPolicy(Qt::ScrollBarAlwaysOff);
    scroll->setWidget(content);
    auto *outer = new QVBoxLayout(this);
    outer->setContentsMargins(0, 0, 0, 0);
    outer->addWidget(scroll);
    setRecent({});
}

ModelGrid *WelcomePage::addGroup(const QString &title, const QStringList &files) {
    auto *heading = new QLabel(title, this);
    heading->setObjectName(QStringLiteral("panelHeading"));
    auto *grid = new ModelGrid(outlines_, this);
    grid->setFiles(files);
    connect(grid, &ModelGrid::chosen, this, &WelcomePage::fileRequested);
    groups_->addWidget(heading);
    groups_->addWidget(grid);
    grids_.push_back(grid);
    return grid;
}

void WelcomePage::setRecent(const QStringList &files) {
    recent_->setFiles(files);
    recent_->setVisible(!files.isEmpty());
    recentTitle_->setVisible(!files.isEmpty());
    readNext();
}

void WelcomePage::setExamples(const std::vector<std::pair<QString, QStringList>> &groups) {
    for (const auto &[name, files] : groups) addGroup(tr("EXAMPLES, %1").arg(name.toUpper()), files);
    groups_->addStretch(1);
    readNext();
}

void WelcomePage::showEvent(QShowEvent *event) {
    QWidget::showEvent(event);
    readNext();
}

void WelcomePage::changeEvent(QEvent *event) {
    QWidget::changeEvent(event);
#if QT_VERSION >= QT_VERSION_CHECK(6, 6, 0)
    if (event->type() == QEvent::DevicePixelRatioChange) mark_->setPixmap(theme::appPixmap(92, devicePixelRatioF()));
#endif
}

void WelcomePage::readNext() {
    if (reading_ || !isVisible()) return;
    for (const ModelGrid *grid : grids_) {
        for (const QString &file : grid->files()) {
            // Read again once the file is another.
            const QDateTime written = QFileInfo(file).lastModified();
            if (const auto it = outlines_.constFind(file); it != outlines_.constEnd() && (*it)->written == written) continue;
            auto outline = std::make_shared<Outline>();
            reading_ = true;
            session_.aside([file, outline] { *outline = readOutline(file); },
                                [this, file, outline, written] {
                                    reading_ = false;
                                    outline->written = written;
                                    outlines_.insert(file, outline);
                                    for (ModelGrid *g : grids_) g->update();
                                    readNext();
                                });
            return;
        }
    }
}

} // namespace viewer
