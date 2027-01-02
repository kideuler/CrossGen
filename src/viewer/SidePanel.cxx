#include "viewer/SidePanel.hxx"

#include "viewer/Theme.hxx"

#include <QHelpEvent>
#include <QKeySequence>
#include <QLabel>
#include <QLocale>
#include <QMouseEvent>
#include <QPainter>
#include <QPainterPath>
#include <QScrollArea>
#include <QStyleOptionButton>
#include <QStylePainter>
#include <QToolTip>
#include <QVBoxLayout>

#include <algorithm>
#include <set>

namespace viewer {

namespace {

QLabel *label(const char *name, QWidget *parent) {
    auto *l = new QLabel(parent);
    l->setObjectName(QLatin1String(name));
    l->setWordWrap(true);
    l->setTextFormat(Qt::PlainText);
    return l;
}

QWidget *rule(QWidget *parent) {
    auto *line = new QFrame(parent);
    line->setObjectName(QStringLiteral("rule"));
    return line;
}

// A file's name can be one long word to a label, which then makes the panel as
// wide as that: with places to break it at, which do not show.
QString breakable(const QString &name) {
    QString out;
    int run = 0;
    for (qsizetype i = 0; i < name.size(); ++i) {
        out += name[i];
        ++run;
        const bool whole = i + 1 == name.size() || !(name[i + 1].isMark() || name[i + 1].isLowSurrogate());
        if (!whole || !(run >= 12 || name[i] == QLatin1Char('_') || name[i] == QLatin1Char('-'))) continue;
        out += QChar(0x200B);
        run = 0;
    }
    return out;
}

QString grouped(size_t n) { return QLocale(QLocale::English).toString(static_cast<qulonglong>(n)); }

// The stages' names are written as the log has them, in the middle of a line. One
// that begins with a symbol keeps it: TORSION's psi_0 is not its Psi.
QString capitalised(const std::string &name) {
    QString s = QString::fromStdString(name);
    if (!s.isEmpty() && !s.section(QLatin1Char(' '), 0, 0).contains(QLatin1Char('_'))) s[0] = s[0].toUpper();
    return s;
}

// A name in so much room. The sections it ends with in brackets are left out
// before any of the name is cut; the tooltip has them.
QString fitted(QString name, const QFontMetricsF &fm, double room) {
    if (fm.horizontalAdvance(name) > room) {
        const qsizetype open = name.lastIndexOf(QLatin1String(" ("));
        const qsizetype close = name.indexOf(QLatin1Char(')'), open + 1);
        if (open > 0 && close > open) name.remove(open, close + 1 - open);
    }
    return fm.elidedText(name, Qt::ElideRight, room);
}

QString seconds(double s) {
    if (s < 0.01) return {};
    return s < 10.0 ? QStringLiteral("%1 s").arg(s, 0, 'f', 2) : QStringLiteral("%1 s").arg(s, 0, 'f', s < 100.0 ? 1 : 0);
}

} // namespace

// ── RowList ──────────────────────────────────────────────────────────────────

RowList::RowList(QWidget *parent) : QWidget(parent) {
    setMouseTracking(true);
    setSizePolicy(QSizePolicy::Expanding, QSizePolicy::Fixed);
}

void RowList::setRows(std::vector<Row> rows, bool joined) {
    rows_   = std::move(rows);
    joined_ = joined;
    double h = 0.0;
    for (const Row &r : rows_) h += heightOf(r);
    setFixedHeight(static_cast<int>(h));
    update();
}

void RowList::setRunning() {
    for (Row &r : rows_)
        if (r.current) r.mark = Row::Mark::Running;
    update();
}

int RowList::rowAt(double y) const {
    for (size_t i = 0; i < rows_.size(); ++i) {
        if (y >= 0.0 && y < heightOf(rows_[i])) return static_cast<int>(i);
        y -= heightOf(rows_[i]);
    }
    return -1;
}

void RowList::paintEvent(QPaintEvent *) {
    const theme::Colours &c = theme::colours();
    QPainter p(this);
    p.setRenderHint(QPainter::Antialiasing);

    QFont title = font(), small = font(), bold = font();
    title.setPixelSize(13);
    bold.setPixelSize(13);
    bold.setWeight(QFont::DemiBold);
    small.setPixelSize(11);

    double y = 0.0;
    for (size_t i = 0; i < rows_.size(); ++i) {
        const Row &r = rows_[i];
        const double h = heightOf(r);
        const QRectF row(0.0, y, width(), h);
        const QPointF centre(21.0, r.detail.isEmpty() ? y + 0.5 * h : y + 16.5);

        if ((static_cast<int>(i) == hover_ && r.enabled) || r.current) {
            p.setPen(Qt::NoPen);
            p.setBrush(c.hover);
            p.drawRoundedRect(row.adjusted(2.0, 1.0, -2.0, -1.0), 6.0, 6.0);
        }
        if (joined_ && i + 1 < rows_.size()) {
            p.setPen(QPen(r.mark == Row::Mark::Done && !r.current ? c.accent : c.border, 1.6));
            p.drawLine(centre + QPointF(0.0, 11.0), QPointF(centre.x(), y + h + 4.5));
        }

        // The mark: a key's cap, or a stage's number in a ring that is filled
        // once the stage has been reached.
        p.setFont(small);
        if (r.mark == Row::Mark::Key) {
            const QRectF cap(centre.x() - 10.0, centre.y() - 10.0, 20.0, 20.0);
            p.setPen(QPen(c.border, 1.0));
            p.setBrush(c.window);
            p.drawRoundedRect(cap, 5.0, 5.0);
            p.setPen(r.enabled ? c.text : c.muted);
            p.drawText(cap, Qt::AlignCenter, r.badge);
        } else {
            const QRectF ring(centre.x() - 9.0, centre.y() - 9.0, 18.0, 18.0);
            const QColor tone = r.mark == Row::Mark::Refused ? c.fail : c.accent;
            p.setPen(QPen(r.mark == Row::Mark::Ahead ? c.border : tone, 1.5));
            p.setBrush(r.current ? tone : c.panel);
            p.drawEllipse(ring);
            if (r.mark == Row::Mark::Running) {
                p.setPen(Qt::NoPen);
                p.setBrush(c.onAccent);
                for (const double dx : {-4.0, 0.0, 4.0}) p.drawEllipse(centre + QPointF(dx, 0.0), 1.3, 1.3);
            } else if (r.mark == Row::Mark::Refused) {
                p.setFont(bold);
                p.setPen(r.current ? c.onAccent : tone);
                p.drawText(ring, Qt::AlignCenter, QStringLiteral("!"));
            } else if (r.mark == Row::Mark::Done && !r.current) {
                p.setPen(QPen(c.accent, 1.8, Qt::SolidLine, Qt::RoundCap, Qt::RoundJoin));
                p.drawPolyline(QPolygonF{centre + QPointF(-3.6, 0.2), centre + QPointF(-1.0, 2.9), centre + QPointF(3.8, -2.7)});
            } else {
                p.setPen(r.current ? c.onAccent : c.muted);
                p.drawText(ring, Qt::AlignCenter, r.badge);
            }
        }

        const double left = 41.0;
        double right = width() - 10.0;
        if (!r.aside.isEmpty()) {
            p.setFont(small);
            p.setPen(c.muted);
            p.drawText(QRectF(left, centre.y() - 10.0, right - left, 20.0), Qt::AlignRight | Qt::AlignVCenter, r.aside);
            right -= QFontMetricsF(small).horizontalAdvance(r.aside) + 8.0;
        }
        p.setFont(r.current || r.mark == Row::Mark::Key ? bold : title);
        p.setPen(r.enabled ? c.text : c.muted);
        const QFontMetricsF fm(p.font());
        p.drawText(QRectF(left, centre.y() - 10.0, right - left, 20.0), Qt::AlignLeft | Qt::AlignVCenter,
                   fitted(r.title, fm, right - left));
        if (!r.detail.isEmpty()) {
            p.setFont(small);
            p.setPen(c.muted);
            p.drawText(QRectF(left, centre.y() + 8.0, right - left, 16.0), Qt::AlignLeft | Qt::AlignVCenter,
                       QFontMetricsF(small).elidedText(r.detail, Qt::ElideRight, right - left));
        }
        y += h;
    }
}

void RowList::mouseMoveEvent(QMouseEvent *event) {
    const int row = rowAt(event->position().y());
    if (row == hover_) return;
    hover_ = row;
    if (row >= 0 && rows_[row].enabled) setCursor(Qt::PointingHandCursor);
    else unsetCursor();
    update();
}

void RowList::mouseReleaseEvent(QMouseEvent *event) {
    const int row = rowAt(event->position().y());
    if (event->button() == Qt::LeftButton && rect().contains(event->position().toPoint()) && row >= 0 && rows_[row].enabled)
        emit chosen(row);
}

void RowList::leaveEvent(QEvent *) {
    hover_ = -1;
    update();
}

bool RowList::event(QEvent *event) {
    if (event->type() == QEvent::ToolTip) {
        auto *help = static_cast<QHelpEvent *>(event);
        const int row = rowAt(help->pos().y());
        if (row >= 0 && !rows_[row].tip.isEmpty()) QToolTip::showText(help->globalPos(), rows_[row].tip, this);
        else QToolTip::hideText();
        return true;
    }
    return QWidget::event(event);
}

// ── KeyButton ────────────────────────────────────────────────────────────────

KeyButton::KeyButton(const QString &text, const QString &key, QWidget *parent) : QPushButton(text, parent), key_(key) {
    setFocusPolicy(Qt::NoFocus);     // the letters are the window's, not the last button's
}

void KeyButton::setKey(const QString &key) {
    key_ = key;
    update();
}

void KeyButton::paintEvent(QPaintEvent *) {
    const theme::Colours &c = theme::colours();
    QStylePainter p(this);
    QStyleOptionButton o;
    initStyleOption(&o);
    p.drawControl(QStyle::CE_PushButtonBevel, o);
    p.setRenderHint(QPainter::Antialiasing);

    // The style would centre the text under the key and push the panel wide for
    // a long one; here it makes room, and is cut where there is none.
    const bool filled = objectName() == QLatin1String("primary"), quiet = objectName() == QLatin1String("quiet");
    QColor ink = !isEnabled() ? c.muted : filled ? c.onAccent : c.text;
    if (!isEnabled()) ink.setAlpha(130);

    QRectF room = QRectF(rect()).adjusted(quiet ? 7.0 : 10.0, 0.0, -8.0, 0.0);
    if (!key_.isEmpty()) {
        QFont small = font();
        small.setPixelSize(10);
        small.setBold(false);
        const double w = std::max(17.0, QFontMetricsF(small).horizontalAdvance(key_) + 9.0);
        const QRectF cap(room.right() - w, 0.5 * (height() - 17.0), w, 17.0);
        QColor faint = filled && isEnabled() ? c.onAccent : c.muted;
        faint.setAlpha(!isEnabled() ? 110 : filled ? 190 : 255);
        p.setFont(small);
        p.setPen(faint);
        p.drawText(cap, Qt::AlignCenter, key_);
        faint.setAlpha(faint.alpha() * 2 / 5);
        p.setPen(QPen(faint, 1.0));
        p.setBrush(Qt::NoBrush);
        p.drawRoundedRect(cap, 4.0, 4.0);
        room.setRight(cap.left() - 6.0);
    }
    if (!icon().isNull()) {
        const QRect at(static_cast<int>(room.left()), (height() - 20) / 2, 20, 20);
        icon().paint(&p, at, Qt::AlignCenter, isEnabled() ? QIcon::Normal : QIcon::Disabled,
                     isChecked() ? QIcon::On : QIcon::Off);
        room.setLeft(at.right() + 8.0);
    }
    QFont f = font();
    if (filled) f.setWeight(QFont::DemiBold);
    p.setFont(f);
    p.setPen(ink);
    const QFontMetricsF fm(f);
    const QString t = fitted(text(), fm, room.width());
    // On the middle of the button where that leaves the key alone.
    const double w = fm.horizontalAdvance(t), middle = 0.5 * (width() - w);
    const double x = quiet ? room.left() : std::clamp(middle, room.left(), std::max(room.left(), room.right() - w));
    p.drawText(QRectF(x, 0.0, w + 2.0, height()), Qt::AlignLeft | Qt::AlignVCenter, t);
}

// ── SidePanel ────────────────────────────────────────────────────────────────

SidePanel::SidePanel(Session &session, QWidget *parent) : QWidget(parent), session_(session) {
    setObjectName(QStringLiteral("sidePanel"));
    setAttribute(Qt::WA_StyledBackground);
    setMinimumWidth(250);

    auto *content = new QWidget;
    content->setObjectName(QStringLiteral("sideContent"));
    auto *column = new QVBoxLayout(content);
    column->setContentsMargins(12, 14, 12, 14);
    column->setSpacing(6);

    // ── the model ──
    auto *modelHeading = label("panelHeading", content);
    modelHeading->setText(tr("MODEL"));
    column->addWidget(modelHeading);
    column->addWidget(modelName_ = label("modelName", content));
    column->addWidget(modelFacts_ = label("modelFacts", content));
    column->addSpacing(2);
    column->addWidget(mesh_ = new KeyButton(QString(), QStringLiteral("C"), content));
    connect(mesh_, &QPushButton::clicked, this, &SidePanel::meshRequested);
    column->addSpacing(8);
    column->addWidget(rule(content));
    column->addSpacing(8);

    // ── the methods, while none is running ──
    methods_ = new QWidget(content);
    auto *choose = new QVBoxLayout(methods_);
    choose->setContentsMargins(0, 0, 0, 0);
    auto *methodsHeading = label("panelHeading", methods_);
    methodsHeading->setText(tr("METHOD"));
    choose->addWidget(methodsHeading);
    choose->addWidget(methodsHint_ = label("hint", methods_));
    choose->addWidget(methodList_ = new RowList(methods_));
    connect(methodList_, &RowList::chosen, this, [this](int i) { emit methodRequested(modes()[i]); });
    column->addWidget(methods_);

    // ── the one that is ──
    running_ = new QWidget(content);
    auto *run = new QVBoxLayout(running_);
    run->setContentsMargins(0, 0, 0, 0);
    auto *runHeading = label("panelHeading", running_);
    runHeading->setText(tr("METHOD"));
    run->addWidget(runHeading);
    run->addWidget(methodName_ = label("methodName", running_));
    run->addWidget(methodFacts_ = label("methodFacts", running_));
    run->addSpacing(4);
    run->addWidget(stageList_ = new RowList(running_));
    connect(stageList_, &RowList::chosen, this, [this](int i) { session_.showStage(i + 1); });
    run->addSpacing(8);
    run->addWidget(next_ = new KeyButton(QString(), QStringLiteral("C"), running_));
    next_->setObjectName(QStringLiteral("primary"));
    connect(next_, &QPushButton::clicked, &session_, &Session::next);
    auto *pair = new QHBoxLayout;
    pair->addWidget(toEnd_ = new KeyButton(tr("Run All"), QKeySequence(Qt::SHIFT | Qt::Key_C).toString(QKeySequence::NativeText), running_), 1);
    pair->addWidget(restart_ = new KeyButton(tr("Restart"), QStringLiteral("R"), running_), 1);
    connect(toEnd_, &QPushButton::clicked, this, [this] { session_.runningToEnd() ? session_.stopRunning() : session_.runToEnd(); });
    connect(restart_, &QPushButton::clicked, &session_, &Session::restart);
    restart_->setToolTip(tr("Back to the model. The dialogs keep their settings."));
    run->addLayout(pair);
    // Last, as there are more of them at some stages than at others, and what is
    // over them should stay where it is.
    actions_ = new QWidget(running_);
    actionRows_ = new QVBoxLayout(actions_);
    actionRows_->setContentsMargins(0, 4, 0, 4);
    actionRows_->setSpacing(1);
    run->addWidget(actions_);
    column->addWidget(running_);
    column->addStretch(1);

    auto *scroll = new QScrollArea(this);
    scroll->setObjectName(QStringLiteral("sideScroll"));
    scroll->setWidgetResizable(true);
    scroll->setHorizontalScrollBarPolicy(Qt::ScrollBarAlwaysOff);
    scroll->setWidget(content);
    auto *outer = new QVBoxLayout(this);
    outer->setContentsMargins(0, 0, 0, 0);
    outer->addWidget(scroll);

    connect(&session_, &Session::changed, this, &SidePanel::refresh);
    connect(&session_, &Session::busyChanged, this, [this] {
        session_.busyForLong() ? showBusy() : refresh();
    });
    refresh();
}

void SidePanel::changeEvent(QEvent *event) {
    QWidget::changeEvent(event);
    if (event->type() != QEvent::PaletteChange || !stageList_) return;
    actionsShown_.clear();       // their icons are in the old theme's colours
    QMetaObject::invokeMethod(this, &SidePanel::refresh, Qt::QueuedConnection);
}

void SidePanel::refresh() {
    if (session_.busy()) return;
    fillModel();
    const bool open = session_.model().open(), running = session_.mode() != nullptr;
    methods_->setVisible(open && !running);
    running_->setVisible(running);
    if (running) fillStages();
    else if (open) fillMethods();
}

void SidePanel::showBusy() {
    mesh_->setEnabled(false);
    for (QPushButton *b : running_->findChildren<QPushButton *>()) b->setEnabled(b == toEnd_ && session_.runningToEnd());
    showRunAll();
    if (session_.computing()) stageList_->setRunning();
}

void SidePanel::showRunAll() {
    const bool all = session_.runningToEnd();
    toEnd_->setText(all ? tr("Stop") : tr("Run All"));
    toEnd_->setToolTip(all ? tr("Go no further than the stage that is running.")
                           : tr("Every stage that is left, each dialog taken as it would have opened."));
}

void SidePanel::fillModel() {
    const Model &m = session_.model();
    modelName_->setText(breakable(QString::fromStdString(m.name)));
    modelName_->setToolTip(QString::fromStdString(m.path));
    QStringList facts;
    if (m.domain) {
        const size_t regions = m.domain->regions().size();
        facts << (regions == 1 ? tr("1 region") : tr("%1 regions").arg(regions)) + tr(", %1 curves").arg(m.curves.size());
    }
    if (m.mesh) {
        facts << tr("%1 triangles").arg(grouped(m.mesh->triangles.size())) +
                     (m.domain ? tr(" at h = %1").arg(m.h) : QString());
        const std::set<int> materials(m.mesh->triangleMatId.begin(), m.mesh->triangleMatId.end());
        if (materials.size() > 1) facts << tr("%1 materials").arg(materials.size());
    } else if (m.domain) {
        facts << tr("not meshed yet");
    }
    modelFacts_->setText(facts.join(QLatin1Char('\n')));
    // 'c' belongs to the model until a method has started.
    mesh_->setVisible(m.domain.has_value());
    mesh_->setEnabled(true);
    mesh_->setText(m.mesh ? tr("Mesh at Another Size…") : tr("Mesh the Model…"));
    mesh_->setKey(session_.mode() ? QString() : QStringLiteral("C"));
}

void SidePanel::fillMethods() {
    methodsHint_->setText(session_.model().mesh ? QString() : tr("Choosing one meshes the model first."));
    methodsHint_->setVisible(!session_.model().mesh);
    std::vector<RowList::Row> rows;
    for (const ModeInfo &info : modes()) {
        RowList::Row r;
        r.badge  = info.key.empty() ? QStringLiteral("·") : QString::fromStdString(info.key);
        r.title  = QString::fromStdString(info.name);
        r.detail = QString::fromStdString(info.summary);
        r.tip    = QString::fromStdString(info.details);
        rows.push_back(std::move(r));
    }
    methodList_->setRows(std::move(rows), false);
}

void SidePanel::fillStages() {
    Mode &mode = *session_.mode();
    methodName_->setText(QString::fromStdString(mode.info().name));
    methodFacts_->setText(QString::fromStdString(mode.info().summary));

    std::vector<RowList::Row> rows;
    for (int s = 1; s <= mode.stageCount(); ++s) {
        RowList::Row r;
        r.badge   = QString::number(s);
        r.title   = capitalised(mode.stageName(s));
        r.tip     = r.title;
        r.enabled = s <= mode.furthest();
        r.aside   = seconds(session_.stageSeconds(s));
        r.current = s == mode.stage();
        const int refused = mode.refused();
        r.mark    = s == refused                                ? RowList::Row::Mark::Refused
                    : s <= mode.furthest() && (!refused || s < refused) ? RowList::Row::Mark::Done
                                                                : RowList::Row::Mark::Ahead;
        rows.push_back(std::move(r));
    }
    stageList_->setRows(std::move(rows), true);

    // Behind the last stage reached there is nothing to run, only to look at.
    const bool behind = mode.stage() < mode.furthest();
    const QString next = behind ? tr("Next: %1").arg(QString::fromStdString(mode.stageName(mode.stage() + 1)))
                                : QString::fromStdString(session_.offers().next);
    next_->setText(next.isEmpty() ? tr("Nothing further") : next);
    next_->setToolTip(next);
    next_->setEnabled(!next.isEmpty());
    toEnd_->setEnabled(session_.runningToEnd() || (!next.isEmpty() && mode.stage() < mode.stageCount()));
    showRunAll();
    restart_->setEnabled(true);

    // Built again only when they are other buttons: an animation reports sixty
    // times a second, and a button that was replaced under the mouse would
    // never see its click.
    const std::vector<Action> &actions = session_.offers().actions;
    QString shown;
    for (const Action &a : actions)
        shown += QStringLiteral("%1|%2|%3\n").arg(a.key).arg(QString::fromStdString(a.label)).arg(a.on ? int(*a.on) : -1);
    if (shown == actionsShown_) {
        for (QPushButton *b : actions_->findChildren<QPushButton *>()) b->setEnabled(true);
        return;
    }
    actionsShown_ = shown;
    while (QLayoutItem *item = actionRows_->takeAt(0)) {
        item->widget()->hide();
        item->widget()->deleteLater();
        delete item;
    }
    for (const Action &a : actions) {
        auto *b = new KeyButton(QString::fromStdString(a.label),
                                a.key ? QKeySequence(a.key).toString(QKeySequence::NativeText) : QString(), actions_);
        b->setObjectName(QStringLiteral("quiet"));
        b->setToolTip(QString::fromStdString(a.tip));
        if (a.on) {
            b->setCheckable(true);
            b->setChecked(*a.on);
            b->setIcon(theme::icon(*a.on ? QStringLiteral("on") : QStringLiteral("off")));
        }
        connect(b, &QPushButton::clicked, this, [this, a] { session_.perform(a); });
        actionRows_->addWidget(b);
    }
    actions_->setVisible(!actions.empty());
}

} // namespace viewer
