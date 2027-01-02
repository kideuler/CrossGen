#include "viewer/Overlay.hxx"

#include "viewer/Export.hxx"
#include "viewer/Interaction.hxx"

#include <QFontDatabase>
#include <QLinearGradient>
#include <QPainterPath>
#include <QTimerEvent>

#include <algorithm>
#include <cmath>

namespace viewer {

namespace {

// Ink and paper over the picture, for the background the picture is on. The
// canvas may be white in a dark window and the other way round, so these follow
// Export.hxx's switch and not the window's theme.
struct Ink {
    QColor text, muted, faint, card, border, accent;
};

Ink ink() {
    if (lightBackground())
        return {QColor(28, 33, 42), QColor(92, 101, 116), QColor(92, 101, 116, 110), QColor(255, 255, 255, 232),
                QColor(28, 33, 42, 36), QColor(47, 99, 214)};
    return {QColor(232, 236, 243), QColor(158, 167, 183), QColor(158, 167, 183, 110), QColor(30, 34, 42, 232),
            QColor(255, 255, 255, 36), QColor(110, 160, 255)};
}

QColor colour(float r, float g, float b, bool adapts) {
    if (adapts && lightBackground()) adaptForLight(r, g, b);
    return QColor::fromRgbF(std::clamp(r, 0.0f, 1.0f), std::clamp(g, 0.0f, 1.0f), std::clamp(b, 0.0f, 1.0f));
}

QFont textFont(double pixels, bool bold = false) {
    QFont f;
    f.setPixelSize(static_cast<int>(std::lround(pixels)));
    f.setBold(bold);
    return f;
}

void card(QPainter &p, const QRectF &r, const Ink &k) {
    p.setPen(QPen(k.border, 1.0));
    p.setBrush(k.card);
    p.drawRoundedRect(r, 7.0, 7.0);
}

// A tick spacing of 1, 2 or 5 times a power of ten, with about `wanted` of them
// over `extent`: a scale that reads, rather than a fraction of the view.
double niceStep(double extent, double wanted) {
    const double raw = std::max(extent / std::max(1.0, wanted), 1e-12);
    const double mag = std::pow(10.0, std::floor(std::log10(raw)));
    const double norm = raw / mag;
    return mag * (norm < 1.5 ? 1.0 : norm < 3.5 ? 2.0 : norm < 7.5 ? 5.0 : 10.0);
}

QString tickLabel(double v, double step) {
    const int decimals = std::clamp(static_cast<int>(-std::floor(std::log10(step) + 1e-9)), 0, 6);
    if (std::fabs(v) < 0.5 * step) v = 0.0;
    return QString::number(v, 'f', decimals);
}

// The model's coordinates along the two edges of one half of the picture.
void paintRulers(QPainter &p, const QRectF &area, const ViewState &world, double dpr, const Ink &k) {
    ViewState vs = world;
    vs.fbw = std::max(1, static_cast<int>(area.width() * dpr));
    vs.fbh = std::max(1, static_cast<int>(area.height() * dpr));
    double worldW = 1.0, worldH = 1.0;
    computeWorldBox(vs, worldW, worldH);
    const double left = vs.cx - 0.5 * worldW, bottom = vs.cy - 0.5 * worldH;
    const double perUnit = area.width() / worldW;
    const double step = niceStep(worldW, area.width() / 110.0);

    p.save();
    p.setClipRect(area);
    p.setFont(textFont(10.0));
    const QFontMetricsF fm(p.font());
    for (double x = std::ceil(left / step) * step; x <= left + worldW; x += step) {
        const double sx = area.left() + (x - left) * perUnit;
        p.setPen(QPen(k.faint, 1.0));
        p.drawLine(QPointF(sx, area.bottom()), QPointF(sx, area.bottom() - 6.0));
        const QString t = tickLabel(x, step);
        const double w = fm.horizontalAdvance(t);
        if (sx - 0.5 * w < area.left() + 40.0 || sx + 0.5 * w > area.right() - 6.0) continue;
        p.setPen(k.muted);
        p.drawText(QPointF(sx - 0.5 * w, area.bottom() - 9.0), t);
    }
    for (double y = std::ceil(bottom / step) * step; y <= bottom + worldH; y += step) {
        const double sy = area.bottom() - (y - bottom) * perUnit;
        p.setPen(QPen(k.faint, 1.0));
        p.drawLine(QPointF(area.left(), sy), QPointF(area.left() + 6.0, sy));
        if (sy < area.top() + 12.0 || sy > area.bottom() - 24.0) continue;
        p.setPen(k.muted);
        p.drawText(QPointF(area.left() + 9.0, sy + 0.35 * fm.ascent()), tickLabel(y, step));
    }
    p.restore();
}

QString rampLabel(double v) {
    const double a = std::fabs(v);
    if (a == 0.0) return QStringLiteral("0");
    if (a >= 0.01 && a < 1000.0) return QString::number(v, 'g', 3);
    return QString::number(v, 'e', 2);
}

constexpr double kRow = 18.0, kPad = 10.0, kSwatch = 12.0, kRampW = 200.0, kRampH = 12.0;

QSizeF legendSize(const Legend &l, const QFontMetricsF &fm, const QFontMetricsF &title) {
    double w = l.title.empty() ? 0.0 : title.horizontalAdvance(QString::fromStdString(l.title));
    double h = l.title.empty() ? 0.0 : 20.0;
    if (l.ramp) {
        w = std::max(w, kRampW);
        h += kRampH + 17.0;
    }
    for (const Legend::Row &r : l.rows)
        w = std::max(w, kSwatch + 8.0 + fm.horizontalAdvance(QString::fromStdString(r.label)));
    h += kRow * static_cast<double>(l.rows.size());
    return {w + 2.0 * kPad, h + 2.0 * kPad - 3.0};
}

void paintLegend(QPainter &p, const QRectF &box, const Legend &l, const Ink &k) {
    card(p, box, k);
    const double x = box.left() + kPad;
    double y = box.top() + kPad;
    if (!l.title.empty()) {
        p.setFont(textFont(11.5, true));
        p.setPen(k.text);
        p.drawText(QPointF(x, y + 10.0), QString::fromStdString(l.title));
        y += 20.0;
    }
    p.setFont(textFont(11.0));
    if (l.ramp) {
        const QRectF bar(x, y, box.width() - 2.0 * kPad, kRampH);
        QLinearGradient g(bar.topLeft(), bar.topRight());
        for (int i = 0; i <= 32; ++i) {
            float r = 0.0f, gr = 0.0f, b = 0.0f;
            l.ramp(i / 32.0, r, gr, b);
            g.setColorAt(i / 32.0, colour(r, gr, b, l.adapts));
        }
        p.setPen(QPen(k.border, 1.0));
        p.setBrush(g);
        p.drawRoundedRect(bar, 2.0, 2.0);
        p.setPen(k.muted);
        const QRectF under(bar.left(), bar.bottom() + 2.0, bar.width(), 15.0);
        p.drawText(under, Qt::AlignLeft | Qt::AlignVCenter, rampLabel(l.low));
        p.drawText(under, Qt::AlignRight | Qt::AlignVCenter, rampLabel(l.high));
        if (l.zero) p.drawText(under, Qt::AlignHCenter | Qt::AlignVCenter, QStringLiteral("0"));
        y += kRampH + 17.0;
    }
    for (const Legend::Row &r : l.rows) {
        QColor c = colour(r.r, r.g, r.b, l.adapts);
        c.setAlphaF(r.alpha);
        const QPointF mid(x + 0.5 * kSwatch, y + 0.5 * kRow - 1.0);
        switch (r.mark) {
        case Legend::Mark::Line:
            p.setPen(QPen(c, 3.0, Qt::SolidLine, Qt::RoundCap));
            p.drawLine(QPointF(x, mid.y()), QPointF(x + kSwatch, mid.y()));
            break;
        case Legend::Mark::Disk:
            p.setPen(Qt::NoPen);
            p.setBrush(c);
            p.drawEllipse(mid, 0.45 * kSwatch, 0.45 * kSwatch);
            break;
        case Legend::Mark::Fill:
            p.setPen(Qt::NoPen);
            p.setBrush(c);
            p.drawRoundedRect(QRectF(x, mid.y() - 0.5 * kSwatch, kSwatch, kSwatch), 2.5, 2.5);
            break;
        }
        p.setPen(k.text);
        p.drawText(QRectF(x + kSwatch + 8.0, y - 1.0, box.width(), kRow), Qt::AlignLeft | Qt::AlignVCenter,
                   QString::fromStdString(r.label));
        y += kRow;
    }
}

void paintCaption(QPainter &p, const QRectF &area, const std::string &text, const Ink &k) {
    if (text.empty()) return;
    p.setFont(textFont(12.0, true));
    const QFontMetricsF fm(p.font());
    const QString t = fm.elidedText(QString::fromStdString(text), Qt::ElideRight, area.width() - 48.0);
    const QRectF box(area.left() + 12.0, area.top() + 12.0, fm.horizontalAdvance(t) + 20.0, 24.0);
    card(p, box, k);
    p.setPen(k.text);
    p.drawText(box, Qt::AlignCenter, t);
}

// The picture, or one half of a divided one.
QRectF areaOf(const QSizeF &size, bool split, bool rightHalf) {
    if (!split) return QRectF(QPointF(0.0, 0.0), size);
    const double half = std::floor(0.5 * size.width());
    return rightHalf ? QRectF(half, 0.0, size.width() - half, size.height()) : QRectF(0.0, 0.0, half, size.height());
}

// What a legend's place is remembered by: its title, without the numbers in it,
// which are a channel's or a count's and change while it stays the same legend.
QString legendName(const Legend &l) {
    QString name = QString::fromStdString(l.title);
    name.removeIf([](QChar ch) { return ch.isDigit(); });
    return l.rightHalf ? name + QStringLiteral(" (right)") : name;
}

// Where the model is in its half of the picture with the view fitted to it, what
// Session::fitCameras() left around it taken off again. By this and not by the
// view as it is now, or the legends would change places under a zoom.
QRectF fittedBox(const QRectF &area, ViewState view) {
    view.zoom = 1.0;
    view.fbw  = std::max(1, static_cast<int>(area.width()));
    view.fbh  = std::max(1, static_cast<int>(area.height()));
    double worldW = 1.0, worldH = 1.0;
    computeWorldBox(view, worldW, worldH);
    const double perUnit = area.width() / worldW, around = std::max(view.baseW, view.baseH) / 6.0;
    QRectF box(0.0, 0.0, (view.baseW - around) * perUnit, (view.baseH - around) * perUnit);
    box.moveCenter(area.center());
    return box;
}

// Boxes of the given sizes from the lower left corner of a room: stacked, in a
// second column where the first is full, or side by side, in a second row above.
// A legend that hid another would be worse than one over a little more of the
// picture.
std::vector<QRectF> arranged(const std::vector<QSizeF> &sizes, const QRectF &room, bool sideBySide) {
    constexpr double gap = 8.0;
    std::vector<QRectF> boxes;
    double x = room.left(), y = room.bottom(), across = 0.0;     // the widest of a column, the tallest of a row
    for (const QSizeF &s : sizes) {
        if (sideBySide) {
            if (x > room.left() && x + s.width() > room.right()) {
                x = room.left();
                y -= across + gap;
                across = 0.0;
            }
            boxes.push_back(QRectF(QPointF(x, y - s.height()), s));
            across = std::max(across, s.height());
            x += s.width() + gap;
        } else {
            if (y < room.bottom() && y - s.height() < room.top()) {
                x += across + gap;
                y = room.bottom();
                across = 0.0;
            }
            boxes.push_back(QRectF(QPointF(x, y - s.height()), s));
            across = std::max(across, s.width());
            y -= s.height() + gap;
        }
    }
    return boxes;
}

// The box of every legend, an empty one where it is not shown. One that was
// dragged is where it was put. The others close up, stacked or side by side,
// whichever hides less of the model: a wide one has its room above and below it
// and a tall one to its left and right.
std::vector<QRectF> legendBoxes(const QSizeF &size, const OverlayContent &c) {
    std::vector<QRectF> boxes(c.legends.size());
    if (!c.showLegends) return boxes;
    const QFontMetricsF fm(textFont(11.0)), title(textFont(11.5, true));
    for (const bool onRight : {false, true}) {
        if (onRight && !c.split) break;
        const QRectF area = areaOf(size, c.split, onRight);
        std::vector<size_t> loose;
        std::vector<QSizeF> sizes;
        for (size_t i = 0; i < boxes.size(); ++i) {
            const Legend &l = c.legends[i];
            if (l.rightHalf != onRight || (l.rows.empty() && !l.ramp)) continue;
            const QSizeF s = legendSize(l, fm, title);
            if (const auto put = c.places.find(legendName(l)); put != c.places.end()) {
                const QPointF corner(put->second.x() * std::max(0.0, area.width() - s.width()),
                                     put->second.y() * std::max(0.0, area.height() - s.height()));
                boxes[i] = QRectF(area.topLeft() + corner, s);
            } else {
                loose.push_back(i);
                sizes.push_back(s);
            }
        }
        const QRectF room = area.adjusted(c.showRulers ? 48.0 : 12.0, 44.0, -12.0, c.showRulers ? -30.0 : -12.0);
        const QRectF model = fittedBox(area, onRight ? c.right : c.left);
        const auto hidden = [&model](const std::vector<QRectF> &over) {
            double sum = 0.0;
            for (const QRectF &b : over) {
                const QRectF both = b.intersected(model);
                sum += both.width() * both.height();
            }
            return sum;
        };
        const std::vector<QRectF> stacked = arranged(sizes, room, false), along = arranged(sizes, room, true);
        const std::vector<QRectF> &best = hidden(along) < hidden(stacked) ? along : stacked;
        for (size_t k = 0; k < loose.size(); ++k) boxes[loose[k]] = best[k];
    }
    return boxes;
}

} // namespace

void paintAnnotations(QPainter &p, const QSizeF &size, const OverlayContent &c) {
    const Ink k = ink();
    const QRectF left = areaOf(size, c.split, false), right = areaOf(size, c.split, true);
    p.setRenderHint(QPainter::Antialiasing, true);

    if (c.showRulers) {
        const double dpr = size.width() > 0.0 ? c.left.fbw / size.width() : 1.0;
        paintRulers(p, left, c.left, dpr, k);
        if (c.split) paintRulers(p, right, c.right, dpr, k);
    }
    if (!c.showLegends) return;
    paintCaption(p, left, c.captionLeft, k);
    if (c.split) paintCaption(p, right, c.captionRight, k);
    const std::vector<QRectF> boxes = legendBoxes(size, c);
    for (size_t i = 0; i < boxes.size(); ++i)
        if (!boxes[i].isEmpty()) paintLegend(p, boxes[i], c.legends[i], k);
}

// ── over the canvas ──────────────────────────────────────────────────────────

Overlay::Overlay(QWidget *canvas) : QWidget(canvas) {
    setAttribute(Qt::WA_TransparentForMouseEvents);
    setAttribute(Qt::WA_NoSystemBackground);
    setAttribute(Qt::WA_TranslucentBackground);
    setFocusPolicy(Qt::NoFocus);
}

void Overlay::setContent(OverlayContent c) {
    content_ = std::move(c);
    update();
}

std::optional<Overlay::HeldLegend> Overlay::legendAt(const QPointF &at) const {
    const std::vector<QRectF> boxes = legendBoxes(size(), content_);
    for (size_t i = boxes.size(); i-- > 0;)     // the one on top first
        if (boxes[i].contains(at)) return HeldLegend{legendName(content_.legends[i]), at - boxes[i].topLeft()};
    return std::nullopt;
}

void Overlay::moveLegend(const HeldLegend &held, const QPointF &to) {
    const std::vector<QRectF> boxes = legendBoxes(size(), content_);
    for (size_t i = 0; i < boxes.size(); ++i) {
        const Legend &l = content_.legends[i];
        if (boxes[i].isEmpty() || legendName(l) != held.name) continue;
        const QRectF area = areaOf(size(), content_.split, l.rightHalf);
        const QPointF corner = to - held.grip - area.topLeft();
        auto fraction = [](double at, double room) { return room > 0.0 ? std::clamp(at / room, 0.0, 1.0) : 0.0; };
        content_.places[held.name] = {fraction(corner.x(), area.width() - boxes[i].width()),
                                      fraction(corner.y(), area.height() - boxes[i].height())};
        update();
        return;
    }
}

void Overlay::putLegendBack(const HeldLegend &held) {
    content_.places.erase(held.name);
    update();
}

void Overlay::setBusy(const QString &what, double seconds) {
    busy_ = what;
    busySeconds_ = seconds;
    if (!busyTimer_) busyTimer_ = startTimer(80);
    update();
}

void Overlay::clearBusy() {
    if (busyTimer_) killTimer(busyTimer_);
    busyTimer_ = 0;
    busy_.clear();
    update();
}

void Overlay::notify(const QString &text, bool good) {
    note_ = text;
    noteGood_ = good;
    if (noteTimer_) killTimer(noteTimer_);
    noteTimer_ = startTimer(4000);
    update();
}

void Overlay::timerEvent(QTimerEvent *event) {
    if (event->timerId() == busyTimer_) {
        busySeconds_ += 0.08;
        ++tick_;
    } else if (event->timerId() == noteTimer_) {
        killTimer(noteTimer_);
        noteTimer_ = 0;
        note_.clear();
    }
    update();
}

void Overlay::paintEvent(QPaintEvent *) {
    QPainter p(this);
    paintAnnotations(p, size(), content_);
    const Ink k = ink();

    double top = 12.0;
    auto banner = [&](const QString &text, const QColor &mark) {
        p.setFont(textFont(12.0));
        const QFontMetricsF fm(p.font());
        const double w = std::min(width() - 48.0, fm.horizontalAdvance(text) + 40.0);
        const QRectF textBox = fm.boundingRect(QRectF(0.0, 0.0, w - 36.0, 1000.0), Qt::TextWordWrap, text);
        const QRectF box(0.5 * (width() - w), top, w, textBox.height() + 14.0);
        card(p, box, k);
        p.setPen(Qt::NoPen);
        p.setBrush(mark);
        p.drawEllipse(QPointF(box.left() + 14.0, box.top() + 7.0 + 0.5 * fm.height()), 4.0, 4.0);
        p.setPen(k.text);
        p.drawText(box.adjusted(26.0, 7.0, -8.0, -7.0), Qt::TextWordWrap | Qt::AlignVCenter, text);
        top = box.bottom() + 8.0;
    };
    // Under the captions of a split window rather than over them.
    if (!content_.captionLeft.empty() || !content_.captionRight.empty()) top = 44.0;
    if (!content_.blocked.empty()) banner(QString::fromStdString(content_.blocked), QColor(224, 72, 72));
    if (!note_.isEmpty()) banner(note_, noteGood_ ? QColor(58, 170, 104) : QColor(224, 72, 72));

    if (content_.progress) {
        const Progress &g = *content_.progress;
        p.setFont(textFont(11.5));
        const QFontMetricsF fm(p.font());
        const QString t = QString::fromStdString(g.label);
        const double w = std::max(260.0, fm.horizontalAdvance(t) + 24.0);
        QRectF box(0.5 * (width() - w), height() - 74.0, w, 38.0);
        for (const QRectF &legend : legendBoxes(size(), content_))
            if (legend.intersects(box)) box.moveBottom(legend.top() - 8.0);
        card(p, box, k);
        p.setPen(k.text);
        p.drawText(box.adjusted(12.0, 4.0, -12.0, -14.0), Qt::AlignCenter, t);
        const QRectF track(box.left() + 12.0, box.bottom() - 11.0, w - 24.0, 4.0);
        p.setPen(Qt::NoPen);
        p.setBrush(k.border);
        p.drawRoundedRect(track, 2.0, 2.0);
        p.setBrush(k.accent);
        p.drawRoundedRect(QRectF(track.topLeft(), QSizeF(track.width() * std::clamp(g.fraction, 0.0, 1.0), 4.0)), 2.0,
                          2.0);
    }
    if (!busy_.isEmpty()) paintBusy(p);
}

void Overlay::paintBusy(QPainter &p) {
    const Ink k = ink();
    p.setFont(textFont(12.0));
    const QFontMetricsF fm(p.font());
    const QString clock = busySeconds_ < 60.0
                              ? tr("%1 s").arg(busySeconds_, 0, 'f', 1)
                              : tr("%1 min %2 s").arg(int(busySeconds_) / 60).arg(int(busySeconds_) % 60, 2, 10, QLatin1Char('0'));
    const QString what = fm.elidedText(busy_, Qt::ElideRight, width() - 180.0);
    // The clock in a column of its own, so that the box does not breathe with it.
    const double clockW = std::max(fm.horizontalAdvance(QStringLiteral("000.0 s")), fm.horizontalAdvance(clock));
    const double w = fm.horizontalAdvance(what) + clockW + 62.0;
    const QRectF box(width() - w - 12.0, 12.0, w, 30.0);
    card(p, box, k);
    const QRectF ring(box.left() + 11.0, box.center().y() - 7.0, 14.0, 14.0);
    p.setBrush(Qt::NoBrush);
    p.setPen(QPen(k.border, 2.2));
    p.drawEllipse(ring);
    p.setPen(QPen(k.accent, 2.2, Qt::SolidLine, Qt::RoundCap));
    p.drawArc(ring, -tick_ * 16 * 24, 16 * 100);
    p.setPen(k.text);
    p.drawText(QRectF(ring.right() + 10.0, box.top(), w, box.height()), Qt::AlignLeft | Qt::AlignVCenter, what);
    p.setPen(k.muted);
    p.drawText(box.adjusted(0.0, 0.0, -12.0, 0.0), Qt::AlignRight | Qt::AlignVCenter, clock);
}

} // namespace viewer
