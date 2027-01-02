#ifndef __VIEWER_OVERLAY_HXX__
#define __VIEWER_OVERLAY_HXX__

// Overlay.hxx -- everything over the picture that is not the picture.
//
// The colour keys, the rulers, the captions of a split window, and what the
// viewer has to say about the stage on screen. All of it is painted by Qt over
// the scene rather than by the scene's own GL, so it is text in the system's
// font at the screen's resolution -- and the same function paints it over a
// figure, as vectors when the figure is a PDF.

#include <QPainter>
#include <QString>
#include <QWidget>

#include <map>
#include <optional>
#include <string>
#include <vector>

#include "viewer/Legend.hxx"
#include "viewer/Mode.hxx"
#include "viewer/ViewerTypes.hxx"

namespace viewer {

// What is to be painted, as it stood when the scene was last drawn. A copy and
// not a question to the mode, because the overlay is repainted while a stage
// has the mode to itself.
struct OverlayContent {
    bool split = false;
    ViewState left, right;              // with fbw, fbh the whole framebuffer's
    std::vector<Legend> legends;
    std::string captionLeft, captionRight;
    std::string blocked;
    std::optional<Progress> progress;
    bool showLegends = true;
    bool showRulers  = true;
    // Where the legends that were dragged have been put, by name, as a fraction of
    // the room their half of the picture leaves them: so they stay in it at any
    // size, and one put against an edge stays at the edge.
    std::map<QString, QPointF> places;
};

// The part of it that belongs to the model and goes into a figure with it: the
// legends, the rulers and the captions. `size` is the picture's, in the
// painter's units.
void paintAnnotations(QPainter &p, const QSizeF &size, const OverlayContent &c);

// Over the canvas: the annotations, and the part that belongs to the viewer --
// why a stage has nothing to show, how far one has come, and a clock while the
// worker is busy. Transparent to the mouse, which goes to the canvas under it.
class Overlay : public QWidget {
    Q_OBJECT
public:
    explicit Overlay(QWidget *canvas);

    void setContent(OverlayContent c);
    const OverlayContent &content() const { return content_; }
    // The stage that is running, or nothing. The seconds are counted from now.
    void setBusy(const QString &what, double seconds);
    void clearBusy();
    // A line that goes away by itself: a figure written, a file reloaded.
    void notify(const QString &text, bool good = true);

    // The legend at a point, held at that point; it follows from there, or is
    // handed back to be placed like the others.
    struct HeldLegend {
        QString name;
        QPointF grip;
    };
    std::optional<HeldLegend> legendAt(const QPointF &at) const;
    void moveLegend(const HeldLegend &held, const QPointF &to);
    void putLegendBack(const HeldLegend &held);

protected:
    void paintEvent(QPaintEvent *event) override;
    void timerEvent(QTimerEvent *event) override;

private:
    void paintBusy(QPainter &p);
    OverlayContent content_;
    QString busy_, note_;
    bool noteGood_ = true;
    double busySeconds_ = 0.0;
    int busyTimer_ = 0, noteTimer_ = 0, tick_ = 0;
};

} // namespace viewer

#endif // __VIEWER_OVERLAY_HXX__
