#ifndef __VIEWER_CANVAS_HXX__
#define __VIEWER_CANVAS_HXX__

// Canvas.hxx -- the picture: an OpenGL widget that draws whatever is open, the
// two cameras it is looked at through, and the figures made of it.

#include <QImage>
#include <QOpenGLFramebufferObject>
#include <QOpenGLWidget>
#include <QPointF>
#include <QString>

#include <memory>
#include <optional>

#include "viewer/Overlay.hxx"
#include "viewer/Session.hxx"

namespace viewer {

class Canvas : public QOpenGLWidget {
    Q_OBJECT
public:
    explicit Canvas(Session &session, QWidget *parent = nullptr);
    ~Canvas() override;

    Overlay &overlay() { return *overlay_; }

    // Positive steps zoom in, about the middle of the picture.
    void zoom(double steps);

    // The keys and the rulers, over the canvas and in the figures alike: a
    // figure has on it what the screen has on it.
    bool showLegends() const { return showLegends_; }
    bool showRulers() const { return showRulers_; }
    void setShowLegends(bool on);
    void setShowRulers(bool on);

    // ── figures ──────────────────────────────────────────────────────────────
    // Of what is on screen, and only while the session is idle
    // (Session::whenIdle). Each returns what to say about the file it wrote, or
    // sets `error`.
    //
    // The vector one is the one to reach for: everything drawn here is lines
    // and flat polygons, which is what a vector page is for, and a paper renders
    // it at whatever resolution the press is. The scene goes through the GL
    // feedback buffer (Export.hxx) and the annotations are painted over it as
    // text. The raster one is for the pictures that are a filled field over
    // every triangle: those are vector files of a hundred thousand paths that no
    // viewer wants to open and that gain nothing over pixels.
    QString writePdf(const QString &path, QString *error);
    QString writePng(const QString &path, int scale, QString *error);
    QImage  renderImage(int scale, QString *error);

public slots:
    void refresh() { update(); }

signals:
    // The model's coordinates under the cursor; `inside` is false when it has
    // left the picture or is over the parameter domain.
    void hovered(double x, double y, bool inside);

protected:
    void initializeGL() override;
    void paintGL() override;
    void resizeEvent(QResizeEvent *event) override;
    bool event(QEvent *event) override;
    void mousePressEvent(QMouseEvent *event) override;
    void mouseReleaseEvent(QMouseEvent *event) override;
    void mouseMoveEvent(QMouseEvent *event) override;
    void mouseDoubleClickEvent(QMouseEvent *event) override;
    void wheelEvent(QWheelEvent *event) override;
    void leaveEvent(QEvent *event) override;

private:
    QSize framebufferSize() const;
    // The scene at a framebuffer of this size, which is the only time the
    // cameras are told of one.
    void drawScene(const QSize &framebuffer);
    OverlayContent gatherContent() const;

    // What is shown while a stage has the mode to itself: the last picture,
    // drawn where the camera has been moved to since. Blurred by a zoom and
    // with nothing new at its edges, but there, and sharp again with the
    // stage's own.
    void keepPicture();
    void drawKeptPicture();
    struct Kept {
        std::unique_ptr<QOpenGLFramebufferObject> picture;
        ViewState left, right;
        Split split = Split::None;
    } kept_;

    // Whether a point of the widget is in the right half of a divided picture,
    // whether that is the parameter domain, and the point in pixels of its half.
    bool inRightHalf(const QPointF &at) const;
    bool overParameterDomain(const QPointF &at) const;
    QPointF inHalf(const QPointF &at) const;
    QSize halfAt(const QPointF &at) const;
    void zoomAt(const QPointF &at, double steps);
    void moved();                // a camera was: the picture, the rulers, the cursor's place
    void annotationsSwitched();
    void letGo();
    void tellHovered(const QPointF &at);

    Session   &session_;
    Workspace &ws_;
    Overlay   *overlay_;
    bool showLegends_ = true, showRulers_ = true;

    bool    dragging_ = false;
    QPointF dragStarted_, lastMouse_;
    std::optional<Overlay::HeldLegend> heldLegend_;     // what is dragged, when it is not the picture
};

} // namespace viewer

#endif // __VIEWER_CANVAS_HXX__
