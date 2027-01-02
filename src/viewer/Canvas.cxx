#include "viewer/Canvas.hxx"

#include "viewer/Export.hxx"
#include "viewer/GL.hxx"
#include "viewer/Interaction.hxx"
#include "viewer/Render.hxx"

#include <QFileInfo>
#include <QMouseEvent>
#include <QNativeGestureEvent>
#include <QOpenGLContext>
#include <QOpenGLFunctions>
#include <QPainter>
#include <QPdfWriter>
#include <QSvgRenderer>
#include <QWheelEvent>

#include <cmath>
#include <string>

namespace viewer {

Canvas::Canvas(Session &session, QWidget *parent)
    : QOpenGLWidget(parent), session_(session), ws_(session.workspace()), overlay_(new Overlay(this)) {
    setMouseTracking(true);
    setFocusPolicy(Qt::StrongFocus);
    setMinimumSize(320, 240);
    connect(&session_, &Session::frameNeeded, this, &Canvas::refresh);
    // The next step of an animation is asked for when this one is on screen,
    // which keeps it at the display's rate and the steps in the order they are
    // seen in.
    connect(this, &QOpenGLWidget::frameSwapped, &session_, &Session::framePainted);
}

Canvas::~Canvas() {
    makeCurrent();
    kept_.picture.reset();
    doneCurrent();
}

QSize Canvas::framebufferSize() const {
    return {std::max(1, qRound(width() * devicePixelRatioF())), std::max(1, qRound(height() * devicePixelRatioF()))};
}

// ── drawing ──────────────────────────────────────────────────────────────────

void Canvas::initializeGL() {
    // The context goes with the top-level window and may be made again; what
    // was allocated in the old one has to go with it.
    connect(context(), &QOpenGLContext::aboutToBeDestroyed, this, [this] {
        makeCurrent();
        kept_.picture.reset();
        doneCurrent();
    });
    glEnable(GL_MULTISAMPLE);
    glEnable(GL_BLEND);
    glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
    glEnable(GL_LINE_SMOOTH);
    glHint(GL_LINE_SMOOTH_HINT, GL_NICEST);
    glShadeModel(GL_SMOOTH);
}

void Canvas::paintGL() {
    if (session_.busy()) {
        drawKeptPicture();
        return;
    }
    drawScene(framebufferSize());
    keepPicture();
    overlay_->setContent(gatherContent());
}

void Canvas::drawScene(const QSize &framebuffer) {
    ws_.view.fbw = ws_.uvView.fbw = framebuffer.width();
    ws_.view.fbh = ws_.uvView.fbh = framebuffer.height();
    const std::array<float, 3> bg = backgroundColor();
    glClearColor(bg[0], bg[1], bg[2], 1.0f);
    glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
    glDisable(GL_DEPTH_TEST);
    glEnable(GL_BLEND);
    applyOrtho(ws_.view);

    // The alpha stays as it was cleared. Blending takes some of it away wherever
    // something translucent is drawn, and a picture that is read back is divided
    // by it: the fills in an exported PNG would come out nearly white.
    glColorMask(GL_TRUE, GL_TRUE, GL_TRUE, GL_FALSE);
    if (Mode *mode = session_.mode()) mode->draw();
    else if (ws_.model.mesh) drawMesh(*ws_.model.mesh);
    else drawDomainCurves(ws_.model.curves);
    glColorMask(GL_TRUE, GL_TRUE, GL_TRUE, GL_TRUE);
}

OverlayContent Canvas::gatherContent() const {
    OverlayContent c;
    const Split split = session_.mode() ? session_.mode()->split() : Split::None;
    c.left  = ws_.view;
    c.right = split == Split::Separate ? ws_.uvView : ws_.view;
    c.showLegends = showLegends_;
    c.showRulers  = showRulers_ && ws_.model.open();
    c.places      = overlay_->content().places;
    if (const Mode *mode = session_.mode()) {
        c.split        = split != Split::None;
        c.legends      = mode->legends();
        c.captionLeft  = mode->caption(false);
        c.captionRight = c.split ? mode->caption(true) : std::string();
        c.blocked      = mode->blocked();
        c.progress     = mode->progress();
    }
    return c;
}

// ── the kept picture ─────────────────────────────────────────────────────────

void Canvas::keepPicture() {
    const QSize size = framebufferSize();
    if (!kept_.picture || kept_.picture->size() != size) {
        // Let go of before the new one is asked for, which may be the larger.
        kept_.picture.reset();
        kept_.picture = std::make_unique<QOpenGLFramebufferObject>(size);
    }
    const QRect all(QPoint(0, 0), size);
    QOpenGLFramebufferObject::blitFramebuffer(kept_.picture.get(), all, nullptr, all);
    kept_.split = session_.mode() ? session_.mode()->split() : Split::None;
    kept_.left  = ws_.view;
    kept_.right = kept_.split == Split::Separate ? ws_.uvView : ws_.view;
}

void Canvas::drawKeptPicture() {
    const std::array<float, 3> bg = backgroundColor();
    glClearColor(bg[0], bg[1], bg[2], 1.0f);
    glClear(GL_COLOR_BUFFER_BIT);
    if (!kept_.picture || !kept_.picture->isValid()) return;

    const QSize size = framebufferSize();
    glDisable(GL_BLEND);
    glEnable(GL_TEXTURE_2D);
    glBindTexture(GL_TEXTURE_2D, kept_.picture->texture());
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
    glTexEnvi(GL_TEXTURE_ENV, GL_TEXTURE_ENV_MODE, GL_REPLACE);

    // One half of a window `total` wide, or the whole of it: where it starts
    // and how wide it is.
    auto span = [this](bool right, int total) {
        if (kept_.split == Split::None) return std::pair<int, int>(0, total);
        return right ? std::pair<int, int>(total / 2, total - total / 2) : std::pair<int, int>(0, total / 2);
    };
    for (const bool right : {false, true}) {
        if (right && kept_.split == Split::None) break;
        ViewState was = right ? kept_.right : kept_.left;
        const auto [wasX, wasW] = span(right, was.fbw);
        const int total = was.fbw;
        was.fbw = wasW;
        ViewState now = session_.camera(right && kept_.split == Split::Separate);
        const auto [nowX, nowW] = span(right, size.width());
        now.fbw = nowW;
        now.fbh = size.height();

        applyOrtho(now);
        glViewport(nowX, 0, nowW, size.height());
        glEnable(GL_SCISSOR_TEST);
        glScissor(nowX, 0, nowW, size.height());
        double w = 1.0, h = 1.0;
        computeWorldBox(was, w, h);
        const double s0 = static_cast<double>(wasX) / total, s1 = static_cast<double>(wasX + wasW) / total;
        glBegin(GL_QUADS);
        glTexCoord2d(s0, 0.0); glVertex2d(was.cx - 0.5 * w, was.cy - 0.5 * h);
        glTexCoord2d(s1, 0.0); glVertex2d(was.cx + 0.5 * w, was.cy - 0.5 * h);
        glTexCoord2d(s1, 1.0); glVertex2d(was.cx + 0.5 * w, was.cy + 0.5 * h);
        glTexCoord2d(s0, 1.0); glVertex2d(was.cx - 0.5 * w, was.cy + 0.5 * h);
        glEnd();
        glDisable(GL_SCISSOR_TEST);
    }
    glBindTexture(GL_TEXTURE_2D, 0);
    glDisable(GL_TEXTURE_2D);
    glEnable(GL_BLEND);
    glViewport(0, 0, size.width(), size.height());
}

// ── the cameras ──────────────────────────────────────────────────────────────

bool Canvas::inRightHalf(const QPointF &at) const {
    return kept_.split != Split::None && at.x() >= std::floor(0.5 * width());
}

bool Canvas::overParameterDomain(const QPointF &at) const {
    return kept_.split == Split::Separate && inRightHalf(at);
}

QPointF Canvas::inHalf(const QPointF &at) const {
    const double dpr = devicePixelRatioF();
    const double x = at.x() * dpr - (inRightHalf(at) ? framebufferSize().width() / 2 : 0);
    return {x, at.y() * dpr};
}

void Canvas::setShowLegends(bool on) {
    showLegends_ = on;
    annotationsSwitched();
}

void Canvas::setShowRulers(bool on) {
    showRulers_ = on;
    annotationsSwitched();
}

void Canvas::annotationsSwitched() {
    if (session_.busy()) {
        // At once, over the picture that is kept until the stage has ended.
        OverlayContent c = overlay_->content();
        c.showLegends = showLegends_;
        c.showRulers  = showRulers_;
        overlay_->setContent(std::move(c));
    }
    refresh();
}

void Canvas::moved() {
    if (session_.busy()) {
        // The rulers go along with the kept picture; the rest stays as it was.
        OverlayContent c = overlay_->content();
        c.left  = session_.camera(false);
        c.right = session_.camera(kept_.split == Split::Separate);
        c.left.fbw = c.right.fbw = framebufferSize().width();
        c.left.fbh = c.right.fbh = framebufferSize().height();
        overlay_->setContent(std::move(c));
    }
    refresh();
}

namespace {

// Panning and zooming work in the pixels of the picture the camera looks
// through, which is half of a divided window; the camera itself keeps the whole.
template <class F> void inPixelsOf(ViewState &camera, const QSize &pixels, const F &f) {
    ViewState vs = camera;
    vs.fbw = pixels.width();
    vs.fbh = pixels.height();
    f(vs);
    camera.cx = vs.cx;
    camera.cy = vs.cy;
    camera.zoom = vs.zoom;
}

} // namespace

QSize Canvas::halfAt(const QPointF &at) const {
    const QSize fb = framebufferSize();
    if (kept_.split == Split::None) return fb;
    const int half = fb.width() / 2;
    return {inRightHalf(at) ? fb.width() - half : half, fb.height()};
}

void Canvas::zoomAt(const QPointF &at, double steps) {
    const QPointF p = inHalf(at);
    inPixelsOf(session_.camera(overParameterDomain(at)), halfAt(at),
               [&](ViewState &vs) { zoomView(vs, steps, p.x(), p.y()); });
    moved();
    tellHovered(at);
}

void Canvas::zoom(double steps) {
    const double w = width(), h = 0.5 * height();
    zoomAt({(kept_.split == Split::None ? 0.5 : 0.25) * w, h}, steps);
    if (kept_.split == Split::Separate) zoomAt({0.75 * w, h}, steps);
}

void Canvas::tellHovered(const QPointF &at) {
    const bool inside = rect().contains(at.toPoint()) && !overParameterDomain(at);
    ViewState vs = session_.camera(false);
    const QSize pixels = halfAt(at);
    vs.fbw = pixels.width();
    vs.fbh = pixels.height();
    double w = 1.0, h = 1.0;
    computeWorldBox(vs, w, h);
    const QPointF p = inHalf(at);
    emit hovered(vs.cx + (p.x() / vs.fbw - 0.5) * w, vs.cy + (0.5 - p.y() / vs.fbh) * h, inside);
}

// ── events ───────────────────────────────────────────────────────────────────

void Canvas::resizeEvent(QResizeEvent *event) {
    QOpenGLWidget::resizeEvent(event);
    overlay_->setGeometry(rect());
    moved();
}

bool Canvas::event(QEvent *event) {
    // A pinch on a trackpad.
    if (event->type() == QEvent::NativeGesture) {
        auto *gesture = static_cast<QNativeGestureEvent *>(event);
        if (gesture->gestureType() == Qt::ZoomNativeGesture) {
            zoomAt(gesture->position(), std::log(std::max(0.1, 1.0 + gesture->value())) / -std::log(0.9));
            return true;
        }
    }
    return QOpenGLWidget::event(event);
}

void Canvas::mousePressEvent(QMouseEvent *event) {
    if (event->button() == Qt::RightButton) return;      // the menu's, and it takes the release with it
    dragging_    = true;
    dragStarted_ = lastMouse_ = event->position();
    heldLegend_  = overlay_->legendAt(event->position());
    setCursor(Qt::ClosedHandCursor);
}

void Canvas::mouseReleaseEvent(QMouseEvent *event) {
    if (event->buttons() == Qt::NoButton) letGo();
}

void Canvas::letGo() {
    dragging_ = false;
    heldLegend_.reset();
    unsetCursor();
}

void Canvas::mouseMoveEvent(QMouseEvent *event) {
    // A button that is let go over a dialog is let go without a word to us.
    if (event->buttons() == Qt::NoButton && (dragging_ || heldLegend_)) letGo();
    if (heldLegend_) {
        overlay_->moveLegend(*heldLegend_, event->position());
    } else if (dragging_) {
        const QPointF d = (event->position() - lastMouse_) * devicePixelRatioF();
        lastMouse_ = event->position();
        inPixelsOf(session_.camera(overParameterDomain(dragStarted_)), halfAt(dragStarted_),
                   [&](ViewState &vs) { panView(vs, d.x(), d.y()); });
        moved();
    } else if (overlay_->legendAt(event->position())) {
        setCursor(Qt::OpenHandCursor);
    } else {
        unsetCursor();
    }
    tellHovered(event->position());
}

void Canvas::mouseDoubleClickEvent(QMouseEvent *event) {
    if (const auto legend = overlay_->legendAt(event->position())) overlay_->putLegendBack(*legend);
    else session_.fitView();
}

void Canvas::wheelEvent(QWheelEvent *event) {
    const double steps = event->pixelDelta().isNull() ? event->angleDelta().y() / 8.0 / 15.0
                                                      : event->pixelDelta().y() / 50.0;
    zoomAt(event->position(), steps);
    event->accept();
}

void Canvas::leaveEvent(QEvent *) { emit hovered(0.0, 0.0, false); }

// ── figures ──────────────────────────────────────────────────────────────────

QString Canvas::writePdf(const QString &path, QString *error) {
    makeCurrent();
    // Feedback mode does not rasterise, so by the specification it should not
    // need a draw target -- but on macOS's GL (2.1 over Metal) it does: with no
    // complete framebuffer bound it returns the passthrough tokens and silently
    // drops every primitive, which reads as an empty scene rather than as an
    // error. makeCurrent() binds the widget's own FBO, so the line above is
    // normally enough; this is here because the failure is invisible if it ever
    // stops being.
    GLint bound = 0;
    glGetIntegerv(GL_FRAMEBUFFER_BINDING, &bound);
    if (bound == 0) context()->functions()->glBindFramebuffer(GL_FRAMEBUFFER, defaultFramebufferObject());

    // The primitive count is not known until the scene has been drawn, and the
    // feedback buffer cannot be grown once the primitives have gone through it,
    // so on overflow there is nothing to do but draw it again into a bigger
    // one. Four attempts covers 4M to 256M floats, which is about 9M triangles.
    const QSize fb = framebufferSize();
    std::string svg;
    CaptureResult result = CaptureResult::Overflow;
    for (std::size_t capacity = 4u << 20; capacity <= (256u << 20); capacity *= 4) {
        if (!beginVectorCapture(capacity)) break;
        drawScene(fb);
        result = buildVectorCapture(svg, fb.width(), fb.height());
        if (result != CaptureResult::Overflow) break;
    }
    doneCurrent();
    refresh();
    if (result == CaptureResult::Overflow) {
        *error = tr("The picture is too large to be written as a vector figure. Export a PNG instead.");
        return {};
    }
    if (result != CaptureResult::Ok) {
        *error = tr("Nothing was drawn, so nothing was written.");
        return {};
    }

    // The capture is SVG because that is what the feedback stream writes; the
    // file is PDF because that is what a paper includes. Qt paints one onto the
    // other, and both sides are vector, so nothing is rasterised on the way.
    // One page the size of the framebuffer at 72 dpi, which puts a pixel on a
    // point and leaves the figure at the proportions it had on screen.
    QSvgRenderer renderer(QByteArray::fromStdString(svg));
    if (!renderer.isValid()) {
        *error = tr("The captured scene could not be read back for the PDF.");
        return {};
    }
    QPdfWriter writer(path);
    writer.setResolution(72);
    writer.setPageSize(QPageSize(QSizeF(fb), QPageSize::Point, QStringLiteral("figure"), QPageSize::ExactMatch));
    writer.setPageMargins(QMarginsF(0, 0, 0, 0), QPageLayout::Point);
    writer.setTitle(QFileInfo(path).completeBaseName());
    QPainter painter;
    if (!painter.begin(&writer)) {
        *error = tr("%1 could not be written.").arg(path);
        return {};
    }
    painter.setRenderHint(QPainter::Antialiasing, true);
    renderer.render(&painter, QRectF(QPointF(0, 0), QSizeF(fb)));
    painter.scale(devicePixelRatioF(), devicePixelRatioF());
    paintAnnotations(painter, QSizeF(fb) / devicePixelRatioF(), gatherContent());
    painter.end();

    const CaptureStats &st = lastCaptureStats();
    return tr("%1 faces, %2 segments, %3 points in %4 vector elements")
        .arg(st.polygons).arg(st.lines).arg(st.points).arg(st.elements);
}

QImage Canvas::renderImage(int scale, QString *error) {
    makeCurrent();
    const QSize size = framebufferSize() * scale;
    QOpenGLFramebufferObjectFormat format;
    format.setAttachment(QOpenGLFramebufferObject::CombinedDepthStencil);
    format.setSamples(4);
    QOpenGLFramebufferObject fbo(size, format);
    if (!fbo.isValid()) {
        *error = tr("There is no memory for a picture of %1 x %2.").arg(size.width()).arg(size.height());
        doneCurrent();
        return {};
    }

    // Everything a scene draws in screen space is derived from the
    // framebuffer's size, and every line width is in pixels. Scaling both
    // together is what makes the export a bigger picture of the same thing
    // rather than the same picture with hairlines in it.
    setRenderScale(static_cast<float>(scale));
    fbo.bind();
    drawScene(size);
    QImage image = fbo.toImage().convertToFormat(QImage::Format_RGB32);
    setRenderScale(1.0f);

    // QOpenGLFramebufferObject::release() binds framebuffer 0, which is not the
    // one a QOpenGLWidget paints into; restore that one before handing the
    // context back, or the next frame goes to the window system's buffer.
    fbo.release();
    context()->functions()->glBindFramebuffer(GL_FRAMEBUFFER, defaultFramebufferObject());
    doneCurrent();

    QPainter painter(&image);
    const double points = scale * devicePixelRatioF();
    painter.scale(points, points);
    OverlayContent c = gatherContent();
    // Ticks are spaced for the size the picture is looked at, not the one it
    // is rendered at.
    c.left.fbw /= scale;
    c.left.fbh /= scale;
    c.right.fbw /= scale;
    c.right.fbh /= scale;
    paintAnnotations(painter, QSizeF(size) / points, c);
    painter.end();
    refresh();
    return image;
}

QString Canvas::writePng(const QString &path, int scale, QString *error) {
    const QImage image = renderImage(scale, error);
    if (image.isNull()) return {};
    if (!image.save(path)) {
        *error = tr("%1 could not be written.").arg(path);
        return {};
    }
    return tr("%1 x %2, %3x the screen").arg(image.width()).arg(image.height()).arg(scale);
}

} // namespace viewer
