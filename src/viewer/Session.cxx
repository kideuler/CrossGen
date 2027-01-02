#include "viewer/Session.hxx"

#include <QFileInfo>
#include <QMetaObject>

#include <algorithm>
#include <exception>
#include <iostream>
#include <sstream>

namespace viewer {

namespace {

bool sameCamera(const ViewState &a, const ViewState &b) {
    return a.cx == b.cx && a.cy == b.cy && a.baseW == b.baseW && a.baseH == b.baseH && a.zoom == b.zoom;
}

} // namespace

Session::Session(QObject *parent) : QObject(parent) {
    // The stages were written for the main thread's stack, and a thread's own
    // is half a megabyte on macOS: a recursion that was never near the limit
    // there would be past it here.
    worker_.setStackSize(64u << 20);
    worker_.setObjectName(QStringLiteral("CrossGen stages"));
    workerSide_ = new QObject;
    workerSide_->moveToThread(&worker_);
    connect(&worker_, &QThread::finished, workerSide_, &QObject::deleteLater);
    worker_.start();

    ws_.onGuiThread = [this](const std::function<void()> &f) {
        if (QThread::currentThread() == thread()) f();
        else QMetaObject::invokeMethod(this, f, Qt::BlockingQueuedConnection);
    };

    longTimer_.setSingleShot(true);
    longTimer_.setInterval(200);
    connect(&longTimer_, &QTimer::timeout, this, [this] {
        if (!running_ || longShown_) return;
        longShown_ = true;
        emit busyChanged();
    });
    // A window behind another one or in the dock gets no paint events, and an
    // animation that waited for them would stand still.
    nudge_.setSingleShot(true);
    nudge_.setInterval(150);
    connect(&nudge_, &QTimer::timeout, this, &Session::framePainted);
}

Session::~Session() {
    // The window leaves the process outright when it is closed during a stage
    // (MainWindow::closeEvent). Whatever else is still running has the mode, so
    // the worker is let finish before the mode goes.
    worker_.quit();
    worker_.wait();
    mode_.reset();
}

// ── the worker ───────────────────────────────────────────────────────────────

void Session::run(const QString &what, std::function<void()> work, std::function<void(const QString &)> done) {
    running_ = true;
    aside_   = false;
    standIn_[0] = {ws_.view, ws_.view};
    standIn_[1] = {ws_.uvView, ws_.uvView};
    what_ = what;
    since_.start();
    longTimer_.start();
    QMetaObject::invokeMethod(
        workerSide_,
        [this, work = std::move(work), done = std::move(done)] {
            QString error;
            const Stopwatch watch;
            try {
                work();
            } catch (const std::exception &e) {
                error = QString::fromUtf8(e.what());
                if (error.isEmpty()) error = QStringLiteral("an unnamed error");
            } catch (...) {
                error = QStringLiteral("an unknown error");
            }
            const double seconds = watch.ms() / 1000.0;
            QMetaObject::invokeMethod(this, [this, error, seconds, done] { finish(error, seconds, done); },
                                      Qt::QueuedConnection);
        },
        Qt::QueuedConnection);
}

void Session::finish(const QString &error, double seconds, const std::function<void(const QString &)> &done) {
    const bool mine = busy();
    took_ = seconds;
    running_ = aside_ = computing_ = false;
    longTimer_.stop();
    uvRefitted_ = mine && !sameCamera(ws_.uvView, standIn_[1].was);
    for (const bool right : {false, true}) {
        if (!mine) break;
        ViewState &real = camera(right);
        const StandIn &s = standIn_[right];
        if (!sameCamera(real, s.was)) continue;
        real.cx = s.now.cx;
        real.cy = s.now.cy;
        real.zoom = s.now.zoom;
    }
    if (longShown_) {
        longShown_ = false;
        emit busyChanged();
    }
    // What the handlers of its signals ask for waits until all of them have been
    // told.
    draining_ = true;
    nested_ = 0;
    done(error);
    draining_ = false;
    drain();
}

void Session::whenIdle(std::function<void()> f) {
    // What is asked for by something in its turn is a part of it, and comes
    // before whatever was asked for after it.
    if (draining_) waiting_.insert(waiting_.begin() + nested_++, std::move(f));
    else waiting_.push_back(std::move(f));
    drain();
}

void Session::drain() {
    if (draining_) return;
    draining_ = true;
    while (idle() && !waiting_.empty()) {
        const std::function<void()> f = std::move(waiting_.front());
        waiting_.pop_front();
        nested_ = 0;
        f();
    }
    draining_ = false;
}

void Session::aside(std::function<void()> work, std::function<void()> done) {
    // Behind everything else, also when the `done` of the last one asks for it:
    // what somebody wants to see does not wait for a page of thumbnails.
    waiting_.push_back([this, work = std::move(work), done = std::move(done)] {
        run(QString(), work, [done](const QString &) { done(); });
        aside_ = true;
        longTimer_.stop();
    });
    drain();
}

// ── the model ────────────────────────────────────────────────────────────────

void Session::open(const QString &path, double h, const QString &method) {
    endRun();
    whenIdle([this, path, h, method] {
        if (!mayLeaveMode()) return;
        auto next = std::make_shared<Model>();
        run(tr("Opening %1").arg(QFileInfo(path).fileName()),
            [next, path, h] {
                *next = Model::read(path.toStdString());
                if (h > 0.0 && next->domain) next->triangulate(h);
            },
            [this, next, path, method](const QString &error) {
                if (!error.isEmpty()) {
                    emit failed(tr("%1 could not be opened").arg(QFileInfo(path).fileName()), error);
                    return;
                }
                // The size a model is meshed at is a habit more than a property
                // of the model: the next one opens on the last one's.
                if (!next->mesh) next->h = ws_.model.h;
                setModel(std::move(*next));
                const ModeInfo *info = method.isEmpty() ? nullptr : findMode(method.toStdString());
                if (info && ws_.model.mesh) choose(*info);
            });
    });
}

void Session::reload() {
    endRun();
    whenIdle([this] {
        if (!ws_.model.open()) return;
        const double h = ws_.model.domain && ws_.model.mesh ? ws_.model.h : 0.0;
        open(QString::fromStdString(ws_.model.path), h);
    });
}

void Session::clear() {
    endRun();
    whenIdle([this] {
        if (!mayLeaveMode()) return;
        Model none;
        none.h = ws_.model.h;
        setModel(std::move(none));
    });
}

void Session::setModel(Model m) {
    leaveMode();
    ws_.changeUnit(ws_.model.unit(), m.unit());
    ws_.model = std::move(m);
    ws_.log.clear();

    const Model &now = ws_.model;
    if (now.domain) {
        int interfaces = 0;
        for (const DomainCurve &c : now.curves) interfaces += c.otherMaterial != 0;
        std::ostringstream oss;
        oss << "Loaded model: " << now.domain->regions().size() << " region(s), " << now.curves.size()
            << " curve(s), " << interfaces << " of them shared";
        ws_.log.log(oss.str());
    }
    if (now.mesh) {
        std::ostringstream oss;
        if (now.domain) oss << "Meshed at h = " << now.h << ": ";
        else oss << "Loaded mesh: ";
        oss << now.mesh->triangles.size() << " triangles, " << now.mesh->vertices.size() << " vertices";
        ws_.log.log(oss.str());
    }
    fitCameras();
    emit modelChanged();
    emit changed();
    emit frameNeeded();
}

void Session::meshModel(double h) {
    endRun();
    whenIdle([this, h] {
        if (!ws_.model.domain) return;
        auto next = std::make_shared<Model>(ws_.model);
        run(tr("Meshing at h = %1").arg(h), [next, h] { next->triangulate(h); },
            [this, next](const QString &error) {
                if (!error.isEmpty()) {
                    ws_.log.log("[Mesh] FAILED: " + error.toStdString());
                    emit failed(tr("The model could not be meshed"), error);
                    return;
                }
                leaveMode();
                ws_.model = std::move(*next);
                std::ostringstream oss;
                oss << "Meshed at h = " << ws_.model.h << ": " << ws_.model.mesh->triangles.size()
                    << " triangles, " << ws_.model.mesh->vertices.size() << " vertices in "
                    << formatMs(1000.0 * took_);
                ws_.log.log(oss.str());
                emit modelChanged();
                emit changed();
                emit frameNeeded();
            });
    });
}

// ── the method ───────────────────────────────────────────────────────────────

bool Session::mayLeaveMode() {
    double spent = computing_ ? busySeconds() : 0.0;
    for (const auto &[stage, seconds] : seconds_) spent += seconds;
    return !mode_ || spent < 60.0 || mayEnd(spent);
}

void Session::leaveMode() {
    mode_.reset();
    offers_ = {};
    // The next one's parameter domain is another picture, and how closely this
    // one's was looked at says nothing about it.
    ws_.uvView.zoom = 1.0;
    cameras_.clear();
    seconds_.clear();
    nudge_.stop();
    row_ = -1;
}

void Session::clearResults() {
    results_.clear();
    row_ = -1;
    emit resultsChanged();
}

void Session::record(Result r) {
    r.model  = ws_.model.name;
    r.path   = QFileInfo(QString::fromStdString(ws_.model.path)).absoluteFilePath().toStdString();
    r.h      = ws_.model.domain ? ws_.model.h : 0.0;
    r.method = mode_->runName();
    r.stage  = mode_->stageName(mode_->furthest());
    for (const auto &[stage, seconds] : seconds_) r.seconds += seconds;
    if (row_ < 0) {
        row_ = static_cast<int>(results_.size());
        rowFrom_ = mode_->stage();
        results_.emplace_back();
    }
    results_[row_] = std::move(r);
    emit resultsChanged();
}

void Session::choose(const ModeInfo &info) {
    endRun();
    whenIdle([this, &info] {
        if (!ws_.model.mesh || !mayLeaveMode()) return;
        // The one that is running stays until the new one has started: a
        // method that opens with a dialog can still be backed out of.
        std::unique_ptr<Mode> m = info.create(ws_);
        m->info_ = &info;
        bool started = false;
        if (!call([&] { started = m->start(); }) || !started) return;
        leaveMode();
        mode_ = std::move(m);
        ws_.log.log(info.name + ": " + info.summary);
        noteStage(0);
        compute();
    });
}

void Session::restart() {
    endRun();
    whenIdle([this] {
        if (!mode_ || !mayLeaveMode()) return;
        leaveMode();
        fitCameras();
        ws_.log.log("Back to the model. Settings are kept.");
        emit changed();
        emit frameNeeded();
    });
}

void Session::next() {
    endRun();
    whenIdle([this] {
        if (!mode_) return;
        if (mode_->stage() < mode_->furthest()) lookAt(mode_->stage() + 1);
        else command([this] { mode_->advance(); });
    });
}

void Session::previous() {
    endRun();
    whenIdle([this] {
        if (mode_) lookAt(mode_->stage() - 1);
    });
}

void Session::showStage(int s) {
    endRun();
    whenIdle([this, s] { lookAt(s); });
}

void Session::lookAt(int s) {
    if (!mode_ || s < 1 || s > mode_->furthest() || s == mode_->stage()) return;
    command([this, s] { mode_->setStage(s); }, false);
}

void Session::perform(const Action &action) {
    endRun();
    // Looked up again when its turn comes: the mode it was offered by may be
    // gone by then, or no longer offer it.
    whenIdle([this, key = action.key, label = action.label] {
        if (!mode_) return;
        for (const Action &a : actions())
            if (a.key == key && (key || a.label == label)) {
                command(a.run, !a.on.has_value());
                return;
            }
    });
}

std::vector<Action> Session::actions() {
    std::vector<Action> all = mode_->actions();
    std::set<int> taken = ownKeys_;
    for (Action &a : all) {
        if (!a.key || taken.insert(a.key).second) continue;
        const std::string what = mode_->info().name + ": \"" + a.label + "\" asks for a key that is taken, and goes without";
        if (told_.insert(what).second) std::cerr << "[Viewer] " << what << "\n";
        a.key = 0;
    }
    return all;
}

void Session::runToEnd() {
    // From now, though its turn may come later: asked for during a stage, it can
    // be taken back before the stage has ended.
    toEnd_ = true;
    emit busyChanged();
    whenIdle([this] {
        if (!toEnd_) return;
        if (!mode_ || mode_->stage() >= mode_->stageCount()) return stopRunning();
        command([this, s = mode_->furthest()] {
            mode_->setStage(s);
            // An animation is let run out first, and then goes on from its own end.
            if (moving()) return;
            // Where every stage has been run already, the last one is not run again.
            if (s < mode_->stageCount()) mode_->advance();
            if (mode_->stage() == s) toEnd_ = false;
        });
    });
}

void Session::stopRunning() {
    endRun();
    emit changed();
}

void Session::endRun() {
    if (!toEnd_) return;
    toEnd_ = false;
    emit busyChanged();      // during a stage too, where its button has said "Stop"
}

bool Session::call(const std::function<void()> &f) {
    inCommand_ = true;
    ws_.unattended = toEnd_;
    QString error;
    try {
        f();
    } catch (const std::exception &e) {
        error = QString::fromUtf8(e.what());
        if (error.isEmpty()) error = tr("an unnamed error");
    } catch (...) {
        error = tr("an unknown error");
    }
    ws_.unattended = false;
    inCommand_ = false;
    if (error.isEmpty()) return true;
    ws_.log.log("[FAILED] " + error.toStdString());
    emit failed(tr("That did not work"), error);
    return false;
}

void Session::command(const std::function<void()> &f, bool makes) {
    const int before = mode_->stage();
    const ViewState left = ws_.uvView;
    cameras_[before] = {left, uvHome_};
    mode_->remadeFrom_ = 0;
    mode_->rewound_    = false;
    call(f);

    const int now = mode_->stage();
    noteStage(before);
    // A command that went back to make something again took the stages after it
    // with it, and where they had been looked at from.
    cameras_.erase(cameras_.upper_bound(mode_->furthest()), cameras_.end());
    seconds_.erase(seconds_.upper_bound(mode_->furthest()), seconds_.end());
    // What is made again is timed again.
    if (const int from = mode_->remadeFrom_; from && from <= now)
        seconds_.erase(seconds_.lower_bound(from), seconds_.upper_bound(now));
    // Back to where the row began or before it: another seed, another
    // connectivity, and so a row of its own beside the last.
    if (mode_->rewound_ && mode_->furthest() <= rowFrom_) row_ = -1;
    if (!sameCamera(left, ws_.uvView)) {
        uvHome_ = ws_.uvView;                      // the command refitted it itself
    } else if (const auto kept = cameras_.find(now); now != before && kept != cameras_.end()) {
        ws_.uvView = kept->second.now;
        uvHome_ = kept->second.home;
    }
    compute(false, makes);
}

void Session::noteStage(int before) {
    // The transcript on the terminal, which outlives the window.
    const int now = mode_->stage();
    if (now != before)
        std::cerr << "[Viewer] " << mode_->info().name << " Phase " << mode_->stageLabel(now) << "\n";
}

void Session::compute(bool step, bool makes) {
    nudge_.stop();
    if (!step) {
        // The mode is not to be asked yet (Offers), and the name of the stage
        // after this one is enough to go on to it.
        const int s = mode_->stage();
        const bool on = s < mode_->stageCount() && mode_->blocked().empty();
        offers_.next = on ? "Next: " + mode_->stageName(s + 1) : std::string();
        emit changed();
    }
    ws_.unattended = toEnd_;
    struct Made {
        double seconds = 0.0;
        std::optional<Result> result;
    };
    const auto made = std::make_shared<Made>();
    computing_ = true;
    run(QString::fromStdString(mode_->stageName(mode_->stage())),
        [this, made, makes] {
            // Less what its dialogs were open for, which is nobody's computing,
            // and what it did for an earlier stage.
            const Stopwatch watch;
            mode_->elsewhere_ = 0.0;
            mode_->caughtUp_.clear();
            const auto spent = [&] { return std::max(0.0, watch.ms() / 1000.0 - mode_->elsewhere_); };
            try {
                mode_->compute();
            } catch (...) {
                made->seconds = spent();
                throw;
            }
            made->seconds = spent();
            // Behind the last stage reached there is nothing new, whatever was
            // pressed: what makes results again makes its stage the last one.
            if (!makes || moving() || mode_->stage() < mode_->furthest()) return;
            // Blocks that cannot be graded are blocks all the same.
            try {
                if (Result r; grader_.grade(*mode_, ws_.model.mesh, r)) made->result = std::move(r);
            } catch (const std::exception &e) {
                ws_.log.log(std::string("[Results] not graded: ") + e.what());
            }
        },
        [this, made](const QString &error) {
            ws_.unattended = false;
            const int s = mode_->stage();
            const std::optional<double> own = mode_->ownSeconds();
            seconds_[s] = own ? *own : seconds_[s] + made->seconds;
            for (const auto &[stage, seconds] : mode_->caughtUp_) seconds_[stage] += seconds;
            if (made->result) record(std::move(*made->result));
            if (!error.isEmpty()) mode_->block(mode_->stageName(s) + " failed", error.toStdString());
            if (uvRefitted_) uvHome_ = ws_.uvView;
            offers_ = {mode_->nextLabel(), actions(), mode_->hasQuadMesh(), mode_->blockShape() != nullptr};
            if (!moving() && (!mode_->blocked().empty() || s >= mode_->stageCount())) toEnd_ = false;
            if (moving() || toEnd_) nudge_.start();
            emit changed();
            emit frameNeeded();
        });
}

bool Session::moving() const { return mode_ && mode_->blocked().empty() && mode_->animating(); }

void Session::framePainted() {
    if (busy() || !mode_) return;
    if (!moving() && !toEnd_) return;
    if (!idle() || draining_) {
        nudge_.start();
        return;
    }
    if (moving()) return compute(true);
    // "Run All": on from here, unless there is nowhere further to go.
    command([this, s = mode_->stage()] {
        mode_->advance();
        if (mode_->stage() == s) toEnd_ = false;
    });
}

ViewState &Session::camera(bool parameterDomain) {
    if (busy()) return standIn_[parameterDomain].now;
    return parameterDomain ? ws_.uvView : ws_.view;
}

void Session::fitCameras() {
    const Bounds &b = ws_.model.bounds;
    const double dx = b.maxx - b.minx, dy = b.maxy - b.miny;
    const double extent = std::max(dx, dy) > 0.0 ? std::max(dx, dy) : 1.0;
    ViewState &v = ws_.view;
    v.cx = 0.5 * (b.minx + b.maxx);
    v.cy = 0.5 * (b.miny + b.maxy);
    v.baseW = dx + 0.2 * extent;
    v.baseH = dy + 0.2 * extent;
    v.zoom  = 1.0;
    if (mode_ && mode_->split() == Split::Separate) {
        const int w = ws_.uvView.fbw, h = ws_.uvView.fbh;
        ws_.uvView = uvHome_;
        ws_.uvView.fbw = w;
        ws_.uvView.fbh = h;
    }
}

void Session::fitView() {
    whenIdle([this] {
        fitCameras();
        emit frameNeeded();
    });
}

} // namespace viewer
