#ifndef __VIEWER_SESSION_HXX__
#define __VIEWER_SESSION_HXX__

// Session.hxx -- what is open, what is running on it, and who may touch it when.
//
// The window and the canvas ask for things here -- open this, choose that
// method, go on -- and are told when something has changed. Everything that can
// take time (reading a file, meshing it, a stage of a method) runs on one
// worker thread, so that the window stays a window during a solve of a minute:
// it moves, scrolls its log and says what it is waiting for.
//
// There are no locks around the model or the mode. Instead there is one rule:
// while busy(), they belong to the worker, and nobody on the GUI thread reads
// or writes them. Every command goes through whenIdle(), which runs it at once
// when nothing is running and otherwise as soon as what is running has ended,
// one after another and never one inside another; the signals below are only
// sent when the worker has let go again; and the canvas keeps the last picture
// on screen in between.

#include <QElapsedTimer>
#include <QObject>
#include <QString>
#include <QThread>
#include <QTimer>

#include <deque>
#include <functional>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <vector>

#include "viewer/Mode.hxx"
#include "viewer/Results.hxx"
#include "viewer/Workspace.hxx"

namespace viewer {

class Session : public QObject {
    Q_OBJECT
public:
    explicit Session(QObject *parent = nullptr);
    ~Session() override;

    Workspace &workspace() { return ws_; }
    const Model &model() const { return ws_.model; }
    // The method that is running, or null while the bare model is on screen.
    Mode *mode() const { return mode_.get(); }

    // Whether the worker has the model and the mode.
    bool busy() const { return running_ && !aside_; }
    // The same, once it has lasted long enough to be worth showing, and what it
    // is busy with. An animation is a hundred short computations a second, and
    // a window that greyed out its buttons for each of them would only flicker.
    bool busyForLong() const { return longShown_; }
    QString busyWith() const { return what_; }
    // Whether that is a stage of the method, rather than a file or a mesh.
    bool computing() const { return computing_; }
    double busySeconds() const { return since_.isValid() ? since_.elapsed() / 1000.0 : 0.0; }
    // What a stage of the running method has taken so far, in seconds.
    double stageSeconds(int s) const {
        const auto it = seconds_.find(s);
        return it == seconds_.end() ? 0.0 : it->second;
    }

    // What can be done with the running method, for the buttons and the menus.
    // The mode is asked once its stage has been computed, never on the way into
    // it, so that it may look in these at what the stage has made.
    struct Offers {
        std::string next;                // Mode::nextLabel(); during the stage, the name of the next one
        std::vector<Action> actions;     // less the keys that are somebody else's
        bool quadMesh = false, blockShape = false;
    };
    const Offers &offers() const { return offers_; }
    // The window's own keys. An action that asks for one of them, or for
    // another action's, goes without: Qt runs neither of two that share a key.
    void keepKeys(std::set<int> keys) { ownKeys_ = std::move(keys); }

    // What every run has come to, this one and the ones before it.
    const std::vector<Result> &results() const { return results_; }
    void clearResults();

    // ── commands ─────────────────────────────────────────────────────────────
    // The file replaces the model that is open, and nothing changes if it
    // cannot be read. `h` > 0 meshes a STEP model on the way in, and `method`
    // is then the one to start on it.
    void open(const QString &path, double h = 0.0, const QString &method = QString());
    void reload();
    void clear();
    void meshModel(double h);

    // Asked before a command that would end a method whose stages took long to
    // compute, with how many seconds that was. No, and the command is dropped.
    std::function<bool(double)> mayEnd = [](double) { return true; };
    bool mayLeaveMode();        // whether it may end now, asked only where it took long

    void choose(const ModeInfo &info);
    void restart();              // back to the bare model, and to no method
    void next();                 // 'c'
    void previous();             // 'x'
    void showStage(int s);       // any stage that has been reached
    void perform(const Action &action);
    // Every stage that is left, each dialog taken as it would have opened, up
    // to the last one or the first that refuses, and each on screen before the
    // next begins. Any other command stops it, or stopRunning(): a stage that
    // is under way is finished first.
    void runToEnd();
    void stopRunning();
    bool runningToEnd() const { return toEnd_; }

    // Something small and unasked for, like a thumbnail, on the worker when it
    // has nothing else to do, and `done` here afterwards. It keeps off the model
    // and the mode, so it is not busy(); a command given meanwhile waits for it.
    void aside(std::function<void()> work, std::function<void()> done);

    // Runs `f` on the GUI thread the next time nobody else has the mode: now,
    // if that is now. Asked for from within another `f`, it is that one's next
    // step, before anything asked for since.
    void whenIdle(std::function<void()> f);

    // A camera to look through and to move, at any time: the workspace's own,
    // or a stand-in for as long as the worker has that one, which takes its
    // place afterwards unless the stage has set a new one meanwhile.
    ViewState &camera(bool parameterDomain);
    // The model's camera on the whole model, and the parameter domain's back
    // where its stage had put it.
    void fitView();

    // The canvas has put a frame on screen: the next step of an animation, or
    // the next stage of them all, may be computed.
    void framePainted();

signals:
    void modelChanged();                 // another file, another mesh, or none
    void changed();                      // stage, actions, results: what the panels show
    void frameNeeded();                  // the picture is out of date
    void busyChanged();                  // busyForLong() is not what it was, or runningToEnd()
    void failed(const QString &title, const QString &message);
    void resultsChanged();

private:
    // `work` on the worker, then `done` here with what it threw, or "".
    void run(const QString &what, std::function<void()> work, std::function<void(const QString &)> done);
    void finish(const QString &error, double seconds, const std::function<void(const QString &)> &done);
    void fitCameras();
    // Calls into the mode from this thread: no one else's turn until it
    // returns, whatever dialogs it opens. False when it threw, which has been
    // reported.
    bool call(const std::function<void()> &f);
    // A command on the running mode: the call, and then a compute() for
    // whatever it asked of the mode. `makes` when that may be something new to
    // grade, which a switch of the picture is not.
    void command(const std::function<void()> &f, bool makes = true);
    void lookAt(int s);
    // The mode's compute() on the worker; `step` for the next of an animation,
    // which changes nothing the panels would have to show before it has run.
    void compute(bool step = false, bool makes = true);
    // Whether the stage goes on by itself. One that failed does not: it would
    // fail again at every frame.
    bool moving() const;
    void record(Result r);
    std::vector<Action> actions();
    void drain();
    void setModel(Model m);
    void leaveMode();
    void noteStage(int before);
    void endRun();                       // no more of runToEnd()
    bool idle() const { return !running_ && !inCommand_; }

    Workspace ws_;
    std::unique_ptr<Mode> mode_;
    Offers offers_;
    std::set<int> ownKeys_;
    std::set<std::string> told_;         // of a key that was not given

    QThread  worker_;
    QObject *workerSide_ = nullptr;      // lives on worker_, to post to
    bool running_ = false, aside_ = false, inCommand_ = false, draining_ = false;
    bool longShown_ = false, toEnd_ = false;
    std::deque<std::function<void()>> waiting_;
    int nested_ = 0;                     // how many of the first were asked for by the one whose turn it is
    QString what_;
    bool computing_ = false;
    QElapsedTimer since_;
    QTimer  longTimer_;                  // from running_ to longShown_
    QTimer  nudge_;                      // framePainted() in a window that is not painted

    // Where the parameter domain's camera was left at each stage, and where the
    // stage had put it to begin with. Stages set uvView and never look back, so
    // going back to one has to bring its camera with it.
    struct Camera { ViewState now, home; };
    std::map<int, Camera> cameras_;
    ViewState uvHome_;
    struct StandIn { ViewState was, now; } standIn_[2];
    bool uvRefitted_ = false;            // by the stage that has just run
    double took_ = 0.0;                  // and what it took on the worker
    std::map<int, double> seconds_;

    Grader grader_;                      // the worker's
    std::vector<Result> results_;
    // The running method's row in results_, once it has one, and the stage that
    // began it.
    int row_ = -1, rowFrom_ = 0;
};

} // namespace viewer

#endif // __VIEWER_SESSION_HXX__
