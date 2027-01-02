#ifndef __VIEWER_MODE_HXX__
#define __VIEWER_MODE_HXX__

// Mode.hxx -- one method in the viewer.
//
// A Mode is a method cut into stages: the bare mesh first, then whatever the
// method goes through on its way to what it makes, each stage a picture. The
// window around it -- the menus, the stage list, the buttons, the log, the
// legends, the figures, the threads -- is the same for all of them and is
// built from what the functions below return.
//
// Adding a method takes one new file, src/viewer/modes/FOOMode.cxx, and no
// change to any other (CMake globs the folder). The whole of a small one:
//
//     namespace viewer { namespace {
//
//     enum class FOOPhase { MeshOnly = 1, Field, Blocks };   // in the order of the
//                                                            // names at the bottom
//     class FOOMode : public StagedMode<FOOPhase> {
//     public:
//         using StagedMode::StagedMode;
//
//         void compute() override {                     // on the worker thread
//             if (phase_ >= Phase::Field && !foo_) {
//                 unblock();                            // this may be another try
//                 foo_.emplace(mesh_);
//                 console_.log("[FOO] " + std::to_string(foo_->size()) + " things");
//             }
//         }
//         void draw() override {                        // with GL current
//             drawMesh(*mesh_);
//             if (phase_ >= Phase::Field && foo_) drawFoo(*foo_);
//         }
//     private:
//         std::optional<FOO> foo_;
//     };
//
//     const RegisterMode<FOOMode> registered({"=", "FOO", "what it does in one line",
//                                             "the paper, and what the model has to be",
//                                             {"mesh", "cross field", "blocks"}});
//     }}
//
// A method that ends in a quadrilateral mesh derives from MeshingMode, or from
// BlockMode when it meshes a BlockDecomposition (MeshingMode.hxx), and gets
// the last two stages, their dialogs, pictures and reports with it.
//
// Two rules, and they are what keeps the rest of this simple:
//
//   Lifetime. A Mode is made when its method is chosen and destroyed by a
//   restart, so every member starts out as it is declared and there is no
//   reset to write. What should survive goes into workspace settings:
//   `FOOSettings &settings_ = ws_.settings<FOOSettings>();`
//
//   Threads. compute() runs on the worker thread and everything else on the
//   GUI thread, never at the same time: while compute() runs the window shows
//   the last picture and holds every command back. So compute() may take as
//   long as it needs and touch any member without a lock, but no widget; a
//   stage that needs an answer in the middle of its run opens its dialog
//   through ask(). draw() and the other queries may read any member, but are
//   called for every frame and must not solve anything. They are asked about a
//   stage once its compute() has returned, even if that failed: what it was to
//   make may not be there. (stageName() can be asked at any time, and the
//   blocks and the mesh are asked for on the worker too, to be graded.)

#include <chrono>
#include <functional>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "viewer/Legend.hxx"
#include "viewer/Workspace.hxx"

class BlockDecomposition;
namespace geom { class Shape; }

namespace viewer {

class Mode;

// What the window knows about a method before it is running.
struct ModeInfo {
    // The key that chooses it, "2", and with it its place in the lists; empty
    // for none. The window has C, X, R, F, H, B, S, Q and ? for itself, and a
    // method that asks for one of them, or for another's, is left without.
    std::string key;
    std::string name;                  // "ZIPLINE", in the lists, the log and the figures' names
    std::string summary;               // one line, under the name in the lists
    std::string details;               // the tooltip: the paper, what the model has to be
    std::vector<std::string> stages;   // their names, "mesh" first, without numbers
    std::function<std::unique_ptr<Mode>(Workspace &)> create{};   // RegisterMode's
};

// Every method, in the order of the keys on the keyboard, those with none last.
const std::vector<ModeInfo> &modes();
const ModeInfo *findMode(const std::string &nameOrKey);
void registerMode(ModeInfo info);
// Takes the keys the window has itself off the methods that ask for them, with
// a word on the terminal.
void withholdKeys(const std::function<bool(const std::string &)> &taken);

template <class M> struct RegisterMode {
    explicit RegisterMode(ModeInfo info) {
        info.create = [](Workspace &ws) { return std::make_unique<M>(ws); };
        registerMode(std::move(info));
    }
};

// Something the stage on screen can do besides going on to the next one: a
// button in the side panel, an entry in the Stage menu and a key, all three.
struct Action {
    // A Qt::Key, or 0 for none. One of the window's own (ModeInfo::key) or of an
    // action before it in the list counts as none.
    int key = 0;
    std::string label;           // what pressing it does, as it stands now
    std::string tip;
    std::function<void()> run;   // on the GUI thread; a compute() follows it
    // A switch and which way it is, or none for a plain button.
    std::optional<bool> on{};
};

// How the picture is divided, which decides where a drag or a scroll lands.
enum class Split {
    None,
    Separate,    // the model left, its parameter domain right, each with a camera of its own
    Together     // the model in both halves, moved as one
};

// How far something has come that takes more than one frame.
struct Progress {
    double fraction = 0.0;
    std::string label;
};

class Mode {
public:
    explicit Mode(Workspace &workspace)
        : ws_(workspace), console_(ws_.log), view_(ws_.view), uvView_(ws_.uvView), meshSettings_(ws_.mesh),
          showInterfaces_(ws_.showInterfaces), showMaterialFill_(ws_.showMaterialFill), mesh_(ws_.model.mesh),
          multiMaterial_(ws_.model.multiMaterial()), bounds_(ws_.model.bounds),
          avgEdge_(ws_.model.avgEdge), scale_(ws_.model.glyphScale) {}
    virtual ~Mode() = default;
    Mode(const Mode &) = delete;
    Mode &operator=(const Mode &) = delete;

    const ModeInfo &info() const { return *info_; }

    // ── the stages ───────────────────────────────────────────────────────────
    // Numbered from 1, the bare mesh. StagedMode below has the first two.
    virtual int  stage() const = 0;
    virtual void setStage(int s) = 0;
    int stageCount() const { return static_cast<int>(info().stages.size()); }
    // The last one reached, which is where the results end: any stage up to it
    // can be looked at again without computing anything.
    int furthest() const { return furthest_; }
    // A stage's name; for a stage that is not always the same one, its name now.
    virtual std::string stageName(int s) const { return info().stages.at(s - 1); }
    // "3) MBO stepping", as the log and the figures' names have it.
    std::string stageLabel(int s) const { return std::to_string(s) + ") " + stageName(s); }

    // ── commands, on the GUI thread ──────────────────────────────────────────
    // The method has just been chosen: the place for a dialog it cannot start
    // without. False leaves it unchosen again.
    virtual bool start() { return true; }
    // On to the next stage, asking whatever that stage has to ask first. At the
    // last stage, whatever there is to do again there. Nowhere from a stage that
    // failed or refused, which has nothing to go on with.
    virtual void advance() {
        if (stage() < stageCount() && blocked().empty()) enter(stage() + 1);
    }
    // What advance() would do, for the button: empty when it would do nothing.
    virtual std::string nextLabel() const {
        return stage() < stageCount() && blocked().empty() ? "Next: " + stageName(stage() + 1) : std::string();
    }
    // What else the stage on screen can do. One that makes results again drops
    // the old ones and calls rewind() with the stage they belong to.
    virtual std::vector<Action> actions() { return {}; }

    // ── on the worker thread ─────────────────────────────────────────────────
    // Whatever the current stage needs that is not there yet. Called after
    // every command, and again after every painted frame while animating().
    // What it throws is reported as the stage's failure, which stands like any
    // other block() until the stage is made again.
    virtual void compute() = 0;

    // ── for the picture, on the GUI thread ───────────────────────────────────
    // Whether the stage is still moving: compute() has more to do and every
    // call of it makes a frame. Not asked of a stage that has failed.
    virtual bool animating() const { return false; }
    // What the stage has taken so far, in seconds, where the work is done on a
    // thread of the mode's own and compute() only asks it how far it has come.
    // Otherwise the session adds up what compute() took.
    virtual std::optional<double> ownSeconds() const { return std::nullopt; }
    // The scene, in the model's units, with view_ already applied: with what
    // Render.hxx has, or in OpenGL 2.1. Colours, line widths and point sizes go
    // through color3f(), color4f(), lineWidth() and pointSize() of Export.hxx
    // and never through glColor() and the like: they are what keeps a pale line
    // visible on the white canvas and gives the figures the screen's widths.
    virtual void draw() = 0;
    virtual std::vector<Legend> legends() const { return {}; }
    // draw() divides the window itself, with drawHalf(): the left half on view_,
    // and the right one on uvView_ when they are Separate and on view_ when not.
    // The stage that makes the picture on the right puts uvView_ on it, its
    // centre, its size and a zoom of 1: computeLayoutBounds() in Render.hxx.
    virtual Split split() const { return Split::None; }
    // What the picture, or each half of a split one, is a picture of.
    virtual std::string caption(bool /*rightHalf*/) const { return {}; }
    virtual std::optional<Progress> progress() const { return std::nullopt; }

    // ── what it has made, for the window to write to a file and to grade ─────
    // As far as the stage on screen goes, and null or false where it has none.
    // mesh() is the triangle mesh it runs on, which the rest is a result of.
    const std::shared_ptr<Mesh> &mesh() const { return mesh_; }
    // What this run goes by in the results: the method, and what sets it apart
    // from another run of the same one where the method alone does not say.
    virtual std::string runName() const { return info().name; }
    virtual const BlockDecomposition *decomposition() const { return nullptr; }
    // The blocks on splines, from a method that fits them.
    virtual const geom::Shape *blockShape() const { return nullptr; }
    virtual bool hasQuadMesh() const { return false; }
    virtual mesh::QuadMesh quadMesh() const { return {}; }

    // Why the stage has nothing to show, in one clause, or empty. Kept over the
    // picture and not only in the log, where a stage that refuses says so among
    // a dozen other lines. The stages before the one that refused are as good as
    // they were, and have none.
    std::string blocked() const { return stage() >= blockedAt_ ? blocked_ : std::string(); }
    // The stage it was, or 0.
    int refused() const { return blocked_.empty() ? 0 : blockedAt_; }

protected:
    // ── what a stage calls ───────────────────────────────────────────────────
    void enter(int s) {
        setStage(s);
        if (s > furthest_) furthest_ = s;
        remadeFrom_ = s;
    }
    // Back to a stage whose results are about to be made again, with everything
    // after it gone, and what the stages from there on had refused with it. That
    // is the stage to look at; `from` is the first whose work is done again,
    // where it is another: one before `s`, or the next if `s` keeps what it has.
    void rewind(int s, int from = 0) {
        setStage(s);
        furthest_   = s;
        remadeFrom_ = from ? from : s;
        rewound_    = true;
        if (blockedAt_ >= s) unblock();
    }
    // A stage that has nothing to hand the one after it: in the log, on the
    // terminal, and over the picture for as long as it is true. No stage after it
    // is offered. A stage that runs clears it first, with unblock().
    void block(const std::string &stage, const std::string &what);
    void unblock() { blocked_.clear(); }
    // A dialog, from compute() or from a command: runs `dialog` on the GUI
    // thread and returns what it returned.
    bool ask(const std::function<bool()> &dialog) const;
    // Work of an earlier stage that has to be finished first, like the rest of a
    // field that was still stepping when 'c' was pressed. Its seconds are that
    // stage's, and stay when the one that calls this is made again.
    void catchUp(int s, const std::function<void()> &work);
    // A switch for the side panel. The two that several modes have:
    // showInterfaces_ on 'i' and showMaterialFill_ on 'm'.
    static Action toggle(int key, const std::string &label, bool &flag, const std::string &tip = {}) {
        return {key, label, tip, [&flag] { flag = !flag; }, flag};
    }
    Action interfaceToggle() const;
    Action materialToggle() const;

    // ── what draw() calls ────────────────────────────────────────────────────
    // The framebuffer in pixels, the whole of it also when the window is split.
    int fbw() const { return view_.fbw; }
    int fbh() const { return view_.fbh; }
    // One half of a split window: its viewport and `world`'s projection, then
    // the drawing, then the whole window back. Draw the left half first; the
    // right one adds the line between them.
    void drawHalf(bool rightHalf, const ViewState &world, const std::function<void()> &scene) const;
    // What a length of the left world has to be multiplied by to look as long
    // in the right one. The two halves are fitted to different boxes, and a
    // marker that stands for the same thing in both should have one size.
    double rightHalfScale() const;

    Workspace &ws_;
    Log       &console_;
    ViewState &view_, &uvView_;
    MeshSettings &meshSettings_;
    bool &showInterfaces_, &showMaterialFill_;

    // The mesh the method runs on. The model's own unless the mode replaces it
    // for itself, as the pipelines do when they cut circular inclusions out.
    std::shared_ptr<Mesh> mesh_;
    // Whether its triangles are of more than one material.
    const bool multiMaterial_;
    const Bounds bounds_;
    const double avgEdge_, scale_;

private:
    friend class Session;
    const ModeInfo *info_ = nullptr;   // set by Session before start()
    int furthest_ = 1;
    // Since Session last cleared them: the first stage that is to be made, for
    // the first time or again, or 0; and whether the mode went back for that.
    int  remadeFrom_ = 0;
    bool rewound_ = false;
    // The seconds of this compute() that are not its stage's: those ask() has
    // waited for its answers, and catchUp()'s, by the stage they belong to.
    mutable double elsewhere_ = 0.0;
    std::map<int, double> caughtUp_;
    std::string blocked_;
    int blockedAt_ = 1;
};

// The stages as an enum of the mode's own, counted from 1 in the order of
// ModeInfo::stages.
template <class PhaseEnum, class Base = Mode> class StagedMode : public Base {
public:
    using Base::Base;
    using Phase = PhaseEnum;
    int  stage() const final { return static_cast<int>(phase_); }
    void setStage(int s) final { phase_ = static_cast<Phase>(s); }

protected:
    void enter(Phase p) { Base::enter(static_cast<int>(p)); }
    void rewind(Phase p) { Base::rewind(static_cast<int>(p)); }
    void rewind(Phase p, Phase from) { Base::rewind(static_cast<int>(p), static_cast<int>(from)); }
    void catchUp(Phase p, const std::function<void()> &work) { Base::catchUp(static_cast<int>(p), work); }
    Phase phase_ = static_cast<Phase>(1);
};

// "12.34 ms", as every stage reports what it took.
std::string formatMs(double ms);

// The time since it was made.
class Stopwatch {
public:
    double ms() const {
        return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start_).count();
    }
    std::string text() const { return formatMs(ms()); }

private:
    std::chrono::steady_clock::time_point start_ = std::chrono::steady_clock::now();
};

} // namespace viewer

#endif // __VIEWER_MODE_HXX__
