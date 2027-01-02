#include "viewer/Mode.hxx"

#include "viewer/Export.hxx"
#include "viewer/GL.hxx"
#include "viewer/Interaction.hxx"

#include <QtCore/qnamespace.h>

#include <algorithm>
#include <cctype>
#include <iomanip>
#include <iostream>
#include <sstream>

namespace viewer {

// ── the list of methods ──────────────────────────────────────────────────────

namespace {

// Filled by the RegisterMode objects, which are constructed before main() in an
// order the linker chooses. Hence a function's static, and hence the sort.
std::vector<ModeInfo> &registry() {
    static std::vector<ModeInfo> all;
    return all;
}

size_t keyboardRank(const ModeInfo &m) {
    static const std::string row = "1234567890-=";
    return m.key.empty() ? row.size() + 1 : std::min(row.find(m.key), row.size());
}

void sortByKey() {
    std::sort(registry().begin(), registry().end(), [](const ModeInfo &a, const ModeInfo &b) {
        const size_t ra = keyboardRank(a), rb = keyboardRank(b);
        return ra != rb ? ra < rb : a.name < b.name;
    });
}

} // namespace

void registerMode(ModeInfo info) {
    std::vector<ModeInfo> &all = registry();
    // A key two methods asked for would choose neither: Qt runs neither of two
    // that share a shortcut.
    for (const ModeInfo &m : all) {
        if (info.key.empty() || m.key != info.key) continue;
        std::cerr << "[Viewer] " << info.name << " asks for the key '" << info.key << "', which " << m.name
                  << " has: it is in the lists without one\n";
        info.key.clear();
    }
    all.push_back(std::move(info));
    sortByKey();
}

void withholdKeys(const std::function<bool(const std::string &)> &taken) {
    for (ModeInfo &m : registry()) {
        if (m.key.empty() || !taken(m.key)) continue;
        std::cerr << "[Viewer] " << m.name << " asks for the key '" << m.key
                  << "', which is the window's: it is in the lists without one\n";
        m.key.clear();
    }
    sortByKey();
}

const std::vector<ModeInfo> &modes() { return registry(); }

const ModeInfo *findMode(const std::string &nameOrKey) {
    auto lower = [](std::string s) {
        std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return std::tolower(c); });
        return s;
    };
    for (const ModeInfo &m : registry())
        if (m.key == nameOrKey || lower(m.name) == lower(nameOrKey)) return &m;
    return nullptr;
}

// ── what a stage calls ───────────────────────────────────────────────────────

void Mode::block(const std::string &stage, const std::string &what) {
    console_.log("[" + stage + "] " + what);
    std::cerr << "[Viewer] " << stage << ": " << what << "\n";
    blocked_   = stage + " -- " + what;
    blockedAt_ = this->stage();
}

bool Mode::ask(const std::function<bool()> &dialog) const {
    bool answer = false;
    const Stopwatch open;
    ws_.onGuiThread([&] { answer = dialog(); });
    elsewhere_ += open.ms() / 1000.0;
    return answer;
}

void Mode::catchUp(int s, const std::function<void()> &work) {
    const Stopwatch watch;
    const double before = elsewhere_;
    work();
    const double took = watch.ms() / 1000.0 - (elsewhere_ - before);
    caughtUp_[s] += took;
    elsewhere_ += took;
}

Action Mode::interfaceToggle() const {
    return toggle(Qt::Key_I, "Interface network", showInterfaces_,
                  "The curves between the materials and the nodes where they meet, over the picture.");
}

Action Mode::materialToggle() const {
    return toggle(Qt::Key_M, "Fill by material", showMaterialFill_,
                  "Every element filled in the colour of its material.");
}

// ── what draw() calls ────────────────────────────────────────────────────────

void Mode::drawHalf(bool rightHalf, const ViewState &world, const std::function<void()> &scene) const {
    const int w = fbw(), h = fbh(), half = w / 2;

    ViewState vs = world;
    vs.fbw = rightHalf ? w - half : half;
    vs.fbh = h;
    double worldW = 1.0, worldH = 1.0;
    computeWorldBox(vs, worldW, worldH);
    glViewport(rightHalf ? half : 0, 0, vs.fbw, h);
    glMatrixMode(GL_PROJECTION);
    glLoadIdentity();
    glOrtho(vs.cx - 0.5 * worldW, vs.cx + 0.5 * worldW, vs.cy - 0.5 * worldH, vs.cy + 0.5 * worldH, -1, 1);
    glMatrixMode(GL_MODELVIEW);
    glLoadIdentity();

    scene();

    glViewport(0, 0, w, h);
    if (rightHalf) {
        glMatrixMode(GL_PROJECTION);
        glLoadIdentity();
        glOrtho(0.0, w, 0.0, h, -1, 1);
        glMatrixMode(GL_MODELVIEW);
        glLoadIdentity();
        lineWidth(2.0f);
        color3f(0.55f, 0.55f, 0.55f);
        glBegin(GL_LINES);
        glVertex2f(static_cast<float>(half), 0.0f);
        glVertex2f(static_cast<float>(half), static_cast<float>(h));
        glEnd();
        lineWidth(1.0f);
    }
}

double Mode::rightHalfScale() const {
    ViewState left = view_, right = uvView_;
    left.fbw  = fbw() / 2;
    right.fbw = fbw() - left.fbw;
    left.fbh = right.fbh = fbh();
    double leftW = 1.0, leftH = 1.0, rightW = 1.0, rightH = 1.0;
    computeWorldBox(left, leftW, leftH);
    computeWorldBox(right, rightW, rightH);
    return leftW > 0.0 ? rightW / leftW : 1.0;
}

std::string formatMs(double ms) {
    std::ostringstream oss;
    oss << std::fixed << std::setprecision(2) << ms << " ms";
    return oss.str();
}

} // namespace viewer
