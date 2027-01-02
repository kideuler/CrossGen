#include "viewer/MainWindow.hxx"

#include "geom/Topology.hxx"
#include "mesh/QuadMesh.hxx"
#include "viewer/Canvas.hxx"
#include "viewer/Export.hxx"
#include "viewer/Drawer.hxx"
#include "viewer/LogPanel.hxx"
#include "viewer/Results.hxx"
#include "viewer/SettingsDialog.hxx"
#include "viewer/SidePanel.hxx"
#include "viewer/WelcomePage.hxx"

#include <QAction>
#include <QActionGroup>
#include <QApplication>
#include <QClipboard>
#include <QCloseEvent>
#include <QDesktopServices>
#include <QDialog>
#include <QDialogButtonBox>
#include <QDir>
#include <QDoubleSpinBox>
#include <QDragEnterEvent>
#include <QFileDialog>
#include <QFileInfo>
#include <QLabel>
#include <QLocale>
#include <QMenu>
#include <QMenuBar>
#include <QMessageBox>
#include <QMimeData>
#include <QPushButton>
#include <QScrollArea>
#include <QSettings>
#include <QSplitter>
#include <QStackedWidget>
#include <QStandardPaths>
#include <QStatusBar>
#include <QToolBar>
#include <QUrl>
#include <QVBoxLayout>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <set>

namespace viewer {

namespace {

constexpr int kRecent = 10;

bool isModel(const QString &file) {
    static const QStringList suffixes = {"step", "stp", "obj"};
    return suffixes.contains(QFileInfo(file).suffix().toLower());
}

// The models the repository comes with, by folder; empty for a viewer that is
// not on the machine it was built on.
std::vector<std::pair<QString, QStringList>> exampleModels() {
    std::vector<std::pair<QString, QStringList>> groups;
    const QDir root(QStringLiteral(CROSSGEN_DATA_DIR "/geometry"));
    for (const char *name : {"singlemat", "multimat"}) {
        const QDir folder(root.filePath(QLatin1String(name)));
        QStringList files;
        for (const QFileInfo &f : folder.entryInfoList({"*.step"}, QDir::Files, QDir::Name)) files << f.absoluteFilePath();
        if (!files.isEmpty()) groups.emplace_back(QLatin1String(name), files);
    }
    return groups;
}

// "Text (*.log *.txt)" -> log, txt
QStringList suffixesOf(const QString &kind) {
    QStringList all = kind.section(QLatin1Char('('), -1).section(QLatin1Char(')'), 0, 0).split(QLatin1Char(' '), Qt::SkipEmptyParts);
    for (QString &s : all) s.remove(QLatin1String("*."));
    return all;
}

// A save dialog, and the name of the file with the suffix of the kind that was
// picked: callers go by it. The dialog adds the suffix itself to a name that has
// none, and asks before it replaces a file; for "basin_h0.05", which has one and
// yet none of these, both are done here.
QString askWhere(QWidget *window, const QString &title, const QString &path, const QString &filters) {
    QFileDialog d(window, title, QFileInfo(path).absolutePath(), filters);
    d.setAcceptMode(QFileDialog::AcceptSave);
    d.selectFile(QFileInfo(path).fileName());
    QStringList known;
    for (const QString &kind : d.nameFilters()) known += suffixesOf(kind);
    const auto follow = [&d](const QString &kind) { d.setDefaultSuffix(suffixesOf(kind).value(0)); };
    follow(d.selectedNameFilter());
    QObject::connect(&d, &QFileDialog::filterSelected, &d, follow);
    while (d.exec() == QDialog::Accepted) {
        QString name = d.selectedFiles().value(0);
        if (name.isEmpty() || known.contains(QFileInfo(name).suffix().toLower())) return name;
        name += QLatin1Char('.') + suffixesOf(d.selectedNameFilter()).value(0);
        if (!QFileInfo::exists(name) ||
            QMessageBox::warning(window, title, MainWindow::tr("%1 already exists. Replace it?").arg(QFileInfo(name).fileName()),
                                 QMessageBox::Yes | QMessageBox::No, QMessageBox::No) == QMessageBox::Yes)
            return name;
    }
    return {};
}

// A name as a menu's text, where an ampersand would underline the letter after
// it.
QString inMenu(QString name) { return name.replace(QLatin1Char('&'), QLatin1String("&&")); }

bool writeText(const std::string &file, const QString &text) {
    std::ofstream out(file);
    out << text.toStdString();
    return static_cast<bool>(out.flush());
}

} // namespace

// ── the window ───────────────────────────────────────────────────────────────

MainWindow::MainWindow() : ws_(session_.workspace()) {
    QSettings settings;
    recent_ = settings.value("recent").toStringList();
    appearance_ = static_cast<theme::Appearance>(settings.value("appearance", 0).toInt());
    setLightBackground(settings.value("canvas/white", true).toBool());
    theme::apply(appearance_);

    ws_.window = this;
    setWindowIcon(theme::appIcon());
    setAcceptDrops(true);
    setMinimumSize(760, 520);

    // The canvas is there from the start, behind the welcome page: a window
    // that first gets an OpenGL widget later on is torn down and made again for
    // it.
    canvas_  = new Canvas(session_);
    welcome_ = new WelcomePage(session_);
    centre_  = new QStackedWidget;
    centre_->addWidget(welcome_);
    centre_->addWidget(canvas_);
    side_    = new SidePanel(session_);
    log_     = new LogPanel(ws_.log);
    results_ = new ResultsPanel;
    drawer_  = new Drawer;
    drawer_->addPage(tr("Log"), log_, {
        {tr("Copy"), {}, [this] { QApplication::clipboard()->setText(log_->text()); }},
        {tr("Save…"), {}, [this] {
             exportFile(tr("Save the log"), QString::fromStdString(ws_.model.name) + ".log", tr("Text (*.log *.txt)"), "log",
                        [this](const std::string &file) { return writeText(file, log_->text()); });
         }},
        {tr("Clear"), {}, [this] { ws_.log.clear(); }}});
    drawer_->addPage(tr("Results"), results_, {
        {tr("Copy"), tr("Copy the table, for a spreadsheet"),
         [this] { QApplication::clipboard()->setText(ResultsPanel::text(session_.results(), QLatin1Char('\t'))); }},
        {tr("Save…"), {}, [this] { exportResults(); }},
        {tr("Clear"), {}, [this] { session_.clearResults(); }}});

    down_ = new QSplitter(Qt::Vertical);
    down_->addWidget(centre_);
    down_->addWidget(drawer_);
    down_->setStretchFactor(0, 1);
    across_ = new QSplitter(Qt::Horizontal);
    across_->addWidget(side_);
    across_->addWidget(down_);
    across_->setStretchFactor(1, 1);
    // Away by their entries in the menu and not by dragging them shut, which
    // those entries could not undo.
    for (QSplitter *s : {across_, down_}) {
        s->setHandleWidth(1);
        for (int i : {0, 1}) s->setCollapsible(i, false);
    }
    setCentralWidget(across_);

    cursor_ = new QLabel(this);
    facts_  = new QLabel(this);
    statusBar()->addPermanentWidget(cursor_);
    statusBar()->addPermanentWidget(facts_);
    statusBar()->setSizeGripEnabled(false);

    buildMenus();
    buildToolBar();
    setIcons();
    auto *between = new QAction(this);
    between->setSeparator(true);
    canvas_->addActions({copy_, pdf_, png_, saveAs_, between, fit_, annotations_, white_});
    canvas_->setContextMenuPolicy(Qt::ActionsContextMenu);
    canvas_->setShowLegends(settings.value("canvas/legends", true).toBool());
    canvas_->setShowRulers(settings.value("canvas/rulers", true).toBool());
    legends_->setChecked(canvas_->showLegends());
    rulers_->setChecked(canvas_->showRulers());

    welcome_->setExamples(exampleModels());
    fillRecent();

    connect(side_, &SidePanel::meshRequested, this, &MainWindow::askMeshSize);
    connect(side_, &SidePanel::methodRequested, this, &MainWindow::chooseMethod);
    connect(welcome_, &WelcomePage::openRequested, this, &MainWindow::openDialog);
    connect(welcome_, &WelcomePage::fileRequested, this, [this](const QString &file) { openFile(file); });
    connect(canvas_, &Canvas::hovered, this, [this](double x, double y, bool inside) {
        cursor_->setText(inside && ws_.model.open() ? QStringLiteral("x %1   y %2").arg(x, 0, 'f', 4).arg(y, 0, 'f', 4)
                                                    : QString());
    });
    connect(&session_, &Session::modelChanged, this, &MainWindow::refreshModel);
    connect(&session_, &Session::changed, this, &MainWindow::refresh);
    connect(&session_, &Session::busyChanged, this, &MainWindow::refreshBusy);
    connect(&session_, &Session::resultsChanged, this, [this] {
        results_->setResults(session_.results());
        saveResults_->setEnabled(!session_.results().empty());
    });
    session_.mayEnd = [this](double seconds) {
        QMessageBox box(QMessageBox::Question, tr("Results"),
                        tr("Drop what %1 has computed?").arg(QString::fromStdString(session_.mode()->info().name)),
                        QMessageBox::Cancel, this);
        const int s = static_cast<int>(seconds);
        box.setInformativeText(tr("It took %1 min %2 s.").arg(s / 60).arg(s % 60, 2, 10, QLatin1Char('0')));
        QPushButton *drop = box.addButton(tr("Drop"), QMessageBox::AcceptRole);
        box.setDefaultButton(drop);
        box.exec();
        return box.clickedButton() == drop;
    };
    connect(&session_, &Session::failed, this, [this](const QString &title, const QString &message) {
        QMessageBox box(QMessageBox::Warning, title, title, QMessageBox::Ok, this);
        box.setInformativeText(message);
        box.exec();
    });
    // What goes wrong is worth having on the terminal as well.
    connect(&session_, &Session::failed, this, [](const QString &title, const QString &message) {
        std::cerr << "[Viewer] " << title.toStdString() << ": " << message.toStdString() << "\n";
    });

    resize(1320, 880);
    restoreGeometry(settings.value("window/geometry").toByteArray());
    if (!across_->restoreState(settings.value("window/across").toByteArray())) across_->setSizes({290, 1030});
    if (!down_->restoreState(settings.value("window/down").toByteArray())) down_->setSizes({660, 170});
    for (QSplitter *s : {across_, down_}) s->setHandleWidth(1);
    sidebar_->setChecked(settings.value("window/sidebar", true).toBool());
    logbar_->setChecked(settings.value("window/log", true).toBool());
    refreshModel();
    refresh();
}

QAction *MainWindow::add(QMenu *menu, const QString &icon, const QString &text, const QList<QKeySequence> &keys,
                         std::function<void()> run, const QString &tip) {
    auto *a = new QAction(text, this);
    // Left to itself Qt goes by the text on macOS, and moves an entry that
    // begins with "Setup" or "Options" into the application's own menu.
    a->setMenuRole(QAction::NoRole);
    a->setShortcuts(keys);
    a->setAutoRepeat(false);
    QString help = tip.isEmpty() ? QString(text).remove(QChar(0x2026)) : tip;
    if (!keys.isEmpty()) help += QStringLiteral("  (%1)").arg(keys.front().toString(QKeySequence::NativeText));
    a->setToolTip(help);
    if (!icon.isEmpty()) icons_.insert(a, icon);
    if (run) connect(a, &QAction::triggered, this, std::move(run));
    menu->addAction(a);
    return a;
}

void MainWindow::setIcons() {
    for (auto it = icons_.begin(); it != icons_.end(); ++it) it.key()->setIcon(theme::icon(it.value()));
}

void MainWindow::buildMenus() {
    // ── File ──
    QMenu *file = menuBar()->addMenu(tr("&File"));
    add(file, "open", tr("Open…"), {QKeySequence::Open}, [this] { openDialog(); }, tr("Open a STEP or OBJ model"));
    recentMenu_ = file->addMenu(tr("Open Recent"));
    const auto examples = exampleModels();
    if (!examples.empty()) {
        QMenu *menu = file->addMenu(tr("Open Example"));
        for (const auto &[name, files] : examples) {
            QMenu *group = menu->addMenu(name);
            for (const QString &f : files)
                group->addAction(inMenu(QFileInfo(f).completeBaseName()), this, [this, f] { openFile(f); });
        }
    }
    reload_ = add(file, "reload", tr("Reload"), {QKeySequence::Refresh}, [this] { session_.reload(); },
                  tr("Read the file again, and mesh it as it was"));
    clear_ = add(file, "clear", tr("Clear Workspace"), {QKeySequence::Close}, [this] { session_.clear(); },
                 tr("Close the model and everything computed on it"));
    file->addSeparator();
    pdf_ = add(file, "pdf", tr("Save Figure as PDF"), {QKeySequence(Qt::Key_S)},
               [this] { exportFigure("pdf"); }, tr("Save the picture as a vector PDF, in the figures' folder"));
    png_ = add(file, "image", tr("Save Figure as PNG"), {QKeySequence(Qt::SHIFT | Qt::Key_S)},
               [this] { exportFigure("png"); },
               tr("Save the picture as a PNG at three times the screen's resolution, in the figures' folder"));
    saveAs_ = add(file, {}, tr("Save Figure As…"), {QKeySequence::SaveAs}, [this] { exportFigureAs(); });
    copy_   = add(file, "copy", tr("Copy Figure"), {QKeySequence::Copy}, [this] { copyFigure(); });
    add(file, {}, tr("Show Figures Folder"), {}, [this] {
        QDir().mkpath(figureFolder());
        QDesktopServices::openUrl(QUrl::fromLocalFile(QFileInfo(figureFolder()).absoluteFilePath()));
    });
    add(file, {}, tr("Choose Figures Folder…"), {}, [this] {
        const QString dir = QFileDialog::getExistingDirectory(this, tr("Folder for figures"), figureFolder());
        if (!dir.isEmpty()) QSettings().setValue("figures/folder", dir);
    });
    file->addSeparator();
    saveTriangles_ = add(file, {}, tr("Export Triangle Mesh…"), {}, [this] { exportTriangles(); });
    saveMesh_ = add(file, {}, tr("Export Quad Mesh…"), {}, [this] { exportMesh(); });
    saveBlocks_ = add(file, {}, tr("Export Blocks as STEP…"), {}, [this] { exportBlocks(); });
    saveResults_ = add(file, {}, tr("Export Results…"), {}, [this] { exportResults(); },
                       tr("The results of every run as a CSV table"));
    saveResults_->setEnabled(false);
    file->addSeparator();
    QAction *quit = add(file, {}, tr("Quit"), {QKeySequence::Quit, QKeySequence(Qt::Key_Q)}, [this] { close(); });
    quit->setMenuRole(QAction::QuitRole);

    // ── Method ──
    QMenu *method = menuBar()->addMenu(tr("&Method"));
    method->setToolTipsVisible(true);
    mesh_ = add(method, "mesh", tr("Mesh the Model…"), {}, [this] { session_.whenIdle([this] { askMeshSize(); }); },
                tr("Triangulate the STEP model at a size h"));
    method->addSeparator();          // the methods themselves last, below

    // ── Stage ──
    stageMenu_ = menuBar()->addMenu(tr("&Stage"));
    next_ = add(stageMenu_, "next", tr("Next Stage"), {QKeySequence(Qt::Key_C)}, [this] { next(); });
    previous_ = add(stageMenu_, "previous", tr("Previous Stage"), {QKeySequence(Qt::Key_X)}, [this] { session_.previous(); },
                    tr("Look at the stage before this one again"));
    toEnd_ = add(stageMenu_, "end", tr("Run All"), {QKeySequence(Qt::SHIFT | Qt::Key_C)},
                 [this] { session_.runningToEnd() ? session_.stopRunning() : session_.runToEnd(); },
                 tr("Every stage that is left, with the dialogs' present settings"));
    restart_ = add(stageMenu_, "restart", tr("Restart"), {QKeySequence(Qt::Key_R)}, [this] { session_.restart(); },
                   tr("Back to the model, to choose a method again"));
    stageEnd_ = stageMenu_->addSeparator();

    // ── View ──
    QMenu *view = menuBar()->addMenu(tr("&View"));
    fit_ = add(view, "fit", tr("Fit to Window"), {QKeySequence(Qt::Key_F), QKeySequence(Qt::CTRL | Qt::Key_0)},
               [this] { session_.fitView(); });
    zoomIn_ = add(view, {}, tr("Zoom In"), {QKeySequence::ZoomIn, QKeySequence(Qt::CTRL | Qt::Key_Equal)},
                  [this] { canvas_->zoom(2.0); });
    zoomOut_ = add(view, {}, tr("Zoom Out"), {QKeySequence::ZoomOut}, [this] { canvas_->zoom(-2.0); });
    for (QAction *a : {zoomIn_, zoomOut_}) a->setAutoRepeat(true);
    view->addSeparator();
    annotations_ = add(view, "legend", tr("Legends and Rulers"), {QKeySequence(Qt::Key_H)}, [this] {
        const bool on = !(canvas_->showLegends() || canvas_->showRulers());
        legends_->setChecked(on);
        rulers_->setChecked(on);
    }, tr("Show or hide everything over the picture; a figure is saved with what is shown"));
    legends_ = add(view, {}, tr("Legends"), {}, {});
    rulers_  = add(view, {}, tr("Rulers"), {}, {});
    for (QAction *a : {legends_, rulers_}) a->setCheckable(true);
    connect(legends_, &QAction::toggled, this, [this](bool on) { canvas_->setShowLegends(on); });
    connect(rulers_, &QAction::toggled, this, [this](bool on) { canvas_->setShowRulers(on); });
    white_ = add(view, "contrast", tr("White Canvas"), {QKeySequence(Qt::Key_B)}, {},
                 tr("A white canvas for figures, or a dark one"));
    white_->setCheckable(true);
    white_->setChecked(lightBackground());
    connect(white_, &QAction::toggled, this, [this](bool on) {
        // Between two frames, not under one.
        session_.whenIdle([this, on] {
            setLightBackground(on);
            canvas_->refresh();
        });
    });
    view->addSeparator();
    QMenu *look = view->addMenu(tr("Appearance"));
    auto *looks = new QActionGroup(this);
    for (const auto &[name, value] : std::initializer_list<std::pair<QString, theme::Appearance>>{
             {tr("Like the System"), theme::Appearance::System},
             {tr("Light"), theme::Appearance::Light},
             {tr("Dark"), theme::Appearance::Dark}}) {
        QAction *a = look->addAction(name);
        a->setCheckable(true);
        a->setChecked(value == appearance_);
        looks->addAction(a);
        connect(a, &QAction::triggered, this, [this, value = value] {
            appearance_ = value;
            theme::apply(value);
        });
    }
    sidebar_ = add(view, "sidebar", tr("Side Panel"), {QKeySequence(Qt::CTRL | Qt::Key_1)}, {});
    logbar_  = add(view, "log", tr("Log and Results"), {QKeySequence(Qt::CTRL | Qt::Key_2)}, {});
    for (QAction *a : {sidebar_, logbar_}) {
        a->setCheckable(true);
        connect(a, &QAction::toggled, this, &MainWindow::showPanels);
    }
#ifdef Q_OS_MACOS
    // Full Screen the system puts into the View menu itself. Minimizing it
    // leaves to the application.
    QMenu *window = menuBar()->addMenu(tr("&Window"));
    add(window, {}, tr("Minimize"), {QKeySequence(Qt::CTRL | Qt::Key_M)}, [this] { showMinimized(); });
    add(window, {}, tr("Zoom"), {}, [this] { isMaximized() ? showNormal() : showMaximized(); });
#else
    view->addSeparator();
    QAction *full = add(view, {}, tr("Full Screen"), {QKeySequence::FullScreen}, {});
    full->setCheckable(true);
    connect(full, &QAction::triggered, this, [this](bool on) { on ? showFullScreen() : showNormal(); });
#endif

    // ── Help ──
    QMenu *help = menuBar()->addMenu(tr("&Help"));
    add(help, {}, tr("Keyboard and Mouse"), {QKeySequence(Qt::Key_F1), QKeySequence(Qt::Key_Question)},
        [this] { showShortcuts(); });
    QAction *about = add(help, {}, tr("About CrossGen"), {}, [this] { showAbout(); });
    about->setMenuRole(QAction::AboutRole);

    // Every key the window has for itself is known now, and no method nor any
    // action of one can have it as well.
    std::set<int> own;
    for (const QAction *a : findChildren<QAction *>())
        for (const QKeySequence &k : a->shortcuts())
            if (!k.isEmpty()) own.insert(k[0].toCombined());
    withholdKeys([&own](const std::string &key) {
        const QKeySequence k(QString::fromStdString(key));
        return k.isEmpty() || own.count(k[0].toCombined());
    });
    session_.keepKeys(own);
    for (const ModeInfo &info : modes()) {
        QAction *a = add(method, {}, inMenu(QString::fromStdString(info.name)), {}, [this, &info] { chooseMethod(info); },
                         QString::fromStdString(info.summary));
        a->setProperty("key", QString::fromStdString(info.key));
        methods_.push_back(a);
    }
}

void MainWindow::buildToolBar() {
    QToolBar *bar = tools_ = addToolBar(tr("Tools"));
    bar->setObjectName(QStringLiteral("tools"));
    bar->setMovable(false);
    bar->setFloatable(false);
    bar->setContextMenuPolicy(Qt::PreventContextMenu);
    bar->setIconSize(QSize(20, 20));
    bar->setToolButtonStyle(Qt::ToolButtonIconOnly);
    bar->addAction(sidebar_);
    bar->addSeparator();
    bar->addAction(icons_.key(QStringLiteral("open")));
    bar->addAction(reload_);
    bar->addAction(clear_);
    bar->addSeparator();
    bar->addAction(mesh_);
    bar->addAction(restart_);
    bar->addAction(previous_);
    bar->addAction(next_);
    bar->addAction(toEnd_);
    bar->addSeparator();
    bar->addAction(fit_);
    bar->addAction(annotations_);
    bar->addAction(white_);
    auto *space = new QWidget(bar);
    space->setSizePolicy(QSizePolicy::Expanding, QSizePolicy::Preferred);
    bar->addWidget(space);
    bar->addAction(pdf_);
    bar->addAction(png_);
    bar->addAction(copy_);
    bar->addSeparator();
    bar->addAction(logbar_);
}

// ── showing what the session says ────────────────────────────────────────────

void MainWindow::refreshModel() {
    if (session_.busy()) return session_.whenIdle([this] { refreshModel(); });
    const Model &m = ws_.model;
    centre_->setCurrentWidget(m.open() ? static_cast<QWidget *>(canvas_) : welcome_);
    tools_->setVisible(m.open());
    open_ = m.open();
    showPanels();
    if (m.open()) canvas_->setFocus();
    if (!m.open()) cursor_->clear();
    facts_->setText(!m.mesh ? QString()
                            : tr("%1 triangles   %2 vertices")
                                  .arg(QLocale(QLocale::English).toString(qulonglong(m.mesh->triangles.size())))
                                  .arg(QLocale(QLocale::English).toString(qulonglong(m.mesh->vertices.size()))));
    if (m.open()) remember(QString::fromStdString(m.path));
}

// At once, also during a stage: a long one is when the log is wanted.
void MainWindow::showPanels() {
    side_->setVisible(open_ && sidebar_->isChecked());
    drawer_->setVisible(open_ && logbar_->isChecked());
}

void MainWindow::refresh() {
    refreshRunAll();
    if (session_.busy()) return;
    const Model &m = ws_.model;
    Mode *mode = session_.mode();
    const bool open = m.open(), last = mode && mode->stage() >= mode->stageCount();

    setWindowTitle(!open ? QStringLiteral("CrossGen")
                         : QString::fromStdString(m.name) +
                               (mode ? QStringLiteral(" — ") + QString::fromStdString(mode->info().name) : QString()) +
                               QStringLiteral(" — CrossGen"));
    for (QAction *a : {reload_, clear_, pdf_, png_, saveAs_, copy_, fit_, zoomIn_, zoomOut_, annotations_, sidebar_, logbar_})
        a->setEnabled(open);
    mesh_->setEnabled(m.domain.has_value());
    mesh_->setText(m.mesh ? tr("Mesh at Another Size…") : tr("Mesh the Model…"));

    // The methods' keys choose one while none is running, and do nothing
    // afterwards: a digit hit by mistake should not throw away an hour's solve.
    // From the menu it takes more than that, and a running one is replaced.
    for (QAction *a : methods_) {
        const QString key = a->property("key").toString();
        a->setEnabled(open);
        a->setShortcut(mode || key.isEmpty() ? QKeySequence() : QKeySequence(key));
    }

    const Session::Offers &offers = session_.offers();
    const bool further = mode && (mode->stage() < mode->furthest() || !offers.next.empty());
    next_->setEnabled(mode ? further : m.domain.has_value());
    next_->setText(mode ? last ? inMenu(QString::fromStdString(offers.next)) : tr("Next Stage") : tr("Mesh the Model…"));
    if (next_->text().isEmpty()) next_->setText(tr("Next Stage"));
    previous_->setEnabled(mode && mode->stage() > 1);
    toEnd_->setEnabled(session_.runningToEnd() || (further && !last));
    restart_->setEnabled(mode);
    saveTriangles_->setEnabled(m.mesh != nullptr);
    saveMesh_->setEnabled(offers.quadMesh);
    saveBlocks_->setEnabled(offers.blockShape);
    refreshStageMenu();
}

void MainWindow::refreshStageMenu() {
    const std::vector<Action> &actions = session_.offers().actions;
    QString shown;
    for (const Action &a : actions)
        shown += QStringLiteral("%1|%2|%3\n").arg(a.key).arg(QString::fromStdString(a.label)).arg(a.on ? int(*a.on) : -1);
    if (shown == modeActionsShown_) return;
    modeActionsShown_ = shown;
    for (QAction *a : modeActions_) a->deleteLater();
    modeActions_.clear();
    for (const Action &a : actions) {
        auto *q = new QAction(inMenu(QString::fromStdString(a.label)), this);
        q->setMenuRole(QAction::NoRole);
        if (a.key) q->setShortcut(QKeySequence(a.key));
        q->setAutoRepeat(false);
        if (a.on) {
            q->setCheckable(true);
            q->setChecked(*a.on);
        }
        connect(q, &QAction::triggered, this, [this, a] { session_.perform(a); });
        stageMenu_->addAction(q);
        modeActions_.push_back(q);
    }
    stageEnd_->setVisible(!modeActions_.empty());
}

// During a stage too: it is then that it is pressed again, and what it says is
// what it does.
void MainWindow::refreshRunAll() {
    toEnd_->setText(session_.runningToEnd() ? tr("Stop After This Stage") : tr("Run All"));
}

void MainWindow::refreshBusy() {
    refreshRunAll();
    if (!session_.busyForLong()) {
        canvas_->overlay().clearBusy();
        return refresh();
    }
    canvas_->overlay().setBusy(session_.busyWith(), session_.busySeconds());
    // Its dialog should not come up minutes after it was asked for.
    mesh_->setEnabled(false);
}

void MainWindow::remember(const QString &path) {
    const QString full = QFileInfo(path).absoluteFilePath();
    if (!recent_.isEmpty() && recent_.front() == full) return;
    recent_.removeAll(full);
    recent_.prepend(full);
    while (recent_.size() > kRecent) recent_.removeLast();
    fillRecent();
}

void MainWindow::fillRecent() {
    // A file that has gone since is left out rather than offered; it comes back
    // with the disk it was on.
    QStringList there;
    for (const QString &f : recent_)
        if (QFileInfo::exists(f)) there << f;
    recentMenu_->clear();
    for (const QString &f : there) recentMenu_->addAction(inMenu(QFileInfo(f).fileName()), this, [this, f] { openFile(f); })->setToolTip(f);
    recentMenu_->setToolTipsVisible(true);
    recentMenu_->addSeparator();
    recentMenu_->addAction(tr("Clear Menu"), this, [this] {
        recent_.clear();
        fillRecent();
    });
    recentMenu_->setEnabled(!there.isEmpty());
    welcome_->setRecent(there);
}

// ── what the menus do ────────────────────────────────────────────────────────

void MainWindow::openFile(const QString &path, double h, const QString &method) { session_.open(path, h, method); }

void MainWindow::openDialog() {
    QSettings settings;
    QString folder = settings.value("open/folder").toString();
    if (folder.isEmpty() || !QFileInfo::exists(folder)) {
        folder = QStringLiteral(CROSSGEN_DATA_DIR "/geometry");
        if (!QFileInfo::exists(folder)) folder = QDir::homePath();
    }
    const QString path = QFileDialog::getOpenFileName(this, tr("Open a model"), folder,
                                                      tr("Models (*.step *.stp *.obj *.STEP *.STP *.OBJ);;All files (*)"));
    if (path.isEmpty()) return;
    settings.setValue("open/folder", QFileInfo(path).absolutePath());
    openFile(path);
}

void MainWindow::chooseMethod(const ModeInfo &info) {
    session_.whenIdle([this, &info] {
        if (!ws_.model.open()) return;
        if (!ws_.model.mesh && !askMeshSize()) return;
        session_.choose(info);
    });
}

bool MainWindow::askMeshSize() {
    if (session_.busy() || !ws_.model.domain) return false;
    const Model &m = ws_.model;
    double area = 0.0;
    for (const geom::PlanarDomain::Region &r : m.domain->regions()) area += r.face.area();
    double shortest = std::numeric_limits<double>::infinity();
    for (const DomainCurve &c : m.curves) {
        double length = 0.0;
        for (size_t i = 1; i < c.points.size(); ++i)
            length += std::hypot(c.points[i][0] - c.points[i - 1][0], c.points[i][1] - c.points[i - 1][1]);
        shortest = std::min(shortest, length);
    }

    double h = m.h;
    SettingsDialog d(ws_, tr("Triangle mesh of the model"), tr("Mesh"));
    QDoubleSpinBox *box = d.number(tr("mesh size h"), h, Model().h, {0.001, 1.0, 4, 0.005, {}},
                                   tr("Target length of a triangle's edge. The model is scaled so that its\n"
                                      "longer side spans [-1, 1], and this is a length there: 0.02 is what\n"
                                      "Mesh2D's np = 100 gives, the h of the corpus in data/meshes."));
    d.readout(tr("implied mesh"), [box, area, shortest] {
        const double size = box->value();
        return tr("about %1 triangles\nshortest curve = %2 h")
            .arg(std::llround(area / (0.25 * std::sqrt(3.0) * size * size)))
            .arg(shortest / size, 0, 'f', 1);
    });
    if (session_.mode()) d.note(tr("This ends %1 and drops what it has computed.").arg(QString::fromStdString(session_.mode()->info().name)));
    if (!d.ask()) return false;
    session_.meshModel(h);
    return true;
}

void MainWindow::next() {
    if (session_.mode()) session_.next();
    else if (!session_.busy()) askMeshSize();
}

// ── figures and files ────────────────────────────────────────────────────────

QString MainWindow::figureFolder() const {
    if (qEnvironmentVariableIsSet("CROSSGEN_FIGURE_DIR")) return qEnvironmentVariable("CROSSGEN_FIGURE_DIR");
    const QString chosen = QSettings().value("figures/folder").toString();
    if (!chosen.isEmpty()) return chosen;
    // Beside whatever the viewer was started from, which for an application
    // started from the Finder is the root of the disk.
    if (QDir::current().isRoot() || !QFileInfo(QDir::currentPath()).isWritable())
        return QDir(QStandardPaths::writableLocation(QStandardPaths::PicturesLocation)).filePath("CrossGen");
    return QStringLiteral("figures");
}

QString MainWindow::nextFigure(const QString &extension) const {
    // Lowercased and with everything but letters and digits squeezed out, so
    // that the files sort into the order the stages ran in and a caption can be
    // read off the name. The stages' names carry their section numbers, which
    // is what makes them worth having there; the prose after them is not, past
    // the first few words, so it is cut at the end of one.
    auto slug = [](const std::string &text, int limit) {
        QString out;
        for (const QChar c : QString::fromStdString(text).toLower()) {
            if (c.isLetterOrNumber()) out += c;
            else if (!out.isEmpty() && out.back() != QLatin1Char('-')) out += QLatin1Char('-');
        }
        if (out.size() > limit) {
            const int cut = out.lastIndexOf(QLatin1Char('-'), limit);
            out.truncate(cut > 0 ? cut : limit);
        }
        while (out.endsWith(QLatin1Char('-'))) out.chop(1);
        return out;
    };
    const Mode *mode = const_cast<MainWindow *>(this)->session_.mode();
    const QString stem = QString::fromStdString(ws_.model.name) + QLatin1Char('_') +
                         (mode ? slug(mode->info().name, 24) + QLatin1Char('_') + slug(mode->stageLabel(mode->stage()), 28)
                               : QString::fromLatin1(ws_.model.mesh ? "mesh" : "geometry"));
    const QDir folder(figureFolder());
    for (int n = 0;; ++n) {
        const QString path =
            folder.filePath(QStringLiteral("%1_%2.%3").arg(stem).arg(n, 2, 10, QLatin1Char('0')).arg(extension));
        if (!QFileInfo::exists(path)) return path;
    }
}

void MainWindow::exportFigure(const QString &extension) {
    // Named when its turn comes, together with the picture: the key may have
    // been pressed during a stage, and the stage before it is gone by then.
    session_.whenIdle([this, extension] {
        if (ws_.model.open()) writeFigure(nextFigure(extension));
    });
}

void MainWindow::writeFigure(const QString &path) {
    QString error, what;
    if (!QDir().mkpath(QFileInfo(path).absolutePath())) error = tr("Its folder could not be created.");
    else if (path.endsWith(QLatin1String(".pdf"), Qt::CaseInsensitive)) what = canvas_->writePdf(path, &error);
    else what = canvas_->writePng(path, 3, &error);
    if (!error.isEmpty()) {
        ws_.log.log("[Figure] FAILED: " + error.toStdString());
        canvas_->overlay().notify(error, false);
        return;
    }
    const std::string line = "[Figure] " + path.toStdString() + " -- " + what.toStdString();
    ws_.log.log(line);
    std::cerr << line << "\n";
    canvas_->overlay().notify(tr("Saved %1").arg(QDir::toNativeSeparators(path)));
}

void MainWindow::exportFigureAs() {
    session_.whenIdle([this] {
        if (!ws_.model.open()) return;
        // There for the dialog to open on, and gone again if nothing was put in it.
        const QString folder = figureFolder();
        const bool made = !QFileInfo::exists(folder) && QDir().mkpath(folder);
        const QString path = askWhere(this, tr("Save the figure"), nextFigure("pdf"),
                                      tr("PDF, vectors (*.pdf);;PNG, three times the screen (*.png)"));
        if (!path.isEmpty()) writeFigure(path);
        if (made) QDir().rmdir(folder);
    });
}

void MainWindow::copyFigure() {
    session_.whenIdle([this] {
        if (!ws_.model.open()) return;
        QString error;
        const QImage image = canvas_->renderImage(2, &error);
        if (!image.isNull()) QApplication::clipboard()->setImage(image);
        canvas_->overlay().notify(image.isNull() ? error : tr("Copied"), !image.isNull());
    });
}

void MainWindow::exportFile(const QString &title, const QString &name, const QString &filters, const std::string &what,
                            const std::function<bool(const std::string &)> &write) {
    const QDir folder(QSettings().value("export/folder", QDir::homePath()).toString());
    const QString path = askWhere(this, title, folder.filePath(name), filters);
    if (path.isEmpty()) return;
    QSettings().setValue("export/folder", QFileInfo(path).absolutePath());
    const bool ok = write(path.toStdString());
    ws_.log.log((ok ? "[Export] " + what + " written to " : "[Export] FAILED: could not write ") + path.toStdString());
    canvas_->overlay().notify(ok ? tr("Exported %1").arg(QFileInfo(path).fileName()) : tr("%1 could not be written").arg(path), ok);
}

void MainWindow::exportTriangles() {
    session_.whenIdle([this] {
        const Model &m = ws_.model;
        if (!m.mesh) return;
        exportFile(tr("Export the triangle mesh"), QString::fromStdString(m.name) + ".obj", tr("Wavefront OBJ (*.obj)"),
                   std::to_string(m.mesh->triangles.size()) + " triangle(s)",
                   [&m](const std::string &file) { return m.writeOBJ(file); });
    });
}

void MainWindow::exportMesh() {
    session_.whenIdle([this] {
        Mode *mode = session_.mode();
        if (!mode || !mode->hasQuadMesh()) return;
        const mesh::QuadMesh m = mode->quadMesh();
        exportFile(tr("Export the quad mesh"), QString::fromStdString(ws_.model.name + "_" + mode->info().name).toLower() + ".mesh",
                   tr("MFEM mesh, materials as attributes (*.mesh);;Wavefront OBJ (*.obj);;VTK unstructured grid (*.vtu)"),
                   std::to_string(m.quads.size()) + " quad(s)", [&m](const std::string &file) {
                       const QString suffix = QFileInfo(QString::fromStdString(file)).suffix().toLower();
                       return suffix == "obj" ? m.writeOBJ(file) : suffix == "vtu" ? m.writeVTU(file) : m.writeMFEM(file);
                   });
    });
}

void MainWindow::exportBlocks() {
    session_.whenIdle([this] {
        Mode *mode = session_.mode();
        const geom::Shape *shape = mode ? mode->blockShape() : nullptr;
        if (!shape) return;
        exportFile(tr("Export the blocks"), QString::fromStdString(ws_.model.name + "_" + mode->info().name).toLower() + "_blocks.step",
                   tr("STEP (*.step);;OpenCASCADE BREP (*.brep)"), "blocks", [shape](const std::string &file) {
                       const QString suffix = QFileInfo(QString::fromStdString(file)).suffix().toLower();
                       return suffix == "brep" ? shape->writeBREP(file) : shape->writeSTEP(file);
                   });
    });
}

void MainWindow::exportResults() {
    exportFile(tr("Save the results"), QStringLiteral("crossgen_results.csv"), tr("Comma separated values (*.csv)"), "results",
               [this](const std::string &file) {
                   return writeText(file, ResultsPanel::text(session_.results(), QLatin1Char(',')));
               });
}

// ── help ─────────────────────────────────────────────────────────────────────

void MainWindow::showShortcuts() {
    // Read off the actions themselves, so that this page is never behind them.
    QString rows;
    auto section = [&rows](const QString &name) {
        rows += QStringLiteral("<tr><td colspan=2 style='padding-top:10px'><b>%1</b></td></tr>").arg(name);
    };
    auto row = [&rows](const QString &key, const QString &what) {
        rows += QStringLiteral("<tr><td style='padding:2px 22px 2px 0'><code>%1</code></td><td style='padding:2px 0'>%2</td></tr>")
                    .arg(key.toHtmlEscaped(), what.toHtmlEscaped());
    };
    section(tr("Mouse"));
    row(tr("drag"), tr("move the picture, or the half of it under the cursor"));
    row(tr("scroll, pinch"), tr("zoom at the cursor"));
    row(tr("double click"), tr("fit to the window"));
    row(tr("drag a legend"), tr("move it, in the figures too; a double click puts it back"));
    row(tr("right click"), tr("copy or save the picture, and how it is shown"));
    section(tr("Methods"));
    for (const ModeInfo &info : modes())
        if (!info.key.empty()) row(QString::fromStdString(info.key), QString::fromStdString(info.name + ": " + info.summary));
    for (QAction *menu : menuBar()->actions()) {
        if (!menu->menu() || menu->text() == tr("&Method")) continue;
        QString before = rows;
        section(menu->text().remove(QLatin1Char('&')));
        const QString titled = rows;
        for (QAction *a : menu->menu()->actions())
            if (!a->shortcut().isEmpty())
                row(a->shortcut().toString(QKeySequence::NativeText), a->text().replace(QLatin1String("&&"), QLatin1String("&")));
        if (rows == titled) rows = before;
    }
    QDialog d(this);
    d.setWindowTitle(tr("Keyboard and Mouse"));
    auto *text = new QLabel(QStringLiteral("<table cellspacing=0>%1</table>").arg(rows), &d);
    text->setTextFormat(Qt::RichText);
    text->setContentsMargins(20, 8, 20, 12);
    auto *scroll = new QScrollArea(&d);
    scroll->setObjectName(QStringLiteral("formScroll"));
    scroll->setFrameShape(QFrame::NoFrame);
    scroll->setWidget(text);
    auto *close = new QDialogButtonBox(QDialogButtonBox::Close, &d);
    close->setContentsMargins(14, 8, 14, 12);
    connect(close, &QDialogButtonBox::rejected, &d, &QDialog::reject);
    auto *column = new QVBoxLayout(&d);
    column->setContentsMargins(0, 0, 0, 0);
    column->addWidget(scroll, 1);
    column->addWidget(close);
    d.resize(text->sizeHint().width() + 40, 620);
    d.exec();
}

void MainWindow::showAbout() {
    QMessageBox box(this);
    box.setWindowTitle(tr("About CrossGen"));
    box.setIconPixmap(theme::appPixmap(72, devicePixelRatioF()));
    box.setText(QStringLiteral("<b>CrossGen</b> %1").arg(QCoreApplication::applicationVersion()));
    box.setInformativeText(tr("2D cross fields, and the quad layouts and block decompositions built from them, "
                              "for planar multi-material models.\n\n%1 methods. Qt %2.")
                               .arg(modes().size())
                               .arg(QLatin1String(qVersion())));
    box.exec();
}

// ── events ───────────────────────────────────────────────────────────────────

void MainWindow::closeEvent(QCloseEvent *event) {
    if (!session_.mayLeaveMode()) return event->ignore();
    QSettings settings;
    settings.setValue("recent", recent_);
    settings.setValue("appearance", static_cast<int>(appearance_));
    settings.setValue("canvas/white", white_->isChecked());
    settings.setValue("canvas/legends", canvas_->showLegends());
    settings.setValue("canvas/rulers", canvas_->showRulers());
    settings.setValue("window/geometry", saveGeometry());
    settings.setValue("window/across", across_->saveState());
    settings.setValue("window/down", down_->saveState());
    settings.setValue("window/sidebar", sidebar_->isChecked());
    settings.setValue("window/log", logbar_->isChecked());
    settings.sync();
    // A stage cannot be stopped in the middle, and nobody who closes a window
    // wants to wait for it. The settings are written, and whether what has been
    // computed may go has just been asked.
    if (session_.busy()) std::_Exit(0);
    event->accept();
}

void MainWindow::changeEvent(QEvent *event) {
    QMainWindow::changeEvent(event);
    if (event->type() == QEvent::PaletteChange && rulers_) setIcons();
}

void MainWindow::dragEnterEvent(QDragEnterEvent *event) {
    for (const QUrl &url : event->mimeData()->urls())
        if (url.isLocalFile() && isModel(url.toLocalFile())) return event->acceptProposedAction();
}

void MainWindow::dropEvent(QDropEvent *event) {
    for (const QUrl &url : event->mimeData()->urls()) {
        if (!url.isLocalFile() || !isModel(url.toLocalFile())) continue;
        event->acceptProposedAction();
        openFile(url.toLocalFile());
        return;
    }
}

} // namespace viewer
