#ifndef __VIEWER_MAINWINDOW_HXX__
#define __VIEWER_MAINWINDOW_HXX__

// MainWindow.hxx -- the window: its menus, its tool bar and its panels around
// the canvas. It turns what is clicked into the session's commands and shows
// what the session says; the methods it knows from Mode.hxx's list alone.

#include <QHash>
#include <QMainWindow>
#include <QString>
#include <QStringList>

#include <functional>
#include <vector>

#include "viewer/Session.hxx"
#include "viewer/Theme.hxx"

class QAction;
class QLabel;
class QMenu;
class QSplitter;
class QStackedWidget;
class QToolBar;

namespace viewer {

class Canvas;
class Drawer;
class LogPanel;
class ResultsPanel;
class SidePanel;
class WelcomePage;

class MainWindow : public QMainWindow {
    Q_OBJECT
public:
    MainWindow();

    Session &session() { return session_; }
    Canvas  &canvas() { return *canvas_; }

    // Replaces what is open. `h` meshes a STEP model on the way in, and
    // `method` is the one to start on it then.
    void openFile(const QString &path, double h = 0.0, const QString &method = QString());

protected:
    void closeEvent(QCloseEvent *event) override;
    void changeEvent(QEvent *event) override;
    void dragEnterEvent(QDragEnterEvent *event) override;
    void dropEvent(QDropEvent *event) override;

private:
    void buildMenus();
    void buildToolBar();
    QAction *add(QMenu *menu, const QString &icon, const QString &text, const QList<QKeySequence> &keys,
                 std::function<void()> run, const QString &tip = {});
    void setIcons();

    // ── what the menus do ────────────────────────────────────────────────────
    void openDialog();
    void chooseMethod(const ModeInfo &info);
    bool askMeshSize();             // and meshes the model; false when cancelled
    void next();
    void exportFigure(const QString &extension);   // under the next free name
    void writeFigure(const QString &path);         // while the session is idle
    void exportFigureAs();
    void copyFigure();
    void exportTriangles();
    void exportMesh();
    void exportBlocks();
    void exportResults();
    // Asks where a file should go, in the folder the last one went to, and
    // tells the log and the canvas how it went.
    void exportFile(const QString &title, const QString &name, const QString &filters, const std::string &what,
                    const std::function<bool(const std::string &)> &write);
    void showShortcuts();
    void showAbout();

    // ── figures' names ───────────────────────────────────────────────────────
    // <model>_<method>_<stage>_<nn>.<ext> in the figures' folder, at the first
    // number that is free.
    QString figureFolder() const;
    QString nextFigure(const QString &extension) const;

    // ── showing what the session says ────────────────────────────────────────
    void refresh();
    void refreshModel();
    void showPanels();
    void refreshBusy();
    void refreshRunAll();
    void refreshStageMenu();
    void remember(const QString &path);
    void fillRecent();

    Session session_;
    Workspace &ws_;

    QStackedWidget *centre_;
    WelcomePage *welcome_;
    Canvas *canvas_;
    SidePanel *side_;
    LogPanel *log_;
    ResultsPanel *results_;
    Drawer *drawer_;             // the two above
    QSplitter *across_, *down_;
    QToolBar *tools_;
    QLabel *cursor_, *facts_;

    QHash<QAction *, QString> icons_;
    QMenu *recentMenu_, *stageMenu_;
    QAction *reload_, *clear_, *mesh_, *pdf_, *png_, *saveAs_, *copy_, *saveTriangles_, *saveMesh_, *saveBlocks_, *saveResults_;
    QAction *next_, *previous_, *toEnd_, *restart_, *stageEnd_;
    QAction *fit_, *zoomIn_, *zoomOut_, *legends_, *rulers_ = nullptr, *annotations_, *white_, *sidebar_, *logbar_;
    std::vector<QAction *> methods_, modeActions_;
    QString modeActionsShown_;
    QStringList recent_;
    bool open_ = false;          // whether a model is, as of refreshModel()
    theme::Appearance appearance_ = theme::Appearance::System;
};

} // namespace viewer

#endif // __VIEWER_MAINWINDOW_HXX__
