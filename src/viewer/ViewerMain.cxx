// ViewerMain.cxx -- the CrossGen application.

#include <QApplication>
#include <QCommandLineParser>
#include <QFileInfo>
#include <QFileOpenEvent>
#include <QSurfaceFormat>

#include <iostream>

#include "viewer/MainWindow.hxx"

namespace {

// macOS hands over a file that was double-clicked, or dropped on the dock icon,
// as an event and not as an argument, and possibly before there is a window.
class Application : public QApplication {
public:
    using QApplication::QApplication;
    viewer::MainWindow *window = nullptr;
    QString early;

protected:
    bool event(QEvent *event) override {
        if (event->type() != QEvent::FileOpen) return QApplication::event(event);
        const QString file = static_cast<QFileOpenEvent *>(event)->file();
        if (window) window->openFile(file);
        else early = file;
        return true;
    }
};

} // namespace

int main(int argc, char **argv) {
    // A legacy (compatibility) OpenGL profile: the scene is drawn with the
    // fixed-function calls, and the figure export goes through the feedback
    // buffer, which no later profile has.
    QSurfaceFormat format;
    format.setProfile(QSurfaceFormat::CompatibilityProfile);
    format.setVersion(2, 1);
    format.setSamples(8);
    QSurfaceFormat::setDefaultFormat(format);

    // Where QSettings keeps the window and the recent files.
    QCoreApplication::setOrganizationName(QStringLiteral("CrossGen"));
    QCoreApplication::setOrganizationDomain(QStringLiteral("kideuler.github.io"));
    QCoreApplication::setApplicationName(QStringLiteral("CrossGen"));
    QCoreApplication::setApplicationVersion(QStringLiteral(CROSSGEN_VERSION));
    QGuiApplication::setDesktopFileName(QStringLiteral("crossgen"));
#ifdef Q_OS_MACOS
    // The Mac's menu bar is the system's, in the system's colours, and its
    // menus have no icons.
    QCoreApplication::setAttribute(Qt::AA_DontShowIconsInMenus);
#endif
    Application app(argc, argv);

    QCommandLineParser parser;
    parser.setApplicationDescription(
        QStringLiteral("Cross fields, block decompositions and quad meshes of planar models.\n\n"
                       "A STEP model is scaled to [-1, 1], and h is a length there: the corpus in\n"
                       "data/meshes is h = 0.02. An OBJ is a triangle mesh already."));
    parser.addPositionalArgument(QStringLiteral("model"), QStringLiteral("A .step, .stp or .obj file to open."),
                                 QStringLiteral("[model]"));
    const QCommandLineOption help(QStringLiteral("help"), QStringLiteral("Show this."));
    const QCommandLineOption version(QStringLiteral("version"), QStringLiteral("Show the version."));
    const QCommandLineOption h(QStringLiteral("h"), QStringLiteral("Mesh the STEP model at this size."), QStringLiteral("size"));
    const QCommandLineOption method(QStringLiteral("method"), QStringLiteral("Start this method, by its name or key; needs a mesh."),
                                    QStringLiteral("name"));
    parser.addOptions({help, version, h, method});
    // Qt writes an option of one letter with one dash, and reads it with two.
    const auto usage = [&parser] { return parser.helpText().replace("  -h <size> ", "  --h <size>").toStdString(); };
    if (!parser.parse(app.arguments())) {
        std::cerr << parser.errorText().toStdString() << "\n\n" << usage();
        return 1;
    }
    if (parser.isSet(help)) {
        std::cout << usage();
        return 0;
    }
    if (parser.isSet(version)) {
        std::cout << "CrossGen " CROSSGEN_VERSION "\n";
        return 0;
    }
    double size = 0.0;
    if (parser.isSet(h)) {
        bool number = false;
        size = parser.value(h).toDouble(&number);
        if (!number || !(size > 0.0)) {
            std::cerr << "--h takes a size above 0, not \"" << parser.value(h).toStdString() << "\"\n";
            return 1;
        }
    }
    if (parser.positionalArguments().size() > 1) {
        std::cerr << "One model at a time.\n\n" << usage();
        return 1;
    }
    if (parser.isSet(method) && !viewer::findMode(parser.value(method).toStdString())) {
        std::cerr << "There is no method \"" << parser.value(method).toStdString() << "\". There are:";
        for (const viewer::ModeInfo &m : viewer::modes()) std::cerr << " " << m.name;
        std::cerr << "\n";
        return 1;
    }

    viewer::MainWindow window;
    app.window = &window;
    window.show();
    if (!parser.positionalArguments().isEmpty())
        window.openFile(parser.positionalArguments().front(), size, parser.value(method));
    else if (!app.early.isEmpty())
        window.openFile(app.early);
    return app.exec();
}
