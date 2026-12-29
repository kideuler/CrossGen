// ViewerMain.cxx – Qt6 application entry point for the CrossGen viewer.

#include <QApplication>
#include <QSurfaceFormat>
#include <QMessageBox>

#include <cstdlib>
#include <iostream>
#include <stdexcept>

#include "viewer/CrossGenWidget.hxx"

int main(int argc, char **argv) {
    // Request a legacy (compatibility) OpenGL profile so that all the
    // existing fixed-function GL draw calls (glBegin/glEnd, glOrtho, …) keep working.
    QSurfaceFormat fmt;
    fmt.setProfile(QSurfaceFormat::CompatibilityProfile);
    fmt.setVersion(2, 1);
    fmt.setSamples(8); // multisampling (MSAA)
    QSurfaceFormat::setDefaultFormat(fmt);

    QApplication app(argc, argv);
    app.setApplicationName("CrossGen Viewer");

    // A .step model is drawn as it is and meshed when 'c' asks for the h, or
    // here and now with --h. An .obj is a mesh already, for the models that only
    // exist as one (data/meshes/mechanism, MAMBO's faces).
    std::string modelPath;
    double h = 0.0;
    bool usage = false;
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "--h" && i + 1 < argc) {
            char *end = nullptr;
            h = std::strtod(argv[++i], &end);
            if (*end != '\0' || !(h > 0.0)) usage = true;
        } else if (modelPath.empty() && arg.rfind("--", 0) != 0) {
            modelPath = arg;
        } else {
            usage = true;
        }
    }
    if (usage || modelPath.empty()) {
        const char *text = "Usage: Viewer <model.step> [--h <mesh size>]\n"
                           "       Viewer <mesh.obj>\n\n"
                           "The model is scaled to [-1, 1], and h is a length there:\n"
                           "the corpus in data/meshes is h = 0.02.";
        std::cerr << text << "\n";
        QMessageBox::critical(nullptr, "CrossGen Viewer", text);
        return 1;
    }

    CrossGenWidget *widget = nullptr;
    try {
        widget = new CrossGenWidget(modelPath, h);
    } catch (const std::exception &e) {
        std::cerr << "Failed to load " << modelPath << ": " << e.what() << "\n";
        QMessageBox::critical(nullptr, "CrossGen Viewer",
                              QString("Failed to load %1:\n%2")
                                  .arg(QString::fromStdString(modelPath), e.what()));
        return 2;
    }

    widget->setWindowTitle(QString("CrossGen Viewer – %1")
                           .arg(QString::fromStdString(modelPath)));
    widget->resize(1200, 900);
    widget->show();

    return app.exec();
}
