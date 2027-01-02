#ifndef __VIEWER_RESULTS_HXX__
#define __VIEWER_RESULTS_HXX__

// Results.hxx -- what every run of a method came to, in one table.
//
// Methods are judged against each other on one model, and the log has each
// one's numbers a page apart. So after every stage the session grades what the
// method has made by then -- its blocks by BlockDecomposition's four qualities
// (docs/block_decomposition_metrics.md), its quads by their scaled Jacobians --
// and keeps one row per run until the table is cleared, whatever is opened and
// chosen in between.

#include <QString>
#include <QWidget>

#include <limits>
#include <memory>
#include <string>
#include <vector>

#include "mesh/BoundaryFeatures.hxx"
#include "mesh/FeatureFrame.hxx"
#include "mesh/Mesh.hxx"

class QTableWidget;

namespace viewer {

class Mode;

struct Result {
    static constexpr double none = std::numeric_limits<double>::quiet_NaN();

    std::string model, method; // as the run calls itself (Mode::runName())
    std::string path;          // the model's file, since two can have one name
    std::string stage;         // the furthest of the run
    double h = 0.0;            // the triangle mesh's; 0 for an OBJ, which has no such thing
    double seconds = 0.0;      // what the stages took to compute

    int blocks = -1;           // -1 before there are any
    double regularity = none, alignment = none, angles = none, chords = none;

    int quads = -1, inverted = 0;
    double worstJacobian = none, meanJacobian = none, quadAlignment = none;
};

// Grades a mode's blocks and quads at the stage it is at, on the worker thread.
// The walls' frame that the alignment is measured against is a solve on a mesh,
// and is kept for the stages after.
class Grader {
public:
    // False when the mode has neither a block nor a quad yet. The blocks are
    // graded on the mesh the method lays out, and the quads on the `model` as it
    // was opened: the pipelines take circular inclusions out before the layout
    // and fill them in again with the mesh.
    bool grade(const Mode &mode, const std::shared_ptr<Mesh> &model, Result &r);

private:
    struct Frame {
        std::shared_ptr<const Mesh> mesh;   // which the frame refers to
        std::unique_ptr<FeatureFrame> frame;
    };
    const FeatureFrame &frameOf(const std::shared_ptr<Mesh> &mesh);
    std::vector<Frame> frames_;
};

class ResultsPanel : public QWidget {
public:
    explicit ResultsPanel(QWidget *parent = nullptr);
    void setResults(const std::vector<Result> &results);

    // The table as text, its columns between `separator`s: tabs for the
    // clipboard, which a spreadsheet pastes into cells, and commas for a file.
    static QString text(const std::vector<Result> &results, QChar separator);

private:
    QTableWidget *table_;
};

} // namespace viewer

#endif // __VIEWER_RESULTS_HXX__
