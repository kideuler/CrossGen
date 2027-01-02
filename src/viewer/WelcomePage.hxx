#ifndef __VIEWER_WELCOMEPAGE_HXX__
#define __VIEWER_WELCOMEPAGE_HXX__

// WelcomePage.hxx -- what the window shows while nothing is open: the files it
// had open before and the models that come with the repository, each as its own
// outline.

#include <QDateTime>
#include <QHash>
#include <QPolygonF>
#include <QString>
#include <QStringList>
#include <QWidget>

#include <memory>
#include <vector>

#include "viewer/Session.hxx"

class QLabel;
class QVBoxLayout;

namespace viewer {

// A model's curves, normalised to a unit box with y down.
struct Outline {
    std::vector<QPolygonF> boundary, interfaces;
    bool failed = false;        // the file could not be read
    QDateTime written;          // when it was last, as of this reading
};

// A grid of cards, as many to a row as fit.
class ModelGrid : public QWidget {
    Q_OBJECT
public:
    explicit ModelGrid(QHash<QString, std::shared_ptr<Outline>> &outlines, QWidget *parent = nullptr);
    void setFiles(const QStringList &files);
    const QStringList &files() const { return files_; }

    bool hasHeightForWidth() const override { return true; }
    int heightForWidth(int w) const override;
    QSize sizeHint() const override { return {600, heightForWidth(600)}; }

signals:
    void chosen(const QString &file);

protected:
    void paintEvent(QPaintEvent *event) override;
    void mouseMoveEvent(QMouseEvent *event) override;
    void mouseReleaseEvent(QMouseEvent *event) override;
    void leaveEvent(QEvent *event) override;
    bool event(QEvent *event) override;

private:
    QRectF cardAt(int i) const;
    int indexAt(const QPointF &p) const;
    QHash<QString, std::shared_ptr<Outline>> &outlines_;
    QStringList files_;
    int hover_ = -1;
};

class WelcomePage : public QWidget {
    Q_OBJECT
public:
    WelcomePage(Session &session, QWidget *parent = nullptr);

    void setRecent(const QStringList &files);
    // The folders of .step models the repository has, by name.
    void setExamples(const std::vector<std::pair<QString, QStringList>> &groups);

signals:
    void openRequested();
    void fileRequested(const QString &file);

protected:
    void showEvent(QShowEvent *event) override;
    void changeEvent(QEvent *event) override;

private:
    // Outlines are read one at a time on the session's worker, in between
    // whatever else it is asked for, and only while this page is on screen.
    void readNext();
    ModelGrid *addGroup(const QString &title, const QStringList &files);

    Session &session_;
    QHash<QString, std::shared_ptr<Outline>> outlines_;
    QLabel *mark_, *recentTitle_;
    QVBoxLayout *groups_;
    ModelGrid *recent_;
    std::vector<ModelGrid *> grids_;
    bool reading_ = false;
};

} // namespace viewer

#endif // __VIEWER_WELCOMEPAGE_HXX__
