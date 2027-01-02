#ifndef __VIEWER_SIDEPANEL_HXX__
#define __VIEWER_SIDEPANEL_HXX__

// SidePanel.hxx -- the model, the methods, and where the running one has got
// to, down the left of the window. Everything in it is read from the session
// and built again when that changes; nothing in it knows a method by name.

#include <QPushButton>
#include <QWidget>

#include <vector>

#include "viewer/Session.hxx"

class QLabel;
class QVBoxLayout;

namespace viewer {

// A column of rows that can be pointed at and clicked, painted by what fills
// them: the methods and the stages are both lists of a few lines with a mark in
// front, which is less than an item view and its delegate.
class RowList : public QWidget {
    Q_OBJECT
public:
    explicit RowList(QWidget *parent = nullptr);

    struct Row {
        // The cap of a key, or a stage's ring: still ahead, done, being
        // computed, or with nothing to show for it.
        enum class Mark { Key, Ahead, Done, Running, Refused };
        Mark    mark = Mark::Key;
        bool    current = false;
        QString badge;          // in the mark: a key, a stage's number
        QString title, detail;  // the detail under the title
        QString aside;          // at the right: the seconds a stage took
        QString tip;
        bool    enabled = true;
    };
    void setRows(std::vector<Row> rows, bool joined);
    // The current row is the one that is being computed, until the next setRows().
    void setRunning();

signals:
    void chosen(int row);

protected:
    void paintEvent(QPaintEvent *event) override;
    void mouseMoveEvent(QMouseEvent *event) override;
    void mouseReleaseEvent(QMouseEvent *event) override;
    void leaveEvent(QEvent *event) override;
    bool event(QEvent *event) override;

private:
    int rowAt(double y) const;
    double heightOf(const Row &r) const { return r.detail.isEmpty() ? 31.0 : 46.0; }
    std::vector<Row> rows_;
    bool joined_ = false;       // by a line from mark to mark
    int hover_ = -1;
};

// A button that says which key does the same, and is as wide as it is given.
class KeyButton : public QPushButton {
    Q_OBJECT
public:
    KeyButton(const QString &text, const QString &key, QWidget *parent = nullptr);
    void setKey(const QString &key);
    QSize sizeHint() const override { return {120, QPushButton::sizeHint().height()}; }
    QSize minimumSizeHint() const override { return {60, sizeHint().height()}; }

protected:
    void paintEvent(QPaintEvent *event) override;

private:
    QString key_;
};

class SidePanel : public QWidget {
    Q_OBJECT
public:
    explicit SidePanel(Session &session, QWidget *parent = nullptr);

signals:
    void openRequested();
    void meshRequested();
    // A method with no mesh to run on asks for one first.
    void methodRequested(const ModeInfo &info);

public slots:
    // Called for everything the session reports, but not while it is busy: then
    // what the panel shows is what was last known, greyed.
    void refresh();
    void showBusy();
    void showRunAll();

protected:
    void changeEvent(QEvent *event) override;

private:
    void fillModel();
    void fillMethods();
    void fillStages();

    Session &session_;

    QLabel *modelName_, *modelFacts_;
    KeyButton *mesh_;

    QWidget *methods_;
    QLabel *methodsHint_;
    RowList *methodList_;

    QWidget *running_;
    QLabel *methodName_, *methodFacts_;
    RowList *stageList_ = nullptr;
    KeyButton *next_, *toEnd_, *restart_;
    QWidget *actions_;
    QVBoxLayout *actionRows_;
    QString actionsShown_;      // what the buttons were built from
};

} // namespace viewer

#endif // __VIEWER_SIDEPANEL_HXX__
