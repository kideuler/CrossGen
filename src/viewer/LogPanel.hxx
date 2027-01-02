#ifndef __VIEWER_LOGPANEL_HXX__
#define __VIEWER_LOGPANEL_HXX__

// LogPanel.hxx -- the report of every stage, kept for as long as the model is
// open. The lines are the ones the methods have always written, "[Stage] what
// it found", with what matters in them picked out in colour.

#include <QWidget>

#include "viewer/Log.hxx"

class QPlainTextEdit;

namespace viewer {

class LogPanel : public QWidget {
    Q_OBJECT
public:
    explicit LogPanel(Log &log, QWidget *parent = nullptr);
    QString text() const;

protected:
    bool eventFilter(QObject *on, QEvent *event) override;
    void changeEvent(QEvent *event) override;

private:
    void append(const QString &line);
    void insert(const QString &line);
    QPlainTextEdit *view_;
    QStringList lines_;         // to be coloured again when the theme changes
};

} // namespace viewer

#endif // __VIEWER_LOGPANEL_HXX__
