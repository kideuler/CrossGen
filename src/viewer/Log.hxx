#ifndef __VIEWER_LOG_HXX__
#define __VIEWER_LOG_HXX__

// Log.hxx -- where a method says what it did.
//
// Every stage of every mode reports through log(), one line at a time, and the
// log panel shows the lines. A stage runs on the worker thread (Session.hxx)
// while the panel lives on the GUI thread, so this is a signal and not a list:
// Qt queues a line written from another thread and delivers it in order, which
// is what lets a solve of a minute be read while it is still running.

#include <QObject>
#include <QString>

#include <string>

namespace viewer {

class Log : public QObject {
    Q_OBJECT
public:
    using QObject::QObject;

    // One line of the report. Callable from any thread.
    void log(const std::string &line) { emit logged(QString::fromUtf8(line.c_str())); }

    void clear() { emit cleared(); }

signals:
    void logged(const QString &line);
    void cleared();
};

} // namespace viewer

#endif // __VIEWER_LOG_HXX__
