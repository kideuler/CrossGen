#ifndef __VIEWER_DRAWER_HXX__
#define __VIEWER_DRAWER_HXX__

// Drawer.hxx -- the panel under the canvas: one of its pages at a time, picked
// by its heading, with that page's own buttons across from it.

#include <QString>
#include <QWidget>

#include <functional>
#include <vector>

class QButtonGroup;
class QHBoxLayout;
class QStackedWidget;

namespace viewer {

class Drawer : public QWidget {
public:
    struct Button {
        QString text, tip;
        std::function<void()> run;
    };

    explicit Drawer(QWidget *parent = nullptr);
    void addPage(const QString &heading, QWidget *page, const std::vector<Button> &buttons);
    int  page() const;
    void setPage(int i);

private:
    QHBoxLayout *head_;
    QButtonGroup *headings_;
    QStackedWidget *pages_, *buttons_;
};

} // namespace viewer

#endif // __VIEWER_DRAWER_HXX__
