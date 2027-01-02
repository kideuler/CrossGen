#include "viewer/Drawer.hxx"

#include <QAbstractButton>
#include <QButtonGroup>
#include <QHBoxLayout>
#include <QStackedWidget>
#include <QToolButton>
#include <QVBoxLayout>

namespace viewer {

Drawer::Drawer(QWidget *parent) : QWidget(parent) {
    setObjectName(QStringLiteral("drawer"));
    setAttribute(Qt::WA_StyledBackground);
    headings_ = new QButtonGroup(this);
    pages_    = new QStackedWidget(this);
    buttons_  = new QStackedWidget(this);
    buttons_->setSizePolicy(QSizePolicy::Maximum, QSizePolicy::Maximum);

    head_ = new QHBoxLayout;
    head_->setContentsMargins(12, 4, 8, 0);
    head_->setSpacing(14);
    head_->addStretch(1);
    head_->addWidget(buttons_);
    auto *column = new QVBoxLayout(this);
    column->setContentsMargins(0, 0, 0, 0);
    column->setSpacing(0);
    column->addLayout(head_);
    column->addWidget(pages_, 1);
    connect(headings_, &QButtonGroup::idClicked, this, &Drawer::setPage);
}

void Drawer::addPage(const QString &heading, QWidget *page, const std::vector<Button> &buttons) {
    const int i = pages_->addWidget(page);
    auto *title = new QToolButton(this);
    title->setObjectName(QStringLiteral("drawerHeading"));
    title->setText(heading.toUpper());
    title->setCheckable(true);
    title->setChecked(i == 0);
    title->setFocusPolicy(Qt::NoFocus);
    headings_->addButton(title, i);
    head_->insertWidget(i, title);

    auto *row = new QWidget(buttons_);
    auto *line = new QHBoxLayout(row);
    line->setContentsMargins(0, 0, 0, 0);
    line->setSpacing(2);
    line->addStretch(1);
    for (const Button &b : buttons) {
        auto *button = new QToolButton(row);
        button->setText(b.text);
        button->setToolTip(b.tip);
        button->setAutoRaise(true);
        button->setFocusPolicy(Qt::NoFocus);
        connect(button, &QToolButton::clicked, this, b.run);
        line->addWidget(button);
    }
    buttons_->addWidget(row);
}

int Drawer::page() const { return pages_->currentIndex(); }

void Drawer::setPage(int i) {
    if (i < 0 || i >= pages_->count()) return;
    headings_->button(i)->setChecked(true);
    pages_->setCurrentIndex(i);
    buttons_->setCurrentIndex(i);
}

} // namespace viewer
