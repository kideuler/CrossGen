#include "viewer/LogPanel.hxx"

#include "viewer/Theme.hxx"

#include <QEvent>
#include <QFontDatabase>
#include <QKeyEvent>
#include <QPlainTextEdit>
#include <QRegularExpression>
#include <QScrollBar>
#include <QTextCursor>
#include <QVBoxLayout>

namespace viewer {

LogPanel::LogPanel(Log &log, QWidget *parent) : QWidget(parent) {
    view_ = new QPlainTextEdit(this);
    view_->setObjectName(QStringLiteral("log"));
    view_->setReadOnly(true);
    view_->setLineWrapMode(QPlainTextEdit::WidgetWidth);
    view_->setMaximumBlockCount(20000);
    view_->setMinimumHeight(60);
    QFont mono = QFontDatabase::systemFont(QFontDatabase::FixedFont);
    mono.setPixelSize(12);
    view_->setFont(mono);
    view_->installEventFilter(this);

    auto *column = new QVBoxLayout(this);
    column->setContentsMargins(0, 0, 0, 0);
    column->addWidget(view_);

    connect(&log, &Log::logged, this, &LogPanel::append);
    connect(&log, &Log::cleared, this, [this] {
        lines_.clear();
        view_->clear();
    });
}

QString LogPanel::text() const { return lines_.join(QLatin1Char('\n')) + QLatin1Char('\n'); }

void LogPanel::append(const QString &line) {
    lines_ << line;
    // Followed while the end is in sight, and left alone once it has been
    // scrolled away from: a solve that reports should not take the page away
    // from under someone reading the last one.
    QScrollBar *bar = view_->verticalScrollBar();
    const bool follow = bar->value() >= bar->maximum() - 4;
    insert(line);
    if (follow) bar->setValue(bar->maximum());
}

void LogPanel::insert(const QString &line) {
    const theme::Colours &c = theme::colours();
    static const QRegularExpression marks(QStringLiteral(
        R"((^\[[^\]]+\])|(\[PASS\])|(\[FAIL\]|\bFAILED\b|\bfailed\b|\brefused\b))"));
    QTextCursor at(view_->document());
    at.movePosition(QTextCursor::End);
    if (!view_->document()->isEmpty()) at.insertBlock();

    QTextCharFormat plain, tag, pass, fail;
    plain.setForeground(c.text);
    tag.setForeground(c.accent);
    pass.setForeground(c.pass);
    fail.setForeground(c.fail);
    pass.setFontWeight(QFont::DemiBold);
    fail.setFontWeight(QFont::DemiBold);
    qsizetype from = 0;
    for (auto it = marks.globalMatch(line); it.hasNext();) {
        const QRegularExpressionMatch m = it.next();
        at.insertText(line.mid(from, m.capturedStart() - from), plain);
        at.insertText(m.captured(), m.hasCaptured(3) ? fail : m.hasCaptured(2) ? pass : tag);
        from = m.capturedEnd();
    }
    at.insertText(line.mid(from), plain);
}

bool LogPanel::eventFilter(QObject *on, QEvent *event) {
    // The window's Copy is the picture's. While something is selected here the
    // key means that, and a text that is not to be edited does not claim it.
    if (event->type() == QEvent::ShortcutOverride && static_cast<QKeyEvent *>(event)->matches(QKeySequence::Copy) &&
        view_->textCursor().hasSelection()) {
        event->accept();
        return true;
    }
    return QWidget::eventFilter(on, event);
}

void LogPanel::changeEvent(QEvent *event) {
    QWidget::changeEvent(event);
    if (event->type() != QEvent::PaletteChange) return;
    view_->clear();
    for (const QString &line : lines_) insert(line);
    view_->verticalScrollBar()->setValue(view_->verticalScrollBar()->maximum());
}

} // namespace viewer
