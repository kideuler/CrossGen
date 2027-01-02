#include "viewer/SettingsDialog.hxx"

#include "viewer/Workspace.hxx"

#include <QCheckBox>
#include <QComboBox>
#include <QDialogButtonBox>
#include <QDoubleSpinBox>
#include <QFormLayout>
#include <QLabel>
#include <QPushButton>
#include <QScreen>
#include <QScrollArea>
#include <QSpinBox>
#include <QVBoxLayout>

#include <algorithm>
#include <cmath>
#include <exception>

namespace viewer {

namespace {

// The tip on the label as well, and the label on the middle of its box: a form
// layout gives it the height of a line of text and lines up the tops.
void dressLabel(QFormLayout *form, QWidget *box, const QString &tip) {
    QWidget *label = form->labelForField(box);
    label->setToolTip(tip);
    box->ensurePolished();
    label->setMinimumHeight(box->sizeHint().height());
}

} // namespace

SettingsDialog::SettingsDialog(const Workspace &ws, const QString &title, const QString &acceptButton)
    : QDialog(ws.window), unattended_(ws.unattended), unit_(ws.model.unit()) {
    setWindowTitle(title);

    // A form can be taller than a laptop's screen, and a dialog whose button is
    // below its edge cannot be answered; so the rows scroll and the buttons
    // stay.
    auto *rows = new QWidget;
    form_ = new QFormLayout(rows);
    form_->setContentsMargins(18, 16, 18, 10);
    form_->setHorizontalSpacing(16);
    form_->setVerticalSpacing(9);
    form_->setFieldGrowthPolicy(QFormLayout::AllNonFixedFieldsGrow);
    form_->setLabelAlignment(Qt::AlignLeft | Qt::AlignVCenter);
    auto *scroll = new QScrollArea(this);
    scroll->setObjectName(QStringLiteral("formScroll"));
    scroll->setFrameShape(QFrame::NoFrame);
    scroll->setWidgetResizable(true);
    scroll->setHorizontalScrollBarPolicy(Qt::ScrollBarAlwaysOff);
    scroll->setWidget(rows);

    auto *buttons = new QDialogButtonBox(QDialogButtonBox::Ok | QDialogButtonBox::Cancel, this);
    buttons->button(QDialogButtonBox::Ok)->setText(acceptButton);
    buttons->button(QDialogButtonBox::Ok)->setDefault(true);
    defaults_ = buttons->addButton(tr("Defaults"), QDialogButtonBox::ResetRole);
    connect(buttons, &QDialogButtonBox::accepted, this, &QDialog::accept);
    connect(buttons, &QDialogButtonBox::rejected, this, &QDialog::reject);
    connect(defaults_, &QPushButton::clicked, this, [this] {
        restoring_ = true;      // one answer for all of them, not one each
        for (const auto &f : restore_) f();
        restoring_ = false;
        changed();
    });

    auto *column = new QVBoxLayout(this);
    column->setContentsMargins(0, 0, 0, 0);
    column->setSpacing(0);
    column->addWidget(scroll, 1);
    auto *foot = new QVBoxLayout;
    foot->setContentsMargins(18, 8, 18, 14);
    foot->addWidget(buttons);
    column->addLayout(foot);
}

QDoubleSpinBox *SettingsDialog::number(const QString &label, double &value, double fallback, const Range &range,
                                       const QString &tip) {
    auto *box = new QDoubleSpinBox(this);
    box->setRange(range.min, range.max);
    box->setDecimals(range.decimals);
    box->setSingleStep(range.step);
    box->setSpecialValueText(range.atMinimum);
    box->setValue(value);
    box->setToolTip(tip);
    connect(box, &QDoubleSpinBox::valueChanged, this, &SettingsDialog::changed);
    form_->addRow(label, box);
    dressLabel(form_, box, tip);
    write_.push_back([box, &value] { value = box->value(); });
    restore_.push_back([box, fallback] { box->setValue(fallback); });
    return box;
}

QDoubleSpinBox *SettingsDialog::length(const QString &label, double &value, double fallback, Range range,
                                       const QString &tip) {
    range.min *= unit_;
    range.max *= unit_;
    range.step *= unit_;
    range.decimals = std::max(0, range.decimals - static_cast<int>(std::lround(std::log10(unit_))));
    return number(label, value, fallback * unit_, range, tip);
}

QSpinBox *SettingsDialog::integer(const QString &label, int &value, int fallback, int min, int max,
                                  const QString &tip, const QString &atMinimum) {
    auto *box = new QSpinBox(this);
    box->setRange(min, max);
    box->setSpecialValueText(atMinimum);
    box->setValue(value);
    box->setToolTip(tip);
    connect(box, &QSpinBox::valueChanged, this, &SettingsDialog::changed);
    form_->addRow(label, box);
    dressLabel(form_, box, tip);
    write_.push_back([box, &value] { value = box->value(); });
    restore_.push_back([box, fallback] { box->setValue(fallback); });
    return box;
}

QCheckBox *SettingsDialog::toggle(const QString &label, bool &value, bool fallback, const QString &tip) {
    auto *box = new QCheckBox(label, this);
    box->setChecked(value);
    box->setToolTip(tip);
    connect(box, &QCheckBox::toggled, this, &SettingsDialog::changed);
    form_->addRow(box);
    write_.push_back([box, &value] { value = box->isChecked(); });
    restore_.push_back([box, fallback] { box->setChecked(fallback); });
    return box;
}

QComboBox *SettingsDialog::choice(const QString &label, int &value, int fallback,
                                  const std::vector<std::pair<int, QString>> &items, const QString &tip) {
    auto *box = new QComboBox(this);
    for (const auto &[data, text] : items) box->addItem(text, data);
    auto select = [box](int v) { box->setCurrentIndex(std::max(0, box->findData(v))); };
    select(value);
    box->setToolTip(tip);
    connect(box, &QComboBox::currentIndexChanged, this, &SettingsDialog::changed);
    form_->addRow(label, box);
    dressLabel(form_, box, tip);
    write_.push_back([box, &value] { value = box->currentData().toInt(); });
    restore_.push_back([select, fallback] { select(fallback); });
    return box;
}

QLabel *SettingsDialog::readout(const QString &label, std::function<QString()> text) {
    auto *out = new QLabel(this);
    out->setObjectName(QStringLiteral("readout"));
    out->setTextFormat(Qt::PlainText);
    out->setTextInteractionFlags(Qt::TextSelectableByMouse);
    form_->addRow(label, out);
    onChange([out, text = std::move(text)] {
        // Called from a widget's signal, where an exception that escaped would
        // end the program rather than the dialog.
        try {
            out->setText(text());
        } catch (const std::exception &e) {
            out->setText(QString::fromUtf8(e.what()));
        }
    });
    return out;
}

void SettingsDialog::heading(const QString &text) {
    auto *label = new QLabel(text, this);
    label->setObjectName(QStringLiteral("formHeading"));
    form_->addRow(label);
}

void SettingsDialog::note(const QString &text) {
    auto *label = new QLabel(text, this);
    label->setObjectName(QStringLiteral("formNote"));
    label->setWordWrap(true);
    label->setMinimumWidth(380);
    form_->addRow(label);
}

void SettingsDialog::onChange(std::function<void()> f) { react_.push_back(std::move(f)); }

void SettingsDialog::changed() {
    if (restoring_) return;
    for (const auto &f : react_) f();
}

bool SettingsDialog::ask() {
    if (unattended_) return true;
    defaults_->setVisible(!restore_.empty());
    changed();
    // As tall as its rows, where the screen has that much.
    const QWidget *rows = findChild<QScrollArea *>()->widget();
    const int most = screen() ? screen()->availableGeometry().height() - 80 : 800;
    const QSize want = rows->sizeHint();
    resize(std::max(460, want.width() + 24), std::min(most, want.height() + 64));
    if (exec() != QDialog::Accepted) return false;
    for (const auto &f : write_) f();
    return true;
}

} // namespace viewer
