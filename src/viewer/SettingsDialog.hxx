#ifndef __VIEWER_SETTINGSDIALOG_HXX__
#define __VIEWER_SETTINGSDIALOG_HXX__

// SettingsDialog.hxx -- a form over a settings struct.
//
// Every dialog of every method is the same thing: some numbers and switches of
// an Options struct, a tip on each, a line or two that says what they come to
// on this model, and a button that runs the stage. This is that, one call to a
// row:
//
//     SettingsDialog d(ws_, "FOO — mesh", "Mesh");
//     auto *h = d.number("target edge length", s, &FOOSettings::h, {1e-4, 10.0, 4, 0.01}, "...");
//     d.readout("edges across", [=] { return QString::number(extent / h->value()); });
//     return d.ask();
//
// A row edits a widget and not the setting: the struct is written when the
// dialog is accepted and is as it was when it is cancelled. Its defaults are
// the struct's own, which is what "Defaults" puts back. While the viewer runs
// a method to its end by itself (Workspace::unattended) ask() does not open
// anything and accepts the settings as they are.

#include <QDialog>
#include <QString>

#include <functional>
#include <utility>
#include <vector>

class QCheckBox;
class QComboBox;
class QDoubleSpinBox;
class QFormLayout;
class QLabel;
class QPushButton;
class QSpinBox;

namespace viewer {

struct Workspace;

class SettingsDialog : public QDialog {
    Q_OBJECT
public:
    SettingsDialog(const Workspace &ws, const QString &title, const QString &acceptButton = QStringLiteral("OK"));

    struct Range {
        double min = 0.0, max = 1.0;
        int    decimals = 2;
        double step = 0.1;
        QString atMinimum;      // shown in place of the smallest value: "auto", "none"
    };

    // ── rows ─────────────────────────────────────────────────────────────────
    QDoubleSpinBox *number(const QString &label, double &value, double fallback, const Range &range,
                           const QString &tip);
    // A length in the units of the model, its fallback and its range given for
    // one that spans [-1, 1] and brought to the size of this one.
    QDoubleSpinBox *length(const QString &label, double &value, double fallback, Range range, const QString &tip);
    QSpinBox *integer(const QString &label, int &value, int fallback, int min, int max, const QString &tip,
                      const QString &atMinimum = QString());
    QCheckBox *toggle(const QString &label, bool &value, bool fallback, const QString &tip);
    // `value` is one of the items' first members, whatever their order.
    QComboBox *choice(const QString &label, int &value, int fallback,
                      const std::vector<std::pair<int, QString>> &items, const QString &tip);

    // The same, for a member of a struct whose defaults are its own.
    template <class S> QDoubleSpinBox *number(const QString &label, S &s, double S::*m, const Range &range,
                                              const QString &tip) {
        return number(label, s.*m, S().*m, range, tip);
    }
    template <class S> QSpinBox *integer(const QString &label, S &s, int S::*m, int min, int max,
                                         const QString &tip, const QString &atMinimum = QString()) {
        return integer(label, s.*m, S().*m, min, max, tip, atMinimum);
    }
    template <class S> QCheckBox *toggle(const QString &label, S &s, bool S::*m, const QString &tip) {
        return toggle(label, s.*m, S().*m, tip);
    }
    template <class S> QComboBox *choice(const QString &label, S &s, int S::*m,
                                         const std::vector<std::pair<int, QString>> &items, const QString &tip) {
        return choice(label, s.*m, S().*m, items, tip);
    }

    // What the settings come to, computed again whenever one of them changes.
    // What `text` throws is shown in its place.
    QLabel *readout(const QString &label, std::function<QString()> text);
    void heading(const QString &text);
    void note(const QString &text);
    // Called with every change, and once before the dialog opens: for a row
    // that depends on another.
    void onChange(std::function<void()> f);

    // Shows it; true when it was accepted, with the settings written.
    bool ask();

private:
    void changed();
    const bool unattended_;
    const double unit_;         // Model::unit()
    QFormLayout *form_ = nullptr;
    QPushButton *defaults_ = nullptr;
    std::vector<std::function<void()>> write_, restore_, react_;
    bool restoring_ = false;
};

} // namespace viewer

#endif // __VIEWER_SETTINGSDIALOG_HXX__
