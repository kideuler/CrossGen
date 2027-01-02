#include "viewer/Theme.hxx"

#include <QApplication>
#include <QGuiApplication>
#include <QHash>
#include <QPainter>
#include <QPalette>
#include <QProxyStyle>
#include <QStyleHints>
#include <QSvgRenderer>

namespace viewer::theme {

namespace {

Colours g_colours;
Appearance g_appearance = Appearance::System;

Colours light() {
    Colours c;
    c.window      = QColor(0xf3, 0xf4, 0xf7);
    c.panel       = QColor(0xff, 0xff, 0xff);
    c.raised      = QColor(0xff, 0xff, 0xff);
    c.hover       = QColor(0xe9, 0xed, 0xf4);
    c.border      = QColor(0xdb, 0xdf, 0xe7);
    c.text        = QColor(0x1b, 0x20, 0x2a);
    c.muted       = QColor(0x66, 0x70, 0x82);
    c.accent      = QColor(0x2b, 0x62, 0xd9);
    c.accentHover = QColor(0x21, 0x53, 0xc0);
    c.onAccent    = QColor(0xff, 0xff, 0xff);
    c.pass        = QColor(0x1a, 0x7f, 0x46);
    c.fail        = QColor(0xc0, 0x2f, 0x35);
    c.warn        = QColor(0x96, 0x5e, 0x06);
    return c;
}

Colours dark() {
    Colours c;
    c.window      = QColor(0x1a, 0x1d, 0x23);
    c.panel       = QColor(0x22, 0x26, 0x2e);
    c.raised      = QColor(0x2b, 0x30, 0x3a);
    c.hover       = QColor(0x31, 0x37, 0x43);
    c.border      = QColor(0x38, 0x3e, 0x4a);
    c.text        = QColor(0xe7, 0xea, 0xf0);
    c.muted       = QColor(0x9a, 0xa4, 0xb5);
    c.accent      = QColor(0x3d, 0x78, 0xec);
    c.accentHover = QColor(0x54, 0x8b, 0xf5);
    c.onAccent    = QColor(0xff, 0xff, 0xff);
    c.pass        = QColor(0x5c, 0xc8, 0x8c);
    c.fail        = QColor(0xf2, 0x7c, 0x7f);
    c.warn        = QColor(0xe0, 0xb0, 0x5c);
    c.dark        = true;
    return c;
}

// Fusion, on every platform: the sheet below is written against it, and macOS's
// own style ignores half of what a sheet asks for. Less the icons a Linux
// desktop has it put on every OK and Cancel.
class Style : public QProxyStyle {
public:
    Style() : QProxyStyle(QStringLiteral("Fusion")) {}
    int styleHint(StyleHint hint, const QStyleOption *option, const QWidget *widget,
                  QStyleHintReturn *data) const override {
        if (hint == SH_DialogButtonBox_ButtonsHaveIcons) return 0;
        return QProxyStyle::styleHint(hint, option, widget, data);
    }
};

QPalette paletteOf(const Colours &c) {
    QPalette p;
    p.setColor(QPalette::Window, c.window);
    p.setColor(QPalette::WindowText, c.text);
    p.setColor(QPalette::Base, c.panel);
    p.setColor(QPalette::AlternateBase, c.window);
    p.setColor(QPalette::Text, c.text);
    p.setColor(QPalette::PlaceholderText, c.muted);
    p.setColor(QPalette::Button, c.raised);
    p.setColor(QPalette::ButtonText, c.text);
    p.setColor(QPalette::BrightText, c.fail);
    p.setColor(QPalette::ToolTipBase, c.raised);
    p.setColor(QPalette::ToolTipText, c.text);
    p.setColor(QPalette::Highlight, c.accent);
    p.setColor(QPalette::HighlightedText, c.onAccent);
    p.setColor(QPalette::Link, c.accent);
    p.setColor(QPalette::Light, c.raised.lighter(110));
    p.setColor(QPalette::Midlight, c.hover);
    p.setColor(QPalette::Mid, c.border);
    p.setColor(QPalette::Dark, c.border.darker(115));
    p.setColor(QPalette::Shadow, c.border.darker(150));
    for (const QPalette::ColorRole r : {QPalette::WindowText, QPalette::Text, QPalette::ButtonText}) {
        QColor off = c.muted;
        off.setAlpha(130);
        p.setColor(QPalette::Disabled, r, off);
    }
    return p;
}

QString sheetOf(const Colours &c) {
    QString s = QStringLiteral(R"(
QToolTip { background: @raised; color: @text; border: 1px solid @border; padding: 5px 7px; }

QMenuBar { background: @window; border-bottom: 1px solid @border; padding: 2px 4px; }
QMenuBar::item { padding: 4px 9px; border-radius: 5px; background: transparent; }
QMenuBar::item:selected { background: @hover; }
QMenu { background: @raised; border: 1px solid @border; padding: 5px; }
QMenu::item { padding: 5px 26px 5px 24px; border-radius: 5px; }
QMenu::item:selected { background: @accent; color: @onAccent; }
QMenu::item:disabled { color: @disabled; background: transparent; }
QMenu::separator { height: 1px; background: @border; margin: 5px 8px; }

QToolBar { background: @window; border: none; border-bottom: 1px solid @border; padding: 5px 8px; spacing: 3px; }
QToolBar::separator { width: 1px; background: @border; margin: 5px 6px; }
QToolBar QToolButton { border: none; border-radius: 6px; padding: 5px; }
QToolBar QToolButton:hover { background: @hover; }
QToolBar QToolButton:pressed, QToolBar QToolButton:checked { background: @pressed; }

QStatusBar { background: @window; border-top: 1px solid @border; }
QStatusBar::item { border: none; }
QStatusBar QLabel { color: @muted; padding: 1px 8px; }

QSplitter::handle { background: @border; }
QSplitter::handle:horizontal { width: 1px; }
QSplitter::handle:vertical { height: 1px; }

#sidePanel, #drawer, #sidePanel QWidget#sideContent { background: @panel; }
#sideScroll { border: none; background: @panel; }
#panelHeading { color: @muted; font-size: 11px; font-weight: 600; }
#modelName, #methodName { font-size: 16px; font-weight: 600; }
#modelFacts, #methodFacts, #hint { color: @muted; }
#rule { background: @border; max-height: 1px; min-height: 1px; border: none; }

QPushButton { background: @raised; border: 1px solid @border; border-radius: 6px; padding: 6px 13px; min-height: 18px; }
QPushButton:hover { background: @hover; }
QPushButton:pressed { background: @pressed; }
QPushButton:disabled { color: @disabled; }
QPushButton:default, QPushButton#primary { background: @accent; border-color: @accent; color: @onAccent; }
QPushButton:default:hover, QPushButton#primary:hover { background: @accentHover; border-color: @accentHover; }
QPushButton:default:disabled, QPushButton#primary:disabled { background: @hover; border-color: @border; color: @disabled; }
QPushButton#quiet { background: transparent; border-color: transparent; text-align: left; padding: 6px 8px; }
QPushButton#quiet:hover { background: @hover; }
QPushButton#quiet:checked { color: @accent; }

QSpinBox, QDoubleSpinBox, QComboBox, QLineEdit { background: @field; border: 1px solid @border; border-radius: 6px; padding: 4px 8px; min-height: 20px; selection-background-color: @accent; selection-color: @onAccent; }
QSpinBox:focus, QDoubleSpinBox:focus, QComboBox:focus, QLineEdit:focus { border-color: @accent; }
QSpinBox:disabled, QDoubleSpinBox:disabled, QComboBox:disabled { color: @disabled; }
QAbstractSpinBox::up-button, QAbstractSpinBox::down-button { subcontrol-origin: border; width: 24px; border: none; background: transparent; }
QAbstractSpinBox::up-button { subcontrol-position: top right; }
QAbstractSpinBox::down-button { subcontrol-position: bottom right; }
QAbstractSpinBox::up-arrow { image: url(:/up.svg); width: 10px; height: 10px; }
QAbstractSpinBox::down-arrow { image: url(:/down.svg); width: 10px; height: 10px; }
QComboBox::drop-down { border: none; width: 24px; }
QComboBox::down-arrow { image: url(:/down.svg); width: 10px; height: 10px; }
QComboBox QAbstractItemView { background: @raised; border: 1px solid @border; selection-background-color: @accent; selection-color: @onAccent; outline: none; }
#formScroll, #formScroll > QWidget > QWidget { background: @window; }
#formHeading { font-weight: 600; padding-top: 6px; }
#formNote { color: @muted; }
#readout { background: @panel; border: 1px solid @border; border-radius: 6px; padding: 7px 9px; color: @muted; }

QPlainTextEdit#log { background: @panel; border: none; padding: 4px 8px; }
#drawerHeading { border: none; border-bottom: 2px solid transparent; background: transparent; color: @muted; font-size: 11px; font-weight: 600; padding: 4px 0px; }
#drawerHeading:hover { color: @text; }
#drawerHeading:checked { color: @text; border-bottom-color: @accent; }
QTableWidget#results { background: @panel; border: none; padding: 2px 6px; }
QTableWidget#results::item { padding: 0px 4px; border-bottom: 1px solid @border; }
QTableWidget#results QHeaderView { background: @panel; }
QTableWidget#results QHeaderView::section { background: @panel; color: @muted; border: none; border-bottom: 1px solid @border; padding: 4px 7px; font-size: 11px; font-weight: 600; }

QScrollBar:vertical { width: 11px; background: transparent; margin: 2px; }
QScrollBar:horizontal { height: 11px; background: transparent; margin: 2px; }
QScrollBar::handle { background: @scroll; border-radius: 3px; }
QScrollBar::handle:vertical { min-height: 32px; }
QScrollBar::handle:horizontal { min-width: 32px; }
QScrollBar::handle:hover { background: @muted; }
QScrollBar::add-line, QScrollBar::sub-line, QScrollBar::add-page, QScrollBar::sub-page { background: none; border: none; width: 0; height: 0; }

#welcome { background: @window; }
#welcomeTitle { font-size: 30px; font-weight: 700; }
#welcomeLine { color: @muted; font-size: 14px; }
)");
    const QHash<QString, QColor> names = {
        {"@window", c.window}, {"@panel", c.panel}, {"@raised", c.raised}, {"@hover", c.hover},
        {"@border", c.border}, {"@text", c.text}, {"@muted", c.muted}, {"@onAccent", c.onAccent},
        {"@pressed", c.dark ? c.hover.lighter(118) : c.hover.darker(106)},
        {"@field", c.dark ? c.window : c.panel},
        {"@scroll", c.dark ? QColor(0x4b, 0x53, 0x62) : QColor(0xc3, 0xc9, 0xd4)},
        {"@disabled", c.dark ? QColor(0x6a, 0x73, 0x83) : QColor(0xa5, 0xad, 0xba)}};
    // The longer name first: "@accent" is the beginning of it.
    s.replace(QStringLiteral("@accentHover"), c.accentHover.name());
    s.replace(QStringLiteral("@accent"), c.accent.name());
    for (auto it = names.begin(); it != names.end(); ++it) s.replace(it.key(), it.value().name());
    return s;
}

// 24 x 24, stroked with a round pen.
const QHash<QString, QString> &iconShapes() {
    static const QHash<QString, QString> shapes = {
        {"open", R"(<path d="M3.5 7.5v10.2a1.8 1.8 0 0 0 1.8 1.8h12.4a1.8 1.8 0 0 0 1.75-1.4l1.5-6.6a1 1 0 0 0-1-1.2H8.2a1.8 1.8 0 0 0-1.75 1.4L4.8 18.6"/><path d="M3.5 8V6.3a1.8 1.8 0 0 1 1.8-1.8h3.6l2.2 2.4h5.6a1.8 1.8 0 0 1 1.8 1.8v1.6"/>)"},
        {"reload", R"(<path d="M19.5 12a7.5 7.5 0 1 1-2.3-5.4"/><path d="M19.8 3.8v4.4h-4.4"/>)"},
        {"clear", R"(<path d="M5 7h14"/><path d="M9.5 7V4.8h5V7"/><path d="M6.8 7l.9 12.2h8.6L17.2 7"/><path d="M10.3 10.5v5.5M13.7 10.5v5.5"/>)"},
        {"mesh", R"(<path d="M4 18.5L12 4.5l8 14z"/><path d="M8 11.5h8M12 18.5l-4-7M12 18.5l4-7"/>)"},
        {"previous", R"(<path d="M14.5 5.5L8 12l6.5 6.5"/>)"},
        {"next", R"(<path d="M9.5 5.5L16 12l-6.5 6.5"/>)"},
        {"end", R"(<path d="M5.5 5.5L12 12l-6.5 6.5"/><path d="M12 5.5l6.5 6.5-6.5 6.5"/>)"},
        {"restart", R"(<path d="M4.5 12a7.5 7.5 0 1 0 2.3-5.4"/><path d="M4.2 3.8v4.4h4.4"/>)"},
        {"fit", R"(<path d="M4.5 9V4.5H9M15 4.5h4.5V9M19.5 15v4.5H15M9 19.5H4.5V15"/><path d="M9 12h6M12 9v6"/>)"},
        {"legend", R"(<path d="M4.5 6.5h3M4.5 12h3M4.5 17.5h3"/><path d="M11 6.5h8.5M11 12h8.5M11 17.5h8.5"/>)"},
        {"contrast", R"(<circle cx="12" cy="12" r="7.5"/><path d="M12 4.5a7.5 7.5 0 0 1 0 15z" fill="@"/>)"},
        {"pdf", R"(<path d="M6 3.8h8l4.5 4.5v11.9H6z"/><path d="M14 3.8v4.5h4.5"/><path d="M12 11v5.5M9.6 14.3l2.4 2.4 2.4-2.4"/>)"},
        {"image", R"(<rect x="4" y="5" width="16" height="14" rx="1.8"/><circle cx="9" cy="9.8" r="1.5"/><path d="M4.5 17l4.6-4.2 3.2 2.8 3.3-3.6 4.2 4.4"/>)"},
        {"sidebar", R"(<rect x="3.8" y="5" width="16.4" height="14" rx="1.8"/><path d="M9.5 5v14"/>)"},
        {"log", R"(<rect x="3.8" y="5" width="16.4" height="14" rx="1.8"/><path d="M3.8 14h16.4"/>)"},
        {"on", R"(<rect x="3.5" y="7" width="17" height="10" rx="5" fill="@"/><circle cx="15.5" cy="12" r="2.6" fill="#ffffff" stroke="none"/>)"},
        {"off", R"(<rect x="3.5" y="7" width="17" height="10" rx="5"/><circle cx="8.5" cy="12" r="2.6" fill="@" stroke="none"/>)"},
        {"copy", R"(<rect x="8.5" y="8.5" width="11" height="11" rx="1.8"/><path d="M15.5 8.3V6.3a1.8 1.8 0 0 0-1.8-1.8H6.3a1.8 1.8 0 0 0-1.8 1.8v7.4a1.8 1.8 0 0 0 1.8 1.8h2"/>)"},
    };
    return shapes;
}

QPixmap drawn(const QString &svg, int size) {
    QSvgRenderer renderer(svg.toUtf8());
    QPixmap pm(size, size);
    pm.fill(Qt::transparent);
    QPainter p(&pm);
    renderer.render(&p);
    return pm;
}

} // namespace

void apply(Appearance a) {
    g_appearance = a;
    const bool first = !qApp->property("crossgenTheme").toBool();
    if (first) {
        qApp->setProperty("crossgenTheme", true);
        QApplication::setStyle(new Style);
#if QT_VERSION >= QT_VERSION_CHECK(6, 5, 0)
        QObject::connect(QGuiApplication::styleHints(), &QStyleHints::colorSchemeChanged, qApp, [] {
            if (g_appearance == Appearance::System) apply(Appearance::System);
        });
#endif
    }
    bool isDark = a == Appearance::Dark;
#if QT_VERSION >= QT_VERSION_CHECK(6, 8, 0)
    // The title bar and the native dialogs go along with it.
    QGuiApplication::styleHints()->setColorScheme(a == Appearance::System ? Qt::ColorScheme::Unknown
                                                  : isDark                ? Qt::ColorScheme::Dark
                                                                          : Qt::ColorScheme::Light);
#endif
#if QT_VERSION >= QT_VERSION_CHECK(6, 5, 0)
    if (a == Appearance::System) isDark = QGuiApplication::styleHints()->colorScheme() == Qt::ColorScheme::Dark;
#endif
    g_colours = isDark ? dark() : light();
    QApplication::setPalette(paletteOf(g_colours));
    qApp->setStyleSheet(sheetOf(g_colours));
}

const Colours &colours() { return g_colours; }

QIcon icon(const QString &name, bool onAccent) {
    const QString shape = iconShapes().value(name);
    QIcon out;
    auto add = [&](QIcon::Mode mode, QIcon::State state, const QColor &colour, double opacity) {
        const QString svg =
            QStringLiteral(R"(<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 24 24" fill="none" stroke="%1" )"
                           R"(stroke-width="1.7" stroke-linecap="round" stroke-linejoin="round" opacity="%2">%3</svg>)")
                .arg(colour.name())
                .arg(opacity)
                .arg(QString(shape).replace(QLatin1Char('@'), colour.name()));
        for (const int size : {18, 20, 36, 40, 60}) out.addPixmap(drawn(svg, size), mode, state);
    };
    const QColor ink = onAccent ? g_colours.onAccent : g_colours.text;
    add(QIcon::Normal, QIcon::Off, ink, 0.85);
    add(QIcon::Normal, QIcon::On, onAccent ? ink : g_colours.accent, 1.0);
    add(QIcon::Disabled, QIcon::Off, g_colours.muted, 0.45);
    add(QIcon::Disabled, QIcon::On, g_colours.muted, 0.45);
    return out;
}

QPixmap appPixmap(int size, double devicePixelRatio) {
    static QSvgRenderer renderer(QStringLiteral(":/crossgen.svg"));
    QPixmap pm(qRound(size * devicePixelRatio), qRound(size * devicePixelRatio));
    pm.fill(Qt::transparent);
    QPainter p(&pm);
    p.setRenderHint(QPainter::Antialiasing);
    renderer.render(&p);
    p.end();
    pm.setDevicePixelRatio(devicePixelRatio);
    return pm;
}

QIcon appIcon() {
    QIcon out;
    for (const int size : {16, 32, 48, 64, 128, 256}) out.addPixmap(appPixmap(size, 1.0));
    return out;
}

} // namespace viewer::theme
