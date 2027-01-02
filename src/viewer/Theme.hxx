#ifndef __VIEWER_THEME_HXX__
#define __VIEWER_THEME_HXX__

// Theme.hxx -- what the window looks like: its colours, its style and its
// icons. The picture's own background is another switch (Export.hxx), since a
// figure wants white paper whatever the window around it is like.

#include <QColor>
#include <QIcon>
#include <QPixmap>
#include <QString>

namespace viewer::theme {

enum class Appearance { System, Light, Dark };

struct Colours {
    QColor window, panel, raised, hover, border, text, muted, accent, accentHover, onAccent, pass, fail, warn;
    bool dark = false;
};

// Applies to the whole application, and again whenever the system changes its
// mind while `System` is chosen.
void apply(Appearance a);
const Colours &colours();

// One of the line icons below by name, in the text's colour of the present
// theme and greyed where disabled; `onAccent` for one on a filled button.
QIcon icon(const QString &name, bool onAccent = false);

// The application's own icon, from the SVG the bundle's is made from.
QIcon appIcon();
QPixmap appPixmap(int size, double devicePixelRatio);

} // namespace viewer::theme

#endif // __VIEWER_THEME_HXX__
