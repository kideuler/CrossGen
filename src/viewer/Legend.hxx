#ifndef __VIEWER_LEGEND_HXX__
#define __VIEWER_LEGEND_HXX__

// Legend.hxx -- a colour key as data.
//
// A mode says what its colours mean by returning these from legends(); how
// they look is the overlay's business (Overlay.hxx), which draws the same key
// over the canvas, into a PNG and onto a PDF page. Render.hxx has the keys of
// what it draws for more than one method, next to the routines that draw it, so
// that the two cannot disagree. What only one of them has in its picture has its
// key in that mode.

#include <functional>
#include <string>
#include <vector>

namespace viewer {

struct Legend {
    // What a row's swatch looks like: what it stands for in the picture.
    enum class Mark { Fill, Line, Disk };

    struct Row {
        float r = 0.0f, g = 0.0f, b = 0.0f;
        std::string label;
        Mark mark = Mark::Fill;
        float alpha = 1.0f;      // of a fill that is a shading over the picture
    };

    // Rows for what the picture has, rather than for all it could have had: a
    // key lies over the picture. One without rows or a ramp is not shown.
    std::string title;
    std::vector<Row> rows;

    // A ramp instead of rows when `ramp` is set: the colour at t in [0, 1],
    // and the values at its two ends. `zero` marks the middle of a diverging
    // one, where the sign changes.
    std::function<void(double t, float &r, float &g, float &b)> ramp{};
    double low = 0.0, high = 1.0;
    bool zero = false;

    // Whether the colours were chosen against the dark background and go
    // through adaptForLight() on the white one (Export.hxx), as the picture's
    // own do. Off for a ramp that is stepped for each background by itself.
    bool adapts = true;

    // Which half of a split window it belongs to.
    bool rightHalf = false;
};

} // namespace viewer

#endif // __VIEWER_LEGEND_HXX__
