#ifndef STACK_LAYERS_EXTRA_H
#define STACK_LAYERS_EXTRA_H

// (#2516 new stack) The fine erosion pass (fine_erosion.h) is on. --drawn (RAYLIBGAME_STACK_ERODE=0) puts back what it replaced:
// the drawn valley sides (layers_valley.h) at 10 m (--no-valley, RAYLIBGAME_STACK_VALLEY=0); --fine, which implies --drawn,
// (_FINE=1) runs them again at 2 m, after the weathering, and
// lays the fine waterways (layers_creek.h, --no-creek, _CREEK=0; else at 5 m) on that: give it a small --km inside a larger --world-km.
// The river curves (layers_course.h) are on: --no-course or RAYLIBGAME_STACK_COURSE=0 turns them off.
// The switches of layers 3, 5, 7 and 8, each off by default: stacksim --ice --under --rock3d --weather,
// or RAYLIBGAME_STACK_ICE=1 (and _UNDER, _ROCK3D, _WEATHER). --rock3d computes 2 m nodes over the whole area: give it a
// small --km inside a larger --world-km.
#include <cstdlib>
#include <string>
#include "layers_course.h"
#include "layers_creek.h"
#include "layers_detail.h"
#include "layers_ice.h"
#include "layers_rock3d.h"
#include "layers_under.h"
#include "layers_valley.h"
#include "layers_weather.h"

namespace stack {

struct Extras { bool ice = false, under = false, rock3d = false, weather = false, course = true, valley = true, fine = false, creek = true, erode = true, detail = false, surf = false; };
inline Extras& ExtraOn() {
    static Extras e = [] {
        auto on = [](const char* n) { const char* v = getenv(n); return v && v[0] == '1'; };
        const bool fine = on("RAYLIBGAME_STACK_FINE"); // drawn ground only
        return Extras{ on("RAYLIBGAME_STACK_ICE"), on("RAYLIBGAME_STACK_UNDER"), on("RAYLIBGAME_STACK_ROCK3D"), on("RAYLIBGAME_STACK_WEATHER"),
                       !getenv("RAYLIBGAME_STACK_COURSE") || on("RAYLIBGAME_STACK_COURSE"),
                       !getenv("RAYLIBGAME_STACK_VALLEY") || on("RAYLIBGAME_STACK_VALLEY"), fine,
                       !getenv("RAYLIBGAME_STACK_CREEK") || on("RAYLIBGAME_STACK_CREEK"),
                       !fine && (!getenv("RAYLIBGAME_STACK_ERODE") || on("RAYLIBGAME_STACK_ERODE")), on("RAYLIBGAME_STACK_DETAIL"), on("RAYLIBGAME_STACK_SURF") };
    }();
    return e;
}
inline bool ExtraArg(const std::string& a) {
    bool* f = a == "--ice" ? &ExtraOn().ice : a == "--under" ? &ExtraOn().under : a == "--rock3d" ? &ExtraOn().rock3d : a == "--weather" ? &ExtraOn().weather : a == "--detail" ? &ExtraOn().detail : a == "--course" ? &ExtraOn().course : a == "--surf" ? &ExtraOn().surf : nullptr;
    if (f) *f = true;
    if (a == "--no-course") { ExtraOn().course = false; return true; }
    if (a == "--no-valley") { ExtraOn().valley = false; return true; }
    if (a == "--no-creek") { ExtraOn().creek = false; return true; }
    if (a == "--drawn") { ExtraOn().erode = false; return true; }
    if (a == "--fine") { ExtraOn().fine = true; ExtraOn().erode = false; return true; }
    return f != nullptr;
}

} // namespace stack

#endif // STACK_LAYERS_EXTRA_H
