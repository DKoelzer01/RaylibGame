// space/star-year (#1273, Plan 13 step 1): with the star on (RAYLIBGAME_STAR=1, here set by the scenario) the sun direction
// comes from the star's position: +X at world time 0 (today's start), +Z a quarter year later, -X at half a year, and
// the year (bodies.txt: 86400 s) closes. Off, the scene's sun direction is left alone (the A/B switch).
#include "scenario.h"
#include "starmath.h"
#include "world.h"
#include "worldtypes.h"
#include <cmath>
#include <cstdlib>

namespace {
constexpr double kYear = 86400.0;
bool Near(const Vector3& a, double x, double y, double z) {
    return std::fabs(a.x - x) < 1e-3 && std::fabs(a.y - y) < 1e-3 && std::fabs(a.z - z) < 1e-3;
}
struct State { int phase = 0; double target = 0.0; } S;
}

SCENARIO("space/star-year") {
    s.tags = { "space", "star" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 60.0;
    s.step("star configured", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        S = State{};
        _putenv("RAYLIBGAME_STAR=1");
        if (!Star_Active()) { c.fail("no star line in bodies.txt, or the switch did not take"); return true; }
        c.note(TextFormat("star radius %.0f m, distance %.0f m", Star_Radius(), Star_Position(0.0).length()));
        return true;
    });
    struct Case { double t, x, y, z; const char* name; };
    static const Case cases[] = { { 0.0, 1, 0, 0, "start" }, { kYear / 4, 0, 0, 1, "quarter year" }, { kYear / 2, -1, 0, 0, "half year" }, { kYear, 1, 0, 0, "full year" } };
    s.step("sun direction through the year", 30.0, [](ScenarioCtx& c) {
        const Case& k = cases[S.phase];
        if (S.target != k.t + 1.0) { SetWorldTime(k.t); S.target = k.t + 1.0; return false; } // set the clock; check next frame
        if (!Near(c.world.sunDirection, k.x, k.y, k.z)) {
            c.fail(TextFormat("%s: sun direction (%.3f, %.3f, %.3f), expected (%.0f, %.0f, %.0f)", k.name, c.world.sunDirection.x, c.world.sunDirection.y,
                              c.world.sunDirection.z, k.x, k.y, k.z));
            return true;
        }
        c.note(TextFormat("%s ok", k.name));
        return ++S.phase >= 4;
    });
    s.step("switch off", 5.0, [](ScenarioCtx& c) {
        _putenv("RAYLIBGAME_STAR=0");
        (void)c;
        return !Star_Active();
    });
}
