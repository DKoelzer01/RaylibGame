// water/shore-closeup (#3420): a capture view - low and close along the edge of a thin water film on a slope, for A/B
// RAYLIBGAME_WATER_FILM_DRAPE. The steepest open slope within 80 m of the start (the fluid/slope-drain search), 0.5 m^3 poured
// at its top; once the film has settled, the eye stands 2 m past the film's side edge (the farthest `side` distance with a wet
// cell), 0.4 m over the ground, looking back across it. Headless: the only checks are that a thin film is in view when the view
// starts (thin cells, fill 1-63) and that the camera is never inside terrain (expectNoClip).
#include "scenario.h"
#include "fluid.h"
#include "player.h"
#include "world.h"
#include "waterfield.h"
#include "voxel.h"
#include "weather.h"
#include "s0_water_helper.h"
#include "s0world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>

namespace {
struct State {
    Vector3 top{}, down{}, up{}, side{}, mid{};
    bool found = false, haveMid = false, cued = false;
    bool sawWindow = false, foundWater = false, checkedDry = false;
    double poured = 0.0;
    double nextPour = 0.0;
    double pourT0 = -1.0; // S0 only: c.t when the window first exists, the pour/settle clock starts there
    double answerT0 = -1.0; // S0 only: c.clock when pouring starts, the pour-point answer deadline runs from there
    float edge = 0.0f, grade = 0.0f;
    bool waitingWindow = false;
} S;

Vector3 Ortho(Vector3 me) { return Vector3Normalize(Vector3CrossProduct(me, fabsf(me.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 })); }

// The steepest open slope within 80 m of `me`: over the sea's level, falling still 8 m down, each 2 m by a grade under 0.7.
bool FindSlope(ScenarioCtx& c, Vector3 me) {
    const float R = c.field->radius;
    const Vector3 e = Ortho(me), n = Vector3CrossProduct(me, e);
    auto dirAt = [&](float x, float y) { return Vector3Normalize(Vector3Add(me, Vector3Add(Vector3Scale(e, x / R), Vector3Scale(n, y / R)))); };
    // The steepest part of the search ray itself (metres per metre over 8 m): the grade of the eye's own ground, so the eye
    // stays over it instead of sinking into a rise the top 8 m hide.
    auto rayGrade = [&](float x, float y, float dx, float dy, float h0) {
        float g = 0.0f, prev = h0;
        for (int k = 1; k <= 4; ++k) {
            const float h = c.field->elevation(dirAt(x + dx * 2.0f * k, y + dy * 2.0f * k));
            g = std::max(g, (prev - h) / 2.0f);
            prev = h;
        }
        return g;
    };
    float best = 0.0f;
    for (float x = -80.0f; x <= 80.0f; x += 4.0f)
        for (float y = -80.0f; y <= 80.0f; y += 4.0f)
            for (int a = 0; a < 8; ++a) {
                const float ang = a * PI / 4.0f, dx = cosf(ang), dy = sinf(ang);
                const float h0 = c.field->elevation(dirAt(x, y));
                if (h0 < 1.0f) continue; // over the sea's level
                bool ok = true;
                float prev = h0;
                for (int k = 1; k <= 4 && ok; ++k) {
                    const float h = c.field->elevation(dirAt(x + dx * 2.0f * k, y + dy * 2.0f * k));
                    ok = (prev - h) / 2.0f < 0.7f;
                    prev = h;
                }
                if (!ok) continue;
                const float g = (h0 - prev) / 8.0f;
                if (g <= best) continue;
                const Vector3 at = Vector3Scale(dirAt(x, y), R + h0);
                if (!s0world::Owns(*c.body) && Fluid::AnyWaterNear(*c.body, at, 10.0f)) continue; // wet spots: the film would not be the pour's alone
                if (s0world::Owns(*c.body)) { // AnyWaterNear is always false under S0: ask the window instead (once it exists)
                    s0spot::Sample s;
                    if (s0world::Query(*c.body, Vector3Add(at, Vector3Scale(dirAt(x, y), 1.0f)), s) && !std::isnan(s.surfM) && s.surfM > s.bedM) continue;
                }
                S.top = at;
                const Vector3 low = Vector3Scale(dirAt(x + dx * 8.0f, y + dy * 8.0f), R + prev);
                S.up = dirAt(x, y);
                S.down = Vector3Normalize(Vector3Subtract(Vector3Subtract(low, S.top), Vector3Scale(S.up, Vector3DotProduct(Vector3Subtract(low, S.top), S.up))));
                S.side = Vector3CrossProduct(S.up, S.down);
                S.grade = std::max(g, rayGrade(x, y, dx, dy, h0));
                best = g;
            }
    return best > 0.0f;
}

// An eye point `clear` metres over the ground, never under it: the elevation under the eye is the analytic planet height.
Vector3 Eye(ScenarioCtx& c, Vector3 p, float clear) {
    const Vector3 d = Vector3Normalize(p);
    const float minR = c.field->radius + c.field->elevation(d) + clear;
    return Vector3Length(p) < minR ? Vector3Scale(d, minR) : p;
}

// Wet cells around the film (the published cells, 0.25 m apart): thin = fill 1-63 (under the 6 cm sheet rule), deep = 64+.
// The first call finds the film's centre (S.mid, S.haveMid) where the water lies, not where it was poured.
void Count(ScenarioCtx& c, int& thin, int& deep) {
    thin = deep = 0;
    const Vector3 mid = S.haveMid ? S.mid : Vector3Add(S.top, Vector3Scale(S.down, 4.0f));
    const float hz = fminf(1.0f + 10.0f * S.grade, 3.0f);
    Vector3 sum{};
    if (s0world::Owns(*c.body)) {
        // One column per (u, v): Query returns the same column at every height, so a w loop recounts it.
        for (float u = -10.0f; u <= 10.0f; u += 0.25f)
            for (float v = -8.0f; v <= 8.0f; v += 0.25f) {
                const Vector3 p = Vector3Add(mid, Vector3Add(Vector3Scale(S.down, u), Vector3Add(Vector3Scale(S.side, v), Vector3Scale(S.up, hz))));
                s0spot::Sample s;
                if (!s0world::Query(*c.body, p, s) || std::isnan(s.surfM)) continue;
                const float depth = s.surfM - s.bedM;
                if (depth <= 0.0f) continue;
                (depth <= 0.25f * 63.0f / 255.0f ? thin : deep)++;
                sum = Vector3Add(sum, Vector3Add(p, Vector3Scale(S.up, s.surfM - s.heightM))); // the point on the surface, not up to +hz above it
            }
    } else {
        const WaterField::SnapshotPtr snap = WaterField::Current();
        if (!snap) return;
        for (float u = -10.0f; u <= 10.0f; u += 0.25f)
            for (float v = -8.0f; v <= 8.0f; v += 0.25f)
                for (float w = -hz; w <= hz; w += 0.25f) {
                    const Vector3 p = Vector3Add(mid, Vector3Add(Vector3Scale(S.down, u), Vector3Add(Vector3Scale(S.side, v), Vector3Scale(S.up, w))));
                    const int f = WaterField::CellFill(*snap, c.body->id, p, 0);
                    if (f <= 0) continue;
                    (f < 64 ? thin : deep)++;
                    sum = Vector3Add(sum, p);
                }
    }
    if (!S.haveMid && thin + deep > 0) {
        S.mid = Vector3Scale(sum, 1.0f / (float)(thin + deep));
        S.haveMid = true;
    }
}

// The film's side edge: the farthest `side` distance from its centre (0.25 m apart, out to 10 m) with a wet cell over it.
float FilmEdge(ScenarioCtx& c) {
    float edge = 0.0f;
    if (s0world::Owns(*c.body)) {
        for (float v = 0.25f; v <= 10.0f; v += 0.25f) {
            bool wet = false;
            for (float w = -3.0f; w <= 3.0f && !wet; w += 0.25f) {
                const Vector3 p = Vector3Add(Vector3Add(S.mid, Vector3Scale(S.side, v)), Vector3Scale(S.up, w));
                s0spot::Sample s;
                wet = s0world::Query(*c.body, p, s) && !std::isnan(s.surfM) && s.surfM > s.bedM;
            }
            if (!wet) break;
            edge = v;
        }
        return edge;
    }
    const WaterField::SnapshotPtr snap = WaterField::Current();
    if (!snap) return 0.0f;
    for (float v = 0.25f; v <= 10.0f; v += 0.25f) {
        bool wet = false;
        for (float w = -3.0f; w <= 3.0f && !wet; w += 0.25f) {
            const Vector3 p = Vector3Add(Vector3Add(S.mid, Vector3Scale(S.side, v)), Vector3Scale(S.up, w));
            wet = WaterField::CellFill(*snap, c.body->id, p, 0) > 0;
        }
        if (!wet) break;
        edge = v;
    }
    return edge;
}
}

SCENARIO("water/shore-closeup") {
    s.tags = { "fluid", "water" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 300.0;
    s.expectNoClip = true; // the eye sits 0.4 m over the ground: it must never be inside terrain
    s.args = { "--grass-dist", "1" }; // the savanna's grass hides a film: it fades out beyond 1 m of the eye
    s.env = { { "RAYLIBGAME_FLUID_NOEVAP", "1" } }; // a headless run: films that stand

    s.step("find a slope near the start", 60.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        S = State{};
        if (!FindSlope(c, Vector3Normalize(c.body->toLocalD(player.position).toFloat()))) { c.fail("no slope near the start"); return true; }
        S.found = true;
        c.note(TextFormat("slope grade %.2f (%.0f degrees), top at (%.0f %.0f %.0f), up (%.3f %.3f %.3f)", S.grade, atanf(S.grade) * RAD2DEG,
                          S.top.x, S.top.y, S.top.z, S.up.x, S.up.y, S.up.z));
        return true;
    });
    s.step("pour and settle", 90.0, [](ScenarioCtx& c) {
        const bool s0 = s0world::Owns(*c.body);
        if (s0) {
            // The window follows the player, who still stands at the start up to 80 m from the slope: stand at the top so the window covers the pour point.
            c.camera(Vector3Add(S.top, Vector3Scale(S.up, 1.0f)), Vector3Add(S.top, Vector3Scale(S.down, 4.0f)), S.up);
            if (!s0world::Active() || !s0world::Active()->view().now) {
                S.waitingWindow = true;
                c.waitingForWall("the S0 window");
                if (c.clock > 30.0) { c.fail("dry guard: window did not exist after 30 s (view().now=0)"); return true; }
                return false; // no pour until the window exists
            }
            S.waitingWindow = false;
            if (S.pourT0 < 0.0) {
                S.pourT0 = c.t; S.nextPour = c.t; S.answerT0 = c.clock; // the wait advanced c.t: pour and settle run from readiness
                S.sawWindow = true;
            }
        }
        if (c.t >= S.nextPour - 1e-6 && c.t < (s0 ? S.pourT0 + 2.0 : 2.0)) { // 1e-6: nextPour lands on a frame (fluid/displaced, #3427). 0.025 m^3 each 0.1 s
            S.nextPour = c.t + 0.1;
            const float got = s0water::Pour(*c.body, Vector3Add(S.top, Vector3Scale(S.up, 0.3f)), 0.025f);
            if (got <= 0.0f) { c.fail("pour accepted nothing"); return true; }
            S.poured += got;
        }
        if (s0 && S.pourT0 >= 0.0 && !S.checkedDry) {
            // The window answers only once it holds water, so the answer is required after the pour, not before it.
            const Vector3 pourPoint = Vector3Add(S.top, Vector3Scale(S.up, 0.3f));
            if (!s0water::Answered(*c.body, pourPoint)) {
                S.waitingWindow = true;
                c.waitingForWall("the S0 window at the pour point after the pour");
                if (c.clock - S.answerT0 > 30.0) { c.fail(TextFormat("dry guard: window did not answer at pour point after the pour (answered=0, view().now=%d)", (int)(s0world::Active() && s0world::Active()->view().now))); return true; }
                return false;
            }
            S.checkedDry = true;
            // 6 m uphill of the pour: the film runs downhill, so this stays dry. The ground rises that way, so anchor
            // the +0.3 m to the local ground, not to S.top: on the slope it would sit metres under the bed (unanswered).
            const Vector3 dryDir = Vector3Normalize(Vector3Subtract(S.top, Vector3Scale(S.down, 6.0f)));
            const Vector3 dryPoint = Vector3Scale(dryDir, c.field->radius + c.field->elevation(dryDir) + 0.3f);
            const bool answered = s0water::Answered(*c.body, dryPoint);
            const s0water::WetAnswer wet = s0water::WetState(*c.body, dryPoint);
            const float vol = s0water::VolumeInBox(*c.body, dryPoint, S.down, S.side, S.up, 0.5f, 0.5f, 0.5f);
            const float take = s0water::Take(*c.body, Vector3Scale(Vector3Negate(S.up), c.field->radius + 1.0f), 0.1f);
            const float buried = s0water::VolumeInBox(*c.body, Vector3Subtract(S.top, Vector3Scale(S.up, 2.0f)), S.down, S.side, S.up, 0.5f, 0.5f, 0.5f);
            if (!answered) { c.fail("dry guard: window did not answer at the dry point uphill of the pour"); return true; }
            if (wet != s0water::WetAnswer::Dry) { c.fail(TextFormat("dry guard: dry point not dry (wet=%s)", wet == s0water::WetAnswer::Wet ? "wet" : "unanswered")); return true; }
            if (!(vol >= 0.0f && vol < 0.01f)) { c.fail(TextFormat("dry guard: dry-point volume %.4f m^3, want [0, 0.01)", vol)); return true; }
            if (take >= 0.0f) { c.fail(TextFormat("dry guard: Take from unanswered point returned %.4f m^3, want -1", take)); return true; }
            if (buried != -1.0f) { c.fail(TextFormat("dry guard: buried-box volume %.4f m^3, want -1 (unanswered)", buried)); return true; }
        }
        return c.t >= (s0 ? S.pourT0 + 25.0 : 25.0); // settled: NOEVAP keeps the film till the view
    });
    s.step("hold the close-up", 30.0, [](ScenarioCtx& c) {
        // Daylight: the scenario world starts at night, where a film is a dark patch. Sun 35 deg up, shining down the slope.
        c.world.sunDirection = c.body->dirToWorld(Vector3Normalize(Vector3Add(Vector3Scale(S.down, cosf(35.0f * DEG2RAD)), Vector3Scale(S.up, sinf(35.0f * DEG2RAD)))));
        Weather_Force((int)WeatherKind::Clear);
        if (!S.cued) { // the first frame: what the view holds, and the eye past the film's edge
            int thin = 0, deep = 0;
            Count(c, thin, deep);
            S.edge = FilmEdge(c);
            S.foundWater = thin + deep > 0;
            if (s0world::Owns(*c.body)) c.check("saw a window before pouring", S.sawWindow);
            c.note(TextFormat("the close-up at %.0f s: %d thin cells (fill 1-63), %d deeper, the film's side edge %.2f m", c.t, thin, deep, S.edge));
            c.cue();
            S.cued = true;
            c.gt("a thin film is in view (thin cells, fill 1-63)", thin, 8.0);
        }
        // 0.3 m over the ground, more where the ground falls away under the eye (grade, m per metre): the eye must not sink
        // into the slope it looks along.
        const Vector3 eye = Eye(c, Vector3Add(Vector3Add(S.mid, Vector3Scale(S.side, S.edge + 2.0f)), Vector3Scale(S.up, 0.4f)),
                                0.3f + S.grade * (S.edge + 2.0f));
        c.camera(eye, Vector3Add(S.mid, Vector3Scale(S.up, 0.2f)), S.up);
        return c.t >= 31.0;
    });
    s.step("done", 1.0, [](ScenarioCtx& c) {
        c.check("found water after pouring", S.foundWater);
        c.check("poured water", S.poured > 0.0);
        c.keepCapture("shore close-up of a thin film (#3420): A/B RAYLIBGAME_WATER_FILM_DRAPE");
        return true;
    });
}
