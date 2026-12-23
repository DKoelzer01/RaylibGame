// world/rock-views (#3678): one cliff per rock-sequence region at the player's eye, for a person to judge. Run it once
// with RAYLIBGAME_ROCKSEQ=0 and once with =1 (RAYLIBGAME_SLIDE_SHOTS=<folder>): the spots come from the bake and the
// region field only, so both runs stand at the same places in the same light. No checks beyond "the sites exist".
#include "scenario.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <vector>

namespace {
struct RockView { const char* name = ""; Vector3 eye{}, target{}, up{}; float rise = 0.0f; };
RockView sRock[rockseq::REGIONS];
}

SCENARIO("world/rock-views") {
    s.tags = { "world", "terrain" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_WEATHER_FORCE", "0" } };
    s.timeout = 600.0;

    s.step("settle", 120.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); return c.T > 1.0 && WorldIdle(); });
    s.step("pick the sites", 120.0, [](ScenarioCtx& c) {
        float probe = 0.0f;
        if (!c.check("an erosion bake", c.field->bakeHeight({ 1, 0, 0 }, probe))) return true;
        const double R = c.field->radius;
        const char* names[rockseq::REGIONS] = { "coastal-cycles", "sandy-red-beds", "deep-water", "platform-carbonate" };
        for (int r = 0; r < rockseq::REGIONS; ++r) sRock[r] = { names[r] };
        constexpr int N = 300000;
        for (int i = 0; i < N; ++i) {
            const float y = 1.0f - 2.0f * (i + 0.5f) / N, rr = std::sqrt(std::max(0.0f, 1.0f - y * y)), a = 2.39996323f * (float)i;
            const Vector3 d = { rr * std::cos(a), y, rr * std::sin(a) };
            const Vector3 grad = c.field->uphillAt(d); // the bake's gradient
            float h = 0.0f;
            if (Vector3Length(grad) < 0.7f || !c.field->bakeHeight(d, h) || h < 20.0f) continue;
            const Vector3 u = Vector3Normalize(Vector3Subtract(grad, Vector3Scale(d, Vector3DotProduct(grad, d))));
            auto at = [&](double m) { return Vector3Normalize(d + u * (float)(m / R)); };
            float low = 0.0f, high = 0.0f;
            c.field->bakeHeight(at(-60.0), low); c.field->bakeHeight(at(60.0), high);
            if (low < 2.0f || high - low < 40.0f) continue;
            if (c.field->strataColumn(d).province != 0) continue; // layered rock only
            float w[rockseq::REGIONS];
            const float sx = d.x * (float)R, sy = d.y * (float)R, sz = d.z * (float)R;
            // (The continent value only tilts the weights; 0.15, halfway inland, keeps the pick independent of it.)
            rockseq::Weights(sx, sy, sz, 0.15f, c.field->terrainSeed(), w);
            for (int r = 0; r < rockseq::REGIONS; ++r) {
                if (w[r] < 0.6f || high - low <= sRock[r].rise) continue;
                const Vector3 eye = at(-90.0);
                const double eyeH = c.field->elevation(eye, 0.0f) + 1.7;
                sRock[r].rise = high - low;
                sRock[r].up = eye;
                sRock[r].eye = Vector3Scale(eye, (float)(R + eyeH));
                sRock[r].target = Vector3Scale(d, (float)(R + h));
            }
        }
        for (const RockView& v : sRock) {
            c.check(v.name, v.rise > 0.0f);
            c.note(TextFormat("%s: %.0f m rise over 120 m, lat %.4f lon %.4f", v.name, v.rise, asinf(v.up.y) * RAD2DEG, atan2f(v.up.z, v.up.x) * RAD2DEG));
        }
        return true;
    });
    for (int k = 0; k < rockseq::REGIONS; ++k) {
        s.step("look " + std::to_string(k), 120.0, [k](ScenarioCtx& c) {
            const RockView& v = sRock[k];
            if (v.rise <= 0.0f) return true;
            c.camera(v.eye, v.target, v.up);
            if (c.t < 0.05) c.cue();
            c.waitingFor("the terrain built (an idle world)");
            if (c.t < 5.0 || !WorldIdle()) return false;
            c.grab(v.name);
            return true;
        });
    }
    s.step("done", 1.0, [](ScenarioCtx& c) { c.keepCapture("rock sequence cliffs (#3678): for a person to judge"); return true; });
}
