// world/s0-splatfall (#6033): the splat falls at the S0 test spot's fall, every lip face's flow overridden to rise smoothly
// from 0.002 to 1.5 m^2/s, once seen from the front and once from the side. With RAYLIBGAME_SLIDE_SHOTS=<dir> it writes a
// frame each quarter second for the clip.
#include "scenario.h"
#include "rivers.h"
#include "s0spot.h"
#include "splatfall.h"
#include "voxel.h"
#include "worldtypes.h"
#include <raymath.h>
#include <cmath>
#include <cstdio>
#include <string>

namespace {
RiverNetwork::Fall gAt;
constexpr float kRampS = 12.0f, kQ0 = 0.002f, kQ1 = 1.5f;

// yawDeg off the line straight downstream of the fall.
void Look(ScenarioCtx& c, float yawDeg, float away) {
    const Vector3 up = gAt.lip;
    const Vector3 lip = Vector3Scale(up, c.field->radius + gAt.top);
    const Vector3 down = Vector3Normalize(Vector3Subtract(gAt.down, Vector3Scale(up, Vector3DotProduct(gAt.down, up))));
    const Vector3 across = Vector3Normalize(Vector3CrossProduct(up, down));
    const Vector3 out = Vector3Add(Vector3Scale(down, cosf(yawDeg * DEG2RAD)), Vector3Scale(across, sinf(yawDeg * DEG2RAD)));
    const Vector3 mid = Vector3Add(lip, Vector3Add(Vector3Scale(down, 0.6f), Vector3Scale(up, -0.45f * gAt.drop)));
    c.camera(Vector3Add(mid, Vector3Add(Vector3Scale(out, away), Vector3Scale(up, 1.5f))), mid, up);
}

bool Ramp(ScenarioCtx& c, const char* view, float yawDeg, float away) {
    Look(c, yawDeg, away);
    const float t = std::max(0.0f, (float)c.t - 3.0f); // 3 s at the lowest flow first
    const float q = kQ0 * std::pow(kQ1 / kQ0, std::min(t / kRampS, 1.0f));
    Splatfall_SetQ(q);
    if (c.t >= 3.0) {
        char name[32];
        std::snprintf(name, sizeof(name), "%s%03d", view, (int)(t * 4.0f));
        c.grab(name);
    }
    return t >= kRampS + 2.0f;
}
}

SCENARIO("world/s0-splatfall") {
    s.tags = { "water" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_WATER_S0_SPOT", "1" }, { "RAYLIBGAME_FALLS_DRAW", "1" }, { "RAYLIBGAME_FALL_SPLATS", "high" } };
    s.timeout = 600.0;
    s.record = false;
    s.needsRender = true;
    s.step("the spot and its lips", 200.0, [](ScenarioCtx& c) {
        const s0spot::Spot* spot = s0spot::Active();
        if (!spot) return false;
        const Vector3 mid = spot->inputs().up;
        float best = -2.0f;
        for (const RiverNetwork::Fall& f : c.field->rivers()->waterfalls())
            if (const float d = Vector3DotProduct(f.lip, mid); d > best) { best = d; gAt = f; }
        Look(c, 0.0f, 11.0f);
        Splatfall_SetQ(kQ0);
        return Splatfall_Stats().faces > 0;
    });
    s.step("the world settles", 60.0, [](ScenarioCtx& c) {
        Look(c, 0.0f, 11.0f);
        return c.t > 8.0;
    });
    s.step("front: 0.002 to 1.5", 60.0, [](ScenarioCtx& c) { return Ramp(c, "front", 0.0f, 11.0f); });
    s.step("side: 0.002 to 1.5", 60.0, [](ScenarioCtx& c) { return Ramp(c, "side", 70.0f, 11.0f); });
    s.step("points were sent", 5.0, [](ScenarioCtx& c) {
        const SplatfallStats st = Splatfall_Stats();
        c.gt("lip faces", st.faces, 0);
        c.gt("points emitted", st.emitted, 1000);
        Splatfall_SetQ(-1.0f);
        return true;
    });
}
