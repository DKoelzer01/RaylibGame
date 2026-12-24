// world/s0-splatfall (#6033): the splat falls at the S0 test spot's fall, every lip face's flow overridden to rise smoothly
// from 0.002 to 1.5 m^2/s, seen from the front and from the side in turn. With RAYLIBGAME_SLIDE_SHOTS=<dir> it writes a frame of
// each every half second for the clip.
#include "scenario.h"
#include "recorder.h"
#include "rivers.h"
#include "s0spot.h"
#include "splatfall.h"
#include "voxel.h"
#include "weather.h"
#include "world.h"
#include "scene.h"
#include "worldtypes.h"
#include <raymath.h>
#include <cmath>
#include <cstdio>
#include <cstdlib>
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
    // gAt.drop is the network's first step only: aim lower and stand further back, so the pool under the second step shows
    const Vector3 mid = Vector3Add(lip, Vector3Add(Vector3Scale(down, 1.0f), Vector3Scale(up, -0.7f * gAt.drop)));
    c.camera(Vector3Add(mid, Vector3Add(Vector3Scale(out, away * 1.35f), Vector3Scale(up, 2.5f))), mid, up);
    // a high sun on the face and clear air: the spot's low sun throws shadow patches over the rock that move between frames
    c.world.sunDirection = c.body->dirToWorld(Vector3Normalize(Vector3Add(Vector3Scale(up, 0.75f), Vector3Scale(down, 0.66f))));
    Weather_Force((int)WeatherKind::Clear);
}

// One rise of the flow seen from two places: the camera changes every few frames, the points are the same ones.
bool Ramp(ScenarioCtx& c) {
    static int frame = 0;
    constexpr int kHold = 6; // frames a view is held before it is grabbed
    const int phase = frame / kHold % 2; // 0 front, 1 side
    Look(c, phase ? 65.0f : 0.0f, phase ? 10.0f : 11.0f);
    const float t = std::max(0.0f, (float)c.t - 3.0f); // 3 s at the lowest flow first
    Splatfall_SetQ(kQ0 * std::pow(kQ1 / kQ0, std::min(t / kRampS, 1.0f)));
    // the frame on screen was drawn from this view: grab it on the hold's last frame, one pair each half second
    if (c.t >= 2.0 && frame % kHold == kHold - 1) {
        static int last[2] = { -1, -1 };
        const int at = (int)(c.t * 2.0);
        if (at != last[phase]) {
            last[phase] = at;
            char name[32];
            std::snprintf(name, sizeof(name), "%s%03d", phase ? "side" : "front", at);
            c.grab(name);
        }
    }
    ++frame;
    return t >= kRampS + 2.0f;
}

void Setup(ScenarioDef& s, bool (*ramp)(ScenarioCtx&)) {
    s.tags = { "water", "visual" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_WATER_S0_SPOT", "1" }, { "RAYLIBGAME_FALLS_DRAW", "1" } };
    // RAYLIBGAME_SPLATFALL_BASE=1: the same pictures without the splats, to tell their faults from the scene's
    if (!std::getenv("RAYLIBGAME_SPLATFALL_BASE")) s.env.push_back({ "RAYLIBGAME_FALL_SPLATS", "high" });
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
        return std::getenv("RAYLIBGAME_SPLATFALL_BASE") ? c.t > 20.0 : Splatfall_Stats().faces > 0;
    });
    s.step("the world settles", 30.0, [](ScenarioCtx& c) {
        Look(c, 0.0f, 11.0f);
        return c.t > 6.0;
    });
    s.step("0.002 to 1.5", 60.0, ramp);
    s.step("points were sent", 5.0, [](ScenarioCtx& c) {
        const SplatfallStats st = Splatfall_Stats();
        if (!std::getenv("RAYLIBGAME_SPLATFALL_BASE")) {
            c.gt("lip faces", st.faces, 1);
            c.gt("points emitted", st.emitted, 1000);
        }
        Splatfall_SetQ(-1.0f);
        return true;
    });
}

// The rise from one fixed view, for --record --record-on-cue --gif.
bool Clip(ScenarioCtx& c) {
    Look(c, 40.0f, 12.0f);
    Recorder_Cue();
    const float t = std::max(0.0f, (float)c.t - 2.0f);
    Splatfall_SetQ(kQ0 * std::pow(kQ1 / kQ0, std::min(t / kRampS, 1.0f)));
    return t >= kRampS + 3.0f;
}
}

SCENARIO("world/s0-splatfall") { Setup(s, Ramp); }
SCENARIO("world/s0-splatfall-clip") { Setup(s, Clip); }
