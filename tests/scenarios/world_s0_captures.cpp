// world/s0-captures-dig and -dam (#5863): pictures of S0 water at the test spot reacting to a player's dig and to a
// dam break, with the counted numbers in the log. Made for the capture job (--record with --record-on-cue, #375): the
// scenario holds the camera, the sun and clear weather, and cues the recording. Edits go through ApplyTerrainEdits and
// reach the water by the game loop's s0spot::Frame, the game's own path. Only the unrecorded waits call Frame extra
// times, to run the water faster.
#include "scenario.h"
#include "jobsystem.h"
#include "fallstrands.h"
#include "s0spot.h"
#include "s0surface.h"
#include "s0terrain.h"
#include "voxel.h"
#include "weather.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <string>
#include <vector>

namespace {

constexpr int kHalf = 64;            // box columns from the corner to the middle
constexpr int kDamX = 40;            // box m east of the middle: the river above the fall
constexpr float kTrenchX = -2.0f;    // the trench runs north from the lake at this x
constexpr float kWestX = -14.0f;     // the comparison trench, farther from the fall
constexpr float kLeveeY = 10.0f;     // the dam: banks along the river behind the wall, this far off its middle
constexpr float kTrenchY0 = 12.0f, kTrenchY1 = 34.0f;
constexpr int kEndJ = kHalf + 32;    // a column near the trench's dry end
constexpr int kLakeJ = kHalf + 8;    // a lake column on the trench's line
constexpr int kBehindI = kHalf + kDamX + 3; // first column wholly behind the wall

struct State {
    s0terrain::Spot sp;
    Vector3 eye{}, look{}; // box coordinates: m east, m north, m above sea level
    double fullSince = -1.0, lastLog = -1.0;
    int64_t tick0 = 0;
    double behind0 = 0.0, buildBehind = 0.0;
    int boxes = -1;
};

float GroundM(const State& st, float x, float y) {
    const int i = std::clamp((int)std::floor(x) + kHalf, 0, s0terrain::kNx - 1);
    const int j = std::clamp((int)std::floor(y) + kHalf, 0, s0terrain::kNy - 1);
    return st.sp.floorM + (float)((double)st.sp.bedUm[(size_t)j * s0terrain::kNx + i] * 1e-6);
}

Vector3 Local(float R, Vector3 box) { return Vector3Scale(s0terrain::DirAt(box.x, box.y, R), R + box.z); }

// The camera, the sun (50 degrees up, from behind the camera) and clear weather; every frame.
void Hold(ScenarioCtx& c, const State& st) {
    const float R = c.field->radius;
    const Vector3 up = s0terrain::DirAt(st.eye.x, st.eye.y, R);
    const Vector3 eye = Local(R, st.eye), look = Local(R, st.look);
    gScenarioCamera = true;
    c.camera(eye, look, up);
    Vector3 back = Vector3Subtract(eye, look);
    back = Vector3Normalize(Vector3Subtract(back, Vector3Scale(up, Vector3DotProduct(back, up))));
    const Vector3 sun = Vector3Normalize(Vector3Add(Vector3Scale(up, sinf(50.0f * DEG2RAD)), Vector3Scale(back, cosf(50.0f * DEG2RAD))));
    c.world.sunDirection = c.body->dirToWorld(sun);
    Weather_Force((int)WeatherKind::Clear);
}

// The first height from st.eye.z up (2 m steps) from which the line to the target clears the ground by 0.5 m, then the
// checks: the eye over the ground and the subjects inside the view.
void Aim(ScenarioCtx& c, State& st, const std::vector<Vector3>& subjects) {
    int raised = 0;
    for (; raised < 20; ++raised) {
        bool clear = true;
        for (int k = 0; k <= 34; ++k) { // the last 15 % is at the target's own ground
            const Vector3 p = Vector3Lerp(st.eye, st.look, (float)k / 40.0f);
            clear = clear && p.z > GroundM(st, p.x, p.y) + 0.5f;
        }
        if (clear) break;
        st.eye.z += 2.0f;
    }
    const float over = st.eye.z - GroundM(st, st.eye.x, st.eye.y);
    char t[200];
    snprintf(t, sizeof t, "camera x %+.1f y %+.1f alt %.1f (%.1f m over the ground, raised %d times), target x %+.1f y %+.1f alt %.1f",
             st.eye.x, st.eye.y, st.eye.z, over, raised, st.look.x, st.look.y, st.look.z);
    c.note(t);
    c.check("the camera is over the ground", over > 1.0f, std::to_string(over));
    const float R = c.field->radius;
    const Vector3 eye = Local(R, st.eye);
    const Vector3 fwd = Vector3Normalize(Vector3Subtract(Local(R, st.look), eye));
    float worst = 0.0f;
    for (const Vector3& s : subjects) {
        const float d = Vector3DotProduct(fwd, Vector3Normalize(Vector3Subtract(Local(R, s), eye)));
        worst = std::max(worst, acosf(std::clamp(d, -1.0f, 1.0f)) * RAD2DEG);
    }
    c.metric("widest angle from the view's middle to a subject", worst, "deg");
    c.check("the subjects are in view", worst < 40.0f, std::to_string(worst));
}

// The spot's ground, the camera's place and a built, settled world.
void CommonSteps(ScenarioDef& s, const std::shared_ptr<State>& st, Vector3 eye, float overLookM, Vector3 look, const std::vector<Vector3>& subjects) {
    s.tags = { "world", "water" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_WATER_S0", "1" }, { "RAYLIBGAME_WATER_S0_SPOT", "1" }, { "RAYLIBGAME_FALLS_DRAW", "1" } };
    s.args = { "--no-hud", "--record-on-cue", "--gif-width", "960" };
    s.timeout = 900.0;
    s.record = false;
    s.needsRender = true;
    s.step("the spot and the camera", 200.0, [st, eye, overLookM, look, subjects](ScenarioCtx& c) {
        std::string why;
        if (!c.check("the spot builds", s0terrain::Build(*c.field, c.body->edits.get(), st->sp, &why), why)) {
            c.fail(why);
            return true;
        }
        const float ground = GroundM(*st, look.x, look.y);
        st->look = { look.x, look.y, ground + look.z };
        st->eye = { eye.x, eye.y, std::max(GroundM(*st, eye.x, eye.y) + eye.z, st->look.z + overLookM) };
        std::vector<Vector3> subj;
        for (const Vector3& p : subjects) subj.push_back({ p.x, p.y, GroundM(*st, p.x, p.y) + p.z });
        Aim(c, *st, subj);
        Hold(c, *st);
        return true;
    });
    s.step("10 s of S0", 300.0, [st](ScenarioCtx& c) {
        Hold(c, *st);
        const s0spot::Spot* spot = s0spot::Active();
        if (!spot) { c.waitingFor("the S0 spot"); return false; }
        for (int k = 0; k < 4; ++k) s0spot::Frame(c.world, 0.05); // not recorded yet: faster than real time
        return spot->snapshot().tick >= 400;
    });
}

void LastStep(ScenarioDef& s, const std::shared_ptr<State>& st) {
    s.step("the end", 60.0, [st](ScenarioCtx& c) {
        Hold(c, *st);
        if (c.t < 2.0) return false;
        const s0spot::Spot& spot = *s0spot::Active();
        c.metric("mass error at the end", (double)spot.water().massErrorUm(), "um");
        c.check("exact mass", spot.water().massErrorUm() == 0, std::to_string(spot.water().massErrorUm()));
        gScenarioCamera = false;
        Weather_Force(-1);
        return true;
    });
}


} // namespace

// (#6024, tmp branch only) Stills from fixed cameras: the settling trench's end wall, the pond's bank, the river's.
SCENARIO("world/s0-corner-stills") {
    auto st = std::make_shared<State>();
    const float tx = kTrenchX;
    CommonSteps(s, st, { tx + 24.0f, 19.0f, 4.0f }, 16.0f, { tx, 19.0f, -1.0f }, { { tx, 19.0f, 0.0f } });
    s.args.insert(s.args.end(), { "--window", "1280", "720" });
    struct View { const char* name; float ex, ey, ez, lx, ly, lz; }; // heights over the lake's level
    const auto shots = [&s, st](const char* when, View v) {
        auto frames = std::make_shared<int>(0);
        const std::string name = std::string(v.name) + "-" + when;
        s.step(name, 120.0, [st, v, frames, name](ScenarioCtx& c) {
            const float w = s0terrain::kLakeLevelM;
            st->eye = { v.ex, v.ey, w + v.ez };
            st->look = { v.lx, v.ly, w + v.lz };
            if (name.rfind("river", 0) == 0) { // the river lies above the lake: heights over its own ground
                st->eye.z = GroundM(*st, v.ex, v.ey) + v.ez;
                st->look.z = GroundM(*st, v.lx, v.ly) + v.lz;
            }
            Hold(c, *st);
            if (++*frames < 40 || !WorldIdle()) return false;
            c.shot(name);
            return true;
        });
    };
    const View end{ "end", tx + 0.5f, 25.0f, 5.0f, tx, 34.0f, -2.0f }, endTop{ "endtop", tx, 28.0f, 10.0f, tx, 33.0f, -2.0f };
    const View side{ "side", tx + 9.0f, 24.0f, 9.0f, tx, 24.0f, -2.0f };
    const View pond{ "pond", -16.0f, 22.0f, 7.0f, -8.0f, 11.0f, 0.0f }, river{ "river", 52.0f, 17.0f, 10.0f, 46.0f, 2.0f, 0.0f };
    for (const View& v : { pond, river }) shots("undug", v);
    s.step("to S0 tick 6000 and dig", 300.0, [st, tx](ScenarioCtx& c) {
        Hold(c, *st);
        if (s0spot::Active()->water().tickNo() < 6000) {
            for (int n = 0; n < 4; ++n) s0spot::Frame(c.world, 0.05);
            return false;
        }
        const float R = c.field->radius;
        std::vector<TerrainEdit> dig;
        for (float y = kTrenchY1; y >= kTrenchY0; y -= 2.0f) {
            const float top = std::max(6.5f, GroundM(*st, tx, y) - s0terrain::kLakeLevelM + 1.0f);
            for (float up = -1.5f; up < top + 2.0f; up += 2.0f) {
                TerrainEdit e{};
                e.center = Vector3Scale(s0terrain::DirAt(tx, y, R), R + s0terrain::kLakeLevelM + up);
                e.radius = 2.5f;
                e.carve = true;
                dig.push_back(e);
            }
        }
        ApplyTerrainEdits(*c.body, dig.data(), dig.size());
        return true;
    });
    // The low clip's camera (world/s0-user-trench-low), at about its frames 300 and 390.
    for (const int until : { 6235, 6295 }) {
        s.step("flow to " + std::to_string(until), 300.0, [st, until](ScenarioCtx& c) {
            Hold(c, *st);
            for (int n = 0; n < 4 && s0spot::Active()->water().tickNo() < until; ++n) s0spot::Frame(c.world, 0.05);
            return s0spot::Active()->water().tickNo() >= until;
        });
        const std::string name = "low-" + std::to_string(until);
        s.step(name, 120.0, [st, tx, name, frames = std::make_shared<int>(0)](ScenarioCtx& c) {
            const float water = s0terrain::kLakeLevelM - 2.0f;
            float g = water; // the ground before the dig is gone here: the lake's level + 4 m, as the clip's rim
            for (float y = 34.0f; y <= 40.0f; y += 1.0f) g = std::max(g, GroundM(*st, tx, y));
            st->look = { tx, 23.0f, water };
            st->eye = { tx, 40.0f, g + 4.0f };
            Hold(c, *st);
            if (++*frames < 8) return false;
            c.shot(name);
            return true;
        });
    }
    for (const View& v : { pond, river }) shots("dug", v);
    LastStep(s, st);
}
