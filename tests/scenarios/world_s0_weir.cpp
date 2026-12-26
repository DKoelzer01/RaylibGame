// tmp branch only (#6074): a 2 m single-step fall into a deep pool at the S0 test spot, constant flow, side camera.
#include "scenario.h"
#include "jobsystem.h"
#include "s0spot.h"
#include "s0terrain.h"
#include "voxel.h"
#include "weather.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <memory>
#include <string>
#include <vector>
#include "water_foam_matrix.h"

namespace {

constexpr int kHalf = 64;            // box columns from the corner to the middle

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

// A channel along y at x = kX: an upper basin whose water runs off a step at y = kStepY into a pool 2.3 m deep. The pool's
// surface is held 2 m under the upper water by taking what stands over it at its far end; the upper end is fed at kQ.
constexpr float kX = -14.0f, kStepY = 23.0f, kTopY = 31.0f, kPoolY = 14.0f;
constexpr float kQ = 1.4f; // m3/s

struct Weir { float up = 0, pool = 0; double poured = 0, taken = 0; };

void Feed(ScenarioCtx& c, const State& st, Weir& w, float dt) {
    const float R = c.field->radius;
    for (float x = kX - 1.5f; x <= kX + 1.5f; x += 1.0f)
        w.poured += 1e-6 * (double)s0spot::Pour(*c.body, Local(R, { x, kTopY - 1.5f, w.up + 1.0f }), (int64_t)(kQ * dt * 1e6f / 4));
    for (float x = kX - 2.0f; x <= kX + 2.0f; x += 2.0f)
        w.taken += 1e-6 * (double)s0spot::Take(*c.body, Local(R, { x, kPoolY + 1.0f, w.pool + 1.5f }), 1.5f, 1'000'000'000LL);
}

void Note(ScenarioCtx& c, const State& st, const Weir& w) {
    const s0spot::Spot& spot = *s0spot::Active();
    const int i = kHalf + (int)std::floor(kX);
    std::string t = "surface, m over the upper floor, along the channel:";
    for (int y = (int)kPoolY; y <= (int)kTopY; ++y) {
        const s0snap::Column& col = spot.snapshot().at(i, kHalf + y);
        char b[64];
        snprintf(b, sizeof b, " y%d %.2f/%.2f", y, col.depthM > 0 ? st.sp.floorM + col.surfM - (w.up) : -99.0, col.depthM);
        t += b;
    }
    char b[96];
    snprintf(b, sizeof b, "; drops %zu, poured %.1f, taken %.1f m3", spot.snapshot().drop.size(), w.poured, w.taken);
    c.note(t + b);
}

} // namespace

static std::shared_ptr<State> gWeirState;
static void WeirScenario(ScenarioDef& s) {
    auto st = std::make_shared<State>();
    auto w = std::make_shared<Weir>();
    gWeirState = st;
    s.tags = { "world", "water" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_WATER_S0", "1" }, { "RAYLIBGAME_WATER_S0_SPOT", "1" }, { "RAYLIBGAME_FALLS_DRAW", "1" } };
    s.args = { "--no-hud", "--record-on-cue" };
    s.timeout = 900.0;
    s.record = false;
    s.needsRender = true;
    s.step("the spot and the camera", 200.0, [st, w](ScenarioCtx& c) {
        std::string why;
        if (!c.check("the spot builds", s0terrain::Build(*c.field, c.body->edits.get(), st->sp, &why), why)) {
            c.fail(why);
            return true;
        }
        w->up = s0terrain::kLakeLevelM + 1.0f; // the upper floor
        w->pool = w->up + 0.3f - 2.0f;         // the pool's surface
        char t[200];
        snprintf(t, sizeof t, "upper floor %.2f, pool surface %.2f; ground at y 14/23/31: %.2f %.2f %.2f, east x+9: %.2f", w->up, w->pool,
                 GroundM(*st, kX, 14), GroundM(*st, kX, 23), GroundM(*st, kX, 31), GroundM(*st, kX + 9, 23));
        c.note(t);
        st->eye = { kX + 6.0f, kStepY - 3.0f, w->up + 9.0f };
        st->look = { kX, kStepY - 0.5f, w->up - 1.3f };
        Hold(c, *st);
        return true;
    });
    s.step("10 s of S0", 300.0, [st](ScenarioCtx& c) {
        Hold(c, *st);
        const s0spot::Spot* spot = s0spot::Active();
        if (!spot) { c.waitingFor("the S0 spot"); return false; }
        for (int k = 0; k < 4; ++k) s0spot::Frame(c.world, 0.05);
        return spot->snapshot().tick >= 400;
    });
    s.step("world idle, dig", 200.0, [st, w](ScenarioCtx& c) {
        Hold(c, *st);
        c.waitingFor("an idle world");
        if (c.t < 3.0 || !WorldIdle()) return false;
        const float R = c.field->radius;
        std::vector<TerrainEdit> dig;
        // Spheres of radius r with their lowest point on `floor`, up to over the ground.
        const auto cut = [&](float x, float y, float r, float floor) {
            const float top = std::max(w->up + 6.0f, GroundM(*st, x, y) + 1.0f);
            for (float z = floor + r; z < top + r; z += 0.75f * r) {
                TerrainEdit e{};
                e.center = Vector3Scale(s0terrain::DirAt(x, y, R), R + z);
                e.radius = r;
                e.carve = true;
                dig.push_back(e);
            }
        };
        for (float x = kX - 1.0f; x <= kX + 1.0f; x += 1.0f) {
            for (float y = kStepY + 2.0f; y <= kTopY - 2.0f; y += 0.5f) cut(x, y, 2.0f, w->up);
            for (float y = kPoolY + 2.0f; y <= kStepY - 2.0f; y += 0.5f) cut(x, y, 2.0f, w->up - 4.0f);
        }
        // the sill and the pool's wall under it, square enough with small spheres
        for (float x = kX - 2.0f; x <= kX + 2.0f; x += 0.5f) {
            for (float y = kStepY; y <= kStepY + 2.0f; y += 0.5f) cut(x, y, 1.0f, w->up);
            for (float y = kStepY - 2.0f; y <= kStepY - 1.0f; y += 0.5f) cut(x, y, 1.0f, w->up - 4.0f);
        }
        // the east side cut away to just over the upper water, so that the camera sees in
        for (float y = kPoolY + 2.0f; y <= kTopY - 2.0f; y += 1.0f)
            for (float x = kX + 4.5f; x <= kX + 8.0f; x += 1.5f) cut(x, y, 2.0f, w->up + 0.8f);
        ApplyTerrainEdits(*c.body, dig.data(), dig.size());
        return true;
    });
    s.step("fill the pool, then feed the step", 300.0, [st, w, n = std::make_shared<int>(0)](ScenarioCtx& c) {
        Hold(c, *st);
        const float R = c.field->radius;
        if (c.t < 2.0) return false;
        if ((*n)++ == 0)
            for (int y = (int)kPoolY; y < (int)kStepY; ++y)
                for (int x = (int)kX - 3; x <= (int)kX + 2; ++x) {
                    const s0snap::Column& col = s0spot::Active()->snapshot().at(kHalf + x, kHalf + y);
                    const float bed = st->sp.floorM + col.bedM;
                    if (bed < w->pool - 0.1f)
                        s0spot::Pour(*c.body, Local(R, { x + 0.5f, y + 0.5f, w->pool }), (int64_t)((w->pool - bed) * 1e6f));
                }
        for (int k = 0; k < 4; ++k) { Feed(c, *st, *w, 0.05f); s0spot::Frame(c.world, 0.05); }
        if (*n % 100 == 0) Note(c, *st, *w);
        if (*n < 600) return false; // 120 s of water
        Note(c, *st, *w);
        return true;
    });
    s.step("world idle, record", 200.0, [st, w](ScenarioCtx& c) {
        Hold(c, *st);
        Feed(c, *st, *w, (float)(1.0 / 60.0));
        c.waitingFor("an idle world");
        if (c.t < 3.0 || !WorldIdle()) return false;
        Note(c, *st, *w);
        { // (tmp, #6014) the upper basin's columns: depth m, and the water's level less the drawn ground at the middle
            const s0spot::Spot& spot = *s0spot::Active();
            for (int y = (int)kStepY; y <= (int)kTopY; ++y) {
                std::string t = "map y" + std::to_string(y) + ":";
                for (int x = (int)kX - 5; x <= (int)kX + 4; ++x) {
                    const s0snap::Column& col = spot.snapshot().at(kHalf + x, kHalf + y);
                    const float g = st->sp.floorM + (float)((double)spot.inputs().groundUm[(size_t)(kHalf + y) * spot.snapshot().nx + kHalf + x] * 1e-6);
                    char b[64];
                    snprintf(b, sizeof b, " x%d %.2f/%+.2f", x, col.depthM, col.depthM > 0 ? st->sp.floorM + col.surfM - g : g - w->up);
                    t += b;
                }
                c.note(t);
            }
        }
        c.cue();
        return true;
    });
    s.step("the step", 60.0, [st, w, n = std::make_shared<int>(0)](ScenarioCtx& c) {
        Hold(c, *st);
        Feed(c, *st, *w, (float)(1.0 / 60.0));
        if (++*n % 60 == 0) Note(c, *st, *w);
        return *n >= 180;
    });
    s.step("the end", 30.0, [](ScenarioCtx&) { gScenarioCamera = false; Weather_Force(-1); return true; });
}

SCENARIO("world/s0-weir") { WeirScenario(s); }

// (#6036 foam experiment) the weir's camera and a lower one at the foot; the feed stops while the water is frozen
SCENARIO("world/foam-weir") {
    WeirScenario(s);
    auto st = gWeirState;
    s.steps.pop_back(); // "the end"
    s.args = { "--no-hud", "--window", "1280", "720", "--native-window" };
    s.timeout = 850.0;
    auto m = std::make_shared<foam::Matrix>();
    m->scene = "weir";
    s.step("pictures", 700.0, [st, m](ScenarioCtx& c) {
        if (m->cams.empty()) {
            const float R = c.field->radius, up0 = s0terrain::kLakeLevelM + 1.0f;
            const Vector3 up = s0terrain::DirAt(kX, kStepY, R);
            m->cams.push_back({ "clip", Local(R, st->eye), Local(R, st->look), up });
            m->cams.push_back({ "low", Local(R, { kX + 4.0f, kStepY - 7.0f, up0 + 2.0f }), Local(R, { kX, kStepY - 1.0f, up0 - 1.2f }), up });
        }
        return foam::Step(c, *m);
    });
}
