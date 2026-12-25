// world/s0-captures-dig and -dam (#5863): pictures of S0 water at the test spot reacting to a player's dig and to a
// dam break, with the counted numbers in the log. Made for the capture job (--record with --record-on-cue, #375): the
// scenario holds the camera, the sun and clear weather, and cues the recording. Edits go through ApplyTerrainEdits and
// reach the water by the game loop's s0spot::Frame, the game's own path. Only the unrecorded waits call Frame extra
// times, to run the water faster.
#include "scenario.h"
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
#include <memory>
#include <string>
#include <vector>
#include "water_look_matrix.h"
#include "water_foam_matrix.h"
#include "fallfoam.h"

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

// Water in the columns [i0, i1) x [j0, j1), m^3.
double VolumeM3(const s0spot::Spot& spot, int i0, int i1, int j0, int j1) {
    int64_t um = 0;
    for (int j = j0; j < j1; ++j)
        for (int i = i0; i < i1; ++i) um += spot.water().columnWaterUm(i, j);
    return (double)um * 1e-6;
}

double Behind(const s0spot::Spot& spot) { return VolumeM3(spot, kBehindI, s0terrain::kNx, 0, s0terrain::kNy); }

// Water surface of a column, m above sea level; the bed when dry.
float SurfM(const s0spot::Spot& spot, const State& st, int i, int j) {
    const s0snap::Column& col = spot.snapshot().at(i, j);
    return st.sp.floorM + (col.depthM > 0.0f ? col.surfM : col.bedM);
}

// Says when the number of 3D boxes changes: a picture that jumps there is that.
std::shared_ptr<State> gDamState; // (#6036 experiment)
void NoteBoxes(ScenarioCtx& c, State& st, const s0spot::Spot& spot) {
    const int n = spot.water().boxCount();
    if (n == st.boxes) return;
    char t[128];
    snprintf(t, sizeof t, "3D boxes %d -> %d at S0 tick %lld (step %.2f s)", st.boxes, n, (long long)spot.water().tickNo(), c.t);
    c.note(t);
    st.boxes = n;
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

// Where the water is computed: 3D boxes, their cells, edits the cap left in 2D, and how many of the trench's columns (x)
// from y 20 to 32 are inside a box.
void NoteBudget(ScenarioCtx& c, const s0spot::Spot& spot, int i) {
    int in3d = 0;
    for (int y = 20; y <= 32; ++y) in3d += spot.water().boxAt(i, kHalf + y) >= 0;
    char t[200];
    snprintf(t, sizeof t, "3D: %d boxes, %lld cells, %lld edits left on surface water by the cell limit; trench columns y 20..32 in a box: %d of 13",
             spot.water().boxCount(), (long long)spot.water().cells3(), (long long)spot.water().capRefusedEdits(), in3d);
    c.note(t);
}

// A trench from the lake's north bank at box x `tx`. strokes: dug as a player would, one place every half second from the
// dry end towards the lake, so the lake is opened last; else all at once.
void DigScenario(ScenarioDef& s, float tx, bool strokes, std::shared_ptr<State> st = nullptr) {
    if (!st) st = std::make_shared<State>();
    const int ti = kHalf + (int)std::floor(tx);
    // From over the lake, south of the mouth, looking north along the trench so the water at its bottom is seen.
    CommonSteps(s, st, { tx - 4.0f, -6.0f, 4.0f }, 22.0f, { tx, 21.0f, 0.0f },
            { { tx, 16.0f, 0.0f }, { tx, kTrenchY1, 0.0f }, { tx, 8.0f, 10.0f } });
    s.step("world idle, record", 200.0, [st, ti](ScenarioCtx& c) {
        Hold(c, *st);
        c.waitingFor("an idle world");
        if (c.t < 3.0 || !WorldIdle()) return false;
        const s0snap::Column& end = s0spot::Active()->snapshot().at(ti, kEndJ);
        c.check("the trench's far end starts dry", !(end.depthM > 0.0f), std::to_string(end.depthM));
        c.cue();
        return true;
    });
    s.step("before the dig", 30.0, [st](ScenarioCtx& c) { Hold(c, *st); return c.t >= 2.0; });
    auto done = std::make_shared<int>(0); // places dug
    s.step("dig", 30.0, [st, tx, ti, strokes, done](ScenarioCtx& c) {
        Hold(c, *st);
        const float R = c.field->radius;
        const int places = (int)((kTrenchY1 - kTrenchY0) / 2.0f) + 1;
        const int due = strokes ? std::min(places, 1 + (int)(c.t / 0.5)) : places;
        for (; *done < due; ++*done) {
            const float y = kTrenchY1 - 2.0f * (float)*done;
            // open to the sky: up to a metre over the ground there, at least 6.5 m over the lake
            const float top = std::max(6.5f, GroundM(*st, tx, y) - s0terrain::kLakeLevelM + 1.0f);
            std::vector<TerrainEdit> dig;
            for (float up = -1.5f; up < top + 2.0f; up += 2.0f) {
                TerrainEdit e{};
                e.center = Vector3Scale(s0terrain::DirAt(tx, y, R), R + s0terrain::kLakeLevelM + up);
                e.radius = 2.5f;
                e.carve = true;
                dig.push_back(e);
            }
            ApplyTerrainEdits(*c.body, dig.data(), dig.size());
            if (strokes) {
                const s0spot::Spot& spot = *s0spot::Active();
                char t[160];
                snprintf(t, sizeof t, "stroke at y %+.0f (step %.1f s): trench (y 19..37) %.1f m3 before it", y, c.t,
                         VolumeM3(spot, ti - 3, ti + 3, kHalf + 19, kHalf + 37));
                c.note(t);
            }
        }
        if (*done < places) return false;
        st->tick0 = s0spot::Active()->water().tickNo();
        return true;
    });
    s.step("the trench fills", 120.0, [st, tx, ti](ScenarioCtx& c) {
        Hold(c, *st);
        const s0spot::Spot& spot = *s0spot::Active();
        NoteBoxes(c, *st, spot);
        const s0snap::Column& end = spot.snapshot().at(ti, kEndJ);
        const float endSurf = SurfM(spot, *st, ti, kEndJ), lake = SurfM(spot, *st, ti, kLakeJ);
        const bool full = end.depthM > 0.3f && std::fabs(lake - endSurf) < 0.15f;
        if (!full) st->fullSince = -1.0;
        else if (st->fullSince < 0.0) st->fullSince = c.t;
        if (st->lastLog < 0.0 || c.t - st->lastLog >= 1.0) {
            st->lastLog = c.t;
            char t[240];
            snprintf(t, sizeof t, "dig +%.1f s: trench (y 19..37) %.1f m3, far end depth %.2f m surface %.2f, lake surface %.2f, box total %.1f m3, mass error %lld um",
                     c.t, VolumeM3(spot, ti - 3, ti + 3, kHalf + 19, kHalf + 37), end.depthM, endSurf, lake,
                     (double)spot.water().totalUm() * 1e-6, (long long)spot.water().massErrorUm());
            c.note(t);
            NoteBudget(c, spot, ti);
        }
        const bool over = (st->fullSince >= 0.0 && c.t - st->fullSince >= 3.0) || c.t >= 45.0;
        if (!over) return false;
        for (int y = 20; y <= 32; y += 4) {
            const int j = kHalf + y;
            const std::vector<int64_t>& drawn = spot.inputs().groundUm;
            char t[160];
            snprintf(t, sizeof t, "trench column y %+d: drawn ground %.2f, solver bed %.2f, ground before %.2f", y,
                     drawn.empty() ? -1.0 : (double)st->sp.floorM + (double)drawn[(size_t)j * s0terrain::kNx + ti] * 1e-6,
                     (double)st->sp.floorM + (double)spot.water().bedUm(ti, j) * 1e-6, (double)GroundM(*st, tx, (float)y));
            c.note(t);
        }
        c.metric("seconds from the dig to the end of the fill step", c.t, "s");
        c.check("the trench is full to the lake's level", st->fullSince >= 0.0, std::to_string(lake - endSurf));
        return true;
    });
    LastStep(s, st);
}

} // namespace

SCENARIO("world/s0-captures-dig") { DigScenario(s, kTrenchX, false); }

SCENARIO("world/s0-captures-dig-strokes") { DigScenario(s, kTrenchX, true); }

SCENARIO("world/s0-captures-dig-west") { DigScenario(s, kWestX, false); }

namespace {
void DamScenario(ScenarioDef& s) {
    auto st = std::make_shared<State>();
    gDamState = st;
    // Downstream of the wall and south of the river, looking north-east. eye.z, look.z: m over the ground there.
    CommonSteps(s, st, { 16.0f, -22.0f, 4.0f }, 19.0f, { (float)kDamX - 3.0f, 0.0f, 2.0f },
            { { (float)kDamX, 0.0f, 4.0f }, { 48.0f, 0.0f, 1.0f }, { 26.0f, 0.0f, 0.5f } });
    s.step("fill a wall across the river", 30.0, [st](ScenarioCtx& c) {
        Hold(c, *st);
        const float R = c.field->radius;
        std::vector<TerrainEdit> dam;
        for (int j = -16; j <= 16; j += 2)
            for (float up = 0.0f; up <= 4.0f; up += 2.0f) {
                TerrainEdit e{};
                e.center = Vector3Scale(s0terrain::DirAt((float)kDamX, (float)j, R), R + GroundM(*st, (float)kDamX, (float)j) + up);
                e.radius = 2.5f;
                e.fill = true;
                dam.push_back(e);
            }
        // Banks behind the wall, to the box's east edge, their top 5 m over the river bed at the wall: without them the river
        // goes over its own banks and round the wall's ends.
        const float crest = GroundM(*st, (float)kDamX, 0.0f) + 5.0f;
        for (float x = (float)kDamX; x <= 63.5f; x += 2.0f)
            for (float side : { -kLeveeY, kLeveeY }) {
                const float ground = GroundM(*st, x, side);
                for (float alt = ground; alt < crest - 0.5f; alt += 2.0f) {
                    TerrainEdit e{};
                    e.center = Vector3Scale(s0terrain::DirAt(x, side, R), R + std::min(alt, crest - 2.5f));
                    e.radius = 2.5f;
                    e.fill = true;
                    dam.push_back(e);
                }
            }
        char t[160];
        snprintf(t, sizeof t, "river bed at the wall %.2f, banks' top %.2f; ground at x %d, y -10 / +10: %.2f / %.2f", GroundM(*st, (float)kDamX, 0.0f),
                 crest, kDamX + 8, GroundM(*st, kDamX + 8.0f, -kLeveeY), GroundM(*st, kDamX + 8.0f, kLeveeY));
        c.note(t);
        st->buildBehind = Behind(*s0spot::Active());
        st->tick0 = s0spot::Active()->water().tickNo();
        ApplyTerrainEdits(*c.body, dam.data(), dam.size());
        return true;
    });
    s.step("the water rises behind the wall", 900.0, [st](ScenarioCtx& c) {
        Hold(c, *st);
        for (int k = 0; k < 8; ++k) s0spot::Frame(c.world, 0.05); // not recorded: up to 0.4 s of water a frame
        const s0spot::Spot& spot = *s0spot::Active();
        NoteBoxes(c, *st, spot);
        const float depth = spot.snapshot().at(kBehindI, kHalf).depthM;
        const double simS = (double)(spot.water().tickNo() - st->tick0) * 0.025;
        if (depth < 3.5f && simS < 600.0) return false;
        const double now = Behind(spot);
        c.metric("water time behind the wall before the recording", simS, "s");
        c.metric("water behind the wall when built", st->buildBehind, "m3");
        c.metric("water behind the wall after the rise", now, "m3");
        c.metric("depth at the wall after the rise", depth, "m");
        c.check("the water rose behind the wall", now > st->buildBehind + 30.0, std::to_string(now - st->buildBehind));
        return true;
    });
    s.step("world idle, record", 200.0, [st](ScenarioCtx& c) {
        Hold(c, *st);
        c.waitingFor("an idle world");
        if (c.t < 2.0 || !WorldIdle()) return false;
        c.cue();
        st->behind0 = Behind(*s0spot::Active());
        st->tick0 = s0spot::Active()->water().tickNo();
        return true;
    });
    s.step("the wall holds", 40.0, [st](ScenarioCtx& c) {
        Hold(c, *st);
        const s0spot::Spot& spot = *s0spot::Active();
        NoteBoxes(c, *st, spot);
        if (c.t < 5.0) return false;
        const double simS = (double)(spot.water().tickNo() - st->tick0) * 0.025;
        const double in = (double)st->sp.dischargeMm3s * 1e-9 * simS, now = Behind(spot);
        c.metric("river inflow", (double)st->sp.dischargeMm3s * 1e-9, "m3/s");
        c.metric("held: inflow over the recorded wait", in, "m3");
        c.metric("held: water gained behind the wall", now - st->behind0, "m3");
        c.metric("held: inflow not found behind the wall (ledger residual)", in - (now - st->behind0), "m3");
        c.metric("held: water behind the wall outside the banks", VolumeM3(spot, kBehindI, s0terrain::kNx, 0, kHalf - 13) +
                 VolumeM3(spot, kBehindI, s0terrain::kNx, kHalf + 13, s0terrain::kNy), "m3");
        c.metric("held: depth just below the wall (x 36)", spot.snapshot().at(kHalf + 36, kHalf).depthM, "m");
        return true;
    });
    s.step("open a gap", 10.0, [st](ScenarioCtx& c) {
        Hold(c, *st);
        const float R = c.field->radius;
        std::vector<TerrainEdit> gap; // 8 m wide, through the wall, down to the ground it stood on
        for (int j = -4; j <= 4; ++j)
            for (float x = (float)kDamX - 1.5f; x <= (float)kDamX + 1.5f; x += 1.5f)
                for (float up = 3.0f; up <= 7.0f; up += 2.0f) {
                    TerrainEdit e{};
                    e.center = Vector3Scale(s0terrain::DirAt(x, (float)j, R), R + GroundM(*st, (float)kDamX, (float)j) + up);
                    e.radius = 3.0f;
                    e.carve = true;
                    gap.push_back(e);
                }
        st->behind0 = Behind(*s0spot::Active());
        st->tick0 = s0spot::Active()->water().tickNo();
        c.metric("water behind the wall at the break", st->behind0, "m3");
        ApplyTerrainEdits(*c.body, gap.data(), gap.size());
        return true;
    });
    s.step("the wave passes", 90.0, [st](ScenarioCtx& c) {
        Hold(c, *st);
        const s0spot::Spot& spot = *s0spot::Active();
        NoteBoxes(c, *st, spot);
        const double simS = (double)(spot.water().tickNo() - st->tick0) * 0.025;
        const double now = Behind(spot);
        const double through = st->behind0 - now + (double)st->sp.dischargeMm3s * 1e-9 * simS; // the drop plus what came in
        if (st->lastLog < 0.0 || c.t - st->lastLog >= 1.0 || c.t >= 25.0) {
            st->lastLog = c.t;
            char t[240];
            snprintf(t, sizeof t, "break +%.1f s: behind the wall %.1f m3, through the gap %.1f m3, depth below the wall (x 30) %.2f m, at the lip (x 18) %.2f m, mass error %lld um",
                     simS, now, through, spot.snapshot().at(kHalf + 30, kHalf).depthM, spot.snapshot().at(kHalf + 18, kHalf).depthM,
                     (long long)spot.water().massErrorUm());
            c.note(t);
        }
        if (c.t < 25.0) return false;
        c.metric("volume through the gap (drop behind the wall + inflow)", through, "m3");
        c.check("water went through the gap", through > 30.0, std::to_string(through));
        return true;
    });
    LastStep(s, st);
}

// (#6036 experiment) the scene's camera ("clip"), then eye height and above; focus, eyeAt: m east, m north of the box's middle
void Pictures(ScenarioDef& s, const std::shared_ptr<State>& st, const char* scene, Vector3 focus, Vector3 eyeAt) {
    s.record = false;
    s.args = { "--no-hud", "--window", "1280", "720", "--native-window" };
    s.timeout = 850.0;
    auto m = std::make_shared<wl::Matrix>();
    m->scene = scene;
    s.step("pictures", 800.0, [st, m, focus, eyeAt](ScenarioCtx& c) {
        if (m->cams.empty()) {
            const float R = c.field->radius;
            const s0spot::Spot& spot = *s0spot::Active();
            auto surf = [&](Vector3 p) { return SurfM(spot, *st, kHalf + (int)std::floor(p.x), kHalf + (int)std::floor(p.y)); };
            const float level = surf(focus);
            const Vector3 look = Local(R, { focus.x, focus.y, level });
            const float floor = std::max(GroundM(*st, eyeAt.x, eyeAt.y), surf(eyeAt));
            const Vector3 up = s0terrain::DirAt(focus.x, focus.y, R);
            m->cams.push_back({ "clip", Local(R, st->eye), Local(R, st->look), up });
            m->cams.push_back({ "eye", Local(R, { eyeAt.x, eyeAt.y, floor + 1.7f }), look, up });
            m->cams.push_back({ "above", Local(R, { (focus.x + eyeAt.x) * 0.5f, (focus.y + eyeAt.y) * 0.5f, level + 22.0f }), look, up });
        }
        return wl::Step(c, *m);
    });
}
// (#6036 foam experiment) the clip's camera and one at eye height, below the wall
void FoamDam(ScenarioDef& s) {
    DamScenario(s);
    auto st = gDamState;
    for (size_t i = 0; i < s.steps.size(); ++i)
        if (s.steps[i].name == "the wave passes") {
            s.steps[i].run = [st](ScenarioCtx& c) { Hold(c, *st); return c.t >= 4.0; };
            s.steps.resize(i + 1);
            break;
        }
    s.record = false;
    s.args = { "--no-hud", "--window", "1280", "720", "--native-window" };
    s.timeout = 850.0;
    auto m = std::make_shared<foam::Matrix>();
    m->scene = "dam";
    s.step("pictures", 800.0, [st, m](ScenarioCtx& c) {
        if (m->cams.empty()) {
            const float R = c.field->radius;
            const s0spot::Spot& spot = *s0spot::Active();
            auto surf = [&](Vector3 p) { return SurfM(spot, *st, kHalf + (int)std::floor(p.x), kHalf + (int)std::floor(p.y)); };
            const Vector3 focus{ (float)kDamX - 8.0f, 0.0f, 0.0f }, eyeAt{ (float)kDamX - 18.0f, -9.0f, 0.0f };
            const float level = surf(focus), floor = std::max(GroundM(*st, eyeAt.x, eyeAt.y), surf(eyeAt));
            const Vector3 up = s0terrain::DirAt(focus.x, focus.y, R);
            m->cams.push_back({ "clip", Local(R, st->eye), Local(R, st->look), up });
            m->cams.push_back({ "eye", Local(R, { eyeAt.x, eyeAt.y, floor + 1.7f }), Local(R, { focus.x, focus.y, level }), up });
        }
        return foam::Step(c, *m);
    });
}
} // namespace

SCENARIO("world/foam-dam") { FoamDam(s); }

// The clip: the recording starts when the gap opens, the clip's camera (RAYLIBGAME_WATER_FOAM picks the rule)
SCENARIO("world/foam-dam-clip") {
    DamScenario(s);
    auto st = gDamState;
    for (ScenarioStep& step : s.steps) {
        if (step.name == "world idle, record")
            step.run = [st](ScenarioCtx& c) {
                Hold(c, *st);
                c.waitingFor("an idle world");
                if (c.t < 2.0 || !WorldIdle()) return false;
                st->behind0 = Behind(*s0spot::Active());
                st->tick0 = s0spot::Active()->water().tickNo();
                return true;
            };
        if (step.name == "open a gap") {
            auto open = step.run;
            step.run = [open](ScenarioCtx& c) { c.cue(); return open(c); };
        }
    }
}

SCENARIO("world/s0-captures-dam") { DamScenario(s); }

SCENARIO("world/look-dig") {
    auto st = std::make_shared<State>();
    DigScenario(s, kTrenchX, false, st);
    s.steps.pop_back(); // "the end"
    Pictures(s, st, "dig", { kTrenchX, 18.0f, 0.0f }, { kTrenchX - 5.0f, 5.0f, 0.0f });
}

SCENARIO("world/look-dam") {
    DamScenario(s);
    for (size_t i = 0; i < s.steps.size(); ++i)
        if (s.steps[i].name == "the wave passes") {
            auto st = gDamState;
            s.steps[i].run = [st](ScenarioCtx& c) { Hold(c, *st); return c.t >= 4.0; };
            s.steps.resize(i + 1);
            break;
        }
    Pictures(s, gDamState, "dam", { (float)kDamX - 8.0f, 0.0f, 0.0f }, { (float)kDamX - 18.0f, -9.0f, 0.0f });
}

// tmp (#6036 bore band): the trench dug as in #6024's clip, a still every 30 frames, camera from the trench's edge.
namespace {
bool OldBore(const s0snap::Snapshot& s, int i, int j) { // 38fdb87e's detector
    const s0snap::Column& c = s.at(i, j);
    const float speed = std::sqrt(c.velX * c.velX + c.velY * c.velY);
    if (!(c.depthM > 0.05f && speed >= 0.2f && speed <= 2.0f)) return false;
    const int di = (int)std::lround(c.velX / speed), dj = (int)std::lround(c.velY / speed);
    for (int step = 1; step <= 2; ++step) {
        const int ui = i - step * di, uj = j - step * dj;
        if (ui < 0 || uj < 0 || ui >= s.nx || uj >= s.ny) break;
        const s0snap::Column& u = s.at(ui, uj);
        if (!(u.depthM > 0.0f)) break;
        if (u.surfM - s.at(ui + di, uj + dj).surfM > 1.0f && std::hypot(u.velX, u.velY) >= 1.0f) return true;
    }
    return false;
}
void BoreStills(ScenarioDef& s, bool side) {
    auto st = std::make_shared<State>();
    auto frame = std::make_shared<int>(0);
    const float tx = kTrenchX;
    CommonSteps(s, st, { tx + 24.0f, 19.0f, 4.0f }, 16.0f, { tx, 19.0f, -1.0f }, { { tx, 19.0f, 0.0f }, { tx, kTrenchY1, 0.0f } });
    s.args = { "--no-hud", "--window", "1280", "720", "--native-window" };
    s.timeout = 850.0;
    const auto hold = [st](ScenarioCtx& c) {
        gWaterLook = 2; gWaterFoam = 2; gWaterFoamMask = 0; gWaterLookTime = -1.0f; // a set time freezes the sim
        SceneTarget_ForceAntiAliasing(0, false, false);
        SceneTarget_SetTonemap(0);
        Hold(c, *st);
    };
    s.step("world idle", 200.0, [st, hold, side, tx, aimed = std::make_shared<bool>(false)](ScenarioCtx& c) {
        if (!*aimed) {
            *aimed = true;
            const float water = s0terrain::kLakeLevelM - 2.0f;
            float rim = water;
            for (float y = kTrenchY0; y <= kTrenchY1 + 3.0f; y += 1.0f) rim = std::max({ rim, GroundM(*st, tx, y), GroundM(*st, tx + 3.0f, y) });
            st->look = { tx, side ? 24.0f : 25.0f, water };
            st->eye = side ? Vector3{ tx + 8.0f, 25.0f, rim + 7.0f } : Vector3{ tx + 2.0f, kTrenchY1 + 4.0f, rim + 4.5f };
        }
        hold(c);
        return c.t >= 3.0 && WorldIdle();
    });
    s.step("to S0 tick 6000", 300.0, [hold](ScenarioCtx& c) {
        hold(c);
        if (s0spot::Active()->water().tickNo() < 6000) {
            for (int n = 0; n < 4; ++n) s0spot::Frame(c.world, 0.05);
            return false;
        }
        return true;
    });
    s.step("before the dig", 30.0, [hold, frame](ScenarioCtx& c) { hold(c); return ++*frame >= 90; });
    s.step("dig", 30.0, [st, hold, frame, tx](ScenarioCtx& c) {
        hold(c);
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
        *frame = 0;
        return true;
    });
    s.step("stills", 500.0, [hold, frame, side, field = std::make_shared<fallfoam::Field>()](ScenarioCtx& c) {
        hold(c);
        const int f = ++*frame;
        const s0snap::Snapshot& snap = s0spot::Active()->snapshot();
        {
            s0surface::Source src;
            src.snap = &snap; src.tick = snap.tick; src.up = { 0, 1, 0 }; src.east = { 1, 0, 0 };
            field->Update(src);
        }
        if ((f < 479 || f > 516) && (f % 30 >= 28 || f % 30 == 0)) gWaterLookTime = 100.0f; // the same water time in the pictured frames
        if (f % 30 == 0) {
            const uint8_t* bytes = field->boreBytes();
            int n = 0, strong = 0, best = 0, old = 0;
            std::string at, oldAt;
            for (int j = 0; j < snap.ny; ++j)
                for (int i = 0; i < snap.nx; ++i) {
                    const int v = bytes[(size_t)j * fallfoam::kSide + i];
                    n += v > 0; strong += v > 127; best = std::max(best, v);
                    if (v > 127 && strong <= 16) at += " (" + std::to_string(i) + "," + std::to_string(j) + ")";
                    if (OldBore(snap, i, j) && ++old <= 10) {
                        const s0snap::Column& col = snap.at(i, j);
                        char t[120];
                        snprintf(t, sizeof t, " (%d,%d s %.2f d %.2f v %.1f,%.1f)", i, j, col.surfM, col.depthM, col.velX, col.velY);
                        oldAt += t;
                    }
                }
            char name[200];
            snprintf(name, sizeof name, "frame %d tick %lld: bore columns %d, over half %d, max %d", f, (long long)s0spot::Active()->water().tickNo(), n, strong, best);
            c.note(std::string(name) + at);
            c.note("frame " + std::to_string(f) + " tick: old detector columns " + std::to_string(old) + oldAt);
            const char* dir = getenv("WL_OUT");
            const std::string out = std::string(dir ? dir : "/cache/foam-6036") + "/";
            std::filesystem::create_directories(out);
            snprintf(name, sizeof name, "%strench_%s_f%03d.png", out.c_str(), side ? "side" : "end", f);
            Image im = LoadImageFromScreen();
            ExportImage(im, name);
            UnloadImage(im);
        }
        if (f >= 481 && f <= 516 && !side) { // consecutive frames, live water time: the flicker check
            const char* d = getenv("WL_OUT");
            char file[300];
            snprintf(file, sizeof file, "%s/seq_f%03d.png", d ? d : "/cache/foam-6036", f);
            Image im = LoadImageFromScreen();
            ImageCrop(&im, { (float)im.width * 0.36f, (float)im.height * 0.06f, (float)im.width * 0.34f, (float)im.height * 0.88f });
            ExportImage(im, file);
            UnloadImage(im);
        }
        if (f < 810) return false;
        gWaterLook = 0; gWaterFoam = 0; gWaterLookTime = -1.0f;
        gScenarioCamera = false;
        Weather_Force(-1);
        return true;
    });
}
} // namespace

SCENARIO("world/bore-trench-end") { BoreStills(s, false); }
SCENARIO("world/bore-trench-side") { BoreStills(s, true); }

// (#6036 tmp) the trench rebound from a player's place: eye 1.7 m over the ground on the trench's edge, every frame at 1/60 s.
// CLIP_SCOUT=1: a few frames from each camera. CLIP_CAM=k: the clip from camera k.
namespace {
void PlayerClip(ScenarioDef& s) {
    auto st = std::make_shared<State>();
    auto frame = std::make_shared<int>(0);
    const float tx = kTrenchX;
    CommonSteps(s, st, { tx, -6.0f, 4.0f }, 16.0f, { tx, 21.0f, 0.0f }, {});
    s.args = { "--no-hud", "--window", "1280", "720", "--native-window", "--fixed-dt", "0.016666667" };
    s.timeout = 880.0;
    struct Cam { float ex, ey, lx, ly; };
    static const Cam cams[] = { { tx + 3.0f, 12.0f, tx - 0.5f, 25.0f }, { tx + 2.9f, 35.5f, tx - 0.3f, 23.0f }, { tx + 3.0f, 17.0f, tx - 1.0f, 30.0f } };
    const auto hold = [st](ScenarioCtx& c, int k) {
        gWaterLook = 2; gWaterFoam = 2; gWaterFoamMask = 0; gWaterLookTime = -1.0f; // a set time freezes the sim
        gFixedFrameTime = 1.0f / 60.0f;
        SceneTarget_ForceAntiAliasing(0, false, false);
        SceneTarget_SetTonemap(0);
        const Cam& q = cams[k];
        st->eye = { q.ex, q.ey, GroundM(*st, q.ex, q.ey) + 1.7f };
        st->look = { q.lx, q.ly, s0terrain::kLakeLevelM - 1.0f };
        Hold(c, *st);
    };
    const char* ce = getenv("CLIP_CAM");
    const int cam = ce ? atoi(ce) : 0;
    const bool scout = getenv("CLIP_SCOUT") != nullptr;
    s.steps[0].run = [st, hold, cam](ScenarioCtx& c) {
        std::string why;
        if (!c.check("the spot builds", s0terrain::Build(*c.field, c.body->edits.get(), st->sp, &why), why)) {
            c.fail(why);
            return true;
        }
        hold(c, cam);
        for (int k = 0; k < 3; ++k) {
            char t[200];
            snprintf(t, sizeof t, "cam %d: ground at eye %.2f, lake level %.2f", k, GroundM(*st, cams[k].ex, cams[k].ey), (float)s0terrain::kLakeLevelM);
            c.note(t);
        }
        return true;
    };
    s.step("world idle", 200.0, [hold, cam](ScenarioCtx& c) { hold(c, cam); return c.t >= 3.0 && WorldIdle(); });
    s.step("to S0 tick 6000", 300.0, [hold, cam](ScenarioCtx& c) {
        hold(c, cam);
        if (s0spot::Active()->water().tickNo() < 5990) {
            for (int n = 0; n < 4 && s0spot::Active()->water().tickNo() < 5990; ++n) s0spot::Frame(c.world, 0.05);
            return false;
        }
        return s0spot::Active()->water().tickNo() >= 6100;
    });
    s.step("dig", 30.0, [st, hold, cam, tx](ScenarioCtx& c) {
        hold(c, cam);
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
        c.note("dig at S0 tick " + std::to_string((long long)s0spot::Active()->water().tickNo()));
        return true;
    });
    auto drawn0 = std::make_shared<long>(-1);
    s.step("clip", 600.0, [st, hold, frame, cam, scout, drawn0](ScenarioCtx& c) {
        const int f = ++*frame; // frames since the dig
        const int k = scout ? f % 3 : cam;
        hold(c, k);
        const char* d = getenv("WL_OUT");
        const std::string out = std::string(d ? d : "/cache/foam-6036/clip") + "/";
        std::filesystem::create_directories(out);
        // the screen holds the frame drawn with the camera of the step before
        const int shot = f - 1, sk = scout ? shot % 3 : cam;
        const bool want = scout ? (shot % 150) < 3 && shot >= 150 : shot >= 150 && shot <= 900;
        if (want) {
            char file[320];
            if (scout) snprintf(file, sizeof file, "%sscout_c%d_f%04d.png", out.c_str(), sk, shot);
            else snprintf(file, sizeof file, "%sframe_%04d.png", out.c_str(), shot - 150);
            Image im = LoadImageFromScreen();
            ExportImage(im, file);
            UnloadImage(im);
        }
        if (f == 150) *drawn0 = s0surface::DrawnTiles();
        if (f % 30 == 0) {
            const s0snap::Snapshot& snap = s0spot::Active()->snapshot();
            std::string line = "f " + std::to_string(f) + " tick " + std::to_string((long long)s0spot::Active()->water().tickNo()) + " tiles " + std::to_string(s0surface::DrawnTiles()) + " surf y12..36:";
            for (int y = 12; y <= 36; y += 2) {
                const s0snap::Column& col = snap.at(kHalf + (int)std::floor(kTrenchX), kHalf + y);
                char t[32];
                if (col.depthM > 0.02f) snprintf(t, sizeof t, " %.2f", st->sp.floorM + col.surfM);
                else snprintf(t, sizeof t, " -");
                line += t;
            }
            c.note(line);
        }
        if (f < 902) return false;
        const long n = s0surface::DrawnTiles() - *drawn0;
        c.check("the S0 surface was drawn during the clip", *drawn0 >= 0 && n > 500, std::to_string(n));
        gWaterLook = 0; gWaterFoam = 0; gFixedFrameTime = 0.0f;
        gScenarioCamera = false;
        Weather_Force(-1);
        return true;
    });
}
} // namespace

SCENARIO("world/foam-trench-player") { PlayerClip(s); }
