// world/s0-captures-dig and -dam (#5863): pictures of S0 water at the test spot reacting to a player's dig and to a
// dam break, with the counted numbers in the log. Made for the capture job (--record with --record-on-cue, #375): the
// scenario holds the camera, the sun and clear weather, and cues the recording. Edits go through ApplyTerrainEdits and
// reach the water by the game loop's s0spot::Frame, the game's own path. Only the unrecorded waits call Frame extra
// times, to run the water faster.
#include "scenario.h"
#include "jobsystem.h"
#include "s0spot.h"
#include "s0surface.h"
#include "fallstrands.h"
extern bool gDbg6024;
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
void DigScenario(ScenarioDef& s, float tx, bool strokes) {
    auto st = std::make_shared<State>();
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

// world/s0-tunnel (#5863), numbers only: a roofed tunnel dug from under the lake's water into the dry north bank. Does it
// fill, stay dry or lose water? Per column: what the terrain has after the dig (ScanColumn) against what the solver took.
// A column whose solver bed stays over the scanned floor is "shut". -raised: the same with a larger 3D cell limit.
void TunnelScenario(ScenarioDef& s, float kX, float underLakeM, int64_t maxCells3) {
    constexpr float kR = 1.5f;                                 // the carve's radius
    const float kAxisM = s0terrain::kLakeLevelM - underLakeM;  // floor and ceiling: kR under and over this
    const int kTi = kHalf + (int)std::floor(kX);               // the tunnel's middle column, box x kX
    struct T {
        State st;
        int yIn = 0, yShore = 0, yOut = 0;                     // columns j - kHalf
        int64_t tick0 = -1;
        double total0 = 0.0, lake0 = 0.0, nextLogS = 0.0;
        std::vector<float> ground0;                            // by y - yIn
    };
    auto t = std::make_shared<T>();
    s.tags = { "world", "water" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_WATER_S0", "1" }, { "RAYLIBGAME_WATER_S0_SPOT", "1" } };
    s.timeout = 800.0;
    s.record = false;
    s.step("the spot", 300.0, [t, maxCells3](ScenarioCtx& c) {
        const s0spot::Spot* spot = s0spot::Active();
        if (!spot) { c.waitingFor("the S0 spot"); return false; }
        std::string why;
        if (!c.check("the spot's ground builds", s0terrain::Build(*c.field, c.body->edits.get(), t->st.sp, &why), why)) {
            c.fail(why);
            return true;
        }
        if (maxCells3 > 0) { // the test seam: the same inputs, a larger limit
            s0spot::Inputs in = spot->inputs();
            in.tier.maxCells3 = maxCells3;
            s0spot::Install(std::make_unique<s0spot::Spot>(std::move(in), &WorldJobs()), c.body->id);
        }
        return true;
    });
    s.step("10 s of S0 and an idle world", 300.0, [t](ScenarioCtx& c) {
        for (int k = 0; k < 4; ++k) s0spot::Frame(c.world, 0.05);
        c.waitingFor("an idle world");
        return s0spot::Active()->snapshot().tick >= 400 && c.t >= 3.0 && WorldIdle();
    });
    s.step("dig the tunnel", 30.0, [t, kX, kTi, kAxisM](ScenarioCtx& c) {
        const s0spot::Spot& spot = *s0spot::Active();
        const float R = c.field->radius, L = s0terrain::kLakeLevelM;
        const auto ground = [&](int y) { return GroundM(t->st, kX, (float)y + 0.5f); };
        int y = 0;
        while (y < 40 && ground(y) < kAxisM - 2.0f) ++y; // the mouth: in water deeper than the tunnel
        t->yIn = y;
        while (y < 50 && ground(y) <= L) ++y;
        t->yShore = y;
        t->yOut = std::min(y + 14, kHalf - 4);
        std::vector<TerrainEdit> dig;
        for (int q = t->yIn; q <= t->yOut; ++q) {
            TerrainEdit e{};
            e.center = Vector3Scale(s0terrain::DirAt(kX, (float)q + 0.5f, R), R + kAxisM);
            e.radius = kR;
            e.carve = true;
            dig.push_back(e);
        }
        for (int q = t->yIn; q <= t->yOut; ++q) t->ground0.push_back(ground(q));
        for (int b = 0; b < spot.water().boxCount(); ++b) {
            char l[160];
            snprintf(l, sizeof l, "before the dig: 3D box %d: x %+d..%+d y %+d..%+d", b, spot.water().boxX(b) - kHalf,
                     spot.water().boxX(b) - kHalf + spot.water().cells(b)->nx(), spot.water().boxY(b) - kHalf,
                     spot.water().boxY(b) - kHalf + spot.water().cells(b)->ny());
            c.note(l);
        }
        char l[240];
        snprintf(l, sizeof l, "tunnel: column x %+.1f, y %+d..%+d, shore (first ground over the lake's %.1f) y %+d, floor about %.1f, ceiling about %.1f, 3D cells %lld",
                 kX, t->yIn, t->yOut, L, t->yShore, kAxisM - kR, kAxisM + kR, (long long)spot.water().cells3());
        c.note(l);
        t->tick0 = spot.water().tickNo();
        t->total0 = (double)spot.water().totalUm() * 1e-6;
        t->lake0 = SurfM(spot, t->st, kTi, kHalf);
        ApplyTerrainEdits(*c.body, dig.data(), dig.size());
        return true;
    });
    s.step("90 s of water", 500.0, [t, kTi](ScenarioCtx& c) {
        for (int k = 0; k < 8; ++k) s0spot::Frame(c.world, 0.05);
        const s0spot::Spot& spot = *s0spot::Active();
        const double simS = (double)(spot.water().tickNo() - t->tick0) * 0.025;
        if (simS >= t->nextLogS || simS >= 90.0) {
            t->nextLogS = simS < 5.0 ? t->nextLogS + 1.0 : t->nextLogS + 10.0;
            const double dry = VolumeM3(spot, kTi - 1, kTi + 2, kHalf + t->yShore, kHalf + t->yOut + 1);
            int boxed = 0;
            for (int y = t->yIn; y <= t->yOut; ++y) boxed += spot.water().boxAt(kTi, kHalf + y) >= 0;
            char l[300];
            snprintf(l, sizeof l, "water +%.1f s: under dry ground (x 3 columns, y %+d..%+d) %.2f m3; lake surface %.3f (before %.3f); box total %.1f m3 (before %.1f); tunnel columns in a 3D box %d of %d, 3D cells %lld, edits refused by the cell limit %lld, mass error %lld um",
                     simS, t->yShore, t->yOut, dry, SurfM(spot, t->st, kTi, kHalf), t->lake0, (double)spot.water().totalUm() * 1e-6, t->total0,
                     boxed, t->yOut - t->yIn + 1, (long long)spot.water().cells3(), (long long)spot.water().capRefusedEdits(),
                     (long long)spot.water().massErrorUm());
            c.note(l);
        }
        return simS >= 90.0 && s0spot::WaitingColumns() == 0;
    });
    s.step("the columns", 30.0, [t, kTi](ScenarioCtx& c) {
        const s0spot::Spot& spot = *s0spot::Active();
        const float floorM = t->st.sp.floorM;
        int roofed = 0, opened = 0, shut = 0, shutAll = 0;
        double inRock = 0.0, underLid = 0.0; // water of 2D columns over and under their lid, m3
        for (int y = t->yIn; y <= t->yOut; ++y)
            for (int i = kTi - 1; i <= kTi + 1; ++i) {
                const int j = kHalf + y;
                const std::vector<swe::SolidSpan> solid = s0terrain::ScanColumn(*c.field, c.body->edits.get(), spot.ColumnDir(i, j),
                                                                              spot.inputs().floorRadius - spot.inputs().radius, spot.inputs().rock.nz);
                const swe::RockRuns scanned = swe::RunsOf(solid, spot.inputs().rock.nz, 1000000);
                const swe::RockColumns& rock = spot.water().terrain();
                const bool isShut = rock.groundK(i, j) > scanned.groundK();
                shutAll += isShut;
                const int lid = rock.lidK(i, j);
                const double water = (double)spot.water().columnWaterUm(i, j) * 1e-6;
                if (y >= t->yShore && spot.water().boxAt(i, j) < 0 && lid < rock.nz) {
                    const double room = lid - (double)spot.water().bedUm(i, j) * 1e-6;
                    inRock += std::max(0.0, water - room);
                    underLid += std::min(water, room);
                }
                if (i != kTi) { // the side columns, by the shore: is there a way round the shut ones?
                    if (y > t->yShore + 1 || y < t->yShore - 5) continue;
                    char l[240];
                    snprintf(l, sizeof l, "side column x %+d y %+d: solver bed %.2f, lid %.2f%s, water %.3f m", i - kTi, y,
                             floorM + (double)spot.water().bedUm(i, j) * 1e-6, lid < rock.nz ? (double)floorM + lid : -1.0, isShut ? " SHUT" : "", water);
                    c.note(l);
                    continue;
                }
                const bool roof = solid.size() > 1;
                const bool open = (float)((double)solid[0].z1Um * 1e-6) + floorM < t->ground0[(size_t)(y - t->yIn)] - 0.5f;
                roofed += roof && open;
                opened += open;
                shut += isShut;
                char l[320];
                snprintf(l, sizeof l, "column y %+d: ground before %.2f; terrain now: floor %.2f, roof from %.2f; solver: bed %.2f, lid %.2f%s; 3D box %d, water %.3f m, surface %.2f",
                         y, t->ground0[(size_t)(y - t->yIn)], floorM + (double)solid[0].z1Um * 1e-6,
                         roof ? floorM + (double)solid[1].z0Um * 1e-6 : -1.0, floorM + (double)spot.water().bedUm(i, j) * 1e-6,
                         lid < rock.nz ? (double)floorM + lid : -1.0, isShut ? " SHUT" : "", spot.water().boxAt(i, j),
                         (double)spot.water().columnWaterUm(i, j) * 1e-6, SurfM(spot, t->st, i, j));
                c.note(l);
            }
        c.metric("under dry ground: 2D water below the lid", underLid, "m3");
        c.metric("under dry ground: 2D water above the lid, in rock", inRock, "m3");
        c.metric("middle columns with an opening", opened, "");
        c.metric("middle columns with an opening under a roof", roofed, "");
        c.metric("middle columns shut", shut, "");
        c.metric("columns shut, 3 wide", shutAll, "");
        c.metric("edits refused by the cell limit", (double)spot.water().capRefusedEdits(), "");
        c.check("the dig leaves a roofed opening", roofed > 0, std::to_string(roofed));
        c.check("exact mass", spot.water().massErrorUm() == 0, std::to_string(spot.water().massErrorUm()));
        return true;
    });
}

// tmp (#6024): the trench's columns and what is drawn over them, once per new S0 tick.
void Dump6024(int frame, int ti) {
    static long long lastTick = -1;
    static fallstrands::Landed landed;
    const s0spot::Spot& spot = *s0spot::Active();
    const long long tick = spot.water().tickNo();
    const s0snap::Snapshot& s = spot.snapshot();
    const std::vector<int64_t>& g = spot.inputs().groundUm;
    const auto sheets = fallstrands::Build(s, g, landed);
    if (tick == lastTick) return;
    lastTick = tick;
    if (frame < 150 || frame > 540) return;
    fprintf(stderr, "F %d tick %lld snap %lld sheets %zu drops %zu air %zu\n", frame, tick, (long long)s.tick, sheets.size(), s.drop.size(), s.air.size());
    const s0surface::Mesh m = s0surface::Build(s, g, nullptr, nullptr);
    const auto height = [&](float x, float y) {
        float z = -999;
        for (const s0surface::Mesh::Tile& tile : m.tiles)
            for (int k = tile.first; k < tile.first + tile.top; k += 3) {
                const s0surface::Vertex &a = m.verts[k], &b = m.verts[k + 1], &d = m.verts[k + 2];
                const float area = (b.x - a.x) * (d.y - a.y) - (b.y - a.y) * (d.x - a.x);
                if (std::fabs(area) < 1e-6f) continue;
                const float wb = ((x - a.x) * (d.y - a.y) - (y - a.y) * (d.x - a.x)) / area;
                const float wc = ((b.x - a.x) * (y - a.y) - (b.y - a.y) * (x - a.x)) / area;
                if (wb >= -1e-4f && wc >= -1e-4f && wb + wc <= 1.0001f) z = std::max(z, a.z + wb * (b.z - a.z) + wc * (d.z - a.z));
            }
        return z;
    };
    for (int y = 6; y <= 40; ++y) {
        const int j = kHalf + y;
        const s0snap::Column& c = s.at(ti, j);
        fprintf(stderr, "C y%d d %.2f s %.2f b %.2f g %.2f v %.2f box%d | drawn %.2f %.2f %.2f | across", y, c.depthM, c.surfM, c.bedM,
                g.empty() ? c.bedM : g[(size_t)j * s.nx + ti] * 1e-6, c.velY, c.box, height((ti + 0.5f) * s.cellM, (j + 0.1f) * s.cellM),
                height((ti + 0.5f) * s.cellM, (j + 0.5f) * s.cellM), height((ti + 0.5f) * s.cellM, (j + 0.9f) * s.cellM));
        for (int i = ti - 3; i <= ti + 3; ++i) fprintf(stderr, " %.2f/%.2f", s.at(i, j).depthM, s.at(i, j).surfM);
        fprintf(stderr, "\n");
    }
    for (const s0snap::Drop& d : s.drop)
        if (std::abs((int)d.i - ti) <= 4 && d.j >= kHalf + 6 && d.j <= kHalf + 40 && d.q > 0 && d.lipDepthM > 0)
            fprintf(stderr, "D %d %d f%d q %.2f lip %.2f+%.2f land %.2f pool%d\n", d.i, d.j - kHalf, d.face, d.q, d.lipBedM, d.lipDepthM, d.landM, (int)fallstrands::IntoPool(s, d));
    for (const auto& sh : sheets)
        for (const auto& [ci, cj] : sh.lipColumn)
            if (std::abs(ci - ti) <= 4 && cj >= kHalf + 6 && cj <= kHalf + 40) fprintf(stderr, "S %d %d f%d n%d drop %.2f\n", ci, cj - kHalf, sh.face, sh.faces, sh.dropM);
    gDbg6024 = true;
    s0surface::Build(s, g, nullptr, &sheets);
    gDbg6024 = false;
}

// (#6025, tmp branch only) Clips of the trench opening. The recording is cued at a fixed S0 tick, so that two runs see the
// same water: 180 frames, the dig, then 480 frames (11 s at 60 fps). A capture job holds 600 frames, so the "tail" variant
// runs the same and cues 600 frames later. follow: the camera stays close to the front.
void ClipScenario(ScenarioDef& s, bool follow, bool tail, bool user = false) {
    auto st = std::make_shared<State>();
    auto frame = std::make_shared<int>(0); // frames since the cue of part 1
    auto frontY = std::make_shared<float>(13.0f);
    const float tx = kTrenchX;
    const int ti = kHalf + (int)std::floor(tx);
    if (user) // from the east side, one fixed camera: the lake on the left, the trench running to the right
        CommonSteps(s, st, { tx + 24.0f, 19.0f, 4.0f }, 16.0f, { tx, 19.0f, -1.0f },
                { { tx, 4.0f, 1.0f }, { tx, 19.0f, 0.0f }, { tx, kTrenchY1, 0.0f } });
    else
        CommonSteps(s, st, { tx - 4.0f, -6.0f, 4.0f }, 22.0f, { tx, 21.0f, 0.0f },
                { { tx, 16.0f, 0.0f }, { tx, kTrenchY1, 0.0f }, { tx, 8.0f, 10.0f } });
    if (user) s.args.insert(s.args.end(), { "--window", "1280", "720" });
    const int digFrame = user ? 90 : 180;
    const auto hold = [st, frontY, follow, tx, ti](ScenarioCtx& c) {
        if (follow) {
            int y = 12;
            while (y < 33 && s0spot::Active()->snapshot().at(ti, kHalf + y).depthM > 0.05f) ++y;
            *frontY += (std::max(13.0f, (float)y) - *frontY) * 0.05f;
            const float fy = *frontY, ex = tx - 3.0f, ey = fy - 7.0f;
            st->eye = { ex, ey, std::max(GroundM(*st, ex, ey) + 3.0f, s0terrain::kLakeLevelM + 7.0f) };
            st->look = { tx, fy, s0terrain::kLakeLevelM - 2.0f };
        }
        Hold(c, *st);
    };
    // user: one fixed camera beside the middle of the trench, looking west: the lake and the mouth on the left, the far end on
    // the right. No bank is cut; the view is as steep as the near rim needs (45 to 65 degrees).
    s.step("world idle", 200.0, [st, hold, user, tx, aimed = std::make_shared<bool>(false)](ScenarioCtx& c) {
        if (user && !*aimed) {
            *aimed = true;
            const float midY = 25.0f, water = s0terrain::kLakeLevelM - 2.0f;
            float rim = water;
            for (float y = kTrenchY0; y <= kTrenchY1; y += 1.0f) rim = std::max(rim, GroundM(*st, tx + 3.0f, y));
            const float el = std::clamp(atanf((rim - water + 1.0f) / 3.5f) * RAD2DEG, 45.0f, 65.0f);
            constexpr float kDist = 30.0f; // the near rim stands about 10 m over the water: the far end is in frame from here
            st->look = { tx, midY, water };
            st->eye = { tx + kDist * cosf(el * DEG2RAD), midY, water + kDist * sinf(el * DEG2RAD) };
            char t[200];
            snprintf(t, sizeof t, "trench camera: elevation %.1f deg, near rim %.1f, water aim %.1f, eye alt %.1f over ground %.1f",
                     el, rim, water, st->eye.z, GroundM(*st, st->eye.x, st->eye.y));
            c.note(t);
        }
        hold(c);
        c.waitingFor("an idle world");
        return c.t >= 3.0 && WorldIdle();
    });
    s.step("to S0 tick 6000, record", 300.0, [hold, tail](ScenarioCtx& c) {
        hold(c);
        if (s0spot::Active()->water().tickNo() < 6000) {
            for (int k = 0; k < 4; ++k) s0spot::Frame(c.world, 0.05);
            return false;
        }
        char t[96];
        snprintf(t, sizeof t, "clip starts at S0 tick %lld", (long long)s0spot::Active()->water().tickNo());
        c.note(t);
        if (!tail) c.cue();
        return true;
    });
    s.step("before the dig", 30.0, [hold, frame, digFrame](ScenarioCtx& c) {
        hold(c);
        ++*frame;
        return *frame >= digFrame;
    });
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
        char t[96];
        snprintf(t, sizeof t, "trench opened at clip frame %d, S0 tick %lld", *frame, (long long)s0spot::Active()->water().tickNo());
        c.note(t);
        ++*frame;
        return true;
    });
    s.step("after the dig", 60.0, [hold, frame, tail, ti](ScenarioCtx& c) {
        hold(c);
        Dump6024(*frame, ti);
        if (tail && *frame == 600) c.cue();
        if (*frame % 30 == 0) {
            int y = 12;
            while (y < 36 && s0spot::Active()->snapshot().at(ti, kHalf + y).depthM > 0.01f) ++y;
            char t[96];
            snprintf(t, sizeof t, "clip frame %d: front at y %d", *frame, y);
            c.note(t);
        }
        return ++*frame >= 690;
    });
    LastStep(s, st);
}

// (#6025, tmp branch only) Water running down a 15 degree cut from the lake, seen from low at its lower end.
void SlopeScenario(ScenarioDef& s) {
    auto st = std::make_shared<State>();
    constexpr float tx = kTrenchX, y0 = 11.0f, y1 = 28.0f;
    const auto floorAt = [](float y) { return s0terrain::kLakeLevelM - 0.5f - std::max(0.0f, y - y0) * tanf(15.0f * DEG2RAD); };
    CommonSteps(s, st, { tx - 4.0f, -6.0f, 4.0f }, 22.0f, { tx, 21.0f, 0.0f }, { { tx, 16.0f, 0.0f } });
    s.step("world idle, dig the slope, record", 200.0, [st, floorAt](ScenarioCtx& c) {
        // from the side, over a bench 1 m above the ramp on the east: the slope runs across the picture
        st->eye = { tx + 6.5f, 22.0f, floorAt(22.0f) + 4.5f };
        st->look = { tx, 21.5f, floorAt(21.5f) };
        Hold(c, *st);
        c.waitingFor("an idle world");
        if (c.t < 3.0 || !WorldIdle()) return false;
        const float R = c.field->radius;
        std::vector<TerrainEdit> dig;
        for (float y = 8.0f; y <= y1; y += 0.5f) {
            const float top = std::max(s0terrain::kLakeLevelM + 6.5f, GroundM(*st, tx, y) + 1.0f);
            for (float z = floorAt(y) + 3.0f; z < top + 3.0f; z += 2.0f) {
                TerrainEdit e{};
                e.center = Vector3Scale(s0terrain::DirAt(tx, y, R), R + z);
                e.radius = 3.0f;
                e.carve = true;
                dig.push_back(e);
            }
        }
        for (float y = 13.0f; y <= y1; y += 0.5f) {
            const float top = std::max(s0terrain::kLakeLevelM + 6.5f, GroundM(*st, tx + 5.0f, y) + 1.0f);
            for (float x : { 3.0f, 5.0f, 7.0f })
                for (float z = floorAt(y) + 3.0f; z < top + 2.0f; z += 1.5f) {
                    TerrainEdit e{};
                    e.center = Vector3Scale(s0terrain::DirAt(tx + x, y, R), R + z);
                    e.radius = 2.0f;
                    e.carve = true;
                    dig.push_back(e);
                }
        }
        ApplyTerrainEdits(*c.body, dig.data(), dig.size());
        c.cue();
        return true;
    });
    s.step("the water runs down", 60.0, [st, frame = std::make_shared<int>(0)](ScenarioCtx& c) {
        Hold(c, *st);
        const int ti = kHalf + (int)std::floor(tx);
        if (*frame % 12 == 0) {
            const s0spot::Spot& spot = *s0spot::Active();
            int y = 9;
            while (y < 30 && spot.snapshot().at(ti, kHalf + y).depthM > 0.01f) ++y;
            char t[160];
            snprintf(t, sizeof t, "frame %d: front at y %d, solver bed there %.2f, at y 16 / 22: %.2f / %.2f", *frame, y,
                     (double)st->sp.floorM + (double)spot.water().bedUm(ti, kHalf + y) * 1e-6,
                     (double)st->sp.floorM + (double)spot.water().bedUm(ti, kHalf + 16) * 1e-6,
                     (double)st->sp.floorM + (double)spot.water().bedUm(ti, kHalf + 22) * 1e-6);
            c.note(t);
        }
        return ++*frame >= 420;
    });
    LastStep(s, st);
}

} // namespace

// Beside the fall (x +3.5, outside the fall's 3D box), ceiling 3 m under the lake: the bank's wet columns keep rock over it.
SCENARIO("world/s0-tunnel") { TunnelScenario(s, 3.5f, 4.5f, 0); }

SCENARIO("world/s0-tunnel-raised") { TunnelScenario(s, 3.5f, 4.5f, 200000); }

// Ceiling 1 m under the lake, through the fall's box: no wet column keeps a roof.
SCENARIO("world/s0-tunnel-shallow") { TunnelScenario(s, -1.5f, 2.5f, 0); }

SCENARIO("world/s0-clip-wide") { ClipScenario(s, false, false); }
SCENARIO("world/s0-clip-wide-tail") { ClipScenario(s, false, true); }
SCENARIO("world/s0-clip-front") { ClipScenario(s, true, false); }
SCENARIO("world/s0-clip-front-tail") { ClipScenario(s, true, true); }
SCENARIO("world/s0-clip-slope") { SlopeScenario(s); }

SCENARIO("world/s0-captures-dig") { DigScenario(s, kTrenchX, false); }

SCENARIO("world/s0-captures-dig-strokes") { DigScenario(s, kTrenchX, true); }

SCENARIO("world/s0-captures-dig-west") { DigScenario(s, kWestX, false); }

void DamScenario(ScenarioDef& s, bool user) {
    auto st = std::make_shared<State>();
    // Downstream of the wall and south of the river, looking north-east. eye.z, look.z: m over the ground there.
    // user: from the south-west, west of the wall, so its south half does not hide the gap; about 25 degrees down.
    if (user) {
        CommonSteps(s, st, { 18.0f, -22.0f, 4.0f }, 12.0f, { 30.0f, 0.0f, 1.0f },
                { { (float)kDamX, 0.0f, 4.0f }, { 18.0f, 0.0f, 0.5f }, { 30.0f, 0.0f, 0.5f } });
        s.args.insert(s.args.end(), { "--window", "1280", "720" });
    } else
        CommonSteps(s, st, { 16.0f, -22.0f, 4.0f }, 19.0f, { (float)kDamX - 3.0f, 0.0f, 2.0f },
                { { (float)kDamX, 0.0f, 4.0f }, { 48.0f, 0.0f, 1.0f }, { 26.0f, 0.0f, 0.5f } });
    const double holdS = user ? 1.5 : 5.0;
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
    // The wall leaves water in the river bed below it, which drains slowly: the wave is filmed running onto a dry bed. At the
    // deadlines it goes on as it is (the step's timeout is far off).
    s.step("the bed below the wall drains", 900.0, [st](ScenarioCtx& c) {
        Hold(c, *st);
        const s0spot::Spot& spot = *s0spot::Active();
        // From the lip (x 18) to clear of the wall's spheres.
        constexpr int kI0 = kHalf + 18, kI1 = kHalf + kDamX - 3;
        float deepest = 0.0f;
        for (int j = kHalf - 13; j < kHalf + 13; ++j)
            for (int i = kI0; i < kI1; ++i) deepest = std::max(deepest, spot.snapshot().at(i, j).depthM);
        const double simS = (double)(spot.water().tickNo() - st->tick0) * 0.025; // since the wall was placed
        // 4.5 m behind the wall: before the river goes over the banks (5 m) and fills the bed again.
        if (deepest >= 0.01f && simS < 1200.0 && c.t < 300.0 && spot.snapshot().at(kBehindI, kHalf).depthM < 4.5f) {
            for (int k = 0; k < 8; ++k) s0spot::Frame(c.world, 0.05);
            NoteBoxes(c, *st, spot);
            return false;
        }
        c.metric("below the wall: deepest water left before the recording", deepest, "m");
        c.metric("below the wall: water left before the recording", VolumeM3(spot, kI0, kI1, kHalf - 13, kHalf + 13), "m3");
        c.metric("below the wall: water time since the wall was placed", simS, "s");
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
    s.step("the wall holds", 40.0, [st, holdS](ScenarioCtx& c) {
        Hold(c, *st);
        const s0spot::Spot& spot = *s0spot::Active();
        NoteBoxes(c, *st, spot);
        if (c.t < holdS) return false;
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

SCENARIO("world/s0-captures-dam") { DamScenario(s, false); }
SCENARIO("world/s0-user-dam") { DamScenario(s, true); }
SCENARIO("world/s0-user-trench") { ClipScenario(s, false, false, true); }
