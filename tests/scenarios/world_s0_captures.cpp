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

extern long gSpotDraws; // tmp (#6024)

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


// (#6024, tmp branch only) Faces between the trench's water and its bank columns, and the crest, per new S0 tick.
struct Counts { long long tick = -1; int ticks = 0, faces = 0; float cut = 0, solver = 0, drawn = 0; };
void Count(Counts& k) {
    const s0spot::Spot& spot = *s0spot::Active();
    const s0snap::Snapshot& snap = spot.snapshot();
    if (spot.water().tickNo() == k.tick) return;
    k.tick = spot.water().tickNo();
    ++k.ticks;
    static fallstrands::Landed landed;
    const auto sheets = fallstrands::Build(snap, spot.inputs().groundUm, landed);
    const s0surface::Mesh m = s0surface::Build(snap, spot.inputs().groundUm, nullptr, &sheets);
    const int ti = kHalf + (int)std::floor(kTrenchX);
    const auto trench = [&](int i, int j) { return std::abs(i - ti) <= 4 && j >= kHalf + 14 && j <= kHalf + 36; };
    for (const s0surface::Mesh::Tile& t : m.tiles)
        for (int v = t.first + t.top; v < t.first + t.top + t.walls * 6; v += 6) {
            float x = 0, y = 0, lo = 1e9f, hi = -1e9f;
            for (int e = 0; e < 6; ++e) {
                x += m.verts[v + e].x / 6; y += m.verts[v + e].y / 6;
                lo = std::min(lo, m.verts[v + e].z); hi = std::max(hi, m.verts[v + e].z);
            }
            const int nx = (int)m.verts[v].nx, ny = (int)m.verts[v].ny;
            const int i = (int)std::floor(x / snap.cellM - 0.5f * nx), j = (int)std::floor(y / snap.cellM - 0.5f * ny);
            if (!trench(i, j) || hi - lo < 0.02f) continue;
            const bool a = snap.at(i, j).depthM >= s0surface::kMinDepthM, b = snap.at(i + nx, j + ny).depthM >= s0surface::kMinDepthM;
            k.faces += a != b;
            if (a != b && std::getenv("DBG6024") && k.ticks % 8 == 0) {
                const s0snap::Column &q = snap.at(i, j), &o = snap.at(i + nx, j + ny);
                fprintf(stderr, "DBG t%d col %d %d n %d %d z %.2f..%.2f | q dry%d g %.2f s %.2f | o g %.2f s %.2f d %.2f %.2f\n", k.ticks, i - ti, j - kHalf, nx, ny, lo, hi,
                        !a, m.ground[(size_t)j * snap.nx + i], q.surfM, m.ground[(size_t)(j + ny) * snap.nx + i + nx], o.surfM, q.depthM, o.depthM);
            }
        }
    float solver = -1e9f, drawn = -1e9f;
    for (int j = kHalf + 14; j <= kHalf + 32; ++j)
        for (int i = ti - 1; i <= ti + 1; ++i) {
            const s0snap::Column& c = snap.at(i, j);
            if (c.depthM < s0surface::kMinDepthM) continue;
            solver = std::max(solver, c.surfM);
            const float cx = (i + 0.5f) * snap.cellM, cy = (j + 0.5f) * snap.cellM;
            for (const s0surface::Mesh::Tile& t : m.tiles)
                for (int v = t.first; v < t.first + t.top; ++v)
                    if (std::fabs(m.verts[v].x - cx) <= 0.5f * snap.cellM && std::fabs(m.verts[v].y - cy) <= 0.5f * snap.cellM)
                        drawn = std::max(drawn, m.verts[v].z);
        }
    if (solver - drawn > k.cut && drawn > -1e8f) { k.cut = solver - drawn; k.solver = solver; k.drawn = drawn; }
}

// (#6024 probe, tmp branch only) per frame: tick; per new tick: trench columns, the drawn profile, every bank face.
void Probe(int clip) {
    const s0spot::Spot& spot = *s0spot::Active();
    const s0snap::Snapshot& snap = spot.snapshot();
    static long long last = -1;
    const long long tick = spot.water().tickNo();
    const bool fresh = tick != last;
    last = tick;
    if (clip >= -30 && clip <= 500) fprintf(stderr, "PF %d %lld\n", clip, tick);
    if (!fresh) return;
    static fallstrands::Landed landed;
    const auto sheets = fallstrands::Build(snap, spot.inputs().groundUm, landed);
    const s0surface::Mesh m = s0surface::Build(snap, spot.inputs().groundUm, nullptr, &sheets);
    const int ti = kHalf + (int)std::floor(kTrenchX);
    const float cs = snap.cellM;
    const auto gr = [&](int i, int j) { return m.ground[(size_t)j * snap.nx + i]; };
    // every face between water and bank in the counted box, with the 3 x 3 columns round its water column
    for (const s0surface::Mesh::Tile& t : m.tiles)
        for (int v = t.first + t.top; v < t.first + t.top + t.walls * 6; v += 6) {
            float x = 0, y = 0, lo = 1e9f, hi = -1e9f;
            for (int e = 0; e < 6; ++e) {
                x += m.verts[v + e].x / 6; y += m.verts[v + e].y / 6;
                lo = std::min(lo, m.verts[v + e].z); hi = std::max(hi, m.verts[v + e].z);
            }
            const int nx = (int)m.verts[v].nx, ny = (int)m.verts[v].ny;
            const int i = (int)std::floor(x / cs - 0.5f * nx), j = (int)std::floor(y / cs - 0.5f * ny);
            if (std::abs(i - ti) > 4 || j < kHalf + 14 || j > kHalf + 36 || hi - lo < 0.02f) continue;
            const bool a = snap.at(i, j).depthM >= s0surface::kMinDepthM, b = snap.at(i + nx, j + ny).depthM >= s0surface::kMinDepthM;
            if (a == b) continue;
            fprintf(stderr, "PW %d %lld %d %d %d %d %d %.3f %.3f", clip, tick, i - ti, j - kHalf, nx, ny, a ? 1 : 0, lo, hi);
            for (int dj = -1; dj <= 1; ++dj)
                for (int di = -1; di <= 1; ++di) {
                    const s0snap::Column& c = snap.at(i + di, j + dj);
                    fprintf(stderr, " %.2f/%.2f/%.3f", gr(i + di, j + dj), c.surfM, c.depthM);
                }
            fprintf(stderr, "\n");
        }
    if (clip < -30 || clip > 500) return;
    for (int di = -3; di <= 3; ++di)
        for (int j = kHalf + 8; j <= kHalf + 38; ++j) {
            const s0snap::Column& c = snap.at(ti + di, j);
            fprintf(stderr, "PC %lld %d %d %.3f %.4f %.3f %.3f %.3f\n", tick, di, j - kHalf, gr(ti + di, j), c.surfM, c.depthM, c.velX, c.velY);
        }
    std::vector<int> near; // the tops by the trench
    for (const s0surface::Mesh::Tile& t : m.tiles)
        for (int k = t.first; k < t.first + t.top; k += 3)
            if (std::fabs(m.verts[k].x / cs - ti) < 4 && m.verts[k].y / cs > kHalf + 6 && m.verts[k].y / cs < kHalf + 40) near.push_back(k);
    // the drawn tops along three lines down the trench, every 0.1 m: height, speed and the agreement of the flow's direction
    for (int di = -1; di <= 1; ++di) {
        const float x = (ti + di + 0.5f) * cs;
        for (int n = 0; n <= 300; ++n) {
            const float y = (kHalf + 8 + 0.1f * n) * cs;
            float z = -999, speed = 0, agree = 0;
            for (const int k : near) {
                    const s0surface::Vertex &a = m.verts[k], &b = m.verts[k + 1], &c = m.verts[k + 2];
                    const float area = (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
                    if (std::fabs(area) < 1e-6f) continue;
                    const float wb = ((x - a.x) * (c.y - a.y) - (y - a.y) * (c.x - a.x)) / area;
                    const float wc = ((b.x - a.x) * (y - a.y) - (b.y - a.y) * (x - a.x)) / area;
                    if (!(wb >= -1e-4f && wc >= -1e-4f && wb + wc <= 1.0001f)) continue;
                    const float w[3] = { 1 - wb - wc, wb, wc };
                    const float h = w[0] * a.z + w[1] * b.z + w[2] * c.z;
                    if (h <= z) continue;
                    z = h;
                    float sp = 0, dx = 0, dy = 0, dz = 0;
                    const s0surface::Vertex* p[3] = { &a, &b, &c };
                    for (int e = 0; e < 3; ++e) {
                        const float s = std::sqrt(p[e]->velX * p[e]->velX + p[e]->velY * p[e]->velY + p[e]->velZ * p[e]->velZ);
                        sp += w[e] * std::min(s, 4.0f);
                        if (s > 0.01f) { dx += w[e] * p[e]->velX / s; dy += w[e] * p[e]->velY / s; dz += w[e] * p[e]->velZ / s; }
                    }
                    speed = sp;
                    agree = std::sqrt(dx * dx + dy * dy + dz * dz);
                }
            fprintf(stderr, "PD %lld %d %.1f %.4f %.3f %.3f\n", tick, di, 8 + 0.1f * n, z, speed, agree);
        }
    }
    // the squares at the end wall, whole
    static int dumped = 0;
    if ((clip >= 300 && dumped == 0) || (clip >= 390 && dumped == 1)) {
        ++dumped;
        for (const s0surface::Mesh::Tile& t : m.tiles)
            for (int k = t.first; k < t.first + t.top; k += 3) {
                const float x = (m.verts[k].x + m.verts[k + 1].x + m.verts[k + 2].x) / 3 / cs;
                const float y = (m.verts[k].y + m.verts[k + 1].y + m.verts[k + 2].y) / 3 / cs;
                const int i = (int)std::floor(x), j = (int)std::floor(y);
                if (std::abs(i - ti) > 4 || j < kHalf + 28 || j > kHalf + 37) continue;
                const s0snap::Column& c = snap.at(i, j);
                fprintf(stderr, "PT %d %d %d %.3f %.4f %.3f", dumped, i - ti, j - kHalf, gr(i, j), c.surfM, c.depthM);
                for (int e = 0; e < 3; ++e) {
                    const s0surface::Vertex& v = m.verts[k + e];
                    fprintf(stderr, " %.2f,%.2f,%.3f,%.3f", v.x / cs - ti, v.y / cs - kHalf, v.z, v.depth);
                }
                fprintf(stderr, "\n");
            }
    }
}

// One fixed camera; the recording is cued at S0 tick 6000: 90 frames, the dig, then the fill and the returning wave.
void ClipScenario(ScenarioDef& s, bool low) {
    auto st = std::make_shared<State>();
    auto frame = std::make_shared<int>(0);
    auto k = std::make_shared<Counts>();
    const float tx = kTrenchX;
    CommonSteps(s, st, { tx + 24.0f, 19.0f, 4.0f }, 16.0f, { tx, 19.0f, -1.0f }, { { tx, 19.0f, 0.0f }, { tx, kTrenchY1, 0.0f } });
    s.args.insert(s.args.end(), { "--window", "1280", "720" });
    const auto hold = [st](ScenarioCtx& c) { Hold(c, *st); };
    s.step("world idle", 200.0, [st, hold, low, tx, aimed = std::make_shared<bool>(false)](ScenarioCtx& c) {
        if (!*aimed) {
            *aimed = true;
            const float water = s0terrain::kLakeLevelM - 2.0f;
            if (low) { // from over the far end, looking south along the trench (no Aim: its line test sees the undug ground)
                float g = water;
                for (float y = 34.0f; y <= 40.0f; y += 1.0f) g = std::max(g, GroundM(*st, tx, y));
                st->look = { tx, 23.0f, water };
                st->eye = { tx, 40.0f, g + 4.0f };
                char t[120];
                snprintf(t, sizeof t, "low camera: eye alt %.1f, rim %.1f, water aim %.1f", st->eye.z, g, water);
                c.note(t);
            } else { // beside the trench's middle, looking west
                float rim = water;
                for (float y = kTrenchY0; y <= kTrenchY1; y += 1.0f) rim = std::max(rim, GroundM(*st, tx + 3.0f, y));
                const float el = std::clamp(atanf((rim - water + 1.0f) / 3.5f) * RAD2DEG, 45.0f, 65.0f);
                st->look = { tx, 25.0f, water };
                st->eye = { tx + 30.0f * cosf(el * DEG2RAD), 25.0f, water + 30.0f * sinf(el * DEG2RAD) };
            }
        }
        hold(c);
        c.waitingFor("an idle world");
        return c.t >= 3.0 && WorldIdle();
    });
    s.step("to S0 tick 6000, record", 300.0, [hold](ScenarioCtx& c) {
        hold(c);
        if (s0spot::Active()->water().tickNo() < 6000) {
            for (int n = 0; n < 4; ++n) s0spot::Frame(c.world, 0.05);
            return false;
        }
        
        return true;
    });
    s.step("before the dig", 30.0, [hold, frame](ScenarioCtx& c) {
        hold(c);
        return ++*frame >= 90;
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
        ++*frame;
        return true;
    });
    s.step("after the dig", 120.0, [hold, frame, k](ScenarioCtx& c) {
        hold(c);
        if (*frame == 180) c.cue(); // the front near the far end, then its rebound
        if (*frame >= 150 && *frame < 690) Count(*k);
        Probe(*frame - 180);
        return ++*frame >= 810;
    });
    s.step("the counts", 30.0, [hold, k](ScenarioCtx& c) {
        hold(c);
        char t[200];
        snprintf(t, sizeof t, "over %d ticks: %d faces between water and bank; worst crest cut %.2f m (%.2f drawn as %.2f)", k->ticks,
                 k->faces, k->cut, k->solver, k->drawn);
        c.note(t);
        c.metric("faces between water and bank", k->faces, "faces", true);
        c.metric("worst crest cut", k->cut, "m", true);
        c.check("the S0 spot's surface was drawn", gSpotDraws > 500, std::to_string(gSpotDraws));
        return true;
    });
    LastStep(s, st);
}

} // namespace

SCENARIO("world/s0-user-trench") { ClipScenario(s, false); }
SCENARIO("world/s0-user-trench-low") { ClipScenario(s, true); }
