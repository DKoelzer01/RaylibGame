// water/shore-dig (#1590, #1091): pits dug in the beach a few metres from the sea, as a player digs them with a shovel. The
// playtests showed jagged shards of water surface hanging in the air around such holes. The nearest shore to the start (as
// water/beach finds it); three pits 0.5, 3 and 6 m inland of the waterline, each dug down past the sea level; the camera
// 3.5 m over the beach 8 m inland, looking down at them.
#include "scenario.h"
#include "fluid.h"
#include "voxel.h"
#include "waterfield.h"
#include "world.h"
#include "player.h"
#include "s0_settle.h"
#include "s0_water_helper.h"
#include "worldtypes.h"
#include <raymath.h>
#include <cmath>
#include <cstdlib>
#include <string>
#include <vector>

namespace {
struct State { bool found = false; Vector3 up{}, out{}, along{}; } S;
Vector3 At(ScenarioCtx& c, Vector3 dir, float h) { return Vector3Scale(dir, c.field->radius + h); }
// A point on the beach: u metres inland of the waterline (negative: out to sea), v along it.
Vector3 Beach(ScenarioCtx& c, float u, float v) {
    return Vector3Normalize(Vector3Add(Vector3Scale(S.up, c.field->radius), Vector3Add(Vector3Scale(S.out, -u), Vector3Scale(S.along, v))));
}
}

SCENARIO("water/shore-dig") {
    s.tags = { "water", "visual" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.timeout = 180.0;

    s.step("settle", 60.0, [](ScenarioCtx& c) { c.waitingFor("2 s of play and an idle world"); return c.T >= 2.0 && WorldIdle(); });
    s.step("find the nearest shore", 1.0, [](ScenarioCtx& c) {
        const Vector3 home = c.field->findSpawnDir(c.body->seed);
        const Vector3 ax = Vector3Normalize(Vector3CrossProduct(home, { 0, 1, 0 })), ay = Vector3CrossProduct(ax, home);
        const float R = c.field->radius;
        float best = 1e30f;
        for (int k = 0; k < 16; ++k) {
            const float a = 6.2831853f * k / 16.0f;
            const Vector3 dirT = Vector3Add(Vector3Scale(ax, cosf(a)), Vector3Scale(ay, sinf(a)));
            Vector3 prev = home;
            for (float d = 2.0f; d < 4000.0f && d < best; d += 2.0f) {
                const Vector3 dd = Vector3Normalize(Vector3Add(Vector3Scale(home, R), Vector3Scale(dirT, d)));
                if (c.field->elevation(dd) < 0.0f) { // the waterline: the first ground under the sea level
                    best = d; S.found = true; S.up = dd;
                    S.out = Vector3Normalize(Vector3Subtract(Vector3Scale(dd, R), Vector3Scale(prev, R)));
                    S.along = Vector3Normalize(Vector3CrossProduct(dd, S.out));
                    break;
                }
                prev = dd;
            }
        }
        if (!c.check("a sea shore within 4 km of the start", S.found)) { c.fail("no shore"); return true; }
        c.metric("nearest shore from the start (m)", best, "m");
        for (float u : { 2.0f, 4.0f, 6.0f }) c.note(TextFormat("beach %.0f m inland: ground %.2f m", u, c.field->elevation(Beach(c, u, 0.0f))));
        return true;
    });
    auto view = [](ScenarioCtx& c) {
        const Vector3 eyeDir = Beach(c, 8.0f, -5.0f), target = Beach(c, 1.5f, 0.0f);
        c.camera(At(c, eyeDir, std::max(0.0f, c.field->elevation(eyeDir)) + 3.5f), At(c, target, 0.0f), S.up);
    };
    s.step("the shore before", 30.0, [view](ScenarioCtx& c) {
        view(c);
        c.waitingFor("the shore built (an idle world), then 2 s");
        return c.t > 2.0 && WorldIdle();
    });
    s.step("dig three pits", 1.0, [view](ScenarioCtx& c) {
        view(c);
        // A shovel's carve: 1.2 m spheres, each pit three strokes deep from the ground down.
        std::vector<TerrainEdit> cut;
        for (float u : { 0.5f, 3.0f, 6.0f }) {
            const Vector3 d = Beach(c, u, 0.0f);
            const float g = c.field->elevation(d);
            for (int k = 0; k < 3; ++k) cut.push_back({ At(c, d, g - 0.6f - 0.6f * k), 1.2f, -1.0f, true });
        }
        ApplyTerrainEdits(*c.body, cut.data(), cut.size(), EditCause::Test);
        c.cue();
        return true;
    });
    s.step("watch the pits", 25.0, [view](ScenarioCtx& c) {
        view(c);
        c.waitingFor("20 s of water");
        if (c.t < 20.0) return false;
        const Fluid::Stats st = Fluid::GetStats();
        c.note(TextFormat("after 20 s: %d sites, %d bricks (%d awake), %.1f m^3", st.sites, st.bricks, st.activeBricks, st.volume));
        // Who draws the waterline (#1590): per point along it, whether a published simulation column covers it (S: the
        // simulation's rules, G: the generated water's), and the cells 0.1 m under and over the sea level.
        if (getenv("SHOREDBG")) {
            const WaterField::SnapshotPtr snap = WaterField::Current();
            for (float u : { -1.0f, 0.0f, 1.0f, 2.0f }) {
                std::string row;
                for (float v = -8.0f; v <= 8.0f; v += 1.0f) {
                    const Vector3 d = Beach(c, u, v), p = At(c, d, 0.0f);
                    WaterField::ChunkSampler cs(snap.get(), c.body->id, Vector3SubtractValue(p, 1.0f), Vector3AddValue(p, 1.0f));
                    row += cs.covered(p) ? 'S' : 'G';
                }
                c.note(TextFormat("waterline %+.0f m inland: %s", u, row.c_str()));
            }
            for (float v = -8.0f; v <= 8.0f; v += 2.0f) {
                const Vector3 d = Beach(c, 0.0f, v);
                c.note(TextFormat("at the waterline, %+.0f m along: ground %.2f m; -0.1 m: %s; +0.1 m: %s", v, c.field->elevation(d),
                                  Fluid::DebugCell(*c.body, At(c, d, -0.1f)).c_str(), Fluid::DebugCell(*c.body, At(c, d, 0.1f)).c_str()));
            }
            // The cells round each pit, column by column and top to bottom (#1590): shows which cells hold fill (and with what
            // flags) next to the dug holes, where the stray surface shards hang.
            for (float u : { 0.5f, 3.0f, 6.0f }) {
                for (float du = -1.5f; du <= 1.51f; du += 0.5f) {
                    const Vector3 col = Beach(c, u + du, 0.0f);
                    std::string row;
                    for (float h = 1.0f; h >= -2.51f; h -= 0.25f) {
                        const std::string cell = Fluid::DebugCell(*c.body, At(c, col, h));
                        int fill = 0; char flags[64] = "";
                        if (sscanf(cell.c_str(), "fill %d flags %63s", &fill, flags) == 2) row += TextFormat("%d/%s ", fill, flags);
                        else row += "- ";
                    }
                    c.note(TextFormat("pit %.1f col %+.1f: %s ground %.2f", u, du, row.c_str(), c.field->elevation(col)));
                }
            }
        }
        c.keepCapture("the look of the dug shore (#1590)");
        return true;
    });
}

// water/shore-dig-s0 (#5854): under "S0 only", one channel dug from a lake's shore into dry ground, its floor 1 m under the
// lake's level. The lake must run into it: the far end, dry and answered before the dig, is wet afterwards, over 0.5 m
// deep, and its surface within 0.10 m of the lake's. The lake is read 4 m off the shore, the far end 10 m inland.
// water/shore-dig-sea-s0: the same from the sea's shore (ground under the sea level with no river, lake or pond source); the
// far end also stands within 0.10 m of the sea level. In its notes and metrics "lake" is the sea.
namespace {
constexpr float kLakeU = -4.0f, kFarU = 10.0f; // m inland of the shore
constexpr float kFloorUnderM = 1.0f;           // the channel's floor under the lake's level
constexpr float kCarveM = 1.5f;                // the carving spheres' radius
constexpr float kMinDepthM = 0.5f, kLevelTolM = 0.10f;

struct LakeState {
    Vector3 shore{}, out{}, along{};
    float level = 0;                                // the generated lake's, m over the sea
    bool sea = false;                               // the sea's shore, not a lake's
    s0settle::Still still;
    float farSurfBefore = 0;
} L;

Vector3 LakeDir(const PlanetField& f, float u, float v) { // u m inland of the shore, v m along it
    return Vector3Normalize(Vector3Add(Vector3Scale(L.shore, f.radius), Vector3Add(Vector3Scale(L.out, u), Vector3Scale(L.along, v))));
}

struct Spot { s0water::WetAnswer wet = s0water::WetAnswer::Unanswered; float depth = NAN, surf = NAN, bed = NAN; };

// S0 at u m inland, h m over the sea; surf and bed are m over the sea, NaN where there is none.
Spot ReadAt(ScenarioCtx& c, float u, float h) {
    Spot r;
    const Vector3 p = Vector3Scale(LakeDir(*c.field, u, 0.0f), c.field->radius + h);
    s0spot::Sample s;
    if (!s0world::Query(*c.body, p, s)) return r;
    r.wet = s.underwater ? s0water::WetAnswer::Wet : s0water::WetAnswer::Dry;
    r.bed = h + (s.bedM - s.heightM);
    r.depth = 0.0f;
    if (!std::isnan(s.surfM)) { r.surf = h + (s.surfM - s.heightM); r.depth = s.surfM - s.bedM; }
    return r;
}

const char* Name(s0water::WetAnswer a) {
    return a == s0water::WetAnswer::Wet ? "wet" : a == s0water::WetAnswer::Dry ? "dry" : "UNANSWERED";
}

// Whether the lake at the sample point has no open side: a flood from it over the ground under L.level, on a 2 m grid out
// to 500 m each way, finds no ground at least 2 m under L.level outside the lake's own generated water. S0 drains a
// sheet that meets unfilled lower ground. Shallower leaks are flooded through but do not count. The 2 m is fitted to two
// samples only: seed 42's good shore (leaks 0.06-1.08 m under the level) and seed 1234's real leak (9-11 m under it).
bool LakeHoldsItsWater(const PlanetField& f) {
    constexpr int N = 250, W = 2 * N + 1;
    constexpr float kGridM = 2.0f;
    std::vector<char> seen(W * W, 0);
    std::vector<std::pair<int, int>> q{ { (int)(kLakeU / kGridM), 0 } };
    seen[(size_t)N * W + q[0].first + N] = 1;
    for (size_t h = 0; h < q.size(); ++h) {
        const int i = q[h].first, j = q[h].second;
        const Vector3 d = LakeDir(f, i * kGridM, j * kGridM);
        if (f.elevation(d) >= L.level) continue;
        const PlanetField::WaterSource ws = f.waterSourceAt(d);
        if ((ws.kind != 2 || std::fabs(ws.level - L.level) >= 0.05f) && f.elevation(d) <= L.level - 2.0f) return false;
        if (std::abs(i) == N || std::abs(j) == N) continue;
        const int ni[4] = { i + 1, i - 1, i, i }, nj[4] = { j, j, j + 1, j - 1 };
        for (int n = 0; n < 4; ++n) {
            char& s = seen[(size_t)(nj[n] + N) * W + ni[n] + N];
            if (!s) { s = 1; q.push_back({ ni[n], nj[n] }); }
        }
    }
    return true;
}

// The first lake shore outward from `home` with gentle dry ground behind it: the lake at least 0.5 m deep at kLakeU, the
// ground from 1 m to kFarU inland 0.2 to 2.5 m over the lake's level (also 2 m to each side), and no open side.
bool FindLakeShore(const PlanetField& f, Vector3 home, float& away) {
    const float R = f.radius;
    const Vector3 ax = Vector3Normalize(Vector3CrossProduct(home, { 0, 1, 0 })), ay = Vector3CrossProduct(ax, home);
    for (float d = 16.0f; d <= 8000.0f; d += 16.0f) {
        const int n = std::max(8, (int)(2.0f * PI * d / 16.0f));
        for (int k = 0; k < n; ++k) {
            const float a = 2.0f * PI * (float)k / (float)n;
            const Vector3 p = Vector3Normalize(Vector3Add(Vector3Scale(home, R),
                Vector3Add(Vector3Scale(ax, d * cosf(a)), Vector3Scale(ay, d * sinf(a)))));
            const PlanetField::WaterSource ws = f.waterSourceAt(p);
            const float level = L.sea ? 0.0f : ws.level;
            if (ws.kind != (L.sea ? 0 : 2) || f.elevation(p) > level - 0.5f) continue;
            const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(p, { 0, 1, 0 })), t2 = Vector3CrossProduct(t1, p);
            for (int h = 0; h < 16; ++h) {
                const float b = 2.0f * PI * (float)h / 16.0f;
                const Vector3 heading = Vector3Add(Vector3Scale(t1, cosf(b)), Vector3Scale(t2, sinf(b)));
                for (float m = 1.0f; m <= 80.0f; m += 1.0f) {
                    const Vector3 q = Vector3Normalize(Vector3Add(Vector3Scale(p, R), Vector3Scale(heading, m)));
                    if (f.elevation(q) < level) continue;
                    L.shore = q;
                    L.level = level;
                    L.out = Vector3Normalize(Vector3Subtract(heading, Vector3Scale(q, Vector3DotProduct(heading, q))));
                    L.along = Vector3Normalize(Vector3CrossProduct(q, L.out));
                    const Vector3 off = LakeDir(f, kLakeU, 0.0f);
                    const PlanetField::WaterSource lake = f.waterSourceAt(off);
                    bool good = (L.sea ? lake.kind == 0 : lake.kind == 2 && std::fabs(lake.level - L.level) < 0.01f) &&
                                f.elevation(off) < L.level - 0.5f;
                    for (float u = 1.0f; u <= kFarU && good; u += 1.0f)
                        for (float v = -2.0f; v <= 2.0f && good; v += 2.0f) {
                            const float g = f.elevation(LakeDir(f, u, v));
                            good = g > L.level + 0.2f && g < L.level + 2.5f;
                        }
                    // The sea has no open side: all ground under its level is sea.
                    if (good && f.waterSourceAt(LakeDir(f, kFarU, 0.0f)).kind != 1 && (L.sea || LakeHoldsItsWater(f))) { away = d; return true; }
                    break;
                }
            }
        }
    }
    return false;
}

// The sea off the shore, read from 0.2 m over the sea level: where it stands, when it is not at that level.
void NoteSea(ScenarioCtx& c, const char* when) {
    for (float u : { -4.0f, -10.0f, -20.0f, -40.0f }) {
        const Spot p = ReadAt(c, u, 0.2f);
        c.note(TextFormat("sea %s, %+.0f m inland: %s, ground %.3f m, bed %.3f m, surface %.3f m", when, u,
                          p.wet == s0water::WetAnswer::Unanswered ? "UNANSWERED" : "answered", c.field->elevation(LakeDir(*c.field, u, 0.0f)),
                          p.bed, p.surf));
    }
}

void LakeView(ScenarioCtx& c) {
    const Vector3 eye = LakeDir(*c.field, 12.0f, -7.0f), at = LakeDir(*c.field, 3.0f, 0.0f);
    c.camera(Vector3Scale(eye, c.field->radius + std::max(L.level, c.field->elevation(eye)) + 5.0f),
             Vector3Scale(at, c.field->radius + L.level), L.shore);
}

void ShoreDigS0(ScenarioDef& s, bool sea) {
    s.tags = { "water", "visual", "slow" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_WATER_S0_ONLY", "1" } };
    s.timeout = 1500.0; // (#5854) the settle waits on water ticks

    s.step("find a shore and stand by it", 180.0, [sea](ScenarioCtx& c) {
        c.waitingForWall("2 s of play and an idle world");
        if (c.T < 2.0 || !WorldIdle()) return false;
        L = LakeState{};
        L.sea = sea;
        c.check("S0 only is on", s0world::Only() && s0world::Enabled());
        float away = 0;
        if (!c.check(sea ? "a sea shore with gentle dry ground within 8 km of the start" : "a lake shore with gentle dry ground within 8 km of the start",
                     FindLakeShore(*c.field, c.field->findSpawnDir(c.body->seed), away))) { c.fail("no shore"); return true; }
        c.metric(sea ? "sea shore from the start (m)" : "lake shore from the start (m)", away, "m", false);
        const Vector3 d = L.shore;
        c.note(TextFormat("shore dir %.6f %.6f %.6f, generated lake level %.3f m", d.x, d.y, d.z, L.level));
        for (float u = kLakeU; u <= kFarU; u += 2.0f)
            c.note(TextFormat("before the dig, %+.0f m inland: ground %.3f m", u, c.field->elevation(LakeDir(*c.field, u, 0.0f))));
        const Vector3 stand = LakeDir(*c.field, kFarU, 6.0f);
        player.placeAt(c.world, *c.body, c.body->toWorld(Vector3Scale(stand, c.field->radius + c.field->elevation(stand) + 2.0f)));
        player.flyMode = true;
        return true;
    });
    for (int view = 0; view < 2; ++view) // DIAG pictures: the sea out to and past the window's edge
        s.step(view ? "diag aerial" : "diag seaward", 200.0, [view](ScenarioCtx& c) {
            const Vector3 eye = LakeDir(*c.field, view ? 60.0f : 10.0f, 0.0f), at = LakeDir(*c.field, view ? -120.0f : -170.0f, 0.0f);
            c.camera(Vector3Scale(eye, c.field->radius + (view ? 300.0f : 35.0f)), Vector3Scale(at, c.field->radius), L.shore);
            if (c.t < 30.0 || !WorldIdle()) return false;
            c.shot(view ? "aerial" : "seaward", 100.0);
            return true;
        });
    s.step("the S0 window holds the lake and the dry ground", 300.0, [](ScenarioCtx& c) {
        LakeView(c);
        c.waitingForWall("an idle world, the lake wet and the far end answered");
        if (c.t < 8.0 || !WorldIdle()) return false;
        const s0world::World* w = s0world::Active();
        if (!w || !w->view().now || w->view().now->tick < 40) return false;
        const float farH = c.field->elevation(LakeDir(*c.field, kFarU, 0.0f)) + 0.1f;
        const Spot lake = ReadAt(c, kLakeU, L.level - 0.3f), far = ReadAt(c, kFarU, farH);
        static double diagAt = 0; // DIAG
        if (c.t > diagAt + 20.0 || c.t < diagAt) {
            diagAt = c.t;
            c.note(TextFormat("DIAG %.0f s: sea %s ground %.3f bed %.3f surf %.3f; far %s bed %.3f surf %.3f depth %.4f", c.t, Name(lake.wet),
                              c.field->elevation(LakeDir(*c.field, kLakeU, 0.0f)), lake.bed, lake.surf, Name(far.wet), far.bed, far.surf, far.depth));
        }
        if (lake.wet != s0water::WetAnswer::Wet || far.wet == s0water::WetAnswer::Unanswered) return false;
        c.check("S0 owns this planet", s0world::Owns(*c.body));
        if (L.sea) NoteSea(c, "before the dig");
        c.note(TextFormat("before the dig: lake %s, surface %.3f m, depth %.3f m; far end %s, bed %.3f m, depth %.4f m",
                          Name(lake.wet), lake.surf, lake.depth, Name(far.wet), far.bed, far.depth));
        c.check("the far end is dry before the dig (answered)", far.wet == s0water::WetAnswer::Dry && far.depth < 0.01f,
                TextFormat("%s, depth %.4f m", Name(far.wet), far.depth));
        return true;
    });
    s.step("dig one channel from the lake inland", 1.0, [](ScenarioCtx& c) {
        LakeView(c);
        const float floor = L.level - kFloorUnderM;
        std::vector<TerrainEdit> cut;
        for (float u = kLakeU; u <= kFarU; u += 1.0f) {
            const Vector3 d = LakeDir(*c.field, u, 0.0f);
            const float g = c.field->elevation(d);
            float h = floor + kCarveM;
            do { cut.push_back({ Vector3Scale(d, c.field->radius + h), kCarveM, -1.0f, true }); h += 1.0f; } while (h - kCarveM < g);
        }
        ApplyTerrainEdits(*c.body, cut.data(), cut.size(), EditCause::Test);
        c.note(TextFormat("channel: %d carves of %.1f m, floor %.3f m", (int)cut.size(), kCarveM, floor));
        c.cue();
        return true;
    });
    s.step("the lake runs into the channel", 900.0, [](ScenarioCtx& c) {
        LakeView(c);
        const Vector3 farPoint = Vector3Scale(LakeDir(*c.field, kFarU, 0.0f), c.field->radius + L.level - kFloorUnderM + 0.25f);
        if (!L.still(c, *c.body, farPoint, kMinDepthM)) return false;
        for (float u = kLakeU; u <= kFarU; u += 2.0f) {
            const Spot p = ReadAt(c, u, L.level - kFloorUnderM + 0.25f);
            c.note(TextFormat("after, %+.0f m inland: %s, bed %.3f m, surface %.3f m, depth %.3f m", u, Name(p.wet), p.bed, p.surf, p.depth));
        }
        const Spot lake = ReadAt(c, kLakeU, L.level - 0.3f), far = ReadAt(c, kFarU, L.level - kFloorUnderM + 0.25f);
        if (!c.check("the lake and the far end answer", lake.wet != s0water::WetAnswer::Unanswered && far.wet != s0water::WetAnswer::Unanswered,
                     TextFormat("lake %s, far end %s", Name(lake.wet), Name(far.wet)))) return true;
        c.metric("wait after the dig (s)", c.t, "s", false);
        c.metric("far end depth (m)", far.depth, "m", false);
        c.metric("far end surface (m over the sea)", far.surf, "m", false);
        c.metric("lake surface (m over the sea)", lake.surf, "m", false);
        c.metric("far end minus lake surface (m)", far.surf - lake.surf, "m", false);
        if (L.sea) NoteSea(c, "at the end");
        c.check("the far end is wet after the dig",far.wet == s0water::WetAnswer::Wet, Name(far.wet));
        c.gt("the far end is over 0.5 m deep", far.depth, kMinDepthM);
        c.check("the far end's surface is within 0.10 m of the lake's", std::fabs(far.surf - lake.surf) < kLevelTolM,
                TextFormat("far %.3f m, lake %.3f m", far.surf, lake.surf));
        if (L.sea)
            c.check("the far end's surface is within 0.10 m of the sea level", std::fabs(far.surf - L.level) < kLevelTolM,
                    TextFormat("far %.3f m", far.surf));
        c.keepCapture("the channel from the lake (#5854)");
        return true;
    });
}
}

SCENARIO("water/shore-dig-s0") { ShoreDigS0(s, false); }
SCENARIO("water/shore-dig-sea-s0") { ShoreDigS0(s, true); }
