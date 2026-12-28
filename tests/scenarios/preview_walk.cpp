// preview/walk and preview/reader (#2516): the baked preview world (--baked-preview <file>, src/engine/bakedpreview.h).
// walk: run as `game --baked-preview <stacksim --export file> [--preview-at <place>] --scenario preview/walk`: checks that
// the game started at that place, visits the file's places, takes a
// picture at each (RAYLIBGAME_SLIDE_SHOTS=<folder>), checks that the player walks the passage from end to end and that
// no terrain generator of the game was called. Without a file it reports SKIP.
// reader: a made-up file (a slope, one cavity, one tube): the same ground twice, air where the records say, no generator,
// and no log line from releasing the file.
#include "scenario.h"
#include "bakedpreview.h"
#include "inventory.h"
#include "trees.h"
#include "player.h"
#include "utils/logger.h"
#include "playerinput.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstring>
#include <memory>
#include <cstdio>
#include <string>
#include <vector>

namespace {
// Is the point in the air, as the game's own density says?
bool Air(const PlanetField& f, double x, double y, double z) {
    const Vector3 p = Vector3Scale(f.preview->toDir(x, y, f.radius), f.radius + (float)z);
    return f.baseDensityLod(p, 1.0f) < ISO_LEVEL;
}

constexpr uint64_t kWalk = 1ull << (int)Act::Forward, kHop = 1ull << (int)Act::Jump;

Vector3 Local(const PlanetField& f, double x, double y, double z) { return Vector3Scale(f.preview->toDir(x, y, f.radius), f.radius + (float)z); }

// The player on foot at a place of the file (the game's own first-person view: eye height, upright).
void Stand(ScenarioCtx& c, double x, double y, double z) {
    player.flyMode = false;
    player.placeAt(c.world, *c.body, c.body->toWorld(Local(*c.field, x, y, z)));
}
void LookAt(ScenarioCtx& c, double x, double y, double z) {
    const Vector3 eye = Vector3Add(c.body->toLocalD(player.position).toFloat(), Vector3Scale(Vector3Normalize(c.body->toLocalD(player.position).toFloat()), player.eyeHeight));
    player.forward = c.body->dirToWorld(Vector3Normalize(Vector3Subtract(Local(*c.field, x, y, z), eye)));
}
// The player's feet in the file's metres.
void Feet(ScenarioCtx& c, double& x, double& y, double& z) {
    const Vector3 p = c.body->toLocalD(player.position).toFloat();
    c.field->preview->toStack(Vector3Normalize(p), c.field->radius, x, y);
    z = Vector3Length(p) - c.field->radius;
}
struct Walked { size_t at = 0; double best = 1e18, bestT = 0, start = 0, far = 0; int stuck = 0, hops = 0; std::string where, farAt; };
Walked walked;
// RAYLIBGAME_PREVIEW_PART=walk: the two walks and no pictures (runs without a card); =shots: the pictures and no walks.
// RAYLIBGAME_WALK_FROM / _TO: only that stretch of the route (route point numbers), so a long route runs in several runs;
// with _FROM set the passage walk is left out.
size_t EnvPoint(const char* name, size_t otherwise) { const char* v = getenv(name); return v ? (size_t)atol(v) : otherwise; }
// RAYLIBGAME_PREVIEW_LOOKS=",fall,w072,": only those pictures (names between commas).
bool Wanted(const char* name) { const char* v = getenv("RAYLIBGAME_PREVIEW_LOOKS"); return !v || strstr(v, ("," + std::string(name) + ",").c_str()); }
bool RunsWithout(const char* skipped) { const char* v = getenv("RAYLIBGAME_PREVIEW_PART"); return !v || strcmp(v, skipped) != 0; }

// Frame times at a place, once the picture is taken: 300 frames, median and 95th percentile.
struct Timing { bool on = false; int frames = 0; double last = 0; std::vector<double> ms; };
Timing timing;

bool WriteSynthetic(const std::string& path) {
    FILE* out = fopen(path.c_str(), "wb");
    if (!out) return false;
    auto put = [&](const void* p, size_t n) { fwrite(p, 1, n, out); };
    bakedfile::Header h;
    h.seqSteps = 1; h.seqTall = 1; h.grids = 1; h.gaps = 9; h.segments = 1; h.points = 0;
    // the tube: 2.5 m round the axis at x -20 .. 60, y 0, floor at 100 m
    std::vector<bakedfile::Brick> bricks;
    for (int bz = 24; bz <= 27; ++bz)
        for (int by = -2; by <= 1; ++by)
            for (int bx = -6; bx <= 15; ++bx) {
                bakedfile::Brick b{ bx, by, bz, {}, {} };
                for (int k = 0; k < 512; ++k) {
                    const double x = (bx * 8 + (k & 7)) * 0.5, y = (by * 8 + ((k >> 3) & 7)) * 0.5, z = (bz * 8 + (k >> 6)) * 0.5;
                    const double along = std::max({ 0.0, -20 - x, x - 60 });
                    const double in = std::min(2.5 - std::sqrt(along * along + y * y + (z - 101.5) * (z - 101.5)), z - 100.0);
                    b.air[k] = (int8_t)std::clamp((int)std::lround(in * 16), -127, 127);
                    b.solid[k] = -127;
                }
                bricks.push_back(b);
            }
    h.bricks = (int32_t)bricks.size();
    put(&h, sizeof h);
    const uint8_t bed = 3;
    put(&bed, 1);
    const bakedfile::Grid g{ -200, -200, 4, 101, 101 };
    put(&g, sizeof g);
    const size_t n = 101 * 101;
    std::vector<int32_t> height(n), level(n, bakedfile::kNoLevel), off(n, 0);
    for (size_t k = 0; k < n; ++k) if (k % 101 <= 16) level[k] = 76000; // still water over the low west end
    std::vector<uint8_t> seq(n, 0);
    std::vector<int8_t> massive(n, bakedfile::kLayered);
    for (size_t k = 0; k < n; ++k) height[k] = 60000 + (int32_t)(k % 101) * 1000; // rises 1 m in 4 to the east
    put(height.data(), n * 4); put(level.data(), n * 4); put(off.data(), n * 4); put(seq.data(), n); put(massive.data(), n);
    for (int j = 24; j <= 26; ++j)
        for (int i = 74; i <= 76; ++i) { const bakedfile::Gap gap{ i, j, 125000, 129000 }; put(&gap, sizeof gap); } // 100 east, 100 south
    const bakedfile::Segment tube{ -20, 0, 100, 60, 0, 100, 2.5f }; // into the slope at 100 m
    put(&tube, sizeof tube);
    put(bricks.data(), bricks.size() * sizeof(bakedfile::Brick));
    fclose(out);
    return true;
}
}

SCENARIO("preview/reader") {
    s.tags = { "preview", "world" };
    s.world = ScenarioWorld::Sandbox;
    s.step("read", 60.0, [](ScenarioCtx& c) {
        const std::string path = Scenario_RunDir() + "/synthetic.rgbp";
        if (!c.check("synthetic file written", WriteSynthetic(path))) return true;
        std::string error;
        uint64_t hash[2] = {};
        const int lines = Log_LinesIn("Preview");
        for (int k = 0; k < 2; ++k) {
            auto baked = BakedPreview::Load(path, error);
            if (!c.check("loaded", baked != nullptr, error)) return true;
            PlanetField f(42u, 8000.0f, false);
            f.setPreview(baked);
            hash[k] = f.previewGroundHash();
            if (k) continue;
            c.near("ground at the middle (m)", f.elevation(baked->toDir(0, 0, f.radius)), 110.0, 0.5);
            c.check("air in the tube", Air(f, 20, 0, 101.0) && Air(f, 50, 0, 101.5));
            c.check("rock under and over the tube", !Air(f, 20, 0, 98.5) && !Air(f, 50, 0, 107.0));
            c.check("air in the cavity, rock over it", Air(f, 100, -100, 127.0) && !Air(f, 100, -100, 132.0));
            c.eq("layered rock is the bed table's", (double)(int)f.rockTypeAt(Vector3Scale(baked->toDir(0, 0, f.radius), f.radius + 90.0f)), 3.0);
            c.check("no river network", f.rivers() == nullptr);
            // 1.8 m under the ground of the water's bed (below the bed's skin): clay in the game, pebbles in the preview
            const Vector3 bed = baked->toDir(-152, 0, f.radius), under = Vector3Scale(bed, f.radius + f.elevation(bed) - 1.8f);
            c.eq("the water bed is pebbles, not clay", (double)(int)f.materialLod(under, f.baseDensityLod(under, 1.0f), 0.0f, bed), (double)(int)VoxelMaterial::Pebbles);
            c.eq("terrain generator calls", (double)baked->generatorCallCount(), 0.0);
        }
        c.check("the same file twice, the same ground", hash[0] == hash[1] && hash[0] != 0);
        // The map's view holds the preview's field in a static, so the file can be released at exit after the logger's
        // statics are gone: logging from the release was a segfault at game exit.
        c.eq("releasing the file writes no log line", (double)(Log_LinesIn("Preview") - lines), 0.0);
        return true;
    });
}

SCENARIO("preview/walk") {
    s.tags = { "preview", "local" }; // needs an export file
    s.world = ScenarioWorld::Planet;
    s.args = { "--day", "--no-hud" };
    s.timeout = 2400.0;
    s.needsRender = true;

    s.step("settle", 300.0, [](ScenarioCtx& c) {
        if (!c.field->preview) { c.skip("no --baked-preview file: nothing was walked"); return true; }
        c.waitingFor("2 s of play and an idle world");
        if (c.T < 2.0 || !WorldIdle()) return false;
        const bakedfile::Point* p = c.field->preview->point(gBakedPreviewAt.c_str());
        if (!c.check("the file has the start place", p != nullptr, gBakedPreviewAt)) return true;
        double x, y, z; Feet(c, x, y, z);
        char line[128]; snprintf(line, sizeof line, "started %.1f m beside and %+.1f m over %s", std::hypot(x - p->x, y - p->y), z - p->z, p->name);
        c.note(line);
        c.check("a new game starts at the named place", std::hypot(x - p->x, y - p->y) < 3.0 && std::abs(z - p->z) < 2.0, line);
        c.check("a torch in the off hand", inventory.offHand().id == "torch");
        return true;
    });
    s.step("the passage", 30.0, [](ScenarioCtx& c) {
        if (!c.field->preview) return true;
        const PlanetField& f = *c.field;
        std::string error;
        const auto again = BakedPreview::Load(gBakedPreviewPath, error);
        PlanetField second(f.terrainSeed(), f.radius, false);
        second.setPreview(again);
        const uint64_t a = f.previewGroundHash(), b = second.previewGroundHash();
        char line[96];
        snprintf(line, sizeof line, "preview ground hash %016llx, second load %016llx", (unsigned long long)a, (unsigned long long)b);
        c.note(line);
        c.check("the same file twice, the same ground", a == b && a != 0);
        // 2 x 2 m probes along the passage's segments: reported, not checked. The blocked ones are mostly floor rubble,
        // which the player's physics steps over; whether the passage can be passed is the walk below.
        std::vector<bakedfile::Segment> segs = f.preview->passage();
        int probes = 0, blocked = 0, atFloor = 0; double length = 0;
        for (size_t i = 0; i < segs.size(); ++i) {
            const bakedfile::Segment& s = segs[i];
            const double dx = s.bx - s.ax, dy = s.by - s.ay, len = std::max(0.01, std::hypot(dx, dy)), nx = -dy / len, ny = dx / len;
            length += len;
            for (double t = 0.25; t < 1.0; t += 0.5)
                for (double side : { -0.7, 0.0, 0.7 })
                    for (double up : { 0.5, 1.2, 2.0 }) {
                        ++probes;
                        if (Air(f, s.ax + dx * t + nx * side, s.ay + dy * t + ny * side, s.az + (s.bz - s.az) * t + up)) continue;
                        ++blocked;
                        atFloor += up < 1.0;
                    }
        }
        c.metric("passage length (m)", length, "m");
        c.note("passage probes blocked in the rubble (0.5 m over the floor): " + std::to_string(atFloor) + " of " + std::to_string(blocked));
        c.metric("passage probes blocked, of " + std::to_string(probes), blocked, "");
        return true;
    });
    // Walked with the player's own physics: from the entrance's outside to the spring end, W held, steering at the route's
    // next node; a jump after 2 s without getting nearer, and after 6 s the place is counted and skipped.
    s.step("stand before the mouth", 120.0, [](ScenarioCtx& c) {
        if (getenv("RAYLIBGAME_WALK_FROM")) return true;
        if (!RunsWithout("shots")) return true;
        if (!c.field->preview) return true;
        const bakedfile::Point* p = c.field->preview->point("mouth"); // 5 m outside the opening
        if (!p) { c.check("the file has a mouth", false); return true; }
        if (c.t < 0.05) Stand(c, p->x, p->y, p->z + 0.5);
        static int frames = 0; // (steps don't run behind a loading screen: count the frames seen since the teleport)
        if (c.t < 0.05) frames = 0;
        if (++frames < 90 || !player.grounded || !WorldIdle()) return false;
        const auto& route = c.field->preview->passage();
        walked = Walked{};
        double x, y, z; Feet(c, x, y, z);
        double nearest = 1e18; // the first node ahead: the one after the nearest
        for (size_t i = 0; i < route.size(); ++i) {
            const double d = std::hypot(route[i].bx - x, route[i].by - y);
            if (d < nearest) { nearest = d; walked.at = i; }
        }
        walked.start = c.T;
        gScenarioInput = true;
        return true;
    });
    s.step("walk to the spring", 400.0, [](ScenarioCtx& c) {
        if (getenv("RAYLIBGAME_WALK_FROM")) return true;
        if (!RunsWithout("shots")) return true;
        if (!c.field->preview) return true;
        const auto& route = c.field->preview->passage();
        double x, y, z; Feet(c, x, y, z);
        if (walked.at < route.size()) {
            const bakedfile::Segment& n = route[walked.at];
            const double d = std::hypot(n.bx - x, n.by - y);
            if (walked.at >= 4 && std::abs(z - n.bz) > walked.far) { // (past the mouth's 16 m)
                walked.far = std::abs(z - n.bz);
                char t[96]; snprintf(t, sizeof t, "%+.1f m at node %zu of %zu, %.0f %.0f", z - n.bz, walked.at, route.size(), x, y);
                walked.farAt = t;
            }
            if (d < 1.6) { ++walked.at; walked.best = 1e18; gFakeHeld &= ~kHop; return false; }
            LookAt(c, n.bx, n.by, z + player.eyeHeight);
            gFakeHeld |= kWalk;
            if (d < walked.best - 0.3) { walked.best = d; walked.bestT = c.t; gFakeHeld &= ~kHop; }
            else if (c.t - walked.bestT > 6.0) {
                ++walked.stuck;
                char t[96]; snprintf(t, sizeof t, " node %zu of %zu at %.0f %.0f (%.1f m over the route's floor);", walked.at, route.size(), x, y, z - n.bz);
                walked.where += t;
                Stand(c, n.bx, n.by, n.bz + 0.5);
                ++walked.at; walked.best = 1e18; walked.bestT = c.t; gFakeHeld &= ~kHop;
            } else if (c.t - walked.bestT > 2.0) {
                if (!(gFakeHeld & kHop)) ++walked.hops;
                if (fmod(c.t, 1.0) < 0.3) gFakeHeld |= kHop; else gFakeHeld &= ~kHop;
            }
            return false;
        }
        gFakeHeld = 0; gScenarioInput = false;
        c.metric("walk: time entrance to spring (s)", c.T - walked.start, "s");
        c.metric("walk: places it needed a jump", walked.hops, "");
        c.note("walk: farthest from the floor " + walked.farAt);
        if (walked.stuck) c.note("walk: stuck at" + walked.where);
        c.lt("walked inside the passage: farthest from its floor (m)", walked.far, 2.5);
        c.eq("walked entrance to spring: places the player could not pass", walked.stuck, 0.0);
        return true;
    });
    // (#2516) The walk over the open ground: the file's route points w000.. from the start to the hill, with the same
    // physics as the passage; a place the player cannot pass is counted and skipped.
    s.step("stand at the start", 120.0, [](ScenarioCtx& c) {
        if (!RunsWithout("shots")) return true;
        if (!c.field->preview) return true;
        const size_t from = EnvPoint("RAYLIBGAME_WALK_FROM", 0);
        char first[16]; snprintf(first, sizeof first, "w%03zu", from);
        const bakedfile::Point* p = c.field->preview->point(from ? first : "valley");
        if (!c.field->preview->point("w000")) { c.note("the file has no walk"); return true; }
        if (!p) return true;
        static int frames = 0;
        if (c.t < 0.05) { Stand(c, p->x, p->y, p->z + 0.5); frames = 0; }
        if (++frames < 90 || !player.grounded || !WorldIdle()) return false;
        walked = Walked{}; walked.start = c.T; walked.at = from;
        gScenarioInput = true;
        return true;
    });
    s.step("walk the route", 1500.0, [](ScenarioCtx& c) {
        if (!RunsWithout("shots")) return true;
        if (!c.field->preview || !c.field->preview->point("w000")) return true;
        char name[16]; snprintf(name, sizeof name, "w%03zu", walked.at);
        const bakedfile::Point* n = walked.at < EnvPoint("RAYLIBGAME_WALK_TO", 100000) ? c.field->preview->point(name) : nullptr;
        double x, y, z; Feet(c, x, y, z);
        if (n) {
            const double d = std::hypot(n->x - x, n->y - y);
            if (d < 2.0) {
                if (walked.at % 20 == 10) c.grab(("route" + std::to_string(walked.at)).c_str());
                ++walked.at; walked.best = 1e18; walked.bestT = c.t; gFakeHeld &= ~kHop; return false;
            }
            LookAt(c, n->x, n->y, z + player.eyeHeight);
            gFakeHeld |= kWalk;
            if (d < walked.best - 0.3) { walked.best = d; walked.bestT = c.t; gFakeHeld &= ~kHop; }
            else if (c.t - walked.bestT > 6.0) {
                ++walked.stuck;
                char t[96]; snprintf(t, sizeof t, " %s at %.0f %.0f %.1f;", name, x, y, z);
                walked.where += t;
                Stand(c, n->x, n->y, n->z + 0.8);
                ++walked.at; walked.best = 1e18; walked.bestT = c.t; gFakeHeld &= ~kHop;
            } else if (c.t - walked.bestT > 1.0) {
                if (!(gFakeHeld & kHop)) ++walked.hops;
                if (fmod(c.t, 1.0) < 0.3) gFakeHeld |= kHop; else gFakeHeld &= ~kHop;
            }
            return false;
        }
        gFakeHeld = 0; gScenarioInput = false;
        c.metric("route: time start to hill (s)", c.T - walked.start, "s");
        c.metric("route: places it needed a jump", walked.hops, "");
        if (walked.stuck) c.note("route: stuck at" + walked.where);
        c.eq("walked the route: places the player could not pass", walked.stuck, 0.0);
        return true;
    });
    for (const char* name : { "valley", "river", "steep", "side", "lake", "hill", "face", "under", "under2", "under3", "entrance", "mouth", "passage", "spring", "slope", "slopeup" }) {
        s.step(std::string("look ") + name, 120.0, [name](ScenarioCtx& c) {
            if (!c.field->preview || !RunsWithout("walk") || !Wanted(name)) return true;
            // "side": from the steep reach's stand towards the passage's mouth (where ground stands against the sky)
            const bool side = strcmp(name, "side") == 0;
            const bakedfile::Point* p = c.field->preview->point(side ? "steep" : name);
            const bakedfile::Point* to = side ? c.field->preview->point("mouth") : p;
            if (!p || !to) { if (c.t < 0.05) c.note(std::string("the file has no place ") + name); return true; }
            if (c.t < 0.05) { Stand(c, p->x, p->y, p->z + 0.3); timing = Timing{}; }
            if (side) LookAt(c, to->x, to->y, to->z + 3.0);
            else LookAt(c, p->lx, p->ly, p->lz);
            if (!timing.on) {
                c.waitingFor("the terrain round the place");
                if (++timing.frames < 120 || c.t < 3.0 || !WorldIdle()) return false; // frames: behind a loading screen no step runs
                c.grab(name);
                double x, y, z; Feet(c, x, y, z);
                char line[128]; snprintf(line, sizeof line, "%s: standing %s, %.1f m from the place", name, player.grounded ? "on the ground" : "in the air", std::hypot(x - p->x, y - p->y));
                c.note(line);
                if (strcmp(name, "valley") != 0 && strcmp(name, "passage") != 0) return true;
                timing.on = true;
                return false;
            }
            const double now = GetTime(); // wall-clock: a frame time is what the machine takes, not sim time
            if (timing.last > 0) timing.ms.push_back((now - timing.last) * 1000.0);
            timing.last = now;
            if (timing.ms.size() < 300) return false;
            std::sort(timing.ms.begin(), timing.ms.end());
            c.metric(std::string(name) + ": frame time median (ms)", timing.ms[150], "ms");
            c.metric(std::string(name) + ": frame time p95 (ms)", timing.ms[285], "ms");
            return true;
        });
    }
    for (int at = 8; at < 200; at += 16) { // the route at eye height: at every 16th point, looking on along it
        s.step("on the route " + std::to_string(at), 120.0, [at](ScenarioCtx& c) {
            if (!c.field->preview || !RunsWithout("walk")) return true;
            char name[16], next[16]; snprintf(name, sizeof name, "w%03d", at); snprintf(next, sizeof next, "w%03d", at + 4);
            const bakedfile::Point *p = c.field->preview->point(name), *q = c.field->preview->point(next);
            if (!p || !q || !Wanted(name)) return true;
            static int frames = 0, on = 0; // on: route points moved past a boulder the camera stood against
            if (c.t < 0.05) { player.flyMode = false; Stand(c, p->x, p->y, p->z + 0.3); frames = 0; on = 0; }
            if (on) {
                snprintf(name, sizeof name, "w%03d", at + on); snprintf(next, sizeof next, "w%03d", at + on + 4);
                p = c.field->preview->point(name); q = c.field->preview->point(next);
                if (!p || !q) return true;
            }
            LookAt(c, q->x, q->y, q->z + player.eyeHeight - 1.0);
            if (++frames < 120 || c.t < 3.0 || !WorldIdle()) return false;
            if (c.body->trees && on < 6) { // a boulder within a metre of the camera fills the picture: two points on
                std::vector<Plant> near;
                const Vector3 feet = c.body->toLocalD(player.position).toFloat();
                c.body->trees->plantsNear(feet, 8.0f, near);
                for (const Plant& pl : near) {
                    if (!pl.stone() || pl.radius < 1.0f || Vector3Distance(pl.base, feet) > pl.radius + 1.0f) continue;
                    char line[128]; snprintf(line, sizeof line, "%s: a boulder of %.1f m radius %.1f m from the player: picture taken further on", name, pl.radius, Vector3Distance(pl.base, feet));
                    c.note(line);
                    on += 2; frames = 0;
                    snprintf(name, sizeof name, "w%03d", at + on);
                    if (const bakedfile::Point* r = c.field->preview->point(name)) Stand(c, r->x, r->y, r->z + 0.3);
                    return false;
                }
            }
            snprintf(name, sizeof name, "w%03d", at);
            c.grab(std::string("route_") + name);
            return true;
        });
    }
    s.step("done", 5.0, [](ScenarioCtx& c) {
        if (c.field->preview) c.eq("terrain generator calls on the preview world", (double)c.field->preview->generatorCallCount(), 0.0);
        return true;
    });
}

// PROBE (probe/corner-look): one place from the ground on four sides and from above, by day. RAYLIBGAME_LOOK="<x> <y>" (stack metres).
SCENARIO("preview/corner") {
    s.tags = { "preview", "local" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day", "--no-hud" };
    s.timeout = 1500.0;
    s.needsRender = true;
    struct View { const char* name; double dx, dy, up; };
    static const View views[] = { { "ground-s", 0, -45, 0 }, { "ground-w", -45, 0, 0 }, { "ground-n", 0, 45, 0 }, { "ground-e", 45, 0, 0 }, { "above-near", 0, -110, 110 }, { "above-far", 0, -260, 300 } };
    for (const View& v : views) s.step(v.name, 200.0, [&v](ScenarioCtx& c) {
        double x = 0, y = 0; const char* e = getenv("RAYLIBGAME_LOOK");
        if (!c.field->preview || !e || sscanf(e, "%lf %lf", &x, &y) != 2) { c.skip("no file or no place"); return true; }
        const PlanetField& f = *c.field;
        const double ground = f.elevation(f.preview->toDir(x, y, f.radius)), z = f.elevation(f.preview->toDir(x + v.dx, y + v.dy, f.radius));
        static int frames = 0;
        if (c.t < 0.05) frames = 0;
        double nx, ny, nz; Feet(c, nx, ny, nz); // placed again only while it is not there: each placing brings the loading screen
        if (std::hypot(nx - x - v.dx, ny - y - v.dy) > 3.0 || std::abs(nz - (v.up ? ground + v.up : z + 0.3)) > 3.0) { frames = 0; player.placeAt(c.world, *c.body, c.body->toWorld(Local(f, x + v.dx, y + v.dy, v.up ? ground + v.up : z + 0.3))); } // flying, so it stays: on foot it slid down the slope
        player.flyMode = true;
        LookAt(c, x, y, ground);
        if (++frames < 150 || c.t < 4.0 || !WorldIdle()) return false;
        c.grab(v.name);
        char line[160]; snprintf(line, sizeof line, "LOOK %s: place %.0f %.0f at %.1f m, camera's ground %.1f m", v.name, x, y, ground, z); { double px, py, pz; Feet(c, px, py, pz); snprintf(line + strlen(line), sizeof line - strlen(line), ", feet %.0f %.0f %.1f", px, py, pz); } c.note(line); printf("%s\n", line);
        return true;
    });
}
