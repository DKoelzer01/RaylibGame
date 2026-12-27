// (#5863) world/s0-window-dam, -dig and -parts-cost: placed blocks and terrain digs in the S0 WALKING window (s0world over
// the planet's own ground: no test spot, no made-up source). dam-walk (world/s0-dam-walk, #6047): the dam breaks and the player
// follows the water past the window's old edge. dam: a wall of placed blocks across a small natural river,
// the water rises behind it, one block comes out, then more until water passes. dig: a trench from the river into its bank.
// parts-cost: the main thread's S0 time when the window is first built round a few thousand placed blocks, and when one
// more is placed. The dam and dig hold the camera and cue a recording (--record-on-cue) for a clip.
#include "scenario.h"
#include "player.h"
#include "plots.h"
#include "profiler.h"
#include "rivers.h"
#include "s0_settle.h"
#include "s0sites.h"
#include "s0terrain.h"
#include "s0world.h"
#include "terraindeltas.h"
#include "voxel.h"
#include "weather.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <memory>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace {

constexpr float kCrestM = 4.5f;   // a site's banks reach this far over the river bed under the wall
// The wall's top over that bed. The pool keeps rising while the reach below drains (some 75 s of water, to 6.4 m): a 6 m wall
// was overtopped before that, and the reach below filled again. The river goes on flowing, so any wall spills in the end;
// this one only has to outlast the measurements. The side walls go on this far past the site's pool, so it doesn't run round
// their ends either.
constexpr float kTopM = 8.0f, kMoreSideM = 40.0f;
constexpr float kFillM = 3.5f;    // the pool ends where the bed upstream is this far over the bed at the wall
constexpr float kRiseM = 1.0f;    // the water at the wall rises this much before the blocks come out
constexpr float kSideM = 5.0f;    // the wall reaches this far past the river's edge, unless the ground is at the crest sooner
constexpr float kSearchM = 1600.0f; // round the start; past 500 m the game makes a new region there
constexpr double kStillM3 = 0.5;  // the settled reach below the wall changes less than this: more gained is water passing

// The river's own frame at the site: s metres downstream, t metres across, altitude above sea level.
struct Site {
    Vector3 c{}, down{}, across{}; // body-local units
    float bed = 0, halfWidth = 0, slope = 0, depth = 0;
    int tLo = 0, tHi = 0;          // the wall's ends, m to each side
    int back = 0;                  // where the bed upstream is at the fill's height: the side walls end here
    float fromSpawn = 0;
    float slant = 0;               // tangent of the wall's angle to across: it stands along s = slant * t
};

struct State {
    Site at;
    Plot* wall = nullptr;
    std::vector<std::vector<int>> stacks; // the wall's parts by cell across, bottom up
    std::vector<int> cellY;               // the first cell over the ground in each stack
    double behind0 = 0, below0 = 0, below = 0, atWall0 = 0, lastLog = -1.0;
    int64_t tick0 = 0;
    int sends0 = 0;
    int removed = 0, passedAt = 0;        // stacks taken out; how many it took for water to pass
    double mark = 0, markBelow = 0;
    Vector3 eye{}, look{};
    float holeS = 0, holeBed = 0, riverSurf = 0; // the dig's hole on the other bank, and the river's surface before it
    s0settle::Still still;
};

Vector3 Dir(const Site& k, float R, float s, float t) {
    return Vector3Normalize(Vector3Add(k.c, Vector3Add(Vector3Scale(k.down, s / R), Vector3Scale(k.across, t / R))));
}
float Ground(const PlanetField& f, const Site& k, float s, float t) { return f.elevation(Dir(k, f.radius, s, t), 0.0f); }
Vector3 At(const PlanetField& f, const Site& k, float s, float t, float alt) { return Vector3Scale(Dir(k, f.radius, s, t), f.radius + alt); }

// The river runs straight up to where its bed is at the fill's height. The wall across at s = 0 and side walls from its ends
// that far upstream (only where the ground is under the crest) then hold a pool.
bool Fits(const PlanetField& f, const RiverNetwork& net, Site& k, int* why) {
    const float crest = k.bed + kCrestM;
    for (k.back = 10; k.back <= 70 && Ground(f, k, -(float)k.back, 0) < k.bed + kFillM; k.back += 2) {}
    if (k.back > 70) { ++why[0]; return false; }
    for (int s = 4; s <= k.back; s += 4) {
        const RiverNetwork::Hit h = net.nearest(Dir(k, f.radius, -(float)s, 0), 40.0f);
        if (!h.found || h.dist > 0.6f * k.halfWidth) { ++why[1]; return false; }
    }
    const int reach = (int)std::ceil(k.halfWidth + kSideM);
    for (k.tHi = (int)std::ceil(k.halfWidth) + 1; k.tHi < reach && Ground(f, k, 0, (float)k.tHi) < crest; ++k.tHi) {}
    for (k.tLo = -((int)std::ceil(k.halfWidth) + 1); k.tLo > -reach && Ground(f, k, 0, (float)k.tLo) < crest; --k.tLo) {}
    // below the wall the river goes on down: nothing dams it there already
    if (Ground(f, k, 12.0f, 0) > k.bed + 0.2f) { ++why[2]; return false; }
    return true;
}

// The straight reach of a narrow natural river near the start that needs the smallest pool.
bool FindSite(ScenarioCtx& c, Site& best) {
    const PlanetField& f = *c.field;
    const RiverNetwork* net = f.rivers();
    if (!net) return false;
    const RiverNetwork::NaturalScope natural;
    const float R = f.radius;
    const s0terrain::Frame frame = s0terrain::FrameAt(c.spawnDirLocal());
    int rivers = 0, held = 0, why[3] = {};
    float area = 0;
    for (float y = -kSearchM; y <= kSearchM; y += 4.0f)
        for (float x = -kSearchM; x <= kSearchM; x += 4.0f) {
            const Vector3 d = Vector3Normalize(Vector3Add(frame.up, Vector3Add(Vector3Scale(frame.east, x / R), Vector3Scale(frame.north, y / R))));
            const RiverNetwork::Hit hit = net->nearest(d, 40.0f);
            if (!hit.found || hit.dist > 2.0f || hit.halfWidth > 7.0f || hit.depth < 0.85f || hit.slope < 0.015f || hit.slope > 0.1f) continue;
            float level, outside;
            if (net->lakeAt(d, level, outside) && outside < RiverNetwork::kLakeMargin + 40.0f) continue;
            ++rivers;
            Site k;
            k.c = d;
            k.down = Vector3Normalize(Vector3Subtract(hit.down, Vector3Scale(d, Vector3DotProduct(hit.down, d))));
            k.across = Vector3Normalize(Vector3CrossProduct(k.down, d));
            k.bed = f.elevation(d, 0.0f);
            k.halfWidth = hit.halfWidth;
            k.slope = hit.slope;
            k.depth = hit.depth;
            k.fromSpawn = std::sqrt(x * x + y * y);
            if (!Fits(f, *net, k, why)) continue;
            ++held;
            const float a = (float)(k.back * (k.tHi - k.tLo));
            if (!area || a < area) best = k, area = a;
        }
    char t[300];
    snprintf(t, sizeof t, "site: %d river points, %d fit (not: %d no rise upstream, %d bends, %d ground rises below); picked %.0f m from the start: half width %.1f m, "
             "carved %.2f m, slope %.3f, bed %.2f m, wall t %+d..%+d, side walls %d m", rivers, held, why[0], why[1], why[2], best.fromSpawn, best.halfWidth,
             best.depth, best.slope, best.bed, best.tLo, best.tHi, best.back);
    c.note(t);
    return area > 0;
}

// The camera where the step wants it (the player with it, near enough that the window stays), sun behind it, clear sky.
void Hold(ScenarioCtx& c, const State& st) {
    const Vector3 up = Vector3Normalize(st.eye);
    gScenarioCamera = true;
    c.camera(st.eye, st.look, up);
    Vector3 back = Vector3Subtract(st.eye, st.look);
    back = Vector3Normalize(Vector3Subtract(back, Vector3Scale(up, Vector3DotProduct(back, up))));
    const Vector3 sun = Vector3Normalize(Vector3Add(Vector3Scale(up, sinf(50.0f * DEG2RAD)), Vector3Scale(back, cosf(50.0f * DEG2RAD))));
    c.world.sunDirection = c.body->dirToWorld(sun);
    Weather_Force((int)WeatherKind::Clear);
}

// Up to rate * 0.05 s more water time this frame than the game's own (the unrecorded waits).
void Hurry(ScenarioCtx& c, int rate) {
    const Vector3 local = c.body->toLocalOf(player.position, c.world.renderOrigin);
    for (int k = 0; k < rate; ++k) {
        s0world::Wait();
        s0world::Frame(c.body, local, 0.05);
    }
}

// Water of the window's columns whose middle is in s [s0, s1) from the wall's line x t [t0, t1), m^3 (a column is 1 m^2). Waits for the step.
double VolumeM3(const Site& k, float s0, float s1, float t0, float t1) {
    s0world::Wait();
    const s0world::World* w = s0world::Active();
    if (!w || !w->site() || !w->view().now) return 0.0;
    const s0world::View v = w->view();
    double um = 0;
    for (int j = 0; j < v.window; ++j)
        for (int i = 0; i < v.window; ++i) {
            const int ri = v.originX + i, rj = v.originY + j;
            const float x = (float)ri + 0.5f - 0.5f * (float)v.regionNx, y = (float)rj + 0.5f - 0.5f * (float)v.regionNy;
            const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(v.anchor.up, v.anchor.radius),
                                                          Vector3Add(Vector3Scale(v.anchor.east, x), Vector3Scale(v.anchor.north, y))));
            const float up = Vector3DotProduct(d, k.c);
            if (up < 0.999f) continue;
            const float t = Vector3DotProduct(d, k.across) / up * v.anchor.radius, s = Vector3DotProduct(d, k.down) / up * v.anchor.radius - k.slant * t;
            if (s < s0 || s >= s1 || t < t0 || t >= t1) continue;
            um += (double)std::max<int64_t>(0, w->site()->waterUm(ri, rj));
        }
    return um * 1e-6;
}

double Behind(const Site& k) { return VolumeM3(k, -(float)k.back - 4.0f, -0.75f, (float)k.tLo, (float)k.tHi); }
double Outside(const Site& k) {
    return VolumeM3(k, -(float)k.back, -0.75f, (float)k.tLo - 15.0f, (float)k.tLo - 1.0f) +
           VolumeM3(k, -(float)k.back, -0.75f, (float)k.tHi + 1.0f, (float)k.tHi + 15.0f);
}
double Below(const Site& k) { return VolumeM3(k, 0.75f, 40.0f, -16.0f, 16.0f); }
// The deepest water on a strip 1 m long across the river, m.
double DepthAt(const Site& k, float s) {
    double deep = 0;
    for (float t = -std::floor(k.halfWidth) - 1.0f; t <= k.halfWidth; t += 1.0f) deep = std::max(deep, VolumeM3(k, s - 0.5f, s + 0.5f, t, t + 1.0f));
    return deep;
}

// Where the water is round the wall. Left and right as the clip's camera sees it, from downstream: left is +t.
void Where(ScenarioCtx& c, const Site& k, double waterS) {
    const PlanetField& f = *c.field;
    double surf = 0; // the pool's surface 3 m upstream, over the bed at the wall
    for (float t = -std::floor(k.halfWidth); t < k.halfWidth; t += 1.0f) {
        const double d = VolumeM3(k, -3.5f, -2.5f, t, t + 1.0f);
        if (d > 0.05) surf = std::max(surf, (double)(Ground(f, k, -3.0f, t + 0.5f) - k.bed) + d);
    }
    const float lo = (float)k.tLo, hi = (float)k.tHi, back = (float)k.back;
    char t[400];
    snprintf(t, sizeof t, "where +%.0f s: pool surface %.2f m; beside the pool L %.1f R %.1f m3, above its side walls' ends L %.1f R %.1f; "
             "0.75..6 m below: beyond L end %.1f, inside L end %.1f, middle %.1f, inside R end %.1f, beyond R end %.1f", waterS, surf,
             VolumeM3(k, -back, -0.75f, hi + 1.0f, hi + 15.0f), VolumeM3(k, -back, -0.75f, lo - 15.0f, lo - 1.0f),
             VolumeM3(k, -back - 15.0f, -back, hi + 1.0f, hi + 15.0f), VolumeM3(k, -back - 15.0f, -back, lo - 15.0f, lo - 1.0f),
             VolumeM3(k, 0.75f, 6.0f, hi, hi + 15.0f), VolumeM3(k, 0.75f, 6.0f, hi - 5.0f, hi), VolumeM3(k, 0.75f, 6.0f, lo + 5.0f, hi - 5.0f),
             VolumeM3(k, 0.75f, 6.0f, lo, lo + 5.0f), VolumeM3(k, 0.75f, 6.0f, lo - 15.0f, lo));
    c.note(t);
}

int64_t MassErrorUm() {
    s0world::Wait();
    const s0world::World* w = s0world::Active();
    return w && w->site() ? w->site()->massErrorUm() : -1;
}

int64_t Ticks() {
    const s0world::World* w = s0world::Active();
    return w && w->view().now ? (int64_t)w->view().now->tick : 0;
}

void Common(ScenarioDef& s) {
    s.tags = { "world", "water" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_WATER_S0", "1" }, { "RAYLIBGAME_FALLS_DRAW", "1" } };
    s.args = { "--day", "--no-hud", "--record-on-cue" };
    s.timeout = 2400.0;
    s.record = false;
    s.needsRender = true;
}

void SettleSteps(ScenarioDef& s, const std::shared_ptr<State>& st);

// The site, the camera there, and the window round it with the river in it.
void ArriveSteps(ScenarioDef& s, const std::shared_ptr<State>& st, float eyeS, float eyeT, float eyeUp, float lookS, float lookT) {
    s.step("a river site", 200.0, [st, eyeS, eyeT, eyeUp, lookS, lookT](ScenarioCtx& c) {
        *st = State{};
        if (!c.check("a small river whose banks hold a pool", FindSite(c, st->at))) { c.fail("no site"); return true; }
        const Site& k = st->at;
        const float high = std::max(k.bed + kCrestM, Ground(*c.field, k, eyeS, eyeT));
        st->eye = At(*c.field, k, eyeS, eyeT, high + eyeUp);
        st->look = At(*c.field, k, lookS, lookT, k.bed + 1.0f);
        Hold(c, *st);
        return true;
    });
    SettleSteps(s, st);
}

// The window round the camera with the river in it.
void SettleSteps(ScenarioDef& s, const std::shared_ptr<State>& st) {
    s.step("the window round it", 600.0, [st](ScenarioCtx& c) {
        Hold(c, *st);
        const s0world::World* w = s0world::Active();
        c.waitingFor("the S0 window");
        if (c.t < 5.0 || !w || !w->view().now || w->view().now->tick < 40) return false;
        s0spot::Sample smp;
        return w->Query(*c.body, At(*c.field, st->at, 0, 0, st->at.bed + 0.1f), smp);
    });
    s.step("20 s of river", 600.0, [st](ScenarioCtx& c) {
        Hold(c, *st);
        if (!st->tick0) st->tick0 = Ticks();
        Hurry(c, 8);
        c.waitingFor("an idle world");
        if (Ticks() - st->tick0 < 800 || !WorldIdle()) return false;
        c.grab("camera");
        return true;
    });
}

// The wall across the river at s = 0 with its side walls upstream, as blocks on a new plot. False: no plot (failed).
bool PlaceWall(ScenarioCtx& c, State& st) {
    const Site& k = st.at;
    const PlanetField& f = *c.field;
    const float slant = std::atan(k.slant);
    if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
    const Vector3 origin = At(f, k, 0, 0, k.bed);
    const float cs = std::cos(slant), sn = std::sin(slant);
    const Vector3 along = Vector3Add(Vector3Scale(k.across, cs), Vector3Scale(k.down, sn));   // the wall
    const Vector3 through = Vector3Subtract(Vector3Scale(k.down, cs), Vector3Scale(k.across, sn));
    st.wall = c.body->plots->found(origin, through); // its x runs along the wall
    if (!c.check("a plot for the wall", st.wall != nullptr)) { c.fail("no plot"); return false; }
    Plot& pl = *st.wall;
    const float originAlt = Vector3Length(origin) - f.radius;
    const float xt = Vector3DotProduct(Vector3Subtract(pl.toBody({ 1, 0, 0 }), pl.toBody({ 0, 0, 0 })), along);
    const float zs = Vector3DotProduct(Vector3Subtract(pl.toBody({ 0, 0, 1 }), pl.toBody({ 0, 0, 0 })), through);
    c.check("the plot's x is along the wall", std::fabs(xt) > 0.95f && std::fabs(zs) > 0.95f, std::to_string(xt));
    const float signS = zs > 0 ? 1.0f : -1.0f;
    const float sign = xt > 0 ? 1.0f : -1.0f;
    const int k0 = (int)std::floor((sign > 0 ? (float)k.tLo : -(float)k.tHi) / kCellSize / cs);
    const int k1 = (int)std::ceil((sign > 0 ? (float)k.tHi : -(float)k.tLo) / kCellSize / cs);
    const int top = (int)std::ceil((k.bed + kTopM - originAlt) / kCellSize);
    int placed = 0, refusedParts = 0;
    for (int x = k0; x <= k1; ++x) {
        const float t = sign * ((float)x + 0.5f) * kCellSize;
        const float ground = Ground(f, k, t * sn, t * cs);
        const int bottom = (int)std::floor((ground - originAlt) / kCellSize) - 2;
        std::vector<int> stack;
        for (int y = bottom; y < std::max(top, bottom + 1); ++y) {
            const int p = pl.place(Part{ PartType::Cube, { x, y, 0 }, 0, 0 });
            if (p < 0) ++refusedParts;
            else stack.push_back(p), ++placed;
        }
        st.stacks.push_back(stack);
        st.cellY.push_back((int)std::floor((ground - originAlt) / kCellSize + 0.5f) - bottom);
    }
    c.metric("blocks in the wall across", placed, "");
    // the side walls, upstream from the wall's two ends, only where the ground is under the wall's top
    const int across = placed;
    for (const int end : { k0, k1 }) {
        const float l = sign * ((float)end + 0.5f) * kCellSize;
        std::set<std::pair<int, int>> done;
        for (float d = 0.05f; d < (float)k.back + kMoreSideM; d += 0.1f) { // straight up the river, whatever the wall's angle
            const int x = (int)std::floor(sign * (l - d * sn) / kCellSize), cz = (int)std::floor(-signS * d * cs / kCellSize);
            if (cz == 0 || !done.insert({ x, cz }).second) continue;
            const float ground = Ground(f, k, l * sn - d, l * cs);
            if (ground >= k.bed + kTopM) continue;
            for (int y = (int)std::floor((ground - originAlt) / kCellSize) - 2; y < top; ++y) {
                const int p = pl.place(Part{ PartType::Cube, { x, y, cz }, 0, 0 });
                if (p < 0) ++refusedParts;
                else ++placed;
            }
        }
    }
    c.metric("blocks in the side walls", placed - across, "");
    c.check("every block placed", refusedParts == 0, std::to_string(refusedParts));
    return true;
}

void EndStep(ScenarioDef& s, const std::shared_ptr<State>& st) {
    s.step("the end", 60.0, [st](ScenarioCtx& c) {
        Hold(c, *st);
        const int64_t err = MassErrorUm();
        c.metric("mass error at the end", (double)err, "um");
        c.check("exact mass", err == 0, std::to_string(err));
        gScenarioCamera = false;
        Weather_Force(-1);
        s0world::Reset();
        return true;
    });
}

} // namespace

// slant (#6092): the wall crosses the river at this angle, radians, so blocks and water columns do not line up
static void DamScenario(ScenarioDef& s, float slant) {
    Common(s);
    auto st = std::make_shared<State>();
    ArriveSteps(s, st, 14.0f, -12.0f, 9.0f, -4.0f, 1.0f);
    s.step("place the wall", 60.0, [st, slant](ScenarioCtx& c) {
        Hold(c, *st);
        const Site& k = st->at;
        const PlanetField& f = *c.field;
        st->at.slant = std::tan(slant);
        st->behind0 = Behind(k);
        st->below0 = Below(k);
        st->below = DepthAt(k, 3.0f);
        st->atWall0 = DepthAt(k, -4.0f);
        c.metric("before the wall: depth 4 m upstream of its line", st->atWall0, "m");
        c.metric("before the wall: water behind its line", st->behind0, "m3");
        c.metric("before the wall: water below its line (40 m)", st->below0, "m3");
        c.metric("before the wall: depth 3 m below", st->below, "m");
        c.check("there is a river at the site", st->below > 0.05, std::to_string(st->below));
        if (!PlaceWall(c, *st)) return true;
        st->tick0 = Ticks();
        return true;
    });
    s.step("the water rises", 1500.0, [st](ScenarioCtx& c) {
        Hold(c, *st);
        Hurry(c, 10);
        const Site& k = st->at;
        const double simS = (double)(Ticks() - st->tick0) * 0.025;
        const double depth = DepthAt(k, -4.0f);
        if (st->lastLog < 0 || simS - st->lastLog >= 20.0) {
            st->lastLog = simS;
            char t[200];
            snprintf(t, sizeof t, "rise +%.0f s water: depth 4 m upstream %.2f m, behind %.1f m3, below %.1f m3 (depth 3 m below %.3f m)", simS, depth,
                     Behind(k), Below(k), DepthAt(k, 3.0f));
            c.note(t);
        }
        if ((simS < 5.0 || depth < st->atWall0 + kRiseM) && simS < 900.0) return false;
        const double behind = Behind(k), below = Below(k);
        c.metric("water time to fill", simS, "s");
        c.metric("after the rise: water behind", behind, "m3");
        c.metric("after the rise: water below", below, "m3");
        c.metric("after the rise: water outside the side walls (15 m each way)", Outside(k), "m3");
        c.metric("after the rise: depth 4 m upstream", depth, "m");
        c.metric("after the rise: depth 3 m below", DepthAt(k, 3.0f), "m");
        c.check("the water rose behind the wall", behind > st->behind0 + 30.0 && depth > st->atWall0 + 0.4, TextFormat("%.1f m3, %.2f m", behind - st->behind0, depth - st->atWall0));
        return true;
    });
    // the reach below is still running out: no gain there says anything until it has stopped
    s.step("the reach below drains", 600.0, [st](ScenarioCtx& c) {
        Hold(c, *st);
        Hurry(c, 10);
        const int64_t now = Ticks();
        if (st->mark == 0) {
            st->mark = (double)now;
            st->tick0 = now;
            st->markBelow = Below(st->at);
        }
        if (now - (int64_t)st->mark < 200) return false; // 5 s of water
        const double below = Below(st->at), change = below - st->markBelow, simS = (double)(now - st->tick0) * 0.025;
        char t[160];
        snprintf(t, sizeof t, "drain +%.0f s water: below %.2f m3, %+.2f m3 in 5 s", simS, below, change);
        c.note(t);
        Where(c, st->at, simS);
        if (std::fabs(change) >= kStillM3 && simS < 300.0) {
            st->mark = (double)now;
            st->markBelow = below;
            return false;
        }
        c.metric("water time for the reach below to settle", simS, "s");
        c.check("the reach below the wall settled", std::fabs(change) < kStillM3, std::to_string(change));
        return true;
    });
    s.step("world idle, record", 200.0, [st](ScenarioCtx& c) {
        Hold(c, *st);
        c.waitingFor("an idle world");
        if (c.t < 2.0 || !WorldIdle()) return false;
        c.grab("wall");
        c.cue();
        st->mark = 0;
        return true;
    });
    s.step("the wall holds", 40.0, [st](ScenarioCtx& c) {
        Hold(c, *st);
        if (st->mark == 0) { st->mark = 1; st->markBelow = Below(st->at); }
        if (c.t < 5.0) return false;
        const double gain = Below(st->at) - st->markBelow;
        c.metric("held: gain below the wall in 5 s", gain, "m3");
        c.metric("held: water below", Below(st->at), "m3");
        c.metric("held: depth at the wall's line, 4 m upstream", DepthAt(st->at, -4.0f), "m");
        // a steady leak would settle too: the reach has to be nearly empty as well
        c.check("the river below the wall fell", Below(st->at) < 0.1 * st->below0, TextFormat("%.1f of %.1f", Below(st->at), st->below0));
        c.check("the wall holds", gain < kStillM3, std::to_string(gain));
        Where(c, st->at, (double)(Ticks() - st->tick0) * 0.025);
        c.check("the pool is not over or round its walls", Outside(st->at) < kStillM3, std::to_string(Outside(st->at)));
        return true;
    });
    s.step("take one block out", 30.0, [st](ScenarioCtx& c) {
        Hold(c, *st);
        // the bed's block at the river's middle
        const int mid = (int)st->stacks.size() / 2;
        const int y = std::clamp(st->cellY[mid], 0, (int)st->stacks[mid].size() - 1);
        c.check("one block removed", st->wall->remove(st->stacks[mid][y]));
        st->markBelow = Below(st->at);
        return true;
    });
    s.step("5 s with one block out", 40.0, [st](ScenarioCtx& c) {
        Hold(c, *st);
        if (c.t < 5.0) return false;
        const double gain = Below(st->at) - st->markBelow;
        c.metric("one block out: gain below in 5 s", gain, "m3");
        c.metric("one block out: depth 3 m below", DepthAt(st->at, 3.0f), "m");
        c.metric("one block out: depth 4 m upstream", DepthAt(st->at, -4.0f), "m");
        c.note(gain > kStillM3 ? "one block out: water passes" : "one block out: NOTHING passes (a hole with blocks over it stays shut: #6092 rule B)");
        c.grab("one_block");
        st->removed = 0;
        st->mark = -1.0;
        return true;
    });
    // whole stacks (bed to crest) from the middle outward, 3 s apart, until water passes
    s.step("widen the hole until water passes", 200.0, [st](ScenarioCtx& c) {
        Hold(c, *st);
        if (st->mark >= 0.0 && c.t - st->mark < 3.0) return false;
        if (st->mark >= 0.0) {
            const double gain = Below(st->at) - st->markBelow;
            char t[160];
            snprintf(t, sizeof t, "gap of %d blocks (%.1f m): gain below in 3 s %.2f m3", st->removed, st->removed * kCellSize, gain);
            c.note(t);
            if (gain > kStillM3) st->passedAt = st->removed;
        }
        if (st->passedAt || st->removed >= 8) return true;
        const int mid = (int)st->stacks.size() / 2;
        const int n = st->removed++;
        const int at = mid + (n % 2 ? (n + 1) / 2 : -(n / 2));
        for (int p : st->stacks[std::clamp(at, 0, (int)st->stacks.size() - 1)]) st->wall->remove(p);
        st->markBelow = Below(st->at);
        st->mark = c.t;
        return false;
    });
    s.step("a 4 m gap", 60.0, [st](ScenarioCtx& c) {
        Hold(c, *st);
        const int mid = (int)st->stacks.size() / 2;
        for (int at = mid - 4; at < mid + 4; ++at)
            if (at >= 0 && at < (int)st->stacks.size())
                for (int p : st->stacks[at]) st->wall->remove(p);
        st->markBelow = Below(st->at);
        st->behind0 = Behind(st->at);
        return true;
    });
    s.step("water goes through", 80.0, [st](ScenarioCtx& c) {
        Hold(c, *st);
        if (c.t < 12.0) return false;
        const double gain = Below(st->at) - st->markBelow, depth = DepthAt(st->at, 3.0f);
        c.metric("blocks-wide gap at which water first passed (0: not by 8)", st->passedAt, "");
        c.metric("4 m gap: gain below in 12 s", gain, "m3");
        c.metric("4 m gap: change behind in 12 s", Behind(st->at) - st->behind0, "m3");
        c.metric("4 m gap: depth 3 m below", depth, "m");
        c.metric("4 m gap: depth 4 m upstream", DepthAt(st->at, -4.0f), "m");
        c.check("a 1 m gap already passes water", st->passedAt >= 1 && st->passedAt <= 2, std::to_string(st->passedAt)); // (#6092)
        c.check("water goes through the gap", gain > 10.0 && depth > 0.1, std::to_string(gain));
        c.grab("gap");
        return true;
    });
    EndStep(s, st);
}

SCENARIO("world/s0-window-dam") { DamScenario(s, 0.0f); }
SCENARIO("world/s0-window-dam-angled") { DamScenario(s, 0.5236f); }

SCENARIO("world/s0-window-dig") {
    Common(s);
    auto st = std::make_shared<State>();
    ArriveSteps(s, st, -8.0f, -5.0f, 10.0f, 1.0f, 9.0f);
    s.step("record", 200.0, [st](ScenarioCtx& c) {
        Hold(c, *st);
        c.waitingFor("an idle world");
        if (c.t < 2.0 || !WorldIdle()) return false;
        c.grab("before_dig");
        c.cue();
        return true;
    });
    s.step("dig a trench into the bank", 30.0, [st](ScenarioCtx& c) {
        Hold(c, *st);
        if (c.t < 2.0) return false;
        const Site& k = st->at;
        const PlanetField& f = *c.field;
        const float from = k.halfWidth + 1.0f, to = from + 12.0f;
        st->behind0 = VolumeM3(k, -1.0f, 1.0f, from + 1.0f, to);
        c.metric("trench columns' water before the dig", st->behind0, "m3");
        std::vector<TerrainEdit> dig;
        for (float t = k.halfWidth - 1.0f; t <= to; t += 1.0f) {
            const float ground = Ground(f, k, 0, t);
            for (float alt = k.bed + 1.0f;; alt += 1.5f) {
                TerrainEdit e{};
                e.center = At(f, k, 0, t, alt);
                e.radius = 1.6f;
                e.carve = true;
                dig.push_back(e);
                if (alt > ground) break;
            }
        }
        // (#5854) One hole on the OTHER bank, its floor at the river's bed and so under its water, with ground standing over
        // the water between the two (as water/river-bank-dig): no open path, so it must stay dry.
        s0spot::Sample river;
        const float over = k.bed + 3.0f, holeT = k.halfWidth + 3.0f;
        if (!c.check("S0 answers the river's surface", s0world::Query(*c.body, At(f, k, 0, 0, over), river) && !std::isnan(river.surfM))) return true;
        st->riverSurf = over + river.surfM - river.heightM;
        bool closed = false;
        for (float s0 : { 0.0f, -4.0f, 4.0f, -8.0f, 8.0f, -12.0f, 12.0f }) {
            closed = true;
            for (float ds = -2.0f; ds <= 2.0f; ds += 1.0f)
                for (float t = k.halfWidth + 1.0f; t <= holeT + 2.0f; t += 0.5f) closed = closed && Ground(f, k, s0 + ds, -t) > st->riverSurf + 0.15f;
            if (closed) { st->holeS = s0; break; }
        }
        if (!c.check("a spot on the other bank with no open path to the river", closed)) return true;
        st->holeBed = std::min(k.bed, st->riverSurf - 0.4f);
        for (float alt = st->holeBed + 1.0f; alt < Ground(f, k, st->holeS, -holeT) + 1.0f; alt += 0.8f) {
            TerrainEdit e{};
            e.center = At(f, k, st->holeS, -holeT, alt);
            e.radius = 1.2f;
            e.carve = true;
            dig.push_back(e);
        }
        c.note(TextFormat("hole on the other bank: s %+.0f m, t %.1f m, floor %.2f m, river surface %.2f m", st->holeS, -holeT, st->holeBed, st->riverSurf));
        char note[160];
        snprintf(note, sizeof note, "trench t %+.1f..%+.1f m from the river's middle, floor about %.2f m under the bed, %zu strokes; ground at its end %.2f m over the bed",
                 from, to, 0.6f, dig.size(), Ground(f, k, 0, to) - k.bed);
        c.note(note);
        Profiler_Enable(true);
        Profiler_Reset();
        ApplyTerrainEdits(*c.body, dig.data(), dig.size());
        st->mark = c.t;
        st->tick0 = Ticks();
        st->lastLog = -1.0;
        st->sends0 = s0world::Active()->editSends().sends;
        return true;
    });
    // (#6066) every frame, so that the metric is to the frame. S0World.ADigReachesTheWindowWholeAtAFixedTick checks the tick
    s.step("the trench reaches the water", 30.0, [st](ScenarioCtx& c) {
        Hold(c, *st);
        const s0world::World* w = s0world::Active();
        if (w->waitingBlocks() > 0) return false;
        const s0world::World::EditSends e = w->editSends();
        c.metric("dig: window ticks from the edit until the batch was sent", (double)(Ticks() - st->tick0), "ticks");
        c.metric("dig: sends", e.sends - st->sends0, "");
        c.metric("dig: columns sent", e.columns, "");
        c.check("in one send", e.sends - st->sends0 == 1, std::to_string(e.sends - st->sends0));
        return true;
    });
    s.step("the trench fills", 90.0, [st](ScenarioCtx& c) {
        Hold(c, *st);
        const Site& k = st->at;
        const float from = k.halfWidth + 1.0f, to = from + 12.0f;
        if (st->lastLog < 0 || c.t - st->lastLog >= 2.0) {
            st->lastLog = c.t;
            char t[220];
            snprintf(t, sizeof t, "dig +%.1f s: trench %.2f m3, its far 2 m %.2f m3, river depth %.2f m, blocks waiting for a rescan %d, mass error %lld um",
                     c.t, VolumeM3(k, -1.0f, 1.0f, from + 1.0f, to), VolumeM3(k, -1.0f, 1.0f, to - 3.0f, to - 1.0f), DepthAt(k, 3.0f),
                     s0world::Active()->waitingBlocks(), (long long)MassErrorUm());
            c.note(t);
        }
        if (c.t < 30.0) return false;
        const double trench = VolumeM3(k, -1.0f, 1.0f, from + 1.0f, to), end = VolumeM3(k, -1.0f, 1.0f, to - 3.0f, to - 1.0f);
        c.metric("trench water 30 s after the dig", trench, "m3");
        c.metric("trench far end (2 x 2 m) water", end, "m3");
        c.metric("s0: edited columns, mean", Profiler_ZoneMeanMs("s0: edited columns"), "ms");
        c.metric("s0: edited columns, max", Profiler_ZoneMaxMs("s0: edited columns"), "ms");
        c.metric("s0: edit take, max", Profiler_ZoneMaxMs("s0: edit take"), "ms");
        c.metric("s0: main, max from the dig on", Profiler_ZoneMaxMs("s0: main"), "ms");
        c.check("water entered the trench", trench > st->behind0 + 2.0, std::to_string(trench - st->behind0));
        c.check("it reached the far end", end > 0.2, std::to_string(end));
        c.grab("after_dig");
        return true;
    });
    s.step("the hole on the other bank stays dry", 600.0, [st](ScenarioCtx& c) {
        Hold(c, *st);
        const Site& k = st->at;
        const PlanetField& f = *c.field;
        if (!st->still(c, *c.body, At(f, k, 0, k.halfWidth + 4.0f, k.bed + 1.0f))) return false; // the trench's water, still
        const float alt = st->holeBed + 0.7f;
        s0spot::Sample hole;
        if (!c.check("S0 answers in the hole", s0world::Query(*c.body, At(f, k, st->holeS, -(k.halfWidth + 3.0f), alt), hole))) return true;
        const float bed = alt + hole.bedM - hole.heightM, depth = std::isnan(hole.surfM) ? 0.0f : hole.surfM - hole.bedM;
        c.metric("other bank's hole: water depth", depth, "m");
        c.check("the hole is dug under the river's surface", bed < st->riverSurf - 0.2f, TextFormat("bed %.2f m, river %.2f m", bed, st->riverSurf));
        c.check("the hole on the other bank stays dry", depth < 0.02f, TextFormat("%.3f m", depth));
        return true;
    });
    EndStep(s, st);
}

namespace {

struct Cost {
    Vector3 ground{};
    Plot* plot = nullptr;
    int next = 0, ones = 0;
    double mark = 0;
};

void Zones(ScenarioCtx& c, const std::string& when) {
    for (const char* z : { "s0: main", "s0: placed parts", "gu: s0world", "s0: tick" }) { // the last on a worker (#6092: at most +1 ms)
        c.metric(when + ": " + z + ", max", Profiler_ZoneMaxMs(z), "ms");
        c.metric(when + ": " + z + ", mean", Profiler_ZoneMeanMs(z), "ms");
    }
}

} // namespace

// Numbers only (the times mean something at -O3): no timing check.
SCENARIO("world/s0-window-parts-cost") {
    s.tags = { "world", "water" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.timeout = 900.0;
    s.record = false;
    auto st = std::make_shared<Cost>();
    s.step("4100 blocks before S0 is on", 200.0, [st](ScenarioCtx& c) {
        *st = Cost{};
        c.waitingFor("an idle world");
        if (c.t < 3.0 || !WorldIdle()) return false;
        const Vector3 d = c.spawnDirLocal();
        st->ground = Vector3Scale(d, c.field->radius + c.field->elevation(d) + 0.5f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        st->plot = c.body->plots->found(st->ground);
        if (!c.check("a plot", st->plot != nullptr)) { c.fail("no plot"); return true; }
        int placed = 0;
        auto put = [&](int x, int y, int z) { placed += st->plot->place(Part{ PartType::Cube, { x, y, z }, 0, 0 }) >= 0; };
        for (int x = 0; x < 50; ++x)
            for (int z = 0; z < 50; ++z) put(x + 4, 0, z + 4); // a 25 m floor beside the player
        for (int y = 1; y <= 8; ++y)
            for (int q = 0; q < 50; ++q) { put(q + 4, y, 4); put(q + 4, y, 53); put(4, y, q + 4); put(53, y, q + 4); }
        c.metric("blocks placed", placed, "");
        c.check("all the blocks are placed", placed == 50 * 50 + 8 * 196, std::to_string(placed)); // the corners once
        return true;
    });
    s.step("settle", 200.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.t < 5.0 || !WorldIdle()) return false;
        if (s0world::Only()) {
            c.note("skipped \"no window yet\": S0 is already on (S0-only)");
        } else {
            c.check("no window yet", !s0world::Active());
        }
        Profiler_Enable(true);
        Profiler_Reset();
        s0world::SetWorldSetting(true);
        return true;
    });
    s.step("the first window", 600.0, [](ScenarioCtx& c) {
        const s0world::World* w = s0world::Active();
        c.waitingForWall("the S0 window");
        if (!w || !w->view().now || w->view().now->tick < 40) return false;
        c.metric("first window: seconds to tick 40", c.wall, "s"); // wall-clock: a metric
        Zones(c, "first window");
        return true;
    });
    s.step("one block at a time", 120.0, [st](ScenarioCtx& c) {
        if (c.t < 3.0) return false;
        if (st->ones == 0 && st->mark == 0) { Profiler_Reset(); st->mark = c.t; return false; }
        if (c.t - st->mark < 0.5) return false;
        if (st->ones < 20) {
            c.check("block " + std::to_string(st->ones), st->plot->place(Part{ PartType::Cube, { 10 + 2 * st->ones, 9, 4 }, 0, 0 }) >= 0);
            ++st->ones;
            st->mark = c.t;
            return false;
        }
        Zones(c, "20 single blocks");
        const int64_t err = MassErrorUm();
        c.check("exact mass", err == 0, std::to_string(err));
        // nothing was dug: every changed column is one with parts, and the 25 x 25 m floor covers at least 625
        const s0world::World* w = s0world::Active();
        const size_t changed = w && w->site() ? w->site()->changedColumns() : 0;
        c.metric("columns with parts in S0", (double)changed, "");
        c.check("the parts reached S0 water", changed >= 625, std::to_string(changed));
        st->mark = 0;
        return true;
    });
    s.step("10 s without an edit", 120.0, [st](ScenarioCtx& c) {
        if (st->mark == 0) { Profiler_Reset(); st->mark = c.t + 10.0; return false; }
        if (c.t < st->mark) return false;
        Zones(c, "no edits");
        st->mark = 0;
        return true;
    });
    s.step("a burst of 384 blocks", 120.0, [st](ScenarioCtx& c) {
        if (st->mark == 0) {
            Profiler_Reset();
            int placed = 0;
            for (int z = 0; z < 8; ++z)
                for (int x = 0; x < 50; ++x) placed += st->plot->place(Part{ PartType::Cube, { x + 4, 1, z * 5 + 9 }, 0, 0 }) >= 0; // rooms' walls on the floor; 16 of the 400 cells are in the outer walls already
            c.check("the burst is placed", placed == 384, std::to_string(placed));
            st->mark = c.t + 10.0;
            return false;
        }
        if (c.t < st->mark) return false;
        Zones(c, "burst");
        const int64_t err = MassErrorUm();
        c.check("exact mass after the burst", err == 0, std::to_string(err));
        s0world::Reset();
        s0world::SetWorldSetting(false);
        return true;
    });
}

namespace {

constexpr float kWalkMs = 6.0f;                  // the walk downstream
constexpr float kPastM = 40.0f;                  // it ends this far past the old edge: the edge is inside the window then
// the strips at the old edge; the river watched down from it. What leaves the window goes downhill up to kEdgeReach (64) columns
// from it, which down a slanting river is more than 64 m of river
constexpr float kBandM = 8.0f, kReachM = 128.0f;
// The strips are as wide as the path's widest half width (33 to 46 m seen), so their "mean river depth" takes in shallow sides.
constexpr float kHoldM = 3.5f;                   // the pool this deep 4 m upstream of the wall, then it breaks
constexpr double kFloodS = 360.0, kLogS = 20.0;  // water time the flood has to arrive past the old edge; looked at this often

struct Col { int i = 0, j = 0; int64_t genUm = 0; }; // a region column of the river and its generated water

struct Reading {
    double inside = 0, outside = 0;  // mean water depth of the river's columns, kBandM each side of the old edge, m
    double down = 0;                 // water over the generated in the river down from the old edge (kReachM), m^3
    // water over the generated in the stored columns round the window of the start, m^3. Not the site's total less the window:
    // that total takes in a column's generated water the first time the column is stored
    double over = 0;
    double left = 0, sourced = 0;    // the site's ledger, m^3
    int loaded = 0;                  // columns of the two strips the window simulates
    bool moved = false;              // the window is not where it was at the start
    double window = 0, reach = 0;    // all the water in the window; of it in the river from the wall down to the old edge, m^3
};

struct Walk {
    std::vector<Vector3> path;  // the river from the wall down, a point every 2 m (body-local directions)
    float edgeS = 0;            // m along it where it leaves the window of the start
    int x0 = 0, y0 = 0, window = 0;
    std::vector<Col> in, out, down, reach, ring; // reach: the river's columns in the window, from the wall down to the old edge
    double nextLog = 0;
    Reading natural, held, flood, after;
    double mark = 0;
    int64_t tick0 = 0, tick0After = 0;
};

// Point s metres down the path.
Vector3 PathDir(const Walk& w, float s) {
    const float at = std::clamp(s / 2.0f, 0.0f, (float)w.path.size() - 1.001f);
    const int n = (int)at;
    return Vector3Normalize(Vector3Lerp(w.path[(size_t)n], w.path[(size_t)n + 1], at - (float)n));
}
float Surface(const PlanetField& f, const Walk& w, float s) { return f.elevation(PathDir(w, s), 0.0f); }
Vector3 OnPath(const PlanetField& f, const Walk& w, float s, float up) {
    return Vector3Scale(PathDir(w, s), f.radius + Surface(f, w, s) + up);
}

// Follows the river down from the wall until kReachM past where it leaves the window, and lists the strips' columns.
bool Trace(ScenarioCtx& c, const Site& k, Walk& w) {
    const PlanetField& f = *c.field;
    const RiverNetwork* net = f.rivers();
    const RiverNetwork::NaturalScope natural;
    s0world::Wait();
    const s0world::World* world = s0world::Active();
    if (!world || !world->view().now) return false;
    const s0world::View v = world->view();
    const s0world::Anchor a = v.anchor;
    w.x0 = v.originX, w.y0 = v.originY, w.window = v.window;
    auto column = [&](Vector3 d, float& x, float& y) {
        const float up = Vector3DotProduct(d, a.up);
        x = a.radius * Vector3DotProduct(d, a.east) / up + 0.5f * (float)v.regionNx;
        y = a.radius * Vector3DotProduct(d, a.north) / up + 0.5f * (float)v.regionNy;
    };
    Vector3 p = k.c, dir = k.down;
    w.path = { p };
    w.edgeS = -1.0f;
    float halfWidth = k.halfWidth;
    for (int n = 1; n < 400 && (w.edgeS < 0 || 2.0f * (float)n < w.edgeS + kReachM + 8.0f); ++n) {
        const Vector3 ahead = Vector3Normalize(Vector3Add(p, Vector3Scale(dir, 2.0f / f.radius)));
        const Vector3 across = Vector3Normalize(Vector3CrossProduct(dir, ahead));
        float best = 1e30f;
        Vector3 next = ahead;
        RiverNetwork::Hit at;
        for (float t = -2.0f; t <= 2.0f; t += 0.25f) {
            const Vector3 q = Vector3Normalize(Vector3Add(ahead, Vector3Scale(across, t / f.radius)));
            const RiverNetwork::Hit h = net->nearest(q, 40.0f);
            if (h.found && h.dist < best) best = h.dist, next = q, at = h;
        }
        if (best > 8.0f) return false;
        const Vector3 went = Vector3Subtract(next, p);
        dir = Vector3Normalize(Vector3Add(Vector3Normalize(Vector3Subtract(went, Vector3Scale(next, Vector3DotProduct(went, next)))), dir));
        p = next;
        w.path.push_back(p);
        halfWidth = std::max(halfWidth, at.halfWidth);
        float x, y;
        column(p, x, y);
        if (w.edgeS < 0 && (x < (float)w.x0 + 1 || y < (float)w.y0 + 1 || x >= (float)(w.x0 + w.window - 1) || y >= (float)(w.y0 + w.window - 1)))
            w.edgeS = 2.0f * (float)n;
    }
    if (w.edgeS < 0) return false;

    s0world::Region region; // the planet's source as the site has it: what a column never visited holds
    std::string why;
    const s0world::Job job = s0world::PlanetMaker()(*c.body, a);
    if (!job || !job(region, why)) { c.note("no source: " + why); return false; }
    std::vector<s0sites::Column> chunk(s0sites::kChunk * s0sites::kChunk);
    int cx = -1, cy = -1;
    auto generated = [&](int i, int j) {
        if (i / s0sites::kChunk != cx || j / s0sites::kChunk != cy) {
            cx = i / s0sites::kChunk, cy = j / s0sites::kChunk;
            region.source->chunk(cx, cy, chunk.data());
        }
        return (int64_t)chunk[(size_t)(j % s0sites::kChunk * s0sites::kChunk + i % s0sites::kChunk)].depthUm;
    };
    float ex, ey;
    column(PathDir(w, w.edgeS), ex, ey);
    const int reach = (int)kReachM + 8;
    for (int j = (int)ey - reach; j <= (int)ey + reach; ++j)
        for (int i = (int)ex - reach; i <= (int)ex + reach; ++i) {
            if (i < 0 || j < 0 || i >= v.regionNx || j >= v.regionNy) continue;
            const float x = (float)i + 0.5f - 0.5f * (float)v.regionNx, y = (float)j + 0.5f - 0.5f * (float)v.regionNy;
            const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(a.up, a.radius), Vector3Add(Vector3Scale(a.east, x), Vector3Scale(a.north, y))));
            float dist = 1e30f, s = 0;
            for (size_t n = 0; n < w.path.size(); ++n)
                if (const float m = Vector3Distance(d, w.path[n]) * f.radius; m < dist) dist = m, s = 2.0f * (float)n;
            if (dist > halfWidth) continue;
            const bool inWindow = i > w.x0 && j > w.y0 && i < w.x0 + w.window - 1 && j < w.y0 + w.window - 1;
            const Col col{ i, j, generated(i, j) };
            if (inWindow && s >= w.edgeS - kBandM && s < w.edgeS) w.in.push_back(col);
            if (!inWindow && s >= w.edgeS && s <= w.edgeS + kBandM) w.out.push_back(col);
            if (!inWindow && s >= w.edgeS && s <= w.edgeS + kReachM) w.down.push_back(col);
        }
    for (int j = w.y0; j < w.y0 + w.window; ++j)
        for (int i = w.x0; i < w.x0 + w.window; ++i) {
            const float x = (float)i + 0.5f - 0.5f * (float)v.regionNx, y = (float)j + 0.5f - 0.5f * (float)v.regionNy;
            const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(a.up, a.radius), Vector3Add(Vector3Scale(a.east, x), Vector3Scale(a.north, y))));
            float dist = 1e30f, s = 0;
            for (size_t n = 0; n < w.path.size(); ++n)
                if (const float m = Vector3Distance(d, w.path[n]) * f.radius; m < dist) dist = m, s = 2.0f * (float)n;
            if (dist <= halfWidth && s > 0 && s < w.edgeS) w.reach.push_back(Col{ i, j, 0 }); // loaded: no generated depth needed
        }
    for (int j = std::max(0, w.y0 - s0sites::kEdgeReach); j < std::min(v.regionNy, w.y0 + w.window + s0sites::kEdgeReach); ++j)
        for (int i = std::max(0, w.x0 - s0sites::kEdgeReach); i < std::min(v.regionNx, w.x0 + w.window + s0sites::kEdgeReach); ++i)
            if (i < w.x0 || j < w.y0 || i >= w.x0 + w.window || j >= w.y0 + w.window) w.ring.push_back(Col{ i, j, generated(i, j) });
    char t[200];
    snprintf(t, sizeof t, "the river leaves the window %.0f m down from the wall; strips %zu columns inside, %zu outside; %zu columns of it watched past the edge",
             w.edgeS, w.in.size(), w.out.size(), w.down.size());
    c.note(t);
    return !w.in.empty() && !w.out.empty();
}

Reading Measure(const Walk& w) {
    Reading r;
    s0world::Wait();
    const s0sites::Site& site = *s0world::Active()->site();
    auto water = [&](const Col& col) {
        const int64_t um = site.waterUm(col.i, col.j);
        return um < 0 ? col.genUm : um; // never visited: its generated water
    };
    for (const Col& col : w.in) r.inside += (double)water(col) * 1e-6 / (double)w.in.size(), r.loaded += site.loaded(col.i, col.j);
    for (const Col& col : w.out) r.outside += (double)water(col) * 1e-6 / (double)w.out.size(), r.loaded += site.loaded(col.i, col.j);
    for (const Col& col : w.down) r.down += (double)(water(col) - col.genUm) * 1e-6;
    for (const Col& col : w.ring)
        if (!site.loaded(col.i, col.j)) r.over += (double)(water(col) - col.genUm) * 1e-6;
    for (int y = site.originY(); y < site.originY() + site.config().window; ++y)
        for (int x = site.originX(); x < site.originX() + site.config().window; ++x)
            if (site.loaded(x, y)) r.window += (double)site.waterUm(x, y) * 1e-6;
    r.left = (double)site.ledger().leftEdges * 1e-6;
    r.sourced = (double)site.ledger().sourced * 1e-6;
    for (const Col& col : w.reach)
        if (site.loaded(col.i, col.j)) r.reach += (double)water(col) * 1e-6;
    return r;
}

Reading Read(ScenarioCtx& c, const Walk& w, const std::string& when) {
    Reading r = Measure(w);
    const s0world::View v = s0world::Active()->view();
    c.metric(when + ": window moved east", v.originX - w.x0, "columns");
    c.metric(when + ": window moved north", v.originY - w.y0, "columns");
    r.moved = v.originX != w.x0 || v.originY != w.y0;
    c.metric(when + ": river depth inside the old edge", r.inside, "m");
    c.metric(when + ": river depth outside the old edge", r.outside, "m");
    c.metric(when + ": water over the generated, down from the old edge", r.down, "m3");
    return r;
}

// Two pictures where the river leaves the window of the start: from upstream of that line looking down it, then from past it
// looking back. The player, and so the window, goes with the camera.
void EdgeShots(ScenarioDef& s, const std::shared_ptr<State>& st, const std::shared_ptr<Walk>& w, const std::string& when) {
    for (const bool back : { false, true })
        s.step(when + (back ? ": the old edge from downstream" : ": the old edge from upstream"), 200.0, [st, w, when, back](ScenarioCtx& c) {
            const PlanetField& f = *c.field;
            const float from = back ? 22.0f : -22.0f; // m along the river from the line
            State view; // not the scenario's: its eye is where the other steps are
            view.eye = OnPath(f, *w, w->edgeS + from, 14.0f);
            view.look = OnPath(f, *w, w->edgeS - 0.25f * from, 0.0f);
            Hold(c, view);
            c.waitingFor("an idle world");
            if (c.t < 2.0 || !WorldIdle()) return false;
            c.grab(when + (back ? "_from_downstream" : "_from_upstream"));
            return true;
        });
}

} // namespace

// (#6047) The dam breaks inside the window, the water goes past its edge into the store, the player walks after it and the
// river past the old edge is simulated by S0, wet and moving. Moved by the scenario's camera, not by walking physics; the window goes
// with the camera, so the pictures of the old edge are of where it was (before the wall, and after the walk).
SCENARIO("world/s0-dam-walk") {
    Common(s);
    auto st = std::make_shared<State>();
    auto w = std::make_shared<Walk>();
    ArriveSteps(s, st, 14.0f, -12.0f, 9.0f, -4.0f, 1.0f);
    s.step("the river down to the window's edge", 60.0, [st, w](ScenarioCtx& c) {
        Hold(c, *st);
        *w = Walk{};
        if (!c.check("the river leaves the window and can be followed", Trace(c, st->at, *w))) { c.fail("no path"); return true; }
        return true;
    });
    EdgeShots(s, st, w, "before");
    s.step("back at the dam's site, the water as generated", 30.0, [st](ScenarioCtx& c) {
        Hold(c, *st);
        s0world::Reset(); // the pictures moved the window: a new one, as at the start
        st->tick0 = 0;
        return true;
    });
    SettleSteps(s, st);
    s.step("the river at the old edge", 60.0, [st, w](ScenarioCtx& c) {
        Hold(c, *st);
        const float edge = w->edgeS;
        *w = Walk{};
        if (!c.check("the river can be followed again", Trace(c, st->at, *w))) { c.fail("no path"); return true; }
        c.check("it leaves the window where it did", std::fabs(w->edgeS - edge) < 4.0f, TextFormat("%.0f m, was %.0f", w->edgeS, edge));
        w->natural = Read(c, *w, "natural");
        c.check("there is a river at the old edge", w->natural.inside > 0.05 && w->natural.outside > 0.05,
                TextFormat("%.3f in, %.3f out", w->natural.inside, w->natural.outside));
        return true;
    });
    s.step("place the wall", 60.0, [st](ScenarioCtx& c) {
        Hold(c, *st);
        st->atWall0 = DepthAt(st->at, -4.0f);
        st->behind0 = Behind(st->at);
        if (!PlaceWall(c, *st)) return true;
        st->tick0 = Ticks();
        return true;
    });
    s.step("the pool fills", 600.0, [st](ScenarioCtx& c) {
        Hold(c, *st);
        Hurry(c, 10);
        const double simS = (double)(Ticks() - st->tick0) * 0.025, depth = DepthAt(st->at, -4.0f);
        if ((depth < kHoldM || simS < 45.0) && simS < 150.0) return false;
        const double pool = Behind(st->at) - st->behind0;
        c.metric("water time to fill", simS, "s");
        c.metric("pool: water gained behind the wall", pool, "m3");
        c.metric("pool: depth 4 m upstream", depth, "m");
        c.check("a pool stands behind the wall", pool > 100.0 && depth > st->atWall0 + 1.0, TextFormat("%.1f m3, %.2f m", pool, depth));
        return true;
    });
    s.step("the dam breaks", 30.0, [st, w](ScenarioCtx& c) {
        Hold(c, *st);
        w->held = Read(c, *w, "held");
        c.check("the window has not moved while the pool filled", !w->held.moved);
        int out = 0;
        for (const std::vector<int>& stack : st->stacks)
            for (int p : stack) out += st->wall->remove(p);
        c.metric("blocks taken out of the wall", out, "");
        w->tick0 = Ticks();
        w->nextLog = 0;
        return true;
    });
    // With river friction (#6008) the reach below the dam, drained while the pool filled, takes the pool first and the river at
    // its exit carries about its own flow until then: the step waits until the flood's water is down the river past the edge.
    s.step("the flood goes past the old edge", 600.0, [st, w](ScenarioCtx& c) {
        Hold(c, *st);
        Hurry(c, 10);
        const double simS = (double)(Ticks() - w->tick0) * 0.025;
        if (simS < w->nextLog) return false;
        w->nextLog += kLogS;
        const Reading& a = w->held;
        const Reading n = Measure(*w);
        // what went out of the window: what left for good at the river's exit and what stands over the generated outside
        const double passed = (n.left - a.left) + (n.over - a.over), own = n.sourced - a.sourced;
        const bool out = passed > 500.0 && n.over > a.over + 50.0, holds = n.down > a.down + 20.0;
        char t[300];
        snprintf(t, sizeof t, "flood +%.0f s water: out of the window %.1f m3 (over the generated outside %.1f, left %.1f), inflow %.1f; pool %.1f m3, "
                 "river below the wall %.1f, window %.1f; depth inside %.3f outside %.3f m, down %.1f m3", simS, passed, n.over - a.over, n.left - a.left,
                 own, Behind(st->at), n.reach, n.window, n.inside, n.outside, n.down);
        c.note(t);
        if (!(out && holds) && simS < kFloodS) return false;
        w->flood = Read(c, *w, "flood");
        c.check("the window has not moved in the flood", !w->flood.moved);
        const Reading& b = w->flood;
        c.metric("flood: water time", simS, "s");
        c.metric("flood: water out of the window since the break", passed, "m3");
        c.metric("flood: the river's inflow in that time", own, "m3");
        c.metric("flood: of it left for good (ledger)", b.left - a.left, "m3");
        c.metric("flood: of it over the generated outside", b.over - a.over, "m3");
        c.check("flood water passed the old edge", out, TextFormat("%.1f m3 out, %.1f of it over the generated outside", passed, b.over - a.over));
        c.check("the river down from the old edge holds more", holds, TextFormat("%.1f m3 from %.1f", b.down, a.down));
        return true;
    });
    s.step("walk downstream past the old edge", 600.0, [st, w](ScenarioCtx& c) {
        const float at = std::min(kWalkMs * (float)c.t, w->edgeS + kPastM);
        st->eye = OnPath(*c.field, *w, at, 5.0f);
        st->look = OnPath(*c.field, *w, at + 15.0f, 0.5f);
        Hold(c, *st);
        if (at < w->edgeS + kPastM) { w->mark = c.t; return false; }
        c.waitingFor("the window round the player");
        if (c.t - w->mark < 5.0 || !WorldIdle()) return false;
        s0world::Wait();
        const s0sites::Site* site = s0world::Active()->site();
        if (!site || site->building()) return false;
        c.grab("walked_past");
        return true;
    });
    s.step("the river past the old edge", 100.0, [st, w](ScenarioCtx& c) {
        Hold(c, *st);
        Hurry(c, 10);
        if (!w->tick0After) w->tick0After = Ticks();
        if (Ticks() - w->tick0After < 1200) return false; // 30 s of water: the new window's inflow reaches the old edge
        w->after = Read(c, *w, "after the walk");
        const s0world::World* world = s0world::Active();
        c.check("the window moved with the walk", w->after.moved);
        const Reading& r = w->after;
        c.check("the window simulates both sides of the old edge", r.loaded == (int)(w->in.size() + w->out.size()),
                TextFormat("%d of %zu", r.loaded, w->in.size() + w->out.size()));
        // simulated now, so against the simulated river of the start (inside the edge, not the same place), not the generated
        // depth outside. This and the current below show wet, moving water only: stored water still draining would pass them
        // too, so neither shows that the river there is supplied from upstream.
        c.check("the river past the old edge is wet", r.outside > 0.5 * w->natural.inside,
                TextFormat("%.3f m, simulated at the start %.3f", r.outside, w->natural.inside));
        // the current down the river past the old edge, at the columns' middle just over their bed
        double speed = 0;
        int wet = 0;
        for (float s = w->edgeS + 2.0f; s <= w->edgeS + 20.0f; s += 2.0f) {
            const Vector3 down = Vector3Normalize(Vector3Subtract(PathDir(*w, s + 2.0f), PathDir(*w, s - 2.0f)));
            s0spot::Sample smp;
            for (float up = -1.0f; up <= 2.0f; up += 0.1f)
                if (world->Query(*c.body, OnPath(*c.field, *w, s, up), smp) && smp.underwater) {
                    speed += Vector3DotProduct(smp.velocity, down);
                    ++wet;
                    break;
                }
        }
        c.metric("after the walk: current down the river past the old edge", wet ? speed / wet : 0.0, "m/s");
        c.check("water moves down the river there", wet >= 5 && speed / wet > 0.1, TextFormat("%d wet points, %.2f m/s", wet, wet ? speed / wet : 0.0));
        return true;
    });
    EdgeShots(s, st, w, "after");
    EndStep(s, st);
}
