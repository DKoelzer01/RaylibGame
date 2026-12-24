// (#5863) world/s0-window-dam, -dig and -parts-cost: placed blocks and terrain digs in the S0 WALKING window (s0world over
// the planet's own ground: no test spot, no made-up source). dam: a wall of placed blocks across a small natural river,
// the water rises behind it, one block comes out, then more until water passes. dig: a trench from the river into its bank.
// parts-cost: the main thread's S0 time when the window is first built round a few thousand placed blocks, and when one
// more is placed. The dam and dig hold the camera and cue a recording (--record-on-cue) for a clip.
#include "scenario.h"
#include "player.h"
#include "plots.h"
#include "profiler.h"
#include "rivers.h"
#include "s0sites.h"
#include "s0terrain.h"
#include "swe_tier.h"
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
#include <string>
#include <vector>

namespace {

constexpr float kCrestM = 4.5f;   // a site's banks reach this far over the river bed under the wall
// The wall's top over that bed. The pool keeps rising while the reach below drains (some 35 s of water): a 4.5 m wall was
// overtopped by then. The side walls go on this far past the site's pool, so it doesn't run round their ends either.
constexpr float kTopM = 6.0f, kMoreSideM = 12.0f;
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
};

struct State {
    Site at;
    Plot* wall = nullptr;
    std::vector<std::vector<int>> stacks; // the wall's parts by cell across, bottom up
    std::vector<int> cellY;               // the first cell over the ground in each stack
    double behind0 = 0, below0 = 0, below = 0, atWall0 = 0, lastLog = -1.0;
    int64_t tick0 = 0;
    int removed = 0, passedAt = 0;        // stacks taken out; how many it took for water to pass
    double mark = 0, markBelow = 0;
    Vector3 eye{}, look{};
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

// Water of the window's columns whose middle is in s [s0, s1) x t [t0, t1), m^3 (a column is 1 m^2). Waits for the step.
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
            const float s = Vector3DotProduct(d, k.down) / up * v.anchor.radius, t = Vector3DotProduct(d, k.across) / up * v.anchor.radius;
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


// (#5863, board 9106) throwaway: the columns of the window round (s, t), heights over the bed at the wall.
template <class F> void Columns9106(const Site& k, F&& f) {
    s0world::Wait();
    const s0world::World* w = s0world::Active();
    if (!w || !w->site() || !w->site()->window() || !w->view().now) return;
    const s0world::View v = w->view();
    const swe::Hybrid& h = *w->site()->window();
    for (int j = 0; j < v.window; ++j)
        for (int i = 0; i < v.window; ++i) {
            const int ri = v.originX + i, rj = v.originY + j;
            const float x = (float)ri + 0.5f - 0.5f * (float)v.regionNx, y = (float)rj + 0.5f - 0.5f * (float)v.regionNy;
            const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(v.anchor.up, v.anchor.radius),
                                                          Vector3Add(Vector3Scale(v.anchor.east, x), Vector3Scale(v.anchor.north, y))));
            const float up = Vector3DotProduct(d, k.c);
            if (up < 0.999f) continue;
            const float s = Vector3DotProduct(d, k.down) / up * v.anchor.radius, t = Vector3DotProduct(d, k.across) / up * v.anchor.radius;
            const float bed = v.floorRadius - v.anchor.radius + (float)h.bedUm(i, j) * 1e-6f - k.bed;
            f(ri, rj, s, t, bed, (float)std::max<int64_t>(0, w->site()->waterUm(ri, rj)) * 1e-6f, h.boxAt(i, j) >= 0);
        }
}

void Dump9106(const Site& k, const char* what, double at, float t0, float t1) {
    Columns9106(k, [&](int ri, int rj, float s, float t, float bed, float depth, bool box) {
        if (s >= -7.0f && s < 5.0f && t >= t0 && t < t1)
            printf("D9 %s %.2f ri %d rj %d s %.2f t %.2f bed %.3f depth %.3f box %d\n", what, at, ri, rj, s, t, bed, depth, (int)box);
    });
    fflush(stdout);
}

// Pool (s -8..-3), the water over the wall's columns (|s| < 1.2), and the water behind.
double Summary9106(const Site& k, const char* what, double at) {
    double pool = 0, over = 0, crest = 0, crestMax = -9, overDepthMax = 0;
    int np = 0, nw = 0, nwet = 0, nbox = 0;
    Columns9106(k, [&](int, int, float s, float t, float bed, float depth, bool box) {
        if (t < (float)k.tLo + 1.0f || t > (float)k.tHi - 1.0f) return;
        if (s >= -8.0f && s < -3.0f && depth > 1.0f) pool += bed + depth, ++np;
        if (std::fabs(s) < 1.2f && bed > 3.5f) {
            ++nw; crest += bed; crestMax = std::max(crestMax, (double)bed); nbox += box;
            if (depth > 0.001f) ++nwet, over += bed + depth, overDepthMax = std::max(overDepthMax, (double)depth);
        }
    });
    const double p = np ? pool / np : 0;
    printf("D9 sum %s %.1f pool %.3f wallcols %d crestbed mean %.3f max %.3f wet %d over-level %.3f overdepth max %.3f in3d %d behind %.1f below %.1f\n", what, at, p, nw,
           nw ? crest / nw : 0.0, crestMax, nwet, nwet ? over / nwet : 0.0, overDepthMax, nbox, Behind(k), Below(k));
    fflush(stdout);
    return p;
}

} // namespace

SCENARIO("world/s0-window-dam") {
    Common(s);
    auto st = std::make_shared<State>();
    ArriveSteps(s, st, 14.0f, -12.0f, 9.0f, -4.0f, 1.0f);
    s.step("place the wall", 60.0, [st](ScenarioCtx& c) {
        Hold(c, *st);
        const Site& k = st->at;
        const PlanetField& f = *c.field;
        st->behind0 = Behind(k);
        st->below0 = Below(k);
        st->below = DepthAt(k, 3.0f);
        st->atWall0 = DepthAt(k, -4.0f);
        c.metric("before the wall: depth 4 m upstream of its line", st->atWall0, "m");
        c.metric("before the wall: water behind its line", st->behind0, "m3");
        c.metric("before the wall: water below its line (40 m)", st->below0, "m3");
        c.metric("before the wall: depth 3 m below", st->below, "m");
        c.check("there is a river at the site", st->below > 0.05, std::to_string(st->below));
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        const Vector3 origin = At(f, k, 0, 0, k.bed);
        st->wall = c.body->plots->found(origin, k.down); // its x runs across the river
        if (!c.check("a plot for the wall", st->wall != nullptr)) { c.fail("no plot"); return true; }
        Plot& pl = *st->wall;
        const float originAlt = Vector3Length(origin) - f.radius;
        const float xt = Vector3DotProduct(Vector3Subtract(pl.toBody({ 1, 0, 0 }), pl.toBody({ 0, 0, 0 })), k.across);
        const float zs = Vector3DotProduct(Vector3Subtract(pl.toBody({ 0, 0, 1 }), pl.toBody({ 0, 0, 0 })), k.down);
        c.check("the plot's x is across the river", std::fabs(xt) > 0.95f && std::fabs(zs) > 0.95f, std::to_string(xt));
        const float signS = zs > 0 ? 1.0f : -1.0f;
        const float sign = xt > 0 ? 1.0f : -1.0f;
        const int k0 = (int)std::floor((sign > 0 ? (float)k.tLo : -(float)k.tHi) / kCellSize);
        const int k1 = (int)std::ceil((sign > 0 ? (float)k.tHi : -(float)k.tLo) / kCellSize);
        const int top = (int)std::ceil((k.bed + kTopM - originAlt) / kCellSize);
        int placed = 0, refusedParts = 0;
        for (int x = k0; x <= k1; ++x) {
            const float t = sign * ((float)x + 0.5f) * kCellSize;
            const float ground = Ground(f, k, 0, t);
            const int bottom = (int)std::floor((ground - originAlt) / kCellSize) - 2;
            std::vector<int> stack;
            for (int y = bottom; y < std::max(top, bottom + 1); ++y) {
                const int p = pl.place(Part{ PartType::Cube, { x, y, 0 }, 0, 0 });
                if (p < 0) ++refusedParts;
                else stack.push_back(p), ++placed;
            }
            st->stacks.push_back(stack);
            st->cellY.push_back((int)std::floor((ground - originAlt) / kCellSize + 0.5f) - bottom);
        }
        c.metric("blocks in the wall across", placed, "");
        // the side walls, upstream from the wall's two ends, only where the ground is under the wall's top
        const int across = placed;
        for (const int x : { k0, k1 })
            for (int z = 1; z <= (int)(((float)k.back + kMoreSideM) / kCellSize); ++z) {
                const float s = -((float)z + 0.5f) * kCellSize, t = sign * ((float)x + 0.5f) * kCellSize;
                const float ground = Ground(f, k, s, t);
                if (ground >= k.bed + kTopM) continue;
                const int cz = signS > 0 ? -z - 1 : z;
                for (int y = (int)std::floor((ground - originAlt) / kCellSize) - 2; y < top; ++y) {
                    const int p = pl.place(Part{ PartType::Cube, { x, y, cz }, 0, 0 });
                    if (p < 0) ++refusedParts;
                    else ++placed;
                }
            }
        c.metric("blocks in the side walls", placed - across, "");
        c.check("every block placed", refusedParts == 0, std::to_string(refusedParts));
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
        c.note(gain > kStillM3 ? "one block out: water passes" : "one block out: NOTHING passes (a 1 m column stays solid while any block overlaps it)");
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
        c.check("water goes through the gap", gain > 10.0 && depth > 0.1, std::to_string(gain));
        c.grab("gap");
        return true;
    });
    EndStep(s, st);
}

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
        c.metric("s0: main, max from the dig on", Profiler_ZoneMaxMs("s0: main"), "ms");
        c.check("water entered the trench", trench > st->behind0 + 2.0, std::to_string(trench - st->behind0));
        c.check("it reached the far end", end > 0.2, std::to_string(end));
        c.grab("after_dig");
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
    for (const char* z : { "s0: main", "s0: placed parts", "gu: s0world" })
        c.metric(when + ": " + z + ", max", Profiler_ZoneMaxMs(z), "ms");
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
        c.check("no window yet", !s0world::Active());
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
        c.metric("20 single blocks: s0: placed parts, mean", Profiler_ZoneMeanMs("s0: placed parts"), "ms");
        const int64_t err = MassErrorUm();
        c.check("exact mass", err == 0, std::to_string(err));
        // nothing was dug: every changed column is one with parts, and the 25 x 25 m floor covers at least 625
        const s0world::World* w = s0world::Active();
        const size_t changed = w && w->site() ? w->site()->changedColumns() : 0;
        c.metric("columns with parts in S0", (double)changed, "");
        c.check("the parts reached S0 water", changed >= 625, std::to_string(changed));
        s0world::Reset();
        s0world::SetWorldSetting(false);
        return true;
    });
}

SCENARIO("world/s0-window-dam9106") {
    Common(s);
    auto st = std::make_shared<State>();
    ArriveSteps(s, st, 14.0f, -12.0f, 9.0f, -4.0f, 1.0f);
    s.step("place the wall", 60.0, [st](ScenarioCtx& c) {
        Hold(c, *st);
        const Site& k = st->at;
        const PlanetField& f = *c.field;
        st->behind0 = Behind(k);
        st->below0 = Below(k);
        st->below = DepthAt(k, 3.0f);
        st->atWall0 = DepthAt(k, -4.0f);
        c.metric("before the wall: depth 4 m upstream of its line", st->atWall0, "m");
        c.metric("before the wall: water behind its line", st->behind0, "m3");
        c.metric("before the wall: water below its line (40 m)", st->below0, "m3");
        c.metric("before the wall: depth 3 m below", st->below, "m");
        c.check("there is a river at the site", st->below > 0.05, std::to_string(st->below));
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        const Vector3 origin = At(f, k, 0, 0, k.bed);
        st->wall = c.body->plots->found(origin, k.down); // its x runs across the river
        if (!c.check("a plot for the wall", st->wall != nullptr)) { c.fail("no plot"); return true; }
        Plot& pl = *st->wall;
        const float originAlt = Vector3Length(origin) - f.radius;
        const float xt = Vector3DotProduct(Vector3Subtract(pl.toBody({ 1, 0, 0 }), pl.toBody({ 0, 0, 0 })), k.across);
        const float zs = Vector3DotProduct(Vector3Subtract(pl.toBody({ 0, 0, 1 }), pl.toBody({ 0, 0, 0 })), k.down);
        c.check("the plot's x is across the river", std::fabs(xt) > 0.95f && std::fabs(zs) > 0.95f, std::to_string(xt));
        const float signS = zs > 0 ? 1.0f : -1.0f;
        const float sign = xt > 0 ? 1.0f : -1.0f;
        const int k0 = (int)std::floor((sign > 0 ? (float)k.tLo : -(float)k.tHi) / kCellSize);
        const int k1 = (int)std::ceil((sign > 0 ? (float)k.tHi : -(float)k.tLo) / kCellSize);
        const int top = (int)std::ceil((k.bed + 4.5f - originAlt) / kCellSize);
        int placed = 0, refusedParts = 0;
        for (int x = k0; x <= k1; ++x) {
            const float t = sign * ((float)x + 0.5f) * kCellSize;
            const float ground = Ground(f, k, 0, t);
            const int bottom = (int)std::floor((ground - originAlt) / kCellSize) - 2;
            std::vector<int> stack;
            for (int y = bottom; y < std::max(top, bottom + 1); ++y) {
                const int p = pl.place(Part{ PartType::Cube, { x, y, 0 }, 0, 0 });
                if (p < 0) ++refusedParts;
                else stack.push_back(p), ++placed;
            }
            st->stacks.push_back(stack);
            st->cellY.push_back((int)std::floor((ground - originAlt) / kCellSize + 0.5f) - bottom);
        }
        c.metric("blocks in the wall across", placed, "");
        // the side walls, upstream from the wall's two ends, only where the ground is under the wall's top
        const int across = placed;
        for (const int x : { k0, k1 })
            for (int z = 1; z <= (int)(((float)k.back + kMoreSideM) / kCellSize); ++z) {
                const float s = -((float)z + 0.5f) * kCellSize, t = sign * ((float)x + 0.5f) * kCellSize;
                const float ground = Ground(f, k, s, t);
                if (ground >= k.bed + 4.5f) continue;
                const int cz = signS > 0 ? -z - 1 : z;
                for (int y = (int)std::floor((ground - originAlt) / kCellSize) - 2; y < top; ++y) {
                    const int p = pl.place(Part{ PartType::Cube, { x, y, cz }, 0, 0 });
                    if (p < 0) ++refusedParts;
                    else ++placed;
                }
            }
        c.metric("blocks in the side walls", placed - across, "");
        c.check("every block placed", refusedParts == 0, std::to_string(refusedParts));
        printf("D9 wall top %.3f over bed; halfwidth %.2f tLo %d tHi %d originAlt-bed %.3f\n", originAlt + top * kCellSize - k.bed, k.halfWidth, k.tLo, k.tHi, originAlt - k.bed);
        st->tick0 = Ticks();
        return true;
    });
    s.step("rise over the crest", 1500.0, [st](ScenarioCtx& c) {
        Hold(c, *st);
        Hurry(c, 10);
        const Site& k = st->at;
        const double simS = (double)(Ticks() - st->tick0) * 0.025;
        if (st->lastLog >= 0 && simS - st->lastLog < 4.0) return false;
        st->lastLog = simS;
        const double pool = Summary9106(k, "rise", simS);
        if (pool > 4.6 && st->mark == 0) st->mark = simS;
        if (st->mark != 0 && simS - st->mark > 1.0 && st->removed == 0) st->removed = 1, Dump9106(k, "crest", simS, -3.0f, 3.0f);
        return (st->mark != 0 && simS - st->mark > 60.0) || simS > 500.0;
    });
    s.step("open a 4 m gap", 60.0, [st](ScenarioCtx& c) {
        Hold(c, *st);
        const Site& k = st->at;
        Dump9106(k, "before", 0.0, -5.0f, 5.0f);
        Summary9106(k, "before", 0.0);
        const int mid = (int)st->stacks.size() / 2;
        printf("D9 gap stacks %d..%d of %d\n", mid - 4, mid + 3, (int)st->stacks.size());
        for (int at = mid - 4; at < mid + 4; ++at)
            if (at >= 0 && at < (int)st->stacks.size())
                for (int p : st->stacks[at]) st->wall->remove(p);
        st->tick0 = Ticks();
        st->lastLog = -1.0;
        return true;
    });
    s.step("water goes through", 300.0, [st](ScenarioCtx& c) {
        Hold(c, *st);
        const Site& k = st->at;
        const double simS = (double)(Ticks() - st->tick0) * 0.025;
        if (simS - st->lastLog < 0.5) return false;
        st->lastLog = simS;
        Summary9106(k, "gap", simS);
        if (simS < 1.2 || (simS > 2.9 && simS < 3.6) || (simS > 5.9 && simS < 6.6) || simS > 11.6) Dump9106(k, "gap", simS, -5.0f, 5.0f);
        return simS > 12.0;
    });
    EndStep(s, st);
}
