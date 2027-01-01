// (#6504 time3) DIAG, never merged: the mine dig of diag/s0-6504-gate with nothing else in it, the same file on a plain
// staging build and on the solver branch. The dig is at window tick RAYLIBGAME_6504_DIGAT (default 900), the sealed rooms at window tick 600, so runs of
// different builds dig at the same tick. Prints come from s0world.cpp (D6504X per tick, D6504U with D6504_HASH=1).
#include "scenario.h"
#include "s0sites.h"
#include "s0source.h"
#include "s0spot.h"
#include "s0world.h"
#include "terraindeltas.h"
#include "voxel.h"
#include "worldtypes.h"
#include "world.h"
#include "weather.h"
#include "player.h"
#include "rivers.h"
#include "swe_tier.h"
#include "raymath.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>

namespace {

struct Pick {
    std::string what;
    Vector3 dir{};
};

Vector3 Offset(Vector3 d, float ex, float ny, float R) {
    const s0world::Anchor a = s0world::AnchorAt(Vector3Scale(d, R), R);
    return Vector3Normalize(Vector3Add(Vector3Scale(d, R), Vector3Add(Vector3Scale(a.east, ex), Vector3Scale(a.north, ny))));
}

bool PickLake(const PlanetField& f, float lo, float hi, Pick& out) {
    const RiverNetwork* net = f.rivers();
    for (int id = 0; id < net->lakeCount(); ++id) {
        const RiverNetwork::LakeInfo& L = net->lakeInfo(id);
        if (L.r < 20.0f || L.r > 90.0f || L.level < 3.0f || L.depth < lo) continue;
        const float step = std::max(3.0f, L.r / 12.0f);
        float best = 0.0f;
        Vector3 at{};
        for (float y = -L.r; y <= L.r; y += step)
            for (float x = -L.r; x <= L.r; x += step) {
                const Vector3 d = Offset(L.dir, x, y, f.radius);
                float level = 0, outside = 1;
                int got = -1;
                if (!net->lakeAt(d, level, outside, got) || got != id || outside > 0.0f) continue;
                const float depth = level - f.elevation(d, 0.0f);
                if (depth > best && depth <= hi) best = depth, at = d;
            }
        if (best < lo) continue;
        out = { TextFormat("lake %d, %.1f m deep", id, best), at };
        return true;
    }
    return false;
}

struct State {
    Pick p;
    s0source::Region reg{};
    int kI = 0, kJ = 0;
    double level = 0, bed = 0, t0 = 0, wall0 = 0;
    int mark0 = 0;
    long long digWin = -1;
} g;

long long WindowTick() {
    s0world::Wait();
    const s0world::World* w = s0world::Active();
    return w && w->site() && w->site()->window() ? (long long)w->site()->window()->tickNo() : -1;
}
int Tick() {
    const s0world::World* w = s0world::Active();
    return w && w->view().now ? (int)w->view().now->tick : 0;
}
void LookAtHole(ScenarioCtx& c) {
    const PlanetField& f = *c.field;
    const float ground = f.elevation(g.p.dir, 0.0f), level = (float)(g.level != 0 ? g.level : ground + 12.19);
    Vector3 side = g.p.dir;
    float low = 1e9f;
    for (int q = 0; q < 16; ++q) {
        const Vector3 d = Offset(g.p.dir, 14.0f * std::cos(q * 0.3926991f), 14.0f * std::sin(q * 0.3926991f), f.radius);
        const float h = f.elevation(d, 0.0f);
        if (h < low) low = h, side = d;
    }
    const Vector3 eye = Vector3Scale(side, f.radius + std::max(level, low) + 9.0f);
    const Vector3 target = Vector3Scale(g.p.dir, f.radius + level - 2.0f);
    c.camera(eye, target, side);
    Weather_Force((int)WeatherKind::Clear);
}
void Dig(ScenarioCtx& c, float depth, float ex, float radius) {
    const PlanetField& f = *c.field;
    const Vector3 d = Offset(s0source::ColumnDir(g.reg, g.kI, g.kJ, f.radius), ex, 0.0f, f.radius);
    TerrainEdit e{ Vector3Scale(d, f.radius + (float)g.bed - depth), radius, 0.0f };
    e.carve = true;
    ApplyTerrainEdit(*c.body, e, EditCause::Test);
}

} // namespace

SCENARIO("diag/s0-6504-hash") {
    s.tags = { "diag6504hash" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_WATER_S0", "1" }, { "RAYLIBGAME_WATER_S0_ONLY", "1" }, { "RAYLIBGAME_6504_C", "1" } };
    s.timeout = 3000.0;
    s.needsRender = true;
    s.record = false;
    s.step("site", 100.0, [](ScenarioCtx& c) {
        g = State{};
        g.wall0 = GetTime(); // wall-clock: a metric
        return c.check("a deep lake", PickLake(*c.field, 10.0f, 30.0f, g.p), g.p.what.c_str());
    });
    s.step("view", 900.0, [](ScenarioCtx& c) {
        LookAtHole(c);
        if (c.frame < 2) g.t0 = c.t;
        const s0world::World* w = s0world::Active();
        c.waitingFor("the window");
        if (!w || !w->view().now || c.t - g.t0 < 15.0 || !WorldIdle() || WindowTick() < 600) return false; // the rooms at a fixed tick too
        s0world::Wait();
        const PlanetField& f = *c.field;
        g.reg = s0source::FitRegion(f, w->view().anchor.up, s0world::kPlanetRegion, s0world::kPlanetRegion);
        if (!c.check("the hole column", s0source::ColumnOf(g.reg, g.p.dir, f.radius, g.kI, g.kJ))) return true;
        const double floorM = (double)w->view().floorRadius - f.radius;
        int64_t um = 0, bed = 0;
        w->site()->columnWater(g.kI, g.kJ, um, bed);
        g.bed = floorM + bed * 1e-6;
        g.level = g.bed + um * 1e-6;
        printf("D6504H start: %s; hole col (%d,%d) bed %.2f level %.2f origin (%d,%d) view tick %d window tick %lld\n", g.p.what.c_str(), g.kI, g.kJ,
               g.bed, g.level, w->site()->originX(), w->site()->originY(), Tick(), WindowTick());
        g.mark0 = Tick();
        for (float ex : { 0.0f, 4.0f, 8.0f }) Dig(c, 5.0f, ex, 3.0f); // the sealed rooms
        return true;
    });
    s.step("sealed", 900.0, [](ScenarioCtx& c) {
        LookAtHole(c);
        const char* e = std::getenv("RAYLIBGAME_6504_DIGAT");
        const long long at = e ? std::atoll(e) : 900, now = WindowTick();
        const s0world::World* w = s0world::Active();
        c.waitingFor("the dig tick");
        if (Tick() - g.mark0 < 200 || now < at || w->waitingBlocks() > 0) return false;
        s0world::Wait();
        g.digWin = now;
        printf("D6504H dig at window tick %lld (asked %lld) wall %.0f\n", g.digWin, at, GetTime() - g.wall0); // wall-clock: a metric
        Dig(c, 1.0f, 0.0f, 2.0f); // the roof broken open
        return true;
    });
    s.step("after", 2800.0, [](ScenarioCtx& c) {
        LookAtHole(c);
        const long long since = WindowTick() - g.digWin;
        const char* endS = std::getenv("RAYLIBGAME_6504_END");
        const char* wallS = std::getenv("RAYLIBGAME_6504_WALL");
        const bool out = GetTime() - g.wall0 > (wallS ? std::atof(wallS) : 780.0); // wall-clock: a metric
        c.waitingFor("ticks after the dig");
        if (!out && since < (endS ? std::atoll(endS) : 200)) return false;
        printf("D6504H end at +%lld%s\n", since, out ? " (OUT OF TIME)" : "");
        fflush(stdout);
        return true;
    });
}
