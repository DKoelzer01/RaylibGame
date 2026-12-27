// (#6504) DIAG, never merged: the headless mine probe's dig in the REAL game (S0 only), the player 10-20 m from the hole.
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
#include <map>
#include <string>
#include <vector>

namespace {

struct Pick {
    std::string kind, what;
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
                if (depth > best) best = depth, at = d;
            }
        if (best < lo || best > hi) continue;
        out.dir = at;
        char s[160];
        std::snprintf(s, sizeof s, "lake %d r %.0f level %.2f bakeDepth %.1f; groundDepth at site %.2f", id, L.r, L.level, L.depth, best);
        out.what = s;
        return true;
    }
    return false;
}

constexpr const char* kOut = "/cache/6504game";

struct State {
    Pick p;
    s0source::Region reg{};
    int kI = 0, kJ = 0;
    double floorM = 0, level = 0, bed = 0, t0 = 0, wall0 = 0, preDrawn = -1e9, preDepth = -1e9;
    std::map<long long, double> surf0; // by region column; absent: dry at the start
    int digTick = -1, firstDrawn = -1, lastDrawn = -1, firstDepth = -1, lastDepth = -1, drawnAt = 0, depthAt = 0, lastPrint = -1000;
    double drawnPeak = -1e9, depthPeak = -1e9, nowDrawn = 0, nowDepth = 0, total0 = 0, spanTick = 0;
    int phase = 0, shot = 0, mark0 = 0;
    std::string drawnInfo, depthInfo;
} g;

long long Key(int i, int j) { return (long long)j * 1000000 + i; }

int Tick() {
    const s0world::World* w = s0world::Active();
    return w && w->view().now ? (int)w->view().now->tick : 0;
}

void LookAtHole(ScenarioCtx& c, bool up) {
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
    const Vector3 target = Vector3Scale(g.p.dir, f.radius + level + (up ? 22.0f : -2.0f));
    c.camera(eye, target, side);
    const Vector3 ahead = Vector3Normalize(Vector3Subtract(g.p.dir, side));
    c.world.sunDirection = c.body->dirToWorld(Vector3Normalize(Vector3Add(Vector3Scale(side, 0.7f), Vector3Scale(ahead, -0.4f))));
    Weather_Force((int)WeatherKind::Clear);
}

// drawn: solver floor + simulated water over 1 m, else the counted water over the true bed. depth: true bed + simulated + counted.
void Measure(ScenarioCtx& c, bool print) {
    s0world::Wait();
    const s0world::World* w = s0world::Active();
    if (!w || !w->view().now || !w->site() || !w->site()->window()) return;
    const s0sites::Site& s = *w->site();
    const swe::Hybrid& h = *s.window();
    const int W = w->view().window, ox = s.originX(), oy = s.originY(), t = Tick();
    double vis = -1e9, dep = -1e9, visSim = 0, depSim = 0, depCnt = 0;
    int vx = 0, vy = 0, dx = 0, dy = 0, nVis = 0, nDep = 0, nNew = 0;
    double m3 = 0, counted = 0, newM3 = 0, highM3 = 0, nearM3 = 0;
    for (int y = 0; y < W; ++y)
        for (int x = 0; x < W; ++x) {
            const int i = ox + x, j = oy + y;
            const auto it = g.surf0.find(Key(i, j));
            const double base = std::max(g.level, it == g.surf0.end() ? -1e9 : it->second);
            const double sim = h.columnWaterUm(x, y) * 1e-6, cnt = s.countedUm(i, j) * 1e-6;
            int64_t um = 0, bedUm = 0;
            s.columnWater(i, j, um, bedUm);
            const double bed = g.floorM + bedUm * 1e-6, depth = um * 1e-6;
            m3 += depth, counted += cnt;
            if (std::max(std::abs(i - g.kI), std::abs(j - g.kJ)) <= 12) nearM3 += depth;
            if (it == g.surf0.end() && depth > 0.05) newM3 += depth, ++nNew;
            double z = -1e9;
            if (sim > 1.0) z = g.floorM + h.bedUm(x, y) * 1e-6 + sim;
            else if (cnt > 1.0) z = bed + cnt;
            if (z - base > 1.0) ++nVis;
            if (z - base > vis) vis = z - base, vx = i, vy = j, visSim = sim;
            if (depth > 0.3) {
                const double e = bed + depth - base;
                if (e > 1.0) ++nDep, highM3 += std::min(depth, e);
                if (e > dep) dep = e, dx = i, dy = j, depSim = sim, depCnt = cnt;
            }
        }
    g.nowDrawn = vis, g.nowDepth = dep;
    const int since = g.digTick < 0 ? -1 : t - g.digTick;
    char b[200];
    if (vis > g.drawnPeak) {
        g.drawnPeak = vis, g.drawnAt = since;
        std::snprintf(b, sizeof b, "col (%d,%d) from hole, sim %.2f", vx - g.kI, vy - g.kJ, visSim);
        g.drawnInfo = b;
    }
    if (dep > g.depthPeak) {
        g.depthPeak = dep, g.depthAt = since;
        std::snprintf(b, sizeof b, "col (%d,%d) from hole, sim %.2f counted %.2f", dx - g.kI, dy - g.kJ, depSim, depCnt);
        g.depthInfo = b;
    }
    if (vis > 1.0) { if (g.firstDrawn < 0) g.firstDrawn = since; g.lastDrawn = since; }
    if (dep > 1.0) { if (g.firstDepth < 0) g.firstDepth = since; g.lastDepth = since; }
    if (!print && t - g.lastPrint < (since >= 0 && since < 100 ? 10 : 80)) return;
    g.lastPrint = t;
    const s0sites::Ledger l = s.ledger();
    std::string boxes;
    for (int k = 0; k < h.boxCount(); ++k) {
        std::snprintf(b, sizeof b, " [%d,%d %dx%d]", h.boxX(k) - (g.kI - ox), h.boxY(k) - (g.kJ - oy), h.cells(k)->nx(), h.cells(k)->ny());
        boxes += b;
    }
    int64_t um = 0, bedUm = 0;
    s.columnWater(g.kI, g.kJ, um, bedUm);
    printf("D6504G +%d simT %.1f wall %.0f: drawn %.2f (%d cols>1m) depth %.2f (%d cols>1m); window m3 %.0f counted %.0f near12 %.0f above+1m %.0f; dry-at-start wet %d cols %.0f m3; gen %.0f left %.0f sunk %.0f evap %.0f massErr %lld rebuilds %d behind %lld; hole water %.2f boxAt %d; boxes%s\n",
           since, c.t, GetTime() - g.wall0, vis, nVis, dep, nDep, m3, counted, nearM3, highM3, nNew, newM3, l.generated * 1e-6,
           l.leftEdges * 1e-6, l.sunk * 1e-6, l.evaporated * 1e-6, (long long)s.massErrorUm(), s.rebuilds(), (long long)w->behind(),
           um * 1e-6, h.boxAt(g.kI - ox, g.kJ - oy), boxes.c_str()); // wall-clock: a metric
    fflush(stdout);
}

void Dig(ScenarioCtx& c, float depth, float ex, float radius) {
    const PlanetField& f = *c.field;
    const Vector3 d = Offset(s0source::ColumnDir(g.reg, g.kI, g.kJ, f.radius), ex, 0.0f, f.radius);
    TerrainEdit e{ Vector3Scale(d, f.radius + (float)g.bed - depth), radius, 0.0f };
    e.carve = true;
    ApplyTerrainEdit(*c.body, e, EditCause::Test);
}

void Picture(ScenarioCtx& c, const char* name) {
    c.shot(name, 100.0);
    Image img = LoadImageFromScreen();
    ExportImage(img, TextFormat("%s/s%u_%s.png", kOut, c.body->seed, name));
    UnloadImage(img);
}

} // namespace

SCENARIO("diag/s0-6504-hole") {
    s.tags = { "diag6504hole" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_WATER_S0", "1" }, { "RAYLIBGAME_WATER_S0_ONLY", "1" } };
    s.timeout = 3000.0;
    s.needsRender = true;
    s.record = false;
    s.step("site", 100.0, [](ScenarioCtx& c) {
        g = State{};
        g.wall0 = GetTime(); // wall-clock: a metric
        return c.check("a deep lake", PickLake(*c.field, 10.0f, 30.0f, g.p), g.p.what.c_str());
    });
    s.step("view", 900.0, [](ScenarioCtx& c) {
        LookAtHole(c, false);
        if (c.frame < 2) g.t0 = c.t;
        const s0world::World* w = s0world::Active();
        c.waitingFor("the window");
        if (!w || !w->view().now || c.t - g.t0 < 15.0 || !WorldIdle()) return false;
        s0world::Wait();
        const PlanetField& f = *c.field;
        g.reg = s0source::FitRegion(f, w->view().anchor.up, s0world::kPlanetRegion, s0world::kPlanetRegion);
        if (!c.check("the hole column", s0source::ColumnOf(g.reg, g.p.dir, f.radius, g.kI, g.kJ))) return true;
        g.floorM = (double)w->view().floorRadius - f.radius;
        const s0sites::Site& site = *w->site();
        int64_t um = 0, bed = 0;
        site.columnWater(g.kI, g.kJ, um, bed);
        g.bed = g.floorM + bed * 1e-6;
        g.level = g.bed + um * 1e-6;
        const int W = w->view().window, ox = site.originX(), oy = site.originY();
        for (int y = 0; y < W; ++y)
            for (int x = 0; x < W; ++x) {
                int64_t u = 0, b = 0;
                if (site.columnWater(ox + x, oy + y, u, b) && u > 300000) g.surf0[Key(ox + x, oy + y)] = g.floorM + (b + u) * 1e-6;
            }
        const Vector3 eye = c.body->toLocalOf(player.position, c.world.renderOrigin);
        const float off = f.radius * std::acos(std::clamp(Vector3DotProduct(g.p.dir, Vector3Normalize(eye)), -1.0f, 1.0f));
        printf("D6504G start seed %u: %s; only %d; hole col (%d,%d) bed %.2f level %.2f depth %.2f; player %.1f m off horizontally, %.1f m over the level; window %d origin (%d,%d) layers %d floor %.2f tick %d\n",
               c.body->seed, g.p.what.c_str(), (int)s0world::Only(), g.kI, g.kJ, g.bed, g.level, g.level - g.bed, off,
               Vector3Length(eye) - f.radius - (float)g.level, W, ox, oy, g.reg.layers, g.floorM, Tick());
        Measure(c, true);
        Picture(c, "0before");
        g.mark0 = Tick();
        for (float ex : { 0.0f, 4.0f, 8.0f }) Dig(c, 2.0f + 3.0f, ex, 3.0f); // the sealed rooms
        return true;
    });
    s.step("sealed", 900.0, [](ScenarioCtx& c) {
        LookAtHole(c, false);
        Measure(c, false);
        const s0world::World* w = s0world::Active();
        const int n = Tick() - g.mark0;
        c.waitingFor("the sealed rooms");
        if (n < 200 || (n < 800 && w->waitingBlocks() > 0)) return false;
        printf("D6504G pre-dig peak: drawn %.2f depth %.2f after %d ticks\n", g.drawnPeak, g.depthPeak, n);
        g.drawnPeak = g.depthPeak = -1e9;
        g.firstDrawn = g.lastDrawn = g.firstDepth = g.lastDepth = -1;
        g.digTick = Tick();
        Dig(c, 1.0f, 0.0f, 2.0f); // the roof broken open
        return true;
    });
    s.step("after", 2800.0, [](ScenarioCtx& c) {
        const int since = Tick() - g.digTick;
        const bool out = GetTime() - g.wall0 > 720.0; // wall-clock: the sandbox kills a command at 900 s
        static const int marks[] = { 40, 120, 400, 800, 2400, 4000 };
        static const char* const names[] = { "1s", "3s", "10s", "20s", "60s", "100s" };
        const bool due = g.shot < 6 && since >= marks[g.shot];
        // two frames a picture: the view of the hole, then up from the same place
        const bool up = g.phase >= 3;
        LookAtHole(c, up);
        Measure(c, due);
        c.waitingFor("ticks after the dig");
        if (due || out) {
            if (++g.phase < 3) return false;
            const std::string n = out && !due ? "9end" : names[g.shot];
            if (g.phase == 3) { Picture(c, n.c_str()); return false; }
            if (g.phase < 6) return false;
            Picture(c, (n + "_up").c_str());
            g.phase = 0;
            if (due) ++g.shot;
            if (!out && g.shot < 6) return false;
            Measure(c, true);
            printf("D6504G RESULT seed %u: drawn peak %.2f m at +%d (%s), >1m from +%d to +%d, at end %.2f; depth-figure peak %.2f m at +%d (%s), >1m from +%d to +%d, at end %.2f; ticks run %d, wall %.0f s\n",
                   c.body->seed, g.drawnPeak, g.drawnAt, g.drawnInfo.c_str(), g.firstDrawn, g.lastDrawn, g.nowDrawn, g.depthPeak, g.depthAt,
                   g.depthInfo.c_str(), g.firstDepth, g.lastDepth, g.nowDepth, since, GetTime() - g.wall0); // wall-clock: a metric
            return true;
        }
        return false;
    });
}
