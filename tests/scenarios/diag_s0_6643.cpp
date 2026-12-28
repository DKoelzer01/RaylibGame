// (#6643) DIAG, never merged: plain staging (no cure C), the lake and player place of the #6504 gate scenario, no digging.
// Stands there for RAYLIBGAME_6643_TICKS (700) window ticks from
// the first tick it sees (a new window on staging does not start at tick 0). The prints are in s0sites.cpp (RAYLIBGAME_6643_LOG=1).
#include "scenario.h"
#include "s0sites.h"
#include "s0snapshot.h"
#include "s0source.h"
#include "s0world.h"
#include "swe_tier.h"
#include "weather.h"
#include "world.h"
#include "worldtypes.h"
#include "rivers.h"
#include "raymath.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <array>
#include <vector>
#include <string>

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

long long WindowTick() {
    s0world::Wait(); // site() is null while a water step is in flight
    const s0world::World* w = s0world::Active();
    return w && w->site() && w->site()->window() ? (long long)w->site()->window()->tickNo() : -1;
}

struct State { Pick p; long long first = -1; } g;

void LookAtHole(ScenarioCtx& c) {
    const PlanetField& f = *c.field;
    const float ground = f.elevation(g.p.dir, 0.0f), level = ground + 12.19f;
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

} // namespace

SCENARIO("diag/s0-6643-edge") {
    s.tags = { "diag6643" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_WATER_S0", "1" }, { "RAYLIBGAME_WATER_S0_ONLY", "1" } };
    s.timeout = 800.0;
    s.needsRender = true;
    s.record = false;
    s.step("site", 100.0, [](ScenarioCtx& c) {
        g = State{};
        return c.check("a deep lake", PickLake(*c.field, 10.0f, 30.0f, g.p), g.p.what.c_str());
    });
    s.step("run", 700.0, [](ScenarioCtx& c) {
        LookAtHole(c);
        const long long t = WindowTick();
        c.waitingFor("window ticks");
        const char* n = std::getenv("RAYLIBGAME_6643_TICKS");
        if (t >= 0 && g.first < 0) g.first = t;
        if (std::getenv("RAYLIBGAME_6647_PROBE") && t >= 0 && s0world::Active()->site() && s0world::Active()->site()->window()) {
            swe::Hybrid& h = *const_cast<swe::Hybrid*>(s0world::Active()->site()->window());
            const int ox = s0world::Active()->site()->originX(), oy = s0world::Active()->site()->originY();
            std::vector<std::array<int, 2>> cols;
            for (int j = 485; j <= 508; ++j)
                for (int i = 512; i <= 533; ++i) cols.push_back({ i - ox, j - oy });
            const bool ok = h.openCellarBoxes(cols);
            static long long lastP = -1;
            if (t != lastP) {
                lastP = t;
                const int b = h.boxAt(522 - ox, 497 - oy);
                printf("D6647P tick %lld ok %d boxes %d cells %lld", t, (int)ok, h.boxCount(), (long long)h.cells3());
                if (b >= 0) printf(" box x %d y %d nx %d ny %d nz %d water %.3f", ox + h.boxX(b), oy + h.boxY(b), h.cells(b)->nx(), h.cells(b)->ny(), h.cells(b)->nz(), h.columnWaterUm(522 - ox, 497 - oy) * 1e-6);
                printf("\n");
            }
        }
        if (g.first < 0 || t - g.first < (n ? std::atoll(n) : 700)) return false;
        const s0world::World* w = s0world::Active();
        printf("D6643G end seed %u: %s; window tick %lld (first seen %lld) origin (%d,%d) massError %lld\n", c.body->seed, g.p.what.c_str(), t, g.first, w->site()->originX(), w->site()->originY(),
               (long long)w->site()->massErrorUm());
        return c.check("mass", w->site()->massErrorUm() == 0);
    });
}
