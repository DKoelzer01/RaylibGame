// DIAG (#5854, board 10542): is the river's step at the window's edge visible from a player's place? Not for staging.
#include "scenario.h"
#include "rivers.h"
#include "s0world.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <string>
#include <vector>

namespace {

struct Diag {
    Vector3 d{}, up{}, eye{}, wet{}, stand{}, target{}, spot{};
    int ox = -1, oy = -1;
    double moved = -1.0, lastT = 0.0, lastPrint = 0.0;
    bool found = false;
    std::vector<Vector3> pts; // river points whose drawn level is followed
    std::vector<float> was;
    float walked = 0.0f;
} D;

float Gen(const PlanetField& f, Vector3 d) {
    float surface = f.seaLevelRadius();
    if (f.inlandWaterNear(d, 0.0f)) {
        const float w = f.waterElevation(d);
        if (w != PlanetField::kNoWater) surface = std::max(surface, f.seaLevelRadius() + w);
    }
    return surface > f.radius + f.elevation(d) ? surface : 0.0f;
}

Vector3 Dir(const s0world::View& v, float i, float j) { // i, j: region columns
    return Vector3Normalize(Vector3Add(Vector3Scale(v.anchor.up, v.anchor.radius),
        Vector3Add(Vector3Scale(v.anchor.east, i - 0.5f * v.regionNx), Vector3Scale(v.anchor.north, j - 0.5f * v.regionNy))));
}

// The level drawn at direction d (radius): the window's where it covers, else the generated; 0: dry.
float Shown(ScenarioCtx& c, Vector3 d) {
    const PlanetField& f = *c.field;
    const float gen = Gen(f, d);
    s0world::Cover cov;
    const s0world::World* w = s0world::Active();
    if (!w || !w->Covering(*c.body, cov) || gen <= 0.0f) return gen;
    const float along = Vector3DotProduct(d, cov.anchor.up);
    const float x = Vector3DotProduct(d, cov.anchor.east) / along * cov.anchor.radius + 0.5f * cov.regionNx;
    const float y = Vector3DotProduct(d, cov.anchor.north) / along * cov.anchor.radius + 0.5f * cov.regionNy;
    if (x < cov.x0 || x >= cov.x1 || y < cov.y0 || y >= cov.y1) return gen;
    s0spot::Sample s;
    if (!w->Query(*c.body, Vector3Scale(d, gen - 0.05f), s) || !std::isfinite(s.surfM)) return 0.0f;
    return cov.floorRadius + s.surfM;
}

bool FindSite(ScenarioCtx& c) {
    const PlanetField& f = *c.field;
    const RiverNetwork* net = f.rivers();
    const Vector3 home = c.spawnDirLocal();
    const Vector3 ax = Vector3Normalize(Vector3CrossProduct(home, { 0, 1, 0 })), ay = Vector3CrossProduct(ax, home);
    for (float r = 800.0f; r < 6000.0f; r += 10.0f)
        for (int k = 0; k < 64; ++k) {
            const float a = 2.0f * PI * k / 64.0f;
            const Vector3 d = Vector3Normalize(Vector3Add(home, Vector3Scale(Vector3Add(Vector3Scale(ax, cosf(a)), Vector3Scale(ay, sinf(a))), r / f.radius)));
            const float surface = Gen(f, d), bed = f.radius + f.elevation(d);
            if (surface <= 0.0f || surface - bed < 1.0f) continue;
            if (!(net && f.waterSourceAt(d).kind == 1 && net->nearest(d, 60.0f).depth >= 1.0f)) continue;
            D.d = D.up = d;
            D.wet = Vector3Scale(d, surface - 0.3f);
            D.eye = Vector3Scale(d, surface + 3.0f);
            D.found = true;
            return true;
        }
    return false;
}

// The edge with the largest step, and the place a player stands to look at it: 30 m off the window's centre toward it, on the river.
bool Choose(ScenarioCtx& c) {
    const s0world::View v = s0world::Active()->view();
    const PlanetField& f = *c.field;
    const int W = v.window;
    float best = -1.0f;
    int bi = 0, bj = 0, side = 0;
    const char* names[4] = { "west", "east", "south", "north" };
    for (int s = 0; s < 4; ++s) {
        std::vector<std::pair<float, int>> steps;
        for (int p = 1; p < W - 1; ++p) {
            const int i = s == 0 ? 1 : s == 1 ? W - 2 : p, j = s == 2 ? 1 : s == 3 ? W - 2 : p;
            const Vector3 d = Dir(v, v.originX + i + 0.5f, v.originY + j + 0.5f);
            const float gen = Gen(f, d), shown = Shown(c, d);
            if (gen > 0 && shown > 0 && f.waterSourceAt(d).kind == 1) steps.push_back({ shown - gen, p });
        }
        if (steps.size() < 5) continue;
        std::sort(steps.begin(), steps.end());
        const auto med = steps[steps.size() / 2];
        std::printf("S0V %s: %zu columns, step median %.1f max %.1f cm\n", names[s], steps.size(), 100 * med.first, 100 * steps.back().first);
        if (std::fabs(med.first) > best) {
            best = std::fabs(med.first), side = s;
            bi = s == 0 ? 1 : s == 1 ? W - 2 : med.second;
            bj = s == 2 ? 1 : s == 3 ? W - 2 : med.second;
        }
    }
    if (best < 0) return false;
    D.target = Dir(v, v.originX + bi + 0.5f, v.originY + bj + 0.5f);
    D.target = Vector3Scale(D.target, Gen(f, D.target));
    float near = 1e9f;
    for (int pass = 0; pass < 2 && near > 1e8f; ++pass) // pass 0: with the water at the edge in sight
        for (int j = W / 2 - 30; j <= W / 2 + 30; ++j)
            for (int i = W / 2 - 30; i <= W / 2 + 30; ++i) {
                const Vector3 d = Dir(v, v.originX + i + 0.5f, v.originY + j + 0.5f);
                const float gen = Gen(f, d);
                if (gen <= 0) continue;
                const int toEdge = side == 0 ? i : side == 1 ? W - 1 - i : side == 2 ? j : W - 1 - j;
                const Vector3 eye = Vector3Scale(d, gen + 2.0f);
                const float dist = Vector3Distance(eye, D.target) + 2.0f * toEdge;
                if (dist >= near) continue;
                bool sight = true;
                for (int k = 1; k < 50 && sight && pass == 0; ++k) {
                    const Vector3 p = Vector3Lerp(eye, D.target, k / 50.0f);
                    sight = f.radius + f.elevation(Vector3Normalize(p)) < Vector3Length(p) - 0.05f;
                }
                if (sight) near = dist, D.stand = eye, D.spot = d;
            }
    if (near > 1e8f) return false;
    std::printf("S0V chosen: %s edge, median step %.1f cm; eye to edge %.0f m\n", names[side], 100 * best, Vector3Distance(D.stand, D.target));
    D.pts.clear();
    for (int j = -64; j < W + 64; j += 4)
        for (int i = -64; i < W + 64; i += 4) {
            const Vector3 d = Dir(v, v.originX + i + 0.5f, v.originY + j + 0.5f);
            if (Gen(f, d) > 0 && f.waterSourceAt(d).kind == 1) D.pts.push_back(d);
        }
    return true;
}

void Follow(ScenarioCtx& c, Vector3 eye) {
    std::vector<float> now(D.pts.size());
    for (size_t k = 0; k < now.size(); ++k) now[k] = Shown(c, D.pts[k]);
    if (D.was.size() == now.size()) {
        float most = 0, at = 0;
        int n = 0, n1 = 0;
        for (size_t k = 0; k < now.size(); ++k) {
            if (now[k] <= 0 || D.was[k] <= 0) continue;
            // in the picture: within 40 degrees of the look (the camera's horizontal half angle is about 50)
            if (Vector3DotProduct(Vector3Normalize(Vector3Subtract(Vector3Scale(D.pts[k], now[k]), eye)), Vector3Normalize(Vector3Subtract(D.target, eye))) < 0.766f) continue;
            const float d = now[k] - D.was[k];
            n1 += std::fabs(d) > 0.05f;
            if (std::fabs(d) > std::fabs(most)) most = d, at = Vector3Distance(Vector3Scale(D.pts[k], now[k]), eye);
            ++n;
        }
        if (std::fabs(most) > 0.02f) std::printf("S0V t %.2f: level changed in one frame by %.1f cm at %.0f m from the eye (%d of %d points over 5 cm)\n", c.T, 100 * most, at, n1, n);
    }
    D.was = std::move(now);
}

} // namespace

SCENARIO("world/s0-edge-visible") {
    s.tags = { "world", "water", "local" };
    s.world = ScenarioWorld::Planet;
    s.seed = 42;
    s.env = { { "RAYLIBGAME_WATER_S0_ONLY", "1" }, { "RAYLIBGAME_WEATHER_FORCE", "0" } };
    s.args = { "--day", "--no-hud", "--record-on-cue", "--record-every", "1" };
    s.timeout = 1500.0;
    s.step("an idle world", 200.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); D = Diag{}; return c.T > 1.0 && WorldIdle(); });
    s.step("the window", 700.0, [](ScenarioCtx& c) {
        if (!D.found && !c.check("a river", FindSite(c))) return true;
        c.camera(D.eye, D.wet, D.up);
        c.waitingForWall("the S0 window");
        if (s0world::NoWindow(*c.body, D.wet) || !s0world::Active()->view().now || c.t < 5.0) return false;
        const s0world::View v = s0world::Active()->view();
        D.ox = v.originX;
        D.oy = v.originY;
        c.check("an edge and a place to stand", Choose(c));
        return true;
    });
    // standing 2 m over the water, then 22 m over it: each with the posts on the edge and without
    for (const float up : { 0.0f, 20.0f }) {
        const std::string where = up > 0 ? "high" : "low";
        for (const bool mark : { true, false }) {
            const std::string tag = where + (mark ? "_marked" : "_plain");
            s.step(tag, 60.0, [up, tag, mark](ScenarioCtx& c) {
                if (D.pts.empty()) return true;
                if (mark) setenv("S0MARK", "1", 1); else unsetenv("S0MARK");
                c.camera(Vector3Add(D.stand, Vector3Scale(D.up, up)), D.target, D.up);
                if (c.t < 8.0) return false;
                c.shot("edge_" + tag, 100.0);
                unsetenv("S0MARK");
                return true;
            });
        }
    }
    s.step("back down", 30.0, [](ScenarioCtx& c) {
        if (D.pts.empty()) return true;
        c.camera(D.stand, D.target, D.up);
        if (c.t < 3.0) return false;
        c.cue();
        return true;
    });
    s.step("walk until the window moves", 400.0, [](ScenarioCtx& c) {
        if (D.pts.empty()) return true;
        const PlanetField& f = *c.field;
        const double dt = std::min(0.1, c.T - D.lastT);
        D.lastT = c.T;
        if (D.moved < 0 && c.t > 2.0) D.walked = std::min(70.0f, (float)(D.walked + 4.0 * dt));
        // toward the edge, straight, 2 m over the water or the ground
        const Vector3 d = Vector3Normalize(Vector3Lerp(D.spot, Vector3Normalize(D.target), D.walked / Vector3Distance(D.stand, D.target)));
        const Vector3 eye = Vector3Scale(d, std::max(Gen(f, d), f.radius + f.elevation(d)) + 2.0f);
        c.camera(eye, D.target, D.up);
        Follow(c, eye);
        const s0world::View v = s0world::Active()->view();
        if (v.now && D.moved < 0 && (v.originX != D.ox || v.originY != D.oy)) {
            D.moved = c.T;
            std::printf("S0V t %.2f: the window moved by (%d, %d) after %.0f m\n", c.T, v.originX - D.ox, v.originY - D.oy, D.walked);
        }
        if (D.moved >= 0 && c.T - D.moved > 6.0) return true;
        return D.walked >= 70.0f && c.t > 60.0;
    });
}
