// DIAG (task 2125): the river step at the swap and at the window's edge, before and after window moves. Not for staging.
#include "scenario.h"
#include "rivers.h"
#include "s0terrain.h"
#include "s0world.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

namespace {

struct Diag {
    Vector3 d{}, down{}, eye{}, wet{}, up{}, shotEye{}, shotAt{};
    int ox = -1, oy = -1;
    bool found = false, haveShot = false;
} D;

float Gen(const PlanetField& f, Vector3 d) {
    float surface = f.seaLevelRadius();
    if (f.inlandWaterNear(d, 0.0f)) {
        const float w = f.waterElevation(d);
        if (w != PlanetField::kNoWater) surface = std::max(surface, f.seaLevelRadius() + w);
    }
    return surface > f.radius + f.elevation(d) ? surface : 0.0f;
}

void SetSite(ScenarioCtx& c, Vector3 d) {
    const PlanetField& f = *c.field;
    const RiverNetwork::Hit hit = f.rivers()->nearest(d, 60.0f);
    D.d = d;
    D.up = d;
    D.down = Vector3Normalize(hit.down);
    D.wet = Vector3Scale(d, std::max(Gen(f, d) - 0.3f, f.radius + f.elevation(d) + 0.2f));
    const Vector3 side = Vector3Normalize(Vector3CrossProduct(d, hit.down));
    Vector3 bank = d;
    for (float out = 2.0f; out < 200.0f; out += 2.0f) {
        bank = Vector3Normalize(Vector3Add(d, Vector3Scale(side, out / f.radius)));
        if (Gen(f, bank) <= 0.0f) break;
    }
    D.eye = Vector3Scale(bank, f.radius + f.elevation(bank) + 1.7f);
    D.found = true;
}

bool FindSite(ScenarioCtx& c, bool census) {
    const PlanetField& f = *c.field;
    const float R = f.radius;
    if (census) { SetSite(c, s0terrain::DirAt(0.0f, 0.0f, R)); return true; }
    const RiverNetwork* net = f.rivers();
    const Vector3 home = c.spawnDirLocal();
    const Vector3 ax = Vector3Normalize(Vector3CrossProduct(home, { 0, 1, 0 })), ay = Vector3CrossProduct(ax, home);
    for (float r = 800.0f; r < 6000.0f; r += 10.0f)
        for (int k = 0; k < 64; ++k) {
            const float a = 2.0f * PI * k / 64.0f;
            const Vector3 out = Vector3Add(Vector3Scale(ax, cosf(a)), Vector3Scale(ay, sinf(a)));
            const Vector3 d = Vector3Normalize(Vector3Add(home, Vector3Scale(out, r / R)));
            const float surface = Gen(f, d), bed = R + f.elevation(d);
            if (surface <= 0.0f || surface - bed < 1.0f) continue;
            if (!(net && f.waterSourceAt(d).kind == 1 && net->nearest(d, 60.0f).depth >= 1.0f)) continue;
            SetSite(c, d);
            return true;
        }
    return false;
}

// Window surface minus generated surface, cm, both wet; by side and distance from that edge. Picks the picture's spot.
void Edges(ScenarioCtx& c, const std::string& tag) {
    const s0world::View v = s0world::Active()->view();
    const PlanetField& f = *c.field;
    const int W = v.window;
    auto point = [&](float i, float j) {
        const Vector3 p = Vector3Add(Vector3Scale(v.anchor.up, v.anchor.radius),
                                     Vector3Add(Vector3Scale(v.anchor.east, (float)v.originX + i - 0.5f * v.regionNx),
                                                Vector3Scale(v.anchor.north, (float)v.originY + j - 0.5f * v.regionNy)));
        return Vector3Normalize(p);
    };
    std::vector<float> win((size_t)W * W, 0.0f), gen((size_t)W * W, 0.0f);
    for (int j = 0; j < W; ++j)
        for (int i = 0; i < W; ++i) {
            const size_t q = (size_t)j * W + i;
            if (!(*v.loaded)[q]) continue;
            const s0snap::Column& col = v.now->col[q];
            if (col.depthM > 0.02f || (*v.counted)[q] > 0) win[q] = v.floorRadius + (col.depthM > 0 ? col.surfM : col.bedM);
            gen[q] = Gen(f, point(i + 0.5f, j + 0.5f));
        }
    const char* names[4] = { "west", "east", "south", "north" };
    float worst = 0.0f;
    int wi = 0, wj = 0, ws = -1;
    for (int s = 0; s < 4; ++s)
        for (int band = 1; band <= 64; band *= 2) { // the column `band` in from the edge
            std::vector<float> d;
            for (int p = 1; p < W - 1; ++p) {
                const int i = s == 0 ? band : s == 1 ? W - 1 - band : p, j = s == 2 ? band : s == 3 ? W - 1 - band : p;
                const size_t q = (size_t)j * W + i;
                if (gen[q] <= 0 || win[q] <= 0) continue;
                const float step = 100.0f * (win[q] - gen[q]);
                d.push_back(step);
                if (band == 1 && step > worst) worst = step, wi = i, wj = j, ws = s;
            }
            if (d.empty()) continue;
            std::sort(d.begin(), d.end());
            std::printf("S0E,%s,%s,%d,%d,%.1f,%.1f,%.1f\n", tag.c_str(), names[s], band, (int)d.size(), d.front(), d[d.size() / 2], d.back());
        }
    std::printf("S0E,%s,origin,%d,%d,worst,%.1f,%d,%d,%d\n", tag.c_str(), v.originX, v.originY, worst, wi, wj, ws);
    std::fflush(stdout);
    D.haveShot = false;
    if (ws < 0) return;
    // an eye on dry ground 8 to 30 m into the window from the worst column, looking at it
    const int inI = ws == 0 ? 1 : ws == 1 ? -1 : 0, inJ = ws == 2 ? 1 : ws == 3 ? -1 : 0;
    for (int in = 10; in <= 30 && !D.haveShot; in += 4)
        for (int side = 3; side <= 30 && !D.haveShot; ++side)
            for (const int sg : { 1, -1 }) {
                const float i = wi + 0.5f + inI * in + (inI ? 0 : sg * side), j = wj + 0.5f + inJ * in + (inJ ? 0 : sg * side);
                const Vector3 d = point(i, j);
                if (Gen(f, d) > 0.0f) continue;
                if (i < 1 || j < 1 || i >= W - 1 || j >= W - 1 || win[(size_t)(int)j * W + (int)i] > 0.0f) continue;
                D.shotEye = Vector3Scale(d, f.radius + f.elevation(d) + 1.7f);
                const Vector3 at = point(wi + 0.5f, wj + 0.5f);
                D.shotAt = Vector3Scale(at, Gen(f, at));
                D.haveShot = true;
                std::printf("S0E,%s,eye,%d m in, %d m to the side\n", tag.c_str(), in, side);
                break;
            }
}

void Register(ScenarioDef& s, bool census) {
    s.tags = { "world", "water", "local" };
    s.world = ScenarioWorld::Planet;
    s.seed = 42;
    s.env = { { "RAYLIBGAME_WATER_S0_ONLY", "1" }, { "S0DIAG", "1" } };
    s.args = { "--day" };
    s.timeout = 850.0;
    s.record = false;
    s.step("an idle world", 120.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); D = Diag{}; return c.T > 1.0 && WorldIdle(); });
    s.step("teleport and window", 700.0, [census](ScenarioCtx& c) {
        if (!D.found && !c.check("found", FindSite(c, census))) return true;
        c.camera(D.eye, D.wet, D.up);
        c.waitingForWall("the S0 window round the player");
        if (s0world::NoWindow(*c.body, D.wet) || !s0world::Active()->view().now) return false;
        const s0world::View v = s0world::Active()->view();
        D.ox = v.originX;
        D.oy = v.originY;
        Edges(c, "first");
        return true;
    });
    s.step("picture of the first window's edge", 30.0, [](ScenarioCtx& c) {
        if (!D.haveShot) return true;
        setenv("S0PIN", "1", 1);
        c.camera(D.shotEye, D.shotAt, D.up);
        if (c.t < 8.0) return false;
        c.shot("edge_first", 100.0);
        unsetenv("S0PIN");
        return true;
    });
    for (const float way : { 56.0f, -56.0f }) {
        const std::string tag = way > 0 ? "moved_down" : "moved_up";
        s.step(tag + ": move", 400.0, [way, tag](ScenarioCtx& c) {
            const PlanetField& f = *c.field;
            const Vector3 d = Vector3Normalize(Vector3Add(D.d, Vector3Scale(D.down, way / f.radius)));
            const Vector3 eye = Vector3Scale(d, std::max(Gen(f, d), f.radius + f.elevation(d)) + 3.0f);
            c.camera(eye, Vector3Scale(D.d, Vector3Length(D.wet)), D.up);
            c.waitingForWall("the moved window");
            const s0world::View v = s0world::Active()->view();
            if (!v.now || (v.originX == D.ox && v.originY == D.oy) || c.t < 3.0) return false;
            D.ox = v.originX;
            D.oy = v.originY;
            Edges(c, tag);
            return true;
        });
        s.step(tag + ": picture", 30.0, [tag](ScenarioCtx& c) {
            if (!D.haveShot) return true;
            setenv("S0PIN", "1", 1);
            c.camera(D.shotEye, D.shotAt, D.up);
            if (c.t < 8.0) return false;
            c.shot("edge_" + tag, 100.0);
            unsetenv("S0PIN");
            return true;
        });
    }
}

} // namespace

SCENARIO("world/s0-riverstep-river") { Register(s, false); }
SCENARIO("world/s0-riverstep-census") { Register(s, true); }
