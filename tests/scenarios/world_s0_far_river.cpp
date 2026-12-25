// world/s0-far-river, -census (#5854, board 10475): a walk down a river's bank under "S0 only" until the window has moved three
// times. Measured at the first window and after each move: the step across the window's edge ring between the water as drawn
// inside and outside (mark: at most 5 cm), the step there would be without the correction (s0far.h), and how fast the drawn
// level at points along the river changes (mark: at most 20 cm/s).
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
#include <string>
#include <vector>

namespace {

struct Walk {
    std::vector<Vector3> bank, water; // body-local, a metre apart down the river: the eye and the water beside it
    std::vector<float> was;           // farLift at every water point, the frame before
    Vector3 up{};
    double lastT = 0.0, moved = 0.0;
    float at = 0.0f, rate = 0.0f;     // m walked; the fastest level change seen, m/s
    long fast = 0;                    // samples over 20 cm/s
    int ox = -1, oy = -1, moves = 0;
} W;

float Surface(const PlanetField& f, Vector3 d) {
    float surface = f.seaLevelRadius();
    if (f.inlandWaterNear(d, 0.0f)) {
        const float w = f.waterElevation(d);
        if (w != PlanetField::kNoWater) surface = std::max(surface, f.seaLevelRadius() + w);
    }
    return surface > f.radius + f.elevation(d) ? surface : 0.0f;
}

bool Path(ScenarioCtx& c, Vector3 d) {
    const PlanetField& f = *c.field;
    const RiverNetwork* net = f.rivers();
    if (!net) return false;
    W = Walk{};
    W.up = d;
    for (int k = 0; k < 450; ++k) {
        RiverNetwork::Hit h = net->nearest(d, 60.0f);
        if (!h.found) break;
        const Vector3 down = Vector3Normalize(h.down);
        const Vector3 side = Vector3Normalize(Vector3CrossProduct(d, down));
        const float mid = net->nearest(Vector3Normalize(Vector3Add(d, Vector3Scale(side, 0.5f / f.radius))), 60.0f).dist < h.dist ? h.dist : -h.dist;
        d = Vector3Normalize(Vector3Add(d, Vector3Scale(side, mid * 0.5f / f.radius))); // toward the middle
        Vector3 bank = d;
        for (float out = 2.0f; out < 80.0f; out += 1.0f) {
            bank = Vector3Normalize(Vector3Add(d, Vector3Scale(side, out / f.radius)));
            if (Surface(f, bank) <= 0.0f) break;
        }
        const float level = Surface(f, d);
        W.bank.push_back(Vector3Scale(bank, std::max(f.radius + f.elevation(bank), level) + 1.7f));
        W.water.push_back(Vector3Scale(d, level > 0.0f ? level - 0.3f : f.radius + f.elevation(d)));
        d = Vector3Normalize(Vector3Add(d, Vector3Scale(down, 1.0f / f.radius)));
    }
    return W.water.size() > 200;
}

void Look(ScenarioCtx& c) {
    const size_t i = std::min((size_t)W.at, W.bank.size() - 1), t = std::min(i + 18, W.water.size() - 1);
    const size_t j = std::min(i + 1, W.bank.size() - 1);
    const Vector3 eye = Vector3Lerp(W.bank[i], W.bank[j], W.at - std::floor(W.at));
    c.camera(eye, W.water[t], W.up);
}

void Sample(ScenarioCtx& c) {
    const s0world::World* world = s0world::Active();
    if (!world) return;
    const double dt = c.T - W.lastT;
    if (dt <= 0.0) return;
    std::vector<float> now(W.water.size());
    for (size_t k = 0; k < now.size(); ++k) now[k] = world->farLift(*c.body, W.water[k]);
    if (W.was.size() == now.size())
        for (size_t k = 0; k < now.size(); ++k) {
            // the level moves in steps of s0far::kStepS: a frame shorter than that sees a whole step
            const float rate = std::fabs(now[k] - W.was[k]) / (float)std::max(dt, (double)s0far::kStepS);
            W.rate = std::max(W.rate, rate);
            W.fast += rate > 0.2f;
        }
    W.was = std::move(now);
    W.lastT = c.T;
}

void Measure(ScenarioCtx& c, const std::string& tag) {
    std::vector<float> raw, step = s0world::Active()->farEdgeSteps(&raw);
    c.check(tag + ": the edge has river", !step.empty(), std::to_string(step.size()));
    if (step.empty()) return;
    std::sort(step.begin(), step.end());
    std::sort(raw.begin(), raw.end());
    c.metric(tag + ": edge pairs", (float)step.size(), "pairs", false);
    c.metric(tag + ": edge step, median", 100.0f * step[step.size() / 2], "cm");
    c.metric(tag + ": edge step, 95th percentile", 100.0f * step[step.size() * 95 / 100], "cm");
    c.metric(tag + ": edge step, max", 100.0f * step.back(), "cm");
    c.metric(tag + ": step without the correction, median", 100.0f * raw[raw.size() / 2], "cm");
    c.metric(tag + ": step without the correction, max", 100.0f * raw.back(), "cm");
    std::printf("S0FAR %s: %zu pairs, edge step median %.1f p95 %.1f max %.1f cm; uncorrected median %.1f max %.1f cm; fastest level %.1f cm/s, over 20 cm/s %ld\n",
                tag.c_str(), step.size(), 100 * step[step.size() / 2], 100 * step[step.size() * 95 / 100], 100 * step.back(),
                100 * raw[raw.size() / 2], 100 * raw.back(), 100 * W.rate, W.fast);
    std::fflush(stdout);
}

void Register(ScenarioDef& s, bool census) {
    s.tags = { "world", "water", "local" };
    s.world = ScenarioWorld::Planet;
    s.seed = 42;
    s.env = { { "RAYLIBGAME_WATER_S0_ONLY", "1" } };
    s.args = { "--day", "--no-hud", "--record-on-cue" };
    s.timeout = 1500.0;
    s.step("an idle world", 200.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); return c.T > 1.0 && WorldIdle(); });
    s.step("teleport", 30.0, [census](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        Vector3 d = s0terrain::DirAt(0.0f, 0.0f, f.radius);
        if (!census) { // as world/s0-handover's river: 800 m or more from the start, 1 m deep
            const RiverNetwork* net = f.rivers();
            const Vector3 home = c.spawnDirLocal();
            const Vector3 ax = Vector3Normalize(Vector3CrossProduct(home, { 0, 1, 0 })), ay = Vector3CrossProduct(ax, home);
            bool found = false;
            for (float r = 800.0f; r < 6000.0f && !found; r += 10.0f)
                for (int k = 0; k < 64 && !found; ++k) {
                    const float a = 2.0f * PI * k / 64.0f;
                    d = Vector3Normalize(Vector3Add(home, Vector3Scale(Vector3Add(Vector3Scale(ax, cosf(a)), Vector3Scale(ay, sinf(a))), r / f.radius)));
                    const float surface = Surface(f, d);
                    found = surface > 0.0f && surface - f.radius - f.elevation(d) >= 1.0f && net && f.waterSourceAt(d).kind == 1 &&
                            net->nearest(d, 60.0f).depth >= 1.0f;
                }
            if (!c.check("a river", found)) return true;
        }
        if (!c.check("a way down the river", Path(c, d))) return true;
        Look(c);
        return true;
    });
    s.step("the window", 700.0, [](ScenarioCtx& c) {
        if (W.water.empty()) return true;
        Look(c);
        c.waitingForWall("the S0 window round the player");
        if (s0world::NoWindow(*c.body, W.water[0]) || !s0world::Active()->view().now) return false;
        const s0world::View v = s0world::Active()->view();
        W.ox = v.originX;
        W.oy = v.originY;
        c.cue();
        W.lastT = c.T;
        return true;
    });
    s.step("the first window eases in", 30.0, [](ScenarioCtx& c) {
        if (W.water.empty()) return true;
        Look(c);
        Sample(c);
        if (c.t < 6.0) return false;
        Measure(c, "first window");
        W.moved = -1.0;
        return true;
    });
    s.step("walk until the window has moved three times", 400.0, [](ScenarioCtx& c) {
        if (W.water.empty()) return true;
        const double dt = std::min(0.1, c.T - W.lastT);
        // walking, but standing for the 5 s after a move, then its step is measured
        if (W.moved < 0.0) W.at = std::min((float)(W.at + 4.0 * dt), (float)W.bank.size() - 20.0f);
        Look(c);
        Sample(c);
        const s0world::View v = s0world::Active()->view();
        if (v.now && (v.originX != W.ox || v.originY != W.oy)) {
            W.ox = v.originX;
            W.oy = v.originY;
            W.moved = c.T;
            ++W.moves;
        }
        if (W.moved >= 0.0 && c.T - W.moved > 5.0) {
            Measure(c, "move " + std::to_string(W.moves));
            W.moved = -1.0;
            if (W.moves >= 3) {
                c.metric("fastest level change", 100.0f * W.rate, "cm/s");
                c.keepCapture("the walk down the river's bank");
                return true;
            }
        }
        return false;
    });
}

} // namespace

SCENARIO("world/s0-far-river") { Register(s, false); }
SCENARIO("world/s0-far-river-census") { Register(s, true); }
