// perf/respawn-fps (#1627, playtest 2026-11-22: 20-40 FPS after dying and respawning): the same view from the start, timed
// before any death and again after each of three deaths far from it (the real path: health gone, the 3 s respawn, the
// teleport home). Reported per window: frame mean and p95, the LOD nodes alive and the simulated animals. No timing gate:
// read the numbers from an -O3 run. Last, two SaveWorld calls are timed (#1778: play autosaves on the main thread every
// 300 s, and a bench never does).
#include "perf_budget.h"
#include "animals.h"
#include "player.h"
#include "survival.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <chrono>
#include <cmath>
#include <string>

namespace {
constexpr int kDeaths = 3;
constexpr float kAway = 4000.0f;                    // m from the start
constexpr double kWindow = 15.0;                    // s timed
struct State { BudgetFrames frames; BudgetSettle settle; double from = 0.0; Vector3 fwd{}; DVec3 home{}; int deaths0 = 0; } S;

// One window of the start's view. settle: wait for an idle world first (else: from the first frame, the recovery itself).
void Window(ScenarioDef& s, const std::string& label, bool settle) {
    if (settle)
        s.step(label + ": settle", kBudgetSettleCap + 5.0, [](ScenarioCtx& c) {
            player.forward = c.body->dirToWorld(S.fwd);
            c.waitingFor("the world to settle");
            return S.settle.done(c);
        });
    s.step(label + ": measure", kWindow + 10.0, [label](ScenarioCtx& c) {
        player.forward = c.body->dirToWorld(S.fwd);
        survival.health = survival.oxygen = survival.food = 100.0f;
        // The window is timed from the step's first frame: after a respawn c.t already holds the loading screen's sim time.
        if (!S.frames.started) S.from = c.t;
        S.frames.frame();
        c.waitingFor("the timed window");
        if (c.t - S.from <= kWindow) return false;
        std::vector<double> v = S.frames.ms;
        S.frames = BudgetFrames{}; // (reset on every way out: the next window must not time the gap since this one)
        S.settle = BudgetSettle{};
        if (v.empty()) { c.check(label + ": frames timed", false); return true; }
        std::sort(v.begin(), v.end());
        double sum = 0.0; for (double x : v) sum += x;
        c.metric(label + ": frame mean", sum / v.size(), "ms");
        c.metric(label + ": frame p95", v[std::min(v.size() - 1, (size_t)(0.95 * v.size()))], "ms");
        c.metric(label + ": frame max", v.back(), "ms");
        c.metric(label + ": nodes", (double)GetWorldStats().nodes, "", false);
        c.metric(label + ": simulated animals", Animals_SimulatedCount(), "", false);
        return true;
    });
}
}

SCENARIO("perf/respawn-fps") {
    s.tags = { "perf", "survival" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--preload", "300" }; // the preload ring as in play: a respawn re-centres it
    s.record = false;
    s.timeout = 420.0;

    s.step("stand at the start", 90.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        S = State{};
        worldDifficulty = 1;
        survival.hasBed = false;
        player.flyMode = false;
        player.spawnOn(c.world, *c.body, c.spawnDirWorld());
        S.fwd = c.body->dirToLocal(player.forward);
        S.home = c.body->toLocalD(player.position);
        return true;
    });
    Window(s, "before", true);
    for (int k = 1; k <= kDeaths; ++k) {
        const std::string n = std::to_string(k);
        s.step("walk away " + n, 5.0, [k](ScenarioCtx& c) {
            const float R = c.field->radius;
            const Vector3 home = c.spawnDirLocal();
            const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(home, fabsf(home.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
            const Vector3 head = Vector3RotateByAxisAngle(t1, home, (float)k * 2.0f * PI / (float)kDeaths);
            const Vector3 d = Vector3Normalize(Vector3Add(home, Vector3Scale(head, kAway / R)));
            const float ground = std::max(c.field->elevation(d), 0.0f);
            survival.health = survival.oxygen = 100.0f;
            player.placeAt(c.world, *c.body, c.body->toWorld(Vector3Scale(d, R + ground + 2.0f)));
            return true;
        });
        s.step("play there " + n, 90.0, [](ScenarioCtx& c) {
            survival.health = survival.oxygen = 100.0f;
            c.waitingFor("10 s and an idle world");
            return c.t > 10.0 && WorldIdle();
        });
        s.step("die " + n, 30.0, [](ScenarioCtx& c) {
            if (!survival.dead) { S.deaths0 = survival.deaths; survival.health = -1.0f; }
            c.waitingFor("the death");
            return (bool)survival.dead;
        });
        s.step("respawn " + n, 30.0, [](ScenarioCtx& c) {
            c.waitingFor("the respawn");
            if (survival.dead) return false;
            c.gt("deaths counted", survival.deaths - S.deaths0, 0.0);
            c.lt("respawned at the start: m off", (c.body->toLocalD(player.position) - S.home).length(), 10.0);
            return true;
        });
        Window(s, "death " + n + " recovery", false);
        Window(s, "death " + n + " settled", true);
    }
    s.step("save the world twice", 60.0, [](ScenarioCtx& c) {
        for (const char* name : { "first SaveWorld", "second SaveWorld" }) {
            const auto t0 = std::chrono::steady_clock::now(); // wall-clock: a timing metric
            c.check(std::string(name) + " ok", SaveWorld(c.world));
            c.metric(name, std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count(), "ms"); // wall-clock: a timing metric
        }
        return true;
    });
}
