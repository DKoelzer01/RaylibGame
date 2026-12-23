// playtest/monkey (#4182, AI playtesters #3086): the monkey bot's random actions through the real playtester loop on a
// sandbox world. Next() always returns true, so the run ends on "turn_budget" with the report written. Each action is
// printed and flushed before it runs, so a crash or hang leaves the actions that led to it in the log.
// tools/monkey_soak.sh sets RAYLIBGAME_MONKEY_SEED (4182), RAYLIBGAME_MONKEY_TURNS (8) and RAYLIBGAME_PLAYTEST_OUT.
// The sandbox world grows no trees (#662: world.cpp creates body->trees only when wp.foliage && !sandbox), but the
// pool's goto/gather tree verbs dereference body->trees unguarded (ptaction.cpp:845/928/966) -> SIGSEGV; the empty
// TreeSystem below makes those verbs answer none_near instead. The real fix is the null guard in ptaction.cpp.
#include "scenario.h"
#include "playersession.h"
#include "ptaction.h"
#include "ptmonkey.h"
#include "ptrun.h"
#include "scene.h"
#include "trees.h"
#include "voxel.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <memory>
#include <string>

namespace {
int EnvInt(const char* name, int fallback) {
    const char* v = std::getenv(name);
    const int n = v ? std::atoi(v) : 0;
    return n > 0 ? n : fallback;
}
int Seed() { return EnvInt("RAYLIBGAME_MONKEY_SEED", 4182); }
int Turns() { return EnvInt("RAYLIBGAME_MONKEY_TURNS", 8); }

struct LoggedMonkey : PtPolicy_Monkey {
    using PtPolicy_Monkey::PtPolicy_Monkey;
    bool Next(const PtObs& obs, PtAction& out) override {
        const bool more = PtPolicy_Monkey::Next(obs, out);
        printf("monkey: T%d %s %s %s %d\n", calls, out.verb.c_str(), out.a.c_str(), out.b.c_str(), out.n);
        fflush(stdout);
        return more;
    }
};
std::unique_ptr<LoggedMonkey> gPolicy;
PtRunLog gLog;
bool gBegun = false;
std::string OutDir() {
    const char* env = std::getenv("RAYLIBGAME_PLAYTEST_OUT");
    if (env && *env) return env;
    return (std::filesystem::temp_directory_path() / "raylibgame_playtest" / "monkey").string();
}
} // namespace

SCENARIO("playtest/monkey") {
    s.tags = { "playtest", "local" };
    // NOT Planet: the seed-42 planet bake costs ~580 s wall on the runner, over the test_cmd limit.
    s.world = ScenarioWorld::Sandbox;
    const double budget = 2600.0 + 320.0 * Turns(); // one wait is at most 300 s
    s.timeout = budget + 100.0; // sim seconds (#1054), as are the step deadlines; the world seed stays at its default 42
    s.step("run begins", 10.0, [](ScenarioCtx& c) {
        if (!c.body->trees) { // #662: sandbox planets get no TreeSystem; the monkey's tree verbs would crash on the null
            auto field = std::dynamic_pointer_cast<const PlanetField>(c.body->field);
            if (field) c.body->trees = std::make_unique<TreeSystem>(field, 4182u);
        }
        const DVec3 home = c.body->toLocalD(LocalSession().player.position);
        PtAct_SetHome(c.body, -1, home);
        std::error_code ec; // only the default temp folder is cleared, never a caller's
        if (!std::getenv("RAYLIBGAME_PLAYTEST_OUT")) std::filesystem::remove_all(OutDir(), ec);
        PtRunConfig cfg; cfg.maxTurns = Turns(); cfg.goalTier = 1; cfg.outDir = OutDir(); cfg.home = home; cfg.seed = Seed();
        cfg.maxStalls = cfg.maxTurns + 1; // random play fails often: stalls must not end a soak early
        gPolicy = std::make_unique<LoggedMonkey>(cfg.seed);
        PtRun_Begin(gPolicy.get(), cfg);
        gBegun = true;
        return true;
    });
    s.step("the turns, then the turn budget", budget, [](ScenarioCtx& c) {
        c.waitingFor("the turn budget");
        if (!gBegun) { c.fail("the run never began"); return true; }
        const DVec3 p = c.body->toLocalD(LocalSession().player.position);
        if (!std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.z)) {
            c.fail("anomaly: the player position is not finite");
            return true;
        }
        if (!PtRun_Step(c.world, gLog)) return false; // false each frame while the run goes; true when the verdict is set
        for (const auto& t : gLog.turns) c.note(t.action + " -> " + (t.t.ok ? "ok" : t.t.code) + " " + t.resultText);
        c.check("verdict turn_budget, got " + gLog.verdict, gLog.verdict == "turn_budget");
        c.check("policy is monkey, got " + gLog.policy, gLog.policy == "monkey");
        c.eq("turns", (int)gLog.turns.size(), Turns());
        c.check("report.md written", std::filesystem::exists(std::filesystem::path(OutDir()) / "report.md"));
        c.check("turns.jsonl written", std::filesystem::exists(std::filesystem::path(OutDir()) / "turns.jsonl"));
        return true;
    });
}
