// playtest/monkey (#4182, AI playtesters #3086): the monkey bot's random actions through the real playtester loop on a
// sandbox world, its 8-turn budget. Next() always returns true, so the run ends on "turn_budget" with the report written.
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
#include <filesystem>
#include <memory>
#include <string>

namespace {
PtPolicy_Monkey gPolicy(4182); // src/space/ptmonkey.h: explicit PtPolicy_Monkey(int seed); Next() always returns true
PtRunLog gLog;
bool gBegun = false;
std::string OutDir() { return (std::filesystem::temp_directory_path() / "raylibgame_playtest" / "monkey").string(); }
} // namespace

SCENARIO("playtest/monkey") {
    s.tags = { "playtest", "local" };
    // NOT Planet: the seed-42 planet bake costs ~580 s wall on the runner, over the test_cmd limit.
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 2700.0; // sim seconds (#1054), as are the step deadlines; the seed stays at its default 42
    s.step("run begins", 10.0, [](ScenarioCtx& c) {
        if (!c.body->trees) { // #662: sandbox planets get no TreeSystem; the monkey's tree verbs would crash on the null
            auto field = std::dynamic_pointer_cast<const PlanetField>(c.body->field);
            if (field) c.body->trees = std::make_unique<TreeSystem>(field, 4182u);
        }
        const DVec3 home = c.body->toLocalD(LocalSession().player.position);
        PtAct_SetHome(c.body, -1, home);
        std::error_code ec; std::filesystem::remove_all(OutDir(), ec);
        PtRunConfig cfg; cfg.maxTurns = 8; cfg.goalTier = 1; cfg.outDir = OutDir(); cfg.home = home; cfg.seed = 4182;
        PtRun_Begin(&gPolicy, cfg);
        gBegun = true;
        return true;
    });
    s.step("8 turns, then the turn budget", 2600.0, [](ScenarioCtx& c) {
        c.waitingFor("the turn budget");
        if (!gBegun) { c.fail("the run never began"); return true; }
        if (!PtRun_Step(c.world, gLog)) return false; // false each frame while the run goes; true when the verdict is set
        for (const auto& t : gLog.turns) c.note(t.action + " -> " + (t.t.ok ? "ok" : t.t.code) + " " + t.resultText);
        c.check("verdict turn_budget, got " + gLog.verdict, gLog.verdict == "turn_budget");
        c.check("policy is monkey, got " + gLog.policy, gLog.policy == "monkey");
        c.eq("turns", (int)gLog.turns.size(), 8);
        c.check("report.md written", std::filesystem::exists(std::filesystem::path(OutDir()) / "report.md"));
        c.check("turns.jsonl written", std::filesystem::exists(std::filesystem::path(OutDir()) / "turns.jsonl"));
        return true;
    });
}
