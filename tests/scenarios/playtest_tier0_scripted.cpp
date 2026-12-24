// playtest/tier0-scripted (#3099, AI playtesters #3086, milestone M1a): the run loop (ptrun) drives the scripted tier-0
// policy on a fresh seed-42 planet with an empty inventory, one PtRun_Step a frame, until the tier closes. Checks the
// tier reached, the turn budget, that no action failed twice in a row, and the report files.
#include "scenario.h"
#include "playersession.h"
#include "plots.h"
#include "ptaction.h"
#include "ptpolicy.h"
#include "ptreport.h"
#include "ptrun.h"
#include "scene.h"
#include "world.h"
#include <raymath.h>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <string>

namespace {
PtPolicy_Scripted gPolicy;
PtRunLog gLog;
bool gBegun = false;
std::string OutDir() { return (std::filesystem::temp_directory_path() / "raylibgame_playtest" / "tier0-scripted").string(); }
} // namespace

SCENARIO("playtest/tier0-scripted") {
    s.tags = { "playtest", "local" };
    s.world = ScenarioWorld::Planet;
    s.seed = 42;
    s.env = { { "RAYLIBGAME_FACTORY_LOCKSTEP", "1" } };
    s.timeout = 600.0;
    s.step("home set where the spawn settles", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("the player to stand still for 3 s");
        // The spawn is lifted ~38 m once in the first seconds (#3133): take home after 3 s without moving.
        static DVec3 last{}; static double stillSince = 0;
        const DVec3 now = c.body->toLocalD(LocalSession().player.position);
        if ((now - last).length() > 0.05) { last = now; stillSince = c.T; }
        if (c.T < 1.0 || c.T - stillSince < 3.0) return false;
        Planetoid* b = c.body;
        if (!b->plots) b->plots = std::make_unique<PlotSet>();
        const Vector3 home = b->toLocalOf(LocalSession().player.position, c.world.renderOrigin);
        const Vector3 up = Vector3Normalize(home);
        const Vector3 side = Vector3Normalize(Vector3CrossProduct(up, { 0, 1, 0 }));
        Plot* plot = b->plots->plotFor(Vector3Add(home, Vector3Scale(side, 3.0f)), 0.0f, true);
        c.check("home plot made", plot != nullptr);
        if (!plot) return true;
        PtAct_SetHome(b, (int)plot->id, now);
        std::error_code ec; std::filesystem::remove_all(OutDir(), ec);
        PtRunConfig cfg; cfg.maxTurns = 120; cfg.goalTier = 1; cfg.outDir = OutDir(); cfg.home = now; cfg.seed = 42;
        PtRun_Begin(&gPolicy, cfg);
        gBegun = true;
        return true;
    });
    s.step("the scripted policy closes tier 0", 540.0, [](ScenarioCtx& c) {
        c.waitingFor("tier 1");
        if (!gBegun) { c.fail("the run never began"); return true; }
        const bool done = PtRun_Step(c.world, gLog);
        // Trace each turn as it ends, flushed: the notes below are written only at run end, so a killed run has none.
        static size_t printed = 0;
        for (; printed < gLog.turns.size(); ++printed) {
            const PtTurnLog& t = gLog.turns[printed];
            std::printf("tier0 turn %d: %s -> %s %s (sim %.1f s, game %.1f s)\n", t.t.turn, t.action.c_str(),
                        t.t.ok ? "ok" : t.t.code.c_str(), t.resultText.c_str(), c.T, t.t.gameSeconds);
            std::fflush(stdout);
        }
        if (!done) return false;
        for (const auto& t : gLog.turns) c.note(t.action + " -> " + (t.t.ok ? "ok" : t.t.code) + " " + t.resultText);
        c.check("verdict PASS (tier 1 reached), got " + gLog.verdict, gLog.verdict == "PASS");
        c.lt("turns", (double)gLog.turns.size(), 121.0);
        // No action failed twice in a row (the scripted policy retries a failure once, then moves on).
        int twice = 0;
        for (size_t i = 1; i < gLog.turns.size(); ++i)
            if (!gLog.turns[i].t.ok && !gLog.turns[i - 1].t.ok && gLog.turns[i].action == gLog.turns[i - 1].action) ++twice;
        c.eq("actions that failed twice", twice, 0);
        c.metric("game_min_tier0", gLog.gameMin, "min");
        c.metric("turns_tier0", (double)gLog.turns.size(), "turns");
        for (const char* f : { "report.md", "milestones.csv", "turns.jsonl", "stalls.md", "handbook.md" })
            c.check(std::string("report file ") + f, std::filesystem::exists(std::filesystem::path(OutDir()) / f));
        // Every tier-0 task is a milestone, the last one included (it closes the tier), then the TIER CLOSED row.
        int tier0 = 0;
        for (const PtMilestone& m : gLog.milestones) if (m.tier == 0 && m.task != "TIER CLOSED") ++tier0;
        c.eq("tier-0 milestones", tier0, 7);
        std::ifstream rf(std::filesystem::path(OutDir()) / "report.md");
        const std::string report((std::istreambuf_iterator<char>(rf)), std::istreambuf_iterator<char>());
        c.check("report.md has TIER CLOSED", report.find("TIER CLOSED") != std::string::npos);
        return true;
    });
}
