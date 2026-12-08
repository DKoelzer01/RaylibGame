// playtest/stall-detect (#3099, AI playtesters #3086, plan chunk 9): a replay policy that asks for "craft kiln" every
// turn (not known at tier 0, so each turn fails the same way) runs through the real loop on a sandbox world. The stall
// detector must record exactly one repeat_fail stall, at turn 3, with assist 1 (the hint), and the run must end on its
// 8-turn budget with the report files written.
#include "scenario.h"
#include "playersession.h"
#include "ptaction.h"
#include "ptparse.h"
#include "ptpolicy.h"
#include "ptreport.h"
#include "ptrun.h"
#include "scene.h"
#include <filesystem>
#include <string>

namespace {
// Replays one fixed line forever; the loop's turn budget ends the run.
struct PtPolicy_Repeat : PtPolicy {
    const char* Name() const override { return "replay"; }
    bool Next(const PtObs&, PtAction& out) override { std::string err; return PtParse_Action("craft kiln", out, err); }
};
PtPolicy_Repeat gPolicy;
PtRunLog gLog;
bool gBegun = false;
std::string OutDir() { return (std::filesystem::temp_directory_path() / "raylibgame_playtest" / "stall-detect").string(); }
} // namespace

SCENARIO("playtest/stall-detect") {
    s.tags = { "playtest", "local" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 120.0;
    s.step("run begins", 10.0, [](ScenarioCtx& c) {
        const DVec3 home = c.body->toLocalD(LocalSession().player.position);
        PtAct_SetHome(c.body, -1, home);
        std::error_code ec; std::filesystem::remove_all(OutDir(), ec);
        PtRunConfig cfg; cfg.maxTurns = 8; cfg.goalTier = 1; cfg.outDir = OutDir(); cfg.home = home; cfg.seed = 1;
        PtRun_Begin(&gPolicy, cfg);
        gBegun = true;
        return true;
    });
    s.step("8 failed turns, one stall", 90.0, [](ScenarioCtx& c) {
        c.waitingFor("the turn budget");
        if (!gBegun) { c.fail("the run never began"); return true; }
        if (!PtRun_Step(c.world, gLog)) return false;
        c.check("verdict turn_budget, got " + gLog.verdict, gLog.verdict == "turn_budget");
        c.eq("turns", (int)gLog.turns.size(), 8);
        c.eq("stalls recorded", (int)gLog.stalls.size(), 1);
        if (!gLog.stalls.empty()) {
            const PtStallRec& st = gLog.stalls[0];
            c.check("stall rule repeat_fail, got " + st.rule, st.rule == "repeat_fail");
            c.eq("stall turn", st.turn, 3);
            c.check("stall assist hint, got " + st.assist, st.assist == "hint");
            c.check("stall tried craft kiln, got " + st.tried, st.tried == "craft kiln");
        }
        for (const char* f : { "report.md", "stalls.md", "turns.jsonl" })
            c.check(std::string("report file ") + f, std::filesystem::exists(std::filesystem::path(OutDir()) / f));
        return true;
    });
}
