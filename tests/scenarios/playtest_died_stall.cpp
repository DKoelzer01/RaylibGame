// playtest/died-stall (#3099, AI playtesters #3086, plan chunk 9): a replay policy that asks for "wait 3" every turn runs
// through the real PtRun loop on a sandbox world. Mid-wait the scenario drops the player's health to 0 with creative off,
// so the engine kills the player during turn 1: PtRun_Step must record exactly one died stall at turn 1 (assist "hint"),
// PtTurn.died coming from survival.deaths rising. The last step drains the world before exit (#2833).
#include "scenario.h"
#include "playersession.h"
#include "survival.h"
#include "ptparse.h"
#include "ptpolicy.h"
#include "ptrun.h"
#include "world.h"
#include <filesystem>
#include <string>

namespace {
// Waits ~3 s of game time per turn: long enough for the engine to run the death on a later frame.
struct PtPolicy_Wait : PtPolicy {
    const char* Name() const override { return "wait-replay"; }
    bool Next(const PtObs&, PtAction& out) override { std::string err; return PtParse_Action("wait 3", out, err); }
};
PtPolicy_Wait gPolicy;
PtRunLog gLog;
bool gBegun = false;
std::string OutDir() { return (std::filesystem::temp_directory_path() / "raylibgame_playtest" / "died-stall").string(); }
} // namespace

SCENARIO("playtest/died-stall") {
    s.tags = { "playtest", "local" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 60.0;
    s.step("run begins", 10.0, [](ScenarioCtx& c) {
        const DVec3 home = c.body->toLocalD(LocalSession().player.position);
        PtAct_SetHome(c.body, -1, home);
        std::error_code ec; std::filesystem::remove_all(OutDir(), ec);
        PtRunConfig cfg; cfg.maxTurns = 4; cfg.goalTier = 99; cfg.outDir = OutDir(); cfg.home = home; cfg.seed = 42;
        PtRun_Begin(&gPolicy, cfg);
        gBegun = true;
        return true;
    });
    s.step("die mid-wait: one died stall", 60.0, [](ScenarioCtx& c) {
        c.waitingFor("the died stall");
        if (!gBegun) { c.fail("the run never began"); return true; }
        static bool killed = false, done = false;
        if (done) return true;
        const bool ended = PtRun_Step(c.world, gLog);
        // Turn 1 ("wait 3", ~3 real s, many frames) is in flight and gDeathsAtBegin was captured in this same call; the
        // engine's Survival_Step processes health <= 0 on a later frame, so deaths rises during turn 1.
        if (!killed && gLog.turns.empty()) {
            LocalSession().terrainTool.creative = false;
            survival.invulnerable = false;
            survival.food = 0.0f; // prevent well-fed healing from masking health <= 0
            survival.health = 0.0f;
            killed = true;
        }
        if (!gLog.stalls.empty() || ended) {
            done = true;
            c.check("one stall recorded, got " + std::to_string(gLog.stalls.size()), gLog.stalls.size() == 1);
            if (!gLog.stalls.empty()) {
                const PtStallRec& st = gLog.stalls[0];
                c.check("stall rule died, got " + st.rule, st.rule == "died");
                c.eq("stall turn", st.turn, 1);
                c.check("stall assist hint, got " + st.assist, st.assist == "hint");
            }
            c.check("the player died", survival.deaths >= 1);
        }
        return done;
    });
    s.step("drain before exit", 300.0, [](ScenarioCtx& c) {
        // (#3099 mitigation, #2833) the exit path does not quiesce the job pool: a terrain job still running at exit
        // SIGSEGVs on a worker. Step until the streaming jobs drain (WorldIdle) or a 600-frame cap; the deadline is
        // a backstop only (it is held while the world is not idle), the scenario's 60 s wall timeout the real bound.
        static int frames = 0;
        c.waitingFor("the world to drain");
        if (WorldIdle()) { c.note("world idle after " + std::to_string(frames) + " drain frames"); return true; }
        if (++frames >= 600) { c.note("drain hit the 600-frame cap, world still busy"); return true; }
        return false;
    });
}
