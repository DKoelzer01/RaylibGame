// playtest/llm-fake (#3101, AI playtesters #3086, plan chunk 13): the LLM policy through the real run loop and the curl
// transport, with RAYLIBGAME_PLAYTEST_LLM_CMD replacing curl by a command that prints a fixture reply. No model is
// called. Run 1: three turns, each the fixture's action; the request file is written. Run 2: a failing command ends
// the run "llm_down" after 5 calls.
#include "scenario.h"
#include "playersession.h"
#include "ptaction.h"
#include "ptpolicyllm.h"
#include "ptreport.h"
#include "ptrun.h"
#include "scene.h"
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <memory>
#include <string>

namespace {
std::unique_ptr<PtPolicy_Llm> gPolicy;
PtRunLog gLog;
std::string Dir() { return (std::filesystem::temp_directory_path() / "raylibgame_playtest" / "llm-fake").string(); }
void SetCmd(const std::string& cmd) {
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_PLAYTEST_LLM_CMD", cmd.c_str());
#else
    setenv("RAYLIBGAME_PLAYTEST_LLM_CMD", cmd.c_str(), 1);
#endif
}
// Starts a 3-turn run of a fresh LLM policy (no retry wait) on the current command.
void Begin(ScenarioCtx& c) {
    const DVec3 home = c.body->toLocalD(LocalSession().player.position);
    PtAct_SetHome(c.body, -1, home);
    PtLlmConfig lc; lc.outDir = Dir(); lc.retryWaitMs = 0;
    gPolicy = std::make_unique<PtPolicy_Llm>(lc);
    gLog = PtRunLog{};
    PtRunConfig cfg; cfg.maxTurns = 3; cfg.goalTier = 99; cfg.home = home; cfg.seed = 1; // no outDir: no report
    PtRun_Begin(gPolicy.get(), cfg);
}
} // namespace

SCENARIO("playtest/llm-fake") {
    s.tags = { "playtest", "local" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 120.0;
    s.step("fixture reply, 3 turns", 60.0, [](ScenarioCtx& c) {
        static bool begun = false;
        if (!begun) {
            std::error_code ec; std::filesystem::remove_all(Dir(), ec); std::filesystem::create_directories(Dir(), ec);
            const std::string fixture = (std::filesystem::path(Dir()) / "reply.json").string();
            std::ofstream(fixture, std::ios::binary) << "{\"choices\":[{\"index\":0,\"message\":{\"role\":\"assistant\","
                "\"content\":\"THINK: logs first\\nACT: craft kiln\"},\"finish_reason\":\"stop\"}]}";
#ifdef _WIN32
            SetCmd("type \"" + fixture + "\"");
#else
            SetCmd("cat \"" + fixture + "\"");
#endif
            Begin(c);
            begun = true;
            return false;
        }
        if (!PtRun_Step(c.world, gLog)) return false;
        c.check("verdict turn_budget, got " + gLog.verdict, gLog.verdict == "turn_budget");
        c.eq("turns", (int)gLog.turns.size(), 3);
        for (const PtTurnLog& t : gLog.turns) {
            c.check("action is the fixture's, got " + t.action, t.action == "craft kiln");
            c.check("turn parsed", t.t.parsed);
        }
        c.eq("model calls", gPolicy->calls, 3);
        c.check("req.json written", std::filesystem::exists(std::filesystem::path(Dir()) / "req.json"));
        return true;
    });
    s.step("failing command, llm_down after 5 calls", 60.0, [](ScenarioCtx& c) {
        static bool begun = false;
        if (!begun) {
#ifdef _WIN32
            SetCmd("cmd /c exit 1");
#else
            SetCmd("false");
#endif
            Begin(c);
            begun = true;
            return false;
        }
        if (!PtRun_Step(c.world, gLog)) return false;
        SetCmd("");
        c.check("verdict llm_down, got " + gLog.verdict, gLog.verdict == "llm_down");
        c.eq("model calls", gPolicy->calls, 5);
        c.eq("turns", (int)gLog.turns.size(), 0);
        return true;
    });
}
