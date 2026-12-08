// playtest/tier0-llm (#3086 chunk 15): the real LLM policy plays tier 0 on the seed-42 planet.
// Needs a model server (RAYLIBGAME_PLAYTEST_LLM_URL) and is local-only.
// Env switches: RAYLIBGAME_PLAYTEST_LLM_URL, RAYLIBGAME_PLAYTEST_OUT, RAYLIBGAME_PLAYTEST_TURNS, RAYLIBGAME_PLAYTEST_MODEL, RAYLIBGAME_PLAYTEST_LOOK.
#include "scenario.h"
#include "playersession.h"
#include "plots.h"
#include "ptaction.h"
#include "ptframe.h"
#include "ptpolicyllm.h"
#include "ptreport.h"
#include "ptrun.h"
#include "scene.h"
#include "world.h"
#include <raymath.h>
#include <cstdlib>
#include <filesystem>
#include <memory>
#include <string>

namespace {
std::unique_ptr<PtPolicy_Llm> gPolicy;
PtRunLog gLog;
bool gSkip = false;
} // namespace

SCENARIO("playtest/tier0-llm") {
    s.tags = { "playtest", "local" };
    s.world = ScenarioWorld::Planet;
    s.seed = 42;
    s.env = { { "RAYLIBGAME_FACTORY_LOCKSTEP", "1" } };
    s.timeout = 10800.0; // 3 h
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
        if (!plot) { gSkip = true; return true; } // the failed check stands; step 2 must not run without a policy
        PtAct_SetHome(b, (int)plot->id, now);
        const char* url = std::getenv("RAYLIBGAME_PLAYTEST_LLM_URL");
        if (!url || url[0] == '\0') {
            c.note("skipped: RAYLIBGAME_PLAYTEST_LLM_URL not set (needs a model server)");
            gSkip = true;
            return true;
        }
        PtLlmConfig lc; lc.url = url;
        // RAYLIBGAME_PLAYTEST_OUT: report dir; default the system temp folder's playtest folder.
        const char* out = std::getenv("RAYLIBGAME_PLAYTEST_OUT");
        const std::string dir = (out && out[0] != '\0')
            ? out
            : (std::filesystem::temp_directory_path() / "raylibgame_playtest" / "tier0-llm").string();
        lc.outDir = dir;
        std::error_code ec; std::filesystem::create_directories(dir, ec);
        // RAYLIBGAME_PLAYTEST_TURNS: maxTurns, default 300 (the default when <= 0).
        const char* turns = std::getenv("RAYLIBGAME_PLAYTEST_TURNS");
        int maxTurns = 300;
        if (turns) { const int n = std::atoi(turns); if (n > 0) maxTurns = n; }
        // RAYLIBGAME_PLAYTEST_MODEL: lc.model when set and non-empty.
        const char* model = std::getenv("RAYLIBGAME_PLAYTEST_MODEL");
        if (model && model[0] != '\0') lc.model = model;
        const char* lookEnv = std::getenv("RAYLIBGAME_PLAYTEST_LOOK");
        if (lookEnv && lookEnv[0] != '\0' && std::string(lookEnv) != "0") {
            const std::string looksDir = (std::filesystem::path(dir) / "looks").string();
            std::error_code ec2;
            std::filesystem::create_directories(looksDir, ec2);
            lc.frameGrab = [looksDir](int n) { return PtFrame_GrabBase64(512, looksDir + "/look_" + std::to_string(n) + ".png"); };
        }
        // RAYLIBGAME_PLAYTEST_LOOK_EVERY: every Nth turn the prompt carries a frame (#3218); default 0 (off).
        // A frame needs a grab: leave RAYLIBGAME_PLAYTEST_LOOK enabled too.
        const char* everyEnv = std::getenv("RAYLIBGAME_PLAYTEST_LOOK_EVERY");
        if (everyEnv && everyEnv[0] != '\0') lc.lookEvery = std::atoi(everyEnv);
        PtRunConfig cfg;
        cfg.maxTurns = maxTurns;
        cfg.goalTier = 1;
        cfg.outDir = (std::filesystem::path(dir) / "report").string();
        cfg.home = now;
        cfg.seed = 42;
        cfg.model = lc.model;
        gPolicy = std::make_unique<PtPolicy_Llm>(lc);
        PtRun_Begin(gPolicy.get(), cfg);
        return true;
    });
    s.step("the LLM policy plays tier 0", 10700.0, [](ScenarioCtx& c) {
        c.waitingFor("tier 1 or the turn budget");
        if (gSkip) {
            // A skipped run still checks something: the harness fails a scenario with no checks.
            c.check("skipped: no model server needed", true, "RAYLIBGAME_PLAYTEST_LLM_URL not set");
            return true;
        }
        if (!PtRun_Step(c.world, gLog)) return false;
        for (const auto& t : gLog.turns) c.note(t.action + " -> " + (t.t.ok ? "ok" : t.t.code) + " " + t.resultText);
        c.note("verdict " + gLog.verdict);
        int unparsed = 0;
        for (const auto& t : gLog.turns) if (!t.t.parsed) ++unparsed;
        c.metric("turns", (double)gLog.turns.size(), "turns");
        c.metric("unparsed", (double)unparsed, "replies");
        c.metric("model_calls", (double)gPolicy->calls, "calls");
        c.metric("looks", (double)gPolicy->looks, "calls");
        c.metric("looks_empty", (double)gPolicy->looksEmpty, "calls");
        c.metric("prompt_tokens", (double)gPolicy->totalPromptTokens, "tokens");
        c.metric("completion_tokens", (double)gPolicy->totalCompletionTokens, "tokens");
        c.check("the run ended with a verdict", !gLog.verdict.empty());
        return true;
    });
}
