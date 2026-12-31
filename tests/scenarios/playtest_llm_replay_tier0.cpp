// playtest/llm-replay-tier0 (#3101, AI playtesters #3086, plan chunk 14): the LLM policy closes tier 0 on the seed-42
// planet with RAYLIBGAME_PLAYTEST_LLM_CMD replacing curl by a script that prints reply k on call k. The replies are the
// scripted tier-0 run's actions as model replies (THINK + ACT lines), with a `note` first, so the prompt, transport,
// reply parsing and handbook paths all run without a model. Checks tier 1, every reply parsed, the handbook line.
#include "scenario.h"
#include "playersession.h"
#include "plots.h"
#include "ptaction.h"
#include "ptpolicyllm.h"
#include "ptreport.h"
#include "ptrun.h"
#include "scene.h"
#include "world.h"
#include <raymath.h>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <memory>
#include <string>
#include <vector>

namespace {
// The scripted tier-0 run's actions on seed 42 (playtest/tier0-scripted), in PtParse_Action form.
const std::vector<std::string> kReplies = {
    "note planks come from logs, the pickaxe from a head, planks and fibre",
    "goto tree", "gather tree 5", "goto bush", "gather bush 2", "goto stone", "gather stone 4",
    "craft stone_pick_head", "craft maple_planks 2", "craft stone_pickaxe", "equip stone_pickaxe",
    "mine any_stone 16", "mine clay 4", "craft crucible_mold", "craft campfire", "goto home", "place campfire",
    "insert campfire crucible_mold", "insert campfire any_planks fuel 2", "wait 300 campfire", "take campfire",
};
std::unique_ptr<PtPolicy_Llm> gPolicy;
PtRunLog gLog;
bool gBegun = false;
std::string Dir() { return (std::filesystem::temp_directory_path() / "raylibgame_playtest" / "llm-replay-tier0").string(); }
std::string P(const std::string& name) { return (std::filesystem::path(Dir()) / name).string(); }
void SetCmd(const std::string& cmd) {
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_PLAYTEST_LLM_CMD", cmd.c_str());
#else
    setenv("RAYLIBGAME_PLAYTEST_LLM_CMD", cmd.c_str(), 1);
#endif
}
// Writes reply k (1-based) as r<k>.json, a counter, and a script that prints the next reply on each call.
void WriteFixtures() {
    std::error_code ec; std::filesystem::remove_all(Dir(), ec); std::filesystem::create_directories(Dir(), ec);
    for (size_t k = 0; k < kReplies.size(); ++k)
        std::ofstream(P("r" + std::to_string(k + 1) + ".json"), std::ios::binary)
            << "{\"choices\":[{\"index\":0,\"message\":{\"role\":\"assistant\",\"content\":\"THINK: next step\\nACT: "
            << kReplies[k] << "\"},\"finish_reason\":\"stop\"}]}";
    std::ofstream(P("n.txt"), std::ios::binary) << "0\n";
#ifdef _WIN32
    std::ofstream(P("next.bat"), std::ios::binary)
        << "@echo off\r\nset /p n=<\"" << P("n.txt") << "\"\r\nset /a n=n+1\r\n>\"" << P("n.txt") << "\" echo %n%\r\n"
        << "type \"" << Dir() << "\\r%n%.json\"\r\n";
    SetCmd("\"" + P("next.bat") + "\"");
#else
    std::ofstream(P("next.sh"), std::ios::binary)
        << "n=$(cat '" << P("n.txt") << "'); n=$((n+1)); echo $n > '" << P("n.txt") << "'; cat '" << Dir() << "/r'$n'.json'\n";
    SetCmd("sh '" + P("next.sh") + "'");
#endif
}
} // namespace

SCENARIO("playtest/llm-replay-tier0") {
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
        WriteFixtures();
        PtLlmConfig lc; lc.outDir = Dir(); lc.retryWaitMs = 0;
        gPolicy = std::make_unique<PtPolicy_Llm>(lc);
        PtRunConfig cfg; cfg.maxTurns = 40; cfg.goalTier = 1; cfg.outDir = P("report"); cfg.home = now; cfg.seed = 42;
        PtRun_Begin(gPolicy.get(), cfg);
        gBegun = true;
        return true;
    });
    s.step("the LLM policy closes tier 0 on replayed replies", 540.0, [](ScenarioCtx& c) {
        c.waitingFor("tier 1");
        if (!gBegun) { c.fail("the run never began"); return true; }
        if (!PtRun_Step(c.world, gLog)) return false;
        SetCmd("");
        for (const auto& t : gLog.turns) c.note(t.action + " -> " + (t.t.ok ? "ok" : t.t.code) + " " + t.resultText);
        c.check("verdict PASS (tier 1 reached), got " + gLog.verdict, gLog.verdict == "PASS");
        int unparsed = 0;
        for (const auto& t : gLog.turns) if (!t.t.parsed) ++unparsed;
        c.eq("unparsed replies", unparsed, 0);
        c.check("model calls == turns", gPolicy->calls == (int)gLog.turns.size());
        std::ifstream hf(std::filesystem::path(P("report")) / "handbook.md");
        const std::string hb((std::istreambuf_iterator<char>(hf)), std::istreambuf_iterator<char>());
        c.check("handbook.md has the replayed note", hb.find("planks come from logs") != std::string::npos);
        c.metric("turns_tier0", (double)gLog.turns.size(), "turns");
        return true;
    });
}
