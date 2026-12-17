// playtest/report-labels (#3099): replay run in the flat sandbox world (no trees, so a spot set 10 m away stands
// in for "goto tree"). Turns 1-3 fail "craft kiln" (repeat_fail stall at turn 3); turns 4-5 goto spot/home charge travel.
#include "scenario.h"
#include "playersession.h"
#include "ptaction.h"
#include "ptpolicy.h"
#include "ptrun.h"
#include "scene.h"
#include "world.h"
#include <raymath.h>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <string>
#include <vector>

namespace {
PtPolicy_Replay gPolicy({ "ACT: craft kiln", "ACT: craft kiln", "ACT: craft kiln", "ACT: goto spot", "ACT: goto home" });
PtRunLog gLog;
bool gBegun = false;
std::string OutDir() { return (std::filesystem::temp_directory_path() / "raylibgame_playtest" / "report-labels").string(); }
// The value of the "labels" JSON field on one turns.jsonl line; "(no labels field)" when absent.
std::string LabelsOf(const std::string& line) {
    const size_t k = line.find("\"labels\":\"");
    if (k == std::string::npos) return "(no labels field)";
    const size_t v = k + 10;
    const size_t e = line.find('"', v);
    return e == std::string::npos ? std::string() : line.substr(v, e - v);
}
} // namespace

SCENARIO("playtest/report-labels") {
    s.tags = { "playtest", "local" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 60.0;
    s.step("run begins", 15.0, [](ScenarioCtx& c) {
        const DVec3 pl = c.body->toLocalD(LocalSession().player.position);
        const Vector3 up = Vector3Normalize(pl.toFloat());
        const Vector3 ref = std::fabs(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 };
        const Vector3 side = Vector3Normalize(Vector3CrossProduct(ref, up));
        const DVec3 spot = pl + side * 10.0f;
        const DVec3 home = pl + Vector3Scale(side, -10.0f);
        PtAct_SetHome(c.body, -1, home);
        PtAct_SetSpot(spot, "any_stone");
        std::error_code ec; std::filesystem::remove_all(OutDir(), ec);
        PtRunConfig cfg; cfg.maxTurns = 5; cfg.goalTier = 1; cfg.outDir = OutDir(); cfg.home = home; cfg.seed = 42;
        PtRun_Begin(&gPolicy, cfg);
        gBegun = true;
        return true;
    });
    s.step("labels in turns.jsonl and report.md", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("the turn budget");
        if (!gBegun) { c.fail("the run never began"); return true; }
        if (!PtRun_Step(c.world, gLog)) return false;
        c.check("verdict turn_budget, got " + gLog.verdict, gLog.verdict == "turn_budget");
        c.eq("turns", (int)gLog.turns.size(), 5);
        c.eq("stalls recorded", (int)gLog.stalls.size(), 1);
        if (!gLog.stalls.empty()) {
            c.check("stall rule repeat_fail, got " + gLog.stalls[0].rule, gLog.stalls[0].rule == "repeat_fail");
            c.eq("stall turn", gLog.stalls[0].turn, 3);
        }
        std::ifstream jf(std::filesystem::path(OutDir()) / "turns.jsonl");
        std::vector<std::string> lines;
        for (std::string ln; std::getline(jf, ln);) if (!ln.empty()) lines.push_back(ln);
        c.eq("turns.jsonl has 5 lines", (int)lines.size(), 5);
        if ((int)lines.size() == 5) {
            c.check("turn 1 labels empty, got " + LabelsOf(lines[0]), LabelsOf(lines[0]) == "");
            c.check("turn 2 labels empty, got " + LabelsOf(lines[1]), LabelsOf(lines[1]) == "");
            c.check("turn 3 labels empty, got " + LabelsOf(lines[2]), LabelsOf(lines[2]) == "");
            c.check("turn 4 labelled assist,shortcut, got " + LabelsOf(lines[3]), LabelsOf(lines[3]) == "assist,shortcut");
            c.check("turn 5 labelled shortcut, got " + LabelsOf(lines[4]), LabelsOf(lines[4]) == "shortcut");
        }
        std::ifstream rf(std::filesystem::path(OutDir()) / "report.md");
        const std::string report((std::istreambuf_iterator<char>(rf)), std::istreambuf_iterator<char>());
        c.check("report.md has the Assists heading", report.find("## Assists") != std::string::npos);
        c.check("counts assisted 1 shortcut 2",
                report.find("assisted turns: 1\nshortcut turns: 2\n") != std::string::npos);
        c.check("per-turn list",
                report.find("- turn 4: assist,shortcut\n- turn 5: shortcut\n") != std::string::npos);
        return true;
    });
    s.step("drain before exit", 60.0, [](ScenarioCtx& c) {
        // (#2833) the exit path does not quiesce the job pool: step until the streaming jobs drain or a 600-frame cap.
        static int frames = 0;
        c.waitingFor("the world to drain");
        if (WorldIdle()) { c.note("world idle after " + std::to_string(frames) + " drain frames"); return true; }
        if (++frames >= 600) { c.note("drain hit the 600-frame cap, world still busy"); return true; }
        return false;
    });
}
