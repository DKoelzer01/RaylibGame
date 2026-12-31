// (#5439 diag only, throwaway) Realistic first-frame cases on current staging: one full plot (100 groups,
// 400 machines), then one extra machine / one conveyor cell / nothing, recording 10 frames after; or 13
// full plots saved and loaded, recording the first frame after the load. RAYLIBGAME_DIAG_5439_CASE =
// machine | cell | base | load. Columns: head (SyncGrassBlockers), meshDirty, unaccounted in the worst
// frame, printed by Diag5439. Never pushed.
#include "scenario.h"
#include "diag5439.h"
#include "plots.h"
#include "world.h"
#include <raymath.h>
#include <cstdlib>

namespace {
Plot* targetPlot = nullptr;
bool caseDone = false;

bool fillPlot(ScenarioCtx& c, int idx) {
    const Vector3 dir = c.spawnDirLocal();
    const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
    const Vector3 north = Vector3CrossProduct(dir, east);
    if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
    const float ex = ((idx % 4) - 1.5f) * 80.0f, nz = ((idx / 4) - 1.5f) * 80.0f;
    const Vector3 at = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius),
        Vector3Add(Vector3Scale(east, ex), Vector3Scale(north, nz))));
    Plot* plot = c.body->plots->plotFor(Vector3Scale(at, c.field->radius + c.field->elevation(at) + 0.05f), 0.0f, true);
    if (!plot) return false;
    for (int g = 0; g < 100; ++g) {
        const int bx = (g % 10) * 12, bz = (g / 10) * 5;
        plot->place({ PartType::Generator, { bx, 0, bz }, 0 });
        plot->place({ PartType::Macerator, { bx + 3, 0, bz }, 0 });
        plot->place({ PartType::Macerator, { bx + 6, 0, bz }, 0 });
        plot->place({ PartType::Chest, { bx + 9, 0, bz }, 0 });
        for (int x = 0; x < 8; ++x) plot->place({ PartType::Cable, { bx + x, 0, bz - 1 }, 0 });
        for (int x = 3; x < 11; ++x) plot->place({ PartType::Conveyor, { bx + x, 0, bz + 2 }, 0 });
    }
    return true;
}
}

SCENARIO("diag/5439-realistic") {
    s.tags = { "diag" };
    s.world = ScenarioWorld::Sandbox;
    s.record = false;
    s.timeout = 300.0;
    const char* cs = getenv("RAYLIBGAME_DIAG_5439_CASE");
    const std::string kase = cs ? cs : "base";
    const bool isLoad = kase == "load";
    s.step(isLoad ? "place 13 full plots, wait for meshes" : "place one full plot, wait for meshes", 180.0, [isLoad](ScenarioCtx& c) {
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (isLoad) { for (int i = 0; i < 13; ++i) if (!fillPlot(c, i)) return false; }
        else { if (!fillPlot(c, 0)) return false; targetPlot = c.body->plots->plots.front().get(); }
        gPlotMeshBudgetMs = kPlotMeshBudgetMs; // play's 12 ms, as in the budgeted run
        Diag5439::Arm();
        return true;
    });
    s.step("setup meshes drained", 180.0, [](ScenarioCtx& c) { return Diag5439::done; });
    if (isLoad) {
        s.step("save, load, arm for the first frame after the load", 120.0, [](ScenarioCtx& c) {
            if (caseDone) return true;
            const bool saved = SaveWorld(c.world);
            const bool loaded = saved && LoadWorldSave(c.world);
            c.check("saved and loaded 13 plots", loaded, LastLoadError());
            gPlotMeshBudgetMs = kPlotMeshBudgetMs;
            Diag5439::ArmFrames(1, "load");
            caseDone = true;
            return true;
        });
    } else {
        s.step("case: one machine / one conveyor cell / base, record 10 frames", 60.0, [kase](ScenarioCtx& c) {
            if (caseDone) return true;
            if (kase == "machine") {
                int placed = -1; Int3 at{ -1, 0, -1 }; // Generator is 2x2x2: scan for the first cell whose footprint fits
                for (int z = 0; placed < 0 && z < 128; ++z) for (int x = 0; placed < 0 && x < 128; ++x) { placed = targetPlot->place({ PartType::Generator, { x, 0, z }, 0 }); if (placed >= 0) at = { x, 0, z }; }
                c.check("one machine placed", placed >= 0, TextFormat("placed=%d at %d,%d,%d", placed, at.x, at.y, at.z));
                Diag5439::ArmFrames(10, "machine");
            }
            else if (kase == "cell") { targetPlot->place({ PartType::Conveyor, { 2, 0, 1 }, 0 }); Diag5439::ArmFrames(10, "cell"); }
            else Diag5439::ArmFrames(10, "base");
            c.note(TextFormat("case %s: dirtySections=%d changedCells=%zu", kase.c_str(), targetPlot->dirtySectionCount(), targetPlot->changedCells.size()));
            caseDone = true;
            return true;
        });
    }
    s.step("case frames printed", 60.0, [](ScenarioCtx& c) { if (!Diag5439::done) return false; c.check("diag frames printed", Diag5439::done); return true; });
}
