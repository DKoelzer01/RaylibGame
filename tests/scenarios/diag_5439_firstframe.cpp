// (#5439 diag only, throwaway) Place 13 plots of 400 (200 with RAYLIBGAME_DIAG_5439_HALF=1) machines in one
// scenario step, arm Diag5439 right after placement returns, and check the timed frame's table printed
// by main.cpp plus that the layouts reached the sim thread. Not a product scenario; never pushed.
#include "scenario.h"
#include "diag5439.h"
#include "factory.h"
#include "plots.h"
#include "world.h"
#include <raymath.h>
#include <cmath>
#include <cstdlib>
#include <vector>

namespace {
uint64_t body0 = 0;
uint32_t plot0 = 0;
int firstPart = -1;
int placed = 0, plotsMade = 0;
}

SCENARIO("diag/5439-firstframe") {
    s.tags = { "diag" };
    s.world = ScenarioWorld::Sandbox;
    s.record = false;
    s.timeout = 180.0;
    auto placeBatch = [](ScenarioCtx& c, int basePi, bool noMachines) -> bool {
        const int perPlot = noMachines ? 0 : (getenv("RAYLIBGAME_DIAG_5439_HALF") && getenv("RAYLIBGAME_DIAG_5439_HALF")[0] == '1' ? 200 : 400);
        const int groupsPerPlot = perPlot / 4;
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 north = Vector3CrossProduct(dir, east);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        placed = 0; plotsMade = 0;
        for (int pi = 0; pi < 13; ++pi) {
            const int idx = basePi + pi;
            const float ex = ((idx % 4) - 1.5f) * 80.0f, nz = ((idx / 4) - 1.5f) * 80.0f;
            const Vector3 at = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius),
                Vector3Add(Vector3Scale(east, ex), Vector3Scale(north, nz))));
            Plot* plot = c.body->plots->plotFor(Vector3Scale(at, c.field->radius + c.field->elevation(at) + 0.05f), 0.0f, true);
            if (!plot) continue;
            ++plotsMade;
            for (int g = 0; g < groupsPerPlot; ++g) {
                const int bx = (g % 10) * 12, bz = (g / 10) * 5;
                const int gen = plot->place({ PartType::Generator, { bx, 0, bz }, 0 });
                const int m1 = plot->place({ PartType::Macerator, { bx + 3, 0, bz }, 0 });
                const int m2 = plot->place({ PartType::Macerator, { bx + 6, 0, bz }, 0 });
                const int ch = plot->place({ PartType::Chest, { bx + 9, 0, bz }, 0 });
                for (int x = 0; x < 8; ++x) plot->place({ PartType::Cable, { bx + x, 0, bz - 1 }, 0 });
                for (int x = 3; x < 11; ++x) plot->place({ PartType::Conveyor, { bx + x, 0, bz + 2 }, 0 });
                if (gen < 0 || m1 < 0 || m2 < 0 || ch < 0) continue;
                placed += 4;
                if (firstPart < 0) { body0 = c.body->id; plot0 = plot->id; firstPart = gen; }
            }
        }
        c.check("13 plots placed", plotsMade == 13, TextFormat("%d plots", plotsMade));
        c.check("machines placed", placed == 13 * perPlot, TextFormat("%d of %d", placed, 13 * perPlot));
        gPlotMeshBudgetMs = kPlotMeshBudgetMs; // (#5439 budgeted run: play's 12 ms, set here, not by renaming to perf/)
        Diag5439::Arm(); // after placement returns: frames are recorded until no dirty key is left
        return true;
    };
    const bool noMachines = getenv("RAYLIBGAME_DIAG_5439_NOMACHINES") && getenv("RAYLIBGAME_DIAG_5439_NOMACHINES")[0] == '1';
    const bool second = getenv("RAYLIBGAME_DIAG_5439_SECOND") && getenv("RAYLIBGAME_DIAG_5439_SECOND")[0] == '1';
    s.step("place 13 plots, arm the diag", 60.0, [placeBatch, noMachines](ScenarioCtx& c) {
        if (c.T < 1.0 || !WorldIdle()) return false;
        return placeBatch(c, 0, noMachines);
    });
    s.step("timed frame printed, layouts applied", 60.0, [](ScenarioCtx& c) {
        if (!Diag5439::done) return false;
        c.metric("diag frames", (double)Diag5439::frames.size(), "");
        if (firstPart >= 0) {
            bool valid = false;
            for (int i = 0; i < 10 && !valid; ++i) { valid = Factory::View(body0, plot0, firstPart).valid; if (!valid) Factory::WaitTicks(2); }
            c.check("first layout reached the sim thread", valid);
        }
        return true;
    });
    if (second) {
        int idleSteps = 0;
        s.step("idle ~200 frames, then place a second batch", 120.0, [placeBatch, &idleSteps](ScenarioCtx& c) {
            if (++idleSteps < 200) return false;
            return placeBatch(c, 13, false);
        });
        s.step("second batch timed", 60.0, [](ScenarioCtx& c) { return Diag5439::done; });
    }
}
