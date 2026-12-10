// factory/gem-byproduct (#2211): gems are a rare byproduct of crushing their host stone (the user, 2026-11-28: mining stone
// drops none; formations, #1474, are the main source). An LV macerator on a generator crushes 800 granite: 1600 sand, and
// by chance (machine_recipes.txt, 0.25% amethyst and 0.5% quartz, GUESS rates) exactly 2 amethyst and 4 quartz: the chance
// is carried per machine, so the count is exact, not a range. The factory runs fast (SetSpeed) to crush 800 in seconds.
#include "scenario.h"
#include "buildtool.h"
#include "factory.h"
#include "plots.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>
#include <string>

namespace {
Plot* plot = nullptr;
uint64_t bodyId = 0;
int gen = -1, mac = -1;
constexpr int kStones = 800;
bool Place(ScenarioCtx& c, PartType t, Int3 at) { return BuildTool_Place(*c.body, *plot, { t, at, 0 }, false); }
int Count(const std::vector<std::pair<std::string, int>>& slots, const char* item) { int n = 0; for (const auto& [i, k] : slots) if (i == item) n += k; return n; }
MachineView ViewOf(int part) { // (View follows one machine: the first call after a switch is stale)
    Factory::View(bodyId, plot->id, part); Factory::WaitTicks(2);
    return Factory::View(bodyId, plot->id, part);
}
}

SCENARIO("factory/gem-byproduct") {
    s.tags = { "factory", "machines" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 120.0;
    s.step("an LV generator cabled to a macerator", 10.0, [](ScenarioCtx& c) {
        if (c.T < 1.0) return false;
        terrainTool.creative = true;
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 at = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 2.0f)));
        const Vector3 ground = Vector3Scale(at, c.field->radius + c.field->elevation(at) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        bodyId = c.body->id;
        bool ok = Place(c, PartType::Generator, { 0, 0, 0 }) && Place(c, PartType::Macerator, { 3, 0, 0 });
        for (int x = 0; x <= 4 && ok; ++x) ok = Place(c, PartType::Cable, { x, 0, -1 });
        if (!c.check("generator, macerator and cable placed", ok)) return true;
        gen = plot->partAt({ 0, 0, 0 }); mac = plot->partAt({ 3, 0, 0 });
        c.camera(plot->toBody({ 2.0f, 2.5f, -4.5f }), plot->toBody({ 2.0f, 0.5f, 0.5f }), plot->up);
        Factory::Sync(c.world);
        return true;
    });
    s.step("800 granite in, the factory fast", 5.0, [](ScenarioCtx& c) {
        Factory::Sync(c.world);
        if (c.T < 1.0) return false;
        Factory::InsertFuel(bodyId, plot->id, gen, "coal", 16);
        Factory::Insert(bodyId, plot->id, mac, "granite", kStones);
        c.eq("all 800 granite went in", Count(ViewOf(mac).inSlots, "granite"), kStones);
        Factory::SetSpeed(200);
        return true;
    });
    s.step("crushed: 1600 sand, 2 amethyst and 4 quartz", 90.0, [](ScenarioCtx& c) {
        static double fuelled = 0.0;
        if (c.t - fuelled > 0.5) { fuelled = c.t; Factory::InsertFuel(bodyId, plot->id, gen, "coal", 16); } // (kept burning)
        const MachineView v = ViewOf(mac);
        const int left = Count(v.inSlots, "granite"), sand = Count(v.outSlots, "sand");
        c.waitingFor(TextFormat("granite %d left, sand %d, amethyst %d, quartz %d", left, sand, Count(v.outSlots, "amethyst"), Count(v.outSlots, "quartz")));
        if (left > 0 || sand < 2 * kStones) return false;
        Factory::SetSpeed(1);
        c.eq("sand: 2 a stone", sand, 2 * kStones);
        c.eq("amethyst: 0.25% of 800, exactly", Count(v.outSlots, "amethyst"), 2);
        c.eq("quartz: 0.5% of 800, exactly", Count(v.outSlots, "quartz"), 4);
        c.metric("amethyst per 1000 granite", 1000.0 * Count(v.outSlots, "amethyst") / kStones, "");
        return true;
    });
}
