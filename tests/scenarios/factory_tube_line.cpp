// factory/tube-line (#1695): a single player's tube factory, laid with the tube tool and paid for in tube items. Chest A
// holds sand and stone; its tube splits, one branch (filter: sand) into a kiln, the other (filter: stone) into chest C, and
// a third tube carries the kiln's glass to chest B. Counts what arrives. The filters are set on the runs here: the tool has no
// way to set one yet.
#include "scenario.h"
#include "belttool.h"
#include "buildtool.h"
#include "factory.h"
#include "inventory.h"
#include "plots.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>

namespace {
constexpr int kSand = 8, kStone = 6, kGlass = 2; // the kiln takes 4 sand a glass
struct State { uint32_t plotId = 0; uint64_t body = 0; int a = -1, kiln = -1, b = -1, c = -1; } R;

int Held(int part, const char* item) {
    for (const auto& [i, n] : Factory::ChestContents(R.body, R.plotId, part)) if (i == item) return n;
    return 0;
}
}

SCENARIO("factory/tube-line") {
    s.tags = { "factory" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 150.0;
    s.step("chests, a kiln and tubes laid with the tube tool", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("2 s of play and an idle world");
        if (c.T < 2.0 || !WorldIdle()) return false;
        R = State{};
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 at = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 6.0f)));
        const Vector3 ground = Vector3Scale(at, c.field->radius + c.field->elevation(at) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        Plot* plot = c.body->plots->plotFor(ground, 0.0f, true);
        R.plotId = plot->id; R.body = c.body->id;
        terrainTool.creative = true; // the machines are free; the tubes below are charged
        bool ok = BuildTool_Place(*c.body, *plot, { PartType::Chest, { 0, 0, 0 }, 0 }, false);
        ok = BuildTool_Place(*c.body, *plot, { PartType::Kiln, { 8, 0, 0 }, 0 }, false) && ok;
        ok = BuildTool_Place(*c.body, *plot, { PartType::Chest, { 16, 0, 0 }, 0 }, false) && ok;
        ok = BuildTool_Place(*c.body, *plot, { PartType::Chest, { 8, 0, 5 }, 0 }, false) && ok;
        R.a = plot->partAt({ 0, 0, 0 }); R.kiln = plot->partAt({ 8, 0, 0 });
        R.b = plot->partAt({ 16, 0, 0 }); R.c = plot->partAt({ 8, 0, 5 });
        if (!c.check("a kiln and three chests placed", ok && R.a >= 0 && R.kiln >= 0 && R.b >= 0 && R.c >= 0)) return true;
        auto lastX = [&](int part, int x) { while (plot->partAt({ x + 1, 0, 0 }) == part) ++x; return x; };
        auto firstX = [&](int part, int x, int z) { while (plot->partAt({ x - 1, 0, z }) == part) --x; return x; };
        const int aOut = lastX(R.a, 0) * 8 + 6, kIn = firstX(R.kiln, 8, 0) * 8, kOut = lastX(R.kiln, 8) * 8 + 6;
        const int bIn = firstX(R.b, 16, 0) * 8, cIn = firstX(R.c, 8, 5) * 8, split = 32;

        terrainTool.creative = false;
        inventory.add("tube", 200);
        const int before = inventory.count("tube");
        buildTool.active = true;
        buildTool.part = (int)PartType::Conveyor;
        buildTool.variant = kTubeVariant; // as the hotbar's tube item
        int cost = 0, cells = 0; // a tube costs 1 item a cell of each run's length, rounded up
        auto lay = [&](const char* what, std::vector<CInt3> pts, std::vector<std::string> filter) {
            ConduitRun run; run.points = std::move(pts); run.filter = std::move(filter);
            std::string why;
            const bool laid = BeltTool_Place(*c.body, *plot, run, true, &why);
            c.check(what, laid, why.c_str());
            if (laid) {
                cost += BeltTool_Cost(plot->belts.back());
                cells += (int)((Conduit_Length(plot->belts.back()) + 7) / 8);
            }
        };
        lay("the trunk out of chest A", { { aOut, 0, 4 }, { split, 0, 4 } }, {});
        lay("the sand branch into the kiln", { { split, 0, 4 }, { kIn, 0, 4 } }, { "sand" });
        lay("the stone branch into chest C", { { split, 0, 4 }, { split, 0, 44 }, { cIn, 0, 44 } }, { "stone" });
        lay("the glass tube from the kiln to chest B", { { kOut, 0, 4 }, { bIn, 0, 4 } }, {});
        c.eq("four tube runs on the plot", (int)plot->belts.size(), 4);
        c.gt("tube runs were laid", cells, 0);
        c.eq("one tube item a cell", cost, cells);
        c.eq("tube items spent", before - inventory.count("tube"), cost);
        buildTool.active = false;
        buildTool.variant = 0;
        Factory::Sync(c.world);
        return true;
    });
    s.step("sand and stone into chest A, coal into the kiln", 10.0, [](ScenarioCtx& c) {
        Factory::Sync(c.world);
        c.waitingFor("the factory has the plot (chest A's view)");
        if (!Factory::View(R.body, R.plotId, R.a).valid) return false;
        Factory::Insert(R.body, R.plotId, R.a, "sand", kSand);
        Factory::Insert(R.body, R.plotId, R.a, "stone", kStone);
        Factory::InsertFuel(R.body, R.plotId, R.kiln, "coal", 4);
        return true;
    });
    s.step("the glass and the stone arrive", 90.0, [](ScenarioCtx& c) {
        Factory::Sync(c.world);
        const int glass = Held(R.b, "glass"), stone = Held(R.c, "stone");
        c.waitingFor(TextFormat("chest B holds %d glass, chest C %d stone", glass, stone));
        if ((glass < kGlass || stone < kStone) && c.t < 75.0) return false;
        c.metric("glass delivered after", c.t, "s", false);
        c.eq("glass in chest B", glass, kGlass);
        c.eq("stone in chest C, by the filtered branch", stone, kStone);
        c.eq("no sand took the stone branch", Held(R.c, "sand"), 0);
        c.eq("sand left in chest A", Held(R.a, "sand"), 0);
        c.eq("stone left in chest A", Held(R.a, "stone"), 0);
        return true;
    });
}
