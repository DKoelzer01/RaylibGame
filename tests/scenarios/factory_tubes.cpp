// factory/tubes (#1695): an S-shaped tube carries stone from one chest to another on the tube sim; the world is saved and
// loaded while items are in the tube, and every one of them still arrives.
#include "scenario.h"
#include "belttool.h"
#include "buildtool.h"
#include "conduit.h"
#include "factory.h"
#include "inventory.h"
#include "plots.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>

namespace {
constexpr int kStone = 64;
struct State { uint32_t plotId = 0; uint64_t body = 0; int from = -1, to = -1; long loadFrame = -1; } R;

int Stone(int part) {
    for (const auto& [item, n] : Factory::ChestContents(R.body, R.plotId, part)) if (item == "stone") return n;
    return 0;
}
int InTube() {
    Factory::BeltPlotView v;
    int n = 0;
    if (Factory::BeltItems(R.body, R.plotId, v)) for (const auto& l : v.lines) n += (int)l.items.size();
    return n;
}
}

SCENARIO("factory/tubes") {
    s.tags = { "factory", "saves" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 120.0;
    s.step("two chests and an S-shaped tube", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        R = State{};
        terrainTool.creative = true;
        const Vector3 dir = c.spawnDirLocal();
        const float ground = c.field->radius + c.field->elevation(dir);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        Plot* plot = c.body->plots->plotFor(Vector3Scale(dir, ground + 1.0f), 0.0f, true);
        R.plotId = plot->id; R.body = c.body->id;
        bool ok = BuildTool_Place(*c.body, *plot, { PartType::Chest, { 0, 0, 0 }, 0 }, false);
        ok = BuildTool_Place(*c.body, *plot, { PartType::Chest, { 8, 0, 4 }, 0 }, false) && ok;
        if (!c.check("two chests placed", ok)) return true;
        R.from = plot->partAt({ 0, 0, 0 }); R.to = plot->partAt({ 8, 0, 4 });
        int xa = 0, xb = 8;
        while (plot->partAt({ xa + 1, 0, 0 }) == R.from) ++xa;
        while (xb > 0 && plot->partAt({ xb - 1, 0, 4 }) == R.to) --xb;
        ConduitRun tube; tube.kind = ConduitKind::Tube; tube.size = kTubeWidth; tube.material = kTubeMaterial;
        tube.points = { { xa * 8 + 6, 0, 4 }, { 40, 0, 4 }, { 40, 0, 36 }, { xb * 8, 0, 36 } };
        c.check("the tube added", plot->addRun(tube) > 0);
        Factory::Sync(c.world);
        return true;
    });
    s.step("stone on its way", 30.0, [](ScenarioCtx& c) {
        Factory::Sync(c.world);
        c.waitingFor("the factory has the chest");
        if (!Factory::View(R.body, R.plotId, R.from).valid) return false;
        Factory::Insert(R.body, R.plotId, R.from, "stone", kStone);
        Factory::WaitTicks(30);
        Factory::Sync(c.world);
        c.note(TextFormat("before the save: source %d, tube %d, destination %d", Stone(R.from), InTube(), Stone(R.to)));
        c.check("items are in the tube", InTube() > 0 && Stone(R.to) < kStone);
        c.check("the save", SaveWorld(c.world));
        c.check("the load", LoadWorldSave(c.world), LastLoadError());
        R.loadFrame = c.frame;
        return true;
    });
    s.step("every stone arrives after the load", 60.0, [](ScenarioCtx& c) {
        if (c.frame - R.loadFrame < 20) return false; // the layouts reach the factory
        R.body = c.body->id; // a load makes the bodies anew, with new ids
        Factory::Sync(c.world);
        c.waitingFor("the destination to hold every stone");
        if (Stone(R.to) < kStone && c.t < 45.0) return false;
        c.eq("stone in the destination", Stone(R.to), kStone);
        c.eq("stone left in the source", Stone(R.from), 0);
        c.eq("items left in the tube", InTube(), 0);
        return true;
    });
}
