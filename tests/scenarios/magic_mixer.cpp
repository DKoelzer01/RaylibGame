// magic/mixer (#2393 P10): with RAYLIBGAME_MAGIC on, in the sandbox: a mana mixer on a generator takes Fire and Water essence
// (poured in as from tanks, as magic/alchemy pours Order into the cauldron) and makes Steam by the algebra (Fire + Water ->
// Steam, 8 measures of each in); a mixer holding only one input does nothing.
#include "scenario.h"
#include "buildtool.h"
#include "factory.h"
#include "plots.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>
#include <string>
#include <vector>

namespace {
Plot* plot = nullptr;
int mixer = -1, generator = -1;
Vector3 ground{}, up{}, east{};
int PartAt(Int3 c) { return plot ? plot->partAt(c) : -1; }
int Count(const std::vector<std::pair<std::string, int>>& slots, const std::string& item) { int n = 0; for (const auto& [id, k] : slots) if (id == item) n += k; return n; }
Factory::MachineKey Key(ScenarioCtx& c, int part) { return std::make_tuple(c.body->id, plot->id, part); }
void Watch(ScenarioCtx& c) { // 4 m in front of the mixer, 3 m up
    const Vector3 mid = Vector3Add(ground, east);
    c.camera(Vector3Add(mid, Vector3Add(Vector3Scale(Vector3CrossProduct(east, up), 5.0f), Vector3Scale(up, 3.0f))), Vector3Add(mid, Vector3Scale(up, 0.5f)), up);
}
}

SCENARIO("magic/mixer") {
    s.tags = { "magic", "alchemy", "machines", "factory" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_MAGIC", "1" } };
    s.timeout = 90.0;
    s.step("a mana mixer on a generator, Fire alone does nothing", 15.0, [](ScenarioCtx& c) {
        if (c.T < 1.0) return false;
        up = c.spawnDirLocal();
        ground = Vector3Scale(up, c.field->radius + c.field->elevation(up) + 0.05f);
        east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, up));
        terrainTool.creative = true;
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        bool placed = BuildTool_Place(*c.body, *plot, { PartType::ManaMixer, { 0, 0, 0 }, 0 }, false)
                   && BuildTool_Place(*c.body, *plot, { PartType::Cable, { 0, 0, 2 }, 0 }, false)
                   && BuildTool_Place(*c.body, *plot, { PartType::Generator, { 0, 0, 3 }, 0 }, false);
        if (!c.check("the mixer row placed", placed)) return true;
        mixer = PartAt({ 0, 0, 0 }); generator = PartAt({ 0, 0, 3 });
        Factory::Sync(c.world);
        Factory::WaitTicks(3);
        Factory::SetSpeed(20);
        Factory::InsertFuel(c.body->id, plot->id, generator, "coal", 8);
        Factory::FluidMove fire; fire.hasTo = true; fire.to = Key(c, mixer); fire.toWhich = 0; fire.item = "essence_fire"; fire.count = 8; fire.cap = 16;
        c.check("Fire poured into the mixer", Factory::MoveFluids({ fire })[0] == 8);
        return true;
    });
    s.step("one input only: no output", 6.0, [](ScenarioCtx& c) {
        Watch(c);
        Factory::Sync(c.world);
        if (c.T < 4.0) return false; // the generator is up and the mixer has had its chance
        const MachineView v = Factory::View(c.body->id, plot->id, mixer);
        c.check("Fire alone makes nothing", Count(v.outSlots, "essence_steam") == 0 && Count(v.inSlots, "essence_steam") == 0);
        Factory::FluidMove water; water.hasTo = true; water.to = Key(c, mixer); water.toWhich = 0; water.item = "essence_water"; water.count = 8; water.cap = 16;
        c.check("Water poured into the mixer", Factory::MoveFluids({ water })[0] == 8);
        return true;
    });
    s.step("Fire and Water make Steam", 40.0, [](ScenarioCtx& c) {
        Watch(c);
        Factory::Sync(c.world);
        const MachineView v = Factory::View(c.body->id, plot->id, mixer);
        const int steam = Count(v.outSlots, "essence_steam") + Count(v.inSlots, "essence_steam");
        c.waitingFor(TextFormat("mixer: %s -> %s, steam %d", v.input.c_str(), v.output.c_str(), steam));
        if (steam < 1) return false;
        c.metric("Steam made from 8 Fire and 8 Water", steam, "measures", false);
        c.check("the inputs were used", Count(v.inSlots, "essence_fire") < 8 && Count(v.inSlots, "essence_water") < 8);
        Factory::SetSpeed(1);
        return true;
    });
}
