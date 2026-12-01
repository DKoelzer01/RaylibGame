// magic/mixer-pipes (#2393 P10, the ports): with RAYLIBGAME_MAGIC on, in the sandbox, essence reaches the mana mixer and leaves the
// infusion coil by pipe, through the pipe runs (Alchemy_Update), not by direct fluid moves:
//   row 1: a tank of Fire -- pipes -- a mixer -- pipes -- a tank of Frost, the mixer on a generator: the mixer cancels the pair
//          into Aether (the algebra's Mana_CombineMeasures);
//   row 2: an infusion coil on a generator with quartz in -- pipes -- an empty tank: the Aether it makes arrives in the tank.
#include "scenario.h"
#include "buildtool.h"
#include "factory.h"
#include "mana.h"
#include "plots.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>
#include <string>
#include <vector>

namespace {
Plot* plot = nullptr;
int tankFire = -1, tankFrost = -1, mixer = -1, genA = -1, coil = -1, genB = -1, tankAether = -1;
Vector3 ground{}, up{}, east{};
int PartAt(Int3 c) { return plot ? plot->partAt(c) : -1; }
int Count(const std::vector<std::pair<std::string, int>>& slots, const std::string& item) { int n = 0; for (const auto& [id, k] : slots) if (id == item) n += k; return n; }
Factory::MachineKey Key(ScenarioCtx& c, int part) { return std::make_tuple(c.body->id, plot->id, part); }
int Held(ScenarioCtx& c, int part, const std::string& item) { // essence in a vessel, inputs and outputs together
    const std::vector<Factory::FluidSlots> s = Factory::ReadFluids({ Key(c, part) });
    if (s.empty() || !s[0].valid) return 0;
    return Count(s[0].in, item) + Count(s[0].out, item);
}
void Watch(ScenarioCtx& c) {
    const Vector3 mid = Vector3Add(ground, Vector3Scale(east, 4.0f));
    c.camera(Vector3Add(mid, Vector3Add(Vector3Scale(Vector3CrossProduct(east, up), 9.0f), Vector3Scale(up, 4.0f))), Vector3Add(mid, Vector3Scale(up, 0.5f)), up);
}
}

SCENARIO("magic/mixer-pipes") {
    s.tags = { "magic", "alchemy", "machines", "factory" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_MAGIC", "1" } };
    s.timeout = 120.0;
    s.step("a Fire tank, a mixer and a Frost tank on pipes; a coil, pipes and an empty tank", 15.0, [](ScenarioCtx& c) {
        if (c.T < 1.0) return false;
        up = c.spawnDirLocal();
        ground = Vector3Scale(up, c.field->radius + c.field->elevation(up) + 0.05f);
        east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, up));
        terrainTool.creative = true;
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        bool placed = BuildTool_Place(*c.body, *plot, { PartType::EssenceTank, { 0, 0, 0 }, 0 }, false)
                   && BuildTool_Place(*c.body, *plot, { PartType::Pipe, { 2, 0, 0 }, 0 }, false)
                   && BuildTool_Place(*c.body, *plot, { PartType::Pipe, { 3, 0, 0 }, 0 }, false)
                   && BuildTool_Place(*c.body, *plot, { PartType::ManaMixer, { 4, 0, 0 }, 0 }, false)
                   && BuildTool_Place(*c.body, *plot, { PartType::Pipe, { 6, 0, 0 }, 0 }, false)
                   && BuildTool_Place(*c.body, *plot, { PartType::Pipe, { 7, 0, 0 }, 0 }, false)
                   && BuildTool_Place(*c.body, *plot, { PartType::EssenceTank, { 8, 0, 0 }, 0 }, false)
                   && BuildTool_Place(*c.body, *plot, { PartType::Cable, { 4, 0, 2 }, 0 }, false)
                   && BuildTool_Place(*c.body, *plot, { PartType::Generator, { 4, 0, 3 }, 0 }, false)
                   && BuildTool_Place(*c.body, *plot, { PartType::InfusionCoil, { 0, 0, 10 }, 0 }, false)
                   && BuildTool_Place(*c.body, *plot, { PartType::Pipe, { 2, 0, 10 }, 0 }, false)
                   && BuildTool_Place(*c.body, *plot, { PartType::Pipe, { 3, 0, 10 }, 0 }, false)
                   && BuildTool_Place(*c.body, *plot, { PartType::EssenceTank, { 4, 0, 10 }, 0 }, false)
                   && BuildTool_Place(*c.body, *plot, { PartType::Cable, { 0, 0, 12 }, 0 }, false)
                   && BuildTool_Place(*c.body, *plot, { PartType::Generator, { 0, 0, 13 }, 0 }, false);
        if (!c.check("both rows placed", placed)) return true;
        tankFire = PartAt({ 0, 0, 0 }); mixer = PartAt({ 4, 0, 0 }); tankFrost = PartAt({ 8, 0, 0 }); genA = PartAt({ 4, 0, 3 });
        coil = PartAt({ 0, 0, 10 }); tankAether = PartAt({ 4, 0, 10 }); genB = PartAt({ 0, 0, 13 });
        Factory::Sync(c.world);
        Factory::WaitTicks(3);
        Factory::SetSpeed(20);
        Factory::InsertFuel(c.body->id, plot->id, genA, "coal", 8);
        Factory::InsertFuel(c.body->id, plot->id, genB, "coal", 8);
        Factory::Insert(c.body->id, plot->id, coil, "quartz", 2);
        Factory::FluidMove fire; fire.hasTo = true; fire.to = Key(c, tankFire); fire.toWhich = 0; fire.item = "essence_fire"; fire.count = 8; fire.cap = 256;
        Factory::FluidMove frost = fire; frost.to = Key(c, tankFrost); frost.item = "essence_frost";
        const auto moved = Factory::MoveFluids({ fire, frost });
        c.check("Fire and Frost poured into their tanks", moved.size() == 2 && moved[0] == 8 && moved[1] == 8);
        return true;
    });
    s.step("the pipes carry Fire and Frost into the mixer, which makes Aether; the coil's Aether reaches its tank", 60.0, [](ScenarioCtx& c) {
        Watch(c);
        Factory::Sync(c.world);
        const MachineView v = Factory::View(c.body->id, plot->id, mixer);
        const int aether = Count(v.outSlots, "essence_aether") + Count(v.inSlots, "essence_aether");
        const int left = Count(v.inSlots, "essence_fire") + Count(v.inSlots, "essence_frost");
        const int inTank = Held(c, tankAether, "essence_aether");
        c.waitingFor(TextFormat("mixer: aether %d, fire/frost left %d; coil tank aether %d", aether, left, inTank));
        if (aether < 1 || left > 0 || inTank < 1) return false;
        const int fire = Mana_Find("fire"), frost = Mana_Find("frost");
        const int want = Mana_CombineMeasures(fire, 8, frost, 8).out;
        c.metric("Aether the mixer made from piped Fire and Frost", aether, "measures", false);
        c.metric("Aether the coil piped into its tank", inTank, "measures", false);
        c.check("the pair was mixed: the algebra's Aether and nothing else", aether == want && want > 0, TextFormat("%d of %d", aether, want));
        c.check("the Fire tank gave all its Fire", Held(c, tankFire, "essence_fire") == 0, TextFormat("%d left", Held(c, tankFire, "essence_fire")));
        c.check("the Frost tank gave all its Frost", Held(c, tankFrost, "essence_frost") == 0, TextFormat("%d left", Held(c, tankFrost, "essence_frost")));
        c.check("the coil's Aether is in the tank by pipe", inTank >= 1);
        Factory::SetSpeed(1);
        return true;
    });
}
