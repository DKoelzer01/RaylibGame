// magic/mixer (#2393 P10): with RAYLIBGAME_MAGIC on, in the sandbox: a mana mixer on a generator takes Fire and Frost essence
// (poured in as from tanks, as magic/alchemy pours Order into the cauldron). Fire and its inverse cancel into Aether (the
// algebra's Mana_CombineMeasures: 8 of each in, 2 x 8 x the cancel rate out); the pair is mixed, not each kind on its own.
// (Compounds such as Steam have no essence, so the mixer has no recipe for them: only kinds with an aspect are essences.)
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
    s.step("a mana mixer on a generator, Fire and Frost poured in", 15.0, [](ScenarioCtx& c) {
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
        Factory::FluidMove frost = fire; frost.item = "essence_frost";
        const auto moved = Factory::MoveFluids({ fire, frost });
        c.check("Fire and Frost poured into the mixer", moved.size() == 2 && moved[0] == 8 && moved[1] == 8);
        return true;
    });
    s.step("Fire and Frost cancel into Aether", 40.0, [](ScenarioCtx& c) {
        Watch(c);
        Factory::Sync(c.world);
        const MachineView v = Factory::View(c.body->id, plot->id, mixer);
        const int aether = Count(v.outSlots, "essence_aether") + Count(v.inSlots, "essence_aether");
        const int left = Count(v.inSlots, "essence_fire") + Count(v.inSlots, "essence_frost");
        c.waitingFor(TextFormat("mixer: %s -> %s, aether %d, left %d", v.input.c_str(), v.output.c_str(), aether, left));
        if (aether < 1 || left > 0) return false;
        const int fire = Mana_Find("fire"), frost = Mana_Find("frost");
        const int want = Mana_CombineMeasures(fire, 8, frost, 8).out;
        c.metric("Aether made from 8 Fire and 8 Frost", aether, "measures", false);
        c.check("the pair was mixed: the algebra's Aether and nothing else", aether == want && want > 0, TextFormat("%d of %d", aether, want));
        Factory::SetSpeed(1);
        return true;
    });
}
