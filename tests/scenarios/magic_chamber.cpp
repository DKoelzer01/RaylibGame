// magic/chamber (#2392 P9): with RAYLIBGAME_MAGIC on, in the sandbox: an MV transmutation chamber on a generator takes stone and Aether
// essence and, with Dirt picked, makes dirt at the chamber's rate (850 permille of the points: stone 1, dirt 2 = 3 stone for 1 dirt,
// paid 2 Aether). Six stone and four Aether make two dirt and use all of both.
#include "scenario.h"
#include "buildtool.h"
#include "factory.h"
#include "plots.h"
#include "terraintool.h"
#include "transmute.h"
#include "world.h"
#include <raymath.h>
#include <string>
#include <vector>

namespace {
Plot* plot = nullptr;
int chamber = -1, generator = -1;
Vector3 ground{}, up{}, east{};
int PartAt(Int3 c) { return plot ? plot->partAt(c) : -1; }
int Count(const std::vector<std::pair<std::string, int>>& slots, const std::string& item) { int n = 0; for (const auto& [id, k] : slots) if (id == item) n += k; return n; }
Factory::MachineKey Key(ScenarioCtx& c, int part) { return std::make_tuple(c.body->id, plot->id, part); }
void Watch(ScenarioCtx& c) {
    const Vector3 mid = Vector3Add(ground, east);
    c.camera(Vector3Add(mid, Vector3Add(Vector3Scale(Vector3CrossProduct(east, up), 5.0f), Vector3Scale(up, 3.0f))), Vector3Add(mid, Vector3Scale(up, 0.5f)), up);
}
}

SCENARIO("magic/chamber") {
    s.tags = { "magic", "alchemy", "machines", "factory" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_MAGIC", "1" } };
    s.timeout = 90.0;
    s.step("an MV chamber on a generator, six stone and four Aether, Dirt picked", 15.0, [](ScenarioCtx& c) {
        if (c.T < 1.0) return false;
        up = c.spawnDirLocal();
        ground = Vector3Scale(up, c.field->radius + c.field->elevation(up) + 0.05f);
        east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, up));
        terrainTool.creative = true;
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        bool placed = BuildTool_Place(*c.body, *plot, { PartType::TransmutationChamberMv, { 0, 0, 0 }, 0 }, false)
                   && BuildTool_Place(*c.body, *plot, { PartType::Cable, { 0, 0, 2 }, 0 }, false)
                   && BuildTool_Place(*c.body, *plot, { PartType::Generator, { 0, 0, 3 }, 0 }, false);
        if (!c.check("the chamber row placed", placed)) return true;
        chamber = PartAt({ 0, 0, 0 }); generator = PartAt({ 0, 0, 3 });
        Factory::Sync(c.world);
        Factory::WaitTicks(3);
        Factory::SetSpeed(20);
        c.check("the chambers beat the circle, within the cap",
                Transmute_Set("circle") < Transmute_Set("chamber_lv") && Transmute_Set("chamber_lv") < Transmute_Set("chamber_mv") && Transmute_Set("chamber_mv") <= 850);
        c.check("3 stone per dirt at the MV rate", Transmute_OutPer1000In("stone", "dirt", Transmute_Set("chamber_mv")) == 425);
        Factory::InsertFuel(c.body->id, plot->id, generator, "coal", 8);
        Factory::SetPick(c.body->id, plot->id, chamber, "dirt");
        Factory::Insert(c.body->id, plot->id, chamber, "stone", 6);
        Factory::FluidMove aether; aether.hasTo = true; aether.to = Key(c, chamber); aether.toWhich = 0; aether.item = "essence_aether"; aether.count = 4; aether.cap = 16;
        c.check("Aether poured into the chamber", Factory::MoveFluids({ aether })[0] == 4);
        return true;
    });
    s.step("two dirt made, all of the stone and Aether used", 40.0, [](ScenarioCtx& c) {
        Watch(c);
        Factory::Sync(c.world);
        const MachineView v = Factory::View(c.body->id, plot->id, chamber);
        const int dirt = Count(v.outSlots, "dirt");
        c.waitingFor(TextFormat("chamber: %s -> %s, dirt %d", v.input.c_str(), v.output.c_str(), dirt));
        if (dirt < 2) return false;
        c.check("exactly two dirt", dirt == 2, TextFormat("%d", dirt));
        c.check("the stone is used up", Count(v.inSlots, "stone") == 0);
        c.check("the Aether is used up", Count(v.inSlots, "essence_aether") == 0);
        c.metric("dirt from six stone", dirt, "items", false);
        Factory::SetSpeed(1);
        return true;
    });
}
