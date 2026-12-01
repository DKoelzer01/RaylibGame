// magic/transmute (#2391 P8): with RAYLIBGAME_MAGIC on, in the sandbox: a transmutation circle (no power) takes stone and Aether
// essence (poured in as from a tank) and, with Dirt picked, makes dirt at the circle's rate: stone 1 point, dirt 2 points, 400
// permille = 5 stone for 1 dirt, paid 2 Aether (transmute.h). Ten stone and four Aether make two dirt and use all of both.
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
int circle = -1;
Vector3 ground{}, up{}, east{};
int PartAt(Int3 c) { return plot ? plot->partAt(c) : -1; }
int Count(const std::vector<std::pair<std::string, int>>& slots, const std::string& item) { int n = 0; for (const auto& [id, k] : slots) if (id == item) n += k; return n; }
Factory::MachineKey Key(ScenarioCtx& c, int part) { return std::make_tuple(c.body->id, plot->id, part); }
void Watch(ScenarioCtx& c) { // 4 m in front of the circle, 3 m up
    const Vector3 mid = Vector3Add(ground, east);
    c.camera(Vector3Add(mid, Vector3Add(Vector3Scale(Vector3CrossProduct(east, up), 5.0f), Vector3Scale(up, 3.0f))), Vector3Add(mid, Vector3Scale(up, 0.5f)), up);
}
}

SCENARIO("magic/transmute") {
    s.tags = { "magic", "alchemy", "machines", "factory" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_MAGIC", "1" } };
    s.timeout = 90.0;
    s.step("a transmutation circle with ten stone and four Aether, Dirt picked", 15.0, [](ScenarioCtx& c) {
        if (c.T < 1.0) return false;
        up = c.spawnDirLocal();
        ground = Vector3Scale(up, c.field->radius + c.field->elevation(up) + 0.05f);
        east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, up));
        terrainTool.creative = true;
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        if (!c.check("the circle placed", BuildTool_Place(*c.body, *plot, { PartType::TransmutationCircle, { 0, 0, 0 }, 0 }, false))) return true;
        circle = PartAt({ 0, 0, 0 });
        Factory::Sync(c.world);
        Factory::WaitTicks(3);
        Factory::SetSpeed(20);
        c.check("the rate is the table's: 5 stone per dirt", Transmute_OutPer1000In("stone", "dirt", Transmute_Set("circle")) == 200);
        c.check("stone to dirt is allowed (they share Earth)", Transmute_Allowed("stone", "dirt"));
        Factory::SetPick(c.body->id, plot->id, circle, "dirt");
        Factory::Insert(c.body->id, plot->id, circle, "stone", 10);
        Factory::FluidMove aether; aether.hasTo = true; aether.to = Key(c, circle); aether.toWhich = 0; aether.item = "essence_aether"; aether.count = 4; aether.cap = 16;
        c.check("Aether poured into the circle", Factory::MoveFluids({ aether })[0] == 4);
        return true;
    });
    s.step("two dirt made, all of the stone and Aether used", 40.0, [](ScenarioCtx& c) {
        Watch(c);
        Factory::Sync(c.world);
        const MachineView v = Factory::View(c.body->id, plot->id, circle);
        const int dirt = Count(v.outSlots, "dirt");
        c.waitingFor(TextFormat("circle: %s -> %s, dirt %d", v.input.c_str(), v.output.c_str(), dirt));
        if (dirt < 2) return false;
        c.check("exactly two dirt", dirt == 2, TextFormat("%d", dirt));
        c.check("the stone is used up", Count(v.inSlots, "stone") == 0);
        c.check("the Aether is used up", Count(v.inSlots, "essence_aether") == 0);
        c.metric("dirt from ten stone", dirt, "items", false);
        Factory::SetSpeed(1);
        return true;
    });
}
