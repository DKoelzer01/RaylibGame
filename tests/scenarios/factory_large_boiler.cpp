// factory/large-boiler (#1429 PR 9, #2260): a large boiler (multiblocks.txt: `machine boiler`, `parallel 4`, fuel in at
// the item input hatch, water in at the fluid input hatch, steam out of the fluid output hatches on its roof) built whole
// beside the player, a steam engine set on a roof steam hatch driving a shaft and a press. The wrench forms it; coal into
// its item input hatch, water piped into its fluid input hatch: it heats up to its full heat (800, twice a boiler's), the
// engine turns and the press makes iron plates. The camera holds the roof for the capture,
// then the firebox door at the back (#2285: it glows while the boiler burns).
#include "scenario.h"
#include "buildtool.h"
#include "factory.h"
#include "hotbar.h"
#include "inventory.h"
#include "multiblock.h"
#include "player.h"
#include "playerinput.h"
#include "plots.h"
#include "rotationplot.h"
#include "world.h"
#include "locallights.h"
#include "ambience.h"
#include "multiblockmodels.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <string>

namespace {
Plot* plot = nullptr;
Int3 base{}, ctl{}, steam{};
int ctlPart = -1, inHatch = -1, waterHatch = -1, steamHatch = -1, engine = -1, shaft = -1, press = -1;
bool sawWorking = false;
float maxRpm = 0.0f;
static int smokes0 = -1;
Vector3 At(float x, float y, float z) { return plot->toBody({ x * kCellSize, y * kCellSize, z * kCellSize }); }
Vector3 Up() { return Vector3Normalize(Vector3Subtract(At(0, 1, 0), At(0, 0, 0))); }
// High in front, far enough back for the whole boiler, the engine on its roof, the shaft and the press.
void View(ScenarioCtx& c) { c.camera(At(steam.x + 4.0f, steam.y + 8.0f, steam.z + 14.0f), At(steam.x + 2.0f, steam.y - 1.0f, steam.z - 1.0f), Up()); }
int Count(const std::vector<std::pair<std::string, int>>& slots, const char* item) { int n = 0; for (const auto& [i, k] : slots) if (i == item) n += k; return n; }
MachineView ViewOf(ScenarioCtx& c, int part) { // (View follows one machine: the first call after a switch is stale)
    Factory::View(c.body->id, plot->id, part); Factory::WaitTicks(2);
    return Factory::View(c.body->id, plot->id, part);
}
void Water(ScenarioCtx& c) { Factory::AddWater(c.body->id, plot->id, waterHatch, 1000); } // (what doesn't fit is lost)
}

SCENARIO("factory/large-boiler") {
    s.tags = { "factory", "multiblock", "machines" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 90.0;
    s.step("a whole large boiler beside the player, an engine on its roof driving a press", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        const MbDef* d = Multiblock_All().find("large_boiler");
        if (!c.check("large_boiler defined", d != nullptr)) return true;
        c.check("its machine: the boiler", d->machine == "boiler", d->machine.c_str());
        c.eq("parallel", d->parallel, 4);
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(feet, 0.0f, true);
        base = plot->cellAt(plot->toPlot(feet));
        base.x += 5; base.y += 1; // (beside the player, clear of the ground)
        ctl = { base.x + d->controller.x, base.y + d->controller.y, base.z + d->controller.z };
        PartType t; int m = 0;
        if (!c.check("the controller is a part", Multiblock_ItemPart("large_boiler_controller", t, m))) return true;
        ctlPart = plot->place(Part{ t, ctl, 0, (uint8_t)m });
        if (!c.check("controller placed", ctlPart >= 0)) return true;
        const MbResult r = Multiblock_CheckController(*plot, ctlPart);
        const MbPlan plan = Multiblock_Plan(*d, Multiblock_All(), r);
        for (size_t i = 0; i < r.cells.size(); ++i) {
            if (plan.part[i].empty() || !Multiblock_ItemPart(plan.part[i], t, m)) continue;
            plot->place(Part{ t, { r.cells[i].world.x, r.cells[i].world.y, r.cells[i].world.z }, 0, (uint8_t)m });
        }
        const MbResult done = Multiblock_CheckController(*plot, ctlPart);
        c.check("it validates", done.formed, done.problem.c_str());
        for (int i = 0; i < (int)plot->parts.size(); ++i) {
            if (plot->parts[i].type != PartType::MbHatch) continue;
            const std::string kind = Multiblock_HatchKind(plot->parts[i].material);
            if (kind == "item_in") inHatch = i; else if (kind == "fluid_in") waterHatch = i; else if (kind == "fluid_out" && steamHatch < 0) steamHatch = i;
        }
        c.check("an item input, a fluid input and a fluid output hatch", inHatch >= 0 && waterHatch >= 0 && steamHatch >= 0);
        if (steamHatch < 0) return true;
        // On the steam hatch: the engine (2 cells along x), a shaft along x, the press.
        steam = plot->parts[steamHatch].origin;
        engine = plot->place(RotationPlot_PartAt(PartType::SteamEngine, { steam.x, steam.y + 1, steam.z }, 0));
        shaft = plot->place(RotationPlot_PartAt(PartType::Shaft, { steam.x + 2, steam.y + 1, steam.z }, RotationPlot_OrientFor({ 1, 0, 0 })));
        press = plot->place(RotationPlot_PartAt(PartType::Press, { steam.x + 3, steam.y + 1, steam.z }, 0));
        c.check("engine, shaft and press placed", engine >= 0 && shaft >= 0 && press >= 0);
        return true;
    });
    s.step("the wrench forms it", 10.0, [](ScenarioCtx& c) {
        static bool pressed = false;
        if (c.t < 0.05) pressed = false;
        c.camera(At(ctl.x + 0.5f, ctl.y + 1.5f, ctl.z + 4.5f), At(ctl.x + 0.5f, ctl.y + 0.5f, ctl.z + 0.5f), Up());
        if (c.t < 0.5) return false;
        if (!pressed) {
            pressed = true;
            if (inventory.count("wrench") <= 0) inventory.add("wrench", 1);
            Hotbar_Bind(0, "wrench");
            Hotbar_Press(0, false);
            PlayerInput in; in.press(Act::Secondary);
            player.flyMode = false; // (Machine_Update aims only on foot; c.camera flies the player to the eye)
            Machine_Update(c.world, in);
            player.flyMode = true;
            c.check("formed by the wrench", std::binary_search(plot->formed.begin(), plot->formed.end(), ctlPart));
        }
        View(c);
        if (c.t < 1.5) return false;
        Factory::Sync(c.world);
        Factory::WaitTicks(3);
        Factory::Insert(c.body->id, plot->id, inHatch, "coal", 64);
        Factory::Insert(c.body->id, plot->id, press, "iron_ingot", 32);
        Water(c);
        Factory::SetSpeed(10);
        sawWorking = false;
        maxRpm = 0.0f;
        return true;
    });
    s.step("fuelled and watered: it heats up to its full heat", 30.0, [](ScenarioCtx& c) {
        View(c);
        Water(c);
        const MachineView v = ViewOf(c, ctlPart);
        c.waitingFor(TextFormat("heat %d / %d", v.heat, v.heatMax));
        if (!v.valid || v.heatMax == 0 || v.heat < v.heatMax) return false;
        c.eq("its full heat: twice a boiler's", v.heatMax, 800);
        return true;
    });
    s.step("hot: the engine turns and the press makes plates", 30.0, [](ScenarioCtx& c) {
        View(c);
        Water(c);
        sawWorking |= Factory::Working(c.body->id, plot->id, ctlPart);
        maxRpm = std::max(maxRpm, fabsf(Factory::RotationAt(c.body->id, plot->id, shaft).rpm));
        const int plates = Count(ViewOf(c, press).outSlots, "iron_plate");
        c.waitingFor(TextFormat("iron plates %d", plates));
        if (plates == 0) return false;
        Factory::SetSpeed(1);
        c.gt("the engine turns its shaft (RPM)", maxRpm, 1.0);
        c.check("the controller read working meanwhile", sawWorking);
        return c.t >= 1.0; // (a moment on the press for the recording)
    });
    s.step("the firebox door at the back, lit while it burns", 10.0, [](ScenarioCtx& c) {
        Water(c);
        if (smokes0 < 0) smokes0 = Ambience_FireboxSmokes();
        // Behind the item input hatch, back and up so the door and the smoke over the roof are both in frame.
        const Int3 ih = plot->parts[inHatch].origin;
        const float dx = (float)(ih.x - ctl.x), dz = (float)(ih.z - ctl.z);
        const float len = std::max(0.001f, sqrtf(dx * dx + dz * dz));
        const float ox = dx / len, oz = dz / len;
        c.camera(At(ih.x + 0.5f + 10.0f * ox, ih.y + 5.0f, ih.z + 0.5f + 10.0f * oz), At(ih.x + 0.5f, ih.y + 2.5f, ih.z + 0.5f), Up());
        if (c.t < 4.0) return false; // (smoke needs a few seconds to rise for the recording)
        static bool burnChecked = false; if (!burnChecked) { burnChecked = true; c.check("still burning: the firebox door lit", Factory::Working(c.body->id, plot->id, ctlPart)); }
        // (#2285) its glow: a local light within a cell and a half of the hatch's centre
        const Vector3 door = c.body->toWorld(At(ih.x + 0.5f, ih.y + 0.5f, ih.z + 0.5f));
        bool lit = false;
        for (const LocalLight& L : c.world.localLights) if (Vector3Distance(L.position, door) < 1.5f * kCellSize + 0.5f) lit = true;
        std::vector<MbFireDoor> doors; MultiblockModels_FireDoors(c.body->id, plot->id, doors);
        const int puffs = Ambience_FireboxSmokes() - smokes0; c.waitingFor(TextFormat("door light %d, smoke puffs %d, formed %d, door cache %d, mb drawn %d", (int)lit, puffs, (int)plot->formed.size(), (int)doors.size(), MultiblockModels_DrawnCount())); if (!lit || puffs <= 0) return false;
        c.check("a firebox light at the door", lit);
        c.gt("firebox smoke puffs over the roof during the step", (double)puffs, 0.0);
        return true;
    });
}
