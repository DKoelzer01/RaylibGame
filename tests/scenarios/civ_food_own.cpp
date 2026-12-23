// civ/food-own (#3780): what a settlement may take. The base plot holds two windmill-driven millstones, one fed like
// automation feeds it and one fed by a player's hand; another of the player's plots holds a third. One grain crop field
// lies inside the base plot's bounds and one outside. The settlement takes only the flour of the first mill and the crops
// inside, and tells the player what it took, at most once a day.
#include "scenario.h"
#include "buildtool.h"
#include "factory.h"
#include "farming.h"
#include "gameui.h"
#include "inventory.h"
#include "machineact.h"
#include "menus.h"
#include "plots.h"
#include "rotationplot.h"
#include "rotationsources.h"
#include "scene.h"
#include "settlementfood.h"
#include "settlements.h"
#include "settlerarrival.h"
#include "settlerbody.h"
#include "settlersched.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <string>

namespace {
constexpr int kCrops = 4;
Plot* base = nullptr;
Plot* other = nullptr;
int autoMill = -1, handMill = -1, otherMill = -1;
Vector3 inside[kCrops], outside{};

bool BuildMill(ScenarioCtx& c, Plot& p, int x, int& part) {
    bool ok = BuildTool_Place(*c.body, p, RotationPlot_PartAt(PartType::Millstone, { x, 0, 0 }, 0), false);
    for (int z = 2; z <= 3; ++z) ok = BuildTool_Place(*c.body, p, RotationPlot_PartAt(PartType::Shaft, { x, 0, z }, 0), false) && ok;
    ok = BuildTool_Place(*c.body, p, RotationPlot_PartAt(PartType::Windmill, { x, 0, 4 }, 0), false) && ok;
    part = p.partAt({ x, 0, 0 });
    return ok;
}
Factory::FluidSlots Slots(uint64_t body, const Plot& p, int part) { return Factory::ReadFluids({ { body, p.id, part } })[0]; }
// Something in the mill's output and its inputs used up.
bool Ground(uint64_t body, const Plot& p, int part) {
    const std::vector<Factory::FluidSlots> s = Factory::ReadFluids({ { body, p.id, part } });
    return s[0].valid && s[0].freeIn == 4 && s[0].freeOut < 4;
}
bool Sow(ScenarioCtx& c, Vector3 up, float x, float z, Inventory& seeds, Vector3& at) {
    TerrainHit hit;
    const Vector3 above = base->toBody({ x, 4.0f, z });
    if (!RaycastTerrain(c.world, Ray{ c.body->toWorld(above), c.body->dirToWorld(Vector3Negate(up)) }, 20.0f, hit) || hit.planetoid != c.body) return false;
    Farm_Till(c.world, *c.body, hit.local, 0.35f);
    at = hit.local;
    return Farm_SowFor(seeds, *c.body, hit.local, "grain_seeds");
}
float Growth(ScenarioCtx& c, Vector3 at) {
    std::string crop;
    float growth = -1.0f;
    Farm_Crop(*c.body, at, crop, growth);
    return growth;
}
// A craft is 100 ticks at full speed; these windmills turn the stones at about half.
void Grind() { Factory::WaitTicks(600); }
// One tick of the food chain and its message, as Arrival_HostTick runs them, with no earlier toast still up.
void Serve(ScenarioCtx& c, double dt) {
    GameUI_TestExpireToast();
    SettlementFood_Tick(c.world, dt);
    SettlementFood_Notify();
}
void Fresh() { SettlerSched_Reset(); Settlements_Reset(); SettlementFood_Reset(); Arrival_Reset(); }
}

SCENARIO("civ/food-own") {
    s.tags = { "factory", "farm", "civ" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 200.0;
    s.step("two mills on the base plot, one on another plot, crops inside and outside", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        terrainTool.creative = true;
        Fresh(); Farm_Reset();
        Settlers_Arrival().survivorPlaced = true;
        Settlers_Arrival().nextTime = 1e18;
        const Vector3 d = Vector3Normalize(c.spawnDirLocal());
        const Vector3 ground = Vector3Scale(d, c.field->radius + c.field->elevation(d) + 0.05f);
        const Vector3 up = Vector3Normalize(ground);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        base = c.body->plots->plotFor(ground, 0.0f, true);
        PlotSet::MarkFounded(*base); // founded first and no beds anywhere: the settlers' base
        bool ok = BuildMill(c, *base, 0, autoMill);
        ok = BuildMill(c, *base, 10, handMill) && ok;
        base->place(Part{ PartType::Cube, { -10, 0, -3 }, 0, 0 }); // a corner post: the near field is inside the plot
        const Vector3 away = Vector3Normalize(base->toBody({ 0.0f, 0.0f, 25.0f }));
        other = c.body->plots->found(Vector3Scale(away, c.field->radius + c.field->elevation(away) + 0.05f));
        ok = BuildMill(c, *other, 0, otherMill) && ok;
        if (!c.check("three millstones on windmills placed", ok)) return true;
        RotationSources_SetWindOverride(true, 10.0f);

        c.world.sunDirection = c.body->dirToWorld(up);
        Inventory seeds;
        seeds.add("grain_seeds", kCrops + 1);
        int sown = 0;
        for (int i = 0; i < kCrops; ++i) sown += Sow(c, up, -2.0f - 0.8f * i, 0.0f, seeds, inside[i]) ? 1 : 0;
        sown += Sow(c, up, -9.0f, 0.0f, seeds, outside) ? 1 : 0; // 4 m past the post, 9 m from a mill
        c.eq("grain crops sown", sown, kCrops + 1);
        Farm_Update(c.world, 4000.0f); // ripe, grown in daylight
        c.camera(base->toBody({ -3.0f, 8.0f, -10.0f }), base->toBody({ 0.0f, 0.0f, 3.0f }), up);
        return true;
    });
    s.step("the windmills turn the millstones", 20.0, [](ScenarioCtx& c) {
        c.waitingForWall("the factory thread");
        Factory::Sync(c.world);
        for (const auto& [plot, part] : { std::pair{ base, autoMill }, std::pair{ base, handMill }, std::pair{ other, otherMill } }) {
            const RotationView m = Factory::RotationAt(c.body->id, plot->id, part);
            if (!m.valid || m.rpm == 0.0f) return false;
        }
        return true;
    });
    // One step, so no frame's own tick runs between the checks.
    s.step("the settlement takes its own and says so", 60.0, [](ScenarioCtx& c) {
        c.waitingForWall("the factory thread");
        const uint64_t net = c.body->netId, body = c.body->id;
        Factory::Sync(c.world);
        MachineAct_Insert(body, base->id, handMill, "grain", 2);              // the player's hand
        Factory::Insert(body, base->id, autoMill, "grain", 2);                // as a machine feeds it
        Factory::Insert(body, other->id, otherMill, "grain", 2);
        Grind();
        const bool autoGround = c.check("the machine-fed mill has flour", Ground(body, *base, autoMill));
        const bool handGround = c.check("the hand-fed mill has flour", Ground(body, *base, handMill));
        const bool otherGround = c.check("the mill on the other plot has flour", Ground(body, *other, otherMill));
        if (!autoGround || !handGround || !otherGround) return true;

        SettlementFood_Serve(net);
        const int toasts = GameUI_TestToastCount();
        Serve(c, 10.0);
        const int flour = Settlements_Food(net);
        c.gt("flour taken from the base mill", flour, 0);
        c.check("the hand-fed mill keeps its flour", Ground(body, *base, handMill));
        c.check("the mill on the other plot keeps its flour", Ground(body, *other, otherMill));
        Factory::WaitTicks(2); // the settlement's inserts arrive
        c.gt("the settlement has grain for another batch", SettlementFood_Grain(net), 1);
        c.eq("no settlement grain in the hand-fed mill", Slots(body, *base, handMill).freeIn, 4);
        int resown = 0;
        for (const Vector3 at : inside) resown += Growth(c, at) < 1.0f ? 1 : 0;
        c.eq("crops inside the plot harvested and resown", resown, kCrops);
        c.gt("the crop outside the plot is left ripe", Growth(c, outside), 0.999);
        c.eq("one message", GameUI_TestToastCount() - toasts, 1);
        c.check("it names the flour", GameUI_TestLastToast().find(std::to_string(flour) + " flour from your mill") != std::string::npos, GameUI_TestLastToast());
        c.check("and the grain", GameUI_TestLastToast().find("grain and") != std::string::npos, GameUI_TestLastToast());

        // More the same day: taken, not announced, up to just short of a day. Then announced with the total since.
        Grind(); // the harvested grain the settlement put into the base mill
        Serve(c, 10.0);
        c.gt("more flour taken", Settlements_Food(net) - flour, 0);
        const float spin = std::max({ std::fabs(c.body->spin.x), std::fabs(c.body->spin.y), std::fabs(c.body->spin.z) });
        const double day = spin > 1e-6f ? 360.0 / (double)spin : 1200.0;
        Serve(c, day - 16.0); // 6 s short of a day after the first message
        c.eq("no second message the same day", GameUI_TestToastCount() - toasts, 1);
        // The day is over, but toasts are off, then another message is up: the totals wait.
        settings.showToasts = false;
        Serve(c, 7.0);
        settings.showToasts = true;
        GameUI_TestExpireToast();
        GameUI_Toast("A settler has left");
        SettlementFood_Notify();
        c.eq("nothing while toasts are off or another is up", GameUI_TestToastCount() - toasts, 2);
        GameUI_TestExpireToast();
        SettlementFood_Notify();
        c.eq("a message the next day", GameUI_TestToastCount() - toasts, 3);
        const std::string since = "Your settlers took " + std::to_string(Settlements_Food(net) - flour) + " flour from your mill";
        c.check("with what was taken since", GameUI_TestLastToast() == since, GameUI_TestLastToast() + " / " + since);

        // The player empties the hand-fed mill: it works for the settlement again.
        Grind();
        Factory::DrainOutputs(body, base->id, handMill, "flour");
        Serve(c, 10.0);
        Serve(c, 10.0);
        Factory::Insert(body, base->id, handMill, "grain", 2);
        Grind();
        const bool full = Ground(body, *base, handMill);
        Serve(c, 10.0);
        c.check("an emptied mill is the settlement's again", full && !Ground(body, *base, handMill));

        // One empty look is not enough: the hand's insert may still be on its way.
        Grind();
        Factory::DrainOutputs(body, base->id, handMill, "flour");
        SettlementFood_HandInsert(body, base->id, handMill);
        Serve(c, 10.0);
        Factory::Insert(body, base->id, handMill, "grain", 2);
        Grind();
        Serve(c, 10.0);
        c.check("a hand mark outlasts one empty look", Ground(body, *base, handMill));

        // A press with nothing to put in marks nothing; a put into one slot does.
        Grind();
        Factory::DrainOutputs(body, base->id, autoMill, "flour");
        MachineAct_Insert(body, base->id, autoMill, "grain", 0);
        Factory::Insert(body, base->id, autoMill, "grain", 2);
        Grind();
        const bool fed = Ground(body, *base, autoMill);
        Serve(c, 10.0);
        c.check("an empty press leaves the mill the settlement's", fed && !Ground(body, *base, autoMill));
        Grind();
        Factory::DrainOutputs(body, base->id, autoMill, "flour");
        MachineAct_InsertSlot(body, base->id, autoMill, "grain", 2, 0);
        Factory::Insert(body, base->id, autoMill, "grain", 2);
        Grind();
        Serve(c, 10.0);
        c.check("a mill a hand put into by slot is left alone", Ground(body, *base, autoMill));
        c.check("the mill on the other plot still keeps its flour", Ground(body, *other, otherMill));
        RotationSources_SetWindOverride(false);
        Fresh();
        return true;
    });
}
