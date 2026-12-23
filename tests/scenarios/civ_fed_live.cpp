// civ/fed-live (#3780): the food chain in the running game. Three settlers arrive at a base with a bedroom, a field and a
// millstone on a windmill shaft. First nothing is called by hand: the game's own tick harvests the field. Then time runs in
// 60 s slices through the host tick (the food chain and the needs; crops and the factory beside it): with the arrival
// rations taken away, the mill alone keeps all three for three days. With the millstone gone and the stock empty they
// leave, and the toast says there was no food.
#include "scenario.h"
#include "buildtool.h"
#include "factory.h"
#include "farming.h"
#include "gameui.h"
#include "inventory.h"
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
#include <vector>

namespace {
constexpr int kCrops = 12;
constexpr double kStep = 60.0; // s of settlement time a slice
Plot* plot = nullptr;
int millstone = -1;
double day = 1200.0;
int slice = 0;
std::vector<uint64_t> ids;
int meals[3] = {};
Vector3 At(float x, float y, float z) { return plot->toBody({ x, y, z }); }

// A closed 7 x 7 x 7 shell with an open gate and a bed: the bedroom role (settlements' housed rule).
void Bedroom(Plot& p, int ox, int oz) {
    for (int z = 0; z < 7; ++z)
        for (int y = 0; y < 7; ++y)
            for (int x = 0; x < 7; ++x)
                if ((x == 0 || y == 0 || z == 0 || x == 6 || y == 6 || z == 6) && !(x == 0 && y >= 2 && y <= 3 && z >= 2 && z <= 3))
                    p.place(Part{ PartType::Cube, { ox + x, y, oz + z }, 0, 0 });
    p.place(Part{ PartType::Gate, { ox, 2, oz + 2 }, 0, 0 });
    p.place(Part{ PartType::Bed, { ox + 1, 1, oz + 1 }, 0, 0 });
}
int Joined() {
    int n = 0;
    for (const Settler& s : Settlers()) n += s.waiting ? 0 : 1;
    return n;
}
void Fresh() { SettlerSched_Reset(); Settlements_Reset(); SettlementFood_Reset(); Arrival_Reset(); }
}

SCENARIO("civ/fed-live") {
    s.tags = { "factory", "farm", "civ" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 400.0;
    s.step("a base with a field, a mill and a bedroom; three settlers arrive", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        terrainTool.creative = true;
        Fresh(); Farm_Reset();
        Settlers_Arrival().survivorPlaced = true; // no survivor: only the three arrivals
        Settlers_Arrival().nextTime = 1e18;       // and no storyteller of its own
        const Vector3 d = Vector3Normalize(c.spawnDirLocal());
        const Vector3 ground = Vector3Scale(d, c.field->radius + c.field->elevation(d) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        PlotSet::MarkFounded(*plot); // the player's base
        // Millstone (2 x 2 x 2 cells) at the origin, two shafts along z to the windmill.
        bool ok = BuildTool_Place(*c.body, *plot, RotationPlot_PartAt(PartType::Millstone, { 0, 0, 0 }, 0), false);
        for (int z = 2; z <= 3; ++z) ok = BuildTool_Place(*c.body, *plot, RotationPlot_PartAt(PartType::Shaft, { 0, 0, z }, 0), false) && ok;
        ok = BuildTool_Place(*c.body, *plot, RotationPlot_PartAt(PartType::Windmill, { 0, 0, 4 }, 0), false) && ok;
        if (!c.check("millstone, shafts and windmill placed", ok)) return true;
        millstone = plot->partAt({ 0, 0, 0 });
        Bedroom(*plot, 16, 0);
        for (const int z : { -3, 4 }) plot->place(Part{ PartType::Cube, { -14, 0, z }, 0, 0 }); // corner posts: the field is inside the plot
        RotationSources_SetWindOverride(true, 0.0f); // calm until the live tick has been seen

        const Vector3 up = Vector3Normalize(ground);
        c.world.sunDirection = c.body->dirToWorld(up);
        Inventory seeds;
        seeds.add("grain_seeds", kCrops);
        int sown = 0;
        for (int i = 0; i < kCrops; ++i) {
            const Vector3 above = At(-4.0f - 0.8f * (i % 4), 4.0f, -1.0f + 0.8f * (i / 4));
            TerrainHit hit;
            if (!RaycastTerrain(c.world, Ray{ c.body->toWorld(above), c.body->dirToWorld(Vector3Negate(up)) }, 20.0f, hit) || hit.planetoid != c.body) continue;
            Farm_Till(c.world, *c.body, hit.local, 0.35f);
            if (Farm_SowFor(seeds, *c.body, hit.local, "grain_seeds")) ++sown;
        }
        c.eq("grain crops sown", sown, kCrops);
        Farm_Update(c.world, 4000.0f); // ripe, grown in daylight
        for (int k = 0; k < 3; ++k) Arrival_Storyteller(c.world, *c.body);
        c.eq("settlers arrived", Joined(), 3);
        ids.clear();
        for (const Settler& o : Settlers()) ids.push_back(o.netId);
        if (ids.size() != 3) return true;
        const float spin = std::max({ std::fabs(c.body->spin.x), std::fabs(c.body->spin.y), std::fabs(c.body->spin.z) });
        day = spin > 1e-6f ? 360.0 / (double)spin : 1200.0;
        slice = 0;
        for (int k = 0; k < 3; ++k) meals[k] = 0;
        c.camera(At(-3.0f, 6.0f, -8.0f), At(-2.0f, 0.0f, 1.0f), up);
        return true;
    });
    s.step("the game's own tick harvests the field for the settlement", 30.0, [](ScenarioCtx& c) {
        c.waitingForWall("the factory thread");
        if (ids.size() != 3) return true;
        if (SettlementFood_Grain(c.body->netId) <= 0) return false;
        c.gt("grain in the pool", SettlementFood_Grain(c.body->netId), 0);
        c.eq("crops standing (resown)", Farm_CropCount(), kCrops);
        Settlements_AddFood(c.world, c.body->netId, -Settlements_Food(c.body->netId)); // no rations: the mill alone
        RotationSources_SetWindOverride(true, 10.0f);
        return true;
    });
    s.step("the windmill turns the millstone", 20.0, [](ScenarioCtx& c) {
        c.waitingForWall("the factory thread");
        if (ids.size() != 3) return true;
        Factory::Sync(c.world);
        const RotationView m = Factory::RotationAt(c.body->id, plot->id, millstone);
        if (!m.valid || m.rpm == 0.0f) return false;
        c.gt("millstone RPM", fabsf(m.rpm), 15.0);
        return true;
    });
    s.step("three days: the field and mill keep three settlers", 120.0, [](ScenarioCtx& c) {
        c.waitingForWall("the factory thread");
        if (ids.size() != 3) return true;
        const uint64_t body = c.body->netId;
        // A meal is eaten on the tick after hunger reaches a day, so the third lands near slice 3 days + 3.
        const int slices = (int)std::ceil(3.0 * day / kStep) + 8;
        for (int n = 0; n < 6 && slice < slices; ++n, ++slice) {
            c.world.sunDirection = c.body->dirToWorld(Vector3Normalize(At(0.0f, 0.0f, 0.0f)));
            Farm_Update(c.world, (float)kStep);
            Arrival_HostTick(c.world, (float)kStep);
            for (int k = 0; k < 3; ++k) meals[k] += Settlements_Env(body, ids[k]).mealMet ? 1 : 0;
            Factory::Sync(c.world);
            Factory::WaitTicks(120); // a millstone craft is 100 ticks
        }
        if (slice < slices) return false;
        c.eq("settlers still there after three days", Joined(), 3);
        for (int k = 0; k < 3; ++k) {
            c.eq(TextFormat("settler %d: meals", k), meals[k], 3);
            c.gt(TextFormat("settler %d: mood", k), Settlements_Mood(body, ids[k]), 0.99);
        }
        c.check("fed by the mill", SettlementFood_FedBy(body) == SettlementFedBy::Mill);
        return true;
    });
    s.step("without food they leave, and the player is told why", 60.0, [](ScenarioCtx& c) {
        if (ids.size() != 3) return true;
        c.check("millstone removed", plot->remove(millstone));
        Settlements_AddFood(c.world, c.body->netId, -Settlements_Food(c.body->netId));
        const int limit = (int)std::ceil(10.0 * day / kStep);
        int n = 0;
        for (; n < limit && Joined() > 0; ++n) Arrival_HostTick(c.world, (float)kStep);
        c.eq("settlers left without food", Joined(), 0);
        c.gt("they stayed some days first", n * kStep / day, 3.0);
        c.check("the line says why", GameUI_TestLastToast() == "A settler has left: there was no food", GameUI_TestLastToast());
        RotationSources_SetWindOverride(false);
        Fresh();
        return true;
    });
}
