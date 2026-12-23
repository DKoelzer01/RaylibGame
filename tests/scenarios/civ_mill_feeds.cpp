// civ/mill-feeds (#3780): a field and a windmill-driven millstone feed three settlers for three in-game days. Twelve grain
// crops are sown on tilled ground beside a millstone on a shaft to a windmill (set wind), with a bedroom on the same plot.
// Time is stepped in 60 s slices (growth, needs, the food chain, the factory ticks the mill needs), the sun held overhead.
// The rules are called one by one; the path through the game's own tick is civ/fed-live.
#include "scenario.h"
#include "buildtool.h"
#include "factory.h"
#include "farming.h"
#include "inventory.h"
#include "plots.h"
#include "rotationplot.h"
#include "rotationsources.h"
#include "scene.h"
#include "settlementfood.h"
#include "settlements.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>

namespace {
constexpr uint64_t kSettlers[3] = { 900001, 900002, 900003 };
constexpr int kCrops = 12;
Plot* plot = nullptr;
int millstone = -1;
double day = 1200.0;
int slice = 0;
int meals[3] = {};
double lastMeal[3] = {};
double longestGap = 0.0;
bool fedByMill = false;
size_t leavers = 0;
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
}

SCENARIO("civ/mill-feeds") {
    s.tags = { "factory", "farm", "civ" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 300.0;
    s.step("a field, a windmill driving a millstone, a bedroom, three settlers", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        terrainTool.creative = true;
        Settlements_Reset(); SettlementFood_Reset(); Farm_Reset();
        const Vector3 d = Vector3Normalize(c.spawnDirLocal());
        const Vector3 ground = Vector3Scale(d, c.field->radius + c.field->elevation(d) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        // Millstone (2 x 2 x 2 cells) at the origin, two shafts along z to the windmill.
        bool ok = BuildTool_Place(*c.body, *plot, RotationPlot_PartAt(PartType::Millstone, { 0, 0, 0 }, 0), false);
        for (int z = 2; z <= 3; ++z) ok = BuildTool_Place(*c.body, *plot, RotationPlot_PartAt(PartType::Shaft, { 0, 0, z }, 0), false) && ok;
        ok = BuildTool_Place(*c.body, *plot, RotationPlot_PartAt(PartType::Windmill, { 0, 0, 4 }, 0), false) && ok;
        if (!c.check("millstone, shafts and windmill placed", ok)) return true;
        millstone = plot->partAt({ 0, 0, 0 });
        Bedroom(*plot, 16, 0);
        PlotSet::MarkFounded(*plot); // the base plot
        for (const int z : { -3, 4 }) plot->place(Part{ PartType::Cube, { -14, 0, z }, 0, 0 }); // corner posts: the field is inside the plot
        RotationSources_SetWindOverride(true, 0.0f); // calm: the unturned mill first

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
        Farm_Update(c.world, 4000.0f); // the first crop ripe, grown in daylight
        for (uint64_t id : kSettlers) Settlements_Register(c.world, c.body->netId, id);
        SettlementFood_Serve(c.body->netId);
        const float spin = std::max({ std::fabs(c.body->spin.x), std::fabs(c.body->spin.y), std::fabs(c.body->spin.z) });
        day = spin > 1e-6f ? 360.0 / (double)spin : 1200.0;
        slice = 0; longestGap = 0.0; fedByMill = false; leavers = 0;
        for (int k = 0; k < 3; ++k) { meals[k] = 0; lastMeal[k] = 0.0; }
        c.camera(At(-3.0f, 6.0f, -8.0f), At(-2.0f, 0.0f, 1.0f), up);
        return true;
    });
    s.step("an unturned mill holds one batch and leaves the rest of the grain", 20.0, [](ScenarioCtx& c) {
        c.waitingForWall("the factory thread");
        Factory::Sync(c.world);
        const RotationView m = Factory::RotationAt(c.body->id, plot->id, millstone);
        if (!m.valid) return false;
        c.eq("millstone RPM in the calm", fabsf(m.rpm), 0.0);
        for (int n = 0; n < 4; ++n) {
            SettlementFood_Tick(c.world, 10.0);
            Factory::Sync(c.world);
            Factory::WaitTicks(120);
        }
        c.eq("grain left in the pool (36 harvested, one batch in the mill)", SettlementFood_Grain(c.body->netId), 34);
        c.gt("surplus seeds kept", SettlementFood_Seeds(c.body->netId), 0);
        RotationSources_SetWindOverride(true, 10.0f);
        return true;
    });
    s.step("the windmill turns the millstone", 20.0, [](ScenarioCtx& c) {
        c.waitingForWall("the factory thread");
        Factory::Sync(c.world);
        const RotationView m = Factory::RotationAt(c.body->id, plot->id, millstone);
        if (!m.valid || m.rpm == 0.0f) return false;
        c.gt("millstone RPM", fabsf(m.rpm), 15.0);
        return true;
    });
    s.step("three days: the mill keeps three settlers fed", 120.0, [](ScenarioCtx& c) {
        c.waitingForWall("the factory thread");
        const uint64_t body = c.body->netId;
        const double step = day / 60.0;
        // A meal is eaten on the tick after hunger reaches a day (about every 62 slices), so the third lands near slice 186.
        const int slices = 3 * 60 + 8;
        for (int n = 0; n < 6 && slice < slices; ++n, ++slice) {
            c.world.sunDirection = c.body->dirToWorld(Vector3Normalize(At(0.0f, 0.0f, 0.0f)));
            Farm_Update(c.world, (float)step);
            Settlements_Tick(c.world, step);
            leavers += Settlements_TakeLeavers(body).size(); // the list is cleared by the next tick
            const double now = (slice + 1) * step;
            for (int k = 0; k < 3; ++k)
                if (Settlements_Env(body, kSettlers[k]).mealMet) {
                    longestGap = std::max(longestGap, now - lastMeal[k]);
                    lastMeal[k] = now;
                    ++meals[k];
                }
            SettlementFood_Tick(c.world, step);
            Factory::Sync(c.world);
            Factory::WaitTicks(120); // a millstone craft is 100 ticks
            fedByMill = SettlementFood_FedBy(body) == SettlementFedBy::Mill;
        }
        if (slice < slices) return false;
        const double end = slices * step;
        for (int k = 0; k < 3; ++k) {
            longestGap = std::max(longestGap, end - lastMeal[k]);
            c.eq(TextFormat("settler %d: meals", k), meals[k], 3);
        }
        c.lt("longest wait for a meal (days)", longestGap / day, 1.1);
        // The first harvest is 36 grain = 18 flour: more than that shows the resown field was harvested and ground again.
        c.gt("flour delivered", Settlements_Food(body) + meals[0] + meals[1] + meals[2], 18);
        c.eq("crops standing (resown)", Farm_CropCount(), kCrops);
        c.eq("settlers who left", (int)leavers, 0);
        c.check("fed by the mill", fedByMill);
        RotationSources_SetWindOverride(false);
        Settlements_Reset(); SettlementFood_Reset();
        return true;
    });
}
