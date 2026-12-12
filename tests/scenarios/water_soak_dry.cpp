// water/soak-dry (#3681): soil films lose 1 fill unit per 2 s dry pass with RAYLIBGAME_SOAK vs every 10th pass on
// rock (#1944); built floors never soak (unit-tested in soil-bits).
#include "scenario.h"
#include "fluid.h"
#include "player.h"
#include "world.h"
#include "terrainjournal.h"
#include "voxel.h"
#include <raymath.h>
#include <cmath>

namespace {
struct State {
    Vector3 soil{}, rock{};
    long long tick0 = -1;
    double v0 = -1.0;
    Fluid::Ledger l0{};
    float queuedSoil = 0, queuedRock = 0;
    double heldSoil = -1.0, heldRock = -1.0;
};
State S;
double FluidT() { return (double)(Fluid::GetStats().ticks - S.tick0) * 0.025; }
}
SCENARIO("water/soak-dry") {
    s.tags = { "water", "fluid" };
    s.env = { { "RAYLIBGAME_SOAK", "1" }, { "FLUID_CPU", "1" } };
    s.world = ScenarioWorld::Sandbox; // flat ground: body-local +y is up
    s.args = { "--day" };
    s.timeout = 380.0;
    s.step("place the soil and rock patches", 60.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        S.soil = Vector3Add(feet, { 6.0f, -2.4f, 0.0f });
        S.rock = Vector3Add(feet, { 14.0f, -2.4f, 0.0f });
        TerrainEdit e{};
        e.radius = 3.0f;
        e.strength = 1.0f;
        e.fill = true;
        e.center = S.soil;
        e.paint = (int)VoxelMaterial::Gravel;
        ApplyTerrainEdit(*c.body, e, EditCause::Test);
        e.center = S.rock;
        e.paint = (int)VoxelMaterial::Rock;
        ApplyTerrainEdit(*c.body, e, EditCause::Test);
        return true;
    });
    s.step("pour on the soil patch", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world and the fluid's edit commands done");
        if (c.T < 1.0 || !WorldIdle() || !Fluid::Asleep()) return false;
        S.v0 = Fluid::GetStats().volume;
        S.l0 = Fluid::GetLedger();
        S.queuedSoil = Fluid::Pour(*c.body, Vector3Add(S.soil, { 0.0f, 3.5f, 0.0f }), 0.25f);
        return true;
    });
    s.step("soak 60 s of fluid time on soil", 100.0, [](ScenarioCtx& c) {
        if (S.tick0 < 0) {
            c.waitingFor(TextFormat("the pour in the simulation (queued %.2f, poured %.3f)", S.queuedSoil, Fluid::GetLedger().poured - S.l0.poured));
            if (Fluid::GetLedger().poured - S.l0.poured < 0.20) return false;
            S.tick0 = Fluid::GetStats().ticks;
        }
        c.waitingFor(TextFormat("fluid time %.1f of 60.0 s", FluidT()));
        if (FluidT() >= 60.0) {
            S.heldSoil = Fluid::GetStats().volume - S.v0;
            return true;
        }
        return false;
    });
    s.step("pour on the rock patch", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        S.v0 = Fluid::GetStats().volume;
        S.l0 = Fluid::GetLedger();
        S.tick0 = -1; // the tick grid restarts per step (#3427)
        S.queuedRock = Fluid::Pour(*c.body, Vector3Add(S.rock, { 0.0f, 3.5f, 0.0f }), 0.25f);
        return true;
    });
    s.step("soak 60 s of fluid time on rock", 100.0, [](ScenarioCtx& c) {
        if (S.tick0 < 0) {
            c.waitingFor("the pour in the simulation");
            if (Fluid::GetLedger().poured - S.l0.poured < 0.20) return false;
            S.tick0 = Fluid::GetStats().ticks;
        }
        c.waitingFor(TextFormat("fluid time %.1f of 60.0 s", FluidT()));
        if (FluidT() >= 60.0) {
            S.heldRock = Fluid::GetStats().volume - S.v0;
            return true;
        }
        return false;
    });
    s.step("report", 5.0, [](ScenarioCtx& c) {
        c.gt("poured on soil (m^3)", S.queuedSoil, 0.20);
        c.lt("soil holds <= 15% of pour (GUESS)", S.heldSoil, 0.15 * S.queuedSoil);
        c.gt("rock holds >= 30% of pour (GUESS)", S.heldRock, 0.30 * S.queuedRock);
        c.lt("soil holds < half of rock (GUESS)", S.heldSoil, 0.5 * S.heldRock);
        return true;
    });
}
