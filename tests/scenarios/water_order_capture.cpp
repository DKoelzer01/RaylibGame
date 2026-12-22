// water/order-capture (#4839): capture only, not for merge. A 1.2 m deep, 7.8 m wide pool with two pinned woolbacks, two
// chests joined by a belt carrying items and a flare standing in it, smoke rising behind it and from under its surface.
// View A looks down into the pool from the rim, view B grazes across it. Recorder_Cue() starts a --record-on-cue capture.
#include "scenario.h"
#include "animals.h"
#include "buildtool.h"
#include "factory.h"
#include "flares.h"
#include "fluid.h"
#include "particles.h"
#include "player.h"
#include "plots.h"
#include "recorder.h"
#include "terrainjournal.h"
#include "terraintool.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <cmath>

namespace {
constexpr float kAt = 12.0f, kR = 7.0f, kUnder = 5.8f; // pool: ground circle radius 3.9 m, 1.2 m deep
struct State {
    Vector3 feet{}, up{ 0, 1, 0 }, out{ 0, 0, 1 }, side{ 1, 0, 0 };
    Plot* plot = nullptr;
    uint64_t bodyId = 0, net[2] = {};
    int chestA = -1, pours = 0;
    bool loaded = false, cued = false;
    double nextPour = 1.0, nextSmoke = 0.0;
    Vector3 at(float along, float lat, float depth) const {
        return Vector3Add(Vector3Add(feet, Vector3Scale(out, along)), Vector3Add(Vector3Scale(side, lat), Vector3Scale(up, -depth)));
    }
} S;

void ViewA(ScenarioCtx& c) { c.camera(S.at(kAt - 6.0f, 0.0f, -2.6f), S.at(kAt, 0.0f, 0.7f), S.up); }
void ViewB(ScenarioCtx& c) { c.camera(S.at(kAt - 6.0f, 1.0f, -0.9f), S.at(kAt + 1.0f, 0.0f, 0.4f), S.up); }

void Hold(ScenarioCtx& c) { // every step: the animals stay put, the smoke and the belt keep going
    const float lat[2] = { -1.6f, 2.1f }, along[2] = { kAt - 1.2f, kAt + 1.3f }, depth[2] = { 0.95f, 0.8f };
    for (int k = 0; k < 2; ++k) {
        const int i = Animals_FindNet(S.net[k]);
        if (i >= 0) Animals_TestPin(i, S.at(along[k], lat[k], depth[k]), S.side);
    }
    if (c.T >= S.nextSmoke) {
        S.nextSmoke = c.T + 0.2;
        ParticleBurst b;
        b.kind = ParticleKind::Smoke; b.color = { 60, 60, 60, 230 }; b.count = 4; b.size = 0.35f; b.life = 3.0f; b.speed = 0.4f;
        Particles_Emit(*c.body, S.at(kAt + 4.6f, -1.0f, -0.2f), b); // behind the pool
        Particles_Emit(*c.body, S.at(kAt + 0.5f, -2.3f, 0.6f), b);  // from under the surface
    }
    Factory::Sync(c.world);
}
}

SCENARIO("water/order-capture") {
    s.world = ScenarioWorld::Sandbox;
    s.tags = { "fluid", "water", "visual" };
    s.needsRender = true;
    s.args = { "--day" };
    s.timeout = 180.0;

    s.step("carve the pool", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        S = State{};
        Animals_SetNaturalSpawns(false);
        terrainTool.creative = true;
        S.feet = c.body->toLocalD(player.position).toFloat();
        S.up = Vector3Normalize(S.feet);
        S.side = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, S.up));
        S.out = Vector3Normalize(Vector3CrossProduct(S.up, S.side));
        TerrainEdit cut{ S.at(kAt, 0.0f, -kUnder), kR, -1.0f, true };
        ApplyTerrainEdits(*c.body, &cut, 1, EditCause::Test);
        return true;
    });
    s.step("chests and a belt on the pool floor", 30.0, [](ScenarioCtx& c) {
        ViewA(c);
        c.waitingFor("the pool built (an idle world)");
        if (c.t < 1.0 || !WorldIdle()) return false;
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        S.plot = c.body->plots->plotFor(S.at(kAt, -1.7f, 0.75f), 0.0f, true);
        S.bodyId = c.body->id;
        const bool ok = BuildTool_Place(*c.body, *S.plot, { PartType::Chest, { 0, 0, 0 }, 0 }, false)
                     && BuildTool_Place(*c.body, *S.plot, { PartType::Chest, { 5, 0, 2 }, 0 }, false);
        c.check("two chests placed", ok);
        S.chestA = S.plot->partAt({ 0, 0, 0 });
        ConduitRun run; run.material = "basic"; run.points = { { 14, 0, 4 }, { 26, 0, 4 }, { 26, 0, 20 }, { 40, 0, 20 } };
        c.check("belt added", S.plot->addBelt(run) > 0);
        Factory::Sync(c.world);
        return true;
    });
    s.step("pour the pool", 30.0, [](ScenarioCtx& c) {
        ViewA(c);
        c.waitingFor("nine pours");
        Factory::Sync(c.world);
        if (!S.loaded && S.chestA >= 0 && Factory::View(S.bodyId, S.plot->id, S.chestA).valid) {
            S.loaded = true;
            Factory::Insert(S.bodyId, S.plot->id, S.chestA, "stone", 200);
            Factory::Insert(S.bodyId, S.plot->id, S.chestA, "iron_ore", 200);
            Factory::Insert(S.bodyId, S.plot->id, S.chestA, "coal", 300);
        }
        if (c.t < S.nextPour) return false;
        const float a = 2.1f * S.pours;
        Fluid::Pour(*c.body, S.at(kAt + 1.5f * cosf(a), 1.5f * sinf(a), 0.3f), 3.0f);
        S.nextPour = c.t + 0.6;
        return ++S.pours >= 9;
    });
    s.step("animals and a flare in the water", 30.0, [](ScenarioCtx& c) {
        ViewA(c);
        c.waitingFor("the water settled");
        if (c.t < 5.0) return false;
        for (int k = 0; k < 2; ++k) {
            const Vector3 p = S.at(kAt + (k ? 1.3f : -1.2f), k ? 2.1f : -1.6f, 0.8f);
            Animals_Spawn(c.world, *c.body, "woolback", p, 1, false, 0.01f);
            const int i = Animals_Nearest(p, 3.0f);
            if (i >= 0) S.net[k] = Animals_NetId(i);
        }
        c.check("two woolbacks", S.net[0] != 0 && S.net[1] != 0 && S.net[0] != S.net[1]);
        Flares_Throw(*c.body, DVec3(S.at(kAt - 1.5f, 1.0f, -0.3f)), { 0, 0, 0 }, 120.0f);
        c.note(TextFormat("pool water %.1f m3, pour dropped %.1f m3", Fluid::WaterAt(*c.body, S.at(kAt, 0.0f, 0.7f), 4.0f), Fluid::PourDropped()));
        return true;
    });
    s.step("view A, from the rim", 30.0, [](ScenarioCtx& c) {
        ViewA(c);
        Hold(c);
        if (c.t < 4.0) return false;
        if (!S.cued) { S.cued = true; Recorder_Cue(); }
        if (c.t < 12.0) return false;
        c.shot("water_order_a", 100.0);
        return true;
    });
    s.step("view B, across the surface", 30.0, [](ScenarioCtx& c) {
        ViewB(c);
        Hold(c);
        if (c.t < 8.0) return false;
        c.shot("water_order_b", 100.0);
        return true;
    });
}
