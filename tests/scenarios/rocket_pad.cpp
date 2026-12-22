// (#4326, ruling b) The launch pad stays on the ground: a rocket built on its pad lifts off without the pad, the tower
// block beside it and the pipe leading to it (they keep their plot, id and place). Saved and loaded mid-flight; landed on
// the pad again with the Land autopilot; launched a second time.
#include "scenario.h"
#include "buildtool.h"
#include "inventory.h"
#include "plots.h"
#include "rocket.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <memory>

namespace {
constexpr int kPads = 24; // x -3..2, z -1..2
struct PState {
    uint64_t terra = 0; uint32_t plot = 0; DVec3 origin{};
    float dryMass = 0.0f; int phase = 0; double t0 = 0.0;
};
PState P;

struct Count { int pads = 0, rocket = 0, cubes = 0, pipes = 0; };
Count CountParts(const Plot& plot) {
    Count n;
    for (const Part& p : plot.parts) {
        if (p.type == PartType::LaunchPad) ++n.pads;
        else if (p.type == PartType::Cube) ++n.cubes;
        else if (p.type == PartType::Pipe) ++n.pipes;
        else if (p.type != PartType::Count && IsRocketPart(p.type)) ++n.rocket;
    }
    return n;
}

Plot* VehiclePlotOf(Scene& world) {
    for (auto& obj : world.objects)
        if (auto* q = dynamic_cast<Planetoid*>(obj.get()))
            if (q->name == "rocket" && q->plots && !q->plots->plots.empty()) return q->plots->plots[0].get();
    return nullptr;
}

// The pad's plot is where it was, with its pads, block and pipes and nothing of the rocket.
bool CheckPad(ScenarioCtx& c, const char* when) {
    Planetoid* t = Planetoid::findNet(P.terra);
    Plot* pad = t && t->plots ? t->plots->byId(P.plot) : nullptr;
    if (!c.check(TextFormat("%s: the pad's plot is on the ground", when), pad != nullptr)) return false;
    const Count n = CountParts(*pad);
    c.check(TextFormat("%s: the pad, block and pipes stayed", when), n.pads == kPads && n.cubes == 1 && n.pipes == 2,
            TextFormat("%d pads, %d blocks, %d pipes", n.pads, n.cubes, n.pipes));
    c.check(TextFormat("%s: no rocket part stayed", when), n.rocket == 0, TextFormat("%d rocket parts", n.rocket));
    c.lt(TextFormat("%s: the pad moved (m)", when), (pad->origin - P.origin).length(), 0.001);
    return true;
}

void CheckVehicle(ScenarioCtx& c, const char* when) {
    Plot* v = VehiclePlotOf(c.world);
    if (!c.check(TextFormat("%s: the rocket flies", when), v != nullptr)) return;
    const Count n = CountParts(*v);
    c.check(TextFormat("%s: the rocket took nothing of the pad", when), n.pads == 0 && n.cubes == 0 && n.pipes == 0 && n.rocket == 11,
            TextFormat("%d pads, %d blocks, %d pipes, %d rocket parts", n.pads, n.cubes, n.pipes, n.rocket));
    c.lt(TextFormat("%s: dry mass differs from the launch check's (kg)", when), fabs(Rocket_Stats(*v, nullptr).dryMass - P.dryMass), 0.5);
}

bool Build(ScenarioCtx& c) {
    Planetoid& p = *c.body;
    const Vector3 home = c.spawnDirLocal();
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(home, { 0, 1, 0 }));
    const Vector3 at = Vector3Normalize(Vector3Add(home, Vector3Scale(t1, 14.0f / c.field->radius)));
    if (!p.plots) p.plots = std::make_unique<PlotSet>();
    Plot* plot = p.plots->plotFor(Vector3Scale(at, c.field->radius + c.field->elevation(at)), 0.0f, true);
    bool ok = true;
    for (int x = -3; x <= 2; ++x)
        for (int z = -1; z <= 2; ++z) ok &= BuildTool_Place(p, *plot, { PartType::LaunchPad, { x, 0, z }, 0 }, false);
    ok &= BuildTool_Place(p, *plot, { PartType::RocketEngine, { 0, 1, 0 }, 0 }, false);
    const Int3 legs[4] = { { -1, 1, -1 }, { 2, 1, -1 }, { -1, 1, 2 }, { 2, 1, 2 } };
    for (const Int3& l : legs) ok &= BuildTool_Place(p, *plot, { PartType::LandingLeg, l, 0 }, false);
    for (int k = 0; k < 4; ++k) ok &= BuildTool_Place(p, *plot, { PartType::FuelTank, { 0, 3 + 2 * k, 0 }, 0 }, false);
    ok &= BuildTool_Place(p, *plot, { PartType::Guidance, { 0, 11, 0 }, 0 }, false);
    ok &= BuildTool_Place(p, *plot, { PartType::Cockpit, { 0, 12, 0 }, 0 }, false);
    // A block at the pad's edge and a pipe from it to the engine.
    ok &= BuildTool_Place(p, *plot, { PartType::Cube, { -3, 1, 0 }, 0 }, false);
    ok &= BuildTool_Place(p, *plot, { PartType::Pipe, { -2, 1, 0 }, 0 }, false);
    ok &= BuildTool_Place(p, *plot, { PartType::Pipe, { -1, 1, 0 }, 0 }, false);
    inventory.add("rocket_fuel", 60);
    Rocket_LoadFuel(*plot, 60);
    P.terra = p.netId; P.plot = plot->id; P.origin = plot->origin;
    P.dryMass = Rocket_Stats(*plot, &p).dryMass;
    return ok && Rocket_Board(c.world, p, *plot);
}
}

SCENARIO("rocket/pad-stays") {
    s.tags = { "local" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 420.0;
    s.step("an idle world", 120.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); return c.T > 1.0 && WorldIdle(); });
    s.step("launch, save and load, land on the pad, launch again", 280.0, [](ScenarioCtx& c) {
        DVec3 com; Vector3 vel;
        switch (P.phase) {
        case 0:
            P = PState{};
            if (!Build(c)) { c.fail("the rocket wasn't built or boarded"); return true; }
            Rocket_SetAutopilot(RocketAutopilot::Ascent, 45000.0);
            P.phase = 1; P.t0 = c.T;
            return false;
        case 1:
            c.waitingFor("the first lift-off");
            if (c.T - P.t0 < 3.0 || !Rocket_TestState(com, vel)) return false;
            if (!CheckPad(c, "launched")) return true;
            CheckVehicle(c, "launched");
            if (!c.check("the save", SaveWorld(c.world))) return true;
            if (!c.check("the load", LoadWorldSave(c.world), LastLoadError())) return true;
            P.phase = 2; P.t0 = c.T;
            return false;
        case 2: {
            c.waitingFor("the loaded world");
            if (c.T - P.t0 < 1.0) return false;
            if (!CheckPad(c, "loaded")) return true;
            CheckVehicle(c, "loaded");
            Planetoid& t = *Planetoid::findNet(P.terra);
            Plot& pad = *t.plots->byId(P.plot);
            // 30 m over the middle of the rocket's old place, moving with the ground.
            const DVec3 at = t.toWorldD(DVec3(pad.toBody({ 1.0f * kCellSize, 30.0f, 1.0f * kCellSize })));
            if (!Rocket_TestSetState(at, t.surfaceVelocity((at - c.world.renderOrigin).toFloat()))) { c.fail("not flying"); return true; }
            Rocket_SetAutopilot(RocketAutopilot::Land);
            P.phase = 3; P.t0 = c.T;
            return false;
        }
        case 3: {
            const RocketTelemetry t = Rocket_Telemetry(c.world);
            c.waitingFor(TextFormat("the landing (%.1f m up)", t.groundAltitude));
            if (t.landings < 1 && c.T - P.t0 < 90.0) return false;
            if (!c.check("landed again", t.state == RocketState::OnPad && t.landings >= 1)) return true;
            if (!CheckPad(c, "landed")) return true;
            Planetoid& body = *Planetoid::findNet(P.terra);
            Plot& pad = *body.plots->byId(P.plot);
            Plot* rocket = nullptr;
            for (auto& pl : body.plots->plots)
                if (pl->id != P.plot && CountParts(*pl).rocket > 0) rocket = pl.get();
            if (!c.check("the rocket is a plot of its own", rocket != nullptr)) return true;
            // Its feet stand on the pad's top (half a cell up), not in the ground under it.
            const float feet = Vector3DotProduct(Vector3Subtract(rocket->toBody({ 0, 1.0f * kCellSize, 0 }), pad.toBody({ 0, 0.5f * kCellSize, 0 })), pad.up);
            c.between("the rocket's feet above the pad's top (m)", feet, -0.05, 0.25);
            Rocket_SetAutopilot(RocketAutopilot::Ascent, 45000.0);
            P.phase = 4; P.t0 = c.T;
            return false;
        }
        default:
            c.waitingFor("the second lift-off");
            if (c.T - P.t0 < 2.0 || !Rocket_TestState(com, vel)) return false;
            CheckPad(c, "launched again");
            CheckVehicle(c, "launched again");
            return true;
        }
    });
}
