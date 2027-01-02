// space/station-ride (#6739): proof that a player inside a sealed room on a moving station is carried with it.
// Dock (as rocket/dock-warp: K through the real input path at R+45000, a one-cube station 20 m ahead on the same
// orbit), exit with Use, seal a room around the player on the station, then watch the station-relative offset with
// no input for 60 s and with input for 40 s. Expected to FAIL on staging (the player is not carried); the notes
// print the measured drift either way.
#include "scenario.h"
#include "buildtool.h"
#include "inventory.h"
#include "player.h"
#include "playerinput.h"
#include "plots.h"
#include "rocket.h"
#include "station.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <memory>

namespace {
struct SState {
    bool built = false, sealed = false;
    Planetoid* terra = nullptr;
    Planetoid* st = nullptr;
    long frame0 = 0;
    int phase = 0;
    DVec3 local0{};
    double t0 = 0.0;
    double maxOff = 0.0, off1 = -1.0, off5 = -1.0;
    DVec3 inputStart{};
    double inputMaxChange = 0.0, inputFwdMax = 0.0, inputT0 = -1.0;
    bool inputFeetAll = true, inputHeadAll = true;
    int spawnsAtSeal = -1;
    DVec3 evaVel0{};
    double evaT0 = -1.0;
};
SState S;

double Mu(const Planetoid& b) { const double R = b.gravityRadius > 0.0f ? b.gravityRadius : b.radius * b.scale; return b.surfaceGravity * R * R; }

// --test-rocket's rocket, built on a plot 14 m from the start and boarded (OnPad). (Copied from rocket_frames.)
bool BuildAndBoard(ScenarioCtx& c) {
    Planetoid& p = *c.body;
    const Vector3 home = c.spawnDirLocal();
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(home, { 0, 1, 0 }));
    const Vector3 pad = Vector3Normalize(Vector3Add(home, Vector3Scale(t1, 14.0f / c.field->radius)));
    if (!p.plots) p.plots = std::make_unique<PlotSet>();
    Plot* plot = p.plots->plotFor(Vector3Scale(pad, c.field->radius + c.field->elevation(pad)), 0.0f, true);
    bool ok = BuildTool_Place(p, *plot, { PartType::RocketEngine, { 0, 0, 0 }, 0 }, false);
    const Int3 legs[4] = { { -1, 0, -1 }, { 2, 0, -1 }, { -1, 0, 2 }, { 2, 0, 2 } };
    for (const Int3& l : legs) ok &= BuildTool_Place(p, *plot, { PartType::LandingLeg, l, 0 }, false);
    for (int k = 0; k < 4; ++k) ok &= BuildTool_Place(p, *plot, { PartType::FuelTank, { 0, 2 + 2 * k, 0 }, 0 }, false);
    ok &= BuildTool_Place(p, *plot, { PartType::Guidance, { 0, 10, 0 }, 0 }, false);
    ok &= BuildTool_Place(p, *plot, { PartType::Cockpit, { 0, 11, 0 }, 0 }, false);
    inventory.add("rocket_fuel", 60);
    Rocket_LoadFuel(*plot, 60);
    inventory.add("oxygen_canister", 1);
    Rocket_LoadAir(*plot, 1);
    return ok && Rocket_Board(c.world, p, *plot);
}

void Common(ScenarioDef& s, bool idleWorld = true) {
    s.tags = { "space", "world" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 420.0;
    if (idleWorld) s.step("an idle world", 120.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); return c.T > 1.0 && WorldIdle(); });
    s.step("build, board and launch", 30.0, [](ScenarioCtx& c) {
        if (!S.built) {
            S = SState{};
            for (auto& obj : c.world.objects)
                if (auto* q = dynamic_cast<Planetoid*>(obj.get())) { if (!S.terra && q->field) S.terra = q; }
            S.terra = c.body;
            if (!BuildAndBoard(c)) { c.fail("the rocket wasn't built or boarded"); return true; }
            S.built = true;
            Rocket_SetAutopilot(RocketAutopilot::Ascent, 45000.0); // launches it (state Flying)
            return false;
        }
        DVec3 com; Vector3 vel;
        c.waitingFor("the rocket flying");
        return c.t > 1.0 && Rocket_TestState(com, vel);
    });
}

bool PressurisedFeetHead(bool& feet, bool& head) {
    feet = S.st && Station_Pressurised(*S.st, player.position);
    head = S.st && Station_Pressurised(*S.st, player.position + DVec3(player.up) * 1.0);
    return feet && head;
}
} // namespace

void StationRide(ScenarioDef& s) {
    Common(s);
    // Dock pattern (rocket_frames 454-510): coasting at R+45000, a one-cube station 20 m ahead, same velocity, K.
    s.step("dock at R+45000", 60.0, [](ScenarioCtx& c) {
        Planetoid& t = *S.terra;
        switch (S.phase) {
        case 0: {
            const double r = t.radius * t.scale + 45000.0, mu = Mu(t);
            const DVec3 pos = t.worldPos + DVec3(0.0, 1.0, 0.0) * r;
            const DVec3 v = DVec3(t.linearVelocity) + DVec3(1.0, 0.0, 0.0) * sqrt(mu / r);
            if (!Rocket_TestSetState(pos, v.toFloat())) { c.fail("not flying"); return true; }
            S.st = Station_Create(c.world, t, pos + DVec3(20.0, 0.0, 0.0), v.toFloat(), { 0, 0, 0, 1 }, 6.0f);
            if (!S.st) { c.fail("no station"); return true; }
            if (!S.st->plots) S.st->plots = std::make_unique<PlotSet>();
            Plot* plot = S.st->plots->plotFor({ 0.0f, 2.0f, 0.0f }, 0.0f, true);
            if (!plot || plot->place(Part{ PartType::Cube, { 0, 0, 0 }, 0, 0 }) < 0) { c.fail("no station part"); return true; }
            S.frame0 = c.frame; S.phase = 1;
            return false;
        }
        case 1:
            if (c.frame < S.frame0 + 10) return false;
            gScenarioInput = true; gFakeHeld |= 1ull << (int)Act::Dock;
            S.frame0 = c.frame; S.phase = 2;
            return false;
        default:
            if (c.frame > S.frame0) gFakeHeld &= ~(1ull << (int)Act::Dock);
            if (!Rocket_DockedAtStation()) {
                if (c.frame < S.frame0 + 30) return false;
                gFakeHeld &= ~(1ull << (int)Act::Dock); gScenarioInput = false;
                c.fail("K did not dock");
                return true;
            }
            gFakeHeld &= ~(1ull << (int)Act::Dock);
            S.phase = 0;
            return true;
        }
    });
    // Exit the docked rocket with Use for one frame; the player must end up beside the station.
    s.step("exit the rocket with Use", 30.0, [](ScenarioCtx& c) {
        switch (S.phase) {
        case 0:
            gScenarioInput = true; gFakeHeld |= 1ull << (int)Act::Use;
            S.frame0 = c.frame; S.phase = 1;
            return false;
        case 1:
            if (c.frame > S.frame0) gFakeHeld &= ~(1ull << (int)Act::Use);
            if (!Rocket_DockedAtStation() && (player.position - S.st->worldPos).length() < 100.0) {
                // (#6739) Exit distance: feet within 5 m of the docked plot's beside point (Rocket_Exit's formula).
                bool besideOk = false;
                if (S.st->plots) for (const Plot& pl : S.st->plots->plots) {
                    bool cockpit = false; int xmax = 0;
                    for (const Part& part : pl.parts) cockpit = cockpit || part.type == PartType::Cockpit;
                    for (const auto& kv : pl.cells) xmax = std::max(xmax, kv.first.x);
                    if (!cockpit) continue;
                    const DVec3 expect = S.st->toWorldD(DVec3(pl.toBody({ (xmax + 3.0f) * kCellSize, 1.0f, 0.5f })));
                    const double d = (player.position - expect).length();
                    c.note(TextFormat("station-ride exit beside: %.4f m from the beside point", d));
                    besideOk = d < 5.0;
                }
                if (!besideOk) { c.fail("exit feet not within 5 m of the beside point"); return true; }
                c.note(TextFormat("station-ride exit: %.4f m from the station centre", (player.position - S.st->worldPos).length()));
                gFakeHeld &= ~(1ull << (int)Act::Use); gScenarioInput = false;
                S.phase = 0;
                return true;
            }
            if (c.frame >= S.frame0 + 30) {
                gFakeHeld &= ~(1ull << (int)Act::Use); gScenarioInput = false;
                c.fail("Use did not exit");
                return true;
            }
            return false;
        default:
            return true;
        }
    });
    // Seal a room around the player on the station: all six faces, floor just under the feet.
    s.step("seal a room around the player", 30.0, [](ScenarioCtx& c) {
        if (S.sealed) return true;
        Planetoid* st = S.st;
        const DVec3 local = st->toLocalD(player.position);
        if (!st->plots) st->plots = std::make_unique<PlotSet>();
        // Feet 0.25 m inside cell y 0 and 0.5 m inside x/z: build the plot origin just under / beside the feet,
        // so the feet do not sit on a cell boundary.
        Vector3 up = Vector3Normalize(local.toFloat());
        Vector3 east = Vector3CrossProduct({ 0.0f, 1.0f, 0.0f }, up);
        if (Vector3Length(east) < 0.1f) east = { 1.0f, 0.0f, 0.0f };
        east = Vector3Normalize(east);
        Vector3 north = Vector3CrossProduct(up, east);
        Vector3 origin = local.toFloat();
        origin = Vector3Subtract(origin, Vector3Scale(up, 0.25f));
        origin = Vector3Subtract(origin, Vector3Scale(east, 0.5f));
        origin = Vector3Subtract(origin, Vector3Scale(north, 0.5f));
        Plot* plot = st->plots->plotFor(origin, 0.0f, true);
        if (!plot) { c.fail("no plot for the room"); return true; }
        for (int x = -4; x <= 4; ++x)
            for (int y = -1; y <= 4; ++y)
                for (int z = -4; z <= 4; ++z)
                    if (x == -4 || x == 4 || z == -4 || z == 4 || y == -1 || y == 4)
                        plot->place(Part{ PartType::Cube, { x, y, z }, 0, 0 });
        plot->place(Part{ PartType::StationCore, { 2, 0, 2 }, 0, 0 });
        {
            const Vector3 feetPlot = plot->toPlot(local);
            const Int3 feetCell = plot->cellAt(feetPlot);
            const DVec3 headLocal = st->toLocalD(player.position + DVec3(player.up) * 1.0);
            const Vector3 headPlot = plot->toPlot(headLocal);
            const Int3 headCell = plot->cellAt(headPlot);
            const bool feetPress = Station_Pressurised(*st, player.position);
            const bool headPress = Station_Pressurised(*st, player.position + DVec3(player.up) * 1.0);
            c.note(TextFormat("station-ride seal: feet plot %.4f %.4f %.4f cell %d %d %d pressurised %d, head plot %.4f %.4f %.4f cell %d %d %d pressurised %d",
                              feetPlot.x, feetPlot.y, feetPlot.z, feetCell.x, feetCell.y, feetCell.z, feetPress ? 1 : 0,
                              headPlot.x, headPlot.y, headPlot.z, headCell.x, headCell.y, headCell.z, headPress ? 1 : 0));
            if (!feetPress || !headPress) {
                c.fail("room not sealed / not holding the player");
                return true;
            }
        }
        S.local0 = local;
        S.t0 = c.T;
        S.spawnsAtSeal = player.spawns;
        S.sealed = true;
        return true;
    });
    // No input for 60 s: the station-relative offset must stay put.
    s.step("no-input ride for 60 s", 75.0, [](ScenarioCtx& c) {
        const DVec3 off = S.st->toLocalD(player.position) - S.local0;
        const double d = off.length();
        S.maxOff = std::max(S.maxOff, d);
        const double el = c.T - S.t0;
        if (S.off1 < 0.0 && el > 1.0) S.off1 = d;
        if (S.off5 < 0.0 && el > 5.0) S.off5 = d;
        if (el < 60.0) return false;
        bool feet = false, head = false;
        PressurisedFeetHead(feet, head);
        c.note(TextFormat("station-ride ride: max %.4f m, 1 s %.4f m, 5 s %.4f m, final %.4f m (dx %.4f, dy %.4f, dz %.4f m), pressurised feet %d head %d",
                          S.maxOff, S.off1, S.off5, d, off.x, off.y, off.z, feet ? 1 : 0, head ? 1 : 0));
        c.check("player.spawns unchanged since seal (no-input)", player.spawns == S.spawnsAtSeal);
        c.lt("station-relative offset over 60 s, no input (m)", S.maxOff, 1.0);
        c.check("pressurised at feet after 60 s", feet);
        c.check("pressurised at head after 60 s", head);
        return true;
    });
    // Input for 40 s: Forward 10 s, Back 10 s, Jump taps 10 s, no input 10 s.
    s.step("input ride for 40 s", 50.0, [](ScenarioCtx& c) {
        if (S.inputT0 < 0.0) {
            S.inputStart = S.st->toLocalD(player.position);
            S.inputT0 = c.T;
            gScenarioInput = true;
        }
        const double el = c.T - S.inputT0;
        gFakeHeld &= ~((1ull << (int)Act::Forward) | (1ull << (int)Act::Back) | (1ull << (int)Act::Jump));
        if (el < 10.0) gFakeHeld |= 1ull << (int)Act::Forward;
        else if (el < 20.0) gFakeHeld |= 1ull << (int)Act::Back;
        else if (el < 30.0) {
            // Jump taps: on 2 frames, off 4 (a 6-frame cycle).
            if ((c.frame % 6) < 2) gFakeHeld |= 1ull << (int)Act::Jump;
        }
        {
            bool feet = false, head = false;
            PressurisedFeetHead(feet, head);
            S.inputFeetAll &= feet;
            S.inputHeadAll &= head;
        }
        const double change = (S.st->toLocalD(player.position) - S.inputStart).length();
        S.inputMaxChange = std::max(S.inputMaxChange, change);
        if (el < 10.0) S.inputFwdMax = std::max(S.inputFwdMax, change);
        if (el < 40.0) return false;
        c.note(TextFormat("station-ride input: max change %.4f m, pressurised feet %d head %d", S.inputMaxChange, S.inputFeetAll ? 1 : 0, S.inputHeadAll ? 1 : 0));
        c.check("player.spawns unchanged since seal (input)", player.spawns == S.spawnsAtSeal);
        c.gt("station-relative change while Forward held (m)", S.inputFwdMax, 2.0);
        c.lt("station-relative offset change over 40 s with input (m)", S.inputMaxChange, 4.0);
        c.check("pressurised at feet on every input-ride frame", S.inputFeetAll);
        c.check("pressurised at head on every input-ride frame", S.inputHeadAll);
        gFakeHeld = 0;
        gScenarioInput = false;
        return true;
    });
    // EVA fast pass (#6739): 100 m/s relative, crossing the 20/50 m riding limits must not change world velocity or jump frames.
    s.step("EVA fast pass at 100 m/s", 30.0, [](ScenarioCtx& c) {
        if (S.evaT0 < 0.0) {
            const Vector3 feet = (player.position - c.world.renderOrigin).toFloat();
            const Vector3 dir = Vector3Normalize(Vector3Subtract(feet, S.st->position));
            player.velocity = Vector3Add(S.st->surfaceVelocity(feet), Vector3Scale(dir, 100.0f));
            S.evaVel0 = DVec3(player.velocity);
            player.position += DVec3(dir) * 60.0; // cross the 20/50 m limits in one move
            c.note(TextFormat("station-ride EVA: 100 m/s relative, moved 60 m, spawns %d", player.spawns));
            S.evaT0 = c.T;
            return false;
        }
        if (c.T - S.evaT0 < 1.0) return false;
        const double dv = (DVec3(player.velocity) - S.evaVel0).length();
        c.note(TextFormat("station-ride EVA: world velocity change %.4f m/s after crossing the limits", dv));
        c.lt("world velocity change crossing 20/50 m limits (m/s)", dv, 1.0);
        c.check("player.spawns unchanged in EVA fast pass", player.spawns == S.spawnsAtSeal);
        return true;
    });
}

SCENARIO("space/station-ride") { S = SState{}; StationRide(s); }
