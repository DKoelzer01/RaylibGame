// Plan 11 F5 (#1457) gates for the rocket in body frames. Both build and board --test-rocket's rocket on the planet, launch
// it, then place it coasting (Rocket_TestSetState: engine off, autopilot off):
//   rocket/orbit-closure: a near-circular orbit 45 km over Terra, 10 orbits at 100x warp; the drift of its lowest and
//     highest points from the first orbit to the 10th (Luna's pull makes it ~400 m: compare the frames-off and -pose runs,
//     which must agree; the gate only guards against a blow-up).
//   rocket/soi-trip: a flyby of Luna, from 1.3 SOI radii out, passing ~2 radii from its centre: it enters Luna's SOI
//     (Centred(Terra) -> Centred(Luna)) and leaves again. Each frame, the global path's second difference (a smooth path:
//     ~a dt^2) is measured; at every frame switch it must stay under 1 mm (a switch re-expresses the same state).
//   rocket/dock-warp: K and U through the real input path (gFakeHeld), a one-cube station 20 m ahead on the same orbit:
//     K docks at 100x warp (no second station deployed), U undocks where it was docked (the gap back within 2 m).
// The -pose variants run with RAYLIBGAME_FRAMES=1; without it the switch counts are 0 (the global path has no frames).
#include "scenario.h"
#include "buildtool.h"
#include "frames.h"
#include "inventory.h"
#include "player.h"
#include "playerinput.h"
#include "plots.h"
#include "rocket.h"
#include "station.h"
#include "survival.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <memory>

namespace {
struct RState {
    bool built = false, placed = false;
    double t0 = 0.0;
    Planetoid* terra = nullptr; Planetoid* luna = nullptr;
    double rMin = 1e30, rMax = 0.0, period = 0.0;
    DVec3 c1{}, c2{}, dd1{}; int have = 0; // the last two global positions and the last second difference
    FrameRef lastFrame{};
    int switches = 0, frames = 0; bool afterSwitch = false;
    double worstSwitch = 0.0, worstSmooth = 0.0, closest = 1e30;
    // Orbit drift: the radius range over the first orbit and over the last.
    double firstMin = 1e30, firstMax = 0.0, lastMin = 1e30, lastMax = 0.0, doneMin = 0.0, doneMax = 0.0; int lastOrbit = -1;
    bool inLuna = false, leftLuna = false;
    // Orbit invariance across warp changes (#3704).
    int changes = 0;                  // warp changes applied so far (4 in all)
    bool sampling = false; double sampleAt = 0.0; int sampleChange = -1; // sample 0.5 s after change sampleChange (-1: control)
    // The change the other bodies' pull accounts for since the start, integrated over world time, and the last frame's rates.
    double gravA = 0.0, rateA = 0.0, lastT = -1.0, warpedFor = 0.0; DVec3 gravE{}, rateE{};
    double preA = 0.0, preGravA = 0.0; DVec3 preE{}, preGravE{}; // at the change frame
    double worstDa = 0.0, worstDe = 0.0, ctrlDa = -1.0, ctrlDe = 0.0; // worst residuals over changes; control window
};
RState S;

double Mu(const Planetoid& b) { const double R = b.gravityRadius > 0.0f ? b.gravityRadius : b.radius * b.scale; return b.surfaceGravity * R * R; }

// (#3704) The flying rocket's osculating Kepler elements about b: semi-major axis, eccentricity vector (size and periapsis
// direction) and orbit normal (inclination and node).
struct Elements { double a = 0.0; DVec3 e{}, n{}; };
bool ReadElements(const Planetoid& b, Elements& out, FrameRef* f = nullptr) {
    DVec3 com; Vector3 vel;
    if (!Rocket_TestState(com, vel, f)) return false;
    const double mu = Mu(b);
    const DVec3 r = com - b.worldPos, v = DVec3(vel) - DVec3(b.linearVelocity);
    const double rl = r.length(), v2 = v.x * v.x + v.y * v.y + v.z * v.z, rv = r.x * v.x + r.y * v.y + r.z * v.z;
    const DVec3 h(r.y * v.z - r.z * v.y, r.z * v.x - r.x * v.z, r.x * v.y - r.y * v.x);
    out.a = 1.0 / (2.0 / rl - v2 / mu);
    out.e = (r * (v2 - mu / rl) - v * rv) * (1.0 / mu);
    out.n = h * (1.0 / h.length());
    return true;
}

// Rates (per second of world time) at which the pull of every body but b changes the elements about b: da/dt =
// 2 a^2 (v.f) / mu and de/dt = (f x h + v x (r x f)) / mu, f the pull less b's own (b is the root body: it does not fall).
bool PerturbRates(const Planetoid& b, double& da, DVec3& de) {
    DVec3 com; Vector3 vel; Elements el;
    if (!Rocket_TestState(com, vel) || !ReadElements(b, el)) return false;
    auto cross = [](const DVec3& p, const DVec3& q) { return DVec3(p.y * q.z - p.z * q.y, p.z * q.x - p.x * q.z, p.x * q.y - p.y * q.x); };
    const double mu = Mu(b);
    const DVec3 r = com - b.worldPos, v = DVec3(vel) - DVec3(b.linearVelocity);
    const double rl = r.length();
    const DVec3 f = Frames_GravityGlobal(Planetoid::All(), com) + r * (mu / (rl * rl * rl));
    da = 2.0 * el.a * el.a * (v.x * f.x + v.y * f.y + v.z * f.z) / mu;
    de = (cross(f, cross(r, v)) + cross(v, cross(r, f))) * (1.0 / mu);
    return true;
}

// The change from p to q: |da| (m), |de vector| and the orbit plane's turn (rad).
struct Delta { double da = 0.0, de = 0.0, plane = 0.0; };
Delta Diff(const Elements& p, const Elements& q) { return { fabs(q.a - p.a), (q.e - p.e).length(), (q.n - p.n).length() }; }

void Gate(ScenarioCtx& c, const char* what, const Delta& d, double da, double de, double plane) {
    c.note(TextFormat("%s: da %.4f m, de %.3e, plane %.3e rad", what, d.da, d.de, d.plane));
    c.lt(TextFormat("%s: semi-major axis change (m)", what), d.da, da);
    c.lt(TextFormat("%s: eccentricity vector change", what), d.de, de);
    c.lt(TextFormat("%s: orbit plane turn (rad)", what), d.plane, plane);
}

// The 45 km circular polar orbit every case starts from.
bool PlaceCircular(const Planetoid& t, DVec3* pos = nullptr, Vector3* vel = nullptr) {
    const double r = t.radius * t.scale + 45000.0;
    const DVec3 p = t.worldPos + DVec3(0.0, 1.0, 0.0) * r;
    const Vector3 v = (DVec3(t.linearVelocity) + DVec3(1.0, 0.0, 0.0) * sqrt(Mu(t) / r)).toFloat();
    if (pos) *pos = p;
    if (vel) *vel = v;
    return Rocket_TestSetState(p, v);
}

// --test-rocket's rocket, built on a plot 14 m from the start and boarded (OnPad).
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
    s.tags = { "frames", "local" }; // local: rocket flights (the regression runs the rocket tests on the PC)
    s.world = ScenarioWorld::Planet;
    s.timeout = 420.0;
    if (idleWorld) s.step("an idle world", 120.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); return c.T > 1.0 && WorldIdle(); });
    s.step("build, board and launch", 30.0, [](ScenarioCtx& c) {
        if (!S.built) {
            S = RState{};
            for (auto& obj : c.world.objects)
                if (auto* q = dynamic_cast<Planetoid*>(obj.get())) { if (!S.terra && q->field) S.terra = q; if (q->kind == BodyKind::Moon && q->orbitParent) S.luna = q; }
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

// Each frame, the jump in the global path: the change of its second difference from the frame before (the third
// difference). A smooth path's second difference is a dt^2 (2-4 mm a frame at 5x warp), but it changes only by its jerk
// dt^3; a one-frame jump j shows as j here. Measured at frame switches (gated) and elsewhere (reported).
void Track(ScenarioCtx& c, const DVec3& com, const FrameRef& f) {
    const bool switched = S.have >= 1 && f != S.lastFrame;
    if (switched) ++S.switches;
    if (S.have >= 3) {
        const DVec3 dd = com - S.c1 * 2.0 + S.c2;
        const double jump = (dd - S.dd1).length();
        if (switched || S.afterSwitch) S.worstSwitch = std::max(S.worstSwitch, jump); // a jump shows on two frames
        else S.worstSmooth = std::max(S.worstSmooth, jump);
        S.dd1 = dd;
    } else if (S.have == 2) S.dd1 = com - S.c1 * 2.0 + S.c2;
    S.afterSwitch = switched;
    S.c2 = S.c1; S.c1 = com; S.have = std::min(S.have + 1, 3);
    S.lastFrame = f;
    ++S.frames;
    (void)c;
}
}

static void OrbitClosure(ScenarioDef& s) {
    Common(s);
    s.step("10 orbits at 45 km, 100x warp", 300.0, [](ScenarioCtx& c) {
        Planetoid& t = *S.terra;
        const double R = t.radius * t.scale, r = R + 45000.0, mu = Mu(t);
        if (!S.placed) {
            const DVec3 u(0.0, 1.0, 0.0), e(1.0, 0.0, 0.0);      // over the pole, moving along X: a polar orbit
            const DVec3 pos = t.worldPos + u * r;
            const DVec3 v = DVec3(t.linearVelocity) + e * sqrt(mu / r);
            if (!Rocket_TestSetState(pos, v.toFloat())) { c.fail("not flying"); return true; }
            Rocket_SetWarp(6);
            S.period = 2.0 * PI * sqrt(r * r * r / mu);
            S.placed = true; S.t0 = c.T;
            return false;
        }
        DVec3 com; Vector3 vel; FrameRef f;
        if (!Rocket_TestState(com, vel, &f)) { c.fail("the rocket stopped flying (crashed or landed)"); return true; }
        Track(c, com, f);
        const double orbits = (c.T - S.t0) * Rocket_Warp() / S.period;
        if (c.T - S.t0 > 1.0) {
            const double d = (com - t.worldPos).length();
            S.rMin = std::min(S.rMin, d); S.rMax = std::max(S.rMax, d);
            const int k = (int)orbits;
            if (k == 0) { S.firstMin = std::min(S.firstMin, d); S.firstMax = std::max(S.firstMax, d); }
            if (k != S.lastOrbit) { if (S.lastOrbit >= 0) { S.doneMin = S.lastMin; S.doneMax = S.lastMax; } S.lastOrbit = k; S.lastMin = 1e30; S.lastMax = 0.0; } // doneMin/Max: the last whole orbit
            S.lastMin = std::min(S.lastMin, d); S.lastMax = std::max(S.lastMax, d);
        }
        c.waitingFor(TextFormat("10 orbits (%.1f so far)", orbits));
        if (orbits < 10.0) return false;
        Rocket_SetWarp(0);
        c.note(TextFormat("%.1f orbits of %.0f s at %.0f km: distance from the centre %.1f-%.1f m (band %.2f m); %d frame switches (%s)",
                          orbits, S.period, (r - R) / 1000.0, S.rMin, S.rMax, S.rMax - S.rMin, S.switches, Frames_On() ? "frames on" : "frames off"));
        // The start isn't exactly circular (the other bodies pull, the ring), so the band is reported; the gate is the drift:
        // the 10th orbit's lowest and highest points against the first's.
        const double drift = std::max(fabs(S.doneMin - S.firstMin), fabs(S.doneMax - S.firstMax));
        c.note(TextFormat("first orbit %.1f-%.1f m, last %.1f-%.1f m from the centre: drift %.2f m", S.firstMin, S.firstMax, S.doneMin, S.doneMax, drift));
        c.metric("radius band", S.rMax - S.rMin, "m", true);
        c.metric("orbit drift over 10 orbits", drift, "m");
        // ~400 m both ways on seed 42 (off 399.05, frames on 397.76): Luna's pull precesses the orbit over its ~4 h, so the
        // plan's 10 m bound (two bodies only) doesn't apply; what F5 has to show is that both paths agree (compare the two
        // results). This guards against a blow-up.
        c.lt("the orbit's drift over 10 orbits (m; physics, ~400 m with Luna)", drift, 600.0);
        return true;
    });
}

// #3704 slice 1: a coasting orbit keeps its Kepler elements across warp changes; placed as OrbitClosure, warp 0 -> 6 -> 0 -> 3 -> 0.
// Luna and the asteroids near this altitude pull on the rocket, so a and e drift with world time (0.5 s of c.T at 100x is
// 50 s of orbit). Each change is judged on what is left after that pull's integral over the window is taken out.
static void OrbitInvariance(ScenarioDef& s) {
    // Orbital elements don't depend on terrain: a coarser world and no wait for an idle one (the loading screen has run),
    // so the run fits the sandbox's 900 s on a loaded machine.
    Common(s, false);
    s.lod = 1.5;
    s.step("warp changes keep the orbit", 240.0, [](ScenarioCtx& c) {
        Planetoid& t = *S.terra;
        if (!S.placed) {
            if (!PlaceCircular(t)) { c.fail("not flying"); return true; } // a polar orbit
            Rocket_SetWarp(0);
            S.placed = true; S.t0 = c.T;
            return false;
        }
        Elements now; double rateA; DVec3 rateE;
        if (!ReadElements(t, now) || !PerturbRates(t, rateA, rateE)) { c.fail("the rocket stopped flying (crashed or landed)"); return true; }
        const double u = c.T - S.t0;
        // The warp still set is the one the sim steps since the last frame ran at (the schedule changes it below).
        if (S.lastT >= 0.0) {
            const double dt = (c.T - S.lastT) * Rocket_Warp();
            S.gravA += 0.5 * (S.rateA + rateA) * dt;
            S.gravE += (S.rateE + rateE) * (0.5 * dt);
            if (Rocket_Warp() > 1.0f) S.warpedFor += dt;
        }
        S.lastT = c.T; S.rateA = rateA; S.rateE = rateE;
        static const int levels[4] = { 6, 0, 3, 0 };      // schedule: 6 at u = 3 s, 0 at 6, 3 at 8, 0 at 10
        static const double at[4] = { 3.0, 6.0, 8.0, 10.0 };
        if (S.sampling && c.T >= S.sampleAt) {                        // the 0.5 s sample
            const double rawA = now.a - S.preA, gravA = S.gravA - S.preGravA;
            const DVec3 rawE = now.e - S.preE, gravE = S.gravE - S.preGravE;
            const double da = fabs(rawA - gravA), de = (rawE - gravE).length();
            if (S.sampleChange < 0) { S.ctrlDa = da; S.ctrlDe = de; } // the control: no warp change
            else {
                if (S.sampleChange == 0) {                            // level 6 must have taken
                    const bool took = Rocket_Warp() > 99.0f;
                    c.check("warp level 6 took", took, TextFormat("Rocket_Warp() = %.1f (want 100)", (double)Rocket_Warp()));
                    if (!took) { c.fail("warp dropped after Rocket_SetWarp(6): the coast conditions were not met"); return true; }
                }
                S.worstDa = std::max(S.worstDa, da); S.worstDe = std::max(S.worstDe, de);
                c.note(TextFormat("warp change %d (to level %d): da %.4f m (gravity %.4f, left %.4f), de %.3e (gravity %.3e, left %.3e)",
                                  S.sampleChange + 1, levels[S.sampleChange], rawA, gravA, da, rawE.length(), gravE.length(), de));
            }
            S.sampling = false;
        }
        auto mark = [&](int change) {                                  // elements before the change
            S.preA = now.a; S.preE = now.e; S.preGravA = S.gravA; S.preGravE = S.gravE;
            S.sampling = true; S.sampleAt = c.T + 0.5; S.sampleChange = change;
        };
        if (!S.sampling && S.ctrlDa < 0.0 && u >= 2.0) mark(-1);      // control: 0.5 s, no warp change
        if (!S.sampling && S.changes < 4 && u >= at[S.changes]) {     // a scheduled warp change
            mark(S.changes);
            Rocket_SetWarp(levels[S.changes]); ++S.changes;
        }
        c.waitingFor(TextFormat("warp schedule (%.1f of 12 s, %d of 4 changes)", u, S.changes));
        if (u < 12.0 || S.changes < 4 || S.sampling) return false;    // end once the last change is sampled
        c.note(TextFormat("control window (0.5 s at warp 0, no change): left da %.4f m, de %.3e", S.ctrlDa, S.ctrlDe));
        c.note(TextFormat("world time under warp: %.0f s", S.warpedFor));
        c.metric("worst da across warp switches", S.worstDa, "m");
        c.metric("worst de across warp switches", S.worstDe);
        // Bounds a guess: beyond the other bodies' pull, a warp switch must not move a or e.
        c.lt("semi-major axis change across a warp switch, less gravity (m)", S.worstDa, 1.0);
        c.lt("eccentricity vector change across a warp switch, less gravity", S.worstDe, 1e-5);
        return true;
    });
}

namespace {
struct IState { int phase = 0; long frame0 = 0; double t0 = 0.0; Elements before{}, start{}; uint64_t terraNet = 0; };
IState I;
constexpr uint64_t kThrustBit = 1ull << (int)Act::Sprint, kCutBit = 1ull << (int)Act::Brake;
constexpr uint64_t kInvDockBit = 1ull << (int)Act::Dock, kInvUndockBit = 1ull << (int)Act::Undock;
}

// (#3704) After the warp changes: a burn through Shift then X (thrust off), a save and load, and a station 20 m away
// (with frames on the rocket switches to Fixed(station)), docked and undocked with K and U.
static void InvarianceCases(ScenarioDef& s) {
    s.step("thrust off keeps the new orbit", 60.0, [](ScenarioCtx& c) {
        Planetoid& t = *S.terra;
        Elements now;
        if (I.phase == 0) {
            Rocket_SetWarp(0);
            if (!PlaceCircular(t)) { c.fail("not flying"); return true; }
            I.frame0 = c.frame; I.phase = 1;
            return false;
        }
        if (!ReadElements(t, now)) { c.fail("the rocket stopped flying"); return true; }
        switch (I.phase) {
        case 1: // settle, then Shift down
            if (c.frame < I.frame0 + 5) return false;
            I.start = now; gScenarioInput = true; gFakeHeld |= kThrustBit;
            I.t0 = c.T; I.phase = 2;
            return false;
        case 2: // 1 s of burn, then Shift up and X
            if (c.T - I.t0 < 1.0) return false;
            gFakeHeld &= ~kThrustBit; gFakeHeld |= kCutBit;
            I.frame0 = c.frame; I.phase = 3;
            return false;
        case 3:
            if (c.frame < I.frame0 + 5) return false;
            gFakeHeld &= ~kCutBit; gScenarioInput = false;
            c.gt("the burn changed the orbit (eccentricity vector)", Diff(I.start, now).de, 1e-4);
            c.note(TextFormat("the burn: da %.1f m, de %.3e", Diff(I.start, now).da, Diff(I.start, now).de));
            I.before = now; I.t0 = c.T; I.phase = 4;
            return false;
        default:
            c.waitingFor("3 s of coasting after the cut");
            if (c.T - I.t0 < 3.0) return false;
            Gate(c, "3 s after thrust off", Diff(I.before, now), 1.0, 1e-5, 1e-5);
            I.phase = 0;
            return true;
        }
    });
    s.step("save and load keep the orbit", 120.0, [](ScenarioCtx& c) {
        if (I.phase == 0) {
            I.terraNet = S.terra->netId;
            if (!PlaceCircular(*S.terra)) { c.fail("not flying"); return true; }
            I.t0 = c.T; I.phase = 1;
            return false;
        }
        if (c.T - I.t0 < 3.0) return false;
        if (!ReadElements(*S.terra, I.before)) { c.fail("the rocket stopped flying"); return true; }
        I.phase = 0;
        if (!c.check("the save", SaveWorld(c.world))) return true;
        if (!c.check("the load", LoadWorldSave(c.world), LastLoadError())) return true;
        Planetoid* t = Planetoid::findNet(I.terraNet); // a load makes the bodies again: S.terra dangles
        if (!t) { c.fail("no Terra after the load"); return true; }
        S.terra = t;
        Elements after;
        if (!c.check("flying after the load", ReadElements(*t, after))) return true;
        Gate(c, "across save and load", Diff(I.before, after), 1.0, 1e-5, 1e-5);
        return true;
    });
    s.step("a station beside it, dock and undock keep the orbit", 60.0, [](ScenarioCtx& c) {
        Planetoid& t = *S.terra;
        Elements now; FrameRef f;
        switch (I.phase) {
        case 0:
            if (!PlaceCircular(t)) { c.fail("not flying"); return true; }
            I.frame0 = c.frame; I.phase = 1;
            return false;
        case 1: {
            if (c.frame < I.frame0 + 10) return false;
            DVec3 com; Vector3 vel;
            if (!Rocket_TestState(com, vel) || !ReadElements(t, I.before)) { c.fail("the rocket stopped flying"); return true; }
            Planetoid* st = Station_Create(c.world, t, com + DVec3(20.0, 0.0, 0.0), vel, { 0, 0, 0, 1 }, 6.0f);
            if (!st) { c.fail("no station"); return true; }
            if (!st->plots) st->plots = std::make_unique<PlotSet>();
            Plot* plot = st->plots->plotFor({ 0.0f, 0.0f, 0.0f }, 0.0f, true);
            if (!plot || plot->place(Part{ PartType::Cube, { 0, 0, 0 }, 0, 0 }) < 0) { c.fail("no station part"); return true; }
            I.frame0 = c.frame; I.phase = 2;
            return false;
        }
        case 2: // the frame has had time to switch; K for one frame
            if (c.frame < I.frame0 + 10) return false;
            if (!ReadElements(t, now, &f)) { c.fail("the rocket stopped flying"); return true; }
            if (Frames_On()) c.check("frames on: the rocket is in the station's frame", f.kind == FrameKind::Fixed);
            Gate(c, "with a station 20 m away", Diff(I.before, now), 1.0, 1e-5, 1e-5);
            I.before = now;
            gScenarioInput = true; gFakeHeld |= kInvDockBit;
            I.frame0 = c.frame; I.phase = 3;
            return false;
        case 3:
            if (c.frame > I.frame0) gFakeHeld &= ~kInvDockBit;
            if (!Rocket_DockedAtStation()) {
                if (c.frame < I.frame0 + 30) return false;
                gFakeHeld &= ~kInvDockBit; gScenarioInput = false;
                c.fail("K did not dock");
                return true;
            }
            gFakeHeld |= kInvUndockBit;
            I.frame0 = c.frame; I.phase = 4;
            return false;
        default:
            if (c.frame > I.frame0) gFakeHeld &= ~kInvUndockBit;
            if (!ReadElements(t, now)) {
                if (c.frame < I.frame0 + 30) return false;
                gFakeHeld &= ~kInvUndockBit; gScenarioInput = false;
                c.fail("U did not undock");
                return true;
            }
            gFakeHeld &= ~kInvUndockBit; gScenarioInput = false;
            Gate(c, "across dock and undock", Diff(I.before, now), 1.0, 1e-5, 1e-5);
            return true;
        }
    });
}

static void SoiTrip(ScenarioDef& s) {
    Common(s);
    s.step("a flyby of Luna", 300.0, [](ScenarioCtx& c) {
        if (!S.luna) { c.fail("no moon"); return true; }
        Planetoid& m = *S.luna;
        const double soi = Frames_Soi(m), Rm = m.radius * m.scale;
        if (!S.placed) {
            // From 1.3 SOI radii out, aimed to pass 2 Luna radii from its centre at 300 m/s relative.
            const DVec3 toTerra = (S.terra->worldPos - m.worldPos) * (1.0 / (S.terra->worldPos - m.worldPos).length());
            const DVec3 side(-toTerra.z, 0.0, toTerra.x);
            const DVec3 start = m.worldPos + toTerra * (1.3 * soi) + side * (2.0 * Rm);
            const DVec3 v = DVec3(m.linearVelocity) - toTerra * 300.0;
            if (!Rocket_TestSetState(start, v.toFloat())) { c.fail("not flying"); return true; }
            Rocket_SetWarp(2); // 5x
            S.placed = true; S.t0 = c.T;
            return false;
        }
        DVec3 com; Vector3 vel; FrameRef f;
        if (!Rocket_TestState(com, vel, &f)) { c.fail("the rocket stopped flying (crashed into Luna?)"); return true; }
        Track(c, com, f);
        const double d = (com - m.worldPos).length();
        S.closest = std::min(S.closest, d);
        if (d < soi) S.inLuna = true;
        if (S.inLuna && d > 1.3 * soi) S.leftLuna = true;
        c.waitingFor(TextFormat("through Luna's SOI and out (%.0f km from it)", d / 1000.0));
        if (!S.leftLuna && c.T - S.t0 < 280.0) return false;
        Rocket_SetWarp(0);
        c.note(TextFormat("closest %.1f km (Luna R %.1f km, SOI %.1f km); %d frame switches; the path's jump (third difference): worst %.4f mm at a switch, %.4f mm elsewhere (%s)",
                          S.closest / 1000.0, Rm / 1000.0, soi / 1000.0, S.switches, S.worstSwitch * 1000.0, S.worstSmooth * 1000.0, Frames_On() ? "frames on" : "frames off"));
        c.metric("worst jump at a switch", S.worstSwitch * 1000.0, "mm");
        c.check("entered Luna's SOI and left it", S.inLuna && S.leftLuna);
        if (Frames_On()) {
            c.check("the frame switched entering and leaving", S.switches >= 2, TextFormat("%d switches", S.switches));
            c.lt("the global path's jump at a frame switch (m)", S.worstSwitch, 0.001);
        }
        return true;
    });
}

namespace {
struct DState { int phase = 0; long frame0 = 0; Planetoid* st = nullptr; double gap0 = 0.0; };
DState D;
constexpr uint64_t kDockBit = 1ull << (int)Act::Dock, kUndockBit = 1ull << (int)Act::Undock;
}

// (#3504) K (Act::Dock) and U (Act::Undock) through the real input path; a one-cube station 20 m ahead, same orbit.
static void DockWarp(ScenarioDef& s) {
    Common(s);
    s.step("K docks at 100x warp; U undocks beside the station", 60.0, [](ScenarioCtx& c) {
        Planetoid& t = *S.terra;
        switch (D.phase) {
        case 0: {
            const double r = t.radius * t.scale + 45000.0, mu = Mu(t);
            const DVec3 pos = t.worldPos + DVec3(0.0, 1.0, 0.0) * r;
            const DVec3 v = DVec3(t.linearVelocity) + DVec3(1.0, 0.0, 0.0) * sqrt(mu / r);
            if (!Rocket_TestSetState(pos, v.toFloat())) { c.fail("not flying"); return true; }
            D.st = Station_Create(c.world, t, pos + DVec3(20.0, 0.0, 0.0), v.toFloat(), { 0, 0, 0, 1 }, 6.0f);
            if (!D.st) { c.fail("no station"); return true; }
            if (!D.st->plots) D.st->plots = std::make_unique<PlotSet>();
            Plot* plot = D.st->plots->plotFor({ 0.0f, 0.0f, 0.0f }, 0.0f, true);
            if (!plot || plot->place(Part{ PartType::Cube, { 0, 0, 0 }, 0, 0 }) < 0) { c.fail("no station part"); return true; }
            D.frame0 = c.frame; D.phase = 1;
            return false;
        }
        case 1: // a few frames at 1x: the gap; then 100x
            if (c.frame < D.frame0 + 10) return false;
            D.gap0 = Rocket_TestStationGap();
            c.between("the station's part beside the rocket (m)", D.gap0, 5.0, 35.0);
            Rocket_SetWarp(6);
            D.frame0 = c.frame; D.phase = 2;
            return false;
        case 2: // two frames into the warp: K for one frame
            if (c.frame < D.frame0 + 2) return false;
            c.gt("warp still on beside the station", Rocket_Warp(), 50.0);
            gScenarioInput = true; gFakeHeld |= kDockBit;
            D.frame0 = c.frame; D.phase = 3;
            return false;
        case 3:
            if (c.frame > D.frame0) gFakeHeld &= ~kDockBit;
            if (!Rocket_DockedAtStation()) {
                if (c.frame < D.frame0 + 30) return false;
                gFakeHeld &= ~kDockBit; gScenarioInput = false;
                c.check("K docked at 100x warp", false, TextFormat("gap %.1f m, %d station(s)", Rocket_TestStationGap(), Station_Count()));
                return true;
            }
            c.check("K docked at 100x warp", true);
            c.eq("one station (K did not deploy another)", Station_Count(), 1);
            gFakeHeld |= kUndockBit; // U for one frame
            D.frame0 = c.frame; D.phase = 4;
            return false;
        default: { // the first frame it flies again: where it was docked
            if (c.frame > D.frame0) gFakeHeld &= ~kUndockBit;
            DVec3 com; Vector3 vel;
            if (!Rocket_TestState(com, vel)) {
                if (c.frame < D.frame0 + 30) return false;
                gFakeHeld &= ~kUndockBit; gScenarioInput = false;
                c.fail("U did not undock");
                return true;
            }
            gFakeHeld &= ~kUndockBit; gScenarioInput = false;
            c.near("undocked where it was docked: the gap to the station (m)", Rocket_TestStationGap(), D.gap0, 2.0);
            return true;
        }
        }
    });
}

// rocket/station-hold (F5 stations): a station created 20 m beside the coasting rocket on its 45 km circular orbit, at
// the same velocity; for 30 s both fall freely, so their separation must hold (the tidal divergence over 20 m is far under
// a centimetre). Inside the station's small SOI a framed rocket flies in Fixed(station): if that frame's own acceleration
// is missing (stations fly Kepler elements, not the frames' orbit rule), the rocket feels the free fall twice and drifts
// metres away. Gate: the separation changes by under 1 m.
static void StationHold(ScenarioDef& s) {
    Common(s);
    s.step("coast 30 s beside a station", 60.0, [](ScenarioCtx& c) {
        Planetoid& t = *S.terra;
        const double R = t.radius * t.scale, r = R + 45000.0, mu = Mu(t);
        static Planetoid* st = nullptr;
        static double sep0 = 0.0;
        if (!S.placed) {
            const DVec3 u(0.0, 1.0, 0.0), e(1.0, 0.0, 0.0);
            const DVec3 pos = t.worldPos + u * r;
            const DVec3 v = DVec3(t.linearVelocity) + e * sqrt(mu / r);
            if (!Rocket_TestSetState(pos, v.toFloat())) { c.fail("not flying"); return true; }
            st = Station_Create(c.world, t, pos + DVec3(0.0, 0.0, 20.0), v.toFloat(), { 0, 0, 0, 1 }, 4.0f);
            if (!st) { c.fail("no station"); return true; }
            sep0 = 20.0;
            S.placed = true; S.t0 = c.T;
            return false;
        }
        DVec3 com; Vector3 vel; FrameRef f;
        if (!Rocket_TestState(com, vel, &f)) { c.fail("the rocket stopped flying"); return true; }
        Track(c, com, f);
        const double sep = (com - st->worldPos).length();
        S.rMax = std::max(S.rMax, fabs(sep - sep0));
        { // a jump or a drift? the separation at 1 s and 5 s, and the path's jumps (Track: at frame switches and elsewhere)
            static bool n1 = false, n5 = false;
            if (c.T - S.t0 < 0.5) n1 = n5 = false;
            if (!n1 && c.T - S.t0 >= 1.0) { n1 = true; c.note(TextFormat("at 1 s: %.3f m apart; %d frame switches so far", sep, S.switches)); }
            if (!n5 && c.T - S.t0 >= 5.0) { n5 = true; c.note(TextFormat("at 5 s: %.3f m apart", sep)); }
        }
        c.waitingFor(TextFormat("30 s beside the station (%.2f m apart)", sep));
        if (c.T - S.t0 < 30.0) return false;
        c.note(TextFormat("after 30 s: %.3f m apart (from %.1f), the separation changed by up to %.3f m; frame %s(%s) (%s)", sep, sep0, S.rMax,
                          f.kind == FrameKind::Fixed ? "Fixed" : "Centred", f.body == st->netId ? "the station" : f.body == t.netId ? "Terra" : "?",
                          Frames_On() ? "frames on" : "frames off"));
        { // Which frame the SOI rule gives here, and the station's own numbers (stations as Fixed(station) frames, F5)
            const std::vector<Planetoid*> all = Planetoid::All(); // (a copy: one vector for begin and end)
            const FrameRef pick = Frames_Choose(all, com, f);
            c.note(TextFormat("Frames_Choose here: %s of netId %llu (the station is netId %llu: SOI %.1f m, radius %.1f, kind %d, in All(): %s)",
                              pick.kind == FrameKind::Fixed ? "Fixed" : "Centred", (unsigned long long)pick.body, (unsigned long long)st->netId,
                              Frames_Soi(*st), st->radius * st->scale, (int)st->kind,
                              std::find(all.begin(), all.end(), st) != all.end() ? "yes" : "NO"));
        }
        c.note(TextFormat("the path's jump (third difference): worst %.4f mm at a frame switch (%d switches), %.4f mm elsewhere", S.worstSwitch * 1000.0, S.switches, S.worstSmooth * 1000.0));
        c.metric("separation change", S.rMax, "m");
        c.lt("the separation from a free-falling station changed by (m)", S.rMax, 1.0);
        return true;
    });
}

// rocket/rdv-capture (#1012): picture evidence for the rendezvous display. Like StationHold, a station 20 m off the
// coasting rocket on its 45 km circular orbit, but targeted via Rocket_TestSetTarget; after 2 s the HUD (TARGET
// readout) and the orbit map (highlighted station) are shot. Counted checks before each shot: target set, station
// name non-empty (the readout's first line) and separation > 0 (the range line).
static void RdvCapture(ScenarioDef& s) {
    Common(s);
    s.step("target a station and capture HUD and map", 60.0, [](ScenarioCtx& c) {
        Planetoid& t = *S.terra;
        const double R = t.radius * t.scale, r = R + 45000.0, mu = Mu(t);
        static Planetoid* st = nullptr;
        static bool hudDone = false, mapDone = false;
        if (!S.placed) {
            hudDone = mapDone = false;
            const DVec3 u(0.0, 1.0, 0.0), e(1.0, 0.0, 0.0);
            const DVec3 pos = t.worldPos + u * r;
            const DVec3 v = DVec3(t.linearVelocity) + e * sqrt(mu / r);
            if (!Rocket_TestSetState(pos, v.toFloat())) { c.fail("not flying"); return true; }
            st = Station_Create(c.world, t, pos + DVec3(0.0, 0.0, 20.0), v.toFloat(), { 0, 0, 0, 1 }, 4.0f);
            if (!st) { c.fail("no station"); return true; }
            if (!Rocket_TestSetTarget(st->id)) { c.fail("target hook refused the station"); return true; }
            S.placed = true; S.t0 = c.T;
            return false;
        }
        DVec3 com; Vector3 vel;
        if (!Rocket_TestState(com, vel)) { c.fail("the rocket stopped flying"); return true; }
        const double sep = (com - st->worldPos).length();
        c.waitingFor(TextFormat("rdv capture (%.2f m from the targeted station)", sep));
        if (!hudDone && c.T - S.t0 >= 2.0) {
            c.check("target set before the HUD shot", Rocket_TestTarget() == st->id);
            c.check("readout name non-empty before the HUD shot", !st->name.empty());
            c.gt("range non-zero before the HUD shot (m)", sep, 0.0);
            c.shot("rdv_hud");
            hudDone = true;
            return false;
        }
        if (hudDone && !mapDone) {
            Rocket_SetMapView(true);
            c.check("target set before the map shot", Rocket_TestTarget() == st->id);
            c.check("readout name non-empty before the map shot", !st->name.empty());
            c.gt("range non-zero before the map shot (m)", sep, 0.0);
            c.shot("rdv_map");
            Rocket_SetMapView(false);
            mapDone = true;
        }
        return mapDone;
    });
}

// rocket/frame-save (Plan 11 F7a, #2074), frames on: coasting in a circular orbit 45 km over Terra, the world is saved and
// loaded mid-flight. The rocket's frame state (its frame, double position and velocity) must come back to 1e-6 m and
// 1e-6 m/s (the save's rocket_frame line), and the orbit must go on as before: after 10 s more its radius is within 5 m
// of the orbit's.
static void FrameSave(ScenarioDef& s) {
    Common(s);
    s.step("coast, save and load mid-flight", 120.0, [](ScenarioCtx& c) {
        static uint64_t terraNet = 0;
        if (!S.placed) terraNet = S.terra->netId;
        Planetoid* tp = Planetoid::findNet(terraNet); // (a load makes the bodies again: S.terra dangles after it)
        if (!tp) { c.fail("no Terra after the load"); return true; }
        Planetoid& t = *tp;
        const double R = t.radius * t.scale, r = R + 45000.0, mu = Mu(t);
        static FramePos before{};
        static bool loaded = false;
        if (!S.placed) {
            const DVec3 u(0.0, 1.0, 0.0), e(1.0, 0.0, 0.0);
            const DVec3 pos = t.worldPos + u * r;
            const DVec3 v = DVec3(t.linearVelocity) + e * sqrt(mu / r);
            if (!Rocket_TestSetState(pos, v.toFloat())) { c.fail("not flying"); return true; }
            loaded = false;
            S.placed = true; S.t0 = c.T;
            return false;
        }
        DVec3 com; Vector3 vel; FramePos fp;
        if (!Rocket_TestState(com, vel, nullptr, &fp)) { c.fail("the rocket stopped flying"); return true; }
        if (!loaded) {
            c.waitingFor("3 s of coasting on the frame path");
            if (c.T - S.t0 < 3.0 || fp.frame.body == 0) return false;
            before = fp;
            if (!c.check("the save", SaveWorld(c.world))) return true;
            if (!c.check("the load", LoadWorldSave(c.world), LastLoadError())) return true;
            FramePos after;
            if (!c.check("flying after the load", Rocket_TestState(com, vel, nullptr, &after))) return true;
            c.check("the same frame after the load", after.frame == before.frame,
                    TextFormat("netId %llu kind %d, was %llu kind %d", (unsigned long long)after.frame.body, (int)after.frame.kind, (unsigned long long)before.frame.body, (int)before.frame.kind));
            c.lt("frame position moved by the load (m)", (after.pos - before.pos).length(), 1e-6);
            c.lt("frame velocity changed by the load (m/s)", (after.vel - before.vel).length(), 1e-6);
            loaded = true; S.t0 = c.T;
            return false;
        }
        c.waitingFor("10 s of coasting after the load");
        if (c.T - S.t0 < 10.0) return false;
        const double rNow = (com - t.worldPos).length();
        S.terra = tp;
        c.note(TextFormat("10 s after the load: %.3f m from Terra's centre (the orbit's radius %.3f)", rNow, r));
        c.lt("the orbit's radius after the load is off by (m)", fabs(rNow - r), 5.0);
        return true;
    });
}

// rocket/luna-landing (#1276, Plan 13 step 4): the rocket 3 km above Luna's far side from Terra, at rest relative to Luna,
// with the Land autopilot on. Luna has no air and 0.98 m/s^2 (Terra: 9.8 m/s^2 and an atmosphere): this finds what the
// autopilot assumes about Terra. Gates: it touches down, gently (under 5 m/s) and without breaking a part.
static void LunaLanding(ScenarioDef& s) {
    Common(s);
    s.step("land on Luna", 240.0, [](ScenarioCtx& c) {
        if (!S.luna) { c.fail("no moon"); return true; }
        Planetoid& m = *S.luna;
        if (!S.placed) {
            const DVec3 away = (m.worldPos - S.terra->worldPos) * (1.0 / (m.worldPos - S.terra->worldPos).length());
            const DVec3 start = m.worldPos + away * (m.radius * m.scale + 3000.0);
            if (!Rocket_TestSetState(start, m.linearVelocity)) { c.fail("not flying"); return true; }
            Rocket_SetAutopilot(RocketAutopilot::Land);
            S.placed = true; S.t0 = c.T;
            return false;
        }
        const RocketTelemetry t = Rocket_Telemetry(c.world);
        c.waitingFor(TextFormat("the landing (%.0f m up, %.1f m/s down, %s)", t.groundAltitude, -t.verticalSpeed, t.body.c_str()));
        if (t.landings < 1 && t.state == RocketState::Flying && c.T - S.t0 < 230.0) return false;
        c.note(TextFormat("after %.0f s: landings %d, touchdown %.1f m/s, %d parts broken, fuel %.0f kg, %.0f m up on %s", c.T - S.t0, t.landings, t.lastTouchdown,
                          t.damage, t.fuel, t.groundAltitude, t.body.c_str()));
        c.check("the rocket touched down on Luna", t.landings >= 1 && t.body == m.name, TextFormat("%d landings, body %s", t.landings, t.body.c_str()));
        c.lt("the touchdown speed (m/s)", t.lastTouchdown, 5.0);
        c.check("no part broke", t.damage == 0, TextFormat("%d broken", t.damage));
        return true;
    });
}

// space/luna-lander (#1276): the whole lander trip. rocket/luna-landing's steps, then: leave the cockpit, stand on Luna, board
// the landed rocket again and take off with the Ascent autopilot. The suit is kept alive (Luna has no air; the suit is not
// what is tested). Leaving and boarding go through Rocket_Exit / Rocket_Board, not the E key.
static void LunaLander(ScenarioDef& s) {
    LunaLanding(s);
    static double stillAt = -1.0;
    s.step("leave the rocket and stand on Luna", 90.0, [](ScenarioCtx& c) {
        survival.vacuumTime = 0.0f; survival.oxygen = 100.0f;
        if (Rocket_Boarded()) {
            stillAt = -1.0;
            if (!c.check("left the cockpit on Luna", Rocket_Exit(c.world))) return true;
            return false;
        }
        c.waitingFor("standing on Luna for 1 s");
        if (!(player.grounded && player.nearest == S.luna && WorldIdle())) { stillAt = -1.0; return false; }
        if (stillAt < 0.0) stillAt = c.t;
        if (c.t - stillAt < 1.0) return false;
        c.check("alive on Luna", !survival.dead);
        return true;
    });
    s.step("board again and take off", 120.0, [](ScenarioCtx& c) {
        survival.vacuumTime = 0.0f; survival.oxygen = 100.0f;
        Planetoid& m = *S.luna;
        if (!Rocket_Boarded()) {
            Plot* rocket = nullptr;
            if (m.plots)
                for (auto& pl : m.plots->plots)
                    for (const Part& p : pl->parts) if (p.type == PartType::Cockpit) rocket = pl.get();
            if (!c.check("the landed rocket is a plot on Luna", rocket != nullptr)) return true;
            if (!c.check("boarded it again", Rocket_Board(c.world, m, *rocket))) return true;
            const RocketStats st = Rocket_Stats(*rocket, &m);
            if (!c.check("ready to launch from Luna", st.ready, st.ready ? "ready" : st.missing.front().c_str())) return true;
            Rocket_SetAutopilot(RocketAutopilot::Ascent, 45000.0); // what P does
            S.t0 = c.T;
            return false;
        }
        const RocketTelemetry t = Rocket_Telemetry(c.world);
        c.waitingFor(TextFormat("1 km above Luna (%.0f m, %.1f m/s up)", t.groundAltitude, t.verticalSpeed));
        if (t.state != RocketState::Flying || t.groundAltitude < 1000.0) return false;
        c.note(TextFormat("%.0f s after boarding: %.0f m up, %.1f m/s up, fuel %.0f kg, %d parts broken", c.T - S.t0, t.groundAltitude, t.verticalSpeed, t.fuel, t.damage));
        c.check("took off from Luna and climbed past 1 km", t.body == m.name && t.verticalSpeed > 0.0);
        c.check("no part broke on the way up", t.damage == 0, TextFormat("%d broken", t.damage));
        return true;
    });
}

SCENARIO("rocket/luna-landing") { LunaLanding(s); }
SCENARIO("space/luna-lander") { LunaLander(s); }
SCENARIO("rocket/frame-save") { s.env = { { "RAYLIBGAME_FRAMES", "1" } }; FrameSave(s); s.tags = { "frames", "saves", "local" }; }
SCENARIO("rocket/orbit-closure") { OrbitClosure(s); }
SCENARIO("rocket/orbit-closure-pose") { s.env = { { "RAYLIBGAME_FRAMES", "1" } }; OrbitClosure(s); s.tags = { "pose", "local" }; }
SCENARIO("rocket/orbit-invariance") { I = IState{}; OrbitInvariance(s); InvarianceCases(s); }
SCENARIO("rocket/orbit-invariance-pose") { s.env = { { "RAYLIBGAME_FRAMES", "1" } }; I = IState{}; OrbitInvariance(s); InvarianceCases(s); s.tags = { "pose", "local" }; }
SCENARIO("rocket/soi-trip") { SoiTrip(s); }
SCENARIO("rocket/soi-trip-pose") { s.env = { { "RAYLIBGAME_FRAMES", "1" } }; SoiTrip(s); s.tags = { "pose", "local" }; }
SCENARIO("rocket/dock-warp") { D = DState{}; DockWarp(s); }
SCENARIO("rocket/station-hold") { StationHold(s); }
SCENARIO("rocket/rdv-capture") { RdvCapture(s); }
SCENARIO("rocket/station-hold-pose") { s.env = { { "RAYLIBGAME_FRAMES", "1" } }; StationHold(s); s.tags = { "pose", "local" }; }
