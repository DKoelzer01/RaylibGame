#include "rocket.h"
#include "contraption.h" // (#3839)
#include "uipalette.h"
#include "colourcues.h"
#include "netid.h"
#include "playerinput.h"
// The input of the current Rocket_Update (#312): its flight step and camera read it.
static const PlayerInput* gRocketIn = &PlayerInput::None();
#include "survival.h"
#include "station.h"
#include "dockaid.h"
#include "buildtool.h"
#include "gameui.h"
#include "inventory.h"
#include "audio.h"
#include "spacesounds.h"
#include "player.h"
#include "plots.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include "ring.h"
#include "factory.h"
#include "settlementfood.h" // (#3780) hand marks move with a plot
#include "frames.h"
#include "researchgate.h"
#include "deltav.h"
#include "manoeuvre.h"
#include "subtitles.h"

#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstring>
#include "particles.h"
#include <map>
#include <vector>
#include <sstream>
#include <fstream>

namespace {
    // #1857 M7: one launch per step, avoid double Launch on Ascent autopilot
    bool LaunchWanted(float throttle, bool ready, float thrust, float mass, float surfaceGravity, bool ascentAutopilot) {
        return ready && (ascentAutopilot || (throttle > 0.0f && throttle * thrust > mass * surfaceGravity));
    }
    // #5567: Circularize cutoff periapsis. Never below orbit altitude, so a 45 km
    // target (45 - 6 = 39 km) cannot switch off under the 40 km orbit line.
    // The 500 m margin is a guess, not a measured value.
    double CircularizeCutoff(double autoTarget) {
        return std::max(autoTarget - 6000.0, kRocketOrbitAltitude + 500.0);
    }
    constexpr double kG0 = 9.80665;
    constexpr double kAirScaleHeight = 4000.0, kAirDensity = 1.2, kAirTop = 35000.0; // the air top; "in orbit" is kRocketOrbitAltitude (40 km, rocket.h, #3693)
    constexpr double kSoundingRocketAltitude = 20000.0; // m above the dominant body: tiers.txt tier 7 'find sounding_rocket' (#4312)
    constexpr double kMaxStep = 1.0 / 120.0;
    constexpr float kTurnAccel = 1.2f, kTurnRate = 0.7f;   // rad/s^2, rad/s (per guidance computer, capped)

    struct PartStat { float mass = 0, thrust = 0, isp = 0, fuel = 0; };
    std::map<std::string, PartStat> partStats;
    std::map<std::string, float> materialMass;  // kg per cell
    float fuelPerItem = 100.0f;
    bool loaded = false;

    // Flight state.
    RocketState state = RocketState::None;
    uint64_t padBody = 0;        // OnPad: the body and plot
    uint32_t padPlot = 0;
    uint64_t vehicleId = 0;      // Flying: the vehicle body (it carries the plot)
    // Render interpolation (#315): the centre of mass relative to the dominant body and the attitude after the last two
    // simulation steps; Rocket_View draws the vehicle and places the camera between them by SimAlpha.
    DVec3 prevRel{}, curRel{};
    Quaternion prevRot = { 0, 0, 0, 1 }, curRot = { 0, 0, 0, 1 };
    uint64_t interpBody = 0;
    bool interpValid = false;
    DVec3 com{};                 // world, centre of mass
    Vector3 vel{};               // world, m/s
    Quaternion rot = { 0, 0, 0, 1 }; // plot-local -> world
    Vector3 angVel{};            // world, rad/s
    // (Plan 11 F5, #1457) With RAYLIBGAME_FRAMES=1 the flight state lives in a body frame (Fixed below the altitude line,
    // Centred above, switching at SOIs) in doubles; com and vel above are its global image, written after each step.
    // Anything else that writes com or vel (launch, a bounce, a load, a test) is picked up: the frame state is re-seeded
    // when they differ from what the step last wrote.
    FramePos rf;
    bool rfValid = false;
    DVec3 rfCom{}; Vector3 rfVel{}; // com and vel as the frame step last wrote them
    Vector3 comLocal{};          // plot space (m), centre of mass
    float throttle = 0.0f;
    // Time warp (coasting above the air only) and heating (re-entry and fast flight in thick air).
    int warpLevel = 0;
    const float kWarps[] = { 1, 2, 5, 10, 25, 50, 100 };
    float temperature = 20.0f, maxTemperature = 20.0f;  // the leading face, degrees C
    double overheat = 0.0;                               // s the leading part has been past its limit
    float leadLimit = 900.0f;                           // degrees C the leading part survives (HUD colour, #4024)
    bool mapView = false;
    double plannedDvPrograde = 0.0; // (#1279) manoeuvre planner: m/s along the velocity, + prograde; UI state, not saved
    uint64_t plannedTarget = 0; // (#1279) Planetoid id of the transfer target, 0 = none; UI state, not saved
    std::map<std::string, float> heatLimit;             // item -> degrees C it survives
    double flightTime = 0.0;
    double peakAltitude = 0.0;   // (#4312) the flight's peak altitude over the dominant body, m
    bool soundingMarked = false; // (#4312) 'find sounding_rocket' already latched this flight
    RocketAutopilot autopilot = RocketAutopilot::Off;
    double autoTarget = 45000.0;
    int landings = 0, damage = 0;
    float lastTouchdown = 0.0f;
    float camYaw = 0.6f, camPitch = 0.25f;
    // On-foot aim.
    uint64_t aimBody = 0;
    uint32_t aimPlot = 0;
    bool aimCockpit = false;

    void Load() {
        if (loaded) return;
        loaded = true;
        std::ifstream in("resources/data/ship_parts.txt");
        std::string line;
        while (std::getline(in, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::stringstream ss(line);
            std::string first;
            ss >> first;
            if (first == "material") { std::string m; float kg; if (ss >> m >> kg) materialMass[m] = kg; continue; }
            if (first == "fuel") { std::string id; float kg; if (ss >> id >> kg) fuelPerItem = kg; continue; }
            if (first == "heat") { std::string id; float c; if (ss >> id >> c) heatLimit[id] = c; continue; }
            std::vector<std::string> cols;
            size_t start = 0, bar;
            while ((bar = line.find('|', start)) != std::string::npos) { cols.push_back(line.substr(start, bar - start)); start = bar + 1; }
            cols.push_back(line.substr(start));
            if (cols.size() < 5) continue;
            for (auto& c : cols) { const size_t a = c.find_first_not_of(" \t"), b = c.find_last_not_of(" \t\r"); c = a == std::string::npos ? "" : c.substr(a, b - a + 1); }
            PartStat s;
            s.mass = (float)atof(cols[1].c_str());
            s.thrust = (float)atof(cols[2].c_str()) * 1000.0f;
            s.isp = (float)atof(cols[3].c_str());
            s.fuel = (float)atof(cols[4].c_str());
            partStats[cols[0]] = s;
        }
    }

    Planetoid* PadBody() { return Planetoid::find(padBody); }
    Plot* PadPlot() { Planetoid* b = PadBody(); return b && b->plots ? b->plots->byId(padPlot) : nullptr; }
    Planetoid* Vehicle() { return Planetoid::find(vehicleId); }
    Plot* VehiclePlot() { Planetoid* v = Vehicle(); return v && v->plots && !v->plots->plots.empty() ? v->plots->plots[0].get() : nullptr; }
    Plot* CurrentPlot() { return state == RocketState::Flying ? VehiclePlot() : state == RocketState::OnPad ? PadPlot() : nullptr; }

    // Gravity at a point from the bodies (not the rocket).
    Vector3 Gravity(Scene& world, const DVec3& p) { return GravityAt(world, (p - world.renderOrigin).toFloat()); }

    // The body whose pull dominates here (orbits are measured against it).
    Planetoid* Dominant(Scene& world, const DVec3& p) {
        Planetoid* best = nullptr;
        double bestG = -1.0;
        for (auto& obj : world.objects) {
            auto* b = dynamic_cast<Planetoid*>(obj.get());
            if (!b || b->vehicle || b->flat) continue;
            const double d = (p - b->worldPos).length();
            const double R = b->gravityRadius > 0.0f ? b->gravityRadius : b->radius * b->scale;
            const double g = b->surfaceGravity * R * R / std::max(d * d, R * R);
            if (g > bestG) { bestG = g; best = b; }
        }
        return best;
    }
    double Mu(const Planetoid& b) { const double R = b.gravityRadius > 0.0f ? b.gravityRadius : b.radius * b.scale; return b.surfaceGravity * R * R; }

    // (Plan 11 F5, #1457) Directions between the global axes and a frame's: Centred keeps the global axes, Fixed turns
    // with its body (the pose's R maps body-local into global).
    DVec3 DirToFrame(const BodyPose& p, FrameKind k, const DVec3& g) {
        if (k == FrameKind::Centred) return g;
        return DVec3(p.R[0][0] * g.x + p.R[1][0] * g.y + p.R[2][0] * g.z,
                     p.R[0][1] * g.x + p.R[1][1] * g.y + p.R[2][1] * g.z,
                     p.R[0][2] * g.x + p.R[1][2] * g.y + p.R[2][2] * g.z);
    }
    DVec3 DirToGlobal(const BodyPose& p, FrameKind k, const DVec3& d) {
        if (k == FrameKind::Centred) return d;
        return DVec3(p.R[0][0] * d.x + p.R[0][1] * d.y + p.R[0][2] * d.z,
                     p.R[1][0] * d.x + p.R[1][1] * d.y + p.R[1][2] * d.z,
                     p.R[2][0] * d.x + p.R[2][1] * d.y + p.R[2][2] * d.z);
    }
    DVec3 Cross(const DVec3& a, const DVec3& b) { return DVec3(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x); }

    // Orbit about a body: apoapsis / periapsis radii from the state (ap < 0: hyperbolic).
    void OrbitRV(double mu, const DVec3& r, const DVec3& vv, double& ra, double& rp) { // r, v relative to the body (non-rotating)
        const double rl = r.length(), v2 = vv.x * vv.x + vv.y * vv.y + vv.z * vv.z;
        const double energy = 0.5 * v2 - mu / rl;
        const DVec3 h(r.y * vv.z - r.z * vv.y, r.z * vv.x - r.x * vv.z, r.x * vv.y - r.y * vv.x);
        const double h2 = h.x * h.x + h.y * h.y + h.z * h.z;
        const double e = sqrt(std::max(0.0, 1.0 + 2.0 * energy * h2 / (mu * mu)));
        if (energy >= 0.0) { ra = -1.0; rp = h2 / (mu * (1.0 + e)); return; }
        const double a = -mu / (2.0 * energy);
        ra = a * (1.0 + e);
        rp = a * (1.0 - e);
    }
    void Orbit(const Planetoid& b, const DVec3& p, Vector3 v, double& ra, double& rp) {
        OrbitRV(Mu(b), p - b.worldPos, DVec3(Vector3Subtract(v, b.linearVelocity)), ra, rp);
    }

    // (Plan 11 F5, #1457) The body the flying rocket belongs to: its frame's body on the frame path (the SOI rule), else the
    // strongest pull as before. Its orbit about that body: from the Centred state on the frame path (exact, double), else
    // from the global state.
    bool Framed() { return Frames_On() && rfValid && state == RocketState::Flying; }
    Planetoid* FlightBody(Scene& world) {
        if (Framed()) if (Planetoid* b = Planetoid::findNet(rf.frame.body)) return b;
        return Dominant(world, com);
    }
    void FlightOrbit(const Planetoid& b, double& ra, double& rp) {
        FramePos c;
        if (Framed() && rf.frame.body == b.netId && Frames_Convert(rf, FrameRef{ b.netId, FrameKind::Centred }, c)) {
            OrbitRV(Mu(b), c.pos, c.vel, ra, rp);
            return;
        }
        Orbit(b, com, vel, ra, rp);
    }

    // Euler angles (degrees, MatrixRotateXYZ's convention) of a rotation with local axes ex, ey, ez.
    Vector3 EulerFromBasis(Vector3 ex, Vector3 ey, Vector3 ez) {
        const float r00 = ex.x, r01 = ey.x, r02 = ez.x, r12 = ez.y, r22 = ez.z;
        const float ay = -asinf(std::clamp(r02, -1.0f, 1.0f));
        const float az = atan2f(r01, r00), ax = atan2f(r12, r22);
        return { -ax * RAD2DEG, -ay * RAD2DEG, -az * RAD2DEG };
    }

    // Plot cell centre in plot space (metres).
    Vector3 CellCentre(Int3 c) { return { (c.x + 0.5f) * kCellSize, (c.y + 0.5f) * kCellSize, (c.z + 0.5f) * kCellSize }; }

    Vector3 Up() { return Vector3RotateByQuaternion({ 0, 1, 0 }, rot); }
    // A plot-space point in world space while flying.
    DVec3 ToWorld(Vector3 plotPos) { return com + DVec3(Vector3RotateByQuaternion(Vector3Subtract(plotPos, comLocal), rot)); }

    // The vehicle body follows the rocket: its origin is plot (0,0,0), its rotation `rot`.
    void SyncVehicle(Scene& world) {
        Planetoid* v = Vehicle();
        if (!v) return;
        v->worldPos = com - DVec3(Vector3RotateByQuaternion(comLocal, rot));
        const Vector3 ex = Vector3RotateByQuaternion({ 1, 0, 0 }, rot), ey = Vector3RotateByQuaternion({ 0, 1, 0 }, rot), ez = Vector3RotateByQuaternion({ 0, 0, 1 }, rot);
        v->rotation = EulerFromBasis(ex, ey, ez);
        v->linearVelocity = vel;
        world.syncRenderPositions();
    }

    float RocketMass(const RocketStats& s, float fuel) { return s.dryMass + fuel; }

    void ScaleStageFuel(std::vector<StageSpec>& stages, float loadedFuel, float tankCapacity) {
        // SplitStages reports each tank's capacity; the plot's fuel is ONE shared pool, not per-tank.
        // Share each stage's capacity so the stage fuels add up to what is actually loaded.
        const float share = tankCapacity > 0.0f ? loadedFuel / tankCapacity : 0.0f;
        for (StageSpec& stage : stages) stage.fuel *= share;
    }

    // Pad: the plot's cockpit centre in world space.
    bool CockpitCentre(const Planetoid& body, const Plot& plot, DVec3& out) {
        for (const Part& p : plot.parts)
            if (p.type == PartType::Cockpit) {
                const Vector3 c = { (p.origin.x + 1.0f) * kCellSize, (p.origin.y + 1.0f) * kCellSize, (p.origin.z + 1.0f) * kCellSize };
                out = body.toWorldD(DVec3(plot.toBody(c)));
                return true;
            }
        return false;
    }

    // Bottom contact points (plot space): the lower corners of cells with nothing below them.
    void BottomPoints(const Plot& plot, std::vector<Vector3>& out) {
        out.clear();
        for (const auto& kv : plot.cells) {
            const Int3 c = kv.first;
            if (plot.cells.count({ c.x, c.y - 1, c.z })) continue;
            for (int k = 0; k < 4; ++k)
                out.push_back({ (c.x + 0.15f + 0.7f * (k & 1)) * kCellSize, c.y * kCellSize, (c.z + 0.15f + 0.7f * (k >> 1)) * kCellSize });
        }
    }

    // The ground body nearest a world point (not the rocket).
    Planetoid* GroundBody(Scene& world, const DVec3& p) { return NearestPlanetoid(world, (p - world.renderOrigin).toFloat()); }

    // #3503: Land's scan: solid ground or the sea surface; 0.0f = nothing in range (float).
    float ScanGroundAt(const Planetoid& body, Vector3 o, Vector3 up, float seaR) {
        for (float s = 30.0f; s > -60.0f; s -= 0.1f) {
            const Vector3 q = Vector3Add(o, Vector3Scale(up, s));
            if (body.densityAt(q) >= ISO_LEVEL || (seaR > 0.0f && Vector3Length(q) < seaR)) return s;
        }
        return 0.0f;
    }

    // Turn the vehicle plot back into a plot on `body`, upright on its grid, standing on the ground.
    void Land(Scene& world, Planetoid& body) {
        Planetoid* veh = Vehicle();
        Plot* plotPtr = VehiclePlot();
        if (!veh || !plotPtr) return;
        int ymin = 1 << 30;
        for (const auto& kv : plotPtr->cells) ymin = std::min(ymin, kv.first.y);
        // Plot frame on the body at the rocket's origin projected down to the ground.
        const DVec3 originW = veh->worldPos;
        const DVec3 originL = body.toLocalD(originW);
        const Vector3 up = Vector3Normalize(originL.toFloat());
        const Vector3 o = originL.toFloat();
        // #3503: the sea surface counts as ground too.
        const float seaR = body.field ? body.field->seaLevelRadius() : 0.0f;
        float groundAt = ScanGroundAt(body, o, up, seaR);
        const Vector3 base = Vector3Add(o, Vector3Scale(up, groundAt + 0.05f - ymin * kCellSize));
        std::unique_ptr<Plot> plot = veh->plots->release(plotPtr);
        plot->origin = DVec3(base);
        plot->up = up;
        plot->east = Vector3CrossProduct({ 0, 1, 0 }, up);
        if (Vector3Length(plot->east) < 0.1f) plot->east = { 1, 0, 0 };
        plot->east = Vector3Normalize(plot->east);
        plot->north = Vector3CrossProduct(plot->up, plot->east);
        if (!body.plots) body.plots = std::make_unique<PlotSet>();
        const uint32_t fromPlot = plot->id;
        Plot* placed = body.plots->adopt(std::move(plot));
        Factory::MovePlot(veh->id, fromPlot, body.id, placed->id); // its machines (a cargo chest) come along
        SettlementFood_MovePlot(veh->netId, fromPlot, body.netId, placed->id); // (#3780)
        for (const Part& p : placed->parts)
            if (p.type != PartType::Count && !placed->cells.count({ p.origin.x, p.origin.y - 1, p.origin.z })) BuildTool_LayFoundation(body, *placed, p);
        padBody = body.id;
        padPlot = placed->id;
        // The vehicle body goes.
        for (auto it = world.objects.begin(); it != world.objects.end(); ++it)
            if (it->get() == veh) { world.objects.erase(it); break; }
        vehicleId = 0;
        state = RocketState::OnPad;
        throttle = 0.0f;
        autopilot = RocketAutopilot::Off;
        angVel = { 0, 0, 0 };
        ++landings;
        QuestBook_Count("rocket_landed");
    }

    bool LaunchPadBelow(const Planetoid& body, const Plot& rocket) {
        if (!body.plots) return false;
        for (const std::unique_ptr<Plot>& p : body.plots->plots) {
            for (const auto& kv : p->cells) {
                if (p->parts[kv.second.part].type != PartType::LaunchPad) continue;
                const Vector3 d = Vector3Subtract(p->toBody(CellCentre(kv.first)), rocket.origin.toFloat());
                const float h = Vector3DotProduct(d, rocket.up);
                if (h > 1.0f) continue;
                if (Vector3Length(Vector3Subtract(d, Vector3Scale(rocket.up, h))) <= 4.0f) return true;
            }
        }
        return false;
    }

    // Lift off: the pad plot becomes the vehicle's.
    bool Launch(Scene& world) {
        Planetoid* body = PadBody();
        Plot* plotPtr = PadPlot();
        if (!body || !plotPtr) return false;
        if (!Contraption_ReleasePlot(body->netId, plotPtr->id)) { // (#3839) the load would be left behind
            GameUI_Toast("A drive here is extended or moving: let it come back first");
            throttle = 0.0f;
            autopilot = RocketAutopilot::Off;
            return false;
        }
        QuestBook_Count("launch");
        const bool fromPad = LaunchPadBelow(*body, *plotPtr);
        // Frame and mass.
        const Vector3 eW = body->dirToWorld(plotPtr->east), uW = body->dirToWorld(plotPtr->up), nW = body->dirToWorld(plotPtr->north);
        const DVec3 originW = body->toWorldD(plotPtr->origin);
        // Rotation: plot local x -> east, y -> up, z -> north (the plot frame is left-handed: z = -north).
        const Matrix m = { eW.x, uW.x, -nW.x, 0, eW.y, uW.y, -nW.y, 0, eW.z, uW.z, -nW.z, 0, 0, 0, 0, 1 };
        rot = QuaternionNormalize(QuaternionFromMatrix(m));
        // Centre of mass in plot space (the vehicle plot keeps cell coordinates; its axes become x, y, -z).
        double mx = 0, my = 0, mz = 0, mt = 0;
        for (const auto& kv : plotPtr->cells) {
            const Part& p = plotPtr->parts[kv.second.part];
            const char* item = PartItem(p);
            float kg = materialMass.count(item) ? materialMass[item] : 100.0f;
            if (IsRocketPart(p.type) && partStats.count(item)) kg = partStats[item].mass / 8.0f * (p.type == PartType::Guidance || p.type == PartType::LandingLeg ? 8.0f : 1.0f);
            const Vector3 c = CellCentre(kv.first);
            mx += c.x * kg; my += c.y * kg; mz += -c.z * kg; mt += kg;
        }
        comLocal = mt > 0 ? Vector3{ (float)(mx / mt), (float)(my / mt), (float)(mz / mt) } : Vector3{ 0, 0, 0 };
        // The vehicle body takes the plot (origin 0, axes x, y, -z).
        float extent = 2.0f;
        for (const auto& kv : plotPtr->cells) extent = std::max(extent, Vector3Length(CellCentre(kv.first)) + 1.0f);
        auto veh = std::make_unique<Planetoid>("rocket", originW, std::make_shared<EmptyField>(extent), extent);
        veh->netId = NetId_Allocate(NetKind::Vehicle); // stable, saved (#317)
        veh->parent = &world.rootObject;
        veh->plots = std::make_unique<PlotSet>();
        std::unique_ptr<Plot> plot = body->plots->release(plotPtr);
        plot->origin = DVec3(0, 0, 0);
        plot->east = { 1, 0, 0 };
        plot->up = { 0, 1, 0 };
        plot->north = { 0, 0, -1 };
        const uint32_t fromPlot = plot->id;
        const uint32_t toPlot = veh->plots->adopt(std::move(plot))->id;
        Factory::MovePlot(body->id, fromPlot, veh->id, toPlot); // its machines fly along
        SettlementFood_MovePlot(body->netId, fromPlot, veh->netId, toPlot); // (#3780)
        vehicleId = veh->id;
        com = originW + DVec3(Vector3RotateByQuaternion(comLocal, rot));
        vel = body->surfaceVelocity((com - world.renderOrigin).toFloat());
        angVel = { 0, 0, 0 };
        flightTime = 0.0;
        peakAltitude = 0.0;
        soundingMarked = false;
        world.objects.push_back(std::move(veh));
        state = RocketState::Flying;
        SyncVehicle(world);
        if (Station_Is(*body) && Audio_V2()) SpaceSound_Play(SpaceCue::Dock, 1.2f); // undocking: the latches let go (old engine: the launch effect)
        else SpaceSound_Play(SpaceCue::Launch);
        if (fromPad) ResearchGate_MarkBuild("rocket_on_pad"); // (#4312) lifted from a pad plot
        return true;
    }

    // Steering toward a direction (world), as the guidance computer would.
    void SteerToward(Vector3 d, int guidance, float h) {
        if (guidance <= 0) return;
        const Vector3 u = Up();
        const Vector3 axis = Vector3CrossProduct(u, d);
        const float s = Vector3Length(axis), c = Vector3DotProduct(u, d);
        const float ang = atan2f(s, c);
        const float rate = kTurnRate * std::min(2, guidance);
        const Vector3 want = s > 1e-5f ? Vector3Scale(axis, std::min(2.0f * ang, rate) / s) : Vector3{ 0, 0, 0 };
        Vector3 dw = Vector3Subtract(want, angVel);
        const float dl = Vector3Length(dw), maxDw = kTurnAccel * std::min(2, guidance) * h;
        if (dl > maxDw) dw = Vector3Scale(dw, maxDw / dl);
        angVel = Vector3Add(angVel, dw);
    }

    struct Autopilot { Vector3 dir; float throttle; bool steer; };

    Autopilot RunAutopilot(Scene& world, const RocketStats& st, float fuel, float h) {
        (void)h;
        Autopilot a{ Up(), throttle, false };
        Planetoid* b = FlightBody(world);
        if (!b) return a;
        const DVec3 r = com - b->worldPos;
        const double rl = r.length();
        const Vector3 up = Vector3Normalize(r.toFloat());
        const Vector3 vin = Vector3Subtract(vel, b->linearVelocity);
        double ra, rp;
        FlightOrbit(*b, ra, rp);
        const double R = b->radius * b->scale;
        const double alt = rl - R;
        const Vector3 g = Gravity(world, com);
        const float gm = Vector3Length(g);
        const float mass = RocketMass(st, fuel);
        const float amax = st.thrust / std::max(mass, 1.0f);
        switch (autopilot) {
        case RocketAutopilot::Ascent: {
            // Gravity turn toward the direction the surface moves (east), then along the velocity.
            Vector3 east = Vector3Subtract(b->surfaceVelocity((com - world.renderOrigin).toFloat()), b->linearVelocity);
            east = Vector3Subtract(east, Vector3Scale(up, Vector3DotProduct(east, up)));
            if (Vector3Length(east) < 1e-3f) east = Vector3CrossProduct({ 0, 1, 0 }, up);
            east = Vector3Normalize(east);
            const float pitch = (float)std::clamp(sqrt(std::max(0.0, alt - 200.0) / 30000.0), 0.0, 1.0) * 1.35f; // rad from vertical
            a.dir = Vector3Normalize(Vector3Add(Vector3Scale(up, cosf(pitch)), Vector3Scale(east, sinf(pitch))));
            a.steer = true;
            a.throttle = ra > 0 && ra - R >= autoTarget ? 0.0f : 1.0f;
            if (a.throttle == 0.0f && alt > 0.6 * autoTarget) autopilot = RocketAutopilot::Circularize;
            break;
        }
        case RocketAutopilot::Circularize: {
            Vector3 pro = Vector3Subtract(vin, Vector3Scale(up, Vector3DotProduct(vin, up)));
            pro = Vector3Normalize(pro);
            a.dir = pro;
            a.steer = true;
            const float vv = Vector3DotProduct(vin, up);
            const bool nearAp = vv < 25.0f;                       // close to apoapsis (climbing slowly or falling)
            const double cutoff = CircularizeCutoff(autoTarget);
            a.throttle = (nearAp && Vector3DotProduct(Up(), pro) > 0.95f && rp - R < cutoff) ? 1.0f : 0.0f;
            if (rp - R >= cutoff) { a.throttle = 0.0f; autopilot = RocketAutopilot::Off; }
            break;
        }
        case RocketAutopilot::Deorbit: {
            a.dir = Vector3Normalize(Vector3Negate(vin));
            a.steer = true;
            a.throttle = Vector3DotProduct(Up(), a.dir) > 0.95f ? 1.0f : 0.0f;
            if (rp - R < -15000.0) { a.throttle = 0.0f; autopilot = RocketAutopilot::Land; }
            break;
        }
        case RocketAutopilot::Land: {
            const Vector3 vrel = Vector3Subtract(vel, b->surfaceVelocity((com - world.renderOrigin).toFloat()));
            const float vv = Vector3DotProduct(vrel, up);
            const Vector3 vh = Vector3Subtract(vrel, Vector3Scale(up, vv));
            double ground = alt;
            if (auto* pf = dynamic_cast<const PlanetField*>(b->field.get())) ground = alt - std::max(0.0f, pf->elevation(Vector3Normalize(b->dirToLocal(up))));
            else ground = alt - 0.72 * R; // asteroids: their mean surface
            ground -= Vector3Length(comLocal) + 1.0;   // the bottom of the rocket
            const float margin = std::max(0.3f, amax - gm);
            // Target descent speed: a braking curve using 30% of the spare thrust, then a slow final 30 m.
            float vt = -(float)std::min(400.0, 1.5 + sqrt(2.0 * 0.3 * margin * std::max(0.0, ground - 8.0)));
            if (ground < 30.0) vt = std::max(vt, -(float)(1.2 + ground * 0.12));
            Vector3 ades = Vector3Add(Vector3Scale(up, gm + 2.5f * (vt - vv)), Vector3Scale(vh, -0.5f));
            if (Vector3DotProduct(ades, up) < 0.0f) ades = Vector3Subtract(ades, Vector3Scale(up, Vector3DotProduct(ades, up)));
            const float need = Vector3Length(ades);
            a.dir = need > 0.05f ? Vector3Scale(ades, 1.0f / need) : up;
            if (Vector3Length(vrel) > 30.0f && Vector3DotProduct(ades, up) < gm * 0.5f) a.dir = Vector3Normalize(Vector3Negate(vrel)); // coasting: point retrograde
            a.steer = true;
            const float align = Vector3DotProduct(Up(), a.dir);
            a.throttle = align > 0.8f ? std::clamp(need / std::max(amax, 0.01f), 0.0f, 1.0f) : 0.0f;
            // High up, let the air do the braking (it is free; burning off the sideways speed there cost
            // most of the fuel): coast retrograde unless already falling too fast to stop lower down.
            const bool airless = !(dynamic_cast<const PlanetField*>(b->field.get()) && !dynamic_cast<const PlanetField*>(b->field.get())->moon);
            if (!airless && ground > 12000.0 && vv > vt * 0.8f) { a.throttle = 0.0f; a.dir = Vector3Length(vrel) > 1.0f ? Vector3Normalize(Vector3Negate(vrel)) : up; }
            break;
        }
        default: break;
        }
        return a;
    }

    // Hard landings damage the legs (a crash: the legs and engines too). Parts stop working rather
    // than fall off; a repair kit or a hangar mends them.
    void Damage(Plot& plot, bool engines) {
        for (size_t i = 0; i < plot.parts.size(); ++i) {
            const PartType t = plot.parts[i].type;
            if (t == PartType::LandingLeg) { Rocket_DamagePart(plot, (int)i, engines ? 1.0f : 0.6f); ++damage; }
            else if (engines && t == PartType::RocketEngine) { Rocket_DamagePart(plot, (int)i, 0.7f); ++damage; }
        }
    }

    // (#4024) A flight event reads by caption; captions are not drawn over an open window, so a toast too.
    void Report(const char* caption, const char* toast = nullptr) {
        Subtitles_Event(caption, true, nullptr, Audio_GetListener());
        if (GameUI_InventoryOpen()) GameUI_Toast(toast ? toast : caption);
    }

    // The part on the leading face (furthest along the airflow) burns away if it stays past its heat
    // limit; heat shield tiles (and the rocket parts' own alloys) survive a re-entry, wood does not.
    void Heat(Plot& plot, Vector3 into, float h) {
        const Vector3 dirLocal = Vector3RotateByQuaternion(into, QuaternionInvert(rot)); // the airflow in the rocket's frame
        int lead = -1;
        float best = -1e30f;
        for (const auto& kv : plot.cells) {
            const Vector3 c = CellCentre(kv.first);
            const Vector3 p = Vector3Subtract({ c.x, c.y, -c.z }, comLocal);
            const float d = Vector3DotProduct(p, dirLocal);
            if (d > best) { best = d; lead = kv.second.part; }
        }
        if (lead < 0) return;
        const char* item = PartItem(plot.parts[lead]);
        const float limit = heatLimit.count(item) ? heatLimit[item] : 900.0f;
        leadLimit = limit;
        if (temperature > limit) overheat += h; else overheat = std::max(0.0, overheat - h);
        if (overheat > 1.5) { // the leading part scorches: damaged, not destroyed (the cockpit at most to 90%)
            const bool cockpit = plot.parts[lead].type == PartType::Cockpit;
            const float before = plot.damage.count(lead) ? plot.damage[lead] : 0.0f;
            Rocket_DamagePart(plot, lead, 0.25f);
            if (cockpit) plot.damage[lead] = std::min(plot.damage[lead], 0.9f);
            if (plot.damage[lead] > before) {
                Report(TextFormat("The %s is overheating", PartName(plot.parts[lead].type)), // (#4024) the numbers: the HUD's temperature
                       TextFormat("The %s is overheating: %.0f%% damaged (%.0f C, it takes %.0f C)", PartName(plot.parts[lead].type), plot.damage[lead] * 100.0f, temperature, limit));
                SpaceSound_Play(SpaceCue::Overheat); // (#4024) the overheat carries by sound too
                ++damage;
            }
            overheat = 0.0;
        }
    }

    // Engine plumes (particles.h): flame and, in the air, a trail of smoke from each working engine,
    // thrown back along the rocket's axis at the rocket's speed over the ground below. ~60 puffs a
    // second per engine at full throttle, at most a few per frame in time warp.
    void Exhaust(Scene& world, Plot& plot, float h) {
        static float pending = 0.0f;
        pending = std::min(pending + h * 60.0f * std::max(throttle, 0.2f), 4.0f);
        if (pending < 1.0f) return;
        const int bursts = (int)pending;
        pending -= (float)bursts;
        Planetoid* v = Vehicle();
        Planetoid* ground = FlightBody(world);
        if (!v || !ground) return;
        const auto* pf = dynamic_cast<const PlanetField*>(ground->field.get());
        const double alt = (com - ground->worldPos).length() - ground->radius * ground->scale;
        const bool air = pf && !pf->moon && alt < kAirTop;
        const Vector3 down = Vector3Negate(Up());
        const Vector3 groundVel = Vector3Subtract(vel, ground->surfaceVelocity((com - world.renderOrigin).toFloat()));
        for (size_t i = 0; i < plot.parts.size(); ++i) {
            const Part& part = plot.parts[i];
            if (part.type != PartType::RocketEngine) continue;
            auto dmg = plot.damage.find((int)i);
            if (dmg != plot.damage.end() && dmg->second >= 1.0f) continue;
            const Vector3 nozzle = plot.toBody({ (part.origin.x + 1) * kCellSize, part.origin.y * kCellSize - 0.2f, (part.origin.z + 1) * kCellSize });
            const DVec3 at = v->toWorldD(DVec3(nozzle));
            for (int b = 0; b < bursts; ++b) {
                ParticleBurst fire;
                fire.kind = ParticleKind::Fire; fire.color = { 255, 140, 40, 255 };
                fire.count = 3; fire.size = 0.9f; fire.life = 0.35f; fire.speed = 28.0f * std::max(throttle, 0.3f); fire.spread = 0.08f;
                Particles_EmitWorld(*ground, at, fire, down, groundVel);
                if (air) {
                    ParticleBurst smoke;
                    smoke.kind = ParticleKind::Smoke; smoke.color = { 205, 200, 195, 255 };
                    smoke.count = 1; smoke.size = 1.6f; smoke.life = 5.0f; smoke.speed = 12.0f; smoke.spread = 0.25f;
                    Particles_EmitWorld(*ground, at, smoke, down, Vector3Scale(groundVel, 0.6f));
                }
            }
        }
    }

    void FlightStep(Scene& world, float h, bool input, bool stepEnd = true) {
        Plot* plot = VehiclePlot();
        if (!plot) { state = RocketState::None; return; }
        const RocketStats st = Rocket_Stats(*plot, FlightBody(world));
        // Controls.
        Autopilot ap{ Up(), throttle, false };
        if (autopilot != RocketAutopilot::Off) { ap = RunAutopilot(world, st, plot->fuel, h); throttle = ap.throttle; }
        bool turning = false;
        if (input && autopilot == RocketAutopilot::Off && st.guidance > 0) {
            const Vector3 ax = Vector3RotateByQuaternion({ 1, 0, 0 }, rot), az = Vector3RotateByQuaternion({ 0, 0, 1 }, rot), ay = Up();
            Vector3 cmd = { 0, 0, 0 };
            if (gRocketIn->down(Act::Forward)) cmd = Vector3Add(cmd, ax);
            if (gRocketIn->down(Act::Back)) cmd = Vector3Subtract(cmd, ax);
            if (gRocketIn->down(Act::Left)) cmd = Vector3Add(cmd, az);
            if (gRocketIn->down(Act::Right)) cmd = Vector3Subtract(cmd, az);
            if (gRocketIn->down(Act::RollLeft)) cmd = Vector3Add(cmd, ay);
            if (gRocketIn->down(Act::RollRight)) cmd = Vector3Subtract(cmd, ay);
            if (Vector3Length(cmd) > 0.0f) { angVel = Vector3Add(angVel, Vector3Scale(Vector3Normalize(cmd), kTurnAccel * h)); turning = true; }
        }
        if (ap.steer) SteerToward(ap.dir, st.guidance, h);
        else if (!turning && st.guidance > 0) { // hold attitude
            const float l = Vector3Length(angVel), dec = kTurnAccel * h;
            angVel = l > dec ? Vector3Scale(angVel, 1.0f - dec / l) : Vector3{ 0, 0, 0 };
        }
        // Forces.
        const float mass = RocketMass(st, plot->fuel);
        const float thrust = plot->fuel > 0.0f ? throttle * st.thrust : 0.0f;
        if (thrust > 0.0f) plot->fuel = std::max(0.0f, plot->fuel - thrust / (float)(st.isp * kG0) * h);
        if (thrust > 0.0f) Exhaust(world, *plot, h);
        if (st.leak > 0.0f && plot->fuel > 0.0f) plot->fuel = std::max(0.0f, plot->fuel - st.leak * (float)h); // damaged tanks leak
        bool framed = false;
        if (Frames_On()) { // (Plan 11 F5, #1457) the flight in its body frame, in doubles
            const std::vector<Planetoid*>& bodies = Planetoid::All();
            const bool moved = !rfValid || (com - rfCom).length() > 1e-6 || Vector3Distance(vel, rfVel) > 1e-4f;
            // Launched, bounced, loaded or placed by a test: that state comes from the body pose at the step's END --
            // advanceBodies has already moved the bodies there, and Launch (which Rocket_Undock also calls) builds com/vel
            // from that pose. Converting it against the step's start pose puts it a step of the frame body's motion off
            // (7.5 m entering a station's frame, rocket/station-hold). This step flies the global path; the frame state is
            // seeded after it (below), at the instant the bodies are at.
            if (moved) rfValid = false;
            if (rfValid) {
                const Planetoid* fb = Planetoid::findNet(rf.frame.body);
                const BodyPose pose = Frames_Pose(*fb);
                DVec3 acc = Frames_Acceleration(bodies, rf);
                const double m = std::max(mass, 1.0f);
                acc = acc + DirToFrame(pose, rf.frame.kind, DVec3(Up())) * (thrust / m);
                // The air turns with its body: the wind is the Fixed velocity itself; in Centred (above the line, inside its
                // hysteresis band) it is the velocity less the body's spin at this point.
                const auto* pf = dynamic_cast<const PlanetField*>(fb->field.get());
                const double alt = rf.pos.length() - fb->radius * fb->scale;
                if (pf && !pf->moon && alt < kAirTop) {
                    const double rho = kAirDensity * exp(-std::max(0.0, alt) / kAirScaleHeight);
                    const DVec3 vrel = rf.frame.kind == FrameKind::Fixed ? rf.vel : rf.vel - Cross(pose.omega, rf.pos);
                    const double v = vrel.length();
                    const double area = std::max(1.0, (double)plot->cells.size() * kCellSize * kCellSize * 0.25);
                    acc = acc - vrel * (0.5 * rho * v * 0.8 * area / m);
                    temperature += (float)((7e-6 * sqrt(rho) * v * v * v - 0.2 * (temperature - 20.0)) * h);
                    if (temperature > 20.0f && v > 1.0) Heat(*plot, DirToGlobal(pose, rf.frame.kind, vrel * (1.0 / v)).toFloat(), h);
                } else {
                    temperature += (float)(-0.2 * (temperature - 20.0) * h);
                }
                maxTemperature = std::max(maxTemperature, temperature);
                rf.vel = rf.vel + acc * (double)h; // semi-implicit Euler, as the global path
                rf.pos = rf.pos + rf.vel * (double)h;
                DVec3 vg;
                if (Frames_ToGlobal(rf, com, vg)) vel = vg.toFloat();
                // The line or an SOI crossed: the same state, re-expressed - only after the step's last substep, the one
                // instant where the state and the bodies' poses agree. advanceBodies moves the bodies to the step's end
                // before the rocket's substeps run, so a switch at the step's start (16 m entering Luna's SOI at 5x warp)
                // or after an earlier substep (13 m) converted with a pose from another time (rocket/soi-trip).
                if (stepEnd) {
                    const FrameRef to = Frames_Choose(bodies, com, rf.frame);
                    FramePos n;
                    if (to.body != 0 && to != rf.frame && Frames_Convert(rf, to, n)) rf = n;
                }
                rfCom = com; rfVel = vel;
                framed = true;
            }
        }
        if (!framed) { // the global path (RAYLIBGAME_FRAMES=0)
        const Vector3 g = Gravity(world, com);
        Vector3 force = Vector3Scale(Up(), thrust);
        if (Planetoid* air = Dominant(world, com)) {
            const auto* pf = dynamic_cast<const PlanetField*>(air->field.get());
            const double alt = (com - air->worldPos).length() - air->radius * air->scale;
            if (pf && !pf->moon && alt < kAirTop) {
                const double rho = kAirDensity * exp(-std::max(0.0, alt) / kAirScaleHeight);
                const Vector3 vrel = Vector3Subtract(vel, air->surfaceVelocity((com - world.renderOrigin).toFloat()));
                const float area = std::max(1.0f, (float)plot->cells.size() * kCellSize * kCellSize * 0.25f);
                force = Vector3Add(force, Vector3Scale(vrel, -(float)(0.5 * rho * Vector3Length(vrel) * 0.8 * area)));
                // Heating (Sutton-Graves: flux ~ sqrt(density) v^3), scaled for this world's slow orbits so a
                // steep re-entry glows ~1000 C. The leading face takes it; the parts behind it are shielded.
                const double v = Vector3Length(vrel);
                temperature += (float)((7e-6 * sqrt(rho) * v * v * v - 0.2 * (temperature - 20.0)) * h);
                if (temperature > 20.0f && vrel.x * vrel.x + vrel.y * vrel.y + vrel.z * vrel.z > 1.0f) Heat(*plot, Vector3Normalize(vrel), h);
            } else {
                temperature += (float)(-0.2 * (temperature - 20.0) * h);
            }
        }
        maxTemperature = std::max(maxTemperature, temperature);
        vel = Vector3Add(vel, Vector3Scale(Vector3Add(g, Vector3Scale(force, 1.0f / std::max(mass, 1.0f))), h));
        com = com + DVec3(Vector3Scale(vel, h));
        }
        if (Frames_On() && !framed && stepEnd) { // (F5) the frame state from the global one, both at the step's end
            const std::vector<Planetoid*> bodies = Planetoid::All();
            const FrameRef to = Frames_Choose(bodies, com, FrameRef{});
            rfValid = to.body != 0 && Frames_FromGlobal(com, DVec3(vel), to, rf);
            rfCom = com; rfVel = vel;
        }
        const float w = Vector3Length(angVel);
        if (w > 1e-7f) rot = QuaternionNormalize(QuaternionMultiply(QuaternionFromAxisAngle(Vector3Scale(angVel, 1.0f / w), w * h), rot));
        flightTime += h;
        if (stepEnd) { // (#4312) 'find sounding_rocket': the flight's peak altitude over the dominant body reaches 20 km (tiers.txt tier 7), once per flight
            if (Planetoid* dom = Dominant(world, com)) {
                const double alt = (com - dom->worldPos).length() - dom->radius * dom->scale;
                if (alt > peakAltitude) peakAltitude = alt;
                if (!soundingMarked && peakAltitude >= kSoundingRocketAltitude) {
                    soundingMarked = true;
                    ResearchGate_MarkFind("sounding_rocket");
                }
            }
        }
        // Contacts: the rocket's bottom against the ground body below.
        if (flightTime < 1.0) return;
        static std::vector<Vector3> pts;
        BottomPoints(*plot, pts);
        Planetoid* ground = GroundBody(world, com);
        if (!ground) return;
        bool touching = false;
        // The sea counts as a surface: a rocket coming down over it splashes down and floats (the
        // autopilot aims for sea level there).
        const float sea = ground->field ? ground->field->seaLevelRadius() : 0.0f;
        for (const Vector3& p : pts) {
            const DVec3 wp = ToWorld({ p.x, p.y, -p.z });
            const Vector3 lp = ground->toLocalD(wp).toFloat();
            if (ground->densityAt(lp) >= ISO_LEVEL || (sea > 0.0f && Vector3Length(lp) < sea)) { touching = true; break; }
        }
        if (!touching) return;
        const Vector3 vrel = Vector3Subtract(vel, ground->surfaceVelocity((com - world.renderOrigin).toFloat()));
        const float speed = Vector3Length(vrel);
        const Vector3 gup = Vector3Normalize((com - ground->worldPos).toFloat());
        if (Vector3DotProduct(vrel, gup) > 0.3f) return; // still climbing off the ground (a slow lift-off): not a landing
        const float tilt = acosf(std::clamp(Vector3DotProduct(Up(), gup), -1.0f, 1.0f)) * RAD2DEG;
        const float safe = 4.0f + 1.5f * std::min(4, st.legs);
        lastTouchdown = speed;
        if (tilt < 35.0f || speed < 3.0f) {
            // (#4024) A hard landing and a crash add the impact crunch (lower for a crash), so the three tell apart with subtitles off.
            if (speed > 2.5f * safe) { Damage(*plot, true); Report("Crash landing: legs and engines broken"); SpaceSound_Play(SpaceCue::Impact, 0.7f); }
            else if (speed > safe) { Damage(*plot, false); Report("Hard landing: landing legs broken"); SpaceSound_Play(SpaceCue::Impact); }
            else Report("Touchdown", TextFormat("Touchdown at %.1f m/s", speed));
            SpaceSound_Play(SpaceCue::Land);
            Land(world, *ground);
        } else {
            // Toppling or sideways: bounce off and keep going.
            const float vn = Vector3DotProduct(vrel, gup);
            if (vn < 0.0f) vel = Vector3Subtract(vel, Vector3Scale(gup, vn * 1.3f));
            angVel = Vector3Scale(angVel, 0.5f);
            if (speed > safe) { Damage(*plot, speed > 2.5f * safe); Report("Impact: parts broken"); SpaceSound_Play(SpaceCue::Impact); } // (#4024) the impact carries by a crunch
        }
    }

    // The chase camera (per frame, Rocket_View): around `at` (flying: the drawn centre of mass), or the pad rocket.
    void ApplyCamera(Scene& world, const DVec3& at) {
        Plot* plot = CurrentPlot();
        if (!plot) return;
        DVec3 centre;
        Vector3 U;
        float size = 4.0f;
        for (const auto& kv : plot->cells) size = std::max(size, Vector3Length(CellCentre(kv.first)));
        if (state == RocketState::Flying) {
            centre = at;
            Planetoid* b = Dominant(world, at);
            U = b ? Vector3Normalize((at - b->worldPos).toFloat()) : Up();
        } else {
            Planetoid* body = PadBody();
            if (!body) return;
            Vector3 c = { 0, 0, 0 };
            int n = 0;
            for (const auto& kv : plot->cells) { c = Vector3Add(c, CellCentre(kv.first)); ++n; }
            c = Vector3Scale(c, 1.0f / std::max(1, n));
            centre = body->toWorldD(DVec3(plot->toBody(c)));
            U = body->dirToWorld(plot->up);
        }
        Vector3 F = Vector3CrossProduct(U, { 0, 0, 1 });
        if (Vector3Length(F) < 0.1f) F = Vector3CrossProduct(U, { 1, 0, 0 });
        F = Vector3Normalize(F);
        const Vector3 S = Vector3CrossProduct(U, F);
        const float dist = 3.0f * size + 10.0f;
        const Vector3 off = Vector3Scale(Vector3Add(Vector3Scale(Vector3Add(Vector3Scale(F, cosf(camYaw)), Vector3Scale(S, sinf(camYaw))), cosf(camPitch)), Vector3Scale(U, sinf(camPitch))), dist);
        world.setCameraWorld(centre + DVec3(off), centre);
        world.camera.up = U;
    }
}

Scene* gWorld = nullptr;
void Rocket_Init(Scene* world) { gWorld = world; Load(); }
bool Rocket_Boarded() { return state != RocketState::None; }
float Rocket_EngineLevel() {
    if (state != RocketState::Flying || throttle <= 0.0f) return 0.0f;
    const Plot* p = VehiclePlot();
    return p && p->fuel > 0.0f && Rocket_Stats(*p, nullptr).thrust > 0.0f ? throttle : 0.0f; // dry or broken: silent
}
float Rocket_Warp() { return state == RocketState::Flying ? kWarps[warpLevel] : 1.0f; }
bool Rocket_MapView() { return state != RocketState::None && mapView; }
void Rocket_SetMapView(bool on) { mapView = on; }
void Rocket_SetWarp(int level) { warpLevel = std::clamp(level, 0, (int)(sizeof(kWarps) / sizeof(kWarps[0])) - 1); }
float Rocket_MaxTemperature() { return maxTemperature; }
bool Rocket_AimingCockpit() { return state == RocketState::None && aimCockpit; }

RocketStats Rocket_Stats(const Plot& plot, const Planetoid* body) {
    Load();
    RocketStats s;
    float ispThrust = 0.0f;
    int rocketParts = 0;
    std::vector<StagePart> stageParts;
    for (int pi = 0; pi < (int)plot.parts.size(); ++pi) {
        const Part& p = plot.parts[pi];
        if (p.type == PartType::Count) continue;
        const char* item = PartItem(p);
        if (IsRocketPart(p.type)) {
            const PartStat& ps = partStats[item];
            auto dit = plot.damage.find(pi);
            const float dmg = dit == plot.damage.end() ? 0.0f : std::clamp(dit->second, 0.0f, 1.0f);
            const float health = 1.0f - dmg; // a damaged engine pushes less; a broken one not at all
            s.dryMass += ps.mass;
            s.thrust += ps.thrust * health;
            ispThrust += ps.isp * ps.thrust * health;
            s.fuelCapacity += ps.fuel;
            s.damage += dmg;
            if (dmg > 0.0f) ++s.damagedParts;
            ++rocketParts;
            stageParts.push_back({ (float)p.origin.y, ps.mass, ps.fuel, ps.isp, ps.thrust * health, p.type == PartType::RocketEngine });
            if (p.type == PartType::RocketEngine && dmg < 1.0f) ++s.engines;
            if (p.type == PartType::FuelTank) { ++s.tanks; s.leak += 2.0f * dmg; } // 2 kg/s from a broken tank
            if (p.type == PartType::Cockpit) { ++s.cockpits; ++s.seats; s.airCapacity += 10.0f; }
            if (p.type == PartType::Cabin) { s.seats += 4; s.airCapacity += 30.0f; }
            if (p.type == PartType::Guidance && dmg < 1.0f) ++s.guidance;
            if (p.type == PartType::LandingLeg && dmg < 1.0f) ++s.legs;
        } else {
            std::vector<std::pair<Int3, CellShape>> fp;
            Plot::Footprint(p, fp);
            const float dm = (materialMass.count(item) ? materialMass[item] : 100.0f) * (float)fp.size();
            s.dryMass += dm;
            stageParts.push_back({ (float)p.origin.y, dm });
        }
    }
    s.isp = s.thrust > 0.0f ? ispThrust / s.thrust : 0.0f;
    s.damage = rocketParts > 0 ? s.damage / rocketParts : 0.0f;
    s.fuel = std::min(plot.fuel, s.fuelCapacity);
    const float m0 = s.dryMass + s.fuel;
    float g = 9.81f, needed = 700.0f;
    if (body) {
        const double R = body->radius * body->scale;
        g = body->surfaceGravity;
        const double rOrbit = R * 1.15 + 30000.0;
        needed = (float)(sqrt(Mu(*body) / rOrbit) * 1.25 + 150.0);
    }
    s.twr = m0 > 0.0f ? s.thrust / (m0 * g) : 0.0f;
    s.deltaV = s.dryMass > 0.0f && s.isp > 0.0f ? (float)(s.isp * kG0 * log(m0 / s.dryMass)) : 0.0f;
    s.deltaVNeeded = needed;
    std::vector<StageSpec> stages = SplitStages(stageParts);
    ScaleStageFuel(stages, s.fuel, s.fuelCapacity);
    s.stageDeltaV = StageDeltaVs(stages); // stages do not sum to s.deltaV: each assumes the ones above dropped
    if (s.cockpits == 0) s.missing.push_back("a cockpit");
    if (s.guidance == 0) s.missing.push_back("a guidance computer");
    if (s.engines == 0) s.missing.push_back("a rocket engine");
    if (s.tanks == 0) s.missing.push_back("a fuel tank");
    else if (s.fuel <= 0.0f) s.missing.push_back("fuel (I loads rocket fuel)");
    if (s.engines > 0 && s.twr < 1.2f) s.missing.push_back(TextFormat("thrust-to-weight %.2f (needs 1.2)", s.twr));
    if (s.engines > 0 && s.fuel > 0.0f && s.deltaV < needed) s.missing.push_back(TextFormat("delta-v %.0f of %.0f m/s", s.deltaV, needed));
    s.ready = s.missing.empty();
    return s;
}

int Rocket_LoadFuel(Plot& plot, int items) {
    const RocketStats s = Rocket_Stats(plot, nullptr);
    const int room = (int)((s.fuelCapacity - plot.fuel) / fuelPerItem);
    const int n = std::min({ items, room, inventory.count("rocket_fuel") });
    if (n <= 0 || !inventory.remove("rocket_fuel", n)) return 0;
    plot.fuel += n * fuelPerItem;
    return n;
}

bool Rocket_Board(Scene& world, Planetoid& body, Plot& plot) {
    (void)world;
    if (Rocket_Stats(plot, &body).cockpits == 0) return false;
    padBody = body.id;
    padPlot = plot.id;
    state = RocketState::OnPad;
    throttle = 0.0f;
    autopilot = RocketAutopilot::Off;
    player.flyMode = false;
    SpaceSound_Play(SpaceCue::Board);
    return true;
}

bool Rocket_Exit(Scene& world) {
    if (state != RocketState::OnPad) return false;
    Planetoid* body = PadBody();
    Plot* plot = PadPlot();
    state = RocketState::None;
    if (!body || !plot) return true;
    // Step out beside the rocket, on the ground.
    int xmax = 0;
    for (const auto& kv : plot->cells) xmax = std::max(xmax, kv.first.x);
    const Vector3 beside = plot->toBody({ (xmax + 3.0f) * kCellSize, 1.0f, 0.5f });
    player.spawnOn(world, *body, body->dirToWorld(Vector3Normalize(beside)));
    SpaceSound_Play(SpaceCue::Exit);
    return true;
}

void Rocket_SetThrottle(float t) { throttle = std::clamp(t, 0.0f, 1.0f); }
void Rocket_SetAutopilot(RocketAutopilot mode, double target) { autopilot = mode; autoTarget = target; }

// (#1279) Cycle the transfer target: non-vehicle, non-ring-rock bodies within 10x the dominant body's SOI,
// nearest first; wraps, and restarts at the nearest when the current target is not among them.
void CyclePlannedTarget(Scene& world) {
    DVec3 p = com;
    if (state == RocketState::OnPad) {
        Planetoid* body = PadBody();
        Plot* plot = PadPlot();
        if (body && plot) CockpitCentre(*body, *plot, p);
    }
    Planetoid* b = Dominant(world, p);
    if (!b) { plannedTarget = 0; return; }
    const double soi = b->gravityRadius > 0.0f ? b->gravityRadius : b->radius * b->scale;
    std::vector<Planetoid*> cands;
    for (auto& obj : world.objects) {
        auto* o = dynamic_cast<Planetoid*>(obj.get());
        if (!o || o == b || o->vehicle || o->ringRock >= 0) continue;
        if ((o->worldPos - b->worldPos).length() <= soi * 10.0) cands.push_back(o);
    }
    if (cands.empty()) { plannedTarget = 0; return; }
    std::sort(cands.begin(), cands.end(), [b](const Planetoid* x, const Planetoid* y) {
        return (x->worldPos - b->worldPos).length() < (y->worldPos - b->worldPos).length();
    });
    int idx = -1;
    for (size_t i = 0; i < cands.size(); ++i) if (cands[i]->id == plannedTarget) { idx = (int)i; break; }
    plannedTarget = cands[(idx + 1) % (int)cands.size()]->id;
}

void Rocket_Update(Scene& world, const PlayerInput& in, float dt) {
    gRocketIn = &in; // (the flight step and the camera read it)
    const bool input = in.enabled;
    Load();
    aimCockpit = false;
    aimPlot = 0;
    if (state == RocketState::None) {
        // On foot: look at a rocket plot.
        Planetoid* body = player.nearest;
        if (!body || !body->plots || player.flyMode) return;
        const Vector3 dir = Vector3Normalize(Vector3Subtract(world.camera.target, world.camera.position));
        const DVec3 lo = body->toLocalRenderD(world.camera.position, world.renderOrigin); // (#1277) double into the plots
        const Vector3 ld = body->dirToLocal(dir);
        float best = 7.0f;
        Plot* hit = nullptr;
        int hitPart = -1;
        for (auto& pl : body->plots->plots) {
            Int3 c, f; float d;
            if (!pl->raycast(lo, ld, best, c, f, d)) continue;
            const int part = pl->partAt(c);
            if (part < 0 || !IsRocketPart(pl->parts[part].type)) continue;
            best = d; hit = pl.get(); hitPart = part;
        }
        if (!hit) return;
        aimBody = body->id;
        aimPlot = hit->id;
        aimCockpit = hit->parts[hitPart].type == PartType::Cockpit || hit->parts[hitPart].type == PartType::Cabin;
        if (!input) return;
        if (in.hit(Act::Insert)) {
            const int n = Rocket_LoadFuel(*hit, 1 << 20);
            const int air = Rocket_LoadAir(*hit, 1 << 20);
            if (n > 0 || air > 0) GameUI_Toast(TextFormat("Loaded %d rocket fuel (%.0f kg), %d oxygen canister(s) (%d min of air)", n, n * fuelPerItem, air, air * 10));
            else GameUI_Toast("Nothing to load (rocket fuel, oxygen canisters), or it is full");
        }
        if (aimCockpit && in.hit(Act::Use)) { Rocket_Board(world, *body, *hit); GameUI_Toast("Aboard: P autopilot (to orbit / down to land), Shift throttle up, Ctrl down, X cut, W/S/A/D/Z/C steer, M map, E leave"); }
        return;
    }
    // Aboard.
    Plot* plot = CurrentPlot();
    if (!plot) { state = RocketState::None; return; }
    bool launched = false; // (#3504) Launch ran this tick: com/vel come from the body pose at the step's end already
    const int warpBefore = warpLevel;
    if (input) {
        if (in.down(Act::Sprint)) throttle = std::min(1.0f, throttle + dt * 0.6f);
        if (in.down(Act::Down)) throttle = std::max(0.0f, throttle - dt * 0.6f);
        if (in.hit(Act::Brake)) throttle = 0.0f;
        if (in.hit(Act::Map)) mapView = !mapView;
        // (#1279) manoeuvre planner keys while the orbit map is up.
        if (mapView) {
            if (IsKeyPressed(KEY_PAGE_UP)) plannedDvPrograde += 10.0;
            else if (IsKeyPressed(KEY_PAGE_DOWN)) plannedDvPrograde -= 10.0;
            else if (IsKeyPressed(KEY_BACKSPACE)) plannedDvPrograde = 0.0;
            else if (IsKeyPressed(KEY_SEMICOLON)) CyclePlannedTarget(world);
        }
        if (in.hit(Act::Autopilot)) { // the autopilot: to orbit, or (in orbit) down to a landing; again: manual
            SpaceSound_Play(SpaceCue::Autopilot, autopilot != RocketAutopilot::Off ? 0.7f : 1.0f); // lower: off
            if (autopilot != RocketAutopilot::Off) { autopilot = RocketAutopilot::Off; GameUI_Toast("Autopilot off: manual control"); }
            else {
                const RocketTelemetry t = Rocket_Telemetry(world);
                if (state == RocketState::Flying && t.periapsis > 30000.0) { autopilot = RocketAutopilot::Deorbit; GameUI_Toast("Autopilot: deorbit burn, then a powered landing"); }
                else if (state == RocketState::Flying && t.groundAltitude > 300.0 && t.verticalSpeed < 0.0) { autopilot = RocketAutopilot::Land; GameUI_Toast("Autopilot: powered landing"); }
                else { autopilot = RocketAutopilot::Ascent; autoTarget = 45000.0; GameUI_Toast("Autopilot: gravity turn to a 45 km orbit"); }
            }
        }
        if (in.hit(Act::WarpUp)) Rocket_SetWarp(warpLevel + 1);
        if (in.hit(Act::WarpDown)) Rocket_SetWarp(warpLevel - 1);
        // Stations: docked, T / Shift+T move fuel, U undocks (K is handled after the flight step, below).
        if (in.hit(Act::Transfer) && Rocket_DockedAtStation()) {
            const float kg = Rocket_TransferFuel(in.down(Act::Sprint) ? -500.0f : 500.0f);
            if (kg != 0.0f) SpaceSound_Play(SpaceCue::Fuel, kg > 0.0f ? 1.0f : 0.85f); // lower: giving
            GameUI_Toast(kg > 0.0f ? TextFormat("Took %.0f kg of fuel from the station", kg) : kg < 0.0f ? TextFormat("Gave the station %.0f kg of fuel", -kg) : "No fuel to move (or no room)");
        }
        if (in.hit(Act::Undock) && Rocket_DockedAtStation()) launched = Rocket_Undock();
        if (state == RocketState::OnPad && in.hit(Act::Use)) { Rocket_Exit(world); return; }
    }
    if (state == RocketState::OnPad) {
        Planetoid* body = PadBody();
        if (!body) { state = RocketState::None; return; }
        DVec3 seat;
        if (CockpitCentre(*body, *plot, seat)) player.position = seat;
        const RocketStats st = Rocket_Stats(*plot, body);
        const bool ascent = autopilot == RocketAutopilot::Ascent;
        if (LaunchWanted(throttle, st.ready, st.thrust, st.dryMass + st.fuel, body->surfaceGravity, ascent)) {
            if (ascent) throttle = 1.0f;
            launched = Launch(world);
        } else if (throttle > 0.0f && !st.ready && input && in.down(Act::Sprint)) GameUI_Toast(TextFormat("Not ready: needs %s", st.missing.front().c_str()));
    }
    if (state == RocketState::Flying) {
        SyncVehicle(world); // the simulated pose again (Rocket_View drew it between steps)
        if (!launched) { // (#3504) not in the tick Launch ran
            int steps = std::max(1, (int)ceil(dt / kMaxStep));
            const float h = dt / steps;
            for (int i = 0; i < steps && state == RocketState::Flying; ++i) FlightStep(world, h, input, i == steps - 1);
        }
        if (state == RocketState::Flying) {
            SyncVehicle(world);
            if (Planetoid* b = FlightBody(world)) { // render interpolation (#315)
                const DVec3 rel = com - b->worldPos;
                const bool cont = interpValid && interpBody == b->id && (rel - curRel).length() < 5000.0;
                prevRel = cont ? curRel : rel; prevRot = cont ? curRot : rot;
                curRel = rel; curRot = rot;
                interpBody = b->id; interpValid = true;
            } else interpValid = false;
            Plot* vp = VehiclePlot();
            DVec3 seat = com;
            if (vp) for (const Part& p : vp->parts) if (p.type == PartType::Cockpit) { seat = ToWorld({ (p.origin.x + 1.0f) * kCellSize, (p.origin.y + 1.0f) * kCellSize, -(p.origin.z + 1.0f) * kCellSize }); break; }
            player.position = seat;
            player.velocity = vel;
        }
    }
    // Stations: K docks (near one) or deploys the core (in orbit). (#3504) After the flight step: com/vel are at the step's
    // end here, the instant advanceBodies and Station_Update already put the stations at (before it, a step of orbital motion apart).
    if (input && in.hit(Act::Dock) && state == RocketState::Flying) { if (Station_Nearest(world, com, 400.0f)) Rocket_Dock(); else Rocket_DeployStation(); }
    // Warp only while coasting above the air: any burn, the air or leaving flight drops it to 1x.
    if (warpLevel > 0) {
        bool ok = state == RocketState::Flying && throttle <= 0.0f;
        if (ok) {
            // (#3504 follow-up) Altitude against Dominant (planet bodies only: station and rocket bodies are
            // vehicles), not FlightBody: on the frame path near a station the frame body is the station, whose
            // 6 m radius made alt ~14 m at 20 m distance and dropped warp beside the station.
            if (Planetoid* b = Dominant(world, com)) {
                const auto* pf = dynamic_cast<const PlanetField*>(b->field.get());
                const double alt = (com - b->worldPos).length() - b->radius * b->scale;
                if (pf && !pf->moon && alt < kAirTop) ok = false;
                if (alt < 2000.0) ok = false; // close to any ground
            }
        }
        if (!ok) { warpLevel = 0; GameUI_Toast("Time warp off"); }
    }
    // After the check above: a warp refused in the tick it was asked for makes no sound.
    if (input && (in.hit(Act::WarpUp) || in.hit(Act::WarpDown)) && warpLevel != warpBefore)
        SpaceSound_Play(SpaceCue::Warp, warpLevel > warpBefore ? 1.0f + 0.1f * warpLevel : 0.7f + 0.1f * warpLevel);
    if (state != RocketState::Flying) interpValid = false;
}

void Rocket_View(Scene& world, const PlayerInput& frameIn, float alpha) {
    if (state == RocketState::None) return;
    if (!frameIn.down(Act::FreeLook)) { // the chase camera turns once per frame (smooth at any frame rate, #315)
        camYaw -= frameIn.look.x * 0.004f;
        camPitch = std::clamp(camPitch + frameIn.look.y * 0.004f, -1.2f, 1.4f);
    }
    DVec3 at = com;
    if (state == RocketState::Flying && interpValid) {
        if (Planetoid* b = Planetoid::find(interpBody)) {
            // Between the last two steps in the dominant body's (non-rotating) frame; the vehicle is drawn there too.
            const double a = std::clamp((double)alpha, 0.0, 1.0);
            at = b->worldPos + prevRel + (curRel - prevRel) * a;
            const Quaternion q = QuaternionSlerp(prevRot, curRot, (float)a);
            if (Planetoid* v = Vehicle()) {
                v->worldPos = at - DVec3(Vector3RotateByQuaternion(comLocal, q));
                const Vector3 ex = Vector3RotateByQuaternion({ 1, 0, 0 }, q), ey = Vector3RotateByQuaternion({ 0, 1, 0 }, q), ez = Vector3RotateByQuaternion({ 0, 0, 1 }, q);
                v->rotation = EulerFromBasis(ex, ey, ez);
                world.syncRenderPositions();
            }
        }
    }
    ApplyCamera(world, at);
}

RocketTelemetry Rocket_Telemetry(Scene& world) {
    RocketTelemetry t;
    t.state = state;
    t.throttle = throttle;
    t.autopilot = autopilot;
    t.landings = landings;
    t.lastTouchdown = lastTouchdown;
    t.damage = damage;
    Plot* plot = CurrentPlot();
    if (!plot) return t;
    t.fuel = plot->fuel;
    DVec3 p = com;
    Vector3 v = vel;
    if (state == RocketState::OnPad) {
        Planetoid* body = PadBody();
        if (!body) return t;
        CockpitCentre(*body, *plot, p);
        v = body->surfaceVelocity((p - world.renderOrigin).toFloat());
    }
    Planetoid* b = Dominant(world, p);
    if (!b) return t;
    const RocketStats st = Rocket_Stats(*plot, b);
    const DVec3 r = p - b->worldPos;
    const double R = b->radius * b->scale;
    t.body = b->name;
    t.altitude = r.length() - R;
    double ground = t.altitude;
    if (auto* pf = dynamic_cast<const PlanetField*>(b->field.get())) ground = t.altitude - pf->elevation(Vector3Normalize(b->dirToLocal(r.toFloat())));
    t.groundAltitude = ground;
    const Vector3 up = Vector3Normalize(r.toFloat());
    const Vector3 vrel = Vector3Subtract(v, b->surfaceVelocity((p - world.renderOrigin).toFloat()));
    t.verticalSpeed = Vector3DotProduct(vrel, up);
    t.surfaceSpeed = Vector3Length(vrel);
    t.orbitalSpeed = Vector3Length(Vector3Subtract(v, b->linearVelocity));
    double ra, rp;
    Orbit(*b, p, v, ra, rp);
    t.apoapsis = ra < 0 ? -1.0 : ra - R;
    t.periapsis = rp - R;
    const float gl = Vector3Length(Gravity(world, p));
    t.twr = gl > 0.0f ? st.thrust / ((st.dryMass + plot->fuel) * gl) : 0.0f;
    return t;
}

// The orbit map (M): the orbit in its own plane around the dominant body, drawn from its elements.
static void DrawOrbitMap(Scene& world) {
    DVec3 p = com;
    Vector3 v = vel;
    if (state == RocketState::OnPad) {
        Planetoid* body = PadBody();
        Plot* plot = PadPlot();
        if (!body || !plot) return;
        CockpitCentre(*body, *plot, p);
        v = body->surfaceVelocity((p - world.renderOrigin).toFloat());
    }
    Planetoid* b = Dominant(world, p);
    if (!b) return;
    const double mu = Mu(*b), R = b->radius * b->scale;
    const DVec3 r = p - b->worldPos;
    const DVec3 vv = DVec3(Vector3Subtract(v, b->linearVelocity));
    auto cross = [](const DVec3& a, const DVec3& c) { return DVec3(a.y * c.z - a.z * c.y, a.z * c.x - a.x * c.z, a.x * c.y - a.y * c.x); };
    auto dot = [](const DVec3& a, const DVec3& c) { return a.x * c.x + a.y * c.y + a.z * c.z; };
    DVec3 hv = cross(r, vv);
    const double hl = hv.length(), rl = r.length();
    // Eccentricity vector (points at periapsis); its plane basis P (periapsis), Q.
    DVec3 ev = cross(vv, hv) * (1.0 / mu) - r * (1.0 / rl);
    const double e = ev.length();
    DVec3 P = e > 1e-6 ? ev * (1.0 / e) : r * (1.0 / rl);
    if (hl < 1e-6) hv = cross(r, DVec3(0, 1, 0)).length() > 1e-6 ? cross(r, DVec3(0, 1, 0)) : DVec3(1, 0, 0);
    DVec3 Q = cross(hv * (1.0 / hv.length()), P);
    const double semiLatus = hl * hl / mu;
    double ra = -1.0, rp = semiLatus / (1.0 + e);
    if (e < 1.0) ra = semiLatus / (1.0 - e);
    // (#1279) the orbit after the planned burn: a second conic, and it must fit the map extent.
    const OrbitElements cur(mu, r, vv);
    const OrbitElements planned = plannedDvPrograde != 0.0 ? PredictedConic(cur, plannedDvPrograde) : OrbitElements();
    // Screen layout.
    const float cx = GetScreenWidth() * 0.5f, cy = GetScreenHeight() * 0.5f, panel = GetScreenHeight() * 0.42f;
    const double extent = std::max({ R * 1.6, rl * 1.15, e < 1.0 ? ra * 1.05 : rl * 2.0, planned.ra > 0.0 ? planned.ra * 1.05 : 0.0 });
    const double s = panel / extent;
    auto toScreen = [&](double x, double y) { return Vector2{ cx + (float)(x * s), cy - (float)(y * s) }; };
    DrawRectangle(0, 0, GetScreenWidth(), GetScreenHeight(), Fade(BLACK, 0.82f));
    // The body, its air and any ring around it.
    const auto* pf = dynamic_cast<const PlanetField*>(b->field.get());
    const bool air = pf && !pf->moon;
    if (air) DrawCircleLines((int)cx, (int)cy, (float)((R + kAirTop) * s), Fade(SKYBLUE, 0.35f));
    for (auto& ring : Rings()) {
        DrawCircleLines((int)cx, (int)cy, (float)(ring->innerRadius * s), Fade(BEIGE, 0.35f));
        DrawCircleLines((int)cx, (int)cy, (float)(ring->outerRadius * s), Fade(BEIGE, 0.35f));
    }
    DrawCircle((int)cx, (int)cy, (float)(R * s), air ? Color{ 40, 90, 150, 255 } : Color{ 120, 120, 125, 255 });
    // Other bodies that fit on the map (the moon), projected onto the orbit plane.
    for (auto& obj : world.objects) {
        auto* o = dynamic_cast<Planetoid*>(obj.get());
        if (!o || o == b || o->vehicle || o->ringRock >= 0) continue;
        const DVec3 d = o->worldPos - b->worldPos;
        const Vector2 sp = toScreen(dot(d, P), dot(d, Q));
        if (fabs(sp.x - cx) > panel * 1.2f || fabs(sp.y - cy) > panel * 1.2f) continue;
        DrawCircleV(sp, std::max(3.0f, (float)(o->radius * o->scale * s)), GRAY);
        DrawText(o->name.c_str(), (int)sp.x + 6, (int)sp.y - 6, 14, LIGHTGRAY);
        if (o->id == plannedTarget) DrawCircleLines((int)sp.x, (int)sp.y, std::max(6.0f, (float)(o->radius * o->scale * s)) + 5.0f, YELLOW);
    }
    // The orbit (red and dashed inside the body: it would hit the ground there).
    const double th0 = e < 1.0 ? -PI : -acos(-1.0 / e) + 0.02, th1 = e < 1.0 ? PI : acos(-1.0 / e) - 0.02;
    Vector2 prev{};
    float dashed = 0.0f; // (#1017) px of the impact part so far, for its dashes
    for (int i = 0; i <= 360; ++i) {
        const double th = th0 + (th1 - th0) * i / 360.0;
        const double rr = semiLatus / (1.0 + e * cos(th));
        if (rr <= 0.0 || rr > extent * 4.0) { prev = {}; continue; }
        const Vector2 sp = toScreen(rr * cos(th), rr * sin(th));
        if (i > 0 && (prev.x != 0.0f || prev.y != 0.0f)) {
            if (rr >= R) DrawLineEx(prev, sp, 2.0f, Fade(Ui().good, 0.9f));
            else {
                const float len = Vector2Distance(prev, sp);
                for (const UiDash& d : UiCue_Dashes(dashed, len))
                    DrawLineEx(Vector2Lerp(prev, sp, d.from / len), Vector2Lerp(prev, sp, d.to / len), 2.0f, Fade(Ui().bad, 0.8f));
                dashed += len;
            }
        }
        prev = sp;
    }
    // (#1279) the planned-burn orbit: a second conic in MAGENTA with its own Pe/Ap.
    if (plannedDvPrograde != 0.0 && planned.e < 1.0 && planned.semiLatus > 0.0) {
        const double dW = atan2(dot(planned.P, Q), dot(planned.P, P));
        Vector2 pprev{};
        for (int i = 0; i <= 360; ++i) {
            const double nu = -PI + 2.0 * PI * i / 360.0; // true anomaly from the predicted periapsis
            const double rr = planned.semiLatus / (1.0 + planned.e * cos(nu));
            if (rr <= 0.0 || rr > extent * 4.0) { pprev = {}; continue; }
            const Vector2 sp = toScreen(rr * cos(nu + dW), rr * sin(nu + dW));
            if (i > 0 && (pprev.x != 0.0f || pprev.y != 0.0f)) DrawLineEx(pprev, sp, 1.5f, Fade(MAGENTA, 0.9f));
            pprev = sp;
        }
        const Vector2 ppe = toScreen(planned.rp * cos(dW), planned.rp * sin(dW));
        DrawCircleV(ppe, 3.0f, MAGENTA);
        DrawText(TextFormat("Pe' %.1f km", (planned.rp - R) / 1000.0), (int)ppe.x + 8, (int)ppe.y + 10, 14, MAGENTA);
        if (planned.ra > 0.0) {
            const Vector2 pap = toScreen(-planned.ra * cos(dW), -planned.ra * sin(dW));
            DrawCircleV(pap, 3.0f, MAGENTA);
            DrawText(TextFormat("Ap' %.1f km", (planned.ra - R) / 1000.0), (int)pap.x + 8, (int)pap.y + 10, 14, MAGENTA);
        }
    }
    // Apoapsis and periapsis.
    const Vector2 pe = toScreen(rp, 0.0);
    DrawCircleV(pe, 5.0f, ORANGE);
    DrawText(TextFormat("Pe %.1f km", (rp - R) / 1000.0), (int)pe.x + 8, (int)pe.y - 8, 16, ORANGE);
    if (ra > 0.0) {
        const Vector2 ap = toScreen(-ra, 0.0);
        DrawCircleV(ap, 5.0f, SKYBLUE);
        DrawText(TextFormat("Ap %.1f km", (ra - R) / 1000.0), (int)ap.x + 8, (int)ap.y - 8, 16, SKYBLUE);
    }
    // The rocket, and the time to apoapsis.
    const double theta = atan2(dot(r, Q), dot(r, P));
    const Vector2 me = toScreen(rl * cos(theta), rl * sin(theta));
    DrawCircleV(me, 6.0f, WHITE);
    DrawText("you", (int)me.x + 8, (int)me.y + 4, 14, WHITE);
    std::string info = TextFormat("MAP (M)   %s   warp %.0fx (, .)   %.0f C", b->name.c_str(), Rocket_Warp(), temperature);
    if (e < 1.0 && e > 1e-4) {
        const double a = semiLatus / (1.0 - e * e), n = sqrt(mu / (a * a * a));
        const double E = 2.0 * atan(sqrt((1.0 - e) / (1.0 + e)) * tan(theta * 0.5));
        double M = E - e * sin(E);
        double tAp = (PI - M) / n;
        if (tAp < 0) tAp += 2.0 * PI / n;
        info += TextFormat("   apoapsis in %.0f s   period %.0f min", tAp, 2.0 * PI / n / 60.0);
    }
    info += plannedDvPrograde != 0.0
        ? TextFormat("   planned burn %+.0f m/s (PgUp/PgDn step, Bsp clears)", plannedDvPrograde)
        : "   PgUp/PgDn: plan a burn";
    // (#1279) Hohmann-style transfer toward the planned target: a YELLOW arc and the time of flight.
    Planetoid* target = nullptr;
    for (auto& obj : world.objects) {
        auto* o = dynamic_cast<Planetoid*>(obj.get());
        if (o && o != b && o->id == plannedTarget) { target = o; break; }
    }
    if (target) {
        const DVec3 d = target->worldPos - b->worldPos;
        const double r2 = d.length();
        if (r2 > 1.0 && rl > 1.0) {
            const HohmannResult h = HohmannTransfer(mu, rl, r2);
            const double et = fabs(r2 - rl) / (rl + r2);        // transfer eccentricity
            double dTh = atan2(dot(d, Q), dot(d, P)) - theta;   // current angle -> target's projected angle
            dTh = atan2(sin(dTh), cos(dTh));                    // shortest way
            Vector2 tprev{};
            for (int i = 0; i <= 64; ++i) {
                const double f = i / 64.0;
                const double nu = (r2 >= rl ? 0.0 : PI) + PI * f;
                const double rr = h.a * (1.0 - et * et) / (1.0 + et * cos(nu));
                const Vector2 sp = toScreen(rr * cos(theta + dTh * f), rr * sin(theta + dTh * f));
                if (i > 0 && (tprev.x != 0.0f || tprev.y != 0.0f)) DrawLineEx(tprev, sp, 2.0f, Fade(YELLOW, 0.85f));
                tprev = sp;
            }
            info += TextFormat("   TOF %.0f min -> %s", h.tof / 60.0, target->name.c_str());
        }
    }
    DrawText(info.c_str(), 20, GetScreenHeight() - 70, 20, RAYWHITE);
}

// (#1275) Docking: Rocket_Dock joins within kDockRange m of the station's nearest part and kDockSpeed m/s relative speed; the
// HUD's readout measures the same way (the station's nearest part from the centre of mass).
constexpr double kDockRange = 40.0, kDockSpeed = 2.0;
static DVec3 StationNearestPart(Planetoid& st) {
    double best = 1e30;
    DVec3 at = com;
    for (const auto& pl : st.plots->plots)
        for (const auto& kv : pl->cells) {
            const DVec3 p = st.toWorldD(DVec3(pl->toBody(CellCentre(kv.first))));
            const double d = (p - com).length();
            if (d < best) { best = d; at = p; }
        }
    return at;
}

void Rocket_DrawHUD(Scene& world) {
    const int x = 20, w = 470;
    int y = 290;
    if (state == RocketState::None) {
        if (!aimPlot) return;
        Planetoid* body = Planetoid::find(aimBody);
        Plot* plot = body && body->plots ? body->plots->byId(aimPlot) : nullptr;
        if (!plot) return;
        const RocketStats s = Rocket_Stats(*plot, body);
        const int panelH = 150 + 20 * (int)s.missing.size() + (s.stageDeltaV.empty() ? 0 : 20);
        DrawRectangle(x - 8, y - 8, w, panelH, Fade(BLACK, 0.55f));
        DrawText("ROCKET  launch check", x, y, 20, SKYBLUE); y += 26;
        DrawText(TextFormat("mass %.1f t (dry %.1f t)   thrust %.0f kN   TWR %.2f", (s.dryMass + s.fuel) / 1000.0f, s.dryMass / 1000.0f, s.thrust / 1000.0f, s.twr), x, y, 16, RAYWHITE); y += 20;
        DrawText(TextFormat("fuel %.0f / %.0f kg   delta-v %.0f m/s (orbit needs ~%.0f)", s.fuel, s.fuelCapacity, s.deltaV, s.deltaVNeeded), x, y, 16, RAYWHITE); y += 20;
        if (!s.stageDeltaV.empty()) {
            std::string line = "stages, bottom first: ";
            for (size_t i = 0; i < s.stageDeltaV.size(); ++i) line += TextFormat("%s%.0f", i ? " + " : "", s.stageDeltaV[i]);
            DrawText(TextFormat("%s m/s (each burns in turn)", line.c_str()), x, y, 16, RAYWHITE); y += 20;
        }
        DrawText(TextFormat("%d engine(s), %d tank(s), %d landing leg(s)", s.engines, s.tanks, s.legs), x, y, 16, RAYWHITE); y += 24;
        if (s.damagedParts > 0) { DrawText(TextFormat("DAMAGE: %d part(s), %.0f%% overall%s - repair kits mend them (hotbar)", s.damagedParts, s.damage * 100.0f, s.leak > 0.0f ? ", tanks leaking" : ""), x, y, 16, ORANGE); y += 22; }
        if (s.airCapacity > 0.0f) { DrawText(TextFormat("Air: %.0f of %.0f min (oxygen canisters, I) - %d seat(s)", plot->air, s.airCapacity, s.seats), x, y, 16, plot->air > 0.0f ? RAYWHITE : ORANGE); y += 22; }
        if (s.ready) { DrawText("READY", x, y, 18, Ui().good); y += 22; }
        for (const std::string& m : s.missing) { DrawText(TextFormat("needs %s", m.c_str()), x, y, 16, ORANGE); y += 20; }
        DrawText(aimCockpit ? "E board   I load fuel" : "I load fuel (look at the cockpit to board)", x, y + 4, 16, Fade(RAYWHITE, 0.8f));
        return;
    }
    if (mapView) { DrawOrbitMap(world); return; }
    const RocketTelemetry t = Rocket_Telemetry(world);
    float dvLeft = 0.0f; // m/s left on the current stack, KSP-style
    if (Plot* vp = VehiclePlot()) {
        const RocketStats st = Rocket_Stats(*vp, FlightBody(world));
        if (st.isp > 0.0f) dvLeft = StageDeltaV(st.dryMass, t.fuel, st.isp);
    }
    DrawRectangle(x - 8, y - 8, w, 190 + (dvLeft > 0.0f ? 20 : 0), Fade(BLACK, 0.55f));
    DrawText(state == RocketState::OnPad ? "ROCKET  on the ground" : "ROCKET  flying", x, y, 20, SKYBLUE); y += 26;
    DrawText(TextFormat("%s: altitude %.0f m (%.0f m above ground)", t.body.c_str(), t.altitude, t.groundAltitude), x, y, 16, RAYWHITE); y += 20;
    DrawText(TextFormat("vertical %+.1f m/s   surface %.1f m/s   orbital %.0f m/s", t.verticalSpeed, t.surfaceSpeed, t.orbitalSpeed), x, y, 16, RAYWHITE); y += 20;
    if (t.apoapsis < 0) DrawText(TextFormat("escaping   periapsis %.1f km", t.periapsis / 1000.0), x, y, 16, YELLOW);
    else DrawText(TextFormat("apoapsis %.1f km   periapsis %.1f km%s", t.apoapsis / 1000.0, t.periapsis / 1000.0, t.periapsis > kRocketOrbitAltitude ? "   IN ORBIT" : ""), x, y, 16, t.periapsis > kRocketOrbitAltitude ? GREEN : RAYWHITE);
    y += 20;
    DrawText(TextFormat("throttle %3.0f%%   fuel %.0f kg   TWR %.2f   %.0f C   warp %.0fx", t.throttle * 100.0f, t.fuel, t.twr, temperature, Rocket_Warp()), x, y, 16, temperature > leadLimit ? RED : temperature > 700.0f ? ORANGE : RAYWHITE); y += 24;
    if (dvLeft > 0.0f) { DrawText(TextFormat("delta-v left ~%.0f m/s", dvLeft), x, y, 16, RAYWHITE); y += 20; }
    DrawText("Shift / Ctrl throttle   X cut   W/S A/D Z/C steer   M map   , . warp", x, y, 14, Fade(RAYWHITE, 0.75f)); y += 18;
    if (state == RocketState::OnPad) DrawText("E leave the cockpit", x, y, 14, Fade(RAYWHITE, 0.75f));
    // (#1275) Docking aid: a station within 2 km: range to its nearest part, relative speed, closest approach if nothing
    // changes. Green when Rocket_Dock would join now.
    if (state == RocketState::Flying) {
        Planetoid* st = Station_Nearest(world, com, 2000.0f);
        if (st && st->plots) {
            const DVec3 part = StationNearestPart(*st);
            const DockAid aid = ComputeDockAid(part - com, DVec3(st->linearVelocity) - DVec3(vel), DVec3(0, 0, 0), DVec3(0, 0, 0));
            const double rel = std::sqrt(aid.closingSpeed * aid.closingSpeed + aid.lateralSpeed * aid.lateralSpeed);
            const bool noPort = Station_DockPort(*st, com, kDockRange) == DockPortCheck::Refused;
            const bool ready = aid.range <= kDockRange && rel <= kDockSpeed && !noPort;
            const int by = 290 + 190 + (dvLeft > 0.0f ? 20 : 0); // under the flight box
            DrawRectangle(x - 8, by - 4, w, 46, Fade(BLACK, 0.55f));
            DrawText(TextFormat("STATION  range %.0f m   relative %.1f m/s (closing %+.1f)", aid.range, rel, aid.closingSpeed), x, by, 16, ready ? GREEN : RAYWHITE);
            DrawText(TextFormat("closest %.0f m in %.0f s   %s", aid.closestApproach, aid.timeToClosest,
                                ready ? "K docks now" : noPort && aid.range <= kDockRange ? "get in front of an open port" : TextFormat("dock within %.0f m and %.0f m/s (K)", kDockRange, kDockSpeed)), x, by + 20, 16, ready ? GREEN : Fade(RAYWHITE, 0.8f));
        }
    }
}

void Rocket_Reset() {
    state = RocketState::None;
    vehicleId = 0;
    padBody = 0;
    padPlot = 0;
    throttle = 0.0f;
    autopilot = RocketAutopilot::Off;
    rfValid = false; // (F7a) a reset or a load starts its frame state again
    // a new world or a load starts clean, #1860 L17
    warpLevel = 0;
    temperature = maxTemperature = 20.0f;
    overheat = 0.0;
    leadLimit = 900.0f;
    mapView = false;
    plannedDvPrograde = 0.0; // (#5516) the planner's burn and target, and the on-foot aim, are the old world's
    plannedTarget = 0;
    aimBody = 0;
    aimPlot = 0;
    aimCockpit = false;
    flightTime = 0.0;
    peakAltitude = 0.0;
    soundingMarked = false;
    landings = damage = 0;
    lastTouchdown = 0.0f;
}

void Rocket_Save(FILE* f) {
    Plot* plot = state == RocketState::Flying ? VehiclePlot() : nullptr;
    if (!plot) { fprintf(f, "rocket none\n"); return; }
    fprintf(f, "rocket flying %.6f %.6f %.6f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %.3f\n", com.x, com.y, com.z, vel.x, vel.y, vel.z,
            rot.x, rot.y, rot.z, rot.w, angVel.x, angVel.y, angVel.z, comLocal.x, comLocal.y, comLocal.z, throttle, plot->fuel, flightTime);
    Planetoid* v = Vehicle();
    v->plots->save(f, v->netId);
    Factory::Save(f, v->id); // its machines' contents
    fprintf(f, "rocket_id %llu\n", (unsigned long long)v->netId); // its own line: older builds skip it (#317)
    // (Plan 11 F7a, #2074) The frame state the flight runs on, in double: without it a load re-seeded it from the float
    // velocity above (6e-5 m/s at orbital speed).
    if (Framed())
        fprintf(f, "rocket_frame %llu %c %.9f %.9f %.9f %.9f %.9f %.9f\n", (unsigned long long)rf.frame.body, rf.frame.kind == FrameKind::Fixed ? 'F' : 'C',
                rf.pos.x, rf.pos.y, rf.pos.z, rf.vel.x, rf.vel.y, rf.vel.z);
}

bool Rocket_LoadLine(const char* tok, FILE* f) {
    if (!gWorld) return false;
    Scene& world = *gWorld;
    if (strcmp(tok, "rocket_id") == 0) { // #317
        unsigned long long id = 0;
        if (fscanf(f, " %llu", &id) == 1 && id != 0) { if (Planetoid* v = Vehicle()) v->netId = id; NetId_Note(id); }
        return true;
    }
    if (strcmp(tok, "rocket_frame") == 0) { // (F7a, #2074) after the rocket line; the frame path only
        unsigned long long id = 0; char kind = 'F'; FramePos fp;
        if (fscanf(f, " %llu %c %lf %lf %lf %lf %lf %lf", &id, &kind, &fp.pos.x, &fp.pos.y, &fp.pos.z, &fp.vel.x, &fp.vel.y, &fp.vel.z) == 8 &&
            Frames_On() && state == RocketState::Flying && (kind == 'F' || kind == 'C')) {
            fp.frame = FrameRef{ id, kind == 'F' ? FrameKind::Fixed : FrameKind::Centred };
            // The global com and vel above were written at the same instant, and the load puts the bodies back where they
            // were then: the pair stands for this frame state, so the next step continues on it (not re-seeded).
            rf = fp; rfValid = true; rfCom = com; rfVel = vel;
        }
        return true;
    }
    if (strcmp(tok, "rocket") != 0) return false;
    char kind[16] = {};
    if (fscanf(f, " %15s", kind) != 1) return true;
    Rocket_Reset();
    if (strcmp(kind, "flying") != 0) return true;
    float fuel = 0.0f;
    double ft = 0.0;
    if (fscanf(f, " %lf %lf %lf %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %lf", &com.x, &com.y, &com.z, &vel.x, &vel.y, &vel.z, &rot.x, &rot.y, &rot.z, &rot.w,
               &angVel.x, &angVel.y, &angVel.z, &comLocal.x, &comLocal.y, &comLocal.z, &throttle, &fuel, &ft) != 19) return true;
    auto plots = std::make_unique<PlotSet>();
    if (!plots->load(f) || plots->plots.empty()) return true;
    const std::vector<std::string> machines = Factory::ReadSaved(f); // none in older saves
    Plot* p = plots->plots[0].get();
    p->origin = DVec3(0, 0, 0);
    p->east = { 1, 0, 0 };
    p->up = { 0, 1, 0 };
    p->north = { 0, 0, -1 };
    p->fuel = fuel;
    float extent = 2.0f;
    for (const auto& kv : p->cells) extent = std::max(extent, Vector3Length(CellCentre(kv.first)) + 1.0f);
    auto veh = std::make_unique<Planetoid>("rocket", com, std::make_shared<EmptyField>(extent), extent);
    veh->netId = NetId_Allocate(NetKind::Vehicle); // a save from before #317; its "rocket_id" line replaces it
    veh->parent = &world.rootObject;
    veh->plots = std::move(plots);
    vehicleId = veh->id;
    if (!machines.empty()) Factory::LoadSaved(veh->id, machines);
    world.objects.push_back(std::move(veh));
    state = RocketState::Flying;
    flightTime = std::max(ft, 2.0);
    SyncVehicle(world);
    return true;
}

void Rocket_DamagePart(Plot& plot, int part, float amount) {
    if (part < 0 || part >= (int)plot.parts.size() || plot.parts[part].type == PartType::Count) return;
    float& d = plot.damage[part];
    const float before = d;
    d = std::clamp(d + amount, 0.0f, 1.0f);
    if (d != before) ++plot.damageVersion;
}

bool Rocket_UseRepairKit() {
    if (!gWorld) return false;
    Scene& world = *gWorld;
    // The rocket in reach: the boarded one, else a pad rocket (a plot with rocket parts) within 12 m.
    Plot* best = nullptr;
    if (state == RocketState::Flying || Rocket_Boarded()) best = state == RocketState::Flying ? VehiclePlot() : PadPlot();
    if (!best) {
        Planetoid* body = player.nearest;
        if (body && body->plots) {
            const Vector3 me = body->toLocalOf(player.position, world.renderOrigin);
            float bestD = 12.0f;
            for (const auto& pl : body->plots->plots) {
                if (pl->damage.empty()) continue;
                for (const auto& kv : pl->cells) {
                    const float d = Vector3Distance(pl->toBody({ (kv.first.x + 0.5f) * kCellSize, (kv.first.y + 0.5f) * kCellSize, (kv.first.z + 0.5f) * kCellSize }), me);
                    if (d < bestD) { bestD = d; best = pl.get(); }
                }
            }
        }
    }
    if (!best || best->damage.empty()) { GameUI_Toast("No damaged part within reach"); return false; }
    auto worst = best->damage.begin();
    for (auto it = best->damage.begin(); it != best->damage.end(); ++it) if (it->second > worst->second) worst = it;
    if (worst->second <= 0.0f) { GameUI_Toast("Nothing here needs repair"); return false; }
    const int part = worst->first;
    worst->second = std::max(0.0f, worst->second - 0.5f);
    GameUI_Toast(TextFormat("Repaired the %s: %.0f%% damaged", PartName(best->parts[part].type), worst->second * 100.0f));
    if (worst->second <= 0.0f) best->damage.erase(worst);
    ++best->damageVersion;
    Audio_Play(Sfx::Craft, 0.6f, 0.9f);
    return true;
}

int Rocket_LoadAir(Plot& plot, int canisters) {
    const RocketStats s = Rocket_Stats(plot, nullptr);
    const int room = (int)((s.airCapacity - plot.air) / 10.0f);
    const int n = std::min({ canisters, room, inventory.count("oxygen_canister") });
    if (n <= 0 || !inventory.remove("oxygen_canister", n)) return 0;
    plot.air += n * 10.0f;
    QuestBook_Count("lifesupport", n);
    return n;
}

float Rocket_AirMinutes() { Plot* p = CurrentPlot(); return p ? p->air : 0.0f; }

bool Rocket_BreatheAboard(float dt) {
    Plot* p = CurrentPlot();
    if (!p || p->air <= 0.0f) return false;
    const float before = p->air;
    p->air = std::max(0.0f, p->air - dt / 60.0f);
    SpaceSound_Play(SpaceSound_AirCue(before, p->air)); // (#5257) Count: none
    return true;
}

// ---------------------------------------------------------------------------------------------
// Stations (plan 3, M20): deploy a station core in orbit, dock, undock, move fuel.
// ---------------------------------------------------------------------------------------------

bool Rocket_DeployStation() {
    if (!gWorld || state != RocketState::Flying) return false;
    Scene& world = *gWorld;
    Planetoid* veh = Vehicle();
    Plot* vp = VehiclePlot();
    if (!veh || !vp) return false;
    int core = -1;
    for (int i = 0; i < (int)vp->parts.size(); ++i) if (vp->parts[i].type == PartType::StationCore) core = i;
    if (core < 0) { GameUI_Toast("No station core aboard"); return false; }
    Planetoid* b = FlightBody(world);
    if (!b) return false;
    double ra, rp;
    FlightOrbit(*b, ra, rp);
    if (ra < 0.0 || rp - b->radius * b->scale < 30000.0) { GameUI_Toast("Deploy a station from a stable orbit (periapsis above 30 km)"); return false; }
    // The core leaves the rocket where it is: its cells' corner in the vehicle frame, in world space.
    const Part part = vp->parts[core];
    const DVec3 at = ToWorld({ part.origin.x * kCellSize, part.origin.y * kCellSize, -part.origin.z * kCellSize });
    Planetoid* st = Station_Create(world, *b, at, vel, rot, 6.0f);
    if (!st) { GameUI_Toast("No stable orbit for a station here"); return false; }
    vp->remove(core);
    auto plot = std::make_unique<Plot>();
    plot->origin = DVec3(0, 0, 0);
    plot->east = { 1, 0, 0 };
    plot->up = { 0, 1, 0 };
    plot->north = { 0, 0, -1 };
    PlotSet::MarkFounded(*plot); // (#5422) the player founds the station: a new base, not the rocket's number
    Part np = part;
    np.origin = { 0, 0, 0 };
    plot->place(np);
    // Fuel the rocket can no longer hold (the core's tank went with it) stays in the core.
    const float cap = Rocket_Stats(*vp, b).fuelCapacity;
    if (vp->fuel > cap) { plot->fuel = std::min(1500.0f, vp->fuel - cap); vp->fuel = cap; }
    st->plots->adopt(std::move(plot));
    QuestBook_Count("station");
    GameUI_Toast("Station founded: K docks (within 40 m, under 2 m/s); docked, T takes fuel and Shift+T gives it");
    SpaceSound_Play(SpaceCue::Deploy);
    return true;
}

// Why a rocket at `ship` moving at `v` can't dock with `st` (nullptr: it can). (#1275) Apart from Rocket_Dock so tests run it
// without a Scene.
static const char* DockRefusal(Planetoid& st, DVec3 ship, Vector3 v) {
    // Distance to the station's nearest part, and the speed between them.
    double nearest = 1e30;
    for (const auto& pl : st.plots->plots)
        for (const auto& kv : pl->cells) nearest = std::min(nearest, (st.toWorldD(DVec3(pl->toBody(CellCentre(kv.first)))) - ship).length());
    const float rel = Vector3Length(Vector3Subtract(v, st.linearVelocity));
    if (nearest > kDockRange) return TextFormat("The station is %.0f m away: dock within %.0f m", nearest, kDockRange);
    if (Station_DockPort(st, ship, kDockRange) == DockPortCheck::Refused) return TextFormat("Approach the front of an open docking port, within %.0f m", kDockRange);
    if (rel > kDockSpeed) return TextFormat("Closing at %.1f m/s: slow to under %.0f to dock", rel, kDockSpeed);
    return nullptr;
}

bool Rocket_Dock() {
    if (!gWorld || state != RocketState::Flying) return false;
    Scene& world = *gWorld;
    Planetoid* veh = Vehicle();
    Plot* vp = VehiclePlot();
    Planetoid* st = Station_Nearest(world, com, 400.0f);
    if (!veh || !vp || !st || !st->plots) { GameUI_Toast("No station near"); return false; }
    if (const char* why = DockRefusal(*st, com, vel)) { GameUI_Toast(why); return false; }
    // The rocket's plot joins the station's body, keeping its attitude.
    const Vector3 ex = Vector3RotateByQuaternion({ 1, 0, 0 }, rot), ey = Vector3RotateByQuaternion({ 0, 1, 0 }, rot), ez = Vector3RotateByQuaternion({ 0, 0, -1 }, rot);
    std::unique_ptr<Plot> plot = veh->plots->release(vp);
    // (#1460) From the simulated centre of mass, the inverse of Launch's com = origin + rot comLocal: the vehicle body's
    // worldPos lagged it by a step, so the undocked rocket reappeared a step of orbital motion away (59 m at x8) and
    // couldn't dock again.
    plot->origin = st->toLocalD(com - DVec3(Vector3RotateByQuaternion(comLocal, rot)));
    plot->east = st->dirToLocal(ex);
    plot->up = st->dirToLocal(ey);
    plot->north = st->dirToLocal(ez);
    const uint32_t fromPlot = plot->id;
    Plot* placed = st->plots->adopt(std::move(plot));
    Factory::MovePlot(veh->id, fromPlot, st->id, placed->id);
    SettlementFood_MovePlot(veh->netId, fromPlot, st->netId, placed->id); // (#3780)
    padBody = st->id;
    padPlot = placed->id;
    for (auto it = world.objects.begin(); it != world.objects.end(); ++it)
        if (it->get() == veh) { world.objects.erase(it); break; }
    vehicleId = 0;
    state = RocketState::OnPad;
    throttle = 0.0f;
    autopilot = RocketAutopilot::Off;
    angVel = { 0, 0, 0 };
    QuestBook_Count("dock");
    GameUI_Toast("Docked: T takes fuel from the station, Shift+T gives it; throttle up (or U) to undock");
    SpaceSound_Play(SpaceCue::Dock);
    return true;
}

bool Rocket_Undock() {
    if (!gWorld || state != RocketState::OnPad) return false;
    Planetoid* body = PadBody();
    if (!body || !Station_Is(*body)) return false;
    throttle = 0.0f;
    Launch(*gWorld); // drifting beside the station at its speed
    return state == RocketState::Flying;
}

float Rocket_TransferFuel(float kg) {
    if (state != RocketState::OnPad) return 0.0f;
    Planetoid* body = PadBody();
    Plot* plot = PadPlot();
    if (!body || !plot || !body->plots || !Station_Is(*body)) return 0.0f;
    const float cap = Rocket_Stats(*plot, body).fuelCapacity;
    float moved = 0.0f;
    for (const auto& pl : body->plots->plots) {
        if (pl.get() == plot) continue;
        if (kg > 0.0f) { // into the rocket
            const float k = std::min({ kg - moved, pl->fuel, cap - plot->fuel });
            if (k <= 0.0f) continue;
            pl->fuel -= k; plot->fuel += k; moved += k;
        } else {         // into the station's tanks
            const float room = Rocket_Stats(*pl, body).fuelCapacity - pl->fuel;
            const float k = std::min({ -kg - moved, room, plot->fuel });
            if (k <= 0.0f) continue;
            pl->fuel += k; plot->fuel -= k; moved += k;
        }
    }
    return kg > 0.0f ? moved : -moved;
}

bool Rocket_DockedAtStation() {
    Planetoid* body = state == RocketState::OnPad ? PadBody() : nullptr;
    return body && Station_Is(*body);
}

bool Rocket_TestState(DVec3& c, Vector3& v, FrameRef* frame, FramePos* framePos) {
    if (state != RocketState::Flying) return false;
    c = com; v = vel;
    if (frame) *frame = Framed() ? rf.frame : FrameRef{};
    if (framePos) { *framePos = rf; if (!Framed()) framePos->frame = FrameRef{}; }
    return true;
}

bool Rocket_TestSetState(const DVec3& c, const Vector3& v) {
    if (state != RocketState::Flying) return false;
    com = c; vel = v;           // the frame step sees an outside write and re-seeds its state from these
    angVel = { 0, 0, 0 };
    throttle = 0.0f;
    autopilot = RocketAutopilot::Off;
    flightTime = 2.0;           // past the lift-off grace: contacts count from here
    interpValid = false;        // a teleport: no interpolation from the old place
    return true;
}

double Rocket_TestStationGap() {
    if (!gWorld || state != RocketState::Flying) return -1.0;
    Planetoid* st = Station_Nearest(*gWorld, com, 1e9f);
    if (!st || !st->plots) return -1.0;
    double nearest = 1e30; // as Rocket_Dock measures it: the station's nearest part from the centre of mass
    for (const auto& pl : st->plots->plots)
        for (const auto& kv : pl->cells) nearest = std::min(nearest, (st->toWorldD(DVec3(pl->toBody(CellCentre(kv.first)))) - com).length());
    return nearest;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(RocketLaunch, OnlyOneLaunchDecisionPerStep) {
    // not ready -> false in all cases
    EXPECT_FALSE(LaunchWanted(1.0f, false, 200000.0f, 10000.0f, 9.8f, false));
    EXPECT_FALSE(LaunchWanted(1.0f, false, 200000.0f, 10000.0f, 9.8f, true));
    // ready, throttle 0, no autopilot -> false
    EXPECT_FALSE(LaunchWanted(0.0f, true, 200000.0f, 10000.0f, 9.8f, false));
    // ready, throttle 1, thrust 200000, mass 10000, g 9.8 -> true (thrust > weight)
    EXPECT_TRUE(LaunchWanted(1.0f, true, 200000.0f, 10000.0f, 9.8f, false));
    // ready, throttle 1, thrust 50000, mass 10000, g 9.8 -> false (weight 98000)
    EXPECT_FALSE(LaunchWanted(1.0f, true, 50000.0f, 10000.0f, 9.8f, false));
    // ready, throttle 0, ascent -> true
    EXPECT_TRUE(LaunchWanted(0.0f, true, 200000.0f, 10000.0f, 9.8f, true));
    // ready, throttle 1 and enough thrust with ascent -> true
    EXPECT_TRUE(LaunchWanted(1.0f, true, 200000.0f, 10000.0f, 9.8f, true));
}

TEST(RocketReset, ClearsPerFlightState) {
    // set per-flight state in the anonymous namespace
    warpLevel = 3;
    temperature = 900;
    maxTemperature = 1200;
    overheat = 5;
    mapView = true;
    flightTime = 77;
    peakAltitude = 25000.0;
    soundingMarked = true;
    landings = 2;
    damage = 4;
    lastTouchdown = 3;
    // call reset
    Rocket_Reset();
    // expect all per-flight state cleared
    EXPECT_EQ(warpLevel, 0);
    EXPECT_EQ(temperature, 20.0f);
    EXPECT_EQ(maxTemperature, 20.0f);
    EXPECT_EQ(overheat, 0.0);
    EXPECT_EQ(mapView, false);
    EXPECT_EQ(flightTime, 0.0);
    EXPECT_EQ(peakAltitude, 0.0);
    EXPECT_FALSE(soundingMarked);
    EXPECT_EQ(landings, 0);
    EXPECT_EQ(damage, 0);
    EXPECT_EQ(lastTouchdown, 0.0f);
}

TEST(RocketReset, ClearsPlannerAndAim) { // (#5516)
    plannedDvPrograde = 30.0;
    plannedTarget = 7;
    aimBody = 3;
    aimPlot = 4;
    aimCockpit = true;
    Rocket_Reset();
    EXPECT_EQ(plannedDvPrograde, 0.0);
    EXPECT_EQ(plannedTarget, 0u);
    EXPECT_EQ(aimBody, 0u);
    EXPECT_EQ(aimPlot, 0u);
    EXPECT_FALSE(aimCockpit);
}

TEST(RocketPad, ScanFindsPadBelowAndMissesFar) {
    auto scan = [](double padX, double padY, bool ownPlot) {
        Planetoid body("padtest", DVec3(0, 0, 0), Vector3{ 0, 0, 0 }, 1.0f, 7u, 1000.0f);
        body.plots = std::make_unique<PlotSet>();
        auto add = [&](DVec3 origin) {
            auto p = std::make_unique<Plot>();
            p->origin = origin; p->east = { 1, 0, 0 }; p->up = { 0, 1, 0 }; p->north = { 0, 0, -1 };
            return body.plots->adopt(std::move(p));
        };
        Plot* rocket = add(DVec3(0.0, 1000.0, 0.0));
        Plot* target = ownPlot ? rocket : add(DVec3(padX, padY, 0.0));
        target->place(Part{ PartType::LaunchPad, Int3{ 0, 0, 0 }, 0 });
        return LaunchPadBelow(body, *rocket);
    };
    EXPECT_TRUE(scan(0.0, 999.0, false));
    EXPECT_TRUE(scan(0.0, 1000.0, true));
    EXPECT_FALSE(scan(10.0, 999.0, false));
    EXPECT_FALSE(scan(0.0, 1010.0, false));
}

TEST(RocketOrbit, ThresholdAboveFrameUpSwitch) {
    Planetoid terra("terra", DVec3(0.0, 0.0, 0.0), Vector3{ 0.0f, 0.0f, 0.0f }, 1.0f, 42u, 60000.0f);
    terra.kind = BodyKind::Planet; // Terra-like: line = 35 km air top, up-switch 36.75 km
    const double upSwitch = 1.05 * Frames_AltitudeLine(terra);
    EXPECT_GT(kRocketOrbitAltitude, upSwitch + 1000.0) << "orbit threshold must clear the frame up-switch by 1 km (#3693)";
}

TEST(RocketOrbit, CircularizeCutoffStaysAboveOrbitAltitude) { // (#5567)
    EXPECT_GT(CircularizeCutoff(45000.0), kRocketOrbitAltitude);
    EXPECT_EQ(CircularizeCutoff(100000.0), 94000.0);
}

TEST(RocketSoundingRocket, HookIdMatchesTheTier7Milestone) {
    EXPECT_EQ(kSoundingRocketAltitude, 20000.0);
    ASSERT_TRUE(Research_Load());
    ASSERT_TRUE(ResearchGate_LoadMilestones()) << "resources/data/tiers.txt (tests run from the repo root)";
    ResearchGate_SelectTeam(7);
    Research_Team(7).milestoneDone.clear();
    ResearchGate_MarkFind("sounding_rocket");
    const TierMilestone* m = ResearchGate_Milestone(7);
    ASSERT_NE(m, nullptr);
    int l = -1;
    for (int i = 0; i < (int)m->lines.size(); ++i)
        for (const MilestoneOption& o : m->lines[i].options)
            if (o.kind == "find" && o.what == "sounding_rocket") l = i;
    ASSERT_GE(l, 0) << "tiers.txt tier 7 has no 'find sounding_rocket' line";
    EXPECT_EQ(Research_Team(7).milestoneDone.count({ 7, l }), 1u) << "the flight hook latched the shipped find line";
    ResearchGate_MarkBuild("rocket_on_pad");
    int b = -1;
    for (int i = 0; i < (int)m->lines.size(); ++i)
        for (const MilestoneOption& o : m->lines[i].options)
            if (o.kind == "build" && o.what == "rocket_on_pad") b = i;
    ASSERT_GE(b, 0) << "tiers.txt tier 7 has no 'build rocket_on_pad' line";
    EXPECT_EQ(Research_Team(7).milestoneDone.count({ 7, b }), 1u) << "the pad launch latched the shipped build line";
    ResearchGate_SelectTeam(0);
    ResearchGate_LoadMilestones(); // (the shipped table back)
}

namespace {
    struct SeaTestField : DensityField { // rock below floorR, sea level at seaR
        float seaR = 1000.0f, floorR = 985.0f;
        float baseDensity(Vector3 p) const override { return Vector3Length(p) < floorR ? 1.0f : 0.0f; }
        VoxelMaterial material(Vector3, float) const override { return VoxelMaterial::Rock; }
        Vector3 fallbackUp(Vector3 p) const override { return Vector3Normalize(p); }
        float maxRadius() const override { return seaR; }
        float seaLevelRadius() const override { return seaR; }
    };
}

TEST(RocketLandScan, StopsAtSeaSurfaceOverShallowWater) {
    Planetoid b("seatest", DVec3(0.0, 0.0, 0.0), Vector3{ 0.0f, 0.0f, 0.0f }, 1.0f, 7u, 1000.0f);
    auto f = std::make_shared<SeaTestField>();
    b.field = f;
    const Vector3 o{ 0.0f, 1010.0f, 0.0f }, up{ 0.0f, 1.0f, 0.0f }; // 10 m above sea level
    // 15 m of water: sea surface s = -10, not the seabed s ~ -25.
    EXPECT_NEAR(ScanGroundAt(b, o, up, 1000.0f), -10.0f, 0.3f);
    // No sea: the seabed, as before.
    EXPECT_NEAR(ScanGroundAt(b, o, up, 0.0f), -25.0f, 0.3f);
    // Ground above sea level wins.
    f->floorR = 1012.0f;
    EXPECT_NEAR(ScanGroundAt(b, o, up, 1000.0f), 2.0f, 0.3f);
    // Deep water: 900 out of range: 0 = float.
    f->floorR = 800.0f;
    EXPECT_EQ(ScanGroundAt(b, o, up, 900.0f), 0.0f);
}

TEST(RocketStages, ScaleStageFuelSharesByCapacity) {
    std::vector<StageSpec> stages = { { 0, 1500, 0 }, { 0, 500, 0 } };
    ScaleStageFuel(stages, 1000.0f, 2000.0f);
    EXPECT_NEAR(stages[0].fuel, 750.0f, 1e-3f);
    EXPECT_NEAR(stages[1].fuel, 250.0f, 1e-3f);
    stages = { { 0, 1500, 0 }, { 0, 500, 0 } };
    ScaleStageFuel(stages, 1000.0f, 0.0f);
    EXPECT_NEAR(stages[0].fuel, 0.0f, 1e-3f);
    EXPECT_NEAR(stages[1].fuel, 0.0f, 1e-3f);
}

TEST(RocketStages, BenchRocketStackSplitsAndBurns) {
    // rocket_test.cpp:52-55; ship_parts.txt: engine 600 kg, 120 kN, isp 300; tank 200 kg, 1500 kg.
    std::vector<StagePart> parts = {
        { 0, 600, 0, 300, 120000, true },
        { 2, 200, 1500, 0, 0, false },
        { 4, 200, 1500, 0, 0, false },
        { 6, 200, 1500, 0, 0, false },
        { 8, 200, 1500, 0, 0, false }
    };
    std::vector<StageSpec> stages = SplitStages(parts);
    ASSERT_EQ(stages.size(), 1u);
    EXPECT_NEAR(stages[0].dryMass, 1400.0f, 1.0f);
    EXPECT_NEAR(stages[0].fuel, 6000.0f, 1.0f);
    EXPECT_NEAR(stages[0].isp, 300.0f, 1.0f);
    ScaleStageFuel(stages, 3000.0f, 6000.0f);
    EXPECT_NEAR(stages[0].fuel, 3000.0f, 1.0f);
    std::vector<float> dv = StageDeltaVs(stages);
    ASSERT_EQ(dv.size(), 1u);
    EXPECT_NEAR(dv[0], 3369.0f, 1.0f);
}

TEST(AudioToastCues, OverheatIsACaptionNotAToast) { // (#4024)
    Rocket_Reset();
    Plot plot;
    plot.place(Part{ PartType::Cockpit, Int3{ 0, 0, 0 }, 0 });
    const SubtitleLevel lvl = Subtitles_Level();
    Subtitles_SetLevel(SubtitleLevel::Important);
    temperature = 5000.0f;
    leadLimit = 1e9f; // Heat() must set it
    const int t0 = GameUI_TestToastCount();
    Heat(plot, Vector3{ 0.0f, 1.0f, 0.0f }, 2.0f);
    EXPECT_EQ(GameUI_TestToastCount(), t0);
    float ang = 0.0f;
    bool dir = false;
    EXPECT_TRUE(Subtitles_DebugLine(TextFormat("The %s is overheating", PartName(PartType::Cockpit)), &ang, &dir));
    EXPECT_LT(leadLimit, temperature) << "the HUD colours the temperature past the leading part's limit";
    Subtitles_SetLevel(lvl);
    Rocket_Reset();
}

TEST(AudioToastCues, RocketCueNamesResolve) {
    EXPECT_STREQ(Audio_SfxName(Sfx::Error), "error") << "the overheat cue (#4024)";
    EXPECT_STREQ(Audio_SfxName(Sfx::Dig), "dig") << "the impact cue (#4024)";
    EXPECT_LT((int)Sfx::Dig, (int)Sfx::Count);
    EXPECT_TRUE(Audio_HasProcedural(SpaceSound_Name(SpaceCue::Overheat))) << "the overheat cue (#4024)";
    EXPECT_TRUE(Audio_HasProcedural(SpaceSound_Name(SpaceCue::Impact))) << "the impact cue (#4024)";
}

TEST(AudioToastCues, RocketEventSoundsHaveNoCaptionOfTheirOwn) { // (#4024) Report() captions these events: once each
    std::ifstream f("resources/data/subtitles.txt");
    ASSERT_TRUE(f.good());
    std::stringstream ss;
    ss << f.rdbuf();
    SubtitleTable table;
    std::string err;
    ASSERT_TRUE(table.parse(ss.str(), &err)) << err;
    for (SpaceCue c : { SpaceCue::Overheat, SpaceCue::Impact, SpaceCue::Land })
        EXPECT_EQ(table.find(SpaceSound_Name(c)), nullptr) << SpaceSound_Name(c);
}

TEST(StationDock, PlacedPortOpensAndDockingWantsItsFront) { // (#1275; no Scene: it loads shaders, and tests have no GL)
    Planetoid st("station", DVec3(0, 0, 0), std::make_shared<EmptyField>(6.0f), 6.0f);
    st.plots = std::make_unique<PlotSet>();
    auto sp = std::make_unique<Plot>();
    sp->origin = DVec3(0, 0, 0); sp->east = { 1, 0, 0 }; sp->up = { 0, 1, 0 }; sp->north = { 0, 0, -1 };
    Plot* plot = st.plots->adopt(std::move(sp));
    ASSERT_GE(plot->place(Part{ PartType::StationCore, { 0, 0, 0 }, 0, 0 }), 0);
    Part port{ PartType::DockingPort, { 0, 0, 0 }, 0, 0 }; // held shape material 0: a sealed cap if it rode along
    port.origin = Plot::SingleCellOrigin(port, { 4, 0, 0 });
    ASSERT_TRUE(BuildTool_Place(st, *plot, port, false));
    const int placed = plot->partAt({ 4, 0, 0 });
    ASSERT_GE(placed, 0);
    EXPECT_EQ(plot->parts[placed].material, 1);

    const Vector3 at{ 4.5f * kCellSize, 0.5f * kCellSize, 0.5f * kCellSize };
    const DVec3 front = st.toWorldD(DVec3(plot->toBody(Vector3Add(at, { 0, 0, 10 }))));
    const DVec3 behind = st.toWorldD(DVec3(plot->toBody(Vector3Add(at, { 0, 0, -10 }))));
    EXPECT_EQ(Station_DockPort(st, front, kDockRange), DockPortCheck::Open);
    EXPECT_EQ(Station_DockPort(st, behind, kDockRange), DockPortCheck::Refused);
    EXPECT_EQ(DockRefusal(st, front, st.linearVelocity), nullptr);
    EXPECT_NE(DockRefusal(st, behind, st.linearVelocity), nullptr);
    EXPECT_NE(DockRefusal(st, front, Vector3Add(st.linearVelocity, { kDockSpeed + 1.0f, 0, 0 })), nullptr);
}

#endif // RAYLIBGAME_UNIT_TESTS
