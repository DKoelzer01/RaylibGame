#include "station.h"
#include "netid.h"
#include "factory.h"
#include "plots.h"
#include "player.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include "frames.h"
#include "stationvolumes.h"
#include "spacesounds.h"

#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstring>
#include <memory>
#include <string>
#include <unordered_set>
#include <vector>

namespace {
    // (#1275) The rooms of one plot and their air (atm), rebuilt when the plot's version changes. Air is not saved: a loaded
    // station's rooms start at 1 atm; a wall that is gone is the breach (stationvolumes.h).
    struct PlotAir {
        bool seen = false;
        uint32_t version = 0, damageVersion = 0;
        std::vector<AirRoom> rooms;
        std::vector<float> pressure;
        bool hasCore = false; // the plot carries a working StationCore: rooms refill (#1275)
    };
    // A two-body orbit around the parent: elements from the state at founding (or at a load).
    struct Station {
        std::unordered_map<uint32_t, PlotAir> air; // by plot id
        double lastAirStep = 0.0; // WorldTime() of the last air step (#1275)
        uint64_t body = 0, parent = 0;
        std::string parentName;
        double mu = 1.0, a = 1.0, e = 0.0, n = 0.0, M0 = 0.0, t0 = 0.0;
        DVec3 P, Q;                       // perifocal axes (world)
        Vector3 rotation{};               // the body's Euler angles (fixed: a station does not spin)
    };
    std::vector<Station> stations;
    Scene* gScene = nullptr;   // for loads (Station_Init)
    bool lastStationLoaded = false; // the last "station" line made a station (its "station_id" follows, #317)

    std::string Station_Name(NetId id) { return "station-" + std::to_string(NetId_Value(id)); }

    double Mu(const Planetoid& b) { const double R = b.gravityRadius > 0.0f ? b.gravityRadius : b.radius * b.scale; return b.surfaceGravity * R * R; }
    DVec3 Cross(const DVec3& a, const DVec3& b) { return DVec3(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x); }
    double Dot(const DVec3& a, const DVec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
    DVec3 Scale(const DVec3& a, double s) { return DVec3(a.x * s, a.y * s, a.z * s); }

    // Kepler_Elements / Kepler_State are declared globally in station.h (usable by tests); their
    // bodies live below, after the anonymous namespace, using the helpers above.
    bool Elements(Station& s, const DVec3& r, const DVec3& v, double now);
    void State(const Station& s, double t, DVec3& r, DVec3& v);

    Planetoid* Body(uint64_t id) { return Planetoid::find(id); }
    Planetoid* ParentOf(Scene& world, Station& s) {
        if (Planetoid* p = Body(s.parent)) return p;
        for (auto& o : world.objects) if (auto* p = dynamic_cast<Planetoid*>(o.get()); p && p->name == s.parentName && !p->vehicle) { s.parent = p->id; return p; }
        return nullptr;
    }

    void Place(Scene& world, Station& s) {
        Planetoid* b = Body(s.body);
        Planetoid* parent = ParentOf(world, s);
        if (!b || !parent) return;
        DVec3 r, v;
        State(s, WorldTime(), r, v);
        b->worldPos = parent->worldPos + r;
        b->linearVelocity = Vector3Add(parent->linearVelocity, v.toFloat());
        b->rotation = s.rotation;
        // (Plan 11 F5, #1457) The acceleration this orbit gives it, for its Fixed(station) frame: the parent's pull (two-body,
        // as State moves it) plus the parent's own acceleration (zero for a root body).
        const double rl = r.length();
        b->freeFallAcc = Frames_Pose(*parent).acc - r * (s.mu / std::max(rl * rl * rl, 1.0));
    }

    Vector3 EulerFromQuat(Quaternion q) {
        const Vector3 ex = Vector3RotateByQuaternion({ 1, 0, 0 }, q), ey = Vector3RotateByQuaternion({ 0, 1, 0 }, q), ez = Vector3RotateByQuaternion({ 0, 0, 1 }, q);
        const float r00 = ex.x, r01 = ey.x, r02 = ez.x, r12 = ez.y, r22 = ez.z;
        const float ay = -asinf(std::clamp(r02, -1.0f, 1.0f));
        const float az = atan2f(r01, r00), ax = atan2f(r12, r22);
        return { -ax * RAD2DEG, -ay * RAD2DEG, -az * RAD2DEG };
    }

    // (#5257) Where a room's air sounds from (global).
    DVec3 RoomPos(Planetoid& body, const Plot& plot, const AirRoom& room) {
        const Int3 c = room.seed;
        return body.toWorldD(DVec3(plot.toBody({ (c.x + 0.5f) * kCellSize, (c.y + 0.5f) * kCellSize, (c.z + 0.5f) * kCellSize })));
    }

    PlotAir& EnsureAir(Station& s, Plot& plot) { // the plot's air, rebuilt when its parts or their damage changed
        PlotAir& pa = s.air[plot.id];
        if (!pa.seen || pa.version != plot.version || pa.damageVersion != plot.damageVersion) {
            std::vector<AirRoom> rooms = Station_FindRooms(plot);
            std::vector<float> pressure = Station_CarryPressure(pa.rooms, pa.pressure, rooms, !pa.seen);
            const int vented = pa.seen ? SpaceSound_VentedRoom(pa.rooms, pa.pressure, rooms, pressure) : -1;
            if (Planetoid* b = vented >= 0 ? Body(s.body) : nullptr) SpaceSound_PlayAt(SpaceCue::Vent, RoomPos(*b, plot, pa.rooms[vented]));
            pa.pressure = std::move(pressure);
            pa.rooms = std::move(rooms);
            pa.hasCore = false;
            for (int i = 0; i < (int)plot.parts.size(); ++i) {
                if (plot.parts[i].type != PartType::StationCore) continue;
                const auto d = plot.damage.find(i);
                if (d == plot.damage.end() || d->second < 1.0f) { pa.hasCore = true; break; }
            }
            pa.seen = true;
            pa.version = plot.version;
            pa.damageVersion = plot.damageVersion;
        }
        return pa;
    }

    // (#1275) One plot's say on a ship at `ship` (plot space, m).
    DockPortCheck PlotDockPort(const Plot& plot, Vector3 ship, double range) {
        bool core = false; // only the station's own plot: a docked rocket's plot brings its ports with it
        for (const Part& p : plot.parts) if (p.type == PartType::StationCore) { core = true; break; }
        if (!core) return DockPortCheck::NoPorts;
        DockPortCheck out = DockPortCheck::NoPorts;
        std::vector<std::pair<Int3, CellShape>> fp;
        for (int i = 0; i < (int)plot.parts.size(); ++i) {
            const Part& p = plot.parts[i];
            if (p.type != PartType::DockingPort) continue;
            out = DockPortCheck::Refused;
            const auto d = plot.damage.find(i);
            if (!(p.material & 1) || (d != plot.damage.end() && d->second >= 1.0f)) continue;
            Plot::Footprint(p, fp);
            const Int3 cell = fp[0].first;
            const Vector3 to = Vector3Subtract(ship, { (cell.x + 0.5f) * kCellSize, (cell.y + 0.5f) * kCellSize, (cell.z + 0.5f) * kCellSize });
            const int* m = Orientation(p.orient);
            const Vector3 face = { (float)m[2], (float)m[5], (float)m[8] }; // the part's local +z
            if (Vector3Length(to) <= range && Vector3DotProduct(to, face) > 0.0f) return DockPortCheck::Open;
        }
        return out;
    }

    // (#1275) The modules among `rooms` (Station_FindRooms of `plot`).
    std::vector<StationModule> FindModules(const Plot& plot, const std::vector<AirRoom>& rooms) {
        std::vector<StationModule> out;
        for (const AirRoom& r : rooms) {
            std::unordered_set<int> parts; // the parts around the room
            for (const Int3& c : r.members)
                for (const Int3& n : { Int3{ c.x + 1, c.y, c.z }, Int3{ c.x - 1, c.y, c.z }, Int3{ c.x, c.y + 1, c.z }, Int3{ c.x, c.y - 1, c.z }, Int3{ c.x, c.y, c.z + 1 }, Int3{ c.x, c.y, c.z - 1 } })
                    if (const int i = plot.partAt(n); i >= 0) parts.insert(i);
            StationModule m;
            m.volume = r.volume;
            for (int i : parts) {
                if (const auto d = plot.damage.find(i); d != plot.damage.end() && d->second >= 1.0f) continue;
                const PartType t = plot.parts[i].type;
                m.habitats += t == PartType::StationHabitat;
                m.storages += t == PartType::StationStorage;
                m.powers += t == PartType::StationPower;
            }
            if (m.habitats + m.storages + m.powers > 0) out.push_back(m);
        }
        return out;
    }
}

Planetoid* Station_Create(Scene& world, Planetoid& parent, DVec3 pos, Vector3 vel, Quaternion rot, float extent) {
    Station s;
    s.parent = parent.id;
    s.parentName = parent.name;
    s.mu = Mu(parent);
    s.rotation = EulerFromQuat(rot);
    if (!Elements(s, pos - parent.worldPos, DVec3(Vector3Subtract(vel, parent.linearVelocity)), WorldTime())) return nullptr;
    const NetId id = NetId_Allocate(NetKind::Station); // stable, saved (#317)
    auto body = std::make_unique<Planetoid>(Station_Name(id), pos, std::make_shared<EmptyField>(extent), extent);
    body->netId = id; // stable, saved (#317)
    body->freeFall = true; // (Plan 11 F5) a Fixed(station) frame falls with it
    body->parent = &world.rootObject;
    body->plots = std::make_unique<PlotSet>();
    s.body = body->id;
    Planetoid* raw = body.get();
    world.objects.push_back(std::move(body));
    stations.push_back(s);
    Place(world, stations.back());
    world.syncRenderPositions();
    return raw;
}

void Station_Update(Scene& world) {
    const double now = WorldTime();
    bool moved = false;
    for (auto it = stations.begin(); it != stations.end();) {
        Planetoid* b = Body(it->body);
        if (!b) { it = stations.erase(it); continue; }
        Place(world, *it);
        moved = true;
        if (b->plots) { // (#1275) sealed rooms refill toward 1 atm while the plot carries a StationCore
            const double dt = std::clamp(now - it->lastAirStep, 0.0, 0.25);
            it->lastAirStep = now;
            for (auto& plot : b->plots->plots) {
                PlotAir& pa = EnsureAir(*it, *plot);
                for (size_t i = 0; i < pa.pressure.size(); ++i) {
                    const bool thin = pa.pressure[i] < 0.5f;
                    Station_StepRoomAir(pa.pressure[i], (float)dt, pa.hasCore);
                    if (thin && pa.pressure[i] >= 0.5f) SpaceSound_PlayAt(SpaceCue::Pressurise, RoomPos(*b, *plot, pa.rooms[i])); // breathable again
                }
            }
        }
        ++it;
    }
    if (moved) world.syncRenderPositions();
}

bool Station_Pressurised(Planetoid& body, DVec3 worldPos) {
    if (!body.plots) return false;
    for (Station& s : stations) {
        if (s.body != body.id) continue;
        const DVec3 local = body.toLocalD(worldPos);
        for (auto& plot : body.plots->plots) {
            PlotAir& pa = EnsureAir(s, *plot);
            const Int3 cell = plot->cellAt(plot->toPlot(local));
            for (size_t i = 0; i < pa.rooms.size(); ++i)
                for (const Int3& m : pa.rooms[i].members)
                    if (m == cell) return pa.pressure[i] >= 0.5f; // below half an atmosphere is not breathable
        }
    }
    return false;
}

bool Station_BreathableAt(DVec3 worldPos) {
    for (const Station& s : stations)
        if (Planetoid* b = Body(s.body); b && (worldPos - b->worldPos).length() < 1000.0 && Station_Pressurised(*b, worldPos)) return true; // 1 km: no plot reaches that far
    return false;
}

DockPortCheck Station_DockPort(Planetoid& body, DVec3 ship, double range) {
    DockPortCheck out = DockPortCheck::NoPorts;
    if (!body.plots) return out;
    const DVec3 local = body.toLocalD(ship);
    for (const auto& plot : body.plots->plots) {
        const DockPortCheck c = PlotDockPort(*plot, plot->toPlot(local), range);
        if (c == DockPortCheck::Open) return c;
        if (c == DockPortCheck::Refused) out = c;
    }
    return out;
}

std::vector<StationModule> Station_Modules(Planetoid& body) {
    std::vector<StationModule> out;
    if (!body.plots) return out;
    for (Station& s : stations) {
        if (s.body != body.id) continue;
        for (auto& plot : body.plots->plots) {
            const std::vector<StationModule> m = FindModules(*plot, EnsureAir(s, *plot).rooms);
            out.insert(out.end(), m.begin(), m.end());
        }
    }
    return out;
}

bool Station_Is(const Planetoid& body) { for (const Station& s : stations) if (s.body == body.id) return true; return false; }
int Station_Count() { return (int)stations.size(); }

Planetoid* Station_Nearest(Scene& world, DVec3 pos, float range) {
    (void)world;
    Planetoid* best = nullptr;
    double bestD = range;
    for (const Station& s : stations)
        if (Planetoid* b = Body(s.body)) {
            const double d = (b->worldPos - pos).length();
            if (d < bestD) { bestD = d; best = b; }
        }
    return best;
}

bool Station_Orbit(int i, double& ap, double& pe) {
    if (i < 0 || i >= (int)stations.size()) return false;
    const Station& s = stations[i];
    Planetoid* parent = Body(s.parent);
    const double R = parent ? parent->radius * parent->scale : 0.0;
    ap = s.a * (1.0 + s.e) - R;
    pe = s.a * (1.0 - s.e) - R;
    return true;
}

void Station_Reset() {
    if (!gScene) { stations.clear(); return; }
    Scene& world = *gScene;
    for (const Station& s : stations)
        for (auto it = world.objects.begin(); it != world.objects.end(); ++it)
            if (auto* p = dynamic_cast<Planetoid*>(it->get()); p && p->id == s.body) {
                if (player.nearest == p) player.nearest = nullptr; // (#1709) the player stood on it (docked, got out): no dangling body
                world.objects.erase(it);
                break;
            }
    stations.clear();
}

void Station_Save(FILE* f) {
    for (Station& s : stations) {
        Planetoid* b = Body(s.body);
        if (!b || !b->plots) continue;
        DVec3 r, v;
        State(s, WorldTime(), r, v); // the state now: elements rebuilt from it at the load
        fprintf(f, "station %s %.4f %.4f %.4f %.6f %.6f %.6f %.4f %.4f %.4f %.2f\n", s.parentName.c_str(), r.x, r.y, r.z, v.x, v.y, v.z,
                s.rotation.x, s.rotation.y, s.rotation.z, b->radius);
        b->plots->save(f, b->netId);
        Factory::Save(f, b->id);
        fprintf(f, "station_id %llu\n", (unsigned long long)b->netId); // its own line: older builds skip it (#317)
    }
}

bool Station_LoadLine(const char* tok, FILE* f) {
    if (strcmp(tok, "station_id") == 0) { // the station loaded last (#317)
        unsigned long long id = 0;
        if (fscanf(f, " %llu", &id) == 1 && id != 0 && lastStationLoaded && !stations.empty())
            if (Planetoid* b = Body(stations.back().body)) { b->netId = id; NetId_Note(id); b->name = Station_Name((NetId)id); }
        return true;
    }
    if (strcmp(tok, "station") != 0) return false;
    lastStationLoaded = false;
    char parent[128] = {};
    double rx, ry, rz, vx, vy, vz;
    float ex, ey, ez, extent;
    if (fscanf(f, " %127s %lf %lf %lf %lf %lf %lf %f %f %f %f", parent, &rx, &ry, &rz, &vx, &vy, &vz, &ex, &ey, &ez, &extent) != 11) return true;
    auto plots = std::make_unique<PlotSet>();
    const bool ok = plots->load(f);
    const std::vector<std::string> machines = Factory::ReadSaved(f);
    Scene* world = gScene;
    if (!ok || !world) return true;
    Planetoid* par = nullptr;
    for (auto& o : world->objects) if (auto* p = dynamic_cast<Planetoid*>(o.get()); p && p->name == parent && !p->vehicle) par = p;
    if (!par) return true;
    Station s;
    s.parent = par->id;
    s.parentName = par->name;
    s.mu = Mu(*par);
    s.rotation = { ex, ey, ez };
    if (!Elements(s, DVec3(rx, ry, rz), DVec3(vx, vy, vz), WorldTime())) return true;
    const NetId id = NetId_Allocate(NetKind::Station); // a save from before #317; its "station_id" line replaces it
    auto body = std::make_unique<Planetoid>(Station_Name(id), par->worldPos + DVec3(rx, ry, rz), std::make_shared<EmptyField>(extent), extent);
    body->netId = id;
    body->freeFall = true; // (Plan 11 F5) a Fixed(station) frame falls with it
    body->parent = &world->rootObject;
    body->plots = std::move(plots);
    s.body = body->id;
    Factory::LoadSaved(body->id, machines);
    world->objects.push_back(std::move(body));
    stations.push_back(s);
    Place(*world, stations.back());
    lastStationLoaded = true;
    return true;
}

// Reusable two-body propagator (#1012): same maths and clamps as the original Elements/State.
bool Kepler_Elements(double mu, const DVec3& r, const DVec3& v, double now, KeplerOrbit& out) {
    const double rl = r.length(), v2 = Dot(v, v);
    const double energy = 0.5 * v2 - mu / rl;
    if (energy >= 0.0 || rl < 1.0) return false;
    const DVec3 h = Cross(r, v);
    const double hl = h.length();
    if (hl < 1e-9) return false;
    const DVec3 ev = Scale(Cross(v, h), 1.0 / mu) - Scale(r, 1.0 / rl);
    out.e = std::min(ev.length(), 1.0 - 1e-9); // near-radial bound orbits can round e to 1.0 or above (NaN from sqrt(1-e*e))
    out.a = -mu / (2.0 * energy);
    out.P = out.e > 1e-7 ? Scale(ev, 1.0 / ev.length()) : Scale(r, 1.0 / rl);
    out.Q = Cross(Scale(h, 1.0 / hl), out.P);
    const double nu = atan2(Dot(r, out.Q), Dot(r, out.P));
    const double E = 2.0 * atan(sqrt((1.0 - out.e) / (1.0 + out.e)) * tan(nu / 2.0));
    out.M0 = E - out.e * sin(E);
    out.n = sqrt(mu / (out.a * out.a * out.a));
    out.t0 = now;
    out.mu = mu;
    return true;
}

void Kepler_State(const KeplerOrbit& o, double t, DVec3& r, DVec3& v) {
    const double M = std::remainder(o.M0 + o.n * (t - o.t0), 2.0 * M_PI);
    double E = o.e > 0.8 ? std::copysign(M_PI, M) : M; // from M, Newton diverges at high e (derivative near 0); signed pi converges there
    for (int k = 0; k < 50; ++k) {
        const double step = (E - o.e * sin(E) - M) / (1.0 - o.e * cos(E));
        E -= step;
        if (fabs(step) < 1e-12) break;
    }
    const double b = o.a * sqrt(1.0 - o.e * o.e);
    const double x = o.a * (cos(E) - o.e), y = b * sin(E);
    const double f = o.n * o.a / (1.0 - o.e * cos(E));
    r = Scale(o.P, x) + Scale(o.Q, y);
    v = Scale(o.P, -f * sin(E)) + Scale(o.Q, f * sqrt(1.0 - o.e * o.e) * cos(E));
}

namespace {
    // Elements from a state (r, v relative to the parent); false if not a bound orbit.
    bool Elements(Station& s, const DVec3& r, const DVec3& v, double now) {
        KeplerOrbit tmp;
        if (!Kepler_Elements(s.mu, r, v, now, tmp)) return false;
        s.a = tmp.a; s.e = tmp.e; s.n = tmp.n; s.M0 = tmp.M0; s.t0 = tmp.t0; s.P = tmp.P; s.Q = tmp.Q;
        if (s.e > 0.99) { // stations keep the old 0.99 clamp; recompute M0 at the clamped e
            s.e = 0.99;
            const double nu = atan2(Dot(r, s.Q), Dot(r, s.P));
            const double E = 2.0 * atan(sqrt((1.0 - 0.99) / (1.0 + 0.99)) * tan(nu / 2.0));
            s.M0 = E - 0.99 * sin(E);
        }
        return true;
    }

    void State(const Station& s, double t, DVec3& r, DVec3& v) {
        KeplerOrbit o;
        o.mu = s.mu; o.a = s.a; o.e = s.e; o.n = s.n; o.M0 = s.M0; o.t0 = s.t0; o.P = s.P; o.Q = s.Q;
        Kepler_State(o, t, r, v);
    }
} // namespace

void Station_Init(Scene* world) { gScene = world; }

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "unit_helpers.h"
#include "stationair.h"
#include "rocket.h"
#include "dockaid.h"

namespace {
StationAir TwoModules(bool doorOpen, float hole) {
    StationAir a;
    a.modules = { { 1, 30.0f, 1.0f }, { 2, 30.0f, 1.0f } };
    a.doors = { { 1, 2, doorOpen } };
    if (hole > 0.0f) a.breaches = { { 1, hole } };
    return a;
}
}

TEST(StationAir, BreachVentsOnlyItsGroupWhenDoorsClosed) {
    StationAir a = TwoModules(false, 0.05f);
    for (int i = 0; i < 200; ++i) a.step(0.1f); // 20 s: 1/e^1.33 of the air left
    EXPECT_LT(a.pressureOf(1), 0.5f);
    EXPECT_EQ(a.pressureOf(2), 1.0f);
}

TEST(StationAir, OpenDoorSharesTheLoss) {
    StationAir a = TwoModules(true, 0.05f);
    for (int i = 0; i < 200; ++i) a.step(0.1f);
    EXPECT_NEAR(a.pressureOf(1), a.pressureOf(2), 1e-6f);
    EXPECT_LT(a.pressureOf(1), 1.0f);
    EXPECT_GT(a.pressureOf(1), 0.5f); // twice the volume: half the rate (the closed case is under 0.5 at the same time)
}

TEST(StationAir, NeverNegative) {
    StationAir a = TwoModules(true, 100.0f);
    for (int i = 0; i < 10; ++i) a.step(1.0f);
    EXPECT_GE(a.pressureOf(1), 0.0f);
    EXPECT_GE(a.pressureOf(2), 0.0f);
}

TEST(StationAir, RepairStopsTheLeak) {
    StationAir a = TwoModules(false, 0.01f);
    for (int i = 0; i < 50; ++i) a.step(0.1f);
    const float p = a.pressureOf(1);
    EXPECT_LT(p, 1.0f);
    a.breaches.clear();
    for (int i = 0; i < 50; ++i) a.step(0.1f);
    EXPECT_NEAR(a.pressureOf(1), p, 1e-6f);
}

TEST(StationAir, UnknownModuleIsZeroAndUnknownDoorsAreIgnored) {
    StationAir a = TwoModules(true, 0.0f);
    a.doors.push_back({ 1, 99, true });
    a.step(0.1f);
    EXPECT_EQ(a.pressureOf(99), 0.0f);
    EXPECT_EQ(a.pressureOf(1), 1.0f);
}

TEST(StationAirStep, EnsureAirScansRoomsAndCore) {
    Plot p;
    for (int z = 0; z < 5; ++z)
        for (int y = 0; y < 5; ++y)
            for (int x = 0; x < 5; ++x)
                if (x == 0 || y == 0 || z == 0 || x == 4 || y == 4 || z == 4) p.place(Part{ PartType::Cube, { x, y, z }, 0, 0 });
    Station s;
    PlotAir& pa = EnsureAir(s, p); // fresh scan
    EXPECT_TRUE(pa.seen);
    EXPECT_FALSE(pa.hasCore); // no StationCore: not supplied
    ASSERT_EQ(pa.rooms.size(), 1u);
    EXPECT_FLOAT_EQ(pa.pressure[0], 1.0f); // a fresh scan starts at 1 atm
    ASSERT_GE(p.place(Part{ PartType::StationCore, { 1, 1, 1 }, 0, 0 }), 0); // 2x2x2 core inside the room
    PlotAir& again = EnsureAir(s, p); // version bumped: rescanned
    EXPECT_TRUE(again.hasCore);
}

TEST(StationAirStep, ADestroyedWallBreachesAndRepairBringsAnEmptyRoomThatRefills) {
    Plot p;
    for (int z = 0; z < 5; ++z)
        for (int y = 0; y < 5; ++y)
            for (int x = 0; x < 5; ++x)
                if (x == 0 || y == 0 || z == 0 || x == 4 || y == 4 || z == 4) p.place(Part{ PartType::Cube, { x, y, z }, 0, 0 });
    ASSERT_GE(p.place(Part{ PartType::StationCore, { 1, 1, 1 }, 0, 0 }), 0);
    Station s;
    ASSERT_EQ(EnsureAir(s, p).rooms.size(), 1u);
    const int wall = p.partAt({ 3, 0, 3 }); // open air behind it (the core covers cells 1..2)
    const uint32_t version = p.version;
    Rocket_DamagePart(p, wall, 1.0f); // no other edit
    EXPECT_EQ(p.version, version);
    EXPECT_TRUE(EnsureAir(s, p).rooms.empty());
    Rocket_DamagePart(p, wall, -1.0f); // repaired
    PlotAir& pa = EnsureAir(s, p);
    ASSERT_EQ(pa.rooms.size(), 1u);
    EXPECT_EQ(pa.pressure[0], 0.0f);
    Station_StepRoomAir(pa.pressure[0], 1.0f, pa.hasCore);
    EXPECT_GT(pa.pressure[0], 0.0f);
}

TEST(StationAirStep, ADestroyedCoreDoesNotRefill) {
    Plot p;
    const int core = p.place(Part{ PartType::StationCore, { 0, 0, 0 }, 0, 0 });
    ASSERT_GE(core, 0);
    Station s;
    EXPECT_TRUE(EnsureAir(s, p).hasCore);
    Rocket_DamagePart(p, core, 0.5f); // hurt, still working
    EXPECT_TRUE(EnsureAir(s, p).hasCore);
    Rocket_DamagePart(p, core, 0.5f);
    EXPECT_FALSE(EnsureAir(s, p).hasCore);
    Rocket_DamagePart(p, core, -1.0f);
    EXPECT_TRUE(EnsureAir(s, p).hasCore);
}

namespace {
// A station core plot with one docking port at cell (4,0,0), and the port's cell centre.
void CoreAndPort(Plot& p, uint8_t orient, uint8_t material) {
    ASSERT_GE(p.place(Part{ PartType::StationCore, { 0, 0, 0 }, 0, 0 }), 0);
    Part port{ PartType::DockingPort, { 0, 0, 0 }, orient, material };
    port.origin = Plot::SingleCellOrigin(port, { 4, 0, 0 });
    ASSERT_GE(p.place(port), 0);
}
const Vector3 kPortAt{ 4.5f * kCellSize, 0.5f * kCellSize, 0.5f * kCellSize };
Vector3 FromPort(float x, float y, float z) { return Vector3Add(kPortAt, { x, y, z }); }
}

TEST(StationDockPort, OpenPortTakesAShipInFrontWithinRange) {
    Plot p;
    CoreAndPort(p, 0, 1);
    EXPECT_EQ(PlotDockPort(p, FromPort(0, 0, 10), 40.0), DockPortCheck::Open);
    EXPECT_EQ(PlotDockPort(p, FromPort(0, 0, -10), 40.0), DockPortCheck::Refused); // behind it
    EXPECT_EQ(PlotDockPort(p, FromPort(0, 0, 50), 40.0), DockPortCheck::Refused);  // too far
}

TEST(StationDockPort, FacingFollowsOrient) {
    Plot p;
    CoreAndPort(p, (uint8_t)RotateOrientation(0, 1), 1); // +z turned to +x
    EXPECT_EQ(PlotDockPort(p, FromPort(10, 0, 0), 40.0), DockPortCheck::Open);
    EXPECT_EQ(PlotDockPort(p, FromPort(-10, 0, 0), 40.0), DockPortCheck::Refused);
}

TEST(StationDockPort, SealedOrDestroyedPortRefuses) {
    Plot sealed;
    CoreAndPort(sealed, 0, 0);
    EXPECT_EQ(PlotDockPort(sealed, FromPort(0, 0, 10), 40.0), DockPortCheck::Refused);
    Plot broken;
    CoreAndPort(broken, 0, 1);
    broken.damage[broken.partAt({ 4, 0, 0 })] = 1.0f;
    EXPECT_EQ(PlotDockPort(broken, FromPort(0, 0, 10), 40.0), DockPortCheck::Refused);
}

TEST(StationDockPort, NoPortsOrNoCoreKeepsThePlainRules) {
    Plot bare;
    ASSERT_GE(bare.place(Part{ PartType::StationCore, { 0, 0, 0 }, 0, 0 }), 0);
    EXPECT_EQ(PlotDockPort(bare, FromPort(0, 0, 10), 40.0), DockPortCheck::NoPorts);
    Plot ship; // a docked rocket's plot: its port is not the station's
    ASSERT_GE(ship.place(Part{ PartType::DockingPort, { 4, 0, 0 }, 0, 0 }), 0);
    EXPECT_EQ(PlotDockPort(ship, FromPort(0, 0, 10), 40.0), DockPortCheck::NoPorts);
}

TEST(StationModules, HatchSeparatesModules) {
    Plot p; // a 9 x 2 x 2 cell corridor: storage at one end, power at the other, a hatch across the middle
    ASSERT_GE(p.place(Part{ PartType::StationStorage, { -1, 1, 1 }, 0, 0 }), 0);
    ASSERT_GE(p.place(Part{ PartType::StationPower, { 10, 1, 1 }, 0, 0 }), 0);
    const int hatch = p.place(Part{ PartType::Hatch, { 5, 1, 1 }, 0, 0 });
    ASSERT_GE(hatch, 0);
    for (int z = 0; z < 4; ++z)
        for (int y = 0; y < 4; ++y)
            for (int x = 0; x < 11; ++x)
                if (x == 0 || y == 0 || z == 0 || x == 10 || y == 3 || z == 3) p.place(Part{ PartType::Cube, { x, y, z }, 0, 0 });
    std::vector<StationModule> m = FindModules(p, Station_FindRooms(p));
    ASSERT_EQ(m.size(), 2u);
    EXPECT_EQ(m[0].storages + m[1].storages, 1);
    EXPECT_EQ(m[0].powers + m[1].powers, 1);
    EXPECT_EQ(m[0].storages + m[0].powers, 1);
    p.parts[hatch].material = 1; // open: one room holding both
    m = FindModules(p, Station_FindRooms(p));
    ASSERT_EQ(m.size(), 1u);
    EXPECT_EQ(m[0].storages, 1);
    EXPECT_EQ(m[0].powers, 1);
}

TEST(StationModules, HabitatCountsOnceAndPlainRoomIsNoModule) {
    Plot p;
    auto shell = [&] {
        for (int z = 0; z < 5; ++z)
            for (int y = 0; y < 5; ++y)
                for (int x = 0; x < 5; ++x)
                    if (x == 0 || y == 0 || z == 0 || x == 4 || y == 4 || z == 4) p.place(Part{ PartType::Cube, { x, y, z }, 0, 0 });
    };
    shell();
    EXPECT_TRUE(FindModules(p, Station_FindRooms(p)).empty());
    p = Plot();
    ASSERT_GE(p.place(Part{ PartType::StationHabitat, { 0, 1, 1 }, 0, 0 }), 0); // in the wall, several cells on the room
    shell();
    const std::vector<StationModule> m = FindModules(p, Station_FindRooms(p));
    ASSERT_EQ(m.size(), 1u);
    EXPECT_EQ(m[0].habitats, 1);
}

TEST(DockAid, HeadOnApproach) {
    DockAid aid = ComputeDockAid(DVec3(0.0, 0.0, 100.0), DVec3(0.0, 0.0, -2.0), DVec3(0.0, 0.0, 1.0), DVec3(0.0, 0.0, -1.0));
    EXPECT_NEAR(aid.range, 100.0, 1e-9);
    EXPECT_NEAR(aid.closingSpeed, 2.0, 1e-9);
    EXPECT_NEAR(aid.lateralSpeed, 0.0, 1e-9);
    EXPECT_NEAR(aid.closestApproach, 0.0, 1e-9);
    EXPECT_NEAR(aid.timeToClosest, 50.0, 1e-9);
    EXPECT_NEAR(aid.alignmentDeg, 0.0, 1e-9);
}

TEST(DockAid, Miss) {
    DockAid aid = ComputeDockAid(DVec3(100.0, 0.0, 0.0), DVec3(-2.0, 1.0, 0.0), DVec3(0.0, 0.0, 1.0), DVec3(0.0, 0.0, -1.0));
    EXPECT_NEAR(aid.closingSpeed, 2.0, 1e-9);
    EXPECT_NEAR(aid.lateralSpeed, 1.0, 1e-9);
    EXPECT_NEAR(aid.timeToClosest, 40.0, 1e-9);
    EXPECT_NEAR(aid.closestApproach, 44.72135954999579, 1e-9);
}

TEST(DockAid, MovingApart) {
    DockAid aid = ComputeDockAid(DVec3(0.0, 0.0, 100.0), DVec3(0.0, 0.0, 3.0), DVec3(0.0, 0.0, 1.0), DVec3(0.0, 0.0, -1.0));
    EXPECT_NEAR(aid.closingSpeed, -3.0, 1e-9);
    EXPECT_NEAR(aid.timeToClosest, 0.0, 1e-9);
    EXPECT_NEAR(aid.closestApproach, 100.0, 1e-9);
}

TEST(DockAid, NotMoving) {
    DockAid aid = ComputeDockAid(DVec3(100.0, 0.0, 0.0), DVec3(0.0, 0.0, 0.0), DVec3(0.0, 0.0, 1.0), DVec3(0.0, 0.0, -1.0));
    EXPECT_NEAR(aid.closingSpeed, 0.0, 1e-9);
    EXPECT_NEAR(aid.lateralSpeed, 0.0, 1e-9);
    EXPECT_NEAR(aid.timeToClosest, 0.0, 1e-9);
    EXPECT_NEAR(aid.closestApproach, 100.0, 1e-9);
}

TEST(DockAid, Misaligned) {
    DockAid aid1 = ComputeDockAid(DVec3(100.0, 0.0, 0.0), DVec3(0.0, 0.0, 0.0), DVec3(0.0, 0.0, 1.0), DVec3(0.0, 1.0, 0.0));
    EXPECT_NEAR(aid1.alignmentDeg, 90.0, 1e-9);
    DockAid aid2 = ComputeDockAid(DVec3(100.0, 0.0, 0.0), DVec3(0.0, 0.0, 0.0), DVec3(0.0, 0.0, 1.0), DVec3(0.0, 0.0, 1.0));
    EXPECT_NEAR(aid2.alignmentDeg, 180.0, 1e-9);
}

TEST(StationName, DistinctAndKeptAcrossSaveAndLoad) {
    Scene& world = UnitTest::FieldOnlyScene();
    auto parent = std::make_unique<Planetoid>("terra", DVec3(0, 0, 0), Vector3{0, 0, 0}, 1.0f, 42u, 1000.0f);
    Planetoid* par = parent.get();
    world.objects.push_back(std::move(parent));
    Station_Init(&world);
    const double mu = (double)par->surfaceGravity * (double)par->gravityRadius * (double)par->gravityRadius;
    const Quaternion identity = { 0.0f, 0.0f, 0.0f, 1.0f };
    const double r = 20000.0; // m from the parent
    const double v = std::sqrt(mu / r); // circular orbit
    Planetoid* first = Station_Create(world, *par, DVec3(20000, 0, 0), Vector3{0, (float)v, 0}, identity, 10.0f);
    Planetoid* second = Station_Create(world, *par, DVec3(0, 20000, 0), Vector3{-(float)v, 0, 0}, identity, 10.0f);
    ASSERT_NE(first, nullptr);
    ASSERT_NE(second, nullptr);
    const uint64_t firstId = first->netId, secondId = second->netId;
    const std::string firstName = first->name, secondName = second->name;
    EXPECT_NE(firstName, secondName);
    EXPECT_NE(firstName, "station");
    EXPECT_NE(secondName, "station");
    EXPECT_EQ(firstName, "station-" + std::to_string(NetId_Value(firstId)));
    EXPECT_EQ(secondName, "station-" + std::to_string(NetId_Value(secondId)));
    FILE* f = tmpfile();
    ASSERT_NE(f, nullptr);
    Station_Save(f);
    fflush(f);
    Station_Reset();
    rewind(f);
    char tok[128] = {};
    while (fscanf(f, " %127s", tok) == 1) Station_LoadLine(tok, f);
    fclose(f);
    EXPECT_EQ(Station_Count(), 2);
    for (const auto& [id, want] : std::vector<std::pair<uint64_t, std::string>>{ { firstId, firstName }, { secondId, secondName } }) {
        Planetoid* found = nullptr;
        for (auto& o : world.objects) if (auto* p = dynamic_cast<Planetoid*>(o.get()); p && p->netId == id) found = p;
        ASSERT_NE(found, nullptr) << "netId " << id;
        EXPECT_EQ(found->name, want);
    }
    Station_Reset();
    for (auto it = world.objects.begin(); it != world.objects.end(); ++it)
        if (auto* p = dynamic_cast<Planetoid*>(it->get()); p && p->name == "terra") { world.objects.erase(it); break; }
}

TEST(DockAid, Tolerance) {
    DockAid aid = ComputeDockAid(DVec3(0.0, 0.0, 100.0), DVec3(0.0, 0.0, -0.3), DVec3(0.0, 0.0, 1.0), DVec3(0.0, 0.0, -1.0));
    EXPECT_TRUE(DockWithinTolerance(aid, 100.0, 0.5, 0.1, 5.0));
    EXPECT_FALSE(DockWithinTolerance(aid, 50.0, 0.5, 0.1, 5.0));
    DockAid aid2 = ComputeDockAid(DVec3(0.0, 0.0, 100.0), DVec3(0.0, 0.0, 3.0), DVec3(0.0, 0.0, 1.0), DVec3(0.0, 0.0, -1.0));
    EXPECT_FALSE(DockWithinTolerance(aid2, 100.0, 0.5, 0.1, 5.0));
    DockAid aid3 = ComputeDockAid(DVec3(100.0, 100.0, 0.0), DVec3(0.0, 0.0, 0.0), DVec3(0.0, 0.0, 1.0), DVec3(0.0, 1.0, 0.0));
    EXPECT_FALSE(DockWithinTolerance(aid3, 100.0, 0.5, 0.1, 5.0));
}

TEST(Kepler, CircularReturnsAfterPeriod) {
    KeplerOrbit o;
    ASSERT_TRUE(Kepler_Elements(1e6, DVec3(10000, 0, 0), DVec3(0, 10, 0), 0.0, o));
    EXPECT_DOUBLE_EQ(o.a, 10000.0);
    EXPECT_LT(o.e, 1e-9);
    DVec3 r, v;
    Kepler_State(o, 2.0 * M_PI * 1000.0, r, v);
    EXPECT_LT((r - DVec3(10000, 0, 0)).length(), 1e-3);
    EXPECT_LT((v - DVec3(0, 10, 0)).length(), 1e-6);
}

TEST(Kepler, EllipticalPeriapsisAndApoapsis) {
    // r=10000 at half circular speed is apoapsis: a = 10000/(1+e) with e = 1 - v^2*r/mu = 0.75,
    // so a = 5714.285714..., periapsis a(1-e) = 1428.571428... on the opposite side after half a period.
    KeplerOrbit o;
    ASSERT_TRUE(Kepler_Elements(1e6, DVec3(10000, 0, 0), DVec3(0, 5, 0), 0.0, o));
    EXPECT_NEAR(o.e, 0.75, 1e-9);
    EXPECT_NEAR(o.a, 5714.285714285714, 1e-6);
    DVec3 r, v;
    Kepler_State(o, M_PI * sqrt(o.a * o.a * o.a / 1e6), r, v);
    EXPECT_LT((r - DVec3(-1428.5714285714287, 0, 0)).length(), 1e-3);
}

TEST(Kepler, HighEccentricityStartReproduced) {
    KeplerOrbit o;
    ASSERT_TRUE(Kepler_Elements(1e6, DVec3(10000, 0, 0), DVec3(13.4, 1, 0), 0.0, o));
    EXPECT_GT(o.e, 0.998);
    EXPECT_LT(o.e, 1.0);
    EXPECT_NEAR(o.a, 51440.5, 1.0);
    DVec3 r, v;
    Kepler_State(o, 0.0, r, v);
    EXPECT_LT((r - DVec3(10000, 0, 0)).length(), 1e-3);
    EXPECT_LT((v - DVec3(13.4, 1, 0)).length(), 1e-4);
}

TEST(Kepler, HighEccentricityDescendingStartReproduced) {
    KeplerOrbit o;
    ASSERT_TRUE(Kepler_Elements(1e6, DVec3(10000, 0, 0), DVec3(-10, 1, 0), 0.0, o));
    EXPECT_GT(o.e, 0.99);
    EXPECT_LT(o.e, 1.0);
    DVec3 r, v;
    Kepler_State(o, 0.0, r, v);
    EXPECT_LT((r - DVec3(10000, 0, 0)).length(), 1e-3);
    EXPECT_LT((v - DVec3(-10, 1, 0)).length(), 1e-4);
}

TEST(Kepler, HighEccentricityLargeTimePeriapsis) {
    KeplerOrbit o;
    ASSERT_TRUE(Kepler_Elements(1e6, DVec3(10000, 0, 0), DVec3(-10, 1, 0), 0.0, o));
    EXPECT_GT(o.e, 0.8);
    // -M0/n reaches periapsis (M=0, E=0); adding 10 whole periods must give the same state.
    const double t = -o.M0 / o.n + 10.0 * (2.0 * M_PI / o.n);
    DVec3 r, v;
    Kepler_State(o, t, r, v);
    EXPECT_LT((r - o.P * (o.a * (1.0 - o.e))).length(), 1e-3);
    EXPECT_LT((v - o.Q * (o.n * o.a / (1.0 - o.e) * std::sqrt(1.0 - o.e * o.e))).length(), 1e-4);
}

TEST(Kepler, EscapeIsNotBound) {
    KeplerOrbit o;
    EXPECT_FALSE(Kepler_Elements(1e6, DVec3(10000, 0, 0), DVec3(0, 15, 0), 0.0, o));
}
#endif
