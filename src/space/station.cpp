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
#include "rocket.h"

#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstring>
#include <memory>
#include <string>
#include <unordered_set>
#include <vector>

namespace {
    // (#1275) The rooms of one plot and their air (atm), rebuilt when the plot's version changes. Air is not saved: a first
    // scan starts at 1 atm only when the station's reserve is positive; a wall that is gone is the breach (stationvolumes.h).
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
        float reserve = 0.0f;     // (#1275) air reserve, m^3 at 1 atm: rooms refill from it; canisters fill it (saved)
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

    // Elements from a state (r, v relative to the parent); false if not a bound orbit.
    bool Elements(Station& s, const DVec3& r, const DVec3& v, double now) {
        const double rl = r.length(), v2 = Dot(v, v);
        const double energy = 0.5 * v2 - s.mu / rl;
        if (energy >= 0.0 || rl < 1.0) return false;
        const DVec3 h = Cross(r, v);
        const double hl = h.length();
        if (hl < 1e-9) return false;
        const DVec3 ev = Scale(Cross(v, h), 1.0 / s.mu) - Scale(r, 1.0 / rl);
        s.e = std::min(ev.length(), 0.99);
        s.a = -s.mu / (2.0 * energy);
        s.P = s.e > 1e-7 ? Scale(ev, 1.0 / ev.length()) : Scale(r, 1.0 / rl);
        s.Q = Cross(Scale(h, 1.0 / hl), s.P);
        const double nu = atan2(Dot(r, s.Q), Dot(r, s.P));
        const double E = 2.0 * atan(sqrt((1.0 - s.e) / (1.0 + s.e)) * tan(nu / 2.0));
        s.M0 = E - s.e * sin(E);
        s.n = sqrt(s.mu / (s.a * s.a * s.a));
        s.t0 = now;
        return true;
    }

    void State(const Station& s, double t, DVec3& r, DVec3& v) {
        const double M = s.M0 + s.n * (t - s.t0);
        double E = M;
        for (int k = 0; k < 10; ++k) E -= (E - s.e * sin(E) - M) / (1.0 - s.e * cos(E));
        const double b = s.a * sqrt(1.0 - s.e * s.e);
        const double x = s.a * (cos(E) - s.e), y = b * sin(E);
        const double f = s.n * s.a / (1.0 - s.e * cos(E));
        r = Scale(s.P, x) + Scale(s.Q, y);
        v = Scale(s.P, -f * sin(E)) + Scale(s.Q, f * sqrt(1.0 - s.e * s.e) * cos(E));
    }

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
            std::vector<float> pressure = Station_CarryPressure(pa.rooms, pa.pressure, rooms, !pa.seen && s.reserve > 0.0f); // a first scan invents no air for an empty reserve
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
                    Station_StepRoomAir(pa.pressure[i], (float)dt, pa.hasCore, pa.rooms[i].volume, it->reserve);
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

float Station_AirReserve(const Planetoid& body) {
    for (const Station& s : stations) if (s.body == body.id) return s.reserve;
    return 0.0f;
}

bool Station_NoAir(const Planetoid& body) {
    for (Station& s : stations) {
        if (s.body != body.id) continue;
        if (s.reserve > 0.0f) return false;
        if (body.plots) // an empty reserve still leaves a pressurised room breathable: no warning for it
            for (auto& plot : body.plots->plots) {
                PlotAir& pa = EnsureAir(s, *plot);
                for (float p : pa.pressure) if (p >= 0.5f) return false;
            }
        return true;
    }
    return false;
}

float Station_AddAir(Planetoid& body, float m3) {
    for (Station& s : stations) {
        if (s.body != body.id) continue;
        const float added = std::max(0.0f, std::min(m3, Rocket_StationAirCapacity() - s.reserve));
        s.reserve += added;
        return added;
    }
    return 0.0f;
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
        fprintf(f, "station_reserve %.2f\n", s.reserve); // (#1275)
    }
}

bool Station_LoadLine(const char* tok, FILE* f) {
    if (strcmp(tok, "station_id") == 0) { // the station loaded last (#317)
        unsigned long long id = 0;
        if (fscanf(f, " %llu", &id) == 1 && id != 0 && lastStationLoaded && !stations.empty())
            if (Planetoid* b = Body(stations.back().body)) { b->netId = id; NetId_Note(id); b->name = Station_Name((NetId)id); }
        return true;
    }
    if (strcmp(tok, "station_reserve") == 0) { // (#1275) the station loaded last
        float m3 = 0.0f;
        if (fscanf(f, " %f", &m3) == 1 && lastStationLoaded && !stations.empty())
            stations.back().reserve = m3 > 0.0f ? std::min(m3, Rocket_StationAirCapacity()) : 0.0f;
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
    s.reserve = Rocket_StationAirCapacity(); // (#1275) a save without a "station_reserve" line loads full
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

void Station_Init(Scene* world) { gScene = world; }

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "unit_helpers.h"
#include "stationair.h"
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
    s.reserve = 1.0f; // a loaded station with reserve: the fresh scan starts at 1 atm
    PlotAir& pa = EnsureAir(s, p); // fresh scan
    EXPECT_TRUE(pa.seen);
    EXPECT_FALSE(pa.hasCore); // no StationCore: not supplied
    ASSERT_EQ(pa.rooms.size(), 1u);
    EXPECT_FLOAT_EQ(pa.pressure[0], 1.0f); // a fresh scan starts at 1 atm
    ASSERT_GE(p.place(Part{ PartType::StationCore, { 1, 1, 1 }, 0, 0 }), 0); // 2x2x2 core inside the room
    PlotAir& again = EnsureAir(s, p); // version bumped: rescanned
    EXPECT_TRUE(again.hasCore);
}

TEST(StationAirStep, FreshScanIsEmptyWithEmptyReserve) {
    auto shell = [] {
        Plot p;
        for (int z = 0; z < 5; ++z)
            for (int y = 0; y < 5; ++y)
                for (int x = 0; x < 5; ++x)
                    if (x == 0 || y == 0 || z == 0 || x == 4 || y == 4 || z == 4) p.place(Part{ PartType::Cube, { x, y, z }, 0, 0 });
        return p;
    };
    Plot p = shell();
    Station s; // reserve 0.0f: a newly founded station
    PlotAir& pa = EnsureAir(s, p);
    ASSERT_EQ(pa.rooms.size(), 1u);
    EXPECT_FLOAT_EQ(pa.pressure[0], 0.0f); // no air invented
    Plot p2 = shell();
    Station s2;
    s2.reserve = 10.0f; // a load with a positive reserve
    PlotAir& pa2 = EnsureAir(s2, p2);
    ASSERT_EQ(pa2.rooms.size(), 1u);
    EXPECT_FLOAT_EQ(pa2.pressure[0], 1.0f);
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
    float reserve = 100.0f;
    Station_StepRoomAir(pa.pressure[0], 1.0f, pa.hasCore, pa.rooms[0].volume, reserve);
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

TEST(StationReserve, AddAirClampsAndTheLineSetsIt) { // (#1275; no Scene: the station is pushed by hand)
    Planetoid body("station", DVec3(0, 0, 0), std::make_shared<EmptyField>(6.0f), 6.0f);
    Station s;
    s.body = body.id;
    stations.push_back(s);
    const float cap = Rocket_StationAirCapacity();
    ASSERT_GT(cap, 0.0f);
    EXPECT_EQ(Station_AirReserve(body), 0.0f); // a new station starts empty
    EXPECT_EQ(Station_AddAir(body, 10.0f), 10.0f);
    EXPECT_EQ(Station_AddAir(body, cap), cap - 10.0f); // only what fits
    EXPECT_EQ(Station_AirReserve(body), cap);
    FILE* f = tmpfile();
    ASSERT_NE(f, nullptr);
    fputs(" 12.50\n", f);
    rewind(f);
    lastStationLoaded = true;
    EXPECT_TRUE(Station_LoadLine("station_reserve", f));
    EXPECT_EQ(Station_AirReserve(body), 12.5f);
    fclose(f);
    lastStationLoaded = false;
    stations.pop_back();
}

TEST(StationNoAir, BreathableRoomWithEmptyReserveIsNotNoAir) {
    Planetoid body("station", DVec3(0, 0, 0), std::make_shared<EmptyField>(6.0f), 6.0f);
    body.plots = std::make_unique<PlotSet>();
    Plot p;
    for (int z = 0; z < 5; ++z)
        for (int y = 0; y < 5; ++y)
            for (int x = 0; x < 5; ++x)
                if (x == 0 || y == 0 || z == 0 || x == 4 || y == 4 || z == 4) p.place(Part{ PartType::Cube, { x, y, z }, 0, 0 });
    body.plots->plots.push_back(std::make_unique<Plot>(std::move(p)));
    Station s;
    s.body = body.id; // reserve 0.0f
    stations.push_back(s);
    Plot* plot = body.plots->plots.front().get();
    ASSERT_EQ(EnsureAir(stations.back(), *plot).rooms.size(), 1u);
    stations.back().air[plot->id].pressure[0] = 0.8f;
    EXPECT_FALSE(Station_NoAir(body)); // breathable room: no warning despite the empty reserve
    stations.back().air[plot->id].pressure[0] = 0.4f;
    EXPECT_TRUE(Station_NoAir(body)); // below half an atmosphere: warning
    stations.pop_back();
}

TEST(StationNoAir, EmptyStationWarnsLoadedDoesNot) {
    Planetoid body("station", DVec3(0, 0, 0), std::make_shared<EmptyField>(6.0f), 6.0f);
    Planetoid plain("plain", DVec3(0, 0, 0), std::make_shared<EmptyField>(6.0f), 6.0f);
    EXPECT_FALSE(Station_NoAir(plain)); // not a station
    Station s;
    s.body = body.id;
    stations.push_back(s);
    EXPECT_TRUE(Station_NoAir(body)); // a new station starts empty
    Station_AddAir(body, 10.0f);
    EXPECT_FALSE(Station_NoAir(body));
    stations.pop_back();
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
#endif
