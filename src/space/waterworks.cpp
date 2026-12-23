#include "waterworks.h"
#include "factory.h"
#include "fluid.h"
#include "pipetanknet.h"
#include "plots.h"
#include "world.h"
#include "worldtypes.h"
#include "plantedfault.h"

#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <string>
#include <tuple>

namespace {
    double accum = 0.0;
    WaterworksStats stats;
    double flowClock = 0.0; // (#5253) sim seconds, for the hold below
    std::map<std::pair<uint64_t, uint32_t>, double> flowUntil; // (#5253) plots whose pumps moved water lately: until when
    // (#5253) How long one delivery counts as flowing: the pump's cycle plus a margin (machine_recipes.txt: water pump 40
    // ticks; rotary pump 500 ticks at its rated 32 RPM, longer on a slower shaft, 8 RPM the least). Hand pump: each pass.
    float FlowHold(PartType pump, float rpm) {
        if (pump == PartType::HandPump) return 1.0f;
        if (pump == PartType::RotaryPump) return 25.0f * 32.0f / std::max(8.0f, fabsf(rpm)) + 3.0f;
        return 4.0f;
    }
    void NoteFlow(uint64_t body, uint32_t plot, float hold) {
        double& until = flowUntil[{ body, plot }];
        until = std::max(until, flowClock + hold);
    }
    std::unordered_map<std::string, float> handPumped; // "body/plot/part" -> m^3 pumped by hand since the last pass (#280)
    std::string HandKey(uint64_t body, uint32_t plot, int part) { return std::to_string(body) + "/" + std::to_string(plot) + "/" + std::to_string(part); }
    inline int64_t CellKey(Int3 c) { return PipeTankNet_CellKey({ c.x, c.y, c.z }); }
    // The sinks one pump reaches, each part once, ascending part index. tank: the lowest cell key of the first network it
    // touches (pumps on one network share it), or -1 - part for sinks against the pump alone.
    struct PumpRoute { int pump; std::vector<int> outlets, tanks; int64_t tank = 0; };
    struct PlotScan { // (#3564) per-plot scan cache: a plot is rescanned only when its version changed
        uint32_t version = 0xFFFFFFFFu; // the plot version the scan was built from
        uint64_t mix = 0;               // body id and plot id mixed; used only for pruning
        std::vector<PumpRoute> routes; // one per pump, in part order
    };
    std::map<std::pair<uint64_t, uint32_t>, PlotScan> plotScans; // key (body id, plot id): neither is reused in a process
    // (#3682) What each network's tank keeps between passes (under a litre per sink tank plus a fill unit; not saved).
    struct NetTank { PipeTank tank; int64_t residue = 0; };
    std::map<std::tuple<uint64_t, uint32_t, int64_t>, NetTank> netTanks; // body, plot, PumpRoute::tank

    // (#3682) Every world-water call of the pipes, in whole fill units of a 0.25 m cell (kPipeTankCellUnitMl / 255 ml). The
    // half unit keeps the fluid sim's float -> units truncation from losing one.
    constexpr double kUnitM3 = kPipeTankCellUnitMl * 1e-6 / kPipeTankFillUnitsPerCell;
    float UnitsToM3(int64_t units) { return (float)((units + 0.5) * kUnitM3); }
    int64_t M3ToUnits(double m3) { return (int64_t)floor(m3 / kUnitM3 + 0.25); }
    int64_t TakeUnits(Planetoid& body, Vector3 at, int64_t units) {
        if (units <= 0) return 0;
        // +-2.5 m: the reach 1 m cells gave a 1.6 m radius (cells to +-2, reaching 2.5 m; W4c)
        return std::min(units, M3ToUnits(Fluid::Take(body, at, UnitsToM3(units), 2.5f)));
    }
    void PourUnits(Planetoid& body, Vector3 at, int64_t units) {
        if (units > 0) Fluid::Pour(body, at, UnitsToM3(units));
    }
}

namespace {
    // (#3682) Network membership is the shared pipe component (PipeTankNet_BuildCells): a pump reaches the sinks face-joined
    // to its own cells or to any pipe network its cells touch. Sinks never carry water on to further pipes.
    void RouteNetworks(const Plot& pl, std::vector<PumpRoute>& routes, const std::vector<CInt3>& pipeCells,
                       const std::unordered_map<int64_t, int>& outlets, const std::unordered_map<int64_t, int>& tanks) {
        if (routes.empty()) return;
        const std::vector<PipeTankNetwork> nets = PipeTankNet_BuildCells(pipeCells);
        std::unordered_map<int64_t, int> netOf; // pipe cell key -> network
        for (int n = 0; n < (int)nets.size(); ++n)
            for (int64_t key : nets[n].runIds) netOf[key] = n;
        const int d[6][3] = { { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };
        std::vector<PumpRoute> netSinks(nets.size(), PumpRoute{ -1, {}, {} });
        // What touches `key`'s cell: sinks into `to`, pipe networks into `joined` (nullable).
        const auto touch = [&](Int3 c, PumpRoute& to, std::set<int>* joined) {
            for (auto& o : d) {
                const int64_t k = CellKey({ c.x + o[0], c.y + o[1], c.z + o[2] });
                if (auto it = outlets.find(k); it != outlets.end()) to.outlets.push_back(it->second);
                else if (auto t = tanks.find(k); t != tanks.end()) to.tanks.push_back(t->second);
                else if (auto p = netOf.find(k); joined && p != netOf.end()) joined->insert(p->second);
            }
        };
        for (const CInt3& c : pipeCells) touch({ c.x, c.y, c.z }, netSinks[netOf[CellKey({ c.x, c.y, c.z })]], nullptr);
        std::vector<std::pair<Int3, CellShape>> fp;
        const auto unique = [](std::vector<int>& v) { std::sort(v.begin(), v.end()); v.erase(std::unique(v.begin(), v.end()), v.end()); };
        for (PumpRoute& r : routes) {
            std::set<int> joined;
            Plot::Footprint(pl.parts[r.pump], fp);
            for (auto& c : fp) touch(c.first, r, &joined);
            r.tank = joined.empty() ? -1 - (int64_t)r.pump : nets[*joined.begin()].runIds.front();
            for (int n : joined) {
                r.outlets.insert(r.outlets.end(), netSinks[n].outlets.begin(), netSinks[n].outlets.end());
                r.tanks.insert(r.tanks.end(), netSinks[n].tanks.begin(), netSinks[n].tanks.end());
            }
            unique(r.outlets);
            unique(r.tanks);
        }
    }
}

WaterworksScanStats& Waterworks_ScanStats() { static WaterworksScanStats s; return s; } // (#3564)

void Waterworks_Update(Scene& world, float dt) {
    accum += dt;
    flowClock += dt;
    if (accum < 0.5) return;
    accum = 0.0;
    stats.pumps = stats.networks = stats.outlets = stats.dry = 0;
    std::vector<std::pair<Int3, CellShape>> fp;
    std::unordered_set<uint64_t> live; // (#3564) mixes of the (body, plot) pairs this pass saw
    for (auto& obj : world.objects) {
        Planetoid* body = dynamic_cast<Planetoid*>(obj.get());
        if (!body || !body->plots) continue;
        for (auto& pl : body->plots->plots) {
            PROFILE_SCOPE("waterworks scan"); // (#3564) this plot's part scan (covers its pipe networks too)
            // (#3564) version gate: the scan is cached per plot; rebuild only when the version changed.
            const uint64_t mix = body->id * 0x9E3779B97F4A7C15ull + pl->id;
            live.insert(mix);
            PlotScan& sc = plotScans[{ body->id, pl->id }];
            if (sc.version != pl->version) {
                sc.routes.clear();
                std::vector<CInt3> pipeCells;
                std::unordered_map<int64_t, int> outlets, tanks; // cell -> part index
                for (int i = 0; i < (int)pl->parts.size(); ++i) {
                    ++Waterworks_ScanStats().waterworksPartsScanned; // (#3564) every part the scan actually looks at
                    const Part& part = pl->parts[i];
                    if (IsWaterPump(part.type)) sc.routes.push_back({ i, {}, {} }); // (#1734, #3004) every pump type
                    else if (part.type == PartType::Pipe || part.type == PartType::Outlet) {
                        Plot::Footprint(part, fp);
                        for (auto& c : fp) {
                            if (part.type == PartType::Pipe) pipeCells.push_back({ c.first.x, c.first.y, c.first.z });
                            else outlets[CellKey(c.first)] = i;
                        }
                    } else if (Factory::TakesWater(part.type, part.material)) { // (#2260: fluid input hatches too)
                        Plot::Footprint(part, fp);
                        for (auto& c : fp) tanks[CellKey(c.first)] = i;
                    }
                }
                RouteNetworks(*pl, sc.routes, pipeCells, outlets, tanks);
                sc.version = pl->version;
                sc.mix = mix;
            }
            for (const PumpRoute& route : sc.routes) {
                const int pump = route.pump;
                ++stats.pumps;
                Plot::Footprint(pl->parts[pump], fp);
                std::vector<Int3> pumpCells;
                Vector3 bottom = { 0, 0, 0 };
                int minY = INT32_MAX;
                for (auto& c : fp) { pumpCells.push_back(c.first); minY = std::min(minY, c.first.y); }
                int nb = 0;
                for (const Int3& c : pumpCells) if (c.y == minY) { bottom = Vector3Add(bottom, { (float)c.x, (float)c.y, (float)c.z }); ++nb; }
                bottom = Vector3Scale(bottom, 1.0f / std::max(1, nb));
                // Hand pumping since the last pass is used now or dropped: never banked while nothing takes it (#280 review).
                const bool byHand = pl->parts[pump].type == PartType::HandPump;
                float handM3 = 0.0f;
                if (byHand) { auto it = handPumped.find(HandKey(body->id, pl->id, pump)); if (it != handPumped.end()) { handM3 = it->second; handPumped.erase(it); } }
                // Boilers take only the room left in their tanks (#229 review): a full boiler is not a sink, so the
                // world's water is never pumped into nothing.
                std::vector<std::pair<int, int>> tankRooms; // part, litres of room
                for (int part : route.tanks) {
                    const int r = Factory::TankRoom(body->id, pl->id, part);
                    if (r >= 100) tankRooms.push_back({ part, r });
                }
                if (route.outlets.empty() && tankRooms.empty()) continue; // nowhere to send it: the pump fills up and stops
                ++stats.networks;
                const std::vector<int>& outParts = route.outlets;
                stats.outlets += (int)outParts.size();
                const int units = byHand ? (int)ceilf(handM3 / kWaterPerUnit) : Factory::PumpWater(body->id, pl->id, pump); // less what earlier drains still have queued
                if (units <= 0) continue;
                // From under the pump; only the units the world actually gave leave the pump (a dry or short
                // intake keeps the rest).
                const Vector3 intake = Vector3Subtract(pl->toBody({ (bottom.x + 0.5f) * kCellSize, bottom.y * kCellSize, (bottom.z + 0.5f) * kCellSize }), Vector3Scale(pl->up, 0.7f));
                NetTank& net = netTanks[{ body->id, pl->id, route.tank }];
                std::vector<int> rooms; // litres
                int64_t roomL = 0;
                for (const auto& [part, room] : tankRooms) { rooms.push_back(room); roomL += room; }
                int64_t want = M3ToUnits(byHand ? handM3 : units * kWaterPerUnit);
                if (outParts.empty()) want = std::min(want, PipeTankNet_UnitsForRoom(net.tank, net.residue, roomL)); // no more than they hold
                int64_t got = TakeUnits(*body, intake, want);
                if (PlantedFault("factory-pump-no-lift")) got = 0; // (#3715) planted fault: the pump's intake takes nothing
                if (got <= 0) { ++stats.dry; continue; }
                const double gotM3 = got * kUnitM3;
                if (!byHand) Factory::Drain(body->id, pl->id, pump, "water", std::min(units, (int)ceil(gotM3 / kWaterPerUnit - 1e-4)));
                stats.pumped += gotM3;
                NoteFlow(body->id, pl->id, FlowHold(pl->parts[pump].type, // (#5253)
                    pl->parts[pump].type == PartType::RotaryPump ? Factory::RotationAt(body->id, pl->id, pump).rpm : 0.0f));
                PipeTankLedger ledger;
                const PipeTankPass pass = PipeTankNet_RunPass(net.tank, net.residue, got, rooms, (int)outParts.size(), &ledger);
                stats.pumpedMl += ledger.pumped;
                for (size_t i = 0; i < tankRooms.size(); ++i) Factory::AddWater(body->id, pl->id, tankRooms[i].first, pass.drawLitres[i]);
                for (size_t i = 0; i < outParts.size(); ++i) {
                    Plot::Footprint(pl->parts[outParts[i]], fp);
                    const Int3 c = fp.empty() ? pl->parts[outParts[i]].origin : fp[0].first;
                    PourUnits(*body, pl->toBody({ (c.x + 0.5f) * kCellSize, (c.y + 0.5f) * kCellSize, (c.z + 0.5f) * kCellSize }), pass.outletUnits[i]);
                }
            }
        }
    }
    for (auto it = plotScans.begin(); it != plotScans.end();) { // (#3564) drop entries of plots that are gone
        if (live.count(it->second.mix)) ++it; else it = plotScans.erase(it);
    }
}

WaterworksStats Waterworks_Stats() { return stats; }
bool Waterworks_Flowing(uint64_t body, uint32_t plot) {
    const auto it = flowUntil.find({ body, plot });
    return it != flowUntil.end() && it->second > flowClock;
}

void Waterworks_ResetFlow() { flowUntil.clear(); netTanks.clear(); }

void Waterworks_HandPump(uint64_t body, uint32_t plot, int part, float dt) {
    float& v = handPumped[HandKey(body, plot, part)];
    v = std::min(v + kHandPumpRate * dt, kHandPumpRate * 0.6f); // at most a pass (0.5 s) of pumping waits (#280 review)
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#3564) ----
#include <gtest/gtest.h>
#include "unit_helpers.h"

TEST(Waterworks, UnchangedPlotIsNotRescanned) {
    Scene& world = UnitTest::FieldOnlyScene(); // shared static Scene: isolate its objects
    auto saved = std::move(world.objects); // earlier tests leave bodies in it
    auto body = std::make_unique<Planetoid>("scan", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 7u, 20.0f);
    body->plots = std::make_unique<PlotSet>();
    Plot* pl = body->plots->createAt(1, { 0, 40, 0 }); // up = radial
    ASSERT_NE(pl, nullptr);
    const int N = 500;
    for (int i = 0; i < N; ++i) ASSERT_GE(pl->place({ PartType::Cube, { i, 0, 0 }, 0, 0 }), 0);
    world.objects.push_back(std::move(body));
    long& scanned = Waterworks_ScanStats().waterworksPartsScanned;
    accum = 0.0; scanned = 0;
    Waterworks_Update(world, 0.6f); // first pass: scans all N parts
    ASSERT_EQ(scanned, (long)N);
    Waterworks_Update(world, 0.6f); // no edit: the version gate skips the plot
    EXPECT_EQ(scanned, (long)N);
    ASSERT_GE(pl->place({ PartType::Cube, { N, 0, 0 }, 0, 0 }), 0); // one edit bumps the version
    Waterworks_Update(world, 0.6f); // rescanned once, now N+1 parts
    EXPECT_EQ(scanned, (long)N + (long)(N + 1));
    Waterworks_Update(world, 0.6f); // and skipped again
    EXPECT_EQ(scanned, (long)N + (long)(N + 1));
    world.objects.pop_back();
    accum = 0.0;
    world.objects = std::move(saved); // leave the shared scene as it was
}

TEST(Waterworks, FlowHoldsAcrossThePassesBetweenDeliveries) { // (#5253)
    Scene& world = UnitTest::FieldOnlyScene();
    auto saved = std::move(world.objects);
    world.objects.clear();
    const std::pair<PartType, int> pumps[] = { { PartType::WaterPump, 4 }, { PartType::RotaryPump, 50 } }; // passes a cycle
    for (const auto& [type, cycle] : pumps) {
        flowUntil.clear();
        EXPECT_FALSE(Waterworks_Flowing(7, 1));
        for (int delivery = 0; delivery < 3; ++delivery) {
            NoteFlow(7, 1, FlowHold(type, 32.0f));
            for (int pass = 0; pass < cycle; ++pass) {
                Waterworks_Update(world, 0.5f);
                EXPECT_TRUE(Waterworks_Flowing(7, 1)) << (int)type << " pass " << pass;
            }
        }
        for (int pass = 0; pass < 10; ++pass) Waterworks_Update(world, 0.5f); // the pump stopped
        EXPECT_FALSE(Waterworks_Flowing(7, 1)) << (int)type;
    }
    NoteFlow(7, 1, 4.0f);
    Waterworks_ResetFlow();
    EXPECT_FALSE(Waterworks_Flowing(7, 1)) << "a new world";
    EXPECT_GT(FlowHold(PartType::RotaryPump, 8.0f), 100.0f) << "a cycle at 8 RPM";
    flowUntil.clear();
    accum = 0.0;
    world.objects = std::move(saved);
}

// (#3682) membership: a pump reaches what its pipe networks and its own faces touch; a sink carries nothing further.
TEST(Waterworks, PumpReachesItsPipeNetworksOnly) {
    Scene& world = UnitTest::FieldOnlyScene();
    auto saved = std::move(world.objects);
    auto body = std::make_unique<Planetoid>("route", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 7u, 20.0f);
    body->plots = std::make_unique<PlotSet>();
    Plot* pl = body->plots->createAt(1, { 0, 40, 0 });
    ASSERT_NE(pl, nullptr);
    const auto put = [&](PartType t, int x, int z) { ASSERT_GE(pl->place({ t, { x, 0, z }, 0, 0 }), 0); };
    put(PartType::HandPump, 0, 0); // 2 x 2 x 2 cells: x and z 0..1
    put(PartType::Pipe, 2, 0); put(PartType::Pipe, 3, 0); put(PartType::Outlet, 4, 0); // one network, its outlet
    put(PartType::Pipe, 5, 0); put(PartType::Outlet, 6, 0);                             // past the outlet: not joined
    put(PartType::Pipe, 0, 2); put(PartType::Outlet, 0, 3);                             // a second network at the pump
    put(PartType::Outlet, -1, 0);                                                       // against the pump itself
    world.objects.push_back(std::move(body));
    accum = 0.0;
    Waterworks_Update(world, 0.6f);
    EXPECT_EQ(Waterworks_Stats().pumps, 1);
    EXPECT_EQ(Waterworks_Stats().outlets, 3);
    accum = 0.0;
    world.objects = std::move(saved);
}
#endif
