#include "waterworks.h"
#include "factory.h"
#include "fluid.h"
#include "plots.h"
#include "world.h"
#include "worldtypes.h"
#include "plantedfault.h"

#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <deque>
#include <map>
#include <set>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <string>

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
    inline int64_t CellKey(Int3 c) { return ((int64_t)(c.x + 100000) << 40) | ((int64_t)(c.y + 100000) << 20) | (int64_t)(c.z + 100000); }
    struct PlotScan { // (#3564) per-plot scan cache: a plot is rescanned only when its version changed
        uint32_t version = 0xFFFFFFFFu; // the plot version the scan was built from
        uint64_t mix = 0;               // body id and plot id mixed; used only for pruning
        std::vector<int> pumps;
        std::unordered_map<int64_t, int> pipes, outlets, tanks; // cell -> part index, as the scan builds them
    };
    std::map<std::pair<uint64_t, uint32_t>, PlotScan> plotScans; // key (body id, plot id): neither is reused in a process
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
            PROFILE_SCOPE("waterworks scan"); // (#3564) this plot's part scan (covers its flood-fill too)
            // (#3564) version gate: the scan is cached per plot; rebuild only when the version changed.
            const uint64_t mix = body->id * 0x9E3779B97F4A7C15ull + pl->id;
            live.insert(mix);
            PlotScan& sc = plotScans[{ body->id, pl->id }];
            if (sc.version != pl->version) {
                sc.pumps.clear(); sc.pipes.clear(); sc.outlets.clear(); sc.tanks.clear();
                for (int i = 0; i < (int)pl->parts.size(); ++i) {
                    ++Waterworks_ScanStats().waterworksPartsScanned; // (#3564) every part the scan actually looks at
                    const Part& part = pl->parts[i];
                    if (IsWaterPump(part.type)) sc.pumps.push_back(i); // (#1734, #3004) every pump type
                    else if (part.type == PartType::Pipe || part.type == PartType::Outlet) {
                        Plot::Footprint(part, fp);
                        for (auto& c : fp) (part.type == PartType::Pipe ? sc.pipes : sc.outlets)[CellKey(c.first)] = i;
                    } else if (Factory::TakesWater(part.type, part.material)) { // (#2260: fluid input hatches too)
                        Plot::Footprint(part, fp);
                        for (auto& c : fp) sc.tanks[CellKey(c.first)] = i;
                    }
                }
                sc.version = pl->version;
                sc.mix = mix;
            }
            std::vector<int>& pumps = sc.pumps; // the pump loop reads these names unchanged
            std::unordered_map<int64_t, int>& pipes = sc.pipes, &tanks = sc.tanks; // the scan below writes pipes and tanks by operator[]: not const
            std::unordered_map<int64_t, int>& outlets = sc.outlets; // the scan below reads outlets by operator[]: not const
            if (pumps.empty()) continue;
            for (int pump : pumps) {
                ++stats.pumps;
                // Its network: pipe cells joined face to face from the pump's own faces; outlets on it.
                Plot::Footprint(pl->parts[pump], fp);
                std::vector<Int3> pumpCells;
                Vector3 bottom = { 0, 0, 0 };
                int minY = INT32_MAX;
                for (auto& c : fp) { pumpCells.push_back(c.first); minY = std::min(minY, c.first.y); }
                int nb = 0;
                for (const Int3& c : pumpCells) if (c.y == minY) { bottom = Vector3Add(bottom, { (float)c.x, (float)c.y, (float)c.z }); ++nb; }
                bottom = Vector3Scale(bottom, 1.0f / std::max(1, nb));
                std::unordered_set<int64_t> seen, outs;
                std::unordered_set<int> tankParts; // boilers on the network: they fill from it
                std::deque<Int3> q;
                for (const Int3& c : pumpCells) { seen.insert(CellKey(c)); q.push_back(c); }
                const int d[6][3] = { { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };
                while (!q.empty() && seen.size() < 20000) {
                    const Int3 c = q.front(); q.pop_front();
                    for (auto& o : d) {
                        const Int3 n = { c.x + o[0], c.y + o[1], c.z + o[2] };
                        const int64_t k = CellKey(n);
                        if (seen.count(k)) continue;
                        if (outlets.count(k)) { outs.insert(k); seen.insert(k); continue; }
                        if (tanks.count(k)) { tankParts.insert(tanks[k]); seen.insert(k); continue; }
                        if (pipes.count(k)) { seen.insert(k); q.push_back(n); }
                    }
                }
                // Hand pumping since the last pass is used now or dropped: never banked while nothing takes it (#280 review).
                const bool byHand = pl->parts[pump].type == PartType::HandPump;
                float handM3 = 0.0f;
                if (byHand) { auto it = handPumped.find(HandKey(body->id, pl->id, pump)); if (it != handPumped.end()) { handM3 = it->second; handPumped.erase(it); } }
                // Boilers take only the room left in their tanks (#229 review): a full boiler is not a sink, so the
                // world's water is never pumped into nothing.
                std::vector<std::pair<int, float>> tankRooms; // part, m^3 of room
                float roomM3 = 0.0f;
                for (int part : tankParts) {
                    const int r = Factory::TankRoom(body->id, pl->id, part);
                    if (r >= 100) { tankRooms.push_back({ part, r / 1000.0f }); roomM3 += r / 1000.0f; }
                }
                if (outs.empty() && tankRooms.empty()) continue; // nowhere to send it: the pump fills up and stops
                ++stats.networks;
                // Each outlet part once, however many of its cells touch the network.
                std::unordered_set<int> outParts;
                for (int64_t k : outs) outParts.insert(outlets[k]);
                stats.outlets += (int)outParts.size();
                const int units = byHand ? (int)ceilf(handM3 / kWaterPerUnit) : Factory::PumpWater(body->id, pl->id, pump); // less what earlier drains still have queued
                if (units <= 0) continue;
                float want = byHand ? handM3 : units * kWaterPerUnit;
                if (outParts.empty()) want = std::min(want, roomM3); // tanks only: no more than they hold
                // From under the pump; only the units the world actually gave leave the pump (a dry or short
                // intake keeps the rest).
                const Vector3 intake = Vector3Subtract(pl->toBody({ (bottom.x + 0.5f) * kCellSize, bottom.y * kCellSize, (bottom.z + 0.5f) * kCellSize }), Vector3Scale(pl->up, 0.7f));
                float got = Fluid::Take(*body, intake, want, 2.5f); // +-2.5 m: the reach 1 m cells gave a 1.6 m radius (cells to +-2, reaching 2.5 m; W4c)
                if (PlantedFault("factory-pump-no-lift")) got = 0.0f; // (#3715) planted fault: the pump's intake takes nothing
                if (got <= 0.0f) { ++stats.dry; continue; }
                if (!byHand) Factory::Drain(body->id, pl->id, pump, "water", std::min(units, (int)ceilf(got / kWaterPerUnit - 1e-4f)));
                stats.pumped += got;
                NoteFlow(body->id, pl->id, FlowHold(pl->parts[pump].type, // (#5253)
                    pl->parts[pump].type == PartType::RotaryPump ? Factory::RotationAt(body->id, pl->id, pump).rpm : 0.0f));
                // The tanks' share (all of it without outlets), split by room and capped by it; the rest to the outlets.
                const float tankShare = outParts.empty() ? got : got * (float)tankRooms.size() / (float)(outParts.size() + tankRooms.size());
                float toTanks = 0.0f;
                for (const auto& [part, room] : tankRooms) {
                    const float give = std::min(room, roomM3 > 0.0f ? tankShare * room / roomM3 : 0.0f);
                    Factory::AddWater(body->id, pl->id, part, (int)(give * 1000.0f)); // m^3 to litres
                    toTanks += give;
                }
                const float each = outParts.empty() ? 0.0f : (got - toTanks) / (float)outParts.size();
                for (int part : outParts) {
                    Plot::Footprint(pl->parts[part], fp);
                    const Int3 c = fp.empty() ? pl->parts[part].origin : fp[0].first;
                    Fluid::Pour(*body, pl->toBody({ (c.x + 0.5f) * kCellSize, (c.y + 0.5f) * kCellSize, (c.z + 0.5f) * kCellSize }), each);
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
    EXPECT_GT(FlowHold(PartType::RotaryPump, 8.0f), 100.0f) << "a cycle at 8 RPM";
    flowUntil.clear();
    accum = 0.0;
    world.objects = std::move(saved);
}
#endif
