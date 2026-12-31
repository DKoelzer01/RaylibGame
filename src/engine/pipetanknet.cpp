#include "pipetanknet.h"

#include <algorithm>
#include <cstdio>
#include <map>
#include <set>
#include <string>

int64_t PipeTankNet_RunCapacityMl(const ConduitRun& run) {
    return ((Conduit_Length(run) + 7) / 8) * (int64_t)run.size * run.size * kPipeTankCellMl;
}

std::vector<PipeTankNetwork> PipeTankNet_Build(const std::vector<ConduitRun>& runs) {
    // Filter runs with >= 2 points, stable_sort by id
    std::vector<const ConduitRun*> filtered;
    for (const ConduitRun& r : runs) {
        if (r.points.size() >= 2) {
            filtered.push_back(&r);
        }
    }
    std::stable_sort(filtered.begin(), filtered.end(), [](const ConduitRun* a, const ConduitRun* b) {
        return a->id < b->id;
    });

    if (filtered.empty()) {
        return {};
    }

    // Build slot -> run indexes map and keys
    std::vector<std::string> keys(filtered.size());
    std::map<CInt3, std::vector<int>> slotToRuns;

    for (size_t i = 0; i < filtered.size(); ++i) {
        const ConduitRun& run = *filtered[i];
        keys[i] = std::to_string((int)run.kind) + ":" + run.material;
        
        std::vector<CInt3> slots = Conduit_Slots(run);
        for (const CInt3& slot : slots) {
            slotToRuns[slot].push_back((int)i);
        }
    }

    // DSU (Disjoint Set Union) like conduitnet.cpp:41-46
    struct DSU {
        std::vector<int> parent;
        explicit DSU(int n) : parent(n) {
            for (int i = 0; i < n; ++i) {
                parent[i] = i;
            }
        }
        int find(int x) {
            while (parent[x] != x) {
                parent[x] = parent[parent[x]]; // path compression
                x = parent[x];
            }
            return x;
        }
        void join(int a, int b) {
            a = find(a);
            b = find(b);
            if (a != b) {
                parent[std::max(a, b)] = std::min(a, b);
            }
        }
    };

    DSU dsu((int)filtered.size());

    // For each slot list, join runs that share the slot and have the same key
    for (const auto& pair : slotToRuns) {
        const std::vector<int>& list = pair.second;
        for (size_t i = 1; i < list.size(); ++i) {
            // Compare key[list[i]] with key[list[0]], not key[i]
            if (keys[list[i]] == keys[list[0]]) {
                dsu.join(list[0], list[i]);
            }
        }
    }

    // Group by root, maintaining id order (ascending lowest run id)
    std::map<int, int> rootToNetIndex;
    std::vector<PipeTankNetwork> networks;

    for (size_t i = 0; i < filtered.size(); ++i) {
        const int root = dsu.find((int)i);
        auto it = rootToNetIndex.find(root);
        
        if (it == rootToNetIndex.end()) {
            // New network
            PipeTankNetwork net;
            net.runIds.push_back(filtered[i]->id);
            net.tank.capacity = PipeTankNet_RunCapacityMl(*filtered[i]);
            rootToNetIndex[root] = (int)networks.size();
            networks.push_back(net);
        } else {
            // Add to existing network
            PipeTankNetwork& net = networks[it->second];
            net.runIds.push_back(filtered[i]->id);
            net.tank.capacity += PipeTankNet_RunCapacityMl(*filtered[i]);
        }
    }

    return networks;
}

bool PipeTankNet_JoinOk(const PipeTank& net, int fluid) {
    return PipeTank_MixOk(net.fluid, fluid);
}

namespace {
bool HasContent(const PipeTankNetwork& net) { return net.tank.amount > 0 || net.residue > 0; }

// Adds content (not capacity) to `net`; false, unchanged, on a different fluid. A drained network takes any kind.
bool AddContent(PipeTankNetwork& net, int fluid, int64_t amount, int64_t residue) {
    if (amount == 0 && residue == 0) return true;
    if (HasContent(net) && !PipeTank_MixOk(net.tank.fluid, fluid)) return false;
    net.tank.fluid = fluid;
    net.tank.amount += amount;
    net.residue += residue;
    return true;
}

// Carries the content of `old` onto `nw`, freshly built networks with capacities set and no content.
std::vector<PipeTankNetwork> Carry(const std::vector<PipeTankNetwork>& old, std::vector<PipeTankNetwork> nw, int* refusedJoins) {
    if (refusedJoins) *refusedJoins = 0; // safety net counter

    std::map<int64_t, size_t> memberNet;
    for (size_t i = 0; i < nw.size(); i++) {
        for (int64_t id : nw[i].runIds) memberNet[id] = i;
    }

    for (const PipeTankNetwork& o : old) {
        std::map<size_t, int64_t> dests; // new network index (ascending) -> how many of o's members it holds
        for (int64_t id : o.runIds) {
            auto it = memberNet.find(id);
            if (it != memberNet.end()) dests[it->second]++;
        }
        if (dests.empty()) continue; // all members removed: nothing carries

        // PipeTank_Split gives the remainder to the lowest indices; reversed weights give it to the highest
        std::vector<int64_t> weightsRev;
        for (auto it = dests.rbegin(); it != dests.rend(); ++it) weightsRev.push_back(it->second);
        std::vector<PipeTank> partsRev;
        // a single destination takes the tank as it is: Split's amount * members can overflow on a hostile save
        if (dests.size() == 1) partsRev = { o.tank };
        else if (!PipeTank_Split(o.tank, weightsRev, partsRev)) continue;

        size_t i = 0;
        for (const auto& d : dests) {
            const PipeTank& part = partsRev[dests.size() - 1 - i];
            // the residue goes with the amount's remainder: the highest-index destination
            const int64_t residue = ++i == dests.size() ? o.residue : 0;
            if (!AddContent(nw[d.first], part.fluid, part.amount, residue) && refusedJoins) (*refusedJoins)++;
        }
    }

    for (PipeTankNetwork& net : nw) {
        while (net.residue >= kPipeTankFillUnitsPerCell && net.tank.amount < net.tank.capacity) {
            net.tank.amount++;
            net.residue -= kPipeTankFillUnitsPerCell;
        }
    }
    return nw;
}

// cell key: 21 bits per coordinate, so a face neighbour is one step added or taken
constexpr int64_t kKeyBias = 1 << 20;
constexpr int64_t kKeySteps[3] = { int64_t(1) << 42, int64_t(1) << 21, 1 };
} // namespace

int64_t PipeTankNet_CellKey(CInt3 cell) {
    return (cell.x + kKeyBias) * kKeySteps[0] + (cell.y + kKeyBias) * kKeySteps[1] + (cell.z + kKeyBias);
}

std::vector<PipeTankNetwork> PipeTankNet_BuildCells(const std::vector<CInt3>& cells) {
    std::set<int64_t> left;
    for (const CInt3& cell : cells) left.insert(PipeTankNet_CellKey(cell));

    std::vector<PipeTankNetwork> networks;
    while (!left.empty()) {
        PipeTankNetwork net;
        net.runIds.push_back(*left.begin()); // the lowest key left: networks come out ascending
        left.erase(left.begin());
        for (size_t at = 0; at < net.runIds.size(); ++at) {
            for (int64_t step : kKeySteps) {
                for (int64_t n : { net.runIds[at] - step, net.runIds[at] + step }) {
                    if (left.erase(n)) net.runIds.push_back(n);
                }
            }
        }
        std::sort(net.runIds.begin(), net.runIds.end());
        net.tank.capacity = (int64_t)net.runIds.size() * kPipeTankCellMl;
        networks.push_back(net);
    }
    return networks;
}

std::vector<PipeTankNetwork> PipeTankNet_Rebuild(const std::vector<PipeTankNetwork>& old, const std::vector<ConduitRun>& runs, int* refusedJoins) {
    return Carry(old, PipeTankNet_Build(runs), refusedJoins);
}

std::vector<PipeTankNetwork> PipeTankNet_RebuildCells(const std::vector<PipeTankNetwork>& old, const std::vector<CInt3>& cells, int* refusedJoins) {
    return Carry(old, PipeTankNet_BuildCells(cells), refusedJoins);
}

bool PipeTankNet_PlaceCellOk(const std::vector<PipeTankNetwork>& nets, CInt3 cell) {
    const int64_t key = PipeTankNet_CellKey(cell);
    PipeTankNetwork sum;
    for (const PipeTankNetwork& net : nets) {
        bool touches = false;
        for (int64_t step : kKeySteps) {
            touches = touches || std::binary_search(net.runIds.begin(), net.runIds.end(), key - step) ||
                      std::binary_search(net.runIds.begin(), net.runIds.end(), key + step);
        }
        if (touches && !AddContent(sum, net.tank.fluid, net.tank.amount, net.residue)) return false;
    }
    return true;
}

bool PipeTankNet_PlaceOk(const std::vector<PipeTankNetwork>& nets, const std::vector<ConduitRun>& runs, const ConduitRun& candidate) {
    std::vector<ConduitRun> all = runs;
    all.push_back(candidate);
    for (const PipeTankNetwork& joined : PipeTankNet_Build(all)) {
        if (!std::binary_search(joined.runIds.begin(), joined.runIds.end(), candidate.id)) continue;
        PipeTankNetwork sum;
        for (const PipeTankNetwork& net : nets) {
            const bool touches = std::any_of(net.runIds.begin(), net.runIds.end(), [&](int64_t id) {
                return std::binary_search(joined.runIds.begin(), joined.runIds.end(), id);
            });
            if (touches && !AddContent(sum, net.tank.fluid, net.tank.amount, net.residue)) return false;
        }
    }
    return true;
}

std::string PipeTankNet_SaveLines(const std::vector<PipeTankNetwork>& nets) {
    std::string out;
    for (const PipeTankNetwork& net : nets) {
        if (net.runIds.empty() || !HasContent(net)) continue;
        out += "pipetank " + std::to_string(net.runIds.front()) + " " + std::to_string(net.tank.fluid) + " " +
               std::to_string(net.tank.amount) + " " + std::to_string(net.residue) + "\n";
    }
    return out;
}

bool PipeTankNet_LoadLine(std::vector<PipeTankNetwork>& nets, const char* line) {
    int fluid = 0;
    long long id = 0, amount = 0, residue = 0;
    if (sscanf(line, " pipetank %lld %d %lld %lld", &id, &fluid, &amount, &residue) != 4) return false;
    constexpr long long kMax = 1000000000000000LL; // keeps amount * 255 inside int64
    if (fluid < 0 || amount < 0 || amount > kMax || residue < 0 || residue > kMax) return false;
    for (PipeTankNetwork& net : nets) {
        // one line per network: a second one would create fluid
        if (std::binary_search(net.runIds.begin(), net.runIds.end(), (int64_t)id)) return !HasContent(net) && AddContent(net, fluid, amount, residue);
    }
    return false;
}

// Decision 1: whole world fill units per tick -> credited ml and kept remainder.
int64_t PipeTankNet_IntakeCreditMl(int64_t units) {
    if (units <= 0) return 0;
    return units * kPipeTankCellUnitMl / kPipeTankFillUnitsPerCell;
}

int64_t PipeTankNet_IntakeRemainder(int64_t units) {
    if (units <= 0) {
        // % on negative int64_t is implementation-defined (C++17); stay deterministic.
        return 0;
    }
    return units * kPipeTankCellUnitMl % kPipeTankFillUnitsPerCell;
}

// Decision 2: whole units an outlet can pour = floor((amount * 255 + residue) / 15625); the caller bounds it by
// the outlet's free capacity. Pure.
int64_t PipeTankNet_PourUnits(const PipeTank& tank, int64_t residue) {
    return (tank.amount * kPipeTankFillUnitsPerCell + residue) / kPipeTankCellUnitMl;
}

// Decision 1 (#3682): credit world fill units to the network tank. `residue` (1/255 ml) accumulates the remainder;
// once it reaches 255 (one whole cell = 15625 ml worth of fractions) it converts to 1 ml while free capacity remains.
// An empty tank takes `fluid`; mixed kinds credit 0; units <= 0 credits 0. Returns ml credited.
int64_t PipeTankNet_ApplyIntake(PipeTank& tank, int fluid, int64_t& residue, int64_t units) {
    if (units <= 0 || !PipeTank_MixOk(tank.fluid, fluid)) return 0;
    int64_t free = tank.capacity - tank.amount;
    if (free < 0) free = 0;
    int64_t want = PipeTankNet_IntakeCreditMl(units);
    int64_t credit = std::min(want, free);
    tank.amount += credit;
    if (tank.fluid == kPipeTankEmpty) tank.fluid = fluid;
    if (credit == want) {
        residue += PipeTankNet_IntakeRemainder(units);
        while (residue >= kPipeTankFillUnitsPerCell && tank.amount < tank.capacity) {
            tank.amount++;
            residue -= kPipeTankFillUnitsPerCell;
        }
    }
    // credit < want: clamped, drop the remainder (#3682): residue stays unchanged.
    return credit;
}

// Decision 2 (#3682): pour `units` out, debiting amount * 255 + residue exactly. Pour then intake of the same units
// restores both. Returns ml debited.
int64_t PipeTankNet_ApplyPour(PipeTank& tank, int64_t& residue, int64_t units) {
    if (units <= 0) return 0;
    int64_t total = tank.amount * kPipeTankFillUnitsPerCell + residue;
    int64_t debit = std::min(units * kPipeTankCellUnitMl, total);
    int64_t remain = total - debit;
    tank.amount = remain / kPipeTankFillUnitsPerCell;
    residue = remain % kPipeTankFillUnitsPerCell;
    if (remain == 0) tank.fluid = kPipeTankEmpty; // drained: no kind (decision 6)
    return debit / kPipeTankFillUnitsPerCell;
}

// Runs the tick in the fixed order: every pump intake, then every outlet pour, then every machine draw.
// ledger->pumped += ml the pump intakes credited (#1885 cause "pumped"); pours and draws are not ledger
// causes. Returns the ml the pump intakes credited.
int64_t PipeTankNet_ExchangeTick(PipeTank& tank, int fluid, int64_t& residue, const PipeTankNetTick& tick, PipeTankLedger* ledger) {
    int64_t credited = 0;
    for (int64_t u : tick.pumpUnits) {
        credited += PipeTankNet_ApplyIntake(tank, fluid, residue, u);
    }
    if (ledger) ledger->pumped += credited;
    for (int64_t u : tick.outletUnits) {
        PipeTankNet_ApplyPour(tank, residue, u);
    }
    for (int64_t w : tick.drawMl) {
        int64_t E = tank.amount * kPipeTankFillUnitsPerCell + residue;
        int64_t deb = (w <= 0) ? 0 : std::min(w * kPipeTankFillUnitsPerCell, E);
        tank.amount = (E - deb) / kPipeTankFillUnitsPerCell;
        residue = (E - deb) % kPipeTankFillUnitsPerCell;
        if (E == deb) tank.fluid = kPipeTankEmpty;
    }
    return credited;
}

int64_t PipeTankNet_UnitsForRoom(const PipeTank& tank, int64_t residue, int64_t roomLitres) {
    const int64_t want = roomLitres * 1000 * kPipeTankFillUnitsPerCell - (tank.amount * kPipeTankFillUnitsPerCell + residue);
    return want <= 0 ? 0 : (want + kPipeTankCellUnitMl - 1) / kPipeTankCellUnitMl;
}

PipeTankPass PipeTankNet_RunPass(PipeTank& tank, int64_t& residue, int64_t intakeUnits, const std::vector<int>& roomLitres,
                                 int outlets, PipeTankLedger* ledger) {
    PipeTankPass pass;
    tank.capacity = INT64_MAX / 1024; // a pass-through: throughput is not limited by the pipes' volume
    const int64_t units = std::max<int64_t>(0, intakeUnits);
    const int64_t total = tank.amount * kPipeTankFillUnitsPerCell + residue + units * kPipeTankCellUnitMl; // 1/255 ml
    const int64_t avail = total / kPipeTankFillUnitsPerCell;                                                 // ml
    int64_t roomSum = 0;
    for (int r : roomLitres) roomSum += std::max(0, r);
    const int64_t tanks = (int64_t)roomLitres.size();
    const int64_t share = outlets > 0 ? avail * tanks / std::max<int64_t>(1, tanks + outlets) : avail;
    PipeTankNetTick tick;
    tick.pumpUnits = { units };
    int64_t drawnMl = 0;
    for (int r : roomLitres) {
        const int64_t room = std::max(0, r);
        const int64_t litres = roomSum > 0 ? std::min(room, share * room / roomSum / 1000) : 0;
        pass.drawLitres.push_back((int)litres);
        tick.drawMl.push_back(litres * 1000);
        drawnMl += litres * 1000;
    }
    if (outlets > 0) {
        const int64_t pour = (total - drawnMl * kPipeTankFillUnitsPerCell) / kPipeTankCellUnitMl;
        for (int i = 0; i < outlets; ++i) pass.outletUnits.push_back(pour / outlets + (i < pour % outlets ? 1 : 0));
    }
    tick.outletUnits = pass.outletUnits;
    PipeTankNet_ExchangeTick(tank, 0, residue, tick, ledger);
    return pass;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"

namespace {
ConduitRun MakeRun(int size, int x0, int x1) {
    ConduitRun r;
    r.id = 0; // will be set by test
    r.kind = ConduitKind::Pipe;
    r.material = "test";
    r.size = size;
    r.points = {{x0, 0, 0}, {x1, 0, 0}};
    return r;
}
} // namespace

TEST(PipeTankNet, CapacitySumsRunFormula) {
    // Test capacity formula
    ConduitRun r1 = MakeRun(1, 0, 16);
    r1.id = 1;
    EXPECT_EQ(PipeTankNet_RunCapacityMl(r1), 2000);

    ConduitRun r2 = MakeRun(2, 0, 16);
    r2.id = 2;
    EXPECT_EQ(PipeTankNet_RunCapacityMl(r2), 8000);

    ConduitRun r3 = MakeRun(1, 0, 4);
    r3.id = 3;
    EXPECT_EQ(PipeTankNet_RunCapacityMl(r3), 1000);

    // Test network building
    // R1: MakeRun(1,0,16), id=1
    // R2: MakeRun(2,8,16), id=2 (vertical, from (0,8,0) to (0,16,0))
    // R3: MakeRun(1,16,24), id=3 (from (0,16,0) to (0,24,0), shares (0,16,0) with R2)
    ConduitRun R1 = MakeRun(1, 0, 16);
    R1.id = 1;
    
    ConduitRun R2;
    R2.id = 2;
    R2.kind = ConduitKind::Pipe;
    R2.material = "test";
    R2.size = 2;
    R2.points = {{0, 8, 0}, {0, 16, 0}};
    
    ConduitRun R3;
    R3.id = 3;
    R3.kind = ConduitKind::Pipe;
    R3.material = "test";
    R3.size = 1;
    R3.points = {{0, 16, 0}, {0, 24, 0}};

    std::vector<ConduitRun> runs = {R1, R2, R3};
    std::vector<PipeTankNetwork> nets = PipeTankNet_Build(runs);

    // Expected: nets {1} cap 2000, {2,3} cap 5000 (R2: 8000 + R3: 1000 = 9000? No wait...)
    // Let me recalculate:
    // R2: size=2, length=8 slots (from y=8 to y=16), ceil(8/8)=1, 1*2*2*1000 = 4000
    // R3: size=1, length=8 slots (from y=16 to y=24), ceil(8/8)=1, 1*1*1*1000 = 1000
    // Total for {2,3}: 4000 + 1000 = 5000 ✓
    
    ASSERT_EQ(nets.size(), 2u);
    
    // First network: just R1
    EXPECT_EQ(nets[0].runIds.size(), 1u);
    EXPECT_EQ(nets[0].runIds[0], 1);
    EXPECT_EQ(nets[0].tank.capacity, 2000);
    EXPECT_EQ(nets[0].tank.fluid, kPipeTankEmpty);
    EXPECT_EQ(nets[0].tank.amount, 0);
    
    // Second network: R2 and R3 (they share slot (0,16,0))
    EXPECT_EQ(nets[1].runIds.size(), 2u);
    EXPECT_EQ(nets[1].runIds[0], 2);
    EXPECT_EQ(nets[1].runIds[1], 3);
    EXPECT_EQ(nets[1].tank.capacity, 5000);
    EXPECT_EQ(nets[1].tank.fluid, kPipeTankEmpty);
    EXPECT_EQ(nets[1].tank.amount, 0);
}

TEST(PipeTankNet, SharedSlotJoinUsesRunKey) {
    // All Pipe size 1
    // id1 "a": (0,0,0)-(8,0,0)
    ConduitRun r1;
    r1.id = 1;
    r1.kind = ConduitKind::Pipe;
    r1.material = "a";
    r1.size = 1;
    r1.points = {{0, 0, 0}, {8, 0, 0}};

    // id2 "a": (0,8,0)-(8,8,0) - decoy at index 1, no shared slot with r1
    ConduitRun r2;
    r2.id = 2;
    r2.kind = ConduitKind::Pipe;
    r2.material = "a";
    r2.size = 1;
    r2.points = {{0, 8, 0}, {8, 8, 0}};

    // id3 "b": (8,0,0)-(16,0,0) - shares (8,0,0) with r1
    ConduitRun r3;
    r3.id = 3;
    r3.kind = ConduitKind::Pipe;
    r3.material = "b";
    r3.size = 1;
    r3.points = {{8, 0, 0}, {16, 0, 0}};

    // id4 "a": (0,0,0)-(0,-8,0) - shares (0,0,0) with r1
    ConduitRun r4;
    r4.id = 4;
    r4.kind = ConduitKind::Pipe;
    r4.material = "a";
    r4.size = 1;
    r4.points = {{0, 0, 0}, {0, -8, 0}};

    std::vector<ConduitRun> runs = {r1, r2, r3, r4};
    std::vector<PipeTankNetwork> nets = PipeTankNet_Build(runs);

    // Expected: {1,4} cap 2000 (same key "1:a" joins via shared slot (0,0,0))
    //           {3} cap 1000 (different material "b", separate network)
    //           {2} is separate (no shared slots with others)
    // Wait, let me think about this more carefully...
    // r1 and r2 have the same material "a" but no shared slots (different y coordinates)
    // r1 and r4 share (0,0,0) and have the same key, so they join
    // r3 has different material "b", so even though it shares (8,0,0) with r1, they don't join
    // r2 is isolated
    
    // So we should have 3 networks: {1,4}, {2}, {3}
    ASSERT_EQ(nets.size(), 3u);

    // Find each network
    PipeTankNetwork* net14 = nullptr;
    PipeTankNetwork* net2 = nullptr;
    PipeTankNetwork* net3 = nullptr;

    for (const PipeTankNetwork& net : nets) {
        if (net.runIds.size() == 2 && net.runIds[0] == 1 && net.runIds[1] == 4) {
            net14 = const_cast<PipeTankNetwork*>(&net);
        } else if (net.runIds.size() == 1 && net.runIds[0] == 2) {
            net2 = const_cast<PipeTankNetwork*>(&net);
        } else if (net.runIds.size() == 1 && net.runIds[0] == 3) {
            net3 = const_cast<PipeTankNetwork*>(&net);
        }
    }

    ASSERT_NE(net14, nullptr) << "Network {1,4} not found";
    ASSERT_NE(net2, nullptr) << "Network {2} not found";
    ASSERT_NE(net3, nullptr) << "Network {3} not found";

    // {1,4}: each has length 8 slots, ceil(8/8)=1, 1*1*1*1000 = 1000 each, total 2000
    EXPECT_EQ(net14->tank.capacity, 2000);

    // {2}: length 8 slots, 1000 ml
    EXPECT_EQ(net2->tank.capacity, 1000);

    // {3}: length 8 slots, 1000 ml
    EXPECT_EQ(net3->tank.capacity, 1000);
}

TEST(PipeTankNet, BuildRefusesMixedFluidJoin) {
    PipeTank tank;
    tank.fluid = 0;
    tank.amount = 5000;
    tank.capacity = 20000;

    EXPECT_TRUE(PipeTankNet_JoinOk(tank, 0));
    EXPECT_FALSE(PipeTankNet_JoinOk(tank, 3));

    PipeTank empty;
    EXPECT_TRUE(PipeTankNet_JoinOk(empty, 3));
    EXPECT_TRUE(PipeTankNet_JoinOk(empty, kPipeTankEmpty));
}

TEST(PipeTankNet, SplitJoinKeepsTotalExactly) {
    // Pipe "test" size 1, ids 1,2,3: R1 (0,0,0)-(8,0,0), R2 (8,0,0)-(16,0,0), R3 (16,0,0)-(24,0,0)
    ConduitRun R1 = MakeRun(1, 0, 8);
    R1.id = 1;
    ConduitRun R2 = MakeRun(1, 8, 16);
    R2.id = 2;
    ConduitRun R3 = MakeRun(1, 16, 24);
    R3.id = 3;

    // Build: 1 net cap 3000, tank fluid 0 amount 10001
    std::vector<ConduitRun> initial = {R1, R2, R3};
    std::vector<PipeTankNetwork> nets = PipeTankNet_Build(initial);
    ASSERT_EQ(nets.size(), 1u);
    EXPECT_EQ(nets[0].tank.capacity, 3000);
    nets[0].tank.fluid = 0;
    nets[0].tank.amount = 10001;

    // Rebuild({that},{R1,R3}): {1},{3}; amounts 5000/5001, sum 10001; fluids 0; caps 1000
    std::vector<PipeTankNetwork> old1 = {nets[0]};
    std::vector<ConduitRun> newRuns1 = {R1, R3};
    std::vector<PipeTankNetwork> rebuilt1 = PipeTankNet_Rebuild(old1, newRuns1);
    ASSERT_EQ(rebuilt1.size(), 2u);
    EXPECT_EQ(rebuilt1[0].runIds[0], 1);
    EXPECT_EQ(rebuilt1[1].runIds[0], 3);
    EXPECT_EQ(rebuilt1[0].tank.amount, 5000);
    EXPECT_EQ(rebuilt1[1].tank.amount, 5001);
    EXPECT_EQ(rebuilt1[0].tank.amount + rebuilt1[1].tank.amount, 10001);
    EXPECT_EQ(rebuilt1[0].tank.fluid, 0);
    EXPECT_EQ(rebuilt1[1].tank.fluid, 0);
    EXPECT_EQ(rebuilt1[0].tank.capacity, 1000);
    EXPECT_EQ(rebuilt1[1].tank.capacity, 1000);

    // Rebuild({those two},{R1,R2,R3}): 1 net; amount 10001; cap 3000; fluid 0
    std::vector<PipeTankNetwork> old2 = rebuilt1;
    std::vector<ConduitRun> newRuns2 = {R1, R2, R3};
    std::vector<PipeTankNetwork> rebuilt2 = PipeTankNet_Rebuild(old2, newRuns2);
    ASSERT_EQ(rebuilt2.size(), 1u);
    EXPECT_EQ(rebuilt2[0].tank.amount, 10001);
    EXPECT_EQ(rebuilt2[0].tank.capacity, 3000);
    EXPECT_EQ(rebuilt2[0].tank.fluid, 0);
}

TEST(PipeTankNet, RebuildReportsRefusedMixedJoin) {
    // R1, R2 as above (share (8,0,0))
    ConduitRun R1 = MakeRun(1, 0, 8);
    R1.id = 1;
    ConduitRun R2 = MakeRun(1, 8, 16);
    R2.id = 2;

    // old: {1} fluid 0 amount 1000 cap 1000; {2} fluid 3 amount 2000 cap 1000
    PipeTankNetwork net1;
    net1.runIds = {1};
    net1.tank.fluid = 0;
    net1.tank.amount = 1000;
    net1.tank.capacity = 1000;

    PipeTankNetwork net2;
    net2.runIds = {2};
    net2.tank.fluid = 3;
    net2.tank.amount = 2000;
    net2.tank.capacity = 1000;

    std::vector<PipeTankNetwork> old = {net1, net2};
    std::vector<ConduitRun> runs = {R1, R2};

    int refused = -1;
    std::vector<PipeTankNetwork> rebuilt = PipeTankNet_Rebuild(old, runs, &refused);

    // 1 net {1,2}; refused == 1; tank fluid 0 amount 1000 (refused part dropped) cap 2000
    ASSERT_EQ(rebuilt.size(), 1u);
    EXPECT_EQ(rebuilt[0].runIds.size(), 2u);
    EXPECT_EQ(refused, 1);
    EXPECT_EQ(rebuilt[0].tank.fluid, 0);
    EXPECT_EQ(rebuilt[0].tank.amount, 1000);
    EXPECT_EQ(rebuilt[0].tank.capacity, 2000);

    // Same-fluid old (0:1000, 0:2000): refused == 0, amount 3000
    PipeTankNetwork net1b;
    net1b.runIds = {1};
    net1b.tank.fluid = 0;
    net1b.tank.amount = 1000;
    net1b.tank.capacity = 1000;

    PipeTankNetwork net2b;
    net2b.runIds = {2};
    net2b.tank.fluid = 0;
    net2b.tank.amount = 2000;
    net2b.tank.capacity = 1000;

    std::vector<PipeTankNetwork> old2 = {net1b, net2b};
    int refused2 = -1;
    std::vector<PipeTankNetwork> rebuilt2 = PipeTankNet_Rebuild(old2, runs, &refused2);

    EXPECT_EQ(refused2, 0);
    EXPECT_EQ(rebuilt2[0].tank.amount, 3000);
}

TEST(PipeTankNet, IntakeConvertIsPureInteger) {
    EXPECT_EQ(PipeTankNet_IntakeCreditMl(255), 15625);
    EXPECT_EQ(PipeTankNet_IntakeRemainder(255), 0);
    EXPECT_EQ(PipeTankNet_IntakeCreditMl(1), 61);
    EXPECT_EQ(PipeTankNet_IntakeRemainder(1), 70);
    EXPECT_EQ(PipeTankNet_IntakeCreditMl(0), 0);
    EXPECT_EQ(PipeTankNet_IntakeRemainder(0), 0);
    EXPECT_EQ(PipeTankNet_IntakeCreditMl(-5), 0);
    for (int64_t u : {1, 7, 254, 255, 1000}) {
        EXPECT_EQ(PipeTankNet_IntakeCreditMl(u) * kPipeTankFillUnitsPerCell + PipeTankNet_IntakeRemainder(u),
                  u * kPipeTankCellUnitMl);
    }
}

TEST(PipeTankNet, PourUnitsFloorFormula) {
    PipeTank t;
    t.amount = 1000;
    EXPECT_EQ(PipeTankNet_PourUnits(t, 0), 16);
    EXPECT_EQ(PipeTankNet_PourUnits(t, 125), 16);
    t.amount = 61;
    EXPECT_EQ(PipeTankNet_PourUnits(t, 70), 1);
    t.amount = 0;
    EXPECT_EQ(PipeTankNet_PourUnits(t, 0), 0);
    EXPECT_EQ(PipeTankNet_PourUnits(t, 15624), 0);
    t.amount = 20000;
    EXPECT_EQ(PipeTankNet_PourUnits(t, 0), 326);
}

TEST(PipeTankNet, IntakePourRoundTripConservesExactly) {
    PipeTank tank;
    tank.capacity = 1000000;
    tank.fluid = kPipeTankEmpty;
    tank.amount = 0;
    int64_t residue = 0;

    // Intake 1000 units: 1000 * 15625 / 255 = 61274 ml credited, remainder 1000 * 15625 % 255 = 130
    EXPECT_EQ(PipeTankNet_ApplyIntake(tank, 0, residue, 1000), 61274);
    EXPECT_EQ(tank.fluid, 0);
    EXPECT_EQ(tank.amount, 61274);
    EXPECT_EQ(residue, 130);

    // Pour then intake of the same units must conserve exactly
    for (int64_t u : {(int64_t)1, (int64_t)500, (int64_t)999, (int64_t)1000}) {
        EXPECT_EQ(PipeTankNet_ApplyPour(tank, residue, u), u * 15625 / 255);
        EXPECT_EQ(PipeTankNet_ApplyIntake(tank, 0, residue, u), u * 15625 / 255);
    }
    EXPECT_EQ(tank.amount, 61274);
    EXPECT_EQ(residue, 130);
}

TEST(PipeTankNet, IntakeClampsAndRefusesMixedKind) {
    // Intake clamped by capacity
    PipeTank tank;
    tank.capacity = 100;
    tank.fluid = kPipeTankEmpty;
    tank.amount = 0;
    int64_t residue = 0;
    EXPECT_EQ(PipeTankNet_ApplyIntake(tank, 0, residue, 1000), 100);
    EXPECT_EQ(tank.amount, 100);
    EXPECT_EQ(residue, 0);

    // Mixed kind credits 0
    PipeTank t2;
    t2.fluid = 0;
    t2.amount = 500;
    t2.capacity = 1000;
    int64_t residue2 = 0;
    EXPECT_EQ(PipeTankNet_ApplyIntake(t2, 3, residue2, 10), 0);
    EXPECT_EQ(t2.amount, 500);
    EXPECT_EQ(residue2, 0);

    // Pour on empty tank returns 0
    PipeTank t3;
    t3.fluid = kPipeTankEmpty;
    t3.amount = 0;
    int64_t residue3 = 0;
    EXPECT_EQ(PipeTankNet_ApplyPour(t3, residue3, 5), 0);
}

TEST(PipeTankNet, IntakeClampDropsRemainder) {
    // Case 1: Full tank, intake repeatedly, residue stays 0 (remainder dropped on clamp)
    {
        PipeTank tank;
        tank.capacity = 1000;
        tank.fluid = 0;
        tank.amount = 1000;
        int64_t residue = 0;
        for (int i = 0; i < 50; ++i) {
            EXPECT_EQ(PipeTankNet_ApplyIntake(tank, 0, residue, 1000), 0);
            EXPECT_EQ(tank.amount, 1000);
            EXPECT_EQ(residue, 0);
            EXPECT_LT(residue, 255);
        }
    }

    // Case 2: Full tank with residue 130 before loop, residue stays 130 unchanged
    {
        PipeTank tank;
        tank.capacity = 1000;
        tank.fluid = 0;
        tank.amount = 1000;
        int64_t residue = 130;
        for (int i = 0; i < 10; ++i) {
            EXPECT_EQ(PipeTankNet_ApplyIntake(tank, 0, residue, 1000), 0);
            EXPECT_EQ(tank.amount, 1000);
            EXPECT_EQ(residue, 130);
        }
    }

    // Case 3: Partially clamped (capacity 100, amount 50, intake 1000 units => 50 ml credited, remainder dropped)
    {
        PipeTank t2;
        t2.capacity = 100;
        t2.fluid = 0;
        t2.amount = 50;
        int64_t r2 = 0;
        EXPECT_EQ(PipeTankNet_ApplyIntake(t2, 0, r2, 1000), 50);
        EXPECT_EQ(t2.amount, 100);
        EXPECT_EQ(r2, 0);
    }
}

TEST(PipeTankNet, ExchangeTickFixedOrderAndLedger) {
    // Main case: pump 1000 units, outlet 500 units, draw 1000 ml
    {
        PipeTank tank;
        tank.capacity = 1000000;
        tank.fluid = kPipeTankEmpty;
        tank.amount = 0;
        int64_t residue = 0;
        PipeTankLedger ledger;

        PipeTankNetTick tick;
        tick.pumpUnits = {1000};
        tick.outletUnits = {500};
        tick.drawMl = {1000};

        int64_t ret = PipeTankNet_ExchangeTick(tank, 0, residue, tick, &ledger);
        EXPECT_EQ(ret, 61274);
        EXPECT_EQ(tank.amount, 29637);
        EXPECT_EQ(residue, 65);
        EXPECT_EQ(ledger.pumped, 61274);
        EXPECT_EQ(ledger.bucket, 0);
    }

    // Same tick with fluid 3 against a tank holding fluid 0: returns 0, ledger.pumped unchanged
    {
        PipeTank tank;
        tank.capacity = 1000000;
        tank.fluid = 0;
        tank.amount = 61274;
        int64_t residue = 130;
        PipeTankLedger ledger;
        ledger.pumped = 5000;

        PipeTankNetTick tick;
        tick.pumpUnits = {1000};
        tick.outletUnits = {500};
        tick.drawMl = {1000};

        int64_t ret = PipeTankNet_ExchangeTick(tank, 3, residue, tick, &ledger);
        EXPECT_EQ(ret, 0);
        EXPECT_EQ(ledger.pumped, 5000);
    }

    // Empty tank, tick {pumpUnits {}, outletUnits {5}, drawMl {}}: returns 0, tank unchanged
    {
        PipeTank tank;
        tank.capacity = 1000000;
        tank.fluid = kPipeTankEmpty;
        tank.amount = 0;
        int64_t residue = 0;

        PipeTankNetTick tick;
        tick.pumpUnits = {};
        tick.outletUnits = {5};
        tick.drawMl = {};

        int64_t ret = PipeTankNet_ExchangeTick(tank, 0, residue, tick);
        EXPECT_EQ(ret, 0);
        EXPECT_EQ(tank.amount, 0);
        EXPECT_EQ(residue, 0);
    }
}

TEST(PipeTankNet, PlacementRefusesMixedFluidJoin) {
    ConduitRun a = MakeRun(1, 0, 8), b = MakeRun(1, 16, 24), mid = MakeRun(1, 8, 16);
    a.id = 1; b.id = 2; mid.id = 3;
    std::vector<PipeTankNetwork> nets = PipeTankNet_Build({a, b});
    ASSERT_EQ(nets.size(), 2u);
    nets[0].tank.fluid = 0; nets[0].tank.amount = 10;
    nets[1].tank.fluid = 3; nets[1].tank.amount = 10;
    EXPECT_FALSE(PipeTankNet_PlaceOk(nets, {a, b}, mid));
    nets[1].tank.amount = 0; // drained: no kind
    EXPECT_TRUE(PipeTankNet_PlaceOk(nets, {a, b}, mid));
    nets[1].residue = 1; // a fraction of a ml still counts
    EXPECT_FALSE(PipeTankNet_PlaceOk(nets, {a, b}, mid));
}

TEST(PipeTankNet, SaveLinesRefuseBadInput) {
    ConduitRun a = MakeRun(1, 0, 8);
    a.id = 7;
    std::vector<PipeTankNetwork> nets = PipeTankNet_Build({a});
    EXPECT_EQ(PipeTankNet_SaveLines(nets), "");
    for (const char* bad : {"belts 0", "pipetank 7 0 5", "pipetank 8 0 5 0", "pipetank 7 0 -5 0", "pipetank 7 -1 5 0"}) {
        EXPECT_FALSE(PipeTankNet_LoadLine(nets, bad)) << bad;
    }
    EXPECT_TRUE(PipeTankNet_LoadLine(nets, "pipetank 7 0 5000 9\n")); // over the 1000 ml capacity: kept
    EXPECT_FALSE(PipeTankNet_LoadLine(nets, "pipetank 7 3 1 0"));
    EXPECT_FALSE(PipeTankNet_LoadLine(nets, "pipetank 7 0 5000 9")); // a repeated line adds nothing
    EXPECT_EQ(PipeTankNet_SaveLines(nets), "pipetank 7 0 5000 9\n");
}

TEST(PipeTankNet, DrainedByPourOrDrawHasNoKind) {
    PipeTank tank;
    tank.capacity = 100000;
    int64_t residue = 0;
    PipeTankNet_ApplyIntake(tank, 0, residue, 255); // exactly one cell
    PipeTankNet_ApplyPour(tank, residue, 255);
    EXPECT_EQ(tank.fluid, kPipeTankEmpty);

    PipeTankNet_ApplyIntake(tank, 0, residue, 255);
    PipeTankNetTick tick;
    tick.drawMl = {kPipeTankCellUnitMl};
    PipeTankNet_ExchangeTick(tank, 0, residue, tick);
    EXPECT_EQ(tank.amount, 0);
    EXPECT_EQ(tank.fluid, kPipeTankEmpty);
}

// World units -> pump -> network -> outlet -> world, with a save/load and a split and re-merge on the way: the total in
// 1/255 ml (world units * 15625 + amount * 255 + residue) never changes.
TEST(PipeTankNet, ClosedLoopZeroDriftThroughSaveAndRebuild) {
    ConduitRun a = MakeRun(4, 0, 8), b = MakeRun(4, 8, 16), c = MakeRun(4, 16, 24);
    a.id = 1; b.id = 2; c.id = 3;
    const std::vector<ConduitRun> full = {a, b, c}, cut = {a, c};
    ASSERT_EQ(PipeTankNet_Build(full).size(), 1u);
    ASSERT_EQ(PipeTankNet_Build(cut).size(), 2u); // so the rebuilds below really split and merge
    std::vector<PipeTankNetwork> nets = PipeTankNet_Build(full);
    int64_t world = 100000; // fill units
    const int64_t total = world * kPipeTankCellUnitMl;
    auto held = [&] {
        int64_t h = world * kPipeTankCellUnitMl;
        for (const PipeTankNetwork& n : nets) h += n.tank.amount * kPipeTankFillUnitsPerCell + n.residue;
        return h;
    };
    for (int tick = 0; tick < 2000; ++tick) {
        for (PipeTankNetwork& n : nets) {
            // intake only what fits whole: a clamped intake drops its remainder
            int64_t in = std::min<int64_t>(world, 1 + tick % 7);
            if (PipeTankNet_IntakeCreditMl(in) + 1 > n.tank.capacity - n.tank.amount) in = 0;
            PipeTankNet_ApplyIntake(n.tank, 0, n.residue, in);
            world -= in;
            const int64_t out = std::min<int64_t>(PipeTankNet_PourUnits(n.tank, n.residue), tick % 5);
            PipeTankNet_ApplyPour(n.tank, n.residue, out);
            world += out;
        }
        ASSERT_EQ(held(), total) << "tick " << tick;
        if (tick % 97 == 0) {
            const std::string text = PipeTankNet_SaveLines(nets);
            nets = PipeTankNet_Build(nets.size() == 1 ? full : cut);
            for (size_t at = 0; at < text.size(); at = text.find('\n', at) + 1) {
                ASSERT_TRUE(PipeTankNet_LoadLine(nets, text.c_str() + at)) << "tick " << tick << ": " << text;
            }
            ASSERT_EQ(held(), total) << "load, tick " << tick;
        }
        if (tick % 131 == 130) {
            nets = PipeTankNet_Rebuild(nets, nets.size() == 1 ? cut : full);
            ASSERT_EQ(held(), total) << "rebuild, tick " << tick;
        }
    }
}

TEST(PipeTankNet, CellsJoinByFaceAndCarryThroughSplitAndMerge) {
    // an L of 3 across zero, one cell diagonal to it, a repeat
    const std::vector<CInt3> cells = {{0, 0, 0}, {-1, 0, 0}, {0, 0, 1}, {1, 1, 1}, {0, 0, 0}};
    std::vector<PipeTankNetwork> nets = PipeTankNet_BuildCells(cells);
    ASSERT_EQ(nets.size(), 2u);
    EXPECT_EQ(nets[0].runIds.front(), PipeTankNet_CellKey({-1, 0, 0}));
    EXPECT_EQ(nets[0].tank.capacity, 3000);
    EXPECT_EQ(nets[1].tank.capacity, 1000);

    nets[0].tank.fluid = 0; nets[0].tank.amount = 2001; nets[0].residue = 7;
    std::vector<PipeTankNetwork> cut = PipeTankNet_RebuildCells(nets, {{-1, 0, 0}, {0, 0, 1}}); // the corner goes
    ASSERT_EQ(cut.size(), 2u);
    EXPECT_EQ(cut[0].tank.amount, 1000);
    EXPECT_EQ(cut[1].tank.amount, 1001); // the split's remainder, over capacity: kept
    EXPECT_EQ(cut[1].residue, 7);
    std::vector<PipeTankNetwork> whole = PipeTankNet_RebuildCells(cut, cells);
    EXPECT_EQ(whole[0].tank.amount, 2001);
    EXPECT_EQ(whole[0].residue, 7);
}

TEST(PipeTankNet, CellsRefuseMixedJoinAndReloadTheirLines) {
    const std::vector<CInt3> cells = {{0, 0, 0}, {2, 0, 0}};
    std::vector<PipeTankNetwork> nets = PipeTankNet_BuildCells(cells);
    ASSERT_EQ(nets.size(), 2u);
    nets[0].tank.fluid = 0; nets[0].tank.amount = 400;
    nets[1].tank.fluid = 3; nets[1].tank.amount = 500;
    EXPECT_FALSE(PipeTankNet_PlaceCellOk(nets, {1, 0, 0}));
    EXPECT_TRUE(PipeTankNet_PlaceCellOk(nets, {1, 1, 0})); // touches neither by a face
    EXPECT_TRUE(PipeTankNet_PlaceCellOk(nets, {3, 0, 0}));

    const std::string text = PipeTankNet_SaveLines(nets);
    std::vector<PipeTankNetwork> loaded = PipeTankNet_BuildCells(cells);
    for (size_t at = 0; at < text.size(); at = text.find('\n', at) + 1) {
        ASSERT_TRUE(PipeTankNet_LoadLine(loaded, text.c_str() + at)) << text;
    }
    EXPECT_EQ(PipeTankNet_SaveLines(loaded), text);
}

TEST(PipeTankNet, SingleDestinationCarriesAHugeAmountUnchanged) {
    const std::vector<CInt3> cells = {{0, 0, 0}, {1, 0, 0}};
    std::vector<PipeTankNetwork> nets = PipeTankNet_BuildCells(cells);
    ASSERT_EQ(nets.size(), 1u);
    nets[0].tank.fluid = 0;
    nets[0].tank.amount = INT64_MAX / 2 + 1; // times two members is past int64
    const std::vector<PipeTankNetwork> rebuilt = PipeTankNet_RebuildCells(nets, cells);
    ASSERT_EQ(rebuilt.size(), 1u);
    EXPECT_EQ(rebuilt[0].tank.amount, INT64_MAX / 2 + 1);
}

TEST(PipeTankNet, PassesLoseNoFillUnit) { // (#3682) closed loop: taken == poured + drawn + held, every pass
    for (int outlets : { 0, 1, 3, 7 }) {
        for (int tanks : { 0, 1, 2 }) {
            if (outlets == 0 && tanks == 0) continue;
            PipeTank tank;
            int64_t residue = 0, taken = 0, given = 0; // 1/255 ml
            PipeTankLedger ledger;
            for (int n = 0; n < 500; ++n) {
                const int64_t units = 1 + (n * 977) % 8160;
                std::vector<int> rooms;
                for (int t = 0; t < tanks; ++t) rooms.push_back(100 + (n * 131 + t * 977) % 3900);
                const PipeTankPass p = PipeTankNet_RunPass(tank, residue, units, rooms, outlets, &ledger);
                taken += units * kPipeTankCellUnitMl;
                for (int64_t u : p.outletUnits) given += u * kPipeTankCellUnitMl;
                for (size_t t = 0; t < p.drawLitres.size(); ++t) {
                    ASSERT_LE(p.drawLitres[t], rooms[t]);
                    given += (int64_t)p.drawLitres[t] * 1000 * kPipeTankFillUnitsPerCell;
                }
                ASSERT_EQ(taken, given + tank.amount * kPipeTankFillUnitsPerCell + residue) << outlets << "/" << tanks << " pass " << n;
                if (outlets > 0) {
                    ASSERT_LT(tank.amount, 1000 * (tanks + 1) + 62);
                }
            }
            ASSERT_LE(std::abs(ledger.pumped - taken / kPipeTankFillUnitsPerCell), 500); // ApplyIntake floors once a pass
        }
    }
}

TEST(PipeTankNet, TanksAloneFillToTheirRoom) { // (#3682)
    PipeTank tank;
    int64_t residue = 0;
    const int64_t units = PipeTankNet_UnitsForRoom(tank, residue, 500);
    EXPECT_EQ(units, 8160); // one water unit
    const PipeTankPass p = PipeTankNet_RunPass(tank, residue, units, { 500 }, 0);
    ASSERT_EQ(p.drawLitres.size(), 1u);
    EXPECT_EQ(p.drawLitres[0], 500);
    EXPECT_EQ(tank.amount, 0);
    EXPECT_EQ(residue, 0);
}
#endif // RAYLIBGAME_UNIT_TESTS
