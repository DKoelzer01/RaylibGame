#include "pipetanknet.h"

#include <algorithm>
#include <map>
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

#endif // RAYLIBGAME_UNIT_TESTS
