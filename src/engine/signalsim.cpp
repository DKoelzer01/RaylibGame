#include "signalsim.h"

#include <algorithm>
#include <map>
#include <vector>

SignalGraph Signal_BuildGraph(const std::vector<WireRun>& runs, const std::vector<ConduitPortHit>& ports) {
    SignalGraph g;
    g.portNode.assign(ports.size(), -1);

    // 1. Nodes: walk runs in order, points in order; dedupe by CInt3.
    std::map<CInt3, int> nodeOf;
    auto nodeAt = [&](CInt3 at) -> int {
        auto it = nodeOf.find(at);
        if (it != nodeOf.end()) return it->second;
        const int idx = (int)g.nodes.size();
        WireNode n; n.at = at;
        g.nodes.push_back(n);
        nodeOf[at] = idx;
        return idx;
    };

    // Map each run to its node indices.
    std::vector<std::vector<int>> runNodes(runs.size());
    for (size_t i = 0; i < runs.size(); i++) {
        for (const CInt3& p : runs[i].points) {
            runNodes[i].push_back(nodeAt(p));
        }
    }

    // 2. Joins between runs (DSU over nodes, flood fill).
    // DSU
    std::vector<int> dsu(g.nodes.size());
    for (size_t i = 0; i < dsu.size(); i++) dsu[i] = (int)i;
    std::function<int(int)> find = [&](int x) -> int {
        while (dsu[x] != x) { dsu[x] = dsu[dsu[x]]; x = dsu[x]; }
        return x;
    };
    auto join = [&](int a, int b) {
        a = find(a); b = find(b);
        if (a != b) dsu[std::max(a, b)] = std::min(a, b);
    };

    // Within each run: connect consecutive nodes.
    for (size_t i = 0; i < runs.size(); i++) {
        for (size_t k = 1; k < runNodes[i].size(); k++) {
            join(runNodes[i][k - 1], runNodes[i][k]);
        }
    }

    // Between runs: check join conditions.
    for (size_t i = 0; i < runs.size(); i++) {
        for (size_t j = i + 1; j < runs.size(); j++) {
            bool joins = false;
            // Shared slot: same position in both runs.
            for (const CInt3& pi : runs[i].points) {
                for (const CInt3& pj : runs[j].points) {
                    if (pi == pj) { joins = true; break; }
                }
                if (joins) break;
            }
            // Proximity: an end slot of one is within kWireJoinSlots of an end slot of the other on exactly one axis.
            if (!joins) {
                CInt3 endsI[2] = { runs[i].points.front(), runs[i].points.back() };
                CInt3 endsJ[2] = { runs[j].points.front(), runs[j].points.back() };
                for (int ei = 0; ei < 2 && !joins; ei++) {
                    for (int ej = 0; ej < 2 && !joins; ej++) {
                        const CInt3& a = endsI[ei];
                        const CInt3& b = endsJ[ej];
                        if (a == b) continue; // slots not equal required
                        const int dx = std::abs(a.x - b.x);
                        const int dy = std::abs(a.y - b.y);
                        const int dz = std::abs(a.z - b.z);
                        // exactly one axis differs
                        int diffs = (dx > 0 ? 1 : 0) + (dy > 0 ? 1 : 0) + (dz > 0 ? 1 : 0);
                        if (diffs != 1) continue;
                        // that axis differs by at most kWireJoinSlots
                        int maxDiff = std::max(dx, std::max(dy, dz));
                        if (maxDiff <= kWireJoinSlots) {
                            // Join the end nodes of the two runs.
                            int ni = (ei == 0) ? runNodes[i].front() : runNodes[i].back();
                            int nj = (ej == 0) ? runNodes[j].front() : runNodes[j].back();
                            join(ni, nj);
                            joins = true;
                        }
                    }
                }
            }
            if (joins) {
                // Union all nodes of both runs.
                for (int ni : runNodes[i]) {
                    for (int nj : runNodes[j]) {
                        join(ni, nj);
                    }
                }
            }
        }
    }

    // 3. component[n] = network id, ids in order of each network's lowest node index.
    g.component.assign(g.nodes.size(), -1);
    std::map<int, int> idOfRoot;
    for (size_t n = 0; n < g.nodes.size(); n++) {
        const int r = find((int)n);
        auto it = idOfRoot.find(r);
        if (it == idOfRoot.end()) it = idOfRoot.emplace(r, g.networks++).first;
        g.component[n] = it->second;
    }

    // 4. Ports: per hit in order, first node with at == hit.slot; set owner/port only while owner < 0.
    for (size_t q = 0; q < ports.size(); q++) {
        for (size_t n = 0; n < g.nodes.size(); n++) {
            if (g.nodes[n].at == ports[q].slot) {
                g.portNode[q] = (int)n;
                if (g.nodes[n].owner < 0) {
                    g.nodes[n].owner = ports[q].owner;
                    g.nodes[n].port = ports[q].port;
                }
                break;
            }
        }
    }

    return g;
}

int Signal_NetworkOf(const SignalGraph& g, int node) {
    if (node < 0 || node >= (int)g.component.size()) return -1;
    return g.component[node];
}

std::vector<SignalNetwork> Signal_Networks(const SignalGraph& g, const std::vector<Signal>& perNode) {
    std::vector<SignalNetwork> result(g.networks);
    for (int n = 0; n < g.networks; n++) result[n].id = n;

    // Sum by signal id in node order for deterministic integer totals.
    std::vector<std::map<int, int64_t>> sums(g.networks);
    for (size_t node = 0; node < g.nodes.size(); node++) {
        const int net = g.component[node];
        if (net < 0 || net >= g.networks || node >= perNode.size()) continue;
        result[net].nodes.push_back((int)node);
        const Signal& s = perNode[node];
        if (s.id != 0) sums[net][s.id] += s.value;
    }

    for (int n = 0; n < g.networks; n++) {
        // std::map iterates by signal id ascending; integer sums clamp only at the high limit.
        for (const auto& kv : sums[n]) {
            int64_t value = kv.second;
            if (value > kSignalLimit) value = kSignalLimit;
            if (value != 0) result[n].values.push_back({ kv.first, value });
        }
    }

    return result;
}

bool Signal_Matches(const SignalNetwork& net, int signalId, int cmp, int64_t threshold) {
    int64_t v = 0;
    for (const Signal& s : net.values) {
        if (s.id == signalId) { v = s.value; break; }
    }
    if (cmp == 0) return v < threshold;
    if (cmp == 1) return v == threshold;
    if (cmp == 2) return v > threshold;
    return false;
}

Signal Signal_Arith(const SignalNetwork& net, int a, int op, int b, int c) {
    auto value = [&net](int id) -> int64_t {
        for (const Signal& s : net.values) {
            if (s.id == id) return s.value;
        }
        return 0;
    };
    Signal result;
    result.id = a;
    if (op == 0) {
        result.value = value(b) + value(c);
    } else if (op == 1) {
        result.value = value(b) - value(c);
    } else if (op == 2) {
        result.value = value(b) * value(c);
    } else if (op == 3) {
        const int64_t vc = value(c);
        result.value = (vc == 0) ? 0 : value(b) / vc;
    } else {
        result.value = 0;
    }
    if (result.value > kSignalLimit) result.value = kSignalLimit;
    return result;
}

std::vector<Signal> Signal_Filter(const SignalNetwork& net, int signalId) {
    std::vector<Signal> result;
    for (const Signal& s : net.values) {
        if (s.id != signalId) result.push_back(s);
    }
    return result;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"

TEST(Signal, BuildGraphJoinsRunsAtASharedSlot) {
    // Run A {(0,0,0),(16,0,0)}, B {(16,0,0),(16,0,8)}: share slot (16,0,0).
    std::vector<WireRun> runs = {
        { 0, { {0,0,0}, {16,0,0} } },
        { 1, { {16,0,0}, {16,0,8} } }
    };
    const SignalGraph g = Signal_BuildGraph(runs, {});
    ASSERT_EQ(g.nodes.size(), 3u);
    EXPECT_EQ(g.networks, 1);
    for (int c : g.component) EXPECT_EQ(c, 0);
}

TEST(Signal, BuildGraphLeavesSeparateNetworksApart) {
    // A {(0,0,0),(8,0,0)}, B {(12,0,0),(20,0,0)}: ends 4 slots apart on x axis -> separate.
    std::vector<WireRun> runs1 = {
        { 0, { {0,0,0}, {8,0,0} } },
        { 1, { {12,0,0}, {20,0,0} } }
    };
    SignalGraph g = Signal_BuildGraph(runs1, {});
    EXPECT_EQ(g.networks, 2);
    ASSERT_EQ(g.component.size(), 4u);
    EXPECT_EQ(g.component[0], 0);
    EXPECT_EQ(g.component[1], 0);
    EXPECT_EQ(g.component[2], 1);
    EXPECT_EQ(g.component[3], 1);

    // B {(9,0,0),(20,0,0)}: end (9,0,0) is 1 slot from (8,0,0) on x axis -> join.
    std::vector<WireRun> runs2 = {
        { 0, { {0,0,0}, {8,0,0} } },
        { 1, { {9,0,0}, {20,0,0} } }
    };
    g = Signal_BuildGraph(runs2, {});
    EXPECT_EQ(g.networks, 1);
}

TEST(Signal, PortHitFindsItsNode) {
    std::vector<WireRun> runs = { { 0, { {0,0,0}, {8,0,0} } } };
    std::vector<ConduitPortHit> ports = { { {0,0,0}, 3, 1 }, { {100,0,0}, 4, 0 } };
    const SignalGraph g = Signal_BuildGraph(runs, ports);
    ASSERT_EQ(g.portNode.size(), 2u);
    EXPECT_EQ(g.portNode[0], 0);
    EXPECT_EQ(g.portNode[1], -1);
    EXPECT_EQ(g.nodes[0].owner, 3);
    EXPECT_EQ(g.nodes[0].port, 1);
    EXPECT_EQ(Signal_NetworkOf(g, 0), 0);
    EXPECT_EQ(Signal_NetworkOf(g, 99), -1);
}

TEST(Signal, NetworksSumPerNodeId) {
    // Runs A and B join at ends one slot apart on the x axis: four nodes in network 0.
    std::vector<WireRun> runs = {
        { 0, { {0,0,0}, {8,0,0} } },
        { 1, { {9,0,0}, {17,0,0} } }
    };
    const SignalGraph g = Signal_BuildGraph(runs, {});
    const std::vector<Signal> perNode = {
        {1, 5}, {2, 3}, {1, 7}, {3, -4}
    };
    const std::vector<SignalNetwork> networks = Signal_Networks(g, perNode);
    ASSERT_EQ(networks.size(), 1u);
    EXPECT_EQ(networks[0].id, 0);
    EXPECT_EQ(networks[0].nodes, (std::vector<int>{0, 1, 2, 3}));
    ASSERT_EQ(networks[0].values.size(), 3u);
    EXPECT_EQ(networks[0].values[0].id, 1);
    EXPECT_EQ(networks[0].values[0].value, 12);
    EXPECT_EQ(networks[0].values[1].id, 2);
    EXPECT_EQ(networks[0].values[1].value, 3);
    EXPECT_EQ(networks[0].values[2].id, 3);
    EXPECT_EQ(networks[0].values[2].value, -4);
}

TEST(Signal, SumClampsAtSignalLimit) {
    std::vector<WireRun> runs = { { 0, { {0,0,0}, {8,0,0} } } };
    const SignalGraph g = Signal_BuildGraph(runs, {});
    const std::vector<Signal> perNode = {
        {1, kSignalLimit}, {1, kSignalLimit}
    };
    const std::vector<SignalNetwork> networks = Signal_Networks(g, perNode);
    ASSERT_EQ(networks.size(), 1u);
    ASSERT_EQ(networks[0].values.size(), 1u);
    EXPECT_EQ(networks[0].values[0].id, 1);
    EXPECT_EQ(networks[0].values[0].value, kSignalLimit);
}

TEST(Signal, ZeroSumsDrop) {
    std::vector<WireRun> runs = { { 0, { {0,0,0}, {8,0,0} } } };
    const SignalGraph g = Signal_BuildGraph(runs, {});
    const std::vector<Signal> perNode = {
        {1, 0}, {1, -5}, {2, 0}, {0, 9}
    };
    const std::vector<SignalNetwork> networks = Signal_Networks(g, perNode);
    ASSERT_EQ(networks.size(), 1u);
    ASSERT_EQ(networks[0].values.size(), 1u);
    EXPECT_EQ(networks[0].values[0].id, 1);
    EXPECT_EQ(networks[0].values[0].value, -5);
}

TEST(Signal, MatchesCompares) {
    SignalNetwork net; net.id = 0; net.values = { {1,10}, {2,-3} };
    EXPECT_TRUE(Signal_Matches(net, 1, 0, 11));
    EXPECT_FALSE(Signal_Matches(net, 1, 0, 10));
    EXPECT_TRUE(Signal_Matches(net, 1, 1, 10));
    EXPECT_TRUE(Signal_Matches(net, 1, 2, 9));
    EXPECT_TRUE(Signal_Matches(net, 2, 0, 0));
    EXPECT_TRUE(Signal_Matches(net, 3, 1, 0));
    EXPECT_FALSE(Signal_Matches(net, 3, 2, 0));
}

TEST(Signal, ArithOps) {
    // a, b and c are three different signals with different values: reading a as an operand can't pass.
    SignalNetwork net; net.id = 0; net.values = { {1,100}, {2,-3}, {4,21} };
    const Signal add = Signal_Arith(net, 1, 0, 4, 2);
    EXPECT_EQ(add.id, 1);
    EXPECT_EQ(add.value, 18);
    const Signal sub = Signal_Arith(net, 1, 1, 4, 2);
    EXPECT_EQ(sub.id, 1);
    EXPECT_EQ(sub.value, 24);
    const Signal mul = Signal_Arith(net, 1, 2, 4, 2);
    EXPECT_EQ(mul.id, 1);
    EXPECT_EQ(mul.value, -63);
    const Signal div = Signal_Arith(net, 1, 3, 4, 2);
    EXPECT_EQ(div.id, 1);
    EXPECT_EQ(div.value, -7);
    const Signal missing = Signal_Arith(net, 1, 0, 3, 4);  // signal 3 is not on the network: reads 0
    EXPECT_EQ(missing.id, 1);
    EXPECT_EQ(missing.value, 21);
}

TEST(Signal, DivByZeroIsZero) {
    SignalNetwork net; net.id = 0; net.values = { {1,10}, {2,-3}, {4,2} };
    const Signal byZero = Signal_Arith(net, 1, 3, 2, 0);
    EXPECT_EQ(byZero.id, 1);
    EXPECT_EQ(byZero.value, 0);
    const Signal trunc = Signal_Arith(net, 1, 3, 2, 4);  // -3 / 2
    EXPECT_EQ(trunc.id, 1);
    EXPECT_EQ(trunc.value, -1);  // C++ integer division truncates toward zero: -3 / 2 == -1.
    const Signal missingDivisor = Signal_Arith(net, 1, 3, 3, 2);
    EXPECT_EQ(missingDivisor.id, 1);
    EXPECT_EQ(missingDivisor.value, 0);
}

TEST(Signal, FilterDropsOneSignal) {
    SignalNetwork net; net.id = 0; net.values = { {1,10}, {2,-3} };
    const std::vector<Signal> filtered = Signal_Filter(net, 1);
    ASSERT_EQ(filtered.size(), 1u);
    EXPECT_EQ(filtered[0].id, 2);
    EXPECT_EQ(filtered[0].value, -3);
    const std::vector<Signal> untouched = Signal_Filter(net, 3);
    ASSERT_EQ(untouched.size(), net.values.size());
    for (size_t i = 0; i < net.values.size(); i++) {
        EXPECT_EQ(untouched[i].id, net.values[i].id);
        EXPECT_EQ(untouched[i].value, net.values[i].value);
    }
    SignalNetwork empty; empty.id = 0; empty.values = {};
    EXPECT_TRUE(Signal_Filter(empty, 1).empty());
}

#endif // RAYLIBGAME_UNIT_TESTS
