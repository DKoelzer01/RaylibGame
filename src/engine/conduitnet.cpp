#include "conduitnet.h"

#include <algorithm>
#include <atomic>
#include <cstdlib>
#include <map>
#include <numeric>
#include <queue>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>

int64_t Conduit_RunCapacity(const ConduitRun& run, const ConduitMaterial& mat) {
    if (run.kind == ConduitKind::Belt) return mat.speed; // one lane: the size is the width, not more lanes
    const int64_t s2 = (int64_t)run.size * run.size;
    return (run.kind == ConduitKind::Cable ? (int64_t)mat.volts : (int64_t)mat.flow) * s2;
}

namespace {
// Closest centreline slot of the run to p, and its arc distance from the first point.
struct Proj { CInt3 at; int64_t arc = 0; int64_t d2 = 0; };

Proj ProjectOnRun(const ConduitRun& run, CInt3 p) {
    Proj best; bool have = false;
    int64_t base = 0;
    for (size_t i = 0; i + 1 < run.points.size(); i++) {
        const CInt3 a = run.points[i], b = run.points[i + 1];
        CInt3 q = a;
        const int64_t len = std::abs(b.x - a.x) + std::abs(b.y - a.y) + std::abs(b.z - a.z);
        int64_t off = 0;
        if (a.x != b.x)      { q.x = std::min(std::max(p.x, std::min(a.x, b.x)), std::max(a.x, b.x)); off = std::abs(q.x - a.x); }
        else if (a.y != b.y) { q.y = std::min(std::max(p.y, std::min(a.y, b.y)), std::max(a.y, b.y)); off = std::abs(q.y - a.y); }
        else if (a.z != b.z) { q.z = std::min(std::max(p.z, std::min(a.z, b.z)), std::max(a.z, b.z)); off = std::abs(q.z - a.z); }
        const int64_t dx = p.x - q.x, dy = p.y - q.y, dz = p.z - q.z;
        const int64_t d2 = dx * dx + dy * dy + dz * dz;
        if (!have || d2 < best.d2) { best.at = q; best.arc = base + off; best.d2 = d2; have = true; }
        base += len;
    }
    if (!have && !run.points.empty()) best.at = run.points[0];
    return best;
}

struct DSU {
    std::vector<int> p;
    explicit DSU(int n) : p(n) { std::iota(p.begin(), p.end(), 0); }
    int find(int x) { while (p[x] != x) { p[x] = p[p[x]]; x = p[x]; } return x; }
    void join(int a, int b) { a = find(a); b = find(b); if (a != b) p[std::max(a, b)] = std::min(a, b); }
};

typedef std::pair<std::string, CInt3> NodeKey; // (kind+material, position): different kinds/materials never share a node
} // namespace

ConduitGraph Conduit_BuildGraph(const std::vector<ConduitRun>& runsIn, const ConduitCatalog& cat, const std::vector<ConduitPortHit>& ports) {
    ConduitGraph g;
    g.portNode.assign(ports.size(), -1);

    std::vector<const ConduitRun*> runs;
    for (const ConduitRun& r : runsIn) if (r.points.size() >= 2) runs.push_back(&r);
    std::stable_sort(runs.begin(), runs.end(), [](const ConduitRun* a, const ConduitRun* b) { return a->id < b->id; });

    // Small int per distinct (prefix, material), assigned in order of first appearance in the id-sorted runs;
    // prefixes: Cable 0, Pipe 1, any other kind 2 (Belt and Tube share 2, as "b:" did).
    std::map<std::pair<int, std::string>, int> interner;
    std::vector<std::vector<CInt3>> slots(runs.size());
    std::vector<int> key(runs.size());
    for (size_t i = 0; i < runs.size(); i++) {
        slots[i] = Conduit_Slots(*runs[i]);
        const int prefix = runs[i]->kind == ConduitKind::Cable ? 0 : runs[i]->kind == ConduitKind::Pipe ? 1 : 2;
        const auto p = std::make_pair(prefix, runs[i]->material);
        auto it = interner.find(p);
        if (it == interner.end()) it = interner.emplace(p, (int)interner.size()).first;
        key[i] = it->second;
    }

    struct Key { int key; CInt3 at; bool operator==(const Key& o) const { return key == o.key && at == o.at; } };
    struct KeyHash {
        size_t operator()(const Key& k) const {
            size_t h = std::hash<int>{}(k.key);
            h ^= std::hash<int>{}(k.at.x) + 0x9e3779b9u + (h << 6) + (h >> 2);
            h ^= std::hash<int>{}(k.at.y) + 0x9e3779b9u + (h << 6) + (h >> 2);
            h ^= std::hash<int>{}(k.at.z) + 0x9e3779b9u + (h << 6) + (h >> 2);
            return h;
        }
    };
    struct CInt3Hash {
        size_t operator()(const CInt3& at) const {
            size_t h = std::hash<int>{}(at.x);
            h ^= std::hash<int>{}(at.y) + 0x9e3779b9u + (h << 6) + (h >> 2);
            h ^= std::hash<int>{}(at.z) + 0x9e3779b9u + (h << 6) + (h >> 2);
            return h;
        }
    };

    std::unordered_map<Key, int, KeyHash> nodeOf;
    auto nodeAt = [&](int k, CInt3 at) {
        auto it = nodeOf.find(Key{k, at});
        if (it != nodeOf.end()) return it->second;
        const int idx = (int)g.nodes.size();
        ConduitNode n; n.at = at;
        g.nodes.push_back(n);
        nodeOf[Key{k, at}] = idx;
        return idx;
    };

    // Which runs (of one key) hold a slot, lowest index first: the joint searches below look a run end up here instead of
    // testing it against every other run (quadratic in a plot's cables: a factory's first layout stalled the sim for seconds).
    // Only end keys can ever be looked up, so build holders for those slots only.
    std::unordered_set<Key, KeyHash> endKeys;
    for (size_t i = 0; i < runs.size(); i++) {
        endKeys.insert(Key{key[i], runs[i]->points.front()});
        endKeys.insert(Key{key[i], runs[i]->points.back()});
    }
    std::unordered_map<Key, std::vector<int>, KeyHash> holders;
    for (size_t i = 0; i < runs.size(); i++)
        for (const CInt3& at : slots[i]) {
            if (!endKeys.count(Key{key[i], at})) continue;
            std::vector<int>& h = holders[Key{key[i], at}];
            if (h.empty() || h.back() != (int)i) h.push_back((int)i);
        }

    // Each run's effective end positions: an end inside another run's slots moves onto that run's centreline (the joint).
    std::vector<std::pair<CInt3, CInt3>> endPos(runs.size());
    for (size_t i = 0; i < runs.size(); i++) {
        CInt3 e[2] = { runs[i]->points.front(), runs[i]->points.back() };
        for (int k = 0; k < 2; k++) {
            const auto h = holders.find(Key{key[i], e[k]});
            if (h == holders.end()) continue;
            for (int j : h->second) {
                if (j == (int)i) continue;
                e[k] = ProjectOnRun(*runs[j], e[k]).at;
                break; // the first run (lowest id) that holds the end
            }
        }
        endPos[i] = { e[0], e[1] };
    }

    // joints[i]: the other runs' ends inside run i's slots, in run then end order
    std::vector<std::vector<CInt3>> joints(runs.size());
    for (size_t j = 0; j < runs.size(); j++)
        for (const CInt3& oe : { runs[j]->points.front(), runs[j]->points.back() }) {
            const auto h = holders.find(Key{key[j], oe});
            if (h == holders.end()) continue;
            for (int i : h->second) if (i != (int)j) joints[i].push_back(oe);
        }

    std::vector<std::pair<int, int>> endNodes(runs.size(), { -1, -1 }); // node of the run's first / last point
    for (size_t i = 0; i < runs.size(); i++) {
        const ConduitRun& R = *runs[i];
        struct Item { int64_t arc; CInt3 at; int end; }; // end: 0 first, 1 last, -1 other
        std::vector<Item> items;
        // corners and ends
        int64_t arc = 0;
        for (size_t p = 0; p < R.points.size(); p++) {
            if (p > 0) {
                const CInt3 a = R.points[p - 1], b = R.points[p];
                arc += std::abs(b.x - a.x) + std::abs(b.y - a.y) + std::abs(b.z - a.z);
            }
            Item it; it.arc = arc; it.at = R.points[p]; it.end = -1;
            if (p == 0) { it.end = 0; it.at = endPos[i].first; }
            else if (p + 1 == R.points.size()) { it.end = 1; it.at = endPos[i].second; }
            items.push_back(it);
        }
        // joints: other runs' ends inside this run's slots
        for (const CInt3& oe : joints[i]) {
            const Proj pr = ProjectOnRun(R, oe);
            Item it; it.arc = pr.arc; it.at = pr.at; it.end = -1;
            items.push_back(it);
        }
        std::stable_sort(items.begin(), items.end(), [](const Item& a, const Item& b) { return a.arc < b.arc; });

        const ConduitMaterial* mat = cat.find(R.material);
        const int64_t cap = mat ? Conduit_RunCapacity(R, *mat) : 0;
        int prevNode = -1; int64_t prevArc = 0;
        for (const Item& it : items) {
            const int n = nodeAt(key[i], it.at);
            if (it.end == 0) endNodes[i].first = n;
            if (it.end == 1) endNodes[i].second = n;
            if (prevNode >= 0 && n != prevNode && it.arc > prevArc) {
                ConduitEdge e; e.a = prevNode; e.b = n; e.runId = R.id; e.capacity = cap; e.length = it.arc - prevArc;
                g.edges.push_back(e);
            }
            if (prevNode < 0 || n != prevNode) { prevNode = n; prevArc = it.arc; }
        }
    }

    // ports: the first run (by id) with an end exactly on the slot
    std::unordered_map<CInt3, int, CInt3Hash> endAt; // any kind: an end slot -> its node, from the first run that ends there
    for (size_t i = 0; i < runs.size(); i++) {
        const CInt3 a = runs[i]->points.front(), b = runs[i]->points.back();
        if (endNodes[i].first >= 0) endAt.emplace(a, endNodes[i].first);
        if (!(b == a) && endNodes[i].second >= 0) endAt.emplace(b, endNodes[i].second);
    }
    for (size_t q = 0; q < ports.size(); q++) {
        const auto it = endAt.find(ports[q].slot);
        if (it == endAt.end()) continue;
        const int n = it->second;
        g.portNode[q] = n;
        if (g.nodes[n].owner < 0) { g.nodes[n].owner = ports[q].owner; g.nodes[n].port = ports[q].port; }
    }

    Conduit_IndexNetworks(g);
    return g;
}

void Conduit_IndexNetworks(ConduitGraph& g) {
    // components, numbered by the lowest node index
    DSU dsu((int)g.nodes.size());
    for (const ConduitEdge& e : g.edges) dsu.join(e.a, e.b);
    g.component.assign(g.nodes.size(), -1);
    g.networks = 0;
    std::vector<int> idOfRoot(g.nodes.size(), -1);
    g.netNodes.clear(); g.netEdges.clear();
    for (size_t n = 0; n < g.nodes.size(); n++) {
        const int r = dsu.find((int)n);
        if (idOfRoot[r] < 0) { idOfRoot[r] = g.networks++; g.netNodes.emplace_back(); g.netEdges.emplace_back(); }
        g.component[n] = idOfRoot[r];
        g.netNodes[idOfRoot[r]].push_back((int)n);
    }
    for (size_t i = 0; i < g.edges.size(); i++) g.netEdges[g.component[g.edges[i].a]].push_back((int)i);
    g.netEdgesIndexed = g.edges.size();
}

namespace {
struct FlowArc { int to; int64_t cap; };
struct Dinic {
    std::vector<FlowArc> arcs;             // arc i and i^1 are a pair
    std::vector<std::vector<int>> adj;
    std::vector<int> level, it;
    explicit Dinic(int n) : adj(n), level(n), it(n) {}
    int add(int a, int b, int64_t cap, int64_t rev = 0) {
        const int id = (int)arcs.size();
        arcs.push_back({ b, cap }); adj[a].push_back(id);
        arcs.push_back({ a, rev }); adj[b].push_back(id + 1);
        return id;
    }
    bool bfs(int s, int t) {
        std::fill(level.begin(), level.end(), -1);
        std::queue<int> q; q.push(s); level[s] = 0;
        while (!q.empty()) {
            const int u = q.front(); q.pop();
            for (int id : adj[u]) if (arcs[id].cap > 0 && level[arcs[id].to] < 0) { level[arcs[id].to] = level[u] + 1; q.push(arcs[id].to); }
        }
        return level[t] >= 0;
    }
    int64_t dfs(int u, int t, int64_t f) {
        if (u == t) return f;
        for (int& i = it[u]; i < (int)adj[u].size(); i++) {
            const int id = adj[u][i];
            const int v = arcs[id].to;
            if (arcs[id].cap <= 0 || level[v] != level[u] + 1) continue;
            const int64_t d = dfs(v, t, std::min(f, arcs[id].cap));
            if (d > 0) { arcs[id].cap -= d; arcs[id ^ 1].cap += d; return d; }
        }
        return 0;
    }
    void run(int s, int t) {
        while (bfs(s, t)) {
            std::fill(it.begin(), it.end(), 0);
            while (dfs(s, t, INT64_MAX) > 0) {}
        }
    }
};
std::atomic<int64_t> flowWork{ 0 };
} // namespace

int64_t Conduit_FlowWork() { return flowWork.load(); }

std::vector<int64_t> Conduit_MaxFlow(const ConduitGraph& g, const std::vector<ConduitFlowNode>& sources,
                                     const std::vector<ConduitFlowNode>& sinks, int ticks, std::vector<int64_t>* sourceFlow) {
    std::vector<int64_t> out(sinks.size(), 0);
    if (sourceFlow) sourceFlow->assign(sources.size(), 0);
    const int N = (int)g.nodes.size();
    if (N == 0 || ticks <= 0) return out;
    // (#5439) Only the networks that hold a source or a sink, their nodes renumbered in the same order: the arcs come in the
    // same order as on the whole graph, so the flows are the same, and a plot of many networks isn't walked once per network.
    const bool indexed = g.component.size() == g.nodes.size() && g.netEdgesIndexed == g.edges.size() && !g.netNodes.empty();
    std::vector<int> nets, mergedNodes, mergedEdges;
    const std::vector<int>* partNodes = &mergedNodes;
    const std::vector<int>* partEdges = &mergedEdges;
    if (indexed) {
        for (const std::vector<ConduitFlowNode>* list : { &sources, &sinks })
            for (const ConduitFlowNode& s : *list) if (s.node >= 0 && s.node < N && s.amount > 0) nets.push_back(g.component[s.node]);
        std::sort(nets.begin(), nets.end());
        nets.erase(std::unique(nets.begin(), nets.end()), nets.end());
        if (nets.empty()) return out;
        if (nets.size() == 1) { partNodes = &g.netNodes[nets[0]]; partEdges = &g.netEdges[nets[0]]; }
        else {
            for (int c : nets) {
                mergedNodes.insert(mergedNodes.end(), g.netNodes[c].begin(), g.netNodes[c].end());
                mergedEdges.insert(mergedEdges.end(), g.netEdges[c].begin(), g.netEdges[c].end());
            }
            std::sort(mergedNodes.begin(), mergedNodes.end());
            std::sort(mergedEdges.begin(), mergedEdges.end());
        }
    }
    const int M = indexed ? (int)partNodes->size() : N;
    auto local = [&](int n) { return indexed ? (int)(std::lower_bound(partNodes->begin(), partNodes->end(), n) - partNodes->begin()) : n; };
    const int S = M, T = M + 1;
    Dinic d(M + 2);
    auto addEdge = [&](const ConduitEdge& e) { d.add(local(e.a), local(e.b), e.capacity * ticks, e.capacity * ticks); }; // undirected: both directions
    if (indexed) for (int i : *partEdges) addEdge(g.edges[i]);
    else for (const ConduitEdge& e : g.edges) addEdge(e);
    flowWork += (int64_t)(indexed ? partEdges->size() : g.edges.size());
    std::map<int, int64_t> supply, demand;
    for (const ConduitFlowNode& s : sources) if (s.node >= 0 && s.node < N && s.amount > 0) supply[s.node] += s.amount;
    for (const ConduitFlowNode& s : sinks) if (s.node >= 0 && s.node < N && s.amount > 0) demand[s.node] += s.amount;
    std::map<int, int> supplyArc;
    for (const auto& kv : supply) supplyArc[kv.first] = d.add(S, local(kv.first), kv.second);
    std::map<int, int> sinkArc;
    for (const auto& kv : demand) sinkArc[kv.first] = d.add(local(kv.first), T, kv.second);
    d.run(S, T);
    std::map<int, int64_t> delivered; // per node: what reached T through it
    for (const auto& kv : sinkArc) delivered[kv.first] = d.arcs[kv.second ^ 1].cap;
    for (size_t i = 0; i < sinks.size(); i++) {
        const ConduitFlowNode& s = sinks[i];
        if (s.node < 0 || s.node >= N || s.amount <= 0) continue;
        int64_t& left = delivered[s.node];
        const int64_t give = std::min(left, s.amount);
        out[i] = give; left -= give;
    }
    if (sourceFlow) {
        std::map<int, int64_t> sent; // per node: what left S through it
        for (const auto& kv : supplyArc) sent[kv.first] = d.arcs[kv.second ^ 1].cap;
        for (size_t i = 0; i < sources.size(); i++) {
            const ConduitFlowNode& s = sources[i];
            if (s.node < 0 || s.node >= N || s.amount <= 0) continue;
            int64_t& left = sent[s.node];
            const int64_t give = std::min(left, s.amount);
            (*sourceFlow)[i] = give; left -= give;
        }
    }
    return out;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"

namespace {
ConduitRun NetRun(int id, ConduitKind kind, const std::string& mat, int size, std::vector<CInt3> pts) {
    ConduitRun r;
    r.id = id; r.kind = kind; r.material = mat; r.size = size; r.points = std::move(pts);
    return r;
}
ConduitRun NCable(int id, int size, std::vector<CInt3> pts) { return NetRun(id, ConduitKind::Cable, "copper", size, std::move(pts)); }
ConduitRun NPipe(int id, int size, std::vector<CInt3> pts) { return NetRun(id, ConduitKind::Pipe, "iron", size, std::move(pts)); }
const ConduitCatalog& NetCat() {
    static const ConduitCatalog cat = Conduit_ParseMaterials(
        "cable copper | item cable | units 8 | volts 32\n"
        "pipe iron | item pipe | units 8 | flow 40 | maxtemp 250\n", nullptr);
    return cat;
}
const ConduitCatalog& NetCat2() {
    static const ConduitCatalog cat = Conduit_ParseMaterials(
        "cable copper | item x | units 8 | volts 32\n"
        "cable steel | item x | units 8 | volts 64\n"
        "pipe iron | item x | units 8 | flow 40\n"
        "pipe brass | item x | units 8 | flow 80\n"
        "belt basic | item x | units 8 | speed 6\n"
        "belt steel | item x | units 8 | speed 12\n"
        "tube basic | item x | units 8 | speed 4\n", nullptr);
    return cat;
}
// Reference copy of the pre-rewrite Conduit_BuildGraph: std::map node/owner lookups, string keys
// ("c:"/"p:"/"b:"+material), holders built from every slot of every run, and std::map endAt with
// emplace first-wins. Same endPos/joints/items/edge/ports logic as the new implementation.
ConduitGraph Conduit_BuildGraph_Ref(const std::vector<ConduitRun>& runsIn, const ConduitCatalog& cat,
                                     const std::vector<ConduitPortHit>& ports) {
    ConduitGraph g;
    g.portNode.assign(ports.size(), -1);
    std::vector<const ConduitRun*> runs;
    for (const ConduitRun& r : runsIn) if (r.points.size() >= 2) runs.push_back(&r);
    std::stable_sort(runs.begin(), runs.end(), [](const ConduitRun* a, const ConduitRun* b) { return a->id < b->id; });
    auto keyOf = [](const ConduitRun& r) {
        return std::string(r.kind == ConduitKind::Cable ? "c:" : r.kind == ConduitKind::Pipe ? "p:" : "b:") + r.material;
    };
    std::vector<std::vector<CInt3>> slots(runs.size());
    for (size_t i = 0; i < runs.size(); i++) slots[i] = Conduit_Slots(*runs[i]);
    std::map<std::pair<std::string, CInt3>, int> nodeOf;
    auto nodeAt = [&](const std::string& k, CInt3 at) {
        const auto key = std::make_pair(k, at);
        auto it = nodeOf.find(key);
        if (it != nodeOf.end()) return it->second;
        const int idx = (int)g.nodes.size();
        ConduitNode n; n.at = at;
        g.nodes.push_back(n);
        nodeOf[key] = idx;
        return idx;
    };
    std::map<std::pair<std::string, CInt3>, std::vector<int>> holders;
    for (size_t i = 0; i < runs.size(); i++)
        for (const CInt3& at : slots[i]) {
            std::vector<int>& h = holders[std::make_pair(keyOf(*runs[i]), at)];
            if (h.empty() || h.back() != (int)i) h.push_back((int)i);
        }
    std::vector<std::pair<CInt3, CInt3>> endPos(runs.size());
    for (size_t i = 0; i < runs.size(); i++) {
        CInt3 e[2] = { runs[i]->points.front(), runs[i]->points.back() };
        for (int k = 0; k < 2; k++) {
            const auto h = holders.find(std::make_pair(keyOf(*runs[i]), e[k]));
            if (h == holders.end()) continue;
            for (int j : h->second) {
                if (j == (int)i) continue;
                e[k] = ProjectOnRun(*runs[j], e[k]).at;
                break;
            }
        }
        endPos[i] = { e[0], e[1] };
    }
    std::vector<std::vector<CInt3>> joints(runs.size());
    for (size_t j = 0; j < runs.size(); j++)
        for (const CInt3& oe : { runs[j]->points.front(), runs[j]->points.back() }) {
            const auto h = holders.find(std::make_pair(keyOf(*runs[j]), oe));
            if (h == holders.end()) continue;
            for (int i : h->second) if (i != (int)j) joints[i].push_back(oe);
        }
    std::vector<std::pair<int, int>> endNodes(runs.size(), { -1, -1 });
    for (size_t i = 0; i < runs.size(); i++) {
        const ConduitRun& R = *runs[i];
        struct Item { int64_t arc; CInt3 at; int end; };
        std::vector<Item> items;
        int64_t arc = 0;
        for (size_t p = 0; p < R.points.size(); p++) {
            if (p > 0) {
                const CInt3 a = R.points[p - 1], b = R.points[p];
                arc += std::abs(b.x - a.x) + std::abs(b.y - a.y) + std::abs(b.z - a.z);
            }
            Item it; it.arc = arc; it.at = R.points[p]; it.end = -1;
            if (p == 0) { it.end = 0; it.at = endPos[i].first; }
            else if (p + 1 == R.points.size()) { it.end = 1; it.at = endPos[i].second; }
            items.push_back(it);
        }
        for (const CInt3& oe : joints[i]) {
            const Proj pr = ProjectOnRun(R, oe);
            Item it; it.arc = pr.arc; it.at = pr.at; it.end = -1;
            items.push_back(it);
        }
        std::stable_sort(items.begin(), items.end(), [](const Item& a, const Item& b) { return a.arc < b.arc; });
        const ConduitMaterial* mat = cat.find(R.material);
        const int64_t cap = mat ? Conduit_RunCapacity(R, *mat) : 0;
        int prevNode = -1; int64_t prevArc = 0;
        for (const Item& it : items) {
            const int n = nodeAt(keyOf(R), it.at);
            if (it.end == 0) endNodes[i].first = n;
            if (it.end == 1) endNodes[i].second = n;
            if (prevNode >= 0 && n != prevNode && it.arc > prevArc) {
                ConduitEdge e; e.a = prevNode; e.b = n; e.runId = R.id; e.capacity = cap; e.length = it.arc - prevArc;
                g.edges.push_back(e);
            }
            if (prevNode < 0 || n != prevNode) { prevNode = n; prevArc = it.arc; }
        }
    }
    std::map<CInt3, int> endAt;
    for (size_t i = 0; i < runs.size(); i++) {
        const CInt3 a = runs[i]->points.front(), b = runs[i]->points.back();
        if (endNodes[i].first >= 0) endAt.emplace(a, endNodes[i].first);
        if (!(b == a) && endNodes[i].second >= 0) endAt.emplace(b, endNodes[i].second);
    }
    for (size_t q = 0; q < ports.size(); q++) {
        const auto it = endAt.find(ports[q].slot);
        if (it == endAt.end()) continue;
        const int n = it->second;
        g.portNode[q] = n;
        if (g.nodes[n].owner < 0) { g.nodes[n].owner = ports[q].owner; g.nodes[n].port = ports[q].port; }
    }
    Conduit_IndexNetworks(g);
    return g;
}
void ExpectSameGraph(const ConduitGraph& got, const ConduitGraph& ref, int iter) {
    EXPECT_EQ(got.nodes.size(), ref.nodes.size()) << "iter " << iter;
    for (size_t i = 0; i < std::min(got.nodes.size(), ref.nodes.size()); i++) {
        EXPECT_EQ(got.nodes[i].at, ref.nodes[i].at) << "iter " << iter << " node " << i;
        EXPECT_EQ(got.nodes[i].owner, ref.nodes[i].owner) << "iter " << iter << " node " << i;
        EXPECT_EQ(got.nodes[i].port, ref.nodes[i].port) << "iter " << iter << " node " << i;
    }
    EXPECT_EQ(got.edges.size(), ref.edges.size()) << "iter " << iter;
    for (size_t i = 0; i < std::min(got.edges.size(), ref.edges.size()); i++) {
        EXPECT_EQ(got.edges[i].a, ref.edges[i].a) << "iter " << iter << " edge " << i;
        EXPECT_EQ(got.edges[i].b, ref.edges[i].b) << "iter " << iter << " edge " << i;
        EXPECT_EQ(got.edges[i].runId, ref.edges[i].runId) << "iter " << iter << " edge " << i;
        EXPECT_EQ(got.edges[i].capacity, ref.edges[i].capacity) << "iter " << iter << " edge " << i;
        EXPECT_EQ(got.edges[i].length, ref.edges[i].length) << "iter " << iter << " edge " << i;
    }
    EXPECT_EQ(got.component, ref.component) << "iter " << iter;
    EXPECT_EQ(got.networks, ref.networks) << "iter " << iter;
    EXPECT_EQ(got.portNode, ref.portNode) << "iter " << iter;
    EXPECT_EQ(got.netNodes, ref.netNodes) << "iter " << iter;
    EXPECT_EQ(got.netEdges, ref.netEdges) << "iter " << iter;
    EXPECT_EQ(got.netEdgesIndexed, ref.netEdgesIndexed) << "iter " << iter;
}
} // namespace

TEST(ConduitNet, StraightRunBetweenPorts) {
    for (int size : { 1, 2 }) {
        const std::vector<ConduitRun> runs = { NCable(1, size, { {0, 0, 0}, {40, 0, 0} }) };
        const std::vector<ConduitPortHit> ports = { { {0, 0, 0}, 7, 0 }, { {40, 0, 0}, 8, 1 } };
        const ConduitGraph g = Conduit_BuildGraph(runs, NetCat(), ports);
        ASSERT_EQ(g.nodes.size(), 2u);
        ASSERT_EQ(g.edges.size(), 1u);
        EXPECT_EQ(g.edges[0].capacity, size == 1 ? 32 : 128);
        EXPECT_EQ(g.edges[0].length, 40);
        EXPECT_EQ(g.edges[0].runId, 1);
        EXPECT_EQ(g.networks, 1);
        ASSERT_EQ(g.portNode.size(), 2u);
        EXPECT_GE(g.portNode[0], 0);
        EXPECT_GE(g.portNode[1], 0);
        EXPECT_NE(g.portNode[0], g.portNode[1]);
        EXPECT_EQ(g.nodes[g.portNode[0]].owner, 7);
        EXPECT_EQ(g.nodes[g.portNode[1]].port, 1);
    }
}

TEST(ConduitNet, LRunHasCornerNode) {
    const ConduitGraph g = Conduit_BuildGraph({ NCable(1, 1, { {0, 0, 0}, {30, 0, 0}, {30, 0, 20} }) }, NetCat(), {});
    EXPECT_EQ(g.nodes.size(), 3u);
    ASSERT_EQ(g.edges.size(), 2u);
    EXPECT_EQ(g.edges[0].length, 30);
    EXPECT_EQ(g.edges[1].length, 20);
    EXPECT_EQ(g.networks, 1);
}

TEST(ConduitNet, TJointSplitsTheRun) {
    const ConduitGraph g = Conduit_BuildGraph({ NCable(1, 1, { {0, 0, 0}, {40, 0, 0} }), NCable(2, 1, { {20, 0, 20}, {20, 0, 0} }) }, NetCat(), {});
    EXPECT_EQ(g.nodes.size(), 4u);
    EXPECT_EQ(g.edges.size(), 3u);
    EXPECT_EQ(g.networks, 1);
    int64_t onA = 0;
    for (const ConduitEdge& e : g.edges) if (e.runId == 1) onA += e.length;
    EXPECT_EQ(onA, 40);
}

TEST(ConduitNet, TJointProjectsOntoTheCentreline) {
    // Run B's end sits one slot off the centreline of the size-2 run A, inside A's slots (a size-2 cross-section spans
    // -1..0 around the centreline): it moves onto the centreline. (B comes from -z, so its end is at z = -1.)
    const ConduitGraph g = Conduit_BuildGraph({ NCable(1, 2, { {0, 0, 0}, {40, 0, 0} }), NCable(2, 1, { {20, 0, -20}, {20, 0, -1} }) }, NetCat(), {});
    EXPECT_EQ(g.nodes.size(), 4u);
    EXPECT_EQ(g.networks, 1);
    bool found = false;
    for (const ConduitNode& n : g.nodes) if (n.at == CInt3{ 20, 0, 0 }) found = true;
    EXPECT_TRUE(found);
}

TEST(ConduitNet, EndToEndSharesANode) {
    const ConduitGraph g = Conduit_BuildGraph({ NCable(1, 1, { {0, 0, 0}, {20, 0, 0} }), NCable(2, 1, { {20, 0, 0}, {20, 0, 30} }) }, NetCat(), {});
    EXPECT_EQ(g.nodes.size(), 3u);
    EXPECT_EQ(g.edges.size(), 2u);
    EXPECT_EQ(g.networks, 1);
}

TEST(ConduitNet, SeparateRunsAndKindsDontJoin) {
    ConduitGraph g = Conduit_BuildGraph({ NCable(1, 1, { {0, 0, 0}, {10, 0, 0} }), NCable(2, 1, { {0, 0, 100}, {10, 0, 100} }) }, NetCat(), {});
    EXPECT_EQ(g.networks, 2);
    ASSERT_EQ(g.component.size(), 4u);
    EXPECT_EQ(g.component[0], 0);
    EXPECT_EQ(g.component[1], 0);
    EXPECT_EQ(g.component[2], 1);
    EXPECT_EQ(g.component[3], 1);
    g = Conduit_BuildGraph({ NCable(1, 1, { {0, 0, 0}, {10, 0, 0} }), NPipe(2, 1, { {10, 0, 0}, {20, 0, 0} }) }, NetCat(), {});
    EXPECT_EQ(g.networks, 2);
    EXPECT_EQ(g.nodes.size(), 4u);
}

TEST(ConduitNet, OrderIndependent) {
    std::vector<ConduitRun> runs = { NCable(1, 1, { {0, 0, 0}, {40, 0, 0} }), NCable(2, 1, { {20, 0, 20}, {20, 0, 0} }),
                                     NCable(3, 2, { {40, 0, 0}, {40, 0, 30}, {60, 0, 30} }), NCable(4, 1, { {0, 0, 200}, {9, 0, 200} }) };
    const std::vector<ConduitPortHit> ports = { { {0, 0, 0}, 1, 0 }, { {60, 0, 30}, 2, 0 } };
    const ConduitGraph a = Conduit_BuildGraph(runs, NetCat(), ports);
    std::reverse(runs.begin(), runs.end());
    const ConduitGraph b = Conduit_BuildGraph(runs, NetCat(), ports);
    ASSERT_EQ(a.nodes.size(), b.nodes.size());
    ASSERT_EQ(a.edges.size(), b.edges.size());
    for (size_t i = 0; i < a.nodes.size(); i++) {
        EXPECT_TRUE(a.nodes[i].at == b.nodes[i].at);
        EXPECT_EQ(a.nodes[i].owner, b.nodes[i].owner);
        EXPECT_EQ(a.nodes[i].port, b.nodes[i].port);
    }
    for (size_t i = 0; i < a.edges.size(); i++) {
        EXPECT_EQ(a.edges[i].a, b.edges[i].a);
        EXPECT_EQ(a.edges[i].b, b.edges[i].b);
        EXPECT_EQ(a.edges[i].runId, b.edges[i].runId);
        EXPECT_EQ(a.edges[i].capacity, b.edges[i].capacity);
        EXPECT_EQ(a.edges[i].length, b.edges[i].length);
    }
    EXPECT_EQ(a.component, b.component);
    EXPECT_EQ(a.networks, b.networks);
    EXPECT_EQ(a.portNode, b.portNode);
}

TEST(ConduitNet, MaxFlowSingleCable) {
    const std::vector<ConduitPortHit> ports = { { {0, 0, 0}, 0, 0 }, { {40, 0, 0}, 1, 0 } };
    const ConduitGraph g = Conduit_BuildGraph({ NCable(1, 1, { {0, 0, 0}, {40, 0, 0} }) }, NetCat(), ports);
    const std::vector<ConduitFlowNode> src = { { g.portNode[0], 100 } }, snk = { { g.portNode[1], 100 } };
    EXPECT_EQ(Conduit_MaxFlow(g, src, snk, 1)[0], 32);
    EXPECT_EQ(Conduit_MaxFlow(g, src, snk, 4)[0], 100);
}

TEST(ConduitNet, MaxFlowBranchesAndSplits) {
    // Source at the origin; a size-2 branch along +x and a size-1 branch along +z.
    const std::vector<ConduitPortHit> ports = { { {0, 0, 0}, 0, 0 }, { {40, 0, 0}, 1, 0 }, { {0, 0, 40}, 2, 0 } };
    const ConduitGraph g = Conduit_BuildGraph({ NCable(1, 2, { {0, 0, 0}, {40, 0, 0} }), NCable(2, 1, { {0, 0, 0}, {0, 0, 40} }) }, NetCat(), ports);
    const std::vector<ConduitFlowNode> src = { { g.portNode[0], 1000 } };
    const std::vector<ConduitFlowNode> snk = { { g.portNode[2], 50 }, { g.portNode[1], 50 } };
    const std::vector<int64_t> got = Conduit_MaxFlow(g, src, snk, 1);
    ASSERT_EQ(got.size(), 2u);
    EXPECT_EQ(got[0], 32);
    EXPECT_EQ(got[1], 50);

    // Two sinks on one node share what arrives, in input order.
    const std::vector<ConduitPortHit> p2 = { { {0, 0, 0}, 0, 0 }, { {40, 0, 0}, 1, 0 } };
    const ConduitGraph g2 = Conduit_BuildGraph({ NCable(1, 1, { {0, 0, 0}, {40, 0, 0} }) }, NetCat(), p2);
    const std::vector<int64_t> two = Conduit_MaxFlow(g2, { { g2.portNode[0], 100 } }, { { g2.portNode[1], 20 }, { g2.portNode[1], 20 } }, 1);
    ASSERT_EQ(two.size(), 2u);
    EXPECT_EQ(two[0], 20);
    EXPECT_EQ(two[1], 12);
}

TEST(ConduitNet, MaxFlowReportsSourceFlows) {
    // Source A behind a size-1 cable, source B behind a size-2 cable, both feeding sinks at the two ends of a line.
    const std::vector<ConduitPortHit> ports = { { {0, 0, 0}, 0, 0 }, { {0, 0, 40}, 1, 0 }, { {40, 0, 0}, 2, 0 }, { {40, 0, 40}, 3, 0 } };
    const ConduitGraph g = Conduit_BuildGraph({ NCable(1, 1, { {0, 0, 0}, {40, 0, 0} }), NCable(2, 2, { {0, 0, 40}, {40, 0, 40} }) }, NetCat(), ports);
    std::vector<int64_t> sent;
    const std::vector<int64_t> got = Conduit_MaxFlow(g, { { g.portNode[0], 1000 }, { g.portNode[1], 1000 } },
                                                     { { g.portNode[2], 1000 }, { g.portNode[3], 1000 } }, 1, &sent);
    ASSERT_EQ(sent.size(), 2u);
    EXPECT_EQ(sent[0], 32);
    EXPECT_EQ(sent[1], 128);
    EXPECT_EQ(got[0] + got[1], 160);
}

TEST(ConduitNet, MaxFlowAcrossNetworksIsZero) {
    const std::vector<ConduitPortHit> ports = { { {0, 0, 0}, 0, 0 }, { {40, 0, 100}, 1, 0 } };
    const ConduitGraph g = Conduit_BuildGraph({ NCable(1, 1, { {0, 0, 0}, {40, 0, 0} }), NCable(2, 1, { {0, 0, 100}, {40, 0, 100} }) }, NetCat(), ports);
    ASSERT_GE(g.portNode[0], 0);
    ASSERT_GE(g.portNode[1], 0);
    EXPECT_EQ(Conduit_MaxFlow(g, { { g.portNode[0], 100 } }, { { g.portNode[1], 100 } }, 4)[0], 0);
}

// (#5439) The per-network solve answers exactly what the whole-graph solve did: many networks of branching and ringed
// cables, several sources and sinks (some short, some on other networks, some nowhere), several tick counts.
TEST(ConduitNet, MaxFlowPerNetworkMatchesTheWholeGraph) {
    uint32_t seed = 12345;
    auto rnd = [&](int n) { seed = seed * 1103515245u + 12345u; return (int)((seed >> 16) % (uint32_t)n); };
    for (int round = 0; round < 40; ++round) {
        std::vector<ConduitRun> runs;
        std::vector<ConduitPortHit> ports;
        for (int net = 0; net < 6; ++net) { // a ladder per network: two rails and some rungs, mixed sizes (rings, many paths)
            const int z = net * 200;
            auto add = [&](CInt3 a, CInt3 b) { runs.push_back(NCable((int)runs.size() + 1, 1 + rnd(2), { a, b })); };
            add({ 0, 0, z }, { 80, 0, z });
            add({ 0, 0, z + 40 }, { 80, 0, z + 40 });
            for (int x = 0; x <= 80; x += 20) if (x == 0 || rnd(2)) add({ x, 0, z }, { x, 0, z + 40 });
            for (const CInt3& p : { CInt3{ 0, 0, z }, CInt3{ 80, 0, z }, CInt3{ 0, 0, z + 40 }, CInt3{ 80, 0, z + 40 } }) ports.push_back({ p, (int)ports.size(), 0 });
        }
        for (size_t i = runs.size() - 1; i > 0; --i) std::swap(runs[i].id, runs[rnd((int)i + 1)].id); // networks' nodes interleave
        const ConduitGraph g = Conduit_BuildGraph(runs, NetCat(), ports);
        ConduitGraph whole = g;
        whole.netNodes.clear(); whole.netEdges.clear();
        const bool oneNet = round % 2 == 0;
        const int net = rnd(6);
        auto pick = [&](int count) {
            std::vector<ConduitFlowNode> v;
            for (int i = 0; i < count; ++i) {
                const int p = oneNet ? net * 4 + rnd(4) : rnd((int)ports.size());
                v.push_back({ rnd(12) == 0 ? -1 : g.portNode[p], rnd(8) == 0 ? 0 : 1 + rnd(400) });
            }
            return v;
        };
        const std::vector<ConduitFlowNode> src = pick(1 + rnd(5)), snk = pick(1 + rnd(5));
        const int ticks = 1 + rnd(20);
        std::vector<int64_t> sentA, sentB;
        const int64_t w0 = Conduit_FlowWork();
        const std::vector<int64_t> a = Conduit_MaxFlow(g, src, snk, ticks, &sentA);
        const int64_t w1 = Conduit_FlowWork();
        const std::vector<int64_t> b = Conduit_MaxFlow(whole, src, snk, ticks, &sentB);
        EXPECT_EQ(a, b) << "round " << round;
        EXPECT_EQ(sentA, sentB) << "round " << round;
        if (oneNet) { EXPECT_LT((w1 - w0) * 3, (int64_t)g.edges.size()) << "one network's edges, not the graph's"; }
    }
}

TEST(ConduitNet, UnreachedPortHasNoNode) {
    const std::vector<ConduitPortHit> ports = { { {0, 0, 0}, 0, 0 }, { {500, 0, 0}, 1, 0 }, { {20, 0, 0}, 2, 0 } };
    const ConduitGraph g = Conduit_BuildGraph({ NCable(1, 1, { {0, 0, 0}, {40, 0, 0} }) }, NetCat(), ports);
    EXPECT_GE(g.portNode[0], 0);
    EXPECT_EQ(g.portNode[1], -1);
    EXPECT_EQ(g.portNode[2], -1); // mid-run, not an end
}

TEST(ConduitNet, BuildGraphMatchesReferenceRandom) {
    const ConduitKind kinds[4] = { ConduitKind::Cable, ConduitKind::Pipe, ConduitKind::Belt, ConduitKind::Tube };
    const char* mats[4][2] = { { "copper", "steel" }, { "iron", "brass" }, { "basic", "steel" }, { "basic", "basic" } };
    // Belt sizes: Conduit_Slots requires size kBeltWidth (4) to be valid, but the spec says size 1 or 2;
    // use the spec's 1 or 2 for all kinds except belts, which the graph builder still processes via slots.
    uint32_t state = 0x12345678u;
    auto rnd = [&](uint32_t n) { state ^= state << 13; state ^= state >> 17; state ^= state << 5; return (uint32_t)(state % n); };
    for (int iter = 0; iter < 200; iter++) {
        const int n = 1 + (int)rnd(8);
        std::vector<ConduitRun> runs;
        for (int i = 0; i < n; i++) {
            const ConduitKind kind = kinds[i % 4];
            ConduitRun r;
            r.id = i + 1; r.kind = kind; r.material = mats[i % 4][rnd(2)]; r.size = 1 + (int)rnd(2);
            CInt3 p{ (int)rnd(41), (int)rnd(41), (int)rnd(41) };
            r.points.push_back(p);
            const int npts = 2 + (int)rnd(2);
            for (int k = 1; k < npts; k++) {
                CInt3 q = p; const int axis = (int)rnd(3); const int d = (int)(5 + rnd(16)) * (rnd(2) ? 1 : -1);
                if (axis == 0) q.x += d; else if (axis == 1) q.y += d; else q.z += d;
                if (q == p) { if (axis == 0) q.x += 5; else if (axis == 1) q.y += 5; else q.z += 5; }
                p = q; r.points.push_back(p);
            }
            runs.push_back(std::move(r));
        }
        for (size_t i = runs.size() - 1; i > 0; i--) std::swap(runs[i], runs[rnd((uint32_t)i + 1)]);
        std::vector<ConduitPortHit> ports;
        const int nports = (int)rnd(5);
        for (int q = 0; q < nports; q++) {
            CInt3 slot;
            if (rnd(2) && !runs.empty()) {
                const ConduitRun& r = runs[rnd((uint32_t)runs.size())];
                slot = rnd(2) ? r.points.front() : r.points.back();
            } else {
                slot = { (int)rnd(41), (int)rnd(41), (int)rnd(41) };
            }
            ports.push_back({ slot, (int)q, q % 2 });
        }
        const ConduitGraph got = Conduit_BuildGraph(runs, NetCat2(), ports);
        const ConduitGraph ref = Conduit_BuildGraph_Ref(runs, NetCat2(), ports);
        ExpectSameGraph(got, ref, iter);
    }
}

TEST(ConduitNet, BuildGraphSharedEndFirstWins) {
    const std::vector<ConduitRun> runs = {
        NetRun(1, ConduitKind::Cable, "copper", 1, { {0, 0, 0}, {20, 0, 0} }),
        NetRun(2, ConduitKind::Pipe, "iron", 1, { {20, 0, 0}, {20, 0, 30} }),
    };
    const std::vector<ConduitPortHit> ports = { { {20, 0, 0}, 5, 0 } };
    const ConduitGraph got = Conduit_BuildGraph(runs, NetCat2(), ports);
    const ConduitGraph ref = Conduit_BuildGraph_Ref(runs, NetCat2(), ports);
    ExpectSameGraph(got, ref, 0);
    ASSERT_FALSE(got.portNode.empty());
    ASSERT_GE(got.portNode[0], 0);
    // First in id order (run 1, cable copper) owns the shared end slot.
    EXPECT_EQ(got.nodes[got.portNode[0]].at, (CInt3{20, 0, 0}));
    EXPECT_EQ(got.portNode[0], ref.portNode[0]);
    // The node belongs to run 1's edge, not run 2's.
    bool onRun1 = false, onRun2 = false;
    for (const ConduitEdge& e : got.edges) {
        if (e.runId == 1 && (e.a == got.portNode[0] || e.b == got.portNode[0])) onRun1 = true;
        if (e.runId == 2 && (e.a == got.portNode[0] || e.b == got.portNode[0])) onRun2 = true;
    }
    EXPECT_TRUE(onRun1);
    EXPECT_FALSE(onRun2);
}

// Deterministic joints the random test only hits by chance: a T end inside another run's slots (same key),
// a same-key shared end, a valid belt run, and a port off any end. Compared field by field against the reference.
TEST(ConduitNet, BuildGraphMatchesReferenceOnJoints) {
    const std::vector<ConduitRun> runs = {
        NCable(3, 1, { {0, 0, 0}, {40, 0, 0} }),       // T stem
        NCable(1, 1, { {20, 0, 20}, {20, 0, 0} }),     // end inside run 3's slots (same key)
        NCable(2, 1, { {40, 0, 0}, {40, 0, 30} }),     // shared end with run 3 (same key)
        NetRun(4, ConduitKind::Belt, "basic", 4, { {0, 0, 100}, {40, 0, 100} }), // valid belt (size 4, even coords)
    };
    const std::vector<ConduitPortHit> ports = { { {0, 0, 0}, 1, 0 }, { {20, 0, 0}, 2, 0 }, { {500, 0, 0}, 3, 0 } };
    ExpectSameGraph(Conduit_BuildGraph(runs, NetCat2(), ports), Conduit_BuildGraph_Ref(runs, NetCat2(), ports), 0);
}
#endif
