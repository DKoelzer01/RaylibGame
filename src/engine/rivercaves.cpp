#include "rivercaves.h"
#include "envflag.h"
#include "rivers.h"
#include "strata.h"
#include "voxel.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstring>
#include <unordered_map>

namespace {
// All GUESSES for the prototype; the step 5 page fixes them.
constexpr float kSinkMaxArea = 4.0e6f;   // ruled default: karst province AND under 4 km^2
constexpr float kSinkMinArea = 0.9e6f;   // less than this left on the surface: no stream to sink
constexpr float kRunMin = 60.0f, kRunSpan = 140.0f; // m of stream on karst before it goes under
constexpr float kPathMin = 200.0f, kPathMax = 4000.0f;
constexpr float kDrop = 5.0f;            // m of river fall between sink and spring
constexpr float kWallRise = 6.0f, kWallRun = 30.0f, kWallReach = 120.0f, kWallStep = 5.0f;
constexpr float kOldLevels[2] = { 12.0f, 28.0f }; // former river levels over today's
constexpr uint32_t kFallPercent = 8;     // of wall springs with the height for it

uint32_t Mix(uint32_t a) { a ^= a >> 16; a *= 0x7feb352du; a ^= a >> 15; a *= 0x846ca68bu; a ^= a >> 16; return a; }
// By place (1 m), not node number: a site keeps its numbers when other rivers change.
uint32_t PlaceHash(unsigned seed, Vector3 p, uint32_t salt) {
    return Mix(Mix(Mix(Mix((uint32_t)seed ^ salt) ^ (uint32_t)(int32_t)lroundf(p.x)) ^ (uint32_t)(int32_t)lroundf(p.y)) ^ (uint32_t)(int32_t)lroundf(p.z));
}

// The valley wall beside a node: on each bank, the ground every kWallStep m out from the water's edge. A wall: kWallRise
// over kWallRun from where the ground first stands over the water.
struct Wall {
    bool found = false;
    Vector3 foot{};          // where the ground first stands 0.5 m over the water
    float footH = 0.0f;
    float top = 0.0f;        // the highest ground sampled on that bank
    std::vector<std::pair<Vector3, float>> profile; // (dir, ground) from the foot out
};

Wall FindWall(const PlanetField& f, Vector3 a, Vector3 b, float level, float halfWidth) {
    const Vector3 up = Vector3Normalize(a);
    const Vector3 side = Vector3Normalize(Vector3CrossProduct(up, Vector3Subtract(b, a)));
    Wall best;
    for (int bank = 0; bank < 2; ++bank) {
        Wall w;
        bool foot = false;
        float footOff = 0.0f;
        for (float off = halfWidth + 2.0f; off <= halfWidth + kWallReach; off += kWallStep) {
            const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(up, f.radius), Vector3Scale(side, bank ? off : -off)));
            const float g = f.elevation(d);
            if (!foot && g >= level + 0.5f) { foot = true; footOff = off; w.foot = d; w.footH = g; w.top = g; }
            if (!foot) continue;
            w.profile.push_back({ d, g });
            w.top = std::max(w.top, g);
            if (off - footOff <= kWallRun && g - level >= kWallRise) w.found = true;
        }
        if (w.found && (!best.found || w.top > best.top)) best = std::move(w);
    }
    return best;
}
} // namespace

bool RiverCaves_Enabled() { return EnvFlag("RAYLIBGAME_RIVER_CAVES"); }

RiverCaveSet RiverCaves_Build(const PlanetField& f) {
    RiverCaveSet out;
    if (!RiverCaves_Enabled()) return out;
    const RiverNetwork* net = f.rivers();
    if (!net) return out;
    const int M = net->nodeCount();
    const unsigned seed = f.terrainSeed();
    std::vector<RiverNetwork::Node> n(M);
    std::vector<uint8_t> karst(M, 0);
    std::vector<int> indeg(M, 0), topo;
    for (int k = 0; k < M; ++k) {
        n[k] = net->node(k);
        karst[k] = !n[k].inLake && f.strataColumn(Vector3Normalize(n[k].a)).province == 3;
        if (n[k].parent >= 0) ++indeg[n[k].parent];
    }
    topo.reserve(M);
    for (int k = 0; k < M; ++k) if (!indeg[k]) topo.push_back(k);
    for (size_t i = 0; i < topo.size(); ++i) { const int p = n[topo[i]].parent; if (p >= 0 && --indeg[p] == 0) topo.push_back(p); }

    auto len = [&](int k) { return Vector3Distance(n[k].a, n[k].b); };
    std::vector<float> lost(M, 0.0f);   // drainage gone under and not yet back
    std::vector<float> run(M, 0.0f);    // m of surface stream on karst down to and with this link
    std::vector<float> runArea(M, 0.0f); // of the tributary that run came from
    std::vector<uint8_t> fromHead(M, 1); // that run began where the stream rises
    std::vector<int> kids(M, 0);
    for (int k = 0; k < M; ++k) if (n[k].parent >= 0) ++kids[n[k].parent];
    std::unordered_map<int, int> springAt;
    std::vector<Wall> springWall;        // per spring
    std::vector<float> lowestSink;       // per spring: its sinks' lowest level
    std::unordered_map<int, Wall> walls; // FindWall by node
    auto wallAt = [&](int x) -> const Wall& {
        auto it = walls.find(x);
        if (it == walls.end()) it = walls.emplace(x, FindWall(f, n[x].a, n[x].b, n[x].la, n[x].halfWidth)).first;
        return it->second;
    };

    for (int k : topo) { // sources first: every sink upstream of k is placed when k is visited
        const RiverNetwork::Node& s = n[k];
        const int p = s.parent;
        if (karst[k]) {
            ++out.karstNodes;
            if (s.area < kSinkMaxArea) out.karstStreamKm += len(k) / 1000.0;
        }
        const float surface = s.area - lost[k];
        run[k] = karst[k] && surface >= kSinkMinArea ? run[k] + len(k) : 0.0f;
        if (!karst[k] && kids[k] > 0) fromHead[k] = 0;
        const float need = kRunMin + kRunSpan * (PlaceHash(seed, s.a, 0x51u) % 1024u) / 1024.0f;
        const bool sinks = karst[k] && surface >= kSinkMinArea && surface < kSinkMaxArea && run[k] >= need && p >= 0;
        if (!sinks) {
            if (p >= 0 && run[k] > 0.0f && surface > runArea[p]) { runArea[p] = surface; run[p] = run[k]; fromHead[p] = fromHead[k]; }
            continue;
        }
        // The spring: down the valley until the river has dropped, preferring a wall where the karst ends or a main river is.
        int contact = -1, wall = -1, bank = -1, last = k;
        float contactPath = 0.0f, wallPath = 0.0f, bankPath = 0.0f, lastPath = len(k);
        float path = len(k);
        for (int x = p; x >= 0 && path <= kPathMax; path += len(x), x = n[x].parent) {
            last = x; lastPath = path;
            if (n[x].inLake) break;
            if (path < kPathMin || s.la - n[x].la < kDrop) continue;
            const bool exit = !karst[x] || n[x].area >= kSinkMaxArea;
            if (bank < 0 && exit) { bank = x; bankPath = path; }
            if (!exit && wall >= 0) continue; // (only a contact wall can still beat it)
            if (!wallAt(x).found) continue;
            if (exit) { contact = x; contactPath = path; break; }
            wall = x; wallPath = path;
        }
        const int node = contact >= 0 ? contact : wall >= 0 ? wall : bank >= 0 ? bank : last;
        const float along = contact >= 0 ? contactPath : wall >= 0 ? wallPath : bank >= 0 ? bankPath : lastPath;
        const SpringSite site = contact >= 0 ? SpringSite::ContactWall : wall >= 0 ? SpringSite::Wall : bank >= 0 ? SpringSite::Bank : SpringSite::Outlet;

        const float sunk = surface;
        for (int x = p; x >= 0 && x != node; x = n[x].parent) lost[x] += sunk;
        out.headSinks += fromHead[k];

        auto it = springAt.find(node);
        if (it == springAt.end()) {
            const RiverNetwork::Node& r = n[node];
            SpringRecord sp;
            sp.node = node; sp.site = site; sp.level = r.la; sp.height = r.la + 0.5f;
            const Wall w = site == SpringSite::ContactWall || site == SpringSite::Wall ? wallAt(node) : Wall{};
            sp.dir = w.found ? w.foot : Vector3Normalize(r.a);
            it = springAt.emplace(node, (int)out.springs.size()).first;
            out.springs.push_back(sp);
            springWall.push_back(w);
            lowestSink.push_back(s.la);
        }
        out.springs[it->second].area += sunk;
        lowestSink[it->second] = std::min(lowestSink[it->second], s.la);
        out.sinks.push_back({ k, it->second, Vector3Normalize(s.a), s.la, sunk, 0.0f, along });
    }
    // Mouths and cave levels, once every sink of a spring is known.
    for (int id = 0; id < (int)out.springs.size(); ++id) {
        SpringRecord& sp = out.springs[id];
        const Wall& w = springWall[id];
        MouthKind kind = MouthKind::Resurgence;
        Vector3 at = sp.dir;
        float atH = w.footH;
        // A fall mouth: the water comes out high on the wall (under every sink that feeds it).
        const uint32_t h = PlaceHash(seed, n[sp.node].a, 0xfa11u);
        const float rise = 6.0f + (float)((h >> 8) & 7u);
        if (w.found && h % 100u < kFallPercent && sp.level + rise < lowestSink[id] - 2.0f)
            for (const auto& q : w.profile)
                if (q.second >= sp.level + rise) { kind = MouthKind::Fall; at = q.first; atH = q.second; sp.height = sp.level + rise; sp.dir = at; break; }
        out.levels.push_back({ id, sp.height, true });
        if (!w.found) continue;
        out.mouths.push_back({ id, kind, at, atH });
        // Dry levels at former river levels, where the wall reaches them and they stay under the sinks.
        for (float over : kOldLevels) {
            const float lv = sp.level + over;
            if (lv >= lowestSink[id] - 3.0f || lv <= sp.height + 4.0f) continue;
            for (const auto& q : w.profile)
                if (q.second >= lv) {
                    out.levels.push_back({ id, lv, false });
                    out.mouths.push_back({ id, MouthKind::Dry, q.first, q.second });
                    break;
                }
        }
    }
    for (SinkRecord& s : out.sinks) s.share = s.area / out.springs[s.spring].area;
    return out;
}

uint64_t RiverCaves_Hash(const RiverCaveSet& set) {
    uint64_t h = 1469598103934665603ull;
    auto mix = [&h](const auto& v) {
        unsigned char b[sizeof v];
        std::memcpy(b, &v, sizeof v);
        for (unsigned char c : b) { h ^= c; h *= 1099511628211ull; }
    };
    mix(kRiverCaveVersion);
    for (const SinkRecord& s : set.sinks) { mix(s.node); mix(s.spring); mix(s.dir); mix(s.level); mix(s.area); mix(s.share); mix(s.path); }
    for (const SpringRecord& s : set.springs) { mix(s.node); mix(s.site); mix(s.dir); mix(s.level); mix(s.height); mix(s.area); }
    for (const CaveLevelRecord& l : set.levels) { mix(l.spring); mix(l.height); mix(l.active); }
    for (const RiverMouthRecord& m : set.mouths) { mix(m.spring); mix(m.kind); mix(m.dir); mix(m.height); }
    return h;
}
