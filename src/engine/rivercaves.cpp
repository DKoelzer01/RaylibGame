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
// All GUESSES for the prototype unless the step 5 page fixes them.
constexpr float kSinkMaxArea = 4.0e6f;   // ruled: karst province AND under 4 km^2
constexpr float kSinkMinArea = 0.9e6f;   // less than this left on the surface: no stream to sink
constexpr float kRunMin = 60.0f, kRunSpan = 140.0f; // m of stream on karst before it goes under
constexpr float kPathMax = 3000.0f;      // m along the river searched
constexpr float kSpringReach = 1500.0f;  // page: within 1.5 km
constexpr float kDrop = 5.0f;            // page: the spring's river 5 m+ lower
constexpr float kSlopeMin = 0.01f, kSlopeMax = 0.05f; // page: the passage falls 1-5%
constexpr float kRoof = 3.0f;            // page: 3 m+ of roof
constexpr float kBed = 1.5f;             // m the channel bed may lie under the stream's level (the carve cuts 0.8-1.0 m)
constexpr float kMouthZone = 30.0f;      // m from the spring where the passage runs out through the wall (no roof rule)
constexpr float kWallRise = 6.0f, kWallRun = 30.0f, kWallReach = 120.0f, kWallStep = 5.0f;
constexpr uint32_t kFallOneIn = 20;      // page: at most 1 in 20 springs

uint32_t Mix(uint32_t a) { a ^= a >> 16; a *= 0x7feb352du; a ^= a >> 15; a *= 0x846ca68bu; a ^= a >> 16; return a; }
// By place (1 m), not node number: a site keeps its numbers when other rivers change.
uint32_t PlaceHash(unsigned seed, Vector3 p, uint32_t salt) {
    return Mix(Mix(Mix(Mix((uint32_t)seed ^ salt) ^ (uint32_t)(int32_t)lroundf(p.x)) ^ (uint32_t)(int32_t)lroundf(p.y)) ^ (uint32_t)(int32_t)lroundf(p.z));
}

// The valley wall beside a node: on each bank, the ground every kWallStep m out from the water's edge. A wall: kWallRise
// over kWallRun from where the ground first stands over the water.
struct Wall {
    bool found = false;
    float top = 0.0f;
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
            if (!foot && g >= level + 0.5f) { foot = true; footOff = off; w.top = g; }
            if (!foot) continue;
            w.profile.push_back({ d, g });
            w.top = std::max(w.top, g);
            if (off - footOff <= kWallRun && g - level >= kWallRise) w.found = true;
        }
        if (w.found && (!best.found || w.top > best.top)) best = std::move(w);
    }
    return best;
}

// The first place on the wall whose ground stands an opening's height over floor. False: the wall does not reach.
bool WallPoint(const PlanetField& f, const Wall& w, float floor, float opening, Vector3& point) {
    for (const auto& q : w.profile)
        if (q.second >= floor + opening) { point = Vector3Scale(q.first, f.radius + floor); return true; }
    return false;
}

// A passage from under the sink to the spring's floor, falling kSlopeMin..kSlopeMax: straight, else bowed to one side.
// Every sample but the mouth's has kRoof of ground over it (so no river or lake above drains in); the mouth's stand over
// any water there.
bool Passage(const PlanetField& f, Vector3 sink, float sinkLevel, Vector3 spring, float floor, float radius, std::vector<Vector3>& out) {
    const float R = f.radius, height = 1.8f * radius;
    const Vector3 d0 = Vector3Normalize(sink), d1 = Vector3Normalize(spring);
    const float chord = Vector3Distance(d0, d1) * R;
    if (chord < 20.0f || chord > kSpringReach) return false;
    const Vector3 side = Vector3Normalize(Vector3CrossProduct(d0, Vector3Subtract(d1, d0)));
    for (float bow : { 0.0f, 60.0f, -60.0f, 150.0f, -150.0f, 300.0f, -300.0f }) {
        const int steps = std::max(2, (int)ceilf((chord + 2.0f * fabsf(bow)) / 10.0f));
        std::vector<Vector3> dirs(steps + 1);
        std::vector<float> at(steps + 1, 0.0f); // m from the sink
        for (int i = 0; i <= steps; ++i) {
            const float u = (float)i / steps;
            dirs[i] = Vector3Normalize(Vector3Add(Vector3Lerp(d0, d1, u), Vector3Scale(side, bow * 4.0f * u * (1.0f - u) / R)));
            if (i) at[i] = at[i - 1] + Vector3Distance(dirs[i - 1], dirs[i]) * R;
        }
        const float len = at[steps];
        // The steepest allowed fall that still starts under the sink's bed.
        const float slope = std::min(kSlopeMax, (sinkLevel - kBed - kRoof - height - floor) / len);
        if (slope < kSlopeMin) continue;
        bool ok = true;
        for (int i = 0; i <= steps && ok; ++i) {
            const float h = floor + slope * (len - at[i]);
            if (len - at[i] > kMouthZone) ok = f.elevation(dirs[i]) >= h + height + kRoof;
            else {
                const float w = f.waterElevation(dirs[i]);
                ok = w == PlanetField::kNoWater || w < h;
            }
        }
        if (!ok) continue;
        out.clear();
        for (int i = 0; i <= steps; ++i)
            if (i % 3 == 0 || i == steps) out.push_back(Vector3Scale(dirs[i], R + floor + slope * (len - at[i])));
        return true;
    }
    return false;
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
    const float scale = f.strataHeightScale();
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
    std::vector<float> lost(M, 0.0f);    // drainage gone under and not yet back
    std::vector<float> run(M, 0.0f);     // m of surface stream on karst down to and with this link
    std::vector<float> runArea(M, 0.0f); // of the tributary that run came from
    std::vector<uint8_t> entered(M, 0);  // that run came onto the karst from other rock
    std::vector<uint8_t> tried(M, 0);    // 0 no try yet; else the furthest reject: 2 no drop, 3 no wall, 4 no passage
    std::vector<uint8_t> headSeen(M, 0); // that run's head stream is counted
    std::vector<uint8_t> otherRock(M, 0); // a stream off other rock runs in here
    for (int k = 0; k < M; ++k) if (n[k].parent >= 0 && !karst[k]) otherRock[n[k].parent] = 1;
    std::unordered_map<int, int> springAt;
    std::vector<float> lowestSink;       // per spring
    std::vector<Wall> springWall;
    std::unordered_map<int, Wall> walls; // FindWall by node
    auto wallAt = [&](int x) -> const Wall& {
        auto it = walls.find(x);
        if (it == walls.end()) it = walls.emplace(x, FindWall(f, n[x].a, n[x].b, n[x].la, n[x].halfWidth)).first;
        return it->second;
    };
    auto reject = [&](int state) { if (state == 2) ++out.noDrop; else if (state == 3) ++out.noWall; else if (state == 4) ++out.noPassage; };

    for (int k : topo) { // sources first: every sink upstream of k is placed when k is visited
        const RiverNetwork::Node& s = n[k];
        const int p = s.parent;
        const float surface = s.area - lost[k];
        const bool on = karst[k] && surface >= kSinkMinArea && surface < kSinkMaxArea;
        const float before = run[k];
        if (!on && tried[k]) { reject(tried[k]); tried[k] = 0; } // the stream left the karst or grew past 4 km^2 unsunk
        if (on && otherRock[k]) entered[k] = 1;
        run[k] = on ? before + len(k) : 0.0f;
        const float need = kRunMin + kRunSpan * (PlaceHash(seed, s.a, 0x51u) % 1024u) / 1024.0f;
        bool sunkHere = false;
        if (on && run[k] >= need && p >= 0) {
            if (!entered[k]) {
                if (!headSeen[k]) { headSeen[k] = 1; ++out.headStreams; }
            } else {
                if (!tried[k]) ++out.entries;
                const float t = std::clamp((need - before) / std::max(1.0f, len(k)), 0.0f, 1.0f);
                const Vector3 point = Vector3Lerp(s.a, s.b, t);
                const float level = s.la + (s.lb - s.la) * t;
                const float radius = 1.8f + 0.8f * (PlaceHash(seed, s.a, 0x7adu) % 1024u) / 1024.0f;
                const float opening = 1.8f * radius;
                int state = 2;
                float path = len(k);
                for (int x = p; x >= 0 && path <= kPathMax && !sunkHere; path += len(x), x = n[x].parent) {
                    const RiverNetwork::Node& r = n[x];
                    if (r.inLake) break;
                    if (level - r.la < kDrop || Vector3Distance(r.a, point) > kSpringReach) continue;
                    state = std::max(state, 3);
                    const Wall& w = wallAt(x);
                    if (!w.found) continue;
                    state = 4;
                    SinkRecord sink;
                    sink.reach = s.cell; sink.t = t; sink.point = point; sink.level = level; sink.radius = radius; sink.area = surface;
                    auto it = springAt.find(x);
                    if (it == springAt.end()) {
                        SpringRecord sp;
                        sp.reach = r.cell; sp.river = r.la; sp.level = r.la + 0.5f;
                        sp.contact = !karst[x] || r.area >= kSinkMaxArea;
                        Vector3 at;
                        if (!WallPoint(f, w, sp.level, opening, at) || !Passage(f, point, level, at, sp.level, radius, sink.passage)) continue;
                        // A fall mouth: 5-15 m over the river on a limestone wall, the passage still fitting.
                        const uint32_t h = PlaceHash(seed, r.a, 0xfa11u);
                        const float high = r.la + 5.0f + (float)((h >> 8) % 11u);
                        Vector3 up;
                        std::vector<Vector3> fallPassage;
                        if (h % kFallOneIn == 0u && WallPoint(f, w, high, opening, up) &&
                            Strata_RockAt(f.strataColumn(Vector3Normalize(up)), high / scale, seed) == RockType::Limestone &&
                            Passage(f, point, level, up, high, radius, fallPassage)) {
                            at = up; sp.level = high; sink.passage = std::move(fallPassage);
                        }
                        sp.point = at;
                        const Vector3 n0 = Vector3Normalize(at);
                        const Vector3 to = Vector3Subtract(r.a, at);
                        sp.outward = Vector3Normalize(Vector3Subtract(to, Vector3Scale(n0, Vector3DotProduct(to, n0))));
                        it = springAt.emplace(x, (int)out.springs.size()).first;
                        out.springs.push_back(sp);
                        lowestSink.push_back(level);
                        springWall.push_back(w);
                    } else if (!Passage(f, point, level, out.springs[it->second].point, out.springs[it->second].level, radius, sink.passage)) {
                        continue;
                    }
                    const int id = it->second;
                    sink.spring = id;
                    sink.drop = level - out.springs[id].river;
                    lowestSink[id] = std::min(lowestSink[id], level);
                    out.sinks.push_back(std::move(sink));
                    for (int y = p; y >= 0 && y != x; y = n[y].parent) lost[y] += surface;
                    sunkHere = true;
                }
                if (!sunkHere) tried[k] = (uint8_t)std::max<int>(tried[k], state);
            }
        }
        if (sunkHere) continue; // this stream is under: it carries no run or reject on
        if (p >= 0 && run[k] > 0.0f && surface > runArea[p]) {
            runArea[p] = surface; run[p] = run[k]; entered[p] |= entered[k]; headSeen[p] = headSeen[k]; tried[p] = tried[k];
        } else reject(tried[k]); // the stream ends here (left the karst, grew past 4 km^2 or joined a bigger one)
    }
    // Mouths, once every sink of a spring is known: the spring, and dry levels at +15 and +40 m where the wall reaches
    // them under every sink that feeds it (the roof).
    for (int id = 0; id < (int)out.springs.size(); ++id) {
        const SpringRecord& sp = out.springs[id];
        const bool fall = sp.level - sp.river >= 5.0f;
        out.mouths.push_back({ id, MouthKind::Spring, CaveLevelClass::Live, fall, sp.point, sp.outward });
        for (int c = 0; c < 2; ++c) {
            const float lv = sp.river + (c ? 40.0f : 15.0f);
            Vector3 at;
            if (lv + 3.6f + kRoof > lowestSink[id] || lv <= sp.level + 5.0f || !WallPoint(f, springWall[id], lv, 3.6f, at)) continue;
            out.mouths.push_back({ id, MouthKind::Dry, c ? CaveLevelClass::Dry40 : CaveLevelClass::Dry15, false, at, sp.outward });
        }
    }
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
    for (const SinkRecord& s : set.sinks) {
        mix(s.reach); mix(s.t); mix(s.point); mix(s.level); mix(s.share); mix(s.spring); mix(s.radius);
        for (const Vector3& p : s.passage) mix(p);
    }
    for (const SpringRecord& s : set.springs) { mix(s.reach); mix(s.t); mix(s.point); mix(s.level); mix(s.outward); mix(s.river); mix(s.contact); }
    for (const RiverMouthRecord& m : set.mouths) { mix(m.spring); mix(m.kind); mix(m.level); mix(m.fall); mix(m.point); mix(m.outward); }
    return h;
}
