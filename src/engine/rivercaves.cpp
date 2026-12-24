#include "rivercaves.h"
#include "envflag.h"
#include "rivers.h"
#include "strata.h"
#include "voxel.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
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
    const RiverNetwork::NaturalScope natural; // the water as before any sink (and no re-entry: PlanetField::dryReaches)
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
                        // A fall mouth: 5-20 m over the river on a limestone wall, the passage still fitting.
                        const uint32_t h = PlaceHash(seed, r.a, 0xfa11u);
                        const float high = r.la + 5.0f + (float)((h >> 8) % 16u);
                        Vector3 up;
                        std::vector<Vector3> fallPassage;
                        const bool wall = WallPoint(f, w, high, opening, up);
                        const bool rock = wall && Strata_RockAt(f.strataColumn(Vector3Normalize(up)), high / scale, seed) == RockType::Limestone;
                        const bool room = rock && Passage(f, point, level, up, high, radius, fallPassage);
                        const bool drawn = h % kFallOneIn == 0u;
                        out.fallWall += wall; out.fallRock += rock; out.fallRoom += room; out.fallDrawn += drawn;
                        if (drawn && room) { at = up; sp.level = high; sink.passage = std::move(fallPassage); }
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
        const bool fall = sp.level - sp.river >= kSpringFallDrop;
        out.mouths.push_back({ id, MouthKind::Spring, CaveLevelClass::Live, fall, sp.point, sp.outward });
        for (int c = 0; c < 2; ++c) {
            const float lv = sp.river + (c ? 40.0f : 15.0f);
            Vector3 at;
            if (lv + 3.6f + kRoof > lowestSink[id] || lv <= sp.level + 5.0f || !WallPoint(f, springWall[id], lv, 3.6f, at)) continue;
            out.mouths.push_back({ id, MouthKind::Dry, c ? CaveLevelClass::Dry40 : CaveLevelClass::Dry15, false, at, sp.outward });
        }
    }
    std::vector<CaveFlowNode> flow(M);
    for (int k = 0; k < M; ++k) flow[k] = { n[k].parent, n[k].area, n[k].cell };
    RiverCaves_Finish(flow, out);
    return out;
}

void RiverCaves_Finish(const std::vector<CaveFlowNode>& nodes, RiverCaveSet& set) {
    const int M = (int)nodes.size();
    std::unordered_map<int, int> byCell;
    for (int k = 0; k < M; ++k) byCell[nodes[k].cell] = k;
    // Surface shares: at a sink all that is left on the surface goes under, and every reach below it down to, not
    // including, the spring's carries that much less.
    std::vector<float> lost(M, 0.0f), dryAt(M, -1.0f);
    for (const SinkRecord& s : set.sinks) { // sources first: what an upstream sink took is already gone
        const int k = byCell.at(s.reach), back = byCell.at(set.springs[s.spring].reach);
        const float q = std::max(0.0f, nodes[k].area - lost[k]);
        dryAt[k] = s.t;
        for (int y = nodes[k].parent; y >= 0 && y != back; y = nodes[y].parent) lost[y] += q;
    }
    set.reaches.clear();
    for (int k = 0; k < M; ++k) {
        if (dryAt[k] >= 0.0f) { set.reaches.push_back({ nodes[k].cell, 0, dryAt[k] }); continue; }
        if (lost[k] <= 0.0f) continue;
        const long q10 = std::lround(1024.0f * std::max(0.0f, nodes[k].area - lost[k]) / std::max(1.0f, nodes[k].area));
        if (q10 < 1024) set.reaches.push_back({ nodes[k].cell, (uint16_t)q10, q10 == 0 ? 0.0f : 1.0f });
    }
    // Spring falls, after the shares.
    set.springFalls.clear();
    for (int id = 0; id < (int)set.springs.size(); ++id) {
        const SpringRecord& sp = set.springs[id];
        const float drop = sp.level - sp.river;
        if (drop < kSpringFallDrop) continue; // under 5 m: no fall record, no pool
        SpringFallRecord r;
        r.spring = id;
        r.reach = sp.reach;
        r.fall.lip = Vector3Normalize(sp.point);
        r.fall.down = sp.outward;
        r.fall.drop = drop;
        r.fall.top = sp.level;
        for (const SinkRecord& s : set.sinks)
            if (s.spring == id) { r.fall.halfWidth = s.radius; break; }
        r.fall.poolRadius = std::min(25.0f, r.fall.halfWidth + 0.3f * drop); // as a river fall's (rivers.cpp buildSites)
        r.fall.poolDepth = std::clamp(0.25f * drop, 1.0f, 6.0f);
        set.springFalls.push_back(r);
    }
}

std::vector<float> RiverCaves_DryFrom(const std::vector<CaveFlowNode>& nodes, const RiverCaveSet& set) {
    std::unordered_map<int, float> from;
    for (const ReachFlowRecord& r : set.reaches)
        if (r.surface == 0) from[r.reach] = r.dryFrom;
    std::vector<float> out(nodes.size(), 2.0f);
    for (size_t k = 0; k < nodes.size(); ++k)
        if (const auto it = from.find(nodes[k].cell); it != from.end()) out[k] = it->second;
    return out;
}

namespace {
// A .rivers file's records from another build of this file are rebuilt, as its network is from another rivers.cpp.
constexpr const char* kCaveBuildStamp = __DATE__ " " __TIME__;
constexpr char kCaveMagic[4] = { 'R', 'C', 'V', '1' };
constexpr size_t kTrailer = 3 * sizeof(uint64_t) + sizeof kCaveMagic;
constexpr const char* kJoinKey = "riverCaves ";

uint64_t Fnv(const void* p, size_t n, uint64_t h = 1469598103934665603ull) {
    for (size_t i = 0; i < n; ++i) { h ^= ((const unsigned char*)p)[i]; h *= 1099511628211ull; }
    return h;
}

// One field list for writing and reading (field by field: the structs have padding).
struct Put {
    std::vector<unsigned char>& b;
    bool ok = true;
    template <class T> void operator()(const T& v) { const auto* p = (const unsigned char*)&v; b.insert(b.end(), p, p + sizeof v); }
    template <class T, class F> void list(const std::vector<T>& v, F&& each) { (*this)((uint32_t)v.size()); for (const T& x : v) each(x); }
};
struct Get {
    const unsigned char* p;
    size_t n, at = 0;
    bool ok = true;
    template <class T> void operator()(T& v) {
        if (!ok || n - at < sizeof v) { ok = false; return; }
        std::memcpy(&v, p + at, sizeof v);
        at += sizeof v;
    }
    void operator()(bool& v) { uint8_t b = 0; (*this)(b); v = b != 0; }
    template <class T, class F> void list(std::vector<T>& v, F&& each) {
        uint32_t c = 0;
        (*this)(c);
        if (!ok || c > n - at) { ok = false; return; } // an entry is a byte at least
        v.clear();
        for (uint32_t i = 0; i < c && ok; ++i) { v.emplace_back(); each(v.back()); }
    }
};

template <class Io, class Set> void Fields(Io& io, Set& set) {
    io.list(set.sinks, [&](auto& s) {
        io(s.reach); io(s.t); io(s.point); io(s.level); io(s.share); io(s.spring); io(s.radius);
        io.list(s.passage, [&](auto& p) { io(p); });
    });
    io.list(set.springs, [&](auto& s) { io(s.reach); io(s.t); io(s.point); io(s.level); io(s.outward); io(s.river); io(s.contact); });
    io.list(set.mouths, [&](auto& m) { io(m.spring); io(m.kind); io(m.level); io(m.fall); io(m.point); io(m.outward); });
    io.list(set.reaches, [&](auto& r) { io(r.reach); io(r.surface); io(r.dryFrom); });
    io.list(set.springFalls, [&](auto& r) {
        io(r.spring); io(r.reach);
        auto& v = r.fall;
        io(v.lip); io(v.down); io(v.drop); io(v.top); io(v.halfWidth); io(v.t); io(v.linkLen); io(v.poolRadius); io(v.poolDepth); io(v.depth);
    });
}

// The length of the file's records and trailer (0: it ends in none); the records' bytes into body when it is this build's
// and whole.
uint64_t Tail(const std::string& path, std::vector<unsigned char>* body) {
    FILE* f = path.empty() ? nullptr : fopen(path.c_str(), "rb");
    if (!f) return 0;
    uint64_t len = 0, sum = 0, stamp = 0, tail = 0;
    char magic[4] = {};
    long size = 0;
    if (fseek(f, -(long)kTrailer, SEEK_END) == 0 && fread(&len, sizeof len, 1, f) == 1 && fread(&sum, sizeof sum, 1, f) == 1 &&
        fread(&stamp, sizeof stamp, 1, f) == 1 && fread(magic, 1, 4, f) == 4 && std::memcmp(magic, kCaveMagic, 4) == 0 &&
        (size = ftell(f)) > 0 && len <= (uint64_t)size - kTrailer) {
        tail = len + kTrailer;
        if (body && stamp == Fnv(kCaveBuildStamp, std::strlen(kCaveBuildStamp)) && fseek(f, -(long)tail, SEEK_END) == 0) {
            body->resize((size_t)len);
            if (fread(body->data(), 1, body->size(), f) != body->size() || Fnv(body->data(), body->size()) != sum) body->clear();
        }
    }
    fclose(f);
    return tail;
}
} // namespace

void RiverCaves_Write(const RiverCaveSet& set, std::vector<unsigned char>& out) {
    Put io{ out };
    io(kRiverCaveVersion);
    Fields(io, set);
}

bool RiverCaves_Read(const unsigned char* p, size_t n, RiverCaveSet& set) {
    Get io{ p, n };
    uint32_t version = 0;
    io(version);
    if (version != kRiverCaveVersion) return false;
    RiverCaveSet got;
    Fields(io, got);
    if (!io.ok || io.at != n) return false;
    for (const SinkRecord& s : got.sinks)
        if (s.spring < 0 || s.spring >= (int)got.springs.size()) return false;
    set = std::move(got);
    return true;
}

uint64_t RiverCaves_Hash(const RiverCaveSet& set, uint64_t h) {
    std::vector<unsigned char> b;
    RiverCaves_Write(set, b);
    return Fnv(b.data(), b.size(), h);
}

bool RiverCaves_Store(const std::string& path, const RiverCaveSet& set) {
    std::error_code ec;
    if (!std::filesystem::exists(path, ec)) return false;
    if (const uint64_t old = Tail(path, nullptr)) {
        const uintmax_t size = std::filesystem::file_size(path, ec);
        if (ec) return false;
        std::filesystem::resize_file(path, size - old, ec);
        if (ec) return false;
    }
    std::vector<unsigned char> b;
    RiverCaves_Write(set, b);
    const uint64_t len = b.size(), sum = Fnv(b.data(), b.size()), stamp = Fnv(kCaveBuildStamp, std::strlen(kCaveBuildStamp));
    Put io{ b };
    io(len); io(sum); io(stamp); io(kCaveMagic);
    FILE* f = fopen(path.c_str(), "ab");
    if (!f) return false;
    const bool ok = fwrite(b.data(), 1, b.size(), f) == b.size();
    return fclose(f) == 0 && ok; // (half written: no whole trailer, so Load refuses it; the network before it is untouched)
}

bool RiverCaves_Load(const std::string& path, RiverCaveSet& set) {
    std::vector<unsigned char> body;
    Tail(path, &body);
    return !body.empty() && RiverCaves_Read(body.data(), body.size(), set);
}

std::string RiverCaves_JoinLine(uint64_t hash) { return kJoinKey + std::to_string(hash) + "\n"; }

std::string RiverCaves_JoinRefusal(const std::string& worldgen, bool on, const uint64_t* ours) {
    const std::string text = "\n" + worldgen, key = std::string("\n") + kJoinKey;
    const size_t at = text.find(key);
    if (at == std::string::npos)
        return on ? "the server has river caves off: start the game without RAYLIBGAME_RIVER_CAVES" : "";
    if (!on) return "the server has river caves on: start the game with RAYLIBGAME_RIVER_CAVES=1";
    if (ours && std::strtoull(text.c_str() + at + key.size(), nullptr, 10) != *ours)
        return "the server's river caves differ from the ones this game built (another build or cache)";
    return "";
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {
// A main stem 0 -> 1 -> 2 -> 3 -> 4 -> the sea (cells 100..104) with a tributary 5 (cell 105) joining at 2.
std::vector<CaveFlowNode> CaveStem() {
    return { { 1, 1.0e6f, 100 }, { 2, 1.0e6f, 101 }, { 3, 4.0e6f, 102 }, { 4, 4.0e6f, 103 }, { -1, 4.0e6f, 104 }, { 2, 3.0e6f, 105 } };
}
SinkRecord CaveSink(int cell, float t, int spring) {
    SinkRecord s;
    s.reach = cell; s.t = t; s.spring = spring; s.radius = 2.0f;
    return s;
}
SpringRecord CaveSpring(int cell, float river, float level) {
    SpringRecord s;
    s.reach = cell; s.river = river; s.level = level; s.point = { 0.0f, 1000.0f, 0.0f }; s.outward = { 1.0f, 0.0f, 0.0f };
    return s;
}
const ReachFlowRecord* CaveReach(const RiverCaveSet& set, int cell) {
    for (const ReachFlowRecord& r : set.reaches)
        if (r.reach == cell) return &r;
    return nullptr;
}
} // namespace

TEST(RiverCaves, SurfaceShareAndDryFromPerReach) {
    RiverCaveSet set;
    set.springs = { CaveSpring(104, 10.0f, 10.5f) };
    set.sinks = { CaveSink(100, 0.25f, 0), CaveSink(105, 0.5f, 0) };
    RiverCaves_Finish(CaveStem(), set);
    ASSERT_TRUE(CaveReach(set, 100) && CaveReach(set, 101) && CaveReach(set, 102) && CaveReach(set, 103) && CaveReach(set, 105));
    EXPECT_EQ(CaveReach(set, 100)->surface, 0);
    EXPECT_EQ(CaveReach(set, 100)->dryFrom, 0.25f);
    EXPECT_EQ(CaveReach(set, 101)->surface, 0); // nothing joined: dry over its whole length
    EXPECT_EQ(CaveReach(set, 101)->dryFrom, 0.0f);
    EXPECT_EQ(CaveReach(set, 105)->dryFrom, 0.5f);
    EXPECT_EQ(CaveReach(set, 102)->surface, 0); // 4 km^2 less the 1 and the 3 km^2 gone under
    EXPECT_EQ(CaveReach(set, 103)->surface, 0);
    EXPECT_EQ(CaveReach(set, 104), nullptr); // the spring's reach has all of it back
    EXPECT_EQ(RiverCaves_DryFrom(CaveStem(), set), (std::vector<float>{ 0.25f, 0.0f, 0.0f, 0.0f, 2.0f, 0.5f }));
}

TEST(RiverCaves, SinksInSeriesSubtractWhatIsLeft) {
    std::vector<CaveFlowNode> nodes = CaveStem();
    nodes[5].area = 1.0e6f;
    nodes[2].area = 3.0e6f;
    RiverCaveSet set;
    set.springs = { CaveSpring(103, 10.0f, 10.5f), CaveSpring(104, 5.0f, 5.5f) };
    set.sinks = { CaveSink(100, 0.5f, 0), CaveSink(102, 0.5f, 1) }; // the second takes 3 - 1 = 2 km^2
    RiverCaves_Finish(nodes, set);
    ASSERT_TRUE(CaveReach(set, 102) != nullptr);
    EXPECT_EQ(CaveReach(set, 102)->surface, 0);
    // Reach 103: the first sink's 1 km^2 is back, the second's 2 of 4 km^2 are gone.
    ASSERT_TRUE(CaveReach(set, 103) != nullptr);
    EXPECT_EQ(CaveReach(set, 103)->surface, 512);
    EXPECT_EQ(CaveReach(set, 103)->dryFrom, 1.0f);
    EXPECT_EQ(RiverCaves_DryFrom(nodes, set)[3], 2.0f); // half a stream is not dry
    EXPECT_EQ(CaveReach(set, 104), nullptr);
}

TEST(RiverCaves, SpringFallRecord) {
    RiverCaveSet set;
    set.springs = { CaveSpring(103, 10.0f, 10.5f), CaveSpring(104, 5.0f, 9.0f), CaveSpring(104, 100.3f, 105.3f), CaveSpring(104, 5.0f, 17.0f) };
    set.sinks = { CaveSink(100, 0.5f, 3) };
    RiverCaves_Finish(CaveStem(), set);
    ASSERT_EQ(set.springFalls.size(), 2u); // 0.5 and 4 m are no falls; 5 m is, whatever the rounding
    EXPECT_EQ(set.springFalls[0].spring, 2);
    const SpringFallRecord& r = set.springFalls[1];
    EXPECT_EQ(r.spring, 3);
    EXPECT_EQ(r.reach, 104);
    EXPECT_FLOAT_EQ(r.fall.drop, 12.0f);
    EXPECT_FLOAT_EQ(r.fall.top, 17.0f);
    EXPECT_FLOAT_EQ(r.fall.halfWidth, 2.0f);
    EXPECT_FLOAT_EQ(r.fall.lip.y, 1.0f);
    EXPECT_FLOAT_EQ(r.fall.down.x, 1.0f);
    EXPECT_FLOAT_EQ(r.fall.poolRadius, 5.6f);
    EXPECT_FLOAT_EQ(r.fall.poolDepth, 3.0f);
    const uint64_t h = RiverCaves_Hash(set);
    set.springFalls.pop_back();
    EXPECT_NE(RiverCaves_Hash(set), h);
}

namespace {
// A set with every kind of record.
RiverCaveSet CaveRecords() {
    RiverCaveSet set;
    set.springs = { CaveSpring(104, 5.0f, 17.0f) };
    set.springs[0].contact = true;
    set.sinks = { CaveSink(100, 0.5f, 0) };
    set.sinks[0].passage = { { 1.0f, 2.0f, 3.0f }, { 4.0f, 5.0f, 6.0f } };
    set.mouths = { { 0, MouthKind::Dry, CaveLevelClass::Dry40, true, { 7.0f, 8.0f, 9.0f }, { 0.0f, 0.0f, 1.0f } } };
    RiverCaves_Finish(CaveStem(), set);
    return set;
}
} // namespace

TEST(RiverCaves, RecordsRoundTripAfterTheNetwork) {
    const RiverCaveSet set = CaveRecords();
    ASSERT_TRUE(!set.reaches.empty() && set.springFalls.size() == 1u);
    std::vector<unsigned char> bytes, again;
    RiverCaves_Write(set, bytes);
    RiverCaveSet back;
    ASSERT_TRUE(RiverCaves_Read(bytes.data(), bytes.size(), back));
    RiverCaves_Write(back, again);
    EXPECT_EQ(again, bytes);
    EXPECT_FALSE(RiverCaves_Read(bytes.data(), bytes.size() - 1, back));

    const std::string path = (std::filesystem::temp_directory_path() / "rivercaves-roundtrip.rivers").string();
    const std::string net = "the network's bytes";
    auto content = [&path] {
        std::string s;
        if (FILE* f = fopen(path.c_str(), "rb")) {
            for (int ch; (ch = fgetc(f)) != EOF;) s += (char)ch;
            fclose(f);
        }
        return s;
    };
    FILE* f = fopen(path.c_str(), "wb");
    ASSERT_TRUE(f != nullptr);
    fwrite(net.data(), 1, net.size(), f);
    fclose(f);
    EXPECT_FALSE(RiverCaves_Load(path, back)); // a network alone has no records
    ASSERT_TRUE(RiverCaves_Store(path, set));
    const std::string one = content();
    EXPECT_EQ(one.compare(0, net.size(), net), 0);
    ASSERT_TRUE(RiverCaves_Store(path, set)); // replaced, not piled up
    EXPECT_EQ(content(), one);
    ASSERT_TRUE(RiverCaves_Load(path, back));
    EXPECT_EQ(RiverCaves_Hash(back), RiverCaves_Hash(set));
    f = fopen(path.c_str(), "r+b");
    ASSERT_TRUE(f != nullptr);
    fseek(f, (long)net.size() + 8, SEEK_SET);
    fputc(one[net.size() + 8] ^ 0x5a, f);
    fclose(f);
    EXPECT_FALSE(RiverCaves_Load(path, back)); // damaged
    std::error_code ec;
    std::filesystem::remove(path, ec);
}

TEST(RiverCaves, JoinRefusedOnAnotherHashOrSwitch) {
    const std::string off = "ocean 0\nmountains 1\n";
    const uint64_t host = RiverCaves_Hash(CaveRecords(), 7u);
    RiverCaveSet other = CaveRecords();
    other.sinks[0].t = 0.6f;
    const uint64_t differs = RiverCaves_Hash(other, 7u), otherNet = RiverCaves_Hash(CaveRecords(), 8u);
    EXPECT_NE(differs, host);
    EXPECT_NE(otherNet, host);
    const std::string on = off + RiverCaves_JoinLine(host);
    EXPECT_TRUE(RiverCaves_JoinRefusal(off, false).empty());
    EXPECT_TRUE(RiverCaves_JoinRefusal(on, true).empty());
    EXPECT_TRUE(RiverCaves_JoinRefusal(on, true, &host).empty());
    EXPECT_FALSE(RiverCaves_JoinRefusal(on, true, &differs).empty());
    EXPECT_FALSE(RiverCaves_JoinRefusal(on, true, &otherNet).empty());
    EXPECT_FALSE(RiverCaves_JoinRefusal(on, false).empty());
    EXPECT_FALSE(RiverCaves_JoinRefusal(off, true).empty());
}
#endif
