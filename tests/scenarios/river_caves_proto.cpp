// (#2516 step 5) Counts and maps for the offline river-cave records (src/engine/rivercaves.h). Run with
// RAYLIBGAME_RIVER_CAVES=1; RAYLIBGAME_RIVER_CAVES_OUT=<dir> also writes the two PNG maps.
#include "scenario.h"
#include "rivercaves.h"
#include "rivers.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace {
void Quartiles(const char* name, std::vector<float> v) {
    if (v.empty()) { printf("RCAVE %s: none\n", name); return; }
    std::sort(v.begin(), v.end());
    auto q = [&](float u) { return v[(size_t)(u * (float)(v.size() - 1))]; };
    printf("RCAVE %s: n %zu, p10 %.0f, p25 %.0f, median %.0f, p75 %.0f, p90 %.0f, max %.0f\n",
           name, v.size(), q(0.1f), q(0.25f), q(0.5f), q(0.75f), q(0.9f), v.back());
}

Color Ground(const PlanetField& f, Vector3 d, float e, float shade) {
    if (e <= 0.0f) return Color{ 30, 50, 90, 255 };
    Color c = f.strataColumn(d).province == 3 ? Color{ 225, 205, 150, 255 } : Color{ 150, 160, 130, 255 };
    const float l = std::clamp(shade, 0.45f, 1.2f);
    return Color{ (unsigned char)std::min(255.0f, c.r * l), (unsigned char)std::min(255.0f, c.g * l), (unsigned char)std::min(255.0f, c.b * l), 255 };
}

// The whole planet, longitude x latitude: karst tan, sinks red, springs blue.
void PlanetMap(const PlanetField& f, const RiverCaveSet& set, const std::string& path) {
    constexpr int W = 2048, H = 1024;
    Image img = GenImageColor(W, H, BLACK);
    for (int y = 0; y < H; ++y) {
        const float lat = PI * (0.5f - (y + 0.5f) / H);
        for (int x = 0; x < W; ++x) {
            const float lon = 2.0f * PI * (x + 0.5f) / W - PI;
            const Vector3 d = { cosf(lat) * cosf(lon), sinf(lat), cosf(lat) * sinf(lon) };
            const float e = f.elevation(d, 500.0f);
            ImageDrawPixel(&img, x, y, Ground(f, d, e, 0.75f + e / 900.0f));
        }
    }
    auto dot = [&](Vector3 p, Color c) {
        const Vector3 d = Vector3Normalize(p);
        const int x = (int)((atan2f(d.z, d.x) + PI) / (2.0f * PI) * W), y = (int)((0.5f - asinf(std::clamp(d.y, -1.0f, 1.0f)) / PI) * H);
        ImageDrawRectangle(&img, x - 1, y - 1, 3, 3, c);
    };
    for (const SpringRecord& s : set.springs) dot(s.point, Color{ 0, 110, 255, 255 });
    for (const SinkRecord& s : set.sinks) dot(s.point, RED);
    ExportImage(img, path.c_str());
    UnloadImage(img);
}

// A 6 km square round the sink with the most sinks near it: hillshade, rivers, the underground links.
void CloseMap(const PlanetField& f, const RiverNetwork& net, const RiverCaveSet& set, const std::string& path) {
    if (set.sinks.empty()) return;
    const float R = f.radius;
    constexpr int N = 1200;
    constexpr float kSpan = 6000.0f, kPx = kSpan / N;
    size_t best = 0; int bestN = -1;
    for (size_t i = 0; i < set.sinks.size(); ++i) {
        int c = 0;
        for (const SinkRecord& s : set.sinks) c += Vector3Distance(Vector3Normalize(s.point), Vector3Normalize(set.sinks[i].point)) * R < 0.4f * kSpan;
        if (c > bestN) { bestN = c; best = i; }
    }
    const Vector3 d0 = Vector3Normalize(set.sinks[best].point);
    const Vector3 a1 = Vector3Normalize(Vector3CrossProduct(d0, fabsf(d0.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    const Vector3 a2 = Vector3CrossProduct(d0, a1);
    printf("RCAVE close map %.0f m round (%.5f %.5f %.5f), %d sinks near\n", kSpan, d0.x, d0.y, d0.z, bestN);
    std::vector<Vector3> dirs(N * N);
    std::vector<float> e(N * N);
    for (int y = 0; y < N; ++y)
        for (int x = 0; x < N; ++x) {
            const Vector3 q = Vector3Add(Vector3Scale(d0, R), Vector3Add(Vector3Scale(a1, (x - N / 2) * kPx), Vector3Scale(a2, (y - N / 2) * kPx)));
            dirs[y * N + x] = Vector3Normalize(q);
            e[y * N + x] = f.elevation(dirs[y * N + x], kPx);
        }
    Image img = GenImageColor(N, N, BLACK);
    for (int y = 0; y < N; ++y)
        for (int x = 0; x < N; ++x) {
            const float gx = (e[y * N + std::min(x + 1, N - 1)] - e[y * N + std::max(x - 1, 0)]) / (2.0f * kPx);
            const float gy = (e[std::min(y + 1, N - 1) * N + x] - e[std::max(y - 1, 0) * N + x]) / (2.0f * kPx);
            ImageDrawPixel(&img, x, y, Ground(f, dirs[y * N + x], e[y * N + x], 0.85f - 0.7f * (gx + gy)));
        }
    auto pix = [&](Vector3 p) {
        const Vector3 d = Vector3Normalize(p);
        const float c = Vector3DotProduct(d, d0);
        if (c < 0.9f) return Vector2{ -1e6f, -1e6f };
        return Vector2{ N / 2 + R * Vector3DotProduct(d, a1) / c / kPx, N / 2 + R * Vector3DotProduct(d, a2) / c / kPx };
    };
    auto line = [&](Vector2 a, Vector2 b, int w, Color c) {
        if (a.x < -N || b.x < -N) return;
        ImageDrawLineEx(&img, a, b, w, c);
    };
    std::vector<uint8_t> dry(net.nodeCount(), 0);
    std::unordered_map<int, int> byCell;
    for (int k = 0; k < net.nodeCount(); ++k) byCell[net.node(k).cell] = k;
    for (const SinkRecord& s : set.sinks)
        for (int x = net.node(byCell[s.reach]).parent; x >= 0 && net.node(x).cell != set.springs[s.spring].reach; x = net.node(x).parent) dry[x] = 1;
    for (int k = 0; k < net.nodeCount(); ++k) {
        const RiverNetwork::Node nd = net.node(k);
        line(pix(nd.a), pix(nd.b), nd.area >= 4.0e6f ? 4 : 2, dry[k] ? Color{ 130, 100, 70, 255 } : Color{ 20, 90, 200, 255 });
    }
    for (const SinkRecord& s : set.sinks)
        for (size_t i = 1; i < s.passage.size(); ++i) line(pix(s.passage[i - 1]), pix(s.passage[i]), 2, Color{ 150, 0, 190, 255 });
    auto dot = [&](Vector3 d, int r, Color c) {
        const Vector2 p = pix(d);
        if (p.x < 0 || p.y < 0 || p.x >= N || p.y >= N) return;
        ImageDrawCircleV(&img, p, r + 2, BLACK);
        ImageDrawCircleV(&img, p, r, c);
    };
    for (const RiverMouthRecord& m : set.mouths)
        if (m.kind == MouthKind::Dry) dot(m.point, 3, Color{ 40, 40, 40, 255 });
    for (const SpringRecord& s : set.springs) dot(s.point, 7, s.level - s.river >= 5.0f ? WHITE : Color{ 0, 220, 255, 255 });
    for (const SinkRecord& s : set.sinks) dot(s.point, 7, RED);
    ImageDrawRectangle(&img, 30, N - 40, (int)(1000.0f / kPx), 8, BLACK); // 1 km
    ExportImage(img, path.c_str());
    UnloadImage(img);
}
} // namespace

SCENARIO("worldgen/river-caves-proto") {
    s.tags = { "probe", "local" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 850.0;
    s.record = false;
    s.step("an idle world", 120.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        return c.T > 1.0 && WorldIdle();
    });
    s.step("records", 800.0, [](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        const RiverNetwork* net = f.rivers();
        if (!c.check("a bake-native river network", net != nullptr && net->nodeCount() > 0)) return true;
        const RiverCaveSet set = RiverCaves_Build(f);
        const std::string file = ErosionCachePath() + ".rivers";
        RiverCaveSet kept;
        if (!RiverCaves_Enabled()) {
            c.check("switch off: the .rivers file holds no records", !RiverCaves_Load(file, kept));
            c.check("switch off: no records", set.sinks.empty() && set.springs.empty());
            c.check("switch off: no second stage, hash 0", f.riverCaves() == nullptr && f.riverCaveHash() == 0);
            return true;
        }
        const RiverCaveSet* stage = f.riverCaves();
        c.check("the second stage holds the same records", stage && RiverCaves_Hash(*stage) == RiverCaves_Hash(set) && f.riverCaveHash() != 0);
        c.check("the .rivers file holds the records", RiverCaves_Load(file, kept) && RiverCaves_Hash(kept) == RiverCaves_Hash(set), file);
        c.check("the hash is the network's content continued over them", f.riverCaveHash() == RiverCaves_Hash(set, net->contentHash()));
        const std::unique_ptr<RiverNetwork> back = f.loadRivers(file, f.riverCacheKey());
        c.check("the network still loads with the records after it", back && back->contentHash() == net->contentHash());
        const RiverCaveSet again = RiverCaves_Build(f);
        c.check("the same records twice", RiverCaves_Hash(set) == RiverCaves_Hash(again));
        const float R = f.radius;
        bool all = true;
        for (const SinkRecord& s : set.sinks)
            all = all && s.spring >= 0 && s.spring < (int)set.springs.size() && s.passage.size() >= 2 && set.springs[s.spring].level < s.level;
        c.check("every sink has a passage to a spring below it", all);
        std::unordered_set<int> cells;
        for (int k = 0; k < net->nodeCount(); ++k) cells.insert(net->node(k).cell);
        bool ids = true, heights = true;
        for (const SinkRecord& s : set.sinks) ids = ids && s.reach >= 0 && cells.count(s.reach) != 0;
        for (const SpringRecord& s : set.springs) {
            ids = ids && s.reach >= 0 && cells.count(s.reach) != 0;
            const float up = s.level - s.river;
            heights = heights && (up < 1.0f || (up >= 4.99f && up <= 20.01f)); // at the river, or a fall mouth
        }
        c.check("every reach id is a stored bake cell", ids);
        c.check("a raised spring mouth stands 5-20 m over its river", heights);
        std::unordered_map<int, ReachFlowRecord> flow;
        for (const ReachFlowRecord& r : set.reaches) flow[r.reach] = r;
        bool sunk = true;
        for (const SinkRecord& s : set.sinks) sunk = sunk && flow.count(s.reach) && flow[s.reach].surface == 0 && flow[s.reach].dryFrom == s.t;
        c.check("every sink's reach is dry from the sink", sunk);
        // The water consumer: half way down each dry part (lakes aside), against the natural river there.
        int dryNat = 0, dryNow = 0, wetNat = 0, wetNow = 0;
        // Water left on a dry part: whose is it? The reach's own would be a bug; another reach's must still be wet there.
        int own = 0, unexplained = 0, down = 0, up = 0, beside = 0, capped = 0;
        auto drainsTo = [&](int a, int b) { // a's water reaches b
            for (int x = net->node(a).parent, n = 0; x >= 0 && n < net->nodeCount(); x = net->node(x).parent, ++n)
                if (x == b) return true;
            return false;
        };
        for (int k = 0; k < net->nodeCount(); ++k) {
            const RiverNetwork::Node nd = net->node(k);
            const auto it = flow.find(nd.cell);
            if (nd.inLake || it == flow.end() || it->second.surface != 0) continue;
            const float from = it->second.dryFrom;
            auto water = [&](float u) { return f.waterSourceAt(Vector3Normalize(Vector3Lerp(nd.a, nd.b, u))).kind == 1; };
            const float below = 0.5f * (from + 1.0f), above = 0.5f * from;
            if (water(below)) {
                ++dryNow;
                const Vector3 d = Vector3Normalize(Vector3Lerp(nd.a, nd.b, below));
                const RiverNetwork::Hit h = net->nearest(d, 60.0f, true);
                const RiverNetwork::Node o = net->node(h.piece);
                const Vector3 ab = Vector3Subtract(o.b, o.a);
                const float t = std::clamp(Vector3DotProduct(Vector3Subtract(Vector3Scale(d, R), o.a), ab) / Vector3LengthSqr(ab), 0.0f, 1.0f);
                const auto of = flow.find(o.cell);
                const bool wet = of == flow.end() || of->second.surface > 0 || t < of->second.dryFrom;
                const bool self = h.piece == k;
                own += self;
                unexplained += !self && !wet;
                if (!self) { if (drainsTo(k, h.piece)) ++down; else if (drainsTo(h.piece, k)) ++up; else ++beside; }
                capped += t <= 0.0f || t >= 1.0f;
                printf("RCAVE left water: reach %d from %.2f at %.2f; held by reach %d (share %d) at t %.2f, %.1f m off its line, half width %.1f\n",
                       nd.cell, from, below, o.cell, of == flow.end() ? 1024 : (int)of->second.surface, t, h.dist, h.halfWidth);
            }
            if (from > 0.1f) wetNow += water(above);
            const RiverNetwork::NaturalScope natural;
            dryNat += water(below);
            if (from > 0.1f) wetNat += water(above);
        }
        printf("RCAVE water on dry parts %d (natural %d), above the sinks %d (natural %d)\n", dryNow, dryNat, wetNow, wetNat);
        printf("RCAVE left water %d: own reach %d, unexplained %d; other wet reach: downstream %d, upstream %d, beside %d; in an end cap %d\n",
               dryNow, own, unexplained, down, up, beside, capped);
        c.check("dry parts lose their river water", dryNat > 0 && dryNow * 4 < dryNat);
        c.check("water left on a dry part is another, wet reach's", own == 0 && unexplained == 0);
        c.check("the stream above a sink keeps its water", wetNow == wetNat);
        int dryReaches = 0;
        for (const ReachFlowRecord& r : set.reaches) dryReaches += r.surface == 0;
        size_t raised = 0;
        for (const RiverMouthRecord& m : set.mouths) raised += m.fall;
        c.check("one spring-fall record per fall mouth", raised == set.springFalls.size());
        printf("RCAVE reaches under 1024: %zu (%d with a dry part)\n", set.reaches.size(), dryReaches);
        printf("RCAVE falls: river %zu, spring %zu\n", net->waterfalls().size(), set.springFalls.size());
        printf("RCAVE spring-fall funnel of %zu springs: wall high enough %d, then limestone %d, then passage fits %d; drawn 1 in 20: %d\n",
               set.springs.size(), set.fallWall, set.fallRock, set.fallRoom, set.fallDrawn);
        int contact = 0, falls = 0, dry15 = 0, dry40 = 0;
        for (const SpringRecord& s : set.springs) contact += s.contact;
        for (const RiverMouthRecord& m : set.mouths) {
            falls += m.fall; dry15 += m.level == CaveLevelClass::Dry15; dry40 += m.level == CaveLevelClass::Dry40;
        }
        printf("RCAVE seed %u version %u hash %016llx\n", f.terrainSeed(), kRiverCaveVersion, (unsigned long long)RiverCaves_Hash(set));
        printf("RCAVE karst entries %d: sinks %zu, rejected %d no 5 m drop, %d no wall, %d no passage; springs %zu (%d at a contact); streams rising on karst (not sunk) %d\n",
               set.entries, set.sinks.size(), set.noDrop, set.noWall, set.noPassage, set.springs.size(), contact, set.headStreams);
        printf("RCAVE mouths %zu: spring %zu (%d with a fall), dry +15 m %d, dry +40 m %d\n", set.mouths.size(), set.springs.size(), falls, dry15, dry40);
        auto dist = [&](Vector3 a, Vector3 b) { return Vector3Distance(Vector3Normalize(a), Vector3Normalize(b)) * R; };
        std::vector<float> nn, snn, straight, along, drop;
        for (size_t i = 0; i < set.sinks.size(); ++i) {
            const SinkRecord& a = set.sinks[i];
            float m = 1e30f, L = 0.0f;
            for (size_t j = 0; j < set.sinks.size(); ++j) if (i != j) m = std::min(m, dist(a.point, set.sinks[j].point));
            if (m < 1e29f) nn.push_back(m);
            for (size_t j = 1; j < a.passage.size(); ++j) L += dist(a.passage[j - 1], a.passage[j]);
            along.push_back(L);
            straight.push_back(dist(a.point, set.springs[a.spring].point));
            drop.push_back(a.drop);
        }
        for (size_t i = 0; i < set.springs.size(); ++i) {
            float m = 1e30f;
            for (size_t j = 0; j < set.springs.size(); ++j) if (i != j) m = std::min(m, dist(set.springs[i].point, set.springs[j].point));
            if (m < 1e29f) snn.push_back(m);
        }
        Quartiles("sink to nearest sink m", nn);
        Quartiles("spring to nearest spring m", snn);
        Quartiles("passage length m", along);
        Quartiles("sink to spring straight m", straight);
        Quartiles("sink to spring river drop m", drop);
        fflush(stdout);
        if (const char* dir = getenv("RAYLIBGAME_RIVER_CAVES_OUT")) {
            const std::string base = std::string(dir) + "/river-caves-" + std::to_string(f.terrainSeed());
            PlanetMap(f, set, base + "-planet.png");
            CloseMap(f, *net, set, base + "-close.png");
            fflush(stdout);
        }
        return true;
    });
}
