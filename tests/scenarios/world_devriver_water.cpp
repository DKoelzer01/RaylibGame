// world/devriver-water (#2516, job 1512's faults by numbers, headless): water level against the ground along a dev patch's
// reach at each drawn detail level, the patch's fall sheet against its cliff, and water standing over open ground.
// RAYLIBGAME_WATERGAP_PATCH names the patch (region, links, falls, cameras). With RAYLIBGAME_RIVER_SOLVE set the patch's
// own links are measured; without it, the pieces it would drop (today's rivers, same basin).
#include "scenario.h"
#include "devriver.h"
#include "rivers.h"
#include "voxel.h"
#include "watersurface.h"
#include "terraindeltas.h"
#include <chrono>
#include <memory>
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
constexpr float kNone = PlanetField::kNoWater;

// The drawn ground, approximated: the height field sampled on a lattice of the detail level's spacing, linear in triangles.
struct Mesh {
    const PlanetField& f;
    float s;
    Vector3 o, e, n;
    std::unordered_map<uint64_t, float> at;
    float node(int i, int j) {
        const uint64_t k = ((uint64_t)(uint32_t)i << 32) | (uint32_t)j;
        auto it = at.find(k);
        if (it != at.end()) return it->second;
        const float h = f.elevation(Vector3Normalize(o + e * (i * s / f.radius) + n * (j * s / f.radius)), s);
        at.emplace(k, h);
        return h;
    }
    float ground(Vector3 d) {
        const float q = f.radius / Vector3DotProduct(d, o);
        const float x = Vector3DotProduct(d, e) * q / s, y = Vector3DotProduct(d, n) * q / s;
        const int i = (int)std::floor(x), j = (int)std::floor(y);
        const float fx = x - i, fy = y - j;
        if (fx >= fy) return node(i, j) * (1 - fx) + node(i + 1, j) * (fx - fy) + node(i + 1, j + 1) * fy;
        return node(i, j) * (1 - fy) + node(i, j + 1) * (fy - fx) + node(i + 1, j + 1) * fx;
    }
};

// The REAL mesher: chunks of the level with stride = fp, built as the game builds them; the ground under a point is the
// highest triangle the planet's radial line through it hits.
struct RealMesh {
    const PlanetField& f;
    int level;
    std::unordered_map<NodeKey, std::unique_ptr<ChunkMeshData>> at;
    std::shared_ptr<const TerrainDeltas> none = std::make_shared<TerrainDeltas>();
    double buildMs = 0.0, sampleMs = 0.0;
    long chunks = 0, tris = 0;
    const ChunkMeshData& chunk(NodeKey k) {
        auto it = at.find(k);
        if (it != at.end()) return *it->second;
        auto m = std::make_unique<ChunkMeshData>();
        m->key = k;
        const auto t0 = std::chrono::steady_clock::now();
        BuildChunkMesh(f, *none, *m);
        buildMs += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        sampleMs += m->sampleMs;
        ++chunks;
        tris += (long)m->indices.size() / 3;
        return *(at[k] = std::move(m));
    }
    // Height over the sea of the topmost surface on d, searched ref + 24 down to ref - 24; -1e9: none.
    float ground(Vector3 d, float ref) {
        const float size = NodeKey{ level, 0, 0, 0 }.size();
        std::vector<NodeKey> keys;
        for (float z = ref + 24.0f; z >= ref - 24.0f; z -= 4.0f) {
            const Vector3 p = d * (f.radius + z);
            const NodeKey k{ level, (int)std::floor(p.x / size), (int)std::floor(p.y / size), (int)std::floor(p.z / size) };
            if (std::find(keys.begin(), keys.end(), k) == keys.end()) keys.push_back(k);
        }
        double best = -1e9;
        const Vector3 base = d * (f.radius + ref);
        for (const NodeKey& k : keys) {
            const ChunkMeshData& m = chunk(k);
            const Vector3 o = Vector3Subtract(k.origin(), base);
            for (size_t i = 0; i + 2 < m.indices.size(); i += 3) {
                auto v = [&](int c) { const size_t n = m.indices[i + c] * 3; return Vector3{ o.x + m.positions[n], o.y + m.positions[n + 1], o.z + m.positions[n + 2] }; };
                const Vector3 a = v(0), e1 = Vector3Subtract(v(1), a), e2 = Vector3Subtract(v(2), a);
                const Vector3 pv = Vector3CrossProduct(d, e2);
                const float det = Vector3DotProduct(e1, pv);
                if (std::fabs(det) < 1e-7f) continue;
                const Vector3 tv = Vector3Negate(a);
                const float u = Vector3DotProduct(tv, pv) / det;
                if (u < -1e-4f || u > 1.0001f) continue;
                const Vector3 q = Vector3CrossProduct(tv, e1);
                const float w = Vector3DotProduct(d, q) / det;
                if (w < -1e-4f || u + w > 1.0001f) continue;
                best = std::max(best, (double)(ref + Vector3DotProduct(e2, q) / det));
            }
        }
        return (float)best;
    }
};

struct Seg { Vector3 a, b; float la, lb, ha, hb; };
struct Sum {
    long n = 0, fieldDry = 0, drawnDry = 0, meshDry = 0, nodeDry = 0;
    double depth = 0.0, depth2 = 0.0;
};

void Gaps(const PlanetField& f, const std::vector<Seg>& segs, Vector3 o, Vector3 e, Vector3 n) {
    for (float fp : { 1.0f, 2.0f, 4.0f, 8.0f }) {
        if (std::getenv("RAYLIBGAME_WATERGAP_MINFP") && fp < atof(std::getenv("RAYLIBGAME_WATERGAP_MINFP"))) continue;
        Mesh mesh{ f, fp, o, e, n, {} };
        RealMesh real{ f, 2 + (int)std::lround(std::log2(fp)), {} };
        const bool useReal = std::getenv("RAYLIBGAME_WATERGAP_REAL") != nullptr;
        const int every = std::getenv("RAYLIBGAME_WATERGAP_EVERY") ? std::max(1, atoi(std::getenv("RAYLIBGAME_WATERGAP_EVERY"))) : 1;
        long segNo = 0, noHit = 0;
        WaterSurface::Reader drawn(f, fp);
        Sum sum[3]; // slope < 3 %, 3-10 %, over 10 %
        for (const Seg& g : segs) {
            const float len = Vector3Distance(g.a, g.b) * f.radius;
            if (len < 0.5f || segNo++ % every) continue;
            const float slope = (g.la - g.lb) / len;
            Sum& s = sum[slope < 0.03f ? 0 : slope < 0.10f ? 1 : 2];
            const Vector3 along = Vector3Normalize(g.b - g.a);
            const int steps = std::max(1, (int)(len / 3.0f));
            for (int i = 0; i < steps; ++i) {
                const float u = (i + 0.5f) / steps;
                const Vector3 c = Vector3Normalize(Vector3Lerp(g.a, g.b, u));
                const Vector3 side = Vector3Normalize(Vector3CrossProduct(c, along));
                for (float off : { -0.5f, 0.0f, 0.5f }) {
                    const Vector3 d = Vector3Normalize(c + side * (off * (g.ha + (g.hb - g.ha) * u) / f.radius));
                    const float w = f.waterElevation(d, fp), h = f.elevation(d, fp);
                    const float dw = drawn.drawLevel(d);
                    const float mg = useReal ? real.ground(d, dw > 0.0f ? dw : h) : mesh.ground(d);
                    noHit += mg < -1e8f;
                    ++s.n;
                    s.fieldDry += w == kNone || h >= w;
                    s.drawnDry += dw <= 0.0f || mg >= dw;
                    s.meshDry += w == kNone || mg >= w;  // the coarse ground alone (exact water)
                    s.nodeDry += dw <= 0.0f || h >= dw;  // the water's nodes alone (exact ground)
                    if (dw > 0.0f) { const float z = std::clamp(dw - mg, -5.0f, 10.0f); s.depth += z; s.depth2 += z * z; }
                }
            }
        }
        for (int k = 0; k < 3; ++k) {
            const Sum& s = sum[k];
            if (!s.n) continue;
            const double m = s.depth / s.n;
            printf("watergap: fp %.0f slope %s: n %ld | ground over water %% field %.1f, drawn %.1f (ground mesh alone %.1f, water nodes alone %.1f) | drawn depth %.2f sd %.2f\n",
                   fp, k == 0 ? "<3%" : k == 1 ? "3-10%" : ">10%", s.n, 100.0 * s.fieldDry / s.n, 100.0 * s.drawnDry / s.n,
                   100.0 * s.meshDry / s.n, 100.0 * s.nodeDry / s.n, m, std::sqrt(std::max(0.0, s.depth2 / s.n - m * m)));
        }
        if (useReal) printf("watergap: real fp %.0f: %ld chunks, %ld tris, build %.0f ms (sampling %.0f), %ld samples with no hit\n",
                            fp, real.chunks, real.tris, real.buildMs, real.sampleMs, noHit);
        fflush(stdout);
    }
}

// Water standing over ground with an open edge: a wet point over 1 m deep beside a dry one whose ground is over 1 m under it.
void Edges(const PlanetField& f, const DevRiver* dev, const DevRiver::View& v, Vector3 (*dirOf)(float, float)) {
    const RiverNetwork* net = f.rivers();
    const Vector3 c = dirOf(v.atLat, v.atLon), e = Vector3Normalize(Vector3CrossProduct(c, Vector3{ 0, 1, 0 })), no = Vector3CrossProduct(e, c);
    for (float fp : { 2.0f, 4.0f, 8.0f }) {
        constexpr int N = 150;
        const float step = 4.0f;
        std::vector<float> w((2 * N + 1) * (2 * N + 1)), h(w.size());
        auto idx = [&](int i, int j) { return (size_t)(j + N) * (2 * N + 1) + (i + N); };
        auto dir = [&](int i, int j) { return Vector3Normalize(c + e * (i * step / f.radius) + no * (j * step / f.radius)); };
        for (int j = -N; j <= N; ++j)
            for (int i = -N; i <= N; ++i) {
                const Vector3 d = dir(i, j);
                w[idx(i, j)] = f.waterElevationMesh(d, fp);
                h[idx(i, j)] = f.elevation(d, fp);
            }
        long wet = 0, edge = 0, by[5] = {}, air = 0, air1 = 0;
        float airWorst = 0.0f;
        float worst = 0.0f;
        for (int j = 1 - N; j < N; ++j)
            for (int i = 1 - N; i < N; ++i) {
                const float lv = w[idx(i, j)];
                if (lv == kNone || lv <= h[idx(i, j)]) continue;
                ++wet;
                { // wet samples past the channel whose ground without the coarse rule stands under the level
                    const Vector3 q = dir(i, j);
                    const RiverNetwork::Hit r2 = net->nearest(q, 60.0f);
                    if (f.waterElevation(q, fp) == kNone && r2.found) {
                        const float z = lv - f.elevation(q, fp, false);
                        air += z > 0.1f; air1 += z > 1.0f; airWorst = std::max(airWorst, z);
                    }
                }
                float open = 0.0f;
                const int at[4][2] = { { i + 1, j }, { i - 1, j }, { i, j + 1 }, { i, j - 1 } };
                for (auto& a : at) { const size_t k = idx(a[0], a[1]); if (w[k] == kNone) open = std::max(open, lv - h[k]); }
                if (open <= 1.0f) continue;
                ++edge;
                worst = std::max(worst, open);
                const Vector3 d = dir(i, j);
                float l = 0.0f, lo = 0.0f, dl = 0.0f;
                const RiverNetwork::Hit rh = net->nearest(d, 60.0f);
                int src = 4; // pond or other
                if (dev && fp < 32.0f && dev->water(d, dl)) src = 0;
                else if (net->lakeAt(d, l, lo) && lo < RiverNetwork::kLakeMargin) src = 1;
                else if (rh.found && rh.dist < rh.halfWidth * 1.05f) src = rh.slope > 0.03f ? 3 : 2;
                ++by[src];
            }
        printf("watergap: edges near %s fp %.0f: wet %ld, open edge >1 m %ld (worst %.1f m): fall channel %ld, lake %ld, river <3%% %ld, river >3%% %ld, other %ld\n",
               v.name.c_str(), fp, wet, edge, worst, by[0], by[1], by[2], by[3], by[4]);
        printf("watergap: air near %s fp %.0f: wet %ld, over old ground under the level %ld, over 1 m %ld (worst %.1f m)\n", v.name.c_str(), fp, wet, air, air1, airWorst);
        fflush(stdout);
    }
}

void Sheets(const PlanetField& f, const DevRiver& dev, Vector3 o, Vector3 e, Vector3 n) {
    for (size_t k = 0; k < dev.falls.size(); ++k) {
        const DevRiver::Fall& fl = dev.falls[k];
        printf("watergap: fall %zu top %.1f foot %.1f lip u %.1f..%.1f face %.1f m, sheets %zu\n", k, fl.top, fl.foot, fl.uMin, fl.uMax, fl.faceLen, dev.sheets.size());
        for (float uf : { 0.25f, 0.5f, 0.75f }) {
            const float u = fl.uMin + (fl.uMax - fl.uMin) * uf;
            // s of the lip at this u (the lip points, linear between them)
            size_t i = 1;
            while (i + 1 < fl.lip.size() && fl.lip[i].u < u) ++i;
            const auto& a = fl.lip[i - 1];
            const auto& b = fl.lip[i];
            const float t = std::clamp((u - a.u) / std::max(0.01f, b.u - a.u), 0.0f, 1.0f), sLip = a.s + (b.s - a.s) * t;
            printf("watergap: profile u %.1f (crest %.2f): d/ground/water:", u, a.crest + (b.crest - a.crest) * t);
            for (float d = -4.0f; d <= fl.faceLen + 6.0f; d += 1.0f) {
                const Vector3 p = Vector3Normalize(fl.centre + (fl.right * u + fl.down * (sLip + d)) * (1.0f / f.radius));
                const float w = f.waterElevation(p, 1.0f);
                printf(" %.0f/%.1f/%.1f", d, f.elevation(p, 0.5f), w == kNone ? -1.0f : w);
            }
            printf("\n");
        }
    }
    for (size_t k = 0; k < dev.sheets.size(); ++k) {
        const DevRiver::Sheet& sh = dev.sheets[k];
        for (float fp : { 0.5f, 1.0f, 2.0f, 4.0f }) {
            Mesh mesh{ f, fp, o, e, n, {} };
            WaterSurface::Reader drawn(f, fp);
            long vis = 0, inGround = 0, meshed = 0, underWater = 0;
            double clear = 0.0, alpha = 0.0;
            for (const DevRiver::SheetVertex& v : sh.verts) {
                if (v.alpha <= 0.0f) continue;
                const Vector3 p = { (float)v.pos.x, (float)v.pos.y, (float)v.pos.z };
                const Vector3 d = Vector3Normalize(p);
                const float z = Vector3Length(p) - f.radius, h = f.elevation(d, fp);
                ++vis;
                inGround += z < h;
                meshed += z < mesh.ground(d);
                underWater += z < drawn.drawLevel(d);
                clear += z - h;
                alpha += v.alpha;
            }
            // The meshed field itself (crags, rocks, stones on top of the height map): vertices in solid, and how far
            // downstream one has to go to leave it.
            long tried = 0, solid = 0;
            double out = 0.0;
            float worst = 0.0f;
            for (size_t i = 0; i < sh.verts.size(); i += 7) {
                const DevRiver::SheetVertex& v = sh.verts[i];
                if (v.alpha <= 0.0f) continue;
                const Vector3 p = { (float)v.pos.x, (float)v.pos.y, (float)v.pos.z };
                float t = 0.0f;
                while (t < 12.0f && f.density(p + sh.down * t, nullptr, fp) >= ISO_LEVEL) t += 0.25f;
                ++tried;
                if (t > 0.0f) { ++solid; out += t; worst = std::max(worst, t); }
            }
            printf("watergap: sheet %zu fp %.1f: in the meshed field %.0f%% of the vertices, mean %.1f m and worst %.1f m downstream to air\n",
                   k, fp, tried ? 100.0 * solid / tried : 0.0, solid ? out / solid : 0.0, worst);
            printf("watergap: sheet %zu fp %.1f: %zu verts, %ld with alpha, mean alpha %.2f | under the ground %.0f%% (meshed %.0f%%), under drawn water %.0f%%, mean clearance %.2f m\n",
                   k, fp, sh.verts.size(), vis, vis ? alpha / vis : 0.0, vis ? 100.0 * inGround / vis : 0.0, vis ? 100.0 * meshed / vis : 0.0,
                   vis ? 100.0 * underWater / vis : 0.0, vis ? clear / vis : 0.0);
        }
    }
}

Vector3 LatLon(float latDeg, float lonDeg) {
    const float la = latDeg * DEG2RAD, lo = lonDeg * DEG2RAD;
    return { cosf(la) * cosf(lo), sinf(la), cosf(la) * sinf(lo) };
}
} // namespace

SCENARIO("world/devriver-water") {
    s.tags = { "scratch" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_LOAD_TIMEOUT_S", "20" } };
    s.timeout = 800.0;
    s.record = false;
    s.step("measure", 800.0, [](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        const RiverNetwork* net = f.rivers();
        const char* path = std::getenv("RAYLIBGAME_WATERGAP_PATCH");
        if (!c.check("a river network and a patch", net && path)) return true;
        std::unique_ptr<DevRiver> file = DevRiver::Load(path, f.radius);
        if (!c.check("the patch loads", file != nullptr)) return true;
        const DevRiver* dev = f.devRiver();
        std::vector<Seg> segs;
        if (dev) {
            for (const DevRiver::Link& l : dev->links) segs.push_back({ l.a, l.b, l.la, l.lb, l.wa, l.wb });
        } else {
            const std::unordered_set<int> ids(file->drop.begin(), file->drop.end());
            int i = 0;
            net->forEachLink([&](const RiverNetwork::Link& l) {
                if (ids.count(i++) && !l.inLake) segs.push_back({ Vector3Normalize(l.a), Vector3Normalize(l.b), l.la, l.lb, 0.5f * l.wa, 0.5f * l.wb });
            });
        }
        const Vector3 o = Vector3Normalize(segs.front().a), e = Vector3Normalize(Vector3CrossProduct(o, Vector3{ 0, 1, 0 })), n = Vector3CrossProduct(e, o);
        double len = 0.0, half = 0.0;
        for (const Seg& g : segs) { len += Vector3Distance(g.a, g.b) * f.radius; half += 0.5 * (g.ha + g.hb); }
        printf("watergap: %s, radius %.0f, %zu links, %.0f m, mean half width %.2f\n", dev ? "PATCH" : "TODAY", f.radius, segs.size(), len, half / segs.size());
        // The high camera's distance to the reach's samples picks the detail level it sees (split within 2.5 node sizes).
        for (const DevRiver::View& v : file->views)
            printf("watergap: view %s: %.0f m to its subject\n", v.name.c_str(),
                   Vector3Distance(LatLon(v.eyeLat, v.eyeLon) * (f.radius + v.eyeAlt), LatLon(v.atLat, v.atLon) * (f.radius + v.atAlt)));
        if (std::getenv("RAYLIBGAME_WATERGAP_SHEETS")) { if (dev) Sheets(f, *dev, o, e, n); fflush(stdout); return true; }
        Gaps(f, segs, o, e, n);
        if (std::getenv("RAYLIBGAME_WATERGAP_GAPSONLY")) return true;
        if (std::getenv("RAYLIBGAME_WATERGAP_AIRONLY")) { for (const DevRiver::View& v : file->views) if (v.name == "eye-twothirds") Edges(f, dev, v, LatLon); return true; }
        for (const DevRiver::View& v : file->views)
            if (v.name == "eye-fall-step1" || v.name == "eye-twothirds" || v.name == "eye-fall") Edges(f, dev, v, LatLon);
        if (dev) Sheets(f, *dev, o, e, n);
        fflush(stdout);
        return true;
    });
}
