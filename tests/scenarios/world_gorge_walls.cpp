// world/gorge-walls (#2516 step 3 slice 1; from wip/gorge-query): cross-sections of the valley walls, over every waterfall and a
// sample of the river links: rim width, width/river, wall heights, face angles (also by the rock at the face), ledges, talus
// share, rim irregularity, and a hash of the centre lines' ground and water (to compare switch off/on). Measuring only.
#include "scenario.h"
#include "rivers.h"
#include "voxel.h"
#include "strata.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <thread>
#include <vector>

namespace {
constexpr int kRocks = (int)RockType::Count;
// Histograms of face angle (1 degree bins) by rock.
struct Faces { long n[kRocks][91] = {}; };
struct Side { bool wall = false, open = false; float rimX = 0, h = 0, ang = 0, talus = 0; int ledges = 0; std::vector<float> face; };
struct Sec { Side s[2]; };
struct Row { float width = 0, ratio = 0, hL = 0, hR = 0, mean = 0, p90 = 0, talus = 0, ledges = 0, irr = -1; int walled = 0, opens = 0, stations = 0; bool ok = false; };

float Pct(std::vector<float>& v, float q) { if (v.empty()) return 0.0f; std::sort(v.begin(), v.end()); return v[std::min(v.size() - 1, (size_t)(q * v.size()))]; }

// A cross-section at d, across `side`: from the lowest ground within 10 m, out 1 m at a time. The toe is the first ground 1 m
// over the water; the rim the first point from there that rises under 3 m in the next 15 m (gorge-query's rule).
Sec Section(const PlanetField& f, Vector3 d, Vector3 side, float wl, Faces& faces) {
    const float R = f.radius, scl = f.strataHeightScale();
    auto dirAt = [&](float x) { return Vector3Normalize(Vector3Add(d, Vector3Scale(side, x / R))); };
    auto at = [&](float x) { return f.elevation(dirAt(x), 0.0f); };
    float c = 0, low = 1e30f;
    for (float x = -10; x <= 10; x += 1) { const float h = at(x); if (h < low) { low = h; c = x; } }
    Sec out;
    for (int k = 0; k < 2; ++k) {
        const float sg = k ? 1.0f : -1.0f;
        float g[640];
        int n = 0;
        auto G = [&](int i) { while (n <= i) { g[n] = at(c + sg * n); ++n; } return g[i]; };
        Side& s = out.s[k];
        int toe = -1;
        for (int i = 0; i <= 80 && toe < 0; ++i) if (G(i) > wl + 1.0f) toe = i;
        if (toe < 0) { s.open = true; continue; }
        int rim = -1;
        for (int i = toe + 1; i <= 600 && rim < 0; ++i) if (G(i + 15) - G(i) < 3.0f) rim = i;
        if (rim < 0) { rim = 600; s.open = true; }
        for (int i = rim, end = rim + 6; i <= end; ++i) if (G(i) > G(rim) + 0.5f) rim = i;
        s.rimX = sg * rim + c;
        s.h = G(rim) - wl;
        s.wall = s.h > 3.0f;
        if (!s.wall) continue;
        s.ang = atanf((G(rim) - G(toe)) / std::max(1.0f, (float)(rim - toe))) * RAD2DEG;
        const StrataColumn col = f.strataColumn(dirAt(c + sg * toe));
        float climbed = 0, talus = 0;
        int flat = 0;
        for (int i = toe; i < rim; ++i) {
            const float rise = G(i + 1) - G(i), a = atanf(rise) * RAD2DEG;
            if (a >= 20.0f) {
                s.face.push_back(a);
                const int r = (int)Strata_RockAt(col, 0.5f * (G(i) + G(i + 1)) / scl, f.terrainSeed());
                ++faces.n[r][std::min(90, (int)a)];
            }
            if (rise > 0) { climbed += rise; if (a >= 30.0f && a <= 40.0f) talus += rise; }
            // A ledge: 2 m or more under 10 degrees, 3 m or more up the wall with 3 m or more still above.
            if (fabsf(a) < 10.0f && G(i) - G(toe) >= 3.0f && G(rim) - G(i) >= 3.0f) { if (++flat == 2) ++s.ledges; } else flat = 0;
        }
        s.talus = climbed > 0 ? talus / climbed : 0;
    }
    return out;
}

// Stations every 4 m: the first six give widths, heights, angles; with 20, the rim's irregularity (rms off a 20 m mean).
template <class At> Row Measure(const PlanetField& field, const At& station, float river, int stations, Faces& faces) {
    Row g;
    std::vector<float> w, h[2], face, ang, rim[2];
    float talus = 0, ledges = 0;
    int walls = 0;
    for (int i = 1; i <= stations; ++i) {
        Vector3 d, side; float wl;
        station(4.0f * i, d, side, wl);
        const Sec sec = Section(field, d, side, wl, faces);
        for (int k = 0; k < 2; ++k) rim[k].push_back(fabsf(sec.s[k].rimX));
        if (i > 6) continue;
        ++g.stations;
        if (sec.s[0].wall && sec.s[1].wall) { ++g.walled; w.push_back(fabsf(sec.s[1].rimX - sec.s[0].rimX)); }
        for (const Side& s : sec.s) g.opens += s.open;
        for (int k = 0; k < 2; ++k) {
            const Side& s = sec.s[k];
            h[k].push_back(s.wall ? s.h : 0.0f);
            if (!s.wall) continue;
            ++walls; talus += s.talus; ledges += s.ledges; ang.push_back(s.ang);
            face.insert(face.end(), s.face.begin(), s.face.end());
        }
    }
    g.width = Pct(w, 0.5f); g.ratio = g.width / std::max(0.1f, river); g.hL = Pct(h[0], 0.5f); g.hR = Pct(h[1], 0.5f);
    float sum = 0; for (float a : face) sum += a;
    g.mean = face.empty() ? 0 : sum / face.size(); g.p90 = Pct(face, 0.9f);
    g.talus = walls ? talus / walls : 0; g.ledges = walls ? ledges / walls : 0;
    if (stations >= 20) {
        float sq = 0; int n = 0;
        for (int k = 0; k < 2; ++k)
            for (int i = 0; i < (int)rim[k].size(); ++i) {
                float m = 0; int c = 0;
                for (int j = std::max(0, i - 2); j <= std::min((int)rim[k].size() - 1, i + 2); ++j) { m += rim[k][j]; ++c; }
                const float r = rim[k][i] - m / c; sq += r * r; ++n;
            }
        g.irr = sqrtf(sq / std::max(1, n));
    }
    g.ok = true;
    return g;
}

void Print(const char* tag, int i, float lat, float lon, float river, float drop, const Row& g) {
    printf("%s,%d,%.5f,%.5f,%.1f,%.1f,%.1f,%.2f,%.1f,%.1f,%.1f,%.1f,%.3f,%.2f,%.2f,%d,%d,%d\n", tag, i, lat, lon, river, drop,
           g.width, g.ratio, g.hL, g.hR, g.mean, g.p90, g.talus, g.ledges, g.irr, g.walled, g.stations, g.opens);
}

void Walls(const PlanetField& f) {
    const RiverNetwork& net = *f.rivers();
    const float R = f.radius;
    const std::vector<RiverNetwork::Fall> falls = net.waterfalls();
    std::vector<RiverNetwork::Link> links;
    net.forEachLink([&](const RiverNetwork::Link& l) { if (!l.inLake && l.wb >= 3.0f && l.lb > 1.0f) links.push_back(l); });
    const size_t step = std::max<size_t>(1, links.size() / 6000);
    const int nl = (int)((links.size() + step - 1) / step), nf = (int)falls.size();
    std::vector<Row> fr(nf), lr(nl);
    const int T = 6;
    std::vector<Faces> faces(T);
    auto fall = [&](const RiverNetwork::Fall& fl, int stations, Faces& into) {
        const Vector3 side = Vector3Normalize(Vector3CrossProduct(fl.lip, fl.down));
        return Measure(f, [&](float s, Vector3& d, Vector3& sd, float& wl) {
            d = Vector3Normalize(Vector3Add(fl.lip, Vector3Scale(fl.down, s / R)));
            sd = side;
            const RiverNetwork::Hit hit = net.nearest(d, 30.0f);
            wl = hit.found ? std::min(hit.level, fl.top - fl.drop) : fl.top - fl.drop;
        }, 2 * fl.halfWidth, stations, into);
    };
    std::vector<std::thread> pool;
    for (int t = 0; t < T; ++t) pool.emplace_back([&, t] {
        for (int i = t; i < nf; i += T) fr[i] = fall(falls[i], i % 10 == 0 ? 20 : 6, faces[t]);
        for (int i = t; i < nl; i += T) {
            const RiverNetwork::Link& l = links[i * step];
            const Vector3 m = Vector3Normalize(Vector3Add(l.a, l.b)), side = Vector3Normalize(Vector3CrossProduct(m, Vector3Subtract(l.b, l.a)));
            // One station, the link's middle.
            Faces& into = faces[t];
            lr[i] = Measure(f, [&](float, Vector3& d, Vector3& sd, float& wl) { d = m; sd = side; wl = 0.5f * (l.la + l.lb); }, l.wb, 1, into);
        }
    });
    for (auto& th : pool) th.join();
    printf("GMETA,radius %.0f,seed %u,falls %d,links %zu,link step %zu\n", R, f.terrainSeed(), nf, links.size(), step);
    printf("GHEAD,i,lat,lon,river,drop,width,ratio,hL,hR,faceMean,faceP90,talus,ledges,irr,walled,stations,opens\n");
    auto lat = [](Vector3 v) { return asinf(v.y) * RAD2DEG; };
    auto lon = [](Vector3 v) { return atan2f(v.z, v.x) * RAD2DEG; };
    for (int i = 0; i < nf; ++i) Print("FALL", i, lat(falls[i].lip), lon(falls[i].lip), 2 * falls[i].halfWidth, falls[i].drop, fr[i]);
    for (int i = 0; i < nl; ++i) { const Vector3 m = Vector3Normalize(Vector3Add(links[i * step].a, links[i * step].b)); Print("LINK", i, lat(m), lon(m), links[i * step].wb, 0, lr[i]); }
    for (int r = 0; r < kRocks; ++r) {
        printf("ROCK,%s,%d", Strata_Item((RockType)r), r);
        for (int a = 0; a <= 90; ++a) { long n = 0; for (const Faces& fc : faces) n += fc.n[r][a]; printf(",%ld", n); }
        printf("\n");
    }
    // The design's two sites (seed 42): the fall nearest each.
    const float sites[2][2] = { { -12.32605f, 7.49674f }, { 12.51559f, -1.12695f } };
    for (int k = 0; k < 2; ++k) {
        const float la = sites[k][0] * DEG2RAD, lo = sites[k][1] * DEG2RAD;
        const Vector3 want = { cosf(la) * cosf(lo), sinf(la), cosf(la) * sinf(lo) };
        const RiverNetwork::Fall* best = nullptr;
        for (const auto& x : falls) if (!best || Vector3Distance(x.lip, want) < Vector3Distance(best->lip, want)) best = &x;
        if (!best) break;
        Faces mine;
        Print("SITE", k + 1, lat(best->lip), lon(best->lip), 2 * best->halfWidth, best->drop, fall(*best, 20, mine));
        for (int r = 0; r < kRocks; ++r) {
            long n = 0, sum = 0; for (int a = 0; a <= 90; ++a) { n += mine.n[r][a]; sum += a * mine.n[r][a]; }
            if (n) printf("SITEROCK,%d,%s,%d,%ld samples,mean %.1f deg,off the site by %.0f m\n", k + 1, Strata_Item((RockType)r), r, n, (double)sum / n, Vector3Distance(best->lip, want) * R);
        }
    }
    // Centre lines' ground and water: unchanged by a walls-only switch.
    uint64_t hg = 1469598103934665603ull, hw = hg;
    long pts = 0;
    net.forEachCentrePoint(10.0f, [&](Vector3 d, float, float) {
        if (++pts % 4) return;
        hg = (hg ^ (uint64_t)(int64_t)lroundf(f.elevation(d, 0.0f) * 100.0f)) * 1099511628211ull;
        hw = (hw ^ (uint64_t)(int64_t)lroundf(f.waterElevation(d, 0.0f) * 100.0f)) * 1099511628211ull;
    });
    printf("GSAFE,centre points %ld (every 4th hashed),ground %016llx,water %016llx\n", pts, (unsigned long long)hg, (unsigned long long)hw);
}
} // namespace

SCENARIO("world/gorge-walls") {
    s.tags = { "scratch" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 1500.0;
    s.record = false;
    s.step("an idle world", 600.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); return c.T > 1.0 && WorldIdle(); });
    s.step("walls", 1500.0, [](ScenarioCtx& c) {
        if (!c.check("a river network", c.field->rivers() != nullptr)) return true;
        Walls(*c.field);
        fflush(stdout);
        return true;
    });
}
