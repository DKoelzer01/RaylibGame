// diag (#5854, task 2065), not for merge: world/s0-handover's sea visit without the buckets; every column that visit counts
// as "wet generated, dry in the window" goes into exactly one cause bucket, with its depths and distance from the shore.
#include "scenario.h"
#include "rivers.h"
#include "s0terrain.h"
#include "s0world.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace {

Vector3 gWet{}, gEye{}, gUp{};
double gIn = -1.0;

float GeneratedSurface(const PlanetField& f, Vector3 d) {
    float surface = f.seaLevelRadius();
    if (f.inlandWaterNear(d, 0.0f)) {
        const float w = f.waterElevation(d);
        if (w != PlanetField::kNoWater) surface = std::max(surface, f.seaLevelRadius() + w);
    }
    return surface > f.radius + f.elevation(d) ? surface : 0.0f;
}

bool FindSea(ScenarioCtx& c) {
    const PlanetField& f = *c.field;
    const float R = f.radius;
    const Vector3 home = c.spawnDirLocal();
    const Vector3 ax = Vector3Normalize(Vector3CrossProduct(home, { 0, 1, 0 })), ay = Vector3CrossProduct(ax, home);
    for (float r = 800.0f; r < 6000.0f; r += 10.0f)
        for (int k = 0; k < 64; ++k) {
            const float a = 2.0f * PI * k / 64.0f;
            const Vector3 out = Vector3Add(Vector3Scale(ax, cosf(a)), Vector3Scale(ay, sinf(a)));
            const Vector3 d = Vector3Normalize(Vector3Add(home, Vector3Scale(out, r / R)));
            const float surface = GeneratedSurface(f, d), bed = R + f.elevation(d);
            if (surface <= 0.0f || surface - bed < 1.0f) continue;
            if (!(f.waterSourceAt(d).kind == 0 && f.elevation(d) < -1.0f)) continue;
            gWet = Vector3Scale(d, std::max(surface - 0.3f, bed + 0.2f));
            gUp = d;
            Vector3 bank = d;
            for (float back = 2.0f; back < 200.0f; back += 2.0f) {
                bank = Vector3Normalize(Vector3Add(home, Vector3Scale(out, (r - back) / R)));
                if (GeneratedSurface(f, bank) <= 0.0f) break;
            }
            gEye = Vector3Scale(bank, R + f.elevation(bank) + 1.7f);
            return true;
        }
    return false;
}

const char* kName[] = {
    "a: window holds water, 2 cm or less (counted as dry)",
    "b: meshed ground at or above the water (analytic height is below)",
    "c: bed snap rounds under 12.5 cm to none",
    "d: source gives no depth, 12.5 cm or more (claimed by a river/lake/pond)",
    "e: source gives no depth, 12.5 cm or more (no claim)",
    "f: source has water, the window holds none",
};
constexpr int kBuckets = 6;

void Depths(ScenarioCtx& c, const std::string& tag, std::vector<float> m) {
    if (m.empty()) return;
    std::sort(m.begin(), m.end());
    const float edges[] = { 0.0f, 0.02f, 0.05f, 0.125f, 0.25f, 0.5f, 1e9f };
    int n[7] = {};
    for (float x : m) { int b = 0; while (x > edges[b] && b < 6) ++b; ++n[b]; }
    char s[400];
    snprintf(s, sizeof s, "%s: n=%zu <=0:%d 0-2cm:%d 2-5:%d 5-12.5:%d 12.5-25:%d 25-50:%d >50:%d | min %.1f med %.1f p95 %.1f max %.1f cm",
             tag.c_str(), m.size(), n[0], n[1], n[2], n[3], n[4], n[5], n[6], 100 * m.front(), 100 * m[m.size() / 2],
             100 * m[m.size() * 95 / 100], 100 * m.back());
    c.note(s);
}

void Count(ScenarioCtx& c, const std::string& when, bool map) {
    const s0world::View v = s0world::Active()->view();
    const s0sites::Site* site = s0world::Active()->site();
    const PlanetField& f = *c.field;
    const int W = v.window;
    const float R = f.radius;
    s0terrain::Rect r;
    r.frame.up = v.anchor.up; r.frame.east = v.anchor.east; r.frame.north = v.anchor.north;
    r.i0 = v.originX - v.regionNx / 2; r.j0 = v.originY - v.regionNy / 2;
    r.nx = r.ny = W;
    r.floorM = std::round(v.floorRadius - v.anchor.radius);
    r.nz = v.layers;
    s0terrain::Table t;
    std::string why;
    if (!c.check(when + ": the window's ground samples", s0terrain::SampleGround(f, nullptr, r, t, &why), why)) return;
    c.note(when + ": floor " + std::to_string(r.floorM) + " m (unrounded " + std::to_string(v.floorRadius - v.anchor.radius) +
           "), window " + std::to_string(W) + ", site " + (site ? "read" : "busy"));
    const double seaUm = -(double)r.floorM * 1e6;
    std::vector<char> gen((size_t)W * W, 0), win((size_t)W * W, 0), bucket((size_t)W * W, -1);
    std::vector<float> analytic((size_t)W * W, 0), meshed((size_t)W * W, 0);
    std::vector<int64_t> um((size_t)W * W, -1);
    int snapMismatch = 0, flowCols = 0;
    for (int j = 0; j < W; ++j)
        for (int i = 0; i < W; ++i) {
            const size_t q = (size_t)j * W + i;
            if (!(*v.loaded)[q]) continue;
            const s0snap::Column& col = v.now->col[q];
            win[q] = col.depthM > 0.02f || (*v.counted)[q] > 0;
            const Vector3 p = Vector3Add(Vector3Scale(v.anchor.up, v.anchor.radius),
                                         Vector3Add(Vector3Scale(v.anchor.east, (float)(v.originX + i) + 0.5f - 0.5f * v.regionNx),
                                                    Vector3Scale(v.anchor.north, (float)(v.originY + j) + 0.5f - 0.5f * v.regionNy)));
            const Vector3 d = Vector3Normalize(p);
            const float surface = GeneratedSurface(f, d);
            gen[q] = surface > 0.0f;
            analytic[q] = surface > 0.0f ? surface - (R + f.elevation(d)) : 0.0f;
            if (site) um[q] = site->waterUm(v.originX + i, v.originY + j);
            flowCols += t.river[q].widthM > 0.0f;
        }
    // The meshed ground before the snap: s0terrain::Fill's own bisection of the density top.
    {
        const RiverNetwork::NaturalScope natural;
        for (int j = 0; j < W; ++j)
            for (int i = 0; i < W; ++i) {
                const size_t q = (size_t)j * W + i;
                if (!(*v.loaded)[q]) continue;
                const Vector3 d = t.columnDir(i, j, R);
                const float elev = f.elevation(d, 0.0f);
                PlanetField::Column3D c3 = f.terrain3DColumn(d, elev);
                c3.river = f.riverChannel(d);
                auto ground = [&](float alt) { return f.densityNoCaves(Vector3Scale(d, R + alt), R + alt, elev, &c3) >= ISO_LEVEL; };
                const bool band = c3.mask > 0.0f;
                const float step = band ? 1.5f : 0.5f;
                float hi = elev + (band ? 48.0f : 3.0f), lo = hi;
                while (lo > elev - 32.0f && !ground(lo)) { hi = lo; lo -= step; }
                for (int k = 0; k < 8; ++k) { const float m = 0.5f * (lo + hi); (ground(m) ? lo : hi) = m; }
                const int64_t raw = std::llround((double)(lo - r.floorM) * 1e6);
                snapMismatch += gen[q] && !win[q] && swe::SnapBedUm(raw, 1000000) != t.bedUm[q];
                meshed[q] = (float)((seaUm - (double)raw) * 1e-6);
            }
    }
    // metres (4-neighbour steps) from the generated shore: the nearest column the generated water has dry
    std::vector<int> dist((size_t)W * W, -1), queue;
    for (size_t q = 0; q < gen.size(); ++q)
        if ((*v.loaded)[q] && !gen[q]) { dist[q] = 0; queue.push_back((int)q); }
    for (size_t h = 0; h < queue.size(); ++h) {
        const int q = queue[h], i = q % W, j = q / W;
        const int nb[4] = { i > 0 ? q - 1 : -1, i < W - 1 ? q + 1 : -1, j > 0 ? q - W : -1, j < W - 1 ? q + W : -1 };
        for (int n : nb)
            if (n >= 0 && dist[n] < 0) { dist[n] = dist[q] + 1; queue.push_back(n); }
    }
    int lost = 0, gained = 0, both = 0, walled = 0, claimed[4] = {};
    std::vector<float> an[kBuckets], me[kBuckets], ds[kBuckets], el[kBuckets];
    for (int j = 1; j < W - 1; ++j)
        for (int i = 1; i < W - 1; ++i) {
            const size_t q = (size_t)j * W + i;
            if (!(*v.loaded)[q]) { ++walled; continue; }
            gained += !gen[q] && win[q];
            both += gen[q] && win[q];
            if (!(gen[q] && !win[q])) continue;
            ++lost;
            const int32_t src = t.lakeUm[q] + t.riverUm[q];
            const PlanetField::WaterSource ws = f.waterSourceAt(t.columnDir(i, j, R));
            const bool held = um[q] > 0 || v.now->col[q].depthM > 0.0f;
            int b;
            if (held) b = 0;
            else if (src > 0) b = 5;
            else if (meshed[q] <= 0.0f) b = 1;
            else if (meshed[q] < 0.125f) b = 2;
            else b = ws.kind && ws.level >= 0.0f ? 3 : 4;
            if (b == 3) ++claimed[ws.kind & 3];
            bucket[q] = (char)b;
            an[b].push_back(analytic[q]);
            me[b].push_back(meshed[q]);
            ds[b].push_back((float)dist[q]);
            el[b].push_back((float)(dist[q] < 0 ? -1 : 0));
        }
    c.note(when + ": wet in both " + std::to_string(both) + ", generated wet and window dry " + std::to_string(lost) +
           ", window wet only " + std::to_string(gained) + ", not loaded " + std::to_string(walled) + ", river-fact columns " +
           std::to_string(flowCols) + ", snap self-check mismatches " + std::to_string(snapMismatch) + ", d by kind 1/2/3 " +
           std::to_string(claimed[1]) + "/" + std::to_string(claimed[2]) + "/" + std::to_string(claimed[3]));
    for (int b = 0; b < kBuckets; ++b) {
        c.note(when + ": bucket " + kName[b] + ": " + std::to_string(an[b].size()));
        Depths(c, when + ":   analytic depth (no-window answer)", an[b]);
        Depths(c, when + ":   depth over meshed ground", me[b]);
        if (ds[b].empty()) continue;
        std::sort(ds[b].begin(), ds[b].end());
        c.note(when + ":   metres from generated shore: med " + std::to_string((int)ds[b][ds[b].size() / 2]) + " p95 " +
               std::to_string((int)ds[b][ds[b].size() * 95 / 100]) + " max " + std::to_string((int)ds[b].back()) + " within 2 m " +
               std::to_string(std::count_if(ds[b].begin(), ds[b].end(), [](float x) { return x <= 2.0f; })));
    }
    {
        std::vector<float> gSrc, gRun, gSrcWin, gRunWin, cWin, bWin, off;
        for (int j = 1; j < W - 1; ++j)
            for (int i = 1; i < W - 1; ++i) {
                const size_t q = (size_t)j * W + i;
                if (!(*v.loaded)[q]) continue;
                const s0snap::Column& col = v.now->col[q];
                const int32_t src = t.lakeUm[q] + t.riverUm[q];
                if (col.depthM > 0.0f) off.push_back(std::fabs(v.floorRadius + col.surfM - R));
                if (!gen[q] && win[q]) {
                    (src > 0 ? gSrc : gRun).push_back(meshed[q]);
                    (src > 0 ? gSrcWin : gRunWin).push_back(col.depthM);
                }
                if (gen[q] && !win[q] && meshed[q] > 0.0f && meshed[q] < 0.125f) cWin.push_back(col.depthM);
                if (gen[q] && !win[q] && meshed[q] <= 0.0f) bWin.push_back(col.depthM);
            }
        Depths(c, when + ": window-wet-only, source has water, depth over meshed ground", gSrc);
        Depths(c, when + ":   their window depth", gSrcWin);
        Depths(c, when + ": window-wet-only, source dry (water ran there), depth over meshed ground", gRun);
        Depths(c, when + ":   their window depth", gRunWin);
        Depths(c, when + ": snap-band columns (lost, meshed 0-12.5 cm), window depth", cWin);
        Depths(c, when + ": ground-above-sea columns (lost), window depth", bWin);
        Depths(c, when + ": |window surface - sea level| over all columns with water", off);
    }
    if (!map) return;
    for (int j = W - 1; j >= 0; --j) {
        std::string line = "MAP ";
        for (int i = 0; i < W; ++i) {
            const size_t q = (size_t)j * W + i;
            line += !(*v.loaded)[q] ? '#' : bucket[q] >= 0 ? (char)('a' + bucket[q]) : gen[q] && win[q] ? '~' : win[q] ? '+' : '.';
        }
        printf("%s\n", line.c_str());
    }
    printf("MAPEYE %d %d\n", (int)std::lround(Vector3DotProduct(gEye, v.anchor.east) * v.anchor.radius / Vector3DotProduct(gEye, v.anchor.up) + 0.5f * v.regionNx) - v.originX,
           (int)std::lround(Vector3DotProduct(gEye, v.anchor.north) * v.anchor.radius / Vector3DotProduct(gEye, v.anchor.up) + 0.5f * v.regionNy) - v.originY);
}

} // namespace

SCENARIO("world/s0-drysea-diag") {
    s.tags = { "local" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_WATER_S0_ONLY", "1" } };
    s.args = { "--day" };
    s.timeout = 800.0;
    s.record = false;
    s.step("an idle world", 120.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); gIn = -1.0; return c.T > 1.0 && WorldIdle(); });
    s.step("teleport", 30.0, [](ScenarioCtx& c) {
        if (!c.check("sea found", FindSea(c))) return true;
        c.camera(gEye, gWet, gUp);
        return true;
    });
    s.step("the window is in", 600.0, [](ScenarioCtx& c) {
        c.camera(gEye, gWet, gUp);
        c.waitingForWall("the S0 window round the player");
        if (s0world::NoWindow(*c.body, gWet) || !s0world::Active()->view().now || !s0world::Active()->site()) return false;
        c.note("seed " + std::to_string(c.field->terrainSeed()));
        Count(c, "at window in", true);
        return true;
    });
    s.step("still at the swap", 30.0, [](ScenarioCtx& c) {
        c.camera(gEye, gWet, gUp);
        if (c.t < 0.5) return false;
        c.shot("1_beach_at_swap", 100.0);
        return true;
    });
    s.step("30 s later", 120.0, [](ScenarioCtx& c) {
        c.camera(gEye, gWet, gUp);
        c.waitingForWall("30 s of water");
        if (c.t < 30.0 || !s0world::Active()->site()) return false;
        Count(c, "30 s later", false);
        c.shot("2_beach_30s", 100.0);
        return true;
    });
}
