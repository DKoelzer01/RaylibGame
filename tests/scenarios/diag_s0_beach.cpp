// diag/s0-beach (temporary, never merge): five beaches of the home planet (--seed), the window only standing: which shore
// columns dry out, where their water goes, and how far the water's edge moves. Prints lines; judges nothing.
// S0DIAG_COAST=<0..4> one beach only.
#include "scenario.h"
#include "jobsystem.h"
#include "rivers.h"
#include "s0save.h"
#include "s0sites.h"
#include "s0source.h"
#include "s0world.h"
#include "voxel.h"
#include "detmath.h"
#include "bodies.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <map>
#include <queue>
#include <memory>
#include <random>
#include <string>
#include <unordered_map>
#include <thread>
#include <tuple>
#include <vector>

namespace {

constexpr int kRegion = s0world::kPlanetRegion, kMid = kRegion / 2;

struct P { float x = 0, y = 0; }; // metres east and north of the start

struct Coast {
    const char* kind;
    Vector3 dir;        // the start, on the shore
    float deepest;      // lowest ground within 128 m
};

struct Ctx {
    const PlanetField* f;
    Planetoid* body;
    JobSystem* js;
    s0world::Anchor an;
    std::shared_ptr<s0source::Source> src;
    s0source::Region reg;
    std::map<std::pair<int, int>, std::vector<s0sites::Column>> chunks;
    std::string tag;

    Vector3 dirAt(P p) const {
        return Vector3Normalize(Vector3Add(Vector3Scale(an.up, f->radius), Vector3Add(Vector3Scale(an.east, p.x), Vector3Scale(an.north, p.y))));
    }
    float elev(P p) const { return f->elevation(dirAt(p), 0.0f); }
    Vector3 player(P p) const { return Vector3Scale(dirAt(p), f->radius + std::max(elev(p), 0.0f) + 2.0f); }
    const s0sites::Column& gen(int i, int j) {
        auto& c = chunks[{ i / s0sites::kChunk, j / s0sites::kChunk }];
        if (c.empty()) {
            c.resize((size_t)s0sites::kChunk * s0sites::kChunk);
            src->chunk(i / s0sites::kChunk, j / s0sites::kChunk, c.data());
        }
        return c[(size_t)(j % s0sites::kChunk) * s0sites::kChunk + i % s0sites::kChunk];
    }
};

void Step(Ctx& c, s0world::World& w, P p, double sim = 0.025) {
    w.Step(*c.body, c.player(p), sim);
    w.Wait();
}

void Ready(Ctx& c, s0world::World& w, P p) {
    for (int n = 0; n < 600000 && !w.view().now; ++n) {
        Step(c, w, p, 0.0);
        std::this_thread::yield();
    }
}

void Run(Ctx& c, s0world::World& w, P p, int ticks) {
    Ready(c, w, p);
    for (int n = 0; n < ticks; ++n) Step(c, w, p);
}

struct Cell { int64_t um = 0, bed = 0; };
constexpr int kN = 256, kHalf = kN / 2;
constexpr int64_t kWet = 20000; // 2 cm

struct Snap {
    int tick = 0;
    float floorM = 0;
    std::vector<Cell> c;
    s0sites::Ledger l;
    int64_t err = 0, total = 0;
};

Snap Take(Ctx&, s0world::World& w, int tick) {
    Snap s;
    const s0sites::Site* site = w.site();
    s.tick = tick;
    s.floorM = w.view().floorRadius;
    s.l = site->ledger();
    s.err = site->massErrorUm();
    s.total = site->totalUm();
    s.c.resize((size_t)kN * kN);
    for (int y = 0; y < kN; ++y)
        for (int x = 0; x < kN; ++x) site->columnWater(kMid - kHalf + x, kMid - kHalf + y, s.c[(size_t)y * kN + x].um, s.c[(size_t)y * kN + x].bed);
    return s;
}

// metres from (x, y) to the nearest wet column
float ToWet(const Snap& s, int x, int y) {
    float best = 999.0f;
    for (int r = 1; r <= 40 && (float)r < best; ++r)
        for (int dy = -r; dy <= r; ++dy)
            for (int dx = -r; dx <= r; ++dx) {
                if (std::max(std::abs(dx), std::abs(dy)) != r) continue;
                const int a = x + dx, b = y + dy;
                if (a < 0 || b < 0 || a >= kN || b >= kN || s.c[(size_t)b * kN + a].um <= kWet) continue;
                best = std::min(best, std::hypot((float)dx, (float)dy));
            }
    return best;
}

double SurfM(const Ctx& c, const Snap& s, size_t q) { return (double)(s.floorM - c.f->radius) + (s.c[q].bed + s.c[q].um) * 1e-6; }
double BedM(const Ctx& c, const Snap& s, size_t q) { return (double)(s.floorM - c.f->radius) + s.c[q].bed * 1e-6; }

void Report(Ctx& c, const Snap& a, const Snap& s, const std::vector<char>& drySet1200) {
    int dried = 0, far2 = 0, newWet = 0, bare = 0, bareFar2 = 0, wet = 0, back = 0, set = 0, below = 0;
    double lost = 0, deepest = 0, retreat = 0, bareDist = 0, sum = 0, sum0 = 0, driedSurf = -1e9, driedSurfMin = 1e9;
    // by what the source says of the dried column: generated sea, generated dry (filled by the flood), flow (river)
    int kSea = 0, kFlood = 0, kFlow = 0, kOther = 0;
    for (int y = 0; y < kN; ++y)
        for (int x = 0; x < kN; ++x) {
            const size_t q = (size_t)y * kN + x;
            const Cell &b = a.c[q], &k = s.c[q];
            sum += k.um * 1e-6;
            sum0 += b.um * 1e-6;
            wet += k.um > kWet;
            newWet += b.um <= kWet && k.um > 100000;
            if (!drySet1200.empty() && drySet1200[q]) { ++set; back += k.um > kWet; }
            if (k.um <= 5000 && BedM(c, s, q) < -0.05) {
                ++bare;
                const float d = ToWet(s, x, y);
                bareFar2 += d > 2.0f;
                bareDist = std::max(bareDist, (double)d);
            }
            if (b.um > 100000 && k.um <= kWet) {
                ++dried;
                lost += (b.um - k.um) * 1e-6;
                deepest = std::max(deepest, b.um * 1e-6);
                const float d = ToWet(s, x, y);
                far2 += d > 2.0f;
                retreat = std::max(retreat, (double)d);
                below += BedM(c, s, q) < -0.05;
                driedSurf = std::max(driedSurf, SurfM(c, a, q));
                driedSurfMin = std::min(driedSurfMin, SurfM(c, a, q));
                const s0sites::Column& g = c.gen(kMid - kHalf + x, kMid - kHalf + y);
                if (g.flow != s0sites::Flow::None) ++kFlow;
                else if (g.depthUm > 0 && std::fabs(s.floorM - c.f->radius + (g.bedUm + g.depthUm) * 1e-6) < 0.02) ++kSea;
                else if (g.depthUm == 0) ++kFlood;
                else ++kOther;
            }
        }
    const s0sites::Ledger &l = s.l, &m = a.l;
    printf("T %s t=%d: err %lld um; window total %+.1f m3 (gen %+.1f seaSunk %+.1f sunk %+.1f left %+.1f src %+.1f evap %+.1f edits %+.1f); "
           "box water %+.1f m3, wet cols %d (start %+d)\n",
           c.tag.c_str(), s.tick, (long long)s.err, (s.total - a.total) * 1e-6, (l.generated - m.generated) * 1e-6, (l.seaSunk - m.seaSunk) * 1e-6,
           (l.sunk - m.sunk) * 1e-6, (l.leftEdges - m.leftEdges) * 1e-6, (l.sourced - m.sourced) * 1e-6, (l.evaporated - m.evaporated) * 1e-6,
           (l.edits - m.edits) * 1e-6, sum - sum0, wet, wet - [&] { int n = 0; for (const Cell& k : a.c) n += k.um > kWet; return n; }());
    printf("D %s t=%d: dried %d (%.1f m3, max depth %.3f m; ground under sea %d; start surf [%.3f, %.3f]; src: sea %d flood %d river %d other %d), "
           "edge retreat max %.1f m, >2 m %d; newly wet %d; bare under sea %d, >2 m from water %d, max %.1f m; of t1200 dried %d wet again %d\n",
           c.tag.c_str(), s.tick, dried, lost, deepest, below, dried ? driedSurfMin : 0.0, dried ? driedSurf : 0.0, kSea, kFlood, kFlow, kOther,
           retreat, far2, newWet, bare, bareFar2, bareDist, set, back);
    fflush(stdout);
}

// Probe only (S0DIAG_LAKESILL): the bodies of generated lake water in the window, and the crest between each and the edge.
void LakeSill(Ctx& c, const Snap& s) {
    const double base = (double)(s.floorM - c.f->radius);
    std::vector<char> lake((size_t)kN * kN, 0), done((size_t)kN * kN, 0);
    for (int y = 0; y < kN; ++y)
        for (int x = 0; x < kN; ++x) {
            const size_t q = (size_t)y * kN + x;
            float level = 0.0f, outside = 0.0f;
            lake[q] = c.gen(kMid - kHalf + x, kMid - kHalf + y).flow == s0sites::Flow::None && s.c[q].um > kWet &&
                      c.f->rivers()->lakeAt(c.dirAt({ (float)(x - kHalf), (float)(y - kHalf) }), level, outside) && outside < RiverNetwork::kLakeMargin;
        }
    const auto bed = [&](size_t q) { return base + s.c[q].bed * 1e-6; };
    const auto nbs = [](int k) { const int x = k % kN, y = k / kN; return std::array<int, 4>{ x > 0 ? k - 1 : -1, x < kN - 1 ? k + 1 : -1, y > 0 ? k - kN : -1, y < kN - 1 ? k + kN : -1 }; };
    const auto onEdge = [](int k) { const int x = k % kN, y = k / kN; return x == 0 || y == 0 || x == kN - 1 || y == kN - 1; };
    for (size_t q0 = 0; q0 < lake.size(); ++q0) {
        if (!lake[q0] || done[q0]) continue;
        std::vector<int> body{ (int)q0 };
        done[q0] = 1;
        bool edge = false;
        double sx = 0.0, sy = 0.0, lo = 1e9;
        for (size_t n = 0; n < body.size(); ++n) {
            const int k = body[n];
            edge |= onEdge(k);
            sx += k % kN; sy += k / kN; lo = std::min(lo, bed((size_t)k));
            for (const int m : nbs(k))
                if (m >= 0 && lake[(size_t)m] && !done[(size_t)m]) { done[(size_t)m] = 1; body.push_back(m); }
        }
        if (body.size() < 20) continue;
        // the lowest level at which this body reaches the window's edge
        std::vector<double> at(lake.size(), 1e9);
        std::vector<int> from(lake.size(), -1);
        std::priority_queue<std::pair<double, int>, std::vector<std::pair<double, int>>, std::greater<>> next;
        for (const int k : body) { at[(size_t)k] = bed((size_t)k); next.push({ at[(size_t)k], k }); }
        int end = -1;
        while (!next.empty() && end < 0) {
            const auto [h, k] = next.top();
            next.pop();
            if (onEdge(k)) { end = k; break; }
            for (const int m : nbs(k))
                if (m >= 0 && std::max(h, bed((size_t)m)) < at[(size_t)m]) { at[(size_t)m] = std::max(h, bed((size_t)m)); from[(size_t)m] = k; next.push({ at[(size_t)m], m }); }
        }
        int top = end;
        for (int a = end; a >= 0; a = from[(size_t)a])
            if (bed((size_t)a) > bed((size_t)top)) top = a;
        printf("LP body: %zu cols, centre %.0f,%.0f, lowest bed %.4f, touches edge %d, crest to edge %.4f m at %d,%d\n", body.size(), sx / body.size(), sy / body.size(),
               lo, (int)edge, end >= 0 ? at[(size_t)end] : 0.0, top % kN, top / kN);
    }
    fflush(stdout);
}

// Probe only (S0DIAG_LAKEEDGE): where the lake's level comes from. Store outside the window, the edge pairs, the sills.
void LakeEdge(Ctx& c, s0world::World& w, const Snap& s) {
    const s0sites::Site* site = w.site();
    constexpr int M = 320, L = kN + 2 * M; // columns round the window
    const double base = (double)(s.floorM - c.f->radius);
    std::vector<double> bed((size_t)L * L, 0.0), um((size_t)L * L, 0.0), gen((size_t)L * L, 0.0);
    std::vector<char> seen((size_t)L * L, 0), lake((size_t)L * L, 0), flow((size_t)L * L, 0);
    for (int y = 0; y < L; ++y)
        for (int x = 0; x < L; ++x) {
            const size_t q = (size_t)y * L + x;
            const int i = kMid - kHalf - M + x, j = kMid - kHalf - M + y;
            int64_t u = 0, b = 0;
            seen[q] = site->columnWater(i, j, u, b);
            const s0sites::Column& g = c.gen(i, j);
            bed[q] = base + b * 1e-6;
            um[q] = u * 1e-6;
            gen[q] = g.depthUm > 0 ? std::max(0.0, (double)(g.bedUm + g.depthUm - b) * 1e-6) : 0.0;
            flow[q] = g.flow != s0sites::Flow::None;
            float level = 0.0f, outside = 0.0f;
            lake[q] = !flow[q] && g.depthUm > kWet &&
                      c.f->rivers()->lakeAt(c.dirAt({ (float)(x - M - kHalf), (float)(y - M - kHalf) }), level, outside) && outside < RiverNetwork::kLakeMargin;
        }
    const auto inWin = [&](int x, int y) { return x >= M && y >= M && x < M + kN && y < M + kN; };
    // the store outside: what the edge's exchange has visited
    int vis = 0, visLake = 0, x0 = L, x1 = -1, y0 = L, y1 = -1;
    double excess = 0.0, excessLake = 0.0, sum = 0.0, lo = 1e9, hi = -1e9;
    for (int y = 0; y < L; ++y)
        for (int x = 0; x < L; ++x) {
            const size_t q = (size_t)y * L + x;
            if (!seen[q] || inWin(x, y)) continue;
            ++vis;
            excess += um[q] - gen[q];
            x0 = std::min(x0, x - M); x1 = std::max(x1, x - M); y0 = std::min(y0, y - M); y1 = std::max(y1, y - M);
            if (!lake[q] || um[q] <= 0.02) continue;
            ++visLake;
            excessLake += um[q] - gen[q];
            const double v = bed[q] + um[q];
            sum += v; lo = std::min(lo, v); hi = std::max(hi, v);
        }
    double inExcess = 0.0;
    int inLake = 0, outLake = 0;
    for (size_t q = 0; q < lake.size(); ++q) {
        const int x = (int)(q % L), y = (int)(q / L);
        if (inWin(x, y)) { inLake += lake[q]; if (lake[q]) inExcess += um[q] - gen[q]; }
        else outLake += lake[q];
    }
    printf("LP t=%d store: visited outside %d (lake wet %d), x %d..%d y %d..%d (window 0..255); over generated %.1f m3 (lake cols %.1f); their surface mean %.4f min %.4f max %.4f; "
           "lake cols in window %d over generated %.1f m3; generated lake cols outside (320 round) %d\n",
           s.tick, vis, visLake, x0, x1, y0, y1, excess, excessLake, visLake ? sum / visLake : 0.0, visLake ? lo : 0.0, visLake ? hi : 0.0, inLake, inExcess, outLake);
    // the window's water by kind, and the lake's surface over 64 x 64 blocks (south row first)
    double riv = 0.0, lk = 0.0, other = 0.0;
    for (int y = 0; y < kN; ++y)
        for (int x = 0; x < kN; ++x) {
            const size_t q = (size_t)(y + M) * L + x + M;
            (flow[q] ? riv : lake[q] ? lk : other) += um[q];
        }
    int ring = 0;
    for (int y = M - s0sites::kEdgeReach; y < M + kN + s0sites::kEdgeReach; ++y)
        for (int x = M - s0sites::kEdgeReach; x < M + kN + s0sites::kEdgeReach; ++x) ring += !inWin(x, y) && lake[(size_t)y * L + x];
    printf("LP t=%d generated lake cols in the %d ring round the window: %d\n", s.tick, s0sites::kEdgeReach, ring);
    printf("LP t=%d window water: river cols %.1f, lake cols %.1f, other %.1f m3; ledger left %.1f sourced %.1f m3\n", s.tick, riv, lk, other,
           s.l.leftEdges * 1e-6, s.l.sourced * 1e-6);
    printf("LP t=%d blocks:", s.tick);
    for (int by = 0; by < 4; ++by)
        for (int bx = 0; bx < 4; ++bx) {
            double t = 0.0;
            int n = 0;
            for (int y = by * 64; y < by * 64 + 64; ++y)
                for (int x = bx * 64; x < bx * 64 + 64; ++x) {
                    const size_t q = (size_t)(y + M) * L + x + M;
                    if (lake[q] && um[q] > 0.02) { t += bed[q] + um[q]; ++n; }
                }
            if (n) printf(" [%d,%d] %.3f(%d)", bx, by, t / n, n);
        }
    printf("\n");
    // the edge pairs: inside column, the column outside it
    for (int side = 0; side < 4; ++side) {
        int n = 0, nLake = 0, dry = 0, over2 = 0, river = 0;
        double in = 0.0, out = 0.0, sill = 1e9, outBed = 1e9;
        for (int p = 0; p < kN; ++p) {
            const int x = M + (side == 0 ? 0 : side == 1 ? kN - 1 : p), y = M + (side == 2 ? 0 : side == 3 ? kN - 1 : p);
            const int ex = x + (side == 1) - (side == 0), ey = y + (side == 3) - (side == 2);
            const size_t q = (size_t)y * L + x, e = (size_t)ey * L + ex;
            sill = std::min(sill, std::max(bed[q], bed[e]));
            outBed = std::min(outBed, bed[e]);
            if (um[q] <= 0.02) continue;
            ++n; nLake += lake[q]; river += flow[q]; dry += um[e] <= 0.0;
            in += bed[q] + um[q]; out += bed[e] + um[e];
            over2 += bed[q] + um[q] - (bed[e] + um[e]) >= 0.04;
        }
        printf("LP t=%d side %s: wet edge cols %d (lake %d, river %d), outside dry %d, inside over outside by 4 cm %d; mean surface in %.4f out %.4f; lowest pair sill %.4f, lowest outside bed %.4f\n",
               s.tick, side == 0 ? "W" : side == 1 ? "E" : side == 2 ? "S" : "N", n, nLake, river, dry, over2, n ? in / n : 0.0, n ? out / n : 0.0, sill, outBed);
    }
    // sills: the lowest level at which the lake's water (window) reaches (a) the window's edge, (b) far outside, over the beds
    std::vector<double> at((size_t)L * L, 1e9);
    std::vector<int> from((size_t)L * L, -1);
    std::priority_queue<std::pair<double, int>, std::vector<std::pair<double, int>>, std::greater<>> next;
    for (size_t q = 0; q < lake.size(); ++q)
        if (lake[q] && inWin((int)(q % L), (int)(q / L))) { at[q] = bed[q]; next.push({ at[q], (int)q }); }
    bool edge = false, far = false;
    while (!next.empty() && !(edge && far)) {
        const auto [h, k] = next.top();
        next.pop();
        const int x = k % L, y = k / L;
        const bool onEdge = !edge && inWin(x, y) && (x == M || y == M || x == M + kN - 1 || y == M + kN - 1);
        const bool onFar = !far && (x == 0 || y == 0 || x == L - 1 || y == L - 1);
        if (onEdge || onFar) {
            // the column on the path whose bed set the height
            int top = k;
            for (int a = from[(size_t)k]; a >= 0; a = from[(size_t)a])
                if (bed[(size_t)a] > bed[(size_t)top]) top = a;
            printf("LP t=%d sill to %s: %.4f m, set at window %d,%d (lake %d flow %d), path ends at %d,%d\n", s.tick, onEdge ? "window edge" : "320 outside",
                   h, top % L - M, top / L - M, lake[(size_t)top], flow[(size_t)top], x - M, y - M);
            edge |= onEdge; far |= onFar;
        }
        const int nb[4] = { x > 0 ? k - 1 : -1, x < L - 1 ? k + 1 : -1, y > 0 ? k - L : -1, y < L - 1 ? k + L : -1 };
        for (const int m : nb)
            if (m >= 0 && std::max(h, bed[(size_t)m]) < at[(size_t)m]) {
                at[(size_t)m] = std::max(h, bed[(size_t)m]);
                from[(size_t)m] = k;
                next.push({ at[(size_t)m], m });
            }
    }
    fflush(stdout);
}

// the deepest of the dried columns and its neighbours, over time
void Detail(Ctx& c, const std::vector<Snap>& snaps, const std::vector<char>& dried) {
    const Snap& a = snaps.front();
    std::vector<std::pair<int64_t, size_t>> worst;
    for (size_t q = 0; q < dried.size(); ++q)
        if (dried[q]) worst.push_back({ -a.c[q].um, q });
    std::sort(worst.begin(), worst.end());
    for (size_t n = 0; n < worst.size() && n < 3; ++n) {
        const size_t q = worst[n].second;
        const int x = (int)(q % kN), y = (int)(q / kN);
        const char* names[] = { "self", "W", "E", "S", "N" };
        const int off[5][2] = { { 0, 0 }, { -1, 0 }, { 1, 0 }, { 0, -1 }, { 0, 1 } };
        for (int d = 0; d < 5; ++d) {
            const int a2 = x + off[d][0], b2 = y + off[d][1];
            if (a2 < 0 || b2 < 0 || a2 >= kN || b2 >= kN) continue;
            const size_t p = (size_t)b2 * kN + a2;
            const s0sites::Column& g = c.gen(kMid - kHalf + a2, kMid - kHalf + b2);
            printf("COL %s (%d, %d) %s: gen bed %.3f depth %.3f flow %d underSea %d cut %.3f roof %d..%d; site bed", c.tag.c_str(), x - kHalf, y - kHalf,
                   names[d], a.floorM - c.f->radius + g.bedUm * 1e-6, g.depthUm * 1e-6, (int)g.flow, (int)g.underSea, g.cutUm * 1e-6, g.roofK0, g.roofK1);
            printf(" %.3f; depth@t", BedM(c, a, p));
            for (const Snap& s : snaps) printf(" %d:%.3f", s.tick, s.c[p].um * 1e-6);
            printf("\n");
        }
    }
    fflush(stdout);
}

// shore points of gentle sea beds: the ground within 128 m goes no deeper than 12 m and at least 3 m under the sea
std::vector<Coast> FindBeaches(const PlanetField& f) {
    const float R = f.radius;
    uint64_t x = 0x9e3779b97f4a7c15ull;
    auto rnd = [&x] { x ^= x << 13; x ^= x >> 7; x ^= x << 17; return (float)((x >> 11) % 2000001) / 1000000.0f - 1.0f; };
    std::vector<Coast> out;
    Coast first{ "b0", {}, -1e9f }; // the 6493 re-check's "beach": the gentlest of the first 150 shore points
    std::vector<Coast> others;
    int found = 0;
    for (int n = 0; n < 40000 && found < 150; ++n) {
        Vector3 d{ rnd(), rnd(), rnd() };
        const float len = Vector3Length(d);
        if (len < 0.1f || len > 1.0f) continue;
        d = Vector3Scale(d, 1.0f / len);
        const float e = f.elevation(d, 0.0f);
        if (e > -1.0f || e < -15.0f) continue;
        const s0world::Anchor a = s0world::AnchorAt(Vector3Scale(d, R), R);
        auto at = [&](float px, float py) {
            return Vector3Normalize(Vector3Add(Vector3Scale(a.up, R), Vector3Add(Vector3Scale(a.east, px), Vector3Scale(a.north, py))));
        };
        Vector3 shore{};
        bool hit = false;
        for (int k = 0; k < 8 && !hit; ++k)
            for (float r = 4; r <= 120 && !hit; r += 4) {
                const Vector3 q = at(r * std::cos(k * 0.785398f), r * std::sin(k * 0.785398f));
                if (f.elevation(q, 0.0f) > 0.3f) { shore = q; hit = true; }
            }
        if (!hit) continue;
        ++found;
        const s0world::Anchor s = s0world::AnchorAt(Vector3Scale(shore, R), R);
        float low = 1e9f;
        int wet = 0, all = 0;
        for (float py = -128; py <= 128; py += 16)
            for (float px = -128; px <= 128; px += 16) {
                const float v = f.elevation(Vector3Normalize(Vector3Add(Vector3Scale(s.up, R), Vector3Add(Vector3Scale(s.east, px), Vector3Scale(s.north, py)))), 0.0f);
                low = std::min(low, v);
                wet += v < 0;
                ++all;
            }
        if (wet < all / 5 || wet > all * 4 / 5 || low >= -3) continue;
        if (low > first.deepest) first = { "b0", shore, low };
        if (low > -12) others.push_back({ "b", shore, low });
    }
    out.push_back(first);
    static const char* names[] = { "b1", "b2", "b3", "b4" };
    for (const Coast& o : others) { // in the order found, 1 km or more apart
        bool apart = true;
        for (const Coast& p : out) apart &= Vector3Length(Vector3Subtract(o.dir, p.dir)) * R > 1000.0f;
        if (!apart) continue;
        out.push_back({ names[out.size() - 1], o.dir, o.deepest });
        if (out.size() == 5) break;
    }
    return out;
}


// ---- (#6865) river mouths, crossing rivers, short streams: chosen from the river data, not by eye ----
struct Lk { Vector3 a, b; float la, lb, wa, wb, da, db; };
struct Pick { Vector3 dir; const char* kind; std::string info; std::vector<Vector3> mid; std::vector<int> midM; int link = -1; };

float Len(const PlanetField& f, const Lk& l) { return Vector3Distance(Vector3Normalize(l.a), Vector3Normalize(l.b)) * f.radius; }
Vector3 Along(const Lk& l, float t) { return Vector3Normalize(Vector3Lerp(Vector3Normalize(l.a), Vector3Normalize(l.b), t)); }
float Ground(const PlanetField& f, Vector3 d) { return f.elevation(d, 0.0f); }

// link ends by 2 m cell of the body (the scans over all links took the whole run)
using Ends = std::unordered_map<uint64_t, std::vector<int>>;
uint64_t Cell3(float x, float y, float z) {
    return (uint64_t)((int64_t)x & 0x1fffff) | (uint64_t)((int64_t)y & 0x1fffff) << 21 | (uint64_t)((int64_t)z & 0x1fffff) << 42;
}
void AddEnd(const PlanetField& f, Ends& e, Vector3 d, int k) {
    const Vector3 p = Vector3Scale(d, f.radius * 0.5f);
    e[Cell3(std::floor(p.x), std::floor(p.y), std::floor(p.z))].push_back(k);
}
template <class F> void Near(const PlanetField& f, const Ends& e, Vector3 d, F fn) {
    const Vector3 p = Vector3Scale(d, f.radius * 0.5f);
    for (int x = -1; x <= 1; ++x)
        for (int y = -1; y <= 1; ++y)
            for (int z = -1; z <= 1; ++z)
                if (const auto it = e.find(Cell3(std::floor(p.x) + x, std::floor(p.y) + y, std::floor(p.z) + z)); it != e.end())
                    for (const int k : it->second) fn(k);
}
Ends gStarts, gStops; // by a and by b
// the link upstream of `d` (the widest that ends there), or -1
int Upstream(const PlanetField& f, const std::vector<Lk>& ls, Vector3 d) {
    int best = -1;
    Near(f, gStops, d, [&](int k) {
        if (Vector3Distance(Vector3Normalize(ls[k].b), d) * f.radius < 1.0f && (best < 0 || ls[k].wb > ls[best].wb)) best = k;
    });
    return best;
}
// centreline points `m` metres upstream of fraction t on link k
void MidPoints(const PlanetField& f, const std::vector<Lk>& ls, int k, float t, Pick& p) {
    for (const int m : { 20, 60, 100 }) {
        int at = k;
        float left = (float)m, u = t;
        while (at >= 0 && left > u * Len(f, ls[at])) {
            left -= u * Len(f, ls[at]);
            at = Upstream(f, ls, Vector3Normalize(ls[at].a));
            u = 1.0f;
        }
        if (at < 0) break;
        p.mid.push_back(Along(ls[at], u - left / Len(f, ls[at])));
        p.midM.push_back(m);
    }
}
int64_t Q(const Lk& l) { return s0sites::RiverMm3s((int32_t)std::lround(1000.0f * l.wa), (int32_t)std::lround(1e6f * l.da)); }

// The chosen places: "m<pct>" a mouth at that percentile of the mouths' discharge, "x<pct>" a link inland, "h<n>" the
// n-th stream whose source and end are within 250 m.
std::vector<Pick> Picks(const PlanetField& f, const char* cases) {
    std::vector<Lk> ls;
    std::vector<int> srcIdx; // filtered index -> piece index (forEachLink collection order)
    int piece = 0;
    f.rivers()->forEachLink([&](const RiverNetwork::Link& l) {
        const int idx = piece++;
        if (l.inLake) return;
        Lk k{ l.a, l.b, l.la, l.lb, l.wa, l.wb, l.da, l.db };
        if (k.lb > k.la) { std::swap(k.a, k.b); std::swap(k.la, k.lb); std::swap(k.wa, k.wb); std::swap(k.da, k.db); }
        ls.push_back(k);
        srcIdx.push_back(idx);
    });
    std::vector<int> mouths, inland;
    for (size_t k = 0; k < ls.size(); ++k) {
        AddEnd(f, gStarts, Vector3Normalize(ls[k].a), (int)k);
        AddEnd(f, gStops, Vector3Normalize(ls[k].b), (int)k);
    }
    for (size_t k = 0; k < ls.size(); ++k) {
        const Lk& l = ls[k];
        const float ga = Ground(f, Vector3Normalize(l.a)), gb = Ground(f, Vector3Normalize(l.b));
        if (ga > 0.0f && l.la > 0.1f && gb < -0.3f && l.lb <= 0.5f) mouths.push_back((int)k);
        if (ga > 5.0f && l.lb > 5.0f && Len(f, l) > 10.0f && l.la - l.lb < 0.02f * Len(f, l)) inland.push_back((int)k);
    }
    auto byQ = [&](int a, int b) { return Q(ls[a]) != Q(ls[b]) ? Q(ls[a]) < Q(ls[b]) : a < b; };
    std::sort(mouths.begin(), mouths.end(), byQ);
    std::sort(inland.begin(), inland.end(), byQ);
    std::vector<uint8_t> isHead(ls.size(), 0);
    int heads = 0, shortSea = 0, shortEnd = 0;
    std::vector<int> shorts;
    for (size_t k = 0; k < ls.size(); ++k) {
        if (Upstream(f, ls, Vector3Normalize(ls[k].a)) >= 0) continue;
        ++heads;
        int at = (int)k;
        float len = 0.0f;
        bool sea = false;
        for (int hop = 0; hop < 8 && at >= 0 && len < 250.0f; ++hop) {
            len += Len(f, ls[at]);
            if (Ground(f, Vector3Normalize(ls[at].b)) < 0.0f) { sea = true; break; }
            int next = -1;
            const Vector3 end = Vector3Normalize(ls[at].b);
            Near(f, gStarts, end, [&](int n) {
                if (next < 0 && Vector3Distance(Vector3Normalize(ls[n].a), end) * f.radius < 1.0f) next = n;
            });
            at = next;
        }
        if (len < 250.0f && (sea || at < 0)) { sea ? ++shortSea : ++shortEnd; shorts.push_back((int)k); }
    }
    printf("DATA: %zu links (not in a lake), %zu mouth links, %zu inland links, %d head links; source and end within 250 m: %d to the sea, %d other end\n",
           ls.size(), mouths.size(), inland.size(), heads, shortSea, shortEnd);
    std::vector<Pick> out;
    std::string all = cases;
    for (size_t at = 0; at < all.size();) {
        const size_t e = std::min(all.find(',', at), all.size());
        const std::string c = all.substr(at, e - at);
        at = e + 1;
        const char kind = c[0];
        const int n = atoi(c.c_str() + 1);
        const std::vector<int>& from = kind == 'm' ? mouths : kind == 'x' ? inland : shorts;
        if (from.empty() || (kind == 'h' && n >= (int)from.size())) { printf("DATA: no case %s\n", c.c_str()); continue; }
        const int rank = kind == 'h' ? n : (int)std::lround((double)n / 100.0 * (double)(from.size() - 1));
        const int k = from[(size_t)rank];
        const Lk& l = ls[k];
        const float len = Len(f, l);
        float t = kind == 'm' ? 1.0f : 0.5f;
        if (kind == 'm') { // the shore: where the ground just beside the channel goes under the sea
            const Vector3 side = Vector3Normalize(Vector3CrossProduct(Vector3Normalize(l.a), Vector3Subtract(Vector3Normalize(l.b), Vector3Normalize(l.a))));
            for (float u = 0.0f; u <= 1.0f; u += 2.0f / len) {
                const Vector3 q = Along(l, u);
                const float off = (0.5f * (l.wa + (l.wb - l.wa) * u) + 8.0f) / f.radius;
                if (Ground(f, Vector3Normalize(Vector3Add(q, Vector3Scale(side, off)))) < 0.0f
                    && Ground(f, Vector3Normalize(Vector3Subtract(q, Vector3Scale(side, off)))) < 0.0f) { t = u; break; }
            }
        }
        Pick p;
        p.kind = kind == 'm' ? "mouth" : kind == 'x' ? "cross" : "short";
        p.dir = Along(l, t);
        char buf[400];
        snprintf(buf, sizeof buf, "%s rank %d of %zu: link level %.2f..%.2f m, width %.1f..%.1f m, depth %.2f..%.2f, length %.0f m, natural flow %.3f m3/s; centre at t=%.2f",
                 c.c_str(), rank, from.size(), l.la, l.lb, l.wa, l.wb, l.da, l.db, len, Q(l) * 1e-9, t);
        p.info = buf;
        p.link = srcIdx[(size_t)k];
        MidPoints(f, ls, k, t, p);
        out.push_back(p);
    }
    return out;
}

// Ends census (#6865 Q1/Q2): where each river head's chain ends, and which lakes no piece leaves.
void EndsReport(const PlanetField& f, const std::vector<Pick>& picks) {
    const RiverNetwork* net = f.rivers();
    std::vector<RiverNetwork::Link> links;
    net->forEachLink([&](const RiverNetwork::Link& l) { links.push_back(l); });
    const int N = (int)links.size();
    auto lakeOf = [&](Vector3 p) { // the lake whose cells hold p (the margin beside them not counted), or -1
        float level, outside;
        int id;
        return net->lakeAt(Vector3Normalize(p), level, outside, id) && outside <= 0.0f ? id : -1;
    };
    std::vector<int> ia(N), ib(N), down(N);
    std::vector<char> isHead(N, 1);
    for (int i = 0; i < N; ++i) {
        ia[i] = lakeOf(links[i].a);
        ib[i] = lakeOf(links[i].b);
        down[i] = net->downstreamPiece(i);
        if (down[i] >= 0) isHead[down[i]] = 0;
    }
    enum End { Sea, Lake, Sink, Other };
    const char* names[] = { "sea", "lake", "sink", "other" };
    auto classify = [&](int t) {
        const RiverNetwork::Link& T = links[t];
        if (Vector3Distance(T.a, T.b) < 1.0f) return Sink; // no receiver: the piece ends where it starts
        if (ib[t] >= 0) return Lake;
        return f.elevation(Vector3Normalize(T.b), 0.0f) < 0.0f ? Sea : Other;
    };
    auto terminal = [&](int i) {
        for (int n = 0; n < N && down[i] >= 0; ++n) i = down[i];
        return i;
    };
    std::vector<int> in(net->lakeCount(), 0), out(net->lakeCount(), 0);
    int terms[4] = {}, ends[4] = {}, heads = 0, headsInLake = 0, lakeStarts = 0, termSinkInLake = 0;
    for (int i = 0; i < N; ++i) {
        if (ib[i] >= 0 && ia[i] != ib[i]) ++in[ib[i]];
        if (ia[i] >= 0 && ia[i] != ib[i]) { ++out[ia[i]]; ++lakeStarts; }
        if (down[i] < 0) {
            const End e = classify(i);
            ++terms[e];
            if (e == Sink && ia[i] >= 0) ++termSinkInLake;
        }
        if (isHead[i]) {
            ++heads;
            ++ends[classify(terminal(i))];
            if (ia[i] >= 0) ++headsInLake;
        }
    }
    // what the "sink" pieces are: the flood's outlets are the sea (ground <= 0) and the polar ice shelves (|y| > 0.86, ground < 3 m)
    int polar = 0, shore = 0, inland = 0;
    float highest = -1e9f;
    for (int i = 0; i < N; ++i) {
        if (down[i] >= 0 || classify(i) != Sink) continue;
        const Vector3 d = Vector3Normalize(links[i].b);
        const float e = f.elevation(d, 0.0f);
        highest = std::max(highest, e);
        if (std::fabs(d.y) > 0.86f) ++polar;
        else if (e < 3.0f) ++shore;
        else ++inland;
    }
    printf("ENDS: sinks: polar (|y| > 0.86) %d, else ground under 3 m %d, else higher %d; highest ground at any %.2f m\n", polar, shore, inland, highest);
    int fed = 0, noOut = 0, noOutIn = 0;
    for (int l = 0; l < net->lakeCount(); ++l) {
        fed += in[l] > 0;
        if (in[l] > 0 && out[l] == 0) { ++noOut; noOutIn += in[l]; }
    }
    printf("ENDS: pieces %d; river systems (terminal pieces) sea %d lake %d sink %d (in a lake %d) other %d; heads %d, their ends sea %d lake %d sink %d other %d\n",
           N, terms[Sea], terms[Lake], terms[Sink], termSinkInLake, terms[Other], heads, ends[Sea], ends[Lake], ends[Sink], ends[Other]);
    printf("ENDS: lakes %d, with a river in %d, of those none out %d (%d stretches end there); stretches starting at a lake %d; heads in a lake %d\n",
           net->lakeCount(), fed, noOut, noOutIn, lakeStarts, headsInLake);
    for (const Pick& pick : picks) {
        if (pick.link < 0 || pick.link >= N) continue;
        const std::string name = pick.info.substr(0, pick.info.find(' '));
        const Vector3 dir = Vector3Normalize(Vector3Lerp(links[pick.link].a, links[pick.link].b, 0.5f));
        double dist = 0;
        int lake = ia[pick.link], shown = 0;
        for (int i = pick.link;; i = down[i]) {
            dist += Vector3Distance(links[i].a, links[i].b);
            if (ib[i] != lake && shown < 20) {
                ++shown;
                const int l = ib[i] >= 0 ? ib[i] : lake;
                printf("CHAIN %s: %.0f m down %s lake %d (level %.2f, %d cells, in %d out %d)\n", name.c_str(), dist, ib[i] >= 0 ? "enters" : "leaves",
                       l, net->lakeInfo(l).level, net->lakeInfo(l).cells, in[l], out[l]);
            }
            lake = ib[i];
            if (down[i] < 0) {
                printf("ENDLINK %s: link level %.2f..%.2f -> %s after %.0f m (end level %.2f, terminal length %.1f m)\n", name.c_str(), links[pick.link].la,
                       links[pick.link].lb, names[classify(i)], dist, links[i].lb, Vector3Distance(links[i].a, links[i].b));
                break;
            }
        }
        // the pieces with an end in the window round the case
        const s0world::Anchor an = s0world::AnchorAt(Vector3Scale(pick.dir, f.radius), f.radius);
        auto xy = [&](Vector3 p) {
            const Vector3 d = Vector3Normalize(p);
            const float k = f.radius / Vector3DotProduct(d, an.up);
            return Vector2{ Vector3DotProduct(d, an.east) * k, Vector3DotProduct(d, an.north) * k };
        };
        auto inside = [](Vector2 p) { return std::fabs(p.x) <= 128.0f && std::fabs(p.y) <= 128.0f; };
        for (int i = 0; i < N; ++i) {
            if (Vector3DotProduct(Vector3Normalize(links[i].a), dir) < 0.9f) continue;
            const Vector2 a = xy(links[i].a), b = xy(links[i].b);
            if (!inside(a) && !inside(b)) continue;
            printf("NEAR %s: piece %d (%.0f, %.0f) lake %d -> (%.0f, %.0f) lake %d; level %.2f..%.2f, down %d%s\n", name.c_str(), i, a.x, a.y, ia[i], b.x, b.y,
                   ib[i], links[i].la, links[i].lb, down[i], down[i] < 0 ? names[classify(i)] : "");
        }
        int cols[3] = {}; // lake water by the network, in the window
        for (int y = -128; y < 128; ++y)
            for (int x = -128; x < 128; ++x) {
                float level, outside;
                const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(an.up, f.radius), Vector3Add(Vector3Scale(an.east, (float)x), Vector3Scale(an.north, (float)y))));
                int id;
                if (!net->lakeAt(d, level, outside, id) || outside >= RiverNetwork::kLakeMargin) continue;
                ++cols[0];
                if (f.elevation(d, 0.0f) < level) { ++cols[1]; cols[2] = id; }
            }
        printf("LAKECOLS %s: %d columns within a lake or its margin, %d with ground under its level (lake %d)\n", name.c_str(), cols[0], cols[1], cols[1] ? cols[2] : -1);
    }
}

// what the window's builder reads at its edges, and what it gave
void Inflow(Ctx& c, s0world::World& w, const char* when) {
    const s0sites::Site* site = w.site();
    const int ox = site->originX(), oy = site->originY(), W = kN;
    using F = s0sites::Flow;
    const F out[4] = { F::West, F::East, F::South, F::North }, in[4] = { F::East, F::West, F::North, F::South };
    int no[4] = {}, noc[4] = {}, ni[4] = {};
    for (int s = 0; s < 4; ++s)
        for (int p = 1; p < W - 1; ++p) {
            const int i = s == 0 ? 0 : s == 1 ? W - 1 : p, j = s == 2 ? 0 : s == 3 ? W - 1 : p;
            const s0sites::Column& g = c.gen(ox + i, oy + j);
            no[s] += g.flow == out[s];
            noc[s] += g.flow != out[s] && g.cross == out[s];
            ni[s] += g.flow == in[s] || g.cross == in[s];
        }
    int64_t rate = 0;
    int edge = 0, n = 0;
    for (const auto& q : site->sources()) {
        rate += q.rate;
        ++n;
        edge += std::min({ q.i - ox, q.j - oy, ox + W - 1 - q.i, oy + W - 1 - q.j }) <= 1;
    }
    printf("IN %s %s: window inflow %.4f m3/s in %d sources (%d by an edge); edge columns out W/E/S/N %d/%d/%d/%d (minor only %d/%d/%d/%d), in %d/%d/%d/%d\n",
           c.tag.c_str(), when, rate * 1e-9, n, edge, no[0], no[1], no[2], no[3], noc[0], noc[1], noc[2], noc[3], ni[0], ni[1], ni[2], ni[3]);
}

void Mids(Ctx& c, const Pick& pk, const std::vector<Snap>& snaps) {
    for (size_t m = 0; m < pk.mid.size(); ++m) {
        int ri, rj;
        if (!s0source::ColumnOf(c.reg, pk.mid[m], c.f->radius, ri, rj)) continue;
        const int x = ri - (kMid - kHalf), y = rj - (kMid - kHalf);
        size_t best = 0;
        int64_t most = -1;
        for (int dy = -4; dy <= 4; ++dy)
            for (int dx = -4; dx <= 4; ++dx) {
                if (x + dx < 0 || y + dy < 0 || x + dx >= kN || y + dy >= kN) continue;
                const size_t q = (size_t)(y + dy) * kN + x + dx;
                if (snaps[0].c[q].um > most) { most = snaps[0].c[q].um; best = q; }
            }
        if (most < 0) continue;
        printf("MID %s %d m upstream (%d, %d) depth/level:", c.tag.c_str(), pk.midM[m], (int)(best % kN) - kHalf, (int)(best / kN) - kHalf);
        for (const Snap& s : snaps) printf(" %d:%.3f/%.3f", s.tick, s.c[best].um * 1e-6, SurfM(c, s, best));
        printf("\n");
    }
}

// river columns (by the source) that held over 10 cm at tick 0
void River(Ctx& c, const Snap& a, const Snap& s) {
    int n = 0, dried = 0, low = 0;
    double v0 = 0, v = 0;
    for (int y = 0; y < kN; ++y)
        for (int x = 0; x < kN; ++x) {
            const size_t q = (size_t)y * kN + x;
            if (a.c[q].um <= 100000 || c.gen(kMid - kHalf + x, kMid - kHalf + y).flow == s0sites::Flow::None) continue;
            ++n;
            v0 += a.c[q].um * 1e-6;
            v += s.c[q].um * 1e-6;
            dried += s.c[q].um <= kWet;
            low += s.c[q].um < a.c[q].um / 2;
        }
    printf("R %s t=%d: river cols %d, dry %d, under half depth %d, water %.1f -> %.1f m3; sourced %.1f m3, err %lld um\n", c.tag.c_str(), s.tick, n,
           dried, low, v0, v, (s.l.sourced - a.l.sourced) * 1e-6, (long long)s.err);
    fflush(stdout);
}

// the dry columns under sea level at the start: is there a way to the sea below sea level, or a ridge, how high?
void Hollow(Ctx& c, const Snap& a) {
    constexpr int M = 768, off = kMid - M / 2;
    auto bedM = [&](int i, int j) { return (double)c.reg.floorM + c.gen(i, j).bedUm * 1e-6; };
    std::priority_queue<std::pair<double, int>, std::vector<std::pair<double, int>>, std::greater<>> open;
    std::vector<uint8_t> seen((size_t)M * M, 0);
    int n = 0, sim = 0;
    double lowest = 1e9;
    for (int y = 0; y < kN; ++y)
        for (int x = 0; x < kN; ++x) {
            const int i = kMid - kHalf + x, j = kMid - kHalf + y;
            if (a.c[(size_t)y * kN + x].um > 5000 || BedM(c, a, (size_t)y * kN + x) >= -0.05) continue;
            ++n;
            sim += c.gen(i, j).depthUm == 0;
            lowest = std::min(lowest, bedM(i, j));
            open.push({ bedM(i, j), (j - off) * M + (i - off) });
            seen[(size_t)(j - off) * M + (i - off)] = 1;
        }
    if (!n) return;
    double ridge = -1e9;
    bool sea = false;
    int steps = 0;
    while (!open.empty() && !sea) {
        const auto [h, q] = open.top();
        open.pop();
        ridge = std::max(ridge, h);
        const int x = q % M, y = q / M;
        const s0sites::Column& g = c.gen(off + x, off + y);
        if (g.depthUm > 0 && g.flow == s0sites::Flow::None && std::fabs(c.reg.floorM + (g.bedUm + g.depthUm) * 1e-6) < 0.02) { sea = true; break; }
        ++steps;
        const int d[4][2] = { { 1, 0 }, { -1, 0 }, { 0, 1 }, { 0, -1 } };
        for (const auto& k : d) {
            const int a2 = x + k[0], b2 = y + k[1];
            if (a2 < 0 || b2 < 0 || a2 >= M || b2 >= M || seen[(size_t)b2 * M + a2]) continue;
            seen[(size_t)b2 * M + a2] = 1;
            open.push({ bedM(off + a2, off + b2), b2 * M + a2 });
        }
    }
    printf("HOLLOW %s: %d dry columns under sea level at tick 0 (%d with no generated water), lowest ground %.2f m; %s the generated sea, "
           "highest ground on the lowest way there %.2f m\n", c.tag.c_str(), n, sim, lowest, sea ? "reaches" : "does NOT reach", ridge);
}

void WindowCensus(ScenarioCtx& sc) {
    const PlanetField& f = *sc.field;
    const unsigned int seed = sc.body->seed;
    std::vector<Vector3> dirs;
    {
        std::mt19937 rng(seed ^ 0x5eed);
        std::uniform_real_distribution<float> unit(0, 1);
        for (int attempt = 0; (int)dirs.size() < 30 && attempt < 4000; ++attempt) {
            const float lat = (25.0f + 20.0f * unit(rng)) * DEG2RAD * (unit(rng) < 0.5f ? 1.0f : -1.0f);
            const float lon = unit(rng) * 2.0f * PI;
            const Vector3 dir = { det::Cosf(lat) * det::Cosf(lon), det::Sinf(lat), det::Cosf(lat) * det::Sinf(lon) };
            const float e = f.elevation(dir);
            if (e < 8.0f || e > 400.0f) continue;
            const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(dir, { 0, 1, 0 }));
            const Vector3 t2 = Vector3CrossProduct(t1, dir);
            const float step = 4.0f, ang = step / (f.radius + e);
            const float e1 = f.elevation(Vector3Normalize(Vector3Add(dir, Vector3Scale(t1, ang))));
            const float e2 = f.elevation(Vector3Normalize(Vector3Add(dir, Vector3Scale(t2, ang))));
            const Vector3 normal = Vector3Normalize(Vector3Subtract(dir, Vector3Add(Vector3Scale(t1, (e1 - e) / step), Vector3Scale(t2, (e2 - e) / step))));
            if (1.0f - Vector3DotProduct(normal, dir) > 0.05f) continue;
            if (f.materialLod(Vector3Scale(dir, f.radius + e - 0.3f), 1.0f, 0.0f, normal) != VoxelMaterial::Grass) continue;
            bool solid = true;
            for (float depth : { 1.0f, 3.0f, 6.0f, 12.0f })
                if (f.baseDensity(Vector3Scale(dir, f.radius + e - depth)) < ISO_LEVEL) { solid = false; break; }
            if (solid) dirs.push_back(dir);
        }
    }
    std::vector<Vector3> riverDirs;
    {
        std::vector<std::pair<Vector3, Vector3>> links;
        f.rivers()->forEachLink([&](const RiverNetwork::Link& l) { if (!l.inLake) links.push_back({ l.a, l.b }); });
        std::mt19937 rng(seed ^ 0x9e37);
        std::uniform_int_distribution<int> pick(0, (int)links.size() - 1);
        std::vector<char> used(links.size(), 0);
        for (int n = 0; n < 30 && n < (int)links.size();) {
            const int idx = pick(rng);
            if (used[(size_t)idx]) continue;
            used[(size_t)idx] = 1;
            riverDirs.push_back(Vector3Normalize(Vector3Add(links[(size_t)idx].first, links[(size_t)idx].second)));
            ++n;
        }
    }
    auto census = [&](const char* label, const std::vector<Vector3>& places) {
        int scanned = 0, withRiver = 0, noLeave = 0, nomake = 0;
        std::shared_ptr<const PlanetField> pf = std::dynamic_pointer_cast<const PlanetField>(sc.body->field);
        for (const Vector3& dir : places) {
            const s0world::Anchor an = s0world::AnchorAt(Vector3Scale(dir, f.radius), f.radius);
            const s0source::Region reg = s0source::FitRegion(f, an.up, kRegion, kRegion);
            std::string why;
            auto src = s0source::Make(pf, sc.body->edits, reg, &why);
            if (!src) { ++nomake; continue; }
            ++scanned;
            std::map<std::pair<int, int>, std::vector<s0sites::Column>> cache;
            auto colAt = [&](int i, int j) -> const s0sites::Column& {
                auto& c = cache[{ i / s0sites::kChunk, j / s0sites::kChunk }];
                if (c.empty()) { c.resize((size_t)s0sites::kChunk * s0sites::kChunk); src->chunk(i / s0sites::kChunk, j / s0sites::kChunk, c.data()); }
                return c[(size_t)(j % s0sites::kChunk) * s0sites::kChunk + i % s0sites::kChunk];
            };
            bool river = false, leave = false;
            for (int y = 0; y < 256; ++y)
                for (int x = 0; x < 256; ++x) {
                    const s0sites::Column& c = colAt(kMid - kHalf + x, kMid - kHalf + y);
                    if (c.flow != s0sites::Flow::None) river = true;
                }
            using F = s0sites::Flow;
            const F out[4] = { F::West, F::East, F::South, F::North };
            for (int s = 0; s < 4; ++s)
                for (int p = 1; p < 255; ++p) {
                    const int x = s == 0 ? 0 : s == 1 ? 255 : p, y = s == 2 ? 0 : s == 3 ? 255 : p;
                    const s0sites::Column& c = colAt(kMid - kHalf + x, kMid - kHalf + y);
                    if (c.flow == out[s] || c.cross == out[s]) leave = true;
                }
            if (river) ++withRiver;
            if (river && !leave) ++noLeave;
        }
        printf("WINDOWS %s: %d scanned, %d with river, %d river-no-leave, %d nomake\n", label, scanned, withRiver, noLeave, nomake);
    };
    census("spawn", dirs);
    census("river", riverDirs);
}

void Diag(ScenarioCtx& sc) {
    if (getenv("S0DIAG_WINDOWS")) { WindowCensus(sc); sc.check("window census printed", true); return; }
    const PlanetField& f = *sc.field;
    JobSystem js(8);
    const char* cases = getenv("S0DIAG_CASES");
    std::vector<Pick> picks;
    std::vector<Coast> coasts;
    if (cases) {
        picks = Picks(f, cases);
        if (getenv("S0DIAG_ENDS")) { EndsReport(f, picks); sc.check("ends census printed", true); return; }
        for (const Pick& p : picks) coasts.push_back({ p.kind, p.dir, 0.0f });
    } else coasts = FindBeaches(f);
    const char* only = getenv("S0DIAG_COAST");
    for (size_t n = 0; n < coasts.size(); ++n) {
        if (only && atoi(only) != (int)n) continue;
        const Coast& co = coasts[n];
        Ctx c{};
        c.f = &f;
        c.body = sc.body;
        c.js = &js;
        c.an = s0world::AnchorAt(Vector3Scale(co.dir, f.radius), f.radius);
        c.reg = s0source::FitRegion(f, c.an.up, kRegion, kRegion);
        std::string why;
        std::shared_ptr<const PlanetField> pf = std::dynamic_pointer_cast<const PlanetField>(sc.body->field);
        c.src = s0source::Make(pf, sc.body->edits, c.reg, &why);
        if (!c.src) { printf("T: no source %s\n", why.c_str()); continue; }
        c.tag = "seed " + std::to_string(sc.body->seed) + " " + co.kind + (cases ? std::to_string(n) : std::string());
        if (cases) printf("PICK %s: %s; dir %.6f %.6f %.6f\n", c.tag.c_str(), picks[n].info.c_str(), co.dir.x, co.dir.y, co.dir.z);
        printf("COAST %s: dir %.6f %.6f %.6f, lowest within 128 m %.2f, radius %.0f, region floor %.1f, elevation at start %.2f\n", c.tag.c_str(),
               co.dir.x, co.dir.y, co.dir.z, co.deepest, f.radius, c.reg.floorM, c.f->elevation(co.dir, 0.0f));
        const P home{};
        auto w = std::make_unique<s0world::World>(s0world::PlanetMaker(), c.js);
        Ready(c, *w, home);
        std::vector<Snap> snaps{ Take(c, *w, 0) };
        std::vector<char> dried1200;
        Report(c, snaps[0], snaps[0], dried1200);
        Inflow(c, *w, "t=0");
        River(c, snaps[0], snaps[0]);
        Hollow(c, snaps[0]);
        const bool edgeProbe = getenv("S0DIAG_LAKEEDGE") && cases && n == 0;
        if (edgeProbe) LakeEdge(c, *w, snaps[0]);
        if (getenv("S0DIAG_LAKESILL")) { LakeSill(c, snaps[0]); sc.check("lake sill printed", true); return; }
        int at = 0;
        for (const int t : { 300, 600, 1200, 2400, 4800 }) {
            for (; at < t; ++at) Step(c, *w, home);
            snaps.push_back(Take(c, *w, t));
            if (t == 1200) {
                dried1200.assign((size_t)kN * kN, 0);
                for (size_t q = 0; q < dried1200.size(); ++q) dried1200[q] = snaps[0].c[q].um > 100000 && snaps.back().c[q].um <= kWet;
            }
            Report(c, snaps[0], snaps.back(), dried1200);
            River(c, snaps[0], snaps.back());
            if (edgeProbe) LakeEdge(c, *w, snaps.back());
        }
        if (edgeProbe && getenv("S0DIAG_LAKELONG")) {
            const int last = atoi(getenv("S0DIAG_LAKELONG"));
            for (int t = 7200; t <= last; t += 2400) {
                for (; at < t; ++at) Step(c, *w, home);
                LakeEdge(c, *w, Take(c, *w, t));
            }
        }
        if (getenv("S0DIAG_LAKECAUSE") && cases && n == 0) {
            // Probe only: why the generated lake water does not stay. Print; change nothing.
            std::vector<char> isSet((size_t)kN * kN, 0);
            std::vector<size_t> setQs;
            std::map<int, int> idCount;
            double genSurfSum = 0.0, genSurfHi = -1e9, genSurfLo = 1e9, lvlSum = 0.0, lvlHi = -1e9, lvlLo = 1e9;
            const double base0 = (double)(snaps[0].floorM - f.radius); // m over sea level
            for (int y = 0; y < kN; ++y)
                for (int x = 0; x < kN; ++x) {
                    float level = 0.0f, outside = 0.0f; int id = -1;
                    const s0sites::Column& g = c.gen(kMid - kHalf + x, kMid - kHalf + y);
                    if (g.depthUm <= kWet || g.flow != s0sites::Flow::None ||
                        !f.rivers()->lakeAt(c.dirAt({ (float)(x - kHalf), (float)(y - kHalf) }), level, outside, id) || outside >= RiverNetwork::kLakeMargin) continue;
                    const size_t q = (size_t)y * kN + x;
                    isSet[q] = 1; setQs.push_back(q);
                    if (id >= 0) ++idCount[id];
                    const double surf = base0 + (g.bedUm + g.depthUm) * 1e-6;
                    genSurfSum += surf; genSurfHi = std::max(genSurfHi, surf); genSurfLo = std::min(genSurfLo, surf);
                    lvlSum += level; lvlHi = std::max(lvlHi, (double)level); lvlLo = std::min(lvlLo, (double)level);
                }
            int bestId = -1, bestCnt = 0;
            for (const auto& kv : idCount) if (kv.second > bestCnt) { bestCnt = kv.second; bestId = kv.first; }
            const RiverNetwork::LakeInfo* bi = bestId >= 0 ? &f.rivers()->lakeInfo(bestId) : nullptr;
            printf("LAKECAUSE gen: count %zu, generated surface mean %.4f m, min %.4f, max %.4f; lakeAt level mean %.4f, min %.4f, max %.4f; most common id %d (%d cols) info level %.4f cells %d r %.4f\n",
                   setQs.size(), setQs.empty() ? 0.0 : genSurfSum / setQs.size(), setQs.empty() ? 0.0 : genSurfLo, setQs.empty() ? 0.0 : genSurfHi,
                   setQs.empty() ? 0.0 : lvlSum / setQs.size(), setQs.empty() ? 0.0 : lvlLo, setQs.empty() ? 0.0 : lvlHi,
                   bestId, bestCnt, bi ? bi->level : 0.0f, bi ? bi->cells : 0, bi ? bi->r : 0.0f);
            int border = 0;
            for (const size_t q : setQs) { const int x = (int)(q % kN), y = (int)(q / kN); if (x == 0 || x == kN - 1 || y == 0 || y == kN - 1) ++border; }
            for (const Snap& snap : snaps) {
                double sum = 0.0, hi = -1e9, lo = 1e9, eSum = 0.0, iSum = 0.0; int eN = 0, iN = 0;
                double setWater = 0.0, nonSetWetWater = 0.0;
                for (const size_t q : setQs) {
                    const double v = SurfM(c, snap, q); sum += v; hi = std::max(hi, v); lo = std::min(lo, v);
                    setWater += snap.c[q].um * 1e-6;
                    const int x = (int)(q % kN), y = (int)(q / kN);
                    if (x < 2 || x >= kN - 2 || y < 2 || y >= kN - 2) { eSum += v; ++eN; }
                    if (x >= 16 && x < kN - 16 && y >= 16 && y < kN - 16) { iSum += v; ++iN; }
                }
                for (int y = 0; y < kN; ++y)
                    for (int x = 0; x < kN; ++x) {
                        const size_t q = (size_t)y * kN + x;
                        if (!isSet[q] && snap.c[q].um > kWet) nonSetWetWater += snap.c[q].um * 1e-6;
                    }
                printf("LAKECAUSE t=%d: mean %.4f m, min %.4f, max %.4f; edge mean %.4f m (%d), interior mean %.4f m (%d); border %d; set water %.1f m3, non-set wet %.1f m3; total %.1f m3, sourced %.1f m3, evaporated %.1f m3, err %lld um\n",
                       snap.tick, setQs.empty() ? 0.0 : sum / setQs.size(), setQs.empty() ? 0.0 : lo, setQs.empty() ? 0.0 : hi,
                       eN ? eSum / eN : 0.0, eN, iN ? iSum / iN : 0.0, iN, border, setWater, nonSetWetWater,
                       snap.total * 1e-6, snap.l.sourced * 1e-6, snap.l.evaporated * 1e-6, (long long)snap.err);
            }
            // Sill: generated beds around the set, and wet generated surface in the wider scan.
            double adjIn = 1e9, adjOut = 1e9, ring = 1e9, wetSurfLo = 1e9, wetSurfHi = -1e9;
            int adjInX = -1, adjInY = -1, adjOutX = -1, adjOutY = -1, ringX = -1, ringY = -1, wetLoX = -1, wetLoY = -1, wetHiX = -1, wetHiY = -1;
            const int d[4][2] = { { 1, 0 }, { -1, 0 }, { 0, 1 }, { 0, -1 } };
            for (const size_t q : setQs) {
                const int x = (int)(q % kN), y = (int)(q / kN);
                for (const auto& dd : d) {
                    const int nx = x + dd[0], ny = y + dd[1];
                    if (nx >= 0 && nx < kN && ny >= 0 && ny < kN && isSet[(size_t)ny * kN + nx]) continue;
                    const s0sites::Column& g = c.gen(kMid - kHalf + nx, kMid - kHalf + ny);
                    const double bed = base0 + g.bedUm * 1e-6;
                    if (nx >= 0 && nx < kN && ny >= 0 && ny < kN) { if (bed < adjIn) { adjIn = bed; adjInX = nx; adjInY = ny; } }
                    else if (bed < adjOut) { adjOut = bed; adjOutX = nx; adjOutY = ny; }
                }
            }
            for (int y = -70; y < kN + 70; ++y)
                for (int x = -70; x < kN + 70; ++x) {
                    const s0sites::Column& g = c.gen(kMid - kHalf + x, kMid - kHalf + y);
                    if (x >= -8 && x < kN + 8 && y >= -8 && y < kN + 8 && (x < 0 || x >= kN || y < 0 || y >= kN)) {
                        const double bed = base0 + g.bedUm * 1e-6;
                        if (bed < ring) { ring = bed; ringX = x; ringY = y; }
                    }
                    const bool inSet = x >= 0 && x < kN && y >= 0 && y < kN && isSet[(size_t)y * kN + x];
                    if (!inSet && g.depthUm > kWet) {
                        const double surf = base0 + (g.bedUm + g.depthUm) * 1e-6;
                        if (surf < wetSurfLo) { wetSurfLo = surf; wetLoX = x; wetLoY = y; }
                        if (surf > wetSurfHi) { wetSurfHi = surf; wetHiX = x; wetHiY = y; }
                    }
                }
            printf("LAKECAUSE sill: adjacent non-set bed inside %.4f m at %d,%d; outside %.4f m at %d,%d; ring 1..8 bed %.4f m at %d,%d; non-set wet generated surface min %.4f m at %d,%d, max %.4f m at %d,%d\n",
                   adjIn < 1e8 ? adjIn : 0.0, adjInX, adjInY, adjOut < 1e8 ? adjOut : 0.0, adjOutX, adjOutY,
                   ring < 1e8 ? ring : 0.0, ringX, ringY, wetSurfLo < 1e8 ? wetSurfLo : 0.0, wetLoX, wetLoY, wetSurfHi > -1e8 ? wetSurfHi : 0.0, wetHiX, wetHiY);
        }
        if (getenv("S0DIAG_FEEDLAKE") && cases && n == 0) {
            // Fed counterpart of the unfed run above: Site::Build reads S0DIAG_FEED at build time.
            setenv("S0DIAG_FEED", "1", 1);
            auto w2 = std::make_unique<s0world::World>(s0world::PlanetMaker(), c.js);
            Ready(c, *w2, home);
            const Snap fed0 = Take(c, *w2, 0);
            Inflow(c, *w2, "fed t=0");
            Run(c, *w2, home, 4800);
            const Snap fed = Take(c, *w2, 4800);
            River(c, fed0, fed);
            unsetenv("S0DIAG_FEED");
            const auto lakeRise = [&](const char* what, const Snap& a, const Snap& b) {
                int cols = 0;
                double sum = 0.0, hi = -1e9, lo = 1e9, v0 = 0.0, v = 0.0;
                for (int y = 0; y < kN; ++y)
                    for (int x = 0; x < kN; ++x) {
                        float level = 0.0f, outside = 0.0f;
                        if (!f.rivers()->lakeAt(c.dirAt({ (float)(x - kHalf), (float)(y - kHalf) }), level, outside) ||
                            outside >= RiverNetwork::kLakeMargin) continue;
                        const size_t q = (size_t)y * kN + x;
                        v0 += a.c[q].um * 1e-6;
                        v += b.c[q].um * 1e-6;
                        if (a.c[q].um <= kWet) continue; // columns that were lake water at the start
                        const double delta = SurfM(c, b, q) - SurfM(c, a, q);
                        hi = std::max(hi, delta);
                        lo = std::min(lo, delta);
                        sum += delta;
                        ++cols;
                    }
                printf("FEEDLAKE %s: wet lake cols %d, surface change mean %.4f m, max %.4f, min %.4f; lake water %.1f -> %.1f m3; window total %+.1f m3, "
                       "sourced %+.1f m3, err %lld um\n", what, cols, cols ? sum / cols : 0.0, cols ? hi : 0.0, cols ? lo : 0.0, v0, v,
                       (b.total - a.total) * 1e-6, (b.l.sourced - a.l.sourced) * 1e-6, (long long)b.err);
            };
            // surface over the same columns in every snapshot: the generator's lake water (no river)
            std::vector<size_t> gl;
            double genLevel = 0.0;
            for (int y = 0; y < kN; ++y)
                for (int x = 0; x < kN; ++x) {
                    float level = 0.0f, outside = 0.0f;
                    const s0sites::Column& g = c.gen(kMid - kHalf + x, kMid - kHalf + y);
                    if (g.depthUm <= kWet || g.flow != s0sites::Flow::None ||
                        !f.rivers()->lakeAt(c.dirAt({ (float)(x - kHalf), (float)(y - kHalf) }), level, outside) || outside >= RiverNetwork::kLakeMargin) continue;
                    gl.push_back((size_t)y * kN + x);
                    genLevel += (double)(snaps[0].floorM - f.radius) + (g.bedUm + g.depthUm) * 1e-6;
                }
            if (!gl.empty()) {
                const auto at = [&](const char* what, const Snap& s) {
                    double sum = 0.0, v = 0.0;
                    int wet = 0;
                    for (const size_t q : gl) {
                        v += s.c[q].um * 1e-6;
                        if (s.c[q].um <= kWet) continue;
                        sum += SurfM(c, s, q);
                        ++wet;
                    }
                    printf("FEEDLAKE level %s: generated %.4f m over %zu cols; now %.4f m over %d wet, water %.1f m3\n", what, genLevel / gl.size(),
                           gl.size(), wet ? sum / wet : 0.0, wet, v);
                };
                at("unfed t=0", snaps.front());
                for (size_t k = 1; k < snaps.size(); ++k) at(("unfed t=" + std::to_string(snaps[k].tick)).c_str(), snaps[k]);
                at("fed t=0", fed0);
                at("fed t=4800", fed);
            }
            lakeRise("unfed", snaps.front(), snaps.back());
            lakeRise("fed", fed0, fed);
            sc.check("feedlake diagnostic printed", true);
        }
        Inflow(c, *w, "t=4800");
        if (cases) Mids(c, picks[n], snaps);
        Detail(c, snaps, dried1200);
    }
}

} // namespace

SCENARIO("diag/s0-beach") {
    s.tags = { "water" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 3500.0;
    s.record = false;
    s.step("beaches", 3000.0, [](ScenarioCtx& c) {
        Diag(c);
        return true;
    });
}
