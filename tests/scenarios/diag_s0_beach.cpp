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
#include "bodies.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <map>
#include <queue>
#include <memory>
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
struct Pick { Vector3 dir; const char* kind; std::string info; std::vector<Vector3> mid; std::vector<int> midM; };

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
    f.rivers()->forEachLink([&](const RiverNetwork::Link& l) {
        if (l.inLake) return;
        Lk k{ l.a, l.b, l.la, l.lb, l.wa, l.wb, l.da, l.db };
        if (k.lb > k.la) { std::swap(k.a, k.b); std::swap(k.la, k.lb); std::swap(k.wa, k.wb); std::swap(k.da, k.db); }
        ls.push_back(k);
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
        MidPoints(f, ls, k, t, p);
        out.push_back(p);
    }
    return out;
}

// (#6865 sea) ---------------------------------------------------------------------------------------------
P ToP(const Ctx& c, Vector3 d) {
    const float u = Vector3DotProduct(d, c.an.up);
    return { Vector3DotProduct(d, c.an.east) / u * c.f->radius, Vector3DotProduct(d, c.an.north) / u * c.f->radius };
}
uint64_t Fnv(uint64_t h, int64_t v) {
    for (int k = 0; k < 8; ++k) h = (h ^ (uint8_t)(v >> (8 * k))) * 1099511628211ull;
    return h;
}
void Hashes(Ctx& c, s0world::World& w, const char* when) {
    const s0sites::Site* site = w.site();
    uint64_t h = 1469598103934665603ull;
    int64_t rate = 0;
    const auto src = site->sources();
    for (const auto& q : src) { h = Fnv(Fnv(Fnv(h, q.i), q.j), q.rate); rate += q.rate; }
    printf("HASH %s %s: %zu sources %.4f m3/s src %016llx saved %016llx\n", c.tag.c_str(), when, src.size(), rate * 1e-9,
           (unsigned long long)h, (unsigned long long)site->savedHash());
}
// where the river columns under half their start depth are
void Low(Ctx& c, const Snap& a, const Snap& s) {
    int n = 0, sea = 0, tidal = 0, bins[5] = {}, blk[8][8] = {}, shallow = 0;
    int x0 = 999, x1 = -999, y0 = 999, y1 = -999;
    double d0 = 0;
    for (int y = 0; y < kN; ++y)
        for (int x = 0; x < kN; ++x) {
            const size_t q = (size_t)y * kN + x;
            const s0sites::Column& g = c.gen(kMid - kHalf + x, kMid - kHalf + y);
            if (a.c[q].um <= 100000 || g.flow == s0sites::Flow::None || s.c[q].um >= a.c[q].um / 2) continue;
            ++n;
            d0 += a.c[q].um * 1e-6;
            shallow += a.c[q].um < 300000;
            const double surf = SurfM(c, a, q);
            tidal += surf < 0.1;
            x0 = std::min(x0, x - kHalf), x1 = std::max(x1, x - kHalf), y0 = std::min(y0, y - kHalf), y1 = std::max(y1, y - kHalf);
            const int r = std::max(std::abs(x - kHalf), std::abs(y - kHalf));
            ++bins[std::min(4, r / 26)];
            ++blk[y / 32][x / 32];
            bool nearSea = false;
            for (int dy = -8; dy <= 8 && !nearSea; ++dy)
                for (int dx = -8; dx <= 8; ++dx) {
                    const s0sites::Column& o = c.gen(kMid - kHalf + x + dx, kMid - kHalf + y + dy);
                    if (o.flow == s0sites::Flow::None && o.depthUm > 0 && std::fabs(a.floorM - c.f->radius + (o.bedUm + o.depthUm) * 1e-6) < 0.02) { nearSea = true; break; }
                }
            sea += nearSea;
        }
    printf("LOW %s t=%d: %d cols under half (mean start depth %.2f m, %d started under 0.3 m); within 8 m of sea %d, start surface < 0.1 m %d; "
           "x %d..%d y %d..%d (m from centre); by chebyshev radius 0-25/26-51/52-77/78-103/104-128: %d %d %d %d %d\n",
           c.tag.c_str(), s.tick, n, n ? d0 / n : 0.0, shallow, sea, tidal, x0, x1, y0, y1, bins[0], bins[1], bins[2], bins[3], bins[4]);
    for (int j = 7; j >= 0; --j)
        printf("LOWMAP %s y%+4d: %4d %4d %4d %4d %4d %4d %4d %4d\n", c.tag.c_str(), j * 32 - kHalf, blk[j][0], blk[j][1], blk[j][2], blk[j][3],
               blk[j][4], blk[j][5], blk[j][6], blk[j][7]);
}

// generated river columns over 10 cm within `reach` m of the centre
struct Col { int i, j; };
std::vector<Col> RiverCols(Ctx& c, int reach) {
    std::vector<Col> out;
    for (int j = kMid - reach; j < kMid + reach; ++j)
        for (int i = kMid - reach; i < kMid + reach; ++i) {
            const s0sites::Column& g = c.gen(i, j);
            if (g.flow != s0sites::Flow::None && g.depthUm > 100000) out.push_back({ i, j });
        }
    return out;
}
struct Lv { int64_t um = -1; double level = 0; };
void Levels(Ctx& c, s0world::World& w, const std::vector<Col>& cols, std::vector<Lv>& out) {
    const s0sites::Site* site = w.site();
    const double floor = w.view().floorRadius - c.f->radius;
    out.assign(cols.size(), {});
    for (size_t k = 0; k < cols.size(); ++k) {
        int64_t um, bed;
        if (site->columnWater(cols[k].i, cols[k].j, um, bed)) out[k] = { um, floor + (bed + um) * 1e-6 };
    }
}

// walk from the centre 200 m up the river, back, 200 m down and back; the change of level of each river column tick by tick
void Walk(Ctx& c, s0world::World& w, const Pick& pk) {
    const P up = ToP(c, pk.mid.back());
    const float len = std::hypot(up.x, up.y);
    const P u{ up.x / len, up.y / len };
    const std::vector<Col> cols = RiverCols(c, 340);
    std::vector<Lv> prev, now;
    Levels(c, w, cols, prev);
    const std::vector<Lv> first = prev;
    int moves = w.site()->moves();
    double worstSwap = 0, worstOther = 0;
    int overSwap = 0, overOther = 0;
    // [loaded in the window before and after][swap]
    double w2[2][2] = {};
    int o2[2][2] = {};
    std::vector<char> was(cols.size(), 0), is(cols.size(), 0);
    for (size_t k = 0; k < cols.size(); ++k) was[k] = w.site()->loaded(cols[k].i, cols[k].j);
    int64_t worstErr = 0;
    const float stops[] = { 200.0f, 0.0f, -200.0f, 0.0f };
    float at = 0.0f;
    int tick = 0;
    for (const float to : stops) {
        int legMoves = w.site()->moves();
        while (std::fabs(to - at) > 0.01f) {
            at += std::clamp(to - at, -0.125f, 0.125f);
            Step(c, w, { u.x * at, u.y * at });
            ++tick;
            Levels(c, w, cols, now);
            const bool swapped = w.site()->moves() != moves;
            moves = w.site()->moves();
            worstErr = std::max<int64_t>(worstErr, std::llabs(w.site()->massErrorUm()));
            for (size_t k = 0; k < cols.size(); ++k) {
                is[k] = w.site()->loaded(cols[k].i, cols[k].j);
                if (prev[k].um <= 100000 || now[k].um < 0) continue;
                const double d = std::fabs(now[k].level - prev[k].level);
                const int in = was[k] && is[k];
                w2[in][swapped] = std::max(w2[in][swapped], d);
                if (d > 0.05) {
                    if (++o2[in][swapped] <= 4 && in)
                        printf("JUMP %s IN tick %d at %+.0f m %s: %.3f m at (%d, %d) window (%d, %d), depth %.3f -> %.3f\n", c.tag.c_str(), tick, at,
                               swapped ? "swap" : "no swap", d, cols[k].i - kMid, cols[k].j - kMid, cols[k].i - w.view().originX, cols[k].j - w.view().originY,
                               prev[k].um * 1e-6, now[k].um * 1e-6);
                }
            }
            was = is;
            double most = 0;
            size_t mk = 0;
            for (size_t k = 0; k < cols.size(); ++k)
                if (prev[k].um > 100000 && now[k].um >= 0 && std::fabs(now[k].level - prev[k].level) > most) most = std::fabs(now[k].level - prev[k].level), mk = k;
            (swapped ? worstSwap : worstOther) = std::max(swapped ? worstSwap : worstOther, most);
            if (most > 0.05) {
                ++(swapped ? overSwap : overOther);
                if ((swapped ? overSwap : overOther) <= 5)
                    printf("JUMP %s tick %d at %+.0f m %s: %.3f m at (%d, %d), depth %.3f -> %.3f\n", c.tag.c_str(), tick, at, swapped ? "swap" : "no swap",
                           most, cols[mk].i - kMid, cols[mk].j - kMid, prev[mk].um * 1e-6, now[mk].um * 1e-6);
            }
            prev = now;
        }
        int wet = 0, low = 0, off = 0;
        double worst = 0;
        for (size_t k = 0; k < cols.size(); ++k)
            if (first[k].um > 100000 && now[k].um >= 0 && w.site()->loaded(cols[k].i, cols[k].j)) {
                const double d = std::fabs(now[k].level - first[k].level);
                worst = std::max(worst, d);
                off += d > 0.05;
            }
        printf("OFF %s end of leg %+.0f m: loaded river cols over 0.05 m from start %d, worst %.3f m; unsteady %d stale %d\n", c.tag.c_str(), to, off, worst,
               w.site()->unsteadyBuilds(), w.site()->staleBuilds());
        for (size_t k = 0; k < cols.size(); ++k)
            if (first[k].um > 100000 && now[k].um >= 0) ++wet, low += now[k].um <= kWet;
        printf("LEG %s to %+.0f m: swaps %d, rate %.4f m3/s in %zu sources, river cols known %d dry %d\n", c.tag.c_str(), to, w.site()->moves() - legMoves,
               w.site()->sourceRateMm3s() * 1e-9, w.site()->sources().size(), wet, low);
        fflush(stdout);
    }
    printf("WALK %s: %d ticks, %d swaps, worst level change in a tick: swap %.3f m (%d swaps over 0.05), other %.3f m (%d ticks over 0.05); mass err worst %lld um, "
           "worstMove %lld um; river cols %zu\n", c.tag.c_str(), tick, w.site()->moves(), worstSwap, overSwap, worstOther, overOther, (long long)worstErr,
           (long long)w.site()->worstMoveErrorUm(), cols.size());
    for (int in = 0; in < 2; ++in)
        for (int sw = 0; sw < 2; ++sw)
            printf("WALKIN %s %s %s: worst %.3f m, %d column-ticks over 0.05\n", c.tag.c_str(), in ? "loaded" : "not loaded", sw ? "swap" : "no swap", w2[in][sw], o2[in][sw]);
    for (int t = 1; t <= 4800; ++t) {
        Step(c, w, {});
        if (t % 1200) continue;
        Levels(c, w, cols, now);
        int off = 0, dry = 0;
        double worst = 0;
        for (size_t k = 0; k < cols.size(); ++k)
            if (first[k].um > 100000 && now[k].um >= 0 && w.site()->loaded(cols[k].i, cols[k].j)) {
                const double d = std::fabs(now[k].level - first[k].level);
                worst = std::max(worst, d);
                off += d > 0.05;
                dry += now[k].um <= kWet;
            }
        printf("OFF %s standing %d ticks after the walk: loaded river cols over 0.05 m from start %d, worst %.3f m, dry %d; unsteady %d\n", c.tag.c_str(), t, off,
               worst, dry, w.site()->unsteadyBuilds());
    }
    Hashes(c, w, "end of walk");
}

void SaveLoad(Ctx& c, std::unique_ptr<s0world::World>& w, P home) {
    Run(c, *w, home, 1200);
    const std::vector<Col> cols = RiverCols(c, 128);
    std::vector<Lv> a, b;
    Levels(c, *w, cols, a);
    const int64_t total = w->site()->totalUm();
    s0world::Saved out;
    w->Save(out);
    out.finish();
    // the control: the same world 1200 ticks on with no load
    for (int n = 0; n < 1200; ++n) Step(c, *w, home);
    std::vector<Lv> later;
    Levels(c, *w, cols, later);
    const int64_t laterTotal = w->site()->totalUm();
    {
        double most = 0;
        int over = 0;
        for (size_t k = 0; k < cols.size(); ++k)
            if (a[k].um > 100000 && later[k].um >= 0) most = std::max(most, std::fabs(a[k].level - later[k].level)), over += std::fabs(a[k].level - later[k].level) > 0.05;
        printf("LOAD %s control (no load) 1200 ticks on: worst %.3f m, %d cols over 0.05; total %+.3f m3\n", c.tag.c_str(), most, over, (laterTotal - total) * 1e-6);
    }
    w = std::make_unique<s0world::World>(s0world::PlanetMaker(), c.js);
    w->Restore(std::move(out));
    Ready(c, *w, home);
    auto cmp = [&](const char* when) {
        Levels(c, *w, cols, b);
        double most = 0;
        int over = 0;
        for (size_t k = 0; k < cols.size(); ++k)
            if (a[k].um > 100000 && b[k].um >= 0) {
                const double d = std::fabs(a[k].level - b[k].level);
                most = std::max(most, d);
                over += d > 0.05;
            }
        printf("LOAD %s %s: worst level change %.3f m, %d cols over 0.05 of %zu; total %+.3f m3; err %lld um; rate %.4f m3/s\n", c.tag.c_str(), when, most, over,
               cols.size(), (w->site()->totalUm() - total) * 1e-6, (long long)w->site()->massErrorUm(), w->site()->sourceRateMm3s() * 1e-9);
    };
    cmp("first window");
    for (int n = 0; n < 1200; ++n) Step(c, *w, home);
    cmp("1200 ticks on");
    a = later;
    cmp("1200 ticks on against the control (total still against the save)");
}

void Dam(Ctx& c, s0world::World& w, const Pick& pk, P home) {
    Run(c, w, home, 600);
    const P at = ToP(c, pk.mid[1]), a = ToP(c, pk.mid[0]), b = ToP(c, pk.mid[2]);
    const float len = std::hypot(b.x - a.x, b.y - a.y);
    const float fx = (b.x - a.x) / len, fy = (b.y - a.y) / len; // along the river
    std::vector<Col> cols;
    const float half = getenv("S0DAM_W") ? (float)atoi(getenv("S0DAM_W")) : 40.0f;
    for (float t = -half; t <= half; t += 0.5f)
        for (float s = -1.5f; s <= 1.5f; s += 0.5f) {
            const Col k{ kMid + (int)std::floor(at.x - fy * t + fx * s), kMid + (int)std::floor(at.y + fx * t + fy * s) };
            if (std::none_of(cols.begin(), cols.end(), [&](const Col& o) { return o.i == k.i && o.j == k.j; })) cols.push_back(k);
        }
    int64_t top = 0;
    for (const Col& k : cols) {
        const s0sites::Column& g = c.gen(k.i, k.j);
        if (g.flow != s0sites::Flow::None) top = std::max<int64_t>(top, g.bedUm + g.depthUm);
    }
    top += getenv("S0DAM_M") ? atoi(getenv("S0DAM_M")) * 1000000 : 3000000;
    std::vector<swe::ColumnRock> rock;
    for (const Col& k : cols) {
        swe::ColumnRock r;
        r.i = k.i, r.j = k.j;
        r.solid = { { 0, std::max<int64_t>(top, c.gen(k.i, k.j).bedUm) } };
        rock.push_back(r);
    }
    // river columns 10 m or more downstream of the dam
    std::vector<Col> down;
    for (const Col& k : RiverCols(c, 128))
        if ((k.i - kMid - at.x) * fx + (k.j - kMid - at.y) * fy < -10.0f && std::hypot(k.i - kMid - at.x, k.j - kMid - at.y) < 60.0f) down.push_back(k);
    std::vector<Lv> first, now;
    Levels(c, w, down, first);
    w.SetColumns(*c.body, swe::RockOf::Ground, rock);
    for (int t = 0; t <= 4800; ++t) {
        if (t % 600 == 0) {
            w.Wait();
            Levels(c, w, down, now);
            double v0 = 0, v = 0;
            int dry = 0;
            for (size_t k = 0; k < down.size(); ++k) v0 += first[k].um * 1e-6, v += now[k].um * 1e-6, dry += now[k].um <= kWet;
            int64_t um = 0, bed = 0;
            const P m = ToP(c, pk.mid[0]);
            w.site()->columnWater(kMid + (int)std::floor(m.x), kMid + (int)std::floor(m.y), um, bed);
            printf("DAM %s t=%d: %zu dam cols; river cols 10-60 m downstream %zu, dry %d, water %.1f -> %.1f m3; 20 m mid depth %.3f; err %lld um\n",
                   c.tag.c_str(), t, cols.size(), down.size(), dry, v0, v, um * 1e-6, (long long)w.site()->massErrorUm());
            // where the water behind stands, and what is still put in below the dam
            double high = -1e9;
            for (const Col& k : cols) {
                const int i = k.i - (int)std::lround(fx * 3.0f), j = k.j - (int)std::lround(fy * 3.0f); // 3 m downstream
                int64_t u = 0, bd = 0;
                if (w.site()->columnWater(i, j, u, bd) && u > 100000) high = std::max(high, (double)(bd + u));
            }
            double upTop = -1e9;
            for (const Col& k : cols) {
                const int i = k.i + (int)std::lround(fx * 3.0f), j = k.j + (int)std::lround(fy * 3.0f); // 3 m upstream
                int64_t u = 0, bd = 0;
                if (w.site()->columnWater(i, j, u, bd) && u > 100000) upTop = std::max(upTop, (double)(bd + u));
            }
            int64_t below = 0, above = 0;
            for (const auto& q : w.site()->sources())
                ((q.i - kMid - at.x) * fx + (q.j - kMid - at.y) * fy < 0.0f ? below : above) += q.rate;
            printf("DAM %s t=%d: crest %.2f m, water 3 m behind up to %.2f, 3 m below up to %.2f; sources upstream of the dam line %.3f, downstream %.3f m3/s\n",
                   c.tag.c_str(), t, top * 1e-6, upTop * 1e-6, high * 1e-6, above * 1e-9, below * 1e-9);
            fflush(stdout);
        }
        Step(c, w, home);
    }
}

// (#6865 round) the live run after going live, against the state at going live
void Live(Ctx& c, s0world::World& w, P home) {
    Ready(c, w, home);
    const Snap a = Take(c, w, 0);
    std::vector<char> sea((size_t)kN * kN, 0), slow((size_t)kN * kN, 0);
    for (int y = 0; y < kN; ++y)
        for (int x = 0; x < kN; ++x) {
            const size_t q = (size_t)y * kN + x;
            const s0sites::Column& g = c.gen(kMid - kHalf + x, kMid - kHalf + y);
            sea[q] = g.flow == s0sites::Flow::None && g.depthUm > 0 && std::fabs(a.floorM - c.f->radius + (g.bedUm + g.depthUm) * 1e-6) < 0.02;
            slow[q] = c.tag.find("3107259287 mouth") != std::string::npos && x < 32 && y >= 224;
        }
    printf("LIVEB %s: build %.0f ms, settle ticks %d (%d 3D), late %d, rate %.4f, saved %016llx\n", c.tag.c_str(), w.site()->lastBuildMs(),
           w.site()->lastSettleTicks(), w.site()->lastTicks3D(), (int)w.site()->lastLate(), w.site()->sourceRateMm3s() * 1e-9, (unsigned long long)w.site()->savedHash());
    auto seaOff = [&](const Snap& s, double& worst, int& over, double& mean) {
        worst = mean = 0; over = 0; int n = 0;
        for (size_t q = 0; q < s.c.size(); ++q) {
            if (!sea[q] || s.c[q].um <= kWet) continue;
            const double m = SurfM(c, s, q);
            mean += m; ++n; over += std::fabs(m) > 0.05; if (std::fabs(m) > std::fabs(worst)) worst = m;
        }
        if (n) mean /= n;
    };
    double worst, mean; int over;
    seaOff(a, worst, over, mean);
    printf("LSEA %s t=0: worst %.3f m, %d over 0.05, mean %.4f\n", c.tag.c_str(), worst, over, mean);
    std::vector<int64_t> most((size_t)kN * kN, 0);
    std::vector<char> dry((size_t)kN * kN, 0);
    Snap prev = a;
    int at = 0;
    while (at < 4800) {
        const int step = at < 200 ? 10 : 200;
        for (int k = 0; k < step; ++k) Step(c, w, home);
        at += step;
        Snap s = Take(c, w, at);
        for (size_t q = 0; q < s.c.size(); ++q) {
            if (sea[q]) continue;
            most[q] = std::max<int64_t>(most[q], std::llabs((long long)(s.c[q].um - a.c[q].um)));
            dry[q] |= a.c[q].um > 100000 && s.c[q].um <= kWet;
        }
        if (at <= 200) {
            seaOff(s, worst, over, mean);
            double jump = 0;
            for (size_t q = 0; q < s.c.size(); ++q)
                if (sea[q] && s.c[q].um > kWet && prev.c[q].um > kWet) jump = std::max(jump, std::fabs(SurfM(c, s, q) - SurfM(c, prev, q)));
            printf("LSEA %s t=%d: worst %.3f m, %d over 0.05, mean %.4f, most moved in 10 ticks %.3f m\n", c.tag.c_str(), at, worst, over, mean, jump);
        }
        prev = std::move(s);
        if (at == 200 || at == 1200 || at == 2400 || at == 4800) {
            int n = 0, nS = 0, d = 0, dS = 0; int64_t top = 0, topS = 0; size_t where = 0;
            for (size_t q = 0; q < most.size(); ++q) {
                if (slow[q]) { nS += most[q] > 200000; topS = std::max(topS, most[q]); dS += dry[q]; continue; }
                n += most[q] > 200000; d += dry[q];
                if (most[q] > top) top = most[q], where = q;
            }
            printf("LIVE %s t<=%d: land+river over 0.2 m %d, worst %.3f m at (%d, %d), new dry %d | slow box: over 0.2 %d, worst %.3f, dry %d | err %lld um\n",
                   c.tag.c_str(), at, n, top * 1e-6, (int)(where % kN), (int)(where / kN), d, nS, topS * 1e-6, dS, (long long)prev.err);
            fflush(stdout);
        }
    }
}

void Time(Ctx& c, P home) {
    const int runs = getenv("S0RUNS") ? atoi(getenv("S0RUNS")) : 1;
    for (int n = 0; n < runs; ++n) {
        auto w = std::make_unique<s0world::World>(s0world::PlanetMaker(), c.js);
        const auto t0 = std::chrono::steady_clock::now();
        Ready(c, *w, home);
        const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count(); // wall-clock: timing metric
        printf("HASHT %s %s saved %016llx\n", c.tag.c_str(), getenv("S0OLD") ? "old" : "new", (unsigned long long)w->site()->savedHash());
        printf("TIME %s run %d: first window wall %.0f ms, build %.0f ms, settle ticks %d (%d 3D), late %d, rate %.4f\n", c.tag.c_str(), n, ms,
               w->site()->lastBuildMs(), w->site()->lastSettleTicks(), w->site()->lastTicks3D(), (int)w->site()->lastLate(), w->site()->sourceRateMm3s() * 1e-9);
        fflush(stdout);
    }
}

// (#6865 moved) walk from `from` towards `to` (metres), holding while a move's build is on its way; the live window ticks at 40 Hz
void Move(Ctx& c, P from, P to, int want, const char* leg) {
    auto w = std::make_unique<s0world::World>(s0world::PlanetMaker(), c.js);
    Ready(c, *w, from);
    printf("LEG %s %s: first window at (%d,%d), rate %.2f m3/s\n", c.tag.c_str(), leg, w->view().originX, w->view().originY, w->site()->sourceRateMm3s() * 1e-9);
    const float len = std::hypot(to.x - from.x, to.y - from.y);
    const P u{ (to.x - from.x) / len, (to.y - from.y) / len };
    P at = from;
    int done = 0, unsteady = 0, moves = w->site()->moves();
    float walked = 0;
    while (done < want && walked < 400.0f) {
        const float cx = from.x + (float)(w->view().originX + kHalf - kMid), cy = from.y + (float)(w->view().originY + kHalf - kMid); // the region is centred where the player first was
        if (std::max(std::fabs(at.x - cx), std::fabs(at.y - cy)) < 33.0f) {
            at = { at.x + u.x * 0.15f, at.y + u.y * 0.15f };
            walked += 0.15f;
        }
        Step(c, *w, at);
        std::this_thread::sleep_for(std::chrono::milliseconds(25));
        if (w->site()->moves() != moves || w->site()->unsteadyBuilds() != unsteady) {
            moves = w->site()->moves();
            unsteady = w->site()->unsteadyBuilds();
            ++done;
            printf("LEG %s %s: move %d %s, walked %.0f m, load ", c.tag.c_str(), leg, done, unsteady ? "(refusals so far)" : "in", walked);
            if (FILE* l = fopen("/proc/loadavg", "r")) { char buf[100] = {}; if (fgets(buf, sizeof buf, l)) printf("%s", buf); fclose(l); }
            printf("LEG unsteady %d stale %d\n", unsteady, w->site()->staleBuilds());
            fflush(stdout);
        }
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

// generated sea columns: their surface over sea level
void Sea(Ctx& c, const Snap& s) {
    int n = 0;
    double sum = 0, most = -1e9;
    for (int y = 0; y < kN; ++y)
        for (int x = 0; x < kN; ++x) {
            const size_t q = (size_t)y * kN + x;
            const s0sites::Column& g = c.gen(kMid - kHalf + x, kMid - kHalf + y);
            if (g.flow != s0sites::Flow::None || g.depthUm <= 0 || std::fabs(s.floorM - c.f->radius + (g.bedUm + g.depthUm) * 1e-6) >= 0.02 || s.c[q].um <= kWet) continue;
            const double m = SurfM(c, s, q);
            ++n, sum += m, most = std::max(most, m);
        }
    printf("SEA %s t=%d: %d cols, mean over level %.4f m, most %.4f m; sunk %.1f m3\n", c.tag.c_str(), s.tick, n, n ? sum / n : 0.0, n ? most : 0.0, s.l.seaSunk * 1e-6);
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

void Diag(ScenarioCtx& sc) {
    const PlanetField& f = *sc.field;
    JobSystem js(8);
    const char* cases = getenv("S0DIAG_CASES");
    std::vector<Pick> picks;
    std::vector<Coast> coasts;
    if (cases) {
        picks = Picks(f, cases);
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
        const std::string mode = getenv("S0SEA") ? getenv("S0SEA") : "gain";
        if (mode == "time") { Time(c, home); continue; }
        if (mode == "move") {
            const P up = ToP(c, picks[n].mid.back()); // 100 m upstream of the centre (or as far as the river data goes)
            const float l = std::hypot(up.x, up.y);
            const P u{ up.x / l, up.y / l };
            const char* leg = getenv("S0LEG") ? getenv("S0LEG") : "up";
            if (std::string(leg) == "down") Move(c, { u.x * 130.0f, u.y * 130.0f }, { -u.x * 100.0f, -u.y * 100.0f }, 3, "down");
            else Move(c, home, { u.x * 200.0f, u.y * 200.0f }, 3, "up");
            continue;
        }
        auto w = std::make_unique<s0world::World>(s0world::PlanetMaker(), c.js);
        if (mode == "live") { Live(c, *w, home); continue; }
        Ready(c, *w, home);
        Hashes(c, *w, "t=0");
        if (mode == "walk") { Walk(c, *w, picks[n]); continue; }
        if (mode == "save") { SaveLoad(c, w, home); continue; }
        if (mode == "dam") { Dam(c, *w, picks[n], home); continue; }
        std::vector<Snap> snaps{ Take(c, *w, 0) };
        std::vector<char> dried1200;
        Report(c, snaps[0], snaps[0], dried1200);
        Inflow(c, *w, "t=0");
        River(c, snaps[0], snaps[0]);
        Hollow(c, snaps[0]);
        Sea(c, snaps[0]);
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
            Sea(c, snaps.back());
        }
        Inflow(c, *w, "t=4800");
        Hashes(c, *w, "t=4800");
        Low(c, snaps[0], snaps.back());
        if (const char* dir = getenv("S0CMP")) { // the first run writes its end state, the next compares with it
            const std::string path = std::string(dir) + "/s0cmp-" + std::to_string(sc.body->seed) + "-" + std::to_string(n);
            std::vector<int64_t> end;
            for (const auto& k : snaps.back().c) end.push_back((int64_t)k.um);
            if (FILE* in = fopen(path.c_str(), "rb")) {
                std::vector<int64_t> ref(end.size());
                if (fread(ref.data(), 8, ref.size(), in) == ref.size()) {
                    int river = 0, dry = 0, dryRef = 0, onlyDry = 0, off05 = 0, off20 = 0;
                    double worst = 0, sum = 0, sumRef = 0;
                    for (int y = 0; y < kN; ++y)
                        for (int x = 0; x < kN; ++x) {
                            const size_t q = (size_t)y * kN + x;
                            if (c.gen(kMid - kHalf + x, kMid - kHalf + y).flow == s0sites::Flow::None) continue;
                            ++river;
                            const double d = std::fabs((double)(end[q] - ref[q])) * 1e-6;
                            dry += end[q] <= kWet;
                            dryRef += ref[q] <= kWet;
                            onlyDry += end[q] <= kWet && ref[q] > 100000;
                            off05 += d > 0.05;
                            off20 += d > 0.2;
                            worst = std::max(worst, d);
                            sum += end[q] * 1e-6;
                            sumRef += ref[q] * 1e-6;
                        }
                    printf("R CMP %s: river cols %d; dry %d (settled %d), dry here and over 0.1 m settled %d; off over 0.05 m %d, over 0.2 m %d, worst %.3f m; water %.1f (settled %.1f) m3\n",
                           c.tag.c_str(), river, dry, dryRef, onlyDry, off05, off20, worst, sum, sumRef);
                }
                fclose(in);
            } else if (FILE* o = fopen(path.c_str(), "wb")) {
                fwrite(end.data(), 8, end.size(), o);
                fclose(o);
            }
        }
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
