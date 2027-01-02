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

std::vector<char> gOut;
void OffReport(Ctx& c, s0world::World& w, const std::vector<Col>& cols, const std::vector<Lv>& first, const std::vector<Lv>& now, P u, const char* when) {
    int hi[6] = {}, lo[6] = {}, hiD[3] = {}, loD[3] = {}, hiR[4] = {}, loR[4] = {};
    double sum[6] = {}, sumD[3] = {}, sumR[4] = {}, all = 0;
    int n[6] = {}, nD[3] = {}, nR[4] = {}, tot = 0, high = 0, low = 0;
    int nE[2] = {}, hiE[2] = {}, loE[2] = {}, nV[4] = {}, hiV[4] = {}, loV[4] = {};
    double sumE[2] = {}, sumV[4] = {};
    std::vector<std::pair<double, size_t>> bad;
    const double sea = 0.0; // levels are over the planet radius, where the sea stands
    for (size_t k = 0; k < cols.size(); ++k) {
        if (first[k].um <= 100000 || now[k].um < 0 || !w.site()->loaded(cols[k].i, cols[k].j)) continue;
        const double d = now[k].level - first[k].level;
        const float along = (float)(cols[k].i - kMid) * u.x + (float)(cols[k].j - kMid) * u.y;
        const int b = along < -100 ? 0 : along < -50 ? 1 : along < 0 ? 2 : along < 50 ? 3 : along < 100 ? 4 : 5;
        const int dep = first[k].um <= 500000 ? 0 : first[k].um <= 1000000 ? 1 : 2;
        const int r = std::max(std::abs(cols[k].i - kMid), std::abs(cols[k].j - kMid));
        const int rad = r < 26 ? 0 : r < 52 ? 1 : r < 78 ? 2 : 3;
        ++tot; all += d; high += d > 0.05; low += d < -0.05;
        {
            const int e = gOut[k] ? 1 : 0;
            ++nE[e]; hiE[e] += d > 0.05; loE[e] += d < -0.05; sumE[e] += d;
            const double over = first[k].level - sea;
            const int v = over <= 0.05 ? 0 : over <= 0.5 ? 1 : over <= 2.0 ? 2 : 3;
            ++nV[v]; hiV[v] += d > 0.05; loV[v] += d < -0.05; sumV[v] += d;
            if (std::fabs(d) > 0.05) bad.push_back({ std::fabs(d), k });
        }
        ++n[b]; sum[b] += d; hi[b] += d > 0.05; lo[b] += d < -0.05;
        ++nD[dep]; sumD[dep] += d; hiD[dep] += d > 0.05; loD[dep] += d < -0.05;
        ++nR[rad]; sumR[rad] += d; hiR[rad] += d > 0.05; loR[rad] += d < -0.05;
    }
    printf("OFFB %s %s: n=%d high=%d low=%d signed-mean=%+.4f m\n", c.tag.c_str(), when, tot, high, low, tot ? all / tot : 0.0);
    const char* ab[6] = { "<-100", "-100..-50", "-50..0", "0..50", "50..100", ">100" };
    for (int b = 0; b < 6; ++b) printf("OFFB %s %s along %s: n=%d high=%d low=%d mean=%+.4f\n", c.tag.c_str(), when, ab[b], n[b], hi[b], lo[b], n[b] ? sum[b] / n[b] : 0.0);
    const char* db[3] = { "<=0.5m", "0.5..1m", ">1m" };
    for (int b = 0; b < 3; ++b) printf("OFFB %s %s depth %s: n=%d high=%d low=%d mean=%+.4f\n", c.tag.c_str(), when, db[b], nD[b], hiD[b], loD[b], nD[b] ? sumD[b] / nD[b] : 0.0);
    for (int b = 0; b < 2; ++b) printf("OFFB %s %s %s: n=%d high=%d low=%d mean=%+.4f\n", c.tag.c_str(), when, b ? "left-window" : "always-loaded", nE[b], hiE[b], loE[b], nE[b] ? sumE[b] / nE[b] : 0.0);
    const char* vb[4] = { "<=0.05", "0.05..0.5", "0.5..2", ">2" };
    for (int b = 0; b < 4; ++b) printf("OFFB %s %s over-sea %s: n=%d high=%d low=%d mean=%+.4f\n", c.tag.c_str(), when, vb[b], nV[b], hiV[b], loV[b], nV[b] ? sumV[b] / nV[b] : 0.0);
    std::sort(bad.rbegin(), bad.rend());
    for (size_t q = 0; q < bad.size(); q += std::max<size_t>(1, bad.size() / 12)) {
        const size_t k = bad[q].second;
        printf("OFFW %s %s #%zu (%d, %d) depth %.3f -> %.3f level-sea %.3f -> %.3f left=%d\n", c.tag.c_str(), when, q, cols[k].i - kMid, cols[k].j - kMid,
               first[k].um * 1e-6, now[k].um * 1e-6, first[k].level - sea, now[k].level - sea, (int)gOut[k]);
    }
    printf("WIN %s %s: origin (%d, %d), %zu sources %.4f m3/s, mass err %lld um\n", c.tag.c_str(), when, w.view().originX, w.view().originY,
           w.site()->sources().size(), w.site()->sourceRateMm3s() * 1e-9, (long long)w.site()->massErrorUm());
    const char* rb[4] = { "<26", "26..51", "52..77", ">77" };
    for (int b = 0; b < 4; ++b) printf("OFFB %s %s radius %s: n=%d high=%d low=%d mean=%+.4f\n", c.tag.c_str(), when, rb[b], nR[b], hiR[b], loR[b], nR[b] ? sumR[b] / nR[b] : 0.0);
}

// (#6913) the one-swap control and the walk's variants
void Vary(Ctx& c, s0world::World& w, const std::vector<Col>& cols, const std::vector<Lv>& first) {
    const char* v = getenv("S0VAR");
    const std::string var = v ? v : "base";
    s0sites::gDiag = {};
    s0sites::gDiag.log = true;
    s0sites::gDiag.depth = var == "depth" || var == "all";
    s0sites::gDiag.depthAll = var == "depthall" || var == "all";
    s0sites::gDiag.seam = var == "seam" || var == "all";
    s0sites::gDiag.inflow = var == "inflow";
    s0sites::gDiag.srcPos = var == "srcpos";
    s0sites::gDiag.vel = var == "vel" || var == "ideal";
    if (var == "ideal") s0sites::gDiag.depthAll = true;
    // every column's settled level, sea and dry ones too
    for (int j = kMid - 340; j < kMid + 340; ++j)
        for (int i = kMid - 340; i < kMid + 340; ++i) {
            int64_t um, bed;
            if (w.site()->columnWater(i, j, um, bed) || um > 0) s0sites::gDiag.start[(uint64_t)j << 32 | (uint32_t)i] = bed + um;
        }
}
// off from the start level within 200 m of p at 0 / 12 / 30 / 60 s; then against the 60 s state
void After(Ctx& c, s0world::World& w, const std::vector<Col>& cols, const std::vector<Lv>& first, const std::vector<char>& cls, P p, const std::string& what) {
    const int at[] = { 0, 480, 1200, 2400 };
    std::vector<Lv> lv[4];
    int t = 0;
    for (int n = 0; n < 4; ++n) {
        for (; t < at[n]; ++t) Step(c, w, p);
        Levels(c, w, cols, lv[n]);
    }
    for (int n = 0; n < 4; ++n)
        for (int ref = 0; ref < 2; ++ref) {
            const std::vector<Lv>& r = ref ? lv[3] : first;
            if (ref && n == 3) continue;
            int tot = 0, off = 0, high = 0, off10 = 0, by[3] = {}, of[3] = {};
            double worst = 0, sum = 0;
            for (size_t k = 0; k < cols.size(); ++k) {
                if (first[k].um <= 100000 || lv[n][k].um < 0 || r[k].um < 0 || !w.site()->loaded(cols[k].i, cols[k].j)) continue;
                if (std::hypot(cols[k].i - kMid - p.x, cols[k].j - kMid - p.y) > 200) continue;
                const double d = lv[n][k].level - r[k].level;
                ++tot, ++of[(int)cls[k]], sum += d;
                worst = std::max(worst, std::fabs(d));
                off10 += std::fabs(d) > 0.1;
                if (std::fabs(d) > 0.05) ++off, high += d > 0, ++by[(int)cls[k]];
            }
            printf("ONE %s t=%d vs %s: off=%d high=%d low=%d over0.1=%d worst=%.3f of %d sum=%+.1f m; carried %d/%d new %d/%d returned %d/%d; mass err %lld\n",
                   what.c_str(), at[n] / 40, ref ? "own60s" : "start", off, high, off - high, off10, worst, tot, sum, by[0], of[0], by[1], of[1], by[2], of[2],
                   (long long)w.site()->massErrorUm());
        }
    fflush(stdout);
}
void OneSwap(Ctx& c, const Pick& pk) {
    const P up = ToP(c, pk.mid.back());
    const float len = std::hypot(up.x, up.y);
    const P u{ up.x / len, up.y / len };
    const std::vector<Col> cols = RiverCols(c, 340);
    const char* v = getenv("S0VAR");
    for (const int dir : { 1, -1 }) {
        s0sites::gDiag = {};
        auto w = std::make_unique<s0world::World>(s0world::PlanetMaker(), c.js);
        Ready(c, *w, {});
        std::vector<Lv> first;
        Levels(c, *w, cols, first);
        Vary(c, *w, cols, first);
        std::vector<char> seen(cols.size(), 0), was(cols.size(), 0), cls(cols.size(), 0);
        for (size_t k = 0; k < cols.size(); ++k) seen[k] = w->site()->loaded(cols[k].i, cols[k].j);
        float at = 0;
        auto swap = [&](int d) { // walk until a window is asked for, stand until it is in
            const int moves = w->site()->moves();
            for (size_t k = 0; k < cols.size(); ++k) was[k] = w->site()->loaded(cols[k].i, cols[k].j);
            for (int n = 0; n < 4000 && w->site()->moves() == moves; ++n) {
                if (!w->site()->building()) at += d * 0.125f;
                Step(c, *w, { u.x * at, u.y * at });
            }
            for (size_t k = 0; k < cols.size(); ++k) {
                const bool is = w->site()->loaded(cols[k].i, cols[k].j);
                cls[k] = was[k] ? 0 : seen[k] ? 2 : 1;
                seen[k] |= is;
            }
            printf("ONE swap at %+.1f m, origin (%d, %d)\n", at, w->view().originX, w->view().originY);
        };
        const std::string tag = std::string(v ? v : "base") + (dir > 0 ? " up" : " down");
        swap(dir);
        After(c, *w, cols, first, cls, { u.x * at, u.y * at }, tag + " new");
        swap(-dir);
        After(c, *w, cols, first, cls, { u.x * at, u.y * at }, tag + " back");
    }
}

// (#6913 PR) the largest DROP of a river column over 1 / 10 / 40 ticks; state 0 never stored, 1 stored (not loaded), 2 loaded
struct Track {
    struct F { std::vector<float> d; std::vector<uint8_t> st, wet; std::vector<double> lv; };
    F ring[41];
    int t = 0;
    double worst[2][4][3] = {}; // [all | within 200 m][stored, loaded, visited, first][1, 10, 40 ticks]
    long long over[2][4][3] = {};
    void step(Ctx& c, s0world::World& w, const std::vector<Col>& cols, P p) {
        const s0sites::Site* site = w.site();
        const double floor = w.view().floorRadius - c.f->radius;
        F& f = ring[t % 41];
        f.st.assign(cols.size(), 0), f.wet.assign(cols.size(), 0), f.lv.assign(cols.size(), 0);
        for (size_t k = 0; k < cols.size(); ++k) {
            int64_t um, bed;
            const bool seen = site->columnWater(cols[k].i, cols[k].j, um, bed);
            f.st[k] = !seen ? 0 : site->loaded(cols[k].i, cols[k].j) ? 2 : 1;
            f.wet[k] = um > 0;
            f.lv[k] = floor + (bed + um) * 1e-6;
        }
        const int ws[3] = { 1, 10, 40 };
        const double lim[3] = { 0.05, 0.075001, 0.35 };
        for (int a = 0; a < 3; ++a) {
            const int n = ws[a];
            if (t < n) continue;
            const F& was = ring[(t - n) % 41];
            for (size_t k = 0; k < cols.size(); ++k) {
                if (!was.wet[k]) continue;
                const double d = was.lv[k] - f.lv[k];
                if (d <= 0.001) continue;
                bool stored = true, loaded = true, seen = true;
                for (int q = 0; q <= n; ++q) {
                    const int st = ring[(t - q) % 41].st[k];
                    stored &= st == 1, loaded &= st == 2, seen &= st != 0;
                }
                const bool first = n == 1 && was.st[k] == 0 && f.st[k] != 0;
                const bool in[4] = { stored, loaded, seen, first };
                const bool near = std::hypot(cols[k].i - kMid - p.x, cols[k].j - kMid - p.y) <= 200;
                for (int r = 0; r < 2; ++r) {
                    if (r && !near) continue;
                    for (int g = 0; g < 4; ++g)
                        if (in[g]) worst[r][g][a] = std::max(worst[r][g][a], d), over[r][g][a] += d > lim[a];
                }
            }
        }
        ++t;
    }
    void print(const std::string& tag, const char* when, int64_t massErr) const {
        const char* gs[4] = { "stored", "loaded", "visited", "firstvisit" };
        for (int r = 0; r < 2; ++r)
            for (int g = 0; g < 4; ++g)
                printf("WALK DROP %s %s %s %s: 1tick %.4f m (%lld over 0.05), 0.25s %.4f m (%lld over 0.075), 1s %.4f m (%lld over 0.35); mass err %lld\n", tag.c_str(), when,
                       r ? "within200" : "all", gs[g], worst[r][g][0], over[r][g][0], worst[r][g][1], over[r][g][1], worst[r][g][2], over[r][g][2], (long long)massErr);
        fflush(stdout);
    }
};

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
    gOut.assign(cols.size(), 0);
    const int ox0 = w.view().originX, oy0 = w.view().originY;
    OffReport(c, w, cols, first, first, u, "start");
    const int walks = getenv("S0WALKS") ? atoi(getenv("S0WALKS")) : 1;
    if (getenv("S0VAR")) Vary(c, w, cols, first);
    if (getenv("S0PROBE")) s0sites::gDiag.probe = true;
    // [all wet | deep as the harness counts]: one-tick changes of river columns outside the window before and after
    double oWorst[2] = {};
    int oOver[2] = {}, oDl[2] = {}, oOther[2] = {}, oNone[2] = {};
    for (int walk = 1; walk <= walks; ++walk) {
    printf("WALKNO %s %d\n", c.tag.c_str(), walk);
    float at = 0.0f;
    int tick = 0;
    auto track = std::make_unique<Track>();
    track->step(c, w, cols, {});
    for (const float to : stops) {
        int legMoves = w.site()->moves();
        while (std::fabs(to - at) > 0.01f) {
            at += std::clamp(to - at, -0.125f, 0.125f);
            s0sites::gDiagW.clear();
            Step(c, w, { u.x * at, u.y * at });
            ++tick;
            track->step(c, w, cols, { u.x * at, u.y * at });
            Levels(c, w, cols, now);
            const bool swapped = w.site()->moves() != moves;
            moves = w.site()->moves();
            worstErr = std::max<int64_t>(worstErr, std::llabs(w.site()->massErrorUm()));
            for (size_t k = 0; k < cols.size(); ++k) {
                is[k] = w.site()->loaded(cols[k].i, cols[k].j);
                if (!is[k]) gOut[k] = 1;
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
            for (size_t k = 0; k < cols.size(); ++k) {
                if (was[k] || is[k] || prev[k].um < 0 || now[k].um < 0 || (prev[k].um == 0 && now[k].um == 0)) continue;
                const double d = std::fabs(now[k].level - prev[k].level);
                const auto f = s0sites::gDiagW.find((uint64_t)cols[k].j << 32 | (uint32_t)cols[k].i);
                for (int deep = 0; deep < 2; ++deep) {
                    if (deep && prev[k].um <= 100000) continue;
                    oWorst[deep] = std::max(oWorst[deep], d);
                    if (d <= 0.05) continue;
                    ++oOver[deep];
                    if (f == s0sites::gDiagW.end()) ++oNone[deep];
                    else if (f->second.river && f->second.dl != 0 && std::llabs(f->second.dl) >= std::llabs(f->second.other)) ++oDl[deep];
                    else ++oOther[deep];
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
            if (getenv("S0DUMP") && (swapped || tick % 200 == 0)) { // (#6913) the end window's columns, loaded or stored, through the walk
                int n[2] = {}, hi[2] = {}, lo[2] = {};
                double sum[2] = {};
                for (size_t k = 0; k < cols.size(); ++k) {
                    const int i = cols[k].i - kMid, j = cols[k].j - kMid;
                    if (i < -112 || i > 143 || j < -160 || j > 95 || first[k].um <= 100000 || now[k].um < 0) continue;
                    const int l = w.site()->loaded(cols[k].i, cols[k].j);
                    const double d = now[k].level - first[k].level;
                    ++n[l], hi[l] += d > 0.05, lo[l] += d < -0.05, sum[l] += d;
                }
                printf("OFF TRACE tick %d at %+.0f m %s origin (%d, %d) sources %zu: loaded n=%d high=%d low=%d sum=%+.1f; stored n=%d high=%d low=%d sum=%+.1f\n",
                       tick, at, swapped ? "swap" : "-", w.view().originX, w.view().originY, w.site()->sources().size(), n[1], hi[1], lo[1], sum[1], n[0], hi[0], lo[0], sum[0]);
                fflush(stdout);
            }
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
        OffReport(c, w, cols, first, now, u, "leg");
        for (size_t k = 0; k < cols.size(); ++k)
            if (first[k].um > 100000 && now[k].um >= 0) ++wet, low += now[k].um <= kWet;
        printf("LEG %s to %+.0f m: swaps %d, rate %.4f m3/s in %zu sources, river cols known %d dry %d\n", c.tag.c_str(), to, w.site()->moves() - legMoves,
               w.site()->sourceRateMm3s() * 1e-9, w.site()->sources().size(), wet, low);
        fflush(stdout);
    }
    printf("WALK %s: %d ticks, %d swaps, worst level change in a tick: swap %.3f m (%d swaps over 0.05), other %.3f m (%d ticks over 0.05); mass err worst %lld um, "
           "worstMove %lld um; river cols %zu\n", c.tag.c_str(), tick, w.site()->moves(), worstSwap, overSwap, worstOther, overOther, (long long)worstErr,
           (long long)w.site()->worstMoveErrorUm(), cols.size());
    for (int deep = 0; deep < 2; ++deep)
        printf("WALKOUT %s outside-window %s: worst %.3f m, %d column-ticks over 0.05 (drain level-down on river column %d, other write %d, no write %d)\n",
               c.tag.c_str(), deep ? "depth>0.1" : "all-wet", oWorst[deep], oOver[deep], oDl[deep], oOther[deep], oNone[deep]);
    for (int in = 0; in < 2; ++in)
        for (int sw = 0; sw < 2; ++sw)
            printf("WALKIN %s %s %s: worst %.3f m, %d column-ticks over 0.05\n", c.tag.c_str(), in ? "loaded" : "not loaded", sw ? "swap" : "no swap", w2[in][sw], o2[in][sw]);
    if (getenv("S0VAR")) {
        std::vector<char> cls(cols.size(), 0);
        After(c, w, cols, first, cls, {}, std::string(getenv("S0VAR")) + " walk-end");
        return;
    }
    auto dump = [&](int t, const std::vector<Lv>& at) { // (#6913) where the columns off their start level are
        for (size_t k = 0; k < cols.size(); ++k)
            if (first[k].um > 100000 && at[k].um >= 0 && w.site()->loaded(cols[k].i, cols[k].j) && std::fabs(at[k].level - first[k].level) > 0.05)
                printf("OFFW DUMP %d %d %d %.3f %.3f %d %d\n", t, cols[k].i - kMid, cols[k].j - kMid, first[k].level, at[k].level - first[k].level,
                       w.view().originX - kMid, w.view().originY - kMid);
    };
    if (getenv("S0DUMP")) { Levels(c, w, cols, now); dump(0, now); fflush(stdout); }
    for (int t = 1; t <= 4800; ++t) {
        Step(c, w, {});
        track->step(c, w, cols, {});
        if (t == 1) track->print(c.tag, "walk", w.site()->massErrorUm());
        if (t == 4800) track->print(c.tag, "walk+stand", w.site()->massErrorUm());
        if (getenv("S0DUMP") && t % 120 == 0) { Levels(c, w, cols, now); dump(t, now); fflush(stdout); if (t == 120) exit(0); }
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
        OffReport(c, w, cols, first, now, u, "standing");
    }
    prev = now;
    }
    if (getenv("S0CTRL")) { // (#6913) the walk's end window reached by one straight step off home, never away from the mouth
        const int dx = w.view().originX - ox0, dy = w.view().originY - oy0;
        const P to{ dx > 0 ? 12.0f : dx < 0 ? -36.0f : 0.0f, dy < 0 ? -36.0f : dy > 0 ? 36.0f : 0.0f };
        auto v = std::make_unique<s0world::World>(s0world::PlanetMaker(), c.js);
        Ready(c, *v, {});
        const float far = std::hypot(to.x, to.y);
        for (float d = 0.125f; d < far; d += 0.125f) Step(c, *v, { to.x * d / far, to.y * d / far });
        for (int t = 0; t < 4800; ++t) Step(c, *v, to);
        std::vector<Lv> ctrl;
        Levels(c, *v, cols, ctrl);
        printf("WIN %s shifted built: origin (%d, %d), walk ended (%d, %d)\n", c.tag.c_str(), v->view().originX, v->view().originY, w.view().originX, w.view().originY);
        OffReport(c, *v, cols, first, ctrl, u, "shifted-vs-start");
        OffReport(c, *v, cols, ctrl, now, u, "walkend-vs-shifted");
    }
    Hashes(c, w, "end of walk");
}

// (#6913) how the wrong level arrives: the walk in lockstep with a window that never moves. Drawn = every river column
// within 130 m of the player, loaded, stored or generated; "vs" only where the control window has it loaded.
struct Dl { double level = 0; bool loaded = false, stored = false; };
void Drawn(Ctx& c, s0world::World& w, const std::vector<Col>& cols, std::vector<Dl>& out) {
    const s0sites::Site* site = w.site();
    const double floor = w.view().floorRadius - c.f->radius;
    out.resize(cols.size());
    for (size_t k = 0; k < cols.size(); ++k) {
        int64_t um, bed;
        const bool got = site->columnWater(cols[k].i, cols[k].j, um, bed);
        const bool in = site->loaded(cols[k].i, cols[k].j);
        out[k] = { floor + (bed + um) * 1e-6, in, got && !in };
    }
}
void Wrong(Ctx& c, s0world::World& w, const Pick& pk) {
    const P up = ToP(c, pk.mid.back());
    const float len = std::hypot(up.x, up.y);
    const P u{ up.x / len, up.y / len };
    const std::vector<Col> cols = RiverCols(c, 340);
    const size_t N = cols.size();
    auto ctl = std::make_unique<s0world::World>(s0world::PlanetMaker(), c.js);
    Ready(c, *ctl, {});
    std::vector<Lv> first;
    Levels(c, w, cols, first);
    if (getenv("S0VAR")) {
        Vary(c, w, cols, first);
        s0sites::gDiag.log = false;
    }
    std::vector<Dl> prev, now, ref;
    Drawn(c, w, cols, prev);
    Drawn(c, *ctl, cols, ref);
    {
        int diff = 0;
        for (size_t k = 0; k < N; ++k) diff += std::fabs(prev[k].level - ref[k].level) > 0.001;
        printf("WR start: %zu river cols, walk vs control over 1 mm: %d\n", N, diff);
    }
    std::vector<int> small(N, 0);
    std::vector<char> big(N, 0);
    std::vector<int> rises;
    struct Seg { // one swap and the ticks until the next
        int n = 0, tick = 0;
        float at = 0;
        double jump[5] = {}; // stayed loaded, came in stored, came in never visited, left, not loaded
        int jumpN[5] = {};
        double btw = 0; // worst one-tick change in the ticks after
        int btwN = 0;
        double vs0 = 0, peak = 0;
        int vs0N = 0, peakN = 0, peakAt = 0, cov = 0, drawn = 0;
        double btwLoaded = 0, btwOut = 0;
    } s;
    auto flush = [&]() {
        printf("WR swap %2d tick %5d at %+4.0f m | swap tick: stay %.3f/%d stored-in %.3f/%d new-in %.3f/%d out %.3f/%d outside %.3f/%d | later ticks: loaded %.3f outside %.3f n=%d | "
               "vs ctl (cov %d/%d): at swap %.3f/%d peak %.3f/%d after %.1f s\n",
               s.n, s.tick, s.at, s.jump[0], s.jumpN[0], s.jump[1], s.jumpN[1], s.jump[2], s.jumpN[2], s.jump[3], s.jumpN[3], s.jump[4], s.jumpN[4],
               s.btwLoaded, s.btwOut, s.btwN, s.cov, s.drawn, s.vs0, s.vs0N, s.peak, s.peakN, s.peakAt / 40.0);
        fflush(stdout);
    };
    int moves = w.site()->moves(), tick = 0, nSwap = 0;
    int64_t err = 0;
    float at = 0.0f;
    double quietWorst = 0; // one-tick change vs the control's own, whole run
    auto one = [&](P p, int after) {
        Step(c, w, p);
        Step(c, *ctl, {});
        ++tick;
        Drawn(c, w, cols, now);
        std::vector<Dl> r2;
        Drawn(c, *ctl, cols, r2);
        const bool swapped = w.site()->moves() != moves;
        moves = w.site()->moves();
        err = std::max<int64_t>(err, std::llabs(w.site()->massErrorUm()));
        if (swapped) {
            if (nSwap) flush();
            s = {};
            s.n = ++nSwap, s.tick = tick, s.at = at;
        }
        int n = 0, cov = 0, drawn = 0, over05 = 0;
        double worst = 0;
        for (size_t k = 0; k < N; ++k) {
            const double d = now[k].level - ref[k].level; (void)d;
            const double vs = std::fabs(now[k].level - r2[k].level);
            const bool near = std::hypot(cols[k].i - kMid - p.x, cols[k].j - kMid - p.y) <= 130;
            const double step = std::fabs(now[k].level - prev[k].level);
            if (near) {
                ++drawn;
                quietWorst = std::max(quietWorst, std::fabs(r2[k].level - ref[k].level));
                if (swapped) {
                    const int cl = prev[k].loaded && now[k].loaded ? 0 : now[k].loaded ? (prev[k].stored ? 1 : 2) : prev[k].loaded ? 3 : 4;
                    s.jump[cl] = std::max(s.jump[cl], step);
                    s.jumpN[cl] += step > 0.05;
                } else {
                    double& m = now[k].loaded ? s.btwLoaded : s.btwOut;
                    m = std::max(m, step);
                    s.btwN += step > 0.05;
                }
                over05 += step > 0.05;
                if (r2[k].loaded) {
                    ++cov;
                    worst = std::max(worst, vs);
                    n += vs > 0.1;
                    if (vs > 0.1 && !big[k]) big[k] = 1, rises.push_back(tick - small[k]);
                }
            }
            if (vs < 0.02 || !r2[k].loaded) small[k] = tick, big[k] = 0;
        }
        if (swapped) s.vs0 = worst, s.vs0N = n, s.cov = cov, s.drawn = drawn;
        if (worst > s.peak) s.peak = worst, s.peakAt = tick - s.tick;
        s.peakN = std::max(s.peakN, n);
        prev = now;
        ref = r2;
        (void)over05;
        (void)after;
    };
    for (const float to : { 200.0f, 0.0f, -200.0f, 0.0f }) {
        while (std::fabs(to - at) > 0.01f) {
            at += std::clamp(to - at, -0.125f, 0.125f);
            one({ u.x * at, u.y * at }, -1);
        }
        printf("WR leg end %+.0f m tick %d\n", to, tick);
    }
    flush();
    auto risesOut = [&](const char* when) {
        std::vector<int> r = rises;
        std::sort(r.begin(), r.end());
        int one1 = 0, s1 = 0, s5 = 0;
        for (int v : r) one1 += v <= 1, s1 += v <= 40, s5 += v <= 200;
        printf("WR rise %s (col went from < 0.02 to > 0.1 m off ctl): %zu events; in 1 tick %d, <= 1 s %d, <= 5 s %d; median %.1f s, p90 %.1f s\n", when, r.size(), one1, s1, s5,
               r.empty() ? 0.0 : r[r.size() / 2] / 40.0, r.empty() ? 0.0 : r[r.size() * 9 / 10] / 40.0);
    };
    risesOut("walk");
    // standing at home after the walk
    double stepMax = 0;
    int stepN = 0;
    for (int t = 0; t <= 4800; ++t) {
        if (t) {
            const std::vector<Dl> was = prev;
            one({}, t);
            for (size_t k = 0; k < N; ++k)
                if (std::hypot(cols[k].i - kMid, cols[k].j - kMid) <= 130) {
                    const double st = std::fabs(prev[k].level - was[k].level);
                    stepMax = std::max(stepMax, st);
                    stepN += st > 0.05;
                }
        }
        if (t == 0 || t == 200 || t == 480 || t == 1200 || t == 2400 || t == 4800) {
            int cov = 0, drawn = 0, n5 = 0, n10 = 0, far10 = 0, low = 0;
            double worst = 0;
            for (size_t k = 0; k < N; ++k) {
                if (std::hypot(cols[k].i - kMid, cols[k].j - kMid) > 130) continue;
                ++drawn;
                if (!ref[k].loaded) continue;
                ++cov;
                const double d = prev[k].level - ref[k].level;
                worst = std::max(worst, std::fabs(d));
                n5 += std::fabs(d) > 0.05;
                n10 += std::fabs(d) > 0.1;
                low += d < -0.1;
                far10 += std::fabs(d) > 0.1 && std::max(std::abs(cols[k].i - kMid), std::abs(cols[k].j - kMid)) > 77;
            }
            printf("WR after %5.1f s: cov %d/%d, off ctl > 0.05 m %d, > 0.1 m %d (low %d, over 77 from centre %d), worst %.3f m; one-tick since last line: max %.3f, col-ticks over 0.05 %d; err %lld\n",
                   t / 40.0, cov, drawn, n5, n10, low, far10, worst, stepMax, stepN, (long long)err);
            stepMax = 0, stepN = 0;
            fflush(stdout);
        }
    }
    printf("WR end: %d swaps, control drift from its start %.3f m, mass err worst %lld um (ctl %lld), origin (%d, %d) ctl (%d, %d)\n", nSwap, quietWorst, (long long)err,
           (long long)ctl->site()->massErrorUm(), w.view().originX, w.view().originY, ctl->view().originX, ctl->view().originY);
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

void Time(Ctx& c, P home) {
    for (int n = 0; n < 6; ++n) {
        auto w = std::make_unique<s0world::World>(s0world::PlanetMaker(), c.js);
        const auto t0 = std::chrono::steady_clock::now();
        Ready(c, *w, home);
        const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count(); // wall-clock: timing metric
        printf("TIME %s run %d: first window wall %.0f ms, build %.0f ms, settle ticks %d (%d 3D), late %d, rate %.4f\n", c.tag.c_str(), n, ms,
               w->site()->lastBuildMs(), w->site()->lastSettleTicks(), w->site()->lastTicks3D(), (int)w->site()->lastLate(), w->site()->sourceRateMm3s() * 1e-9);
        fflush(stdout);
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
        auto w = std::make_unique<s0world::World>(s0world::PlanetMaker(), c.js);
        Ready(c, *w, home);
        Hashes(c, *w, "t=0");
        if (mode == "one") { w.reset(); OneSwap(c, picks[n]); continue; }
        if (mode == "walk") { Walk(c, *w, picks[n]); continue; }
        if (mode == "wrong") { Wrong(c, *w, picks[n]); continue; }
        if (mode == "save") { SaveLoad(c, w, home); continue; }
        if (mode == "dam") { Dam(c, *w, picks[n], home); continue; }
        std::vector<Snap> snaps{ Take(c, *w, 0) };
        std::vector<char> dried1200;
        Report(c, snaps[0], snaps[0], dried1200);
        Inflow(c, *w, "t=0");
        River(c, snaps[0], snaps[0]);
        Hollow(c, snaps[0]);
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
        }
        Inflow(c, *w, "t=4800");
        Hashes(c, *w, "t=4800");
        Low(c, snaps[0], snaps.back());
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
        c.check("beach diag ran (probe prints only)", true);
        return true;
    });
}
