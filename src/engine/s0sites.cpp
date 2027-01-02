#include "s0sites.h"
#include "profiler.h"
#include "s0profile.h"
#include "s0spot.h"
#include "jobsystem.h"
#include "net.h"
#include "utils/logger.h"
#include <raymath.h>
#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h> // checkDepth
#endif

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <deque>
#include <set>
#include <thread>

namespace s0sites {
namespace {

constexpr int32_t kMinSlopeE6 = 1000, kMaxSlopeE6 = 10000;
constexpr int kHeadNear = 3;     // columns: a head this near an edge inflow is that inflow's river
static const char* gDiagWhy = "?";
static struct Lp6913 { int64_t want=0, got=0, put=0, taken=0, calls=0, shortCalls=0, maxTickTake=0; uint64_t tick=~0ull; std::map<uint64_t,int64_t> down; } gLp; // diag (#6913): who writes the store
constexpr int32_t kHeadUm = 1000000; // a channel carved less is a river's head (rivers.cpp: 1 + 0.7 s m, ramped up from a trickle)
constexpr int64_t kMaxOutletE6 = 200000; // an outlet's rating slope * 1e6

uint32_t TileKey(int i, int j) { return ((uint32_t)(j / 16) << 16) | (uint32_t)(i / 16); }
int TileCell(int i, int j) { return (j % 16) * 16 + i % 16; }
double MsSince(std::chrono::steady_clock::time_point t) {
    return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t).count();
}
constexpr float kBuildPriority = 1.0f; // a window build's job and its sampling helpers
constexpr int64_t kCellUm = 1000000; // swe::Config::cellMm and Terrain3::cellUm, as Build leaves them
constexpr uint32_t kCellarKey = 0x80000000u; // (#6427) on a saved tile's key: cellar water follows
constexpr uint32_t kRockKey = 0x40000000u;   // (#6776) on a saved tile's key: rock under its water follows
// (#6427) a column deeper than any water a planet holds, under half of what int32 um holds: water is being made or piled up
constexpr int64_t kDepthAlarmUm = 1000000000;
constexpr int kDepthCheckTicks = 40;

int64_t BedUm(const swe::RockRuns& r) { return r.groundK() * kCellUm + r.share; }
// A column's true bed, r the runs of `solid`: as BedUm, but negative where the ground ends under the box floor and nothing
// stands up from the floor over it. The runs hold nothing under the floor (0 there). The ground under it is the span
// { 0, negative }, with what stands on that; a part that floats over it is no ground
int64_t TrueBedUm(const std::vector<swe::SolidSpan>& solid, const swe::RockRuns& r) {
    if (const int64_t bed = BedUm(r); bed > 0) return bed;
    int64_t under = INT64_MIN;
    for (const swe::SolidSpan& s : solid)
        if (s.z1Um < 0 && s.z1Um < s.z0Um) under = std::max(under, s.z1Um);
    if (under == INT64_MIN) return 0;
    for (bool grew = true; grew;) {
        grew = false;
        for (const swe::SolidSpan& s : solid)
            if (s.z1Um < 0 && s.z1Um > under && s.z0Um < under + kCellUm / 4) { under = s.z1Um; grew = true; }
    }
    return swe::SnapBedUm(under, kCellUm);
}
// (#6427) Is a column outside the box, so no water of S0's: its generated ground above the top, or that ground (bedUm) and its
// water (surfUm) both at or under the floor? Taken in, the room under its floor filled with whatever water arrived. (A bed
// under the floor with water standing over it keeps it: the counted path.)
bool OffBox(int64_t bedUm, int64_t surfUm, int layers) { return bedUm >= layers * kCellUm || (bedUm < 0 && surfUm <= 0); }
// the highest floor a column may have: under its roof, and with the top layer open
int64_t TopUm(const swe::RockRuns& r, int layers) {
    const size_t roof = r.groundK() > 0 ? 2 : 0;
    const int64_t lid = roof < r.runs.size() ? r.runs[roof] : layers;
    return std::max(BedUm(r), (lid - 1) * kCellUm);
}
// (#6427) The top of the highest roof of r that the floor stands over (a mine under a lake, dug without breaking
// through), or cuts through, 0: none. under(bottom, top): is this roof one of those. Such a roof and what is under it are
// one ground to the window: the counted water lies over it, not in the hole
template <class F> int64_t BuriedUm(const swe::RockRuns& r, F&& under) {
    for (size_t a = r.runs.size(); a > (r.groundK() > 0 ? 2u : 0u); a -= 2)
        if (const int64_t top = r.runs[a - 1] * kCellUm; under(r.runs[a - 2] * kCellUm, top)) return top;
    return 0;
}
} // namespace

// (#6427) The cavities of the changed columns: the open runs under a roof, joined sideways from column to column where they
// overlap. Closed: none reaches a column's open sky. column(i, j, r): the column's rock; false: not known, taken as solid
class Cavities {
public:
    using Column = std::function<bool(int, int, swe::RockRuns&)>;
    using Gaps = std::vector<std::array<int64_t, 2>>; // {bottom, top}, from below; the last is under the sky
    struct Cavity { bool closed = true; std::vector<std::array<int, 2>> cols; };
    explicit Cavities(Column c) : column(std::move(c)) {}
    const Gaps& gaps(int i, int j) {
        auto [it, fresh] = seen.try_emplace({ i, j });
        swe::RockRuns r;
        if (fresh && column(i, j, r)) {
            int64_t lo = BedUm(r);
            for (size_t a = r.groundK() > 0 ? 2 : 0; a < r.runs.size(); a += 2) {
                it->second.push_back({ lo, r.runs[a] * kCellUm });
                lo = r.runs[a + 1] * kCellUm;
            }
            it->second.push_back({ lo, INT64_MAX });
        }
        return it->second;
    }
    // the cavity that gap g of column (i, j) is part of; g is under a roof
    const Cavity& at(int i, int j, int g) {
        if (const auto it = of.find({ i, j, g }); it != of.end()) return *it->second;
        Cavity& c = all.emplace_back();
        std::vector<std::array<int, 3>> todo{ { i, j, g } };
        of[todo[0]] = &c;
        while (!todo.empty()) {
            const auto [x, y, k] = todo.back();
            todo.pop_back();
            c.cols.push_back({ x, y });
            const std::array<int64_t, 2> here = gaps(x, y)[k];
            for (const auto& [u, v] : { std::array{ x - 1, y }, std::array{ x + 1, y }, std::array{ x, y - 1 }, std::array{ x, y + 1 } }) {
                const Gaps& next = gaps(u, v);
                if (next.empty()) { c.closed = false; continue; } // unknown: outside the window with no edit, not solid
                for (size_t n = 0; n < next.size(); ++n) {
                    if (std::min(here[1], next[n][1]) - std::max(here[0], next[n][0]) < kCellUm / 4) continue;
                    if (n + 1 == next.size()) c.closed = false;
                    else if (of.emplace(std::array{ u, v, (int)n }, &c).second) todo.push_back({ u, v, (int)n });
                }
            }
        }
        return c;
    }
private:
    Column column;
    std::map<std::array<int, 2>, Gaps> seen;
    std::map<std::array<int, 3>, Cavity*> of;
    std::deque<Cavity> all;
};

namespace {
// The cavities as a window (ox, oy, W a side) has the rock: the ground set over ground(q) in it, outside it the ground that
// was set. No parts: they can be taken out again, so what only they close off is not ground
template <class G> Cavities CavitiesOf(const swe::RockEdits& edits, int layers, int ox, int oy, int W, G ground) {
    return Cavities([=, &edits](int i, int j, swe::RockRuns& r) {
        const int x = i - ox, y = j - oy;
        const std::vector<swe::SolidSpan>* dug = edits.dug(i, j);
        const bool in = x >= 0 && y >= 0 && x < W && y < W;
        if (!in && !dug) return false;
        r = swe::RunsOf(dug ? *dug : ground((size_t)y * W + x), layers, kCellUm);
        return true;
    });
}
// (#6427) Under standing water, surface over the box floor, a cavity nothing opens from the side is ground: column (i, j)'s
// `solid` is made solid up to the roof of its highest such cavity - to heldUm, the bed the water was kept over, where the
// roof's top is that but for the layers' rounding. True when it was
bool BuryClosed(std::vector<swe::SolidSpan>& solid, Cavities& cavities, int i, int j, int64_t heldUm, int64_t surfaceUm) {
    const Cavities::Gaps& gaps = cavities.gaps(i, j);
    for (int g = (int)gaps.size() - 2; g >= 0; --g) {
        const int64_t top = gaps[g + 1][0];
        const bool atBed = std::abs(top - heldUm) <= 3 * kCellUm / 4;
        if ((!atBed && top > surfaceUm) || !cavities.at(i, j, g).closed) continue;
        solid.erase(std::remove_if(solid.begin(), solid.end(), [&](const swe::SolidSpan& s) { return s.z1Um <= top; }), solid.end());
        solid.push_back({ 0, atBed ? heldUm : top });
        return true;
    }
    return false;
}
// the underside of its lowest roof; INT64_MAX: open sky
int64_t LidUm(const swe::RockRuns& r) {
    const size_t roof = r.groundK() > 0 ? 2 : 0;
    return roof < r.runs.size() ? r.runs[roof] * kCellUm : INT64_MAX;
}
// Is column q, its roof at lid, the mouth of a tunnel under the simulated water: beside a floor raised to that roof or past it, over
// ground that lies lower? floor(n): what a window column stands on
template <class F> bool Mouth(int W, size_t q, int64_t lid, const std::vector<uint8_t>& wall, const std::vector<int64_t>& trueUm, F&& floor) {
    if (lid == INT64_MAX) return false;
    const int i = (int)(q % W), j = (int)(q / W);
    auto shut = [&](size_t n) { return !wall[n] && floor(n) > trueUm[n] && floor(n) >= lid && trueUm[n] < lid; };
    return (i > 0 && shut(q - 1)) || (i + 1 < W && shut(q + 1)) || (j > 0 && shut(q - W)) || (j + 1 < W && shut(q + W));
}
// Changed columns of window w that are such mouths get no opening. True when there was one
bool ShutMouths(int W, int layers, const swe::Hybrid& w, const std::vector<uint8_t>& wall, std::vector<int64_t>& trueUm,
                std::vector<int64_t>& topUm, std::vector<swe::ColumnRock>& rock) {
    std::map<size_t, int64_t> floors;
    std::vector<swe::RockRuns> runs;
    for (const swe::ColumnRock& c : rock) {
        runs.push_back(swe::RunsOf(c.solid, layers, kCellUm));
        floors[(size_t)c.j * W + c.i] = BedUm(runs.back());
    }
    const std::vector<int64_t> bed = trueUm;
    bool any = false;
    for (size_t n = 0; n < rock.size(); ++n) {
        const size_t q = (size_t)rock[n].j * W + rock[n].i;
        const int64_t lid = LidUm(runs[n]);
        if (!Mouth(W, q, lid, wall, bed, [&](size_t m) {
                const auto it = floors.find(m);
                return it != floors.end() ? it->second : w.bedUm((int)(m % W), (int)(m / W));
            })) continue;
        rock[n].solid.push_back({ 0, lid });
        if (!rock[n].whole.empty()) rock[n].whole.push_back({ 0, lid });
        const swe::RockRuns r = swe::RunsOf(rock[n].solid, layers, kCellUm);
        trueUm[q] = BedUm(r);
        topUm[q] = TopUm(r, layers);
        any = true;
    }
    return any;
}
// (#6092) Placed parts stand cut or whole as the tiles round them ask for (swe::Hybrid::partTiles), so setColumns can move the beds of
// columns it was not given, and a wall's bed is its exact top. Level: the window columns with parts and no raised floor, before
// the call; Follow: after it, their true beds are the window's.
std::vector<size_t> Level(const swe::RockEdits& edits, const swe::Hybrid& w, int ox, int oy, int W, const std::vector<uint8_t>& wall,
                          const std::vector<int64_t>& trueUm) {
    std::vector<size_t> out;
    edits.each(ox, oy, ox + W, oy + W, [&](int i, int j) {
        const size_t q = (size_t)(j - oy) * W + (i - ox);
        if (!wall[q] && w.bedUm(i - ox, j - oy) == trueUm[q] && edits.hasParts(i, j)) out.push_back(q);
    });
    return out;
}
void Follow(const std::vector<size_t>& cols, const swe::Hybrid& w, int W, int layers, std::vector<int64_t>& trueUm, std::vector<int64_t>& topUm) {
    for (const size_t q : cols) {
        const int x = (int)(q % W), y = (int)(q / W);
        if (w.bedUm(x, y) == trueUm[q]) continue;
        trueUm[q] = w.bedUm(x, y);
        topUm[q] = std::max(trueUm[q], TopUm(w.terrain().column(x, y), layers));
    }
}
uint64_t Mix(uint64_t h, uint64_t v) { // FNV-1a over v's bytes
    for (int b = 0; b < 8; ++b) h = (h ^ ((v >> (8 * b)) & 0xff)) * 0x100000001b3ull;
    return h;
}
constexpr uint64_t kHashStart = 0xcbf29ce484222325ull;

// (#6047) what an outlet column passes goes as its depth^(5/3): (d^(1/3) * 1e4)^2 * d, scaled to sum over hours
uint64_t Rating(int64_t depthUm) {
    const uint64_t c = swe::CbrtE4(depthUm);
    return c * c * (uint64_t)depthUm / 1000000;
}

} // namespace

namespace {

// Manning at n = 0.030, uniform flow
__int128 ManningMm3s(int32_t widthMm, int32_t depthUm, int32_t slopeE6) {
    const __int128 c = swe::CbrtE4(depthUm);                              // d^(1/3) * 1e4
    const __int128 r = (int64_t)swe::ISqrt((uint64_t)slopeE6 * 1000000);  // sqrt(S) * 1e6
    // w/1e3 m * d/1e6 m * (c/1e4)^2 * r/1e6 / 0.030 m^3/s, * 1e9 mm^3
    return (__int128)widthMm * depthUm * c * c * r / ((__int128)30 * 100000000000ll);
}

// The shallowest a river of this discharge runs untouched: its normal depth on the solver's own bed (a river's friction is
// never less, so it stands no lower), at most maxUm; maxUm where the width is not known.
int32_t ShallowestUm(int32_t widthMm, int32_t slopeE6, int64_t rateMm3s, int32_t maxUm) {
    if (widthMm <= 0) return maxUm;
    const int32_t s = std::clamp(slopeE6, kMinSlopeE6, 1000000);
    int32_t lo = 0, hi = maxUm;
    while (lo < hi) {
        const int32_t d = lo + (hi - lo) / 2;
        if (ManningMm3s(widthMm, d, s) < rateMm3s) lo = d + 1;
        else hi = d;
    }
    return lo;
}

} // namespace

int64_t InflowMm3s(int32_t widthMm, int32_t depthUm, int32_t slopeE6) {
    if (widthMm <= 0 || depthUm <= 0) return 0;
    const __int128 q = ManningMm3s(widthMm, depthUm, std::clamp(slopeE6, kMinSlopeE6, kMaxSlopeE6));
    const __int128 wave = (int64_t)swe::ISqrt((uint64_t)depthUm * 9810000); // sqrt(g d) um/s
    return (int64_t)std::min<__int128>(q, (__int128)widthMm * depthUm * wave / 1000000);
}

int32_t DischargeWidthMm(int32_t widthMm, int32_t carvedUm) {
    const int64_t c = carvedUm; // rivers.cpp: width 6 + 8 s, depth 1 + 0.7 s; a head's trickle ramps both up together
    return (int32_t)std::min<int64_t>(widthMm, std::max(c * 81 / 10000, 6000 + (c - 1000000) * 8 / 700));
}

int64_t RiverMm3s(int32_t widthMm, int32_t carvedUm) {
    if (carvedUm <= 0) return 0;
    const int32_t w = DischargeWidthMm(widthMm, carvedUm);
    const int64_t mid = std::clamp(carvedUm, 800000, kHeadUm), share = std::min(carvedUm, kHeadUm);
    constexpr int kParts = 32; // across half the channel
    int64_t sum = 0;
    for (int k = 0; k < kParts; ++k) {
        const int64_t x = 2 * k + 1, d = mid - (mid + 300000) * x * x / (4 * kParts * kParts); // the bank is 0.3 m over the water
        if (d > 0) sum += InflowMm3s(w, (int32_t)(d * share / kHeadUm), kMaxSlopeE6);
    }
    return sum / kParts;
}

int64_t SimFloorUm(int64_t trueUm, int64_t topUm, int64_t totalUm, int64_t prevUm, int64_t capUm) {
    const int64_t fill = capUm - kRoomUm;
    const int64_t low = std::max<int64_t>(0, trueUm); // never below the box floor: the counted path holds what is under it
    if (prevUm >= low) {
        const int64_t sim = totalUm - (prevUm - trueUm); // negative: the floor is over the surface
        if (sim <= capUm && (prevUm == low || sim >= fill - kSlackUm)) return prevUm;
    }
    const int64_t over = trueUm + totalUm - fill;
    if (over <= low) return low;
    return std::max(low, std::min(topUm, (over + kCellUm - 1) / kCellUm * kCellUm));
}

std::vector<swe::SolidSpan> Site::Built::Ground::spans() const {
    std::vector<swe::SolidSpan> s{ { 0, bedUm } };
    if (roofK1 > roofK0) s.push_back({ roofK0 * kCellUm, roofK1 * kCellUm });
    return s;
}

Site::Site(const Config& c, std::shared_ptr<const ColumnSource> src, JobSystem* js) : cfg(c), source(std::move(src)), jobs(js) {}
Site::~Site() { // a build still running owns all it touches; it need not settle on
    if (pend) pend->stop.store(true);
}

// (#5854, #6417) The sea a window starts with, over the sampled columns [0, nx) x [0, ny) of `land` (rows `stride` apart).
// Water the generator made is there from the start: generated sea on ground no edit lowered starts full, enclosed or not,
// whatever the size of its body. From there and from generated sea on the rim of what was sampled it spreads through the
// columns whose meshed ground is under the sea's surface: one with no water of its own starts filled to the surface over its
// bed (none where the snap raised the bed to the surface). Generated sea on lowered ground that nothing leads to (a pit
// behind a sandbar or a dam) starts dry. In a body with no way to the rim, river and lake water over ground under the sea
// starts at sea level too: it has no way out of the basin. `under`: is the meshed ground of a column under the surface;
// `lowered`: did an edit lower it.
template <class Land, class UnderFn, class LoweredFn>
void SeaFlood(Land* land, int nx, int ny, int stride, int64_t seaUm, UnderFn&& under, LoweredFn&& lowered) {
    auto isSea = [seaUm](const Land& l) { return l.depthUm > 0 && std::abs(l.ground.bedUm + l.depthUm - seaUm) <= 10000; };
    std::vector<uint8_t> reached((size_t)nx * ny, 0); // 1: from the rim; 2: in a body with no way there
    std::vector<int> open;
    uint8_t mark = 1;
    auto visit = [&](int i, int j) {
        const size_t q = (size_t)j * nx + i;
        if (reached[q] || !under(i, j)) return;
        reached[q] = mark;
        open.push_back((int)q);
    };
    auto spread = [&] {
        while (!open.empty()) {
            const int q = open.back(), i = q % nx, j = q / nx;
            open.pop_back();
            if (i > 0) visit(i - 1, j);
            if (i + 1 < nx) visit(i + 1, j);
            if (j > 0) visit(i, j - 1);
            if (j + 1 < ny) visit(i, j + 1);
        }
    };
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; i += j == 0 || j == ny - 1 ? 1 : nx - 1)
            if (isSea(land[(size_t)j * stride + i])) visit(i, j);
    spread(); // all of it first: what the next seeds reach has no way to the rim
    mark = 2;
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
            if (isSea(land[(size_t)j * stride + i]) && !lowered(i, j)) visit(i, j);
    spread();
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            Land& l = land[(size_t)j * stride + i];
            const uint8_t r = reached[(size_t)j * nx + i];
            if (!r) {
                if (isSea(l)) l.depthUm = 0;
            } else if (l.ground.bedUm < seaUm && (l.depthUm <= 0 || r == 2)) {
                l.depthUm = (int32_t)std::min<int64_t>(seaUm - l.ground.bedUm, INT32_MAX);
            }
        }
}

// Runs on a job: reads the source and nothing of the site's.
Site::Built Site::Build(const Config& cfg, const ColumnSource& src, int ox, int oy, const std::vector<Known>& asked,
                        const std::vector<int64_t>& above, const swe::RockEdits& edits, const std::vector<std::array<int, 4>>& cut, JobSystem* js,
                        const std::atomic<bool>* stop) {
    const auto start = std::chrono::steady_clock::now();
    const int W = cfg.window;
    std::vector<Known> known = asked; // (#6244) the plain ones get their total below
    std::vector<Column> col((size_t)W * W);
    std::vector<ExtraRock> extra; // the window's (q: window column)
    // (#6047) the columns round the window too, those in the region
    const int M = kEdgeReach, L = W + 2 * M;
    std::vector<Built::Land> land((size_t)L * L);
    const int x0 = std::max(0, ox - M), y0 = std::max(0, oy - M);
    const int x1 = std::min(cfg.regionNx, ox + W + M), y1 = std::min(cfg.regionNy, oy + W + M);
    // (#5854) The source's chunks are sampled on several threads, each into its own slot, then taken in the chunks' order:
    // the window is the same whatever the thread count. This thread is one of them.
    struct Sampled { int cx, cy; std::vector<Column> col; std::vector<ExtraRock> more; };
    std::vector<Sampled> sampled;
    for (int cy = y0 / kChunk; cy <= (y1 - 1) / kChunk; ++cy)
        for (int cx = x0 / kChunk; cx <= (x1 - 1) / kChunk; ++cx) sampled.push_back({ cx, cy, {}, {} });
    // At most half the pool (8 at most, as s0terrain's rows): a window is built while the world loads round the player, and
    // the other half stays with that.
    const int half = js ? std::clamp((int)js->threadCount() / 2, 1, 8) : 1;
    const int threads = std::min({ js && cfg.sampleThreads > 0 ? cfg.sampleThreads : half, (int)sampled.size() });
    std::atomic<int> next{ 0 }, ran{ 0 };
    auto pull = [&](int) {
        bool first = true;
        for (int k; (k = next.fetch_add(1)) < (int)sampled.size(); first = false) {
            if (first) ++ran;
            Sampled& s = sampled[(size_t)k];
            s.col.resize((size_t)kChunk * kChunk);
            src.chunkRock(s.cx, s.cy, s.col.data(), s.more);
        }
    };
    // The helpers go at the build's own priority: at the back of the queue they would wait for all of world generation.
    if (threads > 1) ParallelParts(*js, threads, pull, kBuildPriority, JobTag::Other);
    else pull(0);
    printf("s0: window (%d, %d): ground sampled in %.0f ms on %d of %d threads (%d chunks)\n", ox, oy, MsSince(start), ran.load(), threads,
           (int)sampled.size());
    for (const auto& [cx, cy, ch, more] : sampled) {
        for (const ExtraRock& r : more) {
            const int i = cx * kChunk + r.q % kChunk - ox, j = cy * kChunk + r.q / kChunk - oy;
            if (i >= 0 && j >= 0 && i < W && j < W) extra.push_back({ j * W + i, r.k0, r.k1 });
        }
        for (int j = std::max(oy, cy * kChunk); j < std::min(oy + W, (cy + 1) * kChunk); ++j)
            for (int i = std::max(ox, cx * kChunk); i < std::min(ox + W, (cx + 1) * kChunk); ++i)
                col[(size_t)(j - oy) * W + (i - ox)] = ch[(size_t)(j - cy * kChunk) * kChunk + (i - cx * kChunk)];
        for (int j = std::max(y0, cy * kChunk); j < std::min(y1, (cy + 1) * kChunk); ++j)
            for (int i = std::max(x0, cx * kChunk); i < std::min(x1, (cx + 1) * kChunk); ++i) {
                const Column& c = ch[(size_t)(j - cy * kChunk) * kChunk + (i - cx * kChunk)];
                land[(size_t)(j - oy + M) * L + (i - ox + M)] = { { c.bedUm, c.roofK0, c.roofK1 }, c.depthUm, c.flow != Flow::None, c.underSea, c.cutUm };
            }
    }

    if (cfg.seaUm != INT64_MIN) { // (#5854)
        const auto flood = std::chrono::steady_clock::now();
        // The columns the player's edits and parts changed. The ground is judged as the source's is, by its height before the
        // snap (a resent shoal stays no barrier); parts that raise the bed over that ground close the column at it (a dam of parts).
        std::map<size_t, std::pair<bool, bool>> changed; // by column of the sampled rectangle: is it under the sea, was it lowered
        const int nx = x1 - x0, ny = y1 - y0;
        Built::Land* rect = land.data() + (size_t)(y0 - oy + M) * L + (x0 - ox + M);
        auto bedOf = [&](const std::vector<swe::SolidSpan>& solid) { return TrueBedUm(solid, swe::RunsOf(solid, cfg.layers, kCellUm)); };
        edits.each(x0, y0, x1, y1, [&](int i, int j) {
            const Built::Land& l = rect[(size_t)(j - y0) * L + (i - x0)];
            const swe::ColumnRock c = edits.column(i, j, l.ground.spans(), false);
            const std::vector<swe::SolidSpan>* dug = edits.dug(i, j);
            const int64_t ground = bedOf(dug ? *dug : l.ground.spans()), all = bedOf(c.whole.empty() ? c.solid : c.whole);
            const bool under = (dug ? edits.dugUnderSea(i, j) : l.underSea) || ground < cfg.seaUm;
            const bool lowered = ground < bedOf({ { 0, l.ground.bedUm + l.cutUm } }); // than the generator's
            changed[(size_t)(j - y0) * nx + (i - x0)] = { all > ground ? all < cfg.seaUm : under, lowered };
        });
        SeaFlood(rect, nx, ny, L, cfg.seaUm, [&](int i, int j) {
            const auto it = changed.find((size_t)j * nx + i);
            const Built::Land& l = rect[(size_t)j * L + i];
            if (it != changed.end()) return it->second.first;
            return l.underSea || std::min(swe::SnapBedUm(l.ground.bedUm, kCellUm), cfg.layers * kCellUm) < cfg.seaUm;
        }, [&](int i, int j) {
            const auto it = changed.find((size_t)j * nx + i);
            return it != changed.end() ? it->second.second : rect[(size_t)j * L + i].cutUm > 0;
        });
        for (int j = 0; j < W; ++j)
            for (int i = 0; i < W; ++i)
                if (ox + i >= x0 && ox + i < x1 && oy + j >= y0 && oy + j < y1)
                    col[(size_t)j * W + i].depthUm = land[(size_t)(j + M) * L + (i + M)].depthUm;
        printf("s0: window (%d, %d): sea flood %.1f ms\n", ox, oy, MsSince(flood));
    }

    // (#6427) Columns outside the box are walls (below), with no water and no river facts, in the window and round it
    std::vector<size_t> offBox;
    for (size_t q = 0; q < col.size(); ++q) {
        Column& c = col[q];
        if (!OffBox(c.bedUm + c.cutUm, c.bedUm + c.depthUm, cfg.layers)) continue;
        offBox.push_back(q);
        c.depthUm = 0;
        c.flow = c.cross = Flow::None;
        c.riverMm3s = 0;
        c.carvedUm = c.widthMm = 0;
        c.head = false;
    }
    for (Built::Land& l : land)
        if (OffBox(l.ground.bedUm + l.cutUm, l.ground.bedUm + l.depthUm, cfg.layers)) l.depthUm = 0, l.river = false;

    // The window's edges. Along side s, position p in 1 .. W - 2 (a corner belongs to two sides: it is neither).
    static const Flow out[4] = { Flow::West, Flow::East, Flow::South, Flow::North }; // by swe::Side
    static const Flow in[4] = { Flow::East, Flow::West, Flow::North, Flow::South };
    auto at = [&](int side, int p, int depthIn) { // the column depthIn columns in from the side
        const int i = side == swe::West ? depthIn : side == swe::East ? W - 1 - depthIn : p;
        const int j = side == swe::South ? depthIn : side == swe::North ? W - 1 - depthIn : p;
        return (size_t)j * W + i;
    };
    Built b;
    b.ox = ox;
    b.oy = oy;
    b.land = std::move(land);
    // The rivers' cross-sections: runs of columns flowing the same way, across the flow.
    struct Run { int axis, a, p, n; Flow f; int64_t rate = 0; }; // rate: the river's discharge there
    std::vector<Run> runs;
    auto idx = [W](const Run& r, int k) { return r.axis == 0 ? (size_t)(r.p + k) * W + r.a : (size_t)r.a * W + (r.p + k); };
    for (int axis = 0; axis < 2; ++axis)
        for (int a = 0; a < W; ++a)
            for (int p = 0; p < W;) {
                Run r{ axis, a, p, 0, Flow::None };
                r.f = col[idx(r, 0)].flow;
                const bool along = axis == 0 ? r.f == Flow::West || r.f == Flow::East : r.f == Flow::South || r.f == Flow::North;
                if (!along) { ++p; continue; }
                for (; p + r.n < W && col[idx(r, r.n)].flow == r.f; ++r.n) r.rate = std::max(r.rate, col[idx(r, r.n)].riverMm3s);
                p += r.n;
                runs.push_back(r);
            }
    bool leaves[4] = {};
    int corners = 0; // rivers that leave over a corner, by two sides
    // A river at a slant can cross a side its columns do not name (their `flow` is the major direction). Where the major
    // directions give no inflow or no outlet, the edges are read again with the minor ones too.
    bool slant = false;
    auto goes = [&](const Column& c, Flow f) { return c.flow == f || (slant && c.cross == f); };
    // where a river crosses a side, all of its columns that go that way at all: one that bends there crosses with a few by
    // their major direction and the rest by the minor
    auto crosses = [](const Column& c, Flow f) { return c.flow == f || c.cross == f; };
    std::vector<uint8_t> fed; // (#6008) river columns down the river from a source (a tributary's stand higher)
    // (#6865) With no river leaving the window, one whose columns lead down to the generated sea inside it has somewhere
    // to go all the same: those columns (empty: a river leaves, or there is no sea), walked up from the sea by the step
    // the flood of `fed` takes down
    std::vector<uint8_t> toSea;
    bool anyCrossOut = false;
    for (int s = 0; s < 4; ++s)
        for (int p = 1; p < W - 1; ++p) anyCrossOut |= crosses(col[at(s, p, 0)], out[s]);
    if (!anyCrossOut && cfg.seaUm != INT64_MIN) {
        toSea.assign(col.size(), 0);
        std::vector<size_t> open;
        auto surface = [&](size_t q) { return col[q].bedUm + col[q].depthUm; };
        auto river = [&](size_t q) { return col[q].flow != Flow::None && col[q].depthUm > 0; };
        auto near = [W](size_t q, auto&& fn) {
            const int i = (int)(q % W), j = (int)(q / W);
            for (int y = std::max(0, j - 1); y <= std::min(W - 1, j + 1); ++y)
                for (int x = std::max(0, i - 1); x <= std::min(W - 1, i + 1); ++x) fn((size_t)y * W + x);
        };
        for (size_t q = 0; q < col.size(); ++q)
            if (col[q].flow == Flow::None && col[q].depthUm > 0 && std::abs(surface(q) - cfg.seaUm) <= 10000)
                near(q, [&](size_t n) {
                    if (!toSea[n] && river(n)) toSea[n] = 1, open.push_back(n);
                });
        while (!open.empty()) {
            const size_t q = open.back();
            open.pop_back();
            near(q, [&](size_t n) {
                if (!toSea[n] && river(n) && surface(q) <= surface(n) + 1000) toSea[n] = 1, open.push_back(n);
            });
        }
    }
    // (#6008) A last pass, the minor directions too, for the rivers that got no source while another did: left so, one drained
    // for longer than a window may settle.
    for (int pass = 0; pass < 3; ++pass) {
        if (pass == 1 && !b.srcs.empty()) continue;
        if (pass == 2) {
            if (slant || b.srcs.empty()) break;
            fed.assign(col.size(), 0);
            std::vector<size_t> open;
            for (const Built::Src& q : b.srcs) open.push_back((size_t)q.j * W + q.i);
            for (const size_t q : open) fed[q] = 1;
            while (!open.empty()) {
                const size_t q = open.back();
                open.pop_back();
                const int i = (int)(q % W), j = (int)(q / W);
                for (int y = std::max(0, j - 1); y <= std::min(W - 1, j + 1); ++y)
                    for (int x = std::max(0, i - 1); x <= std::min(W - 1, i + 1); ++x)
                        if (const size_t n = (size_t)y * W + x; !fed[n] && col[n].flow != Flow::None && col[n].depthUm > 0
                            && col[n].bedUm + col[n].depthUm <= col[q].bedUm + col[q].depthUm + 1000) { fed[n] = 1; open.push_back(n); }
            }
        }
        slant = pass == 1;
        bool anyOut = pass == 2 || !toSea.empty();
        for (int s = 0; s < 4 && pass < 2; ++s) {
            leaves[s] = false;
            for (int p = 1; p < W - 1 && !leaves[s]; ++p) {
                const Column& c = col[at(s, p, 0)];
                if (!goes(c, out[s])) continue;
                leaves[s] = anyOut = true;
            }
        }
        // A river that leaves over a corner leaves by both its sides: by one alone it had the few columns beside the corner
        // (a wall) and stood 0.2 m high there.
        if (pass < 2) corners = 0;
        for (int a = 0; a < 2 && pass < 2; ++a) // west, east
            for (int c = 2; c < 4; ++c) { // south, north
                const Column& k = col[at(a, c == swe::South ? 0 : W - 1, 0)];
                if (!(leaves[a] || leaves[c]) || !crosses(k, out[a]) || !crosses(k, out[c])) continue;
                if (crosses(col[at(a, c == swe::South ? 1 : W - 2, 0)], out[a]) && crosses(col[at(c, a == swe::West ? 1 : W - 2, 0)], out[c])) {
                    leaves[a] = leaves[c] = true;
                    ++corners;
                }
            }
        // Inflow reaches: runs of river columns flowing in along a side; the discharge over the deep ones, one column in.
        // Flood guard: none when no river leaves the window. (#6671) The edge is a ring: coming runs are ordered round it
        // (south, east, north, west), neighbours are consecutive runs, also over a corner and last with first. Two neighbours
        // are one reach when their rates are within 1%, no edge column between them leaves (checked on each side with that
        // side's out direction, over the corner too), and river columns join them: one 8-neighbour flood in window
        // coordinates, at most 8 columns inside the edge, at most M outside (the square beyond a corner included), no
        // further along the edge than 8 beyond either run (inside: flow != None; outside: Land::river). A reach shares one
        // discharge (the largest rate) over all its runs' deep columns by depth^(5/3); each run keeps its own side for the
        // velocity. Pass 2 keeps runs separate.
        struct RunIn { int s, p, q; bool comes; int64_t rate; int32_t carved, width, slope; };
        auto alongOf = [](int s, int x, int y) { return s == swe::West || s == swe::East ? y : x; };
        auto depthOf = [&](int s, int x, int y) { // columns inside the side (0: the edge); negative outside
            return s == swe::West ? x : s == swe::East ? W - 1 - x : s == swe::South ? y : W - 1 - y;
        };
        auto edgeXY = [&](int s, int p) -> std::pair<int, int> { // the edge column p of side s, in window coordinates
            return s == swe::West ? std::make_pair(0, p) : s == swe::East ? std::make_pair(W - 1, p)
                   : s == swe::South ? std::make_pair(p, 0) : std::make_pair(p, W - 1);
        };
        auto stripJoined = [&](const RunIn& a, const RunIn& nxt) {
            auto riverAt = [&](int x, int y) {
                if (x >= 0 && x < W && y >= 0 && y < W) return col[(size_t)y * W + x].flow != Flow::None;
                return b.land[(size_t)(y + M) * L + (x + M)].river;
            };
            // a cell is ground when a run's side covers it: no further along the edge than 8 beyond that run, and inside
            // the window at most 8 columns in from that side
            auto covered = [&](int x, int y, const RunIn& r) {
                const int along = alongOf(r.s, x, y);
                if (along < r.p - 8 || along > r.q + 8) return false;
                return !(x >= 0 && x < W && y >= 0 && y < W) || depthOf(r.s, x, y) <= 8;
            };
            std::vector<char> seen((size_t)L * L, 0);
            std::vector<std::pair<int, int>> open;
            for (int k = a.p; k < a.q; ++k) {
                const auto [x, y] = edgeXY(a.s, k);
                if (riverAt(x, y)) { seen[(size_t)(y + M) * L + (x + M)] = 1; open.push_back({ x, y }); }
            }
            while (!open.empty()) {
                const auto [x, y] = open.back();
                open.pop_back();
                if (depthOf(nxt.s, x, y) == 0 && alongOf(nxt.s, x, y) >= nxt.p && alongOf(nxt.s, x, y) < nxt.q) return true;
                for (int dx = -1; dx <= 1; ++dx) for (int dy = -1; dy <= 1; ++dy) {
                    if (!dx && !dy) continue;
                    const int nx = x + dx, ny = y + dy;
                    if (nx < -M || nx >= W + M || ny < -M || ny >= W + M || seen[(size_t)(ny + M) * L + (nx + M)]) continue;
                    if ((covered(nx, ny, a) || covered(nx, ny, nxt)) && riverAt(nx, ny)) {
                        seen[(size_t)(ny + M) * L + (nx + M)] = 1;
                        open.push_back({ nx, ny });
                    }
                }
            }
            return false;
        };
        auto noExit = [&](const RunIn& a, const RunIn& second) {
            auto gap = [&](int s, int lo, int hi) { // edge columns [lo, hi) of side s
                for (int k = lo; k < hi; ++k) if (crosses(col[at(s, k, 0)], out[s])) return false;
                return true;
            };
            if (a.s == second.s) return gap(a.s, a.p < second.p ? a.q : second.q, a.p < second.p ? second.p : a.p);
            // Only forward ring neighbours (south->east, east->north, north->west, west->south): the corner below is the
            // one between a and second going forward. A reversed or opposite pair is no neighbour here.
            if (!((a.s == swe::South && second.s == swe::East) || (a.s == swe::East && second.s == swe::North)
                || (a.s == swe::North && second.s == swe::West) || (a.s == swe::West && second.s == swe::South))) return false;
            // over a corner: from each run toward the corner, the corner column included
            auto toward = [&](const RunIn& r, int corner) { return corner < r.p ? gap(r.s, 0, r.p) : gap(r.s, r.q, W); };
            const int ca = a.s == swe::West || a.s == swe::North ? 0 : W - 1; // the corner's along on a's side
            const int cb = second.s == swe::East || second.s == swe::South ? 0 : W - 1;
            return toward(a, ca) && toward(second, cb);
        };
        auto give = [&](const std::vector<RunIn>& segs) {
            bool comes = false, dry = pass == 2;
            int64_t rate = 0;
            int32_t carved = 0, width = 0, slope = 0;
            for (const RunIn& r : segs) {
                comes |= r.comes;
                rate = std::max(rate, r.rate);
                carved = std::max(carved, r.carved);
                width = std::max(width, r.width);
                slope = std::max(slope, r.slope);
                if (pass == 2)
                    for (int k = r.p; k < r.q; ++k)
                        dry = dry && !fed[at(r.s, k, 0)] && std::none_of(b.srcs.begin(), b.srcs.end(), [&](const Built::Src& o) { // nor where one came in
                            const int kk = (int)at(r.s, k, 0);
                            return std::max(std::abs(o.i - kk % W), std::abs(o.j - kk / W)) <= W / 8;
                        });
            }
            if (pass == 2 ? !dry : !comes) return;
            if (!toSea.empty() && std::none_of(segs.begin(), segs.end(), [&](const RunIn& r) { // (#6865) it reaches the sea
                    for (int k = r.p; k < r.q; ++k)
                        if (toSea[at(r.s, k, 0)] || toSea[at(r.s, k, 1)]) return true;
                    return false;
                }))
                return;
            std::vector<size_t> deep;
            std::vector<int> deepSide;
            std::vector<char> taken(col.size(), 0); // a column named by two sides gets one source, not two
            for (const RunIn& r : segs)
                for (int k = r.p; k < r.q; ++k) {
                    if (col[at(r.s, k, 0)].carvedUm < carved / 2) continue;
                    // an edge column the river does not leave by is a wall on an open side: no source there
                    const size_t d = col[at(r.s, k, 1)].flow == Flow::None && !leaves[r.s] ? at(r.s, k, 0) : at(r.s, k, 1);
                    if (taken[d]) continue;
                    taken[d] = 1;
                    deep.push_back(d);
                    deepSide.push_back(r.s);
                }
            int64_t area = 0; // um * 1 m, over the source columns
            std::vector<__int128> share; // of the discharge, as Manning's law shares it: depth^(5/3)
            __int128 all = 0;
            for (const size_t k : deep) {
                const __int128 c = swe::CbrtE4(col[k].depthUm);
                area += col[k].depthUm;
                share.push_back(area > 0 ? c * c * col[k].depthUm : 0);
                all += share.back();
            }
            // no faster than the waves of the river's mean depth (PushSources takes the speed from the live depth)
            const int64_t v = area > 0 ? 1000 * (int64_t)swe::ISqrt((uint64_t)(9810000ll * (area / (int64_t)deep.size()))) : 0;
            int64_t have = 0, full = 0; // the river just outside: its water, and the least it holds untouched
            for (const RunIn& r : segs)
                for (int k = r.p; k < r.q; ++k) {
                    const int x = r.s == swe::West ? -1 : r.s == swe::East ? W : k, y = r.s == swe::South ? -1 : r.s == swe::North ? W : k;
                    const Built::Land& l = b.land[(size_t)(y + M) * L + (x + M)];
                    if (!l.river || l.depthUm <= 0) continue;
                    const int64_t um = above[(size_t)r.s * W + k];
                    // not the generated depth: a low river on a steep bed runs far under it
                    const int64_t least = ShallowestUm(width, slope, rate, l.depthUm);
                    const int64_t film = std::min<int64_t>(kEvenUm, least / 2); // a film is dry
                    have += um < 0 ? least : um < film ? 0 : std::min(um, least);
                    full += least;
                }
            int64_t given = 0;
            __int128 upTo = 0;
            for (size_t k = 0; k < deep.size() && rate > 0; ++k) {
                upTo += all > 0 ? share[k] : 1;
                const int64_t to = (int64_t)(rate * upTo / (all > 0 ? all : (__int128)deep.size())), part = to - given;
                given = to;
                if (part > 0) {
                    const int s = deepSide[k];
                    b.srcs.push_back({ (int)(deep[k] % W), (int)(deep[k] / W), part,
                                       s == swe::West ? v : s == swe::East ? -v : 0, s == swe::South ? v : s == swe::North ? -v : 0 });
                }
                // all of it from 1/4 of that, none up to 1/8 (a reach still draining), linear between
                if (part > 0 && 4 * have < full)
                    b.srcs.back().lowRate = (int64_t)((__int128)part * std::max<int64_t>(0, 8 * have - full) / full);
            }
        };
        if (anyOut) {
            std::vector<RunIn> bySide[4];
            for (int s = 0; s < 4; ++s) {
                for (int p = 1; p < W - 1; ++p) {
                    if (!crosses(col[at(s, p, 0)], in[s])) continue;
                    RunIn r{ s, p, p, false, 0, 0, 0, 0 };
                    for (; r.q < W - 1 && crosses(col[at(s, r.q, 0)], in[s]); ++r.q) {
                        r.comes |= goes(col[at(s, r.q, 0)], in[s]);
                        r.rate = std::max(r.rate, col[at(s, r.q, 0)].riverMm3s);
                        r.carved = std::max(r.carved, col[at(s, r.q, 0)].carvedUm);
                        r.width = std::max(r.width, col[at(s, r.q, 0)].widthMm);
                        r.slope = std::max(r.slope, col[at(s, r.q, 0)].slopeE6);
                    }
                    bySide[s].push_back(r);
                    p = r.q - 1;
                }
                if (pass == 2) for (const RunIn& r : bySide[s]) give({ r });
            }
            if (pass < 2) {
                // the ring: south, east, north, west; north and west run from the far corner back
                std::vector<RunIn> ring;
                for (const int s : { swe::South, swe::East, swe::North, swe::West }) {
                    if (s == swe::South || s == swe::East) ring.insert(ring.end(), bySide[s].begin(), bySide[s].end());
                    else ring.insert(ring.end(), bySide[s].rbegin(), bySide[s].rend());
                }
                auto oneReach = [&](const RunIn& a, const RunIn& second) {
                    return 100 * std::min(a.rate, second.rate) >= 99 * std::max(a.rate, second.rate) // within 1%
                        && noExit(a, second) && stripJoined(a, second);
                };
                std::vector<std::vector<RunIn>> groups;
                for (const RunIn& r : ring) {
                    if (!r.comes) continue; // only runs that come in may merge; the exit check still spans over the rest
                    if (!groups.empty() && oneReach(groups.back().back(), r)) groups.back().push_back(r);
                    else groups.push_back({ r });
                }
                if (groups.size() > 1 && groups.back().back().s != groups.front().front().s
                    && oneReach(groups.back().back(), groups.front().front())) {
                    // last with first over the ring's join: one reach, its runs in ring order
                    groups.back().insert(groups.back().end(), groups.front().begin(), groups.front().end());
                    groups.erase(groups.begin());
                }
                for (const auto& g : groups) give(g);
            }
        }
    }
    // (#6008) A stream that starts inside the window has no edge to come in by: its head is a source of the discharge it
    // starts with. One whose start is beside an edge inflow has that already.
    const size_t edgeSrcs = b.srcs.size();
    if (leaves[0] || leaves[1] || leaves[2] || leaves[3] || !toSea.empty())
        for (int j = 1; j < W - 1; ++j)
            for (int i = 1; i < W - 1; ++i) {
                const Column& c = col[(size_t)j * W + i];
                if (!c.head || c.flow == Flow::None || c.depthUm <= 0 || c.riverMm3s <= 0) continue;
                if (!toSea.empty() && !toSea[(size_t)j * W + i]) continue;
                if (std::none_of(b.srcs.begin(), b.srcs.begin() + (std::ptrdiff_t)edgeSrcs, [&](const Built::Src& o) {
                        return std::max(std::abs(o.i - i), std::abs(o.j - j)) <= kHeadNear;
                    }))
                    b.srcs.push_back({ i, j, c.riverMm3s });
            }
    // An outlet opens only with an inflow (an outflow-only edge would drain a lake). On an open side every column with water
    // the river does not leave by is a wall.
    const bool open = !b.srcs.empty();
    b.wall.assign((size_t)W * W, 0);
    for (const size_t q : offBox) b.wall[q] = 1;
    swe::Config c2;
    c2.nx = c2.ny = W;
    c2.tileSize = 16;
    c2.seamKeepsHead = true;
    // Where one river leaves: its discharge there. What came in and what joined on the way add up to it.
    int leaving = 0;
    int64_t outflow = 0, edgeIn = 0, headIn = 0;
    for (size_t k = 0; k < b.srcs.size(); ++k) (k < edgeSrcs ? edgeIn : headIn) += b.srcs[k].rate;
    for (int s = 0; open && s < 4; ++s)
        for (int p = 1; leaves[s] && p < W - 1; ++p) {
            int64_t rate = 0;
            for (; p < W - 1 && crosses(col[at(s, p, 0)], out[s]); ++p) rate = std::max(rate, col[at(s, p, 0)].riverMm3s);
            if (rate <= 0) continue;
            ++leaving;
            outflow = std::max(outflow, rate);
        }
    leaving -= corners;
    // Where one river leaves, the heads are part of what the edges leave to the outflow: never more than that (none where the
    // edges carry it all), the gains the rest
    if (leaving == 1 && outflow > 0 && headIn > std::max<int64_t>(0, outflow - edgeIn)) {
        const int64_t room = std::max<int64_t>(0, outflow - edgeIn);
        int64_t upTo = 0, given = 0;
        for (size_t k = edgeSrcs; k < b.srcs.size(); ++k) {
            upTo += b.srcs[k].rate;
            const int64_t to = (int64_t)((__int128)room * upTo / headIn);
            b.srcs[k].rate = to - given;
            given = to;
        }
        headIn = room;
    }
    // A river gains water along its way, a head most of all (4 to 13 m wide in 200 m). What each cross-section has more
    // than the one before joins it, gathered over 64 x 64 columns into the one tile there with the most river (a tile with
    // a source stays 2D). A step of over a quarter is no gain: the river there joins a larger one.
    if (open) {
        std::vector<int> runOf(col.size(), -1);
        for (size_t k = 0; k < runs.size(); ++k)
            for (int n = 0; n < runs[k].n; ++n) runOf[idx(runs[k], n)] = (int)k;
        std::vector<uint8_t> taken(col.size(), 0); // a column has one source
        for (const Built::Src& q : b.srcs) taken[(size_t)q.j * W + q.i] = 1;
        constexpr int kBlock = 64, kTile = 16;
        struct Gain { int64_t rate; std::vector<size_t> at; };
        std::vector<Gain> gains;
        int64_t gained = 0;
        for (int by = -(oy % kBlock); by < W; by += kBlock) // fixed in the region: a window further on has the same ones
            for (int bx = -(ox % kBlock); bx < W; bx += kBlock) {
                int64_t gain = 0;
                std::vector<size_t> tile[(kBlock / kTile) * (kBlock / kTile)];
                for (int j = std::max(0, by); j < std::min(W, by + kBlock); ++j)
                    for (int i = std::max(0, bx); i < std::min(W, bx + kBlock); ++i) {
                        const size_t q = (size_t)j * W + i;
                        const int r = runOf[q];
                        if (r < 0 || (!toSea.empty() && !toSea[q])) continue; // (#6865) nor gains elsewhere
                        const bool edge = i == 0 || j == 0 || i == W - 1 || j == W - 1;
                        if (col[q].depthUm > 0 && !taken[q] && !edge) tile[(j - by) / kTile * (kBlock / kTile) + (i - bx) / kTile].push_back(q);
                        const Flow f = col[q].flow;
                        const int ni = i + (f == Flow::East) - (f == Flow::West), nj = j + (f == Flow::North) - (f == Flow::South);
                        if (ni < 0 || nj < 0 || ni >= W || nj >= W) continue;
                        const int n = runOf[(size_t)nj * W + ni];
                        if (n < 0 || runs[n].rate <= runs[r].rate || runs[n].rate > runs[r].rate + runs[r].rate / 4) continue;
                        gain += (runs[n].rate - runs[r].rate) / runs[r].n;
                    }
                auto& most = *std::max_element(std::begin(tile), std::end(tile), [](const auto& x, const auto& y) { return x.size() < y.size(); });
                if (most.empty() || gain < 1000000) continue; // under 1 l/s
                gained += gain;
                gains.push_back({ gain, std::move(most) });
            }
        // the cross-sections of a bend overlap or leave gaps: their sum is off by some percent
        const bool fit = leaving == 1 && outflow > 0; // to what the edges and heads leave: none where they carry it all
        for (const Gain& g : gains) {
            const int64_t all = fit ? (int64_t)((__int128)g.rate * std::max<int64_t>(0, outflow - edgeIn - headIn) / gained) : g.rate, n = (int64_t)g.at.size();
            for (int64_t k = 0; k < n; ++k)
                b.srcs.push_back({ (int)(g.at[(size_t)k] % W), (int)(g.at[(size_t)k] / W), all / n + (k < all % n ? 1 : 0) });
        }
    }
    int64_t inflow = 0;
    __int128 passes = 0; // the outlet columns' depth^(5/3), um * (1e4 m^(1/3))^2
    for (const Built::Src& q : b.srcs) inflow += q.rate;
    for (int s = 0; open && s < 4; ++s) {
        if (!leaves[s]) continue;
        for (int p = 0; p < W; ++p) {
            const Column& c = col[at(s, p, 0)];
            // Dry ground stays open: what the river spills over it runs off. Held at a wall it filled a side valley 2.5 m deep,
            // and broke out when the window had moved on.
            if (p > 0 && p < W - 1 && c.flow == Flow::None && c.depthUm == 0) continue;
            if (p == 0 || p == W - 1 || !crosses(c, out[s])) { b.wall[at(s, p, 0)] = 1; continue; }
            const __int128 r = swe::CbrtE4(c.depthUm);
            passes += r * r * c.depthUm;
        }
    }
    // The outlet's rating is the one that passes the inflow at the river's own depth there: sqrt(S) = n Q / sum of h^(5/3).
    // (Its own slope would hold the water up or draw it down at the edge: an outlet in a flat pool has none.)
    const int64_t root = passes > 0 ? (int64_t)std::min<__int128>((__int128)3000000000ll * inflow / passes, 1000000) : 0; // sqrt(S) * 1e6
    for (int s = 0; open && s < 4; ++s) {
        if (!leaves[s]) continue;
        c2.edge[s] = swe::Edge::ManningOutflow;
        c2.edgeSlopeE6[s] = passes > 0 ? (int)std::clamp<int64_t>(root * root / 1000000, 1, kMaxOutletE6) : kMaxSlopeE6;
    }

    swe::Terrain3 rock(W, W, cfg.layers);
    b.genUm.assign((size_t)W * W, 0);
    b.plainUm.assign((size_t)W * W, -1);
    b.trueUm.assign((size_t)W * W, 0);
    b.topUm.assign((size_t)W * W, 0);
    b.ground.assign((size_t)W * W, {});
    std::map<size_t, swe::ColumnRock> parts;   // (#6092) those the parts leave a way through or stand in, in window columns
    std::map<size_t, swe::RockRuns> changed;   // (#5863) by window column; what was never visited is still generated over the source's ground
    edits.each(ox, oy, ox + W, oy + W, [&](int i, int j) {
        const size_t q = (size_t)(j - oy) * W + (i - ox);
        const Built::Ground g{ col[q].bedUm, col[q].roofK0, col[q].roofK1 };
        swe::ColumnRock c = edits.column(i, j, g.spans());
        changed[q] = swe::RunsOf(c.whole.empty() ? c.solid : c.whole, cfg.layers, kCellUm);
        if (c.whole.empty()) return;
        c.i = i - ox; c.j = j - oy;
        parts[q] = std::move(c);
    });
    std::vector<int64_t> floor((size_t)W * W, 0), lids((size_t)W * W, INT64_MAX);
    Cavities cavities = CavitiesOf(edits, cfg.layers, ox, oy, W, [&col](size_t q) {
        return Built::Ground{ col[q].bedUm, col[q].roofK0, col[q].roofK1 }.spans();
    });
    for (size_t q = 0; q < col.size(); ++q) {
        const Column& c = col[q];
        b.ground[q] = { c.bedUm, c.roofK0, c.roofK1 };
        if (b.wall[q]) continue;
        const int64_t tb = std::min(swe::SnapBedUm(c.bedUm, kCellUm), cfg.layers * kCellUm); // signed: a bed below the floor stays below it, so floor - trueUm counts it
        // a floor stays under the column's roof, and leaves the top layer open
        const int64_t lid = c.roofK1 > c.roofK0 ? std::min<int64_t>(c.roofK0, cfg.layers) : cfg.layers;
        b.trueUm[q] = tb;
        b.topUm[q] = std::max(tb, (lid - 1) * kCellUm);
        if (lid < cfg.layers) lids[q] = lid * kCellUm;
        // the solver's bed is up to 1/8 cell off the true one: keep the LEVEL, so a lake starts at rest
        if (c.depthUm > 0) b.genUm[q] = std::max<int64_t>(0, c.bedUm + c.depthUm - tb);
        Known& kn = known[q];
        // (#6244) may be left out of a save: no river, no edit
        if (c.flow == Flow::None && c.naturalDepthUm < 0 && !changed.count(q) && !parts.count(q)) b.plainUm[q] = b.genUm[q];
        // One a save left out comes back as it was saved, from the ground as generated (without the edits, which may be newer
        // than the save): swapIn stores it, so ground that rose since moves its water as for a saved column
        if (kn.plain && kn.total < 0) {
            const bool cut = c.naturalDepthUm >= 0;
            const int64_t bed = cut ? c.bedUm + c.cutUm : c.bedUm, depth = cut ? c.naturalDepthUm : c.depthUm;
            const int64_t snapped = std::min(swe::SnapBedUm(bed, kCellUm), cfg.layers * kCellUm);
            kn.total = depth > 0 ? std::max<int64_t>(0, bed + depth - snapped) : 0; // settling must not fill it
            b.left.push_back({ (int32_t)q, kn.total, snapped, c.roofK1 <= c.roofK0 });
        }
        int64_t total = kn.total >= 0 ? kn.total : b.genUm[q];
        if (const auto it = parts.find(q); it != parts.end()) { // as rockOf: cut open only where no floor is raised over the ground
            const swe::RockRuns r = swe::RunsOf(it->second.solid, cfg.layers, kCellUm);
            const int64_t ground = TrueBedUm(it->second.solid, r);
            const int64_t was = !kn.raised ? -1 : kn.pinned ? b.trueUm[q] + kn.floor : kn.floor;
            if (SimFloorUm(ground, TopUm(r, cfg.layers), total, was, cfg.capUm) > ground) parts.erase(it);
            else changed[q] = r;
        }
        // (#6562) a mine that comes from the source (after a load) under a floor that was raised: as a dug column below
        if (kn.raised && c.naturalDepthUm >= 0 && c.roofK1 > c.roofK0 && !changed.count(q))
            changed[q] = swe::RunsOf(b.ground[q].spans(), cfg.layers, kCellUm);
        const bool level = !kn.raised && edits.hasParts(ox + (int)(q % W), oy + (int)(q / W)); // its last floor was the parts' own top
        if (const auto it = changed.find(q); it != changed.end()) {
            const int i = (int)(q % W) + ox, j = (int)(q / W) + oy;
            std::vector<swe::SolidSpan> solid = edits.column(i, j, b.ground[q].spans(), false).solid;
            auto floorOver = [&](int64_t bed) { // as floor[q] below
                return kn.pinned && !level ? bed + kn.floor
                                           : SimFloorUm(bed, (cfg.layers - 1) * kCellUm, total, level || kn.pinned ? -1 : kn.floor, cfg.capUm);
            };
            // (#6427) a closed cavity under the water, held: the bed the water was kept over (never kept: the generated one)
            const int64_t held = kn.pinned ? kn.rock : kn.bed >= 0 ? kn.bed : b.trueUm[q];
            // (a stored column that stood on its roof stays there when it has run dry, or water beside it would fall in)
            if ((total > 0 || kn.bed >= 0 || kn.pinned) && BuryClosed(solid, cavities, i, j, held, held + total))
                it->second = swe::RunsOf(solid, cfg.layers, kCellUm);
            // a roof over the generated ground (a deck, an arch) only where the floor over the true ground gets past it too, or
            // where the floor already stands over it (rockOf). A resume buries what was buried when saved
            const int64_t reach = SimFloorUm(TrueBedUm(solid, it->second), (cfg.layers - 1) * kCellUm, total,
                                             level || kn.pinned ? -1 : kn.floor, cfg.capUm);
            const bool up = reach > TrueBedUm(solid, it->second); // the floor is raised over the ground
            const int64_t buried = BuriedUm(it->second, [&](int64_t bottom, int64_t top) {
                if (kn.pinned) return kn.raised && top <= kn.rock; // not raised: none (a shut column's true bed is its old ground)
                if (up && reach > bottom - kCellUm) return true; // it cuts into the roof, which leaves no room over it
                return (top < c.bedUm + kCellUm || reach > top || (kn.raised && kn.floor > top)) && floorOver(top) > top;
            });
            if (buried > 0) {
                solid.push_back({ 0, buried });
                it->second = swe::RunsOf(solid, cfg.layers, kCellUm);
            }
            b.trueUm[q] = TrueBedUm(solid, it->second);
            b.topUm[q] = TopUm(it->second, cfg.layers);
            lids[q] = LidUm(it->second);
        } else if (c.roofK1 > c.roofK0) { // (#6427) a mine dug before the source sampled the column is its own roof
            // never kept: the bed and the water as before the dig (Column::cutUm, naturalDepthUm)
            const int64_t made = std::min(swe::SnapBedUm(c.bedUm + c.cutUm, kCellUm), cfg.layers * kCellUm);
            const int64_t held = kn.pinned ? kn.rock : kn.bed >= 0 ? kn.bed : made;
            const int64_t um = kn.total < 0 && c.naturalDepthUm >= 0 ? c.naturalDepthUm : total;
            std::vector<swe::SolidSpan> solid = b.ground[q].spans();
            if ((um > 0 || kn.bed >= 0 || kn.pinned) && BuryClosed(solid, cavities, (int)(q % W) + ox, (int)(q / W) + oy, held, held + um)) {
                const swe::RockRuns r = swe::RunsOf(solid, cfg.layers, kCellUm);
                changed[q] = r;
                b.trueUm[q] = TrueBedUm(solid, r);
                b.topUm[q] = TopUm(r, cfg.layers);
                lids[q] = LidUm(r);
                b.plainUm[q] = -1; // the bed it is kept over is in the save alone
                if (kn.total < 0) b.genUm[q] = total = um;
            }
        }
        floor[q] = kn.pinned && !level ? b.trueUm[q] + kn.floor
                                       : SimFloorUm(b.trueUm[q], b.topUm[q], total, level || kn.pinned ? -1 : kn.floor, cfg.capUm);
    }
    // the refused columns: roofed, beside a floor raised over an open way in. All from the walls before this pass
    std::vector<size_t> refused;
    for (size_t q = 0; q < col.size(); ++q)
        if (!b.wall[q] && Mouth(W, q, lids[q], b.wall, b.trueUm, [&](size_t n) { return floor[n]; })) refused.push_back(q);
    for (const size_t q : refused) b.wall[q] = 1;
    if (open) c2.river = Roughness(col);
    if (open && cfg.settleMaxTicks > 0) {
        std::vector<int> outlets;
        for (int s = 0; s < 4; ++s)
            for (int p = 1; leaves[s] && p < W - 1; ++p)
                if (const size_t q = at(s, p, 0); !b.wall[q] && crosses(col[q], out[s])) outlets.push_back((int)q);
        StartProfile(b, col, known, floor, outlets, c2.river);
    }
    b.srcs.erase(std::remove_if(b.srcs.begin(), b.srcs.end(), [&](const Built::Src& s) { return b.wall[(size_t)s.j * W + s.i] != 0; }),
                 b.srcs.end());
    for (int j = 0; j < W; ++j)
        for (int i = 0; i < W; ++i) {
            const size_t q = (size_t)j * W + i;
            const Column& c = col[q];
            if (b.wall[q]) {
                for (int k = 0; k < cfg.layers; ++k) rock.set(i, j, k, true);
                continue;
            }
            if (const auto it = changed.find(q); it != changed.end()) {
                rock.setBedUm(i, j, floor[q]);
                const std::vector<int32_t>& runs = it->second.runs;
                for (size_t a = it->second.groundK() > 0 ? 2 : 0; a < runs.size(); a += 2)
                    for (int k = runs[a]; k < runs[a + 1]; ++k) rock.set(i, j, k, true);
                continue;
            }
            rock.setBedUm(i, j, floor[q] == b.trueUm[q] ? c.bedUm : floor[q]);
            for (int k = std::max<int>(c.roofK0, 0); k < std::min<int>(c.roofK1, cfg.layers); ++k) rock.set(i, j, k, true);
        }
    for (const ExtraRock& r : extra)
        if (!b.wall[(size_t)r.q])
            for (int k = std::max<int>(r.k0, 0); k < std::min<int>(r.k1, cfg.layers); ++k) rock.set(r.q % W, r.q / W, k, true);
    b.h = std::make_unique<swe::Hybrid>(c2, swe::Config3{}, rock, cfg.tier);
    std::vector<swe::ColumnRock> placed;
    for (auto& [q, c] : parts)
        if (!b.wall[q]) placed.push_back(std::move(c));
    if (!placed.empty()) {
        const std::vector<size_t> level = Level(edits, *b.h, ox, oy, W, b.wall, b.trueUm);
        b.h->setColumns(placed);
        Follow(level, *b.h, W, cfg.layers, b.trueUm, b.topUm);
        for (const size_t q : level) floor[q] = b.trueUm[q];
    }
    for (const Run& r : runs) {
        if (!open || b.wall[idx(r, 0)] || b.wall[idx(r, r.n - 1)]) continue;
        const int sign = r.f == Flow::East || r.f == Flow::North ? 1 : -1;
        if (r.rate > 0) b.sections.push_back({ r.axis == 0 ? r.a : r.p, r.axis == 0 ? r.p : r.a, r.n, r.axis, sign, r.rate });
    }
    b.river.assign(col.size(), 0);
    for (size_t q = 0; q < col.size(); ++q) b.river[q] = !b.wall[q] && col[q].flow != Flow::None;
    b.outCross.assign(col.size(), 0);
    for (size_t q = 0; q < col.size(); ++q)
        if (!b.wall[q])
            for (int s = 0; s < 4; ++s)
                if (col[q].flow == out[s] || col[q].cross == out[s]) b.outCross[q] |= (uint8_t)(1 << s);
    for (int s = 0; open && s < 4; ++s) { // (#6047) an exit for each run of river columns leaving by a side
        const size_t first = b.exits.size();
        for (int p = 1; leaves[s] && p < W - 1; ++p) {
            int e = p;
            while (e < W - 1 && !b.wall[at(s, e, 0)] && crosses(col[at(s, e, 0)], out[s])) ++e;
            if (e > p) b.exits.push_back({ s, (p + e) / 2, {} });
            p = std::max(p, e);
        }
        for (int p = 1; b.exits.size() > first && p < W - 1; ++p) {
            const size_t q = at(s, p, 0);
            if (b.wall[q]) continue;
            size_t near = first;
            for (size_t n = first + 1; n < b.exits.size(); ++n)
                if (std::abs(b.exits[n].p - p) < std::abs(b.exits[near].p - p)) near = n;
            b.exits[near].cols.push_back({ (int32_t)q, b.genUm[q] });
        }
    }
    if (open && !toSea.empty()) // (#6916) a mouth window: the columns sinkSea() takes from, for the settle
        for (size_t q = 0; q < col.size(); ++q) {
            const Column& c = col[q];
            if (b.wall[q] || b.river[q] || changed.count(q) || c.cutUm != 0 || c.depthUm <= 0 || std::abs(c.bedUm + c.depthUm - cfg.seaUm) > 10000 ||
                b.trueUm[q] != std::min(swe::SnapBedUm(c.bedUm, kCellUm), cfg.layers * kCellUm)) continue;
            b.sea.push_back((int32_t)q);
        }
    if (open && cfg.settleMaxTicks > 0) Settle(b, cfg, c2, rock, placed, col, known, floor, js, stop);
    // only now: the outlet, the profile and the settled water are the natural river's
    // A corner column can be two reaches'. A window has one source a column: where one of them is lowered, the larger stays.
    auto live = [](const Built::Src& s) { return s.lowRate >= 0 ? s.lowRate : s.rate; };
    for (size_t k = 0; k < b.srcs.size(); ++k)
        for (size_t o = b.srcs.size() - 1; o > k; --o) {
            Built::Src &s = b.srcs[k], &other = b.srcs[o];
            if (s.i != other.i || s.j != other.j || (s.lowRate < 0 && other.lowRate < 0)) continue;
            const int64_t most = std::max(live(s), live(other));
            if (live(other) > live(s)) s = other; // with its velocity
            s.lowRate = most;
            b.srcs.erase(b.srcs.begin() + (std::ptrdiff_t)o);
        }
    for (Built::Src& s : b.srcs) s.rate = live(s);
    for (const auto& r : cut) b.h->prepareBox(r);
    b.ms = MsSince(start);
    return b;
}

std::vector<Site::SourceAt> Site::sources() const {
    std::vector<SourceAt> out;
    for (const Built::Src& s : srcs) out.push_back({ ox + s.i, oy + s.j, s.rate });
    return out;
}

std::vector<std::array<int, 4>> Site::cutBoxes(int nx, int ny) const {
    return h ? h->cutBoxes(nx - ox, ny - oy, cfg.window, cfg.window) : std::vector<std::array<int, 4>>{};
}

std::vector<Site::Known> Site::known(int nx, int ny) const {
    const int W = cfg.window;
    std::vector<Known> k((size_t)W * W);
    for (int j = 0; j < W; ++j)
        for (int i = 0; i < W; ++i) {
            const int ri = nx + i, rj = ny + j;
            Known& c = k[(size_t)j * W + i];
            if (loaded(ri, rj)) c = { waterUm(ri, rj), h->bedUm(ri - ox, rj - oy), FaceVel(*h, 0, ri - ox, rj - oy), FaceVel(*h, 1, ri - ox, rj - oy),
                                       h->bedUm(ri - ox, rj - oy) > trueUm[(size_t)(rj - oy) * W + (ri - ox)], false, false, -1,
                                       trueUm[(size_t)(rj - oy) * W + (ri - ox)] };
            else if (const int64_t* s = stored(ri, rj)) { c.total = *s; c.bed = store.at(TileKey(ri, rj)).bed[TileCell(ri, rj)]; }
            else c.plain = Has(skipped, ri, rj);
        }
    return k;
}

std::vector<int64_t> Site::aboveEdges(int nx, int ny) const {
    const int W = cfg.window;
    std::vector<int64_t> um((size_t)4 * W, -1);
    for (int s = 0; s < 4; ++s)
        for (int p = 0; p < W; ++p) {
            const int i = nx + (s == swe::West ? -1 : s == swe::East ? W : p), j = ny + (s == swe::South ? -1 : s == swe::North ? W : p);
            if (i >= 0 && j >= 0 && i < cfg.regionNx && j < cfg.regionNy) um[(size_t)s * W + p] = waterUm(i, j);
        }
    return um;
}

// The swap is no sooner than a tick of the live window, so a build done early changes nothing. Until the swap the live window
// runs on (a late build too, unless overdue()), and swapIn takes its water as it is then.
void Site::trySwap(int px, int py) {
    if (!pend) return;
    if (!covers(pend->ox, pend->oy, px, py)) { // fast travel: left behind
        pend->left = true;
        pend->stop.store(true);
    }
    if (h) {
        if (h->tickNo() < pend->at) return;
        if (h->tickNo() <= dropTick) return; // a drop has to land first, a left build too: dropped at a tick the job has no say in
    }
    if (!pend->done.load()) return;
    if (pend->resume) { // (#6368) not restored: the build is thrown away and update() asks for a plain one
        if (pend->left || !restoreMotion(pend->b)) {
            LOG_WARN("World", "S0 load: the saved water motion does not fit the window, so the water starts at rest\n");
            motion.clear();
            ++changes; // the cached words hold it
        }
    } else if (pend->left || pend->b.stopped) ++nStale;
    else if (!pend->b.steady && !pend->b.late) refuse(pend->b);
    else swapIn(std::move(pend->b));
    pend.reset();
}

bool Site::overdue() const {
    if (!pend || !h || h->tickNo() < pend->at || h->tickNo() <= dropTick) return false;
    // a build the player has left behind too is never waited for: nobody sees this window, and it is dropped when done
    return cfg.pinSwap || (!pend->left && !pend->done.load() && !covers(atX, atY));
}

void Site::submit() {
    jobs->submit(kBuildPriority, [p = pend, js = jobs, c = cfg, src = source] {
        p->b = Build(c, *src, p->ox, p->oy, p->known, p->above, p->edits, p->cut, js, &p->stop);
        p->done.store(true);
    }, true); // background (#5872): a window build must not keep WorldIdle() false
}

void Site::update(int px, int py) {
    if (gNetRole != NetRole::Offline) return;
    swapWaits = false;
    atX = px;
    atY = py;
    // a build job dropped unrun (JobSystem::clearQueued) let go of its Pending: the same build again
    // use_count first: a job that ends between the two reads has set done before it let go
    if (pend && pend.use_count() == 1 && !pend->done.load()) submit();
    trySwap(px, py);
    if (!h && !pend && !motion.empty()) resume(px, py);
    if (pend) return;
    if (px < 0 || py < 0 || px >= cfg.regionNx || py >= cfg.regionNy) return; // no window covers it
    const int W = cfg.window;
    auto origin = [&](int p, int n) { return (std::clamp(p - W / 2 + 8, 0, n - W) / 16) * 16; };
    int nx = origin(px, cfg.regionNx), ny = origin(py, cfg.regionNy);
    bool move = !h || std::max(std::abs(px - (ox + W / 2)), std::abs(py - (oy + W / 2))) >= cfg.moveAt;
    if (h && nx == ox && ny == oy) move = false; // at the region's edge
    if (move && nx == badX && ny == badY) return; // its river did not settle: the old water until the player is further on
    if (!move) {
        if (!refloor || h->tickNo() - builtAt < kRefloorTicks || !covers(ox, oy, px, py)) return;
        nx = ox;
        ny = oy;
    }
    if (!jobs && h && h->tickNo() <= dropTick) { // built here and now: not before the drop has landed
        swapWaits = true;
        return;
    }
    basinsStale = true; // its columns are left alone
    pend = std::make_shared<Pending>();
    pend->ox = nx;
    pend->oy = ny;
    pend->at = h ? h->tickNo() + cfg.swapTicks : 0;
    if (h && gDiag.log) { // diag (#6913): the stored columns this window brings back, against the settled start
        int n = 0, off = 0, high = 0;
        double sum = 0;
        for (int j = 0; j < W; ++j)
            for (int i = 0; i < W; ++i) {
                const int ri = nx + i, rj = ny + j;
                if (loaded(ri, rj) || !stored(ri, rj)) continue;
                const auto at = gDiag.start.find((uint64_t)rj << 32 | (uint32_t)ri);
                if (at == gDiag.start.end()) continue;
                Tile& t = store.at(TileKey(ri, rj));
                const int c = TileCell(ri, rj);
                const int64_t want = std::max<int64_t>(0, at->second - t.bed[c]), diff = want - t.um[c];
                ++n, off += std::llabs(diff) > 50000, high += diff < -50000, sum += -diff * 1e-6;
                if (gDiag.depth || gDiag.depthAll) {
                    unplain(t, c);
                    t.um[c] = want;
                    past.edits += diff;
                }
            }
        printf("DIAG returning stored wet cols %d, off start by > 0.05 m %d (high %d), stored - start %+.1f m3\n", n, off, high, sum);
    }
    pend->known = known(nx, ny);
    pend->above = aboveEdges(nx, ny);
    pend->edits = edits;
    pend->cut = cutBoxes(nx, ny);
    sinceBuild.clear();
    if (jobs) return submit();
    pend->b = Build(cfg, *source, nx, ny, pend->known, pend->above, pend->edits, pend->cut, nullptr, nullptr);
    pend->done.store(true);
    trySwap(px, py);
}

// The water of a river's source arrives with the speed that carries its discharge at the depth there now (held to the waves'
// at the river's own depth: Src::velX, velY). The face it flows on by takes that speed in, and what the solver takes from
// that face because the one behind the source stands still: the water did not start from rest there. Without it the river
// stood a velocity head high in the first columns (0.2 m at 2 m/s, 0.5 m at 3.3 m/s).
void Site::PushSources(swe::Grid& g, const std::vector<Built::Src>& srcs, int64_t ticks) {
    for (const Built::Src& s : srcs) {
        if (s.velX == 0 && s.velY == 0) continue; // joins at the river's own velocity
        const int64_t h = g.depthUm(s.i, s.j), um = s.rate * ticks / 40000; // a tick is 25 ms
        if (h < 10000) continue;
        const int axis = s.velX ? 0 : 1, sign = (axis == 0 ? s.velX : s.velY) > 0 ? 1 : -1;
        const int di = axis == 0 ? 1 : 0, dj = 1 - di, fwd = sign > 0 ? 1 : 0;
        const int ni = s.i + sign * di, nj = s.j + sign * dj;
        if (ni < 0 || nj < 0 || ni >= g.nx() || nj >= g.ny() || g.bedUm(ni, nj) >= g.bedUm(s.i, s.j) + h) continue;
        const int64_t v = std::min(s.rate * 1000000 / h, std::abs(axis == 0 ? s.velX : s.velY));
        const int fi = s.i + di * fwd, fj = s.j + dj * fwd;
        const int64_t u = sign * g.faceVelE9(axis, fi, fj), behind = sign * g.faceVelE9(axis, s.i + di * (1 - fwd), s.j + dj * (1 - fwd));
        const int64_t lost = u > 0 ? std::max<int64_t>(0, u - behind) : 0;
        // the face's water: half of each column beside it
        const int64_t du = (int64_t)((__int128)um * (2 * (v - u) + lost) / (h + g.depthUm(ni, nj)));
        if (du) g.setFaceVelE9(axis, fi, fj, sign * (u + du));
    }
}

void Site::refuse(const Built& b) {
    ++nUnsteady;
    badX = b.ox;
    badY = b.oy;
    changedAt(sinceBuild); // what changed while it was building was not in it
    LOG_WARN("Water", "S0: the river at window (%d, %d) did not settle in %d ticks (%.0f ms): the old water stays there\n", b.ox, b.oy, b.settleTicks, b.ms);
}

// Is a river's water steady? Its mean over a block of time against the two blocks before: the changes shrink by a factor, and
// what is still to come if they go on so (a geometric series) is under 1 part in 200. Twice in a row.
constexpr int kSettleBlock = 1200, kSettleStep = 40; // ticks: 30 s, 1 s
constexpr int kSettleRunIn = 2 * kSettleStep;        // (#6648) 3D ticks run in the build when the 2D budget ran out: the boxes
                                                     // open off the game thread, then the window goes live late
struct Steady {
    int64_t last = -1, change = -1;
    int calm = 0;
    bool add(int64_t sum) { // a block's
        const int64_t c = last >= 0 ? std::abs(sum - last) : -1;
        const bool near = c >= 0 && change >= 0 && (c <= sum / 100000 || (c < change && (__int128)c * c * 200 <= (__int128)sum * (change - c)));
        calm = near ? calm + 1 : 0;
        change = c;
        last = sum;
        return calm >= 2;
    }
};

int64_t Site::FaceVel(const swe::Hybrid& w, int axis, int i, int j) {
    const int x = axis == 0 ? i - 1 : i, y = axis == 0 ? j : j - 1;
    if (x < 0 || y < 0) return 0; // an edge face has its rating
    if (w.boxAt(i, j) < 0 && w.boxAt(x, y) < 0) return w.g.faceVelE9(axis, i, j);
    const swe::ColumnProbe p = w.probe(x, y), n = w.probe(i, j); // weighted by their water
    const int64_t d = p.depthUm + n.depthUm;
    return d > 0 ? (p.depthUm * (axis == 0 ? p.uMmS : p.vMmS) + n.depthUm * (axis == 0 ? n.uMmS : n.vMmS)) / d * 1000000 : 0;
}

std::shared_ptr<const swe::RiverBed> Site::Roughness(const std::vector<Column>& col) {
    RoughIn in;
    in.W = (int)std::lround(std::sqrt((double)col.size()));
    for (const Column& c : col) {
        const bool river = c.flow != Flow::None && c.riverMm3s > 0;
        const int64_t ground = c.bedUm + c.cutUm, depth = c.naturalDepthUm >= 0 ? c.naturalDepthUm : c.depthUm; // no edits
        in.bedUm.push_back(ground);
        in.levelUm.push_back(depth > 0 ? ground + depth : -1);
        in.rateMm3s.push_back(c.riverMm3s);
        in.widthMm.push_back(river ? std::max(c.widthMm, 1) : 0);
        in.carvedUm.push_back(c.carvedUm);
    }
    auto bed = std::make_shared<swe::RiverBed>();
    Rough n = RiverRoughness(in);
    bed->nE4 = std::move(n.nE4);
    bed->overE4 = std::move(n.overE4);
    if (std::all_of(bed->nE4.begin(), bed->nE4.end(), [](uint16_t n) { return n == kRoughE4; })) return nullptr;
    for (const int64_t l : in.levelUm) bed->levelUm.push_back((int32_t)std::max<int64_t>(l, 0));
    return bed;
}

void Site::StartProfile(Built& b, const std::vector<Column>& col, const std::vector<Known>& known, const std::vector<int64_t>& floor,
                        const std::vector<int>& outlets, std::shared_ptr<const swe::RiverBed> rough) {
    ProfileIn in;
    in.rough = std::move(rough);
    in.W = (int)std::lround(std::sqrt((double)col.size()));
    in.bedUm = floor;
    in.rateMm3s.assign(col.size(), 0);
    in.levelUm.assign(col.size(), -1);
    in.outlets = outlets;
    in.side.assign(col.size(), 0);
    bool any = false;
    for (size_t q = 0; q < col.size(); ++q) {
        in.side[q] = !b.wall[q] && col[q].flow == Flow::None && col[q].depthUm == 0 && known[q].total < 0;
        if (b.wall[q] || col[q].flow == Flow::None) continue;
        in.rateMm3s[q] = col[q].riverMm3s;
        if (known[q].total >= 0) in.levelUm[q] = b.trueUm[q] + known[q].total;
        else any = true;
    }
    if (!any) return;
    for (const int q : outlets) // the river as it is outside the window
        if (known[(size_t)q].total < 0) in.levelUm[(size_t)q] = b.trueUm[(size_t)q] + b.genUm[(size_t)q];
    Profile p = SteadyProfile(in);
    for (size_t q = 0; q < col.size(); ++q)
        if (known[q].total < 0 && p.levelUm[q] >= 0) b.genUm[q] = std::max<int64_t>(0, p.levelUm[q] - b.trueUm[q]);
    b.velX.assign(col.size(), 0); // from the columns' to their west and south faces
    b.velY.assign(col.size(), 0);
    auto wet = [&](size_t q) { return p.levelUm[q] > floor[q]; };
    for (size_t q = 0; q < col.size(); ++q) {
        if (!wet(q)) continue;
        if (q % (size_t)in.W > 0 && wet(q - 1)) b.velX[q] = (p.velX[q] + p.velX[q - 1]) / 2;
        if (q >= (size_t)in.W && wet(q - (size_t)in.W)) b.velY[q] = (p.velY[q] + p.velY[q - (size_t)in.W]) / 2;
    }
}

// A strip's blocks, ticks (10 s); the tiles round it that run with it. The 2D grid steps two ticks at a time where the waves
// allow it. (A whole window needs its 30 s blocks: by 10 s ones a pool that drains slowly passes for steady.)
constexpr int kStripBlock = 400, kNear = 2, kStripTicks = 2;

bool Site::Fresh(const std::vector<Known>& known) {
    return std::none_of(known.begin(), known.end(), [](const Known& k) { return k.floor >= 0; });
}

void Site::SettleStrip(Built& b, const Config& cfg, const swe::Config& c2, const std::vector<Column>& col, const std::vector<Known>& known,
                       const std::vector<int64_t>& floor, JobSystem* js, const std::atomic<bool>* stop) {
    const int W = cfg.window, S = c2.tileSize, T = (W + S - 1) / S;
    auto tileOf = [&](size_t q) { return (int)(q / W) / S * T + (int)(q % W) / S; };
    std::vector<int> away((size_t)T * T, T); // tiles to the nearest river column that came in, as a king walks
    std::vector<size_t> fresh;
    for (size_t q = 0; q < col.size(); ++q)
        if (!b.wall[q] && col[q].flow != Flow::None && known[q].total < 0) { away[(size_t)tileOf(q)] = 0; fresh.push_back(q); }
    for (int d = 0; d <= kNear; ++d)
        for (int t = 0; t < T * T; ++t)
            if (away[(size_t)t] == d)
                for (int y = std::max(0, t / T - 1); y <= std::min(T - 1, t / T + 1); ++y)
                    for (int x = std::max(0, t % T - 1); x <= std::min(T - 1, t % T + 1); ++x)
                        away[(size_t)y * T + x] = std::min(away[(size_t)y * T + x], d + 1);
    swe::Config cg = c2;
    cg.maxSubstepUs *= kStripTicks;
    swe::Grid w(cg);
    std::vector<int64_t> deep(col.size(), 0);  // as in Settle
    std::vector<size_t> held;
    std::vector<int32_t> depth(col.size(), 0);
    for (size_t q = 0; q < col.size(); ++q) {  // the live water's own speed, where both columns of a face are in the window
        const int i = (int)(q % W), j = (int)(q / W), d = away[(size_t)tileOf(q)];
        w.setBedUm(i, j, d > kNear + 1 ? swe::kBlockedBedUm : b.h->g.bedUm(i, j));
        if (d <= kNear + 1) w.setCut(i, j, b.h->g.cut(i, j)); // (#6092)
        if (i > 0 && known[q].floor >= 0 && known[q - 1].floor >= 0) b.velX[q] = known[q].velX;
        if (j > 0 && known[q].floor >= 0 && known[q - W].floor >= 0) b.velY[q] = known[q].velY;
        if (b.wall[q] || d > kNear + 1) continue;
        const int64_t um = known[q].total >= 0 ? known[q].total : b.genUm[q];
        deep[q] = std::max(std::clamp<int64_t>(floor[q] - b.trueUm[q], 0, um), um - cfg.capUm);
        depth[q] = (int32_t)(um - deep[q]);
        if (depth[q] > 0) w.setDepthUm(i, j, depth[q]);
        if (d == kNear + 1) held.push_back(q);
    }
    // The held water passes the river's discharge. The live one may pass less for a while: after a move a pool above the old
    // outlet still fills, and a strip settled on that would rise once it is full. One factor, the middle one of the sections
    // there (in a bend a section holds only part of the river); 1 in a steady river.
    std::vector<double> want;
    for (const Built::Section& s : b.sections) {
        __int128 flow = 0; // um * 1e-9 m/s over columns 1 m wide
        bool in = true;
        for (int n = 0; n < s.n && in; ++n) {
            const size_t q = (size_t)(s.axis == 0 ? s.j + n : s.j) * W + (s.axis == 0 ? s.i : s.i + n), back = s.axis == 0 ? 1 : W;
            in = away[(size_t)tileOf(q)] == kNear + 1 && (s.axis == 0 ? s.i : s.j) > 0 && known[q].floor >= 0;
            if (in) flow += (__int128)(s.axis == 0 ? b.velX : b.velY)[q] * depth[s.sign > 0 ? q - back : q];
        }
        if (in && flow * s.sign > 0) want.push_back((double)s.rate * 1e6 / (double)(flow * s.sign));
    }
    if (!want.empty()) {
        std::nth_element(want.begin(), want.begin() + (long)(want.size() / 2), want.end());
        const double f = std::clamp(want[want.size() / 2], 0.67, 1.5);
        for (const size_t q : held) {
            b.velX[q] = (int64_t)((double)b.velX[q] * f);
            b.velY[q] = (int64_t)((double)b.velY[q] * f);
        }
    }
    auto setVel = [&](size_t q) {
        const int i = (int)(q % W), j = (int)(q / W);
        if (i > 0 && b.velX[q] != w.faceVelE9(0, i, j)) w.setFaceVelE9(0, i, j, b.velX[q]);
        if (j > 0 && b.velY[q] != w.faceVelE9(1, i, j)) w.setFaceVelE9(1, i, j, b.velY[q]);
    };
    for (size_t q = 0; q < col.size(); ++q)
        if (depth[q] > 0) setVel(q);
    std::vector<Built::Src> srcs;
    for (const Built::Src& s : b.srcs)
        if (away[(size_t)tileOf((size_t)s.j * W + s.i)] <= kNear) { srcs.push_back(s); w.setSourceMm3s(s.i, s.j, s.rate); }
    w.setJobs(js);
    int64_t rest = 0; // the window's other river water: steady is judged on the whole window's, as in Settle
    for (size_t q = 0; q < col.size(); ++q)
        if (!b.wall[q] && col[q].flow != Flow::None && known[q].total >= 0) rest += known[q].total;
    const int budget = Fresh(known) ? cfg.budget2D : 0;
    Steady steady;
    b.steady = false;
    while (b.settleTicks < cfg.settleMaxTicks && !b.steady && !(budget > 0 && b.settleTicks >= budget)) {
        int64_t sum = 0;
        for (int t = kStripTicks; t <= kStripBlock; t += kStripTicks) {
            if (stop && stop->load(std::memory_order_relaxed)) { b.stopped = true; return; }
            PushSources(w, srcs, kStripTicks);
            w.step(25000 * kStripTicks);
            for (const size_t q : held) {
                const int i = (int)(q % W), j = (int)(q / W);
                if (w.depthUm(i, j) != depth[q]) w.setDepthUm(i, j, depth[q]);
                if (depth[q] > 0) setVel(q);
            }
            if (t % kSettleStep) continue;
            for (const size_t q : fresh) sum += w.depthUm((int)(q % W), (int)(q / W));
        }
        b.settleTicks += kStripBlock;
        b.steady = steady.add(sum + rest * (kStripBlock / kSettleStep));
    }
    b.late = !b.steady && budget > 0 && b.settleTicks >= budget;
    for (size_t q = 0; q < col.size(); ++q) {
        if (b.wall[q] || away[(size_t)tileOf(q)] > kNear) continue;
        const int i = (int)(q % W), j = (int)(q / W);
        if (known[q].total < 0) b.genUm[q] = w.depthUm(i, j) + deep[q];
        b.velX[q] = i > 0 ? w.faceVelE9(0, i, j) : 0;
        b.velY[q] = j > 0 ? w.faceVelE9(1, i, j) : 0;
    }
}

void Site::Settle(Built& b, const Config& cfg, const swe::Config& c2, const swe::Terrain3& rock, const std::vector<swe::ColumnRock>& parts, const std::vector<Column>& col,
                  const std::vector<Known>& known, const std::vector<int64_t>& floor, JobSystem* js, const std::atomic<bool>* stop) {
    const int W = cfg.window;
    bool any = false;
    for (size_t q = 0; q < col.size() && !any; ++q) any = !b.wall[q] && col[q].flow != Flow::None && known[q].total < 0 && b.genUm[q] > 0;
    if (!any) {
        b.velX.clear();
        b.velY.clear();
        return;
    }
    if (std::any_of(known.begin(), known.end(), [](const Known& k) { return k.total >= 0; })) {
        SettleStrip(b, cfg, c2, col, known, floor, js, stop);
        return;
    }
    auto run = std::make_unique<swe::Hybrid>(c2, swe::Config3{}, rock, cfg.tier);
    swe::Hybrid& w = *run;
    if (!parts.empty()) w.setColumns(parts);
    // First on a 2D grid alone, two ticks a step as SettleStrip does, then with the 3D boxes its steady flow asks for. A box
    // holds a river up (0.26 m in a 13 m channel), and one the filling opened keeps itself open: two windows on one river
    // would settle apart.
    swe::Config cg = c2;
    cg.maxSubstepUs *= kStripTicks;
    swe::Grid flat(cg);
    std::vector<int64_t> deep(col.size(), 0); // under the floor, or over the cap: counted, as swapIn does
    for (size_t q = 0; q < col.size(); ++q) {
        const int i = (int)(q % W), j = (int)(q / W);
        const int64_t um = b.wall[q] ? 0 : b.genUm[q];
        flat.setBedUm(i, j, w.g.bedUm(i, j));
        flat.setCut(i, j, w.g.cut(i, j)); // (#6092)
        deep[q] = std::max(std::clamp<int64_t>(floor[q] - b.trueUm[q], 0, um), um - cfg.capUm);
        if (um > deep[q]) flat.setDepthUm(i, j, (int32_t)(um - deep[q]));
    }
    for (size_t q = 0; q < col.size(); ++q) { // the profile's speed
        if (b.velX[q]) flat.setFaceVelE9(0, (int)(q % W), (int)(q / W), b.velX[q]);
        if (b.velY[q]) flat.setFaceVelE9(1, (int)(q % W), (int)(q / W), b.velY[q]);
    }
    b.velX.clear();
    b.velY.clear();
    for (const Built::Src& s : b.srcs) {
        flat.setSourceMm3s(s.i, s.j, s.rate);
        w.setSourceMm3s(s.i, s.j, s.rate);
    }
    flat.setJobs(js);
    w.setJobs(js);
    std::vector<size_t> river;
    for (size_t q = 0; q < col.size(); ++q)
        if (col[q].flow != Flow::None && !b.wall[q]) river.push_back(q);
    auto take = [&] { // the 2D run's water into the window
        for (size_t q = 0; q < col.size(); ++q) {
            if (b.wall[q]) continue;
            const int i = (int)(q % W), j = (int)(q / W);
            if (flat.depthUm(i, j) != w.g.depthUm(i, j)) w.setDepthUm(i, j, flat.depthUm(i, j));
            if (i > 0 && flat.faceVelE9(0, i, j) != w.g.faceVelE9(0, i, j)) w.g.setFaceVelE9(0, i, j, flat.faceVelE9(0, i, j));
            if (j > 0 && flat.faceVelE9(1, i, j) != w.g.faceVelE9(1, i, j)) w.g.setFaceVelE9(1, i, j, flat.faceVelE9(1, i, j));
        }
    };
    // (#6916) The sea takes what stands over it while the window settles too, as sinkSea() does once it is live; without,
    // a river's water piled into the sea of the closed window.
    int64_t seaTick = 0;
    auto sinkSea = [&](bool boxes) {
        const int row = (int)(seaTick++ % kSeaSlices);
        for (const int32_t q : b.sea) {
            if (q / W % kSeaSlices != row) continue;
            const int i = q % W, j = q / W;
            const int64_t in = boxes ? w.columnWaterUm(i, j) : flat.depthUm(i, j);
            const int64_t surface = b.trueUm[q] + deep[q] + (!boxes ? flat.surfaceUm(i, j) - flat.bedUm(i, j)
                                                             : w.boxAt(i, j) < 0 ? w.g.surfaceUm(i, j) - w.g.bedUm(i, j) : in);
            const int64_t got = std::min({ surface - cfg.seaUm, kSeaSinkUm, in });
            if (surface - cfg.seaUm <= kEvenUm || got <= 0) continue;
            if (boxes) w.takeUm(i, j, got);
            else flat.setDepthUm(i, j, (int32_t)(in - got));
        }
    };
    bool in3D = false, plain = false; // plain: it asked for no box
    const bool budget = cfg.budget2D > 0 && Fresh(known);
    int ticks2D = 0;
    Steady steady;
    b.steady = false;
    while (b.settleTicks < cfg.settleMaxTicks && !b.steady) {
        int64_t sum = 0;
        for (int t = in3D ? 1 : kStripTicks; t <= kSettleBlock; t += in3D ? 1 : kStripTicks) {
            if (stop && stop->load(std::memory_order_relaxed)) { b.stopped = true; return; }
            if (in3D) {
                PushSources(w.g, b.srcs, 1);
                w.tick();
                sinkSea(true);
            } else {
                PushSources(flat, b.srcs, kStripTicks);
                flat.step(25000 * kStripTicks);
                for (int k = 0; k < kStripTicks; ++k) sinkSea(false);
            }
            if (t % kSettleStep) continue;
            // a flow that asks for no box in 2 s (longer than TierConfig::fallTicks) settles on in 2D: a slow pool passes for
            // steady once, and a window step without a box costs twice the grid's
            if (in3D && t == 2 * kSettleStep && !w.hasBox() && w.mask.promotions() == 0) {
                plain = true;
                break;
            }
            for (const size_t q : river) sum += in3D ? w.columnWaterUm((int)(q % W), (int)(q / W)) : flat.depthUm((int)(q % W), (int)(q / W));
        }
        if (plain && in3D) {
            in3D = false;
            steady = {};
            if (!budget || ticks2D < cfg.budget2D) continue;
            take();
            b.late = true;
            break;
        }
        b.settleTicks += kSettleBlock;
        (in3D ? b.ticks3D : ticks2D) += kSettleBlock;
        const bool calm = steady.add(sum);
        const bool spent = budget && (in3D ? b.ticks3D >= cfg.budget3D : ticks2D >= cfg.budget2D);
        if (!calm && !spent) continue;
        if (spent && !calm && !in3D && !plain) { // (#6648) the 2D budget ran out without calm: open the boxes and run a short 3D run-in
                                       // here, then go live late; the rest of the 3D settle happens while live
            take();
            w.evaluate();
            for (int t = 0; t < kSettleRunIn; ++t) {
                if (stop && stop->load(std::memory_order_relaxed)) { b.stopped = true; return; }
                PushSources(w.g, b.srcs, 1);
                w.tick();
                sinkSea(true);
            }
            b.settleTicks += kSettleRunIn;
            b.ticks3D += kSettleRunIn;
            b.late = true;
            break;
        }
        if (calm) b.steady = in3D || plain;
        b.late = !calm && (in3D || plain); // out of budget: 3D, or a flow that asked for no box
        if (in3D) break;
        take();
        if (plain) break;
        in3D = true;
        w.evaluate();
        steady = {};
    }
    for (size_t q = 0; q < col.size(); ++q) // no column was visited: it goes live as it is
        if (!b.wall[q]) b.genUm[q] = w.columnWaterUm((int)(q % W), (int)(q / W)) + deep[q];
    b.h = std::move(run);
    b.whole = true;
}

void Site::keepSurface(Tile& t, int c, int x, int y, int64_t um, int64_t trueBed) const {
    t.surfaced.set(c);
    int64_t rock = 0;
    if (h->hasLid(x, y)) {
        ++nRockScans;
        rock = h->rockUnderUm(x, y, trueBed, um);
    }
    if (rock) t.rockUnder[c] = rock;
    else t.rockUnder.erase(c);
}

void Site::close(int nx, int ny, const std::vector<uint8_t>& keep, std::map<std::array<int, 2>, int64_t>& stray) {
    const int W = cfg.window;
    for (int y = 0; y < W; y += 16)
        for (int x = 0; x < W; x += 16) {
            Tile* t = nullptr;
            for (int j = y; j < y + 16; ++j)
                for (int i = x; i < x + 16; ++i) {
                    const int ni = i + ox - nx, nj = j + oy - ny;
                    const bool kept = !keep.empty() && ni >= 0 && nj >= 0 && ni < W && nj < W && keep[(size_t)nj * W + ni];
                    if (wall[(size_t)j * W + i]) { // not loaded: its stored value stands, but for a film that got into it
                        if (const int64_t um = h->columnWaterUm(i, j) + counted[(size_t)j * W + i]; !kept && um != 0)
                            stray[{ ox + i, oy + j }] = um; // (#6427) swapIn adds it to the column, or it is lost
                        continue;
                    }
                    if (kept) continue;
                    if (!t) t = &store[TileKey(ox + i, oy + j)];
                    const int c = TileCell(ox + i, oy + j);
                    unplain(*t, c);
                    t->um[c] = h->columnWaterUm(i, j) + counted[(size_t)j * W + i];
                    t->under[c] = h->cellarUm(i, j);
                    t->bed[c] = trueUm[(size_t)j * W + i];
                    t->seen.set(c);
                    keepSurface(*t, c, i, j, t->um[c], t->bed[c]);
                    if (t->um[c] == plainUm[(size_t)j * W + i] && t->under[c] == 0 && !Has(touched, ox + i, oy + j)) {
                        t->plain.set(c);
                        plainSum += t->um[c];
                    }
                }
        }
    past = ledger();
}

// A river column that comes in starts with the speed that carries its section's discharge, shared over the section as
// Manning's law does (v ~ depth^(2/3)); at rest, every move would send a gap in the flow down the river. Faces between two
// carried columns keep their own speed, but the dead ones (`dead`). Not water: no ledger counts it.
void Site::StartFlow(swe::Hybrid& w, int W, const std::vector<Built::Section>& sections, const std::vector<uint8_t>& keep,
                     const std::vector<uint8_t>& dead) {
    swe::Hybrid* const h = &w;
    for (const Built::Section& s : sections) {
        auto at = [&](int n, int off) { // the section's n-th column, off columns along the axis from it; -1: outside
            const int i = s.i + (s.axis == 0 ? off : n), j = s.j + (s.axis == 0 ? n : off);
            return i < 0 || j < 0 || i >= W || j >= W ? -1 : j * W + i;
        };
        auto kept = [&](int q) { return !keep.empty() && keep[(size_t)q]; };
        bool any = false;
        for (int n = 0; n < s.n && !any; ++n)
            for (int off = -1; off <= 1; ++off) any |= at(n, off) >= 0 && !kept(at(n, off));
        if (!any) continue;
        auto depth = [&](int n) { return h->columnWaterUm(at(n, 0) % W, at(n, 0) / W); };
        __int128 sum = 0; // of depth^(5/3): um * (1e4 m^(1/3))^2
        for (int n = 0; n < s.n; ++n) {
            const __int128 c = swe::CbrtE4(depth(n));
            sum += c * c * depth(n);
        }
        if (sum <= 0) continue;
        for (int n = 0; n < s.n; ++n) {
            const int64_t d = depth(n), c = swe::CbrtE4(d);
            // rate 1e-9 m^3/s over depth 1e-6 m and columns 1 m wide: 1e-9 m/s. At most twice the wave speed: a section
            // generated too shallow for its discharge does not start as a jet
            const int64_t most = 2000 * (int64_t)swe::ISqrt((uint64_t)(9810000ll * d));
            const int64_t v = s.sign * (int64_t)std::min<__int128>((__int128)s.rate * 1000000 * c * c / sum, most);
            const int q = at(n, 0), i = q % W, j = q / W;
            if (h->boxAt(i, j) >= 0) continue;
            for (int side = 0; side < 2; ++side) { // its face toward -axis, then +axis
                const int o = at(n, side ? 1 : -1);
                if (o < 0 || h->boxAt(o % W, o / W) >= 0) continue;
                if (kept(q) && kept(o) && !(dead[(size_t)(side ? o : q)] >> s.axis & 1)) continue;
                h->g.setFaceVelE9(s.axis, i + (s.axis == 0 ? side : 0), j + (s.axis == 1 ? side : 0), v);
            }
        }
    }
}

// (#6427) cols, and the columns of the cavities at or beside them: an opening dug at one end changes what the others are, dry
// ones too (buried). A dry wall column has nothing to change
std::vector<std::array<int, 2>> Site::WithCavities(const std::vector<std::array<int, 2>>& cols, Cavities& cavities, int atX, int atY,
                                                   const std::vector<uint8_t>& walls) const {
    std::vector<std::array<int, 2>> out = cols;
    std::set<std::array<int, 2>> have(cols.begin(), cols.end());
    std::set<const Cavities::Cavity*> done;
    for (const auto& [i, j] : cols)
        for (const auto& [u, v] : { std::array{ i, j }, std::array{ i - 1, j }, std::array{ i + 1, j }, std::array{ i, j - 1 }, std::array{ i, j + 1 } })
            for (int g = 0; g + 1 < (int)cavities.gaps(u, v).size(); ++g) {
                const Cavities::Cavity& c = cavities.at(u, v, g);
                if (!done.insert(&c).second) continue;
                for (const auto& [x, y] : c.cols)
                    if (x >= atX && y >= atY && x < atX + cfg.window && y < atY + cfg.window &&
                        (!walls[(size_t)(y - atY) * cfg.window + (x - atX)] || waterUm(x, y) > 0 || cellarUm(x, y) > 0) &&
                        have.insert({ x, y }).second)
                        out.push_back({ x, y });
            }
    return out;
}

swe::ColumnRock Site::rockOf(int i, int j, int x, int y, const swe::Hybrid& w, const Built::Ground& g, int64_t& trueBed, int64_t& top,
                             int64_t totalUm, Cavities& cavities) const {
    const int64_t held = trueBed; // the true bed so far
    swe::ColumnRock c = edits.column(i, j, g.spans());
    swe::RockRuns r = swe::RunsOf(c.solid, cfg.layers, kCellUm);
    const bool raised = w.bedUm(x, y) > trueBed;
    if (!c.whole.empty() && (raised || SimFloorUm(TrueBedUm(c.solid, r), TopUm(r, cfg.layers), std::max<int64_t>(0, totalUm), -1, cfg.capUm) > TrueBedUm(c.solid, r))) {
        c = edits.column(i, j, g.spans(), false);
        r = swe::RunsOf(c.solid, cfg.layers, kCellUm);
    }
    // (#6427) standing water: a dry hole closed on all sides is ground, at any depth
    if (totalUm >= 0 && BuryClosed(c.solid, cavities, i, j, held, held + totalUm)) r = swe::RunsOf(c.solid, cfg.layers, kCellUm);
    if (raised)
        if (const int64_t buried = BuriedUm(r, [&](int64_t bottom, int64_t top) {
                const int64_t bed = w.bedUm(x, y);
                return bed > top || bed > bottom - kCellUm;
            }); buried > 0) {
            c.solid.push_back({ 0, buried });
            r = swe::RunsOf(c.solid, cfg.layers, kCellUm);
        }
    trueBed = TrueBedUm(c.solid, r);
    top = TopUm(r, cfg.layers);
    const int64_t floor = std::min(w.bedUm(x, y), top);
    if (raised && floor > trueBed) c.solid.push_back({ 0, floor });
    c.i = x;
    c.j = y;
    return c;
}

swe::ColumnsDone Site::applyEdits(const std::vector<std::array<int, 2>>& cols) {
    const int W = cfg.window;
    // (#6588) print only: what this change books, water given up as evaporated included
    auto booked = [this] { const Ledger l = ledger(); return l.edits - l.evaporated; };
    const int64_t bookedWas = booked();
    std::vector<swe::ColumnRock> rock;
    std::vector<int64_t> under;            // per column: the room under its floor before
    const std::vector<size_t> level = Level(edits, *h, ox, oy, W, wall, trueUm);
    Cavities cavities = CavitiesOf(edits, cfg.layers, ox, oy, W, [this](size_t q) { return ground[q].spans(); });
    const std::vector<std::array<int, 2>> all = WithCavities(cols, cavities, ox, oy, wall);
    // (#6427) cellars come off first, the rock then decides what each is now
    struct Taken { std::array<int, 2> at; int64_t um, roofUm; };
    std::vector<Taken> cellars;
    for (const auto& [i, j] : all)
        if (loaded(i, j) && h->cellared(i - ox, j - oy)) {
            const int64_t roof = h->bedUm(i - ox, j - oy);
            cellars.push_back({ { i, j }, h->takeCellar(i - ox, j - oy), roof });
        }
    for (const auto& [i, j] : all) {
        const int x = i - ox, y = j - oy;
        if (x < 0 || y < 0 || x >= W || y >= W) continue;
        const size_t q = (size_t)y * W + x;
        if (wall[q]) { refloor = true; continue; }   // it may be a refused one: the next build decides
        under.push_back(h->bedUm(x, y) - trueUm[q]);
        rock.push_back(rockOf(i, j, x, y, *h, ground[q], trueUm[q], topUm[q], waterUm(i, j), cavities));
    }
    if (ShutMouths(W, cfg.layers, *h, wall, trueUm, topUm, rock)) refloor = true;
    swe::ColumnsDone done = h->setColumns(rock);
    Follow(level, *h, W, cfg.layers, trueUm, topUm);
    int gaveUp = 0;
    for (const int q : done.shutColumns) { // until it is sent again
        // (#6231) one that waits already keeps its time: the same send into the next window (swapIn) is no new try
        Shut& s = shutCols[{ q / W + oy, q % W + ox }];
        if (s.sent == 0 && s.due == 0) s.due = ticked + kShutRetryTicks;
        else if (s.due == kSending) {
            if (s.sent < kShutRetries) s.due = ticked + ((int64_t)kShutRetryTicks << s.sent);
            else { s.due = kGivenUp; ++gaveUp; }
        }
        const swe::RockRuns now = h->terrain().column(q % W, q / W);
        edits.shut(q % W + ox, q / W + oy, BedUm(now));
        trueUm[(size_t)q] = BedUm(now);
        topUm[(size_t)q] = TopUm(now, cfg.layers);
    }
    for (size_t n = 0; n < rock.size(); ++n) {
        const int x = rock[n].i, y = rock[n].j;
        const size_t q = (size_t)y * W + x;
        // the counted water lies under the floor: rock there pushes it out, a hole there takes water in. Moved between the count
        // and the window: not an edit of the ledger
        const int64_t room = h->bedUm(x, y) - trueUm[q];
        int64_t in = 0;
        if (room < under[n]) in = -h->pourAroundUm(x, y, std::min(under[n] - room, std::max<int64_t>(0, counted[q] - room)));
        else if (room > under[n]) in = h->takeUm(x, y, room - under[n]);
        counted[q] += in;
        countedSum += in;
        loadedUm -= in;
    }
    for (const swe::ColumnRock& c : rock) settle(c.i, c.j);
    findGaps(all, cavities);
    std::vector<std::pair<std::array<int, 2>, int64_t>> over; // what its own cellar has no room for
    for (const auto& [at, um, roof] : cellars) { // still a roof over a closed cavity: back into it; else one water
        const int x = at[0] - ox, y = at[1] - oy;
        const auto it = gaps.find((size_t)y * W + x);
        const bool roofed = it != gaps.end() && onRoof(x, y, it->second);
        int64_t put = 0;
        if (um > 0 && roofed) {
            h->setCellar(x, y, cellarRock(x, y, it->second));
            put = h->pourCellarUm(x, y, um);
        }
        if (um <= put) continue;
        if (!roofed && h->bedUm(x, y) < roof - kCellUm / 2) surfaceCellar(at[0], at[1], um - put); // opened: down it goes
        else over.push_back({ at, um - put });
    }
    // only when every column has its own water back: the room left in the cavity, then up through the roof
    for (const auto& [at, um] : over)
        if (const int64_t left = shareCellar(cavities, at[0], at[1], um); left > 0) {
            LOG_ERROR("World", "s0: no room under the roof at column (%d, %d) for %lld um of cellar water, it comes up\n", at[0],
                      at[1], (long long)left);
            surfaceCellar(at[0], at[1], left);
        }
    if (gaveUp > 0) {
        nGivenUp += gaveUp;
        LOG_WARN("World", "s0: %d columns not sent again after %d tries, an opening stays shut until the next edit there\n",
                    gaveUp, kShutRetries);
    }
    done.lostUm += h->takeRockLostUm(); // the cellars put back above
    swe::gPrintStats.booked(booked() - bookedWas);
    return done;
}

int64_t Site::shareCellar(Cavities& cavities, int i, int j, int64_t um) {
    Gap gap;
    std::vector<std::array<int, 2>> from{ { i, j } };
    if (!loaded(i, j) || !closedGap(cavities, i - ox, j - oy, gap)) from = { { i - 1, j }, { i + 1, j }, { i, j - 1 }, { i, j + 1 } };
    std::set<const Cavities::Cavity*> done;
    for (const auto& [u, v] : from) {
        if (um <= 0 || !loaded(u, v) || !closedGap(cavities, u - ox, v - oy, gap)) continue;
        const Cavities::Gaps& mine = cavities.gaps(u, v);
        int g = (int)mine.size() - 2;
        while (g >= 0 && mine[g + 1][0] != gap.topUm) --g;
        if (g < 0) continue;
        const Cavities::Cavity& cavity = cavities.at(u, v, g);
        if (!done.insert(&cavity).second) continue;
        for (const auto& [a, b] : cavity.cols) {
            const int x = a - ox, y = b - oy;
            Gap own;
            if (um <= 0 || !loaded(a, b) || !closedGap(cavities, x, y, own) || !(h->cellared(x, y) || onRoof(x, y, own))) continue;
            const swe::RockRuns rock = cellarRock(x, y, own);
            if (!h->canCellar(x, y, rock)) continue;
            h->setCellar(x, y, rock);
            gaps[(size_t)y * cfg.window + x] = own;
            if (const int64_t put = h->pourCellarUm(x, y, um); put > 0) {
                um -= put;
                touch(a, b);
            }
            settle(x, y);
        }
    }
    return um;
}

void Site::surfaceCellar(int i, int j, int64_t um) {
    const int64_t got = pourAt(i, j, um);
    if (got >= um) return;
    past.edits += um - got; // it left as an edit (takeCellar): it is evaporation instead, not both
    past.evaporated += um - got; // a column's water fits an int32
    LOG_ERROR("World", "s0: column (%d, %d) had no room for %lld um from its cellar\n", i, j, (long long)(um - got));
}

// (#6231) As setColumns with the rock as it is: the pin off, then into the window. One outside the window, or a wall of it,
// is only unpinned: the next build that simulates it decides.
void Site::retryShut() {
    std::vector<std::array<int, 2>> at;
    for (auto& [key, s] : shutCols) {
        if (s.due == kGivenUp || s.due > ticked) continue;
        s.due = kSending;
        ++s.sent;
        edits.unshut(key.second, key.first);
        at.push_back({ key.second, key.first });
    }
    if (at.empty()) return;
    if (pend) sinceBuild.insert(sinceBuild.end(), at.begin(), at.end());
    basinsStale = true;
    enclosedStale = true;
    changedAt(at);
    applyEdits(at);
    // still marked: it was not left shut again
    for (auto it = shutCols.begin(); it != shutCols.end();) it = it->second.due == kSending ? shutCols.erase(it) : std::next(it);
}

int Site::shutWaiting() const {
    int n = 0;
    for (const auto& c : shutCols) n += c.second.due != kGivenUp;
    return n;
}

// (#6102) The same build would not settle again, so a refused origin waits for something it reads to change: another window's
// water, or rock inside it.
void Site::changedAt(const std::vector<std::array<int, 2>>& cols) {
    for (const auto& [i, j] : cols)
        if (i >= badX && j >= badY && i < badX + cfg.window && j < badY + cfg.window) badX = badY = -1;
}

swe::ColumnsDone Site::setColumns(swe::RockOf what, const std::vector<swe::ColumnRock>& cols) {
    if (gNetRole != NetRole::Offline) return {};
    ++changes;
    std::vector<std::array<int, 2>> at;
    for (const swe::ColumnRock& c : cols) {
        if (c.i < 0 || c.j < 0 || c.i >= cfg.regionNx || c.j >= cfg.regionNy) continue;
        edits.set(what, c);
        touch(c.i, c.j);
        shutCols.erase({ c.j, c.i }); // (#6231) sent anew: its tries start again
        at.push_back({ c.i, c.j });
    }
    std::sort(at.begin(), at.end());
    at.erase(std::unique(at.begin(), at.end()), at.end());
    if (pend) sinceBuild.insert(sinceBuild.end(), at.begin(), at.end());
    basinsStale = true;
    enclosedStale = true;
    changedAt(at);
    return h ? applyEdits(at) : swe::ColumnsDone{};
}

void Site::swapIn(Built b) {
    ++changes;
    const auto start = std::chrono::steady_clock::now();
    motion.clear();
    buildMs = b.ms;
    settleT = b.settleTicks;
    settle3D = b.ticks3D;
    lateT = b.late;
    if (b.settleTicks > 0 && (b.whole || b.late))
        printf("s0: window (%d, %d) live after %d settle ticks (%d of them 3D), %s, built in %.0f ms\n", b.ox, b.oy,
               b.settleTicks, b.ticks3D, b.late ? "late: still settling" : "steady", b.ms);
    const bool moved = h != nullptr;
    const bool shifted = moved && (b.ox != ox || b.oy != oy);
    bool again = false; // an edit the build did not know may ask for other walls
    std::vector<std::array<int, 2>> late; // a settled run has its water already: as in any live window, at the end
    if (b.whole) late.swap(sinceBuild);
    if (!sinceBuild.empty()) { // before the water comes: only rock
        std::sort(sinceBuild.begin(), sinceBuild.end());
        sinceBuild.erase(std::unique(sinceBuild.begin(), sinceBuild.end()), sinceBuild.end());
        std::vector<swe::ColumnRock> rock;
        const std::vector<size_t> level = Level(edits, *b.h, b.ox, b.oy, cfg.window, b.wall, b.trueUm);
        Cavities cavities = CavitiesOf(edits, cfg.layers, b.ox, b.oy, cfg.window, [&b](size_t q) { return b.ground[q].spans(); });
        for (const auto& [i, j] : WithCavities(sinceBuild, cavities, b.ox, b.oy, b.wall)) {
            const int x = i - b.ox, y = j - b.oy;
            const size_t q = (size_t)y * cfg.window + x;
            if (x < 0 || y < 0 || x >= cfg.window || y >= cfg.window) continue;
            if (b.wall[q]) { again = true; continue; }
            const int64_t um = waterUm(i, j);
            rock.push_back(rockOf(i, j, x, y, *b.h, b.ground[q], b.trueUm[q], b.topUm[q], um >= 0 ? um : b.genUm[q], cavities));
        }
        again = ShutMouths(cfg.window, cfg.layers, *b.h, b.wall, b.trueUm, b.topUm, rock) || again;
        b.h->setColumns(rock); // shuts none (#6231): b.h is dry here, a whole window's edits are `late`
        Follow(level, *b.h, cfg.window, cfg.layers, b.trueUm, b.topUm);
        sinceBuild.clear();
    }
    std::vector<uint8_t> keep;
    std::map<std::array<int, 2>, int64_t> stray;
    if (moved) {
        keep = b.h->carryColumns(*h, b.ox - ox, b.oy - oy);
        close(b.ox, b.oy, keep, stray);
    }
    std::unique_ptr<swe::Hybrid> old = std::move(h);
    const int dx = b.ox - ox, dy = b.oy - oy;
    h = std::move(b.h);
    ox = b.ox;
    oy = b.oy;
    wall = std::move(b.wall);
    enclosedStale = true;
    std::vector<int64_t> was = std::move(counted);
    counted.assign((size_t)cfg.window * cfg.window, 0);
    countedSum = 0;
    trueUm = std::move(b.trueUm);
    topUm = std::move(b.topUm);
    ground = std::move(b.ground);
    plainUm = std::move(b.plainUm);
    land = std::move(b.land);
    river = b.river;
    outCross = b.outCross;
    exits = b.exits;
    basinsStale = true; // the window, and what it wrote to the store
    refloor = again;
    loadedUm = 0;
    dropTick = -1;
    dropped.clear(); // all landed: the swap waits for them
    srcRate = 0;
    const int W = cfg.window;
    for (const Built::Left& left : b.left) { // (#6244) back into the store and the account, unless it got there since
        const int i = ox + left.q % W, j = oy + left.q / W;
        Tile& t = store[TileKey(i, j)];
        const int c = TileCell(i, j);
        if (t.seen[c]) continue;
        t.um[c] = left.um;
        t.bed[c] = left.bed;
        t.seen.set(c);
        if (left.open) t.surfaced.set(c); // (#6776) no rock over generated water: its surface is bed + um
        past.generated += left.um;
    }
    // columns whose ground rose under their stored water, or whose rock has no room for it: what leaves each, and the surface it had
    std::map<size_t, std::pair<int64_t, int64_t>> off;
    Cavities cavities = CavitiesOf(edits, cfg.layers, ox, oy, W, [this](size_t q) { return ground[q].spans(); });
    scanGaps(cavities);
    std::vector<std::pair<std::array<int, 2>, int64_t>> over; // (#6427) stored cellar water its own column has no room for
    for (int y = 0; y < W; y += 16)
        for (int x = 0; x < W; x += 16) {
            const auto it = store.find(TileKey(ox + x, oy + y));
            const Tile* t = it == store.end() ? nullptr : &it->second;
            for (int j = y; j < y + 16; ++j)
                for (int i = x; i < x + 16; ++i) {
                    const size_t q = (size_t)j * W + i;
                    if (wall[q]) continue;
                    if (!keep.empty() && keep[q]) {
                        counted[q] = was[(size_t)(j + dy) * W + (i + dx)];
                        countedSum += counted[q];
                        continue;
                    }
                    const int c = TileCell(ox + i, oy + j);
                    const bool seen = t && t->seen[c];
                    int64_t um = seen ? t->um[c] : b.genUm[q];
                    if (gDiag.depthAll && !seen && !b.whole) // diag (#6913)
                        if (const auto at = gDiag.start.find((uint64_t)(oy + j) << 32 | (uint32_t)(ox + i)); at != gDiag.start.end())
                            um = std::max<int64_t>(0, at->second - trueUm[q]);
                    const int64_t storedUm = um;
                    int64_t under = seen ? t->under[c] : 0;
                    // (#6427) under its roof again where the roof is the bed; a cavity that is open now: one water. (A
                    // resumed window has its cellars already.)
                    if (under > 0 && !h->cellared(i, j)) {
                        Gap gap;
                        int64_t put = 0;
                        const bool roofed = closedGap(cavities, i, j, gap) && onRoof(i, j, gap);
                        if (roofed) {
                            gaps[q] = gap;
                            h->setCellar(i, j, cellarRock(i, j, gap));
                            put = h->pourCellarUm(i, j, under);
                            loadedUm += put;
                        }
                        if (!roofed && h->bedUm(i, j) < t->bed[c] - kCellUm / 2) um += under - put; // opened: down it goes
                        else if (under > put) over.push_back({ { ox + i, oy + j }, under - put });
                    }
                    if (!seen) past.generated += um;
                    else if (const int64_t out = std::min(um, trueUm[q] - t->bed[c]); out > 0) {
                        off[q] = { out, t->bed[c] + um };
                        um -= out;
                    }
                    if (const auto s = stray.find({ ox + i, oy + j }); s != stray.end()) {
                        um += s->second;
                        stray.erase(s);
                    }
                    // (#5991) but for a far take from the column since the build was asked: less than the settled run has
                    if (b.whole && um >= h->columnWaterUm(i, j)) {
                        counted[q] = um - h->columnWaterUm(i, j);
                        countedSum += counted[q];
                        continue;
                    }
                    // under the floor is counted; the total may have changed since the build chose it
                    int64_t deep = std::clamp<int64_t>(h->bedUm(i, j) - trueUm[q], 0, um);
                    deep = std::max(deep, um - cfg.capUm);
                    // (#6562) what the column has no room for, over its lid neither, goes to the water round it. (#6588) Over
                    // a lid only up to the surface it had without the rock, on the first visit to a column whose rock was
                    // sent (a generated roof is as its water found it). (#6776) Stored water: up to the surface it had, whether
                    // the rock has been sent again or not; where that was not kept (Tile::surfaced), to the cap
                    int64_t surface = edits.has(ox + i, oy + j) ? trueUm[q] + um : INT64_MAX;
                    if (seen) {
                        surface = h->bedUm(i, j) + cfg.capUm;
                        if (t->surfaced[c]) {
                            const auto rock = t->rockUnder.find(c);
                            surface = std::min(surface, t->bed[c] + storedUm + (rock == t->rockUnder.end() ? 0 : rock->second));
                        }
                    }
                    if (const int64_t more = um - h->openRoomUm(i, j, surface) - deep; more > 0) {
                        off.try_emplace(q, 0, trueUm[q] + um).first->second.first += more;
                        um -= more;
                    }
                    counted[q] = deep;
                    countedSum += deep;
                    if (um == deep && !b.whole) continue; // (only a whole window has water here already)
                    h->setStackedUm(i, j, (int32_t)(um - deep));
                    loadedUm += um - deep;
                }
        }
    // (#6427) those whose column did not come in: into its stored water, or counted as gone where it was never stored
    for (const auto& [at, um] : stray) {
        const auto it = store.find(TileKey(at[0], at[1]));
        if (const int c = TileCell(at[0], at[1]); it != store.end() && it->second.seen[c]) {
            unplain(it->second, c);
            it->second.um[c] += um;
        } else past.evaporated += um;
    }
    if (!keep.empty()) loadedUm += h->carry(*old, dx, dy, keep);
    // the old window's last river face toward the strip: a dead column behind the source, whose still face would hold the
    // river up. Both of its columns are carried, and it takes the new speed all the same
    std::vector<uint8_t> dead((size_t)W * W, 0);
    if (!keep.empty())
        for (int j = 0; j < W; ++j)
            for (int i = 0; i < W; ++i)
                for (int axis = 0; axis < 2; ++axis) {
                    const size_t q = (size_t)j * W + i;
                    const int at = axis == 0 ? i + dx : j + dy, d = axis == 0 ? dx : dy; // at: in the old window
                    if ((axis == 0 ? i == 0 : j == 0) || !((d > 0 && at == W - 1) || (d < 0 && at == 1))) continue;
                    if (b.river[q] && b.river[axis == 0 ? q - 1 : q - W]) dead[q] |= (uint8_t)(1 << axis);
                }
    if (b.whole) { // what the settling run was given and what flowed through it is not this window's
        const swe::Ledger l = h->massLedger();
        loadedUm = l.edits;
        past.sourced -= l.sourced;
        past.sunk -= l.sunk;
        past.leftEdges -= l.leftEdges;
        past.evaporated -= l.evaporated;
    } else if (b.velX.empty()) StartFlow(*h, W, b.sections, keep, dead);
    else // settled: the steady flow's own velocities, on every face not between two carried columns, and the dead ones
        for (int j = 0; j < W; ++j)
            for (int i = 0; i < W; ++i) {
                const size_t q = (size_t)j * W + i;
                if (h->boxAt(i, j) >= 0) continue;
                for (int axis = 0; axis < 2; ++axis) {
                    if (axis == 0 ? i == 0 : j == 0) continue; // an edge face has its rating
                    const size_t o = axis == 0 ? q - 1 : q - W;
                    if ((!keep.empty() && keep[q] && keep[o] && !(dead[q] >> axis & 1)) || h->boxAt((int)(o % W), (int)(o / W)) >= 0) continue;
                    h->g.setFaceVelE9(axis, i, j, axis == 0 ? b.velX[q] : b.velY[q]);
                }
            }
    if (!b.whole && !keep.empty() && gDiag.vel) { // diag (#6913): every incoming face takes the settled start's speed
        int n = 0;
        for (int j = 0; j < W; ++j)
            for (int i = 0; i < W; ++i)
                for (int axis = 0; axis < 2; ++axis) {
                    const size_t q = (size_t)j * W + i;
                    if ((axis == 0 ? i == 0 : j == 0) || h->boxAt(i, j) >= 0) continue;
                    const size_t o = axis == 0 ? q - 1 : q - W;
                    if (keep[q] && keep[o] && !(dead[q] >> axis & 1)) continue;
                    const auto at = gDiagVel.find((uint64_t)(oy + j) << 32 | (uint32_t)(ox + i));
                    if (at != gDiagVel.end()) h->g.setFaceVelE9(axis, i, j, at->second[(size_t)axis]), ++n;
                }
        printf("DIAG vel: %d faces set to the start's speed\n", n);
    }
    if (!b.whole && !keep.empty() && gDiag.log) { // diag (#6913): faces between a carried and a new column (and the dead ones)
        int n = 0, moved = 0;
        double sum = 0;
        for (int j = 0; j < W; ++j)
            for (int i = 0; i < W; ++i)
                for (int axis = 0; axis < 2; ++axis) {
                    const size_t q = (size_t)j * W + i;
                    const int d = axis == 0 ? dx : dy;
                    if (d == 0 || (axis == 0 ? i == 0 : j == 0) || h->boxAt(i, j) >= 0) continue;
                    const size_t o = axis == 0 ? q - 1 : q - W;
                    const bool deadFace = dead[q] >> axis & 1;
                    if (keep[q] == keep[o] && !deadFace) continue;
                    for (int k = 1; k <= 3; ++k) { // the nearest live face inward between two carried columns
                        const int at = (axis == 0 ? i : j) + (d > 0 ? -k : k);
                        if (at < 1 || at >= W) break;
                        const int ii = axis == 0 ? at : i, jj = axis == 0 ? j : at;
                        const size_t a = (size_t)jj * W + ii, ao = axis == 0 ? a - 1 : a - W;
                        if (!keep[a] || !keep[ao] || dead[a] >> axis & 1 || h->boxAt(ii, jj) >= 0) continue;
                        const int64_t old = h->g.faceVelE9(axis, ii, jj), now = h->g.faceVelE9(axis, i, j);
                        if (h->columnWaterUm(ii, jj) > 20000) ++n, sum += std::llabs(old - now) * 1e-9, moved += std::llabs(old - now) > 50000000;
                        if (gDiag.seam) h->g.setFaceVelE9(axis, i, j, old);
                        break;
                    }
                }
        printf("DIAG seam wet faces %d, mean |build - old side| %.4f m/s, over 0.05 m/s %d, velX %s\n", n, n ? sum / n : 0.0, moved, b.velX.empty() ? "StartFlow" : "settled");
    }
    // a carried column may have drifted past its floor since the build chose floors
    for (size_t q = 0; q < keep.size(); ++q)
        if (keep[q]) settle((int)(q % W), (int)(q / W));
    // (#6427) after every column has its water: the room left in the cavity, then over the roof
    for (const auto& [at, um] : over) {
        const int64_t left = shareCellar(cavities, at[0], at[1], um);
        loadedUm += um - left;
        if (left == 0) continue;
        LOG_ERROR("World", "s0: no room under the roof at column (%d, %d) for %lld um of cellar water, it comes up\n", at[0], at[1],
                  (long long)left);
        const int64_t got = std::max<int64_t>(0, pourAt(at[0], at[1], left));
        past.edits -= got; // stored water, no edit
        past.evaporated += left - got;
        swe::gPrintStats.booked(got - left); // (#6588) print only: the roof had no room for it
    }
    if (gDiag.srcPos && !b.whole) { // diag (#6913)
        std::vector<Built::Src> old;
        for (Built::Src q : srcs) {
            q.i -= dx, q.j -= dy;
            if (q.i >= 0 && q.j >= 0 && q.i < W && q.j < W && !wall[(size_t)q.j * W + q.i]) old.push_back(q);
        }
        printf("DIAG inflow positions: %zu of %zu old sources fit the new window (%s)\n", old.size(), srcs.size(), old.size() == srcs.size() && !old.empty() ? "held" : "NOT held");
        if (old.size() == srcs.size() && !old.empty()) b.srcs = std::move(old);
    }
    if (gDiag.log && !b.whole) { // diag (#6913): srcs is still the old window's
        int64_t was = 0, now = 0;
        for (const Built::Src& q : srcs) was += q.rate;
        for (const Built::Src& q : b.srcs) now += q.rate;
        printf("DIAG inflow old %zu sources %.4f m3/s, new %zu sources %.4f m3/s, window moved (%d, %d)\n", srcs.size(), was * 1e-9, b.srcs.size(), now * 1e-9, dx, dy);
        if (gDiag.inflow && now > 0 && was > 0) // (a window without sources must not zero the next one)
            for (Built::Src& q : b.srcs) q.rate = (int64_t)((__int128)q.rate * was / now);
    }
    for (const Built::Src& q : b.srcs) {
        h->setSourceMm3s(q.i, q.j, q.rate);
        srcRate += q.rate;
    }
    srcs = std::move(b.srcs);
    h->setJobs(jobs);
    if (keep.empty() && !b.whole) h->evaluate(); // a carried window goes on: its next tick evaluates, an extra one would age its tiles
    if (!off.empty()) pourOff(off);
    if (!late.empty()) {
        std::sort(late.begin(), late.end());
        late.erase(std::unique(late.begin(), late.end()), late.end());
        applyEdits(late);
    }
    builtAt = h->tickNo();
    seenLeftUm = h->massLedger().leftEdges;
    seenSourcedUm = h->massLedger().sourced;
    badX = badY = -1; // (#6102) the water has moved on since the refusal
    if (shifted) ++nMoves;
    else if (moved) ++nRebuilds;
    worstErr = std::max(worstErr, std::abs(massErrorUm()));
    checkDepth();
    if (jobs && old) // freeing a whole window's arrays takes a while
        jobs->submit(1.0f, [p = std::shared_ptr<swe::Hybrid>(std::move(old))]() mutable { p.reset(); });
    if (b.whole) { // diag (#6913)
        gDiagVel.clear();
        for (int j = 0; j < W; ++j)
            for (int i = 0; i < W; ++i) gDiagVel[(uint64_t)(oy + j) << 32 | (uint32_t)(ox + i)] = { FaceVel(*h, 0, i, j), FaceVel(*h, 1, i, j) };
    }
    swapMs = MsSince(start);
}

namespace {

constexpr uint64_t kMotionVersion = 2; // 2: the true beds (#6427)

// (#6368) a window x window array, mostly of one value: runs of (length, value)
template <class F> void PutRuns(swe::StateOut& w, size_t n, F at) {
    for (size_t q = 0; q < n;) {
        const int64_t v = at(q);
        size_t e = q + 1;
        while (e < n && at(e) == v) ++e;
        w.u(e - q);
        w.s(v);
        q = e;
    }
}
std::vector<int64_t> GetRuns(swe::StateIn& r, size_t n) {
    std::vector<int64_t> out(n);
    for (size_t q = 0; q < n && r.ok;) {
        const uint64_t len = r.u();
        const int64_t v = r.s();
        if (len == 0 || len > n - q) { r.fail(); break; }
        std::fill_n(out.begin() + (std::ptrdiff_t)q, len, v);
        q += len;
    }
    return out;
}

template <class T> uint64_t HashOf(const std::vector<T>& v) {
    uint64_t x = 0xcbf29ce484222325ull;
    for (const T& e : v) x = (x ^ (uint64_t)e) * 0x100000001b3ull;
    return x;
}

} // namespace

// The window, its floors over the true beds (what a Build needs), then the Hybrid's state and the site's own. The large
// arrays are only copied here (Motion::bytes encodes them): this runs on the main thread in a save.
std::shared_ptr<Motion> Site::captureMotion() const {
    auto motionOut = std::make_shared<Motion>();
    const int W = cfg.window;
    const size_t n = (size_t)W * W;
    swe::StateOut w{ motionOut->out, &motionOut->later };
    w.u(kMotionVersion);
    w.s(ox);
    w.s(oy);
    std::vector<int64_t> over(n, 0);
    for (size_t q = 0; q < n; ++q)
        if (!wall[q]) over[q] = h->bedUm((int)(q % W), (int)(q / W)) - trueUm[q];
    w.defer([n, over = std::move(over), rock = trueUm, counted = counted](swe::StateOut& o) {
        PutRuns(o, n, [&](size_t q) { return over[q]; });
        PutRuns(o, n, [&](size_t q) { return rock[q]; }); // which roofs are buried (resume)
        PutRuns(o, n, [&](size_t q) { return counted[q] - over[q]; }); // 0 under a raised floor that is full
    });
    w.u(HashOf(wall));
    w.u(HashOf(trueUm));
    std::vector<uint8_t> core;
    std::vector<swe::StateLater> coreLater;
    h->captureState(core, &coreLater);
    w.defer([core = std::move(core), coreLater = std::move(coreLater)](swe::StateOut& o) {
        const std::vector<uint8_t> all = swe::Packed(core, coreLater);
        o.u(all.size());
        o.out.insert(o.out.end(), all.begin(), all.end());
    });

    // what a load leaves out of the store (plain columns) is not generated there until a window brings it in again
    Ledger p = past;
    p.sunk += p.seaSunk; // (#6417) the save's format has one sink
    for (const auto& [key, t] : store) {
        const int x0 = (int)(key & 0xffff) * 16, y0 = (int)(key >> 16) * 16;
        for (int c = 0; c < 256; ++c)
            if (t.plain[c] && !loaded(x0 + c % 16, y0 + c / 16)) p.generated -= t.um[c];
    }
    for (const int64_t v : { p.generated, p.sourced, p.sunk, p.leftEdges, p.evaporated, p.edits, loadedUm, seenLeftUm, seenSourcedUm,
                             exitUm, builtAt, ticked, dropTick, srcRate })
        w.s(v);
    w.u(refloor);
    w.u(srcs.size());
    for (const Built::Src& s : srcs) {
        for (const int64_t v : { (int64_t)s.i, (int64_t)s.j, s.rate, s.velX, s.velY, s.lowRate }) w.s(v);
    }
    w.u(exits.size());
    for (const Exit& e : exits) {
        w.s(e.side);
        w.s(e.p);
        w.u(e.passed);
        w.u(e.over);
        w.u(e.cols.size());
        for (const auto& [q, gen] : e.cols) { w.s(q); w.s(gen); }
    }
    w.u(dropped.size());
    for (const Drop& d : dropped)
        for (const int64_t v : { (int64_t)d.i0, (int64_t)d.j0, (int64_t)d.i1, (int64_t)d.j1, (int64_t)d.depthUm, d.apply }) w.s(v);
    // (#6047) the water outside as it was found: found again it would be found otherwise
    w.u(basinsStale);
    if (basinsStale) return motionOut;
    w.u(basins.size());
    for (const auto& b : basins) {
        w.u(b != nullptr);
        if (!b) continue;
        w.s(b->level);
        w.u(b->sea);
        w.u(b->cells.size());
        for (size_t c = 0; c < b->cells.size(); ++c) {
            w.s(b->cells[c]);
            w.s(b->at[c] - b->level);
            w.u(b->um[c] != nullptr);
        }
        auto next = b->next;
        w.u(next.size());
        for (; !next.empty(); next.pop()) { w.s(next.top().first); w.s(next.top().second); }
    }
    for (const std::vector<int32_t>* v : { &owner, &target }) {
        w.u(v->size());
        w.defer([v = *v](swe::StateOut& o) { PutRuns(o, v.size(), [&](size_t k) { return (int64_t)v[k]; }); });
    }
    return motionOut;
}

void Site::resume(int px, int py) {
    const int W = cfg.window;
    const size_t n = (size_t)W * W;
    swe::StateIn r{ motion.data(), motion.data() + motion.size() };
    const uint64_t version = r.u();
    const int x = r.i(), y = r.i();
    const std::vector<int64_t> over = GetRuns(r, n), rock = GetRuns(r, n);
    if (!r.ok || version != kMotionVersion || x < 0 || y < 0 || x % 16 || y % 16 || x > cfg.regionNx - W || y > cfg.regionNy - W) {
        LOG_WARN("World", "S0 load: the saved water motion is damaged, so the water starts at rest\n");
        motion.clear();
        ++changes;
        return;
    }
    if (px < 0 || py < 0 || px >= cfg.regionNx || py >= cfg.regionNy) return; // no window covers it
    if (!covers(x, y, px, py)) {
        motion.clear();
        ++changes;
        return;
    }
    pend = std::make_shared<Pending>();
    pend->resume = true;
    pend->ox = x;
    pend->oy = y;
    pend->known = known(x, y);
    for (size_t q = 0; q < n; ++q) {
        Known& k = pend->known[q];
        k.floor = over[q];
        k.rock = rock[q];
        k.raised = over[q] > 0;
        k.pinned = true;
    }
    pend->above = aboveEdges(x, y);
    pend->edits = edits;
    sinceBuild.clear();
    if (jobs) return submit();
    pend->b = Build(cfg, *source, x, y, pend->known, pend->above, pend->edits, pend->cut, nullptr, nullptr);
    pend->done.store(true);
    trySwap(px, py);
}

// Into the saved window as built again, with nothing evaluated: the next tick is the one that would have followed the save.
bool Site::restoreMotion(Built& b) {
    const int W = cfg.window, L = W + 2 * kEdgeReach;
    const size_t n = (size_t)W * W;
    if (motion.empty() || !sinceBuild.empty()) return false; // rock changed since: not the saved ground
    swe::StateIn r{ motion.data(), motion.data() + motion.size() };
    const uint64_t version = r.u();
    if (version != kMotionVersion) return false;
    const int x = r.i(), y = r.i();
    GetRuns(r, n);
    GetRuns(r, n);
    const std::vector<int64_t> extra = GetRuns(r, n);
    const uint64_t walls = r.u(), beds = r.u();
    const size_t len = r.count();
    if (!r.ok || x != b.ox || y != b.oy || walls != HashOf(b.wall) || beds != HashOf(b.trueUm)) return false;
    if (!b.h->restoreState(r.p, len)) return false;
    r.p += len;

    Ledger p;
    int64_t given, left, sourced, exit, built, ticks, drop, rate;
    for (int64_t* v : { &p.generated, &p.sourced, &p.sunk, &p.leftEdges, &p.evaporated, &p.edits, &given, &left, &sourced, &exit, &built,
                        &ticks, &drop, &rate })
        *v = r.s();
    const bool floorOff = r.u() != 0;
    std::vector<Built::Src> in(r.count());
    for (Built::Src& s : in) {
        s.i = r.i(); s.j = r.i(); s.rate = r.s(); s.velX = r.s(); s.velY = r.s(); s.lowRate = r.s();
        if (s.i < 0 || s.j < 0 || s.i >= W || s.j >= W) r.fail();
    }
    std::vector<Exit> out(r.count());
    for (Exit& e : out) {
        e.side = r.i(); e.p = r.i(); e.passed = r.u(); e.over = r.u();
        if (e.side < 0 || e.side > 3 || e.p < 0 || e.p >= W) r.fail();
        e.cols.resize(r.count());
        for (auto& [q, gen] : e.cols) {
            q = r.i(); gen = r.s();
            if (q < 0 || (size_t)q >= n) r.fail();
        }
    }
    std::vector<Drop> air(r.count());
    for (Drop& d : air) { d.i0 = r.i(); d.j0 = r.i(); d.i1 = r.i(); d.j1 = r.i(); d.depthUm = r.i(); d.apply = r.s(); }
    const bool stale = r.u() != 0;
    std::vector<std::unique_ptr<Basin>> found;
    std::vector<int32_t> own, to;
    if (!stale) {
        found.resize(r.count());
        for (auto& basin : found) {
            if (r.u() == 0) continue;
            basin = std::make_unique<Basin>();
            basin->level = r.s();
            basin->sea = r.u() != 0;
            const size_t cells = r.count();
            for (size_t c = 0; c < cells && r.ok; ++c) {
                const int k = r.i();
                const int64_t at = basin->level + r.s();
                const bool written = r.u() != 0;
                if (k < 0 || k >= L * L) { r.fail(); break; }
                basin->cells.push_back(k);
                basin->at.push_back(at);
                basin->um.push_back(nullptr);
                if (!written) continue;
                const int i = b.ox + k % L - kEdgeReach, j = b.oy + k / L - kEdgeReach;
                int64_t* um = stored(i, j);
                if (!um) r.fail();
                basin->um.back() = um;
            }
            for (size_t c = r.count(); c > 0 && r.ok; --c) {
                const int64_t level = r.s();
                const int k = r.i();
                if (k < 0 || k >= L * L) { r.fail(); break; }
                basin->next.push({ level, k });
            }
        }
        for (const auto& [v, size] : { std::pair{ &own, (size_t)L * L }, std::pair{ &to, (size_t)W * 4 } }) {
            if (r.u() != size) { r.fail(); break; }
            const std::vector<int64_t> at = GetRuns(r, size);
            v->assign(at.begin(), at.end());
        }
        for (const int32_t id : own)
            if (id < -1 || id >= (int32_t)found.size() || (id >= 0 && !found[(size_t)id])) r.fail();
        for (const int32_t k : to)
            if (k < -1 || k >= L * L) r.fail();
    }
    if (!r.ok || r.left() != 0) return false;

    ++changes;
    h = std::move(b.h);
    h->setJobs(jobs);
    ox = b.ox;
    oy = b.oy;
    wall = std::move(b.wall);
    enclosedStale = true;
    trueUm = std::move(b.trueUm);
    topUm = std::move(b.topUm);
    ground = std::move(b.ground);
    plainUm = std::move(b.plainUm);
    land = std::move(b.land);
    river = std::move(b.river);
    outCross = std::move(b.outCross);
    counted.assign(n, 0);
    countedSum = 0;
    for (size_t q = 0; q < n; ++q) {
        if (wall[q]) continue;
        counted[q] = extra[q] + h->bedUm((int)(q % W), (int)(q / W)) - trueUm[q];
        countedSum += counted[q];
    }
    past = p;
    loadedUm = given;
    seenLeftUm = left;
    seenSourcedUm = sourced;
    exitUm = exit;
    builtAt = built;
    ticked = ticks;
    dropTick = drop;
    srcRate = rate;
    refloor = floorOff;
    srcs = std::move(in);
    exits = std::move(out);
    dropped = std::move(air);
    basinsStale = stale;
    basins = std::move(found);
    owner = std::move(own);
    target = std::move(to);
    Cavities cavities = CavitiesOf(edits, cfg.layers, ox, oy, W, [this](size_t q) { return ground[q].spans(); });
    scanGaps(cavities); // (#6427) not in the motion: from the rock
    motion.clear();
    worstErr = std::max(worstErr, std::abs(massErrorUm()));
    return true;
}

void Site::staleMotion(int i, int j) {
    if (h || motion.empty()) return;
    swe::StateIn r{ motion.data(), motion.data() + motion.size() };
    r.u();
    const int x = r.i(), y = r.i();
    if (i >= x && j >= y && i < x + cfg.window && j < y + cfg.window) motion.clear();
}

// Columns side by side share their water (a thick wall's middle one has no water next to it).
void Site::pourOff(std::map<size_t, std::pair<int64_t, int64_t>>& off) {
    const int W = cfg.window;
    const size_t cols = off.size();
    int64_t moved = 0, stayed = 0;
    while (!off.empty()) {
        std::vector<size_t> group{ off.begin()->first };
        std::map<size_t, int64_t> levels, had;
        int64_t um = 0;
        auto take = [&](std::map<size_t, std::pair<int64_t, int64_t>>::iterator it) {
            um += it->second.first;
            levels[it->first] = it->second.second;
            had[it->first] = it->second.first;
            off.erase(it);
        };
        take(off.begin());
        for (size_t a = 0; a < group.size(); ++a) {
            const size_t q = group[a];
            const int i = (int)(q % W);
            for (const size_t o : { i > 0 ? q - 1 : q, i < W - 1 ? q + 1 : q, q >= (size_t)W ? q - W : q, q + W })
                if (const auto it = off.find(o); it != off.end()) {
                    group.push_back(o);
                    take(it);
                }
        }
        const int64_t put = h->pourAroundUm(levels, um);
        moved += put;
        loadedUm += put; // the window was given it, as the rest
        int64_t left = um - put; // no room anywhere: it stays where it was
        stayed += left;
        countedSum += left;
        for (const auto& [q, was] : had) {
            const int64_t back = std::min(left, was);
            counted[q] += back;
            left -= back;
        }
    }
    for (int j = 0; j < W; ++j)
        for (int i = 0; i < W; ++i) settle(i, j);
    LOG_INFO("World", "s0: rock in the way of the water of %zu columns: %.3f m^3 moved aside, %.3f m^3 had no room and are counted\n", cols,
             (double)moved * 1e-6, (double)stayed * 1e-6);
}

void Site::settle(int i, int j) {
    const int W = cfg.window;
    const size_t q = (size_t)j * W + i;
    if (wall[q]) return;
    int64_t sim = h->columnWaterUm(i, j);
    if (sim > cfg.capUm) { // moved to the count: not a change of water, so not an edit of the ledger
        const int64_t got = h->takeUm(i, j, sim - cfg.capUm);
        sim -= got;
        counted[q] += got;
        countedSum += got;
        loadedUm -= got;
    }
    const int64_t f = h->bedUm(i, j);
    // (#6193) and down: what arrived over a floor with room under it fills that room first
    if (const int64_t down = std::min(sim, f - trueUm[q] - counted[q]); down > 0) {
        const int64_t got = h->takeUm(i, j, down);
        sim -= got;
        counted[q] += got;
        countedSum += got;
        loadedUm -= got;
    }
    // (#6634) and back up: counted water over the floor's room (a floor clamped at the window's top, an earlier cap) is in no
    // solver and on no floor
    if (const int64_t up = std::min(counted[q] - (f - trueUm[q]), cfg.capUm - sim); up > 0) {
        const int64_t put = h->pourUm(i, j, up);
        sim += put;
        counted[q] -= put;
        countedSum -= put;
        loadedUm += put;
    }
    refloor |= SimFloorUm(trueUm[q], topUm[q], sim + counted[q], f, cfg.capUm) != f;
    // (#6427) a dry cellar without a box is rock again (box -> buried)
    if (h->cellared(i, j) && h->boxAt(i, j) < 0 && h->cellarUm(i, j) == 0) h->takeCellar(i, j);
}

bool Site::closedGap(Cavities& cavities, int x, int y, Gap& out) const {
    const int i = ox + x, j = oy + y;
    const Cavities::Gaps& open = cavities.gaps(i, j);
    for (int g = (int)open.size() - 2; g >= 0; --g)
        if (cavities.at(i, j, g).closed) {
            out = { open[g][0], open[g][1], open[g + 1][0] };
            return true;
        }
    return false;
}

swe::RockRuns Site::cellarRock(int x, int y, const Gap& gap) const {
    std::vector<swe::SolidSpan> solid = edits.column(ox + x, oy + y, ground[(size_t)y * cfg.window + x].spans(), false).solid;
    solid.push_back({ 0, gap.floorUm });
    return swe::RunsOf(solid, cfg.layers, kCellUm);
}

bool Site::onRoof(int x, int y, const Gap& gap) const { return h->bedUm(x, y) >= gap.topUm - 3 * kCellUm / 4; }

void Site::findGaps(const std::vector<std::array<int, 2>>& cols, Cavities& cavities) {
    const int W = cfg.window;
    for (const auto& [i, j] : cols) {
        const int x = i - ox, y = j - oy;
        if (x < 0 || y < 0 || x >= W || y >= W) continue;
        Gap gap;
        if (!wall[(size_t)y * W + x] && closedGap(cavities, x, y, gap)) gaps[(size_t)y * W + x] = gap;
        else gaps.erase((size_t)y * W + x);
    }
}

void Site::scanGaps(Cavities& cavities) {
    const int W = cfg.window;
    gaps.clear();
    std::vector<std::array<int, 2>> at;
    edits.each(ox, oy, ox + W, oy + W, [&](int i, int j) { at.push_back({ i, j }); });
    // and what the source has under a roof (the body's edits after a load), and every cellar
    for (size_t q = 0; q < ground.size(); ++q)
        if (ground[q].roofK1 > ground[q].roofK0 || h->cellared((int)(q % W), (int)(q / W)))
            at.push_back({ ox + (int)(q % W), oy + (int)(q / W) });
    findGaps(at, cavities);
}

int64_t Site::cellarUm(int i, int j) const {
    if (loaded(i, j)) return h->cellarUm(i - ox, j - oy);
    const auto it = i < 0 || j < 0 ? store.end() : store.find(TileKey(i, j));
    return it != store.end() && it->second.seen[TileCell(i, j)] ? it->second.under[TileCell(i, j)] : 0;
}

int64_t Site::pourHeightUm(int i, int j, int64_t zUm, int64_t um, bool whole) {
    const int W = cfg.window;
    // no window here (water given back after the player left): from under the column's ground it is kept as cellar water
    if (um > 0 && !loaded(i, j) && stored(i, j) && zUm < store.at(TileKey(i, j)).bed[TileCell(i, j)] - kCellUm / 2) {
        ++changes;
        basinsStale = true;
        farDirty.insert(TileKey(i, j));
        staleMotion(i, j);
        Tile& t = store.at(TileKey(i, j));
        unplain(t, TileCell(i, j));
        t.under[TileCell(i, j)] += um;
        past.edits += um;
        return um;
    }
    const auto at = um > 0 && loaded(i, j) ? gaps.find((size_t)(j - oy) * W + (i - ox)) : gaps.end();
    if (at == gaps.end()) {
        // (#6825) no closed gap: the column's lowest open run may sit under rock, open to a shaft. A pour from above
        // that rock must not fall through it; from inside the run it lands as before
        if (um > 0 && loaded(i, j)) {
            const int32_t lid = h->g.lidUm(i - ox, j - oy);
            if (lid < swe::kNoLidUm && zUm >= lid + kCellUm / 2) return 0;
        }
        return pourUm(i, j, um);
    }
    const Gap gap = at->second;
    const bool over = zUm >= gap.ceilUm + kCellUm / 2, roofed = onRoof(i - ox, j - oy, gap);
    // over a cellar that is not buried, or into one that is: the cavity is opened up as cellars. Else the column has it
    const bool open = over == !roofed || h->cellared(i - ox, j - oy);
    if (!open) return pourUm(i, j, um);
    Cavities cavities = CavitiesOf(edits, cfg.layers, ox, oy, W, [this](size_t q) { return ground[q].spans(); });
    const Cavities::Gaps& mine = cavities.gaps(i, j);
    int g = (int)mine.size() - 2;
    while (g >= 0 && mine[g + 1][0] != gap.topUm) --g;
    if (g < 0) return pourUm(i, j, um);
    const Cavities::Cavity& cavity = cavities.at(i, j, g);
    // all of its columns, or none: (i, j) first
    std::vector<std::array<int, 2>> cols{ { i - ox, j - oy } };
    std::set<std::array<int, 2>> have{ { i, j } };
    for (const auto& [u, v] : cavity.cols)
        if (have.insert({ u, v }).second) cols.push_back({ u - ox, v - oy });
    std::vector<Gap> found(cols.size());
    bool ok = cavity.closed;
    for (size_t n = 0; n < cols.size() && ok; ++n) {
        const int x = cols[n][0], y = cols[n][1];
        ok = loaded(ox + x, oy + y) && closedGap(cavities, x, y, found[n]) &&
             (h->cellared(x, y) || onRoof(x, y, found[n]) || counted[(size_t)y * W + x] == 0) &&
             h->canCellar(x, y, cellarRock(x, y, found[n]));
    }
    // part of it is outside the window, or has water in a room under it: refused, the pourer keeps the water
    if (!ok) return 0;
    for (size_t n = 0; n < cols.size(); ++n) {
        const auto [x, y] = cols[n];
        const size_t q = (size_t)y * W + x;
        if (h->cellared(x, y)) continue;
        const bool was = onRoof(x, y, found[n]);
        h->setCellar(x, y, cellarRock(x, y, found[n]));
        gaps[q] = found[n];
        touch(ox + x, oy + y);
        if (was) continue;
        trueUm[q] = h->bedUm(x, y); // the roof is its ground now
        topUm[q] = std::max(trueUm[q], topUm[q]);
    }
    ++changes;
    int64_t put = 0;
    bool wet = false;
    if (!over) { // one pool: the column under the pour first, then the others
        int64_t room = 0;
        for (const auto& [x, y] : cols) room += h->cellarRoomUm(x, y);
        if (!whole || room >= um)
            for (size_t n = 0; n < cols.size() && put < um; ++n) put += h->pourCellarUm(cols[n][0], cols[n][1], um - put);
        if (put > 0) touch(i, j);
    }
    for (const auto& [x, y] : cols) wet = wet || h->cellarUm(x, y) > 0;
    if (wet && !h->openCellarBoxes(cols))
        LOG_WARN("World", "s0: no 3D box for the cellar at (%d, %d) under the cap of %lld cells: its water is held still, none is lost\n",
                 i, j, (long long)cfg.tier.maxCells3);
    if (over) return pourUm(i, j, um);
    for (const auto& [x, y] : cols) settle(x, y);
    return put;
}

bool Site::groundAt(int x, int y, int64_t zUm) const {
    const std::vector<swe::SolidSpan>* dug = edits.dug(ox + x, oy + y);
    for (const swe::SolidSpan& s : dug ? *dug : ground[(size_t)y * cfg.window + x].spans())
        if (zUm >= s.z0Um && zUm < s.z1Um) return true;
    return false;
}

bool Site::clearLine(Vector3 a, Vector3 b) const {
    const int n = std::max(1, (int)std::ceil(Vector3Distance(a, b) / 0.2f));
    for (int k = 1; k <= n; ++k) {
        const Vector3 p = Vector3Lerp(a, b, (float)k / (float)n);
        const int x = (int)std::floor(p.x), y = (int)std::floor(p.y);
        if (x < 0 || y < 0 || x >= cfg.window || y >= cfg.window || groundAt(x, y, std::llround((double)p.z * 1e6))) return false;
    }
    return true;
}

int64_t Site::takeHeightUm(float x, float y, float z, float reachM, int64_t wantUm, int64_t leastUm) {
    if (!h || !(reachM > 0) || wantUm <= 0) return 0;
    const int W = cfg.window;
    const float wx = x - (float)ox, wy = y - (float)oy, cellM = h->g.config().cellMm * 1e-3f;
    const int64_t zUm = std::llround((double)z * 1e6), reachUm = std::llround((double)reachM * 1e6);
    std::vector<s0spot::Reachable> cols;
    s0spot::ReachColumns(*h, wx, wy, z, reachM, cellM, cols,
                         [&](int i, int j) { return std::pair{ countedUm(ox + i, oy + j), underUm(ox + i, oy + j) }; });
    struct Draw { s0spot::Reachable r; bool cellar; };
    std::vector<Draw> draws;
    // the taker's own column: is it in a cellar (as World::PourAt has "inside"), and where the line starts
    Vector3 from{ wx, wy, z };
    bool roofed = false;
    if (const int i = (int)std::floor(wx), j = (int)std::floor(wy); i >= 0 && j >= 0 && i < W && j < W)
        if (const auto it = gaps.find((size_t)j * W + i); it != gaps.end()) {
            const Gap& g = it->second;
            roofed = zUm >= g.floorUm - kCellUm && zUm < g.ceilUm + kCellUm / 2;
            if (roofed && groundAt(i, j, zUm)) // in the floor or the roof's underside: from just inside the room
                from.z = (float)std::clamp(zUm, g.floorUm + kCellUm / 20, g.ceilUm - kCellUm / 20) * 1e-6f;
        }
    // water from bottomUm to topUm in window column (i, j) is in sight
    auto seen = [&](int i, int j, int64_t bottomUm, int64_t topUm) {
        const int64_t lo = bottomUm + kCellUm / 20, hi = std::max(lo, topUm - kCellUm / 20);
        const float tz = (float)std::clamp(zUm, lo, hi) * 1e-6f;
        if (clearLine(from, { (float)i + 0.5f, (float)j + 0.5f, tz })) return true; // as on staging
        if (tz >= from.z) return false;
        // (#6547) in addition: a lower sump next door, where the straight line clips the taker's
        // own floor edge. Go level to the column first, then down; both legs must be free of rock.
        const Vector3 over{ (float)i + 0.5f, (float)j + 0.5f, from.z };
        return clearLine(from, over) && clearLine(over, { (float)i + 0.5f, (float)j + 0.5f, tz });
    };
    for (const s0spot::Reachable& r : cols) {
        const size_t q = (size_t)r.j * W + r.i;
        const auto it = gaps.find(q);
        const int64_t bed = h->bedUm(r.i, r.j) - (counted[q] > 0 ? underUm(ox + r.i, oy + r.j) : 0);
        const int64_t top = bed + h->columnWaterUm(r.i, r.j) + counted[q];
        if (it == gaps.end()) {
            if (!roofed || seen(r.i, r.j, bed, top)) draws.push_back({ r, false });
            continue;
        }
        const Gap& g = it->second;
        const bool below = zUm < g.ceilUm + kCellUm / 2;
        if (h->cellared(r.i, r.j)) { // the column is what stands on the roof
            if (!below) draws.push_back({ r, false });
        } else if (onRoof(r.i, r.j, g)) { // buried, or water on a dry cellar's roof
            if (!below) draws.push_back({ r, false });
        } else if (below && seen(r.i, r.j, bed, top)) { // the column's water is in the room
            draws.push_back({ r, false });
        }
    }
    // the cellars: ReachColumns does not see their water
    const float reach = std::min(reachM / cellM, (float)(2 * W));
    for (const auto& [q, g] : gaps) {
        const int i = (int)(q % W), j = (int)(q / W);
        const float dx = (float)i + 0.5f - wx, dy = (float)j + 0.5f - wy, d2 = dx * dx + dy * dy;
        if (d2 > reach * reach || zUm >= g.ceilUm + kCellUm / 2 || !h->cellared(i, j) || g.floorUm >= zUm + reachUm) continue;
        const int64_t level = g.floorUm + h->cellarUm(i, j);
        const int64_t um = std::min(h->cellarUm(i, j), level - (zUm - reachUm));
        if (um > 0 && seen(i, j, g.floorUm, level)) draws.push_back({ { d2, j, i, um }, true });
    }
    std::sort(draws.begin(), draws.end(), [](const Draw& a, const Draw& b) {
        return a.r.d2 != b.r.d2 ? a.r.d2 < b.r.d2 : a.r.j != b.r.j ? a.r.j < b.r.j : a.r.i < b.r.i;
    });
    int64_t could = 0;
    for (const Draw& d : draws) could += d.r.um;
    if (could < leastUm) return 0;
    int64_t got = 0;
    for (const Draw& d : draws) {
        const int64_t want = std::min(wantUm - got, d.r.um);
        if (want <= 0) continue;
        if (!d.cellar) {
            got += std::max<int64_t>(0, takeUm(ox + d.r.i, oy + d.r.j, want));
        } else if (const int64_t took = h->takeCellarUm(d.r.i, d.r.j, want); took > 0) {
            got += took;
            ++changes;
            touch(ox + d.r.i, oy + d.r.j);
            settle(d.r.i, d.r.j); // a dry cellar without a box is rock again
        }
    }
    return got;
}

bool Site::tick() {
    if (gNetRole != NetRole::Offline || !h || overdue()) return false;
    ++changes;
    ++ticked;
    { PROFILE_SCOPE("s0: tick sources"); retryShut(); PushSources(h->g, srcs, 1); }
    { PROFILE_SCOPE("s0: tick hybrid"); h->tick(); }
    PROFILE_SCOPE("s0: tick store");
    h->takeWaterTiles(tiles);
    const int W = cfg.window, S = h->mask.config().tileSize, tx = (W + S - 1) / S;
    for (int t = 0; t < (int)tiles.size(); ++t) {
        if (!tiles[(size_t)t]) continue;
        const int x0 = t % tx * S, y0 = t / tx * S;
        for (int j = y0; j < std::min(y0 + S, W); ++j)
            for (int i = x0; i < std::min(x0 + S, W); ++i) settle(i, j);
    }
    const swe::Ledger now = h->massLedger();
    const int64_t came = now.sourced - seenSourcedUm;
    exitUm = std::max(-kExitSlackUm, exitUm + (now.leftEdges - seenLeftUm) - came);
    seenLeftUm = now.leftEdges;
    seenSourcedUm = now.sourced;
    if (exits.size() > 1) // which of them passed it
        for (Exit& e : exits) {
            if (exitUm <= 0) e.passed = e.over = 0;
            else
                for (const auto& [q, gen] : e.cols) {
                    const uint64_t r = Rating(h->columnWaterUm(q % W, q / W)), own = Rating(gen);
                    e.passed += r;
                    e.over += r > own ? r - own : 0;
                }
        }
    evenEdge();
    if (enclosedStale && cfg.seaUm != INT64_MIN) findEnclosed();
    sinkSea();
    sourceSea();
    if (ticked % kDepthCheckTicks == 0) checkDepth();
    return true;
}

// (#6427) Logged once per site, the game goes on. A unit test that gets here fails, a soak scenario reads depthAlarmed()
void Site::checkDepth() {
    const int W = cfg.window;
    for (size_t q = 0; !deep && q < (size_t)W * W; ++q) {
        if (wall[q]) continue;
        const int i = (int)(q % W), j = (int)(q / W);
        const int64_t um = h->columnWaterUm(i, j) + counted[q];
        if (um <= kDepthAlarmUm) continue;
        deep = true;
        LOG_ERROR("World", "s0: column (%d, %d) holds %lld um of water, far beyond any depth there is\n", i + ox, j + oy, (long long)um);
#ifdef RAYLIBGAME_UNIT_TESTS
        ADD_FAILURE() << "s0: a column holds " << um << " um of water";
#endif
    }
}

// (#6417) The sea has no end: what rivers, ponds or a pour add to generated sea goes away again, also where the sea has no
// way to the window's edge. Only that sea: not a river's column, not ground that was dug, built on or given parts (a dug
// channel, a platform, a dam), and not sea the player walled off (findEnclosed). sourceSea() gives back what is missing.
// (#6433) The sea the player walled off, as the edits are now: the columns of each body of water under the sea that has no
// way to the edge of what was sampled, has a wall of the player's at it (generated sea no longer under the surface), and
// either shares its generated sea with another body (that was split) or is ringed by such walls alone. A pier in a sea does
// neither. It follows from the window and the edits only, so a window built again from a save marks what its host marked.
void Site::findEnclosed() {
    enclosedStale = false;
    const int W = cfg.window, M = kEdgeReach, L = W + 2 * M;
    enclosed.assign((size_t)W * W, 0);
    // A walled body wider than the window + kEdgeReach a side can be cut by the sample as the window moves, and then
    // look edge-touching and open. Widen the rectangle, resampling, until no walled candidate still touches its edge.
    for (int pass = 0;; ++pass) {
        const int reach = M + pass * M;
        const int x0 = std::max(0, ox - reach), y0 = std::max(0, oy - reach);
        const int nx = std::min(cfg.regionNx, ox + W + reach) - x0, ny = std::min(cfg.regionNy, oy + W + reach) - y0, n = nx * ny;
        std::vector<Built::Land> rectLand;
        if (pass > 0) { // beyond the cached sample: read the source's chunks, as Build does
            rectLand.resize((size_t)n);
            std::vector<Column> buf((size_t)kChunk * kChunk);
            for (int cy = y0 / kChunk; cy <= (y0 + ny - 1) / kChunk; ++cy)
                for (int cx = x0 / kChunk; cx <= (x0 + nx - 1) / kChunk; ++cx) {
                    source->chunk(cx, cy, buf.data());
                    for (int j = std::max(y0, cy * kChunk); j < std::min(y0 + ny, (cy + 1) * kChunk); ++j)
                        for (int i = std::max(x0, cx * kChunk); i < std::min(x0 + nx, (cx + 1) * kChunk); ++i) {
                            const Column& c = buf[(size_t)(j - cy * kChunk) * kChunk + (i - cx * kChunk)];
                            rectLand[(size_t)(j - y0) * nx + (i - x0)] = { { c.bedUm, c.roofK0, c.roofK1 }, c.depthUm, c.flow != Flow::None, c.underSea, c.cutUm };
                        }
                }
        }
        auto landAt = [&](int i, int j) -> const Built::Land& {
            return pass == 0 ? land[(size_t)(j - oy + M) * L + (i - ox + M)] : rectLand[(size_t)(j - y0) * nx + (i - x0)];
        };
    std::vector<uint8_t> was((size_t)n), is; // under the sea: as generated, and now
    for (int q = 0; q < n; ++q) {
        const Built::Land& l = landAt(x0 + q % nx, y0 + q / nx);
        was[q] = l.underSea || std::min(swe::SnapBedUm(l.ground.bedUm, kCellUm), cfg.layers * kCellUm) < cfg.seaUm;
    }
    is = was;
    bool walls = false;
    auto bedOf = [&](const std::vector<swe::SolidSpan>& solid) { return TrueBedUm(solid, swe::RunsOf(solid, cfg.layers, kCellUm)); };
    edits.each(x0, y0, x0 + nx, y0 + ny, [&](int i, int j) { // judged as Build's sea flood judges it
        const Built::Land& l = landAt(i, j);
        const swe::ColumnRock c = edits.column(i, j, l.ground.spans(), false);
        const std::vector<swe::SolidSpan>* dug = edits.dug(i, j);
        const int64_t ground = bedOf(dug ? *dug : l.ground.spans()), all = bedOf(c.whole.empty() ? c.solid : c.whole);
        const bool under = (dug ? edits.dugUnderSea(i, j) : l.underSea) || ground < cfg.seaUm;
        const int q = (j - y0) * nx + (i - x0);
        is[q] = all > ground ? all < cfg.seaUm : under;
        walls |= was[q] && !is[q];
    });
    if (!walls) return; // the common case: nothing below is needed
    auto around = [&](int q, auto&& fn) {
        if (q % nx > 0) fn(q - 1);
        if (q % nx + 1 < nx) fn(q + 1);
        if (q >= nx) fn(q - nx);
        if (q + nx < n) fn(q + nx);
    };
    int bodies = 0;
    auto label = [&](const std::vector<uint8_t>& in) { // 4-connected bodies, -1: not under the sea
        std::vector<int> of((size_t)n, -1), open;
        bodies = 0;
        for (int s = 0; s < n; ++s) {
            if (!in[s] || of[s] >= 0) continue;
            of[s] = bodies;
            open.push_back(s);
            while (!open.empty()) {
                const int q = open.back();
                open.pop_back();
                around(q, [&](int m) {
                    if (in[m] && of[m] < 0) of[m] = bodies, open.push_back(m);
                });
            }
            ++bodies;
        }
        return of;
    };
    const std::vector<int> gen = label(was);
    std::vector<int> first((size_t)bodies, -1); // of each generated body: the first of today's bodies in it
    std::vector<uint8_t> split((size_t)bodies, 0);
    const std::vector<int> cur = label(is);
    for (int q = 0; q < n; ++q) {
        const int c = cur[q], g = gen[q];
        if (c < 0 || g < 0) continue;
        if (first[g] < 0) first[g] = c;
        else if (first[g] != c) split[g] = 1;
    }
    // of today's bodies: at the sampled edge, beside a wall, beside other land
    std::vector<uint8_t> edge((size_t)bodies, 0), walled((size_t)bodies, 0), natural((size_t)bodies, 0);
    for (int q = 0; q < n; ++q) {
        const int c = cur[q];
        if (c < 0) continue;
        if (q % nx == 0 || q % nx == nx - 1 || q < nx || q >= n - nx) edge[c] = 1;
        around(q, [&](int m) {
            if (cur[m] < 0) {
                if (was[m]) walled[c] = 1;
                else if (!edits.builtOn(x0 + m % nx, y0 + m / nx)) natural[c] = 1; // a player's part on the shore is a wall, not natural land
            }
        });
    }
    // A split generated body keeps only its main piece open: the largest, or the largest edge-touching one if any.
    // The others were cut off by a wall, so only those may be marked enclosed.
    std::vector<uint8_t> cutoff((size_t)bodies, 0);
    std::vector<int> counts((size_t)bodies);
    std::vector<int> touched;
    for (int g = 0; g < (int)split.size(); ++g) {
        if (!split[g]) continue;
        touched.clear();
        for (int c = 0; c < bodies; ++c) counts[c] = 0;
        for (int q = 0; q < n; ++q) {
            const int c = cur[q];
            if (c < 0 || gen[q] != g) continue;
            if (counts[c]++ == 0) touched.push_back(c);
        }
        int main = -1;
        for (const int c : touched) if (main < 0 || counts[c] > counts[main]) main = c;
        for (const int c : touched) if (edge[c] && (main < 0 || !edge[main] || counts[c] > counts[main])) main = c;
        for (const int c : touched) if (c != main) cutoff[c] = 1;
    }
        bool grow = pass < 3 && (x0 > 0 || y0 > 0 || x0 + nx < cfg.regionNx || y0 + ny < cfg.regionNy);
        if (grow) {
            grow = false;
            for (int c = 0; c < bodies && !grow; ++c)
                if (edge[c] && walled[c] && (cutoff[c] || !natural[c])) grow = true;
        }
        if (grow) continue; // a walled candidate still cut by this rectangle: widen and redo
        for (int y = 0; y < W; ++y)
            for (int x = 0; x < W; ++x) {
                const int i = ox + x - x0, j = oy + y - y0;
                if (i < 0 || j < 0 || i >= nx || j >= ny) continue;
                const int c = cur[j * nx + i];
                enclosed[(size_t)y * W + x] = c >= 0 && !edge[c] && walled[c] && (cutoff[c] || !natural[c]);
            }
        break;
    }
}

void Site::sinkSea() {
    if (cfg.seaUm == INT64_MIN) return;
    const int W = cfg.window, L = W + 2 * kEdgeReach;
    for (int y = (int)(h->tickNo() % kSeaSlices); y < W; y += kSeaSlices)
        for (int x = 0; x < W; ++x) {
            const size_t q = (size_t)y * W + x;
            const Built::Land& l = land[(size_t)(y + kEdgeReach) * L + x + kEdgeReach];
            if (wall[q] || enclosed[q] || river[q] || l.cutUm != 0 || l.depthUm <= 0 || std::abs(l.ground.bedUm + l.depthUm - cfg.seaUm) > 10000 ||
                trueUm[q] != std::min(swe::SnapBedUm(l.ground.bedUm, kCellUm), cfg.layers * kCellUm)) continue;
            const int64_t in = h->columnWaterUm(x, y) + counted[q];
            if (in == 0) continue;
            const int64_t surface = trueUm[q] + counted[q] + (h->boxAt(x, y) < 0 ? h->g.surfaceUm(x, y) - h->g.bedUm(x, y) : in - counted[q]);
            if (surface - cfg.seaUm <= kEvenUm || edits.hasParts(ox + x, oy + y)) continue; // parts: the bed can be as generated
            const int64_t got = takeAt(ox + x, oy + y, std::min({ surface - cfg.seaUm, kSeaSinkUm, in }));
            past.edits += got;
            past.seaSunk += got;
        }
}

// (#6433) The mirror of sinkSea(): generated sea that stands low is supplied from below, up to sea level, at the same rate
// and on the same columns. Ledger::sourced books it.
void Site::sourceSea() {
    if (cfg.seaUm == INT64_MIN) return;
    const int W = cfg.window, L = W + 2 * kEdgeReach;
    for (int y = (int)(h->tickNo() % kSeaSlices); y < W; y += kSeaSlices)
        for (int x = 0; x < W; ++x) {
            const size_t q = (size_t)y * W + x;
            const Built::Land& l = land[(size_t)(y + kEdgeReach) * L + x + kEdgeReach];
            if (wall[q] || enclosed[q] || river[q] || l.cutUm != 0 || l.depthUm <= 0 || std::abs(l.ground.bedUm + l.depthUm - cfg.seaUm) > 10000 ||
                trueUm[q] != std::min(swe::SnapBedUm(l.ground.bedUm, kCellUm), cfg.layers * kCellUm)) continue;
            const int64_t in = h->columnWaterUm(x, y) + counted[q];
            const int64_t surface = trueUm[q] + counted[q] + (h->boxAt(x, y) < 0 ? h->g.surfaceUm(x, y) - h->g.bedUm(x, y) : in - counted[q]);
            if (surface >= cfg.seaUm - kEvenUm || edits.hasParts(ox + x, oy + y)) continue;
            sourceUm(ox + x, oy + y, std::min(kSeaSinkUm, cfg.seaUm - kEvenUm - surface));
        }
}

// (#6047) The water outside. Columns are indices in `land`; see the top.
Site::Outside Site::outside(int k) const {
    const int W = cfg.window, L = W + 2 * kEdgeReach;
    const int x = k % L - kEdgeReach, y = k / L - kEdgeReach, i = ox + x, j = oy + y;
    Outside o;
    if (i < 0 || j < 0 || i >= cfg.regionNx || j >= cfg.regionNy || (x >= 0 && y >= 0 && x < W && y < W)) return o;
    // a build on its way starts from the columns as it read them
    if (pend && i >= pend->ox && i < pend->ox + W && j >= pend->oy && j < pend->oy + W) return o;
    const Built::Land& l = land[(size_t)k];
    // the bed the column stands on now: the source's as the solver would snap it, or edits' over it
    const int64_t snapped = std::min(swe::SnapBedUm(l.ground.bedUm, kCellUm), cfg.layers * kCellUm);
    o.bed = snapped;
    edits.each(i, j, i + 1, j + 1, [&](int, int) {
        const std::vector<swe::SolidSpan> solid = edits.column(i, j, l.ground.spans(), false).solid;
        o.bed = TrueBedUm(solid, swe::RunsOf(solid, cfg.layers, kCellUm));
    });
    o.generated = l.depthUm > 0 ? std::max<int64_t>(0, l.ground.bedUm + l.depthUm - snapped) : 0;
    o.um = o.generated;
    if (OffBox(l.ground.bedUm + l.cutUm, l.ground.bedUm + l.depthUm, cfg.layers)) return o; // (#6427) blocked
    const auto it = store.find(TileKey(i, j));
    const int c = TileCell(i, j);
    if (it != store.end() && it->second.seen[c]) {
        o.um = it->second.um[c];
        // ground that rose under stored water: the load that brings the column in moves that water first
        if (o.um > 0 && o.bed > it->second.bed[c]) return o;
    }
    // a basin's column stands at its level, written or not yet
    if (const int id = owner[(size_t)k]; id >= 0 && !basins[(size_t)id]->sea)
        o.um = std::max<int64_t>(0, basins[(size_t)id]->level - o.bed);
    o.blocked = false;
    o.river = l.river;
    o.sea = cfg.seaUm != INT64_MIN && o.generated > 0 && std::abs(l.ground.bedUm + l.depthUm - cfg.seaUm) <= 10000;
    return o;
}

int Site::neighbour(int k, int side) const {
    const int L = cfg.window + 2 * kEdgeReach, x = k % L, y = k / L;
    if (side == 0) return x > 0 ? k - 1 : -1;
    if (side == 1) return x + 1 < L ? k + 1 : -1;
    if (side == 2) return y > 0 ? k - L : -1;
    return y + 1 < L ? k + L : -1;
}

// Downhill over the surfaces, the lowest neighbour each step (west, east, south, north on a tie).
int Site::walkDown(int k) {
    Outside at = outside(k);
    while (!at.sea && owner[(size_t)k] < 0) {
        int to = -1;
        Outside low = at;
        for (int side = 0; side < 4; ++side) {
            const int n = neighbour(k, side);
            if (n < 0) continue;
            const Outside o = outside(n);
            if (!o.blocked && o.surface() < low.surface()) {
                low = o;
                to = n;
            }
        }
        ++walked;
        if (to < 0) break;
        k = to;
        at = low;
    }
    return k;
}

void Site::around(int id, int k) {
    for (int side = 0; side < 4; ++side) {
        const int n = neighbour(k, side);
        if (n < 0 || owner[(size_t)n] == id) continue;
        const Outside o = outside(n);
        if (!o.blocked) basins[(size_t)id]->next.push({ o.surface(), n });
    }
}

void Site::join(int id, int k) {
    Basin& b = *basins[(size_t)id];
    owner[(size_t)k] = id;
    b.cells.push_back(k);
    b.um.push_back(nullptr);
    b.at.push_back(b.level);
    ++joins;
    around(id, k);
}

Site::Basin& Site::basinAt(int k) {
    if (owner[(size_t)k] >= 0) return *basins[(size_t)owner[(size_t)k]];
    const Outside o = outside(k);
    const int id = (int)basins.size();
    basins.push_back(std::make_unique<Basin>());
    Basin& b = *basins.back();
    b.level = o.surface();
    b.sea = o.sea;
    if (o.sea) owner[(size_t)k] = id;
    else join(id, k);
    return b;
}

void Site::flush(int id) {
    Basin& b = *basins[(size_t)id];
    if (!b.raised) return;
    b.raised = false;
    for (size_t n = 0; n < b.cells.size(); ++n)
        if (b.level > b.at[n]) {
            gDiagWhy = "flush-raise"; write(id, n, b.level - b.at[n]);
            b.at[n] = b.level;
        }
}

void Site::merge(int into, int from) {
    flush(from);
    Basin &a = *basins[(size_t)into], &b = *basins[(size_t)from];
    for (size_t n = 0; n < b.cells.size(); ++n) {
        owner[(size_t)b.cells[n]] = into;
        a.cells.push_back(b.cells[n]);
        a.um.push_back(b.um[n]);
        a.at.push_back(a.level);
    }
    for (; !b.next.empty(); b.next.pop()) a.next.push(b.next.top());
    a.in += b.in;
    a.want.insert(a.want.end(), b.want.begin(), b.want.end());
    basins[(size_t)from].reset();
}

// um more (or less) in a basin's n-th column, in the store. Its first change visits a column that never was.
void Site::write(int id, size_t n, int64_t um) {
    Basin& b = *basins[(size_t)id];
    if (!b.um[n]) {
        const int L = cfg.window + 2 * kEdgeReach, k = b.cells[n];
        const int i = ox + k % L - kEdgeReach, j = oy + k / L - kEdgeReach, c = TileCell(i, j);
        const Outside o = outside(k);
        Tile& t = store[TileKey(i, j)];
        if (!t.seen[c]) {
            t.um[c] = o.generated;
            t.seen.set(c);
            past.generated += o.generated;
        }
        t.bed[c] = o.bed; // no lower than before, or no water was on it: what it holds stays where it is
        unplain(t, c);    // (#6244) it differs from now on (a basin's later writes go through this pointer)
        b.um[n] = &t.um[c];
    }
    if (std::llabs(um) > 80000) {
        static std::map<std::string, int> seen;
        const int L = cfg.window + 2 * kEdgeReach, k = b.cells[n];
        if (++seen[gDiagWhy] <= 25)
            printf("JUMP store %s: %+.3f m at (%d, %d), held %.3f m, basin level %.3f cells %zu, river %d, window (%d, %d)\n", gDiagWhy, um * 1e-6,
                   ox + k % L - kEdgeReach - 512, oy + k / L - kEdgeReach - 512, *b.um[n] * 1e-6, b.level * 1e-6, b.cells.size(), (int)land[(size_t)k].river, ox, oy);
    }
    {
        const int L = cfg.window + 2 * kEdgeReach, k = b.cells[n];
        DiagW& r = gDiagW[(uint64_t)(oy + k / L - kEdgeReach) << 32 | (uint32_t)(ox + k % L - kEdgeReach)];
        (std::string(gDiagWhy) == "drain-level-down" ? r.dl : r.other) += um;
        r.river = land[(size_t)k].river;
    }
    if (um < 0) {
        const int L = cfg.window + 2 * kEdgeReach, k = b.cells[n];
        if (gLp.tick != (uint64_t)h->tickNo()) gLp.tick = h->tickNo(), gLp.down.clear();
        if (land[(size_t)k].river) {
            int64_t& d = gLp.down[(uint64_t)(oy + k / L) << 32 | (uint32_t)(ox + k % L)];
            d -= um;
            gLp.maxTickTake = std::max(gLp.maxTickTake, d);
        }
    }
    *b.um[n] += um;
    past.edits += um;
}

// um of water the ring gave up, into basin `id`: its level rises, taking in the columns it reaches; over a spill point it
// goes on down.
void Site::pour(int id, int64_t um) {
    while (um > 0) {
        Basin& b = *basins[(size_t)id];
        if (b.sea) break;
        const bool grows = (int)b.cells.size() < kBasinCols && joins < kJoinsPerTick && !b.next.empty();
        if (grows && b.next.top().first <= b.level) {
            const auto [s, k] = b.next.top();
            b.next.pop();
            const int has = owner[(size_t)k];
            if (has == id) continue;
            const Outside o = outside(k);
            if (o.blocked) continue;
            if (has >= 0) {
                Basin& c = *basins[(size_t)has];
                if (c.sea ? o.surface() <= b.level : c.level < b.level) {
                    b.next.push({ s, k });
                    id = has;
                    if (c.sea) break;
                } else if (!c.sea && c.level == b.level) {
                    merge(id, has);
                }
                continue;
            }
            if (o.surface() != s) {
                b.next.push({ o.surface(), k });
                continue;
            }
            if (o.sea) { // it runs into the sea
                b.next.push({ s, k });
                basinAt(k);
                id = owner[(size_t)k];
                break;
            }
            if (s < b.level) {
                const int down = walkDown(k);
                if (down != k && owner[(size_t)down] != id) {
                    Basin& c = basinAt(down);
                    if (c.sea || c.level < basins[(size_t)id]->level) {
                        basins[(size_t)id]->next.push({ s, k });
                        id = owner[(size_t)down];
                        continue;
                    }
                }
                if (owner[(size_t)k] >= 0) continue;
            }
            join(id, k);
            if (const int64_t fill = std::min(um, basins[(size_t)id]->level - s); fill > 0) {
                gDiagWhy = "pour-fill"; write(id, basins[(size_t)id]->cells.size() - 1, fill);
                um -= fill;
            }
            continue;
        }
        const int64_t n = (int64_t)b.cells.size();
        int64_t room = um;
        if (grows && b.next.top().first > b.level) room = std::min(um, (b.next.top().first - b.level) * n);
        const int64_t each = room / n, rest = room % n;
        for (int64_t c = 0; c < rest; ++c) gDiagWhy = "pour-rest", write(id, (size_t)c, 1);
        b.level += each;
        b.raised |= each > 0;
        um -= room;
    }
    if (um > 0) { // the sea: gone
        past.edits += um;
        past.sunk += um;
    }
}

// Up to um back out of basin `id`, evenly. The sea has no end; a river's column gives only what stands over its generated
// water, which is the river's own.
int64_t Site::drain(int id, int64_t um) {
    Basin& b = *basins[(size_t)id];
    if (b.sea) return um;
    flush(id);
    // Water standing level with it is the same water. A basin found again starts at one column and may have been lowered
    // before it had all of its pond: connected water standing higher comes down to the level, and that is given first.
    std::vector<std::pair<int64_t, int32_t>> aside; // not this water's: back in the queue
    int64_t got = 0;
    constexpr int64_t kRiverStepUm = INT64_MAX / 4; // (#6913) 0.3 m/s at 40 ticks/s
    std::vector<size_t> stepped; // river cells already stepped this call: not again in the even phase below
    while ((int)b.cells.size() < kBasinCols && joins < kJoinsPerTick && !b.next.empty() && (got < um || b.next.top().first <= b.level + kEvenUm)) {
        const auto [s, k] = b.next.top();
        b.next.pop();
        const int has = owner[(size_t)k];
        if (has == id) continue;
        const Outside o = outside(k);
        const int64_t over = o.surface() - b.level, spare = o.river ? o.um - o.generated : o.um;
        const bool same = over >= -kEvenUm && over <= kEvenUm;
        // (a river's column standing higher comes down only by water that is not its own)
        if (o.blocked || o.sea || o.um == 0 || o.bed >= b.level || over < -kEvenUm ||
            (o.river && over > std::max(kEvenUm, spare) && std::min(over, kRiverStepUm) > spare) || (has >= 0 && !same)) {
            aside.push_back({ s, k });
            continue;
        }
        if (has >= 0) {
            merge(id, has);
            continue;
        }
        join(id, k);
        if (over > kEvenUm) {
            // (#6913) a river column comes down at most 0.3 m/s (7500 um/tick); the rest stays stored for later ticks
            const int64_t take = o.river ? std::min(over, kRiverStepUm) : over;
            gDiagWhy = "drain-level-down"; write(id, b.cells.size() - 1, -take);
            got += take;
            if (o.river) stepped.push_back(b.cells.size() - 1);
        }
    }
    for (const auto& a : aside) b.next.push(a);
    if (got >= um) {
        if (got > um) pour(id, got - um); // may merge this basin away: evenEdge flushes what rose
        return um;
    }
    um -= got;
    const int64_t higher = got;
    got = 0;
    std::vector<std::pair<size_t, int64_t>> wet;
    for (size_t n = 0; n < b.cells.size(); ++n) {
        const int32_t k = b.cells[n];
        int64_t w;
        if (land[(size_t)k].river) {
            const Outside o = outside(k);
            w = (b.um[n] ? *b.um[n] : o.um) - o.generated;
        } else w = b.um[n] ? *b.um[n] : outside(k).um;
        if (w > 0) wet.push_back({ n, w });
    }
    if (wet.empty()) return higher;
    const int64_t each = (um + (int64_t)wet.size() - 1) / (int64_t)wet.size();
    bool dried = false;
    int64_t least = -1; // the least any wet cell gave: the level follows it, so a capped river cell does not leave the
    // other cells' surfaces above the level and dry them out under it before the river has come down
    for (const auto& [n, w] : wet) {
        if (std::find(stepped.begin(), stepped.end(), n) != stepped.end()) continue;
        // (#6913) a river cell already in the basin also drops at most 0.3 m/s in one tick
        // (#6913) a take cut short by the remaining budget is the partial last take: it does not count toward least,
        // or the level drops by its small remainder while the other cells dropped each
        const bool partial = (um - got) < std::min(w, each);
        int64_t take = std::min({ w, each, um - got });
        if (land[(size_t)b.cells[n]].river) take = std::min(take, kRiverStepUm);
        if (take <= 0) break;
        gDiagWhy = "drain-take"; write(id, n, -take);
        got += take;
        dried |= take == w;
        if (!partial && (least < 0 || take < least)) least = take;
    }
    b.level -= least < 0 ? 0 : least;
    b.at.assign(b.at.size(), b.level);
    if (dried || wet.size() < b.cells.size()) { // no longer one level water: found again
        for (const int32_t k : b.cells) owner[(size_t)k] = -1;
        basins[(size_t)id].reset();
    }
    return higher + got;
}

void Site::dropBasins() {
    const int L = cfg.window + 2 * kEdgeReach;
    basins.clear();
    owner.assign((size_t)L * L, -1);
    target.assign((size_t)cfg.window * 4, -1);
    basinsStale = false;
}

// (#6047) The ring's side of it: takeUm and pourUm on the window, the store written directly, so the window, the count, the
// store and the ledger stay exact.
void Site::evenEdge() {
    const auto start = std::chrono::steady_clock::now();
    const int W = cfg.window, L = W + 2 * kEdgeReach;
    if (basinsStale) dropBasins();
    joins = walked = 0;
    for (int r = (int)(h->tickNo() % kEdgeSlices); r < 4 * W; r += kEdgeSlices) {
        const int side = r / W, p = r % W;
        const int x = side == swe::West ? 0 : side == swe::East ? W - 1 : p;
        const int y = side == swe::South ? 0 : side == swe::North ? W - 1 : p;
        const size_t q = (size_t)y * W + x;
        if (wall[q]) continue; // (#6643) a river column may take back (below), never give
        if (river[q] && (outCross[q] & (1 << side))) continue; // (#6643) where the river leaves by this side, as on staging
        const int entry = (y + kEdgeReach + (side == swe::North) - (side == swe::South)) * L + x + kEdgeReach + (side == swe::East) - (side == swe::West);
        const int64_t in = h->columnWaterUm(x, y) + counted[q],
                      mine = trueUm[q] + counted[q] + (h->boxAt(x, y) < 0 ? h->g.surfaceUm(x, y) - h->g.bedUm(x, y) : in - counted[q]); // (#6092)
        const Outside e = outside(entry);
        // nothing to give, and nothing outside that stands over it
        if (e.blocked || (in < kEvenUm && e.surface() <= mine) || (e.bed >= mine && e.um == 0)) continue;
        int to = target[(size_t)r];
        if (to < 0 || owner[(size_t)to] < 0) {
            if (walked >= kWalkPerTick) continue; // the next ticks
            to = walkDown(entry);
            basinAt(to);
            target[(size_t)r] = to;
        }
        Basin& b = *basins[(size_t)owner[(size_t)to]];
        const int64_t over = mine - std::max(b.level, e.bed), back = b.level - std::max(mine, e.bed);
        if (!river[q] && over >= kEvenUm && in > 0) { const int64_t tk = takeAt(ox + x, oy + y, std::min(in, over / 2)); b.in += tk; gLp.taken += tk; }
        else if (back >= kEvenUm) b.want.push_back({ { ox + x, oy + y }, back / 2 }); // (#6643) a river column takes back, never gives
    }
    // (#6047) what left by a river's exit beyond the river's own flow goes on down it in the store, from the column outside
    if (exitUm >= kExitUm) { // all of it, each exit its share of what passed
        const auto entryOf = [&](const Exit& e) {
            const int x = e.side == swe::West ? 0 : e.side == swe::East ? W - 1 : e.p;
            const int y = e.side == swe::South ? 0 : e.side == swe::North ? W - 1 : e.p;
            return (y + kEdgeReach + (e.side == swe::North) - (e.side == swe::South)) * L + x + kEdgeReach + (e.side == swe::East) - (e.side == swe::West);
        };
        std::vector<std::pair<int, uint64_t>> to; // exit, weight
        bool anyOver = false, anyPassed = false;
        for (size_t n = 0; n < exits.size(); ++n)
            if (!outside(entryOf(exits[n])).blocked) {
                to.push_back({ (int)n, 0 });
                anyOver |= exits[n].over > 0;
                anyPassed |= exits[n].passed > 0;
            }
        unsigned __int128 sum = 0;
        for (auto& [n, w] : to) {
            w = anyOver ? exits[(size_t)n].over : anyPassed ? exits[(size_t)n].passed : 1;
            sum += w;
        }
        const int64_t all = exitUm;
        int64_t left = sum > 0 ? all : 0;
        for (size_t a = 0; a < to.size() && left > 0; ++a) {
            const auto [n, w] = to[a];
            if (w == 0) continue;
            int64_t um = (int64_t)((unsigned __int128)all * w / sum);
            bool last = true;
            for (size_t c = a + 1; c < to.size(); ++c) last &= to[c].second == 0;
            if (last) um = left;
            left -= um;
            const int down = walkDown(entryOf(exits[(size_t)n]));
            basinAt(down);
            exitUm -= um;
            past.leftEdges -= um;
            past.edits -= um; // the write of it adds them again
            basins[(size_t)owner[(size_t)down]]->in += um;
        }
        if (exitUm == 0)
            for (Exit& e : exits) e.passed = e.over = 0;
    }
    for (bool more = true; more;) { // a merge may hand a poured basin another's share
        more = false;
        for (size_t id = 0; id < basins.size(); ++id) {
            if (!basins[id] || basins[id]->in == 0) continue;
            const int64_t um = basins[id]->in;
            basins[id]->in = 0;
            pour((int)id, um);
            more = true;
        }
    }
    for (size_t id = 0; id < basins.size(); ++id)
        if (basins[id]) flush((int)id);
    for (size_t id = 0; id < basins.size(); ++id) {
        if (!basins[id] || basins[id]->want.empty()) continue;
        const std::vector<std::pair<std::array<int, 2>, int64_t>> want = std::move(basins[id]->want);
        basins[id]->want.clear();
        const bool sea = basins[id]->sea;
        int64_t all = 0;
        for (const auto& w : want) all += w.second;
        int64_t got = drain((int)id, all);
        ++gLp.calls; gLp.want += all; gLp.got += got; gLp.shortCalls += got < all;
        if (sea) { // made, not moved
            past.edits -= got;
            past.sourced += got;
        }
        for (const auto& [at, um] : want) {
            const int64_t part = std::min(um, got);
            got -= part;
            const int64_t put = pourAt(at[0], at[1], part);
            if (put > 0) gLp.put += put;
            if (put < part) got += part - put;
        }
        if (got > 0) { // a column holds no more: it is gone
            past.edits += got;
            past.sunk += got;
        }
    }
    for (size_t id = 0; id < basins.size(); ++id) // what a drain poured back
        if (basins[id]) flush((int)id);
    if (h->tickNo() % 800 == 0)
        printf("LEG PROBE6913 tick %llu: drain calls %lld (short %lld), want %.3f m, got %.3f m, poured to window %.3f m, taken from window %.3f m (column-metres); most one stored river column lost to drain in one tick %lld um\n",
               (unsigned long long)h->tickNo(), (long long)gLp.calls, (long long)gLp.shortCalls, gLp.want * 1e-6, gLp.got * 1e-6, gLp.put * 1e-6, gLp.taken * 1e-6, (long long)gLp.maxTickTake);
    edgeMs = MsSince(start);
}

int64_t Site::receiveDrop(int i0, int j0, int i1, int j1, int32_t depthUm) {
    // none once a swap is due: drops that keep coming must not hold it back (a late build's window takes them until it is in)
    const bool due = pend && h && h->tickNo() >= pend->at && (cfg.pinSwap || pend->done.load());
    if (gNetRole != NetRole::Offline || !h || swapWaits || due) return -1;
    for (int j = std::min(j0, j1); j <= std::max(j0, j1); ++j)
        for (int i = std::min(i0, i1); i <= std::max(i0, i1); ++i)
            if (!loaded(i, j)) return -1;
    dropTick = h->receiveDrop(i0 - ox, j0 - oy, i1 - ox, j1 - oy, depthUm);
    for (int j = std::min(j0, j1); j <= std::max(j0, j1); ++j)
        for (int i = std::min(i0, i1); i <= std::max(i0, i1); ++i) touch(i, j);
    // a drop lands in the tick that starts at its apply tick
    dropped.erase(std::remove_if(dropped.begin(), dropped.end(), [&](const Drop& d) { return d.apply < h->tickNo(); }), dropped.end());
    if (depthUm > 0)
        dropped.push_back({ std::min(i0, i1), std::min(j0, j1), std::max(i0, i1), std::max(j0, j1), depthUm, dropTick });
    return dropTick;
}

bool Site::covers(int x0, int y0, int px, int py) const {
    const int W = cfg.window, m = W / 8;
    auto in = [&](int p, int o, int n) { return p >= o + (o > 0 ? m : 0) && p < o + W - (o + W < n ? m : 0); };
    return in(px, x0, cfg.regionNx) && in(py, y0, cfg.regionNy);
}

bool Site::Has(const Bits& b, int i, int j) {
    const auto it = b.find(TileKey(i, j));
    return it != b.end() && it->second[TileCell(i, j)];
}

void Site::unplain(Tile& t, int c) {
    if (!t.plain[c]) return;
    t.plain.reset(c);
    plainSum -= t.um[c];
}

void Site::touch(int i, int j) {
    ++changes;
    touched[TileKey(i, j)].set(TileCell(i, j));
    if (const auto it = store.find(TileKey(i, j)); it != store.end()) unplain(it->second, TileCell(i, j));
}

int64_t Site::takeUm(int i, int j, int64_t um) {
    const int64_t got = takeAt(i, j, um);
    if (got > 0) touch(i, j); // (#6244) a move of nothing leaves the column out of the save
    return got;
}

int64_t Site::pourUm(int i, int j, int64_t um) {
    // (#6552) under a roof only what fits there: the pourer keeps the rest, it is not counted under the floor
    if (um > 0 && loaded(i, j)) {
        const int x = i - ox, y = j - oy;
        if (const int32_t lid = h->g.lidUm(x, y); lid < swe::kNoLidUm)
            um = std::min(um, std::max<int64_t>(0, h->g.volumeAtUm(x, y, lid) - h->columnWaterUm(x, y)));
    }
    const int64_t put = pourAt(i, j, um);
    if (put > 0) touch(i, j);
    return put;
}

int64_t Site::takeAt(int i, int j, int64_t um) {
    if (um < 0) return -1;
    if (loaded(i, j)) {
        const int x = i - ox, y = j - oy;
        const size_t q = (size_t)y * cfg.window + x;
        const int64_t sim = h->takeUm(x, y, um), deep = std::min(um - sim, counted[q]);
        if (sim + deep == 0) return 0;
        ++changes;
        counted[q] -= deep;
        countedSum -= deep;
        past.edits -= deep;
        settle(x, y);
        return sim + deep;
    }
    int64_t* s = stored(i, j);
    if (!s) return -1;
    const int64_t got = std::min(um, *s);
    if (got == 0) return 0;
    ++changes;
    basinsStale = true;
    farDirty.insert(TileKey(i, j));
    staleMotion(i, j);
    unplain(store.find(TileKey(i, j))->second, TileCell(i, j));
    *s -= got;
    past.edits -= got;
    return got;
}

int64_t Site::pourAt(int i, int j, int64_t um) {
    if (um < 0) return -1;
    if (loaded(i, j)) {
        const int x = i - ox, y = j - oy;
        const size_t q = (size_t)y * cfg.window + x;
        const int64_t all = std::min(um, std::max<int64_t>(0, INT32_MAX - waterUm(i, j)));
        if (all == 0) return 0;
        ++changes;
        const int64_t sim = h->pourUm(x, y, std::min(all, std::max<int64_t>(0, cfg.capUm - h->columnWaterUm(x, y))));
        counted[q] += all - sim;
        countedSum += all - sim;
        past.edits += all - sim;
        settle(x, y);
        return all;
    }
    int64_t* s = stored(i, j);
    if (!s) return -1;
    const int64_t put = std::min(um, std::max<int64_t>(0, INT32_MAX - *s)); // a column's water fits an int32
    if (put == 0) return 0;
    ++changes;
    basinsStale = true;
    farDirty.insert(TileKey(i, j));
    staleMotion(i, j);
    unplain(store.find(TileKey(i, j))->second, TileCell(i, j));
    *s += put;
    past.edits += put;
    return put;
}

int64_t Site::sourceUm(int i, int j, int64_t um) {
    const int64_t put = pourUm(i, j, um);
    if (put > 0) {
        past.edits -= put;
        past.sourced += put;
    }
    return put;
}

bool Site::loaded(int i, int j) const {
    const int W = cfg.window;
    return h && i >= ox && j >= oy && i < ox + W && j < oy + W && !wall[(size_t)(j - oy) * W + (i - ox)];
}

int64_t* Site::stored(int i, int j) {
    if (i < 0 || j < 0 || i >= cfg.regionNx || j >= cfg.regionNy) return nullptr;
    const auto it = store.find(TileKey(i, j));
    return it != store.end() && it->second.seen[TileCell(i, j)] ? &it->second.um[TileCell(i, j)] : nullptr;
}

const int64_t* Site::stored(int i, int j) const { return const_cast<Site*>(this)->stored(i, j); }

int64_t Site::waterUm(int i, int j) const {
    if (loaded(i, j)) return h->columnWaterUm(i - ox, j - oy) + countedUm(i, j);
    const int64_t* s = stored(i, j);
    return s ? *s : -1;
}

namespace {
void SampleChunk(const ColumnSource& source, int cx, int cy, GeneratedColumns::Chunk& out) {
    std::vector<Column> full((size_t)kChunk * kChunk);
    source.chunk(cx, cy, full.data());
    out.col.reserve(full.size());
    for (const Column& c : full) out.col.emplace_back(c.bedUm, c.depthUm);
    out.done.store(true);
}
} // namespace

bool GeneratedColumns::ready(const std::shared_ptr<const ColumnSource>& source, int i, int j, JobSystem* js) {
    const int cx = i / kChunk, cy = j / kChunk;
    std::shared_ptr<Chunk>& c = chunks[{ cx, cy }];
    if (c && c.use_count() == 1 && !c->done.load()) c.reset(); // the job was dropped unrun (JobSystem::clearQueued)
    if (!c) {
        c = std::make_shared<Chunk>();
        if (js) {
            js->submit(1.0f, [source, cx, cy, out = c] { SampleChunk(*source, cx, cy, *out); }, true);
            return false; // the call that asks never gets it, however quick the worker is
        }
        SampleChunk(*source, cx, cy, *c);
    }
    return c->done.load();
}

void GeneratedColumns::at(const ColumnSource& source, int layers, int i, int j, int64_t& um, int64_t& bedUm) {
    std::shared_ptr<Chunk>& c = chunks[{ i / kChunk, j / kChunk }];
    if (!c || !c->done.load()) { // a new one: a job may still be writing the old
        c = std::make_shared<Chunk>();
        SampleChunk(source, i / kChunk, j / kChunk, *c);
    }
    const auto [bed, depth] = c->col[(size_t)(j % kChunk) * kChunk + i % kChunk];
    bedUm = std::min(swe::SnapBedUm(bed, kCellUm), layers * kCellUm); // as outside()
    um = depth > 0 && !OffBox(bed, (int64_t)bed + depth, layers) ? std::max<int64_t>(0, (int64_t)bed + depth - bedUm) : 0;
}

void GeneratedColumns::wait() const {
    for (const auto& [key, c] : chunks)
        while (!c->done.load() && c.use_count() > 1) std::this_thread::yield();
}

bool Site::columnWater(int i, int j, int64_t& um, int64_t& bedUm) const {
    um = waterUm(i, j);
    if (um >= 0) {
        bedUm = loaded(i, j) ? trueUm[(size_t)(j - oy) * cfg.window + (i - ox)] : store.at(TileKey(i, j)).bed[TileCell(i, j)];
        return true;
    }
    generated->at(*source, cfg.layers, i, j, um, bedUm);
    return false;
}

bool FarCopy::holds(int i, int j) const {
    const auto it = tiles.find(TileKey(i, j));
    return it != tiles.end() && it->second->seen[TileCell(i, j)];
}

bool FarCopy::columnWater(int i, int j, int64_t& um, int64_t& bedUm) const {
    if (const auto it = tiles.find(TileKey(i, j)); it != tiles.end() && it->second->seen[TileCell(i, j)]) {
        um = it->second->um[TileCell(i, j)];
        bedUm = it->second->bed[TileCell(i, j)];
        return true;
    }
    generated->at(*source, layers, i, j, um, bedUm);
    return false;
}

int64_t FarCopy::cellarUm(int i, int j) const {
    const auto it = tiles.find(TileKey(i, j));
    return it != tiles.end() && it->second->seen[TileCell(i, j)] ? it->second->under[TileCell(i, j)] : 0;
}

bool FarCopy::cellarRoom(int i, int j, std::array<int64_t, 2>& out) const {
    const auto it = tiles.find(TileKey(i, j));
    if (it == tiles.end()) return false;
    const auto room = it->second->rooms.find((uint8_t)TileCell(i, j));
    if (room == it->second->rooms.end()) return false;
    out = room->second;
    return true;
}

int64_t Site::takeFar(int i, int j, int64_t um) {
    if (i < 0 || j < 0 || i >= cfg.regionNx || j >= cfg.regionNy) return 0;
    if (!loaded(i, j) && !stored(i, j)) {
        int64_t has = 0, bed = 0;
        generated->at(*source, cfg.layers, i, j, has, bed);
        Tile& t = store[TileKey(i, j)];
        const int c = TileCell(i, j);
        t.um[c] = has;
        t.bed[c] = bed;
        t.seen.set(c);
        past.generated += has;
        basinsStale = true;
        ++changes;
        farDirty.insert(TileKey(i, j)); // stored now, also if dry and nothing is taken
    }
    return std::max<int64_t>(0, takeUm(i, j, um));
}

void Site::farTile(uint32_t key, FarTiles& out) {
    const int x0 = (int)(key & 0xffff) * 16, y0 = (int)(key >> 16) * 16;
    const auto it = store.find(key);
    const auto was = farSent.find(key);
    FarTile now;
    if (was != farSent.end()) now.rooms = was->second->rooms;
    for (int k = 0; k < 256; ++k) {
        const int i = x0 + k % 16, j = y0 + k / 16;
        if (loaded(i, j)) {
            const size_t q = (size_t)(j - oy) * cfg.window + (i - ox);
            now.um[k] = h->columnWaterUm(i - ox, j - oy) + counted[q];
            now.bed[k] = trueUm[q];
            now.under[k] = h->cellarUm(i - ox, j - oy);
            if (const auto g = gaps.find(q); g != gaps.end()) now.rooms[(uint8_t)k] = { g->second.floorUm, g->second.ceilUm };
        } else if (it != store.end() && it->second.seen[k]) {
            now.um[k] = it->second.um[k];
            now.bed[k] = it->second.bed[k];
            now.under[k] = it->second.under[k];
        } else continue;
        now.seen.set(k);
    }
    if (was == farSent.end() ? now.seen.none() : was->second->seen == now.seen && was->second->um == now.um && was->second->bed == now.bed && was->second->under == now.under && was->second->rooms == now.rooms) return;
    auto t = std::make_shared<const FarTile>(now);
    farSent[key] = t;
    out.push_back({ key, std::move(t) });
}

void Site::farDelta(FarTiles& out) {
    out.clear();
    std::set<uint32_t> keys;
    keys.swap(farDirty);
    if (!farBegun)
        for (const auto& [key, t] : store) keys.insert(key);
    farBegun = true;
    auto box = [&](int x, int y) {
        const int x1 = std::min(x + cfg.window + kEdgeReach, cfg.regionNx), y1 = std::min(y + cfg.window + kEdgeReach, cfg.regionNy);
        for (int j = std::max(0, y - kEdgeReach) / 16 * 16; j < y1; j += 16)
            for (int i = std::max(0, x - kEdgeReach) / 16 * 16; i < x1; i += 16) keys.insert(TileKey(i, j));
    };
    if (farOx >= 0) box(farOx, farOy);
    farOx = h ? ox : -1;
    farOy = h ? oy : -1;
    if (h) box(ox, oy);
    for (const uint32_t key : keys) farTile(key, out);
}

void Site::farTiles(const std::vector<std::pair<int, int>>& columns, FarTiles& out) {
    out.clear();
    std::set<uint32_t> keys;
    for (const auto& [i, j] : columns) keys.insert(TileKey(i, j));
    for (const uint32_t key : keys) farTile(key, out);
}

std::vector<uint8_t> Site::storedColumns() const {
    std::vector<uint8_t> out((size_t)cfg.regionNx * cfg.regionNy);
    for (const auto& [key, t] : store) {
        const int x0 = (int)(key & 0xffff) * 16, y0 = (int)(key >> 16) * 16;
        for (int k = 0; k < 256; ++k)
            if (t.seen[k]) out[(size_t)(y0 + k / 16) * cfg.regionNx + (x0 + k % 16)] = 1;
    }
    for (const auto& [key, bits] : skipped) {
        const int x0 = (int)(key & 0xffff) * 16, y0 = (int)(key >> 16) * 16;
        for (int k = 0; k < 256; ++k)
            if (bits[k]) out[(size_t)(y0 + k / 16) * cfg.regionNx + (x0 + k % 16)] = 1;
    }
    return out;
}

int64_t Site::groundUm(int i, int j) const {
    const int W = cfg.window;
    if (!h || i < ox || j < oy || i >= ox + W || j >= oy + W) return -1;
    const size_t q = (size_t)(j - oy) * W + (i - ox);
    int64_t top = std::max<int64_t>(0, ground[q].bedUm);
    if (const std::vector<swe::SolidSpan>* dug = edits.dug(i, j)) {
        std::vector<swe::SolidSpan> s = *dug;
        top = swe::GroundTopUm(s, cfg.layers, kCellUm);
    }
    // Where placed parts stand, the floor the water is on is the solver's, over them. Not over a raised floor: that is under water.
    if (edits.hasParts(i, j) && loaded(i, j) && counted[q] == 0) top = std::max(top, h->bedUm(i - ox, j - oy));
    return top;
}

int64_t Site::countedUm(int i, int j) const {
    return loaded(i, j) ? counted[(size_t)(j - oy) * cfg.window + (i - ox)] : 0;
}

int64_t Site::underUm(int i, int j) const {
    if (!loaded(i, j)) return 0;
    const size_t q = (size_t)(j - oy) * cfg.window + (i - ox);
    return std::max(counted[q], h->bedUm(i - ox, j - oy) - trueUm[q]);
}

Ledger Site::ledger() const {
    Ledger l = past;
    if (!h) return l;
    const swe::Ledger w = h->massLedger();
    l.sourced += w.sourced;
    l.sunk += w.sunk;
    l.leftEdges += w.leftEdges;
    l.evaporated += w.evaporated;
    l.edits += w.edits - loadedUm;
    return l;
}

int64_t Site::totalUm() const {
    int64_t sum = h ? h->totalUm() + countedSum : 0;
    for (const auto& [key, t] : store) {
        const int x0 = (int)(key & 0xffff) * 16, y0 = (int)(key >> 16) * 16;
        for (int c = 0; c < 256; ++c)
            if (t.seen[c] && !loaded(x0 + c % 16, y0 + c / 16)) sum += t.um[c] + t.under[c];
    }
    return sum;
}

int64_t Site::massErrorUm() const {
    const Ledger l = ledger();
    return totalUm() - (l.generated + l.sourced - l.sunk - l.seaSunk - l.leftEdges - l.evaporated + l.edits);
}

std::map<uint32_t, Site::Tile> Site::savedTiles() const {
    std::map<uint32_t, Tile> out = store;
    if (!h) return out;
    for (int j = oy; j < oy + cfg.window; ++j)
        for (int i = ox; i < ox + cfg.window; ++i) {
            if (!loaded(i, j)) continue;
            Tile& t = out[TileKey(i, j)];
            t.um[TileCell(i, j)] = waterUm(i, j);
            t.under[TileCell(i, j)] = cellarUm(i, j);
            t.bed[TileCell(i, j)] = trueUm[(size_t)(j - oy) * cfg.window + (i - ox)];
            t.seen.set(TileCell(i, j));
            keepSurface(t, TileCell(i, j), i - ox, j - oy, t.um[TileCell(i, j)], t.bed[TileCell(i, j)]);
        }
    for (const Drop& d : dropped) {
        if (d.apply < h->tickNo()) continue; // landed
        for (int j = d.j0; j <= d.j1; ++j)
            for (int i = d.i0; i <= d.i1; ++i) {
                Tile& t = out[TileKey(i, j)];
                const int c = TileCell(i, j);
                t.um[c] += d.depthUm;
                if (loaded(i, j)) keepSurface(t, c, i - ox, j - oy, t.um[c], t.bed[c]);
            }
    }
    return out;
}

Ledger Site::savedLedger() const {
    Ledger l = ledger();
    l.sunk += l.seaSunk; // (#6417) the save's format has one sink
    l.seaSunk = 0;
    l.edits += savedTotalUm() - totalUm();
    return l;
}

int64_t Site::savedTotalUm() const {
    int64_t sum = totalUm();
    for (const Drop& d : dropped)
        if (h && d.apply >= h->tickNo()) sum += (int64_t)(d.i1 - d.i0 + 1) * (d.j1 - d.j0 + 1) * d.depthUm;
    return sum;
}

uint64_t Site::savedHash() const {
    uint64_t x = kHashStart;
    for (const auto& [key, t] : savedTiles())
        for (int c = 0; c < 256; ++c)
            if (t.seen[c]) {
                x = Mix(Mix(Mix(Mix(x, key), (uint64_t)c), (uint64_t)t.um[c]), (uint64_t)t.bed[c]);
                if (t.under[c]) x = Mix(x, (uint64_t)t.under[c]); // (#6427)
                if (const auto it = t.rockUnder.find(c); it != t.rockUnder.end()) x = Mix(x, (uint64_t)it->second); // (#6776)
            }
    const Ledger l = savedLedger();
    for (const int64_t v : { l.generated, l.sourced, l.sunk, l.leftEdges, l.evaporated, l.edits }) x = Mix(x, (uint64_t)v);
    return x;
}

// The words (#6244): the ledger; the runs of tiles (keys ascending) visited whole with nothing to keep, first key and count;
// then every other visited tile: key, the visited, kept and touched bits, and one um and bed for each kept column.
int64_t Site::saveIo(s0save::Io& io) {
    if (!io.saving()) return writeSave(io);
    std::shared_ptr<Motion> moving;
    const int64_t um = saveWords(io, moving);
    if (moving) io.list(moving->bytes());
    return um;
}

int64_t Site::saveWords(s0save::Io& io, std::shared_ptr<Motion>& moving) {
    if (wordsAt != changes) {
        words.clear();
        s0save::Io out(words);
        wordsUm = writeSave(out);
        wordsMotion.reset();
        if (h) wordsMotion = captureMotion();
        else if (!motion.empty()) { // loaded and not resumed yet: saved as it came
            wordsMotion = std::make_shared<Motion>();
            wordsMotion->out = motion;
        }
        wordsAt = changes;
        ++nBuilt;
    }
    for (uint8_t& byte : words) io.value(byte);
    moving = wordsMotion;
    return wordsUm;
}

// Both directions (loading only through saveIo).
int64_t Site::writeSave(s0save::Io& io) {
    if (!io.saving() && (h || pend || !store.empty() || !skipped.empty())) { io.fail(); return 0; } // only into a new site
    struct Rec {
        uint32_t key = 0;
        std::bitset<256> seen, kept, hit;
        const Tile* t = nullptr;
    };
    std::vector<Rec> recs;
    std::vector<std::pair<uint32_t, uint32_t>> runs;
    std::map<uint32_t, Tile> live; // the window's tiles, as close() would leave them: not the whole store, which grows
    Ledger l;
    int64_t total = 0;
    if (io.saving()) {
        int64_t out = plainSum; // the water the file leaves out
        if (h) {
            auto tile = [&](int i, int j) -> Tile& {
                const uint32_t key = TileKey(i, j);
                const auto [it, fresh] = live.try_emplace(key);
                if (fresh)
                    if (const auto s = store.find(key); s != store.end()) {
                        it->second = s->second;
                        for (int c = 0; c < 256; ++c)
                            if (s->second.plain[c]) out -= s->second.um[c];
                    }
                return it->second;
            };
            for (int y = 0; y < cfg.window; y += 16)
                for (int x = 0; x < cfg.window; x += 16) {
                    Tile* t = nullptr;
                    const auto at = touched.find(TileKey(ox + x, oy + y)); // a block is a tile: looked up once
                    for (int j = y; j < y + 16; ++j)
                        for (int i = x; i < x + 16; ++i) {
                            const size_t q = (size_t)j * cfg.window + i;
                            if (wall[q]) continue;
                            if (!t) t = &tile(ox + i, oy + j);
                            const int c = TileCell(ox + i, oy + j);
                            t->um[c] = h->columnWaterUm(i, j) + counted[q];
                            t->under[c] = h->cellarUm(i, j);
                            t->bed[c] = trueUm[q];
                            t->seen.set(c);
                            keepSurface(*t, c, i, j, t->um[c], t->bed[c]);
                            t->plain[c] = t->um[c] == plainUm[q] && t->under[c] == 0 && (at == touched.end() || !at->second[c]);
                        }
                }
            for (const Drop& d : dropped) {
                if (d.apply < h->tickNo()) continue; // landed
                for (int j = d.j0; j <= d.j1; ++j)
                    for (int i = d.i0; i <= d.i1; ++i) {
                        Tile& t = tile(i, j);
                        const int c = TileCell(i, j);
                        t.um[c] += d.depthUm; // touched: not plain
                        if (loaded(i, j)) keepSurface(t, c, i - ox, j - oy, t.um[c], t.bed[c]);
                    }
            }
            for (const auto& [key, t] : live)
                for (int c = 0; c < 256; ++c)
                    if (t.plain[c]) out += t.um[c];
        }
        l = ledger();
        l.sunk += l.seaSunk; // (#6417) the save's format has one sink
        if (h)
            for (const Drop& d : dropped)
                if (d.apply >= h->tickNo()) l.edits += (int64_t)(d.i1 - d.i0 + 1) * (d.j1 - d.j0 + 1) * d.depthUm;
        l.generated -= out;
        // the three maps' tiles in key order
        auto a = store.cbegin();
        auto b = live.cbegin();
        auto v = skipped.cbegin();
        while (a != store.cend() || b != live.cend() || v != skipped.cend()) {
            uint32_t key = UINT32_MAX;
            if (a != store.cend()) key = std::min(key, a->first);
            if (b != live.cend()) key = std::min(key, b->first);
            if (v != skipped.cend()) key = std::min(key, v->first);
            Rec r;
            r.key = key;
            if (a != store.cend() && a->first == key) r.t = &(a++)->second;
            if (b != live.cend() && b->first == key) r.t = &(b++)->second; // over the store's
            if (r.t) {
                r.seen = r.t->seen;
                r.kept = r.t->seen & ~r.t->plain;
            }
            if (v != skipped.cend() && v->first == key) r.seen |= (v++)->second;
            if (r.seen.none()) continue;
            if (r.kept.none() && r.seen.all()) {
                if (!runs.empty() && runs.back().first + runs.back().second == key) ++runs.back().second;
                else runs.push_back({ key, 1 });
                continue;
            }
            if (const auto it = touched.find(key); it != touched.end()) r.hit = it->second & r.kept;
            recs.push_back(r);
        }
    }
    for (int64_t* v : { &l.generated, &l.sourced, &l.sunk, &l.leftEdges, &l.evaporated, &l.edits }) io.value(*v);
    auto bits = [&](std::bitset<256>& b) {
        for (int w = 0; w < 4; ++w) {
            uint64_t v = 0;
            if (io.saving()) {
                static const std::bitset<256> low(~0ull);
                v = ((b >> (64 * w)) & low).to_ullong();
                io.value(v);
            } else {
                io.value(v);
                b |= std::bitset<256>(v) << (64 * w);
            }
        }
    };
    const int tx = cfg.regionNx / 16, ty = cfg.regionNy / 16;
    if (ty > (int)(kRockKey >> 16)) { // (#6776) TileKey's tile row would reach the key's flag bits
        LOG_ERROR("World", "s0: a region of %d rows cannot be saved, the format holds %d\n", cfg.regionNy, (int)(kRockKey >> 16) * 16);
        io.fail();
        return 0;
    }
    auto inside = [&](uint32_t key) { return (int)(key & 0xffff) < tx && (int)(key >> 16) < ty; };
    const size_t nRuns = io.count(runs.size(), 2 * sizeof(uint32_t));
    int64_t prev = -1;
    for (size_t k = 0; k < nRuns && io.ok(); ++k) {
        std::pair<uint32_t, uint32_t> r = io.saving() ? runs[k] : std::pair<uint32_t, uint32_t>{};
        io.value(r.first);
        io.value(r.second);
        if (io.saving()) continue;
        if ((int64_t)r.first <= prev || r.second == 0 || r.second > (uint32_t)tx || !inside(r.first) || !inside(r.first + r.second - 1)) {
            io.fail();
            break;
        }
        for (uint32_t n = 0; n < r.second; ++n) skipped[r.first + n].set();
        prev = (int64_t)r.first + r.second - 1;
    }
    const size_t n = io.count(recs.size(), sizeof(uint32_t) + 12 * sizeof(uint64_t));
    prev = -1;
    for (size_t k = 0; k < n && io.ok(); ++k) {
        Rec r = io.saving() ? recs[k] : Rec{};
        std::bitset<256> wet; // (#6427) columns with cellar water. A record without any is as before version 7
        if (io.saving())
            for (int c = 0; c < 256; ++c) wet[c] = r.kept[c] && r.t->under[c] > 0;
        std::bitset<256> surfaced, rocky; // (#6776) only in a record with rock under water
        if (io.saving())
            for (int c = 0; c < 256; ++c) {
                surfaced[c] = r.kept[c] && r.t->surfaced[c];
                rocky[c] = r.kept[c] && r.t->rockUnder.count(c);
            }
        uint32_t key = r.key | (wet.any() ? kCellarKey : 0) | (rocky.any() ? kRockKey : 0);
        io.value(key);
        const bool cellared = io.version >= s0save::kCellarVersion && (key & kCellarKey);
        const bool rocked = io.version >= s0save::kRockVersion && (key & kRockKey);
        r.key = key & ~((cellared ? kCellarKey : 0) | (rocked ? kRockKey : 0)); // a flag too new for the file: refused below
        bits(r.seen);
        bits(r.kept);
        bits(r.hit);
        Tile read;
        if (cellared) {
            bits(wet);
            if ((wet & ~r.kept).any()) io.fail();
            for (int c = 0; c < 256; ++c) {
                if (!wet[c]) continue;
                int64_t under = io.saving() ? r.t->under[c] : 0;
                io.value(under);
                if (under <= 0 || under > INT32_MAX) io.fail();
                total += under;
                read.under[c] = under;
            }
        }
        if (rocked) {
            bits(surfaced);
            bits(rocky);
            if ((surfaced & ~r.kept).any() || (rocky & ~surfaced).any()) io.fail();
            read.surfaced = surfaced;
            for (int c = 0; c < 256; ++c) {
                if (!rocky[c]) continue;
                int64_t rock = io.saving() ? r.t->rockUnder.at(c) : 0;
                io.value(rock);
                if (rock <= 0 || rock > INT32_MAX) io.fail();
                read.rockUnder[c] = rock;
            }
        }
        for (int c = 0; c < 256; ++c) {
            if (!r.kept[c]) continue;
            int64_t um = io.saving() ? r.t->um[c] : 0, bed = io.saving() ? r.t->bed[c] : 0;
            io.value(um);
            io.value(bed);
            if (um < 0) io.fail();
            total += um;
            read.um[c] = um;
            read.bed[c] = bed;
        }
        if (io.saving()) continue;
        if ((int64_t)r.key <= prev || !inside(r.key) || (r.kept & ~r.seen).any() || (r.hit & ~r.kept).any() || skipped.count(r.key)) {
            io.fail();
            break;
        }
        prev = r.key;
        read.seen = r.kept;
        if (r.kept.any()) store.emplace(r.key, read);
        if ((r.seen & ~r.kept).any()) skipped[r.key] = r.seen & ~r.kept;
        if (r.hit.any()) touched[r.key] = r.hit;
    }
    // (#6368) the window's motion comes after these words (saveIo): older saves end here, their water loads at rest
    if (!io.saving()) {
        past = l;
        if (io.ok() && io.remaining() > 0) io.list(motion);
    }
    return total;
}

// A tile record with cellar water or rock under water has kCellarKey or kRockKey on its key; this walks writeSave's layout.
uint32_t WordsVersion(const std::vector<uint8_t>& words) {
    s0save::Io in(words.data(), words.size());
    uint32_t need = s0save::kPlainVersion;
    int64_t ledger[6] = {};
    for (int64_t& v : ledger) in.value(v);
    for (size_t n = in.count(0, 2 * sizeof(uint32_t)); n > 0 && in.ok(); --n) {
        uint64_t run = 0;
        in.value(run);
    }
    auto skip = [&](uint64_t bits, int values) { // `values` numbers for every column set in `bits`
        for (size_t c = std::bitset<64>(bits).count() * values; c > 0; --c) {
            int64_t v = 0;
            in.value(v);
        }
    };
    for (size_t n = in.count(0, sizeof(uint32_t) + 12 * sizeof(uint64_t)); n > 0 && in.ok(); --n) {
        uint32_t key = 0;
        in.value(key);
        if (key & kRockKey) return s0save::kRockVersion;
        std::array<uint64_t, 12> bits{}; // seen, kept, hit
        for (uint64_t& w : bits) in.value(w);
        if (key & kCellarKey) {
            need = s0save::kCellarVersion;
            std::array<uint64_t, 4> wet{};
            for (uint64_t& w : wet) in.value(w);
            for (const uint64_t w : wet) skip(w, 1);
        }
        for (int w = 4; w < 8; ++w) skip(bits[w], 2); // um and bed
    }
    return need;
}

uint32_t SaveSite::version() {
    std::vector<uint8_t> words;
    s0save::Io out(words);
    site.saveIo(out);
    return WordsVersion(words);
}

int64_t SaveSite::totalUm() const {
    std::vector<uint8_t> words;
    s0save::Io out(words);
    return site.saveIo(out);
}

uint64_t SaveSite::stateHash() const {
    std::vector<uint8_t> words;
    s0save::Io out(words);
    site.saveIo(out);
    uint64_t x = kHashStart;
    for (const uint8_t byte : words) x = (x ^ byte) * 0x100000001b3ull;
    return x;
}

uint64_t SaveSite::key() const {
    const Config& c = site.config();
    return Mix(Mix(Mix(Mix(kHashStart, seed), body), (uint64_t)c.regionNx), (uint64_t)c.regionNy);
}

} // namespace s0sites

#ifdef RAYLIBGAME_UNIT_TESTS
#include <fstream>
#include <gtest/gtest-spi.h>
#include <gtest/gtest.h>

#include <chrono>
#include <cstdio>
#include <filesystem>
#include <functional>
#include <thread>
#include <set>
#include <mutex>
#include <condition_variable>

namespace s0sites {
// What Build derives from each column of a source, hashed: the generated water, the true bed, the highest floor, what a
// save may leave out.
struct GroundGolden {
    static uint64_t Hash(const Config& cfg, const ColumnSource& src, JobSystem* js) {
        const size_t n = (size_t)cfg.window * cfg.window;
        const Site::Built b = Site::Build(cfg, src, 0, 0, std::vector<Site::Known>(n), std::vector<int64_t>(4 * (size_t)cfg.window, -1),
                                          swe::RockEdits{}, {}, js, nullptr);
        uint64_t h = 0xcbf29ce484222325ull;
        for (const auto* v : { &b.genUm, &b.trueUm, &b.topUm, &b.plainUm })
            for (const int64_t x : *v)
                for (int k = 0; k < 8; ++k) h = (h ^ (uint8_t)((uint64_t)x >> (8 * k))) * 0x100000001b3ull;
        return h;
    }
};
} // namespace s0sites

namespace {

using s0sites::Column;
using s0sites::Config;
using s0sites::Flow;
using s0sites::Site;

struct FnSource : s0sites::ColumnSource {
    std::function<Column(int, int)> f;
    mutable std::atomic<bool> hold{ false };
    explicit FnSource(std::function<Column(int, int)> fn) : f(std::move(fn)) {}
    void chunk(int cx, int cy, Column* out) const override {
        while (hold.load()) std::this_thread::yield();
        for (int j = 0; j < s0sites::kChunk; ++j)
            for (int i = 0; i < s0sites::kChunk; ++i) out[j * s0sites::kChunk + i] = f(cx * s0sites::kChunk + i, cy * s0sites::kChunk + j);
    }
};

Config Small() {
    Config c;
    c.swapTicks = 0; // swaps as soon as built; the swap rule's own tests set it
    c.regionNx = c.regionNy = 512;
    c.layers = 16;
    c.window = 64;
    c.moveAt = 16;
    c.settleMaxTicks = 0; // the settle's own tests turn it on
    return c;
}

Column Ground(int64_t bedUm, int32_t depthUm = 0) {
    Column c;
    c.bedUm = bedUm;
    c.depthUm = depthUm;
    return c;
}

// ground at 5 m, a basin at 2 m with 2 m of water over columns [90, 110) x [90, 110)
Column Basin(int i, int j) {
    return i >= 90 && i < 110 && j >= 90 && j < 110 ? Ground(2000000, 2000000) : Ground(5000000);
}

// (#6427) Basin filled to 4.9 m: a roof from 3 to 4 m stands in its water. One at the basin's bed would be buried
Column FullBasin(int i, int j) {
    Column c = Basin(i, j);
    if (c.depthUm > 0) c.depthUm = 2900000;
    return c;
}

void Walk(Site& s, int from, int to, int y, int ticksPerStep = 2) {
    for (int x = from;; x += from < to ? 4 : -4) {
        s.update(x, y);
        for (int t = 0; t < ticksPerStep; ++t) s.tick();
        if (x == to) return;
    }
}

// (#6047) A walled valley floor at 5 m running east out of the first window (columns [64, 128)), shut by a dam at i = 80
Column Valley(int i, int j) { return i > 80 && j >= 90 && j < 110 ? Ground(5000000) : Ground(9000000); }
void FloodValley(Site& s) { // 800 m^3 over the valley's first 20 columns
    for (int j = 90; j < 110; ++j)
        for (int i = 81; i < 101; ++i) ASSERT_EQ(s.pourUm(i, j, 2000000), 2000000);
}
int64_t Column128(const Site& s) { // the water in the column just outside the window, over the valley
    int64_t um = 0;
    for (int j = 90; j < 110; ++j) um += std::max<int64_t>(0, s.waterUm(128, j));
    return um;
}

TEST(S0Sites, AFloodAtTheWindowsEdgeGoesIntoTheStoreAndComesBack) {
    uint64_t hash[2];
    for (int run = 0; run < 2; ++run) {
        Site s(Small(), std::make_shared<FnSource>(Valley));
        s.update(100, 100);
        ASSERT_EQ(s.originX(), 64);
        ASSERT_NO_FATAL_FAILURE(FloodValley(s));
        const int64_t poured = s.totalUm();
        auto exact = [&] {
            EXPECT_EQ(s.massErrorUm(), 0);
            EXPECT_EQ(s.totalUm(), poured - s.ledger().evaporated);
        };
        for (int t = 0; t < 4000; ++t) s.tick();
        exact();
        const int64_t out = Column128(s);
        ASSERT_GT(out, 0);
        for (int j = 90; j < 110; ++j) {
            EXPECT_LT(std::abs(s.waterUm(128, j) - s.waterUm(127, j)), s0sites::kEvenUm * 3) << j;
            EXPECT_GT(s.waterUm(150, j), 0) << "on past the first column";
        }
        EXPECT_EQ(s.ledger().leftEdges, 0);
        for (int j = 90; j < 110; ++j) // the flood is pumped out of the window: the column outside gives it back
            for (int i = 81; i < 128; ++i) ASSERT_GE(s.takeUm(i, j, 10000000), 0);
        const int64_t left = s.totalUm();
        for (int t = 0; t < 4000; ++t) s.tick();
        EXPECT_LT(Column128(s), out * 3 / 4);
        EXPECT_EQ(s.massErrorUm(), 0);
        EXPECT_EQ(s.totalUm(), left - s.ledger().evaporated);
        ASSERT_NO_FATAL_FAILURE(FloodValley(s));
        const int64_t again = s.totalUm() + s.ledger().evaporated;
        for (int t = 0; t < 200; ++t) s.tick(); // and walking out and in twice in the middle of it
        for (int n = 0; n < 2; ++n) {
            Walk(s, 100, 200, 100);
            Walk(s, 200, 100, 100);
            EXPECT_EQ(s.massErrorUm(), 0);
            EXPECT_EQ(s.totalUm() + s.ledger().evaporated, again);
        }
        EXPECT_EQ(s.worstMoveErrorUm(), 0);
        hash[run] = s.savedHash();
    }
    EXPECT_EQ(hash[0], hash[1]);
}

TEST(S0Sites, ARestingLakeVisitsNothingOutsideTheWindow) {
    // a lake over the whole region, its bed snapped down 110 mm
    Site s(Small(), std::make_shared<FnSource>([](int, int) { return Ground(2860000, 2000000); }));
    s.update(100, 100);
    for (int t = 0; t < 400; ++t) s.tick();
    for (int p = 64; p < 128; ++p) {
        EXPECT_EQ(s.waterUm(128, p), -1) << p;
        EXPECT_EQ(s.waterUm(63, p), -1) << p;
        EXPECT_EQ(s.waterUm(p, 128), -1) << p;
    }
    EXPECT_EQ(s.ledger().generated, 64ll * 64 * 2110000); // the level kept over the snapped bed
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#6047, board 9166) Ten minutes of flood onto a valley falling away from the window: the level at the edge does not
// rise after the first minute.
TEST(S0Sites, AFloodDownASlopeDoesNotBackUpAtTheWindowsEdge) {
    Site s(Small(), std::make_shared<FnSource>([](int i, int j) {
        return j >= 90 && j < 110 && i > 80 ? Ground(9000000 - (i - 81) * 50000ll) : Ground(12000000);
    }));
    s.update(100, 100);
    int64_t poured = 0, first = 0, worst = 0;
    for (int t = 0; t < 24000; ++t) {
        if (t % 40 == 0)
            for (int j = 90; j < 110; ++j) poured += s.pourUm(100, j, 10000); // 0.2 m^3 a second
        s.tick();
        if (t < 2400 || t % 400) continue;
        int64_t edge = 0;
        for (int j = 90; j < 110; ++j) edge += s.waterUm(127, j);
        if (t == 2400) first = edge;
        worst = std::max(worst, edge);
    }
    int64_t end = 0;
    for (int j = 90; j < 110; ++j) end += s.waterUm(127, j);
    std::printf("s0sites slope flood: edge %.4f m at 1 min, %.4f m at 10 min, %.4f m at most after 1 min\n", (double)first / 20e6,
                (double)end / 20e6, (double)worst / 20e6);
    EXPECT_LT(worst, first + 20 * 20000);
    EXPECT_EQ(s.massErrorUm(), 0);
    EXPECT_EQ(s.totalUm() + s.ledger().evaporated, poured);
}

// (board 9166) A pond in a basin wider than the window stays where it is.
TEST(S0Sites, APondWiderThanTheWindowKeepsItsLevel) {
    Site s(Small(), std::make_shared<FnSource>([](int i, int j) {
        return i >= 40 && i < 170 && j >= 90 && j < 110 ? Ground(5000000) : Ground(9000000);
    }));
    Walk(s, 100, 160, 100);
    Walk(s, 160, 60, 100);
    Walk(s, 60, 100, 100);
    for (int j = 90; j < 110; ++j)
        for (int i = 40; i < 170; ++i) ASSERT_EQ(s.pourUm(i, j, 1000000), 1000000) << i;
    const int64_t all = s.totalUm();
    for (int t = 0; t < 24000; ++t) s.tick();
    for (int i : { 64, 100, 127, 128, 160 }) EXPECT_GT(s.waterUm(i, 100), 950000) << i;
    EXPECT_EQ(s.massErrorUm(), 0);
    EXPECT_EQ(s.totalUm() + s.ledger().evaporated, all);
    // half the window's water pumped out: what is outside comes back, though the water outside is found again every second
    for (int j = 90; j < 110; ++j)
        for (int i = 64; i < 128; ++i) ASSERT_GE(s.takeUm(i, j, 500000), 0);
    const int64_t left = s.totalUm() + s.ledger().evaporated;
    for (int t = 0; t < 24000; ++t) {
        if (t % 40 == 0) ASSERT_EQ(s.takeUm(40, 100, 1), 1); // any change of the store drops the basins
        s.tick();
    }
    for (int i : { 41, 63, 100, 128, 150, 169 }) {
        std::printf("s0sites pond pumped, column %d: %.3f m\n", i, (double)s.waterUm(i, 100) * 1e-6);
        EXPECT_LT(s.waterUm(i, 100), 850000) << i; // level would be 0.75 m
        EXPECT_GT(s.waterUm(i, 100), 650000) << i;
    }
    EXPECT_EQ(s.massErrorUm(), 0);
    EXPECT_EQ(s.totalUm() + s.ledger().evaporated, left - 24000 / 40); // less the hammer's um
}

// (board 9289) Water that reaches a river outside is held there over the river's own, not sunk.
TEST(S0Sites, AFloodThatReachesARiverOutsideIsHeldThere) {
    Site s(Small(), std::make_shared<FnSource>([](int i, int j) {
        if (j < 90 || j >= 110 || i <= 80) return Ground(9000000);
        Column c = Ground(i >= 140 ? 4000000 : 5000000);
        if (i >= 140 && i < 144) c.flow = Flow::North;
        return c;
    }));
    s.update(100, 100);
    ASSERT_NO_FATAL_FAILURE(FloodValley(s));
    const int64_t poured = s.totalUm();
    for (int t = 0; t < 4000; ++t) s.tick();
    EXPECT_EQ(s.ledger().sunk, 0);
    int64_t onIt = 0;
    for (int j = 90; j < 110; ++j)
        for (int i = 140; i < 144; ++i) onIt += std::max<int64_t>(0, s.waterUm(i, j));
    EXPECT_GT(onIt, 0);
    EXPECT_EQ(s.massErrorUm(), 0);
    EXPECT_EQ(s.totalUm() + s.ledger().evaporated, poured);
}

TEST(S0Sites, ADamJustOutsideTheWindowHoldsTheFloodIn) {
    Site s(Small(), std::make_shared<FnSource>(Valley));
    s.update(100, 100);
    std::vector<swe::ColumnRock> dam;
    for (int j = 90; j < 110; ++j) dam.push_back({ 128, j, { { 5000000, 9000000 } } });
    s.setColumns(swe::RockOf::Parts, dam);
    ASSERT_NO_FATAL_FAILURE(FloodValley(s));
    const int64_t poured = s.totalUm();
    for (int t = 0; t < 2000; ++t) s.tick();
    EXPECT_EQ(Column128(s), 0);
    EXPECT_EQ(s.totalUm(), poured - s.ledger().evaporated);
    s.setColumns(swe::RockOf::Parts, [&] { for (auto& c : dam) c.solid.clear(); return dam; }());
    for (int t = 0; t < 2000; ++t) s.tick();
    EXPECT_GT(Column128(s), 0) << "the dam gone, it goes over";
    EXPECT_EQ(s.massErrorUm(), 0);
    EXPECT_EQ(s.totalUm(), poured - s.ledger().evaporated);
}

// The exchange's cost at the game's window size with water moving over all four edges.
TEST(S0Sites, TheEdgeExchangeIsCheapAtTheGamesWindowSize) {
    Config c = Small();
    c.window = 256;
    c.moveAt = 64;
    Site s(c, std::make_shared<FnSource>([](int i, int j) {
        return Ground(5000000, i >= 128 && i < 384 && j >= 128 && j < 384 ? 2000000 : 0); // exactly the window
    }));
    s.update(256, 256);
    ASSERT_EQ(s.originX(), 128);
    double worst = 0, sum = 0;
    for (int t = 0; t < 200; ++t) {
        s.tick();
        worst = std::max(worst, s.lastEdgeMs());
        sum += s.lastEdgeMs();
    }
    std::printf("s0sites edge exchange, 256 window: %.3f ms a tick, worst %.3f ms\n", sum / 200, worst);
    EXPECT_LT(sum / 200, 30.0) << "ms a tick: generous, for an unoptimised build on a loaded machine";
    EXPECT_GT(s.waterUm(384, 256), 0);
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#6244) A save leaves out the columns that are as generated, so a change here changes what an old save gives: integer
// maths, the same on every platform. Lake (in rows of 16: shallow, over the cap), sea, dry, a roof, beds off the snap.
TEST(S0Sites, GroundDerivationGolden) {
    const FnSource src([](int i, int j) {
        Column c;
        c.bedUm = 9000000 + 123457 * (i % 16) + 1009 * j;
        if (j < 16) c.depthUm = 2500000;
        else if (j < 32) c.depthUm = 45000000;
        else if (j < 48) c.depthUm = (int32_t)(15000000 - c.bedUm); // the sea
        else if (i < 16) { c.roofK0 = 14; c.roofK1 = 16; }
        return c;
    });
    Config cfg;
    cfg.regionNx = cfg.regionNy = cfg.window = 64;
    cfg.seaUm = 15000000;
    cfg.settleMaxTicks = 0;
    const uint64_t a = s0sites::GroundGolden::Hash(cfg, src, nullptr);
    EXPECT_EQ(a, 0xbdbeeec4a0fc4eedull) << std::hex << "got 0x" << a
                         << ": what a window derives from a column changed: bump s0source::kGroundVersion, then pin the new hash";
    for (const unsigned threads : { 1u, 8u }) {
        JobSystem js(threads);
        EXPECT_EQ(s0sites::GroundGolden::Hash(cfg, src, &js), a) << threads << " threads";
    }
}

TEST(S0Sites, WalkOutAndBackKeepsTheLake) {
    Site s(Small(), std::make_shared<FnSource>(Basin));
    s.update(100, 100);
    ASSERT_NE(s.window(), nullptr);
    const uint64_t hash = s.window()->stateHash();
    const int64_t lake = s.ledger().generated;
    EXPECT_EQ(lake, 400ll * 2000000);
    Walk(s, 100, 300, 100);
    EXPECT_GT(s.moves(), 3);
    EXPECT_FALSE(s.loaded(100, 100));
    EXPECT_EQ(s.waterUm(100, 100), 2000000);
    EXPECT_EQ(s.massErrorUm(), 0);
    Walk(s, 300, 100, 100);
    EXPECT_EQ(s.ledger().generated, lake); // nothing filled twice
    EXPECT_EQ(s.totalUm(), lake);
    EXPECT_EQ(s.worstMoveErrorUm(), 0);
    // the hash is the window's: jump away and back to stand on the first window's origin again
    s.update(300, 100);
    s.update(100, 100);
    ASSERT_EQ(s.originX(), 64);
    EXPECT_EQ(s.window()->stateHash(), hash);
}

// generated water with no rim: a 3 m deep block on flat ground over a pit, which it runs into
Column Block(int i, int j) {
    if (i >= 100 && i < 108 && j >= 96 && j < 104) return Ground(5000000, 3000000);
    if (i >= 112 && i < 124 && j >= 94 && j < 106) return Ground(1000000);
    return i >= 80 && i < 144 && j >= 80 && j < 120 ? Ground(5000000) : Ground(9000000);
}

TEST(S0Sites, DrainedColumnsStayDrainedAndRunsAgree) {
    uint64_t hash[2];
    int64_t total[2], left[2];
    for (int run = 0; run < 2; ++run) {
        Site s(Small(), std::make_shared<FnSource>(Block));
        s.update(110, 100);
        for (int t = 0; t < 400; ++t) s.tick();
        left[run] = s.waterUm(103, 99);
        EXPECT_LT(left[run], 1000000);
        const int64_t made = s.ledger().generated;
        Walk(s, 110, 310, 100);
        Walk(s, 310, 110, 100);
        EXPECT_EQ(s.ledger().generated, made); // the drained columns were not refilled
        EXPECT_LT(s.waterUm(103, 99), 1000000);
        EXPECT_EQ(s.massErrorUm(), 0);
        EXPECT_EQ(s.window()->worstLedgerUm(), 0);
        hash[run] = s.window()->stateHash();
        total[run] = s.totalUm();
    }
    EXPECT_EQ(hash[0], hash[1]);
    EXPECT_EQ(total[0], total[1]);
    EXPECT_EQ(left[0], left[1]);
}

// a 9 m step down at column 100
Column Cliff(int i, int) { return Ground(i < 100 ? 10000000 : 1000000); }

TEST(S0Sites, MoveMidFallKeepsTheVolume) {
    Site s(Small(), std::make_shared<FnSource>(Cliff));
    s.update(100, 100);
    ASSERT_GE(s.receiveDrop(92, 96, 99, 103, 2000000), 0);
    const int64_t dropped = 64ll * 2000000;
    s.update(120, 100); // the drop has not landed: no move
    EXPECT_EQ(s.moves(), 0);
    bool falling = false;
    for (int t = 0; t < 200 && !falling; ++t) {
        s.tick();
        const swe::Hybrid& w = *s.window();
        for (int b = 0; b < w.boxCount() && !falling; ++b)
            for (int j = 0; j < w.cells(b)->ny(); ++j)
                for (int i = 0; i < w.cells(b)->nx(); ++i)
                    for (int k = 1; k < w.cells(b)->nz(); ++k)
                        falling |= w.cells(b)->fillUm(i, j, k) > 0 && !w.cells(b)->solid(i, j, k) && !w.cells(b)->supported(i, j, k);
    }
    ASSERT_TRUE(falling);
    const int64_t before = s.totalUm();
    s.update(120, 100);
    EXPECT_EQ(s.moves(), 1);
    EXPECT_EQ(s.totalUm(), before);
    EXPECT_EQ(s.totalUm(), dropped);
    EXPECT_EQ(s.ledger().edits, dropped);
    for (int t = 0; t < 100; ++t) s.tick();
    EXPECT_EQ(s.massErrorUm(), 0);
}

// A 2 mm film in a one-column hole. Loading it is an edit, which keeps it for one 10 s window (swe.h, kFilmDryWindowUs): it
// loses at 20 s. A move in between changes nothing.
TEST(S0Sites, AMoveKeepsTheFilmClock) {
    auto src = std::make_shared<FnSource>([](int i, int j) {
        return i == 100 && j == 100 ? Ground(4000000, 2000) : Ground(5000000);
    });
    Site stay(Small(), src), move(Small(), src);
    stay.update(100, 100);
    move.update(100, 100);
    for (int t = 0; t < 360; ++t) { stay.tick(); move.tick(); } // 9 s
    move.update(120, 100);
    ASSERT_EQ(move.moves(), 1);
    for (int t = 0; t < 520; ++t) { stay.tick(); move.tick(); } // 22 s in all
    EXPECT_GT(stay.ledger().evaporated, 0);
    EXPECT_EQ(move.ledger().evaporated, stay.ledger().evaporated);
    EXPECT_EQ(stay.massErrorUm(), 0);
    EXPECT_EQ(move.massErrorUm(), 0);
}

// a channel 6 columns wide along rows 98..103, bed 4 m in ground at 6 m, flowing west over columns [x0, x1)
std::function<Column(int, int)> River(int x0, int x1) {
    return [x0, x1](int i, int j) {
        if (j < 98 || j >= 104 || i < x0 || i >= x1) return Ground(6000000);
        Column c = Ground(4000000, 500000);
        c.flow = Flow::West;
        c.widthMm = 6000;
        c.carvedUm = 2000000;
        c.slopeE6 = 5000;
        c.riverMm3s = s0sites::InflowMm3s(6000, 500000, 5000);
        return c;
    };
}

// (#6671) A river meeting the east edge in two runs: run 1 (j 98..101) a sliver wet only on the edge column i=127,
// run 2 (j 105..108) wet one column in; gap j 102..104 (3 columns). Window origin (64, 64) via update(96, 96).
// `joined` joins the runs by river columns outside the edge; `exitBetween` makes the gap leave by the east side;
// `different` gives run 2 a smaller discharge. Sum of the sources at i >= 126.
std::function<Column(int, int)> EastRuns(bool joined, bool exitBetween, bool different) {
    const int64_t r1 = s0sites::InflowMm3s(6000, 500000, 5000), r2 = s0sites::InflowMm3s(6000, different ? 300000 : 500000, 5000);
    auto river = [&](int depth, int64_t rate) {
        Column c = Ground(4000000, depth);
        c.flow = Flow::West;
        c.widthMm = 6000;
        c.carvedUm = 2000000;
        c.slopeE6 = 5000;
        c.riverMm3s = rate;
        return c;
    };
    return [=](int i, int j) {
        const bool run1 = j >= 98 && j <= 101, run2 = j >= 105 && j <= 108, gap = j >= 102 && j <= 104;
        if (!run1 && !run2 && !gap) return Ground(6000000);
        if (gap) {
            if (exitBetween && i >= 127) { Column c = river(500000, r1); c.flow = Flow::East; return c; }
            if (joined && i >= 128) return river(500000, r1);
            return Ground(6000000);
        }
        if (run1 && i < 127) return Ground(6000000); // the sliver: wet on the edge column only
        if (run2 && i < 32) return Ground(6000000);
        return river(different && run2 ? 300000 : 500000, run2 && different ? r2 : r1);
    };
}
int64_t EastSources(Site& s) {
    int64_t sum = 0;
    for (const Site::SourceAt& o : s.sources()) if (o.i >= 126) sum += o.rate;
    return sum;
}

// (#6671) One river, two runs, joined only outside the edge: one discharge, not two.
TEST(S0Sites, TwoRunsJoinedOutsideAreOneReach) {
    Site s(Small(), std::make_shared<FnSource>(EastRuns(true, false, false)));
    s.update(96, 96);
    ASSERT_EQ(s.originX(), 64);
    EXPECT_EQ(EastSources(s), s0sites::InflowMm3s(6000, 500000, 5000));
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#6671) Enters, leaves by the same side, enters again: stays two full discharges.
TEST(S0Sites, EnterLeaveEnterOnOneSideStaysTwo) {
    Site s(Small(), std::make_shared<FnSource>(EastRuns(true, true, false)));
    s.update(96, 96);
    ASSERT_EQ(s.originX(), 64);
    EXPECT_EQ(EastSources(s), 2 * s0sites::InflowMm3s(6000, 500000, 5000));
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#6671) Two rivers, same rate, no exit between, not joined in the strip: both full.
TEST(S0Sites, TwoRiversSameRateNotJoinedStayTwo) {
    Site s(Small(), std::make_shared<FnSource>(EastRuns(false, false, false)));
    s.update(96, 96);
    ASSERT_EQ(s.originX(), 64);
    EXPECT_EQ(EastSources(s), 2 * s0sites::InflowMm3s(6000, 500000, 5000));
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#6671) Corner: one diagonal river enters over the south-west corner (west run local j 0..2, south run local i
// 0..2, wet only on the edge columns, joined outside along the diagonal), a second river enters by the south side
// only (local i 19..21) and leaves by the east edge, and a north exit river (local j 63) makes anyOut true. After
// the corner merge the corner river is fed once: total 2 x rate, one discharge per river.
TEST(S0Sites, TwoRunsRoundACornerAreOneReach) {
    const int64_t rate = s0sites::InflowMm3s(6000, 500000, 5000);
    Site s(Small(), std::make_shared<FnSource>([rate](int i, int j) {
        auto river = [&](Flow f) {
            Column c = Ground(4000000, 500000);
            c.flow = f;
            c.widthMm = 6000;
            c.carvedUm = 2000000;
            c.slopeE6 = 5000;
            c.riverMm3s = rate;
            return c;
        };
        if (j == 127 && i >= 100 && i <= 102) return river(Flow::North); // the exit on the north edge (local j 63)
        if (std::abs(i - j) <= 1) { // the corner river: sliver on the window's edge columns only, joined outside
            if (i > 64 && j > 64) return Ground(6000000);
            return river(i < j ? Flow::East : Flow::North);
        }
        if (std::abs(i - j - 20) <= 1 && i >= 32) // a second river: in by the south only, out by the east edge
            return river(i >= 120 ? Flow::East : Flow::North);
        return Ground(6000000);
    }));
    s.update(96, 96);
    ASSERT_EQ(s.originX(), 64);
    int64_t sum = 0;
    for (const Site::SourceAt& o : s.sources()) sum += o.rate;
    EXPECT_EQ(sum, 2 * rate);
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#6671) Two DIFFERENT rivers at one corner, same rate, not joined in the strip (the outside corner is dry): stay
// two full discharges. The west river runs west outside, the south river south outside, nothing joins them.
TEST(S0Sites, TwoRiversAtACornerNotJoinedStayTwo) {
    const int64_t rate = s0sites::InflowMm3s(6000, 500000, 5000);
    Site s(Small(), std::make_shared<FnSource>([rate](int i, int j) {
        auto river = [&](Flow f) {
            Column c = Ground(4000000, 500000);
            c.flow = f;
            c.widthMm = 6000;
            c.carvedUm = 2000000;
            c.slopeE6 = 5000;
            c.riverMm3s = rate;
            return c;
        };
        if (j == 127 && i >= 100 && i <= 102) return river(Flow::North); // the exit on the north edge
        if (j >= 64 && j <= 66 && i <= 63) return river(Flow::East); // the west river, outside only
        if (i == 64 && j >= 64 && j <= 66) return river(Flow::East); // its edge sliver (local j 0..2)
        if (i >= 66 && i <= 67 && j <= 62) return river(Flow::North); // the south river, outside only
        if (j == 64 && i >= 66 && i <= 67) return river(Flow::North); // its edge sliver (local i 2..3), one dry column from the corner
        return Ground(6000000);
    }));
    s.update(96, 96);
    ASSERT_EQ(s.originX(), 64);
    int64_t sum = 0;
    for (const Site::SourceAt& o : s.sources()) sum += o.rate;
    EXPECT_EQ(sum, 2 * rate);
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#6671) Two runs round a corner, equal rates, joined outside by a band one column outside both sides: a leaving
// column between the corner and either run keeps them two; a leaving column beyond the second run, away from the
// corner, does not. Turned to all four corners (the ring order: S-E, E-N, N-W, W-S).
TEST(S0Sites, ExitBetweenCornerAndRunBlocksMergeAtEveryCorner) {
    const int64_t rate = s0sites::InflowMm3s(6000, 500000, 5000);
    const Flow inFlow[4] = { Flow::East, Flow::West, Flow::North, Flow::South }; // by swe::Side: West, East, South, North
    const Flow outFlow[4] = { Flow::West, Flow::East, Flow::South, Flow::North };
    const int aSide[4] = { swe::South, swe::East, swe::North, swe::West };
    const int bSide[4] = { swe::East, swe::North, swe::West, swe::South };
    const int cornerX[4] = { 127, 127, 64, 64 };
    const int cornerY[4] = { 64, 127, 127, 64 };
    auto river = [&](Flow f) {
        Column c = Ground(4000000, 500000);
        c.flow = f;
        c.widthMm = 6000;
        c.carvedUm = 2000000;
        c.slopeE6 = 5000;
        c.riverMm3s = rate;
        return c;
    };
    for (int corner = 0; corner < 4; ++corner) {
        for (int place = 0; place < 3; ++place) {
            SCOPED_TRACE(corner);
            SCOPED_TRACE(place);
            const int a = aSide[corner], b = bSide[corner], cx = cornerX[corner], cy = cornerY[corner];
            auto atEdge = [&](int s, int p) -> std::pair<int, int> { // p along the edge from the corner
                if (s == swe::South) return { cx == 64 ? 64 + p : 127 - p, 64 };
                if (s == swe::North) return { cx == 64 ? 64 + p : 127 - p, 127 };
                if (s == swe::West) return { 64, cy == 64 ? 64 + p : 127 - p };
                return { 127, cy == 64 ? 64 + p : 127 - p };
            };
            auto outside = [&](int s, int p) -> std::pair<int, int> { // one column outside the side, p from the corner
                if (s == swe::South) return { cx == 64 ? 64 + p : 127 - p, 63 };
                if (s == swe::North) return { cx == 64 ? 64 + p : 127 - p, 128 };
                if (s == swe::West) return { 63, cy == 64 ? 64 + p : 127 - p };
                return { 128, cy == 64 ? 64 + p : 127 - p };
            };
            Site s(Small(), std::make_shared<FnSource>([&](int i, int j) {
                if (j == 127 && i >= 100 && i <= 102) return river(Flow::North); // the exit on the north edge
                for (const int side : { a, b }) {
                    for (int p = 3; p <= 5; ++p) if (atEdge(side, p) == std::make_pair(i, j)) return river(inFlow[side]);
                    for (int p = 0; p <= 6; ++p) if (outside(side, p) == std::make_pair(i, j)) return river(inFlow[side]);
                }
                const int leaveSide = place == 1 ? a : b, leaveP = place == 2 ? 8 : 1;
                if (atEdge(leaveSide, leaveP) == std::make_pair(i, j)) return river(outFlow[leaveSide]);
                return Ground(6000000);
            }));
            s.update(96, 96);
            ASSERT_EQ(s.originX(), 64);
            int64_t sum = 0;
            for (const Site::SourceAt& o : s.sources()) sum += o.rate;
            EXPECT_EQ(sum, place == 2 ? rate : 2 * rate);
            EXPECT_EQ(s.massErrorUm(), 0);
        }
    }
}

// (#6671) A river that enters by the west side and leaves by the south side beside the corner: one source, no merge,
// the south exit untouched. The west run is fed once; the south run is an exit, not a second inflow.
TEST(S0Sites, EntersWestLeavesSouthBesideCornerIsOne) {
    const int64_t rate = s0sites::InflowMm3s(6000, 500000, 5000);
    Site s(Small(), std::make_shared<FnSource>([rate](int i, int j) {
        auto river = [&](Flow f) {
            Column c = Ground(4000000, 500000);
            c.flow = f;
            c.widthMm = 6000;
            c.carvedUm = 2000000;
            c.slopeE6 = 5000;
            c.riverMm3s = rate;
            return c;
        };
        if (j == 64 && i >= 65 && i <= 66) return river(Flow::South); // the exit on the south edge (local i 1..2)
        if (i <= 72 && j >= 64 && j <= 66) return river(Flow::East); // the band coming in by the west
        return Ground(6000000);
    }));
    s.update(96, 96);
    ASSERT_EQ(s.originX(), 64);
    int64_t sum = 0;
    for (const Site::SourceAt& o : s.sources()) sum += o.rate;
    EXPECT_EQ(sum, rate);
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#6671) A run that crosses only by `cross` (flow North, cross West) between two runs that come in, with a different
// rate, joined outside: the two coming runs merge, the middle run gets no source.
TEST(S0Sites, MinorRunBetweenTwoComingRunsDoesNotBlockTheMerge) {
    const int64_t r1 = s0sites::InflowMm3s(6000, 500000, 5000), r2 = s0sites::InflowMm3s(6000, 300000, 5000);
    auto river = [&](Flow f, int64_t rate) {
        Column c = Ground(4000000, 500000);
        c.flow = f;
        c.widthMm = 6000;
        c.carvedUm = 2000000;
        c.slopeE6 = 5000;
        c.riverMm3s = rate;
        return c;
    };
    Site s(Small(), std::make_shared<FnSource>([&](int i, int j) {
        const bool run1 = j >= 98 && j <= 101, mid = j >= 103 && j <= 105, run3 = j >= 107 && j <= 110;
        const bool gap = (j == 102 || j == 106);
        if (!run1 && !mid && !run3 && !gap) return Ground(6000000);
        if (gap) return i >= 128 ? river(Flow::West, r1) : Ground(6000000);
        if (run3 && i < 32) return Ground(6000000); // run 3 wet inside, like EastRuns' second run
        if ((run1 || mid) && i < 127) return Ground(6000000); // runs 1 and the middle run: wet on the edge column only
        if (mid) { Column c = river(Flow::North, r2); c.cross = Flow::West; return c; }
        return river(Flow::West, r1);
    }));
    s.update(96, 96);
    ASSERT_EQ(s.originX(), 64);
    EXPECT_EQ(EastSources(s), r1);
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#6671) Two rivers, different rates, joined in the strip: both full (the join never merges different rates).
TEST(S0Sites, TwoRiversDifferentRatesJoinedStayTwo) {
    Site s(Small(), std::make_shared<FnSource>(EastRuns(true, false, true)));
    s.update(96, 96);
    ASSERT_EQ(s.originX(), 64);
    EXPECT_EQ(EastSources(s), s0sites::InflowMm3s(6000, 500000, 5000) + s0sites::InflowMm3s(6000, 300000, 5000));
    EXPECT_EQ(s.massErrorUm(), 0);
}

// A trickle down a steep bed (10%), generated 0.5 m deep, runs a few cm deep. Nobody touched it: walking downstream, over
// water stored that shallow, the edge keeps the river's whole discharge.
TEST(S0Sites, AnUntouchedLowSteepRiverKeepsItsInflow) {
    Config tall = Small();
    tall.layers = 64; // (#6427) the bed climbs to 55 m: over a box's top there is no water
    Site s(tall, std::make_shared<FnSource>([](int i, int j) {
        Column c = River(0, 512)(i, j);
        c.bedUm += i * 100000;
        if (c.flow != Flow::None) {
            c.slopeE6 = 100000;
            c.riverMm3s /= 400;
        }
        return c;
    }));
    s.update(160, 101);
    const int64_t natural = s.sourceRateMm3s();
    ASSERT_GT(natural, 0);
    for (int t = 0; t < 20000; ++t) s.tick(); // 500 s
    Walk(s, 160, 100, 101);
    const int64_t outside = s.waterUm(s.originX() + s.config().window, 101);
    std::printf("s0sites edge inflow, steep and low: %lld of %lld mm^3/s, %.3f mm just outside\n", (long long)s.sourceRateMm3s(),
                (long long)natural, (double)outside * 1e-3);
    ASSERT_GE(outside, 0) << "never visited: the test proves nothing";
    ASSERT_LT(outside, 125000) << "not under 1/4 of the generated water: the test proves nothing";
    EXPECT_EQ(s.sourceRateMm3s(), natural);
    EXPECT_EQ(s.massErrorUm(), 0);
}

// A river at a slant comes in over the window's south-west corner: column (1, 1) is both reaches'. Both low: judged by
// both sides' water together, what the window says comes in is what goes in. Drained by the old numbers (500000 on the
// south side) both sides are too low together: nothing is said and nothing goes in.
TEST(S0Sites, ACornerColumnOfTwoLowReachesKeepsTheWetterOnes) {
    for (const bool oldNumbers : { false, true }) {
        SCOPED_TRACE(oldNumbers);
        Site s(Small(), std::make_shared<FnSource>([](int i, int j) {
            if (std::abs(i - j) > 3) return Ground(6000000);
            Column c = River(0, 512)(0, 100);
            const bool north = (i + j < 256) == (i > j); // in by the west and south sides, out by the east and north ones
            c.flow = north ? Flow::North : Flow::East;
            c.cross = north ? Flow::East : Flow::North;
            return c;
        }));
        s.update(96, 96);
        for (const int j : { 97, 98 }) ASSERT_EQ(s.takeUm(95, j, 410000), 410000);
        if (oldNumbers) {
            for (const int i : { 97, 98 }) ASSERT_EQ(s.takeUm(i, 95, 500000), 500000);
        } else {
            for (const int i : { 97, 98 }) ASSERT_EQ(s.takeUm(i, 95, 100000), 100000); // (#6671) one reach over the corner
        }
        s.update(128, 128);
        ASSERT_EQ(s.originX(), 96);
        const int64_t before = s.ledger().sourced;
        for (int t = 0; t < 400; ++t) s.tick(); // 10 s: a column-um is 1000 mm^3
        const int64_t went = s.ledger().sourced - before, said = s.sourceRateMm3s() / 100;
        std::printf("s0sites edge inflow, corner (old %d): %lld um went in, %lld said\n", (int)oldNumbers, (long long)went, (long long)said);
        if (oldNumbers) {
            EXPECT_EQ(said, 0);
            EXPECT_EQ(went, 0);
        } else {
            ASSERT_GT(said, 0);
            EXPECT_NEAR((double)went, (double)said, 10);
        }
        EXPECT_EQ(s.massErrorUm(), 0);
    }
}

// A river dammed, then the window walked down until its upper edge lies below the dam: the reach stored dry gets no water
// from that edge. Without the dam the edge has the river's whole discharge, as before.
TEST(S0Sites, ADammedRiverIsNotRefilledAtTheWindowsEdge) {
    for (const bool dammed : { true, false }) {
        SCOPED_TRACE(dammed);
        Site s(Small(), std::make_shared<FnSource>([](int i, int j) { // falls west as its slopeE6 says: a cut reach empties
            Column c = River(0, 512)(i, j);
            c.bedUm += i * 5000;
            return c;
        }));
        s.update(160, 101);
        const int64_t natural = s.sourceRateMm3s();
        ASSERT_GT(natural, 0);
        if (dammed) {
            std::vector<swe::ColumnRock> dam;
            for (int i = 169; i < 172; ++i)
                for (int j = 0; j < 192; ++j) dam.push_back({ i, j, { { (j >= 98 && j < 104 ? 4000000 : 6000000) + i * 5000, 9000000 } } });
            s.setColumns(swe::RockOf::Parts, dam);
        }
        for (int t = 0; t < 20000; ++t) s.tick(); // 500 s
        Walk(s, 160, 100, 101);
        for (int t = 0; t < 2000; ++t) s.tick();
        const int x0 = s.originX();
        ASSERT_LT(x0 + 64, 160); // its upper edge well below the dam
        int64_t most = 0, least = INT64_MAX;
        for (int i = 128; i < x0 + 63; ++i) { // the columns the first window had drained
            most = std::max(most, s.waterUm(i, 101));
            least = std::min(least, s.waterUm(i, 101));
        }
        std::printf("s0sites edge inflow, %s: %lld of %lld mm^3/s, reach %.3f to %.3f mm\n", dammed ? "dammed" : "open",
                    (long long)s.sourceRateMm3s(), (long long)natural, (double)least * 1e-3, (double)most * 1e-3);
        if (dammed) {
            EXPECT_EQ(s.sourceRateMm3s(), 0);
            EXPECT_LT(most, 100000); // of 500 mm: what has not run off yet
            for (int t = 0; t < 4000; ++t) s.tick();
            int64_t later = 0;
            for (int i = 128; i < x0 + 63; ++i) later = std::max(later, s.waterUm(i, 101));
            std::printf("s0sites edge inflow, dammed, 100 s on: at most %.3f mm\n", (double)later * 1e-3);
            EXPECT_LT(later, most) << "it goes on running dry";
        } else {
            EXPECT_EQ(s.sourceRateMm3s(), natural);
            EXPECT_GT(least, 250000);
        }
        EXPECT_EQ(s.massErrorUm(), 0);
    }
}

// (#6047, board 9289) A dam break upstream of a river's exit: what it loses (left or sunk) over what the river alone loses is
// under 5% of the water released.
TEST(S0Sites, ADamBreakAtARiverExitKeepsItsWater) {
    for (const bool walled : { true, false }) {
        auto src = std::make_shared<FnSource>([walled](int i, int j) {
            Column c = River(0, 512)(i, j);
            if (c.flow == Flow::None && walled) c.bedUm = j >= 90 && j < 110 ? 5000000 : 9000000;
            return c;
        });
        Site base(Small(), src), s(Small(), src);
        base.update(100, 100);
        s.update(100, 100);
        for (int t = 0; t < 1200; ++t) base.tick(), s.tick();
        int64_t released = 0;
        for (int j = 90; j < 110; ++j)
            for (int i = 96; i < 116; ++i) released += s.pourUm(i, j, 2000000);
        const int64_t left0 = s.ledger().leftEdges - base.ledger().leftEdges, sunk0 = s.ledger().sunk;
        for (int t = 1; t <= 24000; ++t) { // 10 min
            base.tick();
            s.tick();
            if (t % 2400 && t != 1200) continue;
            std::printf("s0sites exit break, %s, %.1f min: released %.1f m^3, left over the river's %.1f, sunk %.1f, river left %.1f\n",
                        walled ? "walled valley" : "open plain", t / 2400.0, released * 1e-6,
                        (s.ledger().leftEdges - base.ledger().leftEdges - left0) * 1e-6, (s.ledger().sunk - sunk0) * 1e-6,
                        base.ledger().leftEdges * 1e-6);
        }
        const int64_t lost = s.ledger().leftEdges - base.ledger().leftEdges - left0 + s.ledger().sunk - sunk0;
        EXPECT_LT(lost, released / 20) << walled;
        EXPECT_EQ(s.massErrorUm(), 0);
    }
}

// two of River's channels side by side, rows 84..89 and 110..115, between 9 m banks
Column TwoRivers(int i, int j) {
    return (j >= 84 && j < 90) || (j >= 110 && j < 116) ? River(0, 512)(i, 98) : Ground(9000000);
}

// (#6047) Two rivers leave the window: what floods one goes on down that one, and none of it in the other.
TEST(S0Sites, EachRiverExitGetsItsOwnFlood) {
    const int rows[2] = { 84, 110 };
    for (int flooded = 0; flooded < 3; ++flooded) { // one, the other, both
        const auto src = std::make_shared<FnSource>(TwoRivers);
        Site base(Small(), src), s(Small(), src);
        base.update(100, 100);
        s.update(100, 100);
        for (int t = 0; t < 1200; ++t) base.tick(), s.tick();
        int64_t released = 0;
        for (int r = 0; r < 2; ++r)
            if (flooded == 2 || flooded == r)
                for (int j = rows[r]; j < rows[r] + 6; ++j)
                    for (int i = 96; i < 116; ++i) released += s.pourUm(i, j, 1500000);
        for (int t = 0; t < 12000; ++t) base.tick(), s.tick();
        int64_t over[2] = {};
        for (int r = 0; r < 2; ++r)
            for (int j = rows[r]; j < rows[r] + 6; ++j)
                for (int i = 0; i < 64; ++i)
                    over[r] += std::max<int64_t>(0, s.waterUm(i, j) - 500000) - std::max<int64_t>(0, base.waterUm(i, j) - 500000);
        std::printf("s0sites two exits, flood %d: released %.1f m^3, over outside %.1f and %.1f\n", flooded, released * 1e-6,
                    over[0] * 1e-6, over[1] * 1e-6);
        for (int r = 0; r < 2; ++r) {
            if (flooded == 2 || flooded == r) EXPECT_GT(over[r], released / (flooded == 2 ? 8 : 4)) << flooded << r;
            else EXPECT_LT(over[r], released / 20) << flooded << r;
        }
        EXPECT_EQ(s.massErrorUm(), 0);
    }
}

// (board 9296) A river with no flood: after 10 min, with the window moved away and back, the river outside is within 5 mm
// of the generated, and it does not go on rising.
TEST(S0Sites, AQuietRiverOutsideStaysAsGenerated) {
    Site s(Small(), std::make_shared<FnSource>(River(0, 512)));
    s.update(100, 100);
    auto run = [&](int ticks, const char* when) { // the river's columns west of x = 64, the first window's edge
        for (int t = 0; t < ticks; ++t) s.tick();
        int64_t most = 0;
        for (int j = 98; j < 104; ++j)
            for (int i = 0; i < 64; ++i)
                if (const int64_t um = s.waterUm(i, j); um >= 0) most = std::max<int64_t>(most, std::abs(um - 500000));
        std::printf("s0sites quiet river, %s: outside off the generated by at most %.3f mm\n", when, (double)most * 1e-3);
        return most;
    };
    EXPECT_EQ(run(8000, "200 s"), 0);
    Walk(s, 100, 140, 100);
    ASSERT_GT(s.originX(), 64);
    run(8000, "400 s, window moved away");
    Walk(s, 140, 100, 100);
    const int64_t at10 = run(8000, "10 min, window back");
    EXPECT_LT(at10, 5000); // what a moved window's own transient put out
    EXPECT_LT(run(24000, "20 min"), at10 + 500) << "it does not keep filling";
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#6047) A river just outside the window, over a dry valley floor at its bed's height: the window gets none of the river's
// own water from it, and after a flood into it only the flood's back.
TEST(S0Sites, ARiverOutsideGivesBackOnlyWhatIsNotItsOwn) {
    Site s(Small(), std::make_shared<FnSource>([](int i, int j) {
        if (j < 90 || j >= 110 || i <= 80 || i >= 132) return Ground(9000000);
        if (i < 128) return Ground(4000000);
        Column c = Ground(4000000, 500000);
        c.flow = Flow::North;
        return c;
    }));
    s.update(100, 100);
    auto window = [&] {
        int64_t um = 0;
        for (int j = 90; j < 110; ++j)
            for (int i = 81; i < 128; ++i) um += s.waterUm(i, j);
        return um;
    };
    auto river = [&](int64_t lo, int64_t hi) {
        for (int j = 90; j < 110; ++j)
            for (int i = 128; i < 132; ++i) {
                const int64_t um = s.waterUm(i, j) < 0 ? 500000 : s.waterUm(i, j);
                EXPECT_GE(um, lo) << i << " " << j;
                EXPECT_LE(um, hi) << i << " " << j;
            }
    };
    for (int t = 0; t < 2000; ++t) s.tick();
    EXPECT_EQ(window(), 0);
    river(500000, 500000);
    ASSERT_NO_FATAL_FAILURE(FloodValley(s));
    for (int t = 0; t < 4000; ++t) s.tick();
    river(600000, 2000000);
    for (int j = 90; j < 110; ++j)
        for (int i = 81; i < 128; ++i) s.takeUm(i, j, 10000000);
    ASSERT_EQ(window(), 0);
    for (int t = 0; t < 4000; ++t) s.tick();
    EXPECT_GT(window(), 0);
    river(495000, 530000);
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#6643) A river column on the window's edge takes water back from a basin outside, but never gives. On staging the
// ring skipped river columns entirely, so a basin outside poured into the dry columns beside the river instead. The river
// comes in here (flow West at the east edge); where it leaves, the exit test below takes nothing.
TEST(S0Sites, ARiverColumnAtTheWindowsEdgeTakesBackButNeverGives) {
    Site s(Small(), std::make_shared<FnSource>([](int i, int j) {
        if (i == 127 && j >= 90 && j < 110) {
            Column c = Ground(4000000, 500000);
            c.flow = Flow::West;
            return c;
        }
        return i >= 128 ? Ground(4000000, 1500000) : Ground(9000000); // outside flat at the river's bed, standing 1 m over it
    }));
    s.update(100, 100);
    ASSERT_EQ(s.originX(), 64);
    for (int t = 0; t < 400; ++t) s.tick();
    int gained = 0;
    for (int j = 90; j < 110; ++j) if (s.waterUm(127, j) > 600000) ++gained;
    EXPECT_GE(gained, 10) << "the edge river columns take back from the outside basin";
    EXPECT_EQ(s.massErrorUm(), 0);
    int took = 0;
    for (int j = 90; j < 110; ++j)
        for (int i = 128; i < 132; ++i) if (s.takeUm(i, j, 10000000) > 0) ++took; // outside dry again, where visited
    ASSERT_GE(took, 10) << "the outside basin was visited and emptied";
    const int64_t before = [&] { int64_t um = 0; for (int j = 90; j < 110; ++j) um += std::max<int64_t>(0, s.waterUm(127, j)); return um; }();
    for (int t = 0; t < 400; ++t) s.tick();
    int64_t after = 0;
    for (int j = 90; j < 110; ++j) after += std::max<int64_t>(0, s.waterUm(127, j));
    EXPECT_GE(after, before) << "a river column never gives to the ring";
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#6643) Where the river leaves the window by a side, the exit columns take nothing back, as on staging. Measured: the
// edge columns are loaded at their generated 500000 and the outside stands at 1500000 over the same bed, before and after.
TEST(S0Sites, ARiverExitColumnTakesNothingBack) {
    Site s(Small(), std::make_shared<FnSource>([](int i, int j) {
        if (i == 127 && j >= 90 && j < 110) {
            Column c = Ground(4000000, 500000);
            c.flow = Flow::East;
            return c;
        }
        return i >= 128 ? Ground(4000000, 1500000) : Ground(9000000);
    }));
    s.update(100, 100);
    ASSERT_EQ(s.originX(), 64);
    auto check = [&](const char* when) {
        int64_t outUm = 0, bed = 0;
        for (int j = 90; j < 110; ++j) {
            ASSERT_GE(s.waterUm(127, j), 0) << when << " j=" << j; // loaded
            s.columnWater(128, j, outUm, bed); // unvisited: the generated water and bed
            EXPECT_EQ(bed, 4000000) << when << " j=" << j;
            EXPECT_GT(outUm, s.waterUm(127, j)) << when << " j=" << j; // the outside stands over the edge
        }
        std::printf("s0sites exit, %s: edge %lld, outside %lld\n", when, (long long)s.waterUm(127, 100), (long long)outUm);
    };
    check("before");
    for (int t = 0; t < 400; ++t) s.tick();
    check("after");
    int gained = 0;
    for (int j = 90; j < 110; ++j) if (s.waterUm(127, j) > 600000) ++gained;
    EXPECT_EQ(gained, 0) << "an exit column takes nothing back";
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#6913) A stored river column outside the window, raised by a flood, comes back down at most 7500 um (0.3 m/s) in one
// tick when the window's water is taken away, so a 0.35 m drop takes at least 1 s, and it still comes down fully.
TEST(S0Sites, AStoredRiverColumnOutsideDoesNotJumpInOneTick) {
    Site s(Small(), std::make_shared<FnSource>([](int i, int j) {
        if (j < 90 || j >= 110 || i <= 80 || i >= 132) return Ground(9000000);
        if (i < 128) return Ground(4000000);
        Column c = Ground(4000000, 500000);
        c.flow = Flow::North;
        return c;
    }));
    s.update(100, 100);
    for (int t = 0; t < 2000; ++t) s.tick();
    for (int flood = 0; flood < 2; ++flood) { // twice: the river stands well over 0.35 m above its own
        ASSERT_NO_FATAL_FAILURE(FloodValley(s));
        for (int t = 0; t < 4000; ++t) s.tick();
    }
    int64_t start[4][20], prev[4][20];
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 20; ++j) {
            start[i][j] = prev[i][j] = s.waterUm(128 + i, 90 + j);
            ASSERT_GE(start[i][j], 600000) << 128 + i << " " << 90 + j; // stored, over the river's own
        }
    for (int j = 90; j < 110; ++j)
        for (int i = 81; i < 128; ++i) s.takeUm(i, j, 10000000);
    int64_t worst = 0, most = 0;
    int soonest = INT32_MAX; // ticks until some column had come down 0.35 m
    for (int t = 0; t < 4000; ++t) {
        s.tick();
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 20; ++j) {
                const int64_t now = s.waterUm(128 + i, 90 + j);
                ASSERT_GE(now, 0) << 128 + i << " " << 90 + j;
                worst = std::max(worst, prev[i][j] - now);
                most = std::max(most, start[i][j] - now);
                if (start[i][j] - now >= 350000) soonest = std::min(soonest, t + 1);
                prev[i][j] = now;
            }
    }
    std::printf("s0sites 6913: start %lld, worst drop %lld, most %lld, soonest %d, end %lld\n", (long long)start[0][10], (long long)worst, (long long)most, soonest, (long long)prev[0][10]);
    EXPECT_LE(worst, 7500) << "no stored river column drops more than 7500 um in one tick";
    EXPECT_GE(most, 350000) << "some column comes down 0.35 m";
    EXPECT_GE(soonest, 40) << "a 0.35 m drop takes at least 1 s (40 ticks)";
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 20; ++j) EXPECT_LE(prev[i][j], 530000) << 128 + i << " " << 90 + j;
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#6913) After a small (0.05 m per window column) take, the basin level must follow the least full take, not the partial
// last take: the window edge stays within 0.05 m of the stored river columns' mean, not 0.33 m above them.
TEST(S0Sites, ADrainLevelFollowsTheSmallestFullTake) {
    Site s(Small(), std::make_shared<FnSource>([](int i, int j) {
        if (j < 90 || j >= 110 || i <= 80 || i >= 132) return Ground(9000000);
        if (i < 128) return Ground(4000000);
        Column c = Ground(4000000, 500000);
        c.flow = Flow::North;
        return c;
    }));
    s.update(100, 100);
    for (int t = 0; t < 2000; ++t) s.tick();
    for (int flood = 0; flood < 2; ++flood) {
        ASSERT_NO_FATAL_FAILURE(FloodValley(s));
        for (int t = 0; t < 4000; ++t) s.tick();
    }
    for (int j = 90; j < 110; ++j)
        for (int i = 81; i < 128; ++i) s.takeUm(i, j, 50000);
    for (int t = 0; t < 40; ++t) s.tick();
    int64_t river = 0;
    for (int i = 128; i < 132; ++i)
        for (int j = 90; j < 110; ++j) river += s.waterUm(i, j);
    const int64_t mean = river / 80, edge = s.waterUm(127, 100);
    std::printf("s0sites 6913 level: edge %lld, river mean %lld, gap %lld\n", (long long)edge, (long long)mean, (long long)(edge - mean));
    EXPECT_LT(edge - mean, 50000) << "the basin level must not stay far above the river columns after a small take";
    EXPECT_EQ(s.massErrorUm(), 0);
}

// What a window step costs at a river exit, with the exchange and without it (the step less the exchange's own time). Run by
// hand, on an -O3 build: --gtest_also_run_disabled_tests.
TEST(S0Sites, DISABLED_TheWindowStepAtARiverExitTimed) {
    Config c = Small();
    c.window = 256;
    c.moveAt = 64;
    Site s(c, std::make_shared<FnSource>([](int i, int j) {
        return (j >= 230 && j < 236) || (j >= 270 && j < 276) ? River(0, 512)(i, 98) : Ground(9000000);
    }));
    s.update(256, 256);
    for (int t = 0; t < 2400; ++t) s.tick();
    for (const bool flood : { false, true }) {
        if (flood)
            for (int j = 230; j < 236; ++j)
                for (int i = 140; i < 200; ++i) ASSERT_GT(s.pourUm(i, j, 1500000), 0);
        double step = 0, edge = 0;
        for (int t = 0; t < 4000; ++t) {
            const auto start = std::chrono::steady_clock::now();
            s.tick();
            step += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
            edge += s.lastEdgeMs();
        }
        std::printf("s0sites timing, river exits %s: step %.3f ms with the exchange, %.3f ms without (exchange %.3f ms)\n",
                    flood ? "flooding" : "quiet", step / 4000, (step - edge) / 4000, edge / 4000);
    }
    EXPECT_EQ(s.massErrorUm(), 0);
}

TEST(S0Sites, TheSourceRule) {
    // Manning, 13.3 * 1^(5/3) * sqrt(0.005) / 0.03 = 31.35 m^3/s; at 1% it is over Froude 1: 13.3 * d * sqrt(9.81 d)
    EXPECT_NEAR((double)s0sites::InflowMm3s(13300, 1000000, 5000), 31.35e9, 0.1e9);
    EXPECT_NEAR((double)s0sites::InflowMm3s(13300, 1000000, 10000), 41.66e9, 0.1e9);
    EXPECT_NEAR((double)s0sites::InflowMm3s(13300, 2000000, 10000), 117.8e9, 0.3e9);
    EXPECT_NEAR((double)s0sites::InflowMm3s(13300, 460000, 1000), 3.84e9, 0.03e9);
    EXPECT_EQ(s0sites::InflowMm3s(13300, 200000, 1), s0sites::InflowMm3s(13300, 200000, 1000));       // slope held
    EXPECT_EQ(s0sites::InflowMm3s(13300, 200000, 900000), s0sites::InflowMm3s(13300, 200000, 10000));
    EXPECT_EQ(s0sites::InflowMm3s(0, 200000, 5000), 0);
    // a river carved 1.64 m: 13.3 m of discharge width however wide it is drawn; the head it starts as, 0.6 m
    const double full = (double)s0sites::RiverMm3s(13300, 1640000) * 1e-9, head = (double)s0sites::RiverMm3s(13300, 600000) * 1e-9;
    std::printf("s0sites river rule: %.2f m^3/s carved 1.64 m, %.2f carved 0.6 m\n", full, head);
    EXPECT_NEAR(full, 21.3, 0.2);
    EXPECT_NEAR(head, 2.31, 0.05);
    EXPECT_EQ(s0sites::RiverMm3s(57000, 1640000), s0sites::RiverMm3s(13320, 1640000));
    EXPECT_EQ(s0sites::RiverMm3s(13300, 0), 0);
}

// Two windows on one river have its discharge at every place they share, though one of them holds only its head.
TEST(S0Sites, TheDischargeIsThePlacesOwn) {
    const auto src = std::make_shared<FnSource>([](int i, int j) { // west; a head of 0.6 m that is a full river from x = 160 down
        Column c = River(0, 512)(i, j);
        if (c.flow == Flow::None) return c;
        c.carvedUm = std::clamp(600000 + (200 - i) * 25000, 600000, 1600000);
        c.riverMm3s = s0sites::RiverMm3s(13300, c.carvedUm);
        return c;
    });
    Config cfg = Small();
    cfg.window = 128;
    Site a(cfg, src), b(cfg, src);
    a.update(168, 100); // x from 112 to 240: both parts
    b.update(280, 100); // from 224: the head alone
    ASSERT_EQ(a.originX(), 112);
    ASSERT_EQ(b.originX(), 224);
    EXPECT_NEAR((double)a.sourceRateMm3s(), (double)s0sites::RiverMm3s(13300, 1600000), 1e8);
    EXPECT_NEAR((double)b.sourceRateMm3s(), (double)s0sites::RiverMm3s(13300, 600000), 1e7);
}

// (#4176) The river comes in at its own level: 0.5 m deep at 1.5 m/s on 5 mm/m, its normal flow, right behind its source too.
// (Its head of 0.11 m was lost at the source.)
TEST(S0Sites, TheRiverComesInAtItsOwnLevel) {
    for (const bool south : { false, true }) {
        SCOPED_TRACE(south ? "south" : "west");
        auto even = [](int i, int j) {
            Column c = River(0, 512)(i, j);
            c.bedUm = (c.flow == Flow::None ? 6000000 : 4000000) + i * 5000;
            return c;
        };
        auto turned = [even](int i, int j) {
            Column c = even(j, i);
            if (c.flow == Flow::West) c.flow = Flow::South;
            return c;
        };
        Site s(Small(), south ? std::make_shared<FnSource>(turned) : std::make_shared<FnSource>(even));
        s.update(100, 100);
        ASSERT_NE(s.window(), nullptr);
        for (int t = 0; t < 1200; ++t) s.tick();
        const int W = s.config().window;
        for (int n = 1; n < 12; ++n) {
            double d = 0;
            for (int k = 98; k < 104; ++k) d += 1e-6 / 6 * (double)(south ? s.waterUm(k, s.originY() + W - 1 - n) : s.waterUm(s.originX() + W - 1 - n, k));
            EXPECT_NEAR(d, 0.5, 0.03) << n << " columns in";
        }
        EXPECT_EQ(s.massErrorUm(), 0);
    }
}

// (#4176) A river that leaves over the window's corner leaves by both sides of it and stands no higher there than above.
TEST(S0Sites, ARiverLeavesOverACorner) {
    Site s(Small(), std::make_shared<FnSource>([](int i, int j) { // from the north-east; through the corner (64, 64)
        Column c = Ground(4000000 + (i + j) * 3500 + (std::abs(i - j) > 4 ? 2000000 : 0));
        if (std::abs(i - j) > 4) return c;
        c.depthUm = 500000;
        c.flow = Flow::West;
        c.cross = Flow::South;
        c.widthMm = 6400;
        c.carvedUm = 2000000;
        c.riverMm3s = s0sites::InflowMm3s(6400, 500000, 5000);
        return c;
    }));
    s.update(100, 100);
    ASSERT_NE(s.window(), nullptr);
    ASSERT_EQ(s.originX(), 64);
    ASSERT_EQ(s.originY(), 64);
    EXPECT_TRUE(s.loaded(66, 64));
    EXPECT_TRUE(s.loaded(64, 66));
    for (int t = 0; t < 1200; ++t) s.tick();
    auto depth = [&](int at) { // on the river's middle columns
        double d = 0;
        for (int k = 0; k < 8; ++k) d += 1e-6 / 8 * (double)s.waterUm(at + k, at + k);
        return d;
    };
    std::printf("s0sites corner: %.3f m deep at the corner, %.3f m above it\n", depth(65), depth(90));
    EXPECT_LT(depth(65), depth(90) + 0.05);
    EXPECT_EQ(s.massErrorUm(), 0);
}

TEST(S0Sites, ARiverThroughTheWindowHasASourceAndAnOutlet) {
    Site s(Small(), std::make_shared<FnSource>(River(0, 512)));
    s.update(100, 100);
    EXPECT_EQ(s.sourceRateMm3s(), s0sites::InflowMm3s(6000, 500000, 5000));
    EXPECT_TRUE(s.loaded(s.originX(), 110)); // dry ground beside the river is open: spilled water runs off
    EXPECT_TRUE(s.loaded(s.originX(), 100));
    for (int t = 0; t < 1200; ++t) s.tick();
    EXPECT_GT(s.ledger().sourced, 0);
    EXPECT_GT(s.ledger().leftEdges, 0);
    EXPECT_EQ(s.massErrorUm(), 0);
    Walk(s, 100, 200, 100);
    Walk(s, 200, 100, 100);
    EXPECT_EQ(s.massErrorUm(), 0);
    EXPECT_EQ(s.worstMoveErrorUm(), 0);
}

// (#5991) A far take from a column of the window that is being settled: what it took stays taken
TEST(S0Sites, AFarTakeWhileTheFirstRiverWindowSettlesLeavesNoNegativeCount) {
    Config c = Small();
    c.settleMaxTicks = 72000;
    JobSystem js(1);
    std::atomic<bool> on{ false }, go{ false };
    js.submit(0.0f, [&] {
        on = true;
        while (!go) std::this_thread::yield();
    }, true);
    while (!on) std::this_thread::yield();
    Site s(c, std::make_shared<FnSource>(River(0, 512)), &js);
    s.update(100, 100); // the build waits behind the job above
    ASSERT_TRUE(s.building());
    std::vector<int> taken;
    for (int j = s.originY() + 64; j < 128; ++j) {
        int64_t um = 0, bed = 0;
        if (s.columnWater(100, j, um, bed) || um <= 0) continue;
        ASSERT_EQ(s.takeFar(100, j, um), um);
        taken.push_back(j);
    }
    ASSERT_FALSE(taken.empty());
    go = true;
    for (int k = 0; k < 20000 && s.building(); ++k) {
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
        s.update(100, 100);
    }
    ASSERT_FALSE(s.building());
    for (const int j : taken) {
        ASSERT_TRUE(s.loaded(100, j)) << j;
        EXPECT_GE(s.countedUm(100, j), 0) << j;
    }
    EXPECT_EQ(s.massErrorUm(), 0);
    while (!js.idle()) std::this_thread::yield();
}

// The same channel, its columns naming another major direction: it crosses the window's west and east sides only by the
// minor one, and still gets its source and outlet.
TEST(S0Sites, ARiverAtASlantKeepsItsInflow) {
    Site s(Small(), std::make_shared<FnSource>([](int i, int j) {
        Column c = River(0, 512)(i, j);
        if (c.flow != Flow::None) {
            c.flow = Flow::South;
            c.cross = Flow::West;
        }
        return c;
    }));
    s.update(100, 100);
    EXPECT_GT(s.sourceRateMm3s(), 0);
    for (int t = 0; t < 400; ++t) s.tick();
    EXPECT_GT(s.ledger().leftEdges, 0);
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#6008) Two rivers in one window: the second comes in over the north side at a slant, east its major direction. It has its
// source too. (Only the first had one: the second drained, and the window never settled.)
TEST(S0Sites, ASecondRiverAtASlantHasItsInflow) {
    Site s(Small(), std::make_shared<FnSource>([](int i, int j) {
        Column c = River(0, 512)(i, j);
        if (c.flow != Flow::None) return c;
        const int d = 2 * j + i; // falls 1 south for 2 east, past (100, 128)
        if (j < 110 || d < 356 - 7 || d > 356 + 7) return c;
        c = River(0, 512)(0, 100);
        c.flow = Flow::East;
        c.cross = Flow::South;
        return c;
    }));
    s.update(96, 96);
    ASSERT_NE(s.window(), nullptr);
    EXPECT_NEAR((double)s.sourceRateMm3s(), 2.0 * (double)s0sites::InflowMm3s(6000, 500000, 5000), 1e7);
    Site one(Small(), std::make_shared<FnSource>([](int i, int j) { // one river alone, at a slant to both sides it crosses: one source
        Column c = Ground(6000000);
        if (std::abs(2 * j + i - 256) > 7) return c;
        c = River(0, 512)(0, 100);
        c.bedUm += (512 - i) * 5000;
        c.flow = Flow::East;
        c.cross = Flow::South;
        return c;
    }));
    one.update(96, 96);
    ASSERT_NE(one.window(), nullptr);
    EXPECT_NEAR((double)one.sourceRateMm3s(), (double)s0sites::InflowMm3s(6000, 500000, 5000), 1e7);
}

TEST(S0Sites, NoOutletWithoutAnInflow) {
    Site s(Small(), std::make_shared<FnSource>(River(0, 100))); // starts inside the window and leaves it
    s.update(100, 100);
    EXPECT_EQ(s.sourceRateMm3s(), 0);
    EXPECT_TRUE(s.loaded(s.originX(), 110));
    for (int t = 0; t < 400; ++t) s.tick();
    EXPECT_EQ(s.ledger().leftEdges, 0);
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#6865) The river of River(x0, 512) with the generated sea where it ends, its surface the river's: it leaves the window by
// no edge, and has its discharge all the same. One that ends short of the sea has none. From an edge, and from a head.
std::function<Column(int, int)> SeaRiver(int x0, int x1, int seaBelow) {
    return [=](int i, int j) {
        if (i < seaBelow) return Ground(3000000, 1500000);
        Column c = River(x0, x1)(i, j);
        c.head = c.flow != Flow::None && i == x1 - 1 && j == 100;
        return c;
    };
}
TEST(S0Sites, ARiverEndingInTheSeaInsideTheWindowIsFed) {
    const int64_t q = s0sites::InflowMm3s(6000, 500000, 5000);
    Config c = Small();
    c.seaUm = 4500000;
    struct Case { int x0, x1, sea; int64_t rate; };
    for (const Case& k : { Case{ 100, 512, 100, q }, Case{ 100, 512, 80, 0 }, Case{ 100, 110, 100, q }, Case{ 100, 110, 80, 0 } }) {
        SCOPED_TRACE(std::to_string(k.x1) + " " + std::to_string(k.sea));
        Site s(c, std::make_shared<FnSource>(SeaRiver(k.x0, k.x1, k.sea)));
        s.update(100, 100);
        ASSERT_EQ(s.originX(), 64);
        EXPECT_EQ(s.sourceRateMm3s(), k.rate);
        for (int t = 0; t < 400; ++t) s.tick();
        EXPECT_EQ(s.ledger().sourced > 0, k.rate > 0);
        EXPECT_EQ(s.massErrorUm(), 0);
    }
}

// (#6916) The same mouth with the first window settled: the sea goes live at its level (the mean of its columns, and two
// of them off the mouth) and takes little more than the river brings. Without a sink in the settle it stood 0.22 m high and
// 181 m^3 sank in the first 960 ticks. The same bytes on any worker count.
TEST(S0Sites, AMouthWindowSettlesWithASeaSink) {
    Config c = Small();
    c.seaUm = 4500000;
    c.settleMaxTicks = 72000;
    const auto src = std::make_shared<FnSource>(SeaRiver(100, 512, 100));
    auto open = [&](unsigned threads) {
        JobSystem js(threads);
        Site s(c, src, &js);
        while (!s.window() && !s.unsteadyBuilds()) { s.update(100, 100); std::this_thread::sleep_for(std::chrono::milliseconds(1)); }
        int64_t most = 0, sum = 0;
        for (int j = 64; j < 128; ++j)
            for (int i = 64; i < 100; ++i) {
                const int64_t over = s.waterUm(i, j) - 1500000;
                most = std::max(most, over);
                sum += over;
            }
        const int64_t mean = sum / (36 * 64), far = s.waterUm(70, 70) - 1500000, near = s.waterUm(98, 100) - 1500000;
        for (int t = 0; t < 960; ++t) s.tick();
        const int64_t sunk = s.ledger().seaSunk; // um over 1 m^2
        std::printf("s0sites mouth settle, %u workers: %d ticks; sea live over its level: mean %.3f, far %.3f, near %.3f, most %.3f m; "
                    "%.1f m^3 sunk in 960 ticks\n",
                    threads, s.lastSettleTicks(), (double)mean / 1e6, (double)far / 1e6, (double)near / 1e6, (double)most / 1e6, (double)sunk / 1e6);
        EXPECT_GT(s.lastSettleTicks(), 0);
        EXPECT_LE(mean, 50000);
        EXPECT_LE(far, 50000);
        EXPECT_LE(near, 50000);
        EXPECT_LE(sunk, 20000000);
        EXPECT_EQ(s.massErrorUm(), 0);
        return s.savedHash();
    };
    const uint64_t one = open(1);
    for (const unsigned threads : { 4u, 16u }) EXPECT_EQ(open(threads), one) << threads << " workers";
}

TEST(S0Sites, FloodGuardNoSourceWithoutAnOutflow) {
    Site s(Small(), std::make_shared<FnSource>(River(100, 512))); // enters the window and ends inside it
    s.update(100, 100);
    EXPECT_EQ(s.sourceRateMm3s(), 0);
    for (int t = 0; t < 400; ++t) s.tick();
    EXPECT_EQ(s.ledger().sourced, 0);
    EXPECT_EQ(s.ledger().leftEdges, 0);
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#6008) A river west along rows 98..103 (edge inflow Qm) and a stream south into it over columns [90, 96), rows 104 to
// `top` (exclusive), its head flagged in row `head`; below the junction the river carries both.
constexpr int64_t kStemMm3s = 2000000000, kBranchMm3s = 1000000000;
std::function<Column(int, int)> Branch(int top, int head, int64_t headMm3s = kBranchMm3s) {
    return [=](int i, int j) {
        Column c = River(0, 512)(i, j);
        if (c.flow != Flow::None) {
            c.riverMm3s = i < 96 ? kStemMm3s + kBranchMm3s : kStemMm3s;
            return c;
        }
        if (i < 90 || i >= 96 || j < 104 || j >= top) return c;
        c = River(0, 512)(0, 100);
        c.flow = Flow::South;
        c.riverMm3s = j == head && i == 92 ? headMm3s : kBranchMm3s;
        c.head = j == head && i == 92;
        return c;
    };
}
// the window's inflow by the stem (rows 98..103) and by the stream (north of it)
std::array<int64_t, 2> StemAndBranch(const Site& s) {
    std::array<int64_t, 2> q{};
    for (const Site::SourceAt& a : s.sources()) q[a.j >= 104] += a.rate;
    return q;
}

// The first window is [64, 128): the head well inside, one column inside the edge ring, with the stream's rounded end in
// that ring, in the ring, and just outside. Every time the stream comes in once and the window's total is the outflow.
TEST(S0Sites, AStreamsHeadInTheWindowIsASource) {
    const int cases[][2] = { { 121, 120 }, { 127, 126 }, { 128, 126 }, { 128, 127 }, { 140, 128 } }; // top, head
    for (const auto& [top, head] : cases) {
        SCOPED_TRACE(head);
        Site s(Small(), std::make_shared<FnSource>(Branch(top, head)));
        s.update(100, 100);
        ASSERT_EQ(s.originY(), 64);
        EXPECT_EQ(StemAndBranch(s), (std::array<int64_t, 2>{ kStemMm3s, kBranchMm3s }));
        EXPECT_EQ(s.sourceRateMm3s(), kStemMm3s + kBranchMm3s);
        for (int t = 0; t < 200; ++t) s.tick();
        EXPECT_EQ(s.massErrorUm(), 0);
    }
}

// A head that says more than the outflow leaves it (the sections off by some percent) takes what is left, no more.
TEST(S0Sites, AHeadTakesNoMoreThanTheOutflowLeaves) {
    Site s(Small(), std::make_shared<FnSource>(Branch(121, 120, kStemMm3s)));
    s.update(100, 100);
    EXPECT_EQ(StemAndBranch(s), (std::array<int64_t, 2>{ kStemMm3s, kBranchMm3s }));
}

// Edges that carry the outflow already, or more than it, leave a head nothing.
TEST(S0Sites, AHeadAddsNothingWhereTheEdgesCarryTheOutflow) {
    for (const int64_t out : { kStemMm3s, kStemMm3s - 10000000 }) { // the outflow: the edge inflow, and 10 l/s under it
        SCOPED_TRACE(out);
        Site s(Small(), std::make_shared<FnSource>([out, land = Branch(121, 120)](int i, int j) {
            Column c = land(i, j);
            if (c.flow == Flow::West && i < 96) c.riverMm3s = out;
            return c;
        }));
        s.update(100, 100);
        EXPECT_EQ(StemAndBranch(s), (std::array<int64_t, 2>{ kStemMm3s, 0 }));
        EXPECT_EQ(s.sourceRateMm3s(), kStemMm3s);
    }
}

// The same for a gain: a river that drops and rises again in the window, the east edge bringing more than the west carries out.
TEST(S0Sites, AGainAddsNothingWhereTheEdgesCarryTheOutflow) {
    for (const int64_t out : { 3000000000ll, 2000000000ll }) { // the outflow: the edge inflow, and 1 m^3/s under it
        SCOPED_TRACE(out);
        Site s(Small(), std::make_shared<FnSource>([out](int i, int j) {
            Column c = River(0, 512)(i, j);
            if (c.flow != Flow::None) c.riverMm3s = i >= 120 ? 3000000000ll : i >= 100 ? 2400000000ll : i >= 80 ? 3000000000ll : out;
            return c;
        }));
        s.update(100, 100);
        ASSERT_EQ(s.originX(), 64);
        EXPECT_EQ(s.sourceRateMm3s(), 3000000000ll);
        for (int t = 0; t < 200; ++t) s.tick();
        EXPECT_EQ(s.massErrorUm(), 0);
    }
}

TEST(S0Sites, AMoveThatBringsAHeadInDoesNotCountItTwice) {
    Site s(Small(), std::make_shared<FnSource>(Branch(140, 139)));
    s.update(100, 100);
    const std::array<int64_t, 2> before = StemAndBranch(s); // the head outside: the stream comes in over the north edge
    s.update(100, 120);
    ASSERT_EQ(s.originY(), 96);
    EXPECT_EQ(StemAndBranch(s), before);
    EXPECT_EQ(before, (std::array<int64_t, 2>{ kStemMm3s, kBranchMm3s }));
    for (int t = 0; t < 200; ++t) s.tick();
    EXPECT_EQ(s.massErrorUm(), 0);
}

TEST(S0Sites, TheOldWindowRunsWhileTheNewOneBuilds) {
    auto src = std::make_shared<FnSource>(Block);
    JobSystem js(2);
    Config c = Small();
    c.swapTicks = 40;
    Site s(c, src, &js);
    auto waitFor = [&](int x, const std::function<bool()>& done) {
        while (!done()) {
            s.update(x, 100);
            std::this_thread::yield();
        }
    };
    waitFor(110, [&] { return s.window() != nullptr; });
    const int ox = s.originX();
    src->hold = true;
    s.update(140, 100);
    ASSERT_TRUE(s.building());
    const int64_t first = s.waterUm(103, 99);
    for (int t = 0; t < 40; ++t) s.tick();
    s.update(140, 100);
    EXPECT_EQ(s.originX(), ox);
    EXPECT_EQ(s.window()->tickNo(), 40);
    const int64_t late = s.waterUm(103, 99);
    EXPECT_LT(late, first);
    src->hold = false;
    waitFor(140, [&] { return s.moves() == 1; });
    EXPECT_EQ(s.waterUm(103, 99), late); // the water at the swap, not at the request
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#5854) The chunks of a window are sampled on several threads: the window is the same as one thread's.
TEST(S0Sites, SamplingIsTheSameForAnyThreadCount) {
    struct Threaded : FnSource { // notes who asked; with `meet`, each of the first `meet` calls waits for the others
        using FnSource::FnSource;
        int meet = 1;
        mutable std::mutex mx;
        mutable std::condition_variable cv;
        mutable std::set<std::thread::id> ids;
        void chunkRock(int cx, int cy, Column* out, std::vector<s0sites::ExtraRock>& more) const override {
            {
                std::unique_lock<std::mutex> lock(mx);
                ids.insert(std::this_thread::get_id());
                cv.notify_all();
                cv.wait_for(lock, std::chrono::seconds(10), [this] { return (int)ids.size() >= meet; });
            }
            chunk(cx, cy, out);
            more = { { (cy * 7 + cx) % 64 * s0sites::kChunk + (cx * 13 + cy) % 64, 12, 14 } }; // one further roof a chunk
        }
    };
    constexpr int64_t kM = 1000000;
    auto land = [kM](int i, int j) {
        const int h = (i * 31 + j * 17) % 29;
        Column c = Ground(3 * kM + h * kM / 8, h < 9 ? (int32_t)(kM / 2) : 0);
        if (h == 11) { c.roofK0 = 9; c.roofK1 = 10; }
        return c;
    };
    Config c = Small();
    c.window = 128;
    auto build = [&](int threads) {
        c.sampleThreads = threads;
        auto src = std::make_shared<Threaded>(land);
        src->meet = threads;
        JobSystem js(4);
        Site s(c, src, &js);
        for (int n = 0; n < 3000 && !s.window(); ++n) {
            s.update(256, 256);
            std::this_thread::sleep_for(std::chrono::milliseconds(10));
        }
        std::vector<int64_t> got;
        if (!s.window()) return got;
        EXPECT_EQ((int)src->ids.size(), threads);
        for (int j = 0; j < c.window; ++j)
            for (int i = 0; i < c.window; ++i) {
                const int ri = s.originX() + i, rj = s.originY() + j;
                got.push_back(s.groundUm(ri, rj));
                got.push_back(s.waterUm(ri, rj));
                got.push_back(s.window()->bedUm(i, j));
                for (int k = 0; k < c.layers; ++k) got.push_back(s.window()->terrain().solid(i, j, k));
            }
        got.push_back((int64_t)s.savedHash());
        return got;
    };
    const std::vector<int64_t> one = build(1);
    ASSERT_FALSE(one.empty());
    for (const int threads : { 2, 4 }) EXPECT_EQ(build(threads), one) << threads;
}

// Fast travel: the player leaves a window before its build is in. The old water answers (covers false), the stale build is
// dropped, never shown.
TEST(S0Sites, FastTravelDropsTheStaleWindow) {
    auto src = std::make_shared<FnSource>(Basin);
    JobSystem js(2);
    Site s(Small(), src, &js);
    while (!s.covers(100, 100)) { s.update(100, 100); std::this_thread::yield(); }
    const int ox = s.originX();
    src->hold = true;
    s.update(200, 100);
    EXPECT_FALSE(s.covers(200, 100));
    s.update(400, 100);
    src->hold = false;
    while (!s.covers(400, 100)) {
        s.update(400, 100);
        EXPECT_TRUE(s.originX() == ox || s.covers(400, 100)); // the window for 200 never appears
        std::this_thread::yield();
    }
    EXPECT_EQ(s.staleBuilds(), 1);
    EXPECT_EQ(s.moves(), 1);
    EXPECT_EQ(s.massErrorUm(), 0);
}

TEST(S0Sites, TakeAndPourOutsideTheWindowGoThroughTheStore) {
    Site s(Small(), std::make_shared<FnSource>(Basin));
    s.update(100, 100);
    Walk(s, 100, 300, 100);
    EXPECT_EQ(s.takeUm(400, 400, 5), -1); // never visited
    EXPECT_EQ(s.takeUm(100, 100, 500000), 500000);
    EXPECT_EQ(s.takeUm(101, 100, 9000000), 2000000); // no more than it holds
    EXPECT_EQ(s.pourUm(102, 100, 300000), 300000);
    EXPECT_EQ(s.massErrorUm(), 0);
    Walk(s, 300, 100, 100, 0);
    EXPECT_EQ(s.waterUm(100, 100), 1500000);
    EXPECT_EQ(s.waterUm(101, 100), 0);
    EXPECT_EQ(s.waterUm(102, 100), 2300000);
    EXPECT_EQ(s.massErrorUm(), 0);
}

TEST(S0Sites, OfflineOnly) {
    Site s(Small(), std::make_shared<FnSource>(Basin));
    const NetRole was = gNetRole;
    gNetRole = NetRole::Host;
    s.update(100, 100);
    EXPECT_EQ(s.window(), nullptr);
    gNetRole = was;
}

// a river leaving west, and a second one coming in by the same side whose next column in is not marked as river
TEST(S0Sites, NoSourceInAWallColumn) {
    Site s(Small(), std::make_shared<FnSource>([](int i, int j) {
        Column c = River(0, 512)(i, j);
        if (i == 64 && j >= 80 && j < 86) {
            c = River(0, 512)(64, 98);
            c.flow = Flow::East;
        }
        return c;
    }));
    s.update(100, 100);
    ASSERT_EQ(s.originX(), 64);
    EXPECT_GT(s.sourceRateMm3s(), 0);
    for (int t = 0; t < 200; ++t) s.tick();
    Walk(s, 100, 200, 100);
    EXPECT_GT(s.moves(), 0);
    EXPECT_EQ(s.massErrorUm(), 0);
}

TEST(S0Sites, ADroppedBuildJobIsBuiltAgain) {
    auto src = std::make_shared<FnSource>(Basin);
    JobSystem js(1);
    std::atomic<bool> release{ false };
    js.submit(0.0f, [&] { while (!release.load()) std::this_thread::yield(); }, true); // the only worker is busy
    Site s(Small(), src, &js);
    s.update(100, 100);
    EXPECT_TRUE(js.foregroundIdle()) << "the world does not wait for the build";
    js.clearQueued(); // as a world unload does
    release = true;
    for (int n = 0; n < 2000 && !s.window(); ++n) {
        s.update(100, 100);
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }
    EXPECT_NE(s.window(), nullptr);
}

TEST(S0Sites, ColumnsAndPlayersOutsideTheRegion) {
    Site s(Small(), std::make_shared<FnSource>(Basin));
    s.update(-5, 100);
    EXPECT_EQ(s.window(), nullptr);
    s.update(20, 20);
    Walk(s, 20, 200, 20);
    EXPECT_EQ(s.waterUm(-1, 0), -1);
    EXPECT_EQ(s.takeUm(-1, 0, 5), -1);
    EXPECT_EQ(s.pourUm(0, 512, 5), -1);
}

TEST(S0Sites, APourStopsAtWhatAColumnCanLoad) {
    Site s(Small(), std::make_shared<FnSource>(Basin));
    s.update(100, 100);
    Walk(s, 100, 300, 100);
    EXPECT_EQ(s.pourUm(100, 100, 3000000000ll), INT32_MAX - 2000000ll);
    EXPECT_EQ(s.waterUm(100, 100), INT32_MAX);
    EXPECT_EQ(s.massErrorUm(), 0);
}

// drops that keep coming must not hold a finished window back for ever
TEST(S0Sites, ARunOfDropsDoesNotStopTheMove) {
    Site s(Small(), std::make_shared<FnSource>(Basin));
    s.update(100, 100);
    for (int t = 0; t < 40 && s.moves() == 0; ++t) {
        s.update(120, 100);
        s.receiveDrop(100, 100, 100, 100, 1000);
        s.tick();
    }
    EXPECT_EQ(s.moves(), 1);
    EXPECT_EQ(s.massErrorUm(), 0);
}

// A river 6 columns wide along rows 98..103, 5 mm/m, flowing west over a step of 6 m at column `lip` into a pool 12 columns
// long: 1.5 m^3/s, 0.26 m deep at its normal depth.
std::function<Column(int, int)> FallRiver(int lip) {
    return [lip](int i, int j) {
        auto bed = [&](int x) { return x >= lip ? 9000000ll + (x - lip) * 5000 : std::max(500000ll, 3000000ll + (x - lip) * 5000); };
        if (j < 98 || j >= 104) return Ground(bed(i) + 2000000);
        const bool pool = i >= lip - 12 && i < lip;
        Column c = Ground(pool ? bed(lip - 13) - 1000000 : bed(i), pool ? 1260000 : 260000);
        c.flow = Flow::West;
        c.widthMm = 6000;
        c.carvedUm = 2000000;
        c.slopeE6 = 5000;
        c.riverMm3s = s0sites::InflowMm3s(6000, 260000, 5000);
        return c;
    };
}

// m^3/s westward through region column i
double FlowWest(const Site& s, int i) {
    double q = 0;
    const swe::Hybrid& w = *s.window();
    for (int j = 98; j < 104; ++j) {
        const int x = i - s.originX(), y = j - s.originY(), b = w.boxAt(x, y);
        if (b < 0) { q -= (double)(w.g.qxE9(x, y) + w.g.qxE9(x + 1, y)) * 0.5e-9; continue; }
        for (int k = 0; k < w.cells(b)->nz(); ++k) q -= (double)w.cells(b)->momentum(x - w.boxX(b), y - w.boxY(b), k, 0) * 1e-15;
    }
    return q;
}

// FallRiver with x and y swapped: it flows south along columns 98..103
std::function<Column(int, int)> FallRiverSouth(int lip) {
    return [f = FallRiver(lip)](int i, int j) {
        Column c = f(j, i);
        if (c.flow == Flow::West) c.flow = Flow::South;
        return c;
    };
}

// (#4176) With Config::pinSwap the swap is at the build's tick plus Config::swapTicks: a build done early is held, one that
// is late stops the window there. What the old window did meanwhile (takes, pours, a drop, edits) is in the new one, mass exact.
TEST(S0Sites, APinnedSwapIsAtItsTick) {
    constexpr int64_t kM = 1000000;
    Config c = Small();
    c.swapTicks = 40;
    c.pinSwap = true;
    const auto src = std::make_shared<FnSource>(Block);
    Site s(c, src); // no job system: built in the request, held for the tick
    s.update(110, 100);
    ASSERT_NE(s.window(), nullptr) << "the first window has nothing to run beside";
    for (int t = 0; t < 10; ++t) s.tick();
    s.update(140, 100);
    ASSERT_TRUE(s.building());
    EXPECT_GT(s.takeUm(103, 99, 100000), 0);
    EXPECT_EQ(s.pourUm(120, 100, 300000), 300000);
    EXPECT_EQ(s.setColumns(swe::RockOf::Ground, { { 126, 110, { { 0, kM } } } }).changed, 1);
    EXPECT_GE(s.receiveDrop(100, 100, 101, 101, 1000), 0);
    for (int t = 0; t < 39; ++t) { s.tick(); s.update(140, 100); }
    EXPECT_EQ(s.moves(), 0);
    const int64_t had = s.waterUm(103, 99);
    s.tick();
    EXPECT_TRUE(s.overdue());
    const int64_t after = s.waterUm(103, 99);
    s.tick(); // none while overdue
    EXPECT_EQ(s.window()->tickNo(), 50);
    s.update(140, 100);
    EXPECT_EQ(s.moves(), 1);
    EXPECT_EQ(s.window()->tickNo(), 50);
    EXPECT_EQ(s.waterUm(103, 99), after) << "the water at the swap (a tick before it: " << had << ")";
    EXPECT_EQ(s.window()->bedUm(126 - s.originX(), 110 - s.originY()), kM);
    EXPECT_EQ(s.massErrorUm(), 0);
    EXPECT_EQ(s.worstMoveErrorUm(), 0);

    JobSystem js(2); // a late build
    Site late(c, src, &js);
    while (!late.window()) { late.update(110, 100); std::this_thread::yield(); }
    src->hold = true;
    late.update(140, 100);
    for (int t = 0; t < 60; ++t) { late.update(140, 100); late.tick(); }
    EXPECT_EQ(late.window()->tickNo(), 40);
    EXPECT_EQ(late.moves(), 0);
    EXPECT_EQ(late.receiveDrop(100, 100, 101, 101, 1000), -1); // none from the swap tick on
    late.tick();
    EXPECT_EQ(late.window()->tickNo(), 40);
    src->hold = false;
    while (late.moves() == 0) { late.update(140, 100); std::this_thread::yield(); }
    EXPECT_EQ(late.window()->tickNo(), 40);
    EXPECT_EQ(late.massErrorUm(), 0);
}

// (#5655) A late build does not stop the water: the window runs on past the swap tick, takes drops and edits, and the new one
// takes its water as it is when the build is in.
TEST(S0Sites, ALateBuildDoesNotStopTheWater) {
    constexpr int64_t kM = 1000000;
    Config c = Small();
    c.swapTicks = 40;
    const auto src = std::make_shared<FnSource>(Block);
    JobSystem js(2);
    Site s(c, src, &js);
    while (!s.window()) { s.update(110, 100); std::this_thread::yield(); }
    const int ox = s.originX();
    src->hold = true;
    s.update(130, 100); // the move is asked for; the window still covers the player
    ASSERT_TRUE(s.building());
    ASSERT_TRUE(s.covers(130, 100));
    for (int t = 0; t < 100; ++t) { s.update(130, 100); s.tick(); }
    EXPECT_FALSE(s.overdue());
    EXPECT_EQ(s.window()->tickNo(), 100);
    EXPECT_EQ(s.moves(), 0);
    EXPECT_GT(s.takeUm(103, 99, 100000), 0);
    EXPECT_EQ(s.pourUm(120, 100, 300000), 300000);
    EXPECT_EQ(s.setColumns(swe::RockOf::Ground, { { 126, 110, { { 0, kM } } } }).changed, 1);
    const int64_t apply = s.receiveDrop(100, 100, 101, 101, 1000);
    ASSERT_GT(apply, 100) << "taken: the build is not in";
    while (s.window()->tickNo() <= apply) s.tick();
    const int64_t had = s.waterUm(103, 99), tick = s.window()->tickNo();
    src->hold = false;
    while (s.moves() == 0) { s.update(130, 100); std::this_thread::yield(); }
    EXPECT_NE(s.originX(), ox);
    EXPECT_EQ(s.window()->tickNo(), tick);
    EXPECT_EQ(s.waterUm(103, 99), had) << "the water at the swap, not at the swap tick";
    EXPECT_EQ(s.window()->bedUm(126 - s.originX(), 110 - s.originY()), kM);
    EXPECT_EQ(s.massErrorUm(), 0);
    EXPECT_EQ(s.worstMoveErrorUm(), 0);
}

// (#5655) A late build's window holds only while the player is past its edge; not for a build the player has left too.
TEST(S0Sites, ALateBuildHoldsOnlyAtTheEdge) {
    Config c = Small();
    c.swapTicks = 40;
    const auto src = std::make_shared<FnSource>(Block);
    JobSystem js(2);
    Site s(c, src, &js);
    while (!s.window()) { s.update(110, 100); std::this_thread::yield(); }
    src->hold = true;
    s.update(130, 100);
    ASSERT_TRUE(s.building());
    ASSERT_FALSE(s.covers(140, 100)) << "past the old window's edge, inside the new one";
    for (int t = 0; t < 100; ++t) { s.update(140, 100); s.tick(); }
    EXPECT_TRUE(s.overdue());
    EXPECT_EQ(s.window()->tickNo(), 40) << "the edge does not count before the swap tick";
    s.update(130, 100); // back inside
    s.tick();
    EXPECT_EQ(s.window()->tickNo(), 41);
    s.update(400, 100); // a ship: both windows left behind
    EXPECT_FALSE(s.overdue());
    s.tick();
    EXPECT_EQ(s.window()->tickNo(), 42);
    src->hold = false;
    while (s.staleBuilds() == 0) { s.update(400, 100); std::this_thread::yield(); }
    EXPECT_EQ(s.moves(), 0);
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#4176) The surface at the swap on a flowing river, walking upstream: the columns both windows hold, and the step over the
// seam to the strip that came in (settled from the window as it was a second before), against the step beside it, then for
// 5 s after the swap. A quiet river shows no step, at the swap or after, also flowing east (mirrored), also on a walk up into
// a strip the site has seen. A wave made beside the seam during the build (a 2 m^3 pour; a dam of 36 m^3 opened) has not
// reached the strip yet: its step is printed, not gated. The 1 cm gate for the pour: gate replaced by the Planner after the
// control run (board 8806). The same pour in a 256 column window with no seam misses it too (7.2 cm peak, 2.2 cm at 3 s;
// caveat: the control has a 3D box near the column, the moved window has none). The pour keeps a runaway guard: 5 s after
// the swap its step is under the step at the swap, and mass is exact.
TEST(S0Sites, ASwapOnAMovingRiverShowsNoStep) {
    Config c = Small();
    c.window = 128;
    c.moveAt = 32;
    c.settleMaxTicks = 48000;
    c.swapTicks = 40;
    c.pinSwap = true;
    enum Wave { Quiet, East, Revisit, Pour, Dam };
    for (const Wave wave : { Quiet, East, Revisit, Pour, Dam }) {
        const char* name = wave == Quiet ? "quiet" : wave == East ? "quiet, flowing east" : wave == Revisit ? "quiet, up again" : wave == Pour ? "pour" : "dam";
        const bool east = wave == East, quiet = wave == Quiet || east || wave == Revisit;
        auto river = [east, f = FallRiver(280)](int i, int j) {
            Column col = f(east ? 511 - i : i, j);
            if (east && col.flow == Flow::West) col.flow = Flow::East;
            return col;
        };
        Site s(c, std::make_shared<FnSource>(river));
        s.update(east ? 279 : 232, 100);
        ASSERT_NE(s.window(), nullptr);
        for (int t = 0; t < 400; ++t) s.tick();
        auto dam = [&](int64_t overBedUm) { // columns 296 and 297 across the channel, that much over its bed
            std::vector<swe::ColumnRock> cols;
            for (int i = 296; i < 298; ++i)
                for (int j = 98; j < 104; ++j) cols.push_back({ i, j, { { 0, 9000000 + (i - 280) * 5000 + overBedUm } } });
            s.setColumns(swe::RockOf::Ground, cols);
        };
        if (wave == Dam) {
            dam(1500000);
            for (int i = 298; i < 304; ++i)
                for (int j = 98; j < 104; ++j) ASSERT_EQ(s.pourUm(i, j, 1000000), 1000000);
            for (int t = 0; t < 200; ++t) s.tick();
        }
        if (wave == Revisit) // up and back: the walk up below takes a strip the site has, so no steady flow is settled for it
            for (const int to : { 296, 232 }) {
                s.update(to, 100);
                for (int t = 0; t < 40; ++t) s.tick();
                s.update(to, 100);
                for (int t = 0; t < 400; ++t) s.tick();
            }
        const int moved = s.moves();
        ASSERT_EQ(moved, wave == Revisit ? 2 : 0);
        const int px = east ? 215 : 296;
        const int seam = east ? s.originX() : s.originX() + 128; // the old window's edge toward the strip
        const int x0 = east ? seam : s.originX() + 64;           // x0 .. x0 + 63: in both windows
        s.update(px, 100);
        ASSERT_TRUE(s.building());
        if (wave == Pour) ASSERT_EQ(s.pourUm(300, 100, 2000000), 2000000);
        if (wave == Dam) dam(0);
        for (int t = 0; t < 40; ++t) s.tick();
        ASSERT_TRUE(s.overdue());
        auto surf = [&](int i, int j) { return (s.window()->bedUm(i - s.originX(), j - s.originY()) + s.window()->columnWaterUm(i - s.originX(), j - s.originY()) + s.countedUm(i, j)) * 1e-6; };
        auto stepNow = [&] { // the seam's step against the mean of the steps 1 to 4 columns either side
            double step = 0;
            for (int j = 98; j < 104; ++j) {
                double beside = 0;
                for (int d = 1; d <= 4; ++d) beside += (surf(seam - d, j) - surf(seam - d - 1, j) + surf(seam + d, j) - surf(seam + d - 1, j)) / 8;
                step = std::max(step, std::abs(surf(seam, j) - surf(seam - 1, j) - beside));
            }
            return step;
        };
        std::vector<double> before;
        for (int i = x0; i < x0 + 64; ++i)
            for (int j = 98; j < 104; ++j) before.push_back(surf(i, j));
        s.update(px, 100);
        ASSERT_EQ(s.moves(), moved + 1);
        double overlap = 0;
        size_t k = 0;
        for (int i = x0; i < x0 + 64; ++i)
            for (int j = 98; j < 104; ++j) overlap = std::max(overlap, std::abs(surf(i, j) - before[k++]));
        const double first = stepNow();
        std::printf("s0sites swap on a river, %s: surface jump in the overlap %.4f m, step at the seam %.4f m over the river's own\n", name, overlap, first);
        EXPECT_EQ(overlap, 0);
        double most = first, last = first;
        int lastOver = first < 0.01 ? -1 : 0, boxed = 0; // ticks after the swap
        for (int t = 1; t <= 200; ++t) { // 5 s
            s.tick();
            s.update(px, 100);
            const double step = last = stepNow();
            most = std::max(most, step);
            if (step >= 0.01) lastOver = t;
            bool box = false;
            for (int i = seam - 4; i < seam + 4; ++i)
                for (int j = 98; j < 104; ++j) box = box || s.window()->boxAt(i - s.originX(), j - s.originY()) >= 0;
            boxed += box;
            if (t % 4 == 0) std::printf("s0sites seam step, %s, %.1f s after the swap: %.4f m%s\n", name, t * 0.025, step, box ? ", 3D box" : "");
        }
        std::printf("s0sites seam step, %s: most %.4f m, last tick at 1 cm or more %d, ticks with a 3D box at the seam %d\n", name, most, lastOver, boxed);
        if (quiet) EXPECT_LT(most, 0.01);
        std::printf("s0sites seam step, %s: %.4f m at the swap, %.4f m 5 s after it\n", name, first, last);
        if (wave == Pour) EXPECT_LT(last, first) << "runaway: not under the step at the swap 5 s later";
        if (wave != Dam) EXPECT_EQ(boxed, 0);
        EXPECT_EQ(s.moves(), moved + 1);
        EXPECT_EQ(s.massErrorUm(), 0);
    }
}

// (#4176) The nearest the player comes to the seam at a swap, from the game's Config: a move starts moveAt from the centre,
// window / 2 - moveAt from the old window's edge, and the player walks on for swapTicks. A late build takes more off.
TEST(S0Sites, TheSeamAtASwapIsFarFromThePlayer) {
    const Config c;
    const double atStart = c.window / 2 - c.moveAt, s = c.swapTicks * 0.025;
    for (const double speed : { 6.0, 12.0 }) { // m/s: a walk, a run
        std::printf("s0sites seam distance at a swap, %.0f m/s: %.0f m (under 20 m only if the build takes %.1f s)\n", speed,
                    atStart - speed * s, (atStart - 20.0) / speed);
        EXPECT_GE(atStart - speed * s, 20.0);
    }
}

// (#4176) A window left behind is dropped at a tick the drops set, not the job: the next build starts at the same tick.
TEST(S0Sites, AStaleBuildWaitsForADropPastItsTick) {
    Config c = Small();
    c.swapTicks = 40;
    Site s(c, std::make_shared<FnSource>(Block)); // no job system: every build is done at once
    s.update(110, 100);
    s.update(140, 100);
    ASSERT_TRUE(s.building());
    for (int t = 0; t < 39; ++t) s.tick();
    const int64_t apply = s.receiveDrop(100, 100, 101, 101, 1000);
    ASSERT_GT(apply, 40);
    while (s.window()->tickNo() <= apply) {
        s.update(300, 100);
        EXPECT_EQ(s.staleBuilds(), 0) << s.window()->tickNo();
        s.tick();
    }
    s.update(300, 100);
    EXPECT_EQ(s.staleBuilds(), 1);
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#4176) A fall two tiles from the outlet: its 3D box may not reach the window's edge, where its side is a wall. (It did,
// and the outflow stopped.)
TEST(S0Sites, ABoxDoesNotShutTheOutlet) {
    for (const bool south : { false, true }) {
        SCOPED_TRACE(south ? "south" : "west");
        Config c = Small();
        Site s(c, std::make_shared<FnSource>(south ? FallRiverSouth(84) : FallRiver(84)));
        s.update(100, 100);
        ASSERT_EQ(s.originX(), 64);
        ASSERT_EQ(s.originY(), 64);
        bool boxed = false;
        for (int t = 0; t < 4800; ++t) {
            s.tick();
            const swe::Hybrid& w = *s.window();
            boxed |= w.hasBox();
            for (int b = 0; b < w.boxCount(); ++b) ASSERT_GE(south ? w.boxY(b) : w.boxX(b), 16) << "tick " << t;
        }
        EXPECT_TRUE(boxed);
        const int64_t in = s.ledger().sourced, out = s.ledger().leftEdges;
        for (int t = 0; t < 1200; ++t) s.tick();
        const double qi = (double)(s.ledger().sourced - in) / 30e6, qo = (double)(s.ledger().leftEdges - out) / 30e6;
        std::printf("s0sites outlet %s of a fall: in %.3f, out %.3f m^3/s\n", south ? "south" : "west", qi, qo);
        EXPECT_NEAR(qo, qi, 0.05 * qi);
        EXPECT_EQ(s.massErrorUm(), 0);
        EXPECT_EQ(s.window()->worstLedgerUm(), 0);
    }
}

// The outlet passes the inflow at the river's own depth, though the channel there is deeper or shallower than upstream.
TEST(S0Sites, InflowAndOutflowAgreeAtOpen) {
    for (const int depthOut : { 300000, 500000, 900000 }) {
        Site s(Small(), std::make_shared<FnSource>([depthOut](int i, int j) {
            Column c = River(0, 512)(i, j);
            if (c.flow != Flow::None && i < 70) c.depthUm = depthOut;
            return c;
        }));
        s.update(100, 100);
        s.tick();
        const double in = (double)s.ledger().sourced, out = (double)s.ledger().leftEdges;
        EXPECT_GT(in, 0);
        EXPECT_NEAR(out, in, 0.02 * in) << "depth at the outlet " << depthOut;
    }
}

double MeanDepthM(const Site& s, int i);

// the largest and mean difference in the river's depth, window a against window b, margin columns inside both
std::pair<double, double> OffM(const Site& a, const Site& b, int W, int margin) {
    double worst = 0, sum = 0;
    int n = 0;
    const int x0 = std::max(a.originX(), b.originX()) + margin, x1 = std::min(a.originX(), b.originX()) + W - margin;
    for (int i = x0; i < x1; ++i, ++n) {
        const double d = std::abs(MeanDepthM(a, i) - MeanDepthM(b, i));
        worst = std::max(worst, d);
        sum += d;
    }
    return { worst, sum / std::max(1, n) };
}

// (#4176) Steps of 0.7 m, one every 12 columns, are no falls: the river runs over them on the 2D grid. With the kinematic
// triggers on, the same river gets a 3D box.
TEST(S0Sites, AStepUnderAFallOpensNoBox) {
    auto steps = [f = FallRiver(0)](int i, int j) {
        Column col = f(i, j);
        const bool river = col.flow != Flow::None;
        col.bedUm = 2000000 + std::clamp(i / 12 - 5, 0, 8) * 700000 + (river ? 0 : 3000000);
        if (river) col.depthUm = 1000000;
        return col;
    };
    for (const bool plain : { true, false }) {
        SCOPED_TRACE(plain ? "plain channels in 2D" : "kinematic triggers on");
        Config c = Small();
        EXPECT_TRUE(c.tier.plainIn2D);
        c.tier.plainIn2D = plain;
        Site s(c, std::make_shared<FnSource>(steps));
        s.update(100, 100);
        bool boxed = false;
        for (int t = 0; t < 2400; ++t) {
            s.tick();
            boxed |= s.window()->hasBox();
        }
        EXPECT_EQ(boxed, !plain);
        EXPECT_GT(s.ledger().leftEdges, 0);
        EXPECT_EQ(s.massErrorUm(), 0);
        EXPECT_EQ(s.window()->worstLedgerUm(), 0);
    }
}

// (#4176, board 8487) A pit dug in a flowing plain channel opens a box; the river upstream of the box stands within 10 cm of
// the same river without the dig, all the while, and no water is lost when the box opens and closes.
TEST(S0Sites, ADigInAChannelHoldsNoWaterUp) {
    Config c = Small();
    c.window = 128;
    c.settleMaxTicks = 48000;
    auto river = [](int i, int j) { // 12 m wide, 5 mm/m, flowing west: 13.8 m^3/s at 0.65 m
        const int64_t bed = 3000000 + i * 5000;
        if (j < 96 || j >= 108) return Ground(bed + 3000000);
        Column col = Ground(bed, 650000);
        col.flow = Flow::West;
        col.widthMm = 12000;
        col.carvedUm = 2000000;
        col.slopeE6 = 5000;
        col.riverMm3s = s0sites::InflowMm3s(12000, 650000, 5000);
        return col;
    };
    const auto src = std::make_shared<FnSource>(river);
    Site dug(c, src), same(c, src);
    dug.update(128, 100);
    same.update(128, 100);
    ASSERT_NE(dug.window(), nullptr);
    ASSERT_NE(same.window(), nullptr);
    ASSERT_FALSE(dug.window()->hasBox());
    std::vector<swe::ColumnRock> pit;
    for (int j = 100; j < 104; ++j)
        for (int i = 118; i < 122; ++i) pit.push_back({ i, j, { { 0, 2500000 } } });
    dug.setColumns(swe::RockOf::Ground, pit);
    int opened = -1, closed = -1;
    double worst = 0, last = 0;
    for (int t = 0; t < 14400; ++t) {
        dug.tick();
        same.tick();
        ASSERT_EQ(dug.massErrorUm(), 0) << "tick " << t;
        const swe::Hybrid& w = *dug.window();
        if (w.hasBox() && opened < 0) opened = t;
        if (!w.hasBox() && opened >= 0 && closed < 0) closed = t;
        if (t % 40) continue;
        for (int i = 144; i < 176; ++i) { // upstream of the box, over a tile from the source
            if (w.boxAt(i - dug.originX(), 100 - dug.originY()) >= 0) continue;
            last = MeanDepthM(dug, i) - MeanDepthM(same, i);
            worst = std::max(worst, std::abs(last));
        }
    }
    std::printf("s0sites dig in a channel: box opened at tick %d, closed at %d; upstream off by at most %.3f m, %+.3f m after 6 min\n",
                opened, closed, worst, last);
    EXPECT_GE(opened, 0);
    EXPECT_LT(worst, 0.10);
    EXPECT_EQ(dug.window()->worstLedgerUm(), 0);
}

// A window opens settled: from its first tick the river stays as it is. Started twice as deep as the flow keeps it.
TEST(S0Sites, AWindowOpensSettled) {
    Config c = Small();
    c.window = 128;
    c.settleMaxTicks = 48000;
    auto deep = [f = FallRiver(256)](int i, int j) {
        Column col = f(i, j);
        if (col.flow != Flow::None && col.depthUm < 1000000) col.depthUm = i % 32 < 16 ? 400000 : 200000;
        return col;
    };
    JobSystem js(4);
    Site s(c, std::make_shared<FnSource>(deep), &js);
    while (!s.window()) { s.update(240, 100); std::this_thread::sleep_for(std::chrono::milliseconds(1)); }
    EXPECT_GT(s.lastSettleTicks(), 0);
    EXPECT_EQ(s.massErrorUm(), 0);
    auto mean = [&] {
        double d = 0;
        for (int i = s.originX(); i < s.originX() + 128; ++i) d += MeanDepthM(s, i) / 128;
        return d;
    };
    const double open = mean();
    double worst = 0;
    for (int t = 1; t <= 4800; ++t) {
        s.tick();
        if (t % 40 == 0) worst = std::max(worst, std::abs(mean() / open - 1));
    }
    std::printf("s0sites settled in %d ticks (%.0f ms): mean depth %.3f m, off by at most %.2f%% in 2 min\n", s.lastSettleTicks(),
                s.lastBuildMs(), open, worst * 100);
    EXPECT_LT(worst, 0.05);
    EXPECT_EQ(s.massErrorUm(), 0);
}

// The same water wherever a window opens: two of them, half a window apart, on one river.
TEST(S0Sites, WindowsHalfAWindowApartAgree) {
    Config c = Small();
    c.window = 128;
    c.settleMaxTicks = 48000;
    const auto src = std::make_shared<FnSource>(FallRiver(280));
    Site a(c, src), b(c, src);
    a.update(232, 100);
    b.update(296, 100);
    ASSERT_NE(a.window(), nullptr);
    ASSERT_NE(b.window(), nullptr);
    ASSERT_EQ(b.originX() - a.originX(), 64);
    EXPECT_NEAR((double)a.sourceRateMm3s(), (double)b.sourceRateMm3s(), 0.02 * (double)a.sourceRateMm3s());
    const auto all = OffM(a, b, 128, 0), in = OffM(a, b, 128, 16); // 16: the edge's own tile, always 2D, with the source or outlet
    std::printf("s0sites two windows: depth off by at most %.3f m, mean %.3f m in the overlap; %.3f, %.3f a tile in from the edges\n",
                all.first, all.second, in.first, in.second);
    EXPECT_LT(in.first, 0.05);
    EXPECT_LT(all.second, 0.05);
}

// (#4176, board 8487) A settled window that moves: at the swap nothing in both windows changes, only the strip that came in was
// settled (far quicker than a window), and the river stands where a window opened there has it.
TEST(S0Sites, AMovedWindowSettlesOnlyItsStrip) {
    Config c = Small();
    c.window = 128;
    c.moveAt = 32;
    c.settleMaxTicks = 48000;
    const auto src = std::make_shared<FnSource>(FallRiver(280));
    Site s(c, src), fresh(c, src);
    fresh.update(296, 100);
    ASSERT_NE(fresh.window(), nullptr);
    s.update(232, 100);
    ASSERT_NE(s.window(), nullptr);
    const int whole = s.lastSettleTicks();
    for (int t = 0; t < 400; ++t) s.tick();
    std::vector<int64_t> before;
    const int x0 = 296 - 64 + 8, x1 = s.originX() + 128; // what both windows hold
    for (int i = x0; i < x1; ++i)
        for (int j = 98; j < 104; ++j) before.push_back(s.waterUm(i, j));
    s.update(296, 100);
    ASSERT_EQ(s.moves(), 1);
    ASSERT_EQ(s.originX(), fresh.originX());
    size_t k = 0;
    for (int i = x0; i < x1; ++i)
        for (int j = 98; j < 104; ++j) ASSERT_EQ(s.waterUm(i, j), before[k++]) << i << ", " << j;
    EXPECT_GT(s.lastSettleTicks(), 0);
    EXPECT_LT(s.lastSettleTicks(), whole / 2);
    EXPECT_EQ(s.massErrorUm(), 0);
    const auto open = OffM(s, fresh, 128, 16);
    double depth = 0;
    for (int i = x0; i < x0 + 128; ++i) depth += MeanDepthM(s, i) / 128;
    double worst = 0;
    for (int t = 1; t <= 4800; ++t) {
        s.tick();
        if (t % 400) continue;
        double now = 0;
        for (int i = x0; i < x0 + 128; ++i) now += MeanDepthM(s, i) / 128;
        worst = std::max(worst, std::abs(now / depth - 1));
    }
    const auto later = OffM(s, fresh, 128, 16);
    std::printf("s0sites moved window: strip settled in %d ticks (the first window %d); off a fresh one by at most %.3f m, mean %.3f m at the swap, "
                "%.3f, %.3f m 2 min later; its mean depth off by at most %.2f%%\n", s.lastSettleTicks(), whole, open.first, open.second, later.first, later.second, worst * 100);
    EXPECT_LT(open.second, 0.05);
    EXPECT_LT(later.second, 0.05);
    EXPECT_LT(worst, 0.05);
    EXPECT_EQ(s.massErrorUm(), 0);
    EXPECT_EQ(s.window()->worstLedgerUm(), 0);
}

// A dig and a wall made while the window settles: in it when it opens, no water lost.
TEST(S0Sites, AnEditWhileTheWindowSettlesIsNotLost) {
    constexpr int64_t kM = 1000000;
    Config c = Small();
    c.settleMaxTicks = 48000;
    JobSystem js(2);
    Site s(c, std::make_shared<FnSource>(River(0, 512)), &js);
    s.update(100, 100);
    ASSERT_TRUE(s.building());
    int x = -1, y = -1; // a river column
    for (int j = 80; j < 120 && x < 0; ++j)
        if (River(0, 512)(100, j).flow != Flow::None) { x = 100; y = j + 2; }
    ASSERT_GE(x, 0);
    s.setColumns(swe::RockOf::Ground, { { x, y, { { 0, kM / 2 } } }, { x + 5, y, { { 0, 12 * kM } } } });
    while (s.building()) { s.update(100, 100); std::this_thread::yield(); }
    ASSERT_NE(s.window(), nullptr);
    EXPECT_GT(s.lastSettleTicks(), 0);
    const int i = x - s.originX(), j = y - s.originY();
    EXPECT_EQ(s.window()->bedUm(i + 5, j), 12 * kM);
    EXPECT_LE(s.window()->bedUm(i, j), kM);
    EXPECT_EQ(s.massErrorUm(), 0);
    for (int t = 0; t < 400; ++t) s.tick();
    EXPECT_EQ(s.massErrorUm(), 0);
    EXPECT_EQ(s.window()->worstLedgerUm(), 0);
}

// (#5854) The first window's tick budget: live late, the same bytes on any worker count, mass exact while it settles on; a
// budget that is not reached changes nothing.
TEST(S0Sites, AFirstWindowOutOfTickBudgetGoesLiveTheSameOnAnyThreadCount) {
    Config c = Small();
    c.window = 128;
    c.settleMaxTicks = 48000;
    const auto src = std::make_shared<FnSource>(FallRiver(256));
    auto open = [&](int budget2D, int budget3D, unsigned threads, int ticks) {
        Config k = c;
        k.budget2D = budget2D;
        k.budget3D = budget3D;
        JobSystem js(threads);
        Site s(k, src, &js);
        while (!s.window() && !s.unsteadyBuilds()) { s.update(240, 100); std::this_thread::sleep_for(std::chrono::milliseconds(1)); }
        EXPECT_NE(s.window(), nullptr);
        for (int t = 0; t < ticks; ++t) s.tick();
        EXPECT_EQ(s.massErrorUm(), 0);
        return std::pair<uint64_t, int>{ s.savedHash(), s.lastSettleTicks() };
    };
    const auto one = open(1200, 1200, 1, 200);
    EXPECT_LE(one.second, 2400);
    for (const unsigned threads : { 4u, 8u }) EXPECT_EQ(open(1200, 1200, threads, 200), one) << threads << " workers";
    const auto off = open(0, 0, 4, 0);
    EXPECT_GT(off.second, one.second) << "the small budget cut the settling short";
    EXPECT_EQ(open(48000, 48000, 4, 0), off) << "a budget not reached changes nothing";
}

// (#6648) A river that calms in 2D (no box asked for, so it settles on in 2D) goes live not late, mass exact: the
// run-in gate, which only fires when the 2D budget runs out without calm, must not fire for it (it would report
// late with exactly kSettleRunIn 3D ticks).
TEST(S0Sites, ACalm2DWindowGoesLiveNotLate) {
    Config c = Small();
    c.window = 128;
    c.settleMaxTicks = 48000;
    c.budget2D = 24000; // room to calm in 2D before the run-in gate can fire
    c.budget3D = 4800;
    Site s(c, std::make_shared<FnSource>(River(0, 512)));
    s.update(100, 100);
    ASSERT_NE(s.window(), nullptr);
    EXPECT_FALSE(s.lastLate()) << "settleTicks " << s.lastSettleTicks() << ", ticks3D " << s.lastTicks3D();
    EXPECT_NE(s.lastTicks3D(), s0sites::kSettleRunIn) << "the run-in must not fire for a window that calms in 2D";
    for (int t = 0; t < 40; ++t) s.tick();
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#5854) A teleport onto stored water settles the columns never visited as a strip, and that run has the 2D budget too.
TEST(S0Sites, ATeleportOntoStoredWaterGoesLiveLateAtTheBudget) {
    Config c = Small();
    c.window = 128;
    c.settleMaxTicks = 48000;
    c.budget2D = c.budget3D = 400; // one block: too short to see that anything is steady
    Site s(c, std::make_shared<FnSource>(FallRiver(280)));
    s.update(240, 100); // [176, 304)
    ASSERT_NE(s.window(), nullptr);
    s.update(80, 100); // [16, 144)
    ASSERT_EQ(s.originX(), 16);
    s.update(330, 100); // [272, 400): no column of the live window, [272, 304) stored, the rest never visited
    ASSERT_EQ(s.originX(), 272);
    EXPECT_EQ(s.lastSettleTicks(), 400);
    EXPECT_EQ(s.unsteadyBuilds(), 0);
    for (int t = 0; t < 200; ++t) s.tick();
    EXPECT_EQ(s.massErrorUm(), 0);
}

// A river that is not steady in time never goes live (unless a first window's tick budget ran out, above): no window,
// nothing generated, and not tried again on the spot while nothing it is built from changes.
TEST(S0Sites, AWindowThatDoesNotSettleIsRefused) {
    Config c = Small();
    c.settleMaxTicks = 1200; // too short to see that it is steady
    Site s(c, std::make_shared<FnSource>(River(0, 512)));
    s.update(100, 100);
    EXPECT_EQ(s.window(), nullptr);
    EXPECT_FALSE(s.covers(100, 100));
    EXPECT_EQ(s.unsteadyBuilds(), 1);
    EXPECT_EQ(s.totalUm(), 0);
    s.update(101, 100);
    EXPECT_EQ(s.unsteadyBuilds(), 1);
    s.update(130, 100);
    EXPECT_EQ(s.unsteadyBuilds(), 2);
}

// (#6102) Rock changed inside a refused window: it is built again where the player stands. Rock outside it is nothing to it.
TEST(S0Sites, ARefusedWindowIsBuiltAgainWhenItsGroundChanges) {
    Config c = Small();
    c.settleMaxTicks = 1200;
    Site s(c, std::make_shared<FnSource>(River(0, 512)));
    s.update(100, 100);
    ASSERT_EQ(s.unsteadyBuilds(), 1);
    s.setColumns(swe::RockOf::Ground, { { 400, 400, { { 0, 1000000 } } } });
    s.update(100, 100);
    EXPECT_EQ(s.unsteadyBuilds(), 1);
    s.setColumns(swe::RockOf::Ground, { { 100, 110, { { 0, 1000000 } } } });
    s.update(100, 100);
    EXPECT_EQ(s.unsteadyBuilds(), 2);
    s.update(100, 100);
    EXPECT_EQ(s.unsteadyBuilds(), 2);
}

// (#6102) So is one the player comes back to after another window has gone live.
TEST(S0Sites, ARefusedWindowIsBuiltAgainAfterAnotherWentLive) {
    Config c = Small();
    c.settleMaxTicks = 1200;
    Site s(c, std::make_shared<FnSource>(River(160, 512))); // none in the first window
    s.update(100, 100);
    ASSERT_NE(s.window(), nullptr);
    s.update(200, 100);
    ASSERT_EQ(s.unsteadyBuilds(), 1);
    s.update(120, 100);
    ASSERT_EQ(s.moves(), 1);
    s.update(200, 100);
    EXPECT_EQ(s.unsteadyBuilds(), 2);
}

double MeanDepthM(const Site& s, int i) {
    double d = 0;
    for (int j = 98; j < 104; ++j) d += (double)s.waterUm(i, j) * 1e-6 / 6;
    return d;
}

// The window moves 10 times, 32 m up and down the river, 6.5 s apart; the fall stays in it. Against a site that never moves,
// tick by tick: the flow over the lip and the depth 14 m above it. The window before the first move is the same in both.
TEST(S0Sites, ARiverWithAFallFlowsOnThroughTenMoves) {
    constexpr int kLip = 256;
    Config c = Small();
    c.window = 128;
    c.moveAt = 32;
    const auto src = std::make_shared<FnSource>(FallRiver(kLip));
    uint64_t hash[3];
    for (int run = 0; run < 3; ++run) {
        JobSystem js(run == 0 ? 1 : run == 1 ? 4 : 8);
        Site s(c, src, &js), stay(c, src);
        auto place = [&](Site& w, int x) { // until the build is in: the swap is at the same tick on any thread count
            do { w.update(x, 100); std::this_thread::yield(); } while (w.building());
        };
        place(s, 240);
        for (int t = 0; t < 1200; ++t) s.tick();
        if (run == 0) {
            place(stay, 240);
            for (int t = 0; t < 1200; ++t) stay.tick();
            ASSERT_EQ(s.window()->stateHash(), stay.window()->stateHash());
        }
        ASSERT_GT(s.window()->boxCount(), 0);
        double worstQ = 0, worstD = 0, minQ = 1e9, maxQ = 0, swap = 0;
        for (int move = 1; move <= (run == 0 ? 10 : 4); ++move) { // the hashes are compared after the fourth
            const double before = FlowWest(s, kLip), depth = MeanDepthM(s, kLip + 14);
            const int64_t air = s.waterUm(kLip - 1, 100);
            place(s, move % 2 ? 272 : 240);
            ASSERT_EQ(s.moves(), move);
            EXPECT_EQ(FlowWest(s, kLip), before);          // at the swap nothing in both windows changes
            EXPECT_EQ(MeanDepthM(s, kLip + 14), depth);
            EXPECT_EQ(s.waterUm(kLip - 1, 100), air);
            EXPECT_EQ(s.massErrorUm(), 0);
            swap = std::max(swap, s.lastSwapMs());
            double moveQ = 0, moveD = 0;
            for (int t = 0; t < 260; ++t) {
                s.tick();
                if (run > 0) continue;
                stay.tick();
                const double q = FlowWest(s, kLip), q0 = FlowWest(stay, kLip);
                const double d = MeanDepthM(s, kLip + 14), d0 = MeanDepthM(stay, kLip + 14);
                moveQ = std::max(moveQ, std::abs(q / q0 - 1));
                moveD = std::max(moveD, std::abs(d / d0 - 1));
                minQ = std::min(minQ, q);
                maxQ = std::max(maxQ, q);
            }
            if (run == 0) std::printf("move %d: flow over the lip off by at most %.2f%%, depth above it %.2f%%\n", move, moveQ * 100, moveD * 100);
            if (move == 4) hash[run] = s.window()->stateHash();
            worstQ = std::max(worstQ, moveQ);
            worstD = std::max(worstD, moveD);
        }
        if (run == 0) {
            std::printf("10 moves: flow over the lip %.3f..%.3f m^3/s, worst %.2f%% off, depth worst %.2f%% off, swap %.1f ms\n",
                        minQ, maxQ, worstQ * 100, worstD * 100, swap);
            EXPECT_GT(minQ, 1.0);
            EXPECT_LT(worstQ, 0.05);
            EXPECT_LT(worstD, 0.05);
        }
        EXPECT_EQ(s.worstMoveErrorUm(), 0);
        EXPECT_EQ(s.massErrorUm(), 0);
        EXPECT_EQ(s.window()->worstLedgerUm(), 0);
    }
    EXPECT_EQ(hash[0], hash[1]);
    EXPECT_EQ(hash[0], hash[2]);
}

// (#4176) The depth cap. A lake 24 x 24 m (the scene of #5804), its bed at 1 m, `deepM` m deep, in ground 4 m over it.
constexpr int kLake0 = 20, kLake1 = 44, kLakeCols = (kLake1 - kLake0) * (kLake1 - kLake0);
constexpr int64_t kM = 1000000;

bool InLake(int i, int j) { return i >= kLake0 && i < kLake1 && j >= kLake0 && j < kLake1; }

std::function<Column(int, int)> DeepLake(int deepM) {
    return [deepM](int i, int j) { return InLake(i, j) ? Ground(kM, (int32_t)(deepM * kM)) : Ground((deepM + 5) * kM); };
}

Config Tall(int deepM) {
    Config c = Small();
    c.layers = deepM + 16;
    return c;
}

// no column of the window holds more than the cap, and every um is accounted for
void ExpectCapped(const Site& s, const Config& c) {
    const swe::Hybrid& w = *s.window();
    for (int j = 0; j < c.window; ++j)
        for (int i = 0; i < c.window; ++i) ASSERT_LE(w.columnWaterUm(i, j), c.capUm) << i << ", " << j;
    ASSERT_EQ(s.massErrorUm(), 0);
    ASSERT_EQ(w.worstLedgerUm(), 0);
}

void RunCapped(Site& s, const Config& c, int px, int py, int ticks) {
    for (int t = 0; t < ticks; ++t) {
        s.update(px, py);
        s.tick();
        ASSERT_NO_FATAL_FAILURE(ExpectCapped(s, c)) << "tick " << t;
    }
}

// the lake's lowest and highest column total
std::pair<int64_t, int64_t> LakeSpan(const Site& s) {
    int64_t lo = INT64_MAX, hi = 0;
    for (int j = kLake0; j < kLake1; ++j)
        for (int i = kLake0; i < kLake1; ++i) {
            lo = std::min(lo, s.waterUm(i, j));
            hi = std::max(hi, s.waterUm(i, j));
        }
    return { lo, hi };
}

// no empty top over a counted depth: where water is counted, the window holds at least a metre under the slack
void ExpectNoHollow(const Site& s) {
    for (int j = 0; j < 64; ++j)
        for (int i = 0; i < 64; ++i) {
            const int x = s.originX() + i, y = s.originY() + j;
            if (s.countedUm(x, y) > 0) ASSERT_GE(s.window()->columnWaterUm(i, j), 15 * kM) << x << ", " << y;
        }
}

TEST(S0Sites, TheFloorRule) {
    const int64_t cap = 30 * kM, top = 900 * kM;
    auto floor = [&](int64_t total, int64_t prev) { return s0sites::SimFloorUm(kM, top, total, prev, cap); };
    EXPECT_EQ(floor(0, -1), kM);
    EXPECT_EQ(floor(20 * kM, -1), kM);
    EXPECT_EQ(floor(100 * kM, -1), 75 * kM);                   // 26 m over it
    EXPECT_EQ(floor(100 * kM - 1, -1), 75 * kM);               // a whole metre, never less than 25 m over it
    EXPECT_EQ(floor(100 * kM, 75 * kM), 75 * kM);
    EXPECT_EQ(floor(104 * kM, 75 * kM), 75 * kM);              // 30 m over it: still within the cap
    EXPECT_EQ(floor(104 * kM + 1, 75 * kM), 80 * kM);
    EXPECT_EQ(floor(90 * kM, 75 * kM), 75 * kM);               // 16 m over it: kept
    EXPECT_EQ(floor(90 * kM - 1, 75 * kM), 65 * kM);
    EXPECT_EQ(floor(5 * kM, 75 * kM), kM);
    EXPECT_EQ(s0sites::SimFloorUm(kM, 2 * kM, 100 * kM, 2 * kM, cap), 2 * kM); // under a roof: stays
}

// (#6427) Ground at 5 m and, over columns [20, 40) x [20, 40), ground at bedUm with depthUm of generated water: outside the box
void ExpectNoWaterOutsideTheBox(int64_t bedUm, int32_t depthUm) {
    Config c = Small();
    c.layers = 64;
    auto in = [](int i, int j) { return i >= 20 && i < 40 && j >= 20 && j < 40; };
    Site s(c, std::make_shared<FnSource>([=](int i, int j) { return in(i, j) ? Ground(bedUm, depthUm) : Ground(5 * kM); }));
    s.update(32, 32);
    EXPECT_EQ(s.totalUm(), 0);
    EXPECT_FALSE(s.loaded(30, 30));
    EXPECT_LE(s.pourUm(30, 30, kM), 0);
    EXPECT_EQ(s.pourUm(19, 30, 2 * kM), 2 * kM); // beside it: nothing of this goes in
    for (int t = 0; t < 400; ++t) s.tick();
    for (int j = 20; j < 40; ++j)
        for (int i = 20; i < 40; ++i) ASSERT_LE(s.waterUm(i, j), 0) << i << ", " << j;
    EXPECT_EQ(s.totalUm() + s.ledger().evaporated, 2 * kM);
    EXPECT_EQ(s.massErrorUm(), 0);
}
TEST(S0Sites, AColumnWhollyUnderTheFloorHasNoWater) {
    ExpectNoWaterOutsideTheBox(-400 * kM, 800000);
    ExpectNoWaterOutsideTheBox(-400 * kM, 0);
}
TEST(S0Sites, AColumnOverTheTopHasNoWater) {
    ExpectNoWaterOutsideTheBox(64 * kM, 0); // as s0terrain clamps ground over the top
}

TEST(S0Sites, BedBelowTheFloorCountsAsCounted) {
    Config c = Small();
    c.layers = 64;
    Site s(c, std::make_shared<FnSource>([](int, int) { return Ground(-10 * kM, (int32_t)(40 * kM)); }));
    s.update(32, 32);
    EXPECT_EQ(s.waterUm(32, 32), 40 * kM); // the whole depth: the 10 m under the floor is not lost
    EXPECT_EQ(s.window()->columnWaterUm(32, 32), 26 * kM); // the sim floor is 4 m over the box floor, 14 m over the true bed
    EXPECT_EQ(s.countedUm(32, 32), 14 * kM); // 4 m sim floor less the -10 m true bed
    EXPECT_EQ(s.massErrorUm(), 0);
    EXPECT_EQ(s.totalUm(), (int64_t)64 * 64 * 40 * kM);
}

// Ground dug deepM under the box floor, from generated ground at the floor. (#6427) Generated ground under the floor holds no water.
Column Dug(int64_t deepM, int32_t depthUm = 0) {
    Column c = Ground(-deepM * kM, depthUm);
    c.cutUm = (int32_t)(deepM * kM);
    c.naturalDepthUm = 0;
    return c;
}

// A dry column under the floor, in a tile with water, stands on the box floor: that is no new floor to build for
TEST(S0Sites, ADryColumnBelowTheFloorAsksForNoNewFloor) {
    Site s(Small(), std::make_shared<FnSource>([](int, int) { return Dug(10); }));
    s.update(32, 32);
    ASSERT_EQ(s.pourUm(32, 32, kM), kM);
    for (int t = 0; t < s0sites::kRefloorTicks + 5; ++t) s.tick();
    s.update(32, 32);
    EXPECT_EQ(s.rebuilds(), 0);
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#6193) Ground at the box floor around a dry 10 m pit at column (100, 100): water that arrives there goes under the floor.
Column Pit(int i, int j) { return i == 100 && j == 100 ? Dug(10) : Ground(0); }

int64_t BesidePit(const Site& s) { return s.waterUm(99, 100) + s.waterUm(101, 100) + s.waterUm(100, 99) + s.waterUm(100, 101); }

TEST(S0Sites, APourIntoADryPitFillsTheRoomUnderTheFloorFirst) {
    const Config c = Small();
    const auto src = std::make_shared<FnSource>(Pit);
    Site s(c, src);
    s.update(100, 100);
    const int x = 100 - s.originX(), y = 100 - s.originY();
    ASSERT_EQ(s.pourUm(100, 100, kM), kM);
    EXPECT_EQ(s.countedUm(100, 100), kM);
    EXPECT_EQ(s.window()->columnWaterUm(x, y), 0);
    for (int t = 0; t < s0sites::kRefloorTicks + 5; ++t) s.tick();
    EXPECT_EQ(s.waterUm(100, 100), kM);
    EXPECT_EQ(BesidePit(s), 0);
    ASSERT_EQ(s.pourUm(100, 100, 11 * kM), 11 * kM); // 9 m of room left, then the simulation
    EXPECT_EQ(s.countedUm(100, 100), 10 * kM);
    EXPECT_EQ(s.window()->columnWaterUm(x, y), 2 * kM);
    EXPECT_EQ(s.massErrorUm(), 0);

    // saved and loaded, the same water and the same split
    s.takeUm(100, 100, 7 * kM);
    ASSERT_EQ(s.countedUm(100, 100), 5 * kM);
    std::vector<uint8_t> out;
    s0save::Io io(out);
    s.saveIo(io);
    Site l(c, src);
    s0save::Io in(out.data(), out.size());
    l.saveIo(in);
    ASSERT_TRUE(in.ok());
    l.update(100, 100);
    EXPECT_EQ(l.waterUm(100, 100), 5 * kM);
    EXPECT_EQ(l.countedUm(100, 100), 5 * kM);
    EXPECT_EQ(l.totalUm(), s.totalUm());
    EXPECT_EQ(l.massErrorUm(), 0);
}

// A drop is added and fluxed inside one tick before the column is settled: a little of it leaves the pit in that tick.
TEST(S0Sites, ADropOnADryPitFillsTheRoomUnderTheFloorButForOneTicksFlux) {
    Site s(Small(), std::make_shared<FnSource>(Pit));
    s.update(100, 100);
    const int64_t apply = s.receiveDrop(100, 100, 100, 100, (int32_t)kM);
    ASSERT_GE(apply, 0);
    while (s.window()->tickNo() <= apply) s.tick();
    const int64_t held = s.countedUm(100, 100), leaked = BesidePit(s);
    printf("drop of 1 m on a dry pit: %lld um under the floor, %lld um beside it\n", (long long)held, (long long)leaked);
    EXPECT_EQ(s.window()->columnWaterUm(100 - s.originX(), 100 - s.originY()), 0);
    EXPECT_EQ(held + leaked, kM);
    EXPECT_LT(leaked, kM / 10);
    EXPECT_EQ(s.massErrorUm(), 0);
}

// The window moves off a lake whose bed is under the floor: the stored columns are not ground that rose under their water,
// so the window's edge evens with them
TEST(S0Sites, AStoredColumnBelowTheFloorIsNotBlocked) {
    Site s(Small(), std::make_shared<FnSource>([](int, int) { return Dug(10, (int32_t)(5 * kM)); }));
    s.update(32, 32);
    s.update(100, 32);
    ASSERT_EQ(s.originX(), 64);
    for (int j = 8; j < 56; ++j)
        for (int i = 64; i < 67; ++i) ASSERT_EQ(s.pourUm(i, j, 4 * kM), 4 * kM);
    for (int t = 0; t < 400; ++t) s.tick();
    int64_t outside = 0;
    for (int j = 0; j < 64; ++j) outside += s.waterUm(63, j);
    EXPECT_GT(outside, 64 * 5 * kM);
    EXPECT_EQ(s.massErrorUm(), 0);
}

// A dig under a raised floor keeps the depth: the water goes down with the ground, none is moved aside. Made before the
// window and in it.
TEST(S0Sites, ADigBelowTheFloorKeepsTheDepth) {
    Config c = Small();
    c.layers = 64;
    auto sea = [](int, int) { return Ground(-10 * kM, (int32_t)(40 * kM)); };
    Site s(c, std::make_shared<FnSource>(sea));
    s.update(32, 32);
    ASSERT_EQ(s.countedUm(30, 30), 14 * kM);
    s.setColumns(swe::RockOf::Ground, { { 30, 30, { { 0, -12 * kM } } } });
    EXPECT_EQ(s.waterUm(30, 30), 40 * kM);
    EXPECT_EQ(s.countedUm(30, 30), 16 * kM); // the floor stays at 4 m, the bed is now at -12 m
    EXPECT_EQ(s.massErrorUm(), 0);

    Site early(c, std::make_shared<FnSource>(sea));
    early.setColumns(swe::RockOf::Ground, { { 30, 30, { { 0, -12 * kM } } } });
    early.update(32, 32);
    EXPECT_EQ(early.window()->bedUm(30, 30), 2 * kM); // the floor for 40 m of water over -12 m
    EXPECT_EQ(early.waterUm(30, 30), 40 * kM);
    EXPECT_EQ(early.massErrorUm(), 0);
}

TEST(S0Sites, ACavityOpenOnlyPastTheWindowEdgeIsNotClosed) {
    auto spans = [](int i, int j) {
        if (j == 32 && i >= 28 && i <= 63) return std::vector<swe::SolidSpan>{ { 0, 4 * kM }, { 6 * kM, 10 * kM } };
        return std::vector<swe::SolidSpan>{ { 0, 10 * kM } };
    };
    auto known = [&](int i, int j, swe::RockRuns& r) { r = swe::RunsOf(spans(i, j), 16, 1000000); return true; };
    s0sites::Cavities edge([&](int i, int j, swe::RockRuns& r) {
        if (i < 0 || i >= 64 || j < 0 || j >= 64) return false; // outside the window, no edit: unknown
        return known(i, j, r);
    });
    EXPECT_FALSE(edge.at(30, 32, 0).closed) << "the cavity runs to the window edge, past which its mouth may be";
    s0sites::Cavities enclosed(known);
    EXPECT_TRUE(enclosed.at(30, 32, 0).closed) << "the same cavity with every neighbour known solid is closed";
}

// A mine dug under a wet channel that leaves rock between them leaves the water above as it was: the same depth and
// surface, no flow, mass exact. In a shallow river, under water just over the depth cap and far over it.
TEST(S0Sites, AMineUnderARoofedChannelLeavesTheWaterAbove) {
    Config c = Small();
    c.layers = 64;
    for (const int32_t depth : { 3, 30, 40 }) {
        SCOPED_TRACE(depth);
        Site s(c, std::make_shared<FnSource>([depth](int, int) { return Ground(10 * kM, (int32_t)(depth * kM)); }));
        s.update(32, 32);
        const int lx = 30 - s.originX(), ly = 30 - s.originY();
        const int64_t water = s.waterUm(30, 30), inWindow = s.window()->columnWaterUm(lx, ly), bed = s.window()->bedUm(lx, ly);
        const int64_t counted = s.countedUm(30, 30), beside = s.waterUm(29, 30);
        // under standing water the roof is ground at any depth
        const int64_t wantBed = bed;
        ASSERT_EQ(water, depth * kM);
        // rock up to 4 m, the mine from 4 to 6 m, rock again up to the river's bed at 10 m
        s.setColumns(swe::RockOf::Ground, { { 30, 30, { { 0, 4 * kM }, { 6 * kM, 10 * kM } } } });
        auto same = [&](const char* when) {
            SCOPED_TRACE(when);
            EXPECT_EQ(s.waterUm(30, 30), water);
            EXPECT_EQ(s.window()->columnWaterUm(lx, ly), inWindow);
            EXPECT_EQ(s.window()->bedUm(lx, ly), wantBed);
            EXPECT_EQ(s.countedUm(30, 30), counted);
            EXPECT_EQ(s.waterUm(29, 30), beside);
            EXPECT_EQ(s.massErrorUm(), 0);
        };
        same("after the dig");
        for (int t = 1; t <= 200; ++t) {
            s.tick();
            if (t == 1) same("after 1 tick");
        }
        same("after 200 ticks");
        // a window built again with the mine from the store: the same
        s.update(100, 32);
        ASSERT_EQ(s.originX(), 64);
        s.update(32, 32);
        same("after the window left and came back");
        if (depth < 30) continue;
        // the roof dug away: the hole is under the floor now, and takes water in
        s.setColumns(swe::RockOf::Ground, { { 30, 30, { { 0, 4 * kM } } } });
        EXPECT_EQ(s.waterUm(30, 30), water);
        EXPECT_EQ(s.countedUm(30, 30), counted + 6 * kM);
        EXPECT_EQ(s.massErrorUm(), 0);
    }
    // the mine dug before the first window
    Site early(c, std::make_shared<FnSource>([](int, int) { return Ground(10 * kM, (int32_t)(40 * kM)); }));
    early.setColumns(swe::RockOf::Ground, { { 30, 30, { { 0, 4 * kM }, { 6 * kM, 10 * kM } } } });
    early.update(32, 32);
    for (int t = 0; t < 200; ++t) early.tick();
    EXPECT_EQ(early.window()->bedUm(30, 30), 24 * kM);
    EXPECT_EQ(early.waterUm(30, 30), 40 * kM);
    EXPECT_EQ(early.countedUm(30, 30), 14 * kM);
    EXPECT_EQ(early.waterUm(29, 30), 40 * kM);
    EXPECT_EQ(early.massErrorUm(), 0);
}

// (#6427) 3 m over a mine: the window leaves and comes back, the roof intact
TEST(S0Sites, ThreeMetresOverAMineSurvivesLeaveAndReturn) {
    Config c = Small();
    c.layers = 64;
    Site s(c, std::make_shared<FnSource>([](int, int) { return Ground(10 * kM, (int32_t)(3 * kM)); }));
    s.update(32, 32);
    s.setColumns(swe::RockOf::Ground, { { 30, 30, { { 0, 4 * kM }, { 6 * kM, 10 * kM } } } });
    for (int t = 0; t < 200; ++t) s.tick();
    ASSERT_EQ(s.waterUm(30, 30), 3 * kM);
    s.update(100, 32);
    ASSERT_EQ(s.originX(), 64);
    s.update(32, 32);
    for (int t = 0; t < 200; ++t) s.tick();
    EXPECT_EQ(s.waterUm(30, 30), 3 * kM);
    EXPECT_EQ(s.waterUm(29, 30), 3 * kM);
    EXPECT_EQ(s.window()->bedUm(30 - s.originX(), 30 - s.originY()), 10 * kM);
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#5854) A coast, the sea's surface at 8 m: open sea west of i = 250, then a beach whose meshed ground is under it though the
// generated one is not (columns with no water of their own) up to i = 260, then land at 10 m. In it a pit of generated sea
// ringed by a sandbar, a hollow under sea level with no water of its own, and an inlet east of the beach.
Column Coast(int i, int j) {
    constexpr int64_t kM = 1000000;
    if (i >= 230 && i < 236 && j >= 250 && j < 256) return Ground(5 * kM, 3 * kM);                  // the pit
    if (i >= 229 && i < 237 && j >= 249 && j < 257) return Ground(8500000);                          // its sandbar
    if (i < 250) return Ground(5 * kM, 3 * kM);
    if (i < 259) return Ground(7400000);
    if (i < 260) { // the shallow rim, 5 cm under the sea, its bed snapped to the surface: dry, and no barrier
        Column c = Ground(8 * kM);
        c.underSea = true;
        return c;
    }
    if (i >= 270 && i < 278 && j >= 250 && j < 258) return Ground(6 * kM);                           // the hollow
    if (i < 280 && j >= 232 && j < 238) return Ground(7 * kM);                                       // the inlet
    return Ground(10 * kM);
}

TEST(S0Sites, TheSeaStartsOnTheMeshedGround) {
    constexpr int64_t kM = 1000000;
    Config c = Small();
    c.seaUm = 8 * kM;
    Site s(c, std::make_shared<FnSource>(Coast));
    s.update(256, 248);
    ASSERT_TRUE(s.window());
    const int ox = s.originX(), oy = s.originY(), W = c.window;
    ASSERT_LE(ox, 229); ASSERT_GE(ox + W, 278); ASSERT_LE(oy, 232); ASSERT_GE(oy + W, 258);
    auto wet = [&](int i, int j) {
        const Column k = Coast(i, j);
        const bool hollow = i >= 270 && i < 278 && j >= 250 && j < 258;
        return !hollow && k.bedUm < 7900000; // (#6417) the ringed pit too: generated sea starts full
    };
    auto check = [&](const char* when) {
        int64_t all = 0;
        for (int j = oy; j < oy + W; ++j)
            for (int i = ox; i < ox + W; ++i) {
                const int64_t um = s.waterUm(i, j);
                all += um;
                if (!wet(i, j)) ASSERT_LE(um, 0) << when << ": " << i << ", " << j;
                else ASSERT_NEAR((double)(swe::SnapBedUm(Coast(i, j).bedUm, kM) + um), 8.0 * kM, 20000.0) << when << ": " << i << ", " << j;
            }
        EXPECT_EQ(all, s.ledger().generated) << when;
        EXPECT_EQ(s.massErrorUm(), 0) << when;
    };
    check("at the swap");
    for (int t = 0; t < 1200; ++t) s.tick();
    check("30 s later");

    // a dam of the player's across the inlet's mouth, there before the window: it starts dry behind
    Site dam(c, std::make_shared<FnSource>(Coast));
    std::vector<swe::ColumnRock> wall;
    for (int j = 232; j < 238; ++j) wall.push_back({ 260, j, { { 0, 10 * kM } } });
    dam.setColumns(swe::RockOf::Ground, wall);
    dam.update(256, 248);
    for (int j = 232; j < 238; ++j) {
        for (int i = 261; i < 280; ++i) EXPECT_LE(dam.waterUm(i, j), 0) << i << ", " << j;
        EXPECT_GT(dam.waterUm(255, j), 0) << j;
    }
    EXPECT_GT(s.waterUm(270, 234), 0) << "the inlet without the dam";
    EXPECT_EQ(dam.massErrorUm(), 0);

    // the shoal resent as a terrain edit sends it, its bed snapped to the surface, and a part overhead: no barrier
    Site resent(c, std::make_shared<FnSource>(Coast));
    std::vector<swe::ColumnRock> shoal, beam;
    for (int j = 232; j < 238; ++j) {
        shoal.push_back({ 259, j, { { 0, 8 * kM } } });
        shoal.back().underSea = true;
        beam.push_back({ 259, j, { { 10 * kM, 11 * kM } } });
    }
    resent.setColumns(swe::RockOf::Ground, shoal);
    resent.setColumns(swe::RockOf::Parts, beam);
    resent.update(256, 248);
    for (int j = 232; j < 238; ++j) EXPECT_GT(resent.waterUm(270, j), 0) << j;
    EXPECT_EQ(resent.massErrorUm(), 0);

    // a dam of parts on the shoal closes the inlet
    Site built(c, std::make_shared<FnSource>(Coast));
    std::vector<swe::ColumnRock> parts;
    for (int j = 232; j < 238; ++j) parts.push_back({ 259, j, { { 0, 10 * kM } } });
    built.setColumns(swe::RockOf::Parts, parts);
    built.update(256, 248);
    for (int j = 232; j < 238; ++j) EXPECT_LE(built.waterUm(270, j), 0) << j;
    EXPECT_EQ(built.massErrorUm(), 0);
}

// (#6417) A sea at 8 m with no way to the rim: a basin (bed 5 m), a river coming into it from the east (bed under the sea for
// 6 m, then over it), and south-east of it a second body whose bed an edit of an earlier session lowered. Land at 10 m.
Column Enclosed(int i, int j) {
    constexpr int64_t kM = 1000000;
    if (i >= 220 && i < 240 && j >= 240 && j < 260) return Ground(5 * kM, 3 * kM);
    if (i >= 240 && i < 250 && j >= 248 && j < 252) {
        Column c = i < 246 ? Ground(7 * kM, 1500000) : Ground(8500000, 300000);
        c.flow = Flow::West;
        return c;
    }
    if (i >= 250 && i < 258 && j >= 270 && j < 278) { // as s0source marks an edited column
        Column c = Ground(4 * kM, 4 * kM);
        c.cutUm = (int32_t)kM;
        c.naturalDepthUm = (int32_t)(3 * kM);
        return c;
    }
    return Ground(10 * kM);
}

TEST(S0Sites, GeneratedSeaStartsFullAndDugGroundDry) {
    constexpr int64_t kM = 1000000;
    Config c = Small();
    c.seaUm = 8 * kM;
    Site s(c, std::make_shared<FnSource>(Enclosed));
    std::vector<swe::ColumnRock> cellar; // dug beside the basin, 4 m of ground between
    for (int j = 244; j < 248; ++j)
        for (int i = 212; i < 216; ++i) cellar.push_back({ i, j, { { 0, 6 * kM } } });
    s.setColumns(swe::RockOf::Ground, cellar);
    s.update(232, 248);
    ASSERT_TRUE(s.window());
    ASSERT_LE(s.originX(), 212);
    ASSERT_GE(s.originX() + c.window, 258);
    ASSERT_LE(s.originY(), 240);
    ASSERT_GE(s.originY() + c.window, 278);
    for (int j = 240; j < 260; ++j)
        for (int i = 220; i < 240; ++i) ASSERT_EQ(s.waterUm(i, j), 3 * kM) << "the basin: " << i << ", " << j;
    for (int j = 248; j < 252; ++j) {
        for (int i = 240; i < 246; ++i) EXPECT_EQ(s.waterUm(i, j), kM) << "the river mouth, at sea level: " << i << ", " << j;
        for (int i = 246; i < 250; ++i) EXPECT_EQ(s.waterUm(i, j), 300000) << "the river upstream, unchanged: " << i << ", " << j;
    }
    for (int j = 244; j < 248; ++j)
        for (int i = 212; i < 216; ++i) EXPECT_LE(s.waterUm(i, j), 0) << "dug: " << i << ", " << j;
    for (int j = 270; j < 278; ++j)
        for (int i = 250; i < 258; ++i) EXPECT_LE(s.waterUm(i, j), 0) << "dug before this session: " << i << ", " << j;
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#6417) The same sea takes away what is poured on it, slowly, and only what stands over its surface.
TEST(S0Sites, GeneratedSeaTakesAwayWaterOverItsSurface) {
    constexpr int64_t kM = 1000000;
    Config c = Small();
    c.seaUm = 8 * kM;
    Site s(c, std::make_shared<FnSource>(Enclosed));
    s.update(232, 248);
    ASSERT_TRUE(s.window());
    constexpr int64_t kPouredUm = 100000, kColumns = 20 * 20;
    for (int j = 240; j < 260; ++j)
        for (int i = 220; i < 240; ++i) ASSERT_EQ(s.pourUm(i, j, kPouredUm), kPouredUm);
    auto basin = [&] {
        int64_t sum = 0;
        for (int j = 240; j < 260; ++j)
            for (int i = 220; i < 240; ++i) sum += s.waterUm(i, j);
        return sum;
    };
    for (int t = 0; t < s0sites::kSeaSlices; ++t) ASSERT_TRUE(s.tick());
    EXPECT_GT(s.ledger().seaSunk, 0);
    EXPECT_GE(basin(), kColumns * (3 * kM + kPouredUm - 4 * s0sites::kSeaSinkUm)) << "rate limited";
    for (int t = 0; t < 800; ++t) ASSERT_TRUE(s.tick());
    EXPECT_LE(basin(), kColumns * (3 * kM + 2 * s0sites::kEvenUm));
    EXPECT_GE(basin(), kColumns * (3 * kM - s0sites::kEvenUm)) << "nothing under the surface is taken";
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#6433) A pumped-dry generated sea comes back from below, up to sea level.
TEST(S0Sites, EnclosedSeaIsSuppliedFromBelow) {
    constexpr int64_t kM = 1000000;
    Config c = Small();
    c.seaUm = 8 * kM;
    Site s(c, std::make_shared<FnSource>(Enclosed));
    s.update(232, 248);
    ASSERT_TRUE(s.window());
    for (int j = 240; j < 260; ++j)
        for (int i = 220; i < 240; ++i) s.takeUm(i, j, 10 * kM);
    for (int t = 0; t < s0sites::kSeaSlices; ++t) ASSERT_TRUE(s.tick());
    int64_t basin = 0;
    for (int j = 240; j < 260; ++j)
        for (int i = 220; i < 240; ++i) basin += s.waterUm(i, j);
    EXPECT_GT(s.ledger().sourced, 0);
    EXPECT_GT(basin, 0);
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#6433) A basin the player walled off, pumped dry, is not supplied from below: whether the walls were there when the
// window was built (a loaded save) or came after (the host who built them).
TEST(S0Sites, WalledBasinPumpedDryIsNotSupplied) {
    constexpr int64_t kM = 1000000;
    Config c = Small();
    c.seaUm = 8 * kM;
    std::vector<swe::ColumnRock> ring;
    for (int j = 240; j < 260; ++j) {
        ring.push_back({ 219, j, { { 0, 10 * kM } } });
        ring.push_back({ 240, j, { { 0, 10 * kM } } });
    }
    for (int i = 220; i < 240; ++i) {
        ring.push_back({ i, 239, { { 0, 10 * kM } } });
        ring.push_back({ i, 260, { { 0, 10 * kM } } });
    }
    for (const bool later : { false, true }) {
        Site s(c, std::make_shared<FnSource>(Enclosed));
        if (!later) s.setColumns(swe::RockOf::Parts, ring);
        s.update(232, 248);
        ASSERT_TRUE(s.window());
        for (int t = 0; t < s0sites::kSeaSlices; ++t) ASSERT_TRUE(s.tick());
        if (later) s.setColumns(swe::RockOf::Parts, ring);
        for (int j = 240; j < 260; ++j)
            for (int i = 220; i < 240; ++i) s.takeUm(i, j, 10 * kM);
        auto walled = [&] { // the basin and its walls: water runs off a wall into the basin, none comes from outside
            int64_t sum = 0;
            for (int j = 239; j <= 260; ++j)
                for (int i = 219; i <= 240; ++i) sum += std::max<int64_t>(0, s.waterUm(i, j));
            return sum;
        };
        const int64_t before = s.ledger().sourced, held = walled();
        for (int t = 0; t < 10 * s0sites::kSeaSlices; ++t) ASSERT_TRUE(s.tick());
        EXPECT_LE(walled(), held) << later;
        EXPECT_EQ(s.ledger().sourced, before) << later;
        EXPECT_EQ(s.massErrorUm(), 0);
    }
}

TEST(S0Sites, AShoreEditAboveSeaLevelKeepsTheSeasSupply) {
    constexpr int64_t kM = 1000000;
    Config c = Small();
    c.seaUm = 8 * kM;
    std::vector<swe::ColumnRock> dug;
    for (int j = 244; j < 248; ++j) dug.push_back({ 219, j, { { 0, 9 * kM } } });
    Site s(c, std::make_shared<FnSource>(Enclosed));
    s.setColumns(swe::RockOf::Ground, dug);
    s.setColumns(swe::RockOf::Parts, { { 219, 250, { { 0, 10 * kM } } }, { 230, 250, { { 0, 10 * kM } } } });
    s.update(232, 248);
    ASSERT_TRUE(s.window());
    for (int j = 240; j < 260; ++j)
        for (int i = 220; i < 240; ++i) s.takeUm(i, j, 10 * kM);
    for (int t = 0; t < s0sites::kSeaSlices; ++t) ASSERT_TRUE(s.tick());
    EXPECT_GT(s.ledger().sourced, 0);
    int64_t basin = 0;
    for (int j = 240; j < 260; ++j)
        for (int i = 220; i < 240; ++i) basin += s.waterUm(i, j);
    EXPECT_GT(basin, 0);
    EXPECT_EQ(s.massErrorUm(), 0);
}

TEST(S0Sites, AOneColumnPocketDoesNotStopTheSeasSupply) {
    constexpr int64_t kM = 1000000;
    Config c = Small();
    c.seaUm = 8 * kM;
    std::vector<swe::ColumnRock> wall;
    for (int j = 240; j < 260; ++j) wall.push_back({ 221, j, { { 0, 10 * kM } } });
    Site s(c, std::make_shared<FnSource>(Enclosed));
    s.setColumns(swe::RockOf::Parts, wall);
    s.update(232, 248);
    ASSERT_TRUE(s.window());
    for (int t = 0; t < s0sites::kSeaSlices; ++t) ASSERT_TRUE(s.tick());
    for (int j = 240; j < 260; ++j)
        for (int i = 220; i < 240; ++i) s.takeUm(i, j, 10 * kM);
    const int64_t before = s.ledger().sourced;
    for (int t = 0; t < 10 * s0sites::kSeaSlices; ++t) ASSERT_TRUE(s.tick());
    EXPECT_GT(s.ledger().sourced, before); // the main body (i >= 222) is supplied
    EXPECT_EQ(s.waterUm(220, 250), 0);     // the one-column pocket stays dry
    EXPECT_EQ(s.massErrorUm(), 0);
}

TEST(S0Sites, AWideWalledBasinIsNotRefilledAsTheWindowMoves) {
    constexpr int64_t kM = 1000000;
    Config c = Small();
    c.seaUm = 8 * kM;
    std::vector<swe::ColumnRock> ring;
    for (int j = 240; j < 260; ++j) {
        ring.push_back({ 99, j, { { 0, 10 * kM } } });
        ring.push_back({ 300, j, { { 0, 10 * kM } } });
    }
    for (int i = 100; i < 300; ++i) {
        ring.push_back({ i, 239, { { 0, 10 * kM } } });
        ring.push_back({ i, 260, { { 0, 10 * kM } } });
    }
    Site s(c, std::make_shared<FnSource>([](int, int) { return Ground(5 * kM, 3 * kM); }));
    s.setColumns(swe::RockOf::Parts, ring);
    s.update(120, 250);
    ASSERT_TRUE(s.window());
    for (int t = 0; t < s0sites::kSeaSlices; ++t) ASSERT_TRUE(s.tick());
    Walk(s, 120, 288, 250);
    for (int j = 240; j < 260; ++j)
        for (int i = 100; i < 300; ++i) s.takeUm(i, j, 10 * kM);
    auto basin = [&] {
        int64_t sum = 0;
        for (int j = 240; j < 260; ++j)
            for (int i = 100; i < 300; ++i) sum += std::max<int64_t>(0, s.waterUm(i, j));
        return sum;
    };
    const int64_t before = s.ledger().sourced, held = basin();
    for (int t = 0; t < 10 * s0sites::kSeaSlices; ++t) ASSERT_TRUE(s.tick());
    EXPECT_LE(basin(), held);
    EXPECT_EQ(s.ledger().sourced, before);
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#6433) A pier in an enclosed sea walls nothing off: the sea still takes away and gives back.
TEST(S0Sites, APierInAnEnclosedSeaWallsNothingOff) {
    constexpr int64_t kM = 1000000;
    Config c = Small();
    c.seaUm = 8 * kM;
    Site s(c, std::make_shared<FnSource>(Enclosed));
    s.setColumns(swe::RockOf::Parts, { { 230, 250, { { 0, 10 * kM } } } });
    s.update(232, 248);
    ASSERT_TRUE(s.window());
    ASSERT_EQ(s.pourUm(222, 242, 100000), 100000);
    ASSERT_GT(s.takeUm(236, 256, kM), 0);
    for (int t = 0; t < s0sites::kSeaSlices; ++t) ASSERT_TRUE(s.tick());
    EXPECT_GT(s.ledger().seaSunk, 0);
    EXPECT_GT(s.ledger().sourced, 0);
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#6433) A basin the player walled off: generated sea there keeps poured water over the sea level.
TEST(S0Sites, WalledBasinKeepsWaterOverSeaLevel) {
    constexpr int64_t kM = 1000000;
    Config c = Small();
    c.seaUm = 8 * kM;
    Site s(c, std::make_shared<FnSource>(Enclosed));
    std::vector<swe::ColumnRock> ring;
    for (int j = 240; j < 260; ++j) {
        ring.push_back({ 219, j, { { 0, 10 * kM } } });
        ring.push_back({ 240, j, { { 0, 10 * kM } } });
    }
    for (int i = 220; i < 240; ++i) {
        ring.push_back({ i, 239, { { 0, 10 * kM } } });
        ring.push_back({ i, 260, { { 0, 10 * kM } } });
    }
    s.setColumns(swe::RockOf::Parts, ring);
    s.update(232, 248);
    ASSERT_TRUE(s.window());
    for (int j = 240; j < 260; ++j)
        for (int i = 220; i < 240; ++i) ASSERT_EQ(s.pourUm(i, j, 100000), 100000);
    for (int t = 0; t < s0sites::kSeaSlices; ++t) ASSERT_TRUE(s.tick());
    int64_t basin = 0;
    for (int j = 240; j < 260; ++j)
        for (int i = 220; i < 240; ++i) basin += s.waterUm(i, j);
    EXPECT_EQ(s.ledger().seaSunk, 0);
    EXPECT_GT(basin, 400 * (3 * kM + 50000));
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#6417) Dug ground keeps it: a walled pit dug into the sea, poured full to over the sea level.
TEST(S0Sites, ADugPitInTheSeaKeepsPouredWater) {
    constexpr int64_t kM = 1000000;
    Config c = Small();
    c.seaUm = 8 * kM;
    Site s(c, std::make_shared<FnSource>(Enclosed));
    std::vector<swe::ColumnRock> pit; // one column 4 m down inside a wall 10 m up
    for (int j = 249; j < 252; ++j)
        for (int i = 229; i < 232; ++i) pit.push_back({ i, j, { { 0, i == 230 && j == 250 ? 4 * kM : 10 * kM } } });
    s.setColumns(swe::RockOf::Ground, pit);
    s.update(232, 248);
    ASSERT_TRUE(s.window());
    ASSERT_LE(s.waterUm(230, 250), 0);
    constexpr int64_t kPouredUm = 4200000; // 0.2 m over the sea level
    ASSERT_EQ(s.pourUm(230, 250, kPouredUm), kPouredUm);
    for (int t = 0; t < 400; ++t) ASSERT_TRUE(s.tick());
    EXPECT_EQ(s.waterUm(230, 250), kPouredUm);
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#6417) Columns with parts are left alone: a deck over the basin, above the sea, keeps what is poured on it.
TEST(S0Sites, TheSeaLeavesColumnsWithParts) {
    constexpr int64_t kM = 1000000;
    Config c = Small();
    c.seaUm = 8 * kM;
    Site s(c, std::make_shared<FnSource>(Enclosed));
    s.update(232, 248);
    ASSERT_TRUE(s.window());
    std::vector<swe::ColumnRock> deck;
    for (int j = 240; j < 260; ++j)
        for (int i = 220; i < 240; ++i) {
            swe::ColumnRock col{ i, j, { { 8500000, 9 * kM } } };
            const int64_t a = i * kM - 10000, b = (i + 1) * kM + 10000, y0 = j * kM - 10000, y1 = (j + 1) * kM + 10000;
            col.cells = std::make_shared<const std::vector<swe::Footprint>>(1, swe::Footprint{ { a, b, b, a }, { y0, y0, y1, y1 }, 8500000, 9 * kM });
            deck.push_back(col);
        }
    s.setColumns(swe::RockOf::Parts, deck);
    auto basin = [&] {
        int64_t sum = 0;
        for (int j = 240; j < 260; ++j)
            for (int i = 220; i < 240; ++i) sum += s.waterUm(i, j);
        return sum;
    };
    const int64_t before = basin();
    int64_t poured = 0;
    for (int j = 240; j < 260; ++j)
        for (int i = 220; i < 240; ++i) poured += s.pourUm(i, j, 200000);
    ASSERT_GT(poured, 0);
    for (int t = 0; t < 400; ++t) ASSERT_TRUE(s.tick());
    EXPECT_EQ(s.ledger().seaSunk, 0);
    EXPECT_GE(basin(), before + poured - poured / 20) << "a little goes up the river mouth, none to the sink";
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#6417) The basin of `Enclosed` dug deeper in this session, before the first build: generated sea on lowered ground
// with no way to the rim starts dry, not filled to the sea level.
TEST(S0Sites, GeneratedSeaDugBeforeBuildStartsDry) {
    constexpr int64_t kM = 1000000;
    Config c = Small();
    c.seaUm = 8 * kM;
    Site s(c, std::make_shared<FnSource>(Enclosed));
    std::vector<swe::ColumnRock> dug;
    for (int j = 240; j < 260; ++j)
        for (int i = 220; i < 240; ++i) dug.push_back({ i, j, { { 0, 4 * kM } } });
    s.setColumns(swe::RockOf::Ground, dug);
    s.update(232, 248);
    ASSERT_TRUE(s.window());
    ASSERT_LE(s.originX(), 220);
    ASSERT_GE(s.originX() + c.window, 240);
    ASSERT_LE(s.originY(), 240);
    ASSERT_GE(s.originY() + c.window, 260);
    for (int j = 240; j < 260; ++j)
        for (int i = 220; i < 240; ++i) EXPECT_LE(s.waterUm(i, j), 0) << "dug sea: " << i << ", " << j;
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#6417) What a window has simulated wins: a part of the sea dammed off and pumped dry is still dry on return.
TEST(S0Sites, APumpedDrySeaStaysDryOnReturn) {
    constexpr int64_t kM = 1000000;
    Config c = Small();
    c.seaUm = 8 * kM;
    Site s(c, std::make_shared<FnSource>(Enclosed));
    s.update(232, 248);
    ASSERT_TRUE(s.window());
    std::vector<swe::ColumnRock> dam;
    for (int j = 240; j < 260; ++j) dam.push_back({ 230, j, { { 0, 10 * kM } } });
    s.setColumns(swe::RockOf::Parts, dam);
    for (int j = 240; j < 260; ++j)
        for (int i = 220; i < 230; ++i) s.takeUm(i, j, 10 * kM);
    auto check = [&](const char* when) {
        for (int j = 240; j < 260; ++j) {
            for (int i = 220; i < 230; ++i) ASSERT_LE(s.waterUm(i, j), 0) << when << ": " << i << ", " << j;
            ASSERT_GT(s.waterUm(235, j), 2 * kM) << when << ": " << j;
        }
        EXPECT_EQ(s.massErrorUm(), 0) << when;
    };
    check("pumped");
    Walk(s, 232, 420, 248);
    ASSERT_FALSE(s.loaded(225, 250));
    Walk(s, 420, 232, 248);
    ASSERT_TRUE(s.loaded(225, 250));
    check("on return");
}

// A deep lake with a drop on it, 15 s in 3D, the cap and the mass checked every tick. Returns the lake's column totals
// less the mean: lowest and highest, um.
std::pair<int64_t, int64_t> DropOnADeepLake(int deepM, int64_t dropUm, int64_t capUm) {
    Config c = Tall(deepM);
    c.capUm = capUm;
    c.tier.maxCells3 = 200000; // 48 x 48 columns, 27 layers: over the default 20000, which leaves these drops in 2D
    Site s(c, std::make_shared<FnSource>(DeepLake(deepM)));
    s.update(32, 32);
    EXPECT_EQ(s.originX(), 0);
    const int64_t lake = (int64_t)kLakeCols * deepM * kM;
    EXPECT_EQ(s.totalUm(), lake);
    EXPECT_EQ(s.waterUm(30, 30), deepM * kM);
    const int64_t sim = std::min<int64_t>(deepM * kM, capUm - s0sites::kRoomUm);
    EXPECT_EQ(s.window()->columnWaterUm(30, 30), sim);
    EXPECT_EQ(s.countedUm(30, 30), deepM * kM - sim);
    RunCapped(s, c, 32, 32, 40);
    EXPECT_GE(s.receiveDrop(30, 30, 33, 33, (int32_t)dropUm), 0);
    bool boxed = false;
    for (int t = 0; t < 600 && !::testing::Test::HasFailure(); ++t) {
        RunCapped(s, c, 32, 32, 1);
        boxed |= s.window()->hasBox();
    }
    EXPECT_TRUE(boxed);
    const int64_t all = lake + 16 * dropUm;
    EXPECT_EQ(s.totalUm(), all);
    EXPECT_LE(s.rebuilds(), 640 / s0sites::kRefloorTicks);
    const auto [lo, hi] = LakeSpan(s);
    const std::pair<int64_t, int64_t> off{ lo - all / kLakeCols, hi - all / kLakeCols };
    std::printf("s0sites cap, %d m lake, %.1f m drop, cap %.0f m: columns %+.2f..%+.2f m off the mean after 15 s, %d rebuilds\n",
                deepM, dropUm * 1e-6, capUm * 1e-6, off.first * 1e-6, off.second * 1e-6, s.rebuilds());
    return off;
}

// #5804's drop (0.8 m on 4 x 4), which blows up without the cap at 300 and 791 m
TEST(S0Sites, DeepLakesWithADropStayUnderTheCap) {
    for (const int deepM : { 100, 300, 791 }) {
        SCOPED_TRACE(deepM);
        const auto [lo, hi] = DropOnADeepLake(deepM, 800000, 30 * kM);
        EXPECT_GT(lo, -2 * kM);
        EXPECT_LT(hi, 2 * kM);
    }
}

// A drop over the cap (10 m on 26 m of water): the excess is counted. The level is printed, not asserted: the last run, a 26 m
// lake with the cap out of the way, is what such a splash does by itself.
TEST(S0Sites, ADropOverTheCapIsCounted) {
    DropOnADeepLake(100, 10 * kM, 30 * kM); // the window holds the same 26 m whatever the depth
    DropOnADeepLake(26, 10 * kM, 1000 * kM);
}

// A pump takes 60 m off a 100 m lake, a metre a column at a time: the counted water comes back up.
TEST(S0Sites, ADrainedDeepLakeGivesTheCountedWaterBack) {
    const Config c = Tall(100);
    Site s(c, std::make_shared<FnSource>(DeepLake(100)));
    s.update(32, 32);
    int64_t taken = 0;
    for (int n = 0; n < 60; ++n) {
        for (int j = kLake0; j < kLake1; ++j)
            for (int i = kLake0; i < kLake1; ++i) taken += s.takeUm(i, j, kM);
        ASSERT_NO_FATAL_FAILURE(RunCapped(s, c, 32, 32, 8));
    }
    for (int t = 0; t < 200; ++t) { // and a pump in one place
        taken += s.takeUm(30, 30, kM);
        ASSERT_NO_FATAL_FAILURE(RunCapped(s, c, 32, 32, 1));
    }
    ASSERT_NO_FATAL_FAILURE(RunCapped(s, c, 32, 32, 1200));
    EXPECT_EQ(s.totalUm(), (int64_t)kLakeCols * 100 * kM - taken);
    EXPECT_GT(taken, (int64_t)kLakeCols * 60 * kM);
    const auto [lo, hi] = LakeSpan(s);
    const double mean = (double)s.totalUm() / kLakeCols * 1e-6;
    std::printf("s0sites cap, drain: took %.0f m^3, lake columns %.2f..%.2f m, mean %.2f\n", taken * 1e-6, lo * 1e-6, hi * 1e-6, mean);
    EXPECT_GT(lo * 1e-6, mean - 2);
    EXPECT_LT(hi * 1e-6, mean + 2);
    ExpectNoHollow(s);
    EXPECT_LT(s.window()->bedUm(30, 30), 30 * kM); // the floor came down from 75 m
}

// An 8 x 8 m lake 100 m deep with a cut in its side 60 m under the surface: a channel with its sill at 41 m into a dry pit.
TEST(S0Sites, ALoweredOutletLowersADeepLake) {
    const Config c = Tall(100);
    Site s(c, std::make_shared<FnSource>([](int i, int j) {
        if (i >= 20 && i < 28 && j >= 28 && j < 36) return Ground(kM, (int32_t)(100 * kM));
        if (i >= 28 && i < 32 && j >= 31 && j < 33) return Ground(41 * kM);
        if (i >= 32 && i < 56 && j >= 20 && j < 44) return Ground(31 * kM);
        return Ground(105 * kM);
    }));
    s.update(32, 32);
    ASSERT_NO_FATAL_FAILURE(RunCapped(s, c, 32, 32, 6000));
    // (#6588) the fall into the pit has boxes now, and films its spray leaves dry up, booked
    EXPECT_EQ(s.totalUm() + s.ledger().evaporated, 64ll * 100 * kM);
    EXPECT_LT(s.ledger().evaporated, kM / 10);
    EXPECT_EQ(s.massErrorUm(), 0);
    int64_t lo = INT64_MAX, hi = 0;
    for (int j = 28; j < 36; ++j)
        for (int i = 20; i < 28; ++i) {
            lo = std::min(lo, s.waterUm(i, j));
            hi = std::max(hi, s.waterUm(i, j));
        }
    std::printf("s0sites cap, outlet: lake columns %.2f..%.2f m over the bed (sill 40), %d rebuilds\n", lo * 1e-6, hi * 1e-6,
                s.rebuilds());
    EXPECT_GT(lo, 39 * kM);
    EXPECT_LT(hi, 42 * kM);
    EXPECT_GT(s.waterUm(44, 32), 2 * kM);
    ExpectNoHollow(s);
}

// (#6634) 120 m poured onto one column of flat ground: what is counted over the floor's room comes back and all of it runs off.
// The residual is not 0 (about 0.02-0.03 m at 6000 ticks): why it stays is not known; the line is 0.1 m, not 0.
// Pinned swaps (pinSwap, swapTicks 40) so a swap lands at the same tick on every thread count; ticks are counted by
// window()->tickNo(), since a pinned site does not tick while a build is overdue. The state hash at tick 1000 (after
// at least one swap) must be the same on 1, 4 and 16 threads and for two 1-thread runs; the full 6000 ticks, where
// counted reaches 0, run on 4 threads only.
TEST(S0Sites, ATallPourOnOneColumnRunsOff) {
    Config c = Small();
    c.layers = 64;
    c.pinSwap = true;
    c.swapTicks = 40;
    auto advance = [&](Site& s, int64_t target) {
        while (s.window()->tickNo() < target) {
            s.update(32, 32);
            if (!s.tick()) std::this_thread::yield(); // overdue build: no tick, wait, do not count
            else EXPECT_NO_FATAL_FAILURE(ExpectCapped(s, c));
        }
    };
    auto start = [&](unsigned threads, Site& s) {
        do { s.update(32, 32); std::this_thread::yield(); } while (s.building());
        EXPECT_EQ(s.pourUm(30, 30, 120 * kM), 120 * kM);
    };
    JobSystem js4(4);
    Site s4(c, std::make_shared<FnSource>([](int, int) { return Ground(40 * kM); }), &js4);
    start(4, s4);
    advance(s4, 1000);
    const uint64_t hash1000 = s4.savedHash();
    std::printf("s0sites stuck, pour (4 threads, tick 1000): swaps %d, hash %llu\n", s4.moves() + s4.rebuilds(), (unsigned long long)hash1000);
    EXPECT_GE(s4.moves() + s4.rebuilds(), 1);
    advance(s4, 6000);
    std::printf("s0sites stuck, pour (4 threads, tick 6000): %.3f m left (counted %.3f)\n", s4.waterUm(30, 30) * 1e-6,
                s4.countedUm(30, 30) * 1e-6);
    EXPECT_EQ(s4.totalUm() + s4.ledger().evaporated, 120 * kM);
    EXPECT_EQ(s4.countedUm(30, 30), 0);
    EXPECT_LT(s4.waterUm(30, 30), kM / 10);
    auto hashAt1000 = [&](unsigned threads) {
        JobSystem js(threads);
        Site s(c, std::make_shared<FnSource>([](int, int) { return Ground(40 * kM); }), &js);
        start(threads, s);
        advance(s, 1000);
        std::printf("s0sites stuck, pour (%u threads, tick 1000): swaps %d, hash %llu\n", threads, s.moves() + s.rebuilds(),
                    (unsigned long long)s.savedHash());
        EXPECT_GE(s.moves() + s.rebuilds(), 1);
        return s.savedHash();
    };
    EXPECT_EQ(hashAt1000(1), hash1000);
    EXPECT_EQ(hashAt1000(1), hash1000);
    EXPECT_EQ(hashAt1000(16), hash1000);
}

// Drops, a move with the lake rippling, a pour, and a take while the lake is out of the window.
TEST(S0Sites, TheCapHoldsAcrossMovesAndPours) {
    const Config c = Tall(100);
    Site s(c, std::make_shared<FnSource>(DeepLake(100)));
    s.update(32, 32);
    const int64_t lake = (int64_t)kLakeCols * 100 * kM;
    ASSERT_GE(s.receiveDrop(30, 30, 33, 33, 2 * kM), 0);
    ASSERT_NO_FATAL_FAILURE(RunCapped(s, c, 32, 32, 60));
    const int64_t counted = s.countedUm(30, 30), water = s.waterUm(30, 30);
    s.update(48, 32); // the lake stays in the window: carried
    ASSERT_EQ(s.moves(), 1);
    EXPECT_EQ(s.countedUm(30, 30), counted);
    EXPECT_EQ(s.waterUm(30, 30), water);
    ASSERT_NO_FATAL_FAILURE(RunCapped(s, c, 48, 32, 200));
    EXPECT_EQ(s.pourUm(50, 50, 50 * kM), 50 * kM); // dry ground: 50 m in one column
    EXPECT_EQ(s.waterUm(50, 50), 50 * kM);
    ASSERT_NO_FATAL_FAILURE(ExpectCapped(s, c));
    ASSERT_NO_FATAL_FAILURE(RunCapped(s, c, 48, 32, 200));
    EXPECT_EQ(s.totalUm(), lake + 16 * 2 * kM + 50 * kM);
    Walk(s, 48, 300, 32);
    ASSERT_FALSE(s.loaded(30, 30));
    int64_t taken = 0;
    for (int j = kLake0; j < kLake1; ++j)
        for (int i = kLake0; i < kLake1; ++i) taken += s.takeUm(i, j, 70 * kM);
    EXPECT_EQ(taken, kLakeCols * 70 * kM);
    Walk(s, 300, 32, 32, 0);
    ASSERT_TRUE(s.loaded(30, 30));
    ASSERT_NO_FATAL_FAILURE(ExpectCapped(s, c));
    EXPECT_GT(s.window()->columnWaterUm(30 - s.originX(), 30 - s.originY()), 20 * kM); // full, not a hollow over a floor
    ASSERT_NO_FATAL_FAILURE(RunCapped(s, c, 32, 32, 100));
    EXPECT_EQ(s.totalUm(), lake + 16 * 2 * kM + 50 * kM - taken);
    EXPECT_EQ(s.worstMoveErrorUm(), 0);
}

// A dry tunnel 2 m high from the foot of a 100 m lake's side, 74 m under the floor the window puts there: its mouth is
// refused, until the lake is drained and the floor is down at the mouth.
TEST(S0Sites, ATunnelUnderTheFloorIsRefused) {
    const Config c = Tall(100);
    Site s(c, std::make_shared<FnSource>([](int i, int j) {
        Column col = DeepLake(100)(i, j);
        if (i >= kLake1 && i < 56 && j >= 31 && j < 33) {
            col = Ground(kM);
            col.roofK0 = 3;
            col.roofK1 = 105;
        }
        return col;
    }));
    s.update(32, 32);
    ASSERT_NO_FATAL_FAILURE(RunCapped(s, c, 32, 32, 600));
    auto tunnel = [&] {
        int64_t um = 0;
        for (int j = 31; j < 33; ++j)
            for (int i = kLake1; i < 56; ++i) um += std::max<int64_t>(0, s.waterUm(i, j));
        return um;
    };
    EXPECT_FALSE(s.loaded(kLake1, 31));
    EXPECT_EQ(tunnel(), 0);
    EXPECT_EQ(s.totalUm(), (int64_t)kLakeCols * 100 * kM);
    EXPECT_EQ(s.waterUm(kLake1 - 1, 31), 100 * kM);
    int64_t taken = 0;
    for (int n = 0; n < 80; ++n) {
        for (int j = kLake0; j < kLake1; ++j)
            for (int i = kLake0; i < kLake1; ++i) taken += s.takeUm(i, j, kM);
        ASSERT_NO_FATAL_FAILURE(RunCapped(s, c, 32, 32, 8));
    }
    ASSERT_NO_FATAL_FAILURE(RunCapped(s, c, 32, 32, 600));
    EXPECT_TRUE(s.loaded(kLake1, 31));
    EXPECT_GT(tunnel(), 0);
    std::printf("s0sites cap, tunnel: %.1f m in its 24 columns once the lake is down to %.2f m\n", tunnel() * 1e-6,
                s.waterUm(30, 30) * 1e-6);
    EXPECT_EQ(s.totalUm(), (int64_t)kLakeCols * 100 * kM - taken);
}

// (#5863) The same tunnel dug at run time: refused beside the raised floor, and a cut open to the sky in its place lets the lake out.
TEST(S0Sites, ATunnelDugUnderTheFloorIsRefused) {
    const Config c = Tall(60);
    Site s(c, std::make_shared<FnSource>(DeepLake(60)));
    s.update(32, 32);
    const int64_t lake = s.totalUm();
    std::vector<swe::ColumnRock> tunnel, cut;
    for (int j = 31; j < 33; ++j)
        for (int i = kLake1; i < 56; ++i) {
            tunnel.push_back({ i, j, { { 0, kM }, { 3 * kM, 65 * kM } } });
            cut.push_back({ i, j, { { 0, 40 * kM } } });
        }
    s.setColumns(swe::RockOf::Ground, tunnel);
    ASSERT_NO_FATAL_FAILURE(RunCapped(s, c, 32, 32, 200));
    EXPECT_FALSE(s.loaded(kLake1, 31));
    EXPECT_LE(s.waterUm(kLake1 + 1, 31), 0);
    EXPECT_EQ(s.waterUm(kLake1 - 1, 31), 60 * kM);
    s.setColumns(swe::RockOf::Ground, cut);
    ASSERT_NO_FATAL_FAILURE(RunCapped(s, c, 32, 32, 1200));
    EXPECT_TRUE(s.loaded(kLake1, 31));
    EXPECT_GT(s.waterUm(50, 31), 10 * kM);
    EXPECT_LT(s.rebuilds(), 60);
    EXPECT_EQ(s.totalUm() + s.ledger().evaporated, lake);
    EXPECT_EQ(s.worstMoveErrorUm(), 0);
}

// Prints the cost of a move of the default 256 x 256 window: the build (job), the swap and the worst S0 frame (update and
// one tick, the caller's thread). Asserts no time (test builds are -O1: not a performance result).
TEST(S0Sites, FullWindowMoveTimesArePrinted) {
    Config c;
    c.layers = 32;
    c.settleMaxTicks = 0; // the time without it
    JobSystem js(4);
    Site s(c, std::make_shared<FnSource>(FallRiver(2060)), &js); // the third move cuts the fall's box
    auto frame = [&](int x) { // returns the ms of update + tick
        const auto t0 = std::chrono::steady_clock::now();
        s.update(x, 100);
        s.tick();
        const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        std::this_thread::sleep_for(std::chrono::milliseconds(16));
        return ms;
    };
    double first = 0;
    while (!s.window()) first = std::max(first, frame(2000));
    const double firstBuild = s.lastBuildMs();
    double steady = 0, moving = 0, swap = 0, build = 0;
    for (int t = 0; t < 400; ++t) steady = std::max(steady, frame(2000));
    for (int move = 1; move <= 3; ++move) {
        for (int n = 0; s.moves() < move && n < 3000; ++n) moving = std::max(moving, frame(2000 + 64 * move));
        ASSERT_EQ(s.moves(), move);
        swap = std::max(swap, s.lastSwapMs());
        build = std::max(build, s.lastBuildMs());
    }
    EXPECT_EQ(s.worstMoveErrorUm(), 0);
    // one tick, then a stand-in for the drawing snapshot (s0snapshot is not on this branch): every column's bed, water and
    // velocity, 40 times
    double tick = 0, read = 0;
    int64_t sum = 0;
    for (int t = 0; t < 40; ++t) {
        auto t0 = std::chrono::steady_clock::now();
        s.tick();
        const auto t1 = std::chrono::steady_clock::now();
        const swe::Hybrid& w = *s.window();
        for (int j = 0; j < c.window; ++j)
            for (int i = 0; i < c.window; ++i) sum += w.bedUm(i, j) + w.columnWaterUm(i, j) + w.g.velXMmS(i, j) + w.g.velYMmS(i, j);
        tick += std::chrono::duration<double, std::milli>(t1 - t0).count();
        read += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t1).count();
    }
    EXPECT_NE(sum, 0);
    std::printf("s0sites 256x256x32: mean tick %.2f ms, mean column read %.2f ms\n", tick / 40, read / 40);
    std::printf("s0sites 256x256x32: first window build %.1f ms; 3 moves, worst: build (job) %.1f ms, swap %.1f ms, frame "
                "at a move %.1f ms; frame without a move %.2f ms\n",
                firstBuild, build, swap, moving, steady);
}

// (#6627) One store tick split into three profiler zones; timing must not change the simulation.
TEST(S0Sites, TickZonesSplitTheTick) {
    Profiler_Enable(false);
    Site plain(Small(), std::make_shared<FnSource>(Basin));
    plain.update(100, 100);
    for (int t = 0; t < 20; ++t) plain.tick();
    Profiler_Enable(true);
    Profiler_Reset();
    Site timed(Small(), std::make_shared<FnSource>(Basin));
    timed.update(100, 100);
    for (int t = 0; t < 20; ++t) timed.tick();
    testing::internal::CaptureStdout();
    PROFILE_FRAME();
    PROFILE_FRAME();
    Profiler_PrintSummary();
    const std::string out = testing::internal::GetCapturedStdout();
    EXPECT_GE(Profiler_ZoneMeanMs("s0: tick sources"), 0.0);
    EXPECT_GE(Profiler_ZoneMeanMs("s0: tick hybrid"), 0.0);
    EXPECT_GE(Profiler_ZoneMeanMs("s0: tick store"), 0.0);
    EXPECT_NE(out.find("profile: s0 zone s0: tick hybrid"), std::string::npos);
    EXPECT_EQ(plain.window()->stateHash(), timed.window()->stateHash());
    Profiler_Enable(false);
}

// (#5863) Digging, dams and placed parts through the store.
TEST(S0Sites, ChangedColumnsStayChanged) {
    Site s(Small(), std::make_shared<FnSource>(Basin)); // 20 x 20 m, bed 2 m, 2 m of water, ground 5 m
    s.update(100, 100);
    const int64_t lake = s.totalUm();
    std::vector<swe::ColumnRock> wall, gone;
    for (int j = 88; j < 112; ++j) { wall.push_back({ 100, j, { { 2 * kM, 7 * kM } } }); gone.push_back({ 100, j, {} }); }
    EXPECT_GT(s.setColumns(swe::RockOf::Parts, wall).movedUm, 0);
    EXPECT_EQ(s.setColumns(swe::RockOf::Ground, { { 95, 95, { { 0, 500000 } } } }).changed, 1);
    EXPECT_EQ(s.totalUm(), lake);
    EXPECT_EQ(s.ledger().edits, 0) << "moved, not made";
    for (int t = 0; t < 400; ++t) s.tick();
    EXPECT_GT(s.waterUm(95, 95), 3 * kM);
    EXPECT_EQ(s.waterUm(100, 100), 0);
    Walk(s, 100, 300, 100);
    EXPECT_FALSE(s.loaded(100, 100));
    // far away: the stored water stays the column's, and stands on the new ground when it is loaded
    const int64_t w = s.waterUm(92, 100);
    EXPECT_EQ(s.setColumns(swe::RockOf::Ground, { { 92, 100, { { 0, 3 * kM } } }, { -1, 0, {} } }).changed, 0);
    EXPECT_EQ(s.waterUm(92, 100), w);
    EXPECT_EQ(s.massErrorUm(), 0);
    Walk(s, 300, 100, 100, 1);
    ASSERT_TRUE(s.loaded(100, 100));
    auto bed = [&](int i, int j) { return s.window()->bedUm(i - s.originX(), j - s.originY()); };
    EXPECT_EQ(bed(100, 100), 7 * kM);
    EXPECT_EQ(bed(95, 95), 500000);
    EXPECT_EQ(bed(92, 100), 3 * kM);
    EXPECT_EQ(s.setColumns(swe::RockOf::Parts, gone).changed, 24);
    EXPECT_EQ(bed(100, 100), 2 * kM);
    EXPECT_EQ(bed(100, 88), 5 * kM);
    EXPECT_EQ(s.changedColumns(), 2u);
    for (int t = 0; t < 400; ++t) s.tick();
    EXPECT_GT(s.waterUm(100, 100), kM);
    EXPECT_EQ(s.totalUm() + s.ledger().evaporated, lake);
    EXPECT_EQ(s.massErrorUm(), 0);
    EXPECT_EQ(s.worstMoveErrorUm(), 0);
    EXPECT_EQ(s.window()->worstLedgerUm(), 0);
}

// (#5854) The drawn ground of a floor of placed blocks is its top, the floor the water is on: drawn on the ground under it,
// shallow water was hidden in the blocks. A deck over a gap and a block that only cuts its column change nothing.
TEST(S0Sites, DrawnGroundIsThePlacedFloor) {
    // dry, flat ground at 2 m: under deep water the parts would fill their columns (SimFloorUm)
    Site s(Small(), std::make_shared<FnSource>([](int, int) { return Ground(2000000); }));
    s.update(100, 100);
    const auto block = [](int i, int j, int64_t x0, int64_t x1, int64_t z0, int64_t z1, int64_t in = -10000) { // in: from the N and S sides
        swe::ColumnRock c{ i, j, { { z0, z1 } } };
        const int64_t a = i * kM + x0, b = i * kM + x1, y0 = j * kM + in, y1 = (j + 1) * kM - in;
        c.cells = std::make_shared<const std::vector<swe::Footprint>>(1, swe::Footprint{ { a, b, b, a }, { y0, y0, y1, y1 }, z0, z1 });
        return c;
    };
    s.setColumns(swe::RockOf::Parts, { block(100, 100, -10000, kM + 10000, 2 * kM, 2500000),     // a floor block
                                       block(120, 100, -10000, kM + 10000, 4 * kM, 4500000),     // a deck, far off: by a roof, columns are whole
                                       block(104, 100, 250000, 750000, 2 * kM, 2500000, 250000) }); // a post with open ground all round
    s.tick();
    auto bed = [&](int i) { return s.window()->bedUm(i - s.originX(), 100 - s.originY()); };
    ASSERT_EQ(bed(100), 2500000);
    ASSERT_EQ(bed(104), 2 * kM); // (#6298) there is a way round the post: no floor on it
    EXPECT_EQ(s.groundUm(100, 100), 2500000);
    EXPECT_EQ(s.groundUm(120, 100), 2 * kM);
    EXPECT_EQ(s.groundUm(104, 100), 2 * kM);
    s.setColumns(swe::RockOf::Parts, { { 100, 100, {} } });
    EXPECT_EQ(s.groundUm(100, 100), 2 * kM);
}

// (#6092) A closed wall inside its columns (cut, each with the west side's water) holds while the window moves, while its
// columns are in the store, and when they are loaded again; a hole in it then lets the water through.
TEST(S0Sites, ACutWallHoldsThroughMovesAndTheStore) {
    Site s(Small(), std::make_shared<FnSource>(Basin)); // 20 x 20 m, bed 2 m, 2 m of water, ground 5 m
    std::vector<swe::ColumnRock> wall;
    for (int j = 88; j < 112; ++j) {
        swe::ColumnRock c{ 100, j, { { 2 * kM, 7 * kM } } };
        const int64_t y = j * kM;
        c.cells = std::make_shared<const std::vector<swe::Footprint>>(1, swe::Footprint{ { 100250000, 100750000, 100750000, 100250000 },
                                                                                          { y, y, y + kM, y + kM }, 2 * kM, 7 * kM });
        wall.push_back(c);
    }
    s.setColumns(swe::RockOf::Parts, wall);
    s.update(100, 100);
    auto cut = [&] { return s.window()->g.cut(100 - s.originX(), 100 - s.originY()); };
    auto east = [&] {
        int64_t um = 0;
        for (int j = 90; j < 110; ++j)
            for (int i = 101; i < 110; ++i) um += s.waterUm(i, j);
        return um;
    };
    EXPECT_EQ(cut().topUm, 7 * kM);
    EXPECT_EQ(s.window()->bedUm(100 - s.originX(), 100 - s.originY()), 2 * kM);
    for (int j = 90; j < 110; ++j)
        for (int i = 101; i < 110; ++i) s.takeUm(i, j, s.waterUm(i, j));
    const int64_t total = s.totalUm();
    for (int t = 0; t < 200; ++t) s.tick();
    EXPECT_EQ(east(), 0);
    const int moves = s.moves();
    Walk(s, 100, 140, 100); // carried
    ASSERT_GT(s.moves(), moves);
    ASSERT_TRUE(s.loaded(100, 100));
    EXPECT_EQ(cut().topUm, 7 * kM);
    EXPECT_EQ(east(), 0);
    Walk(s, 140, 300, 100); // stored
    ASSERT_FALSE(s.loaded(100, 100));
    EXPECT_EQ(east(), 0);
    Walk(s, 300, 100, 100, 1);
    ASSERT_TRUE(s.loaded(100, 100));
    EXPECT_EQ(cut().topUm, 7 * kM);
    for (int t = 0; t < 200; ++t) s.tick();
    EXPECT_EQ(east(), 0);
    EXPECT_EQ(s.rebuilds(), 0) << "its floor asks for a new window";
    s.setColumns(swe::RockOf::Parts, { { 100, 100, {} } });
    for (int t = 0; t < 400; ++t) s.tick();
    EXPECT_GT(east(), 10 * kM);
    EXPECT_EQ(s.totalUm() + s.ledger().evaporated, total);
    EXPECT_EQ(s.massErrorUm(), 0);
    EXPECT_EQ(s.worstMoveErrorUm(), 0);
}

// An edit made while the next window is being built is in both.
TEST(S0Sites, AnEditDuringABuildIsNotLost) {
    auto src = std::make_shared<FnSource>(Basin);
    JobSystem js(2);
    Site s(Small(), src, &js);
    while (!s.window()) { s.update(100, 100); std::this_thread::yield(); }
    while (s.building()) { s.update(100, 100); std::this_thread::yield(); }
    const int64_t lake = s.totalUm();
    src->hold = true;
    s.update(120, 100);
    ASSERT_TRUE(s.building());
    EXPECT_EQ(s.setColumns(swe::RockOf::Ground, { { 100, 100, { { 0, 3 * kM } } }, { 126, 100, { { 0, kM } } } }).changed, 2);
    s.tick();
    src->hold = false;
    while (s.moves() == 0) { s.update(120, 100); std::this_thread::yield(); }
    EXPECT_EQ(s.window()->bedUm(100 - s.originX(), 100 - s.originY()), 3 * kM);
    EXPECT_EQ(s.window()->bedUm(126 - s.originX(), 100 - s.originY()), kM);
    EXPECT_EQ(s.totalUm(), lake);
    EXPECT_EQ(s.massErrorUm(), 0);
    EXPECT_EQ(s.worstMoveErrorUm(), 0);
}

// A wall column edited while a window is being built still gets the build that decides it.
TEST(S0Sites, AMouthOpenedDuringABuildOpens) {
    const Config c = Tall(60);
    auto src = std::make_shared<FnSource>(DeepLake(60));
    JobSystem js(2);
    Site s(c, src, &js);
    auto settle = [&](int px) { do { s.update(px, 32); std::this_thread::yield(); } while (!s.window() || s.building()); };
    settle(32);
    std::vector<swe::ColumnRock> tunnel, cut;
    for (int j = 31; j < 33; ++j)
        for (int i = kLake1; i < 56; ++i) {
            tunnel.push_back({ i, j, { { 0, kM }, { 3 * kM, 65 * kM } } });
            cut.push_back({ i, j, { { 0, 40 * kM } } });
        }
    s.setColumns(swe::RockOf::Ground, tunnel);
    for (int t = 0; t < 200; ++t) { settle(32); s.tick(); }
    ASSERT_FALSE(s.loaded(kLake1, 31));
    const int moves = s.moves();
    src->hold = true;
    s.update(48, 32);
    ASSERT_TRUE(s.building());
    s.setColumns(swe::RockOf::Ground, cut);
    src->hold = false;
    while (s.moves() == moves) { s.update(48, 32); std::this_thread::yield(); }
    for (int t = 0; t < 200; ++t) { settle(48); s.tick(); }
    EXPECT_TRUE(s.loaded(kLake1, 31));
    EXPECT_EQ(s.massErrorUm(), 0);
}

// An opening with no room for a 3D box stays shut, and the part that was in its column does not become ground.
TEST(S0Sites, AShutOpeningKeepsPartsApart) {
    Config c = Small();
    c.tier.maxCells3 = 1;
    Site s(c, std::make_shared<FnSource>(FullBasin));
    s.update(100, 100);
    s.setColumns(swe::RockOf::Parts, { { 95, 95, { { 2 * kM, 3 * kM } } } });
    EXPECT_EQ(s.setColumns(swe::RockOf::Ground, { { 95, 95, { { 0, kM / 2 }, { 3 * kM, 4 * kM } } } }).shut, 1);
    s.takeUm(95, 95, 100 * kM);
    s.setColumns(swe::RockOf::Parts, { { 95, 95, {} } });
    EXPECT_EQ(s.window()->bedUm(95 - s.originX(), 95 - s.originY()), kM / 2);
}

// (#6427) On a flat floor under water a hole with rock on every side is ground: the water stays over it.
TEST(S0Sites, AClosedCavityUnderWaterStaysDry) {
    Site s(Small(), std::make_shared<FnSource>(FullBasin));
    s.update(100, 100);
    const int64_t before = s.waterUm(95, 95);
    s.setColumns(swe::RockOf::Ground, { { 95, 95, { { 0, kM / 2 }, { kM, 2 * kM } } } });
    for (int t = 0; t < 100; ++t) s.tick();
    EXPECT_EQ(s.window()->bedUm(95 - s.originX(), 95 - s.originY()), 2 * kM);
    EXPECT_NEAR(s.waterUm(95, 95), before, kM / 100);
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#6427) A tunnel dug into an underwater slope is open at its side: water fills it.
TEST(S0Sites, ASideOpenTunnelInASlopeFills) {
    Site s(Small(), std::make_shared<FnSource>([](int i, int j) {
        Column c = FullBasin(i, j);
        if (c.depthUm > 0 && i >= 95) c = Ground(4 * kM, 900000);
        return c;
    }));
    s.update(100, 100);
    const int64_t before = s.waterUm(95, 95);
    std::vector<swe::ColumnRock> tunnel;
    for (int i = 95; i < 97; ++i) tunnel.push_back({ i, 95, { { 0, 2 * kM }, { 3 * kM, 4 * kM } } });
    ASSERT_EQ(s.setColumns(swe::RockOf::Ground, tunnel).shut, 0);
    for (int t = 0; t < 200; ++t) s.tick();
    EXPECT_EQ(s.window()->bedUm(95 - s.originX(), 95 - s.originY()), 2 * kM);
    EXPECT_GT(s.waterUm(95, 95), before + kM / 2);
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#6231) A column left shut is sent again on its own: once nothing stands in the way, the opening is there.
TEST(S0Sites, AShutColumnIsSentAgain) {
    Config c = Small();
    c.tier.maxCells3 = 1;
    Site s(c, std::make_shared<FnSource>(FullBasin));
    s.update(100, 100);
    ASSERT_EQ(s.setColumns(swe::RockOf::Ground, { { 95, 95, { { 0, kM / 2 }, { 3 * kM, 4 * kM } } } }).shut, 1);
    for (int j = 90; j < 110; ++j)
        for (int i = 90; i < 110; ++i) s.takeUm(i, j, 100 * kM); // no water over the roof: no box wanted now
    ASSERT_EQ(s.window()->bedUm(95 - s.originX(), 95 - s.originY()), 2 * kM) << "shut";
    for (int t = 0; t < 41; ++t) s.tick();
    EXPECT_EQ(s.window()->bedUm(95 - s.originX(), 95 - s.originY()), kM / 2);
    EXPECT_EQ(s.massErrorUm(), 0);
}

// Under a deep lake's floor the counted water gives way to rock and fills a hole, the lake's level hardly moving; the floors
// do not rebuild without end.
TEST(S0Sites, RockAndHolesUnderADeepLakesFloor) {
    const int deep = 60;
    Site s(Tall(deep), std::make_shared<FnSource>(DeepLake(deep)));
    s.update(32, 32);
    const int64_t lake = s.totalUm(), floor = s.window()->bedUm(32, 32);
    ASSERT_GT(floor, kM);
    ASSERT_GT(s.countedUm(32, 32), 0);
    auto level = [&](int i, int j) { return kM + s.waterUm(i, j); };
    std::vector<swe::ColumnRock> pile, hole, tower;
    for (int j = 28; j < 32; ++j)
        for (int i = 28; i < 32; ++i) { pile.push_back({ i, j, { { 0, 6 * kM } } }); hole.push_back({ i + 8, j, { } }); tower.push_back({ i, j + 8, { { 0, (deep + 3) * kM } } }); }
    s.setColumns(swe::RockOf::Ground, pile);
    EXPECT_EQ(s.window()->bedUm(29, 29), floor) << "the floor stays";
    EXPECT_EQ(s.countedUm(29, 29), floor - 6 * kM);
    s.setColumns(swe::RockOf::Ground, hole);
    EXPECT_EQ(s.countedUm(37, 29), floor);
    EXPECT_EQ(s.totalUm(), lake);
    EXPECT_EQ(s.ledger().edits, 0);
    for (int t = 0; t < 400; ++t) { s.update(32, 32); s.tick(); }
    EXPECT_NEAR((double)level(22, 22), (double)(deep + 1) * 1e6, 0.5e6);
    s.setColumns(swe::RockOf::Parts, tower);
    EXPECT_EQ(s.countedUm(29, 37), 0);
    EXPECT_EQ(s.totalUm(), lake);
    for (int t = 0; t < 1200; ++t) { s.update(32, 32); s.tick(); }
    EXPECT_NEAR((double)level(22, 22), (double)(deep + 1) * 1e6 + 16.0 * deep * 1e6 / (kLakeCols - 16), 1.5e6);
    EXPECT_LT(s.rebuilds(), 40);
    EXPECT_EQ(s.totalUm() + s.ledger().evaporated, lake);
    EXPECT_EQ(s.massErrorUm(), 0);
    EXPECT_EQ(s.worstMoveErrorUm(), 0);
    EXPECT_EQ(s.window()->worstLedgerUm(), 0);
}

// (#5739) Saving. A save file in a directory of its own.
struct SaveFile {
    std::filesystem::path dir = std::filesystem::temp_directory_path() /
                                (std::string("s0sites-") + ::testing::UnitTest::GetInstance()->current_test_info()->name());
    std::string path;
    SaveFile() {
        std::filesystem::remove_all(dir);
        std::filesystem::create_directories(dir);
        path = s0save::PathFor((dir / "world.sav").string());
    }
    ~SaveFile() { std::error_code ec; std::filesystem::remove_all(dir, ec); }
};

// A drained and pumped lake, a river, the walk away and back: the store and the window both hold changed water.
TEST(S0Sites, SaveAndLoadKeepEveryColumnsWater) {
    const Config c = Small();
    const auto src = std::make_shared<FnSource>(Block);
    SaveFile file;
    Site s(c, src);
    s.update(110, 100);
    for (int t = 0; t < 400; ++t) s.tick();
    Walk(s, 110, 310, 100);
    ASSERT_FALSE(s.loaded(103, 99));
    ASSERT_GT(s.pourUm(103, 99, 250000), 0); // a stored column
    ASSERT_GT(s.pourUm(310, 100, 700000), 0); // a loaded one
    const uint64_t window = s.window()->stateHash();
    const int64_t total = s.totalUm();
    s0sites::SaveSite from(s, 1234, 2);
    ASSERT_TRUE(s0save::Save(file.path, from));
    EXPECT_EQ(s.window()->stateHash(), window); // saving changes nothing
    EXPECT_EQ(s.totalUm(), total);
    EXPECT_LE(from.totalUm(), total); // (#6244) the file holds what differs from the generated

    Site b(c, src);
    s0sites::SaveSite into(b, 1234, 2);
    ASSERT_EQ(s0save::Load(file.path, into), s0save::Result::Ok);
    EXPECT_EQ(b.totalUm(), from.totalUm());
    EXPECT_EQ(into.stateHash(), from.stateHash());
    EXPECT_EQ(b.massErrorUm(), 0);
    for (int j = 0; j < c.regionNy; ++j)
        for (int i = 0; i < c.regionNx; ++i)
            if (b.waterUm(i, j) >= 0) ASSERT_EQ(b.waterUm(i, j), s.waterUm(i, j)) << i << ", " << j;
    // the window built again takes the saved water and the left-out columns' own
    b.update(110, 100);
    EXPECT_EQ(b.waterUm(103, 99), s.waterUm(103, 99));
    EXPECT_EQ(b.massErrorUm(), 0);
}

// Water at rest: the loaded site's window is the saved one, to its hash.
TEST(S0Sites, ALoadedRestingLakeGivesTheSameWindow) {
    const Config c = Small();
    const auto src = std::make_shared<FnSource>(Basin);
    SaveFile file;
    Site s(c, src), b(c, src);
    s.update(100, 100);
    for (int t = 0; t < 40; ++t) s.tick();
    s0sites::SaveSite from(s, 1, 1), into(b, 1, 1);
    ASSERT_TRUE(s0save::Save(file.path, from));
    ASSERT_EQ(s0save::Load(file.path, into), s0save::Result::Ok);
    b.update(100, 100);
    for (int t = 0; t < 40; ++t) b.tick();
    for (int t = 0; t < 40; ++t) s.tick(); // (#6368) b goes on from where s was saved
    EXPECT_EQ(b.window()->stateHash(), s.window()->stateHash());
    EXPECT_EQ(into.stateHash(), from.stateHash());
}

// (#6417) A save holds what the sea took within `sunk`: saved while sinking, the loaded site's ledger is exact.
TEST(S0Sites, ASaveAfterTheSeaSankKeepsTheLedger) {
    constexpr int64_t kM = 1000000;
    Config c = Small();
    c.seaUm = 8 * kM;
    const auto src = std::make_shared<FnSource>(Enclosed);
    SaveFile file;
    Site s(c, src), b(c, src);
    s.update(232, 248);
    ASSERT_TRUE(s.window());
    for (int j = 240; j < 260; ++j)
        for (int i = 220; i < 240; ++i) ASSERT_EQ(s.pourUm(i, j, 100000), 100000);
    for (int t = 0; t < 40; ++t) ASSERT_TRUE(s.tick());
    ASSERT_GT(s.ledger().seaSunk, 0);
    s0sites::SaveSite from(s, 1, 1), into(b, 1, 1);
    ASSERT_TRUE(s0save::Save(file.path, from));
    ASSERT_EQ(s0save::Load(file.path, into), s0save::Result::Ok);
    EXPECT_EQ(b.totalUm(), from.totalUm());
    EXPECT_EQ(b.ledger().sunk, s.ledger().sunk + s.ledger().seaSunk);
    EXPECT_EQ(b.ledger().seaSunk, 0);
    EXPECT_EQ(b.massErrorUm(), 0);
    b.update(232, 248);
    EXPECT_EQ(b.massErrorUm(), 0);
}

// (#6368) A sidecar written by hand, as `version` lays it out (s0save.cpp): for older versions and for words no save writes.
void WriteSidecar(const std::string& path, uint32_t version, s0sites::SaveSite& site, const std::vector<uint8_t>& words) {
    auto fnv = [](const std::vector<uint8_t>& v, uint64_t x = 0xcbf29ce484222325ull) {
        for (const uint8_t b : v) x = (x ^ b) * 0x100000001b3ull;
        return x;
    };
    std::vector<uint8_t> head = { 'S', '0', 'W', 'S' };
    auto put = [&head](uint64_t v, int bytes) {
        for (int k = 0; k < bytes; ++k) head.push_back((uint8_t)(v >> 8 * k));
    };
    put(version, 4);
    put(site.key(), 8);
    put((uint64_t)site.totalUm(), 8);
    put(fnv(words), 8); // SaveSite::stateHash of a site that holds these words
    put(words.size(), 8);
    const std::vector<uint8_t> serial(8, 1);
    uint64_t sum = fnv(head);
    if (version >= 4) sum = fnv(serial, sum);
    put(fnv(words, sum), 8);
    if (version >= 4) head.insert(head.end(), serial.begin(), serial.end());
    head.insert(head.end(), words.begin(), words.end());
    std::ofstream f(path, std::ios::binary | std::ios::trunc);
    f.write(reinterpret_cast<const char*>(head.data()), (std::streamsize)head.size());
}

// a basin with a wave running in it: the site's words without the motion, and the motion
struct Sloshing {
    Config c = Small();
    std::shared_ptr<FnSource> src = std::make_shared<FnSource>(Basin);
    Site s{ c, src };
    std::vector<uint8_t> still, motion;
    explicit Sloshing(bool save = true) {
        s.update(100, 100);
        for (int j = 95; j < 100; ++j) s.pourUm(95, j, kM);
        for (int t = 0; t < 8; ++t) s.tick();
        if (!save) return;
        s0save::Io io(still);
        std::shared_ptr<s0sites::Motion> m;
        s.saveWords(io, m);
        if (m) motion = m->bytes();
    }
    std::vector<uint8_t> with(std::vector<uint8_t> blob) const { // the words with `blob` as their motion
        std::vector<uint8_t> words = still;
        s0save::Io io(words);
        io.list(blob);
        return words;
    }
};

bool Moving(const Site& s) {
    const swe::Hybrid& h = *s.window();
    for (int j = 0; j < s.config().window; ++j)
        for (int i = 0; i < s.config().window; ++i)
            if (h.g.velXMmS(i, j) != 0 || h.g.velYMmS(i, j) != 0) return true;
    return false;
}

// Loads `words` as a sidecar of `version`, does `before`, then the first update at (px, py): the water, every um of it
// (`added` more than was saved), and whether it moves.
void ExpectLoads(Sloshing& a, uint32_t version, const std::vector<uint8_t>& words, bool moving, int px = 100, int py = 100,
                 const std::function<int64_t(Site&)>& before = {}) {
    SaveFile file;
    s0sites::SaveSite from(a.s, 1, 1);
    WriteSidecar(file.path, version, from, words);
    Site b(a.c, a.src);
    s0sites::SaveSite into(b, 1, 1);
    ASSERT_EQ(s0save::Load(file.path, into), s0save::Result::Ok);
    const int64_t added = before ? before(b) : 0;
    b.update(px, py);
    ASSERT_NE(b.window(), nullptr);
    EXPECT_EQ(b.massErrorUm(), 0);
    EXPECT_EQ(Moving(b), moving);
    if (px != 100 || py != 100) b.update(100, 100); // the columns the file left out are generated again there
    EXPECT_EQ(b.totalUm(), a.s.totalUm() + added);
    for (int t = 0; t < 4; ++t) b.tick();
    EXPECT_EQ(b.totalUm(), a.s.totalUm() + added);
    EXPECT_EQ(b.massErrorUm(), 0);
}

TEST(S0Sites, TheCapturedMotionIsACopy) {
    Sloshing a(false), twin; // the same run twice: twin's is encoded at once
    std::vector<uint8_t> words;
    s0save::Io io(words);
    std::shared_ptr<s0sites::Motion> m;
    a.s.saveWords(io, m);
    ASSERT_NE(m, nullptr);
    for (int t = 0; t < 30; ++t) a.s.tick();
    for (int j = 95; j < 100; ++j) a.s.pourUm(105, j, kM);
    a.s.tick();
    io.list(m->bytes());
    EXPECT_EQ(words, twin.with(twin.motion)) << "the sim went on between the capture and its packing";
}

TEST(S0Sites, AMotionSaveLoadsMoving) {
    Sloshing a;
    ASSERT_TRUE(Moving(a.s));
    ASSERT_FALSE(a.motion.empty());
    ExpectLoads(a, s0save::kVersion, a.with(a.motion), true);
}

TEST(S0Sites, OlderSavesLoadWithTheWaterAtRest) {
    Sloshing a;
    for (const uint32_t version : { 3u, 4u }) {
        SCOPED_TRACE(version);
        ExpectLoads(a, version, a.still, false);
    }
}

TEST(S0Sites, ADamagedOrCutOffMotionFallsBackToRest) {
    Sloshing a;
    std::vector<uint8_t> other = a.motion;
    other[0] ^= 0x40; // the blob's version
    ExpectLoads(a, s0save::kVersion, a.with(other), false);
    for (const size_t keep : { (size_t)1, a.motion.size() / 2, a.motion.size() - 1 }) {
        SCOPED_TRACE(keep);
        ExpectLoads(a, s0save::kVersion, a.with({ a.motion.begin(), a.motion.begin() + (std::ptrdiff_t)keep }), false);
    }
    std::vector<uint8_t> longer = a.motion;
    longer.push_back(0);
    ExpectLoads(a, s0save::kVersion, a.with(longer), false);
}

TEST(S0Sites, AMovedWindowLoadsAtRest) {
    Sloshing a;
    ExpectLoads(a, s0save::kVersion, a.with(a.motion), false, 300, 300);
}

// (#6427) A deck high over a deep lake is no ground: a window built again, and one loaded from a save, keep the floor and
// the water under it. A mine under the same lake loads buried, as it was saved.
TEST(S0Sites, ADeckOverADeepLakeIsNoGround) {
    Config c = Small();
    c.layers = 64;
    const auto src = std::make_shared<FnSource>([](int, int) { return Ground(10 * kM, (int32_t)(40 * kM)); });
    SaveFile file;
    Site s(c, src), b(c, src);
    s.update(32, 32);
    const std::vector<swe::ColumnRock> dug{ { 30, 30, { { 0, 10 * kM }, { 60 * kM, 61 * kM } } },
                                            { 34, 30, { { 0, 4 * kM }, { 6 * kM, 10 * kM } } } };
    s.setColumns(swe::RockOf::Ground, dug);
    auto same = [&](const Site& at, const char* when) {
        SCOPED_TRACE(when);
        for (const int i : { 30, 34 }) {
            SCOPED_TRACE(i);
            EXPECT_EQ(at.window()->bedUm(i - at.originX(), 30 - at.originY()), 24 * kM);
        }
        EXPECT_EQ(at.massErrorUm(), 0);
    };
    s.update(100, 32);
    ASSERT_EQ(s.originX(), 64);
    s.update(32, 32);
    same(s, "after the window left and came back");
    EXPECT_EQ(s.waterUm(30, 30), 40 * kM);
    EXPECT_EQ(s.countedUm(30, 30), 14 * kM);
    s.pourUm(40, 30, kM);
    for (int t = 0; t < 8; ++t) s.tick();
    ASSERT_TRUE(Moving(s));
    s0sites::SaveSite from(s, 1, 1), into(b, 1, 1);
    ASSERT_TRUE(s0save::Save(file.path, from));
    ASSERT_EQ(s0save::Load(file.path, into), s0save::Result::Ok);
    b.setColumns(swe::RockOf::Ground, dug); // the rock is not in the water's save
    b.update(32, 32);
    ASSERT_NE(b.window(), nullptr);
    same(b, "loaded");
    EXPECT_TRUE(Moving(b));
    for (int t = 0; t < 8; ++t) s.tick(), b.tick();
    EXPECT_EQ(b.window()->stateHash(), s.window()->stateHash());
}

// (#6427) A deck put between the ground and a floor that already stands over it is buried live, on a plain lake column and
// over a mine. A save loaded, and a window moved with the columns kept, leave them so.
TEST(S0Sites, ADeckUnderARaisedFloorStaysBuried) {
    Config c = Small();
    c.layers = 64;
    const auto src = std::make_shared<FnSource>([](int, int) { return Ground(10 * kM, (int32_t)(40 * kM)); });
    SaveFile file;
    Site s(c, src), b(c, src);
    s.update(32, 32);
    s.setColumns(swe::RockOf::Ground, { { 34, 30, { { 0, 4 * kM }, { 6 * kM, 10 * kM } } } });
    ASSERT_EQ(s.window()->bedUm(34, 30), 24 * kM);
    const std::vector<swe::ColumnRock> dug{ { 30, 30, { { 0, 10 * kM }, { 20 * kM, 21 * kM } } },
                                            { 34, 30, { { 0, 4 * kM }, { 6 * kM, 10 * kM }, { 20 * kM, 21 * kM } } } };
    s.setColumns(swe::RockOf::Ground, dug);
    auto same = [&](const Site& at, const char* when) {
        SCOPED_TRACE(when);
        for (const int i : { 30, 34 }) {
            SCOPED_TRACE(i);
            EXPECT_EQ(at.window()->bedUm(i - at.originX(), 30 - at.originY()), 24 * kM);
        }
        EXPECT_EQ(at.massErrorUm(), 0);
    };
    same(s, "live");
    s.pourUm(40, 30, kM);
    for (int t = 0; t < 8; ++t) s.tick();
    same(s, "after 8 ticks");
    ASSERT_TRUE(Moving(s));
    s0sites::SaveSite from(s, 1, 1), into(b, 1, 1);
    ASSERT_TRUE(s0save::Save(file.path, from));
    ASSERT_EQ(s0save::Load(file.path, into), s0save::Result::Ok);
    b.setColumns(swe::RockOf::Ground, dug); // the rock is not in the water's save
    b.update(32, 32);
    ASSERT_NE(b.window(), nullptr);
    same(b, "loaded");
    EXPECT_TRUE(Moving(b));
    for (int t = 0; t < 8; ++t) s.tick(), b.tick();
    EXPECT_EQ(b.window()->stateHash(), s.window()->stateHash());
    s.update(48, 32);
    ASSERT_EQ(s.originX(), 16);
    same(s, "after the window moved");
}

// (#6427) Cellar PR 0: the water in a dug cavity is apart from the water on its roof
namespace cellar {
const std::vector<std::array<int, 2>> kRoom = { { 28, 28 }, { 29, 28 }, { 30, 28 }, { 28, 29 }, { 29, 29 }, { 30, 29 },
                                                { 28, 30 }, { 29, 30 }, { 30, 30 } };
// rock to 4 m, a room from 4 to 6 m, rock again up to the ground at 10 m: 2 m^3 a column
std::vector<swe::ColumnRock> Room() {
    std::vector<swe::ColumnRock> dug;
    for (const auto& [i, j] : kRoom) dug.push_back({ i, j, { { 0, 4 * kM }, { 6 * kM, 10 * kM } } });
    return dug;
}
Config Cfg() {
    Config c = Small();
    c.layers = 32;
    c.tier.steadyCloseTicks = 200;
    return c;
}
int64_t InRoom(const Site& s) {
    int64_t um = 0;
    for (const auto& [i, j] : kRoom) um += s.cellarUm(i, j);
    return um;
}
bool Boxed(const Site& s) { return s.window()->boxAt(30 - s.originX(), 30 - s.originY()) >= 0; }
void Settle(Site& s) {
    for (int t = 0; t < 4000 && (t < 100 || Boxed(s)); ++t) s.tick();
}
} // namespace cellar

TEST(S0Sites, ACellarUnderALakeKeepsItsWaterApart) {
    using namespace cellar;
    const Config c = Cfg();
    const auto src = std::make_shared<FnSource>([](int, int) { return Ground(10 * kM, (int32_t)(3 * kM)); });
    Site s(c, src);
    s.update(32, 32);
    s.setColumns(swe::RockOf::Ground, Room());
    for (int t = 0; t < 20; ++t) s.tick();
    ASSERT_FALSE(Boxed(s)) << "a dry mine under a lake is buried";
    EXPECT_EQ(InRoom(s), 0);
    // (a window move generates columns, and only that)
    auto kept = [](const Site& at) { return at.totalUm() + at.ledger().evaporated - at.ledger().generated; };
    const int64_t all = kept(s);
    auto exact = [&](const Site& at, int64_t total, const char* when) {
        SCOPED_TRACE(when);
        EXPECT_EQ(at.massErrorUm(), 0);
        EXPECT_EQ(kept(at), total);
    };
    auto lake = [&](const Site& at, const char* when) { // the water over the roof is where it was
        SCOPED_TRACE(when);
        for (const auto& [i, j] : kRoom) {
            EXPECT_NEAR(at.waterUm(i, j), 3 * kM, kM / 20);
            EXPECT_EQ(at.window()->bedUm(i - at.originX(), j - at.originY()), 10 * kM);
        }
    };
    // buried -> box
    ASSERT_EQ(s.pourHeightUm(30, 30, 9 * kM / 2, 3 * kM), 3 * kM);
    EXPECT_TRUE(Boxed(s));
    EXPECT_EQ(InRoom(s), 3 * kM);
    exact(s, all + 3 * kM, "poured");
    lake(s, "poured");
    s.tick();
    EXPECT_TRUE(Boxed(s));
    EXPECT_EQ(InRoom(s), 3 * kM);
    // box -> buried: at rest it closes, the cellar's water held where it stood
    Settle(s);
    ASSERT_FALSE(Boxed(s));
    EXPECT_EQ(InRoom(s), 3 * kM);
    exact(s, all + 3 * kM, "closed");
    lake(s, "closed");
    std::vector<int64_t> each;
    for (const auto& [i, j] : kRoom) each.push_back(s.cellarUm(i, j));
    auto same = [&](const Site& at, const char* when) {
        SCOPED_TRACE(when);
        for (size_t n = 0; n < kRoom.size(); ++n) EXPECT_EQ(at.cellarUm(kRoom[n][0], kRoom[n][1]), each[n]) << n;
    };
    // the window leaves and comes back
    s.update(100, 32);
    ASSERT_EQ(s.originX(), 64);
    same(s, "left");
    exact(s, all + 3 * kM, "left");
    s.update(32, 32);
    ASSERT_EQ(s.originX(), 0);
    for (int t = 0; t < 100; ++t) s.tick();
    same(s, "back");
    exact(s, all + 3 * kM, "back");
    lake(s, "back");
    // saved and loaded
    SaveFile file;
    {
        s0sites::SaveSite out(s, 1, 1);
        ASSERT_TRUE(s0save::Save(file.path, out));
    }
    Site b(c, src);
    {
        s0sites::SaveSite in(b, 1, 1);
        ASSERT_EQ(s0save::Load(file.path, in), s0save::Result::Ok);
    }
    same(b, "loaded, no window");
    b.setColumns(swe::RockOf::Ground, Room());
    b.update(32, 32);
    for (int t = 0; t < 100; ++t) b.tick();
    same(b, "loaded");
    EXPECT_EQ(b.massErrorUm(), 0);
    lake(b, "loaded");
    // a hole through the roof joins them
    const int64_t before = kept(s);
    s.setColumns(swe::RockOf::Ground, { { 30, 30, { { 0, 4 * kM } } } });
    exact(s, before, "the hole");
    EXPECT_EQ(InRoom(s), 0) << "one water";
    for (int t = 0; t < 400; ++t) s.tick();
    exact(s, before, "after the hole");
}

TEST(S0Sites, APourOverADryMineStandsOnItsRoof) {
    using namespace cellar;
    const Config c = Cfg();
    // a walled pit over the room: what is poured there stays over the roof
    const auto src = std::make_shared<FnSource>([](int i, int j) {
        return Ground(i >= 27 && i < 33 && j >= 27 && j < 33 ? 10 * kM : 13 * kM);
    });
    Site s(c, src);
    s.update(32, 32);
    s.setColumns(swe::RockOf::Ground, Room());
    ASSERT_EQ(s.pourHeightUm(29, 29, 9 * kM / 2, kM), kM) << "into the dry mine";
    for (int t = 0; t < 400; ++t) s.tick();
    auto cellarWater = [&] { // not buried: the room's columns are the cellar
        int64_t um = 0;
        for (const auto& [i, j] : kRoom) um += s.waterUm(i, j) + s.cellarUm(i, j);
        return um;
    };
    const int64_t below = cellarWater();
    auto exact = [&](const Site& at) {
        EXPECT_EQ(at.massErrorUm(), 0);
        EXPECT_EQ(InRoom(at), below);
    };
    ASSERT_EQ(s.pourHeightUm(29, 29, 102 * kM / 10, 12 * kM), 12 * kM) << "on the ground over it";
    exact(s);
    for (int t = 0; t < 1000; ++t) s.tick();
    exact(s);
    for (const auto& [i, j] : kRoom) {
        EXPECT_EQ(s.window()->bedUm(i - s.originX(), j - s.originY()), 10 * kM);
        EXPECT_GT(s.waterUm(i, j), kM / 10) << "still over the roof";
    }
    s.update(100, 32);
    exact(s);
    s.update(32, 32);
    for (int t = 0; t < 200; ++t) s.tick();
    exact(s);
    SaveFile file;
    {
        s0sites::SaveSite out(s, 1, 1);
        ASSERT_TRUE(s0save::Save(file.path, out));
    }
    Site b(c, src);
    {
        s0sites::SaveSite in(b, 1, 1);
        ASSERT_EQ(s0save::Load(file.path, in), s0save::Result::Ok);
    }
    b.setColumns(swe::RockOf::Ground, Room());
    b.update(32, 32);
    for (int t = 0; t < 200; ++t) b.tick();
    exact(b);
}

TEST(S0Sites, APourThroughARoofOverAnOpenRoomIsRefused) {
    using namespace cellar;
    Site s(Cfg(), std::make_shared<FnSource>([](int, int) { return Ground(10 * kM); }));
    s.update(32, 32);
    auto dug = Room();
    dug.push_back({ 27, 29, { { 0, 4 * kM }, { 6 * kM, 13 * kM } } }); // entrance, rock up past the roof
    dug.push_back({ 26, 29, { { 0, 4 * kM } } }); // shaft, open to the sky
    s.setColumns(swe::RockOf::Ground, dug);
    for (int t = 0; t < 20; ++t) s.tick();
    for (const auto& [i, j] : kRoom) {
        EXPECT_EQ(s.pourHeightUm(i, j, 102 * kM / 10, 500000), 0) << i << ", " << j;
        EXPECT_EQ(s.window()->bedUm(i - s.originX(), j - s.originY()), 4 * kM) << i << ", " << j;
    }
    EXPECT_EQ(s.pourHeightUm(27, 29, 102 * kM / 10, 500000), 0) << "the entrance";
    for (const auto& [i, j] : kRoom) EXPECT_EQ(s.waterUm(i, j), 0) << i << ", " << j;
    EXPECT_EQ(s.waterUm(27, 29), 0);
    EXPECT_EQ(s.waterUm(26, 29), 0);
    // from under the roof, inside the room, the pour lands
    ASSERT_EQ(s.pourHeightUm(29, 29, 9 * kM / 2, kM), kM);
    int64_t inRoom = 0;
    for (const auto& [i, j] : kRoom) inRoom += s.waterUm(i, j);
    EXPECT_EQ(inRoom + s.waterUm(27, 29) + s.waterUm(26, 29), kM);
    // the shaft column itself, open to the sky, takes a pour from above
    ASSERT_EQ(s.pourHeightUm(26, 29, 102 * kM / 10, kM), kM);
    EXPECT_EQ(s.massErrorUm(), 0);
}

// Flat ground: the room's columns stay ground after the pour ran off them, over a window move and back
TEST(S0Sites, ADryMineStaysUnderItsRoofAfterAPourOverIt) {
    using namespace cellar;
    Site s(Cfg(), std::make_shared<FnSource>([](int, int) { return Ground(10 * kM); }));
    s.update(32, 32);
    s.setColumns(swe::RockOf::Ground, Room());
    for (int t = 0; t < 20; ++t) s.tick();
    ASSERT_EQ(s.pourHeightUm(29, 29, 102 * kM / 10, kM), kM);
    auto dry = [&](const char* when) {
        SCOPED_TRACE(when);
        for (const auto& [i, j] : kRoom) EXPECT_EQ(s.window()->bedUm(i - s.originX(), j - s.originY()), 10 * kM);
        EXPECT_EQ(InRoom(s), 0);
        EXPECT_EQ(s.massErrorUm(), 0);
    };
    for (int t = 0; t < 400; ++t) s.tick();
    dry("poured");
    s.update(100, 32);
    s.update(32, 32);
    for (int t = 0; t < 400; ++t) s.tick();
    dry("back");
}

// The cap holds no box back from the sum: the water is held where it is, none lost, none moved up
TEST(S0Sites, ACellarOverTheBoxCapHoldsItsWater) {
    using namespace cellar;
    Config c = Cfg();
    c.tier.maxCells3 = 1;
    Site s(c, std::make_shared<FnSource>([](int, int) { return Ground(10 * kM, (int32_t)(3 * kM)); }));
    s.update(32, 32);
    s.setColumns(swe::RockOf::Ground, Room());
    const int64_t all = s.totalUm() + s.ledger().evaporated;
    ASSERT_EQ(s.pourHeightUm(30, 30, 9 * kM / 2, 3 * kM), 3 * kM);
    EXPECT_FALSE(Boxed(s));
    for (int t = 0; t < 200; ++t) s.tick();
    EXPECT_EQ(InRoom(s), 3 * kM);
    EXPECT_EQ(s.totalUm() + s.ledger().evaporated, all + 3 * kM);
    EXPECT_EQ(s.massErrorUm(), 0);
    EXPECT_NEAR(s.waterUm(30, 30), 3 * kM, kM / 20);
    // full: 9 columns of 2 m^3; a whole bucket that does not fit goes in not at all
    EXPECT_EQ(s.pourHeightUm(30, 30, 9 * kM / 2, 16 * kM, true), 0);
    EXPECT_EQ(s.pourHeightUm(30, 30, 9 * kM / 2, 16 * kM), 15 * kM);
    EXPECT_EQ(InRoom(s), 18 * kM);
    EXPECT_EQ(s.massErrorUm(), 0);
}

TEST(S0Sites, AFilmInACellarNeitherHoldsItsBoxNorIsDropped) {
    using namespace cellar;
    Site s(Cfg(), std::make_shared<FnSource>([](int, int) { return Ground(10 * kM, (int32_t)(3 * kM)); }));
    s.update(32, 32);
    s.setColumns(swe::RockOf::Ground, Room());
    ASSERT_EQ(s.pourHeightUm(30, 30, 9 * kM / 2, 5000), 5000);
    Settle(s);
    EXPECT_FALSE(Boxed(s));
    EXPECT_EQ(InRoom(s), 5000);
    s.update(100, 32);
    s.update(32, 32);
    EXPECT_EQ(InRoom(s), 5000);
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#6427) A window move with the cellar's 3D box open: the held water goes into the new window's box
TEST(S0Sites, ACellarWithItsBoxOpenKeepsItsWaterOverAMove) {
    using namespace cellar;
    for (const int to : { 48, 100 }) { // the cellar comes along, or is left and returned to
        SCOPED_TRACE(to);
        Site s(Cfg(), std::make_shared<FnSource>([](int, int) { return Ground(10 * kM, (int32_t)(3 * kM)); }));
        s.update(32, 32);
        s.setColumns(swe::RockOf::Ground, Room());
        ASSERT_EQ(s.pourHeightUm(30, 30, 9 * kM / 2, 3 * kM), 3 * kM);
        ASSERT_TRUE(Boxed(s));
        s.update(to, 32);
        ASSERT_EQ(s.originX(), to == 48 ? 16 : 64);
        EXPECT_EQ(InRoom(s), 3 * kM) << "moved";
        EXPECT_EQ(s.massErrorUm(), 0);
        if (to == 100) s.update(32, 32);
        else ASSERT_TRUE(Boxed(s)) << "the box came along";
        EXPECT_EQ(InRoom(s), 3 * kM);
        ASSERT_EQ(s.pourHeightUm(30, 30, 9 * kM / 2, kM), kM);
        Settle(s);
        ASSERT_FALSE(Boxed(s));
        EXPECT_EQ(InRoom(s), 4 * kM);
        EXPECT_EQ(s.massErrorUm(), 0);
    }
}

// Saved with the box open (and at rest), loaded, and poured into at once
TEST(S0Sites, ASavedCellarTakesAPourAfterTheLoad) {
    using namespace cellar;
    const Config c = Cfg();
    const auto src = std::make_shared<FnSource>([](int, int) { return Ground(10 * kM, (int32_t)(3 * kM)); });
    for (const bool open : { true, false }) {
        SCOPED_TRACE(open ? "box open" : "at rest");
        Site s(c, src);
        s.update(32, 32);
        s.setColumns(swe::RockOf::Ground, Room());
        ASSERT_EQ(s.pourHeightUm(30, 30, 9 * kM / 2, 3 * kM), 3 * kM);
        if (!open) Settle(s);
        ASSERT_EQ(Boxed(s), open);
        SaveFile file;
        {
            s0sites::SaveSite out(s, 1, 1);
            ASSERT_TRUE(s0save::Save(file.path, out));
        }
        Site b(c, src);
        {
            s0sites::SaveSite in(b, 1, 1);
            ASSERT_EQ(s0save::Load(file.path, in), s0save::Result::Ok);
        }
        b.setColumns(swe::RockOf::Ground, Room());
        b.update(32, 32);
        EXPECT_EQ(Boxed(b), open);
        EXPECT_EQ(InRoom(b), 3 * kM);
        ASSERT_EQ(b.pourHeightUm(30, 30, 9 * kM / 2, kM), kM);
        EXPECT_EQ(InRoom(b), 4 * kM);
        EXPECT_EQ(b.massErrorUm(), 0);
    }
}

// The room is the source's after a load (the body's saved edits), and no SetColumns comes
TEST(S0Sites, ADryMineTakesAPourRightAfterALoad) {
    using namespace cellar;
    const Config c = Cfg();
    Site s(c, std::make_shared<FnSource>([](int, int) { return Ground(10 * kM); }));
    s.update(32, 32);
    s.setColumns(swe::RockOf::Ground, Room());
    for (int t = 0; t < 20; ++t) s.tick();
    SaveFile file;
    {
        s0sites::SaveSite out(s, 1, 1);
        ASSERT_TRUE(s0save::Save(file.path, out));
    }
    Site b(c, std::make_shared<FnSource>([](int i, int j) {
        if (i < 28 || i > 30 || j < 28 || j > 30) return Ground(10 * kM);
        Column col = Ground(4 * kM);
        col.roofK0 = 6;
        col.roofK1 = 10;
        return col;
    }));
    {
        s0sites::SaveSite in(b, 1, 1);
        ASSERT_EQ(s0save::Load(file.path, in), s0save::Result::Ok);
    }
    b.update(32, 32);
    ASSERT_EQ(b.window()->bedUm(30, 30), 10 * kM) << "buried";
    EXPECT_EQ(b.cellarGaps().size(), 9u);
    ASSERT_EQ(b.pourHeightUm(30, 30, 9 * kM / 2, kM), kM);
    EXPECT_EQ(InRoom(b), kM);
    EXPECT_EQ(b.massErrorUm(), 0);
}

// A sidecar written by the code before cellars (version 6, staging at be11a9ec2): the room of kRoom dug under a 3 m lake,
// 1 m^3 poured on the lake over (29, 29), 40 ticks. The room loads dry, the lake as it was, not a um made or lost
TEST(S0Sites, AVersion6SaveOfARoomUnderALakeLoads) {
    using namespace cellar;
    const std::string path = "tests/saves/s0/v6-room-under-lake.s0"; // tests run from the repo root
    const std::array<int64_t, 9> lake = { 2969922, 2985702, 2969922, 2985702, 2999660, 2985702, 2969922, 2985702, 2969922 };
    for (const bool away : { false, true }) { // the saved motion goes on, or the columns come from the store
        SCOPED_TRACE(away);
        // the source has the room, as after the body's saved edits
        Site b(Cfg(), std::make_shared<FnSource>([](int i, int j) {
            if (i < 28 || i > 30 || j < 28 || j > 30) return Ground(10 * kM, (int32_t)(3 * kM));
            Column col = Ground(4 * kM);
            col.roofK0 = 6;
            col.roofK1 = 10;
            return col;
        }));
        {
            s0sites::SaveSite in(b, 1, 1);
            ASSERT_EQ(s0save::Load(path, in), s0save::Result::Ok);
        }
        if (away) b.update(200, 32);
        b.update(32, 32);
        if (!away) {
            EXPECT_EQ(b.window()->tickNo(), 40u) << "the motion was restored";
            EXPECT_EQ(b.totalUm(), 12289000000);
        }
        EXPECT_EQ(b.totalUm() + b.ledger().evaporated - b.ledger().generated, kM) << "the pour, on top of what was generated";
        EXPECT_EQ(b.massErrorUm(), 0);
        for (size_t n = 0; n < kRoom.size(); ++n) {
            const auto [i, j] = kRoom[n];
            EXPECT_EQ(b.cellarUm(i, j), 0) << "dry";
            EXPECT_EQ(b.waterUm(i, j), lake[n]) << n;
            EXPECT_EQ(b.window()->bedUm(i - b.originX(), j - b.originY()), 10 * kM);
        }
        ASSERT_EQ(b.pourHeightUm(29, 29, 9 * kM / 2, kM), kM) << "and takes water now";
        EXPECT_EQ(InRoom(b), kM);
        EXPECT_EQ(b.massErrorUm(), 0);
    }
}

// (#6427) Opened again: a version 6 save with no cellar left, whose resumed water has the ledger it was saved with
TEST(S0Sites, ACellarOpenedAgainResumesWithItsLedger) {
    using namespace cellar;
    Site s(Cfg(), std::make_shared<FnSource>([](int, int) { return Ground(10 * kM); }));
    s.update(32, 32);
    s.setColumns(swe::RockOf::Ground, Room());
    for (int t = 0; t < 20; ++t) s.tick();
    ASSERT_EQ(s.pourHeightUm(29, 29, 9 * kM / 2, kM), kM);
    for (int t = 0; t < 20; ++t) s.tick();
    s.setColumns(swe::RockOf::Ground, { { 31, 29, { { 0, 4 * kM } } } }); // a hatch beside the room
    for (int t = 0; t < 40; ++t) s.tick();
    for (const auto& [i, j] : kRoom) ASSERT_FALSE(s.window()->cellared(i - s.originX(), j - s.originY())) << i << ", " << j;
    ASSERT_EQ(s.massErrorUm(), 0);
    SaveFile file;
    s0sites::SaveSite out(s, 1, 1);
    ASSERT_TRUE(s0save::Save(file.path, out));
    EXPECT_EQ(out.version(), s0save::kPlainVersion);
    Site b(Cfg(), std::make_shared<FnSource>([](int i, int j) {
        if (i == 31 && j == 29) return Ground(4 * kM);
        if (i < 28 || i > 30 || j < 28 || j > 30) return Ground(10 * kM);
        Column col = Ground(4 * kM);
        col.roofK0 = 6;
        col.roofK1 = 10;
        return col;
    }));
    s0sites::SaveSite in(b, 1, 1);
    ASSERT_EQ(s0save::Load(file.path, in), s0save::Result::Ok);
    b.update(32, 32);
    ASSERT_EQ(b.window()->tickNo(), s.window()->tickNo()) << "the motion was restored";
    EXPECT_EQ(b.massErrorUm(), 0);
    EXPECT_EQ(b.totalUm(), s.totalUm());
}

TEST(S0Sites, AHatchIntoADryRoomOpensIt) {
    using namespace cellar;
    Site s(Cfg(), std::make_shared<FnSource>([](int, int) { return Ground(10 * kM); }));
    s.update(32, 32);
    s.setColumns(swe::RockOf::Ground, Room());
    for (int t = 0; t < 20; ++t) s.tick();
    s.setColumns(swe::RockOf::Ground, { { 31, 29, { { 0, 4 * kM } } } });
    for (const auto& [i, j] : kRoom) EXPECT_EQ(s.window()->bedUm(i, j), 4 * kM) << i << ", " << j;
    EXPECT_EQ(s.pourHeightUm(29, 29, 9 * kM / 2, kM), kM);
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#6561) A hole dug through the roof into a wet cellar leaves its water down there. The ground is at half a layer: over a
// cellar its roof was rounded up to a whole one, read as a raised floor, and the cavity was filled with rock under the water
TEST(S0Sites, AHoleIntoAWetCellarKeepsItsWaterDown) {
    using namespace cellar;
    const int64_t ground = 21 * kM / 2;
    std::vector<swe::ColumnRock> room;
    for (const auto& [i, j] : kRoom) room.push_back({ i, j, { { 0, 4 * kM }, { 6 * kM, ground } } });
    for (const int lake : { 0, 3 })
        for (const bool emptied : { false, true }) { // emptied: taken out again before the dig, poured down the hole after
            SCOPED_TRACE((lake ? std::string("under a lake") : std::string("dry ground")) + (emptied ? ", emptied" : ""));
            Site s(Cfg(), std::make_shared<FnSource>([&](int, int) { return Ground(ground, (int32_t)(lake * kM)); }));
            s.update(32, 32);
            s.setColumns(swe::RockOf::Ground, room);
            for (int t = 0; t < 20; ++t) s.tick();
            const int64_t held = 63 * kM / 10; // 0.7 m in the room's nine columns
            ASSERT_EQ(s.pourHeightUm(30, 30, 9 * kM / 2, held), held);
            Settle(s);
            if (emptied) {
                ASSERT_EQ(s.takeHeightUm(29.5f, 29.5f, 4.5f, 8.0f, held), held);
                Settle(s);
            }
            // (columns first visited since are not water the dig made: the far ones come in when the basins are next looked at)
            auto kept = [&] { return s.totalUm() - s.ledger().generated; };
            const int64_t total = kept(), poured = emptied ? 4 * kM : held; // (4 m3 stands in the one-column shaft)
            s.setColumns(swe::RockOf::Ground, { { 30, 30, { { 0, 4 * kM } } } });
            if (emptied) { ASSERT_EQ(s.pourHeightUm(30, 30, 9 * kM / 2, poured), poured); }
            for (int t = 0; t < 600; ++t) s.tick();
            int64_t down = 0;
            for (const auto& [i, j] : kRoom) {
                EXPECT_EQ(s.window()->bedUm(i - s.originX(), j - s.originY()), 4 * kM) << i << ", " << j;
                down += s.waterUm(i, j) + s.cellarUm(i, j);
            }
            if (!lake) {
                EXPECT_EQ(down, poured) << "all of it in the room";
                for (int i = 24; i < 36; ++i)
                    for (int j = 24; j < 36; ++j)
                        if (i < 28 || i > 30 || j < 28 || j > 30) { EXPECT_EQ(s.waterUm(i, j), 0) << "on the ground at " << i << ", " << j; }
            }
            else { EXPECT_GT(down, poured + 9 * 2 * kM) << "the room, and the lake over it"; }
            EXPECT_EQ(kept(), total + (emptied ? poured : 0));
            EXPECT_EQ(s.massErrorUm(), 0);
        }
}

// (#6584) A roof one layer thick whose top (10.4 m) is between two layers: no water is lost when the column becomes a cellar
// with water on it, and that water stands level with the water beside it
TEST(S0Sites, WaterOnAOneLayerRoofIsKeptAndStandsLevel) {
    using namespace cellar;
    const int64_t ground = 104 * kM / 10;
    for (const int64_t lake : { (int64_t)0, 3 * kM / 10 })
    for (const int64_t floor : { 8 * kM, 9 * kM }) { // a cellar two layers high, and one
        SCOPED_TRACE("floor " + std::to_string(floor) + ", lake " + std::to_string(lake));
        std::vector<swe::ColumnRock> rooms;
        for (const auto& [i, j] : kRoom) rooms.push_back({ i, j, { { 0, 4 * kM }, { 6 * kM, ground } } }); // opens the box
        std::vector<std::array<int, 2>> thin; // three columns west of it, rock between: roof from 10 to 10.4 m
        for (int j = 28; j <= 30; ++j)
            for (int i = 24; i <= 26; ++i) thin.push_back({ i, j });
        for (const auto& [i, j] : thin) rooms.push_back({ i, j, { { 0, floor }, { 10 * kM, ground } } });
        Config c = Cfg();
        c.tier.steadyCloseTicks = 100000; // the box stays open longer: the step is between its cells
        Site s(c, std::make_shared<FnSource>([&](int, int) { return Ground(ground, (int32_t)lake); }));
        s.update(32, 32);
        s.setColumns(swe::RockOf::Ground, rooms);
        for (int t = 0; t < 20; ++t) s.tick();
        auto kept = [&] { return s.totalUm() + s.ledger().evaporated - s.ledger().generated; };
        const int64_t all = kept();
        auto thinWater = [&] { int64_t n = 0; for (const auto& [i, j] : thin) n += s.cellarUm(i, j); return n; };
        auto columns = [&] { // the water's own sum, not the ledger's
            int64_t n = 0;
            for (int j = 0; j < 64; ++j)
                for (int i = 0; i < 64; ++i) n += s.waterUm(s.originX() + i, s.originY() + j);
            return n + s.ledger().evaporated; // the window's own columns: none is generated after `before`
        };
        const int64_t inside = floor == 8 * kM ? 63 * kM / 10 : 45 * kM / 10, over = 9 * kM;
        ASSERT_EQ(s.pourHeightUm(30, 30, 9 * kM / 2, inside), inside);
        ASSERT_TRUE(Boxed(s));
        for (int t = 0; t < 400; ++t) s.tick();
        for (const auto& [i, j] : thin) ASSERT_EQ(s.pourHeightUm(i, j, ground + 3 * kM / 10, over / 9), over / 9);
        for (int t = 0; t < 3; ++t) s.tick();
        ASSERT_GE(s.window()->boxAt(25 - s.originX(), 29 - s.originY()), 0) << "the box is over the thin roof";
        ASSERT_FALSE(s.window()->cellared(25 - s.originX(), 29 - s.originY()));
        const int64_t before = columns() + InRoom(s) + thinWater();
        ASSERT_EQ(s.pourHeightUm(25, 29, 9 * kM, inside), inside);
        EXPECT_EQ(columns() + InRoom(s) + thinWater(), before + inside);
        EXPECT_EQ(kept(), all + inside + over + inside);
        for (const auto& [i, j] : thin) EXPECT_EQ(s.window()->bedUm(i - s.originX(), j - s.originY()), ground) << i << ", " << j;
        // right after cellaring no cell holds more than its room, so the probe reads all the water (depth, not compressed)
        for (const auto& [i, j] : thin) {
            const int x = i - s.originX(), y = j - s.originY(), b = s.window()->boxAt(x, y);
            ASSERT_GE(b, 0);
            const swe::Cells& cc = *s.window()->cells(b);
            const int ci = x - s.window()->boxX(b), cj = y - s.window()->boxY(b);
            for (int k = (int)(floor / kM) + 1; k < cc.nz(); ++k)
                if (!cc.solid(ci, cj, k)) { EXPECT_LE(cc.fillUm(ci, cj, k), cc.openUm(ci, cj, k)) << i << ", " << j << " layer " << k; }
            EXPECT_EQ(s.window()->probe(x, y).depthUm, s.waterUm(i, j)) << i << ", " << j;
        }
        for (int t = 0; t < 1600; ++t) s.tick();
        // level with the water beside it. A cellar one layer high cannot give the roof a layer
        auto surf = [&](int i, int j) { return s.window()->probe(i - s.originX(), j - s.originY()).surfUm(); };
        if (floor == 8 * kM)
            for (const auto& [i, j] : thin) EXPECT_NEAR((double)surf(i, j), (double)surf(25, 33), (double)kM / 20) << i << ", " << j;
        if (lake == 0) { EXPECT_EQ(columns() + InRoom(s) + thinWater(), before + inside); } // (a lake leaves the window)
        EXPECT_EQ(kept(), all + inside + over + inside);
        EXPECT_EQ(InRoom(s), inside);
        EXPECT_EQ(thinWater(), inside);
        EXPECT_EQ(s.massErrorUm(), 0);
    }
}

// (#6584) A cellar whose new rock reaches the top, in a world that is rock everywhere else: the water it pushes out has
// nowhere to go, and is booked in full
TEST(S0Sites, ACellarsPushedOutWaterWithNowhereToGoIsBookedLost) {
    swe::Config c;
    c.nx = 32;
    c.ny = 16;
    swe::Hybrid h(c, swe::Config3{}, swe::Terrain3(32, 16, 8), swe::TierConfig{});
    std::vector<swe::ColumnRock> rock;
    for (int j = 0; j < 16; ++j)
        for (int i = 0; i < 32; ++i)
            if (i != 4 || j != 4) rock.push_back({ i, j, { { 0, 8 * kM } } });
    h.setColumns(rock);
    h.setDepthUm(4, 4, (int32_t)(6 * kM));
    ASSERT_TRUE(h.openCellarBoxes({ { 4, 4 } }));
    const int64_t before = h.totalUm();
    h.setCellar(4, 4, { { 4, 8 }, 0 }); // a room to 4 m, rock from there to the top
    const int64_t lost = h.takeRockLostUm();
    EXPECT_EQ(lost, 2 * kM);
    EXPECT_EQ(h.cellarUm(4, 4), 4 * kM);
    EXPECT_EQ(h.totalUm() + lost, before);
    EXPECT_EQ(h.massErrorUm(), 0);
}

// (#6568) Water on a cellar's roof stands level with the water beside it. The roof's top is between two layers: the box's
// cells had it at the whole one, the 2D bed at its own height, so a square step stood there while the box was open
TEST(S0Sites, WaterOnACellarsRoofStandsLevelWithTheWaterBesideIt) {
    using namespace cellar;
    for (const int64_t ground : { 104 * kM / 10, 106 * kM / 10 }) // the roof's top: a layer rounded down, and up
        for (const int64_t lake : { (int64_t)0, 3 * kM / 10 }) {
            SCOPED_TRACE("ground " + std::to_string(ground) + ", lake " + std::to_string(lake));
            std::vector<swe::ColumnRock> room;
            for (const auto& [i, j] : kRoom) room.push_back({ i, j, { { 0, 4 * kM }, { 6 * kM, ground } } });
            Config c = Cfg();
            c.tier.steadyCloseTicks = swe::TierConfig{}.steadyCloseTicks; // the game's
            const auto src = std::make_shared<FnSource>([&](int, int) { return Ground(ground, (int32_t)lake); });
            Site s(c, src);
            s.update(32, 32);
            s.setColumns(swe::RockOf::Ground, room);
            for (int t = 0; t < 20; ++t) s.tick();
            auto kept = [&] { return s.totalUm() + s.ledger().evaporated - s.ledger().generated; };
            const int64_t all = kept(), inside = 63 * kM / 10, over = 20 * kM;
            ASSERT_EQ(s.pourHeightUm(30, 30, 9 * kM / 2, inside), inside);
            for (int t = 0; t < 400; ++t) s.tick(); // at rest down there, then water on the ground over it
            ASSERT_EQ(s.pourHeightUm(29, 29, ground + 3 * kM / 10, over), over) << "on the ground over it";
            for (int t = 0; t < 40; ++t) s.tick();
            // the box's cells come back over the same roof: the motion is taken up, not dropped
            ASSERT_TRUE(Boxed(s));
            SaveFile file;
            {
                s0sites::SaveSite out(s, 1, 1);
                ASSERT_TRUE(s0save::Save(file.path, out));
            }
            Site b(c, src);
            {
                s0sites::SaveSite in(b, 1, 1);
                ASSERT_EQ(s0save::Load(file.path, in), s0save::Result::Ok);
            }
            b.setColumns(swe::RockOf::Ground, room);
            b.update(32, 32);
            ASSERT_EQ(b.window()->tickNo(), s.window()->tickNo()) << "the motion was restored";
            EXPECT_EQ(InRoom(b), inside);
            EXPECT_EQ(b.totalUm(), s.totalUm());
            EXPECT_EQ(b.massErrorUm(), 0);
            for (int t = 0; t < 1560; ++t) s.tick(); // 40 s after the pour
            auto surf = [&](int i, int j) { return s.window()->probe(i - s.originX(), j - s.originY()).surfUm(); };
            for (const auto& [i, j] : kRoom) {
                EXPECT_EQ(s.window()->bedUm(i - s.originX(), j - s.originY()), ground) << i << ", " << j;
                EXPECT_NEAR((double)surf(i, j), (double)surf(31, j), (double)kM / 20) << i << ", " << j;
                EXPECT_NEAR((double)surf(i, j), (double)surf(i, 27), (double)kM / 20) << i << ", " << j;
            }
            EXPECT_EQ(InRoom(s), inside);
            EXPECT_EQ(kept(), all + inside + over);
            EXPECT_EQ(s.massErrorUm(), 0);
        }
}

// (#6561) The same with no room for a 3D box: the cellar's water is held still, and a hole does not bring it up
TEST(S0Sites, AHoleIntoABoxlessWetCellarKeepsItsWaterDown) {
    using namespace cellar;
    Config c = Cfg();
    c.tier.maxCells3 = 1;
    const int64_t ground = 21 * kM / 2;
    std::vector<swe::ColumnRock> room;
    for (const auto& [i, j] : kRoom) room.push_back({ i, j, { { 0, 4 * kM }, { 6 * kM, ground } } });
    Site s(c, std::make_shared<FnSource>([&](int, int) { return Ground(ground); }));
    s.update(32, 32);
    s.setColumns(swe::RockOf::Ground, room);
    for (int t = 0; t < 20; ++t) s.tick();
    const int64_t held = 63 * kM / 10; // 0.7 m in the room's nine columns
    ASSERT_EQ(s.pourHeightUm(30, 30, 9 * kM / 2, held), held);
    for (int t = 0; t < 100; ++t) s.tick();
    ASSERT_FALSE(Boxed(s));
    const int64_t total = s.totalUm();
    s.setColumns(swe::RockOf::Ground, { { 30, 30, { { 0, 4 * kM } } } });
    for (int t = 0; t < 600; ++t) s.tick();
    int64_t down = 0;
    for (const auto& [i, j] : kRoom) down += s.waterUm(i, j) + s.cellarUm(i, j);
    EXPECT_EQ(down, held) << "all of it in the room";
    for (int i = 24; i < 36; ++i)
        for (int j = 24; j < 36; ++j)
            if (i < 28 || i > 30 || j < 28 || j > 30) { EXPECT_EQ(s.waterUm(i, j), 0) << "on the ground at " << i << ", " << j; }
    EXPECT_EQ(s.totalUm(), total);
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#6427) a cellar under ground that is not a whole layer, saved and loaded
TEST(S0Sites, ACellarAtHalfALayerSavesAndLoads) {
    using namespace cellar;
    const Config c = Cfg();
    const int64_t ground = 21 * kM / 2;
    std::vector<swe::ColumnRock> room;
    for (const auto& [i, j] : kRoom) room.push_back({ i, j, { { 0, 4 * kM }, { 6 * kM, ground } } });
    const auto src = std::make_shared<FnSource>([&](int, int) { return Ground(ground); });
    Site s(c, src);
    s.update(32, 32);
    s.setColumns(swe::RockOf::Ground, room);
    for (int t = 0; t < 20; ++t) s.tick();
    const int64_t held = 63 * kM / 10;
    ASSERT_EQ(s.pourHeightUm(30, 30, 9 * kM / 2, held), held);
    Settle(s);
    std::vector<int64_t> each;
    for (const auto& [i, j] : kRoom) each.push_back(s.cellarUm(i, j));
    ASSERT_EQ(InRoom(s), held);
    SaveFile file;
    {
        s0sites::SaveSite out(s, 1, 1);
        ASSERT_TRUE(s0save::Save(file.path, out));
    }
    Site b(c, src);
    {
        s0sites::SaveSite in(b, 1, 1);
        ASSERT_EQ(s0save::Load(file.path, in), s0save::Result::Ok);
    }
    b.setColumns(swe::RockOf::Ground, room);
    b.update(32, 32);
    for (int t = 0; t < 200; ++t) b.tick();
    for (size_t n = 0; n < kRoom.size(); ++n) {
        const auto [i, j] = kRoom[n];
        EXPECT_EQ(b.cellarUm(i, j), each[n]) << n;
        EXPECT_EQ(b.waterUm(i, j), 0) << "over the roof, " << n;
        EXPECT_EQ(b.window()->bedUm(i - b.originX(), j - b.originY()), s.window()->bedUm(i - s.originX(), j - s.originY())) << n;
    }
    EXPECT_EQ(b.totalUm(), s.totalUm());
    EXPECT_EQ(b.massErrorUm(), 0);
}

// (#6427) Cellar PR 1: a take is by the taker's height
TEST(S0Sites, ACellarUnderALakeIsTakenByHeight) {
    using namespace cellar;
    const Config c = Cfg();
    const auto src = std::make_shared<FnSource>([](int, int) { return Ground(10 * kM, (int32_t)(3 * kM)); });
    for (const bool boxed : { true, false }) {
        SCOPED_TRACE(boxed ? "box open" : "box closed");
        Site s(c, src);
        s.update(32, 32);
        s.setColumns(swe::RockOf::Ground, Room());
        for (int t = 0; t < 20; ++t) s.tick();
        ASSERT_EQ(s.pourHeightUm(30, 30, 9 * kM / 2, 3 * kM), 3 * kM);
        if (!boxed) Settle(s);
        ASSERT_EQ(Boxed(s), boxed);
        auto lake = [&](const Site& at) {
            int64_t um = 0;
            for (int i = 24; i < 36; ++i)
                for (int j = 24; j < 36; ++j) um += at.waterUm(i, j);
            return um;
        };
        const int64_t over = lake(s), total = s.totalUm();
        // under the roof, with a reach that goes far past it: the cellar's water, none of the lake's
        ASSERT_EQ(s.takeHeightUm(29.5f, 29.5f, 4.5f, 8.0f, kM), kM);
        EXPECT_EQ(InRoom(s), 2 * kM);
        EXPECT_EQ(lake(s), over);
        EXPECT_EQ(s.totalUm(), total - kM);
        EXPECT_EQ(s.massErrorUm(), 0);
        // over the roof, with a reach that goes far under it: the lake's, none of the cellar's
        ASSERT_EQ(s.takeHeightUm(29.5f, 29.5f, 10.5f, 8.0f, kM), kM);
        EXPECT_EQ(InRoom(s), 2 * kM);
        EXPECT_EQ(lake(s), over - kM);
        EXPECT_EQ(s.massErrorUm(), 0);
        // the rest comes along over a window move and a load
        s.update(100, 32);
        s.update(32, 32);
        SaveFile file;
        {
            s0sites::SaveSite out(s, 1, 1);
            ASSERT_TRUE(s0save::Save(file.path, out));
        }
        Site b(c, src);
        {
            s0sites::SaveSite in(b, 1, 1);
            ASSERT_EQ(s0save::Load(file.path, in), s0save::Result::Ok);
        }
        b.setColumns(swe::RockOf::Ground, Room());
        b.update(32, 32);
        for (int t = 0; t < 20; ++t) b.tick();
        ASSERT_EQ(InRoom(b), 2 * kM);
        const int64_t after = lake(b), held = b.totalUm();
        EXPECT_EQ(b.takeHeightUm(29.5f, 29.5f, 4.5f, 8.0f, 9 * kM), 2 * kM) << "all there is down here";
        EXPECT_EQ(InRoom(b), 0);
        EXPECT_EQ(b.takeHeightUm(29.5f, 29.5f, 4.5f, 8.0f, 9 * kM), 0) << "an empty cellar gives nothing of the lake";
        EXPECT_NEAR((double)lake(b), (double)after, (double)kM / 100);
        EXPECT_EQ(b.totalUm(), held - 2 * kM);
        EXPECT_EQ(b.massErrorUm(), 0);
        for (int t = 0; t < 400; ++t) b.tick();
        EXPECT_EQ(b.massErrorUm(), 0);
        // and it takes water again
        ASSERT_EQ(b.pourHeightUm(30, 30, 9 * kM / 2, kM), kM);
        EXPECT_EQ(InRoom(b), kM);
        EXPECT_EQ(b.massErrorUm(), 0);
    }
}

// Under dry ground the water is the column's own, on the cellar's floor: still not drawn from over the roof
TEST(S0Sites, ADryGroundCellarIsNotTakenThroughItsRoof) {
    using namespace cellar;
    const Config c = Cfg();
    const auto src = std::make_shared<FnSource>([](int, int) { return Ground(10 * kM); });
    Site s(c, src);
    s.update(32, 32);
    s.setColumns(swe::RockOf::Ground, Room());
    for (int t = 0; t < 20; ++t) s.tick();
    ASSERT_EQ(s.pourHeightUm(29, 29, 9 * kM / 2, 2 * kM), 2 * kM);
    for (int t = 0; t < 200; ++t) s.tick();
    const int64_t total = s.totalUm();
    EXPECT_EQ(s.takeHeightUm(29.5f, 29.5f, 10.5f, 8.0f, 9 * kM), 0) << "from the ground over it";
    EXPECT_EQ(s.takeHeightUm(33.5f, 29.5f, 4.5f, 8.0f, 9 * kM), 0) << "from inside the rock beside it";
    EXPECT_EQ(s.totalUm(), total);
    EXPECT_EQ(s.takeHeightUm(29.5f, 29.5f, 4.5f, 8.0f, 9 * kM, 9 * kM), 0) << "less than the least asked for";
    EXPECT_EQ(s.takeHeightUm(29.5f, 29.5f, 4.5f, 8.0f, 9 * kM), 2 * kM);
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#6547) a take from a higher room reaches a lower sump next door: the straight line clips the
// taker's own floor edge, so the line is tested level first, then down. Rock in the level leg,
// or a lid over the sump, still gives nothing.
TEST(S0Sites, ACellarTakeReachesALowerSumpNextDoor) {
    using namespace cellar;
    const Config c = Cfg();
    const auto src = std::make_shared<FnSource>([](int, int) { return Ground(10 * kM); });
    // taker room 5 to 7 m in column (29, 29); sump room 3 to 6 m in (30, 29), water to 4 m
    const std::vector<swe::ColumnRock> dug = {
        { 29, 29, { { 0, 5 * kM }, { 7 * kM, 10 * kM } } },
        { 30, 29, { { 0, 3 * kM }, { 6 * kM, 10 * kM } } },
    };
    Site s(c, src);
    s.update(32, 32);
    s.setColumns(swe::RockOf::Ground, dug);
    for (int t = 0; t < 20; ++t) s.tick();
    ASSERT_EQ(s.pourHeightUm(30, 29, 9 * kM / 2, kM), kM);
    ASSERT_EQ(s.cellarUm(30, 29), kM);
    EXPECT_EQ(s.takeHeightUm(29.5f, 29.5f, 5.5f, 8.0f, kM), kM) << "level, then down, over the floor edge";
    EXPECT_EQ(s.cellarUm(30, 29), 0);
    EXPECT_EQ(s.massErrorUm(), 0);

    // rock between the rooms in the level leg: a solid column (30, 29), sump two columns over
    const std::vector<swe::ColumnRock> blocked = {
        { 29, 29, { { 0, 5 * kM }, { 7 * kM, 10 * kM } } },
        { 30, 29, { { 0, 10 * kM } } },
        { 31, 29, { { 0, 3 * kM }, { 6 * kM, 10 * kM } } },
    };
    Site b(c, src);
    b.update(32, 32);
    b.setColumns(swe::RockOf::Ground, blocked);
    for (int t = 0; t < 20; ++t) b.tick();
    ASSERT_EQ(b.pourHeightUm(31, 29, 9 * kM / 2, kM), kM);
    ASSERT_EQ(b.cellarUm(31, 29), kM);
    EXPECT_EQ(b.takeHeightUm(29.5f, 29.5f, 5.5f, 8.0f, kM), 0) << "rock in the level leg";
    EXPECT_EQ(b.cellarUm(31, 29), kM);
    EXPECT_EQ(b.massErrorUm(), 0);

    // a lid over the sump: rock from 4.2 m up in the sump column, water to 4 m under it
    const std::vector<swe::ColumnRock> lidded = {
        { 29, 29, { { 0, 5 * kM }, { 7 * kM, 10 * kM } } },
        { 30, 29, { { 0, 3 * kM }, { 42 * kM / 10, 10 * kM } } },
    };
    Site l(c, src);
    l.update(32, 32);
    l.setColumns(swe::RockOf::Ground, lidded);
    for (int t = 0; t < 20; ++t) l.tick();
    ASSERT_EQ(l.pourHeightUm(30, 29, 7 * kM / 2, kM), kM);
    ASSERT_EQ(l.cellarUm(30, 29), kM);
    EXPECT_EQ(l.takeHeightUm(29.5f, 29.5f, 5.5f, 8.0f, kM), 0) << "the lid is in the level leg";
    EXPECT_EQ(l.cellarUm(30, 29), kM);
    EXPECT_EQ(l.massErrorUm(), 0);
}

// (#6547) a tunnel sloping down in steps: the straight line drops under the middle column's
// low roof (5.2 m), but the level leg at the taker's height (5.5 m) hits that roof. The
// straight line alone must still take.
TEST(S0Sites, ACellarTakeDownASlopingTunnelUsesTheStraightLine) {
    using namespace cellar;
    const Config c = Cfg();
    const auto src = std::make_shared<FnSource>([](int, int) { return Ground(10 * kM); });
    const std::vector<swe::ColumnRock> dug = {
        { 29, 29, { { 0, 4 * kM }, { 7 * kM, 10 * kM } } },
        { 30, 29, { { 0, 3 * kM }, { 52 * kM / 10, 10 * kM } } },
        { 31, 29, { { 0, 3 * kM }, { 6 * kM, 10 * kM } } },
    };
    Site s(c, src);
    s.update(32, 32);
    s.setColumns(swe::RockOf::Ground, dug);
    for (int t = 0; t < 20; ++t) s.tick();
    ASSERT_EQ(s.pourHeightUm(31, 29, 9 * kM / 2, kM), kM);
    ASSERT_EQ(s.cellarUm(31, 29), kM);
    EXPECT_EQ(s.takeHeightUm(29.5f, 29.5f, 5.5f, 8.0f, kM), kM) << "straight line down the slope";
    EXPECT_EQ(s.cellarUm(31, 29), 0);
    EXPECT_EQ(s.massErrorUm(), 0);
}

// An edit takes room from a cellar: the rest of the cavity has the water before the ground over it
TEST(S0Sites, AnEditInACellarKeepsItsWaterUnderTheRoof) {
    using namespace cellar;
    const std::vector<swe::ColumnRock> raised = { { 30, 30, { { 0, 5 * kM }, { 6 * kM, 10 * kM } } } };
    const std::vector<swe::ColumnRock> filled = { { 30, 30, { { 0, 10 * kM } } } };
    for (const bool away : { false, true })
        for (const auto& edit : { raised, filled }) {
            SCOPED_TRACE((away ? std::string("away, ") : std::string()) + (&edit == &raised ? "raised" : "filled"));
            Site s(Cfg(), std::make_shared<FnSource>([](int, int) { return Ground(10 * kM); }));
            s.update(32, 32);
            s.setColumns(swe::RockOf::Ground, Room());
            ASSERT_EQ(s.pourHeightUm(30, 30, 9 * kM / 2, 4 * kM), 4 * kM);
            ASSERT_EQ(s.cellarUm(30, 30), 2 * kM) << "full";
            if (away) s.update(100, 32);
            s.setColumns(swe::RockOf::Ground, edit);
            if (away) s.update(32, 32);
            EXPECT_EQ(InRoom(s), 4 * kM);
            for (const auto& [i, j] : kRoom) EXPECT_EQ(s.waterUm(i, j), 0) << i << ", " << j;
            EXPECT_EQ(s.massErrorUm(), 0);
        }
}

// A full cellar has nowhere else: the rest comes up, counted
TEST(S0Sites, AFullCellarSqueezedByAnEditLosesNoWater) {
    using namespace cellar;
    Site s(Cfg(), std::make_shared<FnSource>([](int, int) { return Ground(10 * kM); }));
    s.update(32, 32);
    s.setColumns(swe::RockOf::Ground, Room());
    ASSERT_EQ(s.pourHeightUm(30, 30, 9 * kM / 2, 18 * kM), 18 * kM);
    s.setColumns(swe::RockOf::Ground, { { 30, 30, { { 0, 10 * kM } } } });
    EXPECT_EQ(InRoom(s), 16 * kM);
    EXPECT_EQ(s.waterUm(30, 30), 2 * kM);
    EXPECT_EQ(s.massErrorUm(), 0);
}

// No room under the roof or over it: counted as gone, once
TEST(S0Sites, CellarWaterWithNoColumnToTakeItIsCountedOnce) {
    using namespace cellar;
    Site s(Cfg(), std::make_shared<FnSource>([](int, int) { return Ground(10 * kM); }));
    s.update(32, 32);
    s.setColumns(swe::RockOf::Ground, { { 28, 28, { { 0, 4 * kM }, { 6 * kM, 10 * kM } } } });
    ASSERT_EQ(s.pourHeightUm(28, 28, 9 * kM / 2, 2 * kM), 2 * kM);
    ASSERT_GT(s.pourHeightUm(28, 28, 102 * kM / 10, INT32_MAX), 0);
    ASSERT_EQ(s.waterUm(28, 28), INT32_MAX);
    s.setColumns(swe::RockOf::Ground, { { 28, 28, { { 0, 10 * kM } } } });
    EXPECT_EQ(s.ledger().evaporated, 2 * kM);
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#6552) A room open to the sky through a shaft is no cellar: a pour into a column under its roof takes what fits there
TEST(S0Sites, APourUnderARoofTakesOnlyWhatFits) {
    using namespace cellar;
    Site s(Cfg(), std::make_shared<FnSource>([](int, int) { return Ground(10 * kM); }));
    s.update(32, 32);
    std::vector<swe::ColumnRock> dug = Room();
    dug.push_back({ 31, 29, { { 0, 4 * kM } } });
    s.setColumns(swe::RockOf::Ground, dug);
    ASSERT_TRUE(s.cellarGaps().empty()) << "open to the sky";
    ASSERT_EQ(s.window()->bedUm(29, 29), 4 * kM);
    const int64_t all = s.totalUm();
    EXPECT_EQ(s.pourHeightUm(29, 29, 9 * kM / 2, 9 * kM), 2 * kM) << "floor to roof";
    EXPECT_EQ(s.pourHeightUm(29, 29, 9 * kM / 2, kM), 0) << "full";
    EXPECT_EQ(s.pourUm(29, 29, kM), 0);
    EXPECT_EQ(s.waterUm(29, 29), 2 * kM);
    EXPECT_EQ(s.countedUm(29, 29), 0);
    EXPECT_EQ(s.totalUm(), all + 2 * kM);
    EXPECT_EQ(s.massErrorUm(), 0);
    EXPECT_EQ(s.pourUm(50, 50, 50 * kM), 50 * kM) << "in the open, as before";
    EXPECT_EQ(s.massErrorUm(), 0);
}

// Two rooms one over the other, water in the lower: opening the upper one destroys none of it and leaves the lower room
TEST(S0Sites, AWetRoomUnderARoomIsNotFilledWithRock) {
    using namespace cellar;
    for (const int64_t deep : { kM, 2 * kM }) {
        SCOPED_TRACE(deep);
        Site s(Cfg(), std::make_shared<FnSource>([](int, int) { return Ground(10 * kM); }));
        s.update(32, 32);
        std::vector<swe::ColumnRock> pit, stacked;
        for (const auto& [i, j] : kRoom) {
            pit.push_back({ i, j, { { 0, 2 * kM } } });
            stacked.push_back({ i, j, { { 0, 2 * kM }, { 4 * kM, 6 * kM }, { 8 * kM, 10 * kM } } });
        }
        s.setColumns(swe::RockOf::Ground, pit);
        for (const auto& [i, j] : kRoom) ASSERT_EQ(s.pourUm(i, j, deep), deep);
        s.setColumns(swe::RockOf::Ground, stacked);
        for (int t = 0; t < 40; ++t) s.tick();
        const int64_t all = s.totalUm() + s.ledger().evaporated;
        const int64_t put = s.pourHeightUm(29, 29, 102 * kM / 10, kM);
        for (int t = 0; t < 40; ++t) s.tick();
        EXPECT_EQ(s.totalUm() + s.ledger().evaporated, all + put);
        for (const auto& [i, j] : kRoom) EXPECT_EQ(s.window()->bedUm(i, j), 2 * kM) << i << ", " << j;
        EXPECT_EQ(s.massErrorUm(), 0);
    }
}

// (#6427) 3 m over a mine: saved before the dig, dug while the window is away, and saved after the dig
TEST(S0Sites, ThreeMetresOverAMineAfterALoadOrADigFarAway) {
    Config c = Small();
    c.layers = 64;
    const auto src = std::make_shared<FnSource>([](int, int) { return Ground(10 * kM, (int32_t)(3 * kM)); });
    const std::vector<swe::ColumnRock> dug{ { 30, 30, { { 0, 4 * kM }, { 6 * kM, 10 * kM } } } };
    auto same = [&](Site& at, const char* when) {
        SCOPED_TRACE(when);
        for (int t = 0; t < 200; ++t) at.tick();
        EXPECT_EQ(at.waterUm(30, 30), 3 * kM);
        EXPECT_EQ(at.waterUm(29, 30), 3 * kM);
        EXPECT_EQ(at.window()->bedUm(30 - at.originX(), 30 - at.originY()), 10 * kM);
        EXPECT_EQ(at.massErrorUm(), 0);
    };
    SaveFile file;
    auto load = [&](Site& from, Site& into) {
        s0sites::SaveSite out(from, 1, 1), in(into, 1, 1);
        ASSERT_TRUE(s0save::Save(file.path, out));
        ASSERT_EQ(s0save::Load(file.path, in), s0save::Result::Ok);
        into.setColumns(swe::RockOf::Ground, dug); // the rock is not in the water's save
        into.update(32, 32);
        ASSERT_NE(into.window(), nullptr);
    };
    {
        SCOPED_TRACE("saved before the dig");
        Site s(c, src), b(c, src);
        s.update(32, 32);
        s.pourUm(30, 30, 0);
        load(s, b);
        same(b, "loaded, the mine dug since");
    }
    {
        SCOPED_TRACE("dug while the window is away");
        Site s(c, src);
        s.update(32, 32);
        s.update(100, 32);
        ASSERT_EQ(s.originX(), 64);
        s.setColumns(swe::RockOf::Ground, dug);
        s.update(32, 32);
        same(s, "back");
    }
    Site s(c, src), b(c, src);
    s.update(32, 32);
    s.setColumns(swe::RockOf::Ground, dug);
    same(s, "live");
    load(s, b);
    same(b, "loaded");
    const int64_t total = b.totalUm();
    b.setColumns(swe::RockOf::Ground, { { 30, 30, { { 0, 4 * kM } } } });
    for (int t = 0; t < 200; ++t) b.tick();
    EXPECT_GT(b.waterUm(30, 30), 4 * kM); // the hole takes water in
    EXPECT_EQ(b.totalUm(), total);
    EXPECT_EQ(b.massErrorUm(), 0);
}

// (#6427) 40 m of water raises the floor to 24 m. A roof the floor would cut through, starting under it and ending over it, is
// buried whole: the floor stands on its top and the column keeps its water
TEST(S0Sites, ARoofSpanTheFloorCutsThroughIsBuried) {
    Config c = Small();
    c.layers = 64;
    const auto src = std::make_shared<FnSource>([](int, int) { return Ground(10 * kM, (int32_t)(40 * kM)); });
    const std::vector<swe::ColumnRock> deck{ { 30, 30, { { 0, 10 * kM }, { 20 * kM, 28 * kM } } } };
    for (const bool early : { false, true }) {
        SCOPED_TRACE(early);
        Site s(c, src);
        if (early) s.setColumns(swe::RockOf::Ground, deck);
        s.update(32, 32);
        if (!early) s.setColumns(swe::RockOf::Ground, deck);
        const int64_t water = s.waterUm(30, 30);
        // live the floor stands on its top; built with the deck there already it is raised again for the depth over that
        const int64_t bed = (early ? 42 : 28) * kM;
        EXPECT_EQ(s.window()->bedUm(30, 30), bed);
        for (int t = 0; t < 200; ++t) s.tick();
        const int64_t stood = s.waterUm(30, 30), total = s.totalUm();
        s.update(100, 32);
        s.update(32, 32);
        EXPECT_GE(s.window()->bedUm(30, 30), 28 * kM);
        EXPECT_EQ(s.waterUm(30, 30), stood);
        EXPECT_GE(s.totalUm(), total); // the columns the far window visited came with their own
        EXPECT_EQ(s.massErrorUm(), 0);
        printf("deck %d: column water %lld um before, %lld after\n", (int)early, (long long)water, (long long)stood);
    }
}

// (#6427) The same mine, dug before the window's source sampled it (a load): it shows as the column's own roof
TEST(S0Sites, ARoofedMineInTheSourceStaysBuried) {
    Config c = Small();
    c.layers = 64;
    Site s(c, std::make_shared<FnSource>([](int i, int j) {
        if (i != 30 || j != 30) return Ground(10 * kM, (int32_t)(3 * kM));
        Column mine = Ground(4 * kM, (int32_t)(3 * kM));
        mine.roofK0 = 6;
        mine.roofK1 = 10;
        mine.cutUm = (int32_t)(6 * kM);
        mine.naturalDepthUm = (int32_t)(3 * kM);
        return mine;
    }));
    s.update(32, 32);
    auto same = [&](const char* when) {
        SCOPED_TRACE(when);
        for (int t = 0; t < 200; ++t) s.tick();
        EXPECT_EQ(s.waterUm(30, 30), 3 * kM);
        EXPECT_EQ(s.waterUm(29, 30), 3 * kM);
        EXPECT_EQ(s.window()->bedUm(30 - s.originX(), 30 - s.originY()), 10 * kM);
        EXPECT_EQ(s.massErrorUm(), 0);
    };
    same("first visit");
    s.update(100, 32);
    s.update(32, 32);
    same("after the window left and came back");
}

TEST(S0Sites, AColumnDepthBeyondAnythingPossibleAlarms) {
    Config c = Small();
    c.layers = 64;
    Site lake(c, std::make_shared<FnSource>([](int, int) { return Ground(0, (int32_t)(40 * kM)); }));
    lake.update(32, 32);
    for (int t = 0; t < 80; ++t) lake.tick();
    EXPECT_FALSE(lake.depthAlarmed());
    Site s(c, std::make_shared<FnSource>([](int, int) { return Ground(0, (int32_t)(1500 * kM)); }));
    EXPECT_NONFATAL_FAILURE(s.update(32, 32), "a column holds");
    for (int t = 0; t < 80; ++t) s.tick(); // once
    EXPECT_TRUE(s.depthAlarmed());
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#6427) A tunnel dug from a lake's side into its bank: its far end alone is closed, and ground; dug through to the lake it
// opens from the side and takes water, live and after the window left and came back
TEST(S0Sites, ASideOpenTunnelUnderWaterFills) {
    Config c = Small();
    c.layers = 64;
    Site s(c, std::make_shared<FnSource>([](int i, int) { return i < 30 ? Ground(2 * kM, (int32_t)(8 * kM)) : Ground(7 * kM, (int32_t)(3 * kM)); }));
    s.update(32, 32);
    auto tunnel = [](int i) { return swe::ColumnRock{ i, 30, { { 0, 3 * kM }, { 5 * kM, 7 * kM } } }; };
    s.setColumns(swe::RockOf::Ground, { tunnel(31), tunnel(32) });
    for (int t = 0; t < 200; ++t) s.tick();
    ASSERT_EQ(s.window()->bedUm(31 - s.originX(), 30 - s.originY()), 7 * kM);
    s.setColumns(swe::RockOf::Ground, { tunnel(30) });
    auto filled = [&](const char* when) {
        SCOPED_TRACE(when);
        for (int i = 30; i <= 32; ++i) {
            EXPECT_EQ(s.window()->bedUm(i - s.originX(), 30 - s.originY()), 3 * kM) << i;
            EXPECT_GT(s.waterUm(i, 30), 4 * kM) << i; // 3 m over the roof, and the tunnel's
        }
        EXPECT_EQ(s.massErrorUm(), 0);
    };
    for (int t = 0; t < 600; ++t) s.tick();
    filled("live");
    const int64_t total = s.totalUm();
    s.update(100, 32);
    ASSERT_EQ(s.originX(), 64);
    s.update(32, 32);
    for (int t = 0; t < 200; ++t) s.tick();
    filled("after the window left and came back");
    EXPECT_GE(s.totalUm(), total);
}

// (#6427) A closed cavity under a lake is ground; a tunnel dug into it from a shaft in the lake bed opens all of it
TEST(S0Sites, ABuriedCavityOpensWhenDugInto) {
    Config c = Small();
    c.layers = 64;
    Site s(c, std::make_shared<FnSource>([](int, int) { return Ground(10 * kM, (int32_t)(3 * kM)); }));
    s.update(32, 32);
    const std::vector<swe::SolidSpan> mine{ { 0, 4 * kM }, { 6 * kM, 10 * kM } };
    s.setColumns(swe::RockOf::Ground, { { 30, 30, mine }, { 31, 30, mine } });
    for (int t = 0; t < 200; ++t) s.tick();
    ASSERT_EQ(s.window()->bedUm(31, 30), 10 * kM);
    const int64_t total = s.totalUm();
    s.setColumns(swe::RockOf::Ground, { { 29, 30, { { 0, 4 * kM } } } });
    for (int t = 0; t < 600; ++t) s.tick();
    EXPECT_LT(s.window()->bedUm(31 - s.originX(), 30 - s.originY()), 10 * kM);
    EXPECT_GT(s.waterUm(31, 30), 3 * kM + kM);
    EXPECT_EQ(s.totalUm(), total);
    EXPECT_EQ(s.massErrorUm(), 0);
}

TEST(S0Sites, WaterOrRockChangedBeforeTheFirstUpdateLoadsAtRest) {
    Sloshing a;
    ExpectLoads(a, s0save::kVersion, a.with(a.motion), false, 100, 100, [](Site& b) {
        const int64_t put = b.pourUm(95, 97, 500000); // a column the file holds
        EXPECT_EQ(put, 500000);
        return put;
    });
    ExpectLoads(a, s0save::kVersion, a.with(a.motion), false, 100, 100, [](Site& b) {
        const int64_t got = b.takeUm(95, 97, 500000);
        EXPECT_GT(got, 0);
        return -got;
    });
    ExpectLoads(a, s0save::kVersion, a.with(a.motion), false, 100, 100, [](Site& b) {
        b.setColumns(swe::RockOf::Ground, { { 80, 100, { { 0, 4 * kM } } } }); // a dry column dug a metre down
        return (int64_t)0;
    });
}

// (#6504) The lake with a slab of rock, 4 x 4 m at 18..19 m, set into it: water over and under a lid, deep enough that the
// floor under it is raised while it moves
std::function<Column(int, int)> LidLake() {
    return [](int i, int j) { return InLake(i, j) ? Ground(kM, 35900000) : Ground(41 * kM); };
}
Config LidCfg() {
    Config c = Tall(36);
    c.capUm = 40 * kM;
    return c;
}
std::vector<swe::ColumnRock> LidSlab() {
    std::vector<swe::ColumnRock> slab;
    for (int j = 24; j < 28; ++j)
        for (int i = 24; i < 28; ++i) slab.push_back({ i, j, { { 0, kM }, { 18 * kM, 19 * kM } } });
    return slab;
}
// a mine beside it as dug at run time: two shafts through the lake bed (here 21 m) and the gallery between them, 4..7 m
constexpr int64_t kMineBed = 21 * kM;
bool InMine(int i, int j) { return i >= 26 && i < 38 && j >= 30 && j < 33; }
bool InShaft(int i, int j) { return InMine(i, j) && (i < 28 || i >= 36); }
std::vector<swe::ColumnRock> Mine() {
    std::vector<swe::ColumnRock> dug;
    for (int j = 30; j < 33; ++j)
        for (int i = 26; i < 38; ++i)
            dug.push_back({ i, j, InShaft(i, j) ? std::vector<swe::SolidSpan>{ { 0, 4 * kM } }
                                                : std::vector<swe::SolidSpan>{ { 0, 4 * kM }, { 7 * kM, kMineBed } } });
    return dug;
}
Column MineLake(int i, int j, bool dug) {
    if (!InLake(i, j)) return Ground(41 * kM);
    if (!dug || !InMine(i, j)) return Ground(kMineBed, (int32_t)(15900000));
    Column c = Ground(4 * kM, 15900000 + (int32_t)(kMineBed - 4 * kM)); // as the source has it after a load (s0source)
    c.cutUm = (int32_t)(kMineBed - 4 * kM);
    c.naturalDepthUm = 15900000;
    if (!InShaft(i, j)) { c.roofK0 = 7; c.roofK1 = (int16_t)(kMineBed / kM); }
    return c;
}
// the water squeezed into cells over what they hold, and the fullest cell
std::pair<int64_t, int64_t> Squeezed(const Site& s) {
    const swe::Hybrid& w = *s.window();
    int64_t sum = 0, top = 0;
    for (int b = 0; b < w.boxCount(); ++b) {
        const swe::Cells& c = *w.cells(b);
        for (int k = 0; k < c.nz(); ++k)
            for (int j = 0; j < c.ny(); ++j)
                for (int i = 0; i < c.nx(); ++i) {
                    if (c.solid(i, j, k)) continue;
                    sum += std::max<int64_t>(0, c.fillUm(i, j, k) - c.openUm(i, j, k));
                    top = std::max<int64_t>(top, c.fillUm(i, j, k));
                }
    }
    return { sum, top };
}

// A rebuild for new floors squeezes no water that was not squeezed before it, and loses none
TEST(S0Sites, ARebuildUnderALidSqueezesNoWater) {
    const Config c = LidCfg();
    Site s(c, std::make_shared<FnSource>(LidLake()));
    s.update(32, 32);
    for (int t = 0; t < 40; ++t) s.tick();
    s.setColumns(swe::RockOf::Ground, LidSlab());
    const int64_t total = s.totalUm();
    for (int t = 0; t < 400; ++t) {
        const auto was = Squeezed(s);
        const int built = s.rebuilds();
        s.update(32, 32);
        if (s.rebuilds() != built) {
            const auto now = Squeezed(s);
            EXPECT_LE(now.first, was.first) << "tick " << t;
            EXPECT_LE(now.second, was.second) << "tick " << t;
        }
        s.tick();
        ASSERT_EQ(s.totalUm(), total) << "tick " << t;
        ASSERT_EQ(s.massErrorUm(), 0) << "tick " << t;
    }
    EXPECT_GT(s.rebuilds(), 0) << "the case needs a rebuild";
}

// A save in the middle of such an event, the rock back first as the body's edits are: the same state, and it steps on the same
void ExpectSameAfterLoad(Site& s, const std::shared_ptr<FnSource>& src, const std::function<void(Site&)>& resend = {}) {
    SaveFile file;
    s0sites::SaveSite from(s, 1, 1);
    ASSERT_TRUE(s0save::Save(file.path, from));
    Site l(s.config(), src);
    s0sites::SaveSite into(l, 1, 1);
    ASSERT_EQ(s0save::Load(file.path, into), s0save::Result::Ok);
    if (resend) resend(l);
    l.update(32, 32);
    ASSERT_NE(l.window(), nullptr);
    ASSERT_EQ(l.window()->tickNo(), s.window()->tickNo()) << "the motion was restored";
    EXPECT_EQ(l.window()->stateHash(), s.window()->stateHash());
    EXPECT_EQ(l.totalUm(), s.totalUm());
    for (int t = 0; t < 100; ++t) {
        for (Site* a : { &s, &l }) { a->update(32, 32); a->tick(); }
        ASSERT_EQ(l.window()->stateHash(), s.window()->stateHash()) << "tick " << t;
        ASSERT_EQ(l.massErrorUm(), 0);
    }
}
TEST(S0Sites, ASaveWhileWaterMovesUnderASlabLoadsTheSame) {
    for (const int ticks : { 2, 30, 100 }) { // before, about at and after the first rebuilds
        SCOPED_TRACE(ticks);
        auto src = std::make_shared<FnSource>(LidLake());
        Site s(LidCfg(), src);
        s.update(32, 32);
        for (int t = 0; t < 40; ++t) s.tick();
        s.setColumns(swe::RockOf::Parts, LidSlab());
        for (int t = 0; t < ticks; ++t) { s.update(32, 32); s.tick(); }
        ExpectSameAfterLoad(s, src, [](Site& l) { l.setColumns(swe::RockOf::Parts, LidSlab()); });
    }
}
// (#6562) The same with so much water over the gallery that its floor stands over the thin roof: after a load the mine is the
// source's, and the roof is buried as it was
TEST(S0Sites, ASaveWithAFloorOverAMineRoofLoadsTheSame) {
    constexpr int64_t bed = 14 * kM, roof0 = 7 * kM, roof1 = 10 * kM;
    auto lake = [](bool dug) {
        return [dug](int i, int j) {
            if (!InLake(i, j)) return Ground(41 * kM);
            if (!dug || !InMine(i, j)) return Ground(bed, 22900000);
            Column c = Ground(4 * kM, 22900000 + (int32_t)(bed - 4 * kM));
            c.cutUm = (int32_t)(bed - 4 * kM);
            c.naturalDepthUm = 22900000;
            if (!InShaft(i, j)) { c.roofK0 = (int16_t)(roof0 / kM); c.roofK1 = (int16_t)(roof1 / kM); }
            return c;
        };
    };
    std::vector<swe::ColumnRock> dug;
    for (int j = 30; j < 33; ++j)
        for (int i = 26; i < 38; ++i)
            dug.push_back({ i, j, InShaft(i, j) ? std::vector<swe::SolidSpan>{ { 0, 4 * kM } }
                                                : std::vector<swe::SolidSpan>{ { 0, 4 * kM }, { roof0, roof1 } } });
    bool buried = false;
    for (const int ticks : { 2, 30, 100, 200 }) {
        SCOPED_TRACE(ticks);
        Config c = Tall(36);
        c.capUm = 24 * kM;
        Site s(c, std::make_shared<FnSource>(lake(false)));
        s.update(32, 32);
        for (int t = 0; t < 40; ++t) s.tick();
        s.setColumns(swe::RockOf::Ground, dug);
        for (int t = 0; t < ticks; ++t) { s.update(32, 32); s.tick(); }
        s.update(32, 32);
        for (int j = 30; j < 33; ++j)
            for (int i = 28; i < 36; ++i) buried = buried || s.window()->bedUm(i, j) > roof1;
        ExpectSameAfterLoad(s, std::make_shared<FnSource>(lake(true)));
    }
    EXPECT_TRUE(buried) << "the case needs a floor over the roof";
}

// (#6562) The slab set into the lake since the save: the motion does not fit, so the water starts at rest, on both sides of the
// slab, and none of it is squeezed under it
TEST(S0Sites, ASaveWithASlabLoadsAtRestOnBothSidesOfIt) {
    Site s(LidCfg(), std::make_shared<FnSource>(LidLake()));
    s.update(32, 32);
    for (int t = 0; t < 40; ++t) s.tick();
    SaveFile file;
    s0sites::SaveSite from(s, 1, 1);
    ASSERT_TRUE(s0save::Save(file.path, from));
    auto src = std::make_shared<FnSource>(LidLake());
    auto resend = [](Site& a) { a.setColumns(swe::RockOf::Parts, LidSlab()); };
    auto load = [&] {
        auto l = std::make_unique<Site>(s.config(), src);
        s0sites::SaveSite into(*l, 1, 1);
        EXPECT_EQ(s0save::Load(file.path, into), s0save::Result::Ok);
        resend(*l);
        for (int n = 0; n < 4 && !l->window(); ++n) l->update(32, 32);
        return l;
    };
    const auto at = load(), other = load();
    Site& l = *at;
    ASSERT_NE(l.window(), nullptr);
    ASSERT_EQ(l.window()->tickNo(), 0) << "the case needs a load at rest";
    ASSERT_LT(l.window()->boxAt(25, 25), 0) << "and a save before the slab's columns have a box";
    EXPECT_EQ(l.totalUm(), s.totalUm());
    EXPECT_EQ(l.massErrorUm(), 0);
    ExpectSameAfterLoad(*other, src, resend);
    // still water needs no box: rock beside the slab opens one
    l.setColumns(swe::RockOf::Parts, { { 28, 25, { { 0, kM }, { 18 * kM, 19 * kM } } } });
    int boxed = 0;
    while (boxed < 100 && l.window()->boxAt(25, 25) < 0) { l.update(32, 32); l.tick(); ++boxed; }
    ASSERT_LT(boxed, 100);
    EXPECT_LT(Squeezed(l).second, 2 * kM) << "17 m of water over the slab are not in the cells under it";
    for (int j = 24; j < 28; ++j)
        for (int i = 24; i < 28; ++i) {
            const int b = l.window()->boxAt(i, j);
            ASSERT_GE(b, 0) << "a column with a lid";
            const swe::Cells& c = *l.window()->cells(b);
            const int x = i - l.window()->boxX(b), y = j - l.window()->boxY(b);
            EXPECT_GE(c.fillUm(x, y, 17), c.openUm(x, y, 17)) << "full up to the slab";
            EXPECT_EQ(c.fillUm(x, y, 18), 0) << "none in it";
            EXPECT_GT(c.fillUm(x, y, 19), 0) << "and the rest over it";
        }
    for (int t = 0; t < 100; ++t) { l.update(32, 32); l.tick(); ASSERT_EQ(l.massErrorUm(), 0); }
}

// (#6562) Rock that leaves a column less room than its water: the rest goes to the water round it. Where all the lake is under
// such rock it is counted, and comes back when the rock goes
TEST(S0Sites, WaterWithNoRoomGoesAsideOrIsCountedAndComesBack) {
    for (const bool all : { false, true }) {
        SCOPED_TRACE(all);
        auto rock = [all](bool there) {
            std::vector<swe::ColumnRock> cols;
            for (int j = kLake0; j < kLake1; ++j)
                for (int i = kLake0; i < kLake1; ++i)
                    if (all || (i >= 24 && i < 28 && j >= 24 && j < 28))
                        cols.push_back({ i, j, there ? std::vector<swe::SolidSpan>{ { 0, kM }, { 3 * kM, 51 * kM } } : std::vector<swe::SolidSpan>{ { 0, kM } } });
            return cols;
        };
        const auto src = std::make_shared<FnSource>([](int i, int j) { return InLake(i, j) ? Ground(kM, 35900000) : Ground(60 * kM); });
        Site s(LidCfg(), src);
        s.setColumns(swe::RockOf::Ground, rock(true)); // before the first window
        s.update(32, 32);
        ASSERT_NE(s.window(), nullptr);
        const int64_t total = s.totalUm();
        EXPECT_EQ(total, (int64_t)kLakeCols * 35900000);
        auto counted = [](const Site& s) {
            int64_t um = 0;
            for (int j = kLake0; j < kLake1; ++j)
                for (int i = kLake0; i < kLake1; ++i) um += s.countedUm(i, j);
            return um;
        };
        if (all) EXPECT_GT(counted(s), kLakeCols * 30 * kM) << "the case needs water without room";
        else EXPECT_EQ(counted(s), 0) << "the water round it has room";
        EXPECT_EQ(Squeezed(s).first, 0);
        EXPECT_EQ(s.massErrorUm(), 0);
        for (int t = 0; t < 20; ++t) { s.update(32, 32); s.tick(); }
        EXPECT_EQ(s.totalUm(), total);
        SaveFile file;
        s0sites::SaveSite from(s, 1, 1);
        ASSERT_TRUE(s0save::Save(file.path, from));
        Site l(s.config(), src);
        s0sites::SaveSite into(l, 1, 1);
        ASSERT_EQ(s0save::Load(file.path, into), s0save::Result::Ok);
        l.setColumns(swe::RockOf::Ground, rock(true));
        l.update(32, 32);
        ASSERT_NE(l.window(), nullptr);
        ASSERT_EQ(l.window()->tickNo(), s.window()->tickNo()) << "the motion was restored";
        for (Site* a : { &s, &l }) { // the loaded one knows what waits as well
            SCOPED_TRACE(a == &l ? "loaded" : "live");
            a->setColumns(swe::RockOf::Ground, rock(false));
            EXPECT_EQ(counted(*a), 0);
            EXPECT_EQ(a->totalUm(), total);
            for (int t = 0; t < 100; ++t) {
                a->update(32, 32); a->tick();
                ASSERT_EQ(a->totalUm(), total) << "tick " << t;
                ASSERT_EQ(a->massErrorUm(), 0) << "tick " << t;
            }
        }
        EXPECT_EQ(l.window()->stateHash(), s.window()->stateHash());
    }
}
// (#6588) Rock already in the lake when the window is built: over a lid a column holds water only up to the surface it had
// without the rock. A slab to over the surface has none on top, a low one keeps the lake standing over it
TEST(S0Sites, OverALidWaterGoesOnlyUpToTheSurfaceItHad) {
    for (const int64_t top : { 51 * kM, 38 * kM, 19 * kM }) { // over the cap, between surface and cap, under the surface
        SCOPED_TRACE(top / kM);
        std::vector<swe::ColumnRock> slab;
        for (int j = 24; j < 28; ++j)
            for (int i = 24; i < 28; ++i) slab.push_back({ i, j, { { 0, kM }, { top == 19 * kM ? 18 * kM : 3 * kM, top } } });
        uint64_t hash = 0;
        for (const unsigned threads : { 1u, 4u }) {
            SCOPED_TRACE(threads);
            JobSystem js(threads);
            Site s(LidCfg(), std::make_shared<FnSource>(LidLake()), &js);
            s.setColumns(swe::RockOf::Ground, slab); // before the first window
            while (!s.window()) { s.update(32, 32); std::this_thread::sleep_for(std::chrono::milliseconds(1)); }
            ASSERT_NE(s.window(), nullptr);
            const int64_t total = s.totalUm(), want = top == 19 * kM ? 34900000 : 2 * kM;
            EXPECT_EQ(total, (int64_t)kLakeCols * 35900000);
            for (const swe::ColumnRock& r : slab) {
                EXPECT_EQ(s.waterUm(r.i, r.j), want) << r.i << ", " << r.j;
                EXPECT_EQ(s.countedUm(r.i, r.j), 0) << "the lake has room for it";
            }
            EXPECT_EQ(s.massErrorUm(), 0);
            for (int t = 0; t < 20; ++t) {
                s.update(32, 32); s.tick();
                ASSERT_EQ(s.totalUm(), total) << "tick " << t;
                ASSERT_EQ(s.massErrorUm(), 0) << "tick " << t;
            }
            ASSERT_EQ(s.rebuilds(), 0) << "a rebuild's tick is not fixed";
            if (threads == 1) hash = s.window()->stateHash();
            else EXPECT_EQ(s.window()->stateHash(), hash);
        }
    }
}

// (#6776) A stored column comes back with the water surface it was kept with, not up to the cap
std::vector<swe::ColumnRock> SlabOver(std::vector<swe::SolidSpan> spans) {
    std::vector<swe::ColumnRock> slab = LidSlab();
    for (swe::ColumnRock& r : slab) r.solid = spans;
    return slab;
}
std::vector<int64_t> LakeWater(const Site& s) {
    std::vector<int64_t> um;
    for (int j = kLake0; j < kLake1; ++j)
        for (int i = kLake0; i < kLake1; ++i) um.push_back(s.waterUm(i, j));
    return um;
}
void ExpectNoWaterMoved(const Site& s, const std::vector<int64_t>& was) {
    const std::vector<int64_t> now = LakeWater(s);
    for (size_t q = 0; q < was.size(); ++q) ASSERT_LE(std::abs(now[q] - was[q]), 1000) << q % (kLake1 - kLake0) << ", " << q / (kLake1 - kLake0);
}
// The slab sent while the lake is stored, and back: water over and under it, at rest
void PutIntoStoredLake(Site& s, const std::vector<swe::ColumnRock>& slab) {
    s.update(32, 32);
    s.update(100, 32);
    s.setColumns(swe::RockOf::Ground, slab);
    s.update(32, 32);
    for (int t = 0; t < 20; ++t) { s.update(32, 32); s.tick(); }
}

TEST(S0Sites, AStoredSlabKeepsItsWaterSurface) {
    const std::vector<std::vector<swe::SolidSpan>> cases{ { { 0, kM }, { 18 * kM, 19 * kM } },
                                                          { { 0, kM }, { 18 * kM, 19 * kM }, { 38 * kM, 39 * kM } },
                                                          { { 0, kM }, { 8 * kM, 9 * kM }, { 18 * kM, 19 * kM } } };
    for (const auto& spans : cases) {
        SCOPED_TRACE(spans[1].z0Um / kM * 100 + (int64_t)spans.size());
        uint64_t hash = 0;
        for (const unsigned threads : { 1u, 4u }) {
            SCOPED_TRACE(threads);
            JobSystem js(threads);
            Site s(LidCfg(), std::make_shared<FnSource>(LidLake()), &js);
            auto come = [&](int x) {
                do { s.update(x, 32); std::this_thread::sleep_for(std::chrono::milliseconds(1)); } while (!s.window() || !s.loaded(x, 32));
            };
            come(32);
            come(100);
            s.setColumns(swe::RockOf::Ground, SlabOver(spans));
            come(32);
            for (int t = 0; t < 20; ++t) { s.update(32, 32); s.tick(); }
            const int64_t total = s.totalUm();
            for (int round = 0; round < 5; ++round) {
                SCOPED_TRACE(round);
                const std::vector<int64_t> was = LakeWater(s);
                const int64_t scans = s.rockScans();
                come(100);
                ASSERT_FALSE(s.loaded(25, 25));
                EXPECT_EQ(s.rockScans() - scans, 16) << "the lidded columns only";
                come(32);
                ExpectNoWaterMoved(s, was);
                EXPECT_EQ(s.totalUm(), total);
                EXPECT_EQ(s.massErrorUm(), 0);
            }
            if (threads == 1) hash = s.savedHash();
            else EXPECT_EQ(s.savedHash(), hash);
        }
    }
}

// The floor raised under the slab while the water moved: kept over the true bed all the same
TEST(S0Sites, AStoredSlabOverARaisedFloorKeepsItsWaterSurface) {
    Site s(LidCfg(), std::make_shared<FnSource>(LidLake()));
    s.update(32, 32);
    for (int t = 0; t < 40; ++t) s.tick();
    s.setColumns(swe::RockOf::Ground, LidSlab());
    for (int t = 0; t < 1000 && !(s.rebuilds() > 0 && s.underUm(25, 25) > 0); ++t) { s.update(32, 32); s.tick(); }
    ASSERT_GT(s.underUm(25, 25), 0) << "the case needs a raised floor under the slab";
    const int64_t total = s.totalUm();
    const std::vector<int64_t> was = LakeWater(s);
    s.update(100, 32);
    ASSERT_FALSE(s.loaded(25, 25));
    s.update(32, 32);
    ExpectNoWaterMoved(s, was);
    EXPECT_EQ(s.totalUm(), total);
    EXPECT_EQ(s.massErrorUm(), 0);
}

TEST(S0Sites, AStoredSlabKeepsItsWaterSurfaceOverASave) {
    const auto src = std::make_shared<FnSource>(LidLake());
    Site s(LidCfg(), src);
    PutIntoStoredLake(s, LidSlab());
    const std::vector<int64_t> was = LakeWater(s);
    s.update(100, 32);
    SaveFile file;
    s0sites::SaveSite from(s, 1, 1);
    ASSERT_TRUE(s0save::Save(file.path, from));
    EXPECT_EQ(from.version(), s0save::kRockVersion);
    Site l(s.config(), src);
    s0sites::SaveSite into(l, 1, 1);
    ASSERT_EQ(s0save::Load(file.path, into), s0save::Result::Ok);
    l.setColumns(swe::RockOf::Ground, LidSlab());
    l.update(32, 32);
    ASSERT_TRUE(l.loaded(25, 25));
    ExpectNoWaterMoved(l, was);
    EXPECT_EQ(l.totalUm(), s.totalUm());
    EXPECT_EQ(l.massErrorUm(), 0);
}

// A save leaves a natural lake's columns out; loaded, their surface is the generated one all the same
TEST(S0Sites, ASlabPutIntoALoadedNaturalLakeHoldsNoWaterAboveIt) {
    const auto src = std::make_shared<FnSource>(LidLake());
    Site s(LidCfg(), src);
    s.update(32, 32);
    SaveFile file;
    s0sites::SaveSite from(s, 1, 1);
    ASSERT_TRUE(s0save::Save(file.path, from));
    EXPECT_EQ(from.version(), s0save::kPlainVersion);
    Site l(s.config(), src);
    s0sites::SaveSite into(l, 1, 1);
    ASSERT_EQ(s0save::Load(file.path, into), s0save::Result::Ok);
    l.update(100, 32);
    ASSERT_FALSE(l.loaded(25, 25));
    l.setColumns(swe::RockOf::Ground, LidSlab());
    l.update(32, 32);
    for (const swe::ColumnRock& r : LidSlab()) {
        EXPECT_EQ(l.waterUm(r.i, r.j), 34900000) << r.i << ", " << r.j;
        EXPECT_EQ(l.countedUm(r.i, r.j), 0);
    }
    EXPECT_EQ(l.totalUm(), s.totalUm());
    EXPECT_EQ(l.massErrorUm(), 0);
}

// (#6776) Cellar water in one record and rock under water in a later one: the words need the newer version
TEST(S0Sites, SaveWordsNeedTheNewestVersionAmongTheirRecords) {
    auto version = [](const std::vector<uint32_t>& keys) { // writeSave's layout: no runs, one kept column a record
        std::vector<uint8_t> words;
        s0save::Io out(words);
        uint64_t zero = 0, one = 1, n = keys.size();
        for (int k = 0; k < 6; ++k) out.value(zero); // ledger
        out.value(zero);
        out.value(n);
        for (uint32_t key : keys) {
            out.value(key);
            for (int w = 0; w < 12; ++w) out.value(w % 4 == 0 && w < 8 ? one : zero); // seen, kept
            if (key & s0sites::kCellarKey) {
                for (int w = 0; w < 4; ++w) out.value(w == 0 ? one : zero);
                out.value(one);
            }
            if (key & s0sites::kRockKey) break; // the walk ends at this key
            out.value(one); // um
            out.value(one); // bed
        }
        return s0sites::WordsVersion(words);
    };
    EXPECT_EQ(version({ 0, 1 }), s0save::kPlainVersion);
    EXPECT_EQ(version({ s0sites::kCellarKey, 1 }), s0save::kCellarVersion);
    EXPECT_EQ(version({ s0sites::kCellarKey, 1 | s0sites::kRockKey }), s0save::kRockVersion);
}

// Rock sent while the lake is stored: nothing of it stays above the lake's surface; rock taken away moves no water
TEST(S0Sites, ASlabPutIntoAStoredLakeHoldsNoWaterAboveIt) {
    for (const int64_t top : { 38 * kM, 19 * kM }) {
        SCOPED_TRACE(top / kM);
        Site s(LidCfg(), std::make_shared<FnSource>(LidLake()));
        s.update(32, 32);
        const int64_t total = s.totalUm(), want = top == 19 * kM ? 34900000 : 2 * kM;
        s.update(100, 32);
        s.setColumns(swe::RockOf::Ground, SlabOver({ { 0, kM }, { top == 19 * kM ? 18 * kM : 3 * kM, top } }));
        s.update(32, 32);
        for (const swe::ColumnRock& r : LidSlab()) {
            EXPECT_EQ(s.waterUm(r.i, r.j), want) << r.i << ", " << r.j;
            EXPECT_EQ(s.countedUm(r.i, r.j), 0);
        }
        EXPECT_GT(s.waterUm(23, 25), 35900000) << "back in the lake";
        EXPECT_EQ(s.totalUm(), total);
        EXPECT_EQ(s.massErrorUm(), 0);
        const std::vector<int64_t> was = LakeWater(s);
        s.update(100, 32);
        s.setColumns(swe::RockOf::Ground, SlabOver({ { 0, kM } }));
        s.update(32, 32);
        ExpectNoWaterMoved(s, was);
        EXPECT_EQ(s.totalUm(), total);
        EXPECT_EQ(s.massErrorUm(), 0);
    }
}

TEST(S0Sites, ASaveWhileALakeRunsIntoAMineLoadsTheSame) {
    for (const int ticks : { 2, 30, 100, 200 }) {
        SCOPED_TRACE(ticks);
        Config c = Tall(36);
        c.capUm = 30 * kM;
        Site s(c, std::make_shared<FnSource>([](int i, int j) { return MineLake(i, j, false); }));
        s.update(32, 32);
        for (int t = 0; t < 40; ++t) s.tick();
        s.setColumns(swe::RockOf::Ground, Mine());
        for (int t = 0; t < ticks; ++t) { s.update(32, 32); s.tick(); }
        ExpectSameAfterLoad(s, std::make_shared<FnSource>([](int i, int j) { return MineLake(i, j, true); }));
    }
}

// (#6244) Save after a walk over `at` (update and `ticks` at each), load into a new site, send the rock again, walk the same
// positions without ticks: every column the saved site had visited has the same water, in the file or generated again, and
// the account is the same. Returns the columns the file gave back, and checks `must` are among them.
struct Kept { size_t visited = 0, kept = 0; uintmax_t bytes = 0; };
Kept SaveWalkLoad(Site& s, const std::shared_ptr<FnSource>& src, const std::vector<std::array<int, 2>>& at,
                  const std::vector<std::array<int, 2>>& must, const std::function<void(Site&)>& resend = {}) {
    const Config c = s.config();
    SaveFile file;
    std::vector<int64_t> want((size_t)c.regionNx * c.regionNy);
    for (int j = 0; j < c.regionNy; ++j)
        for (int i = 0; i < c.regionNx; ++i) want[(size_t)j * c.regionNx + i] = s.waterUm(i, j);
    const int64_t total = s.totalUm(), made = s.ledger().generated;
    s0sites::SaveSite from(s, 1, 1);
    EXPECT_TRUE(s0save::Save(file.path, from));
    Site b(c, src);
    s0sites::SaveSite into(b, 1, 1);
    EXPECT_EQ(s0save::Load(file.path, into), s0save::Result::Ok);
    EXPECT_EQ(b.massErrorUm(), 0);
    EXPECT_EQ(into.stateHash(), from.stateHash()) << "saved again at once: the same file";
    Kept out;
    out.bytes = std::filesystem::file_size(file.path);
    const std::vector<uint8_t> had = b.storedColumns();
    for (size_t q = 0; q < want.size(); ++q) {
        const int i = (int)(q % c.regionNx), j = (int)(q / c.regionNx);
        out.visited += want[q] >= 0;
        EXPECT_EQ((bool)had[q], want[q] >= 0) << "visited " << i << ", " << j;
        if (b.waterUm(i, j) < 0) continue;
        ++out.kept;
        EXPECT_EQ(b.waterUm(i, j), want[q]) << i << ", " << j;
    }
    for (const auto& [i, j] : must) EXPECT_GE(b.waterUm(i, j), 0) << "left out: " << i << ", " << j;
    if (resend) resend(b);
    size_t wrong = 0, seen = 0;
    std::vector<uint8_t> met(want.size(), 0);
    for (const auto& [px, py] : at) {
        b.update(px, py);
        for (int j = b.originY(); j < b.originY() + c.window; ++j)
            for (int i = b.originX(); i < b.originX() + c.window; ++i) {
                const size_t q = (size_t)j * c.regionNx + i;
                if (!b.loaded(i, j) || want[q] < 0) continue;
                wrong += b.waterUm(i, j) != want[q];
                seen += !met[q];
                met[q] = 1;
            }
    }
    EXPECT_EQ(wrong, 0u) << "columns with other water";
    EXPECT_GT(seen, out.visited / 2);
    EXPECT_EQ(b.massErrorUm(), 0);
    EXPECT_EQ(b.totalUm(), total) << "every column left out came back";
    EXPECT_EQ(b.ledger().generated, made);
    std::printf("s0sites small save: %zu of %zu visited columns in the file, %ju bytes (all of them: %zu)\n", out.kept, out.visited,
                out.bytes, out.visited * 16);
    return out;
}

std::vector<std::array<int, 2>> WalkTo(Site& s, int from, int to, int y, int ticks) {
    std::vector<std::array<int, 2>> at;
    for (int x = from;; x += from < to ? 4 : -4) {
        s.update(x, y);
        for (int t = 0; t < ticks; ++t) s.tick();
        at.push_back({ x, y });
        if (x == to) return at;
    }
}

TEST(S0Sites, ASaveLeavesOutAnUntouchedRiver) {
    Config c = Small();
    c.settleMaxTicks = 72000;
    const auto src = std::make_shared<FnSource>(River(0, 512));
    Site s(c, src);
    const auto at = WalkTo(s, 100, 300, 101, 2);
    const Kept k = SaveWalkLoad(s, src, at, { { 100, 100 }, { 300, 100 } });
    EXPECT_GE(k.kept, 6u * 200) << "the river's columns are always saved";
    EXPECT_LT(k.kept, k.visited / 4) << "the dry ground is not";
}

TEST(S0Sites, ASaveKeepsADrainedPond) {
    const auto src = std::make_shared<FnSource>(Block); // the pond at [100, 108) x [96, 104) runs into the pit
    Site s(Small(), src);
    s.update(110, 100);
    for (int t = 0; t < 400; ++t) s.tick();
    ASSERT_LT(s.waterUm(103, 99), 1000000);
    auto at = WalkTo(s, 110, 310, 100, 2);
    at.insert(at.begin(), { 110, 100 });
    const Kept k = SaveWalkLoad(s, src, at, { { 103, 99 }, { 115, 100 } });
    EXPECT_LT(k.kept, k.visited / 4);
}

// (#6244) A take over dry ground and a pour of nothing move no water: no column is pinned into the file, and the next
// save writes the words it has.
TEST(S0Sites, ATakeOrPourOfNothingLeavesTheSaveAsItWas) {
    const auto src = std::make_shared<FnSource>(Block);
    Site s(Small(), src);
    s.update(110, 100);
    WalkTo(s, 110, 310, 100, 1); // columns in the window and columns stored
    auto words = [&s] {
        std::vector<uint8_t> out;
        s0save::Io io(out);
        s.saveIo(io);
        return out;
    };
    const std::vector<uint8_t> before = words();
    const int built = s.savesBuilt();
    size_t dryIn = 0, dryStored = 0;
    for (int j = 0; j < s.config().regionNy; ++j)
        for (int i = 0; i < s.config().regionNx; ++i) {
            if (s.waterUm(i, j) != 0) continue;
            ++(s.loaded(i, j) ? dryIn : dryStored);
            ASSERT_EQ(s.takeUm(i, j, 5000), 0);
            ASSERT_EQ(s.pourUm(i, j, 0), 0);
        }
    ASSERT_GT(dryIn, 100u);
    ASSERT_GT(dryStored, 100u);
    EXPECT_EQ(words(), before) << "columns pinned by nothing";
    EXPECT_EQ(s.savesBuilt(), built);
    ASSERT_EQ(s.pourUm(310, 100, 1), 1);
    EXPECT_NE(words(), before);
    EXPECT_EQ(s.savesBuilt(), built + 1);
}

// A channel dug from the lake, ground dug where no water comes, a column emptied and one poured on and emptied again to its
// generated 0: all are saved.
TEST(S0Sites, ASaveKeepsADugChannelAndWhatThePlayerTouched) {
    const auto src = std::make_shared<FnSource>(Basin);
    Site s(Small(), src);
    s.update(100, 100);
    std::vector<swe::ColumnRock> dug;
    for (int i = 110; i < 126; ++i) dug.push_back({ i, 100, { { 0, kM } } });
    dug.push_back({ 80, 80, { { 0, 3 * kM } } }); // dry, and dry after
    s.setColumns(swe::RockOf::Ground, dug);
    for (int t = 0; t < 400; ++t) s.tick();
    ASSERT_GT(s.waterUm(120, 100), 0);
    ASSERT_EQ(s.waterUm(80, 80), 0);
    ASSERT_GE(s.takeUm(95, 95, 10 * kM), 0);
    ASSERT_EQ(s.pourUm(75, 75, 5000), 5000);
    ASSERT_EQ(s.takeUm(75, 75, 5000), 5000);
    ASSERT_EQ(s.waterUm(75, 75), 0);
    auto at = WalkTo(s, 100, 300, 100, 2);
    at.insert(at.begin(), { 100, 100 });
    std::vector<std::array<int, 2>> must{ { 80, 80 }, { 95, 95 }, { 75, 75 } };
    for (int i = 110; i < 126; ++i) must.push_back({ i, 100 });
    const Kept k = SaveWalkLoad(s, src, at, must, [&](Site& b) { b.setColumns(swe::RockOf::Ground, dug); });
    EXPECT_LT(k.kept, k.visited / 4);
}

TEST(S0Sites, ASaveKeepsADammedRiver) {
    Config c = Small();
    c.settleMaxTicks = 72000;
    const auto src = std::make_shared<FnSource>(River(0, 512));
    Site s(c, src);
    s.update(100, 101);
    std::vector<swe::ColumnRock> dam;
    for (int j = 96; j < 106; ++j) dam.push_back({ 90, j, { { 4 * kM, 8 * kM } } });
    s.setColumns(swe::RockOf::Parts, dam);
    for (int t = 0; t < 4000; ++t) s.tick();
    ASSERT_GT(s.waterUm(92, 101), 500000) << "backed up behind the dam";
    auto at = WalkTo(s, 100, 300, 101, 2);
    at.insert(at.begin(), { 100, 101 });
    std::vector<std::array<int, 2>> must;
    for (int j = 96; j < 106; ++j) must.push_back({ 90, j });
    const Kept k = SaveWalkLoad(s, src, at, must, [&](Site& b) { b.setColumns(swe::RockOf::Parts, dam); });
    EXPECT_LT(k.kept, k.visited * 3 / 5) << "the river and what it flooded behind the dam, not the far ground";
}

// The counted water of a deep lake, and a drop that has not landed when the game is saved.
TEST(S0Sites, SaveKeepsTheDeepWaterAndADropInTheAir) {
    const Config c = Tall(100);
    const auto src = std::make_shared<FnSource>(DeepLake(100));
    SaveFile file;
    Site s(c, src), b(c, src);
    s.update(32, 32);
    ASSERT_GT(s.countedUm(30, 30), 0);
    ASSERT_GE(s.receiveDrop(30, 30, 33, 33, 800000), 0);
    s.tick();
    const int64_t all = (int64_t)kLakeCols * 100 * kM + 16 * 800000;
    ASSERT_EQ(s.totalUm(), all - 16 * 800000); // in the air
    s0sites::SaveSite from(s, 1, 1), into(b, 1, 1);
    ASSERT_TRUE(s0save::Save(file.path, from));
    ASSERT_EQ(s0save::Load(file.path, into), s0save::Result::Ok);
    EXPECT_EQ(b.totalUm(), 16 * (100 * kM + 800000)) << "the columns the drop fell on; the rest of the lake is as generated";
    EXPECT_EQ(b.massErrorUm(), 0);
    EXPECT_EQ(b.waterUm(30, 30), 100 * kM + 800000);
    b.update(32, 32);
    EXPECT_EQ(b.totalUm(), all - 16 * 800000); // (#6368) still in the air, as it was saved
    for (int t = 0; t < 20; ++t) b.tick();
    EXPECT_EQ(b.totalUm(), all);
    EXPECT_GT(b.countedUm(30, 30), 0);
    ASSERT_NO_FATAL_FAILURE(ExpectCapped(b, c));
    // after it has landed it is not saved twice
    for (int t = 0; t < 20; ++t) s.tick();
    EXPECT_EQ(s.totalUm(), all);
    Site later(c, src);
    s0sites::SaveSite afterwards(later, 1, 1);
    ASSERT_TRUE(s0save::Save(file.path, from));
    ASSERT_EQ(s0save::Load(file.path, afterwards), s0save::Result::Ok);
    later.update(32, 32);
    EXPECT_EQ(later.totalUm(), all);
    EXPECT_EQ(later.massErrorUm(), 0);
}

// Saved in the middle of a splash, with 3D boxes live: every um is in some column.
TEST(S0Sites, SaveDuringASplashKeepsTheWater) {
    Config c = Tall(100);
    c.tier.maxCells3 = 200000; // as DropOnADeepLake: the default leaves the drop in 2D
    const auto src = std::make_shared<FnSource>(DeepLake(100));
    SaveFile file;
    Site s(c, src), b(c, src);
    s.update(32, 32);
    for (int t = 0; t < 40; ++t) s.tick();
    ASSERT_GE(s.receiveDrop(30, 30, 33, 33, 800000), 0);
    for (int t = 0; t < 100 && !s.window()->hasBox(); ++t) s.tick();
    ASSERT_TRUE(s.window()->hasBox());
    for (int t = 0; t < 20; ++t) s.tick();
    ASSERT_TRUE(s.window()->hasBox());
    s0sites::SaveSite from(s, 1, 1), into(b, 1, 1);
    ASSERT_TRUE(s0save::Save(file.path, from));
    ASSERT_EQ(s0save::Load(file.path, into), s0save::Result::Ok);
    EXPECT_EQ(b.totalUm(), from.totalUm());
    EXPECT_EQ(b.massErrorUm(), 0);
}

// (#5863) The file holds water only: with the rock sent again, every column's water is where it was saved.
TEST(S0Sites, ChangedRockSentAgainAfterALoadKeepsTheWater) {
    const auto src = std::make_shared<FnSource>(Basin);
    SaveFile file;
    Site s(Small(), src), b(Small(), src);
    s.update(100, 100);
    std::vector<swe::ColumnRock> wall;
    for (int j = 88; j < 112; ++j) wall.push_back({ 100, j, { { 2 * kM, 7 * kM } } });
    s.setColumns(swe::RockOf::Parts, wall);
    for (int t = 0; t < 40; ++t) s.tick();
    s0sites::SaveSite from(s, 1, 1), into(b, 1, 1);
    ASSERT_TRUE(s0save::Save(file.path, from));
    ASSERT_EQ(s0save::Load(file.path, into), s0save::Result::Ok);
    b.setColumns(swe::RockOf::Parts, wall);
    b.update(100, 100);
    EXPECT_EQ(b.window()->bedUm(100 - b.originX(), 100 - b.originY()), 7 * kM);
    EXPECT_EQ(b.totalUm(), s.totalUm());
    EXPECT_EQ(b.massErrorUm(), 0);
    for (int j = 80; j < 120; ++j)
        for (int i = 80; i < 120; ++i) ASSERT_EQ(b.waterUm(i, j), s.waterUm(i, j)) << i << ", " << j;
}

TEST(S0Sites, AnotherSeedOrBodyIsRefusedAndOnlyANewSiteLoads) {
    const auto src = std::make_shared<FnSource>(Basin);
    SaveFile file;
    Site s(Small(), src), b(Small(), src);
    s.update(100, 100);
    s0sites::SaveSite from(s, 1, 1);
    ASSERT_TRUE(s0save::Save(file.path, from));
    s0sites::SaveSite otherSeed(b, 2, 1), otherBody(b, 1, 2);
    EXPECT_EQ(s0save::Load(file.path, otherSeed), s0save::Result::Mismatch);
    EXPECT_EQ(s0save::Load(file.path, otherBody), s0save::Result::Mismatch);
    EXPECT_EQ(b.totalUm(), 0);
    Config wide = Small();
    wide.window = 128; // the window is not part of the key
    Site w(wide, src);
    s0sites::SaveSite intoWide(w, 1, 1);
    EXPECT_EQ(s0save::Load(file.path, intoWide), s0save::Result::Ok);
    EXPECT_EQ(w.totalUm(), from.totalUm()); // the untouched lake is not in the file
    w.update(100, 100);
    EXPECT_EQ(w.totalUm(), s.totalUm());
    EXPECT_EQ(s0save::Load(file.path, from), s0save::Result::Damaged); // a site already running
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#6231) A retry that falls due while a window holding the column is being built, the live one without it: the column goes
// into the new window before its water, so it is open there and nothing waits.
TEST(S0Sites, AShutColumnRetriedDuringABuildOpens) {
    Config c = Small();
    c.tier.maxCells3 = 1;
    auto src = std::make_shared<FnSource>(FullBasin);
    JobSystem js(2);
    Site s(c, src, &js);
    auto moveTo = [&](int px) { do { s.update(px, 100); std::this_thread::yield(); } while (!s.window() || s.building()); };
    moveTo(100);
    const int64_t lake = s.totalUm();
    ASSERT_EQ(s.setColumns(swe::RockOf::Ground, { { 95, 95, { { 0, kM / 2 }, { 3 * kM, 4 * kM } } } }).shut, 1);
    moveTo(120); // columns [96, 160): without it
    ASSERT_FALSE(s.loaded(95, 95));
    src->hold = true;
    s.update(112, 100); // columns [80, 144)
    ASSERT_TRUE(s.building());
    for (int t = 0; t < 41; ++t) ASSERT_TRUE(s.tick());
    src->hold = false;
    moveTo(112);
    ASSERT_TRUE(s.loaded(95, 95));
    EXPECT_EQ(s.window()->bedUm(95 - s.originX(), 95 - s.originY()), kM / 2);
    EXPECT_EQ(s.shutWaiting(), 0);
    EXPECT_EQ(s.totalUm() + s.ledger().evaporated, lake);
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#6231) With the box budget never free: kShutRetries sends, the waits doubling, then given up and counted; a new
// setColumns of the column starts its tries again. No water is made or lost.
TEST(S0Sites, AShutColumnIsGivenUpAndCounted) {
    Config c = Small();
    c.tier.maxCells3 = 1;
    // (#6427) one column beside it lies lower, so the hole under the basin's floor is open at its side and not buried
    Site s(c, std::make_shared<FnSource>([](int i, int j) { return i == 94 && j == 95 ? Ground(kM / 2, 3500000) : Basin(i, j); }));
    s.update(100, 100);
    const int64_t lake = s.totalUm();
    const std::vector<swe::ColumnRock> dig = { { 95, 95, { { 0, kM / 2 }, { kM, 2 * kM } } } };
    ASSERT_EQ(s.setColumns(swe::RockOf::Ground, dig).shut, 1);
    const int last = s0sites::kShutRetryTicks * ((1 << s0sites::kShutRetries) - 1); // 40 + 80 + 160 + 320 + 640
    for (int round = 0; round < 2; ++round) {
        for (int t = 0; t < last - 1; ++t) s.tick();
        EXPECT_EQ(s.shutWaiting(), 1);
        EXPECT_EQ(s.shutGivenUp(), round);
        s.tick();
        EXPECT_EQ(s.shutWaiting(), 0);
        EXPECT_EQ(s.shutGivenUp(), round + 1);
        for (int t = 0; t < 2000; ++t) s.tick();
        EXPECT_EQ(s.shutGivenUp(), round + 1);
        if (round == 0) { ASSERT_EQ(s.setColumns(swe::RockOf::Ground, dig).shut, 1); }
    }
    EXPECT_EQ(s.window()->bedUm(95 - s.originX(), 95 - s.originY()), 2 * kM);
    EXPECT_EQ(s.totalUm() + s.ledger().evaporated, lake);
    EXPECT_EQ(s.massErrorUm(), 0);
}

// (#6231) A retry that is waiting is kept when the window moves off the column: the column is unpinned then, and opens when
// it is loaded again.
TEST(S0Sites, AShutColumnLeftBehindOpensWhenItComesBack) {
    Config c = Small();
    c.tier.maxCells3 = 1;
    Site s(c, std::make_shared<FnSource>(FullBasin));
    s.update(100, 100);
    const int64_t lake = s.totalUm();
    ASSERT_EQ(s.setColumns(swe::RockOf::Ground, { { 95, 95, { { 0, kM / 2 }, { 3 * kM, 4 * kM } } } }).shut, 1);
    Walk(s, 100, 300, 100, 1); // under kShutRetryTicks * 2 ticks to get away
    ASSERT_FALSE(s.loaded(95, 95));
    for (int t = 0; t < 2000; ++t) s.tick();
    EXPECT_EQ(s.shutWaiting(), 0);
    EXPECT_EQ(s.shutGivenUp(), 0);
    Walk(s, 300, 100, 100, 1);
    ASSERT_TRUE(s.loaded(95, 95));
    EXPECT_EQ(s.window()->bedUm(95 - s.originX(), 95 - s.originY()), kM / 2);
    EXPECT_EQ(s.totalUm() + s.ledger().evaporated, lake);
    EXPECT_EQ(s.massErrorUm(), 0);
    EXPECT_EQ(s.worstMoveErrorUm(), 0);
}

// (#6231) Neither the pin nor the retry is saved: a loaded site gets the rock from its owner again, and its window's build
// alone decides the column: nothing waits.
TEST(S0Sites, AShutColumnAfterALoadStartsOver) {
    Config c = Small();
    c.tier.maxCells3 = 1;
    const auto src = std::make_shared<FnSource>(FullBasin);
    const std::vector<swe::ColumnRock> dig = { { 95, 95, { { 0, kM / 2 }, { 3 * kM, 4 * kM } } } };
    SaveFile file;
    Site s(c, src);
    s.update(100, 100);
    ASSERT_EQ(s.setColumns(swe::RockOf::Ground, dig).shut, 1);
    for (int t = 0; t < 50; ++t) s.tick(); // one retry done
    s0sites::SaveSite from(s, 1, 1);
    ASSERT_TRUE(s0save::Save(file.path, from));
    Site b(c, src);
    s0sites::SaveSite into(b, 1, 1);
    ASSERT_EQ(s0save::Load(file.path, into), s0save::Result::Ok);
    EXPECT_EQ(into.stateHash(), from.stateHash()); // (#6244) the file, not every column: untouched ones are left out
    EXPECT_EQ(b.shutWaiting(), 0);
    b.setColumns(swe::RockOf::Ground, dig);
    b.update(100, 100);
    ASSERT_TRUE(b.loaded(95, 95));
    EXPECT_EQ(b.window()->bedUm(95 - b.originX(), 95 - b.originY()), kM / 2);
    EXPECT_EQ(b.shutWaiting(), 0);
    EXPECT_EQ(b.totalUm(), s.totalUm());
    EXPECT_EQ(b.massErrorUm(), 0);
}

TEST(S0Sites, RoofPuddleNoBoxFor120Seconds) {
    using namespace cellar;
    const auto src = std::make_shared<FnSource>([](int i, int j) {
        return Ground(i >= 28 && i <= 30 && j >= 28 && j <= 30 ? 10 * kM : 13 * kM);
    });
    Site s(Cfg(), src);
    s.update(32, 32);
    s.setColumns(swe::RockOf::Ground, Room());
    for (int t = 0; t < 20; ++t) s.tick();
    for (const auto& [i, j] : kRoom) {
        EXPECT_EQ(s.window()->bedUm(i - s.originX(), j - s.originY()), 10 * kM);
        EXPECT_EQ(s.waterUm(i, j), 0);
    }
    EXPECT_EQ(InRoom(s), 0);
    for (const auto& [i, j] : kRoom) ASSERT_EQ(s.pourHeightUm(i, j, 102 * kM / 10, 500000), 500000);
    for (int t = 0; t < 20; ++t) s.tick();
    ASSERT_FALSE(Boxed(s));
    for (const auto& [i, j] : kRoom) EXPECT_EQ(s.waterUm(i, j), 500000);
    EXPECT_EQ(InRoom(s), 0);
    EXPECT_EQ(s.massErrorUm(), 0);
    for (int t = 0; t < 4680; ++t) {
        s.tick();
        if (t % 20 == 19) ASSERT_FALSE(Boxed(s)) << "tick " << t + 1;
    }
    ASSERT_FALSE(Boxed(s));
    for (const auto& [i, j] : kRoom) EXPECT_EQ(s.waterUm(i, j), 500000);
    EXPECT_EQ(InRoom(s), 0);
    EXPECT_EQ(s.massErrorUm(), 0);
}

TEST(S0Sites, RoofPuddleClosedRoomSurvivesLeaveAndReturn) {
    using namespace cellar;
    const auto src = std::make_shared<FnSource>([](int i, int j) {
        return Ground(i >= 28 && i <= 30 && j >= 28 && j <= 30 ? 10 * kM : 13 * kM);
    });
    Site s(Cfg(), src);
    s.update(32, 32);
    s.setColumns(swe::RockOf::Ground, Room());
    for (int t = 0; t < 20; ++t) s.tick();
    for (const auto& [i, j] : kRoom) ASSERT_EQ(s.pourHeightUm(i, j, 102 * kM / 10, 500000), 500000);
    for (int t = 0; t < 20; ++t) s.tick();
    for (const auto& [i, j] : kRoom) ASSERT_EQ(s.waterUm(i, j), 500000);
    ASSERT_EQ(InRoom(s), 0);
    auto check = [](Site& at, const char* when) {
        SCOPED_TRACE(when);
        for (const auto& [i, j] : kRoom) ASSERT_EQ(at.waterUm(i, j), 500000);
        ASSERT_EQ(InRoom(at), 0);
        ASSERT_EQ(at.massErrorUm(), 0);
    };
    s.update(100, 32);
    ASSERT_EQ(s.originX(), 64);
    ASSERT_FALSE(s.loaded(29, 29));
    ASSERT_EQ(s.waterUm(29, 29), 500000);
    s.update(32, 32);
    ASSERT_TRUE(s.loaded(29, 29));
    for (int t = 0; t < 40; ++t) s.tick();
    check(s, "back");
}

// A pour on the roof of a room with an open side is refused, and stays refused across leave and return.
TEST(S0Sites, APourOnAnOpenRoomRoofIsRefusedAcrossLeaveAndReturn) {
    using namespace cellar;
    const auto src = std::make_shared<FnSource>([](int i, int j) {
        return Ground(i >= 28 && i <= 30 && j >= 28 && j <= 30 ? 10 * kM : 13 * kM);
    });
    Site s(Cfg(), src);
    s.update(32, 32);
    s.setColumns(swe::RockOf::Ground, Room());
    s.setColumns(swe::RockOf::Ground, { { 27, 29, { { 0, 4 * kM }, { 6 * kM, 13 * kM } } }, { 26, 29, { { 0, 4 * kM } } } });
    for (int t = 0; t < 20; ++t) s.tick();
    for (const auto& [i, j] : kRoom) ASSERT_EQ(s.window()->bedUm(i - s.originX(), j - s.originY()), 4 * kM);
    for (const auto& [i, j] : kRoom) ASSERT_EQ(s.pourHeightUm(i, j, 102 * kM / 10, 500000), 0);
    for (int t = 0; t < 20; ++t) s.tick();
    auto check = [](Site& at, const char* when) {
        SCOPED_TRACE(when);
        for (const auto& [i, j] : kRoom) ASSERT_EQ(at.waterUm(i, j), 0);
        ASSERT_EQ(at.waterUm(27, 29), 0);
        ASSERT_EQ(at.waterUm(26, 29), 0);
        ASSERT_EQ(at.massErrorUm(), 0);
    };
    check(s, "before leaving");
    s.update(100, 32);
    ASSERT_EQ(s.originX(), 64);
    ASSERT_FALSE(s.loaded(29, 29));
    s.update(32, 32);
    ASSERT_TRUE(s.loaded(29, 29));
    for (int t = 0; t < 40; ++t) s.tick();
    check(s, "back");
}

TEST(S0Sites, RoofPuddleClosedRoomSurvivesSaveAndLoad) {
    using namespace cellar;
    const auto src = std::make_shared<FnSource>([](int i, int j) {
        return Ground(i >= 28 && i <= 30 && j >= 28 && j <= 30 ? 10 * kM : 13 * kM);
    });
    Site s(Cfg(), src);
    s.update(32, 32);
    s.setColumns(swe::RockOf::Ground, Room());
    for (int t = 0; t < 20; ++t) s.tick();
    for (const auto& [i, j] : kRoom) ASSERT_EQ(s.pourHeightUm(i, j, 102 * kM / 10, 500000), 500000);
    for (int t = 0; t < 20; ++t) s.tick();
    for (const auto& [i, j] : kRoom) ASSERT_EQ(s.waterUm(i, j), 500000);
    ASSERT_EQ(InRoom(s), 0);
    auto check = [](Site& at, const char* when) {
        SCOPED_TRACE(when);
        for (const auto& [i, j] : kRoom) ASSERT_EQ(at.waterUm(i, j), 500000);
        ASSERT_EQ(InRoom(at), 0);
        ASSERT_EQ(at.massErrorUm(), 0);
    };
    SaveFile file;
    { s0sites::SaveSite out(s, 1, 1); ASSERT_TRUE(s0save::Save(file.path, out)); }
    Site b(Cfg(), src);
    { s0sites::SaveSite in(b, 1, 1); ASSERT_EQ(s0save::Load(file.path, in), s0save::Result::Ok); }
    b.setColumns(swe::RockOf::Ground, Room());
    b.update(32, 32);
    ASSERT_TRUE(b.loaded(29, 29));
    for (int t = 0; t < 40; ++t) b.tick();
    check(b, "loaded");
}

TEST(S0Sites, RoofPuddleStaysOnTopWhenTheRoomIsFilledAndDugAgain) {
    using namespace cellar;
    const auto src = std::make_shared<FnSource>([](int i, int j) {
        return Ground(i >= 28 && i <= 30 && j >= 28 && j <= 30 ? 10 * kM : 13 * kM);
    });
    Site s(Cfg(), src);
    s.update(32, 32);
    s.setColumns(swe::RockOf::Ground, Room());
    for (int t = 0; t < 20; ++t) s.tick();
    for (const auto& [i, j] : kRoom) ASSERT_EQ(s.pourHeightUm(i, j, 102 * kM / 10, 500000), 500000);
    for (int t = 0; t < 20; ++t) s.tick();
    for (const auto& [i, j] : kRoom) EXPECT_EQ(s.waterUm(i, j), 500000);
    EXPECT_EQ(InRoom(s), 0);
    EXPECT_EQ(s.massErrorUm(), 0);
    std::vector<swe::ColumnRock> filled;
    for (const auto& [i, j] : kRoom) filled.push_back({ i, j, { { 0, 10 * kM } } });
    s.setColumns(swe::RockOf::Ground, filled);
    for (int t = 0; t < 20; ++t) s.tick();
    for (const auto& [i, j] : kRoom) EXPECT_EQ(s.waterUm(i, j), 500000);
    EXPECT_EQ(InRoom(s), 0);
    EXPECT_EQ(s.massErrorUm(), 0);
    s.setColumns(swe::RockOf::Ground, Room());
    for (int t = 0; t < 400; ++t) s.tick();
    for (const auto& [i, j] : kRoom) EXPECT_EQ(s.waterUm(i, j), 500000);
    EXPECT_EQ(InRoom(s), 0);
    EXPECT_EQ(s.massErrorUm(), 0);
}

} // namespace
#endif
