#include "erosion.h"
#include "detmath.h" // (#1905) expf/logf/powf/asinf with the same bits everywhere
#include "utils/logger.h"
#include "profiler.h"
#include "envflag.h"
#include "riverfloor.h"
#include "compress_safe.h"
#include "inflate_safe.h"
#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <queue>
#include <random>
#include <string>
#include <thread>
#include <atomic>
#include <condition_variable>
#include <memory>
#include <mutex>

// Bake progress 0..1 for the loading screen (#362): the coarse planet pass is the first 30%, the six face refinements the rest.
static std::atomic<float> gBakeProgress{ 0.0f };
static constexpr int kPieces = 16; // the cache file deflates in this many pieces at once (#362)
float ErosionBakeProgress() { return gBakeProgress.load(std::memory_order_relaxed); }
static std::atomic<bool> gBaking{ false };
static std::atomic<int> gBakes{ 0 };
bool ErosionBaking() { return gBaking.load(std::memory_order_relaxed); }
int ErosionBakeCount() { return gBakes.load(); }
static std::atomic<bool> gBakeAbort{ false }; // #2279
void PlanetErosion_RequestAbort() { gBakeAbort.store(true); }
bool PlanetErosion_Aborted() { return gBakeAbort.load(std::memory_order_relaxed); }
void PlanetErosion_ResetAbort() { gBakeAbort.store(false); }
// #605 A/B: RAYLIBGAME_BAKE_OLD=1 runs the bake as before its speedups (same result, the old timing).
static const bool gBakeOld = getenv("RAYLIBGAME_BAKE_OLD") && getenv("RAYLIBGAME_BAKE_OLD")[0] == '1';

namespace {
    // The cube faces as PlanetField::prepareBlock lays them out (#251): face = axis * 2 + (positive ? 1 : 0).
    void FaceAxes(int f, Vector3& nrm, Vector3& t1, Vector3& t2) {
        const float s = (f & 1) ? 1.0f : -1.0f;
        switch (f >> 1) {
            case 0: nrm = { s, 0, 0 }; t1 = { 0, 1, 0 }; t2 = { 0, 0, 1 }; break;
            case 1: nrm = { 0, s, 0 }; t1 = { 0, 0, 1 }; t2 = { 1, 0, 0 }; break;
            default: nrm = { 0, 0, s }; t1 = { 1, 0, 0 }; t2 = { 0, 1, 0 }; break;
        }
    }
    int FaceOf(Vector3 d) {
        const float ax = fabsf(d.x), ay = fabsf(d.y), az = fabsf(d.z);
        if (ax >= ay && ax >= az) return d.x >= 0.0f ? 1 : 0;
        if (ay >= az) return d.y >= 0.0f ? 3 : 2;
        return d.z >= 0.0f ? 5 : 4;
    }
    float Hash3(int x, int y, int z, unsigned int seed) {
        uint32_t h = (uint32_t)x * 73856093u ^ (uint32_t)y * 19349663u ^ (uint32_t)z * 83492791u ^ seed * 2654435761u;
        h ^= h >> 13; h *= 0x5bd1e995u; h ^= h >> 15;
        return (h & 0xFFFFFF) / 16777215.0f;
    }
    // Low-frequency value noise on the sphere (rock regions): smooth, deterministic, seeded.
    float ValueNoise(Vector3 p, unsigned int seed) {
        const int x0 = (int)floorf(p.x), y0 = (int)floorf(p.y), z0 = (int)floorf(p.z);
        const float fx = p.x - x0, fy = p.y - y0, fz = p.z - z0;
        auto s = [](float t) { return t * t * (3.0f - 2.0f * t); };
        const float u = s(fx), v = s(fy), w = s(fz);
        float c[2][2][2];
        for (int k = 0; k < 2; ++k) for (int j = 0; j < 2; ++j) for (int i = 0; i < 2; ++i) c[k][j][i] = Hash3(x0 + i, y0 + j, z0 + k, seed);
        const float a = (c[0][0][0] * (1 - u) + c[0][0][1] * u) * (1 - v) + (c[0][1][0] * (1 - u) + c[0][1][1] * u) * v;
        const float b = (c[1][0][0] * (1 - u) + c[1][0][1] * u) * (1 - v) + (c[1][1][0] * (1 - u) + c[1][1][1] * u) * v;
        return a * (1 - w) + b * w;
    }
    int16_t Q(float h) { return (int16_t)std::clamp((int)lroundf(h * 10.0f), -32767, 32767); }

    // One simulation domain: cells with directions, areas, outlets and rock.
    struct Domain {
        size_t cells = 0;
        std::vector<Vector3> dir;
        std::vector<float> cellArea, h, U, rockK, hardness, strata, glacier;
        std::vector<StrataColumn> col;      // #587: the rock column per cell (empty: the old hardness noise and bands)
        unsigned int strataSeed = 0;
        std::vector<uint8_t> outlet;
    };

    // Rock and uplift of a domain from its input heights (h0) and the planet's highest input (maxH0).
    // Each cell's own values only, so `threads` (interleaved cells) never changes the result (#605).
    void SetRock(Domain& d, const std::vector<float>& h0, float maxH0, float R, unsigned int seed, const ErosionParams& p, const StrataFn* strata, int threads) {
        if (strata && *strata) { d.col.resize(d.cells); d.strataSeed = seed; } // #587
        d.U.resize(d.cells); d.rockK.resize(d.cells); d.hardness.resize(d.cells); d.strata.resize(d.cells); d.glacier.resize(d.cells);
        const int T = gBakeOld ? 1 : std::max(1, threads);
        std::vector<std::thread> pool;
        for (int t = 0; t < T; ++t) pool.emplace_back([&, t] {
        for (size_t c = t; c < d.cells; c += T) {
            if (!d.col.empty()) d.col[c] = (*strata)(d.dir[c], h0[c]);
            const Vector3 q = Vector3Scale(d.dir[c], R / 25000.0f);
            d.hardness[c] = ValueNoise(q, seed ^ 0xA11u);
            d.strata[c] = std::clamp((ValueNoise(Vector3Scale(q, 0.7f), seed ^ 0x57Au) - 0.55f) / 0.15f, 0.0f, 1.0f);
            d.rockK[c] = p.k * (1.6f - 1.2f * d.hardness[c]);
            // A floor of 5% for all land: uplift only in proportion to the input left wide low plains dead flat, with
            // straight 8-direction river traces across them (#355, seed 7).
            d.U[c] = h0[c] > 0.0f ? p.uplift * (0.05f + 0.95f * h0[c] / maxH0) : 0.0f;
            if (!d.col.empty()) d.U[c] *= d.col[c].upliftMul; // (#2524) a swamp is not lifted: it stays a low floor
            // Ice-age glaciers (#358): above a snowline of p.glacialLine m at the equator, falling to sea level by
            // |latitude| ~0.8; full strength 300 m above it.
            {
                const float lat = fabsf(d.dir[c].y);
                const float line = p.glacialLine * (1.0f - std::clamp((lat - 0.3f) / 0.5f, 0.0f, 1.0f));
                d.glacier[c] = p.glacial > 0.0f ? std::clamp((h0[c] - line) / 300.0f, 0.0f, 1.0f) : 0.0f;
            }
        }
        });
        for (auto& th : pool) th.join();
    }

    // Seconds per part of Simulate (#605): setup, flood, glacial, stream power, talus, wind.
    struct SimProfile { double s[6] = {}; void add(const SimProfile& o) { for (int k = 0; k < 6; ++k) s[k] += o.s[k]; } };
    const char* const kSimParts[6] = { "setup", "flood", "glacial", "stream", "talus", "wind" };
    // Faces refined at once (a face's working set is ~250 MB): one per thread, up to all 6, each starting as soon as one
    // finishes. Most of a face's simulation (flood, talus, glacial) runs on one thread, so 3 at a time left 13 of 16
    // threads idle through it (#605), and the old rule of 2 threads a face ran 2 at a time on 4 threads, half the CPU
    // idle (faces 76.5 s wall, now 64.3, #1914). The result doesn't depend on it (each face alone; their threads are exact).
    int kParallelFaces(int T) {
        if (gBakeOld) return std::clamp(T / 4, 1, 3);
        return std::clamp(T, 1, 6);
    }

    // A monotone radix heap for the priority flood (#605): it pops (height, cell) pairs in exactly the order the binary
    // heap of std::pair<float, int> did - the keys are the same total order (height first, then the cell index), so the
    // flood visits the cells in the same order and the bake is unchanged - but pushes are O(1) and pops cheap. Valid
    // because the flood never pushes a key below the last one popped (filled heights only rise outward).
    class RadixHeap {
    public:
        static uint64_t Key(float h, int c) {
            uint32_t b; memcpy(&b, &h, 4);
            b = (b & 0x80000000u) ? ~b : (b | 0x80000000u); // order-preserving float -> unsigned
            return ((uint64_t)b << 32) | (uint32_t)c;
        }
        void push(uint64_t k) { buckets[Bucket(k)].push_back(k); ++count; }
        bool empty() const { return count == 0; }
        uint64_t pop() {
            if (buckets[0].empty()) {
                int i = 1;
                while (buckets[i].empty()) ++i;
                last = *std::min_element(buckets[i].begin(), buckets[i].end());
                for (uint64_t k : buckets[i]) buckets[Bucket(k)].push_back(k);
                buckets[i].clear();
            }
            const uint64_t k = buckets[0].back(); buckets[0].pop_back(); --count;
            return k;
        }
        void reset() { for (auto& b : buckets) b.clear(); last = 0; count = 0; }
    private:
        std::vector<uint64_t> buckets[65];
        uint64_t last = 0;
        size_t count = 0;
        int Bucket(uint64_t k) const { return k == last ? 0 : 64 - __builtin_clzll(k ^ last); }
    };

    // A barrier for the stream pool: spins briefly, then yields.
    struct SpinBarrier {
        explicit SpinBarrier(int n) : n(n) {}
        void wait() {
            const int g = gen.load(std::memory_order_acquire);
            if (count.fetch_add(1, std::memory_order_acq_rel) == n - 1) { count.store(0, std::memory_order_relaxed); gen.fetch_add(1, std::memory_order_release); return; }
            for (int spins = 0; gen.load(std::memory_order_acquire) == g; ++spins) if (spins > 64) std::this_thread::yield(); // never sleeps: a sleep is a whole timer tick (up to 15.6 ms) per level, #621
        }
        const int n;
        std::atomic<int> count{ 0 }, gen{ 0 };
    };

    // The implicit stream power on several threads, with exactly the serial pass's result (#605). The serial pass walks
    // the flood order and reads each receiver's height as it stands: updated this step when the receiver came earlier in
    // the order, the step's starting height when later (a back edge). Here each cell gets a level one past its receiver's
    // (0 on a back edge: its receiver's starting height is saved first), the cells of one level run in parallel, and the
    // levels in turn; small levels run on the calling thread alone. Every cell computes what the serial pass computes.
    class StreamPool {
    public:
        explicit StreamPool(int threads) : T(threads), bar(threads) { for (int t = 1; t < T; ++t) workers.emplace_back([this, t] { loop(t); }); }
        ~StreamPool() { { std::lock_guard<std::mutex> l(m); quit = true; ++stepGen; } cv.notify_all(); for (auto& w : workers) w.join(); }
        void plan(const std::vector<int>& order, const std::vector<int>& recv, const std::vector<uint8_t>& outlet, const float* heights) {
            const size_t cells = recv.size();
            receiver = recv.data(); h = heights;
            pos.resize(cells); lvl.assign(cells, -1); back.assign(cells, 0); rv.resize(cells); backList.clear();
            for (size_t k = 0; k < order.size(); ++k) pos[order[k]] = (int)k;
            int maxLvl = -1;
            for (int c : order) {
                const int r = recv[c];
                if (r == c || outlet[c]) continue;
                if (pos[r] < pos[c]) lvl[c] = lvl[r] + 1; // an unchanging receiver (-1) puts it at level 0
                else { lvl[c] = 0; back[c] = 1; backList.push_back(c); }
                maxLvl = std::max(maxLvl, lvl[c]);
            }
            std::vector<int> start(maxLvl + 2, 0);
            for (int c : order) if (lvl[c] >= 0) ++start[lvl[c] + 1];
            for (int l = 0; l <= maxLvl; ++l) start[l + 1] += start[l];
            cellsByLvl.resize(start[maxLvl + 1]);
            { std::vector<int> at(start.begin(), start.end() - 1); for (int c : order) if (lvl[c] >= 0) cellsByLvl[at[lvl[c]]++] = c; }
            items.clear();
            for (int l = 0; l <= maxLvl; ++l) {
                const bool par = start[l + 1] - start[l] >= kParallelLevel;
                if (!par && !items.empty() && !items.back().par) items.back().end = start[l + 1];
                else items.push_back({ start[l], start[l + 1], par });
            }
        }
        template <class F> void stream(F& f) {
            fn = [](void* ctx, int c, float hr) { (*(F*)ctx)(c, hr); };
            ctx = &f;
            for (int c : backList) rv[c] = h[receiver[c]];
            { std::lock_guard<std::mutex> l(m); ++stepGen; } cv.notify_all(); // the workers start (they wait on the condition between steps, not spinning)
            work(0);
        }
    private:
        static constexpr int kParallelLevel = 4096;
        struct Item { int begin, end; bool par; };
        int T;
        SpinBarrier bar;
        std::vector<std::thread> workers;
        bool quit = false;
        std::mutex m; std::condition_variable cv; uint64_t stepGen = 0; // the step start (#621)
        const int* receiver = nullptr; const float* h = nullptr;
        std::vector<int> pos, lvl, cellsByLvl, backList;
        std::vector<uint8_t> back;
        std::vector<float> rv;
        std::vector<Item> items;
        void (*fn)(void*, int, float) = nullptr; void* ctx = nullptr;
        float recvH(int c) const { return back[c] ? rv[c] : h[receiver[c]]; }
        void work(int t) {
            bool prevSerial = true; // the start signal stands for the first item's barrier
            for (size_t k = 0; k < items.size(); ++k) {
                const Item& it = items[k];
                if (!it.par) { if (t == 0) for (int i = it.begin; i < it.end; ++i) fn(ctx, cellsByLvl[i], recvH(cellsByLvl[i])); prevSerial = true; continue; }
                if (prevSerial && k > 0) bar.wait(); // the serial levels before it are done
                for (int i = it.begin + t; i < it.end; i += T) fn(ctx, cellsByLvl[i], recvH(cellsByLvl[i]));
                bar.wait();                            // the whole level is done
                prevSerial = false;
            }
            bar.wait(); // the step is done on every thread before the caller moves on (and replans)
        }
        void loop(int t) {
            uint64_t seen = 0;
            for (;;) {
                { std::unique_lock<std::mutex> l(m); cv.wait(l, [&] { return stepGen != seen; }); seen = stepGen; if (quit) return; }
                work(t);
            }
        }
    };

    // Stream power + talus for `steps` steps (see erosion.h). nbOf(c, k) = the k-th of 8 neighbours or -1.
    template <class NB>
    void Simulate(Domain& d, NB&& nbOf, int steps, const ErosionParams& p, float R, unsigned int seed, float kScale, std::vector<float>* filledOut = nullptr, std::vector<float>* windOut = nullptr, SimProfile* prof = nullptr, int threads = 1, bool fine = false) {
        const size_t cells = d.cells;
        // #633: the talus limit varies (valley walls were planes at exactly one angle: perfect V gorges under every
        // fall). Per cell a factor 0.6-1.4 from value noise at ~260 and ~95 m, and per 30 m height band 0.8-1.25 (the
        // bands' heights wobble by cell): walls come out with steeper and gentler stretches, ledges and benches.
        std::vector<float> talusVar, talusBandOff;
        std::vector<int> wide; // #633: channel cells for the lateral erosion (fine grid), refreshed with each flood
        if (!gBakeOld) {
            talusVar.resize(cells); talusBandOff.resize(cells);
            for (size_t c = 0; c < cells; ++c) {
                const float n = 0.65f * ValueNoise(Vector3Scale(d.dir[c], R / 260.0f), seed ^ 0x7A1u) + 0.35f * ValueNoise(Vector3Scale(d.dir[c], R / 95.0f), seed ^ 0x7A2u);
                talusVar[c] = 0.6f + 0.8f * std::clamp((n - 0.25f) / 0.5f, 0.0f, 1.0f);
                talusBandOff[c] = 30.0f * ValueNoise(Vector3Scale(d.dir[c], R / 700.0f), seed ^ 0x7A3u);
            }
        }
        using Clock = std::chrono::steady_clock;
        auto tick = Clock::now();
        auto lap = [&](int k) { if (!prof) return; const auto t = Clock::now(); prof->s[k] += std::chrono::duration<double>(t - tick).count(); tick = t; }; // #605
        const float stratumOffset = Hash3(1, 2, 3, seed) * 120.0f;
        auto capRock = [&](float hc) { return fmodf(hc + stratumOffset + 1200.0f, 120.0f) < 36.0f; }; // the hard 30% of each 120 m band
        const bool layered = !d.col.empty(); // #587: the rock column's layer at the cell's current height
        auto erodibility = [&](size_t c, float hc) {
            if (layered) return p.k * kScale * Strata_Erodibility(Strata_RockAt(d.col[c], hc, d.strataSeed)) * d.col[c].kMul; // #1990: x the biome's
            const float k = d.rockK[c] * kScale;
            if (d.strata[c] <= 0.0f) return k;
            const float bandK = capRock(hc) ? 0.15f : 1.6f;
            return k * (1.0f + (bandK - 1.0f) * d.strata[c]);
        };
        std::vector<float> hf(cells), area(cells), areaM(gBakeOld ? 0 : cells), areaG(gBakeOld ? 0 : cells), recvL(gBakeOld ? 0 : cells),
                           areaMemo(gBakeOld ? 0 : cells, -1.0f); // #1914: the area areaM/areaG were computed for
        std::vector<int> recvMemo(gBakeOld ? 0 : cells, -1);
        std::vector<int> receiver(cells), order;
        std::vector<float> hsDelta; // #1884: the hillslope pass's changes (applied after it, so the scan order doesn't matter)
        // Wind (#370): per cell its downwind and upwind neighbours (latitude bands: trade winds blowing west and toward the
        // equator below ~30 deg, westerlies east and poleward to ~60, polar easterlies beyond), the wind's speed there, and
        // how dry the band is (the subtropical desert belt around 25 deg, a weaker polar one; the wet equator and
        // mid-latitudes barely).
        std::vector<int> downwind, upwind;
        std::vector<float> windSpeed, dryLat, windDelta, windE; std::vector<int> windN, windDrop;
        if (p.wind > 0.0f) {
            downwind.assign(cells, -1); upwind.assign(cells, -1); windSpeed.assign(cells, 0.0f); dryLat.assign(cells, 0.0f); windDelta.assign(cells, 0.0f);
            for (size_t c = 0; c < cells; ++c) {
                const Vector3 up = d.dir[c];
                Vector3 east = Vector3CrossProduct({ 0, 1, 0 }, up);
                if (Vector3LengthSqr(east) < 1e-6f) continue; // the poles: calm
                east = Vector3Normalize(east);
                const Vector3 north = Vector3CrossProduct(up, east);
                const float latDeg = det::Asinf(std::clamp(up.y, -1.0f, 1.0f)) * RAD2DEG, a = fabsf(latDeg), hemi = latDeg >= 0.0f ? 1.0f : -1.0f;
                Vector3 w; float speed;
                if (a < 30.0f) { w = Vector3Add(Vector3Scale(east, -1.0f), Vector3Scale(north, -0.35f * hemi)); speed = 1.0f; }      // trades: west, equatorward
                else if (a < 60.0f) { w = Vector3Add(east, Vector3Scale(north, 0.3f * hemi)); speed = 1.2f; }                         // westerlies: east, poleward
                else { w = Vector3Add(Vector3Scale(east, -1.0f), Vector3Scale(north, -0.2f * hemi)); speed = 0.8f; }                 // polar easterlies
                w = Vector3Normalize(w);
                float bestDown = -2.0f, bestUp = 2.0f;
                for (int k = 0; k < 8; ++k) {
                    const int o = nbOf(c, k);
                    if (o < 0) continue;
                    const float dot = Vector3DotProduct(Vector3Normalize(Vector3Subtract(d.dir[o], up)), w);
                    if (dot > bestDown) { bestDown = dot; downwind[c] = o; }
                    if (dot < bestUp) { bestUp = dot; upwind[c] = o; }
                }
                windSpeed[c] = speed;
                dryLat[c] = det::Expf(-((a - 25.0f) * (a - 25.0f)) / (2.0f * 9.0f * 9.0f)) + 0.4f * det::Expf(-((a - 75.0f) * (a - 75.0f)) / (2.0f * 10.0f * 10.0f));
            }
        }
        // #1914: the unit-sphere distance to each of the 8 neighbours, once (the talus took 8 square roots a cell every other
        // step). The same bits as computing it in place. Only for the coarse grid (43 MB); a fine face's table would be
        // 130 MB more on its ~250 MB, six at once, so the faces still compute it.
        std::vector<float> nbD;
        if (cells <= (size_t)2000000) {
            nbD.resize(cells * 8);
            for (size_t c = 0; c < cells; ++c)
                for (int k = 0; k < 8; ++k) { const int o = nbOf(c, k); nbD[c * 8 + k] = o < 0 ? 0.0f : Vector3Distance(d.dir[c], d.dir[o]); }
        }
        auto nbDist = [&](size_t c, int k, int o) { return nbD.empty() ? Vector3Distance(d.dir[c], d.dir[o]) : nbD[c * 8 + k]; };
        std::vector<uint8_t> seen(cells);
        std::unique_ptr<StreamPool> pool; // #605: the stream power on `threads` threads (the coarse pass; the faces run side by side)
        if (threads > 1 && !gBakeOld) pool = std::make_unique<StreamPool>(threads);
        order.reserve(cells);
        using Item = std::pair<float, int>;
        int step = 0;
        RadixHeap rh; // #605: the same pop order as the binary heap (gBakeOld), faster
        auto flood = [&] {
            std::priority_queue<Item, std::vector<Item>, std::greater<Item>> pq;
            rh.reset();
            auto push = [&](float v, int c) { if (gBakeOld) pq.push({ v, c }); else rh.push(RadixHeap::Key(v, c)); };
            auto empty = [&] { return gBakeOld ? pq.empty() : rh.empty(); };
            std::fill(seen.begin(), seen.end(), 0);
            order.clear();
            for (size_t c = 0; c < cells; ++c)
                if (d.outlet[c]) { hf[c] = d.h[c]; receiver[c] = (int)c; seen[c] = 1; push(d.h[c], (int)c); }
            if (empty()) { // no sea: the lowest cell drains everything
                size_t lo = 0; for (size_t c = 1; c < cells; ++c) if (d.h[c] < d.h[lo]) lo = c;
                hf[lo] = d.h[lo]; receiver[lo] = (int)lo; seen[lo] = 1; push(d.h[lo], (int)lo);
            }
            while (!empty()) {
                int c;
                if (gBakeOld) { c = pq.top().second; pq.pop(); } else c = (int)(uint32_t)rh.pop();
                order.push_back(c);
                for (int k = 0; k < 8; ++k) {
                    const int o = nbOf((size_t)c, k);
                    if (o < 0 || seen[o]) continue;
                    seen[o] = 1;
                    hf[o] = std::max(d.h[o], hf[c] + 1e-3f * (1.0f + 4.0f * Hash3(o, step, 7, seed))); // jittered across flats
                    receiver[o] = c;
                    push(hf[o], o);
                }
            }
            for (int c : order) { // the receiver on the filled surface (the flood parent where none is lower)
                if (receiver[c] == c) continue;
                if (p.randomReceivers) {
                    // #1884: one of the lower neighbours, odds by slope, rolled again each flood (seeded: the bake stays
                    // deterministic). Over the floods the flow spreads as over a smooth surface instead of along the
                    // 8 grid directions. A lower neighbour comes earlier in `order` (lower hf), as the steepest one did.
                    int lower[8]; float slope[8], sum = 0.0f; int n = 0;
                    for (int k = 0; k < 8; ++k) {
                        const int o = nbOf((size_t)c, k);
                        if (o < 0 || hf[o] >= hf[c]) continue;
                        const float s = (hf[c] - hf[o]) / (nbDist((size_t)c, k, o) * R);
                        slope[n] = s * s; // (squared: the steepest still wins most rolls, so channels stay single threads; GUESS)
                        sum += slope[n]; lower[n++] = o;
                    }
                    if (n == 0 || sum <= 0.0f) continue;
                    float roll = Hash3(c, step, 0x1884, seed) * sum;
                    int pick = n - 1;
                    for (int i = 0; i < n - 1; ++i) { roll -= slope[i]; if (roll < 0.0f) { pick = i; break; } }
                    receiver[c] = lower[pick];
                    continue;
                }
                float best = 0.0f;
                for (int k = 0; k < 8; ++k) {
                    const int o = nbOf((size_t)c, k);
                    if (o < 0 || hf[o] >= hf[c]) continue; // not lower: never steeper than 0 (#605: skips the distance)
                    const float s = (hf[c] - hf[o]) / (nbDist((size_t)c, k, o) * R);
                    if (s > best) { best = s; receiver[c] = o; }
                }
            }
            for (size_t c = 0; c < cells; ++c) area[c] = d.cellArea[c];
            for (size_t k = order.size(); k-- > 0;) { const int c = order[k]; if (receiver[c] != c) area[receiver[c]] += area[c]; }
            if (!gBakeOld) // #605: what the stream power needs per cell changes only here; once per flood, not every step
                for (size_t c = 0; c < cells; ++c) {
                    // #1914: recomputed only where the area or the receiver changed since the last flood (the same bits:
                    // pure functions of them); most hillslope cells keep their own area, and the powers are the cost.
                    if (area[c] != areaMemo[c]) { areaM[c] = det::Powf(area[c], p.m); areaG[c] = det::Root4f(area[c]); areaMemo[c] = area[c]; }
                    if (receiver[c] != recvMemo[c]) { recvL[c] = Vector3Distance(d.dir[c], d.dir[receiver[c]]) * R; recvMemo[c] = receiver[c]; }
                }
        };
        lap(0);
        for (step = 0; step < steps; ++step) {
            if (PlanetErosion_Aborted()) break; // #2279: a cancelled bake stops at the next step
            if (kScale == 1.0f) gBakeProgress.store(0.3f * (float)step / (float)std::max(1, steps), std::memory_order_relaxed); // the coarse pass
            if (step % std::max(1, p.floodEvery) == 0) {
                flood();
                if (pool) pool->plan(order, receiver, d.outlet, d.h.data());
                if (fine && !gBakeOld) { wide.clear(); for (int c : order) if (area[c] >= 5.0e6f && !d.outlet[c]) wide.push_back(c); } // #633: the channel cells, in flood order
                lap(1);
                // Glacial troughs (#358): ice fills each valley to a thickness growing with its drainage area (~45 m
                // at 1 km^2, at most 200 m); valley walls standing below that ice surface are ground back, so V
                // valleys widen into U troughs. Per flood interval, a share of the wall above the floor goes.
                if (p.glacial > 0.0f)
                    for (int c : order) {
                        const float g = d.glacier[c];
                        if (g <= 0.0f || d.outlet[c]) continue;
                        const float ice = g * std::min(200.0f, 1.4f * det::Root4f(area[c]));
                        if (ice < 5.0f) continue;
                        const float top = d.h[c] + ice;
                        for (int k = 0; k < 8; ++k) {
                            const int o = nbOf((size_t)c, k);
                            if (o < 0 || d.outlet[o] || d.h[o] <= d.h[c] || d.h[o] >= top) continue;
                            d.h[o] -= 0.15f * g * (d.h[o] - d.h[c]) * (1.0f - (d.h[o] - d.h[c]) / ice);
                        }
                    }
                lap(2);
            }
            // Implicit stream power, receivers first. hr: the receiver's height as the serial pass in `order` reads it.
            auto streamCell = [&](int c, float hr) {
                if (hf[c] > d.h[c] + 1e-3f) { d.h[c] += d.U[c]; return; } // a filled depression: a lake bed, no incision
                const int r = receiver[c];
                const float L = gBakeOld ? Vector3Distance(d.dir[c], d.dir[r]) * R : recvL[c];
                const float ek = erodibility(c, d.h[c]);
                float f = ek * (gBakeOld ? det::Powf(area[c], p.m) : areaM[c]) / L;
                if (const float g = d.glacier[c]; g > 0.0f) {
                    // Glacial: erosion grows more slowly with drainage area (A^0.25, matched to the fluvial rate at
                    // 1 km^2 and p.glacial x it), so it reaches up to the valley heads: cirques, steep headwalls.
                    const float fg = ek * p.glacial * 31.6f * (gBakeOld ? det::Root4f(area[c]) : areaG[c]) / L * (layered ? d.col[c].glacialMul : 1.0f); // #1990: alpine ice carves deeper
                    f += (fg - f) * g;
                }
                d.h[c] = std::max((d.h[c] + d.U[c] + f * hr) / (1.0f + f), hr);
            };
            if (pool) pool->stream(streamCell);
            else
                for (int c : order) {
                    const int r = receiver[c];
                    if (r == c || d.outlet[c]) continue;
                    streamCell(c, d.h[r]);
                }
            // #633: lateral erosion on the fine grid. A river of some size wears its banks back as well as its bed, so
            // its valley gets a floor instead of a V: each step the side neighbours of a channel cell standing over it
            // lose a share of the difference, growing with the drainage (from 5 km^2; full at ~80 km^2). Only the
            // direct neighbours, so the floor is at most 3 cells (~150 m) wide; small streams keep their V-notches.
            if (fine && !gBakeOld && step % 2 == 0)
                for (int c : wide) {
                    if (hf[c] > d.h[c] + 1e-3f) continue; // lakes: no banks to wear
                    const float w = 0.03f * std::min(1.0f, 0.25f + 0.1875f * det::Log2f(area[c] / 5.0e6f));
                    for (int k = 0; k < 4; ++k) {
                        const int o = nbOf((size_t)c, k);
                        if (o < 0 || d.outlet[o] || o == receiver[c] || area[o] >= area[c]) continue;
                        const float dh = d.h[o] - d.h[c];
                        if (dh > 0.5f) d.h[o] -= w * dh;
                    }
                }
            // #1884: hillslope diffusion (soil creep): every other step (the talus takes the others), each cell moves
            // toward its 4 side neighbours by D x 2 steps / L^2 of each difference (the 4-neighbour Laplacian), capped
            // at 0.1 a neighbour for stability. Crests round over and V shoulders soften; the sea floor stays put.
            if (p.hillslope > 0.0f && step % 2 == 0) {
                hsDelta.assign(cells, 0.0f);
                auto hillslopeCells = [&](size_t c0, size_t c1) { // reads the heights only: any split, the same result
                    for (size_t c = c0; c < c1; ++c) {
                        if (d.outlet[c]) continue;
                        float dh = 0.0f;
                        for (int k = 0; k < 4; ++k) {
                            const int o = nbOf(c, k);
                            if (o < 0) continue;
                            const float L = nbDist(c, k, o) * R;
                            // #1990: the pair's mean biome creep (symmetric, so the pass still conserves mass)
                            const float D = layered ? p.hillslope * 0.5f * (d.col[c].creepMul + d.col[o].creepMul) : p.hillslope;
                            dh += std::min(2.0f * D / (L * L), 0.1f) * (d.h[o] - d.h[c]);
                        }
                        // #1965: on the fine pass creep never fills a closed hollow's deep floor (the flood filled it 0.4 m+,
                        // half a bake pond's 0.8 m minimum): it filled ~2/3 of the bake's ponds (seed 42: 609 hollows with it
                        // off, 223 on). Rims and shallow pits still round over: a 5 cm guard kept every pit on a slope, and
                        // their puddles never drained (#2018: fluid/slope-drain, fluid/flow).
                        if (fine && dh > 0.0f && hf[c] > d.h[c] + 0.4f) dh = 0.0f;
                        hsDelta[c] = dh;
                    }
                };
                if (threads > 1) { // #1914: on threads (it was serial: the coarse pass ran it on one of 16)
                    std::vector<std::thread> team;
                    const size_t per = (cells + threads - 1) / threads;
                    for (int t = 0; t < threads; ++t) team.emplace_back(hillslopeCells, std::min(cells, per * t), std::min(cells, per * (t + 1)));
                    for (auto& th : team) th.join();
                } else hillslopeCells(0, cells);
                for (size_t c = 0; c < cells; ++c) d.h[c] += hsDelta[c];
            }
            lap(3);
            if (step % 2 == 1) // talus: slopes steeper than the rock holds slump (half the excess moves down)
                for (size_t c = 0; c < cells; ++c) {
                    if (d.outlet[c]) continue;
                    const float hard = layered ? Strata_Hardness(Strata_RockAt(d.col[c], d.h[c], d.strataSeed))
                                               : std::max(d.hardness[c], d.strata[c] * (capRock(d.h[c]) ? 1.0f : 0.0f));
                    float maxSlope = p.talusSoft + (p.talusHard - p.talusSoft) * hard;
                    if (layered) maxSlope *= d.col[c].talusMul; // #1990
                    if (!talusVar.empty()) maxSlope *= talusVar[c] * (0.8f + 0.45f * Hash3((int)floorf((d.h[c] + talusBandOff[c]) / 30.0f), 0, 0, seed ^ 0x7A4u));
                    for (int k = 0; k < 8; ++k) {
                        const int o = nbOf(c, k);
                        if (o < 0) continue;
                        const float excess = d.h[c] - d.h[o] - maxSlope * nbDist(c, k, o) * R;
                        if (excess > 0.0f) { const float mv = 0.5f * excess; d.h[c] -= mv; if (!d.outlet[o]) d.h[o] += mv; }
                    }
                }
            lap(4);
            if (p.wind > 0.0f && step % 2 == 0) {
                // Aeolian erosion (#370): on dry land (the latitude belt, away from rivers: large drainage areas are wet) the
                // wind deflates ground, most on faces turned into it (yardang-like streaks along the wind), and carries
                // it to the downwind neighbour, where it settles in the lee of ridges and in basins (dune fields). Moved,
                // not lost (into the sea it is). Applied together after the pass, so the scan order doesn't matter.
                std::fill(windDelta.begin(), windDelta.end(), 0.0f);
                // One cell: how much it loses (e > 0, or false: none), and where it goes: dropAt, else spread over the n
                // cells downwind of it (n = 0: lost). Reads only; the heights change after the whole pass.
                auto windCell = [&](size_t c, float& e, int& n, int& dropAt) {
                    const int dn = downwind[c], un = upwind[c];
                    if (dn < 0 || un < 0 || d.outlet[c] || d.h[c] <= 0.0f) return false;
                    const float wet = std::clamp((det::Logf(std::max(area[c], 1.0f)) - det::Logf(2.0e6f)) / (det::Logf(2.0e7f) - det::Logf(2.0e6f)), 0.0f, 1.0f);
                    const float dry = dryLat[c] * (1.0f - wet);
                    if (dry < 0.02f) return false;
                    const float L = Vector3Distance(d.dir[c], d.dir[un]) * R;
                    const float windward = std::max(0.0f, (d.h[c] - d.h[un]) / L); // rising into the wind
                    const float lee = std::max(0.0f, (d.h[c] - d.h[dn]) / L);       // dropping away downwind: sheltered
                    e = 0.05f * p.wind * dry * windSpeed[c] * (0.3f + 4.0f * std::min(windward, 0.5f)) / (1.0f + 3.0f * lee);
                    // Saltation carries it several cells downwind (one hop left one-cell stripes: each neighbour gave it
                    // straight back the next step). It settles at the first sheltered cell: a drop behind a ridge (the lee)
                    // or a hollow lower than both its up- and downwind neighbours; with none within 8 cells it is spread
                    // along the path. Into the sea it is lost.
                    int at = (int)c; n = 0; dropAt = -1;
                    for (int hop = 0; hop < 8; ++hop) {
                        const int nx = downwind[at];
                        if (nx < 0 || d.outlet[nx]) break;
                        if (area[nx] > 2.0e7f) { n = 0; break; } // a river: it carries the sand away (it filled channels 74 m deep)
                        ++n;
                        const float Lh = Vector3Distance(d.dir[at], d.dir[nx]) * R;
                        const bool leeDrop = d.h[at] - d.h[nx] > 0.12f * Lh;
                        const int after = downwind[nx];
                        const bool hollow = after >= 0 && d.h[nx] < d.h[at] && d.h[nx] < d.h[after];
                        if (hop > 0 && (leeDrop || hollow)) { dropAt = nx; break; }
                        at = nx;
                    }
                    return true;
                };
                // Applied in cell order (the sums' order fixes the result): the path is the downwind chain from c.
                auto windApply = [&](size_t c, float e, int n, int dropAt) {
                    windDelta[c] -= e;
                    if (dropAt >= 0) windDelta[dropAt] += e;
                    else for (int k = 0, at = downwind[c]; k < n; ++k, at = downwind[at]) windDelta[at] += e / n;
                };
                if (threads > 1 && !gBakeOld) { // #605: the cells on threads (contiguous ranges), then applied in order
                    windE.resize(cells); windN.resize(cells); windDrop.resize(cells);
                    std::vector<std::thread> team;
                    const size_t per = (cells + threads - 1) / threads;
                    for (int t = 0; t < threads; ++t)
                        team.emplace_back([&, t] {
                            for (size_t c = per * t, e2 = std::min(cells, per * (t + 1)); c < e2; ++c)
                                if (!windCell(c, windE[c], windN[c], windDrop[c])) windE[c] = -1.0f;
                        });
                    for (auto& th : team) th.join();
                    for (size_t c = 0; c < cells; ++c) if (windE[c] >= 0.0f) windApply(c, windE[c], windN[c], windDrop[c]);
                } else
                    for (size_t c = 0; c < cells; ++c) { float e; int n, dropAt; if (windCell(c, e, n, dropAt)) windApply(c, e, n, dropAt); }
                for (size_t c = 0; c < cells; ++c) d.h[c] += windDelta[c];
                if (windOut) { windOut->resize(cells, 0.0f); for (size_t c = 0; c < cells; ++c) (*windOut)[c] += windDelta[c]; } // the wind's own net change (#370 evidence)
                lap(5);
            }
        }
        if (filledOut) { flood(); *filledOut = hf; } // the depressions left (ponds, #360): filled heights of the result
        lap(1);
    }

    // Bilinear on one face of a 6 x side^2 grid (values at cell centres); u, v in face coordinates, the side cells
    // spanning [-span, span] (span 1 for a plain face).
    float FaceBilinear(const std::vector<int16_t>& g, int f, int side, float u, float v, float span) {
        const float du = 2.0f * span / side;
        const float fi = std::clamp((u + span) / du - 0.5f, 0.0f, (float)(side - 1) - 1e-3f);
        const float fj = std::clamp((v + span) / du - 0.5f, 0.0f, (float)(side - 1) - 1e-3f);
        const int i = (int)fi, j = (int)fj;
        const float a = fi - i, b = fj - j;
        const int16_t* r0 = &g[((size_t)f * side + j) * side + i];
        const int16_t* r1 = r0 + side;
        return ((r0[0] * (1 - a) + r0[1] * a) * (1 - b) + (r1[0] * (1 - a) + r1[1] * a) * b) * 0.1f;
    }

    // Catmull-Rom weights of the 4 nodes around a cell at fraction t (they sum to 1).
    inline void CatmullRomWeights(float t, float w[4]) {
        const float t2 = t * t, t3 = t2 * t;
        w[0] = 0.5f * (-t3 + 2.0f * t2 - t);
        w[1] = 0.5f * (3.0f * t3 - 5.0f * t2 + 2.0f);
        w[2] = 0.5f * (-3.0f * t3 + 4.0f * t2 + t);
        w[3] = 0.5f * (t3 - t2);
    }

    // Catmull-Rom bicubic on one face (#678), the same layout as FaceBilinear: C1 across cell edges, so the slope no
    // longer jumps every cell (bilinear drew the grid as squares and diagonal bands in every hillshade). It interpolates
    // (each node keeps its baked value: river beds, lake shores and peaks stay where the bake put them; a cubic B-spline
    // would lower one-cell channels by a third and every peak); the price is a small overshoot beside a sharp step (at
    // most ~7% of the step). Nodes past the face's last row repeat it.
    float FaceCatmullRom(const std::vector<int16_t>& g, int f, int side, float u, float v, float span) {
        const float du = 2.0f * span / side;
        const float fi = std::clamp((u + span) / du - 0.5f, 0.0f, (float)(side - 1) - 1e-3f);
        const float fj = std::clamp((v + span) / du - 0.5f, 0.0f, (float)(side - 1) - 1e-3f);
        const int i = (int)fi, j = (int)fj;
        float wu[4], wv[4];
        CatmullRomWeights(fi - i, wu);
        CatmullRomWeights(fj - j, wv);
        int ci[4], cj[4];
        for (int k = 0; k < 4; ++k) { ci[k] = std::clamp(i - 1 + k, 0, side - 1); cj[k] = std::clamp(j - 1 + k, 0, side - 1); }
        const int16_t* base = &g[(size_t)f * side * side];
        float sum = 0.0f;
        for (int r = 0; r < 4; ++r) {
            const int16_t* row = base + (size_t)cj[r] * side;
            sum += wv[r] * (wu[0] * row[ci[0]] + wu[1] * row[ci[1]] + wu[2] * row[ci[2]] + wu[3] * row[ci[3]]);
        }
        return sum * 0.1f;
    }
    bool gBakeBilinear = [] { const char* e = getenv("RAYLIBGAME_BAKE_BILINEAR"); return e && e[0] == '1'; }(); // #678 A/B
    inline float FaceSample(const std::vector<int16_t>& g, int f, int side, float u, float v, float span) {
        return gBakeBilinear ? FaceBilinear(g, f, side, u, v, span) : FaceCatmullRom(g, f, side, u, v, span);
    }

    // Hillshaded map of one face of a side^2-per-face grid (#355 evidence).
    void DumpFace(const char* path, const float* h, int N, float cell) {
        Image img = GenImageColor(N, N, BLACK);
        auto H = [&](int i, int j) { i = std::clamp(i, 0, N - 1); j = std::clamp(j, 0, N - 1); return h[(size_t)j * N + i]; };
        for (int j = 0; j < N; ++j)
            for (int i = 0; i < N; ++i) {
                const float gx = (H(i + 1, j) - H(i - 1, j)) / (2 * cell), gy = (H(i, j + 1) - H(i, j - 1)) / (2 * cell);
                const Vector3 nrm = Vector3Normalize({ -gx, 1.0f, -gy });
                const float shade = std::clamp(0.35f + 0.75f * Vector3DotProduct(nrm, Vector3Normalize({ -0.6f, 0.7f, -0.4f })), 0.0f, 1.0f);
                const float e = H(i, j);
                const Vector3 c = e <= 0.0f ? Vector3{ 0.15f, 0.3f, 0.6f } : e < 200.0f ? Vector3{ 0.35f, 0.6f, 0.3f } : e < 700.0f ? Vector3{ 0.5f, 0.5f, 0.35f } : Vector3{ 0.85f, 0.85f, 0.9f };
                ImageDrawPixel(&img, i, j, { (unsigned char)(255 * c.x * shade), (unsigned char)(255 * c.y * shade), (unsigned char)(255 * c.z * shade), 255 });
            }
        ExportImage(img, path);
        UnloadImage(img);
    }
    bool DumpOn() { const char* e = getenv("RAYLIBGAME_EROSION_DUMP"); return e && e[0] == '1'; }

    // #1905: RAYLIBGAME_BAKE_STAGE_HASH=1 logs an FNV hash of the bake's state after each stage, so two platforms' logs
    // show the first stage where their bits part.
    bool StageHashOn() { static const bool on = EnvFlag("RAYLIBGAME_BAKE_STAGE_HASH"); return on; }
    template <class T> uint64_t HashBits(const std::vector<T>& v, uint64_t h = 1469598103934665603ull) {
        const unsigned char* b = reinterpret_cast<const unsigned char*>(v.data());
        for (size_t k = 0; k < v.size() * sizeof(T); ++k) h = (h ^ b[k]) * 1099511628211ull;
        return h;
    }
    void StageHash(const char* stage, int face, const Domain& d, const std::vector<float>& h0) {
        if (!StageHashOn()) return;
        LOG_INFO("Erosion", "stage hash %s face %d: dir %016llx h0 %016llx h %016llx U %016llx rockK %016llx strata %016llx glacier %016llx\n", stage, face,
            (unsigned long long)HashBits(d.dir), (unsigned long long)HashBits(h0), (unsigned long long)HashBits(d.h), (unsigned long long)HashBits(d.U),
            (unsigned long long)HashBits(d.rockK), (unsigned long long)HashBits(d.strata), (unsigned long long)HashBits(d.glacier));
    }

    // Before/after/difference of one face (#358 evidence): `beforePath` holds an earlier run's heights (int side, then
    // floats). Writes erosion_compare.png (the 512-cell window with the most change: before | after | difference, 2x)
    // and erosion_compare_face.png (the whole face, difference over the after hillshade). Difference: red = lowered,
    // blue = raised, full colour at 150 m.
    void DumpCompare(const char* beforePath, const float* after, int N, float cell, const Vector3* dirs = nullptr) {
        FILE* fi = fopen(beforePath, "rb");
        if (!fi) { printf("erosion: compare: cannot read %s\n", beforePath); return; }
        int n0 = 0;
        std::vector<float> before((size_t)N * N);
        const bool ok = fread(&n0, sizeof n0, 1, fi) == 1 && n0 == N && fread(before.data(), sizeof(float), before.size(), fi) == before.size();
        fclose(fi);
        if (!ok) { printf("erosion: compare: %s does not match this face (%d vs %d cells)\n", beforePath, n0, N); return; }
        auto shadeAt = [&](const float* h, int i, int j) {
            auto H = [&](int a, int b) { a = std::clamp(a, 0, N - 1); b = std::clamp(b, 0, N - 1); return h[(size_t)b * N + a]; };
            const float gx = (H(i + 1, j) - H(i - 1, j)) / (2 * cell), gy = (H(i, j + 1) - H(i, j - 1)) / (2 * cell);
            const Vector3 nrm = Vector3Normalize({ -gx, 1.0f, -gy });
            return std::clamp(0.35f + 0.75f * Vector3DotProduct(nrm, Vector3Normalize({ -0.6f, 0.7f, -0.4f })), 0.0f, 1.0f);
        };
        auto terrain = [&](const float* h, int i, int j) -> Color {
            const float e = h[(size_t)j * N + i], s = shadeAt(h, i, j);
            const Vector3 c = e <= 0.0f ? Vector3{ 0.15f, 0.3f, 0.6f } : e < 200.0f ? Vector3{ 0.35f, 0.6f, 0.3f } : e < 700.0f ? Vector3{ 0.5f, 0.5f, 0.35f } : Vector3{ 0.85f, 0.85f, 0.9f };
            return { (unsigned char)(255 * c.x * s), (unsigned char)(255 * c.y * s), (unsigned char)(255 * c.z * s), 255 };
        };
        auto diffColor = [&](int i, int j) -> Color {
            const float g = 0.25f + 0.6f * shadeAt(after, i, j); // grey hillshade under the colour
            const float dlt = after[(size_t)j * N + i] - before[(size_t)j * N + i];
            const float t = std::clamp(fabsf(dlt) / 150.0f, 0.0f, 1.0f), a = fabsf(dlt) < 2.0f ? 0.0f : 0.25f + 0.75f * t;
            const Vector3 tint = dlt < 0.0f ? Vector3{ 1.0f, 0.15f, 0.1f } : Vector3{ 0.15f, 0.45f, 1.0f };
            return { (unsigned char)(255 * (g * (1 - a) + tint.x * a)), (unsigned char)(255 * (g * (1 - a) + tint.y * a)), (unsigned char)(255 * (g * (1 - a) + tint.z * a)), 255 };
        };
        // Stats, and the window with the most change (summed |difference| on a 32-cell grid).
        double sum = 0; float maxCutD = 0, maxRaiseD = 0; size_t changed = 0, cutAt = 0;
        const int B = 32, nb = N / B;
        std::vector<double> block((size_t)nb * nb, 0.0);
        for (int j = 0; j < N; ++j)
            for (int i = 0; i < N; ++i) {
                const float dlt = after[(size_t)j * N + i] - before[(size_t)j * N + i];
                sum += fabsf(dlt); changed += fabsf(dlt) >= 2.0f;
                if (-dlt > maxCutD) { maxCutD = -dlt; cutAt = (size_t)j * N + i; }
                maxRaiseD = std::max(maxRaiseD, dlt);
                if (i / B < nb && j / B < nb) block[(size_t)(j / B) * nb + i / B] += fabsf(dlt);
            }
        const int W = std::min(512, N), wb = W / B;
        int bi = 0, bj = 0; double best = -1;
        for (int j = 0; j + wb <= nb; ++j)
            for (int i = 0; i + wb <= nb; ++i) {
                double s = 0;
                for (int b = 0; b < wb; ++b) for (int a = 0; a < wb; ++a) s += block[(size_t)(j + b) * nb + i + a];
                if (s > best) { best = s; bi = i * B; bj = j * B; }
            }
        printf("erosion: compare: %zu of %d cells changed by 2 m or more, mean |change| %.2f m, lowered up to %.0f m, raised up to %.0f m; window at cells (%d, %d) %.0f m wide\n",
               changed, N * N, sum / ((double)N * N), maxCutD, maxRaiseD, bi, bj, W * cell);
        if (dirs) { // where to look in the game: RAYLIBGAME_SPAWN_DIR takes these
            const Vector3 wc = dirs[(size_t)(bj + W / 2) * N + bi + W / 2], dc = dirs[cutAt];
            printf("erosion: compare: window centre dir %.6f,%.6f,%.6f; deepest cut (%.0f m, %.0f m high after) dir %.6f,%.6f,%.6f\n",
                   wc.x, wc.y, wc.z, maxCutD, after[cutAt], dc.x, dc.y, dc.z);
        }
        const int S = 2, gap = 8; // 2x zoom, panels side by side
        Image img = GenImageColor(3 * W * S + 2 * gap, W * S + 28, { 20, 20, 24, 255 });
        for (int j = 0; j < W; ++j)
            for (int i = 0; i < W; ++i) {
                const Color c[3] = { terrain(before.data(), bi + i, bj + j), terrain(after, bi + i, bj + j), diffColor(bi + i, bj + j) };
                for (int p = 0; p < 3; ++p) ImageDrawRectangle(&img, p * (W * S + gap) + i * S, 28 + j * S, S, S, c[p]);
            }
        ImageDrawText(&img, "BEFORE", 8, 6, 20, RAYWHITE);
        ImageDrawText(&img, "AFTER", W * S + gap + 8, 6, 20, RAYWHITE);
        ImageDrawText(&img, "DIFFERENCE  red = lowered  blue = raised  (full at 150 m)", 2 * (W * S + gap) + 8, 6, 20, RAYWHITE);
        ExportImage(img, "erosion_compare.png");
        UnloadImage(img);
        Image face = GenImageColor(N, N, BLACK);
        for (int j = 0; j < N; ++j) for (int i = 0; i < N; ++i) ImageDrawPixel(&face, i, j, diffColor(i, j));
        ImageDrawRectangleLines(&face, { (float)bi, (float)bj, (float)W, (float)W }, 3, YELLOW);
        ExportImage(face, "erosion_compare_face.png");
        UnloadImage(face);
    }
}

uint64_t ErosionParamsKey(const ErosionParams& p) {
    uint64_t h = 1469598103934665603ull;
    auto mix = [&h](const void* v, size_t n) { const unsigned char* b = (const unsigned char*)v; for (size_t i = 0; i < n; ++i) { h ^= b[i]; h *= 1099511628211ull; } };
    const uint32_t ver = kErosionBakeVersion; mix(&ver, sizeof ver);
    for (float f : { p.cell, p.k, p.m, p.uplift, p.talusSoft, p.talusHard, p.glacial, p.glacialLine, p.start, p.wind, p.hillslope }) mix(&f, sizeof f);
    if (p.coarseDt != 1.0f) mix(&p.coarseDt, sizeof p.coarseDt); // #1957 (mixed only when != 1)
    for (int i : { p.steps, p.floodEvery, p.refine, p.refineSteps, p.margin, (int)p.randomReceivers }) mix(&i, sizeof i);
    if (p.biomeKey) mix(&p.biomeKey, sizeof p.biomeKey); // #1990 (0 mixes nothing)
    if (p.landKey) mix(&p.landKey, sizeof p.landKey); // #504: a world's generation parameters (0: defaults, old caches still load)
    { const float span = NoiseSeedSpanUnits(); if (span != 64.0f) mix(&span, sizeof span); } // #532: the noise offsets (an A/B span bakes its own)
    if (!gStrataFolds) { const int nf = 0x591; mix(&nf, sizeof nf); }                                    // #591 A/B: RAYLIBGAME_FOLDS=0 bakes its own
    if (!gStrataBeds) { const int nb = 0x2064; mix(&nb, sizeof nb); }                                    // #2064 A/B: RAYLIBGAME_STRATA_BEDS=0
    if (!gStrataClimate) { const int nc = 0x1990C; mix(&nc, sizeof nc); }                                // #1990 step 4 A/B: RAYLIBGAME_STRATA_CLIMATE=0
    if (BakeRiversOld()) { const int nr = 0x547; mix(&nr, sizeof nr); } // #547 A/B: no final drainage pass
    if (p.bFace >= 0) { // #1988: B faces bake their own (A, -1, mixes nothing); v2: basins breached (RAYLIBGAME_B_BREACH)
        const int b = 0x19880 + p.bFace; mix(&b, sizeof b);
        const float br = getenv("RAYLIBGAME_B_BREACH") ? (float)atof(getenv("RAYLIBGAME_B_BREACH")) : 8.0f; const int v = 2; mix(&br, sizeof br); mix(&v, sizeof v);
    }
    if (const char* e = getenv("RAYLIBGAME_CANYON_GRADE"); e && e[0] == '0') { const int ng = 0x544; mix(&ng, sizeof ng); } // #544 A/B: ungraded canyons bake their own
    if (const char* e = getenv("RAYLIBGAME_SWAMP_BAKE"); e && e[0] == '0') { const int ns = 0x2524; mix(&ns, sizeof ns); } // #2524 A/B: the swamp floor after the bake
    if (const char* e = getenv("RAYLIBGAME_CLIFF_FIELD"); e && e[0] == '0') { const int nv = 0x2527; mix(&nv, sizeof nv); } // #2527 A/B: no cliff field bakes its own
    if (CliffRetreatOn()) { const int nr = 0x2530; mix(&nr, sizeof nr); for (const char* n : { "RT_NOBANK", "RT_NORIM", "RT_LIP", "RT_REACH" }) if (const char* v = getenv(n)) { mix(n, strlen(n)); mix(v, strlen(v)); } } // scratch // #2530 A/B: the retreated bake is its own cache
    if (RiverFloorOn()) { const int nf2 = 0x2516; const int v = 4; mix(&nf2, sizeof nf2); mix(&v, sizeof v); } // #2516 step 2 write-back; v: bump with riverfloor.h / riversolve.h (mixed only when on)
    return h;
}

void PlanetErosion::build(const std::function<float(Vector3, float)>& height, float planetRadius, unsigned int seedIn, const ErosionParams& p, int threads, const StrataFn& strata, const std::function<bool(const PlanetErosion::Pond&)>& pondKeep) {
    gBakeProgress.store(0.0f, std::memory_order_relaxed);
    struct BakingFlag { BakingFlag() { gBaking.store(true); ++gBakes; } ~BakingFlag() { gBaking.store(false); } } baking; // the loading screen tells a bake from a cache read (#505)
    paramsKey = ErosionParamsKey(p);
    bFace = p.bFace; // #1988
    const auto t0 = std::chrono::steady_clock::now();
    double freeMB0 = 0.0; unsigned long long faults0 = 0; Profiler_MemoryHealth(freeMB0, faults0); // #1914: the machine's state, for the profile
    R = planetRadius; seed = seedIn;
    const int T = std::max(1, threads);
    static const int di[8] = { 1, -1, 0, 0, 1, 1, -1, -1 }, dj[8] = { 0, 0, 1, -1, 1, -1, 1, -1 };
    // ---- The planet, coarse ----
    const int N = std::max(16, (int)lroundf(R * PI * 0.5f / p.cell));
    Domain d;
    d.cells = (size_t)6 * N * N;
    auto idx = [N](int f, int i, int j) { return ((size_t)f * N + j) * N + i; };
    d.dir.resize(d.cells); d.cellArea.resize(d.cells);
    const float du = 2.0f / N, side = R * du;
    for (int f = 0; f < 6; ++f) {
        Vector3 nrm, t1, t2; FaceAxes(f, nrm, t1, t2);
        for (int j = 0; j < N; ++j)
            for (int i = 0; i < N; ++i) {
                const float u = -1.0f + (i + 0.5f) * du, v = -1.0f + (j + 0.5f) * du;
                d.dir[idx(f, i, j)] = Vector3Normalize(Vector3Add(nrm, Vector3Add(Vector3Scale(t1, u), Vector3Scale(t2, v))));
                d.cellArea[idx(f, i, j)] = side * side / det::Powf(1.0f + u * u + v * v, 1.5f);
            }
    }
    auto cellOf = [&](Vector3 dv) -> int {
        const int f = FaceOf(dv);
        Vector3 nrm, t1, t2; FaceAxes(f, nrm, t1, t2);
        const float s = Vector3DotProduct(dv, nrm);
        const int i = std::clamp((int)floorf((Vector3DotProduct(dv, t1) / s + 1.0f) / du), 0, N - 1);
        const int j = std::clamp((int)floorf((Vector3DotProduct(dv, t2) / s + 1.0f) / du), 0, N - 1);
        return (int)idx(f, i, j);
    };
    std::vector<int> nb(d.cells * 8); // 8 neighbours per cell, across face edges by direction
    for (int f = 0; f < 6; ++f) {
        Vector3 nrm, t1, t2; FaceAxes(f, nrm, t1, t2);
        for (int j = 0; j < N; ++j)
            for (int i = 0; i < N; ++i) {
                const size_t c = idx(f, i, j);
                for (int k = 0; k < 8; ++k) {
                    const int ii = i + di[k], jj = j + dj[k];
                    if (ii >= 0 && jj >= 0 && ii < N && jj < N) { nb[c * 8 + k] = (int)idx(f, ii, jj); continue; }
                    const float u = -1.0f + (ii + 0.5f) * du, v = -1.0f + (jj + 0.5f) * du;
                    const int o = cellOf(Vector3Normalize(Vector3Add(nrm, Vector3Add(Vector3Scale(t1, u), Vector3Scale(t2, v)))));
                    nb[c * 8 + k] = o == (int)c ? -1 : o;
                }
            }
    }
    auto tp = std::chrono::steady_clock::now();
    auto pt = [&tp]() { const auto t = std::chrono::steady_clock::now(); const double s = std::chrono::duration<double>(t - tp).count(); tp = t; return s; }; // #605: per-pass seconds
    char pbuf[512];
    SimProfile coarseProf, faceProf[6];
    double faceT[6][4] = {}; // per face: sampling, rock, simulation, the rest (drift, ponds, dumps)
    const double tGrid = pt();
    std::vector<float> h0(d.cells);
    {
        std::vector<std::thread> pool;
        for (int t = 0; t < T; ++t) pool.emplace_back([&, t] { for (size_t c = t; c < d.cells; c += T) h0[c] = height(d.dir[c], p.cell); });
        for (auto& th : pool) th.join();
    }
    float maxH0 = 1.0f;
    for (float v : h0) maxH0 = std::max(maxH0, v);
    const double tSample = pt();
    StageHash("sampled", -1, d, h0);
    // #1957: the coarse pass takes coarseDt-times larger steps. The stream-power step is implicit (stable at any step), so
    // steps / dt with the per-step rates x dt (erodibility, uplift, hillslope, wind; glacial follows the erodibility)
    // reaches the same balance with dt-times fewer floods: 400 steps -> 100 gave the same ridges and valley network at
    // 128 m/px, coarse pass 21 s -> 6 s (seed 42, -O3). The 50 m faces keep p.
    ErosionParams pc = p;
    if (p.coarseDt > 1.0f) {
        pc.steps = std::max(1, (int)lroundf((float)p.steps / p.coarseDt));
        const float dt = (float)p.steps / (float)pc.steps; // the exact ratio after rounding
        pc.k *= dt; pc.uplift *= dt; pc.hillslope *= dt; pc.wind *= dt;
    }
    SetRock(d, h0, maxH0, R, seed, pc, &strata, T);
    const double tRock = pt();
    d.outlet.resize(d.cells); d.h.resize(d.cells);
    for (size_t c = 0; c < d.cells; ++c) { d.outlet[c] = h0[c] <= 0.0f; d.h[c] = h0[c] > 0.0f ? h0[c] * p.start : h0[c]; } // start low (uplift mode) or from the input (carve mode)
    StageHash("rock", -1, d, h0);
    const double cpuSim0 = Profiler_ThreadCpuSeconds(); // #1914: the flood is serial: CPU well below wall = the thread waited (paging, other load); CPU = wall but slow = slow clocks
    Simulate(d, [&](size_t c, int k) { return nb[c * 8 + k]; }, pc.steps, pc, R, seed, 1.0f, nullptr, nullptr, &coarseProf, T);
    const double tSim = pt(), cpuSim = Profiler_ThreadCpuSeconds() - cpuSim0;
    if (PlanetErosion_Aborted()) { n = 0; return; } // #2279: not ready(), so nothing is cached
    StageHash("simulated", -1, d, h0);
    // Back to the input's height range: the 99th percentile of land as high as the input's. (Matching only the highest
    // peak left the ranges ~30% lower than the input: p90 1041 -> 723 m on seed 42.)
    float scale = 1.0f;
    {
        std::vector<float> a, b;
        for (size_t c = 0; c < d.cells; ++c) if (!d.outlet[c]) { a.push_back(h0[c]); b.push_back(d.h[c]); }
        if (!a.empty()) {
            const size_t k = (size_t)(0.99 * (a.size() - 1));
            std::nth_element(a.begin(), a.begin() + k, a.end()); std::nth_element(b.begin(), b.begin() + k, b.end());
            scale = std::max(1.0f, a[k]) / std::max(1.0f, b[k]);
        }
    }
    heightScale = scale; // #587: the strata are laid in simulation heights (materials divide final heights by this)
    n = N;
    coarse.resize(d.cells);
    cut.resize(d.cells); // #1989: the erosion field (biome input)
    maxCut = maxRaise = 0.0f;
    for (size_t c = 0; c < d.cells; ++c) {
        const float hb = d.outlet[c] ? h0[c] : std::max(0.5f, d.h[c] * scale);
        coarse[c] = Q(hb);
        cut[c] = Q(h0[c] - hb);
        maxCut = std::max(maxCut, h0[c] - hb); maxRaise = std::max(maxRaise, hb - h0[c]);
    }
    int dumpFace = 0;
    if (DumpOn()) {
        std::vector<float> a, b; // land height percentiles, input vs baked
        for (size_t c = 0; c < d.cells; ++c) if (h0[c] > 0.0f) { a.push_back(h0[c]); b.push_back(coarse[c] * 0.1f); }
        std::sort(a.begin(), a.end()); std::sort(b.begin(), b.end());
        if (!a.empty()) {
            printf("erosion: land height percentiles (input -> baked):");
            for (float q : { 0.5f, 0.75f, 0.9f, 0.97f, 0.99f, 0.999f }) printf(" p%.1f %.0f->%.0f", q * 100, a[(size_t)(q * (a.size() - 1))], b[(size_t)(q * (b.size() - 1))]);
            printf("\n");
        }
        int bestLand = -1;
        for (int fc = 0; fc < 6; ++fc) { int land = 0; for (int k = 0; k < N * N; ++k) land += h0[(size_t)fc * N * N + k] > 0.0f; if (land > bestLand) { bestLand = land; dumpFace = fc; } }
        std::vector<float> after((size_t)N * N);
        for (size_t k = 0; k < after.size(); ++k) after[k] = coarse[(size_t)dumpFace * N * N + k] * 0.1f;
        DumpFace("erosion_before.png", &h0[(size_t)dumpFace * N * N], N, p.cell);
        DumpFace("erosion_after.png", after.data(), N, p.cell);
    }
    std::vector<float> coarseUnscaled = std::move(d.h); // the refinement continues in the simulation's own units
    coarseSeconds = std::chrono::duration<float>(std::chrono::steady_clock::now() - t0).count();
    d = Domain(); nb = std::vector<int>(); h0 = std::vector<float>(); // free the coarse working set before the faces

    // ---- Each face at `refine` x the resolution, with a margin past its edges ----
    const auto t1r = std::chrono::steady_clock::now();
    nf = fm = fe = 0; fine.clear(); fineMetres = 0.0f;
    std::vector<Pond> facePonds[6]; // per face (faces run in parallel)
    if (p.refine >= 2) {
        nf = N * p.refine; fm = p.margin; fe = nf + 2 * fm;
        fineMetres = p.cell / p.refine;
        fine.assign((size_t)6 * fe * fe, 0);
        const int FE = fe;
        const float duf = 2.0f / nf, span = 1.0f + fm * duf, sideF = R * duf;
        auto coarseUnscaledAt = [&](Vector3 dv) {
            const int f = FaceOf(dv);
            Vector3 nrm, a1, a2; FaceAxes(f, nrm, a1, a2);
            const float s = Vector3DotProduct(dv, nrm), u = Vector3DotProduct(dv, a1) / s, v = Vector3DotProduct(dv, a2) / s;
            const float fi = std::clamp((u + 1.0f) / du - 0.5f, 0.0f, (float)(N - 1) - 1e-3f), fj = std::clamp((v + 1.0f) / du - 0.5f, 0.0f, (float)(N - 1) - 1e-3f);
            const int i = (int)fi, j = (int)fj; const float a = fi - i, b = fj - j;
            const float* r0 = &coarseUnscaled[((size_t)f * N + j) * N + i];
            const float* r1 = r0 + N;
            return (r0[0] * (1 - a) + r0[1] * a) * (1 - b) + (r1[0] * (1 - a) + r1[1] * a) * b;
        };
        // Finer cells drain smaller areas: K is scaled by refine^(2m) so the coarse steady state holds, and the finer
        // valleys appear on top of it.
        const float kScale = det::Powf((float)(p.refine * p.refine), p.m);
        auto refineFace = [&, FE](int f, int sampleThreads) {
            Vector3 nrm, a1, a2; FaceAxes(f, nrm, a1, a2);
            Domain fd;
            fd.cells = (size_t)FE * FE;
            fd.dir.resize(fd.cells); fd.cellArea.resize(fd.cells);
            for (int j = 0; j < FE; ++j)
                for (int i = 0; i < FE; ++i) {
                    const float u = -span + (i + 0.5f) * duf, v = -span + (j + 0.5f) * duf;
                    fd.dir[(size_t)j * FE + i] = Vector3Normalize(Vector3Add(nrm, Vector3Add(Vector3Scale(a1, u), Vector3Scale(a2, v))));
                    fd.cellArea[(size_t)j * FE + i] = sideF * sideF / det::Powf(1.0f + u * u + v * v, 1.5f);
                }
            auto ft = std::chrono::steady_clock::now();
            auto flap = [&](int k) { const auto t = std::chrono::steady_clock::now(); faceT[f][k] += std::chrono::duration<double>(t - ft).count(); ft = t; };
            std::vector<float> fh0(fd.cells), filled, windAcc; // windAcc: the wind's net change on the dump face (#370)
            {
                std::vector<std::thread> pool;
                for (int t = 0; t < sampleThreads; ++t)
                    pool.emplace_back([&, t] { for (size_t c = t; c < fd.cells; c += sampleThreads) fh0[c] = height(fd.dir[c], fineMetres); });
                for (auto& th : pool) th.join();
            }
            flap(0);
            StageHash("sampled", f, fd, fh0);
            if (f == p.bFace || p.bFace == 6) { // (6: every face)
                // #1988 (option B): no 50 m simulation. The fine grid is the coarse result resampled (Catmull-Rom, so C1
                // across the 200 m cells; land and sea from this face's own input as on the other faces); the chunks add
                // the detail (TerrainBDetail) and the final drainage routes rivers and lakes over it. No ponds: those came
                // from the refinement's flood.
                for (size_t c = 0; c < fd.cells; ++c) fine[(size_t)f * FE * FE + c] = Q(fh0[c] <= 0.0f ? fh0[c] : std::max(0.5f, coarseAt(fd.dir[c])));
                flap(3);
                return;
            }
            SetRock(fd, fh0, maxH0, R, seed, p, &strata, sampleThreads);
            flap(1);
            fd.outlet.resize(fd.cells); fd.h.resize(fd.cells);
            for (int j = 0; j < FE; ++j)
                for (int i = 0; i < FE; ++i) {
                    const size_t c = (size_t)j * FE + i;
                    const bool rim = i == 0 || j == 0 || i == FE - 1 || j == FE - 1; // the margin's edge: held at the coarse result
                    fd.outlet[c] = fh0[c] <= 0.0f || rim;
                    fd.h[c] = fh0[c] <= 0.0f ? fh0[c] : coarseUnscaledAt(fd.dir[c]);
                }
            StageHash("rock", f, fd, fh0);
            // #1914: a cell off the rim (every rim cell is an outlet) has all 8 neighbours inside the face: an offset, not
            // the two integer divisions per lookup (8 lookups a cell in the flood, the talus and the receivers).
            const int nbOff[8] = { 1, -1, FE, -FE, 1 + FE, 1 - FE, -1 + FE, -1 - FE };
            const uint8_t* rimOrSea = fd.outlet.data();
            Simulate(fd, [FE, nbOff, rimOrSea](size_t c, int k) {
                if (!rimOrSea[c]) return (int)c + nbOff[k];
                const int i = (int)(c % FE) + di[k], j = (int)(c / FE) + dj[k];
                return (i < 0 || j < 0 || i >= FE || j >= FE) ? -1 : j * FE + i;
            }, p.refineSteps, p, R, seed, kScale, &filled, DumpOn() && f == dumpFace ? &windAcc : nullptr, &faceProf[f], sampleThreads, true); // #605: the face's share of the threads; fine (#633)
            flap(2);
            StageHash("simulated", f, fd, fh0);
            {   // Hold the fine grid to the coarse one at large scales (#360): the refinement's own uplift and erosion drift
                // it by tens of metres (70 m in seed 42's ranges), so the coarse LOD, and the rivers and lakes built on it,
                // disagreed with the near ground (a lake 130 m under it). Fine = coarse + the high-pass part of
                // (fine - coarse): the drift is box-blurred over ~6 fine cells and taken out.
                std::vector<float> drift(fd.cells, 0.0f), tmp(fd.cells, 0.0f);
                for (size_t c = 0; c < fd.cells; ++c) drift[c] = fh0[c] > 0.0f ? fd.h[c] - coarseUnscaledAt(fd.dir[c]) : 0.0f;
                const int rad = 3 * p.refine / 2;
                for (int pass = 0; pass < 2; ++pass) { // separable box blur: rows, then columns
                    const std::vector<float>& src = pass == 0 ? drift : tmp;
                    std::vector<float>& dst = pass == 0 ? tmp : drift;
                    std::vector<float> out(fd.cells);
                    for (int j = 0; j < FE; ++j)
                        for (int i = 0; i < FE; ++i) {
                            float s = 0.0f; int cnt = 0;
                            for (int k = -rad; k <= rad; ++k) {
                                const int ii = pass == 0 ? i + k : i, jj = pass == 0 ? j : j + k;
                                if (ii < 0 || jj < 0 || ii >= FE || jj >= FE) continue;
                                s += src[(size_t)jj * FE + ii]; ++cnt;
                            }
                            out[(size_t)j * FE + i] = s / cnt;
                        }
                    dst = std::move(out);
                }
                for (size_t c = 0; c < fd.cells; ++c)
                    if (fh0[c] > 0.0f && !fd.outlet[c]) { fd.h[c] -= drift[c]; filled[c] -= drift[c]; }
            }
            for (size_t c = 0; c < fd.cells; ++c)
                fine[(size_t)f * FE * FE + c] = Q(fh0[c] <= 0.0f ? fh0[c] : std::max(0.5f, fd.h[c] * scale));
            // Ponds (#360): the closed depressions the refinement left in this face's own cells (not its margin, which
            // is another face's): components of cells the flood filled by more than 0.4 m, at most 12 cells, 0.8 m+ deep.
            {
                const int lo = fm, hi = fm + nf;
                auto wet = [&](size_t q) { return !fd.outlet[q] && fh0[q] > 0.0f && (filled[q] - fd.h[q]) * scale > 0.4f; };
                std::vector<uint8_t> seenP(fd.cells, 0);
                std::vector<size_t> stack, members;
                for (int j = lo; j < hi; ++j)
                    for (int i = lo; i < hi; ++i) {
                        const size_t c0 = (size_t)j * FE + i;
                        if (seenP[c0] || !wet(c0)) continue;
                        members.clear(); stack.assign(1, c0); seenP[c0] = 1;
                        bool edge = false;
                        while (!stack.empty()) {
                            const size_t q = stack.back(); stack.pop_back();
                            members.push_back(q);
                            const int qi = (int)(q % FE), qj = (int)(q / FE);
                            for (int k = 0; k < 8; ++k) {
                                const int oi = qi + di[k], oj = qj + dj[k];
                                if (oi < 0 || oj < 0 || oi >= FE || oj >= FE) continue;
                                const size_t o = (size_t)oj * FE + oi;
                                if (seenP[o] || !wet(o)) continue;
                                if (oi < lo || oj < lo || oi >= hi || oj >= hi) { edge = true; continue; }
                                seenP[o] = 1; stack.push_back(o);
                            }
                        }
                        if (edge || members.size() > 12) continue;
                        float level = -1e9f, low = 1e9f; Vector3 sum{ 0, 0, 0 };
                        for (size_t q : members) { level = std::max(level, filled[q]); low = std::min(low, fd.h[q]); sum = Vector3Add(sum, fd.dir[q]); }
                        level *= scale; low *= scale;
                        if (level - low < 0.8f) continue;
                        const float r = std::clamp(sqrtf((float)members.size() * fineMetres * fineMetres / PI) + 6.0f, 12.0f, 60.0f);
                        facePonds[f].push_back({ Vector3Normalize(sum), r, level, level - low });
                    }
            }
            if (DumpOn() && f == dumpFace) {
                std::vector<float> out(fd.cells);
                for (size_t c = 0; c < fd.cells; ++c) out[c] = fine[(size_t)f * FE * FE + c] * 0.1f;
                DumpFace("erosion_fine.png", out.data(), FE, fineMetres);
                // The wind's own work on this face (#370), apart from the drainage changes it sets off: erosion_wind.png,
                // red = deflated, blue = deposited (full colour at 10 m), over the grey hillshade of the result.
                if (!windAcc.empty()) {
                    Image img = GenImageColor(FE, FE, BLACK);
                    double lost = 0.0, laid = 0.0; float maxLost = 0.0f, maxLaid = 0.0f;
                    auto H = [&](int i, int j) { i = std::clamp(i, 0, FE - 1); j = std::clamp(j, 0, FE - 1); return out[(size_t)j * FE + i]; };
                    for (int j = 0; j < FE; ++j)
                        for (int i = 0; i < FE; ++i) {
                            const float w = windAcc[(size_t)j * FE + i];
                            if (w < 0.0f) { lost -= w; maxLost = std::max(maxLost, -w); } else { laid += w; maxLaid = std::max(maxLaid, w); }
                            const float gx = (H(i + 1, j) - H(i - 1, j)) / (2 * fineMetres), gy = (H(i, j + 1) - H(i, j - 1)) / (2 * fineMetres);
                            const float g = 0.25f + 0.6f * std::clamp(0.35f + 0.75f * Vector3DotProduct(Vector3Normalize({ -gx, 1.0f, -gy }), Vector3Normalize({ -0.6f, 0.7f, -0.4f })), 0.0f, 1.0f);
                            const float t = std::clamp(fabsf(w) / 10.0f, 0.0f, 1.0f), a = fabsf(w) < 0.2f ? 0.0f : 0.25f + 0.75f * t;
                            const Vector3 tint = w < 0.0f ? Vector3{ 1.0f, 0.2f, 0.1f } : Vector3{ 0.2f, 0.5f, 1.0f };
                            const float sea = out[(size_t)j * FE + i] <= 0.0f ? 0.6f : 1.0f;
                            ImageDrawPixel(&img, i, j, { (unsigned char)(255 * sea * (g * (1 - a) + tint.x * a)), (unsigned char)(255 * sea * (g * (1 - a) + tint.y * a)), (unsigned char)(255 * (g * (1 - a) + tint.z * a)), 255 });
                        }
                    ExportImage(img, "erosion_wind.png");
                    UnloadImage(img);
                    LOG_INFO("Erosion", "wind on the dump face: %.0f m3/m2-cells deflated (deepest %.1f m), %.0f laid down (thickest %.1f m)\n", lost, maxLost, laid, maxLaid);
                }
                // A/B evidence (#358): RAYLIBGAME_EROSION_RAW=path keeps this face's heights; a later run with
                // RAYLIBGAME_EROSION_COMPARE=path draws that run against this one (before | after | difference).
                if (const char* rp = getenv("RAYLIBGAME_EROSION_RAW")) {
                    if (FILE* fo = fopen(rp, "wb")) { fwrite(&FE, sizeof FE, 1, fo); fwrite(out.data(), sizeof(float), out.size(), fo); fclose(fo); }
                }
                if (const char* cp = getenv("RAYLIBGAME_EROSION_COMPARE")) DumpCompare(cp, out.data(), FE, fineMetres, fd.dir.data());
            }
            flap(3);
        };
        const int parallelFaces = kParallelFaces(T);
        std::atomic<int> nextFace{ 0 }, facesDone{ 0 };
        std::vector<std::thread> pool;
        for (int w = 0; w < parallelFaces; ++w)
            pool.emplace_back([&] {
                for (int f; !PlanetErosion_Aborted() && (f = nextFace.fetch_add(1)) < 6;) {
                    refineFace(f, std::max(1, T / parallelFaces));
                    gBakeProgress.store(0.3f + 0.7f * (float)(facesDone.fetch_add(1) + 1) / 6.0f, std::memory_order_relaxed);
                }
            });
        for (auto& th : pool) th.join();
    }
    if (PlanetErosion_Aborted()) { n = 0; fine.clear(); nf = fm = fe = 0; return; } // #2279
    pondList.clear();
    for (const auto& fp2 : facePonds) pondList.insert(pondList.end(), fp2.begin(), fp2.end()); // face order: deterministic
    refineSeconds = std::chrono::duration<float>(std::chrono::steady_clock::now() - t1r).count();
    flow.clear(); filled.clear(); routeSeconds = 0.0f; floorProfile.clear();
    if (StageHashOn()) LOG_INFO("Erosion", "stage hash grids: coarse %016llx fine %016llx, %d ponds\n", (unsigned long long)HashBits(coarse), (unsigned long long)HashBits(fine), (int)pondList.size());
    if (fe > 0 && !BakeRiversOld()) routeFinal(T); // #547: drainage and channels on the final terrain
    if (hasFlow()) { // #2527: the cliff band reads the routed terrain (heights unchanged); RAYLIBGAME_CLIFF_FIELD=0 skips it (its own cache, the key above)
        if (const char* e = getenv("RAYLIBGAME_CLIFF_FIELD"); !e || e[0] != '0') computeCliffBands(strata, T);
    }
    if (StageHashOn()) LOG_INFO("Erosion", "stage hash routed: flow %016llx, %d filled\n", (unsigned long long)HashBits(flow), (int)filled.size());
    computeWet(); // #1989
    retreat.clear(); retreatSeconds = 0.0f;
    if (hasFlow() && CliffRetreatOn()) computeRetreat(strata, T); // #2530 (reads wet and the ponds: after computeWet)
    indexRetreat();
    if (pondKeep) { // #2526: the biome pond share is applied here, before the hash: saved ponds and hash agree (#2300)
        std::vector<Pond> kept;
        for (const Pond& q : pondList) if (pondKeep(q)) kept.push_back(q);
        pondList.swap(kept);
    }
    computeHash();
    buildSeconds = std::chrono::duration<float>(std::chrono::steady_clock::now() - t0).count();
    {   // #605: where the time went (wall seconds; the faces' parts are summed over the faces = thread seconds)
        SimProfile fs; double ft4[4] = {};
        for (int f = 0; f < 6; ++f) { fs.add(faceProf[f]); for (int k = 0; k < 4; ++k) ft4[k] += faceT[f][k]; }
        std::string s;
        snprintf(pbuf, sizeof pbuf, "coarse %.1f s (grid %.2f, input sampling %.2f on %d threads, rock %.2f, simulate %.2f [", coarseSeconds, tGrid, tSample, T, tRock, tSim); s += pbuf;
        for (int k = 0; k < 6; ++k) { snprintf(pbuf, sizeof pbuf, "%s%s %.2f", k ? ", " : "", kSimParts[k], coarseProf.s[k]); s += pbuf; }
        snprintf(pbuf, sizeof pbuf, "]); faces %.1f s wall, %d at a time; summed over faces: sampling %.2f, rock %.2f, simulate %.2f [", refineSeconds, kParallelFaces(T), ft4[0], ft4[1], ft4[2]); s += pbuf;
        for (int k = 0; k < 6; ++k) { snprintf(pbuf, sizeof pbuf, "%s%s %.2f", k ? ", " : "", kSimParts[k], fs.s[k]); s += pbuf; }
        snprintf(pbuf, sizeof pbuf, "], drift+ponds %.2f; final drainage %.1f s; total %.1f s", ft4[3], routeSeconds, buildSeconds); s += pbuf;
        if (!retreat.empty()) { snprintf(pbuf, sizeof pbuf, "; cliff retreat (#2530) %.3f s, %zu cells", retreatSeconds, retreat.size()); s += pbuf; }
        if (!floorProfile.empty()) s += "; river floor (#2516, inside the final drainage): " + floorProfile;
        double freeMB1 = 0.0; unsigned long long faults1 = 0; Profiler_MemoryHealth(freeMB1, faults1);
        snprintf(pbuf, sizeof pbuf, "; machine (#1914): bake thread CPU %.1f s of %.1f s in the coarse simulate, free RAM %.0f -> %.0f MB, %llu page faults", cpuSim, tSim, freeMB0, freeMB1, faults1 - faults0); s += pbuf;
        profile = s;
    }
}

bool BakeRiversOld() { static const bool old = getenv("RAYLIBGAME_RIVERS_OLD") && getenv("RAYLIBGAME_RIVERS_OLD")[0] == '1'; return old; }

int PlanetErosion::flowCellOf(Vector3 dv) const {
    const int f = FaceOf(dv);
    Vector3 nrm, t1, t2; FaceAxes(f, nrm, t1, t2);
    const float s = Vector3DotProduct(dv, nrm), duf = 2.0f / nf;
    const int i = std::clamp((int)floorf((Vector3DotProduct(dv, t1) / s + 1.0f) / duf), 0, nf - 1);
    const int j = std::clamp((int)floorf((Vector3DotProduct(dv, t2) / s + 1.0f) / duf), 0, nf - 1);
    return (f * nf + j) * nf + i;
}

Vector3 PlanetErosion::flowDir(int g) const {
    const int f = g / (nf * nf), r = g % (nf * nf), j = r / nf, i = r % nf;
    Vector3 nrm, t1, t2; FaceAxes(f, nrm, t1, t2);
    const float duf = 2.0f / nf, u = -1.0f + (i + 0.5f) * duf, v = -1.0f + (j + 0.5f) * duf;
    return Vector3Normalize(Vector3Add(nrm, Vector3Add(Vector3Scale(t1, u), Vector3Scale(t2, v))));
}

void PlanetErosion::flowNeighbours(int g, int out[8]) const {
    static const int di[8] = { 1, -1, 0, 0, 1, 1, -1, -1 }, dj[8] = { 0, 0, 1, -1, 1, -1, 1, -1 };
    const int f = g / (nf * nf), r = g % (nf * nf), j = r / nf, i = r % nf;
    for (int k = 0; k < 8; ++k) {
        const int ii = i + di[k], jj = j + dj[k];
        if (ii >= 0 && jj >= 0 && ii < nf && jj < nf) { out[k] = (f * nf + jj) * nf + ii; continue; }
        Vector3 nrm, t1, t2; FaceAxes(f, nrm, t1, t2);
        const float duf = 2.0f / nf, u = -1.0f + (ii + 0.5f) * duf, v = -1.0f + (jj + 0.5f) * duf;
        const int o = flowCellOf(Vector3Normalize(Vector3Add(nrm, Vector3Add(Vector3Scale(t1, u), Vector3Scale(t2, v)))));
        out[k] = o == g ? -1 : o;
    }
}

float PlanetErosion::flowHeight(int g) const {
    const int f = g / (nf * nf), r = g % (nf * nf), j = r / nf, i = r % nf;
    return fine[((size_t)f * fe + j + fm) * fe + i + fm] * 0.1f;
}

int PlanetErosion::flowReceiver(int g) const {
    const int k = flow[g] & 15;
    if (k >= 8) return -1;
    int nb[8];
    flowNeighbours(g, nb);
    return nb[k];
}

float PlanetErosion::flowArea(int g) const {
    const int cls = flow[g] >> 4;
    return cls == 0 ? 0.0f : kFlowArea0 * ldexpf(1.41421356f, cls - 1);
}

float PlanetErosion::drainOf(int g) const { const float a = flowArea(g); return a > 0.0f ? 0.30103f * det::Log2f(a) : 4.7f; }

float PlanetErosion::drainageAt(Vector3 dv) const {
    // Bilinear over the 4 nearest flow cells of dir's face, in log10 area, so masks built on it are continuous (the
    // nearest cell's class jumps at every 50 m border: visible steps in the B detail, #1988). Off the network: 4.7, just
    // under its 1e5 m^2 start (a 0 there made a 0 -> 5 step across one cell beside every channel).
    if (flow.empty()) return 0.0f;
    return flowBilinear(dv, &PlanetErosion::drainOf);
}

float PlanetErosion::flowBilinear(Vector3 dv, float (PlanetErosion::*cell)(int) const) const {
    const int f = FaceOf(dv);
    Vector3 nrm, t1, t2; FaceAxes(f, nrm, t1, t2);
    const float s = Vector3DotProduct(dv, nrm), duf = 2.0f / nf;
    const float x = std::clamp((Vector3DotProduct(dv, t1) / s + 1.0f) / duf - 0.5f, 0.0f, nf - 1.0f);
    const float y = std::clamp((Vector3DotProduct(dv, t2) / s + 1.0f) / duf - 0.5f, 0.0f, nf - 1.0f);
    const int i0 = std::min((int)x, nf - 2), j0 = std::min((int)y, nf - 2);
    float fx = x - i0, fy = y - j0;
    fx = fx * fx * (3 - 2 * fx); fy = fy * fy * (3 - 2 * fy); // C1: linear weights leave kinks a hillshade shows
    auto L = [&](int i, int j) { return (this->*cell)((f * nf + j) * nf + i); };
    return (1 - fy) * ((1 - fx) * L(i0, j0) + fx * L(i0 + 1, j0)) + fy * ((1 - fx) * L(i0, j0 + 1) + fx * L(i0 + 1, j0 + 1));
}

void PlanetErosion::computeWet() {
    // #1989: a breadth-first spread from every filled cell (lakes, ponds) over the flow cells' 8 neighbours, 3 rings out
    // (150 m): 255, 170, 85, then 0. Integer, in cell order: deterministic, and the same after a cache load.
    wet.clear();
    if (flow.empty()) return;
    wet.assign(flow.size(), 0);
    std::vector<int> ring, next;
    for (const auto& fc : filled) if (fc.first >= 0 && fc.first < (int)wet.size()) { wet[fc.first] = 255; ring.push_back(fc.first); }
    int nb[8];
    for (int step = 1; step <= 3 && !ring.empty(); ++step) {
        const uint8_t v = (uint8_t)(255 - 85 * step);
        next.clear();
        for (int g : ring) {
            flowNeighbours(g, nb);
            for (int o : nb) if (o >= 0 && wet[o] < v) { wet[o] = v; next.push_back(o); }
        }
        ring.swap(next);
    }
}

PlanetErosion::BakeFields PlanetErosion::fieldsAt(Vector3 dv) const {
    BakeFields b;
    if (n <= 0) return b;
    if (!flow.empty()) { b.drainage = flowBilinear(dv, &PlanetErosion::drainOf); b.wetness = flowBilinear(dv, &PlanetErosion::wetOf); }
    const Slope s = slopeAt(dv, 1e6f); // a footprint past the fine grid: the coarse surface
    b.slope = det::Atanf(Vector3Length(s.grad)) * RAD2DEG;
    if (!cut.empty()) {
        const int f = FaceOf(dv);
        Vector3 nrm, t1, t2; FaceAxes(f, nrm, t1, t2);
        const float sd = Vector3DotProduct(dv, nrm);
        b.erosion = FaceBilinear(cut, f, n, Vector3DotProduct(dv, t1) / sd, Vector3DotProduct(dv, t2) / sd, 1.0f);
    }
    return b;
}

float PlanetErosion::IncisionDepth(float area) {
    // Light: 0.5 m where a stream starts (0.1 km^2), ~2 m at 10 km^2, at most 4 m.
    return area < kFlowArea0 ? 0.0f : std::min(4.0f, 0.5f * det::Powf(area / kFlowArea0, 0.3f));
}

void PlanetErosion::routeFinal(int threads) {
    const auto t0 = std::chrono::steady_clock::now();
    const int G = 6 * nf * nf;
    std::vector<float> h(G), hf(G), area(G);
    std::vector<int> recv(G, -1), order;
    order.reserve(G);
    for (int g = 0; g < G; ++g) h[g] = flowHeight(g);
    // Neighbour tables would be 680 MB at this size: computed per use (across a face edge by direction).
    auto nbs = [&](int g, int out[8]) { flowNeighbours(g, out); };
    std::vector<uint8_t> seen(G, 0), outlet(G, 0);
    for (int g = 0; g < G; ++g) {
        // The sea, and the polar ice shelves (frozen sea a couple of metres up), as the rivers' network has it.
        const Vector3 d = flowDir(g);
        if (h[g] <= 0.0f || (fabsf(d.y) > 0.86f && h[g] < 3.0f)) outlet[g] = 1;
    }
    const float duf = 2.0f / nf, side = R * duf;
    std::vector<int8_t> dirK(G, 15);
    // One routing: priority flood over 8 neighbours (the bake's own connectivity: its valleys run diagonally too), steepest
    // descent on the filled surface - with preferD4, the steepest of the 4 side neighbours when one is lower, else of all
    // 8 - and the drainage area, downstream in reverse flood order.
    // #1988: option B's faces, and how deep a breach may cut (m; GUESS 8, RAYLIBGAME_B_BREACH=0: fill as on A)
    auto isB = [&](int g) { return bFace == 6 || (bFace >= 0 && g / (nf * nf) == bFace); };
    static const float kBreach = getenv("RAYLIBGAME_B_BREACH") ? (float)atof(getenv("RAYLIBGAME_B_BREACH")) : 8.0f;
    std::vector<float> breachCut(bFace >= 0 ? G : 0, 0.0f);
    std::vector<uint8_t> keepPond; // #2039: B's pond cells, never breached (filled; empty: none)
    auto route = [&](bool preferD4, bool breach) {
        RadixHeap heap;
        std::fill(seen.begin(), seen.end(), 0);
        std::fill(recv.begin(), recv.end(), -1);
        order.clear();
        for (int g = 0; g < G; ++g) if (outlet[g]) { hf[g] = h[g]; seen[g] = 1; heap.push(RadixHeap::Key(h[g], g)); }
        int nb[8];
        while (!heap.empty()) {
            const int c = (int)(uint32_t)heap.pop();
            order.push_back(c);
            nbs(c, nb);
            for (int k = 0; k < 8; ++k) {
                const int o = nb[k];
                if (o < 0 || seen[o]) continue;
                seen[o] = 1;
                // #1988: on option B's faces a shallow closed basin is breached rather than filled (Barnes' carving
                // priority flood): the path back toward the outlet is lowered just under this cell, when no cell on it
                // must drop more than kBreach. The smooth 100-200 m surface leaves hollows the 50 m simulation would have
                // worn an outlet through on A; filled, they stood as still ponds where A had a stream. Deeper basins
                // stay lakes.
                if (breach && h[o] < hf[c] - 0.05f && isB(o) && (keepPond.empty() || !keepPond[o])) { // (a hollow, not the jitter across a flat; not a pond, #2039)
                    float need = 0.0f, t = h[o];
                    int p = c, steps = 0;
                    // need counts the cut earlier breaches already made (#2069): measured on the lowered heights alone,
                    // a smooth basin passed step by step and its rim was cut to the basin's full depth.
                    for (; p >= 0 && !outlet[p] && h[p] > (t -= 1e-3f) && steps < 400; p = recv[p], ++steps) need = std::max(need, breachCut[p] + h[p] - t);
                    if (need <= kBreach && steps < 400) {
                        t = h[o];
                        for (p = c; p >= 0 && !outlet[p] && h[p] > (t -= 1e-3f); p = recv[p]) { breachCut[p] += h[p] - t; h[p] = hf[p] = t; }
                        LOG_DEBUG("ErosionBreach", "#4589 breach: cell %d cut %d cells (%.0f m) to the outlet under the %.0f m cap\n", o, steps, steps * side, kBreach); // (#4589) the length the measuring loop above traced: the cut loop re-traces the same path
                        hf[o] = h[o]; recv[o] = c;
                        heap.push(RadixHeap::Key(hf[o], o));
                        continue;
                    }
                }
                hf[o] = std::max(h[o], hf[c] + 1e-3f * (1.0f + 4.0f * Hash3(o, 0, 13, seed))); // jittered across flats
                recv[o] = c;
                heap.push(RadixHeap::Key(hf[o], o));
            }
        }
        std::vector<std::thread> pool;
        const int T = std::max(1, threads);
        for (int t = 0; t < T; ++t)
            pool.emplace_back([&, t] {
                int nb2[8];
                for (int c = t; c < G; c += T) {
                    dirK[c] = 15;
                    if (outlet[c] || recv[c] < 0) continue;
                    nbs(c, nb2);
                    const Vector3 dc = flowDir(c);
                    float best = 0.0f; int bestK = -1;
                    for (int pass = preferD4 ? 0 : 1; pass < 2 && bestK < 0; ++pass)
                        for (int k = pass == 0 ? 0 : 0; k < (pass == 0 ? 4 : 8); ++k) {
                            const int o = nb2[k];
                            if (o < 0 || hf[o] >= hf[c]) continue;
                            const float s = (hf[c] - hf[o]) / Vector3Distance(dc, flowDir(o));
                            if (s > best) { best = s; bestK = k; }
                        }
                    if (bestK < 0) for (int k = 0; k < 8; ++k) if (nb2[k] == recv[c]) { bestK = k; break; }
                    dirK[c] = (int8_t)bestK;
                    recv[c] = nb2[bestK];
                }
            });
        for (auto& th : pool) th.join();
        for (int g = 0; g < G; ++g) {
            const int r = g % (nf * nf), j = r / nf, i = r % nf;
            const float u = -1.0f + (i + 0.5f) * duf, v = -1.0f + (j + 0.5f) * duf;
            area[g] = side * side / det::Powf(1.0f + u * u + v * v, 1.5f);
        }
        for (size_t k = order.size(); k-- > 0;) { const int c = order[k]; if (!outlet[c] && recv[c] >= 0) area[recv[c]] += area[c]; }
    };
    if (bFace >= 0 && kBreach > 0.0f) {
        // #2039: option B's ponds. B has no 50 m simulation, whose flood left the hollows A's ponds come from (#360), and
        // the breach drains shallow basins. A first routing without breaching finds the closed basins: a small one (A's
        // pond rule: <= 12 cells, 0.8 m+ deep) that no stream runs through (its catchment under kFlowArea0) becomes a pond
        // and is filled, not breached. Basins a stream crosses are still breached (#1988 pose 2); shallower pits drain
        // or stay dry, as fluid/flow and fluid/slope-drain need (Water, 2026-11-27).
        route(false, false);
        keepPond.assign(G, 0);
        std::vector<uint8_t> done(G, 0);
        std::vector<int> stack, members;
        auto pit = [&](int g) { return !outlet[g] && isB(g) && hf[g] - h[g] > 0.05f; };
        int nb[8];
        const size_t before = pondList.size();
        for (int g0 = 0; g0 < G; ++g0) { // cell order: deterministic
            if (done[g0] || !pit(g0)) continue;
            members.clear(); stack.assign(1, g0); done[g0] = 1;
            while (!stack.empty()) {
                const int q = stack.back(); stack.pop_back();
                members.push_back(q);
                nbs(q, nb);
                for (int k = 0; k < 8; ++k) if (const int o = nb[k]; o >= 0 && !done[o] && pit(o)) { done[o] = 1; stack.push_back(o); }
            }
            if (members.size() > 12) continue;
            float level = -1e9f, low = 1e9f, inflow = 0.0f; Vector3 sum{ 0, 0, 0 };
            for (int q : members) { level = std::max(level, hf[q]); low = std::min(low, h[q]); inflow = std::max(inflow, area[q]); sum = Vector3Add(sum, flowDir(q)); }
            if (level - low < 0.8f || inflow >= kFlowArea0) continue;
            for (int q : members) keepPond[q] = 1;
            const float r = std::clamp(sqrtf((float)members.size() * side * side / PI) + 6.0f, 12.0f, 60.0f);
            pondList.push_back({ Vector3Normalize(sum), r, level, level - low });
        }
        LOG_INFO("Erosion", "option B ponds (#2039): %d from the routing's closed basins\n", (int)(pondList.size() - before));
    }
    route(false, bFace >= 0 && kBreach > 0.0f);
    // Diagonal channel links (#547): the line between two diagonal cells crosses the corner of the two cells beside them,
    // where the bilinear ground stands at the four cells' mean - up to half a V valley's side over the channel, which the
    // river then cut as a slot. The lower of those two side cells is worn down to the link's middle height, so the
    // channel steps through it on 4-neighbour links (the second routing prefers those) and the bilinear ground follows.
    std::vector<float> h0 = h;
    {
        static const int kSideA[8] = { -1, -1, -1, -1, 0, 0, 1, 1 }, kSideB[8] = { -1, -1, -1, -1, 2, 3, 2, 3 }; // NE: E, N; SE: E, S; NW: W, N; SW: W, S
        int nb[8];
        for (int c : order) {
            const int k = dirK[c];
            if (k < 4 || k > 7 || area[c] < kFlowArea0 || hf[c] - h[c] > 0.05f) continue;
            nbs(c, nb);
            const int r = nb[k], a = nb[kSideA[k]], b = nb[kSideB[k]];
            if (r < 0 || a < 0 || b < 0) continue;
            const int s = h[a] <= h[b] ? a : b;
            if (outlet[s]) continue;
            h[s] = std::min(h[s], 0.5f * (h[c] + h[r]));
        }
    }
    route(true, false);
    // #3850: the B faces' filled levels flood the stored surface h0 (the corner wear is not stored on B), same outlets and jitter.
    std::vector<float> hfStored(G, 0.0f);
    auto floodStored = [&](const std::vector<float>& ground, const std::vector<uint8_t>* pin = nullptr, const std::vector<float>* at = nullptr) {
        RadixHeap heap;
        std::fill(seen.begin(), seen.end(), 0);
        for (int g = 0; g < G; ++g)
            if (outlet[g]) { hfStored[g] = ground[g]; seen[g] = 1; heap.push(RadixHeap::Key(ground[g], g)); }
            else if (pin && (*pin)[g]) { hfStored[g] = (*at)[g]; seen[g] = 1; heap.push(RadixHeap::Key((*at)[g], g)); } // #2516: held water
        int nb[8];
        while (!heap.empty()) {
            const int c = (int)(uint32_t)heap.pop();
            nbs(c, nb);
            for (int k = 0; k < 8; ++k) {
                const int o = nb[k];
                if (o < 0 || seen[o]) continue;
                seen[o] = 1;
                hfStored[o] = std::max(ground[o], hfStored[c] + 1e-3f * (1.0f + 4.0f * Hash3(o, 0, 13, seed)));
                heap.push(RadixHeap::Key(hfStored[o], o));
            }
        }
    };
    // #2516 step 2 (RAYLIBGAME_RIVER_FLOOR=1, off by default): the solved valley floor of every river written into the
    // stored ground of the finished routing. The receivers and drainage stay as they are, so every river keeps its course;
    // only the filled levels are flooded again. move: per flow cell, m, into the stored grids at the end.
    const bool floorOn = RiverFloorOn() && !PlanetErosion_Aborted();
    std::vector<float> move;
    if (floorOn) {
        std::vector<float> old(G), floor, oldLevel, level;
        for (int g = 0; g < G; ++g) old[g] = isB(g) ? h0[g] : h[g]; // the stored surface
        std::vector<float> ground = old;
        std::vector<uint8_t> held;
        auto flood = [&](const std::vector<float>& over, const std::vector<uint8_t>* pin, const std::vector<float>* at, std::vector<float>& out) {
            floodStored(over, pin, at);
            out = hfStored;
        };
        const riverfloor::Stats st = riverfloor::Apply(ground, area, recv, outlet, keepPond, nbs, [&](int g) { return flowDir(g); }, R, flood, floor, held, oldLevel, level);
        hfStored = level;
        move.resize(G);
        float maxDown = 0.0f, maxUp = 0.0f;
        for (int g = 0; g < G; ++g) {
            move[g] = ground[g] - old[g];
            maxDown = std::max(maxDown, -move[g]); maxUp = std::max(maxUp, move[g]);
            h0[g] += move[g]; h[g] += move[g]; // both: the corner wear between them stays
        }
        // Lakes as the network levels them (the highest filled cell of each joined basin), before and after.
        long lakes = 0, lakesMoved = 0;
        {
            std::vector<uint8_t> seenOld(G, 0), seenNew(G, 0);
            std::vector<int> a, b;
            int nb[8];
            auto wasFilled = [&](int g) { return !outlet[g] && oldLevel[g] - old[g] > 0.05f; };
            auto isFilled = [&](int g) { return !outlet[g] && hfStored[g] - ground[g] > 0.05f; };
            auto walk = [&](std::vector<int>& cells, std::vector<uint8_t>& mark, const auto& in) {
                for (size_t i = 0; i < cells.size(); ++i) {
                    nbs(cells[i], nb);
                    for (int o : nb) if (o >= 0 && !mark[o] && in(o)) { mark[o] = 1; cells.push_back(o); }
                }
            };
            for (int g0 = 0; g0 < G; ++g0) {
                if (seenOld[g0] || !wasFilled(g0)) continue;
                a.assign(1, g0); seenOld[g0] = 1;
                walk(a, seenOld, wasFilled);
                float was = -1e30f, low = 1e30f, now = -1e30f;
                for (int c : a) { was = std::max(was, oldLevel[c]); low = std::min(low, old[c]); }
                if (was - low <= riverfloor::kLakeDepth || was <= 1.0f) continue;
                ++lakes;
                b.clear();
                for (int c : a) if (isFilled(c) && !seenNew[c]) { seenNew[c] = 1; b.push_back(c); }
                walk(b, seenNew, isFilled);
                for (int c : b) now = std::max(now, hfStored[c]);
                lakesMoved += std::fabs(now - was) > 0.5f;
            }
        }
        // The courses: links whose bed rises downstream, and river cells standing over a neighbour off their course (water
        // that would stand as a wall), before and after.
        long links = 0, riseOld = 0, riseNew = 0, perchOld = 0, perchNew = 0, off5 = 0;
        {
            int nb[8];
            for (int g = 0; g < G; ++g) {
                if (std::isnan(floor[g]) || held[g]) continue;
                off5 += std::fabs(ground[g] - floor[g]) > 5.0f;
                const int r = recv[g];
                if (r >= 0 && !outlet[r]) { ++links; riseOld += old[r] - old[g] > 0.5f; riseNew += ground[r] - ground[g] > 0.5f; }
                nbs(g, nb);
                bool wallOld = false, wallNew = false;
                for (int o : nb) {
                    if (o < 0 || o == r || recv[o] == g || held[o]) continue;
                    wallOld = wallOld || old[g] - old[o] > 2.0f;
                    wallNew = wallNew || ground[g] - ground[o] > 2.0f;
                }
                perchOld += wallOld; perchNew += wallNew;
            }
        }
        // A pond whose ground moved is gone with it (held ponds do not move).
        const size_t ponds = pondList.size();
        std::vector<Pond> still;
        for (const Pond& q : pondList) if (std::fabs(move[flowCellOf(q.dir)]) <= 0.5f) still.push_back(q);
        pondList.swap(still);
        auto pct = [](long a, long b) { return b ? 100.0 * a / b : 0.0; };
        char buf[1024];
        snprintf(buf, sizeof buf, "floor solve %.2f s, write-back %.2f s, reflood and settling %.2f s; %ld river cells, courses and drainage unchanged; %ld links cut to break loops (the routing's own); %d uphill links in the floor; %ld cells lowered, %ld raised before settling, %ld settled; at most %.1f m down %.1f m up; %.1f%% of river cells over 5 m off the floor; bed rising downstream on %.2f%% -> %.2f%% of links, river cells over 2 m above a neighbour off the course %.1f%% -> %.1f%%; %ld lake and %ld pond cells held; %ld of %ld lakes moved over 0.5 m; %ld rim cells raised above their water; %ld -> %ld water walls beside held water; %zu ponds dropped",
                 st.solveS, st.writeS, st.floodS, st.nodes, st.cut, st.uphill, st.lowered, st.raised, st.settled, maxDown, maxUp, pct(off5, st.nodes),
                 pct(riseOld, links), pct(riseNew, links), pct(perchOld, st.nodes), pct(perchNew, st.nodes), st.lakeCells, st.pondCells, lakesMoved, lakes, st.rimRaised, st.wallsOld, st.wallsNew, ponds - pondList.size());
        floorProfile = buf;
        LOG_INFO("Erosion", "river floor written back (#2516): %s\n", buf);
        printf("river-floor: %s\n", buf); // stdout too: a GPU job's log keeps it (log.txt it does not)
        fflush(stdout);
    } else if (bFace >= 0) floodStored(h0);
    // Classes, the filled cells, and the incision (channel cells off the filled surface, by their drainage).
    flow.assign(G, 0);
    filled.clear();
    std::vector<float> cut(G, 0.0f);
    for (int g = 0; g < G; ++g) {
        int cls = 0;
        if (area[g] >= kFlowArea0) cls = std::min(15, 1 + (int)floorf(det::Log2f(area[g] / kFlowArea0)));
        flow[g] = (uint8_t)((outlet[g] ? 15 : (dirK[g] & 15)) | (cls << 4));
        if (outlet[g]) continue;
        cut[g] = h0[g] - h[g]; // the corners worn above
        // #3850: on the B faces the wear is not stored (cut[g] = breachCut[g]): flood the stored surface h0.
        const float lvl = isB(g) || floorOn ? hfStored[g] : hf[g], ground = isB(g) ? h0[g] : h[g];
        if (lvl - ground > 0.05f) filled.push_back({ g, lvl });
        else if (cls > 0) cut[g] += IncisionDepth(flowArea(g));
        // #1988: no groove on the B face. Its grid is the smooth coarse surface, where 50 m D4/D8 paths run straight, and
        // a cut along them showed as ruled lines and staircases (on A the refined valleys hide the path). Rivers keep
        // their routing and classes; the drainage mask keeps their floors smooth.
        if (isB(g)) cut[g] = breachCut[g]; // (only the breaches, #1988)
    }
    // #2516: the coarse grid (far chunks read it) moves by the mean of its fine cells' moves, the cut field with it.
    if (!move.empty()) {
        const int k = nf / n;
        for (int f = 0; f < 6; ++f)
            for (int j = 0; j < n; ++j)
                for (int i = 0; i < n; ++i) {
                    float sum = 0.0f;
                    for (int b = 0; b < k; ++b)
                        for (int a = 0; a < k; ++a) sum += move[((size_t)f * nf + j * k + b) * nf + i * k + a];
                    const size_t c = ((size_t)f * n + j) * n + i;
                    if (sum == 0.0f || coarse[c] <= 0) continue;
                    const float m = sum / (k * k);
                    coarse[c] = Q(std::max(0.5f, coarse[c] * 0.1f + m));
                    this->cut[c] = Q(this->cut[c] * 0.1f - m); // (the member: cut below is routeFinal's own)
                }
    }
    // Into the stored heights: each face's own cells, and its margin cells from the cell of the face that owns them.
    for (int f = 0; f < 6; ++f) {
        Vector3 nrm, t1, t2; FaceAxes(f, nrm, t1, t2);
        const float span = 1.0f + fm * duf;
        for (int j = 0; j < fe; ++j)
            for (int i = 0; i < fe; ++i) {
                int g;
                if (i >= fm && j >= fm && i < fm + nf && j < fm + nf) g = (f * nf + (j - fm)) * nf + (i - fm);
                else {
                    const float u = -span + (i + 0.5f) * duf, v = -span + (j + 0.5f) * duf;
                    g = flowCellOf(Vector3Normalize(Vector3Add(nrm, Vector3Add(Vector3Scale(t1, u), Vector3Scale(t2, v)))));
                }
                if (!move.empty() && move[g] != 0.0f) { // #2516
                    int16_t& q = fine[((size_t)f * fe + j) * fe + i];
                    if (q > 0) q = Q(std::max(0.5f, q * 0.1f + move[g]));
                }
                if (cut[g] > 0.0f) {
                    int16_t& q = fine[((size_t)f * fe + j) * fe + i];
                    q = Q(std::max(0.5f, q * 0.1f - cut[g]));
                }
            }
    }
    routeSeconds = std::chrono::duration<float>(std::chrono::steady_clock::now() - t0).count();
}

void PlanetErosion::computeCliffBands(const StrataFn& strata, int threads) {
    cliff.clear();
    if (PlanetErosion_Aborted() || nf <= 0) return;
    const int G = 6 * nf * nf;
    cliff.assign((size_t)G, CliffBand{ 0, 0 });
    std::vector<float> h((size_t)G);
    for (int g = 0; g < G; ++g) h[g] = flowHeight(g);
    const int T = std::max(1, threads);
    std::vector<std::thread> pool;
    for (int t = 0; t < T; ++t) pool.emplace_back([&, t] {
        int nb[8]; // per thread: flowNeighbours writes it (a shared array is a data race)
        for (int g = t; g < G; g += T) { // each cell its own reads: thread order cannot change the result (#605)
            if (flowArea(g) > 0.0f) continue; // the channel's floor is not a cliff
            if (std::binary_search(filled.begin(), filled.end(), std::pair<int, float>{ g, 0.0f }, [](const std::pair<int, float>& a, const std::pair<int, float>& b) { return a.first < b.first; })) continue; // std::binary_search calls comp(element, value): keep this order
            const Vector3 dv = flowDir(g);
            float grad = 0.0f;
            flowNeighbours(g, nb);
            for (int k = 0; k < 8; ++k) if (nb[k] >= 0) grad = std::max(grad, (h[g] - h[nb[k]]) / (Vector3Distance(dv, flowDir(nb[k])) * R));
            const float u = std::clamp((grad - 0.6f) / 0.6f, 0.0f, 1.0f); // PlanetField::cliffFace's ramp (voxel.cpp)
            const float steep = u * u * (3.0f - 2.0f * u);
            if (steep <= 0.0f || !strata) continue;
            const float simH = h[g] / (heightScale > 0.0f ? heightScale : 1.0f); // strata are laid in simulation heights
            const StrataColumn col = strata(dv, simH); // std::function has no operator*: call it directly
            const StrataBed bed = Strata_BedAt(col, simH, seed);
            cliff[g].bed = (uint16_t)bed.index;
            if (bed.hard) cliff[g].strength = (uint8_t)lroundf(255.0f * steep * std::clamp(Strata_Hardness(Strata_RockAt(col, simH, seed)), 0.0f, 1.0f));
        }
    });
    for (auto& th : pool) th.join();
}

PlanetErosion::CliffBand PlanetErosion::bandAt(Vector3 dir) const {
    if (cliff.empty() || nf <= 0) return { 0, 0 };
    return cliff[flowCellOf(dir)]; // nearest flow cell
}

float PlanetErosion::coarseAt(Vector3 dv) const {
    const int f = FaceOf(dv);
    Vector3 nrm, t1, t2; FaceAxes(f, nrm, t1, t2);
    const float s = Vector3DotProduct(dv, nrm);
    return FaceSample(coarse, f, n, Vector3DotProduct(dv, t1) / s, Vector3DotProduct(dv, t2) / s, 1.0f);
}

float PlanetErosion::fineAt(Vector3 dv) const {
    // Every face whose extended grid holds dv, weighted down across its margin: the faces agree at their edges.
    const float duf = 2.0f / nf, span = 1.0f + fm * duf, inner = span - duf, band = std::max(duf, fm * duf - duf);
    {   // Fast path: the home face alone (weight 1 inside |u|, |v| <= 1) when no other face's grid reaches dv. A
        // neighbour face sees a point at home coordinate e (near its edge) at ~1/e, so it counts only from e > 1/inner.
        const int f = FaceOf(dv);
        Vector3 nrm, t1, t2; FaceAxes(f, nrm, t1, t2);
        const float s = Vector3DotProduct(dv, nrm);
        const float u = Vector3DotProduct(dv, t1) / s, v = Vector3DotProduct(dv, t2) / s;
        if (std::max(fabsf(u), fabsf(v)) * inner < 0.999f) return FaceSample(fine, f, fe, u, v, span);
    }
    float sum = 0.0f, wsum = 0.0f;
    for (int f = 0; f < 6; ++f) {
        Vector3 nrm, t1, t2; FaceAxes(f, nrm, t1, t2);
        const float s = Vector3DotProduct(dv, nrm);
        if (s <= 0.0f) continue;
        const float u = Vector3DotProduct(dv, t1) / s, v = Vector3DotProduct(dv, t2) / s;
        const float edge = std::max(fabsf(u), fabsf(v));
        if (edge >= inner) continue;
        float w = std::clamp((inner - edge) / band, 0.0f, 1.0f);
        w = w * w * (3.0f - 2.0f * w);
        if (w <= 0.0f) continue;
        sum += w * FaceSample(fine, f, fe, u, v, span);
        wsum += w;
    }
    return wsum > 0.0f ? sum / wsum : coarseAt(dv);
}

namespace {
    constexpr float kRetreatOutside = -25.0f; // #2530: the distance read for a cell with no retreat record (half a cell)
    constexpr int kRetreatBlock = 16;
}

void PlanetErosion::indexRetreat() {
    retreatBlock.clear(); retreatTile.clear();
    if (retreat.empty() || nf <= 0) return;
    const int nbk = (nf + kRetreatBlock - 1) / kRetreatBlock;
    retreatBlock.assign((size_t)6 * nbk * nbk, -1);
    for (const RetreatCell& q : retreat) {
        const int f = q.cell / (nf * nf), r = q.cell % (nf * nf), j = r / nf, i = r % nf;
        int32_t& b = retreatBlock[((size_t)f * nbk + j / kRetreatBlock) * nbk + i / kRetreatBlock];
        if (b < 0) { b = (int32_t)(retreatTile.size() / (kRetreatBlock * kRetreatBlock)); retreatTile.resize(retreatTile.size() + kRetreatBlock * kRetreatBlock, { -1, 0, 0 }); }
        retreatTile[(size_t)b * kRetreatBlock * kRetreatBlock + (j % kRetreatBlock) * kRetreatBlock + i % kRetreatBlock] = q;
    }
}

PlanetErosion::Retreat PlanetErosion::retreatAt(Vector3 dv, float h, float footprint) const {
    Retreat out{ 0.0f, h };
    const float fade = std::clamp(2.0f - footprint / 128.0f, 0.0f, 1.0f);
    if (retreatBlock.empty() || fade <= 0.0f) return out;
    const int f = FaceOf(dv);
    Vector3 nrm, t1, t2; FaceAxes(f, nrm, t1, t2);
    const float s = Vector3DotProduct(dv, nrm), duf = 2.0f / nf;
    const float x = (Vector3DotProduct(dv, t1) / s + 1.0f) / duf - 0.5f, y = (Vector3DotProduct(dv, t2) / s + 1.0f) / duf - 0.5f;
    const int i0 = (int)floorf(x), j0 = (int)floorf(y);
    const float fx = x - i0, fy = y - j0;
    const int nbk = (nf + kRetreatBlock - 1) / kRetreatBlock;
    float dc[4], floorSum = 0.0f, floorW = 0.0f;
    for (int c = 0; c < 4; ++c) {
        int i = i0 + (c & 1), j = j0 + (c >> 1), face = f;
        const float w = ((c & 1) ? fx : 1.0f - fx) * ((c >> 1) ? fy : 1.0f - fy);
        if (i < 0 || j < 0 || i >= nf || j >= nf) { // across a face edge: by direction, as flowNeighbours
            const float u = -1.0f + (i + 0.5f) * duf, v = -1.0f + (j + 0.5f) * duf;
            const int g = flowCellOf(Vector3Normalize(Vector3Add(nrm, Vector3Add(Vector3Scale(t1, u), Vector3Scale(t2, v)))));
            face = g / (nf * nf); j = (g % (nf * nf)) / nf; i = g % nf;
        }
        const int32_t b = retreatBlock[((size_t)face * nbk + j / kRetreatBlock) * nbk + i / kRetreatBlock];
        const RetreatCell* q = b < 0 ? nullptr : &retreatTile[(size_t)b * kRetreatBlock * kRetreatBlock + (j % kRetreatBlock) * kRetreatBlock + i % kRetreatBlock];
        if (!q || q->cell < 0) { dc[c] = kRetreatOutside; continue; }
        dc[c] = q->dist;
        floorSum += w * q->floor * 0.1f; floorW += w;
    }
    if (floorW <= 0.0f) return out;
    const float low = dc[0] + (dc[1] - dc[0]) * fx, high = dc[2] + (dc[3] - dc[2]) * fx;
    const float d = low + (high - low) * fy;
    // The bilinear distance does not grow 1 m per m: over its slope it is the plan distance to the line, so the face is as
    // wide as asked wherever it falls. A cell spans about R * duf * s * s metres (gnomonic).
    const float gx = (1.0f - fy) * (dc[1] - dc[0]) + fy * (dc[3] - dc[2]), gy = high - low;
    const float perM = sqrtf(gx * gx + gy * gy) / (R * duf * s * s);
    const float plan = d / std::max(0.25f, perM);
    const float zf = floorSum / floorW, drop = std::max(0.0f, h - zf);
    const float half = std::max(0.5f * footprint, std::clamp(0.04f * drop, 0.6f, 3.0f)); // m: the face's half width (85 deg)
    if (plan <= -half) return out;
    out.share = std::clamp((plan + half) / (2.0f * half), 0.0f, 1.0f) * fade;
    out.floor = zf; // no apron: it took 30% off the face
    return out;
}

float PlanetErosion::heightAt(Vector3 dv, float footprint) const {
    if (n <= 0) return 0.0f;
    if (fe <= 0 || footprint >= 2.0f * fineMetres) return coarseAt(dv);
    return fineAt(dv);
}

// #1989: bytes deflated as kPieces pieces on threads (#362's pattern): per piece its raw and deflated length, then the bytes.
// Also the stored river network's body (#2523).
void WritePieces(FILE* f, const std::vector<unsigned char>& raw) {
    std::vector<unsigned char*> c(kPieces, nullptr);
    std::vector<int> cs(kPieces, 0), len(kPieces, 0);
    const size_t per = (raw.size() + kPieces - 1) / kPieces;
    std::vector<std::thread> pool;
    for (int k = 0; k < kPieces; ++k) {
        const size_t a = std::min(raw.size(), per * k), b = std::min(raw.size(), per * (k + 1));
        len[k] = (int)(b - a);
        pool.emplace_back([&, k, a] { if (len[k] > 0) c[k] = CompressSafe(raw.data() + a, len[k], &cs[k]); });
    }
    for (auto& t : pool) t.join();
    for (int k = 0; k < kPieces; ++k) {
        const int z = c[k] ? cs[k] : 0, rl = c[k] ? len[k] : 0;
        fwrite(&rl, sizeof(int), 1, f); fwrite(&z, sizeof(int), 1, f);
        if (z > 0) fwrite(c[k], 1, z, f);
        if (c[k]) MemFree(c[k]);
    }
}
bool ReadPieces(FILE* f, std::vector<unsigned char>& out, size_t total) {
    out.assign(total, 0);
    size_t at = 0;
    for (int k = 0; k < kPieces; ++k) {
        int rl = 0, cs = 0;
        if (fread(&rl, sizeof(int), 1, f) != 1 || fread(&cs, sizeof(int), 1, f) != 1 || !PieceSizesSane(rl, cs) || at + (size_t)rl > total) return false;
        if (cs == 0) { if (rl != 0) return false; continue; }
        std::vector<unsigned char> buf(cs);
        if (fread(buf.data(), 1, cs, f) != (size_t)cs) return false;
        std::vector<unsigned char> piece;
        const int got = InflateChecked(buf.data(), cs, rl, piece); // #3550: bounded; a damaged stream or another size is refused
        if (got != rl) return false;
        memcpy(out.data() + at, piece.data(), (size_t)rl);
        at += (size_t)rl;
    }
    return at == total;
}

void PlanetErosion::computeHash() {
    uint64_t hv = 1469598103934665603ull; // FNV-1a over the stored grids
    for (int16_t q : coarse) hv = (hv ^ (uint16_t)q) * 1099511628211ull;
    for (int16_t q : fine) hv = (hv ^ (uint16_t)q) * 1099511628211ull;
    for (const Pond& pd : pondList) for (float v : { pd.dir.x, pd.dir.y, pd.dir.z, pd.r, pd.level, pd.depth }) { uint32_t b; memcpy(&b, &v, 4); hv = (hv ^ b) * 1099511628211ull; }
    for (uint8_t q : flow) hv = (hv ^ q) * 1099511628211ull; // #547
    for (int16_t q : cut) hv = (hv ^ (uint16_t)q) * 1099511628211ull; // #1989
    for (const CliffBand& q : cliff) { hv = (hv ^ q.bed) * 1099511628211ull; hv = (hv ^ q.strength) * 1099511628211ull; } // #2527: the cliff field (#2300: a cache saved without it fails its own load)
    for (const RetreatCell& q : retreat) for (uint32_t v : { (uint32_t)q.cell, (uint32_t)(uint16_t)q.dist, (uint32_t)(uint16_t)q.floor }) hv = (hv ^ v) * 1099511628211ull; // #2530 (empty: the hash as before)
    for (const auto& fc : filled) { uint32_t b; memcpy(&b, &fc.second, 4); hv = ((hv ^ (uint32_t)fc.first) * 1099511628211ull ^ b) * 1099511628211ull; }
    hashValue = hv;
}

bool PlanetErosion::save(const std::string& path) const {
    if (n <= 0 || PlanetErosion_Aborted()) return false; // #2279: a stopped bake is never cached
    // Each value minus the one before it (smooth heights: small numbers), low bytes then high bytes: deflates ~5x better.
    std::vector<int16_t> all(coarse);
    all.insert(all.end(), fine.begin(), fine.end());
    std::vector<unsigned char> raw(all.size() * 2);
    int16_t prev = 0;
    for (size_t k = 0; k < all.size(); ++k) {
        const uint16_t dq = (uint16_t)(all[k] - prev); prev = all[k];
        raw[k] = (unsigned char)(dq & 0xFF); raw[all.size() + k] = (unsigned char)(dq >> 8);
    }
    // ERO6 (#362): deflated as kPieces pieces in parallel. One deflate of the ~50 MB took 40 s after a 60-80 s bake.
    std::vector<unsigned char*> comp(kPieces, nullptr);
    std::vector<int> compSize(kPieces, 0), rawLen(kPieces, 0);
    {
        const size_t per = (raw.size() + kPieces - 1) / kPieces;
        std::vector<std::thread> pool;
        for (int k = 0; k < kPieces; ++k) {
            const size_t a = std::min(raw.size(), per * k), b = std::min(raw.size(), per * (k + 1));
            rawLen[k] = (int)(b - a);
            pool.emplace_back([&, k, a] { if (rawLen[k] > 0) comp[k] = CompressSafe(raw.data() + a, rawLen[k], &compSize[k]); });
        }
        for (auto& t : pool) t.join();
    }
    auto freeAll = [&] { for (unsigned char* c : comp) if (c) MemFree(c); };
    for (int k = 0; k < kPieces; ++k) if (rawLen[k] > 0 && !comp[k]) { freeAll(); return false; }
    // Written whole, then renamed: a crash mid-save leaves the old cache (#355 review). The temp name is per writer:
    // two joined clients on one PC share one world-keyed cache (#2261) and may bake it at the same time.
    const std::string tmp = path + ".tmp" + std::to_string(std::random_device{}() & 0xFFFFFu);
    FILE* f = fopen(tmp.c_str(), "wb");
    if (!f) { freeAll(); return false; }
    const char magic[4] = { 'E', 'R', 'O', '9' }; // ERO7 (#587): + heightScale after the hash; ERO8 (#547): + the final drainage; ERO9 (#1989): + the cut grid
    fwrite(magic, 1, 4, f);
    fwrite(&paramsKey, sizeof(paramsKey), 1, f);
    fwrite(&n, sizeof(n), 1, f); fwrite(&nf, sizeof(nf), 1, f); fwrite(&fm, sizeof(fm), 1, f); fwrite(&fineMetres, sizeof(fineMetres), 1, f);
    fwrite(&R, sizeof(R), 1, f); fwrite(&seed, sizeof(seed), 1, f); fwrite(&hashValue, sizeof(hashValue), 1, f); fwrite(&heightScale, sizeof(heightScale), 1, f);
    const int pieces = kPieces;
    fwrite(&pieces, sizeof(pieces), 1, f);
    for (int k = 0; k < kPieces; ++k) {
        fwrite(&rawLen[k], sizeof(int), 1, f); fwrite(&compSize[k], sizeof(int), 1, f);
        if (compSize[k] > 0) fwrite(comp[k], 1, compSize[k], f);
    }
    const int np = (int)pondList.size();
    fwrite(&np, sizeof(np), 1, f);
    if (np) fwrite(pondList.data(), sizeof(Pond), np, f);
    {   // ERO8 (#547): the final drainage - the flow bytes (deflated in pieces) and the filled cells
        const int flowLen = (int)flow.size();
        fwrite(&flowLen, sizeof(flowLen), 1, f);
        std::vector<unsigned char*> fc(kPieces, nullptr);
        std::vector<int> fcs(kPieces, 0), flen(kPieces, 0);
        const size_t per = (flow.size() + kPieces - 1) / kPieces;
        std::vector<std::thread> pool;
        for (int k = 0; k < kPieces; ++k) {
            const size_t a = std::min(flow.size(), per * k), b = std::min(flow.size(), per * (k + 1));
            flen[k] = (int)(b - a);
            pool.emplace_back([&, k, a] { if (flen[k] > 0) fc[k] = CompressSafe(flow.data() + a, flen[k], &fcs[k]); });
        }
        for (auto& t : pool) t.join();
        for (int k = 0; k < kPieces; ++k) {
            const int cs = fc[k] ? fcs[k] : 0, rl = fc[k] ? flen[k] : 0;
            fwrite(&rl, sizeof(int), 1, f); fwrite(&cs, sizeof(int), 1, f);
            if (cs > 0) fwrite(fc[k], 1, cs, f);
            if (fc[k]) MemFree(fc[k]);
        }
        const int nfill = (int)filled.size();
        fwrite(&nfill, sizeof(nfill), 1, f);
        for (const auto& fl : filled) { fwrite(&fl.first, sizeof(int), 1, f); fwrite(&fl.second, sizeof(float), 1, f); }
    }
    {   // ERO9 (#1989): the cut grid, each value minus the one before, low bytes then high, deflated whole (~10 MB raw)
        std::vector<unsigned char> cr(cut.size() * 2);
        int16_t pv = 0;
        for (size_t k = 0; k < cut.size(); ++k) { const uint16_t dq = (uint16_t)(cut[k] - pv); pv = cut[k]; cr[k] = (unsigned char)(dq & 0xFF); cr[cut.size() + k] = (unsigned char)(dq >> 8); }
        const int total = (int)cr.size();
        fwrite(&total, sizeof(total), 1, f);
        WritePieces(f, cr);
    }
    {   // ERO10 (#2527): the cliff-band field: the bed index delta (low byte then high), then the strengths, deflated in pieces
        std::vector<unsigned char> cr(cliff.size() * 3);
        int32_t pv = 0;
        for (size_t k = 0; k < cliff.size(); ++k) { const uint32_t dq = (uint32_t)(cliff[k].bed - pv); pv = cliff[k].bed; cr[k] = (unsigned char)(dq & 0xFF); cr[cliff.size() + k] = (unsigned char)((dq >> 8) & 0xFF); cr[2 * cliff.size() + k] = cliff[k].strength; }
        const int total = (int)cr.size();
        fwrite(&total, sizeof(total), 1, f);
        WritePieces(f, cr);
    }
    {   // (#2530) the retreat cells: a count (0 with the switch off), then the records
        const int nr = (int)retreat.size();
        fwrite(&nr, sizeof(nr), 1, f);
        if (nr) fwrite(retreat.data(), sizeof(RetreatCell), nr, f);
    }
    const bool written = !ferror(f);
    fclose(f);
    freeAll();
    if (!written) { remove(tmp.c_str()); return false; }
    remove(path.c_str()); // rename does not replace an existing file on Windows
    return rename(tmp.c_str(), path.c_str()) == 0;
}

bool PlanetErosion::PeekHash(const std::string& path, uint64_t& hash) { // (#998) the header's hash, as load reads it
    FILE* f = fopen(path.c_str(), "rb");
    if (!f) return false;
    char magic[4];
    // magic, paramsKey (8), N, NF, FM (4 each), fineMetres, R (4 each), seed (4): the hash at byte 36
    const bool ok = fread(magic, 1, 4, f) == 4 && memcmp(magic, "ERO9", 4) == 0 && fseek(f, 36, SEEK_SET) == 0 && fread(&hash, sizeof(hash), 1, f) == 1;
    fclose(f);
    return ok;
}

bool PlanetErosion::PeekKey(const std::string& path, uint64_t& key, unsigned& seed) { // (#4787) the header's bake key and seed, as load reads them
    FILE* f = fopen(path.c_str(), "rb");
    if (!f) return false;
    char magic[4];
    const bool ok = fread(magic, 1, 4, f) == 4 && memcmp(magic, "ERO9", 4) == 0 &&
                    fseek(f, 4, SEEK_SET) == 0 && fread(&key, sizeof(key), 1, f) == 1 &&
                    fseek(f, 32, SEEK_SET) == 0 && fread(&seed, sizeof(seed), 1, f) == 1;
    fclose(f);
    return ok;
}

// (#2300) Which part of the last load on this thread failed ("" none): bakeErosion logs it when it bakes instead.
static thread_local const char* tLoadWhy = "";
const char* ErosionCacheRejectReason() { return tLoadWhy; }
bool PlanetErosion::load(const std::string& path, float planetRadius, unsigned int wantSeed, uint64_t wantKey) {
    tLoadWhy = "";
    auto fail = [](const char* why) { tLoadWhy = why; return false; };
    FILE* f = fopen(path.c_str(), "rb");
    if (!f) return fail("no file");
    char magic[4]; int N = 0, NF = 0, FM = 0, pieces = 0; float fmet = 0, r = 0, hs = 1.0f; unsigned int s = 0; uint64_t hv = 0, key = 0;
    bool ok = fread(magic, 1, 4, f) == 4 && memcmp(magic, "ERO9", 4) == 0 && fread(&key, sizeof(key), 1, f) == 1 && key == wantKey && fread(&N, sizeof(N), 1, f) == 1 && fread(&NF, sizeof(NF), 1, f) == 1 &&
              fread(&FM, sizeof(FM), 1, f) == 1 && fread(&fmet, sizeof(fmet), 1, f) == 1 && fread(&r, sizeof(r), 1, f) == 1 && fread(&s, sizeof(s), 1, f) == 1 &&
              fread(&hv, sizeof(hv), 1, f) == 1 && fread(&hs, sizeof(hs), 1, f) == 1 && fread(&pieces, sizeof(pieces), 1, f) == 1 &&
              N > 0 && N < 4096 && NF >= 0 && NF < 16384 && FM >= 0 && FM < 1024 && pieces > 0 && pieces <= 256 && s == wantSeed && fabsf(r - planetRadius) < 1.0f;
    if (!ok) tLoadWhy = memcmp(magic, "ERO9", 4) != 0 ? "another file format" : key != wantKey ? "another bake key (version or parameters)" : s != wantSeed ? "another seed" : "another radius or grid";
    std::vector<std::vector<unsigned char>> comp(ok ? pieces : 0);
    std::vector<int> rawLen(comp.size(), 0);
    for (size_t k = 0; ok && k < comp.size(); ++k) {
        int cs = 0;
        ok = fread(&rawLen[k], sizeof(int), 1, f) == 1 && fread(&cs, sizeof(int), 1, f) == 1 && PieceSizesSane(rawLen[k], cs);
        if (ok) { comp[k].resize(cs); ok = cs == 0 || fread(comp[k].data(), 1, cs, f) == (size_t)cs; }
    }
    if (!ok && !*tLoadWhy) tLoadWhy = "the height pieces";
    std::vector<Pond> pl;
    if (ok) { int np = 0; ok = fread(&np, sizeof(np), 1, f) == 1 && np >= 0 && np < 10000000; if (ok && np) { pl.resize(np); ok = fread(pl.data(), sizeof(Pond), np, f) == (size_t)np; } }
    if (!ok && !*tLoadWhy) tLoadWhy = "the ponds";
    std::vector<uint8_t> fl;                       // ERO8 (#547): the final drainage
    std::vector<std::pair<int, float>> fill;
    if (ok) {
        int flowLen = 0;
        ok = fread(&flowLen, sizeof(flowLen), 1, f) == 1 && flowLen >= 0 && flowLen < 400000000;
        if (ok) fl.resize(flowLen);
        size_t at = 0;
        for (int k = 0; ok && k < kPieces; ++k) {
            int rl = 0, cs = 0;
            ok = fread(&rl, sizeof(int), 1, f) == 1 && fread(&cs, sizeof(int), 1, f) == 1 && PieceSizesSane(rl, cs) && at + (size_t)rl <= fl.size();
            if (!ok || cs == 0) continue;
            std::vector<unsigned char> buf(cs);
            ok = fread(buf.data(), 1, cs, f) == (size_t)cs;
            std::vector<unsigned char> piece;
            const int got = ok ? InflateChecked(buf.data(), cs, rl, piece) : -1; // #3550
            ok = ok && got == rl;
            if (ok) memcpy(fl.data() + at, piece.data(), (size_t)rl);
            at += (size_t)rl;
        }
        int nfill = 0;
        ok = ok && fread(&nfill, sizeof(nfill), 1, f) == 1 && nfill >= 0 && nfill <= flowLen;
        if (ok) fill.resize(nfill);
        for (int k = 0; ok && k < nfill; ++k) ok = fread(&fill[k].first, sizeof(int), 1, f) == 1 && fread(&fill[k].second, sizeof(float), 1, f) == 1;
    }
    if (!ok && !*tLoadWhy) tLoadWhy = "the drainage";
    std::vector<int16_t> ct;                       // ERO9 (#1989): the cut grid
    if (ok) {
        int total = 0;
        std::vector<unsigned char> d;
        ok = fread(&total, sizeof(total), 1, f) == 1 && total == 12 * N * N && ReadPieces(f, d, (size_t)total);
        if (ok) {
            const size_t m = (size_t)total / 2;
            ct.resize(m);
            int16_t pv = 0;
            for (size_t k = 0; k < m; ++k) { pv = (int16_t)(pv + (int16_t)(d[k] | (d[m + k] << 8))); ct[k] = pv; }
        }
    }
    std::vector<CliffBand> cb;                     // ERO10 (#2527)
    if (ok) {
        int total = 0;
        std::vector<unsigned char> d;
        ok = fread(&total, sizeof(total), 1, f) == 1 && total >= 0 && (total == 0 || (size_t)total == 18 * (size_t)NF * NF) && ReadPieces(f, d, (size_t)total);
        if (ok && total > 0) {
            const size_t m = (size_t)total / 3;
            cb.resize(m);
            int32_t pv = 0;
            for (size_t k = 0; k < m; ++k) { pv += (int32_t)((uint32_t)d[k] | ((uint32_t)d[m + k] << 8)); cb[k].bed = (uint16_t)pv; cb[k].strength = d[2 * m + k]; }
        }
        if (!ok) tLoadWhy = "the cliff band field";
    }
    std::vector<RetreatCell> rc;                   // #2530
    if (ok) {
        int nr = 0;
        ok = fread(&nr, sizeof(nr), 1, f) == 1 && nr >= 0 && (size_t)nr <= 6 * (size_t)NF * NF;
        if (ok && nr) { rc.resize(nr); ok = fread(rc.data(), sizeof(RetreatCell), nr, f) == (size_t)nr; }
        for (size_t k = 0; ok && k < rc.size(); ++k) ok = rc[k].cell >= 0 && (size_t)rc[k].cell < 6 * (size_t)NF * NF;
        if (!ok) tLoadWhy = "the cliff retreat cells";
    }
    fclose(f);
    if (!ok) return fail(*tLoadWhy ? tLoadWhy : "the cut grid");
    flow = std::move(fl); filled = std::move(fill); cut = std::move(ct); cliff = std::move(cb); retreat = std::move(rc);
    const size_t nc = (size_t)6 * N * N, fe2 = NF > 0 ? (size_t)NF + 2 * FM : 0, nfine = (size_t)6 * fe2 * fe2;
    size_t rawSize = 0;
    for (int len : rawLen) rawSize += (size_t)len;
    if (rawSize != (nc + nfine) * 2) return fail("the height grid's size");
    std::vector<unsigned char> rawBuf(rawSize);
    {   // the pieces in parallel (#362)
        std::atomic<bool> good{ true };
        std::vector<std::thread> pool;
        size_t at = 0;
        for (size_t k = 0; k < comp.size(); ++k) {
            pool.emplace_back([&, k, at] {
                if (rawLen[k] == 0) return;
                std::vector<unsigned char> piece;
                const int got = InflateChecked(comp[k].data(), (int)comp[k].size(), rawLen[k], piece); // #3550
                if (got != rawLen[k]) good = false; else memcpy(rawBuf.data() + at, piece.data(), (size_t)got);
            });
            at += (size_t)rawLen[k];
        }
        for (auto& t : pool) t.join();
        if (!good) return fail("inflating the height pieces");
    }
    const unsigned char* raw = rawBuf.data();
    coarse.resize(nc); fine.resize(nfine);
    const size_t total = nc + nfine;
    int16_t prev = 0;
    for (size_t k = 0; k < total; ++k) {
        prev = (int16_t)(prev + (int16_t)(raw[k] | (raw[total + k] << 8)));
        (k < nc ? coarse[k] : fine[k - nc]) = prev;
    }
    n = N; nf = NF; fm = FM; fe = (int)fe2; fineMetres = fmet; R = r; seed = s; paramsKey = key; heightScale = hs;
    pondList = std::move(pl);
    computeHash();
    if (hashValue != hv) { n = 0; coarse.clear(); fine.clear(); cut.clear(); cliff.clear(); retreat.clear(); fe = 0; return fail("the hash (damaged, or the hash covers state the file doesn't hold)"); }
    computeWet(); // #1989 (derived, not saved)
    indexRetreat(); // #2530 (derived)
    return true;
}

PlanetErosion::Slope PlanetErosion::slopeAt(Vector3 dv, float footprint) const {
    Slope s{ heightAt(dv, footprint), { 0, 0, 0 } };
    if (n <= 0) return s;
    const bool fineGrid = fe > 0 && footprint < 2.0f * fineMetres;
    const float step = fineGrid ? fineMetres : 2.0f * R / n; // one cell (the face-centre size; near enough elsewhere)
    const Vector3 a = Vector3Normalize(Vector3CrossProduct(dv, fabsf(dv.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    const Vector3 b = Vector3CrossProduct(dv, a);
    const float k = step / R;
    auto at = [&](Vector3 t, float sgn) { return heightAt(Vector3Normalize(Vector3Add(dv, Vector3Scale(t, sgn * k))), footprint); };
    const float ga = (at(a, 1.0f) - at(a, -1.0f)) / (2.0f * step), gb = (at(b, 1.0f) - at(b, -1.0f)) / (2.0f * step);
    s.grad = Vector3Add(Vector3Scale(a, ga), Vector3Scale(b, gb));
    return s;
}

namespace {
    // sin and cos of 2 pi x by a refined parabola (error ~1e-3): cheap, and the same on every platform.
    inline void SinCos2Pi(float x, float& s, float& c) {
        auto sn = [](float u) { // u in [-0.5, 0.5]
            float y = 8.0f * u - 16.0f * u * fabsf(u);
            return 0.225f * (y * fabsf(y) - y) + y;
        };
        float u = x - floorf(x + 0.5f);
        s = sn(u);
        u += 0.25f; u -= floorf(u + 0.5f);
        c = sn(u);
    }
}

float ErosionGullies(Vector3 p, Vector3 dir, Vector3 grad, float footprint, unsigned int seed, float strength, int firstOctave) {
    static const float kLambda[6] = { 900.0f, 420.0f, 190.0f, 85.0f, 38.0f, 17.0f };
    constexpr float kTwoPi = 6.28318531f;
    static const float kGullyAmp = getenv("RAYLIBGAME_GULLY_AMP") ? (float)atof(getenv("RAYLIBGAME_GULLY_AMP")) : 0.14f; // tuning (0.11 read as smooth ridges, user 2026-11-14)
    float h = 0.0f;
    if (strength <= 0.0f) return 0.0f;
    // Regions (~3 km) of smoother and more deeply cut ground: not every slope combed alike (variety, user 2026-11-14).
    strength *= 0.3f + 1.0f * ValueNoise(Vector3Scale(p, 1.0f / 3000.0f), seed ^ 0x6A11u);
    // Strength from the baked slope (the bent gradient below only steers): flat ground stays flat at every octave.
    // Grows with the slope, full only on steep (~42 deg) ground: gentle hills get mild ribs and stay walkable, mountain
    // sides get deep gullies (at 0.14 x and full strength from ~19 deg, 120 m hills reached 57 deg, #363).
    const float sfl = std::clamp(Vector3Length(grad) / 0.9f, 0.0f, 1.0f), sf = sfl * sqrtf(sfl);
    if (sf <= 0.0f) return 0.0f;
    float octaveAmp = kGullyAmp; // x 0.72 an octave: each finer octave adds less slope (0.88, 0.63, 0.46, ... at full strength)
    for (int o = 0; o < 6; ++o, octaveAmp *= 0.72f) {
        const float lam = kLambda[o];
        const float fade = std::clamp(lam / (2.0f * footprint) - 1.0f, 0.0f, 1.0f);
        if (fade <= 0.0f) break;
        if (o < firstOctave) continue;
        const float slope = Vector3Length(grad);
        if (slope < 1e-4f) continue;
        const Vector3 across = Vector3Scale(Vector3CrossProduct(dir, grad), 1.0f / slope); // unit, along the contour
        const float inv = 1.0f / lam;
        const float fx = p.x * inv, fy = p.y * inv, fz = p.z * inv;
        const int x0 = (int)floorf(fx), y0 = (int)floorf(fy), z0 = (int)floorf(fz);
        float val = 0.0f, dval = 0.0f, wsum = 0.0f;
        for (int c = 0; c < 8; ++c) {
            const int cx = x0 + (c & 1), cy = y0 + ((c >> 1) & 1), cz = z0 + (c >> 2);
            const float ox = fx - cx, oy = fy - cy, oz = fz - cz;
            const float r2 = ox * ox + oy * oy + oz * oz;
            if (r2 >= 1.2f) continue;
            float w = 1.0f - r2 / 1.2f;
            w *= w;
            float sn, cs;
            SinCos2Pi(ox * across.x + oy * across.y + oz * across.z + Hash3(cx, cy, cz, seed + 31u * o), sn, cs);
            val += w * cs;
            dval -= w * sn;
            wsum += w;
        }
        if (wsum <= 0.0f) continue;
        val /= wsum; dval /= wsum;
        // Sharp crests, V gullies (user 2026-11-14: ridges were too smooth): x = 0 at a crest, 1 at a gully floor;
        // x^0.6 rises steeply from the crest. (The bending below keeps the plain stripes' slope.)
        { const float x = std::clamp(0.5f * (1.0f - val), 0.0f, 1.0f); val = 1.0f - 2.0f * det::Powf(x, 0.6f); }
        const float amp = octaveAmp * lam * sf * fade * strength;
        h += amp * val;
        // The ribs' own slope across the contour bends the next octave: finer gullies run into these.
        grad = Vector3Add(grad, Vector3Scale(across, amp * dval * kTwoPi * inv));
    }
    return h;
}

float PlanetErosion::bWeight(Vector3 dir) const {
    // 1 on the B face, 0 off it, a smoothstep across its edge (gnomonic 0.97..1.03, ~1.5 km each side): the detail
    // functions differ, and a hard switch drew the face edge as a straight line in the terrain.
    if (bFace < 0) return 0.0f;
    if (bFace == 6) return 1.0f; // every face
    Vector3 nrm, t1, t2; FaceAxes(bFace, nrm, t1, t2);
    const float s = Vector3DotProduct(dir, nrm);
    if (s <= 0.0f) return 0.0f;
    const float m = std::max(fabsf(Vector3DotProduct(dir, t1)), fabsf(Vector3DotProduct(dir, t2))) / s;
    const float t = std::clamp((1.03f - m) / 0.06f, 0.0f, 1.0f);
    return t * t * (3.0f - 2.0f * t);
}

namespace {
    // Value noise in [-1, 1] with its gradient (per unit of p): trilinear over lattice hashes, smoothstep-eased.
    float ValueNoiseD(Vector3 p, unsigned int seed, Vector3& g) {
        const int x0 = (int)floorf(p.x), y0 = (int)floorf(p.y), z0 = (int)floorf(p.z);
        const float fx = p.x - x0, fy = p.y - y0, fz = p.z - z0;
        const float u = fx * fx * (3 - 2 * fx), v = fy * fy * (3 - 2 * fy), w = fz * fz * (3 - 2 * fz);
        const float du = 6 * fx * (1 - fx), dv = 6 * fy * (1 - fy), dw = 6 * fz * (1 - fz);
        auto H = [&](int i, int j, int k) { return 2.0f * Hash3(x0 + i, y0 + j, z0 + k, seed) - 1.0f; };
        const float a = H(0, 0, 0), b = H(1, 0, 0), c = H(0, 1, 0), d = H(1, 1, 0), e = H(0, 0, 1), f = H(1, 0, 1), gg = H(0, 1, 1), h = H(1, 1, 1);
        const float k1 = b - a, k2 = c - a, k3 = e - a, k4 = a - b - c + d, k5 = a - c - e + gg, k6 = a - b - e + f, k7 = -a + b + c - d + e - f - gg + h;
        g = { du * (k1 + k4 * v + k6 * w + k7 * v * w), dv * (k2 + k5 * w + k4 * u + k7 * w * u), dw * (k3 + k6 * u + k5 * v + k7 * u * v) };
        return a + k1 * u + k2 * v + k3 * w + k4 * u * v + k5 * v * w + k6 * w * u + k7 * u * v * w;
    }
    float EnvTune(const char* name, float def) { const char* e = getenv(name); return e ? (float)atof(e) : def; } // live tuning (#1988)
}

float TerrainBDetail(Vector3 p, Vector3 dir, Vector3 grad, float footprint, unsigned int seed, float h, float drainage) {
    if (h <= 0.0f) return 0.0f;
    static const float kGully = EnvTune("RAYLIBGAME_B_GULLY", 1.5f); // GUESS: x the A faces' gully strength
    static const int kFirst = (int)EnvTune("RAYLIBGAME_B_FIRST_OCTAVE", 2.0f); // GUESS: the gullies from 190 m (0: from 900 m as on A)
    static const float kFbm = EnvTune("RAYLIBGAME_B_FBM", 6.0f);     // GUESS: m, the first fBm octave's amplitude
    auto smooth = [](float a, float b, float x) { const float t = std::clamp((x - a) / (b - a), 0.0f, 1.0f); return t * t * (3.0f - 2.0f * t); };
    // Valley floors stay smooth: full detail up to ~0.3 km^2, none from 10 km^2 (the small streams run straight along the 50 m grid: a mask on them drew ruled lines).
    const float dry = 1.0f - smooth(5.5f, 7.0f, drainage);
    if (dry <= 0.0f) return 0.0f;
    const float coast = smooth(2.0f, 15.0f, h); // as the A faces' gullies: the shore stays a shore
    float out = ErosionGullies(p, dir, grad, footprint, seed, coast * kGully * dry, kFirst);
    // Derivative fBm (the octaves' running slope damps the next ones): on gentle ground only, where the gullies are weak.
    const float gentle = 1.0f - smooth(0.12f, 0.45f, Vector3Length(grad));
    if (gentle > 0.0f && kFbm > 0.0f) {
        float amp = kFbm, sum = 0.0f; Vector3 dsum{ 0, 0, 0 };
        for (int o = 0; o < 5; ++o, amp *= 0.5f) {
            const float lam = 320.0f / (float)(1 << o); // 320, 160, 80, 40, 20 m
            const float fade = std::clamp(lam / (2.0f * footprint) - 1.0f, 0.0f, 1.0f);
            if (fade <= 0.0f) break;
            Vector3 g;
            const float n = ValueNoiseD(Vector3Scale(p, 1.0f / lam), seed ^ (0x1988u + 977u * o), g);
            dsum = Vector3Add(dsum, Vector3Scale(g, amp * fade / lam)); // m per m
            sum += amp * fade * n / (1.0f + Vector3DotProduct(dsum, dsum) / (0.15f * 0.15f));
        }
        out += sum * gentle * dry * coast;
    }
    return out;
}

Vector3 PlanetErosion::meanderShift(Vector3 dir, float area) const {
    // #1988 (user 2026-11-27: option a, valleys that meander): the river network's nodes move along a smooth noise field
    // (700 m and 230 m, projected onto the tangent plane: no face axes, so no seams), so the rivers wind off the 50 m grid
    // path, and valleyCut digs their valleys along the moved line: the water and its valley stay together.
    const float wb = bWeight(dir);
    if (wb <= 0.0f) return dir;
    static const float kM = EnvTune("RAYLIBGAME_B_MEANDER", 1.0f); // x the swing (GUESS 20 m x (A / 1 km^2)^0.25, 15-60 m)
    const float amp = std::clamp(20.0f * det::Powf(area / 1.0e6f, 0.25f), 15.0f, 60.0f) * kM * wb;
    if (amp <= 0.0f) return dir;
    const Vector3 p = Vector3Scale(dir, R);
    Vector3 gd;
    auto nv = [&](float lam, unsigned int s) {
        const Vector3 q = Vector3Scale(p, 1.0f / lam);
        return Vector3{ ValueNoiseD(q, seed ^ s, gd), ValueNoiseD(q, seed ^ (s + 101u), gd), ValueNoiseD(q, seed ^ (s + 202u), gd) };
    };
    Vector3 w = Vector3Add(nv(700.0f, 0x7A11u), Vector3Scale(nv(230.0f, 0x7B22u), 0.2f)); // swing slope under 1: no loops
    w = Vector3Subtract(w, Vector3Scale(dir, Vector3DotProduct(w, dir)));
    return Vector3Normalize(Vector3Add(p, Vector3Scale(w, amp)));
}

// x the valley's half width (GUESS 40 m + 4 x the river's, <= 170 m)
static float ValleyWidthTune() { static const float k = EnvTune("RAYLIBGAME_B_VALLEY_W", 1.0f); return k; }

PlanetErosion::ValleyNoise PlanetErosion::valleyNoise(Vector3 dir) const {
    const Vector3 p = Vector3Scale(dir, R);
    Vector3 gd;
    ValleyNoise vn;
    vn.w = ValueNoiseD(Vector3Scale(p, 1.0f / 450.0f), seed ^ 0x7C33u, gd);
    vn.d = ValueNoiseD(Vector3Scale(p, 1.0f / 520.0f), seed ^ 0x7D44u, gd);
    vn.p = ValueNoiseD(Vector3Scale(p, 1.0f / 380.0f), seed ^ 0x7E55u, gd);
    return vn;
}

PlanetErosion::ValleyShape PlanetErosion::valleyShape(float halfWidth, const ValleyNoise& n) {
    static const float kD = EnvTune("RAYLIBGAME_B_VALLEY_D", 1.0f); // x the depth cap (GUESS 25 m + 1.5 x the river's half width)
    ValleyShape s;
    s.rim = std::min(170.0f, (40.0f + 4.0f * halfWidth) * ValleyWidthTune() * (1.0f + 0.3f * n.w)); // the index reaches 180 m
    s.depth = (25.0f + 1.5f * halfWidth) * kD * (1.0f + 0.35f * n.d);
    s.floorShare = 0.2f + 0.12f * n.p;
    s.wallExp = 1.6f + 0.6f * n.p;
    return s;
}

float PlanetErosion::valleyCut(Vector3 dir, float h, float dist, float level, const ValleyShape& v) const {
    // #1988: the valley around a river (dist m from its centreline, its water at level): the ground is lowered toward a floor
    // just above the water, across a half width that grows with the river; width, depth cap and cross-profile (a narrow
    // V-floor to a wide U-floor, the rim always smooth) vary along the valley on 400-500 m. The bake's 100-200 m grid
    // resolves only the larger valleys; these are the ones under that.
    const float wb = bWeight(dir);
    const float floorY = level + 0.6f;
    if (wb <= 0.0f || h <= floorY || dist >= v.rim) return 0.0f;
    const float u = std::max(0.0f, (dist - v.floorShare * v.rim) / ((1.0f - v.floorShare) * v.rim)); // 0 on the floor, 1 at the rim
    const float s = 1.0f - det::Powf(u, v.wallExp);
    return std::min(h - floorY, v.depth) * s * s * wb;
}

float PlanetErosion::valleyCut(Vector3 dir, float h, float dist, float level, float halfWidth) const {
    if (bWeight(dir) <= 0.0f || h <= level + 0.6f) return 0.0f; // (before the noise is fetched)
    if (dist >= std::min(170.0f, (40.0f + 4.0f * halfWidth) * ValleyWidthTune() * 1.3f)) return 0.0f; // past the widest the noise allows
    return valleyCut(dir, h, dist, level, valleyShape(halfWidth, valleyNoise(dir)));
}

float PlanetErosion::valleyDetail(float dist, float wet, const ValleyShape& v) {
    // The corridor valleyCut shapes, read as a position: its floor (and the water with the low bank's 3 m beside it, where a
    // big river or a plunge pool is wider than the floor) keeps none of the detail, its rim all of it. The ramp is at least
    // 40 m long (GUESS): a shorter one stands the gullies up as a wall beside a wide river.
    constexpr float kBank = 3.0f, kRampMin = 40.0f; // m
    const float floor = std::max(v.floorShare * v.rim, 1.05f * wet + kBank);
    const float t = std::clamp((dist - floor) / (std::max(v.rim, floor + kRampMin) - floor), 0.0f, 1.0f);
    return t * t * (3.0f - 2.0f * t);
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"
#include <cstring>
#include "rivers.h"

// #1905: the bake's transcendentals are within a float ulp of the C library's, and give the same bits on every platform.
// The hash is over inputs like the bake's (drainage areas to a stream-power exponent, latitudes, wetness logs); hosted CI
// runs this on Windows (MinGW) and Linux (glibc), whose own powf/expf/logf/asinf disagree in the last bit.
TEST(DetMath, CloseToLibmAndTheSameBitsEverywhere) {
    uint64_t h = 1469598103934665603ull;
    auto mix = [&](float v) { uint32_t b; std::memcpy(&b, &v, 4); for (int i = 0; i < 4; ++i) { h ^= (b >> (8 * i)) & 0xff; h *= 1099511628211ull; } };
    auto rel = [](double a, double b) { return std::fabs(a - b) / std::max(std::fabs(b), 1e-30); };
    double worst[4] = {};
    for (int i = 1; i <= 200000; ++i) {
        const float x = (float)i * 1.37f + 0.11f;
        const float p = det::Powf(x * 1000.0f, 0.45f), q = det::Powf(x * 1000.0f, 0.25f), e = det::Expf(-x * 0.01f), l = det::Logf(1.0f + x * 37.0f);
        const float a = det::Asinf(std::fmod(x * 0.001f, 2.0f) - 1.0f);
        worst[0] = std::max(worst[0], rel(p, std::pow((double)(x * 1000.0f), (double)0.45f)));
        worst[1] = std::max(worst[1], rel(e, std::exp(-(double)(x * 0.01f))));
        worst[2] = std::max(worst[2], rel(l, std::log(1.0 + (double)(x * 37.0f))));
        worst[3] = std::max(worst[3], std::fabs(a - std::asin((double)(std::fmod(x * 0.001f, 2.0f) - 1.0f))));
        mix(p); mix(q); mix(e); mix(l); mix(a);
    }
    EXPECT_LT(worst[0], 1.2e-7) << "Powf";  // float rounding: below 2^-23
    EXPECT_LT(worst[1], 1.2e-7) << "Expf";
    EXPECT_LT(worst[2], 1.2e-7) << "Logf";
    EXPECT_LT(worst[3], 2.4e-7) << "Asinf"; // absolute, |asin| <= pi/2
    EXPECT_FLOAT_EQ(det::Powf(0.0f, 0.45f), 0.0f);
    EXPECT_FLOAT_EQ(det::Asinf(1.5f), 1.57079633f); // clamped
    EXPECT_EQ(h, 0x6fedff241edf6da0ull) << std::hex << "the bits differ from the other platforms': got 0x" << h;
}

// #1905: the terrain's sin/cos (canyon and river headings, spawn search) and tan/atan (the river grid's cube-sphere cells).
TEST(DetMath, TrigCloseToLibmAndTheSameBitsEverywhere) {
    uint64_t h = 1469598103934665603ull;
    auto mix = [&](float v) { uint32_t b; std::memcpy(&b, &v, 4); for (int i = 0; i < 4; ++i) { h ^= (b >> (8 * i)) & 0xff; h *= 1099511628211ull; } };
    double worst[4] = {};
    for (int i = -100000; i <= 100000; ++i) {
        const float x = (float)i * 0.00137f; // +-137 rad: many turns of the reduction
        const float t = (float)i * 7.85e-6f; // +-0.785: the river grid's angles
        const float s = det::Sinf(x), c = det::Cosf(x), tn = det::Tanf(t), at = det::Atanf(x);
        worst[0] = std::max(worst[0], std::fabs(s - std::sin((double)x)));
        worst[1] = std::max(worst[1], std::fabs(c - std::cos((double)x)));
        worst[2] = std::max(worst[2], std::fabs(tn - std::tan((double)t)));
        worst[3] = std::max(worst[3], std::fabs(at - std::atan((double)x)));
        mix(s); mix(c); mix(tn); mix(at);
    }
    EXPECT_LT(worst[0], 6.0e-8) << "Sinf"; // absolute, below half a float ulp at 1
    EXPECT_LT(worst[1], 6.0e-8) << "Cosf";
    EXPECT_LT(worst[2], 6.0e-8) << "Tanf";
    EXPECT_LT(worst[3], 1.2e-7) << "Atanf"; // |atan| <= pi/2
    EXPECT_EQ(h, 0x5ebe982caa1a1756ull) << std::hex << "the bits differ from the other platforms': got 0x" << h;
}

// #3550: a damaged cache stream is rejected, not crashed on: a stream inflating to 0 bytes makes raylib
// return an already-freed pointer, which ReadPieces used to MemFree (double free, abort).
TEST(ErosionCache, ReadPiecesRejectsADamagedStream) {
    const std::string path = "readpieces_damaged_3550.tmp";
    {
        FILE* f = fopen(path.c_str(), "wb");
        ASSERT_TRUE(f != nullptr);
        const int rl = 512, cs = 1;
        fwrite(&rl, sizeof(int), 1, f); fwrite(&cs, sizeof(int), 1, f);
        const unsigned char bad[1] = { 0x07 }; // BFINAL=1, BTYPE=11: inflates to 0 bytes (#3550)
        fwrite(bad, 1, 1, f);
        fclose(f);
    }
    FILE* f = fopen(path.c_str(), "rb");
    ASSERT_TRUE(f != nullptr);
    std::vector<unsigned char> out;
    EXPECT_FALSE(ReadPieces(f, out, 512));
    fclose(f);
    std::remove(path.c_str());
}

// #1989: the bake fields the biome reads. A small planet (3 km) bakes in moments: every field in its range, filled cells
// wet, the bake cut somewhere, and a cache round trip giving the same hash and the same fields bit for bit.
TEST(ErosionBake, FieldsForTheBiomeAndTheirCache) {
    const float R = 3000.0f;
    const ErosionParams p;
    PlanetErosion b;
    // A sea in the south (with no outlet the routing floods nothing and no cell is filled) and a crater on a plateau in
    // the north: closed basins for the wetness check. The coarse pass wears an outlet through the crater's rim; the filled
    // cells are the basins the noise leaves elsewhere.
    auto height = [](Vector3 d, float) {
        const float dc = Vector3Distance(d, Vector3{ 0.0f, 0.6f, 0.8f });
        const float crater = 120.0f * std::max(0.0f, 1.0f - dc / 0.3f) - 250.0f * std::clamp((0.6f - dc) / 0.2f, 0.0f, 1.0f); // (on a plateau)
        const float sea = 500.0f * std::max(0.0f, -0.2f - d.y); // the south under the sea: the routing's outlets
        return 80.0f + 250.0f * d.y * d.y + 90.0f * ValueNoise(Vector3Scale(d, 9.0f), 7u) - 45.0f - crater - sea;
    };
    b.build(height, R, 5u, p, 2);
    ASSERT_TRUE(b.ready());
    ASSERT_TRUE(b.hasFlow());
    std::vector<Vector3> dirs;
    const int K = 3000;
    for (int k = 0; k < K; ++k) { // a Fibonacci sphere
        const float y = 1.0f - 2.0f * (k + 0.5f) / K, r = std::sqrt(std::max(0.0f, 1.0f - y * y)), a = 2.39996323f * k;
        dirs.push_back({ r * std::cos(a), y, r * std::sin(a) });
    }
    float maxErosion = -1e9f, maxSlope = 0.0f;
    for (Vector3 d : dirs) {
        const PlanetErosion::BakeFields f = b.fieldsAt(d);
        EXPECT_GE(f.wetness, 0.0f); EXPECT_LE(f.wetness, 1.0f);
        EXPECT_GE(f.slope, 0.0f); EXPECT_LT(f.slope, 90.0f);
        EXPECT_GE(f.drainage, 4.7f - 1e-4f); EXPECT_LT(f.drainage, 12.0f);
        maxErosion = std::max(maxErosion, f.erosion); maxSlope = std::max(maxSlope, f.slope);
    }
    EXPECT_GT(maxErosion, 1.0f) << "the bake cut nowhere";
    EXPECT_GT(maxSlope, 1.0f);
    // 5 filled cells; 1 while the breach limit ignored earlier cuts and drained deep basins step by step (#2069).
    ASSERT_GE(b.filledCells().size(), 3u) << "the breach drained the test planet's basins (#2069)";
    int wet = 0;
    for (const auto& fc : b.filledCells()) wet += b.fieldsAt(b.flowDir(fc.first)).wetness > 0.6f;
    EXPECT_EQ(wet, (int)b.filledCells().size()) << "a filled cell's wetness fell under 0.6";

    const std::string path = ::testing::TempDir() + "test-1989.erosion";
    ASSERT_TRUE(b.save(path));
    PlanetErosion c;
    ASSERT_TRUE(c.load(path, R, 5u, ErosionParamsKey(p)));
    std::remove(path.c_str());
    EXPECT_EQ(c.hash(), b.hash());
    for (Vector3 d : dirs) {
        const PlanetErosion::BakeFields f = b.fieldsAt(d), g = c.fieldsAt(d);
        ASSERT_EQ(std::memcmp(&f, &g, sizeof f), 0) << "the fields differ after a cache load";
    }
}

TEST(ErosionBake, CliffBandMarkedOnSteepHardBeds) {
    const float R = 3000.0f;
    const ErosionParams p;
    auto strata = [](Vector3, float) { StrataColumn c; c.hardShare = 255; return c; }; // every bed resistant
    auto height = [](Vector3 d, float) { // a 200 m scarp across the x = 0 meridian; the south under the sea: outlets
        return 80.0f + 60.0f * d.y * d.y + 30.0f * ValueNoise(Vector3Scale(d, 9.0f), 7u) - 45.0f
             + 200.0f * (d.x > 0.0f ? 1.0f : 0.0f) - 500.0f * std::max(0.0f, -0.2f - d.y);
    };
    PlanetErosion b;
    b.build(height, R, 5u, p, 2, strata);
    ASSERT_TRUE(b.ready());
    ASSERT_TRUE(b.hasFlow());
    int marked = 0, channels = 0;
    for (int g = 0; g < b.flowCells(); ++g) {
        const PlanetErosion::CliffBand q = b.bandAt(b.flowDir(g));
        if (q.strength > 0) ++marked;
        if (b.flowArea(g) > 0.0f) { EXPECT_EQ((int)q.strength, 0) << "a channel cell carries a band"; ++channels; }
    }
    for (const auto& fc : b.filledCells()) EXPECT_EQ((int)b.bandAt(b.flowDir(fc.first)).strength, 0) << "a filled cell carries a band";
    EXPECT_GT(marked, 0) << "the scarp's steep hard cells carry no band";
    EXPECT_GT(channels, 0);
    PlanetErosion c; // deterministic: the same bake gives the same field (#605)
    c.build(height, R, 5u, p, 2, strata);
    for (int g = 0; g < b.flowCells(); ++g) {
        const auto q = b.bandAt(b.flowDir(g)), r = c.bandAt(c.flowDir(g));
        ASSERT_EQ((int)q.bed, (int)r.bed);
        ASSERT_EQ((int)q.strength, (int)r.strength);
    }
}

TEST(ErosionBake, CliffBandCacheRoundTrip) {
    const float R = 3000.0f;
    const ErosionParams p;
    auto strata = [](Vector3, float) { StrataColumn c; c.hardShare = 255; return c; };
    auto height = [](Vector3 d, float) {
        return 80.0f + 60.0f * d.y * d.y + 30.0f * ValueNoise(Vector3Scale(d, 9.0f), 7u) - 45.0f
             + 200.0f * (d.x > 0.0f ? 1.0f : 0.0f) - 500.0f * std::max(0.0f, -0.2f - d.y);
    };
    PlanetErosion b;
    b.build(height, R, 5u, p, 2, strata);
    ASSERT_TRUE(b.ready());
    ASSERT_TRUE(b.hasFlow());
    const std::string path = ::testing::TempDir() + "test-2527.erosion";
    ASSERT_TRUE(b.save(path));
    PlanetErosion c;
    ASSERT_TRUE(c.load(path, R, 5u, ErosionParamsKey(p))) << ErosionCacheRejectReason();
    std::remove(path.c_str());
    EXPECT_EQ(c.hash(), b.hash()); // the hash covers the field (#2300)
    for (int g = 0; g < b.flowCells(); ++g) {
        const auto q = b.bandAt(b.flowDir(g)), r = c.bandAt(c.flowDir(g));
        ASSERT_EQ((int)q.bed, (int)r.bed);
        ASSERT_EQ((int)q.strength, (int)r.strength);
    }
}

TEST(ErosionBake, CliffBandSwitchOffBakesItsOwnCache) {
    const float R = 3000.0f;
    const ErosionParams p;
    auto strata = [](Vector3, float) { StrataColumn c; c.hardShare = 255; return c; };
    auto height = [](Vector3 d, float) {
        return 80.0f + 60.0f * d.y * d.y + 30.0f * ValueNoise(Vector3Scale(d, 9.0f), 7u) - 45.0f
             + 200.0f * (d.x > 0.0f ? 1.0f : 0.0f) - 500.0f * std::max(0.0f, -0.2f - d.y);
    };
    PlanetErosion b;
    b.build(height, R, 5u, p, 2, strata);
    ASSERT_TRUE(b.ready());
    ASSERT_TRUE(b.hasFlow());
    bool marked = false;
    for (int g = 0; g < b.flowCells(); ++g) marked |= b.bandAt(b.flowDir(g)).strength > 0;
    ASSERT_TRUE(marked) << "no band marked: the switch test proves nothing";
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_CLIFF_FIELD", "0");
#else
    setenv("RAYLIBGAME_CLIFF_FIELD", "0", 1);
#endif
    const uint64_t keyOff = ErosionParamsKey(p);
    PlanetErosion c;
    c.build(height, R, 5u, p, 2, strata);
#ifdef _WIN32
    _putenv("RAYLIBGAME_CLIFF_FIELD=");
#else
    unsetenv("RAYLIBGAME_CLIFF_FIELD");
#endif
    ASSERT_TRUE(c.ready());
    for (int g = 0; g < c.flowCells(); ++g) ASSERT_EQ((int)c.bandAt(c.flowDir(g)).strength, 0) << "the pass ran with the switch off";
    EXPECT_NE(keyOff, ErosionParamsKey(p)) << "the switch off must mix into the params key (its own cache)";
}

namespace {
    // #2530: a 40 m scarp across x = 0 over a sea in the south (the routing's outlets); every bed resistant.
    float ScarpHeight(Vector3 d, float) {
        return 30.0f + 20.0f * d.y * d.y + 20.0f * ValueNoise(Vector3Scale(d, 9.0f), 7u) + 40.0f * std::clamp(d.x * 40.0f, 0.0f, 1.0f) - 500.0f * std::max(0.0f, -0.2f - d.y);
    }
    void SetRetreat(const char* v) {
#ifdef _WIN32
        _putenv_s("RAYLIBGAME_CLIFF_RETREAT", v ? v : "");
#else
        if (v) setenv("RAYLIBGAME_CLIFF_RETREAT", v, 1); else unsetenv("RAYLIBGAME_CLIFF_RETREAT");
#endif
    }
    StrataColumn Hard(Vector3, float) { StrataColumn c; c.hardShare = 255; return c; }
}

TEST(ErosionBake, CliffRetreatOffChangesNothingOnBakesAndReloads) {
    const float R = 3000.0f;
    const ErosionParams p;
    SetRetreat(nullptr);
    PlanetErosion off;
    off.build(ScarpHeight, R, 5u, p, 2, Hard);
    const uint64_t keyOff = ErosionParamsKey(p);
    SetRetreat("0");
    EXPECT_EQ(ErosionParamsKey(p), keyOff);
    SetRetreat("1");
    const uint64_t keyOn = ErosionParamsKey(p);
    PlanetErosion on, again;
    on.build(ScarpHeight, R, 5u, p, 2, Hard);
    again.build(ScarpHeight, R, 5u, p, 3, Hard);
    SetRetreat(nullptr);
    ASSERT_TRUE(off.ready() && on.ready());
    EXPECT_NE(keyOn, keyOff) << "the switch must mix into the params key";
    EXPECT_TRUE(off.retreatCells().empty());
    ASSERT_FALSE(on.retreatCells().empty()) << "no front on a capped scarp";
    EXPECT_EQ(on.hash(), again.hash()) << "the front depends on the thread count";
    EXPECT_NE(on.hash(), off.hash());

    int lowered = 0;
    for (const auto& q : on.retreatCells()) {
        const Vector3 d = on.flowDir(q.cell);
        const float h = on.flowHeight(q.cell);
        EXPECT_EQ(off.retreatAt(d, h, 1.0f).share, 0.0f);
        const PlanetErosion::Retreat r = on.retreatAt(d, h, 1.0f);
        if (r.share > 0.99f && h - r.floor > 4.0f) ++lowered;
    }
    EXPECT_GT(lowered, 0) << "no cell drops behind the line";

    const std::string path = ::testing::TempDir() + "test-2530.erosion";
    ASSERT_TRUE(on.save(path));
    PlanetErosion c;
    ASSERT_TRUE(c.load(path, R, 5u, keyOn)) << ErosionCacheRejectReason();
    std::remove(path.c_str());
    EXPECT_EQ(c.hash(), on.hash());
    ASSERT_EQ(c.retreatCells().size(), on.retreatCells().size());
    for (const auto& q : on.retreatCells()) {
        const Vector3 d = on.flowDir(q.cell);
        const PlanetErosion::Retreat a = on.retreatAt(d, 90.0f, 1.0f), b = c.retreatAt(d, 90.0f, 1.0f);
        ASSERT_EQ(a.share, b.share);
        ASSERT_EQ(a.floor, b.floor);
    }
}

TEST(ErosionBake, AbortStopsTheBakeAndWritesNoCache) {
    const float R = 3000.0f;
    const ErosionParams p;
    std::atomic<int> calls{ 0 };
    int abortAt = 0;
    auto height = [&](Vector3 d, float) {
        if (calls.fetch_add(1) + 1 == abortAt) PlanetErosion_RequestAbort();
        const float dc = Vector3Distance(d, Vector3{ 0.0f, 0.6f, 0.8f });
        const float crater = 120.0f * std::max(0.0f, 1.0f - dc / 0.3f) - 250.0f * std::clamp((0.6f - dc) / 0.2f, 0.0f, 1.0f); // (on a plateau)
        const float sea = 500.0f * std::max(0.0f, -0.2f - d.y); // the south under the sea: the routing's outlets
        return 80.0f + 250.0f * d.y * d.y + 90.0f * ValueNoise(Vector3Scale(d, 9.0f), 7u) - 45.0f - crater - sea;
    };
    const int N = std::max(16, (int)lroundf(R * PI * 0.5f / p.cell));
    const int coarseCalls = 6 * N * N;
    std::string path = ::testing::TempDir() + "test-2279.erosion";
    std::remove(path.c_str());
    auto cached = [&path] { FILE* f = fopen(path.c_str(), "rb"); if (f) fclose(f); return f != nullptr; }; // closed again: an open handle blocks the remove on Windows
    // Case A (abort in the coarse pass):
    {
        PlanetErosion b;
        PlanetErosion_ResetAbort();
        abortAt = 1;
        b.build(height, R, 5u, p, 2);
        EXPECT_TRUE(PlanetErosion_Aborted());
        EXPECT_FALSE(b.ready());
        EXPECT_FALSE(b.save(path));
        EXPECT_FALSE(cached());
    }
    // Case B (abort during the faces):
    {
        PlanetErosion b;
        PlanetErosion_ResetAbort();
        calls = 0;
        abortAt = coarseCalls + 1;
        b.build(height, R, 5u, p, 2);
        EXPECT_TRUE(PlanetErosion_Aborted());
        EXPECT_FALSE(b.ready());
        EXPECT_FALSE(b.save(path));
        EXPECT_FALSE(cached());
    }
    // Case C (a bake after a reset completes):
    {
        PlanetErosion b;
        PlanetErosion_ResetAbort();
        abortAt = -1;
        b.build(height, R, 5u, p, 2);
        ASSERT_TRUE(b.ready());
        ASSERT_TRUE(b.save(path));
        EXPECT_TRUE(cached());
        std::remove(path.c_str());
    }
    PlanetErosion_ResetAbort();
}

// #2300: the biome pond share (#1990) is applied inside the bake (#2526) and then the bake is saved. The hash covers
// the ponds, so a trim that kept the build's hash wrote a cache its own load refused: every start baked again (minutes).
TEST(ErosionBake, CacheLoadsAfterThePondTrim) {
    const float R = 3000.0f;
    const ErosionParams p;
    PlanetErosion b;
    // Bumpy land (noise ~170 m across, 80 m tall) whose small basins the refinement leaves closed, as ponds (5 of them);
    // the sea in the south gives the routing its outlets (with none it floods nothing).
    size_t seen = 0;
    int k = 0;
    b.build([](Vector3 d, float) { return 60.0f + 80.0f * ValueNoise(Vector3Scale(d, 18.0f), 3u) + 20.0f * ValueNoise(Vector3Scale(d, 3.0f), 9u) - 500.0f * std::max(0.0f, -0.2f - d.y); }, R, 7u, p, 2, StrataFn(), [&](const PlanetErosion::Pond&) { ++seen; return (k++ & 1) == 0; });
    ASSERT_TRUE(b.ready());
    ASSERT_GE(seen, 2u) << "the test planet needs ponds to trim";
    ASSERT_LT(b.ponds().size(), seen);
    const std::string path = ::testing::TempDir() + "test-2300.erosion";
    ASSERT_TRUE(b.save(path));
    PlanetErosion c;
    const bool loaded = c.load(path, R, 7u, ErosionParamsKey(p));
    std::remove(path.c_str());
    ASSERT_TRUE(loaded) << "the cache was refused: " << ErosionCacheRejectReason();
    EXPECT_EQ(c.hash(), b.hash());
    EXPECT_EQ(c.ponds().size(), b.ponds().size());
}

TEST(ErosionBake, PeekKeyReadsTheBakeKeyAndSeed) {
    const std::string path = ::testing::TempDir() + "test-4787.erosion";
    // Write a fake ERO9 file: magic, key (8), N+NF+FM+fineMetres+R (20 bytes), seed (4), hash (8)
    FILE* f = fopen(path.c_str(), "wb");
    ASSERT_NE(f, nullptr);
    fwrite("ERO9", 1, 4, f);
    uint64_t k = 0x0102030405060708ULL; fwrite(&k, sizeof(k), 1, f);
    // 20 zero bytes (N, NF, FM, fineMetres, R)
    char zeros[20] = {}; fwrite(zeros, 1, 20, f);
    unsigned s = 2554u; fwrite(&s, sizeof(s), 1, f);
    uint64_t h = 0xAABBULL; fwrite(&h, sizeof(h), 1, f);
    fclose(f);
    // PeekKey should read the key and seed
    uint64_t key = 0; unsigned seed = 0;
    EXPECT_TRUE(PlanetErosion::PeekKey(path, key, seed));
    EXPECT_EQ(key, 0x0102030405060708ULL);
    EXPECT_EQ(seed, 2554u);
    // PeekHash should read the hash
    uint64_t hash = 0;
    EXPECT_TRUE(PlanetErosion::PeekHash(path, hash));
    EXPECT_EQ(hash, 0xAABBULL);
    // Rewrite with ERO8 magic - PeekKey should fail
    f = fopen(path.c_str(), "wb");
    ASSERT_NE(f, nullptr);
    fwrite("ERO8", 1, 4, f);
    fclose(f);
    EXPECT_FALSE(PlanetErosion::PeekKey(path, key, seed));
    std::remove(path.c_str());
}

// #2524: the detail a river's corridor keeps - none on the valley floor or in the water and its bank, all from the rim.
TEST(ErosionBake, ValleyDetailFollowsTheCorridor) {
    for (float n : { -1.0f, 0.0f, 1.0f }) {
        const PlanetErosion::ValleyNoise vn{ n, 0.0f, n };
        const PlanetErosion::ValleyShape s1 = PlanetErosion::valleyShape(1.0f, vn), s40 = PlanetErosion::valleyShape(40.0f, vn);
        // A 1 m stream: a 44 m valley (x 0.7 .. 1.3), its floor 8-32% of that and no less than the water and its bank.
        const float W = 44.0f * (1.0f + 0.3f * n), floor = std::max((0.2f + 0.12f * n) * W, 1.05f + 3.0f);
        EXPECT_EQ(PlanetErosion::valleyDetail(0.0f, 1.0f, s1), 0.0f);
        EXPECT_EQ(PlanetErosion::valleyDetail(floor - 0.1f, 1.0f, s1), 0.0f);
        EXPECT_GT(PlanetErosion::valleyDetail(floor + 2.0f, 1.0f, s1), 0.0f);
        EXPECT_EQ(PlanetErosion::valleyDetail(std::max(W, floor + 40.0f), 1.0f, s1), 1.0f);
        float last = 0.0f;
        for (float d = 0.0f; d < 180.0f; d += 1.0f) { const float k = PlanetErosion::valleyDetail(d, 1.0f, s1); EXPECT_GE(k, last); EXPECT_LE(k - last, 0.05f) << "a step in the detail at " << d << " m"; last = k; }
        // A 40 m river and a 60 m plunge pool: nothing out to the water's edge and the 3 m of bank, then a ramp of 40 m or more.
        EXPECT_EQ(PlanetErosion::valleyDetail(1.05f * 40.0f + 3.0f, 40.0f, s40), 0.0f);
        EXPECT_EQ(PlanetErosion::valleyDetail(1.05f * 60.0f + 3.0f, 60.0f, s40), 0.0f);
        EXPECT_LT(PlanetErosion::valleyDetail(1.05f * 60.0f + 23.0f, 60.0f, s40), 0.6f);
        EXPECT_EQ(PlanetErosion::valleyDetail(175.0f, 60.0f, s40), 1.0f);
    }
}

// #3550: the bounded inflater reads CompressData's output: stored, Huffman and match-heavy blocks, up to large buffers.
TEST(InflateSafe, RoundTripsCompressDataOutput) {
    for (int size : { 1, 100, 65536, 3 << 20, 40 << 20 }) {
        for (int kind = 0; kind < 3; ++kind) { // one byte repeated, a repeating pattern, noise (incompressible)
            if (kind == 2 && size > 65536) continue; // raylib 5.5 CompressData overruns its own buffer on MBs of noise (sdefl_flush)
            std::vector<unsigned char> raw((size_t)size);
            std::mt19937 rng((unsigned)size);
            for (size_t i = 0; i < raw.size(); ++i) raw[i] = kind == 0 ? 7 : kind == 1 ? (unsigned char)((i * 7) ^ (i >> 5)) : (unsigned char)rng();
            int cs = 0;
            unsigned char* c = CompressData(raw.data(), size, &cs);
            ASSERT_NE(c, nullptr);
            EXPECT_TRUE(PieceSizesSane(size, cs)) << size << " " << kind << " " << cs;
            std::vector<unsigned char> back;
            EXPECT_EQ(InflateChecked(c, cs, size, back), size) << size << " " << kind;
            EXPECT_TRUE(back == raw) << size << " " << kind;
            if (size > 1) { // over the cap, and cut short
                EXPECT_EQ(InflateChecked(c, cs, size - 1, back), -1) << size << " " << kind;
                EXPECT_EQ(InflateChecked(c, cs / 2, size, back), -1) << size << " " << kind;
                EXPECT_TRUE(back.empty());
            }
            MemFree(c);
        }
    }
}

// ---- Fuzz (#3526): a damaged run of deflated pieces (the erosion and river caches) is refused ----
// #3550: seed 35267 crashed raylib's DecompressData within these 2,000 inputs; InflateChecked is bounded at both ends.
#include "fuzz_util.h"
TEST(FuzzSaves, ErosionPieces_3550) {
    const std::string dir = UnitTest::ScratchDir();
    std::vector<unsigned char> raw(40000);
    for (size_t i = 0; i < raw.size(); ++i) raw[i] = (unsigned char)((i * 7) ^ (i >> 5));
    std::string seedBytes;
    { FILE* f = fopen((dir + "/seed.bin").c_str(), "wb"); ASSERT_NE(f, nullptr); WritePieces(f, raw); fclose(f); }
    if (FILE* f = fopen((dir + "/seed.bin").c_str(), "rb")) { char buf[4096]; size_t n; while ((n = fread(buf, 1, sizeof buf, f)) > 0) seedBytes.append(buf, n); fclose(f); }
    { FILE* f = fopen((dir + "/seed.bin").c_str(), "rb"); std::vector<unsigned char> back; EXPECT_TRUE(ReadPieces(f, back, raw.size())); EXPECT_EQ(back, raw); fclose(f); }
    Fuzz::RunFile("ReadPieces", dir, 2000, 35267, (size_t)64 << 20,
        [&](std::mt19937& rng) {
            std::vector<uint8_t> v(seedBytes.begin(), seedBytes.end());
            v = Fuzz::MutateBytes(v, rng);
            if (rng() % 4 == 0 && v.size() >= 8) { const uint32_t big[] = { 0x7FFFFFFFu, 0x40000000u, 0x10000000u }; const uint32_t x = big[rng() % 3]; memcpy(&v[(rng() & 1) ? 0 : 4], &x, 4); }
            return std::string(v.begin(), v.end());
        },
        [&](const std::string& path) {
            FILE* f = fopen(path.c_str(), "rb");
            if (!f) return;
            struct Close { FILE* f; ~Close() { fclose(f); } } closer{ f };
            std::vector<unsigned char> out;
            ReadPieces(f, out, raw.size());
        });
}

// #3677: the bake's filled levels. An independent priority flood over the stored heights agrees with every filled cell
// within a bound the flood's own jitter (5e-3 m per step, erosion.cpp:1267) and the grid's 0.1 m quantization (erosion.cpp:70)
// set. (#3850: the B faces' corner wear is not stored, so their levels used to flood the worn surface; they flood h0 now.)
TEST(ErosionLakes, FilledCellsMatchAnIndependentPriorityFlood) {
    const float R = 3000.0f;
    const ErosionParams p;
    PlanetErosion b;
    const Vector3 bowl = Vector3Normalize(Vector3{ 0.3f, 0.75f, -0.6f });
    const Vector3 east = Vector3Normalize(Vector3CrossProduct(Vector3{ 0.0f, 1.0f, 0.0f }, bowl));
    const Vector3 saddle = Vector3Normalize(Vector3Add(Vector3Scale(bowl, 0.9689f), Vector3Scale(east, 0.2474f)));
    b.build([&](Vector3 d, float) {
        float h = 60.0f + 80.0f * ValueNoise(Vector3Scale(d, 18.0f), 3u) + 20.0f * ValueNoise(Vector3Scale(d, 3.0f), 9u);
        h -= 500.0f * std::max(0.0f, -0.2f - d.y);
        h -= 60.0f * std::max(0.0f, 1.0f - Vector3Distance(d, bowl) / 0.25f);
        h -= 25.0f * std::max(0.0f, 1.0f - Vector3Distance(d, saddle) / 0.06f);
        return h;
    }, R, 7u, p, 2);
    ASSERT_TRUE(b.ready() && b.hasFlow());
    ASSERT_FALSE(b.filledCells().empty());

    const int G = b.flowCells();
    std::vector<float> h(G), refFill(G, 0.0f);
    std::vector<int> outlet(G, 0), recv(G, -1);
    std::vector<uint8_t> seen(G, 0), baked(G, 0);
    for (int g = 0; g < G; ++g) {
        h[g] = b.flowHeight(g);
        const Vector3 d = b.flowDir(g);
        outlet[g] = (h[g] <= 0.0f || (fabsf(d.y) > 0.86f && h[g] < 3.0f)) ? 1 : 0; // the sea rule, erosion.cpp:1221
    }
    // The reference: a plain priority flood over the stored heights, every outlet a seed, no jitter and no breach.
    std::priority_queue<std::pair<float, int>, std::vector<std::pair<float, int>>, std::greater<>> pq;
    int nb[8];
    for (int g = 0; g < G; ++g) if (outlet[g]) { refFill[g] = h[g]; seen[g] = 1; pq.emplace(h[g], g); }
    while (!pq.empty()) {
        const int c = pq.top().second; pq.pop();
        b.flowNeighbours(c, nb);
        for (int k = 0; k < 8; ++k) {
            const int o = nb[k];
            if (o < 0 || seen[o]) continue;
            seen[o] = 1;
            refFill[o] = std::max(h[o], refFill[c]);
            recv[o] = c;
            pq.emplace(refFill[o], o);
        }
    }
    // Per filled cell: W against the reference, and C, the hops back to an outlet along the reference receivers.
    float worstW = -1.0f, worstB = 0.0f, worstBake = 0.0f, worstRef = 0.0f;
    int worstCell = -1, worstC = 0;
    for (const auto& fc : b.filledCells()) {
        baked[fc.first] = 1;
        const float W = fabsf(fc.second - refFill[fc.first]);
        int C = 0;
        for (int c = fc.first; c >= 0 && !outlet[c] && C <= G; c = recv[c]) ++C; // capped at G + 1: a cycle never reaches an outlet
        C = std::min(C, G);
        const float bound = C * 5e-3f + 0.1f; // m: jitter at most 5e-3 m per step (erosion.cpp:1267), grid 0.1 m (erosion.cpp:70)
        EXPECT_LE(W, bound) << "cell " << fc.first << " bake " << fc.second << " ref " << refFill[fc.first] << " chain " << C;
        if (W > bound) { // the bound does not hold here: the cell's neighbours' stored heights, as the finding's context
            b.flowNeighbours(fc.first, nb);
            float lo = 1e30f, hi = -1e30f;
            for (int k = 0; k < 8; ++k) if (nb[k] >= 0) { lo = std::min(lo, h[nb[k]]); hi = std::max(hi, h[nb[k]]); }
            printf("ErosionLakes: cell %d stored h neighbours min %.3f max %.3f m: GENUINE FINDING\n", fc.first, lo, hi);
        }
        if (W > worstW) { worstW = W; worstB = bound; worstCell = fc.first; worstC = C; worstBake = fc.second; worstRef = refFill[fc.first]; }
    }
    printf("ErosionLakes: worst %.3f m cell %d bake %.3f ref %.3f chain %d bound %.3f\n", worstW, worstCell, worstBake, worstRef, worstC, worstB);
    // #3850 fixed: the per-cell bound holds for every filled cell; the worst was 0.997 m at cell 48973 (bound 0.245).
    // Dry-basin check: 8-neighbour components of cells that are not outlets, stand above the breached floor and the
    // reference fill sits above them by more than 0.1 m (<= 0.1 m: breached / sea floor). A basin whose whole span sits
    // under a baked cell is the bake's own work; the rest must still drain to an outlet inside kBreach (8 m,
    // erosion.cpp:1230).
    std::vector<char> basin(G, 0);
    int dry = 0;
    float deepest = 0.0f;
    for (int g = 0; g < G; ++g) {
        if (outlet[g] || h[g] <= 0.1f || refFill[g] - h[g] <= 0.05f) continue; // <= 0.1 m: breached / sea floor
        if (basin[g]) continue;
        std::vector<int> stack{ g }, cells;
        basin[g] = 1;
        for (size_t t = 0; t < stack.size(); ++t) {
            const int c = stack[t];
            cells.push_back(c);
            int nb[8];
            b.flowNeighbours(c, nb);
            for (int k = 0; k < 8; ++k) {
                const int o = nb[k];
                if (o < 0 || basin[o] || outlet[o] || h[o] <= 0.1f || refFill[o] - h[o] <= 0.05f) continue;
                basin[o] = 1;
                stack.push_back(o);
            }
        }
        float top = -1e30f, low = 1e30f;
        bool bakedCell = false;
        for (const int c : cells) {
            top = std::max(top, refFill[c]);
            low = std::min(low, h[c]);
            if (baked[c]) bakedCell = true;
        }
        if (bakedCell) continue; // the bake already breached this one
        const float depth = top - low;
        deepest = std::max(deepest, depth);
        if (depth > 8.25f) printf("ErosionLakes: dry basin at %d depth %.3f m (cap 8.25 = kBreach 8 + 0.25 margin): GENUINE FINDING\n", g, depth);
        EXPECT_LE(depth, 8.25f) << "basin depth " << depth;
        ++dry;
    }
    printf("ErosionLakes: %d dry basins (cap 8.25 m), deepest %.2f m\n", dry, deepest);
}

// The plain priority flood over the stored heights (no jitter, no breach) the dry-basin TEST (#3677) checks against:
// h and the sea-rule outlet flags (erosion.cpp:1221) come back filled in, refFill is the water level per cell (m).
static void LakeReferenceFlood(const PlanetErosion& b, std::vector<float>& h, std::vector<uint8_t>& outlet, std::vector<float>& refFill) {
    const int G = b.flowCells();
    h.assign(G, 0.0f);
    outlet.assign(G, 0);
    refFill.assign(G, 0.0f);
    for (int g = 0; g < G; ++g) {
        h[g] = b.flowHeight(g);
        const Vector3 d = b.flowDir(g);
        outlet[g] = (h[g] <= 0.0f || (fabsf(d.y) > 0.86f && h[g] < 3.0f)) ? 1 : 0; // the sea rule, erosion.cpp:1221
    }
    std::priority_queue<std::pair<float, int>, std::vector<std::pair<float, int>>, std::greater<>> pq;
    std::vector<uint8_t> seen(G, 0);
    int nb[8];
    for (int g = 0; g < G; ++g) if (outlet[g]) { refFill[g] = h[g]; seen[g] = 1; pq.emplace(h[g], g); }
    while (!pq.empty()) {
        const int c = pq.top().second; pq.pop();
        b.flowNeighbours(c, nb);
        for (int k = 0; k < 8; ++k) {
            const int o = nb[k];
            if (o < 0 || seen[o]) continue;
            seen[o] = 1;
            refFill[o] = std::max(h[o], refFill[c]);
            pq.emplace(refFill[o], o);
        }
    }
}

// #3677, #3850: the 5 m, 0.08-rad depression's catchment (~1.8e5 m^2) and pit cells (> 12) pass the pond rule's limits,
// so the bake breaches its rim (~5 m < kBreach 8 m, erosion.cpp:1230) instead of filling it; the stored breach cut
// drains it in the reference flood too. 0.15 m = partial 0.1 m-grid residue.
TEST(ErosionLakes, DryBasinFixtureStaysDryInBakeAndReference) {
    const float R = 3000.0f;
    const ErosionParams p;
    PlanetErosion b;
    const Vector3 pit = Vector3Normalize(Vector3{ -0.72f, 0.42f, 0.55f });
    const auto land = [&](Vector3 d, float) {
        float h = 60.0f + 80.0f * ValueNoise(Vector3Scale(d, 18.0f), 3u)
                     + 20.0f * ValueNoise(Vector3Scale(d, 3.0f), 9u);
        h -= 500.0f * std::max(0.0f, -0.2f - d.y);
        h -= 5.0f * std::max(0.0f, 1.0f - Vector3Distance(d, pit) / 0.08f);
        return h;
    };
    b.build(land, R, 7u, p, 2);
    ASSERT_TRUE(b.ready() && b.hasFlow());
    std::vector<float> h, refFill; std::vector<uint8_t> outlet;
    LakeReferenceFlood(b, h, outlet, refFill);
    std::vector<uint8_t> inPit(b.flowCells(), 0);
    int cells = 0, filledInPit = 0;
    for (int g = 0; g < b.flowCells(); ++g)
        if (Vector3Distance(b.flowDir(g), pit) <= 0.10f) { inPit[g] = 1; ++cells; }
    ASSERT_GT(cells, 30) << cells << " footprint cells";
    for (const auto& fc : b.filledCells()) if (inPit[fc.first]) ++filledInPit;
    float wet = 0.0f;
    for (int g = 0; g < b.flowCells(); ++g)
        if (inPit[g] && !outlet[g]) wet = std::max(wet, refFill[g] - h[g]);
    printf("ErosionLakes: dry basin: %d cells, %d filled, wet %.3f m\n", cells, filledInPit, wet);
    EXPECT_EQ(filledInPit, 0) << "bake filled the dry basin";
    EXPECT_LE(wet, 0.15f) << "reference lake in the fixture's basin";
}

// #4589: the fixture above (~5 m pit, under the 8 m cap) has its rim breached, so the bake logs the breach's
// length in its own category: at debug level at least one ErosionBreach line must appear.
TEST(ErosionLakes, BreachLogsItsLengthAtDebugLevel) {
    const LogLevel was = Log_Level();
    Log_SetLevel(LogLevel::Debug);
    const int before = Log_LinesIn("ErosionBreach");
    const float R = 3000.0f;
    const ErosionParams p;
    PlanetErosion b;
    const Vector3 pit = Vector3Normalize(Vector3{ -0.72f, 0.42f, 0.55f });
    const auto land = [&](Vector3 d, float) {
        float h = 60.0f + 80.0f * ValueNoise(Vector3Scale(d, 18.0f), 3u)
                 + 20.0f * ValueNoise(Vector3Scale(d, 3.0f), 9u);
        h -= 500.0f * std::max(0.0f, -0.2f - d.y);
        h -= 5.0f * std::max(0.0f, 1.0f - Vector3Distance(d, pit) / 0.08f);
        return h;
    };
    b.build(land, R, 7u, p, 2);
    Log_SetLevel(was);
    ASSERT_TRUE(b.ready() && b.hasFlow());
    EXPECT_GT(Log_LinesIn("ErosionBreach") - before, 0) << "no breach length logged at debug level (#4589)";
}

// #2516 step 2: the write-back on a small grid. A river down column 20 with a 150 m step: its floor moves at most
// kLimit, never runs uphill, the banks follow at 30 degrees and ground far off stays.
TEST(RiverFloor, WriteBackStaysInsideItsLimitAndItsCorridor) {
    constexpr int W = 41;
    constexpr float R = 60000.0f;
    std::vector<float> h(W * W), area(W * W, 0.0f);
    std::vector<int> recv(W * W, -1);
    std::vector<uint8_t> outlet(W * W, 0);
    for (int y = 0; y < W; ++y)
        for (int x = 0; x < W; ++x) {
            const int g = y * W + x;
            h[g] = 10.0f + 0.5f * y + (y >= 20 ? 150.0f : 0.0f) + 1.0f * std::abs(x - 20);
            if (y == 0) outlet[g] = 1; else recv[g] = g - W;
            if (y > 0 && x == 20) area[g] = 2.0e6f;
        }
    const std::vector<float> before = h, hf = h;
    auto nbs = [](int g, int out[8]) {
        static const int dx[8] = { 1, -1, 0, 0, 1, 1, -1, -1 }, dy[8] = { 0, 0, 1, -1, 1, -1, 1, -1 };
        for (int k = 0; k < 8; ++k) {
            const int x = g % W + dx[k], y = g / W + dy[k];
            out[k] = x >= 0 && y >= 0 && x < W && y < W ? y * W + x : -1;
        }
    };
    auto dir = [](int g) { return Vector3Normalize(Vector3{ (g % W) * 50.0f / R, 1.0f, (g / W) * 50.0f / R }); };
    std::vector<float> floor;
    std::vector<uint8_t> held;
    std::vector<float> keep;
    const riverfloor::Stats st = riverfloor::WriteBack(h, hf, area, recv, outlet, {}, nbs, dir, R, floor, held, keep);
    EXPECT_EQ(st.nodes, W - 1);
    EXPECT_EQ(st.uphill, 0);
    EXPECT_GT(st.lowered + st.raised, 10) << "the step must move";
    for (int g = 0; g < W * W; ++g) EXPECT_LE(std::fabs(h[g] - before[g]), riverfloor::kLimit + 1e-3f) << g;
    for (int y = 3; y < W; ++y) EXPECT_GE(h[y * W + 20], h[(y - 1) * W + 20] - 1e-3f) << y;
    for (int y = 0; y < W; ++y) { EXPECT_EQ(h[y * W], before[y * W]) << y; EXPECT_EQ(h[y * W + W - 1], before[y * W + W - 1]) << y; }
}

// #2516 step 2: a straight river (150 x 5 cells of 50 m), every river cell cut 1 m but one cut 40 m. The large cut fades
// out of its own cell; it does not run along the river into banks far from it.
TEST(RiverFloor, ACellsMoveFadesAlongTheRiverToo) {
    constexpr int W = 150, H = 5, G = W * H, kDeep = 100;
    constexpr float R = 60000.0f;
    std::vector<float> h(G), hf(G), area(G, 0.0f), floor, keep;
    std::vector<int> recv(G, -1);
    std::vector<uint8_t> outlet(G, 0), ponds, held;
    for (int j = 0; j < H; ++j)
        for (int i = 0; i < W; ++i) {
            const int g = j * W + i;
            const float level = 10.0f + 0.5f * i;
            h[g] = hf[g] = level + 60.0f;
            if (j == 2) { hf[g] = level; h[g] = level + (i == kDeep ? 40.0f : 1.0f); area[g] = 5.0e6f; recv[g] = i ? g - 1 : -1; outlet[g] = i == 0; }
        }
    const std::vector<float> before = h;
    auto nbs = [](int g, int out[8]) {
        static const int dx[8] = { 1, -1, 0, 0, 1, 1, -1, -1 }, dy[8] = { 0, 0, 1, -1, 1, -1, 1, -1 };
        for (int k = 0; k < 8; ++k) {
            const int x = g % W + dx[k], y = g / W + dy[k];
            out[k] = x >= 0 && y >= 0 && x < W && y < H ? y * W + x : -1;
        }
    };
    auto dir = [](int g) { return Vector3Normalize(Vector3{ 1.0f, (g / W) * 50.0f / R, (g % W) * 50.0f / R }); };
    riverfloor::WriteBack(h, hf, area, recv, outlet, ponds, nbs, dir, R, floor, held, keep);
    auto cut = [&](int i, int j) { return before[j * W + i] - h[j * W + i]; };
    EXPECT_NEAR(cut(kDeep, 2), 40.0f, 0.25f); // the solved floor is not exactly the levels given
    EXPECT_NEAR(cut(kDeep, 3), 40.0f, 0.25f) << "whole on the cells beside its own";
    for (int i = 2; i < W; ++i) {
        if (i != kDeep) { EXPECT_NEAR(cut(i, 2), 1.0f, 0.25f) << i; }
        // 40 m fading at kSide per m is under 1 m by two cells off (50 m each); the cells beside the deep one take it whole.
        if (std::abs(i - kDeep) >= 3) for (int j : { 0, 1, 3, 4 }) EXPECT_LE(cut(i, j), 1.1f) << i << "," << j;
    }
}

// #2516 step 2: a lake and a pond beside a river that moves. Their ground and level stay, no ring ground is raised above the
// water or cut under it, and no new water wall stands beside them.
TEST(RiverFloor, HeldWaterKeepsItsGroundAndLevel) {
    constexpr int W = 41;
    constexpr float R = 60000.0f;
    std::vector<float> ground(W * W), area(W * W, 0.0f);
    std::vector<int> recv(W * W, -1);
    std::vector<uint8_t> outlet(W * W, 0), ponds(W * W, 0);
    for (int y = 0; y < W; ++y)
        for (int x = 0; x < W; ++x) {
            const int g = y * W + x;
            ground[g] = 10.0f + 0.5f * y + (y >= 20 ? 150.0f : 0.0f) + 1.0f * std::abs(x - 20);
            if (x >= 23 && x <= 25 && y >= 25 && y <= 27) ground[g] = 168.0f; // the lake: its rim's lowest is 174 m
            if (x == 17 && y == 30) { ground[g] -= 1.0f; ponds[g] = 1; }
            if (y == 0) outlet[g] = 1; else recv[g] = g - W;
            if (y > 0 && x == 20) area[g] = 2.0e6f;
        }
    auto nbs = [](int g, int out[8]) {
        static const int dx[8] = { 1, -1, 0, 0, 1, 1, -1, -1 }, dy[8] = { 0, 0, 1, -1, 1, -1, 1, -1 };
        for (int k = 0; k < 8; ++k) {
            const int x = g % W + dx[k], y = g / W + dy[k];
            out[k] = x >= 0 && y >= 0 && x < W && y < W ? y * W + x : -1;
        }
    };
    auto dir = [](int g) { return Vector3Normalize(Vector3{ (g % W) * 50.0f / R, 1.0f, (g / W) * 50.0f / R }); };
    auto flood = [&](const std::vector<float>& over, const std::vector<uint8_t>* pin, const std::vector<float>* at, std::vector<float>& out) {
        std::priority_queue<std::pair<float, int>, std::vector<std::pair<float, int>>, std::greater<std::pair<float, int>>> q;
        std::vector<uint8_t> seen(W * W, 0);
        out.assign(W * W, 0.0f);
        for (int g = 0; g < W * W; ++g)
            if (outlet[g] || (pin && (*pin)[g])) { out[g] = outlet[g] ? over[g] : (*at)[g]; seen[g] = 1; q.push({ out[g], g }); }
        int nb[8];
        while (!q.empty()) {
            const int c = q.top().second;
            q.pop();
            nbs(c, nb);
            for (int o : nb)
                if (o >= 0 && !seen[o]) { seen[o] = 1; out[o] = std::max(over[o], out[c] + 1e-3f); q.push({ out[o], o }); }
        }
    };
    const std::vector<float> before = ground;
    std::vector<float> floor, oldLevel, level;
    std::vector<uint8_t> held;
    const riverfloor::Stats st = riverfloor::Apply(ground, area, recv, outlet, ponds, nbs, dir, R, flood, floor, held, oldLevel, level);
    ASSERT_EQ(st.lakeCells, 9);
    EXPECT_EQ(st.pondCells, 1);
    EXPECT_GT(st.lowered, 10) << "the river beside the lake must move";
    EXPECT_EQ(st.rimRaised, 0);
    EXPECT_LE(st.wallsNew, st.wallsOld);
    int nb[8];
    for (int g = 0; g < W * W; ++g) {
        if (!held[g]) continue;
        EXPECT_EQ(ground[g], before[g]) << g;
        EXPECT_EQ(level[g], oldLevel[g]) << g;
        nbs(g, nb);
        for (int o : nb) {
            if (o < 0 || held[o]) continue;
            EXPECT_GE(ground[o], std::min(before[o], oldLevel[g]) - 1e-3f) << o;
            EXPECT_LE(ground[o], std::max(before[o], oldLevel[g]) + 1e-3f) << o;
        }
    }
}

// #2516 step 2: settling fills a new hollow back to its old depth, leaves held water, and never raises ring ground above its
// water, where a flood standing higher than the lake would.
TEST(RiverFloor, SettlingStopsAtTheShore) {
    // 0: a new hollow; 1: an old 1 m hollow deepened; 2: held; 3: ring ground under the water; 4: ring ground above it.
    const std::vector<float> old = { 20, 9, 5, 9, 12 }, oldLevel = { 20, 10, 10, 9, 12 }, level = { 25, 14, 14, 14, 14 };
    std::vector<float> ground = { 18, 6, 5, 9, 12 };
    const std::vector<uint8_t> outlet(5, 0), held = { 0, 0, 1, 0, 0 };
    const std::vector<float> keep = { -1e30f, -1e30f, 1e30f, 10.0f + riverfloor::kShore, 10.0f + riverfloor::kShore };
    EXPECT_EQ(riverfloor::Settle(ground, level, old, oldLevel, outlet, held, keep), 3);
    EXPECT_FLOAT_EQ(ground[0], 25.0f);
    EXPECT_FLOAT_EQ(ground[1], 13.0f);
    EXPECT_FLOAT_EQ(ground[2], 5.0f);
    EXPECT_FLOAT_EQ(ground[3], 10.0f);
    EXPECT_FLOAT_EQ(ground[4], 12.0f);
}

// #2516 step 2: the switch bakes its own cache; off, the key is the one without it, and nothing is logged.
TEST(RiverFloor, SwitchBakesItsOwnCache) {
    const float R = 3000.0f;
    const ErosionParams p;
    auto set = [](bool on) {
#ifdef _WIN32
        _putenv(on ? "RAYLIBGAME_RIVER_FLOOR=1" : "RAYLIBGAME_RIVER_FLOOR=");
#else
        if (on) setenv("RAYLIBGAME_RIVER_FLOOR", "1", 1); else unsetenv("RAYLIBGAME_RIVER_FLOOR");
#endif
    };
    auto land = [](Vector3 d, float) {
        float h = 80.0f + 250.0f * ValueNoise(Vector3Scale(d, 7.0f), 3u) + 40.0f * ValueNoise(Vector3Scale(d, 25.0f), 9u);
        return h - 500.0f * std::max(0.0f, -0.2f - d.y);
    };
    set(false);
    const uint64_t keyOff = ErosionParamsKey(p);
    PlanetErosion off, on, on1;
    off.build(land, R, 7u, p, 2);
    set(true);
    const uint64_t keyOn = ErosionParamsKey(p);
    on.build(land, R, 7u, p, 2);
    on1.build(land, R, 7u, p, 7); // another thread count
    const std::string path = "riverfloor_2516.tmp";
    const bool saved = on.save(path);
    PlanetErosion again;
    const bool loaded = again.load(path, R, 7u, keyOn);
    const bool wrongKey = PlanetErosion().load(path, R, 7u, keyOff);
    set(false);
    remove(path.c_str());
    ASSERT_TRUE(off.ready() && on.ready() && on.hasFlow());
    EXPECT_NE(keyOn, keyOff);
    EXPECT_EQ(ErosionParamsKey(p), keyOff);
    EXPECT_TRUE(off.floorProfile.empty());
    EXPECT_FALSE(on.floorProfile.empty());
    EXPECT_NE(on.hash(), off.hash());
    int otherCourse = 0; // every river keeps its course: the receivers and drainage are the switch-off ones
    for (int g = 0; g < off.flowCells(); ++g) otherCourse += off.flowReceiver(g) != on.flowReceiver(g) || off.flowArea(g) != on.flowArea(g);
    EXPECT_EQ(otherCourse, 0);
    EXPECT_EQ(on.ponds().size(), off.ponds().size());
    EXPECT_TRUE(saved && loaded) << ErosionCacheRejectReason();
    EXPECT_EQ(again.hash(), on.hash());
    EXPECT_EQ(on1.hash(), on.hash());
    EXPECT_EQ(on1.filledCells(), on.filledCells());
    // Lakes: every cell standing deep under water with the switch off (so in a lake) keeps its ground and level, and no
    // new deep water stands anywhere.
    std::map<int, float> was(off.filledCells().begin(), off.filledCells().end()), now(on.filledCells().begin(), on.filledCells().end());
    int lakeCells = 0, lakeBad = 0, newDeep = 0;
    for (const auto& [g, level] : was) {
        if (level <= 1.25f || level - off.flowHeight(g) <= riverfloor::kLakeDepth + 0.25f) continue;
        ++lakeCells;
        lakeBad += !now.count(g) || std::fabs(now[g] - level) > 0.5f || std::fabs(on.flowHeight(g) - off.flowHeight(g)) > 0.15f;
    }
    for (const auto& [g, level] : now) newDeep += !was.count(g) && level - on.flowHeight(g) > riverfloor::kLakeDepth + 0.25f;
    EXPECT_GT(lakeCells, 0);
    EXPECT_EQ(lakeBad, 0);
    EXPECT_EQ(newDeep, 0);
    EXPECT_FALSE(wrongKey);
    printf("%s\n", on.floorProfile.c_str());
}

// #2526 step 5c: the bake's lakes stand at their spill height - the lowest ground on their rim - so a plain flood's
// level of a depression is that spill height, and the network (RAYLIBGAME_LAKE_SPILL=1) agrees with it. Bound = the
// flood's jitter (at most 5e-3 m per step, erosion.cpp:1267) x the hops C from the deepest cell to an outlet, plus
// 0.15 m of partial 0.1 m-grid residue (the dry-basin test's margin).
TEST(ErosionLakes, BakeLakeLevelsStandAtTheReferenceSpill) {
    const float R = 3000.0f;
    const ErosionParams p;
    PlanetErosion b;
    const Vector3 bowl = Vector3Normalize(Vector3{ 0.3f, 0.75f, -0.6f });
    const Vector3 east = Vector3Normalize(Vector3CrossProduct(Vector3{ 0.0f, 1.0f, 0.0f }, bowl));
    const Vector3 saddle = Vector3Normalize(Vector3Add(Vector3Scale(bowl, 0.9689f), Vector3Scale(east, 0.2474f)));
    b.build([&](Vector3 d, float) {
        float h = 60.0f + 80.0f * ValueNoise(Vector3Scale(d, 18.0f), 3u) + 20.0f * ValueNoise(Vector3Scale(d, 3.0f), 9u);
        h -= 500.0f * std::max(0.0f, -0.2f - d.y);
        h -= 60.0f * std::max(0.0f, 1.0f - Vector3Distance(d, bowl) / 0.25f);
        h -= 25.0f * std::max(0.0f, 1.0f - Vector3Distance(d, saddle) / 0.06f);
        return h;
    }, R, 7u, p, 2);
    ASSERT_TRUE(b.ready() && b.hasFlow());

    std::vector<float> h, refFill; std::vector<uint8_t> outlet;
    LakeReferenceFlood(b, h, outlet, refFill);
    // The reference's depressions: 8-neighbour components of the cells that are not outlets and stand more than 0.05 m
    // under the reference fill - the bake's own fill threshold (erosion.cpp:1253). `comp` marks the cells of the
    // component being walked, so a rim neighbour is ground the component does not hold.
    const int G = b.flowCells();
    std::vector<uint8_t> inDep(G, 0), comp(G, 0);
    for (int g = 0; g < G; ++g) if (!outlet[g] && refFill[g] - h[g] > 0.05f) inDep[g] = 1;
    int nb[8];
    struct Depression { float refLevel, spill; int deepest, chain; }; // m, m, cell, hops to an outlet
    std::vector<Depression> deps;
    for (int g = 0; g < G; ++g) {
        if (!inDep[g]) continue;
        std::vector<int> stack{ g }, cells;
        inDep[g] = 0;
        for (size_t t = 0; t < stack.size(); ++t) {
            const int c = stack[t];
            cells.push_back(c);
            b.flowNeighbours(c, nb);
            for (int k = 0; k < 8; ++k) {
                const int o = nb[k];
                if (o < 0 || !inDep[o]) continue;
                inDep[o] = 0;
                stack.push_back(o);
            }
        }
        for (const int c : cells) comp[c] = 1;
        float lowest = 1e30f, refLevel = -1e30f, spill = 1e30f;
        int deepest = cells[0];
        for (const int c : cells) {
            if (h[c] < h[deepest]) deepest = c;
            lowest = std::min(lowest, h[c]);           // the basin's own floor, m
            refLevel = std::max(refLevel, refFill[c]); // the water's level in a plain flood, m
            b.flowNeighbours(c, nb);
            for (int k = 0; k < 8; ++k) { // ground off the component: the rim it spills over
                const int o = nb[k];
                if (o >= 0 && !comp[o]) spill = std::min(spill, h[o]);
            }
        }
        for (const int c : cells) comp[c] = 0;
        // C: the hops from the deepest cell to an outlet along the bake's receivers.
        int C = 0;
        for (int c = deepest; c >= 0 && !outlet[c] && C <= G; c = b.flowReceiver(c)) ++C;
        C = std::min(C, G);
        // The bake's lake filter (rivers.cpp:717): deeper than params.lakeDepth (0.25 m of margin) and above 1.0 m
        // (1.25 m of spill here: the lowest ground off the component, the rim it spills over).
        if (spill - lowest <= RiverNetwork::Params{}.lakeDepth + 0.25f || spill <= 1.25f) continue;
        deps.push_back(Depression{ refLevel, spill, deepest, C });
    }
    ASSERT_TRUE(!deps.empty()) << "no qualifying reference depression";
    for (const auto& d : deps) {
        // In a plain flood the water level of a depression is its spill height: the fill's 0.05 m of slack, + 0.01 m.
        EXPECT_NEAR(d.refLevel, d.spill, 0.06f) << "cell " << d.deepest;
    }
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_LAKE_SPILL", "1");
#else
    setenv("RAYLIBGAME_LAKE_SPILL", "1", 1);
#endif
    RiverNetwork net(b, R, RiverNetwork::Params{});
#ifdef _WIN32
    _putenv("RAYLIBGAME_LAKE_SPILL=");
#else
    unsetenv("RAYLIBGAME_LAKE_SPILL");
#endif
    for (const auto& d : deps) {
        float level = 0.0f, outside = 0.0f; int id = -1;
        ASSERT_TRUE(net.lakeAt(b.flowDir(d.deepest), level, outside, id)) << "the reference depression is no bake lake";
        EXPECT_NEAR(level, d.spill, d.chain * 5e-3f + 0.15f) << "cell " << d.deepest << " bake " << level << " ref " << d.spill << " chain " << d.chain;
    }
}
#endif
