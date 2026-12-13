#include "caveislands.h"
#include "voxel.h"
#include "utils/cputhreads.h" // (#4052) CpuThreads(): one cap for every thread pool

#include <raymath.h>
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <thread>
#include <vector>

namespace {
struct BoxResult { long long pieces = 0, volume = 0, largest = 0; };

// (#2070 step 3) The middle and deep bands add rooms within reach (chambers 250-500 m down, the caverns 500 m+): the
// budgets are per room, so the nearest kMaxChambers / kMaxCaverns are measured (by distance along the ground from the
// start), and the time stays near what it was. rad (optional) is kept in the same order.
constexpr size_t kMaxChambers = 30, kMaxCaverns = 6;
void KeepNearest(const PlanetField& pf, Vector3 home, size_t n, std::vector<Vector3>& at, std::vector<float>* rad) {
    std::vector<size_t> order(at.size());
    for (size_t i = 0; i < order.size(); ++i) order[i] = i;
    auto away = [&](size_t i) { return Vector3Distance(Vector3Scale(Vector3Normalize(at[i]), pf.radius), Vector3Scale(home, pf.radius)); };
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return away(a) < away(b); });
    if (order.size() > n) order.resize(n);
    std::vector<Vector3> at2; std::vector<float> rad2;
    for (size_t i : order) { at2.push_back(at[i]); if (rad) rad2.push_back((*rad)[i]); }
    at.swap(at2);
    if (rad) rad->swap(rad2);
}

// (#2025) A chamber's split: floorOff / ceilOff are the floor plane and the dome top, m from the centre along up
// (the carve's floorCut puts the floor 0.4 r flat below the axis, the dome tops near +r flat), segs the cave
// segments reaching a +-96 m box around the centre (PlanetField::blockCaveSegs, 24 floats each, the list the GPU gets).
struct ChamberSplit {
    bool found = false;
    float floorOff = 0.0f, ceilOff = 0.0f;
    std::vector<float> segs;
    long long fb[7] = {}, cb[7] = {}, feat[5] = {};
};
// The kind-3 segment whose midpoint is c is this chamber's bore: e[3] = r, e[11] = flat.
ChamberSplit ChamberSplitFor(const PlanetField& pf, Vector3 c) {
    ChamberSplit sp;
    pf.blockCaveSegs(Vector3SubtractValue(c, 96.0f), 192.0f, 2, 1.0f, sp.segs, INT32_MAX);
    for (size_t s = 0; s + 24 <= sp.segs.size(); s += 24) {
        const float* e = &sp.segs[s];
        if ((int)e[15] != 3) continue;
        Vector3 mid{ 0.5f * (e[0] + e[4]), 0.5f * (e[1] + e[5]), 0.5f * (e[2] + e[6]) };
        if (Vector3Distance(mid, c) > 1.0f) continue;
        sp.floorOff = -0.4f * e[3] * e[11];
        sp.ceilOff = e[3] * e[11];
        sp.found = true;
        break;
    }
    return sp;
}
// (#2025) The category of the segment nearest p by the carve's flattened distance (offset from its axis a->b, height along up
// over flat, minus the radius there); ties keep the gather's order. 0 boulder, 1 column (kind 2, >= 4 m, equal ends; a tapered
// spike is a boulder), 2 sheet slab, 3 tunnel wall (kind 0/1), 4 other (chamber/cavern wall, geode, fissure, nothing near).
int FeatureAt(const std::vector<float>& segs, Vector3 p) {
    int best = 4; float bestD = 1e30f;
    for (size_t s = 0; s + 24 <= segs.size(); s += 24) {
        const float* e = &segs[s];
        Vector3 ab{ e[4] - e[0], e[5] - e[1], e[6] - e[2] }, ap{ p.x - e[0], p.y - e[1], p.z - e[2] }, u{ e[8], e[9], e[10] };
        float ra = e[3], rb = e[7], flat = std::max(e[11], 0.05f), den = Vector3DotProduct(ab, ab);
        float t = den > 1e-6f ? std::clamp(Vector3DotProduct(ap, ab) / den, 0.0f, 1.0f) : 0.0f;
        Vector3 rad = Vector3Subtract(ap, Vector3Scale(ab, t));
        float hv = Vector3DotProduct(rad, u);
        float d = sqrtf(Vector3LengthSqr(Vector3Subtract(rad, Vector3Scale(u, hv))) + (hv / flat) * (hv / flat)) - (ra + (rb - ra) * t);
        if (!(d < bestD)) continue;
        bestD = d;
        int kind = (int)e[15];
        if (kind == 2) best = Vector3Length(ab) >= 4.0f && fabsf(ra - rb) < 0.05f ? 1 : 0;
        else if (kind == 5) best = 2;
        else if (kind <= 1) best = 3;
        else best = 4;
    }
    return best;
}

// The density on a grid of `step` m over a box +-hx across (both ways) and +-hy up around c (local frame); solid cells
// connected (6-neighbour) to the box's boundary are the surrounding rock, any other solid component floats. Volumes in
// m^3 (cells x step^3). hb / db (optional): m^3 by mean height (-28..+28 m, 8 bins) and distance across (0..72 m, 8 bins).
BoxResult MeasureBox(const PlanetField& pf, Vector3 c, int hx, int hy, int step, long long* hb, long long* db, double binH = 7.0, double binR = 9.0,
                     const std::atomic<bool>* cancel = nullptr, ChamberSplit* split = nullptr) {
    BoxResult out;
    const int NX = 2 * hx / step + 1, NY = 2 * hy / step + 1, NZ = NX;   // x, z across; y up
    const Vector3 up = Vector3Normalize(c);
    const Vector3 e1 = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 })), e2 = Vector3CrossProduct(up, e1);
    const float fx = (float)hx, fy = (float)hy, fs = (float)step;
    std::vector<uint8_t> solid((size_t)NX * NY * NZ), seen((size_t)NX * NY * NZ, 0);
    auto idx = [&](int x, int y, int z) { return ((size_t)y * NZ + z) * NX + x; };
    for (int y = 0; y < NY; ++y) {
        if (cancel && cancel->load()) return out;
        for (int z = 0; z < NZ; ++z)
            for (int x = 0; x < NX; ++x) {
                // (step 1: x - hx exactly as the bench always computed it)
                const float ax = step == 1 ? x - fx : x * fs - fx, ay = step == 1 ? y - fy : y * fs - fy, az = step == 1 ? z - fx : z * fs - fx;
                const Vector3 q = Vector3Add(c, Vector3Add(Vector3Scale(e1, ax), Vector3Add(Vector3Scale(up, ay), Vector3Scale(e2, az))));
                solid[idx(x, y, z)] = pf.baseDensity(q) >= ISO_LEVEL;
            }
    }
    std::vector<int> stack;
    bool binCells = false;
    double sumY = 0.0, sumR = 0.0; // the last flooded component's summed height (m from the centre) and distance across
    const double cx = (NX - 1) * 0.5, cy = (NY - 1) * 0.5;
    const long long cell = (long long)step * step * step;
    auto flood = [&](int sx, int sy, int sz) {                  // marks one solid component, returns its cells
        long long n = 0;
        stack.clear(); stack.push_back((int)idx(sx, sy, sz)); seen[idx(sx, sy, sz)] = 1;
        while (!stack.empty()) {
            const int k = stack.back(); stack.pop_back(); ++n;
            const int x = k % NX, z = (k / NX) % NZ, y = k / (NX * NZ);
            sumY += (y - cy) * step; sumR += sqrt((x - cx) * (x - cx) + (z - cx) * (z - cx)) * step;
            if (split && binCells) {
                float ax = step == 1 ? x - fx : x * fs - fx, ay = step == 1 ? y - fy : y * fs - fy, az = step == 1 ? z - fx : z * fs - fx;
                Vector3 q = Vector3Add(c, Vector3Add(Vector3Scale(e1, ax), Vector3Add(Vector3Scale(up, ay), Vector3Scale(e2, az))));
                split->fb[std::clamp((int)((ay - split->floorOff) / 4.0f), 0, 6)] += cell;
                split->cb[std::clamp((int)((split->ceilOff - ay) / 4.0f), 0, 6)] += cell;
                split->feat[FeatureAt(split->segs, q)] += cell;
            }
            const int nb[6][3] = { { x - 1, y, z }, { x + 1, y, z }, { x, y - 1, z }, { x, y + 1, z }, { x, y, z - 1 }, { x, y, z + 1 } };
            for (const auto& b : nb) {
                if (b[0] < 0 || b[1] < 0 || b[2] < 0 || b[0] >= NX || b[1] >= NY || b[2] >= NZ) continue;
                const size_t j = idx(b[0], b[1], b[2]);
                if (solid[j] && !seen[j]) { seen[j] = 1; stack.push_back((int)j); }
            }
        }
        return n;
    };
    for (int y = 0; y < NY; ++y)                                // the surrounding rock: from every boundary cell
        for (int z = 0; z < NZ; ++z)
            for (int x = 0; x < NX; ++x)
                if ((x == 0 || y == 0 || z == 0 || x == NX - 1 || y == NY - 1 || z == NZ - 1) && solid[idx(x, y, z)] && !seen[idx(x, y, z)]) flood(x, y, z);
    binCells = split != nullptr;                                // (#2025) the chamber's bins count the floating pieces only
    for (int y = 0; y < NY; ++y)
        for (int z = 0; z < NZ; ++z)
            for (int x = 0; x < NX; ++x)
                if (solid[idx(x, y, z)] && !seen[idx(x, y, z)]) {
                    sumY = sumR = 0.0;
                    const long long n = flood(x, y, z), v = n * cell;
                    ++out.pieces; out.volume += v; out.largest = std::max(out.largest, v);
                    const double my = sumY / n, mr = sumR / n; // bins: height -4..+4 binH in 8, distance 0..8 binR in 8
                    if (hb) hb[std::clamp((int)((my + 4.0 * binH) / binH), 0, 7)] += v;
                    if (db) db[std::clamp((int)(mr / binR), 0, 7)] += v;
                }
    return out;
}
} // namespace

// (moved from main.cpp's --cave-islands, #1465: the same measurement, now also a scenario's; caverns added)
// (#2025) The rooms are listed first, measured on worker threads (a room's box is independent of the others; the density is
// read as the chunk builds read it, from any thread), then summed and printed in the listed order: the same numbers as the
// one-thread loop gave, in a fraction of the time (it ran 160-360 s on the runner, then past its 480 s watchdog).
CaveIslands CaveIslands_Measure(const PlanetField& pf, unsigned seed, float R, bool print, float cavernRange, CaveIslandsProgress* progress) {
    CaveIslands out;
    const Vector3 home = pf.findSpawnDir(seed);
    struct Room { Vector3 c; int hx, hy, step; double binH, binR; BoxResult r; long long hb[8] = {}, db[8] = {}; ChamberSplit split; };
    std::vector<Room> rooms;
    std::vector<Vector3> chambers;
    pf.caveMouthsList(home, R, 3, chambers);
    KeepNearest(pf, home, kMaxChambers, chambers, nullptr);
    out.chambers = (int)chambers.size();
    for (const Vector3& c : chambers) rooms.push_back({ c, 50, 28, 1, 7.0, 9.0 });
    // (#1465) Large caverns (centre kind 4) within cavernRange: a box over the whole cavern (1.9 r across, the dome and floor
    // with 12 m to spare), on a 2 m grid (pieces under ~8 m^3 can slip through it).
    std::vector<Vector3> caverns, sheets;
    std::vector<float> radii, sheetRadii;
    if (cavernRange > 0.0f) {
        pf.caveMouthsList(home, cavernRange, 4, caverns, &radii);
        KeepNearest(pf, home, kMaxCaverns, caverns, &radii);
        out.caverns = (int)caverns.size();
        static const int step = getenv("RAYLIBGAME_ISLANDS_CAVERN_STEP") ? std::max(1, atoi(getenv("RAYLIBGAME_ISLANDS_CAVERN_STEP"))) : 2; // (1: exact, slow)
        for (size_t ci = 0; ci < caverns.size(); ++ci) {
            const float r = radii[ci];
            rooms.push_back({ caverns[ci], 2 * (int)ceilf(0.95f * r), 2 * (int)ceilf(0.5f * (0.4f * r * 1.82f + 12.0f)), step, 0.1 * r, 0.125 * r });
        }
        // (#1465) Sheet caves (kind 5, listed at their middles; radius = half their length + their half-width) within the same
        // range: a box over the whole sheet (1.1 x that across, +-30 m up: low, but it follows the ground's slope), 2 m grid.
        pf.caveMouthsList(home, cavernRange, 5, sheets, &sheetRadii);
        out.sheets = (int)sheets.size();
        for (size_t si = 0; si < sheets.size(); ++si) rooms.push_back({ sheets[si], 2 * (int)ceilf(0.5f * (1.1f * sheetRadii[si] + 6.0f)), 30, 2, 7.0, 9.0 });
    }
    const auto t0 = std::chrono::steady_clock::now();
    if (progress) { progress->total = (int)rooms.size(); progress->done = 0; }
    const std::atomic<bool>* cancel = progress ? &progress->cancel : nullptr;
    std::atomic<size_t> next{ 0 };
    auto work = [&] {
        for (size_t i; (i = next.fetch_add(1)) < rooms.size() && !(cancel && cancel->load());) {
            Room& m = rooms[i];
            const bool chamber = i < chambers.size();
            if (chamber) m.split = ChamberSplitFor(pf, m.c);   // (#2025) chambers only: the floor / dome heights, the segments
            m.r = MeasureBox(pf, m.c, m.hx, m.hy, m.step, m.hb, m.db, m.binH, m.binR, cancel, chamber && m.split.found ? &m.split : nullptr);
            if (progress) ++progress->done;
        }
    };
    const unsigned cores = (unsigned)CpuThreads();
    const size_t threads = std::min<size_t>(rooms.size(), std::clamp<size_t>(cores > 1 ? cores - 1 : 1, 1, 8));
    std::vector<std::thread> pool;
    for (size_t k = 1; k < threads; ++k) pool.emplace_back(work);
    work();
    for (std::thread& th : pool) th.join();

    size_t ri = 0;
    for (size_t ci = 0; ci < chambers.size(); ++ci, ++ri) {
        const Room& m = rooms[ri];
        out.pieces += m.r.pieces; out.volume += m.r.volume;
        for (int k = 0; k < 8; ++k) { out.byHeight[k] += m.hb[k]; out.byDistance[k] += m.db[k]; }
        for (int k = 0; k < 7; ++k) { out.byFloor[k] += m.split.fb[k]; out.byCeil[k] += m.split.cb[k]; }
        for (int k = 0; k < 5; ++k) out.byFeature[k] += m.split.feat[k];
        if (print) {
            const Vector3 up = Vector3Normalize(chambers[ci]);
            const float depth = pf.radius + pf.elevation(up) - Vector3Length(chambers[ci]);
            printf("bench: cave islands: chamber %zu (%.0f m down): %lld floating pieces, %lld m^3, largest %lld m^3\n", ci, depth, m.r.pieces, m.r.volume, m.r.largest);
        }
    }
    for (size_t ci = 0; ci < caverns.size(); ++ci, ++ri) {
        const Room& m = rooms[ri];
        out.cavernPieces += m.r.pieces; out.cavernVolume += m.r.volume;
        if (print) {
            const float r = radii[ci];
            const Vector3 up = Vector3Normalize(caverns[ci]);
            const float depth = pf.radius + pf.elevation(up) - Vector3Length(caverns[ci]);
            const float away = Vector3Distance(Vector3Scale(up, pf.radius), Vector3Scale(home, pf.radius));
            printf("bench: cave islands: cavern %zu (r %.0f m, %.0f m down, %.0f m away): %lld floating pieces, %lld m^3, largest %lld m^3\n", ci, r, depth, away, m.r.pieces, m.r.volume, m.r.largest);
            printf("bench: cave islands: cavern %zu m^3 by height (x0.1 r from the centre, -0.4..+0.4 r):", ci); for (int k = 0; k < 8; ++k) printf(" %lld", m.hb[k]); printf("; by distance across (x0.125 r, 0..r):"); for (int k = 0; k < 8; ++k) printf(" %lld", m.db[k]); printf("\n");
        }
    }
    for (size_t si = 0; si < sheets.size(); ++si, ++ri) {
        const Room& m = rooms[ri];
        out.sheetPieces += m.r.pieces; out.sheetVolume += m.r.volume;
        if (print) printf("bench: cave islands: sheet %zu (half-extent %.0f m): %lld floating pieces, %lld m^3, largest %lld m^3\n", si, sheetRadii[si], m.r.pieces, m.r.volume, m.r.largest);
    }
    out.seconds = std::chrono::duration<float>(std::chrono::steady_clock::now() - t0).count();
    if (print) {
        printf("bench: cave islands: %d chambers within %.0f m: %lld floating pieces, %lld m^3 in all (%.1f s, %zu threads)\n", out.chambers, R, out.pieces, out.volume, out.seconds, threads);
        printf("bench: cave islands: floating m^3 by height from the centre (m):"); for (int b = 0; b < 8; ++b) printf(" %+d..%+d:%lld", -28 + 7 * b, -21 + 7 * b, out.byHeight[b]); printf("\n");
        printf("bench: cave islands: floating m^3 by distance across from the centre (m):"); for (int b = 0; b < 8; ++b) printf(" %d..%d:%lld", 9 * b, 9 * b + 9, out.byDistance[b]); printf("\n");
        if (cavernRange > 0.0f) printf("bench: cave islands: %d caverns within %.0f m: %lld floating pieces, %lld m^3 (2 m grid)\n", out.caverns, cavernRange, out.cavernPieces, out.cavernVolume);
        if (cavernRange > 0.0f) printf("bench: cave islands: %d sheet caves within %.0f m: %lld floating pieces, %lld m^3 (2 m grid)\n", out.sheets, cavernRange, out.sheetPieces, out.sheetVolume);
    }
    return out;
}
