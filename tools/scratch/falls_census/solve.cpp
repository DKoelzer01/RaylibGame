// SCRATCH falls census, second run: the long profile re-solved offline, column rock against uniform rock.
// Compiled with the worktree's src/engine/strata.cpp (the game's own rock). Inputs: the run log and the node dump.
// build: g++ -O2 -std=c++17 -I src/engine -I <raylib>/src tools/scratch/falls_census/solve.cpp src/engine/strata.cpp
// run log and node dump: world/falls-census with RAYLIBGAME_RIVER_CENSUS_DUMP=<nodes.csv> (RAYLIBGAME_CENSUS_BAKE reuses a bake).
// usage: solve RUNLOG NODES.csv SEED OUTDIR [extra]   ("extra": only the S0 limits, faults and face-layer figures)
#include "strata.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <sstream>
#include <string>
#include <vector>

struct Node {
    int p = -1; float Lb = 0, La = 0, floorL = 0; int filled = 0; float s = 0, depth = 0, len = 0, hard = 0, erod = 0;
    StrataColumn col; Vector3 dir{}; float canyon = 0, fault = 0; float q = 0; int lake = 0;
};
static std::vector<Node> N;
static std::vector<int> TOPO, MAINUP;
static float R, SCL;
static unsigned SEED;

// ---- the game's step (rivers.cpp GradeProfile, copied) ----
static float gTotal = 1e9f; // m: the most the final bed may lie under today's level
static void Grade(const std::vector<float>& f, const std::vector<float>& maxCut, std::vector<float>& L) {
    for (int i = (int)TOPO.size() - 1; i >= 0; --i) {
        const int k = TOPO[i], p = N[k].p;
        if (p < 0 || maxCut[k] <= 0.0f) continue;
        const float graded = (L[k] + f[k] * L[p]) / (1.0f + f[k]);
        L[k] = std::min(L[k], std::max({ graded, L[k] - maxCut[k], N[k].floorL, N[k].Lb - gTotal, L[p] }));
    }
}

// ---- noise ----
static float Uni(uint64_t key) {
    key += 0x9E3779B97F4A7C15ull;
    key = (key ^ (key >> 30)) * 0xBF58476D1CE4E5B9ull;
    key = (key ^ (key >> 27)) * 0x94D049BB133111EBull;
    return (float)((key ^ (key >> 31)) >> 40) / 16777216.0f;
}
static float Noise(Vector3 p, float wave, uint64_t salt) { // value noise 0..1
    const float x = p.x / wave, y = p.y / wave, z = p.z / wave;
    const int ix = (int)floorf(x), iy = (int)floorf(y), iz = (int)floorf(z);
    auto sm = [](float t) { return t * t * (3 - 2 * t); };
    const float tx = sm(x - ix), ty = sm(y - iy), tz = sm(z - iz);
    auto r = [&](int a, int b, int c) { return Uni(salt ^ ((uint64_t)(uint32_t)(ix + a) * 73856093ull) ^ ((uint64_t)(uint32_t)(iy + b) * 19349663ull << 20) ^ ((uint64_t)(uint32_t)(iz + c) * 83492791ull << 40)); };
    auto l = [](float a, float b, float t) { return a + (b - a) * t; };
    return l(l(l(r(0,0,0), r(1,0,0), tx), l(r(0,1,0), r(1,1,0), tx), ty), l(l(r(0,0,1), r(1,0,1), tx), l(r(0,1,1), r(1,1,1), tx), ty), tz);
}

struct Par { float p = 0.3f, median = 8.0f, contrast = 0.3f, cap = 0.2f; };
struct Shift { float dh = 0.0f; float dz = 0.0f; }; // beds up (m), fracture zones sideways (m)

// ---- fracture zones in granite ----
static bool InZone(Vector3 dir, float dz, float* hardness) {
    const Vector3 s = { dir.x * R, dir.y * R, dir.z * R };
    const float cell = 20000.0f;
    const int cx = (int)floorf(s.x / cell), cy = (int)floorf(s.y / cell), cz = (int)floorf(s.z / cell);
    const uint64_t rk = ((uint64_t)SEED << 32) ^ ((uint64_t)(uint32_t)cx * 1000003ull) ^ ((uint64_t)(uint32_t)cy * 999983ull << 16) ^ ((uint64_t)(uint32_t)cz * 777767ull << 40) ^ 0xF4AC7;
    Vector3 up = { (cx + 0.5f) * cell, (cy + 0.5f) * cell, (cz + 0.5f) * cell };
    const float ul = sqrtf(up.x * up.x + up.y * up.y + up.z * up.z); up = { up.x / ul, up.y / ul, up.z / ul };
    Vector3 ref = fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 };
    Vector3 e = { ref.y * up.z - ref.z * up.y, ref.z * up.x - ref.x * up.z, ref.x * up.y - ref.y * up.x };
    const float el = sqrtf(e.x * e.x + e.y * e.y + e.z * e.z); e = { e.x / el, e.y / el, e.z / el };
    const Vector3 n = { up.y * e.z - up.z * e.y, up.z * e.x - up.x * e.z, up.x * e.y - up.y * e.x };
    const float az1 = 3.14159265f * Uni(rk), az2 = az1 + (60.0f + 30.0f * Uni(rk ^ 1)) * 3.14159265f / 180.0f;
    bool in = false; float best = 1.0f;
    for (int set = 0; set < 2; ++set) {
        const float az = set ? az2 : az1, ca = cosf(az), sa = sinf(az);
        const Vector3 nj = { e.x * ca + n.x * sa, e.y * ca + n.y * sa, e.z * ca + n.z * sa };
        const float t = s.x * nj.x + s.y * nj.y + s.z * nj.z + dz;
        const int i = (int)floorf(t / 1200.0f);
        for (int j = i - 1; j <= i + 1; ++j) {
            const uint64_t zk = rk ^ ((uint64_t)(uint32_t)j * 0x9E3779B1ull) ^ ((uint64_t)(set + 1) << 56);
            if (Uni(zk) >= 0.7f) continue;
            const float centre = (j + 0.2f + 0.6f * Uni(zk ^ 1)) * 1200.0f;
            const float g = sqrtf(-2.0f * logf(std::max(1e-6f, Uni(zk ^ 2)))) * cosf(6.2831853f * Uni(zk ^ 3));
            const float width = std::clamp(80.0f * expf(0.4f * g), 40.0f, 160.0f);
            if (fabsf(t - centre) < 0.5f * width) { in = true; best = std::min(best, 0.2f + 0.25f * Uni(zk ^ 4)); }
        }
    }
    if (hardness) *hardness = in ? best : 1.0f;
    return in;
}

// ---- rock. h: simulation units, as the game samples it ----
static float HardA(const Node& nd, float h, const Shift& sh) {
    StrataColumn c = nd.col; c.offset += sh.dh / SCL;
    return Strata_Hardness(Strata_RockAt(c, h, SEED));
}
struct Sub { float hard, thick; bool soft; };
static float HardB(const Node& nd, float h, const Shift& sh, const Par& P, float* subThick = nullptr) {
    StrataColumn c = nd.col; c.offset += sh.dh / SCL;
    if (subThick) *subThick = 8.0f;
    if (c.province == 1) { float v; InZone(nd.dir, sh.dz, &v); return v; }
    const float base = Strata_Hardness(Strata_RockAt(c, h, SEED));
    const StrataBed bd = Strata_BedAt(c, h, SEED);
    const Vector3 s = { nd.dir.x * R, nd.dir.y * R, nd.dir.z * R };
    const uint64_t bk = ((uint64_t)SEED << 32) ^ ((uint64_t)c.province << 56) ^ ((uint64_t)(uint32_t)bd.index * 1000003ull);
    const float bed = std::clamp(base + 0.4f * Uni(bk) - 0.2f + 0.3f * Noise(s, 3500.0f, bk ^ 0xA1) - 0.15f, 0.0f, 1.0f);
    if (nd.canyon > 0.3f) return bed;
    const float pos = bd.frac * bd.thick * SCL, median = c.province == 2 ? P.median * 1.25f : P.median;
    const float thickMul = expf(Noise(s, 3500.0f, bk ^ 0xB2) - 0.5f);
    float top = 0.0f, t = median;
    uint64_t sk = bk;
    for (int i = 1; i < 400; ++i) {
        sk = bk ^ ((uint64_t)i * 0xD1B54A32D192ED03ull);
        const float g = sqrtf(-2.0f * logf(std::max(1e-6f, Uni(sk ^ 1)))) * cosf(6.2831853f * Uni(sk ^ 2));
        t = std::clamp(median * expf(0.8f * g), 1.0f, 30.0f) * thickMul;
        top += t;
        if (top > pos) break;
    }
    if (subThick) *subThick = t;
    const float scale = c.province == 2 ? 0.2f / 0.3f : c.province == 3 ? 0.5f : 1.0f;
    const float chance = P.p * scale * 2.0f * Noise(s, 3500.0f, bk ^ 0xC3);
    if (Uni(sk ^ 3) < chance) return c.province == 2 ? 0.2f : c.province == 3 ? 0.2f : base >= 0.5f ? 0.1f : 0.65f;
    return std::clamp(bed + 0.2f * Uni(sk ^ 4) - 0.1f, 0.0f, 1.0f);
}
using HardFn = std::function<float(const Node&, float)>;
// A resistant cap (>= 0.5, at least `need` m) over rock softer by >= contrast, the contact between lo and hi (sim m).
static bool Contact(const HardFn& f, const Node& nd, float lo, float hi, float need, float contrast, float* got) {
    float run = 0.0f, prev = 0.0f;
    for (float h = hi + 30.0f; h >= lo - 0.5f; h -= 0.25f) {
        const float v = f(nd, h / SCL);
        if (run >= need && v <= prev - contrast && h <= hi && h >= lo - 0.25f) { if (got) *got = prev - v; return true; }
        run = v >= 0.5f ? run + 0.25f : 0.0f;
        prev = v;
    }
    return false;
}

// ---- face-only layer (board 7439 point 5): beds 0.5..3 m, each its own offset of +-FINE in hardness. Read only by the face
// classes; it never enters the profile or the count. Invented; none in granite or canyon columns.
static float FINE = 0.0f;
static float FineOff(const Node& nd, float h, const Shift& sh) {
    if (FINE <= 0.0f || nd.col.province == 1 || nd.canyon > 0.3f) return 0.0f;
    StrataColumn c = nd.col; c.offset += sh.dh / SCL;
    const StrataBed bd = Strata_BedAt(c, h, SEED);
    const uint64_t bk = ((uint64_t)SEED << 32) ^ ((uint64_t)c.province << 56) ^ ((uint64_t)(uint32_t)bd.index * 1000003ull) ^ 0xF17Eull;
    const float pos = bd.frac * bd.thick * SCL;
    float top = 0.0f; uint64_t sk = bk;
    for (int i = 1; i < 2000 && top <= pos; ++i) { sk = bk ^ ((uint64_t)i * 0xD1B54A32D192ED03ull); top += 0.5f * powf(6.0f, Uni(sk ^ 1)); }
    return FINE * (2.0f * Uni(sk ^ 2) - 1.0f);
}

// ---- network walking ----
struct At { int k; float x; };
static float LenOf(int k) { return std::max(0.01f, N[k].len); }
static At Go(int k, float x) { // x m from the start of link k
    while (x < 0.0f && MAINUP[k] >= 0) { k = MAINUP[k]; x += LenOf(k); }
    while (N[k].p >= 0 && x > LenOf(k)) { x -= LenOf(k); k = N[k].p; }
    return { k, std::clamp(x, 0.0f, LenOf(k)) };
}
static float Interp(const std::vector<float>& v, At a) {
    const int p = N[a.k].p;
    if (p < 0) return v[a.k];
    return v[a.k] + (v[p] - v[a.k]) * a.x / LenOf(a.k);
}

struct Site {
    int k; float extra; bool fault, hos, frac; int tiers; float contrast, slope; int face; float drop = 0, share = 0;
};
static bool Eligible(int k) { return N[k].p >= 0 && !N[k].lake && N[k].q >= 4e6f; }

// Largest first; a site removes all others within `reach` m of flow distance.
static std::vector<std::vector<int>> KIDS;
static std::vector<char> Ball(int k, float reach, std::vector<char>& mark, std::vector<int>& touched) {
    std::vector<std::pair<int, float>> st{ { k, 0.0f } };
    mark[k] = 1; touched.push_back(k);
    while (!st.empty()) {
        auto [i, d] = st.back(); st.pop_back();
        auto visit = [&](int j) { const float nd = d + 0.5f * (LenOf(i) + LenOf(j)); if (!mark[j] && nd <= reach) { mark[j] = 1; touched.push_back(j); st.push_back({ j, nd }); } };
        for (int j : KIDS[i]) visit(j);
        if (N[i].p >= 0) visit(N[i].p);
    }
    return {};
}
static std::vector<Site> Dedup(std::vector<Site> c) {
    std::sort(c.begin(), c.end(), [](const Site& a, const Site& b) { return (a.drop != b.drop) ? a.drop > b.drop : a.extra != b.extra ? a.extra > b.extra : a.k < b.k; });
    static std::vector<char> mark; mark.assign(N.size(), 0);
    std::vector<Site> out; std::vector<int> touched;
    for (const Site& s : c) { if (mark[s.k]) continue; out.push_back(s); Ball(s.k, 200.0f, mark, touched); }
    return out;
}

enum Base { GAME, GRADED };
static int UPHILL = 0, SOLVES = 0;
static std::vector<float> Graded; // the uniform profile integrated from mouths and lakes
static void BuildGraded() {
    const int n = (int)N.size();
    std::vector<int> root(n, -1); std::vector<float> run(n, 0.0f); // run: sum of len / sqrt(Q) from the fixed base below
    for (int i = n - 1; i >= 0; --i) {
        const int k = TOPO[i], p = N[k].p;
        root[k] = p < 0 ? k : root[p];
    }
    auto fixed = [&](int k) { return N[k].p < 0 || N[k].filled; };
    std::vector<int> baseOf(n, -1);
    for (int i = n - 1; i >= 0; --i) {
        const int k = TOPO[i], p = N[k].p;
        if (fixed(k)) { baseOf[k] = k; run[k] = 0.0f; continue; }
        baseOf[k] = baseOf[p];
        run[k] = run[p] + N[k].len / std::max(N[k].s, 0.05f);
    }
    std::vector<double> need(n, 0.0), have(n, 0.0);
    for (int k = 0; k < n; ++k)
        if (KIDS[k].empty()) { const int r = root[k]; need[r] += std::max(0.0f, N[k].Lb - N[baseOf[k]].Lb); have[r] += run[k]; }
    Graded.assign(n, 0.0f);
    for (int i = n - 1; i >= 0; --i) {
        const int k = TOPO[i], p = N[k].p, r = root[k];
        if (fixed(k)) { Graded[k] = N[k].Lb; continue; }
        const float U = have[r] > 0 ? (float)(need[r] / have[r]) : 0.0f;
        Graded[k] = Graded[p] + U * N[k].len / std::max(N[k].s, 0.05f);
    }
    // No level below the downstream node (review 2026-12-22 finding 1). A lake or filled node is held at today's level while
    // the ground around it moves. CENSUS_FILL=cap (default): the ground downstream of it is held no higher than it.
    // raise: the lake is lifted to the ground downstream. old: the broken base, kept for the comparison.
    const char* mode = getenv("CENSUS_FILL");
    const std::string m = mode ? mode : "cap";
    if (m == "cap")
        for (int k : TOPO) { const int p = N[k].p; if (p >= 0) Graded[p] = std::min(Graded[p], Graded[k]); } // sources first
    else if (m == "raise")
        for (int i = n - 1; i >= 0; --i) { const int k = TOPO[i], p = N[k].p; if (p >= 0) Graded[k] = std::max(Graded[k], Graded[p]); }
}

// The game's profile step with rock hardness `hard`, from the chosen base levels; limit = the most a node is lowered.
static std::vector<float> Solve(Base base, const std::vector<float>& hard, float limit) {
    const int n = (int)N.size();
    std::vector<float> L(n), f(n, 0.0f), cut(n, 0.0f);
    for (int k = 0; k < n; ++k) {
        L[k] = base == GRADED ? Graded[k] : N[k].Lb;
        const int p = N[k].p;
        if (p < 0 || N[k].filled) continue;
        const float e = 1.6f - 1.45f * hard[k];
        f[k] = 1.0f * e * N[k].s * 50.0f / std::max(1.0f, N[k].len);
        cut[k] = limit * std::clamp((0.5f - hard[k]) / (0.5f - 0.1f), 0.0f, 1.0f);
    }
    Grade(f, cut, L);
    int up = 0; for (int k = 0; k < n; ++k) up += N[k].p >= 0 && L[k] < L[N[k].p] - 0.01f;
    UPHILL = std::max(UPHILL, up); ++SOLVES;
    return L;
}
struct Cfg { Base base; bool b; Par par; float limit = 6.0f; bool meanU = false; };
static HardFn Rock(const Cfg& c, const Shift& sh) {
    if (c.b) return [=](const Node& nd, float h) { return HardB(nd, h, sh, c.par); };
    return [=](const Node& nd, float h) { return HardA(nd, h, sh); };
}
static std::vector<float> BaseLevels(Base base) {
    std::vector<float> B(N.size());
    for (size_t k = 0; k < N.size(); ++k) B[k] = base == GRADED ? Graded[k] : N[k].Lb;
    return B;
}
static const char* CLS[5] = { "tiered", "slide", "blocky", "undercut", "ledge" };
static constexpr float kDropMin = 5.0f, kStretch = 50.0f, kFaultStretch = 400.0f;

// Every link whose rock profile drops > 5 m over the stretch and has a stored cause (share not yet applied).
static std::vector<Site> Candidates(const Cfg& c, const Shift& sh, bool shapes) {
    const int n = (int)N.size();
    const HardFn f = Rock(c, sh);
    const std::vector<float> B = BaseLevels(c.base);
    std::vector<float> hard(n);
    for (int k = 0; k < n; ++k) hard[k] = f(N[k], (B[k] - N[k].depth) / SCL);
    const std::vector<float> Lr = Solve(c.base, hard, c.limit);
    std::vector<float> uni(n, 0.65f);
    if (c.meanU) // the reach's mean: 500 m of river centred on the node
        for (int k = 0; k < n; ++k) { double s = 0; int m = 0; for (float x = -250; x <= 250; x += 50) { s += hard[Go(k, x).k]; ++m; } uni[k] = (float)(s / m); }
    const std::vector<float> Lu = Solve(c.base, uni, c.limit);
    std::vector<Site> out;
    for (int k = 0; k < n; ++k) {
        if (!Eligible(k)) continue;
        const int p = N[k].p;
        const bool fault = N[k].fault > 0.0f && N[p].fault < 0.0f; // the link itself crosses raised to low
        const float window = fault ? kFaultStretch : kStretch, mid = 0.5f * LenOf(k);
        const At u = Go(k, mid - 0.5f * window), d = Go(k, mid + 0.5f * window);
        const float drop = Interp(Lr, u) - Interp(Lr, d);
        if (!(drop > kDropMin)) continue;
        Site s{ k, drop - (Interp(Lu, u) - Interp(Lu, d)), fault, false, false, 1, 0, 0, 0 };
        s.drop = drop; s.share = s.extra / drop;
        const Node& col = N[k];
        const float hi = Interp(Lr, u) - N[u.k].depth, lo = Interp(Lr, d) - N[d.k].depth;
        if (col.col.province == 1) {
            // a fracture zone's upstream edge inside the stretch: firm granite above, the zone below
            if (c.b) s.frac = InZone(N[p].dir, sh.dz, nullptr) && !InZone(N[k].dir, sh.dz, nullptr);
            if (c.b && !s.frac) { const int de = N[d.k].p >= 0 && d.x > 0.5f * LenOf(d.k) ? N[d.k].p : d.k; s.frac = InZone(N[de].dir, sh.dz, nullptr) && !InZone(N[u.k].dir, sh.dz, nullptr); }
        } else
            s.hos = Contact(f, col, lo, hi, std::max(2.0f, c.par.cap * drop), c.par.contrast, &s.contrast);
        if (!(s.fault || s.hos || s.frac)) continue;
        s.slope = (B[k] - Interp(B, Go(k, 500.0f))) / 500.0f;
        if (shapes) {
            auto face = [&](float h) { return f(col, h / SCL) + FineOff(col, h / SCL, sh); };
            int steps = 0; float prev = face(hi + 0.25f);
            for (float h = hi; h >= lo - 0.25f; h -= 0.25f) { const float v = face(h); if (v <= prev - 0.15f) ++steps; prev = v; }
            s.tiers = std::max(1, steps);
            const float dip = fabsf(N[u.k].col.offset - N[d.k].col.offset) * SCL / window;
            float spacing;
            if (col.col.province == 1) spacing = s.frac ? 0.5f : 2.0f + 6.0f * Noise({ col.dir.x * R, col.dir.y * R, col.dir.z * R }, 20000.0f, 0x701);
            else {
                float t = 8.0f; const float hl = (hi - 0.5f) / SCL;
                if (c.b) HardB(col, hl, sh, c.par, &t);
                const RockType r = Strata_RockAt(col.col, hl, SEED);
                spacing = col.col.province == 2 ? 1.5f : (r == RockType::Sandstone ? 0.8f : r == RockType::Soft ? 0.3f : 0.5f) * t;
            }
            s.face = s.tiers >= 2 ? 0 : dip >= 0.10f ? 1 : spacing < 1.5f ? 2 : s.contrast >= 0.45f ? 3 : 4;
        }
        out.push_back(s);
    }
    return out;
}
static std::vector<Site> Falls(const std::vector<Site>& c, float share, int kind = 0) { // kind: 0 all, 1 fault, 2 hard over soft, 3 fracture
    std::vector<Site> v;
    for (const Site& s : c)
        if (s.share >= share - 1e-4f && ((kind == 0 && !s.fault) || (kind == 1 && s.fault) || (kind == 2 && s.hos && !s.fault) || (kind == 3 && s.frac && !s.fault))) v.push_back(s);
    return Dedup(v);
}

static float KM, KM4;
static std::vector<float> Spacing(const std::vector<Site>& s, int* none) {
    std::vector<char> in(N.size(), 0);
    for (const Site& x : s) in[x.k] = 1;
    std::vector<float> out; *none = 0;
    for (const Site& x : s) {
        float d = 0; int prev = x.k, i = N[x.k].p;
        while (i >= 0) { d += 0.5f * (LenOf(i) + LenOf(prev)); if (in[i]) break; prev = i; i = N[i].p; }
        if (i >= 0) out.push_back(d); else ++*none;
    }
    std::sort(out.begin(), out.end());
    return out;
}
static float Q(const std::vector<float>& v, float f) { return v.empty() ? NAN : v[std::min(v.size() - 1, (size_t)(f * v.size()))]; }
static float Unchanged(const std::vector<Site>& base, const std::vector<Site>& other) { // share of base sites with one within 50 m
    if (base.empty()) return NAN;
    std::vector<char> mark(N.size(), 0); std::vector<int> touched;
    for (const Site& s : other) if (!mark[s.k]) Ball(s.k, 50.0f, mark, touched);
    int n = 0; for (const Site& s : base) n += mark[s.k];
    return 100.0f * n / base.size();
}
static std::vector<Shift> SHIFTS;
struct Null { float mean, lo, hi, same, bySlope[5]; };
static const float EDGE[5] = { 0.015f, 0.03f, 0.065f, 0.20f, 1e9f };
static int Cls(float sl) { int i = 0; while (sl >= EDGE[i]) ++i; return i; }
static Null NullTest(const Cfg& c, const std::vector<Site>& base, float share) {
    Null r{ 0, 1e9f, 0, 0, {} };
    for (const Shift& sh : SHIFTS) {
        const std::vector<Site> x = Falls(Candidates(c, sh, false), share);
        const float v = 100.0f * x.size() / KM4;
        r.mean += v; r.lo = std::min(r.lo, v); r.hi = std::max(r.hi, v); r.same += Unchanged(base, x);
        for (const Site& s : x) r.bySlope[Cls(s.slope)] += 1.0f;
    }
    const float n = (float)SHIFTS.size();
    r.mean /= n; r.same /= n; for (float& v : r.bySlope) v /= n;
    return r;
}
static std::vector<std::string> Split(const std::string& s) { std::vector<std::string> v; std::stringstream ss(s); std::string x; while (std::getline(ss, x, ',')) v.push_back(x); return v; }

// ---- extra figures (boards 7482, 7439 points 4 and 5) ----
// S0 2D limits per link: a fall (vertical drop over 1 m) or a link gradient over 0.5 (every river piece is 0.5 m deep or
// more, and natural q = 0.25 m2/s, fluid.cpp #432). hold: once 3D, it stays 3D downstream while the gradient is over 1:7.
static void S0Row(const char* name, const std::vector<float>& L, const std::vector<char>& fall, float floorSlope) {
    const int n = (int)N.size();
    auto grad = [&](int k) { return N[k].p < 0 || N[k].lake ? 0.0f : (L[k] - L[N[k].p]) / LenOf(k); };
    for (int hold = 0; hold < 2; ++hold) {
        std::vector<char> flag(n, 0);
        for (int k : TOPO) {
            if (N[k].lake) continue;
            if (floorSlope > 0.0f ? grad(k) > floorSlope : (fall[k] || grad(k) > 0.5f)) flag[k] = 1;
            const int p = N[k].p;
            if (hold && flag[k] && p >= 0 && !N[p].lake && grad(p) > 1.0f / 7.0f) flag[p] = 1;
        }
        std::vector<float> run(n, 0.0f); double km = 0; float longest = 0;
        for (int k : TOPO) {
            if (!flag[k]) continue;
            float up = 0; for (int j : KIDS[k]) up = std::max(up, run[j]);
            run[k] = up + LenOf(k); km += LenOf(k) / 1000; longest = std::max(longest, run[k]);
        }
        printf("| %s | %s | %.1f | %.1f%% | %.0f |\n", name, hold ? "yes" : "no", km, 100.0 * km / KM, longest);
        if (floorSlope > 0.0f) break;
    }
}
static void Extra(const std::vector<std::vector<std::string>>& cf) {
    const int n = (int)N.size();
    const Cfg today{ GAME, false, {} }, step1{ GAME, true, {}, 6.0f }, after{ GRADED, true, {}, 1e9f };
    printf("seed %u: river %.0f km (lakes out), eligible %.0f km\n", SEED, KM, KM4);
    printf("\n### S0 2D limits\n| profile | stays 3D below (>1:7) | km outside | of all river | longest single stretch m |\n|---|---|---|---|---|\n");
    {
        std::vector<float> La(n); std::vector<char> fall(n, 0);
        for (int k = 0; k < n; ++k) La[k] = N[k].La;
        // a link with a game fall is a step, not a gradient: flatten it for the gradient test, flag it as a fall
        int m = 0; for (const auto& v : cf) { const int k = stoi(v[1]); if (stof(v[4]) > 1.0f) { fall[k] = 1; ++m; } }
        S0Row("today's game falls (baseline)", La, fall, 0.0f);
        printf("(today: %d falls over 1 m)\n", m);
        float dmin = 1e9f; for (int k = 0; k < n; ++k) if (!N[k].lake) dmin = std::min(dmin, N[k].depth);
        printf("(shallowest river piece %.2f m)\n", dmin);
    }
    for (const auto& it : { std::make_pair("step 1 (today's levels, 6 m): caused falls", step1), std::make_pair("after step 2 (graded, unlimited): caused falls", after) }) {
        const Cfg& c = it.second;
        const HardFn f = Rock(c, {});
        const std::vector<float> B = BaseLevels(c.base);
        std::vector<float> hard(n); for (int k = 0; k < n; ++k) hard[k] = f(N[k], (B[k] - N[k].depth) / SCL);
        const std::vector<float> L = Solve(c.base, hard, c.limit);
        std::vector<char> fall(n, 0);
        const auto cand = Candidates(c, {}, false);
        std::vector<Site> fs; for (const Site& s : cand) if (s.fault) fs.push_back(s);
        for (const Site& s : Falls(cand, 0.5f)) fall[s.k] = 1;
        for (const Site& s : Dedup(fs)) fall[s.k] = 1;
        S0Row(it.first, L, fall, 0.0f);
        S0Row((std::string(it.first) + "; gradient over 0.5 alone, no falls").c_str(), L, std::vector<char>(n, 0), 0.0f);
        int m = 0; for (char x : fall) m += x; printf("(%s: %d fall and fault links)\n", it.first, m);
        S0Row((std::string(it.first) + "; worst case, steps over 1 m on every gradient over 6.5%").c_str(), L, fall, 0.065f);
    }
    printf("\n### faults as their own cause (link crossing raised to low, > 5 m over 400 m; no share rule)\n| column | limit m | fault sites | per 100 km eligible | within 200 m of a counted fall | hard over soft too |\n|---|---|---|---|---|---|\n");
    struct R { const char* name; Cfg c; const char* lim; };
    for (const R& r : { R{ "today's rock and levels", today, "6" }, R{ "step 1", step1, "6" }, R{ "after step 2", after, "unlimited" } }) {
        const auto cand = Candidates(r.c, {}, false);
        std::vector<Site> fs; for (const Site& s : cand) if (s.fault) fs.push_back(s);
        const auto v = Dedup(fs);
        std::vector<char> mark(n, 0); std::vector<int> touched;
        for (const Site& s : Falls(cand, 0.5f)) if (!s.fault && !mark[s.k]) Ball(s.k, 200.0f, mark, touched);
        int near = 0, hos = 0; for (const Site& s : v) { near += mark[s.k]; hos += s.hos; }
        printf("| %s | %s | %zu | %.2f | %d | %d |\n", r.name, r.lim, v.size(), 100.0f * v.size() / KM4, near, hos);
    }
    printf("\n### faces with a face-only layer of 0.5-3 m beds (same falls, same count)\n| column | fine hardness +- | falls | tiered | slide | blocky | undercut | ledge |\n|---|---|---|---|---|---|---|---|\n");
    for (const auto& it : { std::make_pair("step 1", step1), std::make_pair("after step 2", after) })
        for (float amp : { 0.0f, 0.1f, 0.15f, 0.2f }) {
            FINE = amp;
            const auto v = Falls(Candidates(it.second, {}, true), 0.5f);
            int face[5] = {}; for (const Site& s : v) ++face[s.face];
            printf("| %s | %.2f | %zu |", it.first, amp, v.size());
            for (int i = 0; i < 5; ++i) printf(" %.0f%% |", v.empty() ? 0.0 : 100.0 * face[i] / v.size());
            printf("\n");
        }
    FINE = 0.0f;
}


static void Limits() {
    const int n = (int)N.size();
    const std::vector<float> G0 = Graded;
    double area = 0; // not used for planet share
    struct V { const char* name; float dn, up; };
    const V vs[] = { {"6",6,6}, {"12",12,12}, {"25",25,25}, {"50",50,50}, {"100",100,100}, {"200",200,200}, {"400",400,400}, {"none",1e9f,1e9f},
                     {"lower 50, raise 0",50,0}, {"lower 100, raise 0",100,0}, {"lower 200, raise 0",200,0}};
    printf("seed %u R %.0f river %.0f eligible %.0f\n", SEED, R, KM, KM4);
    printf("| limit | falls/100 km eligible | falls | km per fall | spacing median/p90 m | <0.5%% km | <1.5%% km (share) | longest <1.5%% m | stretches >=1 km (km) | >6.5%% | >20%% | nodes at limit | move p50/p90 abs m | river moved >5 m km | >50 m km | strip km2 | max down/up |\n");
    for (const V& v : vs) {
        for (int k = 0; k < n; ++k) Graded[k] = std::clamp(G0[k], N[k].Lb - v.dn, N[k].Lb + v.up);
        gTotal = v.dn;
        Cfg c{ GRADED, true, {}, 1e9f }; if (const char* e = getenv("CENSUS_P")) c.par.p = (float)atof(e);
        const auto s = Falls(Candidates(c, {}, false), 0.5f);
        int none; const auto sp = Spacing(s, &none);
        const HardFn f = Rock(c, {});
        std::vector<float> hard(n); for (int k = 0; k < n; ++k) hard[k] = f(N[k], (Graded[k] - N[k].depth) / SCL);
        const std::vector<float> L = Solve(GRADED, hard, 1e9f);
        std::vector<char> slow(n, 0); double s05 = 0, s15 = 0, s65 = 0, s20 = 0, m5 = 0, m50 = 0, strip = 0; float maxDn = 0, maxUp = 0; int at = 0, el = 0; std::vector<float> mv;
        for (int k = 0; k < n; ++k) {
            if (N[k].lake) continue;
            const float dm = fabsf(L[k] - N[k].Lb);
            if (dm > 5) { m5 += LenOf(k) / 1000; strip += LenOf(k) * 2.0 * dm / 0.577 / 1e6; } // both sides laid back at 30 degrees
            if (dm > 50) m50 += LenOf(k) / 1000;
            maxDn = std::max(maxDn, N[k].Lb - L[k]); maxUp = std::max(maxUp, L[k] - N[k].Lb);
            if (!Eligible(k)) continue;
            ++el; mv.push_back(dm); at += (G0[k] - N[k].Lb < -v.dn) || (G0[k] - N[k].Lb > v.up);
            const float sl = (L[k] - Interp(L, Go(k, 500.0f))) / 500.0f;
            const float len = LenOf(k) / 1000;
            if (sl < 0.005f) s05 += len;
            if (sl < 0.015f) { s15 += len; slow[k] = 1; }
            if (sl >= 0.065f) s65 += len;
            if (sl >= 0.2f) s20 += len;
        }
        std::vector<float> run(n, 0.0f); float longest = 0; double longKm = 0; int longN = 0;
        for (int k : TOPO) {
            if (!slow[k]) continue;
            float up = 0; for (int j : KIDS[k]) up = std::max(up, run[j]);
            run[k] = up + LenOf(k); longest = std::max(longest, run[k]);
            const int p = N[k].p;
            if ((p < 0 || !slow[p]) && run[k] >= 1000) { ++longN; longKm += run[k] / 1000; }
        }
        std::sort(mv.begin(), mv.end());
        printf("| %s | %.2f | %zu | %.1f | %.0f/%.0f | %.0f | %.0f (%.0f%%) | %.0f | %d (%.0f) | %.0f%% | %.0f%% | %.0f%% | %.1f/%.1f | %.0f | %.0f | %.0f | %.0f/%.0f |\n",
               v.name, 100.0 * s.size() / KM4, s.size(), KM4 / std::max<size_t>(1, s.size()), Q(sp, .5f), Q(sp, .9f), s05, s15, 100 * s15 / KM4, longest, longN, longKm,
               100 * s65 / KM4, 100 * s20 / KM4, 100.0 * at / el, Q(mv, .5f), Q(mv, .9f), m5, m50, strip, maxDn, maxUp);
        fflush(stdout);
    }
    Graded = G0; gTotal = 1e9f;
    // today's game profile, same slow-river measures
    {
        std::vector<float> L(n); for (int k = 0; k < n; ++k) L[k] = N[k].La;
        double s05 = 0, s15 = 0, s65 = 0, s20 = 0; std::vector<char> slow(n, 0);
        for (int k = 0; k < n; ++k) { if (!Eligible(k)) continue; const float sl = (L[k] - Interp(L, Go(k, 500.0f))) / 500.0f, len = LenOf(k) / 1000;
            if (sl < 0.005f) s05 += len; if (sl < 0.015f) { s15 += len; slow[k] = 1; } if (sl >= 0.065f) s65 += len; if (sl >= 0.2f) s20 += len; }
        std::vector<float> run(n, 0.0f); float longest = 0;
        for (int k : TOPO) { if (!slow[k]) continue; float up = 0; for (int j : KIDS[k]) up = std::max(up, run[j]); run[k] = up + LenOf(k); longest = std::max(longest, run[k]); }
        printf("today's game (with its falls): <0.5%% %.0f km, <1.5%% %.0f km, longest %.0f m, >6.5%% %.0f km, >20%% %.0f km\n", s05, s15, longest, s65, s20);
    }
    // graded-base deviation and levels, eligible nodes
    std::vector<float> lv, d; for (int k = 0; k < n; ++k) if (Eligible(k)) { lv.push_back(N[k].Lb); d.push_back(G0[k] - N[k].Lb); }
    std::sort(lv.begin(), lv.end()); std::sort(d.begin(), d.end());
    printf("today level p10/50/90 %.0f %.0f %.0f; graded-today p5/10/25/50/75/90/95 %.0f %.0f %.0f %.0f %.0f %.0f %.0f\n", Q(lv,.1f), Q(lv,.5f), Q(lv,.9f), Q(d,.05f), Q(d,.1f), Q(d,.25f), Q(d,.5f), Q(d,.75f), Q(d,.9f), Q(d,.95f));
}

static void Extra2() {
    const int n = (int)N.size();
    const std::vector<float> G0 = Graded;
    std::vector<float> dist(n, 0.0f), mouth(n, 0.0f);
    for (int i = n - 1; i >= 0; --i) { const int k = TOPO[i], p = N[k].p; if (p < 0) mouth[k] = N[k].Lb; else { mouth[k] = mouth[p]; dist[k] = dist[p] + N[k].len; } }
    printf("| variant | falls/100 km eligible | km per fall | <0.5%% km | <1.5%% km | stretches>=1 km of <0.5%% (km) | longest <0.5%% m | max lowered m | max raised m |\n");
    auto run = [&](const char* name, float cut) {
        Cfg c{ GRADED, true, {}, cut }; if (const char* e = getenv("CENSUS_P")) c.par.p = (float)atof(e);
        const auto s = Falls(Candidates(c, {}, false), 0.5f);
        const HardFn f = Rock(c, {});
        std::vector<float> hard(n); for (int k = 0; k < n; ++k) hard[k] = f(N[k], (Graded[k] - N[k].depth) / SCL);
        const std::vector<float> L = Solve(GRADED, hard, cut);
        double s05 = 0, s15 = 0, lk = 0; float lo = 0, hi = 0, longest = 0; int ns = 0; std::vector<char> slow(n, 0); std::vector<float> r(n, 0.0f);
        for (int k = 0; k < n; ++k) {
            if (N[k].lake) continue;
            lo = std::max(lo, N[k].Lb - L[k]); hi = std::max(hi, L[k] - N[k].Lb);
            if (!Eligible(k)) continue;
            const float sl = (L[k] - Interp(L, Go(k, 500.0f))) / 500.0f;
            if (sl < 0.005f) { s05 += LenOf(k) / 1000; slow[k] = 1; }
            if (sl < 0.015f) s15 += LenOf(k) / 1000;
        }
        for (int k : TOPO) {
            if (!slow[k]) continue;
            float up = 0; for (int j : KIDS[k]) up = std::max(up, r[j]);
            r[k] = up + LenOf(k); longest = std::max(longest, r[k]);
            if ((N[k].p < 0 || !slow[N[k].p]) && r[k] >= 1000) { ++ns; lk += r[k] / 1000; }
        }
        printf("| %s | %.2f | %.1f | %.0f | %.0f | %d (%.0f) | %.0f | %.0f | %.0f |\n", name, 100.0f * s.size() / KM4, KM4 / std::max<size_t>(1, s.size()), s05, s15, ns, lk, longest, lo, hi);
        fflush(stdout);
    };
    char nm[96];
    for (float D : { 0.0f, 50.0f, 100.0f, 200.0f })
        for (float cut : { 20.0f }) {
            for (int k = 0; k < n; ++k) Graded[k] = std::clamp(G0[k], N[k].Lb - D, N[k].Lb + D);
            snprintf(nm, sizeof nm, "graded, +-%.0f, rock cut %.0f", D, cut); run(nm, cut);
        }
    for (float X : { 2000.0f, 5000.0f })
        for (float D : { 50.0f, 100.0f, 200.0f }) {
            gTotal = D;
            for (int k = 0; k < n; ++k) {
                const float base = std::clamp(G0[k], N[k].Lb - D, N[k].Lb + D);
                const float cap = mouth[k] + 0.004f * std::min(dist[k], X) + 0.1f * std::max(0.0f, dist[k] - X);
                Graded[k] = std::min(base, std::max(cap, N[k].Lb - D));
            }
            snprintf(nm, sizeof nm, "total <=%.0f + slow coast, last %.0f km", D, X / 1000); run(nm, 1e9f);
        }
    gTotal = 1e9f;
    Graded = G0;
}

static void Check() {
    const int n = (int)N.size();
    Cfg c{ GRADED, true, {}, 1e9f };
    std::vector<char> above5(n, 0); int below = 0, links = 0, cliffs = 0; float worst = 0, cliff = 0;
    for (int i = n - 1; i >= 0; --i) {
        const int k = TOPO[i], p = N[k].p; if (p < 0) continue;
        const float up = Graded[p] - Graded[k];
        if (up > 0.01f) { ++below; worst = std::max(worst, up); links += Eligible(k); }
        above5[k] = above5[p] || up > 5.0f;
        if (Eligible(k) && N[p].filled == 0 && N[k].filled && Graded[k] - Graded[p] > 5.0f) { ++cliffs; cliff = std::max(cliff, Graded[k] - Graded[p]); }
    }
    double km5 = 0; for (int k = 0; k < n; ++k) if (Eligible(k) && above5[k]) km5 += LenOf(k) / 1000;
    const auto v = Falls(Candidates(c, {}, false), 0.5f); int bad = 0; for (const Site& s : v) bad += above5[s.k];
    std::vector<float> d; for (int k = 0; k < n; ++k) if (Eligible(k)) d.push_back(Graded[k] - N[k].Lb); std::sort(d.begin(), d.end());
    printf("nodes under their downstream node %d (up to %.0f m), eligible uphill links %d, eligible km above an uphill step > 5 m %.0f (%.0f%%)\n", below, worst, links, km5, 100 * km5 / KM4);
    printf("headline falls %zu, of them above such a step %d\n", v.size(), bad);
    printf("eligible links that step down > 5 m out of a lake or filled node %d (largest %.0f m)\n", cliffs, cliff);
    printf("base minus today, eligible: p10 %.0f median %.0f p90 %.0f min %.0f max %.0f\n", Q(d, .1f), Q(d, .5f), Q(d, .9f), Q(d, 0.0f), Q(d, 1.0f));
}

// ---- one solved bed, over the nodes in `in` (empty = all) ----
struct M { double km = 0, s05 = 0, s15 = 0, s65 = 0, s20 = 0, m5 = 0, m50 = 0, strip = 0; int falls = 0, faults = 0, uphill = 0; float lo = 0, hi = 0, p50 = 0, p90 = 0, longest = 0; };
static M Measure(const Cfg& c, const std::vector<char>& in) {
    const int n = (int)N.size(); M m;
    const auto cand = Candidates(c, {}, false);
    for (const Site& s : Falls(cand, 0.5f)) m.falls += in.empty() || in[s.k];
    std::vector<Site> fa; for (const Site& s : cand) if (s.fault) fa.push_back(s);
    for (const Site& s : Dedup(fa)) m.faults += in.empty() || in[s.k];
    const HardFn f = Rock(c, {});
    const std::vector<float> B = BaseLevels(c.base);
    std::vector<float> hard(n); for (int k = 0; k < n; ++k) hard[k] = f(N[k], (B[k] - N[k].depth) / SCL);
    const std::vector<float> L = Solve(c.base, hard, c.limit);
    std::vector<float> mv, run(n, 0.0f); std::vector<char> slow(n, 0);
    for (int k = 0; k < n; ++k) {
        if (N[k].p >= 0 && L[k] < L[N[k].p] - 0.01f) ++m.uphill;
        if (N[k].lake || (!in.empty() && !in[k])) continue;
        const float dm = fabsf(L[k] - N[k].Lb);
        m.lo = std::max(m.lo, N[k].Lb - L[k]); m.hi = std::max(m.hi, L[k] - N[k].Lb);
        if (dm > 5) { m.m5 += LenOf(k) / 1000; m.strip += LenOf(k) * 2.0 * dm / 0.577 / 1e6; }
        if (dm > 50) m.m50 += LenOf(k) / 1000;
        if (!Eligible(k)) continue;
        const float len = LenOf(k) / 1000, sl = (L[k] - Interp(L, Go(k, 500.0f))) / 500.0f;
        m.km += len; mv.push_back(dm);
        if (sl < 0.005f) m.s05 += len;
        if (sl < 0.015f) { m.s15 += len; slow[k] = 1; }
        if (sl >= 0.065f) m.s65 += len;
        if (sl >= 0.2f) m.s20 += len;
    }
    for (int k : TOPO) { if (!slow[k]) continue; float up = 0; for (int j : KIDS[k]) up = std::max(up, run[j]); run[k] = up + LenOf(k); m.longest = std::max(m.longest, run[k]); }
    std::sort(mv.begin(), mv.end()); m.p50 = Q(mv, .5f); m.p90 = Q(mv, .9f);
    if (in.empty()) m.km = KM4; // the census's own denominator (mouth nodes included)
    return m;
}
static void Head() {
    printf("| bed | km per fall | falls/100 km | falls | fault crossings (apart) | <0.5%% km | <1.5%% km | longest <1.5%% km | >6.5%% | >20%% | move p50/p90 m | moved >5 m km | >50 m km | strip km2 | max down/up m | uphill links |\n|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|\n");
}
static void Row(const char* name, const Cfg& c) {
    const M m = Measure(c, {});
    printf("| %s | %.1f | %.2f | %d | %d | %.0f | %.0f | %.1f | %.1f%% | %.1f%% | %.0f/%.0f | %.0f | %.0f | %.0f | %.0f/%.0f | %d |\n", name, m.km / std::max(1, m.falls), 100.0 * m.falls / m.km, m.falls, m.faults,
           m.s05, m.s15, m.longest / 1000, 100 * m.s65 / m.km, 100 * m.s20 / m.km, m.p50, m.p90, m.m5, m.m50, m.strip, m.lo, m.hi, m.uphill);
    fflush(stdout);
}

// Step 1 (today's ground) and every step 2 limit, both interbed probabilities.
static void Plan() {
    const int n = (int)N.size();
    const std::vector<float> G0 = Graded;
    printf("seed %u eligible %.0f km\n", SEED, KM4);
    for (float p : { 0.3f, 0.4f }) {
        Par par; par.p = p;
        printf("\n### interbed probability %.1f\n", p); Head();
        char nm[96];
        for (float cut : { 6.0f, 20.0f }) { snprintf(nm, sizeof nm, "step 1: today's ground, %.0f m cut", cut); Row(nm, { GAME, true, par, cut }); }
        for (float D : { 50.0f, 100.0f, 200.0f }) {
            for (int k = 0; k < n; ++k) Graded[k] = std::clamp(G0[k], N[k].Lb - D, N[k].Lb + D);
            snprintf(nm, sizeof nm, "floor +-%.0f, 20 m cut", D); Row(nm, { GRADED, true, par, 20.0f });
        }
        for (float D : { 50.0f, 100.0f, 120.0f, 200.0f }) {
            for (int k = 0; k < n; ++k) Graded[k] = std::clamp(G0[k], N[k].Lb - D, N[k].Lb + D);
            gTotal = D; snprintf(nm, sizeof nm, "hard limit %.0f on the final bed", D); Row(nm, { GRADED, true, par, 1e9f }); gTotal = 1e9f;
        }
        Graded = G0;
        Row("no limit (census headline base)", { GRADED, true, par, 1e9f });
    }
}

// Fitted floor inside today +-D (never under the mouth): every link no steeper than smax where the band allows it, and
// otherwise as near the graded base G as the band and "downhill" permit. G must itself run downhill.
static std::vector<float> Fit(const std::vector<float>& G, float D, float smax) {
    const int n = (int)N.size();
    std::vector<float> lo(n), hi(n), mouth(n), L(n);
    for (int i = n - 1; i >= 0; --i) { const int k = TOPO[i], p = N[k].p; mouth[k] = p < 0 ? N[k].Lb : mouth[p]; }
    for (int k = 0; k < n; ++k) { const bool fix = N[k].p < 0; lo[k] = fix ? N[k].Lb : std::max(N[k].Lb - D, mouth[k]); hi[k] = fix ? N[k].Lb : N[k].Lb + D; }
    for (int k : TOPO) { // sources first: what the rivers above allow
        const int p = N[k].p; if (p < 0) continue;
        lo[k] = std::min(lo[k], hi[k]);
        hi[p] = std::min(hi[p], hi[k]); if (N[p].p >= 0) lo[p] = std::max(lo[p], lo[k] - smax * LenOf(k));
    }
    for (int i = n - 1; i >= 0; --i) { // downstream first
        const int k = TOPO[i], p = N[k].p; if (p < 0) { L[k] = N[k].Lb; continue; }
        const float a = std::max(std::min(lo[k], hi[k]), L[p]), b = std::max(a, std::min(hi[k], L[p] + smax * LenOf(k)));
        L[k] = std::clamp(G[k], a, b);
    }
    return L;
}
static void Fitted() {
    const std::vector<float> G0 = Graded;
    printf("seed %u eligible %.0f km\n", SEED, KM4);
    for (float p : { 0.3f, 0.4f }) {
        Par par; par.p = p;
        printf("\n### interbed probability %.1f, floor +-100, 20 m cut\n", p); Head();
        for (float smax : { 0.20f, 0.15f, 0.10f, 0.05f }) {
            Graded = Fit(G0, 100.0f, smax);
            char nm[96]; snprintf(nm, sizeof nm, "fitted floor, links <= %.0f%%", 100 * smax); Row(nm, { GRADED, true, par, 20.0f });
        }
    }
    const std::vector<float> Z = Fit(G0, 100.0f, 0.2f);
    double forced = 0; for (int k = 0; k < (int)N.size(); ++k) if (Eligible(k) && Z[k] - Z[N[k].p] > 0.2f * LenOf(k) + 0.01f) forced += LenOf(k) / 1000;
    printf("\nlinks whose floor is still above 20%% after fitting: %.1f km (%.1f%%)\n", forced, 100 * forced / KM4);
    Graded = G0;
}

// Coast shaping on two drainage trees: within X km of the mouth, rivers of at least A km2 are held to 0.4%.
static void Basins() {
    const int n = (int)N.size();
    const std::vector<float> G0 = Graded;
    std::vector<int> root(n); std::vector<float> dist(n, 0.0f);
    for (int i = n - 1; i >= 0; --i) { const int k = TOPO[i], p = N[k].p; root[k] = p < 0 ? k : root[p]; if (p >= 0) dist[k] = dist[p] + N[k].len; }
    std::vector<double> km(n, 0.0); std::vector<std::vector<float>> lv(n);
    for (int k = 0; k < n; ++k) if (Eligible(k)) { km[root[k]] += LenOf(k) / 1000; lv[root[k]].push_back(N[k].Lb - N[root[k]].Lb); }
    // The two basins (40 km or more of eligible river) with the most falls on the unshaped floor at 0.4: where the choice bites.
    std::vector<float> base(n); for (int k = 0; k < n; ++k) base[k] = std::clamp(G0[k], N[k].Lb - 100.0f, N[k].Lb + 100.0f);
    const bool fitted = getenv("CENSUS_BASE") && std::string(getenv("CENSUS_BASE")) == "fit";
    if (fitted) base = Fit(G0, 100.0f, 0.15f);
    std::vector<int> nf(n, 0);
    { Par par; par.p = 0.4f; Graded = base; for (const Site& s : Falls(Candidates({ GRADED, true, par, 20.0f }, {}, false), 0.5f)) ++nf[root[s.k]]; }
    std::vector<std::pair<int, int>> big;
    for (int r = 0; r < n; ++r) if (km[r] >= 40.0) { std::sort(lv[r].begin(), lv[r].end()); big.push_back({ nf[r], r }); }
    std::sort(big.rbegin(), big.rend());
    if (big.size() < 2) return;
    const std::pair<const char*, int> B[3] = { { "basin A (most falls)", big[0].second }, { "basin B (second most)", big[1].second }, { "all rivers", -1 } };
    printf("seed %u: %zu basins of 40 km or more eligible river; %s, 20 m cut\n", SEED, big.size(), fitted ? "fitted floor +-100, links <= 15%" : "clamped floor +-100");
    struct V { float X, A; };
    const V vs[] = { {0,0}, {2000,100}, {5000,100}, {2000,20}, {5000,20}, {10000,20}, {2000,4}, {5000,4} };
    for (const auto& b : B) {
        std::vector<char> in; double basinKm = KM4;
        if (b.second >= 0) { in.assign(n, 0); for (int k = 0; k < n; ++k) in[k] = root[k] == b.second; basinKm = km[b.second]; }
        float far = 0; for (int k = 0; k < n; ++k) if (Eligible(k) && (in.empty() || in[k])) far = std::max(far, dist[k]);
        printf("\n### %s: %.0f km eligible, longest course %.1f km", b.first, basinKm, far / 1000);
        if (b.second >= 0) printf(", median %.0f m above its mouth", Q(lv[b.second], .5f));
        printf("\n| slow reach | falls p0.3 | km per fall p0.3 | falls p0.4 | km per fall p0.4 | <0.5%% km | <1.5%% km | longest <1.5%% km | >20%% | max lowered m | uphill |\n|---|---|---|---|---|---|---|---|---|---|---|\n");
        for (const V& v : vs) {
            for (int k = 0; k < n; ++k) {
                Graded[k] = base[k];
                if (v.X > 0 && N[k].q >= v.A * 1e6f) { // q: drainage, m2
                    const float cap = N[root[k]].Lb + 0.004f * std::min(dist[k], v.X) + 0.1f * std::max(0.0f, dist[k] - v.X);
                    Graded[k] = std::min(base[k], std::max(cap, N[k].Lb - 100.0f));
                }
            }
            for (int k : TOPO) { const int p = N[k].p; if (p >= 0) Graded[p] = std::min(Graded[p], Graded[k]); } // still downhill
            Par par3, par4; par4.p = 0.4f;
            const M a = Measure({ GRADED, true, par3, 20.0f }, in), m = Measure({ GRADED, true, par4, 20.0f }, in);
            char nm[96]; if (v.X == 0) snprintf(nm, sizeof nm, "none"); else snprintf(nm, sizeof nm, "last %.0f km, rivers >= %.0f km2", v.X / 1000, v.A);
            printf("| %s | %d | %.1f | %d | %.1f | %.0f | %.0f | %.1f | %.0f%% | %.0f | %d |\n", nm, a.falls, a.km / std::max(1, a.falls), m.falls, m.km / std::max(1, m.falls),
                   m.s05, m.s15, m.longest / 1000, 100 * m.s20 / m.km, m.lo, m.uphill);
            fflush(stdout);
        }
    }
    Graded = G0;
}

// Why interbed probability stops adding falls: each probability against 10 shifted layerings.
static void Sweep() {
    const int n = (int)N.size();
    const std::vector<float> G0 = Graded;
    printf("seed %u\n| bed | interbed probability | falls/100 km | shifted mean [range] | sediment | granite | basalt | karst falls |\n|---|---|---|---|---|---|---|---|\n", SEED);
    for (int v = 0; v < 2; ++v) {
        for (int k = 0; k < n; ++k) Graded[k] = v ? std::clamp(G0[k], N[k].Lb - 100.0f, N[k].Lb + 100.0f) : G0[k];
        for (float p : { 0.1f, 0.2f, 0.3f, 0.4f, 0.5f, 0.7f }) {
            Cfg c{ GRADED, true, {}, v ? 20.0f : 1e9f }; c.par.p = p;
            const auto s = Falls(Candidates(c, {}, false), 0.5f);
            const Null z = NullTest(c, s, 0.5f);
            int prov[4] = {}; for (const Site& x : s) ++prov[N[x.k].col.province & 3];
            printf("| %s | %.1f | %.2f | %.2f [%.2f-%.2f] | %d | %d | %d | %d |\n", v ? "floor +-100, 20 m cut" : "no limit", p, 100.0f * s.size() / KM4, z.mean, z.lo, z.hi, prov[0], prov[1], prov[2], prov[3]);
            fflush(stdout);
        }
    }
    Graded = G0;
}

static int Run(int argc, char** argv);
int main(int argc, char** argv) {
    const int r = Run(argc, argv);
    printf("\nuphill links = %d (worst of %d solved profiles)\n", UPHILL, SOLVES);
    return r;
}
static int Run(int argc, char** argv) {
    if (argc < 5) return 2;
    SEED = (unsigned)atoi(argv[3]);
    const std::string out = argv[4];
    {
        std::ifstream in(argv[2]); std::string line;
        while (std::getline(in, line)) {
            const auto v = Split(line);
            Node nd; nd.p = stoi(v[1]); nd.Lb = stof(v[2]); nd.La = stof(v[3]); nd.floorL = stof(v[4]); nd.filled = stoi(v[5]);
            nd.s = stof(v[6]); nd.depth = stof(v[7]); nd.len = stof(v[8]); nd.hard = stof(v[9]); nd.erod = stof(v[10]);
            N.push_back(nd);
        }
    }
    std::vector<std::vector<std::string>> cs, ch, cf;
    {
        std::ifstream in(argv[1]); std::string line;
        while (std::getline(in, line)) {
            if (line.rfind("CMETA,radius ", 0) == 0) {
                unsigned sd = 0; int pieces = 0;
                if (sscanf(line.c_str(), "CMETA,radius %f,seed %u,pieces %d,strata scale %f", &R, &sd, &pieces, &SCL) != 4 || sd != SEED || pieces != (int)N.size()) { fprintf(stderr, "meta mismatch %s\n", line.c_str()); return 1; }
            } else if (line.rfind("CC,", 0) == 0) {
                const auto v = Split(line); Node& nd = N[stoi(v[1])];
                nd.dir = { stof(v[2]), stof(v[3]), stof(v[4]) };
                nd.col.province = (uint8_t)stoi(v[5]); nd.col.hardShare = (uint8_t)stoi(v[6]); nd.col.offset = stof(v[7]); nd.col.thick = stof(v[8]);
                nd.col.pinch = stof(v[9]); nd.col.caprock = stof(v[10]); nd.canyon = stof(v[11]); nd.fault = stof(v[12]);
            } else if (line.rfind("CP,", 0) == 0) {
                const auto v = Split(line); Node& nd = N[stoi(v[1])];
                if (nd.p < 0) nd.len = stof(v[5]);
                nd.q = stof(v[12]); nd.lake = stoi(v[13]);
            } else if (line.rfind("CF,", 0) == 0) cf.push_back(Split(line));
            else if (line.rfind("CS,", 0) == 0) cs.push_back(Split(line));
            else if (line.rfind("CH,", 0) == 0) ch.push_back(Split(line));
        }
    }
    const int n = (int)N.size();
    KIDS.assign(n, {}); MAINUP.assign(n, -1);
    std::vector<int> indeg(n, 0);
    for (int k = 0; k < n; ++k) if (N[k].p >= 0) { KIDS[N[k].p].push_back(k); ++indeg[N[k].p]; }
    for (int k = 0; k < n; ++k) if (!indeg[k]) TOPO.push_back(k);
    for (size_t i = 0; i < TOPO.size(); ++i) { const int p = N[TOPO[i]].p; if (p >= 0 && --indeg[p] == 0) TOPO.push_back(p); }
    if ((int)TOPO.size() != n) { fprintf(stderr, "cycle\n"); return 1; }
    for (int k = 0; k < n; ++k) for (int j : KIDS[k]) if (MAINUP[k] < 0 || N[j].q > N[MAINUP[k]].q) MAINUP[k] = j;
    for (int k = 0; k < n; ++k) { if (!N[k].lake) { KM += LenOf(k) / 1000; if (N[k].q >= 4e6f) KM4 += LenOf(k) / 1000; } }
    BuildGraded();
    unsigned long long rng = 12345 + SEED;
    for (int i = 0; i < 10; ++i) {
        rng = rng * 6364136223846793005ull + 1442695040888963407ull; const float a = (float)((rng >> 40) / 16777216.0);
        rng = rng * 6364136223846793005ull + 1442695040888963407ull; const float b = (float)((rng >> 40) / 16777216.0);
        SHIFTS.push_back({ 400.0f * a - 200.0f, 1200.0f * b - 600.0f });
    }

    if (argc > 5) {
        const std::string mode = argv[5];
        if (mode == "plan") Plan(); else if (mode == "fit") Fitted(); else if (mode == "basin") Basins(); else if (mode == "sweep") Sweep();
        else if (mode == "check") Check(); else Extra(cf);
        return 0;
    }

    // ---- faithfulness: the game's rock and the game's levels, re-made offline ----
    {
        int rockBad = 0, levBad = 0; float worst = 0;
        std::vector<float> hard(n);
        for (int k = 0; k < n; ++k) { hard[k] = HardA(N[k], (N[k].Lb - N[k].depth) / SCL, {}); rockBad += fabsf(hard[k] - N[k].hard) > 1e-4f; }
        const std::vector<float> L = Solve(GAME, hard, 6.0f);
        for (int k = 0; k < n; ++k) { const float e = fabsf(L[k] - N[k].La); worst = std::max(worst, e); levBad += e > 0.05f; }
        printf("=== seed %u: nodes %d, river %.0f km, eligible %.0f km\n", SEED, n, KM, KM4);
        printf("check: rock differs from the game at %d nodes; re-solved levels differ by > 0.05 m at %d, worst %.3f m\n", rockBad, levBad, worst);
        int lowered = 0; float cutMax = 0; for (int k = 0; k < n; ++k) if (N[k].Lb - N[k].La > 0.01f) { ++lowered; cutMax = std::max(cutMax, N[k].Lb - N[k].La); }
        printf("game profile step: %d nodes lowered, most %.2f m\n", lowered, cutMax);
        int prov[4] = {}; double mh = 0, ml = 0; for (int k = 0; k < n; ++k) if (Eligible(k)) { ++prov[N[k].col.province & 3]; mh += N[k].hard * N[k].len; ml += N[k].len; }
        printf("eligible nodes by province (sediment, granite, basalt, karst): %d %d %d %d; mean bed hardness %.3f\n", prov[0], prov[1], prov[2], prov[3], mh / ml);
    }

    const struct { const char* name; Cfg c; } cols[3] = { { "A preliminary (today's rock and levels)", { GAME, false, {} } }, { "B (new rock, graded base)", { GRADED, true, {} } }, { "B on today's levels (comparison)", { GAME, true, {} } } };
    const float LIM[3] = { 1e9f, 6.0f, 12.0f };
    const char* LN[3] = { "unlimited", "6", "12" };
    const float SH[3] = { 1.0f / 3.0f, 0.5f, 2.0f / 3.0f };

    printf("\n## falls per 100 km eligible river (per 100 km all river); null = mean [range] of 10 shifts\n");
    printf("| column | limit m | share >= 1/3 | share >= 1/2 (rule) | share >= 2/3 | null at 1/2 | sites unchanged within 50 m | falls on slope > 20%% |\n|---|---|---|---|---|---|---|---|\n");
    for (const auto& col : cols)
        for (int l = 0; l < 3; ++l) {
            Cfg c = col.c; c.limit = LIM[l];
            const auto cand = Candidates(c, {}, false);
            printf("| %s | %s |", col.name, LN[l]);
            for (float sh : SH) { const auto v = Falls(cand, sh); printf(" %.2f (%.2f) |", 100.0f * v.size() / KM4, 100.0f * v.size() / KM); }
            const auto v = Falls(cand, 0.5f); const Null z = NullTest(c, v, 0.5f);
            int steep = 0; for (const Site& s : v) steep += s.slope >= 0.20f;
            printf(" %.2f [%.2f-%.2f] | %.0f%% | %.0f%% |\n", z.mean, z.lo, z.hi, z.same, v.empty() ? 0.0 : 100.0 * steep / v.size());
            fflush(stdout);
        }
    printf("\n## distributions over links with > 5 m rock drop and a stored cause (links, before the share rule and the 200 m dedup)\n");
    printf("| column | limit m | share <0.1 | 0.1-1/3 | 1/3-1/2 | 1/2-2/3 | >=2/3 | extra <1 m | 1-3 | 3-5.99 | 5.99-6.01 | 6-12 | >12 | max extra m |\n|---|---|---|---|---|---|---|---|---|---|---|---|---|---|\n");
    for (const auto& col : cols)
        for (int l = 0; l < 3; ++l) {
            Cfg c = col.c; c.limit = LIM[l];
            const auto cand = Candidates(c, {}, false);
            const float se[6] = { -1e30f, 0.1f, 1.0f / 3, 0.5f, 2.0f / 3, 1e30f }, ee[7] = { -1e30f, 1, 3, 5.99f, 6.01f, 12, 1e30f };
            int sb[5] = {}, eb[6] = {}; float mx = 0;
            for (const Site& s : cand) { for (int i = 0; i < 5; ++i) if (s.share >= se[i] && s.share < se[i + 1]) ++sb[i]; for (int i = 0; i < 6; ++i) if (s.extra >= ee[i] && s.extra < ee[i + 1]) ++eb[i]; mx = std::max(mx, s.extra); }
            printf("| %s | %s |", col.name, LN[l]);
            for (int v : sb) printf(" %d |", v);
            for (int v : eb) printf(" %d |", v);
            printf(" %.1f |\n", mx);
        }
    for (const auto& col : cols) {
        const HardFn f = Rock(col.c, {});
        const std::vector<float> B = BaseLevels(col.c.base);
        std::vector<float> hard(n);
        for (int k = 0; k < n; ++k) hard[k] = f(N[k], (B[k] - N[k].depth) / SCL);
        for (int l = 0; l < 3; ++l) {
            const std::vector<float> L = Solve(col.c.base, hard, LIM[l]);
            int el = 0, low = 0, at = 0; std::vector<float> cut;
            for (int k = 0; k < n; ++k) if (Eligible(k)) { ++el; const float c = B[k] - L[k]; if (c > 0.01f) { ++low; cut.push_back(c); } at += c > LIM[l] - 0.1f; }
            std::sort(cut.begin(), cut.end());
            printf("%s, limit %s: %d eligible nodes, %d lowered (median %.1f, p90 %.1f, deepest %.1f m), %d within 0.1 m of the limit\n", col.name, LN[l], el, low, Q(cut, .5f), Q(cut, .9f), Q(cut, 1.0f), at);
        }
    }

    printf("\n## sensitivity, share >= 1/2: falls per 100 km eligible / null mean; B also sites unchanged\n");
    printf("| row | p | median | contrast | cap | A 6 m | A unlimited | B 6 m | B unlimited | B unlimited unchanged |\n|---|---|---|---|---|---|---|---|---|---|\n");
    struct Row { const char* name; float p, med, con, cap; bool meanU; };
    for (const Row& w : { Row{ "base", .3f, 8, .3f, .2f, false }, Row{ "few interbeds", .1f, 8, .3f, .2f, false }, Row{ "many interbeds", .5f, 8, .3f, .2f, false },
                          Row{ "thin", .3f, 4, .3f, .2f, false }, Row{ "thick", .3f, 16, .3f, .2f, false }, Row{ "strict rule", .3f, 8, .4f, .4f, false },
                          Row{ "loose rule", .3f, 8, .2f, 0, false }, Row{ "uniform = reach mean", .3f, 8, .3f, .2f, true } }) {
        printf("| %s | %.1f | %.0f | %.1f | %.1f |", w.name, w.p, w.med, w.con, w.cap);
        float same = 0;
        for (int i = 0; i < 2; ++i)
            for (float lim : { 6.0f, 1e9f }) {
                Cfg c = cols[i].c; c.par = { w.p, w.med, w.con, w.cap }; c.limit = lim; c.meanU = w.meanU;
                const auto v = Falls(Candidates(c, {}, false), 0.5f); const Null z = NullTest(c, v, 0.5f);
                printf(" %.2f / %.2f |", 100.0f * v.size() / KM4, z.mean); same = z.same;
            }
        printf(" %.0f%% |\n", same); fflush(stdout);
    }

    for (const auto& col : cols)
        for (int l = 0; l < 2; ++l) {
            Cfg c = col.c; c.limit = LIM[l];
            const auto cand = Candidates(c, {}, true);
            const auto r = Falls(cand, 0.5f); const Null z = NullTest(c, r, 0.5f);
            printf("\n## %s, limit %s, share >= 1/2\n| | per 100 km eligible | per 100 km all | sites |\n|---|---|---|---|\n", col.name, LN[l]);
            auto row = [&](const char* nm, size_t m) { printf("| %s | %.2f | %.2f | %zu |\n", nm, 100.0f * m / KM4, 100.0f * m / KM, m); };
            row("falls (each site once)", r.size()); row("fault (first)", Falls(cand, 0.5f, 1).size()); row("hard over soft", Falls(cand, 0.5f, 2).size()); row("granite fracture zone", Falls(cand, 0.5f, 3).size());
            int none; const auto sp = Spacing(r, &none);
            printf("spacing to the next fall downstream along eligible rivers: median %.0f m, p90 %.0f m (n %zu; %d falls have none below)\n", Q(sp, .5f), Q(sp, .9f), sp.size(), none);
            std::vector<float> dr, ex; for (const Site& s : r) { dr.push_back(s.drop); ex.push_back(s.extra); } std::sort(dr.begin(), dr.end()); std::sort(ex.begin(), ex.end());
            printf("drop m: median %.1f, p90 %.1f, max %.1f; extra m: median %.1f, p90 %.1f, max %.1f\n", Q(dr, .5f), Q(dr, .9f), Q(dr, 1.0f), Q(ex, .5f), Q(ex, .9f), Q(ex, 1.0f));
            int face[5] = {}, m = 0, tiered = 0; for (const Site& s : r) { ++face[s.face]; ++m; tiered += s.tiers >= 2; }
            printf("faces (%d):", m); for (int i = 0; i < 5; ++i) printf(" %s %.0f%%", CLS[i], m ? 100.0 * face[i] / m : 0.0); printf("; tiered %.0f%%\n", m ? 100.0 * tiered / m : 0.0);
            double km[5] = {}; int cnt[5] = {};
            const std::vector<float> B = BaseLevels(c.base);
            for (int k = 0; k < n; ++k) if (Eligible(k)) km[Cls((B[k] - Interp(B, Go(k, 500.0f))) / 500.0f)] += LenOf(k) / 1000;
            for (const Site& s : r) ++cnt[Cls(s.slope)];
            printf("| slope (500 m, base profile) | <1.5%% | 1.5-3%% | 3-6.5%% | 6.5-20%% | >20%% |\n|---|---|---|---|---|---|\n| eligible km |"); for (int i = 0; i < 5; ++i) printf(" %.0f |", km[i]);
            printf("\n| falls |"); for (int i = 0; i < 5; ++i) printf(" %d |", cnt[i]);
            printf("\n| falls per 100 km |"); for (int i = 0; i < 5; ++i) printf(" %.2f |", km[i] > 0 ? 100.0 * cnt[i] / km[i] : 0.0);
            printf("\n| falls after a shift (mean) |"); for (int i = 0; i < 5; ++i) printf(" %.1f |", z.bySlope[i]);
            printf("\n");
            if (!(col.c.b && col.c.base == GAME)) {
                FILE* o = fopen((out + "/sites2_" + (col.c.b ? "B" : "A") + (l == 0 ? "_unlimited" : "_6m") + "_seed" + std::to_string(SEED) + ".csv").c_str(), "w");
                fprintf(o, "link,lat,lon,drop_m,extra_drop_m,share,drainage_km2,slope_500m,fault,hard_over_soft,fracture_zone,tiers,contrast,face\n");
                for (const Site& s : r) { const Vector3 d = N[s.k].dir; fprintf(o, "%d,%.6f,%.6f,%.2f,%.2f,%.2f,%.1f,%.4f,%d,%d,%d,%d,%.2f,%s\n", s.k, asinf(d.y) * 57.29578f, atan2f(d.z, d.x) * 57.29578f, s.drop, s.extra, s.share, N[s.k].q / 1e6f, s.slope, s.fault, s.hos, s.frac, s.tiers, s.contrast, CLS[s.face]); }
                fclose(o);
            }
            fflush(stdout);
        }

    printf("\n## fracture zones and hard over soft, each under the same null (share >= 1/2)\n| column | limit | cause | per 100 km eligible | null mean [range] | unchanged within 50 m |\n|---|---|---|---|---|---|\n");
    for (const auto& col : { cols[1], cols[2] })
        for (int l = 0; l < 2; ++l) {
            Cfg c = col.c; c.limit = LIM[l];
            const auto cand = Candidates(c, {}, false);
            std::vector<std::vector<Site>> shifted;
            for (const Shift& sh : SHIFTS) shifted.push_back(Candidates(c, sh, false));
            for (int kind : { 2, 3 }) {
                const auto base = Falls(cand, 0.5f, kind);
                float mean = 0, lo = 1e9f, hi = 0, same = 0;
                for (const auto& x : shifted) { const auto v = Falls(x, 0.5f, kind); const float r = 100.0f * v.size() / KM4; mean += r / shifted.size(); lo = std::min(lo, r); hi = std::max(hi, r); same += Unchanged(base, v) / shifted.size(); }
                printf("| %s | %s | %s | %.2f | %.2f [%.2f-%.2f] | %.0f%% |\n", col.name, LN[l], kind == 2 ? "hard over soft" : "fracture zone", 100.0f * base.size() / KM4, mean, lo, hi, same);
            }
        }
    {   // faults: why the rule passes none or few
        int cross = 0; for (int k = 0; k < n; ++k) cross += Eligible(k) && N[k].fault > 0.0f && N[N[k].p].fault < 0.0f;
        for (const auto& col : cols) {
            Cfg c = col.c; c.limit = LIM[0];
            int m = 0, a3 = 0, a2 = 0; for (const Site& x : Candidates(c, {}, false)) if (x.fault) { ++m; a3 += x.share >= 1.0f / 3; a2 += x.share >= 0.5f; }
            printf("faults, %s, unlimited: %d eligible links cross a fault (raised to low); %d drop > 5 m over 400 m; %d with share >= 1/3, %d >= 1/2\n", col.name, cross, m, a3, a2);
        }
    }
    {   // how far the graded base lies from today's levels
        std::vector<float> d; for (int k = 0; k < n; ++k) if (Eligible(k)) d.push_back(Graded[k] - N[k].Lb);
        std::sort(d.begin(), d.end());
        printf("graded base minus today's levels on eligible nodes, m: p10 %.0f, median %.0f, p90 %.0f, min %.0f, max %.0f\n", Q(d, .1f), Q(d, .5f), Q(d, .9f), Q(d, 0.0f), Q(d, 1.0f));
    }

    // ---- other causes: the drop is there with uniform rock ----
    printf("\n## not counterfactual (today's drop above the graded profile > 5 m over 100 m), per 100 km eligible (all river)\n");
    std::vector<Site> fa, can, hang;
    for (const auto& v : cs) { const int k = stoi(v[1]); if (stoi(v[2]) != 100 || !Eligible(k)) continue; const float e = stof(v[4]); if (stoi(v[7])) fa.push_back({ k, e }); if (stoi(v[8])) can.push_back({ k, e }); }
    for (const auto& v : ch) { const int k = stoi(v[1]); if (stoi(v[2]) != 100 || !Eligible(k)) continue; hang.push_back({ k, stof(v[4]) }); }
    for (auto& p : { std::make_pair("fault scarp (rock or not)", &fa), std::make_pair("canyon head (apart)", &can), std::make_pair("hanging side valley", &hang) })
        { const auto d = Dedup(*p.second); printf("%s: %.2f (%.2f), %zu sites\n", p.first, 100.0f * d.size() / KM4, 100.0f * d.size() / KM, d.size()); }
    return 0;
}
