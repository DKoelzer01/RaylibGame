// Step 2 of the one-terrain model (#2516), offline: the tables for engine/riversolve.h over a dump of the game's river
// network, and the basin level files tools/devpatch/make_patch.py reads. The rock beds with interbeds are invented (the
// falls census' column B): the game has none yet. Not part of any build.
// build: g++ -O2 -std=c++17 -I src/engine -I <raylib>/src tools/riversolve/solve.cpp src/engine/strata.cpp -o solve
// inputs: the run log and node dump of world/falls-census (branch wip/falls-census, RAYLIBGAME_RIVER_CENSUS_DUMP)
// usage: CENSUS_P=<interbed probability> ./solve RUNLOG NODES.csv SEED OUTDIR [fit | p | dump <outlet> <floor> <cut> <step 1 cut>]
#include "strata.h"
#include "riversolve.h"
#include <chrono>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <chrono>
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

struct Par { float p = 0.32f, median = 8.0f, contrast = 0.3f, cap = 0.2f; };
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
static std::vector<float> Graded; // the solved valley floor (riversolve.h)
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
        if (s.share >= share - 1e-4f && (kind == 0 || (kind == 1 && s.fault) || (kind == 2 && s.hos && !s.fault) || (kind == 3 && s.frac && !s.fault))) v.push_back(s);
    return Dedup(v);
}

static float KM, KM4;
static std::vector<std::string> Split(const std::string& s) { std::vector<std::string> v; std::stringstream ss(s); std::string x; while (std::getline(ss, x, ',')) v.push_back(x); return v; }

// Step 2 slice 1: the fitted floor (riversolve.h) with a rock cut. Lake nodes are pinned; fault crossings are not falls.
static std::vector<riversolve::Node> Nodes(int outlet) { // outlet >= 0: every node outside its basin is held
    const int n = (int)N.size();
    std::vector<char> in(n, outlet < 0);
    if (outlet >= 0) { in[outlet] = 1; for (int i = n - 1; i >= 0; --i) { const int k = TOPO[i], p = N[k].p; if (p >= 0 && in[p]) in[k] = 1; } }
    std::vector<riversolve::Node> v(n);
    for (int k = 0; k < n; ++k) v[k] = { N[k].p, N[k].Lb, N[k].len, N[k].s, N[k].lake != 0 || !in[k], N[k].filled != 0 };
    return v;
}
static std::vector<Site> NoFaults(std::vector<Site> v) { v.erase(std::remove_if(v.begin(), v.end(), [](const Site& s) { return s.fault; }), v.end()); return v; }
static std::vector<float> WithCut(const Cfg& c) { // the levels after the rock cut, from the base c.base
    const HardFn f = Rock(c, {});
    const std::vector<float> B = BaseLevels(c.base);
    std::vector<float> hard(N.size()); for (size_t k = 0; k < N.size(); ++k) hard[k] = f(N[k], (B[k] - N[k].depth) / SCL);
    return Solve(c.base, hard, c.limit);
}
static int gUphill = 0, gLakes = 0;
static float ShareP() { const char* e = getenv("CENSUS_P"); return e ? (float)atof(e) : 0.32f; }
struct Out { double perFall = 0, s05 = 0, s15 = 0, s20 = 0, m50 = 0, cutMs = 0; int up = 0, lakes = 0; float maxDn = 0, maxUp = 0; };
static Out Measure(Base base, float cut, float p) { // cut < 0: today's game as it is
    const int n = (int)N.size();
    Cfg c{ base, true, {}, cut }; c.par.p = p;
    std::vector<float> L(n); Out o;
    if (cut < 0) for (int k = 0; k < n; ++k) L[k] = N[k].La;
    else {
        const size_t falls = Falls(NoFaults(Candidates(c, {}, false)), 0.5f).size();
        o.perFall = falls ? KM4 / falls : 0;
        const HardFn f = Rock(c, {});
        const std::vector<float> B = BaseLevels(base);
        std::vector<float> hard(n); for (int k = 0; k < n; ++k) hard[k] = f(N[k], (B[k] - N[k].depth) / SCL);
        const auto t0 = std::chrono::steady_clock::now();
        L = Solve(base, hard, cut);
        o.cutMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    }
    double el = 0;
    for (int k = 0; k < n; ++k) {
        const int q = N[k].p;
        const float ref = cut < 0 ? N[k].La : N[k].Lb, d = L[k] - ref;
        if (q >= 0 && L[q] - L[k] > 0.01f) ++o.up;
        if (N[k].lake) { if (fabsf(d) > 0.01f) ++o.lakes; continue; }
        o.maxDn = std::max(o.maxDn, -d); o.maxUp = std::max(o.maxUp, d);
        if (fabsf(d) > 50) o.m50 += LenOf(k) / 1000;
        if (!Eligible(k)) continue;
        const float len = LenOf(k) / 1000, sl = (L[k] - Interp(L, Go(k, 500.0f))) / 500.0f;
        el += len;
        if (sl < 0.005f) o.s05 += len; if (sl < 0.015f) o.s15 += len; if (sl >= 0.2f) o.s20 += len;
    }
    o.s20 = 100 * o.s20 / el;
    gUphill += o.up; gLakes += o.lakes;
    return o;
}
static void Row(const char* name, Base base, float cut, float p, double floorMs) {
    const Out o = Measure(base, cut, p);
    printf("| %s | %.2f | %.2f | %.0f | %.0f | %.1f%% | %.0f | %.0f/%.0f | %d | %d | %.0f | %.0f |\n", name, p, o.perFall, o.s05, o.s15, o.s20, o.m50, o.maxDn, o.maxUp, o.up, o.lakes, floorMs, o.cutMs);
    fflush(stdout);
}
static std::vector<float> Coast(const std::vector<float>& G, float X, float A) { // rivers >= A km2 slow (0.4%) for the last X m
    const int n = (int)N.size();
    std::vector<int> root(n); std::vector<float> dist(n, 0.0f), C = G;
    for (int i = n - 1; i >= 0; --i) { const int k = TOPO[i], p = N[k].p; root[k] = p < 0 ? k : root[p]; if (p >= 0) dist[k] = dist[p] + N[k].len; }
    for (int k = 0; k < n; ++k)
        if (X > 0 && N[k].q >= A * 1e6f) {
            const float cap = N[root[k]].Lb + 0.004f * std::min(dist[k], X) + 0.1f * std::max(0.0f, dist[k] - X);
            C[k] = std::min(G[k], std::max(cap, N[k].Lb - 100.0f));
        }
    for (int k : TOPO) { const int p = N[k].p; if (p >= 0) C[p] = std::min(C[p], C[k]); }
    return C;
}
static void Head(const char* title) {
    printf("\n### %s\n| profile | interbed p | km per fall | <0.5%% km | <1.5%% km | >20%% | moved >50 m km | max down/up m | uphill links | lakes moved | floor ms | rock cut ms |\n|---|---|---|---|---|---|---|---|---|---|---|---|\n", title);
}
static void Fit() {
    const std::vector<float> G0 = Graded;
    const auto v = Nodes(-1);
    printf("seed %u river %.0f eligible %.0f km\n", SEED, KM, KM4);
    Head("limits");
    Row("today's game", GAME, -1.0f, 0.3f, 0);
    Row("step 1, today's ground, cut 20", GAME, 20.0f, 0.3f, 0);
    Row("step 1, today's ground, cut 20", GAME, 20.0f, 0.4f, 0);
    std::vector<float> base, floor100; double ms100 = 0;
    for (float D : { 50.0f, 100.0f, 200.0f }) {
        const auto t0 = std::chrono::steady_clock::now();
        const auto L = riversolve::Floor(TOPO, v, D);
        const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        if (D == 100.0f) { floor100 = L; ms100 = ms; }
        Graded = L;
        char nm[64]; snprintf(nm, sizeof nm, "step 2, floor +-%.0f, cut 20", D);
        Row(nm, GRADED, 20.0f, 0.29f, ms); Row(nm, GRADED, 20.0f, 0.4f, ms);
    }
    Head("interbed probability sweep, floor +-100, cut 20");
    Graded = floor100;
    for (float p : { 0.2f, 0.25f, 0.28f, 0.29f, 0.3f, 0.35f, 0.4f }) Row("step 2", GRADED, 20.0f, p, ms100);
    base = riversolve::Graded(TOPO, v);
    struct V { const char* name; float X, A; };
    for (float p : { 0.29f, 0.3f, 0.4f }) {
        Head("coast, floor +-100, cut 20");
        for (const V& c : { V{ "no slow coast", 0, 0 }, V{ "rivers >=20 km2, last 2 km", 2000, 20 }, V{ "rivers >=20 km2, last 10 km", 10000, 20 }, V{ "rivers >=4 km2, last 2 km", 2000, 4 }, V{ "rivers >=4 km2, last 5 km", 5000, 4 } }) {
            Graded = riversolve::Fit(TOPO, v, Coast(base, c.X, c.A), 100.0f);
            Row(c.name, GRADED, 20.0f, p, ms100);
        }
    }
    Graded = G0;
    printf("\nuphill links over all rows: %d; lake nodes moved over all rows: %d\n", gUphill, gLakes);
}
// Levels and fall sites of one basin solved alone, in the files tools/devpatch/make_patch.py reads. "12": the step 2
// levels; "6": step 1 on today's ground with the given cut.
static void Dump(int outlet, float floor, float cut, float step1Cut, const std::string& out) {
    const int n = (int)N.size();
    const auto pin = Nodes(outlet);
    Graded = riversolve::Floor(TOPO, pin, floor);
    Cfg c{ GRADED, true, {}, cut };
    std::vector<float> L = WithCut(c);
    for (int k = 0; k < n; ++k) if (pin[k].held) L[k] = N[k].La;
    for (int i = n - 1; i >= 0; --i) { const int k = TOPO[i], p = N[k].p; if (p >= 0 && !pin[k].held) L[k] = std::max(L[k], L[p]); } // the cut must not dip under a pinned node
    Cfg one{ GAME, true, {}, step1Cut };
    std::vector<float> L1 = WithCut(one);
    int up = 0; for (int k = 0; k < n; ++k) if (!pin[k].held && N[k].p >= 0 && L[N[k].p] - L[k] > 0.01f) ++up;
    printf("basin %d: uphill links %d\n", outlet, up);
    auto sites = [&](const char* limit, const std::vector<Site>& s) {
        FILE* o = fopen((out + "/sites2_C_" + limit + "_seed" + std::to_string(SEED) + ".csv").c_str(), "w");
        fprintf(o, "link,drop_m,contrast,fault,hard_over_soft,fracture_zone\n");
        for (const Site& x : s) fprintf(o, "%d,%.2f,%.2f,%d,%d,%d\n", x.k, x.drop, x.contrast, x.fault, x.hos, x.frac);
        fclose(o);
    };
    auto levels = [&](const char* limit, const std::vector<float>& v) {
        FILE* o = fopen((out + "/levelsC_" + limit + "_seed" + std::to_string(SEED) + ".csv").c_str(), "w");
        for (int k = 0; k < n; ++k) fprintf(o, "%d,%.3f\n", k, v[k]);
        fclose(o);
    };
    levels("12", L); sites("12", Falls(NoFaults(Candidates(c, {}, false)), 0.5f));
    levels("6", L1); sites("6", Falls(NoFaults(Candidates(one, {}, false)), 0.5f));
}

int main(int argc, char** argv) {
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
            }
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
    const std::string cmd = argc > 5 ? argv[5] : "fit";
    { // faithfulness: the game's rock and levels, re-made offline; a run on other code than the dump's is worthless
        std::vector<float> hard(n); int rockBad = 0, levBad = 0;
        for (int k = 0; k < n; ++k) { hard[k] = HardA(N[k], (N[k].Lb - N[k].depth) / SCL, {}); rockBad += fabsf(hard[k] - N[k].hard) > 1e-4f; }
        const std::vector<float> L = Solve(GAME, hard, 6.0f);
        for (int k = 0; k < n; ++k) levBad += fabsf(L[k] - N[k].La) > 0.05f;
        fprintf(stderr, "check: rock differs from the game at %d nodes, levels at %d\n", rockBad, levBad);
        if (rockBad > n / 10000 || levBad > n / 10000) return 1; // the seed 2554 dump: 2 and 3 of 340,000 links
    }
    if (cmd == "fit") Fit();
    else if (cmd == "p") { Graded = riversolve::Floor(TOPO, Nodes(-1), 100.0f); Row("step 2", GRADED, 20.0f, ShareP(), 0); }
    else if (cmd == "dump" && argc > 9) Dump(atoi(argv[6]), atof(argv[7]), atof(argv[8]), atof(argv[9]), out);
    else return 2;
    return gUphill || gLakes ? 1 : 0;
}
