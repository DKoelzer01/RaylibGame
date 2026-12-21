#ifdef RAYLIBGAME_UNIT_TESTS
// (investigation, inv/ipbf-sweep) IPBF cost sweep: scenes x particle counts x threads x config variants, per-phase
// StepProf, interleaved rounds. Not for staging: a throwaway bench for the IPBF budget investigation (#4210).
// Env: INV_SCENE blob|pool|fall, INV_N "4000,8000,...", INV_T "1,2,4,8" (compute threads = caller + T-1 workers; 1 =
// serial), INV_V variant names, INV_STEPS, INV_ROUNDS, INV_WARM.
#include "ipbf.h"
#include "ipbf_lanes.h"
#include "ipbf_solver.h"
#include "ipbf_terrain.h"
#include "jobsystem.h"
#include <gtest/gtest.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <string>
#include <vector>

namespace {
using namespace Ipbf;

std::vector<std::string> Split(const char* s, const char* def) {
    std::string v = s && *s ? s : def;
    std::vector<std::string> out;
    size_t a = 0;
    while (a <= v.size()) {
        size_t b = v.find(',', a);
        if (b == std::string::npos) b = v.size();
        if (b > a) out.push_back(v.substr(a, b - a));
        a = b + 1;
    }
    return out;
}
int EnvI(const char* k, int d) { const char* s = std::getenv(k); return s && *s ? std::atoi(s) : d; }

// variant -> config (and whether the scene gets a terrain SDF)
bool ApplyVariant(const std::string& v, SolverConfig& c, bool& sdf) {
    sdf = false;
    if (v == "def") return true;
    if (v == "it1") { c.iterations = 1; return true; }
    if (v == "it3") { c.iterations = 3; return true; }
    if (v == "it4") { c.iterations = 4; return true; }
    if (v == "lanes0") { c.laneSum = 0; return true; }
    if (v == "lanes2") { c.laneSum = 2; return true; }
    if (v == "xsph0") { c.xsphMode = 0; return true; }
    if (v == "xsph2") { c.xsphMode = 2; return true; }
    if (v == "s1") { c.search = 1; c.xsphMode = 0; c.laneSum = 0; return true; }
    if (v == "skin") { c.skin = 0.1f; c.skinReuse = true; return true; }
    if (v == "skin05") { c.skin = 0.05f; c.skinReuse = true; return true; }
    if (v == "reorder") { c.reorderEvery = 10; return true; }
    if (v == "dt40") { c.dt = 1.f / 40.f; return true; }
    if (v == "dt40it3") { c.dt = 1.f / 40.f; c.iterations = 3; return true; }
    if (v == "sleep") { ApplyCellSleep(c); return true; }
    if (v == "sleepnw") { ApplyCellSleep(c, false); return true; }
    if (v == "msleep") { ApplyCellSleep(c, false); c.sleepMode = 2; return true; }
    if (v == "msleepw") { ApplyCellSleep(c, true); c.sleepMode = 2; return true; }
    if (v == "sdf") { sdf = true; return true; }
    if (v == "sdfsleep") { sdf = true; ApplyCellSleep(c); return true; }
    if (v == "noblend") { c.blendRate = 0.f; return true; }
    return false;
}

// a gently sloped heightfield under the tank floor's level: the terrain the client would plug in
std::function<float(Vec3, Vec3*)> SlopeSdf(int nx, int ny) {
    Heightfield hf;
    hf.nx = nx + 1; hf.ny = ny + 1; hf.cell = 1.f;
    hf.h.resize((size_t)hf.nx * hf.ny);
    for (int j = 0; j < hf.ny; ++j)
        for (int i = 0; i < hf.nx; ++i) hf.h[(size_t)j * hf.nx + i] = 0.3f + 0.02f * i + 0.1f * std::sin(0.7f * j);
    return MakeHeightfieldSdf(hf);
}

Solver MakeScene(const std::string& scene, int nTarget, SolverConfig c, bool sdf) {
    Domain d;
    if (scene == "pool") { // a resting pool 10 layers (2.5 m) deep, square
        const int s = std::max(4, (int)std::lround(std::sqrt(nTarget / 10.0)));
        d.nx = d.ny = (int)std::ceil(s * kSpacing) + (sdf ? 1 : 0); d.nz = 6;
        if (sdf) d.sdf = SlopeSdf(d.nx, d.ny);
        Solver so(d, c);
        const float z0 = sdf ? 0.3f + 0.02f * d.nx + 0.2f : 0.f;
        for (int k = 0; k < 10; ++k)
            for (int j = 0; j < s; ++j)
                for (int i = 0; i < s; ++i)
                    so.add({ (i + 0.5f) * kSpacing, (j + 0.5f) * kSpacing, z0 + (k + 0.5f) * kSpacing }, { 0, 0, 0 });
        return so;
    }
    // blob / fall: a 20-layer block of a x a, dropped 1 m (blob) or held high (fall: free fall through the measure)
    const int a = std::max(4, (int)std::lround(std::sqrt(nTarget / 20.0)));
    d.nx = d.ny = 20; d.nz = scene == "fall" ? 40 : 10;
    if (sdf) d.sdf = SlopeSdf(d.nx, d.ny);
    Solver so(d, c);
    const float zb = scene == "fall" ? 30.f : 1.f + (sdf ? 0.8f : 0.f), x0 = 10.f - a * kSpacing / 2;
    for (int k = 0; k < 20; ++k)
        for (int j = 0; j < a; ++j)
            for (int i = 0; i < a; ++i) so.add({ x0 + (i + 0.5f) * kSpacing, x0 + (j + 0.5f) * kSpacing, zb + (k + 0.5f) * kSpacing }, { 0, 0, 0 });
    return so;
}

// quality: mean compression max(0, rho/rho0 - 1), rms and max speed, and the share of "coherent interior" particles
// (every particle within kRadius moves within 5 cm/s of it, and it has >= 30 of them): what a rigid-advection sleep could skip
struct Quality { double comp = 0, vrms = 0, vmax = 0, coherent = 0, zext = 0, cmax = 0; };
Quality Measure(const Solver& s) {
    Quality q;
    const auto& x = s.positions();
    const auto& v = s.velocities();
    const int n = s.count();
    if (!n) return q;
    Grid g;
    g.Build(x);
    int coh = 0;
    float zlo = 1e30f, zhi = -1e30f;
    for (int i = 0; i < n; ++i) {
        zlo = std::min(zlo, x[i].z); zhi = std::max(zhi, x[i].z);
        // compression at the FINAL positions (the solver's rho_ is from the last iterate's walk): kernel sum, no wall ghosts
        float rho = kMass * KernelW(0.f);
        g.ForEachNeighbour(i, [&](int j, Vec3 d) { rho += kMass * KernelW(dot(d, d)); });
        q.comp += std::max(0.0, (double)rho / s.restDensity() - 1.0);
        q.cmax = std::max(q.cmax, (double)rho / s.restDensity() - 1.0);
        const double sp = std::sqrt(dot(v[i], v[i]));
        q.vrms += sp * sp;
        q.vmax = std::max(q.vmax, sp);
        int nb = 0;
        bool ok = true;
        g.ForEachNeighbour(i, [&](int j, Vec3) {
            ++nb;
            const Vec3 dv = v[j] - v[i];
            if (dot(dv, dv) > 0.05f * 0.05f) ok = false;
        });
        coh += ok && nb >= 30;
    }
    q.comp /= n;
    q.vrms = std::sqrt(q.vrms / n);
    q.coherent = (double)coh / n;
    q.zext = zhi - zlo;
    return q;
}
} // namespace

TEST(IpbfInv, Sweep) {
    const std::string scene = std::getenv("INV_SCENE") ? std::getenv("INV_SCENE") : "blob";
    const auto ns = Split(std::getenv("INV_N"), "4000,8000,16000,32000");
    const auto ts = Split(std::getenv("INV_T"), "1,2,4,8");
    const auto vs = Split(std::getenv("INV_V"), "def");
    const int steps = EnvI("INV_STEPS", 10), rounds = EnvI("INV_ROUNDS", 3);
    const int warmSteps = EnvI("INV_WARM", scene == "pool" ? 240 : scene == "fall" ? 5 : 60);
    int tmax = 1;
    for (auto& t : ts) tmax = std::max(tmax, std::atoi(t.c_str()));
    std::vector<std::unique_ptr<JobSystem>> js(tmax + 1);
    for (auto& t : ts) { const int k = std::atoi(t.c_str()); if (k > 1 && !js[k]) js[k] = std::make_unique<JobSystem>(k - 1); }
    auto warmJs = std::make_unique<JobSystem>(std::max(1, tmax - 1));
    std::printf("INVHDR scene=%s avx2=%d steps=%d rounds=%d warm=%d\n", scene.c_str(), LanesAvx2Supported() ? 1 : 0, steps, rounds, warmSteps);
    // warm states per (N, variant)
    struct W { std::string v; int nt; std::unique_ptr<Solver> s; double dt; };
    std::vector<W> warm;
    for (auto& nstr : ns)
        for (auto& v : vs) {
            SolverConfig c;
            bool sdf = false;
            if (!ApplyVariant(v, c, sdf)) { std::printf("INVERR unknown variant %s\n", v.c_str()); continue; }
            auto s = std::make_unique<Solver>(MakeScene(scene, std::atoi(nstr.c_str()), c, sdf));
            s->setJobs(warmJs.get());
            const int ws = (int)std::lround(warmSteps * (1.f / 60.f) / c.dt); // the same simulated time
            for (int t = 0; t < ws; ++t) s->step();
            s->setJobs(nullptr);
            warm.push_back({ v, std::atoi(nstr.c_str()), std::move(s), (double)c.dt });
        }
    for (int r = 0; r < rounds; ++r)
        for (auto& w : warm)
            for (auto& tstr : ts) {
                const int t = std::atoi(tstr.c_str());
                Solver s = *w.s;
                s.setJobs(t > 1 ? js[t].get() : nullptr);
                StepProf p;
                s.setProf(&p);
                for (int k = 0; k < steps; ++k) s.step();
                s.setProf(nullptr);
                s.setJobs(nullptr);
                const double k = 1.0 / p.steps, perTick = 0.025 / w.dt;
                const Quality q = r == 0 && t == std::atoi(ts[0].c_str()) ? Measure(s) : Quality{ -1, -1, -1, -1, -1, -1 };
                std::printf("INV scene=%s v=%s N=%d T=%d r=%d ms_step=%.3f ms_tick=%.3f guess=%.3f build=%.3f density=%.3f newton=%.3f "
                            "vel=%.3f xsph=%.3f compact=%.3f reorder=%.3f nbp=%.1f sleep=%d deep=%d joins=%lld comp=%.4f vrms=%.3f vmax=%.2f coh=%.3f zext=%.3f cmax=%.4f\n",
                            scene.c_str(), w.v.c_str(), s.count(), t, r, p.msTotal * k, p.msTotal * k * perTick, p.msGuess * k, p.msBuild * k,
                            p.msDensity * k, p.msNewton * k, p.msVelocity * k, p.msXsph * k, p.msCompact * k, p.msReorder * k,
                            (double)p.neighbours / std::max<int64_t>(1, p.particleSteps), s.sleeping(), s.deepSleeping(),
                            (long long)s.forkJoins(), q.comp, q.vrms, q.vmax, q.coherent, q.zext, q.cmax);
                std::fflush(stdout);
            }
}

// ---- neighbour-search micro-benchmark (single thread): candidates per particle and ns per particle for a density walk ----
namespace {
struct CellGrid { // counting-sort grid of cell size `cell` over the bounding box, positions gathered in cell order
    float cell = kRadius;
    int nx = 0, ny = 0, nz = 0;
    Vec3 lo{};
    std::vector<int> offs, idx;
    std::vector<float> sx, sy, sz;
    void build(const std::vector<Vec3>& p, float c) {
        cell = c;
        Vec3 mn{ 1e30f, 1e30f, 1e30f }, mx{ -1e30f, -1e30f, -1e30f };
        for (auto& q : p) { mn = { std::min(mn.x, q.x), std::min(mn.y, q.y), std::min(mn.z, q.z) }; mx = { std::max(mx.x, q.x), std::max(mx.y, q.y), std::max(mx.z, q.z) }; }
        lo = mn;
        nx = (int)((mx.x - mn.x) / c) + 1; ny = (int)((mx.y - mn.y) / c) + 1; nz = (int)((mx.z - mn.z) / c) + 1;
        const size_t nc = (size_t)nx * ny * nz;
        offs.assign(nc + 1, 0);
        std::vector<int> co(p.size());
        for (size_t i = 0; i < p.size(); ++i) {
            const int a = (int)((p[i].x - lo.x) / c), b = (int)((p[i].y - lo.y) / c), e = (int)((p[i].z - lo.z) / c);
            co[i] = (e * ny + b) * nx + a;
            ++offs[co[i] + 1];
        }
        for (size_t k = 0; k < nc; ++k) offs[k + 1] += offs[k];
        std::vector<int> cur(offs.begin(), offs.end() - 1);
        idx.resize(p.size());
        for (size_t i = 0; i < p.size(); ++i) idx[cur[co[i]]++] = (int)i;
        sx.resize(p.size() + 8); sy.resize(p.size() + 8); sz.resize(p.size() + 8);
        for (size_t k = 0; k < p.size(); ++k) { sx[k] = p[idx[k]].x; sy[k] = p[idx[k]].y; sz[k] = p[idx[k]].z; }
    }
    // density of the particle at slot t over the stencil reaching kRadius; counts candidates
    float density(int t, int64_t& cand) const {
        const float xi = sx[t], yi = sy[t], zi = sz[t], h2 = kRadius * kRadius;
        const int R = (int)std::ceil(kRadius / cell - 1e-6f);
        const int cx = (int)((xi - lo.x) / cell), cy = (int)((yi - lo.y) / cell), cz = (int)((zi - lo.z) / cell);
        const int x0 = std::max(0, cx - R), x1 = std::min(nx - 1, cx + R);
        float rho = 0.f;
        for (int z = std::max(0, cz - R); z <= std::min(nz - 1, cz + R); ++z)
            for (int y = std::max(0, cy - R); y <= std::min(ny - 1, cy + R); ++y) {
                const int row = (z * ny + y) * nx;
                const int k0 = offs[row + x0], k1 = offs[row + x1 + 1];
                cand += k1 - k0;
                for (int k = k0; k < k1; ++k) {
                    const float dx = sx[k] - xi, dy = sy[k] - yi, dz = sz[k] - zi, r2 = dx * dx + dy * dy + dz * dz;
                    if (r2 < h2) { const float u = h2 - r2; rho += u * u * u; }
                }
            }
        return rho * kPoly6Coef * kMass;
    }
};
} // namespace

TEST(IpbfInv, NbrSearch) {
    const int n0 = EnvI("INV_NB_N", 32000);
    Solver s = MakeScene("blob", n0, SolverConfig{}, false);
    auto jsw = std::make_unique<JobSystem>(3);
    s.setJobs(jsw.get());
    for (int t = 0; t < 60; ++t) s.step();
    s.setJobs(nullptr);
    const std::vector<Vec3> x = s.positions();
    const int n = (int)x.size();
    using Clock = std::chrono::steady_clock;
    auto ms = [](Clock::time_point a) { return std::chrono::duration<double, std::milli>(Clock::now() - a).count(); };
    volatile float sink = 0;
    // A/B: cell kRadius (27 cells, today's stencil) vs kRadius/2 (125 cells) vs kRadius/3; build + 2 walks (2 iterations)
    for (int rep = 0; rep < 5; ++rep)
        for (float div : { 1.f, 2.f, 3.f }) {
            CellGrid g;
            auto t0 = Clock::now();
            g.build(x, kRadius / div);
            const double tb = ms(t0);
            int64_t cand = 0;
            t0 = Clock::now();
            float acc = 0;
            for (int t = 0; t < n; ++t) acc += g.density(t, cand);
            const double tw = ms(t0);
            sink = sink + acc;
            std::printf("INVNB n=%d cell=h/%.0f rep=%d build_ms=%.3f walk_ms=%.3f cand_per_p=%.1f ns_per_p=%.1f\n", n, div, rep, tb, tw,
                        (double)cand / n, tw * 1e6 / n);
        }
    // Verlet list: one build with skin (cell h + skin), walked per iteration with the r2 test (the list amortised over 2 iterations)
    for (int rep = 0; rep < 5; ++rep)
        for (float skin : { 0.05f, 0.1f }) {
            CellGrid g;
            auto t0 = Clock::now();
            g.build(x, kRadius + skin);
            std::vector<int> off(n + 1, 0), lst;
            lst.reserve((size_t)n * 60);
            const float r2s = (kRadius + skin) * (kRadius + skin);
            for (int t = 0; t < n; ++t) {
                const float xi = g.sx[t], yi = g.sy[t], zi = g.sz[t];
                const int cx = (int)((xi - g.lo.x) / g.cell), cy = (int)((yi - g.lo.y) / g.cell), cz = (int)((zi - g.lo.z) / g.cell);
                const int x0 = std::max(0, cx - 1), x1 = std::min(g.nx - 1, cx + 1);
                for (int z = std::max(0, cz - 1); z <= std::min(g.nz - 1, cz + 1); ++z)
                    for (int y = std::max(0, cy - 1); y <= std::min(g.ny - 1, cy + 1); ++y) {
                        const int row = (z * g.ny + y) * g.nx;
                        for (int k = g.offs[row + x0], k1 = g.offs[row + x1 + 1]; k < k1; ++k) {
                            const float dx = g.sx[k] - xi, dy = g.sy[k] - yi, dz = g.sz[k] - zi;
                            if (dx * dx + dy * dy + dz * dz < r2s) lst.push_back(k);
                        }
                    }
                off[t + 1] = (int)lst.size();
            }
            const double tb = ms(t0);
            t0 = Clock::now();
            float acc = 0;
            const float h2 = kRadius * kRadius;
            for (int t = 0; t < n; ++t) {
                const float xi = g.sx[t], yi = g.sy[t], zi = g.sz[t];
                float rho = 0.f;
                for (int m = off[t]; m < off[t + 1]; ++m) {
                    const int k = lst[m];
                    const float dx = g.sx[k] - xi, dy = g.sy[k] - yi, dz = g.sz[k] - zi, r2 = dx * dx + dy * dy + dz * dz;
                    if (r2 < h2) { const float u = h2 - r2; rho += u * u * u; }
                }
                acc += rho;
            }
            const double tw = ms(t0);
            sink = sink + acc;
            std::printf("INVNB n=%d verlet skin=%.2f rep=%d build_ms=%.3f walk_ms=%.3f list_per_p=%.1f ns_per_p=%.1f\n", n, skin, rep, tb, tw,
                        (double)lst.size() / n, tw * 1e6 / n);
        }
}
// ---- density kernel micro-prototype: today's DensityLanesAvx2 vs a left-packed AVX2 walk (sqrt/div only on kept pairs) ----
#if defined(__x86_64__) || defined(_M_X64)
#include <immintrin.h>
namespace {
struct PackLut { alignas(32) int p[256][8]; PackLut() { for (int m = 0; m < 256; ++m) { int c = 0; for (int b = 0; b < 8; ++b) if (m >> b & 1) p[m][c++] = b; for (; c < 8; ++c) p[m][c] = 0; } } };
const PackLut& Lut() { static PackLut l; return l; }
__attribute__((target("avx2"))) float hs(__m256 v) { alignas(32) float a[8]; _mm256_store_ps(a, v); return ((a[0] + a[4]) + (a[2] + a[6])) + ((a[1] + a[5]) + (a[3] + a[7])); }
__attribute__((target("avx2,popcnt"))) LaneSums PackedAvx2(const float* sx, const float* sy, const float* sz, Vec3 xi, int self,
                                                           const int* runs, int nr, uint32_t* outK, float* outC) {
    const __m256 X = _mm256_set1_ps(xi.x), Y = _mm256_set1_ps(xi.y), Z = _mm256_set1_ps(xi.z), H2 = _mm256_set1_ps(kRadius * kRadius);
    const __m256i lane = _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7), selfV = _mm256_set1_epi32(self);
    alignas(32) float pdx[256 + 8], pdy[256 + 8], pdz[256 + 8], pr2[256 + 8];
    int cnt = 0;
    const PackLut& L = Lut();
    for (int r = 0; r < nr; ++r) {
        const int k0 = runs[2 * r], k1 = runs[2 * r + 1];
        const __m256i end = _mm256_set1_epi32(k1);
        for (int k = k0; k < k1; k += 8) {
            const __m256i idx = _mm256_add_epi32(_mm256_set1_epi32(k), lane);
            const __m256i ok = _mm256_andnot_si256(_mm256_cmpeq_epi32(idx, selfV), _mm256_cmpgt_epi32(end, idx));
            const __m256 dx = _mm256_sub_ps(_mm256_loadu_ps(sx + k), X), dy = _mm256_sub_ps(_mm256_loadu_ps(sy + k), Y), dz = _mm256_sub_ps(_mm256_loadu_ps(sz + k), Z);
            const __m256 r2 = _mm256_add_ps(_mm256_add_ps(_mm256_mul_ps(dx, dx), _mm256_mul_ps(dy, dy)), _mm256_mul_ps(dz, dz));
            const int m = _mm256_movemask_ps(_mm256_and_ps(_mm256_castsi256_ps(ok), _mm256_cmp_ps(r2, H2, _CMP_LT_OQ)));
            if (!m) continue;
            const __m256i perm = _mm256_load_si256((const __m256i*)L.p[m]);
            _mm256_storeu_si256((__m256i*)(outK + cnt), _mm256_permutevar8x32_epi32(idx, perm));
            _mm256_storeu_ps(pdx + cnt, _mm256_permutevar8x32_ps(dx, perm));
            _mm256_storeu_ps(pdy + cnt, _mm256_permutevar8x32_ps(dy, perm));
            _mm256_storeu_ps(pdz + cnt, _mm256_permutevar8x32_ps(dz, perm));
            _mm256_storeu_ps(pr2 + cnt, _mm256_permutevar8x32_ps(r2, perm));
            cnt += _mm_popcnt_u32((unsigned)m);
            if (cnt > 248) break; // prototype guard
        }
    }
    __m256 rl = _mm256_setzero_ps(), gx = rl, gy = rl, gz = rl;
    const __m256 H = _mm256_set1_ps(kRadius), P6 = _mm256_set1_ps(kPoly6Coef * kMass), SP = _mm256_set1_ps(kSpikyCoef), tiny = _mm256_set1_ps(1e-12f);
    for (int q = 0; q < cnt; q += 8) {
        const __m256 valid = _mm256_castsi256_ps(_mm256_cmpgt_epi32(_mm256_set1_epi32(cnt - q), lane));
        const __m256 r2 = _mm256_and_ps(valid, _mm256_loadu_ps(pr2 + q));
        const __m256 t = _mm256_sub_ps(H2, r2), w = _mm256_mul_ps(_mm256_mul_ps(_mm256_mul_ps(P6, t), t), t);
        rl = _mm256_add_ps(rl, _mm256_and_ps(valid, w));
        const __m256 rr = _mm256_sqrt_ps(_mm256_max_ps(r2, tiny)), hr = _mm256_sub_ps(H, rr);
        const __m256 c = _mm256_and_ps(_mm256_and_ps(valid, _mm256_cmp_ps(r2, _mm256_setzero_ps(), _CMP_GT_OQ)), _mm256_div_ps(_mm256_mul_ps(_mm256_mul_ps(SP, hr), hr), rr));
        _mm256_storeu_ps(outC + q, c);
        gx = _mm256_sub_ps(gx, _mm256_mul_ps(_mm256_and_ps(valid, _mm256_loadu_ps(pdx + q)), c));
        gy = _mm256_sub_ps(gy, _mm256_mul_ps(_mm256_and_ps(valid, _mm256_loadu_ps(pdy + q)), c));
        gz = _mm256_sub_ps(gz, _mm256_mul_ps(_mm256_and_ps(valid, _mm256_loadu_ps(pdz + q)), c));
    }
    return { hs(rl), Vec3{ hs(gx), hs(gy), hs(gz) }, cnt };
}
} // namespace

TEST(IpbfInv, DensityKernel) {
    if (!LanesAvx2Supported()) GTEST_SKIP();
    Solver s = MakeScene("blob", EnvI("INV_NB_N", 32000), SolverConfig{}, false);
    auto jsw = std::make_unique<JobSystem>(3);
    s.setJobs(jsw.get());
    for (int t = 0; t < 60; ++t) s.step();
    s.setJobs(nullptr);
    CellGrid g;
    g.build(s.positions(), kRadius);
    const int n = s.count();
    std::vector<int> runs((size_t)n * 18), nrs(n);
    for (int t = 0; t < n; ++t) { // the 9 x-runs of the 27-cell stencil, as Grid::ForEachRun gives them
        const int cx = (int)((g.sx[t] - g.lo.x) / g.cell), cy = (int)((g.sy[t] - g.lo.y) / g.cell), cz = (int)((g.sz[t] - g.lo.z) / g.cell);
        const int x0 = std::max(0, cx - 1), x1 = std::min(g.nx - 1, cx + 1);
        int nr = 0;
        for (int z = std::max(0, cz - 1); z <= std::min(g.nz - 1, cz + 1); ++z)
            for (int y = std::max(0, cy - 1); y <= std::min(g.ny - 1, cy + 1); ++y) {
                const int row = (z * g.ny + y) * g.nx, k0 = g.offs[row + x0], k1 = g.offs[row + x1 + 1];
                if (k0 < k1) { runs[(size_t)t * 18 + 2 * nr] = k0; runs[(size_t)t * 18 + 2 * nr + 1] = k1; ++nr; }
            }
        nrs[t] = nr;
    }
    std::vector<uint32_t> ok(300);
    std::vector<float> oc(300);
    using Clock = std::chrono::steady_clock;
    for (int rep = 0; rep < 5; ++rep)
        for (int which = 0; which < 3; ++which) {
            double rs = 0;
            int64_t nb = 0;
            const auto t0 = Clock::now();
            for (int t = 0; t < n; ++t) {
                const Vec3 xi{ g.sx[t], g.sy[t], g.sz[t] };
                const LaneSums ls = which == 0 ? DensityLanesAvx2(g.sx.data(), g.sy.data(), g.sz.data(), xi, t, &runs[(size_t)t * 18], nrs[t], ok.data(), oc.data())
                                  : which == 1 ? DensityLanesScalar(g.sx.data(), g.sy.data(), g.sz.data(), xi, t, &runs[(size_t)t * 18], nrs[t], ok.data(), oc.data())
                                               : PackedAvx2(g.sx.data(), g.sy.data(), g.sz.data(), xi, t, &runs[(size_t)t * 18], nrs[t], ok.data(), oc.data());
                rs += ls.rho + ls.g.x * 1e-9;
                nb += ls.count;
            }
            const double ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
            std::printf("INVDK n=%d kernel=%s rep=%d ms=%.3f ns_per_p=%.1f nb_per_p=%.2f rhosum=%.6e\n", n,
                        which == 0 ? "lanes_avx2" : which == 1 ? "lanes_scalar" : "packed_avx2", rep, ms, ms * 1e6 / n, (double)nb / n, rs);
        }
}
#endif

#endif
