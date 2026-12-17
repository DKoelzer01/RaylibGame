// IPBF solver tests (#4210) and the first S0 head-to-head (#4176): scene E's box (the waterfall into a pool) as
// particles of 0.25 m against the S0 3D cells. Built only into the unit tests.
#ifdef RAYLIBGAME_UNIT_TESTS
#include "ipbf_lanes.h"
#include "ipbf_solver.h"
#include "ipbf_terrain.h"
#include "jobsystem.h"
#include "swe3d.h"
#include "swe_scenes.h"
#include "unit_helpers.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <map>
#include <memory>
#include <type_traits>
#include <vector>

namespace {
using namespace Ipbf;

// a lattice of kSpacing filling [x0, x1) x [y0, y1) x [z0, z1) at rest
void Fill(Solver& s, float x0, float x1, float y0, float y1, float z0, float z1) {
    for (float z = z0 + kSpacing / 2; z < z1; z += kSpacing)
        for (float y = y0 + kSpacing / 2; y < y1; y += kSpacing)
            for (float x = x0 + kSpacing / 2; x < x1; x += kSpacing) s.add({ x, y, z }, { 0, 0, 0 });
}

Domain Tank(int nx, int ny, int nz) { Domain d; d.nx = nx; d.ny = ny; d.nz = nz; return d; }

// (defaults, #4210, board 3012) the config before xsphMode 1, laneSum 1 and the trio blend became the defaults: the grid-walk XSPH,
// the sequential density sum, no blend. The tests that pin the pass i hashes (54aef0bb85546a65, 436a04f9e0bd186d) run it.
// (pass 3, #4210) the defaults before the rest fix (the trio blend of #4537 with the shared weight from 0, ramp 1/30 both
// ways, the pass i settle targets): the 2 m and several deep pools boil on it (IpbfRestMatrix)
SolverConfig PreRestFixConfig() {
    SolverConfig c;
    c.epsRateUp = 0.f; c.epsRateDown = 0.f; c.epsV0 = 0.f; c.epsV1 = 0.f; c.calmInit = false; c.blendRateDown = 0.f;
    c.settleXsph = 1.0f; c.settleDampStar = 0.3f;
    c.blendFastV = 0.f;
    return c;
}
SolverConfig LegacyConfig() {
    SolverConfig c;
    c.xsphMode = 0; c.laneSum = 0; c.blendRate = 0.f;
    return c;
}

float MaxSpeed(const Solver& s) {
    float m = 0;
    for (const Vec3& v : s.velocities()) m = std::max(m, std::sqrt(dot(v, v)));
    return m;
}
float MeanZ(const Solver& s) {
    double z = 0;
    for (const Vec3& p : s.positions()) z += p.z;
    return s.count() ? (float)(z / s.count()) : 0.f;
}

double MsPerStep(SceneE& e, JobSystem* js, int steps) {
    e.s.setJobs(js);
    const auto t0 = std::chrono::steady_clock::now();
    for (int q = 0; q < steps; ++q) e.step();
    e.s.setJobs(nullptr);
    return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count() / steps;
}

// (pass g) also: the max over the last 1 s of the per-step max speed, the steps of the last 1 s over 5 cm/s, and the
// height of the fastest particle at 5 s over the block's depth (1 = the free surface)
struct RestRead { float vMax, rms, comp, creep; int n0, n; float vWin = 0; int over = 0; float zFast = 0; };
// a block of water nx x ny x depth m seeded at rest on the lattice in a tank (depth + 1 m tall), 5 s; the floor at
// floorZ (> 0: the tank's floor moved up as a terrain SDF z - floorZ, the box floor then beyond the kernel)
RestRead RestBox(SolverConfig c, int nx, int ny, int depth, float floorZ = 0.f, StepProf* prof = nullptr) {
    Domain d = Tank(nx, ny, depth + 1 + (int)std::ceil(floorZ));
    if (floorZ > 0.f) d.sdf = [floorZ](Vec3 p, Vec3* n) { *n = Vec3{ 0, 0, 1 }; return p.z - floorZ; };
    Solver s(d, c);
    s.setProf(prof);
    Fill(s, 0, (float)nx, 0, (float)ny, floorZ, floorZ + depth);
    const int n0 = s.count();
    const float z0 = MeanZ(s) - floorZ;
    const int sc = std::max(1, (int)std::lround(kDt / c.dt)); // (pass h) steps per 1/60 s: the same 3 s + 2 s at a smaller dt
    for (int t = 0; t < 180 * sc; ++t) s.step();
    const float z1 = MeanZ(s) - floorZ;
    float vWin = 0;
    int over = 0;
    for (int t = 0; t < 120 * sc; ++t) {
        s.step();
        if (t >= 60 * sc) {
            const float m = MaxSpeed(s);
            vWin = std::max(vWin, m);
            over += m >= 0.05f;
        }
    }
    const float z2 = MeanZ(s) - floorZ;
    double v2 = 0;
    int fast = 0;
    for (int i = 0; i < s.count(); ++i) {
        v2 += dot(s.velocities()[i], s.velocities()[i]);
        if (dot(s.velocities()[i], s.velocities()[i]) > dot(s.velocities()[fast], s.velocities()[fast])) fast = i;
    }
    const float zf = s.count() ? (s.positions()[fast].z - floorZ) / (float)depth : 0.f;
    return { MaxSpeed(s), (float)std::sqrt(v2 / std::max(1, s.count())), (float)(1.0 - z2 / z0), z2 - z1, n0, s.count(),
             vWin, over, zf };
}
void PrintRest(const char* what, const RestRead& r) {
    std::printf("[ ipbf ] %-44s: %5d particles, at 5 s max speed %.4f rms %.4f m/s, compression %.1f%%, creep 3-5 s %+.4f m; "
                "4-5 s: max %.4f, %d/60 steps over 5 cm/s; fastest at z/depth %.2f\n",
                what, r.n0, r.vMax, r.rms, 100.0 * r.comp, r.creep, r.vWin, r.over, r.zFast);
}
} // namespace

// A box of water seeded on the lattice comes to rest and stays there: no creep, no particle lost, no collapse.
// The ORIGINAL gates (Planner, board 2342/2346/2427): at 5 s no particle faster than 5 cm/s, compression under 20%, on
// 2x2x1 AND 4x4x3. History: pass f failed them on defaults (2x2x1 7.0 cm/s, 4x4x3 14.8); pass g's smooth clamp passed
// 2x2x1 only (4x4x3 17.3 cm/s, by the floor). (pass h) Re-enabled with the resting preset below: the boundary fixes
// (the wall's constraint gradient with the fluid's spiky kernel, the edge/corner ghost terms) plus the solver knobs.
// Measured (sandbox -O1): 2x2x1 max 1.2 cm/s, compression 14.3%; 4x4x3 max 2.2 cm/s (2.6 over 4-5 s, 0 of 60 steps over
// 5 cm/s), 10.9%. The defaults are NOT this preset (XSPH 1.0 and the stiffer regulariser change scene E: a Planner call).
// (pass i) clampSoft 0.02, wallGradMatch and wallEdges are the defaults now (Planner board 2445); the preset adds the
// damping trio (ApplyDampingTrio).
static SolverConfig RestingPreset() {
    SolverConfig c;
    ApplyDampingTrio(c);
    return c;
}
TEST(IpbfSolver, RestingBoxAtRest) {
    const int dims[2][3] = { { 2, 2, 1 }, { 4, 4, 3 } };
    for (const auto& d : dims) {
        const RestRead r = RestBox(RestingPreset(), d[0], d[1], d[2]);
        char w[64];
        std::snprintf(w, sizeof w, "resting box %dx%dx%d (pass h preset)", d[0], d[1], d[2]);
        PrintRest(w, r);
        EXPECT_EQ(r.n, r.n0);
        EXPECT_LT(r.vMax, 0.05f) << w << ": at rest, no particle over 5 cm/s";
        EXPECT_LT(r.comp, 0.20f) << w << ": it holds its volume (no collapse)";
        EXPECT_LT(std::fabs(r.creep), 0.005f) << w << ": no creep";
    }
}

// (pass f) Report only. (1) Is the collapse a boundary-deficiency effect? A 4x4x3 m block has a far smaller share of
// particles within a kernel radius of a wall than 2x2x1 m: with no wall density it should collapse much less if so.
// (2) The terrain SDF floor against the tank floor. (3) The damping knobs against the original gates.
TEST(IpbfSolver, RestingBoxStudy) {
    SolverConfig noGhost; noGhost.wallGhosts = false;
    PrintRest("2x2x1 wall density on", RestBox(SolverConfig{}, 2, 2, 1));
    PrintRest("2x2x1 wall density off", RestBox(noGhost, 2, 2, 1));
    PrintRest("4x4x3 wall density on", RestBox(SolverConfig{}, 4, 4, 3));
    PrintRest("4x4x3 wall density off", RestBox(noGhost, 4, 4, 3));
    PrintRest("2x2x1 floor = terrain SDF z - 0.75", RestBox(SolverConfig{}, 2, 2, 1, 0.75f));
    struct K { const char* what; void (*set)(SolverConfig&); };
    const K ks[] = {
        { "paper damping 0.1 hRef", [](SolverConfig& c) { c.paperDamp = true; c.dampStarRel = 0.1f; } },
        { "paper damping 0.3 hRef", [](SolverConfig& c) { c.paperDamp = true; c.dampStarRel = 0.3f; } },
        { "paper damping 3 hRef", [](SolverConfig& c) { c.paperDamp = true; c.dampStarRel = 3.f; } },
        { "inertia term (eps |x - y|^2)", [](SolverConfig& c) { c.inertia = true; } },
        { "omega 0.5 (paper x + dx/2)", [](SolverConfig& c) { c.omega = 0.5f; } },
        { "omega 0.5, 3 iterations", [](SolverConfig& c) { c.omega = 0.5f; c.iterations = 3; } },
        { "omega 0.5, epsRel 1", [](SolverConfig& c) { c.omega = 0.5f; c.epsRel = 1.f; } },
        { "4 iterations", [](SolverConfig& c) { c.iterations = 4; } },
        { "4 iterations + paper damping 0.3", [](SolverConfig& c) { c.iterations = 4; c.paperDamp = true; c.dampStarRel = 0.3f; } },
        { "XSPH 0.8", [](SolverConfig& c) { c.xsph = 0.8f; } },
        { "XSPH 1.0", [](SolverConfig& c) { c.xsph = 1.0f; } },
        { "XSPH 0.8 + paper damping 0.3", [](SolverConfig& c) { c.xsph = 0.8f; c.paperDamp = true; c.dampStarRel = 0.3f; } },
        { "epsRel 6", [](SolverConfig& c) { c.epsRel = 6.f; } },
        { "smooth clamp 0.005", [](SolverConfig& c) { c.clampSoft = 0.005f; } },
        { "smooth clamp 0.02", [](SolverConfig& c) { c.clampSoft = 0.02f; } },
        { "smooth clamp 0.05", [](SolverConfig& c) { c.clampSoft = 0.05f; } },
        { "smooth clamp 0.02 + XSPH 1.0", [](SolverConfig& c) { c.clampSoft = 0.02f; c.xsph = 1.0f; } },
        { "smooth clamp 0.05 + XSPH 1.0", [](SolverConfig& c) { c.clampSoft = 0.05f; c.xsph = 1.0f; } },
        { "smooth clamp 0.02 + paper damping 0.3", [](SolverConfig& c) { c.clampSoft = 0.02f; c.paperDamp = true; c.dampStarRel = 0.3f; } },
        { "smooth clamp 0.05 + XSPH 0.8 + damping 0.3", [](SolverConfig& c) { c.clampSoft = 0.05f; c.xsph = 0.8f; c.paperDamp = true; c.dampStarRel = 0.3f; } },
        { "dt 25 ms (one step per tick)", [](SolverConfig& c) { c.dt = 0.025f; } },
        { "dt 25 ms + smooth clamp 0.05", [](SolverConfig& c) { c.dt = 0.025f; c.clampSoft = 0.05f; } },
    };
    for (const K& k : ks) {
        SolverConfig c;
        k.set(c);
        char w[96];
        std::snprintf(w, sizeof w, "2x2x1 %s", k.what);
        PrintRest(w, RestBox(c, 2, 2, 1));
        std::snprintf(w, sizeof w, "4x4x3 %s", k.what);
        PrintRest(w, RestBox(c, 4, 4, 3));
    }
}

// (pass h, Planner board 2427 ruling 1, test (a)) Report only. The 4x4x3 floor jitter: (1) the boundary density of one
// plane against the distance, both models (the pass e lattice table and the continuous volume), and the sawtooth
// measure (the largest jump of d rho / d d between neighbouring samples); (2) a probe particle of the seeded 4x4x3
// lattice moved 0..1 spacing laterally and vertically with the rest frozen: its total density (fluid + walls);
// (3) the speed against height: per 0.25 m layer, the max and rms speed over the last 1 s, its mean density, and where
// the fastest particle of each step sits (layer, and by a side wall or not); the mean vz of the bottom layers over the
// last 4 steps (an in-phase sign flip = a 2-step mode).
namespace {
void Profile(const char* what, SolverConfig c, int nx, int ny, int depth) {
    Solver s(Tank(nx, ny, depth + 1), c);
    Fill(s, 0, (float)nx, 0, (float)ny, 0, (float)depth);
    const int L = depth * 4 + 2;
    std::vector<float> vmax(L, 0.f), rho(L, 0.f);
    std::vector<double> v2(L, 0.0);
    std::vector<int> cnt(L, 0), fastLayer(L, 0), rcnt(L, 0);
    int fastWall = 0, fastCorner = 0;
    double vz[4][3] = {};
    for (int t = 0; t < 300; ++t) {
        s.step();
        if (t < 240) continue;
        int fast = 0;
        float fv = -1.f;
        for (int i = 0; i < s.count(); ++i) {
            const Vec3 p = s.positions()[i], v = s.velocities()[i];
            const int l = std::clamp((int)(p.z / kSpacing), 0, L - 1);
            const float sp = std::sqrt(dot(v, v));
            vmax[l] = std::max(vmax[l], sp);
            v2[l] += sp * sp;
            ++cnt[l];
            if (t == 299) { rho[l] += s.density(i) / s.restDensity(); ++rcnt[l]; }
            if (t >= 296 && l < 3) vz[t - 296][l] += v.z;
            if (sp > fv) { fv = sp; fast = i; }
        }
        const Vec3 p = s.positions()[fast];
        ++fastLayer[std::clamp((int)(p.z / kSpacing), 0, L - 1)];
        const float wx = std::min(p.x, nx - p.x), wy = std::min(p.y, ny - p.y);
        fastWall += std::min(wx, wy) < kRadius;
        fastCorner += std::max(wx, wy) < kRadius;
    }
    const RestRead r = RestBox(c, nx, ny, depth);
    PrintRest(what, r);
    std::printf("[ ipbf jitter ] %s: fastest of each of the last 60 steps: %d within a kernel radius of a side wall, %d of two "
                "(a vertical edge)\n", what, fastWall, fastCorner);
    for (int l = 0; l < L; ++l) {
        if (!cnt[l]) continue;
        std::printf("[ ipbf jitter ]   layer %2d (z %.2f-%.2f m): max %.4f rms %.4f m/s, rho/rhoRest %.4f, fastest %2d/60\n", l,
                    l * kSpacing, (l + 1) * kSpacing, vmax[l], std::sqrt(v2[l] / cnt[l]), rcnt[l] ? rho[l] / rcnt[l] : 0.f,
                    fastLayer[l]);
    }
    for (int t = 0; t < 4; ++t)
        std::printf("[ ipbf jitter ]   step -%d: mean vz layers 0/1/2 %+.4f %+.4f %+.4f m/s\n", 3 - t, vz[t][0] / (nx * ny * 16),
                    vz[t][1] / (nx * ny * 16), vz[t][2] / (nx * ny * 16));
}
// the total density (self + lattice neighbours + walls) of a probe at q, the seeded nx x ny x depth lattice frozen
float ProbeRho(const Solver& s, int nx, int ny, int depth, Vec3 q, Vec3 home) {
    float rho = kMass * KernelW(0.f);
    for (float z = kSpacing / 2; z < depth; z += kSpacing)
        for (float y = kSpacing / 2; y < ny; y += kSpacing)
            for (float x = kSpacing / 2; x < nx; x += kSpacing) {
                const Vec3 d = Vec3{ x, y, z } - q, e = Vec3{ x, y, z } - home;
                if (dot(e, e) < 1e-8f) continue;
                rho += kMass * KernelW(dot(d, d));
            }
    Vec3 g;
    return (rho + s.wallDensityAt(q, &g)) / s.restDensity();
}
} // namespace

TEST(IpbfSolver, FloorJitterStudy) {
    SolverConfig c1;
    c1.wallModel = 1;
    const Solver st(Tank(4, 4, 4)), sa(Tank(4, 4, 4), c1);
    float jt = 0, ja = 0, gPrevT = 0, gPrevA = 0;
    for (int q = 0; q <= 256; ++q) { // d over 0..kRadius in 2 mm steps (the table's bins)
        const float d = kRadius * q / 256.f + 1e-5f;
        float gt, ga;
        st.wallRhoAt(d, &gt);
        sa.wallRhoAt(d, &ga);
        if (q) { jt = std::max(jt, std::fabs(gt - gPrevT)); ja = std::max(ja, std::fabs(ga - gPrevA)); }
        gPrevT = gt; gPrevA = ga;
    }
    for (int q = 0; q <= 8; ++q) {
        const float d = kSpacing * q / 8.f;
        float gt, ga;
        const float rt = st.wallRhoAt(d, &gt), ra = sa.wallRhoAt(d, &ga);
        std::printf("[ ipbf wall ] d %.4f m (%.3f s): table rho/rhoRest %.4f d/dd %+8.2f /m; continuous %.4f %+8.2f /m\n", d,
                    d / kSpacing, rt / st.restDensity(), gt / st.restDensity(), ra / sa.restDensity(), ga / sa.restDensity());
    }
    std::printf("[ ipbf wall ] the largest jump of d rho/dd between 2 mm samples: table %.4f, continuous %.4f (x 1/rhoRest /m)\n",
                jt / st.restDensity(), ja / sa.restDensity());
    // the probe: a floor particle by no side wall (2.125, 2.125, 0.125) and one in the floor-wall edge (0.125, 2.125, 0.125)
    for (int m = 0; m < 2; ++m) {
        const Solver& s = m ? sa : st;
        for (const Vec3 home : { Vec3{ 2.125f, 2.125f, 0.125f }, Vec3{ 0.125f, 2.125f, 0.125f }, Vec3{ 2.125f, 2.125f, 0.375f } }) {
            std::printf("[ ipbf probe ] %s, home (%.3f %.3f %.3f): rho/rhoRest moved laterally (y) / up (z) by 0, 1/8 .. 1 s:",
                        m ? "continuous" : "table", home.x, home.y, home.z);
            for (int q = 0; q <= 8; ++q) std::printf(" %.3f", ProbeRho(s, 4, 4, 3, home + Vec3{ 0, kSpacing * q / 8.f, 0 }, home));
            std::printf(" /");
            for (int q = -4; q <= 8; ++q) std::printf(" %.3f", ProbeRho(s, 4, 4, 3, home + Vec3{ 0, 0, kSpacing * q / 16.f }, home));
            std::printf("\n");
        }
    }
    // the constraint gradient (z) of a floor particle of the frozen lattice at its seed: fluid (spiky) + wall, / rhoRest
    for (int m = 0; m < 2; ++m) {
        SolverConfig c;
        c.wallGradMatch = m == 1;
        const Solver s(Tank(4, 4, 4), c);
        const Vec3 home{ 2.125f, 2.125f, 0.125f };
        Vec3 g{ 0, 0, 0 }, gw;
        for (float z = kSpacing / 2; z < 3.f; z += kSpacing)
            for (float y = kSpacing / 2; y < 4.f; y += kSpacing)
                for (float x = kSpacing / 2; x < 4.f; x += kSpacing) {
                    const Vec3 d = Vec3{ x, y, z } - home;
                    if (dot(d, d) < 1e-8f) continue;
                    g = g - KernelGradW(d, dot(d, d)) * kMass;
                }
        s.wallDensityAt(home, &gw);
        std::printf("[ ipbf probe ] floor particle at its seed, wall gradient %s: d rho/dz fluid %+.3f wall %+.3f total %+.3f /m "
                    "(x 1/rhoRest; 0 = no net push at rest)\n", m ? "matched (spiky ghosts)" : "poly6 (pass e)",
                    g.z / s.restDensity(), gw.z / s.restDensity(), (g.z + gw.z) / s.restDensity());
    }
    struct V { const char* what; int nx, ny, depth; int model; float cs; bool match, edges; bool p6; };
    const V vs[] = { { "4x4x3 table, clamp 0.02", 4, 4, 3, 0, 0.02f, false, false, false },
                     { "4x4x3 table matched, clamp 0.02", 4, 4, 3, 0, 0.02f, true, false, false },
                     { "4x4x3 table matched+edges, clamp 0.02", 4, 4, 3, 0, 0.02f, true, true, false },
                     { "4x4x1 table matched+edges, clamp 0.02", 4, 4, 1, 0, 0.02f, true, true, false },
                     { "2x2x1 table matched+edges, clamp 0.02", 2, 2, 1, 0, 0.02f, true, true, false },
                     { "4x4x3 continuous matched, clamp 0.02", 4, 4, 3, 1, 0.02f, true, false, false },
                     { "4x4x3 table matched+edges, hard clamp", 4, 4, 3, 0, 0.f, true, true, false },
                     { "4x4x3 table gradPoly6+edges, clamp 0.02", 4, 4, 3, 0, 0.02f, false, true, true } };
    for (const V& v : vs) {
        SolverConfig c;
        c.wallModel = v.model;
        c.clampSoft = v.cs;
        c.wallGradMatch = v.match;
        c.wallEdges = v.edges;
        c.gradPoly6 = v.p6;
        Profile(v.what, c, v.nx, v.ny, v.depth);
    }
}

// (pass h) Report only: the boundary fixes (matched ghost gradient + edge/corner terms) with the smooth clamp 0.02, and
// the solver knobs on top, on 2x2x1, 4x4x1 and 4x4x3 against the original gates.
TEST(IpbfSolver, WallFixSweep) {
    struct K { const char* what; void (*set)(SolverConfig&); };
    const K ks[] = {
        { "clamp 0.02 (pass g)", [](SolverConfig& c) { c.clampSoft = 0.02f; } },
        { "clamp 0.02 + matched + edges", [](SolverConfig& c) { c.clampSoft = 0.02f; c.wallGradMatch = c.wallEdges = true; } },
        { "  + epsRel 6", [](SolverConfig& c) { c.clampSoft = 0.02f; c.wallGradMatch = c.wallEdges = true; c.epsRel = 6.f; } },
        { "  + epsRel 6 + XSPH 0.8", [](SolverConfig& c) { c.clampSoft = 0.02f; c.wallGradMatch = c.wallEdges = true; c.epsRel = 6.f; c.xsph = 0.8f; } },
        { "  + XSPH 1.0", [](SolverConfig& c) { c.clampSoft = 0.02f; c.wallGradMatch = c.wallEdges = true; c.xsph = 1.f; } },
        { "  + dt 1/120 (2 steps per 1/60)", [](SolverConfig& c) { c.clampSoft = 0.02f; c.wallGradMatch = c.wallEdges = true; c.dt = 1.f / 120.f; } },
        { "  + XSPH 1.0 + epsRel 6", [](SolverConfig& c) { c.clampSoft = 0.02f; c.wallGradMatch = c.wallEdges = true; c.xsph = 1.f; c.epsRel = 6.f; } },
        { "  + XSPH 1.0 + epsRel 6 + paper damping 0.3", [](SolverConfig& c) { c.clampSoft = 0.02f; c.wallGradMatch = c.wallEdges = true; c.xsph = 1.f; c.epsRel = 6.f; c.paperDamp = true; c.dampStarRel = 0.3f; } },
        { "  + dt 1/120 + epsRel 6", [](SolverConfig& c) { c.clampSoft = 0.02f; c.wallGradMatch = c.wallEdges = true; c.dt = 1.f / 120.f; c.epsRel = 6.f; } },
    };
    for (const K& k : ks) {
        SolverConfig c;
        k.set(c);
        char w[96];
        const int dims[3][3] = { { 2, 2, 1 }, { 4, 4, 1 }, { 4, 4, 3 } };
        for (const auto& d : dims) {
            std::snprintf(w, sizeof w, "%dx%dx%d %s", d[0], d[1], d[2], k.what);
            PrintRest(w, RestBox(c, d[0], d[1], d[2]));
        }
    }
}

// (pass i) Report only: the jitter fixes WITHOUT the damping trio (Planner board 2445 item 2: the root cause is the
// 2-iteration Jacobi under hydrostatic load) against the trio, on 2x2x1 and 4x4x3, with the cost per step (1 thread).
static void JitterVariant(const char* what, const SolverConfig& c) {
    const int dims[2][3] = { { 2, 2, 1 }, { 4, 4, 3 } };
    for (const auto& d : dims) {
        StepProf p;
        const RestRead r = RestBox(c, d[0], d[1], d[2], 0.f, &p);
        char w[96];
        std::snprintf(w, sizeof w, "%dx%dx%d %s", d[0], d[1], d[2], what);
        PrintRest(w, r);
        std::printf("[ ipbf cost ] %-44s: %.3f ms/step (1 thread), %.3f us per particle-step\n", w, p.msTotal / p.steps,
                    p.msTotal * 1000 / (double)p.particleSteps);
    }
}
// Measured (sandbox -O1, 4x4x3 max speed at 5 s / 4-5 s window / compression / ms per step 1 thread; 2x2x1 max):
//   defaults (2 iterations)            16.5 / 18.0 cm/s, 60/60 over, 8.6%, 17.8 ms; 2x2x1 2.7 (7/60 over)
//   + trio                              2.2 /  2.6 cm/s,  0/60 over, 10.9%, 16.5 ms; 2x2x1 1.2
//   warm start 1 (the full correction)  diverges: 115 m/s (the correction is in v already, so it is applied twice)
//   deep +2 iterations (C > 0.02)      17.7 / 21.0 cm/s, 7.5%, 30.7 ms; deep +4: 47.7 / 75 cm/s, 43.0 ms (worse: loaded
//                                      particles move against neighbours that hold)
//   4 iterations (all)                  7.8 /  9.9 cm/s, 60/60 over, 7.1%, 29.9 ms; 2x2x1 3.1 (11/60 over)
//   sleep (3 cm/s, 30 steps)           17.3 cm/s (2336 of 3072 asleep: the awake ones keep jittering), 21.4 ms; 2x2x1 0.0
// So more iterations alone do not settle it: the stiff kick becomes velocity at any iteration count.
// Run 2 (43fc3e7b):
//   warm start 2 (support only)        41.8 / 65.8 cm/s, compression -0.1% (it lifts); 2x2x1 2.3 (4/60 over, -22.8%)
//   settled trio (0.3 m/s, 30 steps)   54.2 / 60.4 cm/s, 1198 of 3072 settled at 5 s (switching the trio per particle
//                                      kicks the boundary between settled and not); 2x2x1 2.8 (39/60 over), 23.6 ms
//   settled trio + warm start 2         1.2 / 45.8 cm/s (42/60 over), creep -6 cm; 2x2x1 0.09 cm/s, 0.1%: not stable
//   4 iterations + warm start 2        14.3 / 46.1 cm/s, creep -18.5 cm, 26.5 ms
// None passes 4x4x3 without the (global) trio.
TEST(IpbfSolver, JitterFixStudy) {
    struct K { const char* what; void (*set)(SolverConfig&); };
    const K ks[] = {
        { "pass i defaults", [](SolverConfig&) {} },
        { "warm start 2 (support only)", [](SolverConfig& c) { c.warmStart = 2; } },
        { "settled trio (0.3 m/s, 30 steps)", [](SolverConfig& c) { c.settleSteps = 30; } },
        { "settled trio + warm start 2", [](SolverConfig& c) { c.settleSteps = 30; c.warmStart = 2; } },
        { "4 iterations + warm start 2", [](SolverConfig& c) { c.iterations = 4; c.warmStart = 2; } },
    };
    for (const K& k : ks) {
        SolverConfig c;
        k.set(c);
        JitterVariant(k.what, c);
    }
    SolverConfig c;
    c.settleSteps = 30;
    Solver s(Tank(4, 4, 4), c);
    Fill(s, 0, 4, 0, 4, 0, 3);
    for (int t = 0; t < 300; ++t) s.step();
    std::printf("[ ipbf ] 4x4x3 settled trio: %d of %d settled at 5 s, max speed %.4f\n", s.settled(), s.count(), MaxSpeed(s));
}

// (pass k) The last jitter try: (a) the trio phased in by a per-particle calm weight (blendRate), (b) the paper's damping
// alone on the defaults. Report only; the 1/4/8 hash of the blend is checked below.
TEST(IpbfSolver, JitterPassKStudy) {
    struct K { const char* what; void (*set)(SolverConfig&); };
    const K ks[] = {
        { "blend 0.1-0.4 m/s, ramp 1/30", [](SolverConfig& c) { c.blendRate = 1.f / 30; } },
        { "blend 0.05-0.25 m/s, ramp 1/60", [](SolverConfig& c) { c.blendRate = 1.f / 60; c.blendV0 = 0.05f; c.blendV1 = 0.25f; } },
        { "blend 0.2-0.6 m/s, ramp 1/10", [](SolverConfig& c) { c.blendRate = 0.1f; c.blendV0 = 0.2f; c.blendV1 = 0.6f; } },
        { "paper damping alone (alpha* 0.3)", [](SolverConfig& c) { c.paperDamp = true; c.dampStarRel = 0.3f; } },
        { "paper damping alone (alpha* 1.0)", [](SolverConfig& c) { c.paperDamp = true; c.dampStarRel = 1.0f; } },
    };
    for (const K& k : ks) {
        SolverConfig c;
        k.set(c);
        JitterVariant(k.what, c);
    }
}
// (pass k) The blend (0.1-0.4 m/s, ramp 1/30) on the defaults passes the ORIGINAL resting gates (sandbox -O1 of 21a97a5a:
// 2x2x1 2.35 cm/s, 14.2%, creep -4.0 mm; 4x4x3 2.41 cm/s (2.6 over 4-5 s, 0 of 60 steps over), 11.0%, creep -3.9 mm).
// Scene E with it (30 s): outflow 20-30 s 94.7%, jet 0.969, pool 1.461 m, fastest rise 1.17 m/s. Not the default (a Planner
// call: it moves the pinned hashes). Paper damping alone fails: 4x4x3 14.7 cm/s (alpha* 0.3), 15.7 (1.0).
TEST(IpbfSolver, RestingBoxAtRestBlend) {
    SolverConfig c;
    c.blendRate = 1.f / 30;
    for (const auto& d : { std::array<int, 3>{ 2, 2, 1 }, std::array<int, 3>{ 4, 4, 3 } }) {
        const RestRead r = RestBox(c, d[0], d[1], d[2]);
        char w[64];
        std::snprintf(w, sizeof w, "resting box %dx%dx%d (blend)", d[0], d[1], d[2]);
        PrintRest(w, r);
        EXPECT_EQ(r.n, r.n0);
        EXPECT_LT(r.vMax, 0.05f) << w;
        EXPECT_LT(r.comp, 0.20f) << w;
        EXPECT_LT(std::fabs(r.creep), 0.005f) << w;
    }
}
TEST(IpbfSolver, BlendHashOneFourEight) {
    JobSystem js4(4), js8(8);
    auto run = [](JobSystem* js) {
        SolverConfig c;
        c.blendRate = 1.f / 30;
        c.reorderEvery = 10;
        Solver s(Tank(4, 2, 3), c);
        s.setJobs(js);
        Fill(s, 0, 1.5f, 0, 2, 0, 2);
        for (int t = 0; t < 120; ++t) s.step();
        return s.hash();
    };
    const uint64_t h1 = run(nullptr), h4 = run(&js4), h8 = run(&js8);
    std::printf("[ ipbf ] blend dam break hash %016llx %016llx %016llx\n", (unsigned long long)h1, (unsigned long long)h4,
                (unsigned long long)h8);
    EXPECT_EQ(h4, h1);
    EXPECT_EQ(h8, h1);
}

// (pass i) The jitter knobs stay thread-count independent (Jacobi per particle; the carried state follows the reorder and
// the compaction): the dam break with all of them and the Morton reorder, 1 and 4 threads.
TEST(IpbfSolver, JitterFixHashOneFour) {
    JobSystem js4(4);
    auto run = [](JobSystem* js) {
        SolverConfig c;
        c.warmStart = 2;
        c.deepIters = 2;
        c.sleepSteps = 10;
        c.reorderEvery = 10;
        Solver s(Tank(4, 2, 3), c);
        s.setJobs(js);
        Fill(s, 0, 1.5f, 0, 2, 0, 2);
        for (int t = 0; t < 120; ++t) s.step();
        EXPECT_EQ(s.count(), 384);
        return s.hash();
    };
    const uint64_t h1 = run(nullptr), h4 = run(&js4);
    std::printf("[ ipbf ] jitter knobs dam break hash 1 thread %016llx, 4 %016llx\n", (unsigned long long)h1, (unsigned long long)h4);
    EXPECT_EQ(h4, h1);
    JobSystem js8(8);
    auto runSettle = [](JobSystem* js) { // the settled trio alone (no reorder): the would-be default
        SolverConfig c;
        c.settleSteps = 30;
        Solver s(Tank(4, 2, 3), c);
        s.setJobs(js);
        Fill(s, 0, 1.5f, 0, 2, 0, 2);
        for (int t = 0; t < 120; ++t) s.step();
        return s.hash();
    };
    const uint64_t s1 = runSettle(nullptr), s4 = runSettle(&js4), s8 = runSettle(&js8);
    std::printf("[ ipbf ] settled trio dam break hash 1 thread %016llx, 4 %016llx, 8 %016llx\n", (unsigned long long)s1,
                (unsigned long long)s4, (unsigned long long)s8);
    EXPECT_EQ(s4, s1);
    EXPECT_EQ(s8, s1);
}

// (pass h, ruling 2) Where the IPBF contact p95 columns are: the pool of SlopedPoolContact at rest 3 s, per 0.25 m column
// the lowest particle's SDF distance (> 0: above the bed, a float); the columns at or over the p95, by x (1 m bins), by
// a side wall (y < 0.5 or > 11.5 m), and by the bed height modulo a spacing (the seeded lattice against the bed). Both
// boundary models. In metres.
TEST(IpbfTerrain, ContactTailWhere) {
    JobSystem js4(4);
    Heightfield hf;
    hf.nx = 9; hf.ny = 13; hf.cell = 1.f;
    for (int j = 0; j < 13; ++j)
        for (int i = 0; i < 9; ++i) hf.h.push_back(i >= 3 ? 0.12f * (i - 3) + 0.02f * j : 0.02f * j);
    Domain d = SceneE::Make();
    d.sdf = MakeHeightfieldSdf(hf);
    const char* names[4] = { "table (pass g)", "table + buried-face skip", "table + skip + matched + edges",
                             "continuous + skip + matched + edges" };
    for (int model = 0; model < 4; ++model) {
        SolverConfig c;
        c.wallModel = model == 3 ? 1 : 0;
        c.wallBuriedSkip = model >= 1;
        c.wallGradMatch = c.wallEdges = model >= 2;
        Solver s(d, c);
        s.setJobs(&js4);
        Vec3 n;
        for (float z = kSpacing / 2; z < 1.f; z += kSpacing)
            for (float y = kSpacing / 2; y < 12.f; y += kSpacing)
                for (float x = 3.f + kSpacing / 2; x < 8.f; x += kSpacing)
                    if (d.sdf({ x, y, z }, &n) >= 0.5f * kSpacing) s.add({ x, y, z }, { 0, 0, 0 });
        for (int t = 0; t < 180; ++t) s.step();
        struct Col { float d, z; int count; };
        std::map<std::pair<int, int>, Col> low;
        for (const Vec3& p : s.positions()) {
            if (p.x < 3.f || p.x >= 8.f || p.z >= 3.f) continue;
            const float dd = d.sdf(p, &n);
            const auto key = std::make_pair((int)std::floor(p.x / kSpacing), (int)std::floor(p.y / kSpacing));
            auto it = low.find(key);
            if (it == low.end()) low.emplace(key, Col{ dd, p.z, 1 });
            else { if (dd < it->second.d) { it->second.d = dd; it->second.z = p.z; } ++it->second.count; }
        }
        std::vector<float> all;
        for (const auto& kv : low) all.push_back(kv.second.d);
        const ContactGapStats g = GapStats(all, kSpacing);
        int byX[5] = {}, nX[5] = {}, side = 0, nSide = 0, byFrac[4] = {}, nFrac[4] = {}, shallow = 0;
        for (const auto& kv : low) {
            const float cx = (kv.first.first + 0.5f) * kSpacing, cy = (kv.first.second + 0.5f) * kSpacing;
            const int xb = std::clamp((int)(cx - 3.f), 0, 4);
            const bool sd = cy < 0.5f || cy > 11.5f;
            const float h = hf.height(cx, cy);
            const int fb = std::clamp((int)(std::fmod(h, kSpacing) / kSpacing * 4.f), 0, 3);
            const bool tail = kv.second.d >= g.p95;
            ++nX[xb]; nSide += sd; ++nFrac[fb];
            if (tail) { ++byX[xb]; side += sd; ++byFrac[fb]; shallow += kv.second.count <= 2; }
        }
        std::printf("[ ipbf tail ] %s: %d columns, lowest particle above the bed: median %.3f m p95 %.3f m max %.3f m "
                    "(%.2f / %.2f spacings), over 1 spacing %.1f%%\n", names[model], g.columns, g.median,
                    g.p95, g.max, g.median / kSpacing, g.p95 / kSpacing, 100.f * g.overOne);
        std::printf("[ ipbf tail ]   tail columns (>= p95) by x 3-4..7-8 m: %d/%d %d/%d %d/%d %d/%d %d/%d; by a side wall %d/%d; "
                    "by bed height mod s in quarters: %d/%d %d/%d %d/%d %d/%d; tail columns with <= 2 particles (shoreline) %d\n",
                    byX[0], nX[0], byX[1], nX[1], byX[2], nX[2], byX[3], nX[3], byX[4], nX[4], side, nSide, byFrac[0], nFrac[0],
                    byFrac[1], nFrac[1], byFrac[2], nFrac[2], byFrac[3], nFrac[3], shallow);
    }
}

// Tuning read (prints only): the resting box with the pass e fixes switched off one at a time.
TEST(IpbfSolver, KnobSweep) {
    for (int v = 0; v < 6; ++v) {
        SolverConfig c;
        const char* what = "pass e defaults";
        if (v == 1) { c.wallGhosts = false; what = "no wall ghosts"; }
        if (v == 2) { c.epsRel = 0.0f; c.maxStep = 1e9f; what = "no regulariser, no step clamp"; }
        if (v == 3) { c.xsph = 0.0f; what = "no XSPH"; }
        if (v == 4) { c.lastDamp = 1.0f; what = "lastDamp 1 (pass d)"; }
        if (v == 5) { c.iterations = 4; what = "4 iterations"; }
        PrintRest(what, RestBox(c, 2, 2, 1));
    }
}

// (pass f) Cost per SIM SECOND and per particle-step, by phase, at a resting block (4x4x3 m) on 1 and 4 threads.
TEST(IpbfSolver, RestingBlockCost) {
    JobSystem js4(4);
    for (JobSystem* js : { (JobSystem*)nullptr, &js4 }) {
        Domain d = Tank(4, 4, 4);
        Solver s(d);
        Fill(s, 0, 4, 0, 4, 0, 3);
        s.setJobs(js);
        for (int t = 0; t < 30; ++t) s.step();
        StepProf p;
        s.setProf(&p);
        for (int t = 0; t < 60; ++t) s.step();
        const double ps = (double)p.particleSteps;
        std::printf("[ ipbf cost ] resting block %d particles, %d threads: %.1f ms per sim second (%.2f ms/step), %.2f us per "
                    "particle-step; %.1f neighbours/particle; per step ms: guess %.3f build %.3f density %.3f newton %.3f "
                    "velocity %.3f xsph %.3f compact %.3f\n", s.count(), js ? 4 : 1, p.msTotal / p.steps * 60, p.msTotal / p.steps,
                    p.msTotal * 1000 / ps, p.neighbours / ps, p.msGuess / p.steps, p.msBuild / p.steps, p.msDensity / p.steps,
                    p.msNewton / p.steps, p.msVelocity / p.steps, p.msXsph / p.steps, p.msCompact / p.steps);
    }
}

// added - removed == count, every step, with inflow and outflow (scene E's box for 5 s).
TEST(IpbfSolver, ParticleCountConserved) {
    SceneE e;
    for (int t = 0; t < 300; ++t) {
        e.step();
        ASSERT_EQ(e.s.added() - e.s.removed(), (int64_t)e.s.count()) << "step " << t;
    }
    EXPECT_GT(e.s.added(), 3840 + 900);
}

TEST(IpbfSolver, HashOneFourEight) {
    JobSystem js4(4), js8(8);
    auto run = [](JobSystem* js) {
        Solver s(Tank(4, 2, 3));
        s.setJobs(js);
        Fill(s, 0, 1.5f, 0, 2, 0, 2);     // a dam break
        for (int t = 0; t < 120; ++t) s.step();
        return s.hash();
    };
    const uint64_t h1 = run(nullptr), h4 = run(&js4), h8 = run(&js8);
    std::printf("[ ipbf ] dam break hash after 2 s: 1 thread %016llx, 4 %016llx, 8 %016llx\n", (unsigned long long)h1,
                (unsigned long long)h4, (unsigned long long)h8);
    EXPECT_EQ(h4, h1);
    EXPECT_EQ(h8, h1);
    EXPECT_EQ(h1, 0xf30fd87404d13569ull) << "(pass 3b) pinned: XSPH list + AVX2 lanes + the trio blend with its own eps weight, calmInit, blend down 1/240, fast fall over 3.5 m/s at 1/5, settle 1.3/0.6; was 90f4c0c99eefd140 (pass 3, no fast fall), 1e0c7d81d89e8453, before that 54aef0bb85546a65 "
                                            "(LegacyConfig, still pinned in NbrCacheMatchesBaseHash)";
}

// (pass g) The neighbour cache (Gauss-Newton reads the density pass's list) must not change results: the dam break's hash
// is pinned (HashOneFourEight's 1-thread line), with the cache on and off.
// (pass i) RE-PINNED f3ff92e3c7a0a393 (pass f base 1ee1f2ed) -> 54aef0bb85546a65: wallGradMatch, wallEdges and clampSoft 0.02
// became the defaults (Planner board 2445: bug fixes of the boundary gradient, the edge double count and the free-surface
// kick). Equal on 1/4/8 threads (sandbox run of a0560882); scene E's HeadToHead hash 436a04f9e0bd186d on 1/4/8.
constexpr uint64_t kDamBreakBaseHash = 0x54aef0bb85546a65ull;
// (pass k) and the sorted cell runs (search 1, the pass k default) on 1/4/8 threads.
// (cost pass) and search 3 (slots + the spiky coefficient).
TEST(IpbfSolver, NbrCacheMatchesBaseHash) {
    JobSystem js4(4), js8(8);
    for (int mode = 0; mode < 5; ++mode) // 0 cache, 1 grid walk without the cache, 2 sorted runs, 3 runs + slot list, 4 + coef
        for (JobSystem* js : { (JobSystem*)nullptr, &js4, &js8 }) {
            Solver s(Tank(4, 2, 3), LegacyConfig());
            s.setSpeedKnobs(mode == 0, 0.f, 0);
            s.setSearch(mode >= 2 ? mode - 1 : 0, 0.f, false);
            s.setJobs(js);
            Fill(s, 0, 1.5f, 0, 2, 0, 2);
            for (int t = 0; t < 120; ++t) s.step();
            EXPECT_EQ(s.hash(), kDamBreakBaseHash) << "mode " << mode << " threads " << (js ? js->threadCount() : 1);
        }
}

// (pass k) the Verlet skin kept across steps: its own hash, equal on 1/4/8 threads; the list builds per step printed
TEST(IpbfSolver, SkinReuseHashOneFourEight) {
    JobSystem js4(4), js8(8);
    for (float skin : { 0.10f, 0.15f }) {
        uint64_t h[3];
        int64_t builds = 0;
        int q = 0;
        for (JobSystem* js : { (JobSystem*)nullptr, &js4, &js8 }) {
            Solver s(Tank(4, 2, 3));
            s.setSearch(0, skin, true);
            s.setJobs(js);
            Fill(s, 0, 1.5f, 0, 2, 0, 2);
            for (int t = 0; t < 120; ++t) s.step();
            h[q++] = s.hash();
            builds = s.skinBuilds();
        }
        std::printf("[ ipbf ] skin %.2f reuse: dam break hash %016llx %016llx %016llx; %lld list builds in 120 steps\n", skin,
                    (unsigned long long)h[0], (unsigned long long)h[1], (unsigned long long)h[2], (long long)builds);
        EXPECT_EQ(h[1], h[0]);
        EXPECT_EQ(h[2], h[0]);
    }
}

// (pass k) The search variants' cost: ms per step on 4 threads (best of 3 interleaved rounds from one copied state),
// the allocated working set, the skin list's builds per step, live and solved particles. Scene E at 10 s (about 6k) and
// the 32k blob 1 s after its drop. Report only (the -O3 numbers come from water/swe-bench-ipbf on the PC).
TEST(IpbfBench, SearchVariants) {
    JobSystem js4(4);
    struct V { const char* what; int search; float skin; bool reuse; };
    const V vs[] = { { "cache (pass i default)", 0, 0.f, false }, { "skin 0.10 reuse", 0, 0.10f, true },
                     { "skin 0.15 reuse", 0, 0.15f, true }, { "sorted runs (pass k default)", 1, 0.f, false },
                     { "runs + slot list", 2, 0.f, false } };
    auto bench = [&](const char* scene, auto& warm, auto stepOf, int steps) {
        double best[5] = { 1e30, 1e30, 1e30, 1e30, 1e30 };
        StepProf last[5];
        double mb[5] = {};
        double builds[5] = {};
        int live = 0, solved = 0;
        for (int round = 0; round < 3; ++round)
            for (int v = 0; v < 5; ++v) {
                auto e = warm;
                Solver& s = stepOf(e);
                s.setSearch(vs[v].search, vs[v].skin, vs[v].reuse);
                s.setJobs(&js4);
                StepProf p;
                s.setProf(&p);
                const int64_t b0 = s.skinBuilds();
                for (int t = 0; t < steps; ++t) {
                    if constexpr (std::is_same_v<std::decay_t<decltype(e)>, SceneE>) e.step(); else s.step();
                }
                s.setProf(nullptr);
                s.setJobs(nullptr);
                best[v] = std::min(best[v], p.msTotal / p.steps);
                last[v] = p;
                mb[v] = s.workingSetBytes() / 1048576.0;
                builds[v] = (double)(s.skinBuilds() - b0) / steps;
                live = s.count();
                solved = s.count() - s.sleeping();
            }
        for (int v = 0; v < 5; ++v) {
            const StepProf& p = last[v];
            const double k = 1.0 / p.steps;
            std::printf("[ ipbf search ] %-6s %-30s %d live / %d solved: best %.2f ms/step (4 thr), %.3f us/particle-step, "
                        "%.1f MB (%.0f B/particle), skin builds/step %.2f; per step: build %.2f density %.2f newton %.2f "
                        "xsph %.2f\n", scene, vs[v].what, live, solved, best[v], best[v] * 1000.0 / live, mb[v],
                        mb[v] * 1048576.0 / live, builds[v], p.msBuild * k, p.msDensity * k, p.msNewton * k, p.msXsph * k);
        }
    };
    {
        SceneE warm;
        warm.s.setJobs(&js4);
        for (int t = 0; t < 600; ++t) warm.step();
        warm.s.setJobs(nullptr);
        bench("E", warm, [](SceneE& e) -> Solver& { return e.s; }, 30);
    }
    {
        Solver warm = MakeBlob32k();
        warm.setJobs(&js4);
        for (int t = 0; t < 60; ++t) warm.step();
        warm.setJobs(nullptr);
        bench("32k", warm, [](Solver& s) -> Solver& { return s; }, 10);
    }
}

// (pass g) The skin list and the Morton reorder change the sum order (so not the base hash) but stay independent of the
// thread count; the reorder keeps the particle count and the set of positions.
TEST(IpbfSolver, SkinAndReorderHashOneFour) {
    JobSystem js4(4);
    for (int v = 0; v < 3; ++v) {
        const float skin = v == 1 ? 0.f : 0.1f;
        const int every = v == 0 ? 0 : 10;
        auto run = [&](JobSystem* js) {
            Solver s(Tank(4, 2, 3));
            s.setSpeedKnobs(true, skin, every);
            s.setJobs(js);
            Fill(s, 0, 1.5f, 0, 2, 0, 2);
            for (int t = 0; t < 120; ++t) s.step();
            EXPECT_EQ(s.count(), 384);
            return s.hash();
        };
        const uint64_t h1 = run(nullptr), h4 = run(&js4);
        std::printf("[ ipbf ] skin %.2f reorder every %d: dam break hash 1 thread %016llx, 4 %016llx\n", skin, every,
                    (unsigned long long)h1, (unsigned long long)h4);
        EXPECT_EQ(h4, h1);
    }
}

// (pass g) A/B of the speed knobs on one binary under one load: scene E warmed up 10 s, then each variant runs 60 steps
// from a copy of that state on 4 threads, the variants interleaved over 3 rounds (load drift hits all alike). Prints
// the best and the median ms per step per variant and its phase split. Report only.
TEST(IpbfBench, SpeedKnobsAB) {
    JobSystem js4(4);
    SceneE warm;
    warm.s.setJobs(&js4);
    for (int t = 0; t < 600; ++t) warm.step();
    warm.s.setJobs(nullptr);
    struct V { const char* what; bool cache; float skin; int every; std::vector<double> ms; StepProf last; };
    std::vector<V> vs = { { "base (no cache, no skin, no reorder)", false, 0.f, 0, {}, {} },
                          { "nbrCache", true, 0.f, 0, {}, {} },
                          { "nbrCache + reorder 10", true, 0.f, 10, {}, {} },
                          { "nbrCache + skin 0.05", true, 0.05f, 0, {}, {} },
                          { "nbrCache + skin 0.1", true, 0.1f, 0, {}, {} },
                          { "nbrCache + skin 0.05 + reorder 10", true, 0.05f, 10, {}, {} },
                          { "reorder 10 only", false, 0.f, 10, {}, {} } };
    for (int round = 0; round < 3; ++round)
        for (V& v : vs) {
            SceneE e = warm;
            e.s.setSearch(0, v.skin, false); // (pass k) these are the pass g variants of the grid walk
            e.s.setSpeedKnobs(v.cache, v.skin, v.every);
            e.s.setJobs(&js4);
            StepProf p;
            e.s.setProf(&p);
            for (int t = 0; t < 60; ++t) e.step();
            e.s.setProf(nullptr);
            e.s.setJobs(nullptr);
            v.ms.push_back(p.msTotal / p.steps);
            v.last = p;
        }
    for (V& v : vs) {
        std::sort(v.ms.begin(), v.ms.end());
        const StepProf& p = v.last;
        const double k = 1.0 / p.steps;
        std::printf("[ ipbf AB ] %-36s %d particles: best %.2f median %.2f ms/step (4 thr), %.2f us/particle-step; per step: "
                    "reorder %.2f build %.2f density %.2f newton %.2f xsph %.2f\n", v.what, warm.s.count(), v.ms[0], v.ms[1],
                    v.ms[0] * 1000.0 * p.steps / p.particleSteps, p.msReorder * k, p.msBuild * k, p.msDensity * k,
                    p.msNewton * k, p.msXsph * k);
    }
}

// (pass g) Terrain contact (User ruling 12-15: gap median <= 0.5 spacing, p95 <= 1 spacing, particles and S0 cells
// alike). Scene E's box with a sloped pool bed: h = 0.12 (x - 3) + 0.02 y over the pool (x >= 3), a 1 m heightfield
// plugged in as Domain::sdf. IPBF: the pool seeded above the bed, (a) 3 s at rest, (b) 10 s with the river falling in;
// per 0.25 m column of the pool (x 3..8, z < 3) the lowest particle's SDF distance. "centre" is that distance, "face" is
// it minus half a spacing (the particle's volume reaches s/2 below its centre). S0: the same bed as solid cells (a cell
// is rock when its centre is under the bed), filled to 1 m; per wet column the bottom of its lowest wet cell minus the
// bed height at the column's centre (signed: < 0 = the water cell reaches into the true ground). Report only for now.
namespace {
Heightfield SlopedPoolBed() {
    Heightfield hf;
    hf.nx = 9; hf.ny = 13; hf.cell = 1.f;
    for (int j = 0; j < 13; ++j)
        for (int i = 0; i < 9; ++i) hf.h.push_back(i >= 3 ? 0.12f * (i - 3) + 0.02f * j : 0.02f * j);
    return hf;
}
void PrintGap(const char* what, const ContactGapStats& g, float spacing, float shift) {
    std::printf("[ ipbf contact ] %-40s %4d columns: median %.3f p95 %.3f max %.3f spacings; over 1 spacing %.1f%%\n", what,
                g.columns, (g.median - shift) / spacing, (g.p95 - shift) / spacing, (g.max - shift) / spacing, 100.f * g.overOne);
}
} // namespace

TEST(IpbfTerrain, SlopedPoolContact) {
    JobSystem js4(4);
    const Heightfield hf = SlopedPoolBed();
    Domain d = SceneE::Make();
    d.sdf = MakeHeightfieldSdf(hf);
    for (int phase = 0; phase < 2; ++phase) {
        Solver s(d);
        s.setJobs(&js4);
        Vec3 n;
        for (float z = kSpacing / 2; z < 1.f; z += kSpacing)
            for (float y = kSpacing / 2; y < 12.f; y += kSpacing)
                for (float x = 3.f + kSpacing / 2; x < 8.f; x += kSpacing)
                    if (d.sdf({ x, y, z }, &n) >= 0.5f * kSpacing) s.add({ x, y, z }, { 0, 0, 0 });
        double acc = 0;
        int slot = 0;
        const int steps = phase == 0 ? 180 : 600;
        for (int t = 0; t < steps; ++t) {
            if (phase == 1) { // scene E's river (SceneE::step)
                acc += 3.0 * kDt / (kSpacing * kSpacing * kSpacing);
                while (acc >= 1.0) {
                    acc -= 1.0;
                    s.add({ kSpacing / 2, (slot + 0.5f) * kSpacing, 10.f + kSpacing / 2 }, { 1.f, 0, 0 });
                    slot = (slot + 1) % 48;
                }
            }
            s.step();
        }
        const ContactGapStats g = ContactGap(s.positions(), d.sdf, kSpacing, 3.f, 8.f, 3.f, kSpacing);
        char w[96];
        std::snprintf(w, sizeof w, "IPBF %s, centre", phase == 0 ? "pool at rest 3 s" : "river on, 10 s");
        PrintGap(w, g, kSpacing, 0.f);
        std::snprintf(w, sizeof w, "IPBF %s, face", phase == 0 ? "pool at rest 3 s" : "river on, 10 s");
        PrintGap(w, g, kSpacing, 0.5f * kSpacing);
        EXPECT_GT(g.columns, 600);
    }
    // the S0 cells on the same bed
    swe::Config3 c3;
    c3.nx = 8; c3.ny = 12; c3.nz = 14; c3.cellMm = 1000;
    swe::Cells c(c3);
    for (int k = 0; k < 14; ++k)
        for (int j = 0; j < 12; ++j)
            for (int i = 0; i < 8; ++i)
                if ((i < 3 && k < 10) || k + 0.5f < hf.height(i + 0.5f, j + 0.5f)) c.setSolid(i, j, k, true);
    c.fillToLevelUm(1000000);
    std::vector<float> gaps, absGaps;
    for (int j = 0; j < 12; ++j)
        for (int i = 3; i < 8; ++i)
            for (int k = 0; k < 14; ++k) {
                if (c.solid(i, j, k) || c.fillUm(i, j, k) <= 0) continue;
                const float gp = (float)k - hf.height(i + 0.5f, j + 0.5f);
                gaps.push_back(gp);
                absGaps.push_back(std::fabs(gp));
                break;
            }
    const ContactGapStats ga = GapStats(absGaps, 1.f), gs = GapStats(gaps, 1.f);
    std::printf("[ ipbf contact ] S0 cells (1 m) %d wet columns: |gap| median %.3f p95 %.3f max %.3f m (= cell spacings; "
                "%.2f / %.2f / %.2f particle spacings); signed min %.3f max %.3f m\n", ga.columns, ga.median, ga.p95, ga.max,
                ga.median / kSpacing, ga.p95 / kSpacing, ga.max / kSpacing, gaps.empty() ? 0.f : *std::min_element(gaps.begin(), gaps.end()), gs.max);
    EXPECT_GT(ga.columns, 30); // 38 of the 60 pool columns are wet at a 1 m level (the bed reaches 0.84 m)
}

// The head-to-head on scene E. IPBF: 20 s to a steady fall, then 1 s on each of 1, 4 and 8 threads from the same state
// (hashes equal), the fall speed of the jet just above the pool against free fall from the river's surface, the
// outflow against the inflow, the particle count. S0: the coupled scene E (2D + 3D box) for 20 s, then 1 s timed on 1,
// 4 and 8 threads. Times per simulated second (IPBF steps at 1/60 s, S0 ticks at 25 ms).
// (pass i) Report only (Planner board 2445 item 1b): scene E's dynamics per config, 30 s on 4 threads. The jet 0.5-1.5 m
// above the pool against free fall from the river's surface (gate 0.95-1.06), the outflow over 20-30 s against the 3 m^3/s
// inflow (gate within 2%), the pool level. At 20 s (outflow over 15-20 s): defaults 93.3%, jet 0.973, pool 1.399 m, fastest
// rise 1.07 m/s; trio 73.2%, jet 0.988, pool 1.551 m (still filling), rise 0.55 m/s.
// At 30 s (outflow 20-30 s): defaults 97.8%, jet 0.974 (0.960-0.992), pool 1.404 m, rise 0.71 m/s; trio 96.8%, jet 0.970
// (0.954-0.986), pool 1.569 m, rise 0.53 m/s; settled trio 94.0%, jet 0.974, pool 1.414 m, 609 settled.
// (cost pass) tEnd / tFrom: the run's length and the outflow window's start, s; the particle ledger checked every step
static double SceneEDyn(const char* what, const SolverConfig& c, JobSystem* js, int tEnd = 30, int tFrom = 20) {
    SceneE e(c);
    e.s.setJobs(js);
    int64_t rem15 = 0;
    for (int t = 0; t < tEnd * 60; ++t) {
        if (t == tFrom * 60) rem15 = e.s.removed();
        e.step();
        if (e.s.added() - e.s.removed() != (int64_t)e.s.count()) { ADD_FAILURE() << what << ": particle ledger at step " << t; break; }
    }
    const double vol = kSpacing * kSpacing * kSpacing;
    const double qOut = (e.s.removed() - rem15) * vol / (double)(tEnd - tFrom);
    int nPool = 0;
    for (const Vec3& p : e.s.positions()) nPool += p.x >= 5.f && p.z < 4.f;
    const double pool = nPool * vol / 36.0;
    double rSum = 0, rLo = 1e9, rHi = 0, vMax = 0, splash = 0;
    int nJet = 0;
    for (int i = 0; i < e.s.count(); ++i) {
        const Vec3 p = e.s.positions()[i], v = e.s.velocities()[i];
        vMax = std::max(vMax, (double)-v.z);
        if (p.x >= 3.f && p.z < pool + 0.5 && v.z > 0.f) splash = std::max(splash, (double)v.z); // the rebound off the plunge
        if (p.x < 3.f || p.z < pool + 0.5 || p.z > pool + 1.5) continue;
        const double r = -v.z / std::sqrt(2 * 9.81 * (10.25 - p.z));
        rLo = std::min(rLo, r); rHi = std::max(rHi, r); rSum += r; ++nJet;
    }
    std::printf("[ ipbf scene E dyn ] %-28s: %d particles (%d settled); pool %.3f m; outflow %d-%d s %.3f m^3/s (%.1f%% of 3); jet %d "
                "particles, speed / free fall %.3f (%.3f .. %.3f); fastest fall %.2f m/s; fastest rise in the pool %.2f m/s; "
                "hash %016llx\n", what, e.s.count(), e.s.settled(), pool, tFrom, tEnd, qOut, 100.0 * qOut / 3.0, nJet,
                nJet ? rSum / nJet : 0.0, rLo, rHi, vMax, splash, (unsigned long long)e.s.hash());
    return qOut;
}
TEST(IpbfSceneE, DynamicsStudy) {
    JobSystem js4(4);
    SolverConfig trio;
    ApplyDampingTrio(trio);
    SolverConfig settle;
    settle.settleSteps = 30;
    SceneEDyn("pass i defaults", SolverConfig{}, &js4);
    SceneEDyn("defaults + trio", trio, &js4);
    SceneEDyn("settled trio", settle, &js4);
}
TEST(IpbfSceneE, BlendDynamicsStudy) { // (pass k)
    JobSystem js4(4);
    SolverConfig b;
    b.blendRate = 1.f / 30;
    SceneEDyn("blend 0.1-0.4, 1/30", b, &js4);
    SolverConfig pd;
    pd.paperDamp = true; pd.dampStarRel = 0.3f;
    SceneEDyn("paper damping alone 0.3", pd, &js4);
}

// (cost pass) Report only (board 2519/2929, the blend-default check): scene E for 90 s, the outflow over 60-90 s against
// the 3 m^3/s inflow (the check: within 2%), the defaults and the blend. CostKnobsDynamics: the cost knobs (search 3, the
// XSPH list or XSPH folded into the last Gauss-Newton walk, the AVX2 lanes) against the defaults over 20-30 s.
TEST(IpbfSceneE, BlendOutflow90s) {
    JobSystem js4(4);
    const double qd = SceneEDyn("legacy (no blend), 90 s", LegacyConfig(), &js4, 90, 60);
    const double qb = SceneEDyn("defaults (blend 0.1-0.4 1/30), 90 s", SolverConfig{}, &js4, 90, 60);
    std::printf("[ ipbf scene E dyn ] outflow 60-90 s against the 3 m^3/s inflow: legacy %+.2f%%, defaults (blend) %+.2f%% (check: within 2%%)\n",
                100.0 * (qd / 3.0 - 1.0), 100.0 * (qb / 3.0 - 1.0));
}
TEST(IpbfSceneE, CostKnobsDynamics) {
    JobSystem js4(4);
    SolverConfig f;
    f.search = 3; f.xsphMode = 2; f.laneSum = 1;
    SolverConfig l = f;
    l.xsphMode = 1;
    SceneEDyn("defaults", SolverConfig{}, &js4);
    SceneEDyn("search 3 + xsph list + lanes", l, &js4);
    SceneEDyn("search 3 + xsph fused + lanes", f, &js4);
}

// (defaults) scene E 21 s (HeadToHead's end state) on LegacyConfig: pass i's hash 436a04f9e0bd186d (the sorted runs, search 3 and the grid-walk XSPH must not
// change it), equal on 4 and 8 threads.
TEST(IpbfSceneE, HeadToHeadLegacy) {
    JobSystem js4(4), js8(8);
    uint64_t h[2];
    int r = 0;
    for (JobSystem* js : { &js4, &js8 }) {
        SceneE e(LegacyConfig());
        e.s.setJobs(js);
        for (int t = 0; t < 21 * 60; ++t) e.step(); // HeadToHead's 20 s + its 60 timed steps
        EXPECT_EQ(e.s.added() - e.s.removed(), (int64_t)e.s.count());
        h[r++] = e.s.hash();
    }
    std::printf("[ ipbf scene E ] legacy hash 4 threads %016llx, 8 %016llx\n", (unsigned long long)h[0], (unsigned long long)h[1]);
    EXPECT_EQ(h[1], h[0]);
    EXPECT_EQ(h[0], 0x436a04f9e0bd186dull) << "(pass k) pinned: pass i's hash, the sorted runs must not change it";
}
TEST(IpbfSceneE, HeadToHead) {
    JobSystem js4(4), js8(8);
    SceneE e;
    e.s.setJobs(&js4);
    for (int t = 0; t < 20 * 60; ++t) e.step();
    e.s.setJobs(nullptr);
    const int64_t rem0 = e.s.removed();
    SceneE e4 = e, e8 = e;
    const double ms1 = MsPerStep(e, nullptr, 60), ms8 = MsPerStep(e8, &js8, 60);
    StepProf p4;
    e4.s.setProf(&p4);
    const double ms4 = MsPerStep(e4, &js4, 60);
    e4.s.setProf(nullptr);
    {
        const double ps = (double)p4.particleSteps;
        std::printf("[ ipbf cost ] scene E 4 threads: %.1f ms per sim second, %.2f us per particle-step, %.1f neighbours/particle;"
                    " per step ms: guess %.3f build %.3f density %.3f newton %.3f velocity %.3f xsph %.3f compact %.3f\n",
                    p4.msTotal / p4.steps * 60, p4.msTotal * 1000 / ps, p4.neighbours / ps, p4.msGuess / p4.steps,
                    p4.msBuild / p4.steps, p4.msDensity / p4.steps, p4.msNewton / p4.steps, p4.msVelocity / p4.steps,
                    p4.msXsph / p4.steps, p4.msCompact / p4.steps);
    }
    const double qOut = (e.s.removed() - rem0) * (double)(kSpacing * kSpacing * kSpacing);
    // the pool's level: particle volume over x 5..8 below 4 m, per its 36 m^2
    int nPool = 0;
    for (const Vec3& p : e.s.positions()) nPool += p.x >= 5.f && p.z < 4.f;
    const double pool = nPool * (double)(kSpacing * kSpacing * kSpacing) / 36.0;
    // the jet 0.5..1.5 m above the pool: speed against free fall from the river's surface (10.25 m)
    double rLo = 1e9, rHi = 0, rSum = 0, vMax = 0;
    int nJet = 0;
    for (int i = 0; i < e.s.count(); ++i) {
        const Vec3 p = e.s.positions()[i], v = e.s.velocities()[i];
        vMax = std::max(vMax, (double)-v.z);
        if (p.x < 3.f || p.z < pool + 0.5 || p.z > pool + 1.5) continue;
        const double r = -v.z / std::sqrt(2 * 9.81 * (10.25 - p.z));
        rLo = std::min(rLo, r); rHi = std::max(rHi, r); rSum += r; ++nJet;
    }
    std::printf("[ ipbf scene E ] %d particles (added %lld, removed %lld); pool %.3f m; outflow %.3f of 3.000 m^3/s over "
                "the last 1 s; jet 0.5-1.5 m above the pool: %d particles, speed / free fall %.3f mean (%.3f .. %.3f), "
                "fastest %.2f m/s\n", e.s.count(), (long long)e.s.added(), (long long)e.s.removed(), pool, qOut, nJet,
                nJet ? rSum / nJet : 0.0, rLo, rHi, vMax);
    std::printf("[ ipbf scene E ] ms per 1/60 s step (unit-test build): 1 thread %.2f, 4 %.2f, 8 %.2f; per sim second "
                "%.0f / %.0f / %.0f ms; hashes %016llx %016llx %016llx\n", ms1, ms4, ms8, ms1 * 60, ms4 * 60, ms8 * 60,
                (unsigned long long)e.s.hash(), (unsigned long long)e4.s.hash(), (unsigned long long)e8.s.hash());
    EXPECT_EQ(e.s.added() - e.s.removed(), (int64_t)e.s.count()) << "mass: the particle count is exact";
    EXPECT_EQ(e4.s.hash(), e.s.hash());
    EXPECT_EQ(e8.s.hash(), e.s.hash());
    EXPECT_EQ(e.s.hash(), 0x8f9a99ef1de835c2ull) << "(pass 3b) pinned: the rest fix defaults with the fast fall; was 5f69c7c242edcd3d (pass 3), f6a6f89d13fc6ba9, before that 436a04f9e0bd186d (HeadToHeadLegacy)";
    EXPECT_GT(nJet, 0) << "a jet falls";

    // S0 on the same scene
    auto rig = swe::MakeScene('E');
    rig->s.setJobs(&js4);
    for (int t = 0; t < 20 * 40; ++t) rig->s.step(25000);
    double s0[3];
    JobSystem* pools[3] = { nullptr, &js4, &js8 };
    for (int q = 0; q < 3; ++q) {
        rig->s.setJobs(pools[q]);
        const auto t0 = std::chrono::steady_clock::now();
        for (int t = 0; t < 40; ++t) rig->s.step(25000);
        s0[q] = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count() / 40;
    }
    rig->s.setJobs(nullptr);
    std::printf("[ ipbf scene E ] S0 (2D + 3D box) ms per 25 ms tick: 1 thread %.2f, 4 %.2f, 8 %.2f; per sim second "
                "%.0f / %.0f / %.0f ms\n", s0[0], s0[1], s0[2], s0[0] * 40, s0[1] * 40, s0[2] * 40);
}

// ---- (cost pass, #4210 board 2929) the compact neighbour list, the folded XSPH and the 8-lane density sums ----

namespace {
struct SoA { std::vector<float> x, y, z; };
SoA SortedSoA(const Grid& g, int n) {
    SoA s{ std::vector<float>(n + 8, 0.f), std::vector<float>(n + 8, 0.f), std::vector<float>(n + 8, 0.f) };
    for (int k = 0; k < n; ++k) { s.x[k] = g.spos()[k].x; s.y[k] = g.spos()[k].y; s.z[k] = g.spos()[k].z; }
    return s;
}
} // namespace

// The lane walk keeps the same neighbours in the same order as the sequential run walk (the list Gauss-Newton and XSPH
// read), its sums are close to the sequential ones, and the AVX2 walk equals its scalar twin bit for bit (lists, sums,
// coefficients). The coefficients are KernelGradCoef's: d * coef == KernelGradW(d, r2) bit for bit.
TEST(IpbfLanes, ListAndSumsMatchWalk) {
    std::vector<Vec3> pos;
    uint32_t sd = 777u;
    auto rnd = [&]() { sd = sd * 1664525u + 1013904223u; return (float)((sd >> 8) & 0xFFFFFFu) / 16777215.f; };
    for (int i = 0; i < 3000; ++i) pos.push_back({ rnd() * 3.f, rnd() * 3.f, rnd() * 2.f });
    for (int i = 0; i < 64; ++i) pos.push_back(pos[i * 7]); // coincident pairs: r2 = 0 (density, no gradient)
    pos.push_back({ 1.f, 1.f, 1.f });
    pos.push_back({ 1.f + kRadius, 1.f, 1.f }); // r2 = h^2 exactly: kept, W = 0, no gradient
    Grid g;
    g.Build(pos);
    const int n = (int)pos.size();
    const Vec3* sp = g.spos();
    const SoA a3 = SortedSoA(g, n);
    const bool avx = LanesAvx2Supported();
    std::printf("[ ipbf lanes ] AVX2 %s\n", avx ? "on this CPU: the AVX2 walk against the twin" : "not available: the twin only");
    const float h2 = kRadius * kRadius;
    int64_t pairs = 0, zeroGrad = 0;
    double maxRel = 0;
    for (int t = 0; t < n; ++t) {
        const Vec3 xi = sp[t];
        int rr[18], nr = 0, tot = 0;
        g.ForEachRun(xi, [&](int k0, int k1) { rr[2 * nr] = k0; rr[2 * nr + 1] = k1; ++nr; tot += k1 - k0; });
        std::vector<uint32_t> ks(tot + 1), ka(tot + 1);
        std::vector<float> cs(tot + 1), ca(tot + 1);
        const LaneSums s = DensityLanesScalar(a3.x.data(), a3.y.data(), a3.z.data(), xi, t, rr, nr, ks.data(), cs.data());
        // the sequential run walk (the solver's search 1/2 density loop)
        std::vector<uint32_t> seq;
        float rho = 0.f;
        Vec3 gg{ 0, 0, 0 };
        g.ForEachRun(xi, [&](int k0, int k1) {
            for (int k = k0; k < k1; ++k) {
                if (k == t) continue;
                const Vec3 d = sp[k] - xi;
                const float r2 = dot(d, d);
                if (!(r2 <= h2)) continue;
                rho += kMass * KernelW(r2);
                gg = gg - KernelGradW(d, r2);
                seq.push_back((uint32_t)k);
            }
        });
        ASSERT_EQ(s.count, (int)seq.size()) << "slot " << t;
        for (int m = 0; m < s.count; ++m) {
            ASSERT_EQ(ks[m], seq[m]) << "slot " << t << " neighbour " << m << ": the list's order is the walk's";
            const Vec3 d = sp[ks[m]] - xi;
            const float r2 = dot(d, d);
            const Vec3 w = KernelGradW(d, r2);
            const bool gz = r2 <= 0.f || r2 >= h2;
            zeroGrad += gz;
            if (gz) { EXPECT_EQ(cs[m], 0.f); continue; }
            const Vec3 dc = d * cs[m];
            EXPECT_EQ(std::memcmp(&w, &dc, sizeof w), 0) << "d * coef == KernelGradW, slot " << t;
        }
        pairs += s.count;
        if (rho > 0.f) maxRel = std::max(maxRel, std::fabs((double)s.rho - rho) / rho);
        EXPECT_NEAR(s.g.x, gg.x, 1e-3f * (1.f + std::fabs(gg.x)));
        EXPECT_NEAR(s.g.y, gg.y, 1e-3f * (1.f + std::fabs(gg.y)));
        EXPECT_NEAR(s.g.z, gg.z, 1e-3f * (1.f + std::fabs(gg.z)));
        const LaneSums s0 = DensityLanesScalar(a3.x.data(), a3.y.data(), a3.z.data(), xi, t, rr, nr, nullptr, nullptr);
        EXPECT_EQ(std::memcmp(&s0, &s, sizeof s), 0) << "no outputs: the same sums and count";
        if (!avx) continue;
        const LaneSums a = DensityLanesAvx2(a3.x.data(), a3.y.data(), a3.z.data(), xi, t, rr, nr, ka.data(), ca.data());
        ASSERT_EQ(std::memcmp(&a.rho, &s.rho, sizeof(float)), 0) << "AVX2 rho bit-equal to the twin, slot " << t;
        ASSERT_EQ(std::memcmp(&a.g, &s.g, sizeof(Vec3)), 0) << "AVX2 gradient bit-equal to the twin, slot " << t;
        ASSERT_EQ(a.count, s.count);
        ASSERT_EQ(std::memcmp(ka.data(), ks.data(), s.count * sizeof(uint32_t)), 0) << "slot " << t;
        ASSERT_EQ(std::memcmp(ca.data(), cs.data(), s.count * sizeof(float)), 0) << "slot " << t;
        const LaneSums a0 = DensityLanesAvx2(a3.x.data(), a3.y.data(), a3.z.data(), xi, t, rr, nr, nullptr, nullptr);
        EXPECT_EQ(std::memcmp(&a0, &a, sizeof a), 0);
    }
    std::printf("[ ipbf lanes ] %d particles, %lld neighbour pairs (%lld with a zero gradient); lane rho against the sequential "
                "sum: max relative difference %.2e\n", n, (long long)pairs, (long long)zeroGrad, maxRel);
    EXPECT_GT(zeroGrad, 0) << "the coincident and r = h pairs are in the set";
    EXPECT_LT(maxRel, 1e-5);
}

// The fixed reduction order: for one run the twin's density equals a hand-made sum of lane k % 8 reduced as
// ((l0 + l4) + (l2 + l6)) + ((l1 + l5) + (l3 + l7)); the AVX2 walk equals it too.
TEST(IpbfLanes, FixedReductionOrder) {
    std::vector<Vec3> pos; // 19 particles 0.02 m apart along x in one row of cells: one run, all neighbours of slot 0
    for (int i = 0; i < 19; ++i) pos.push_back({ 0.01f + 0.02f * i, 0.1f, 0.1f });
    Grid g;
    g.Build(pos);
    const int n = (int)pos.size();
    const SoA a3 = SortedSoA(g, n);
    const Vec3 x0 = g.spos()[0];
    int rr[18], nr = 0;
    g.ForEachRun(x0, [&](int k0, int k1) { rr[2 * nr] = k0; rr[2 * nr + 1] = k1; ++nr; });
    ASSERT_EQ(nr, 1);
    ASSERT_EQ(rr[0], 0);
    ASSERT_EQ(rr[1], n);
    float l[8] = {};
    for (int k = 1; k < n; ++k) {
        const float dx = a3.x[k] - x0.x, dy = a3.y[k] - x0.y, dz = a3.z[k] - x0.z;
        const float r2 = dx * dx + dy * dy + dz * dz;
        const float t = kRadius * kRadius - r2;
        l[k & 7] = l[k & 7] + kMass * (kPoly6Coef * t * t * t);
    }
    const float want = ((l[0] + l[4]) + (l[2] + l[6])) + ((l[1] + l[5]) + (l[3] + l[7]));
    const LaneSums s = DensityLanesScalar(a3.x.data(), a3.y.data(), a3.z.data(), x0, 0, rr, nr, nullptr, nullptr);
    EXPECT_EQ(std::memcmp(&s.rho, &want, sizeof want), 0) << "lane k % 8, reduced (l0+l4 + l2+l6) + (l1+l5 + l3+l7)";
    EXPECT_EQ(s.count, n - 1);
    if (LanesAvx2Supported()) {
        const LaneSums a = DensityLanesAvx2(a3.x.data(), a3.y.data(), a3.z.data(), x0, 0, rr, nr, nullptr, nullptr);
        EXPECT_EQ(std::memcmp(&a, &s, sizeof s), 0);
    }
}

// The cost knobs keep the solver thread-count independent (1/4/8 threads) and the particle count exact; the lanes'
// AVX2 path and its scalar twin give the same hash; the folded XSPH (search 2 or 3) the same; one step of XSPH list or
// fused from one state moves the positions exactly as the grid-walk XSPH does (XSPH changes velocities only).
TEST(IpbfSolver, CostKnobsHashOneFourEight) {
    JobSystem js4(4), js8(8);
    struct K { const char* what; int search, xsph, lanes; };
    const K ks[] = { { "search 3 + xsph list", 3, 1, 0 }, { "search 3 + xsph fused", 3, 2, 0 }, { "search 2 + xsph fused", 2, 2, 0 },
                     { "search 1 + lanes AVX2", 1, 0, 1 }, { "search 3 + lanes AVX2", 3, 0, 1 }, { "search 3 + lanes twin", 3, 0, 2 },
                     { "search 3 + fused + lanes AVX2", 3, 2, 1 }, { "search 3 + fused + lanes twin", 3, 2, 2 } };
    uint64_t hk[8];
    for (int q = 0; q < 8; ++q) {
        uint64_t h[3];
        int r = 0;
        for (JobSystem* js : { (JobSystem*)nullptr, &js4, &js8 }) {
            SolverConfig c = LegacyConfig(); // (defaults) these hashes are the cost-pass knobs on the pass i base: no blend
            c.search = ks[q].search; c.xsphMode = ks[q].xsph; c.laneSum = ks[q].lanes;
            Solver s(Tank(4, 2, 3), c);
            s.setJobs(js);
            Fill(s, 0, 1.5f, 0, 2, 0, 2);
            for (int t = 0; t < 120; ++t) s.step();
            EXPECT_EQ(s.count(), 384);
            EXPECT_EQ(s.added() - s.removed(), (int64_t)s.count());
            h[r++] = s.hash();
        }
        std::printf("[ ipbf ] %-30s: dam break hash %016llx %016llx %016llx\n", ks[q].what, (unsigned long long)h[0],
                    (unsigned long long)h[1], (unsigned long long)h[2]);
        EXPECT_EQ(h[1], h[0]) << ks[q].what;
        EXPECT_EQ(h[2], h[0]) << ks[q].what;
        hk[q] = h[0];
    }
    EXPECT_EQ(hk[2], hk[1]) << "search 2 and 3 with the folded XSPH: the same arithmetic";
    EXPECT_EQ(hk[3], hk[4]) << "lanes: search 1 and 3 the same density";
    EXPECT_EQ(hk[5], hk[4]) << "lanes: AVX2 == the scalar twin";
    EXPECT_EQ(hk[7], hk[6]) << "lanes + fused: AVX2 == the scalar twin";
    EXPECT_NE(hk[1], kDamBreakBaseHash) << "the folded XSPH has its own hash";
    EXPECT_NE(hk[4], kDamBreakBaseHash) << "the lanes have their own hash";
    for (int xm = 1; xm <= 2; ++xm) {
        Solver a(Tank(4, 2, 3), LegacyConfig());
        a.setSearch(3, 0.f, false);
        Fill(a, 0, 1.5f, 0, 2, 0, 2);
        for (int t = 0; t < 30; ++t) a.step();
        Solver b = a;
        b.setCostKnobs(xm, 0);
        a.step();
        b.step();
        ASSERT_EQ(a.count(), b.count());
        EXPECT_EQ(std::memcmp(a.positions().data(), b.positions().data(), a.positions().size() * sizeof(Vec3)), 0) << "xsph " << xm;
        double dv = 0, v2 = 0;
        for (int i = 0; i < a.count(); ++i) {
            const Vec3 e = a.velocities()[i] - b.velocities()[i];
            dv += dot(e, e);
            v2 += dot(a.velocities()[i], a.velocities()[i]);
        }
        std::printf("[ ipbf ] xsph mode %d against the grid walk after one step: rms velocity difference %.2e m/s (rms speed %.2e)\n",
                    xm, std::sqrt(dv / a.count()), std::sqrt(v2 / a.count()));
    }
}

// The original resting gates (RestingBoxAtRest / RestingBoxAtRestBlend) with the cost knobs on: the pass h preset and
// the blend, each with search 3 and the AVX2 lanes, XSPH folded into the last Gauss-Newton walk (xsphMode 2) or over the
// list (xsphMode 1). Server -O3 (c83bb675), fused: 2x2x1 preset 4.2 cm/s at 5 s, 4x4x3 blend 3.9 (5.0 over 4-5 s, 5 of
// 60 steps over 5 cm/s): it passes with less margin than the grid-walk XSPH (1.2 / 2.4 cm/s): the fused XSPH's relative
// velocities lack the last correction, so it damps less.
TEST(IpbfSolver, RestingBoxAtRestCostKnobs) {
    SolverConfig pre = RestingPreset(), bl;
    bl.blendRate = 1.f / 30;
    for (SolverConfig* c : { &pre, &bl }) { c->search = 3; c->xsphMode = 2; c->laneSum = 1; }
    SolverConfig preL = pre, blL = bl;
    preL.xsphMode = blL.xsphMode = 1;
    const char* names[4] = { "preset, fused", "blend, fused", "preset, list", "blend, list" };
    const SolverConfig* cs[4] = { &pre, &bl, &preL, &blL };
    for (int q = 0; q < 4; ++q)
        for (const auto& d : { std::array<int, 3>{ 2, 2, 1 }, std::array<int, 3>{ 4, 4, 3 } }) {
            const RestRead r = RestBox(*cs[q], d[0], d[1], d[2]);
            char w[80];
            std::snprintf(w, sizeof w, "resting box %dx%dx%d (%s, cost knobs)", d[0], d[1], d[2], names[q]);
            PrintRest(w, r);
            EXPECT_EQ(r.n, r.n0);
            EXPECT_LT(r.vMax, 0.05f) << w;
            EXPECT_LT(r.comp, 0.20f) << w;
            EXPECT_LT(std::fabs(r.creep), 0.005f) << w;
        }
}

// The cost pass's bench: the 32k blob 1 s after its drop, 4 threads, per variant the best of 5 interleaved rounds of 10
// steps from one copied state; ms per 1/60 s step and per 25 ms tick (1.5 steps), the phases of the best round. Report
// only (time it in a -O3 build). Search 1/2/3 end on one hash; the AVX2 and twin lanes on one hash.
TEST(IpbfBench, Cost32k) {
    JobSystem js4(4);
    struct V { const char* what; int search, xsph, lanes; };
    const V vs[] = { { "base: sorted runs (search 1)", 1, 0, 0 }, { "runs + slots (search 2)", 2, 0, 0 },
                     { "slots + coef (search 3)", 3, 0, 0 }, { "s3 + xsph list (1)", 3, 1, 0 },
                     { "s3 + xsph fused (2)", 3, 2, 0 }, { "s3 + lanes AVX2", 3, 0, 1 },
                     { "s3 + fused + lanes AVX2", 3, 2, 1 }, { "s3 + fused + lanes twin", 3, 2, 2 },
                     { "s3 + xsph list + lanes AVX2 (defaults)", 3, 1, 1 } };
    constexpr int nv = 9, steps = 10, rounds = 5;
    Solver warm = MakeBlob32k();
    warm.setJobs(&js4);
    for (int t = 0; t < 60; ++t) warm.step();
    warm.setJobs(nullptr);
    double best[nv], mb[nv];
    StepProf bp[nv];
    uint64_t hs[nv];
    for (int v = 0; v < nv; ++v) best[v] = 1e30;
    for (int round = 0; round < rounds; ++round)
        for (int v = 0; v < nv; ++v) {
            Solver s = warm;
            s.setSearch(vs[v].search, 0.f, false);
            s.setCostKnobs(vs[v].xsph, vs[v].lanes);
            s.setJobs(&js4);
            StepProf p;
            s.setProf(&p);
            for (int t = 0; t < steps; ++t) s.step();
            s.setProf(nullptr);
            s.setJobs(nullptr);
            if (p.msTotal / p.steps < best[v]) { best[v] = p.msTotal / p.steps; bp[v] = p; }
            hs[v] = s.hash();
            mb[v] = s.workingSetBytes() / 1048576.0;
            EXPECT_EQ(s.added() - s.removed(), (int64_t)s.count());
        }
    std::printf("[ ipbf cost32k ] %d particles, 4 threads, AVX2 %s\n", warm.count(), LanesAvx2Supported() ? "yes" : "no");
    for (int v = 0; v < nv; ++v) {
        const StepProf& p = bp[v];
        const double k = 1.0 / p.steps;
        std::printf("[ ipbf cost32k ] %-30s best %6.2f ms/step = %6.2f ms/tick; per step: guess %.2f build %.2f density %.2f "
                    "newton %.2f velocity %.2f xsph %.2f compact %.2f; %.1f MB; hash %016llx\n", vs[v].what, best[v], 1.5 * best[v],
                    p.msGuess * k, p.msBuild * k, p.msDensity * k, p.msNewton * k, p.msVelocity * k, p.msXsph * k,
                    p.msCompact * k, mb[v], (unsigned long long)hs[v]);
    }
    EXPECT_EQ(hs[1], hs[0]);
    EXPECT_EQ(hs[2], hs[0]) << "search 2/3 are bit-identical to search 1";
    EXPECT_EQ(hs[7], hs[6]) << "lanes: AVX2 == twin";
}
// (pass 3, #4210) The resting-gate MATRIX on the DEFAULT config: pools of several footprints and depths seeded at rest on
// the lattice, 8 s on 4 threads (the solver is thread-count independent). The original resting thresholds over the last
// second: no particle over 5 cm/s on any step, mean height within 20% of the seeded one (compression). Pass 2 (#4586)
// found the defaults (trio blend 1/30) boil every 2 m pool and several deep ones; the old gates tried 2x2x1 and 4x4x3 only.
namespace {
struct PoolRead { float vWin, rms, comp; int n0, n; };
PoolRead RestPool(SolverConfig c, int nx, int ny, int depth, JobSystem* js, float rmsAt[4] = nullptr) {
    Solver s(Tank(nx, ny, depth + 1), c);
    s.setJobs(js);
    Fill(s, 0, (float)nx, 0, (float)ny, 0, (float)depth);
    const int n0 = s.count();
    const float z0 = MeanZ(s);
    float vWin = 0;
    for (int t = 1; t <= 480; ++t) {
        s.step();
        if (t > 420) vWin = std::max(vWin, MaxSpeed(s));
        if (rmsAt && t % 120 == 0) {
            double v2 = 0;
            for (const Vec3& v : s.velocities()) v2 += dot(v, v);
            rmsAt[t / 120 - 1] = (float)std::sqrt(v2 / std::max(1, s.count()));
        }
    }
    double v2 = 0;
    for (const Vec3& v : s.velocities()) v2 += dot(v, v);
    return { vWin, (float)std::sqrt(v2 / std::max(1, s.count())), 1.f - MeanZ(s) / z0, n0, s.count() };
}
void RestMatrix(const std::vector<std::array<int, 3>>& pools) {
    JobSystem js4(4);
    for (const auto& d : pools) {
        const PoolRead r = RestPool(SolverConfig{}, d[0], d[1], d[2], &js4);
        char w[64];
        std::snprintf(w, sizeof w, "pool %dx%dx%d (defaults)", d[0], d[1], d[2]);
        std::printf("[ ipbf rest matrix ] %-26s %5d particles: 7-8 s max speed %.4f m/s, rms at 8 s %.4f, compression %.1f%%\n", w,
                    r.n0, r.vWin, r.rms, 100.0 * r.comp);
        EXPECT_EQ(r.n, r.n0) << w;
        EXPECT_LT(r.vWin, 0.05f) << w << ": at rest, no particle over 5 cm/s in the last second";
        EXPECT_LT(r.comp, 0.20f) << w << ": it holds its volume";
    }
}
} // namespace
// (pass 3) The rest fix's cost: the 32k blob 1 s after its drop, 4 threads, the pre-fix defaults (PreRestFixConfig) against
// the defaults, each warmed with its own config, then the best of 5 interleaved rounds of 10 steps. Report only.
TEST(IpbfBench, RestFix32k) {
    JobSystem js4(4);
    Solver warm[2] = { MakeBlob32k(PreRestFixConfig()), MakeBlob32k() };
    for (Solver& w : warm) {
        w.setJobs(&js4);
        for (int t = 0; t < 60; ++t) w.step();
        w.setJobs(nullptr);
    }
    double best[2] = { 1e30, 1e30 };
    for (int round = 0; round < 5; ++round)
        for (int v = 0; v < 2; ++v) {
            Solver s = warm[v];
            s.setJobs(&js4);
            StepProf p;
            s.setProf(&p);
            for (int t = 0; t < 10; ++t) s.step();
            s.setProf(nullptr);
            s.setJobs(nullptr);
            best[v] = std::min(best[v], p.msTotal / p.steps);
        }
    std::printf("[ ipbf restfix32k ] %d particles, 4 threads: pre-fix defaults %.2f ms/step, defaults %.2f ms/step (%+.1f%%)\n",
                warm[1].count(), best[0], best[1], 100.0 * (best[1] / best[0] - 1.0));
}
// (pass 3) Report only: the rest fix's parts, one off at a time, on the gate matrix (rms at 2/4/6/8 s, the last second's
// max). The full sweep (9 rounds, 12 pools, scene E's dynamics per candidate) is in the PR (#4210).
TEST(IpbfRestMatrix, BoilStudy) {
    JobSystem js4(4);
    struct K { const char* what; void (*set)(SolverConfig&); };
    const K ks[] = {
        { "pre-fix defaults", [](SolverConfig& c) { c = PreRestFixConfig(); } },
        { "defaults", [](SolverConfig&) {} },
        { "no own eps weight", [](SolverConfig& c) { c.epsRateUp = 0.f; } },
        { "no calmInit", [](SolverConfig& c) { c.calmInit = false; } },
        { "blend down 1/30", [](SolverConfig& c) { c.blendRateDown = 0.f; } },
        { "settle targets 1.0 / 0.3", [](SolverConfig& c) { c.settleXsph = 1.0f; c.settleDampStar = 0.3f; } },
        { "no fast fall", [](SolverConfig& c) { c.blendFastV = 0.f; } },
    };
    const int pools[7][3] = { { 4, 4, 2 }, { 4, 4, 5 }, { 8, 8, 2 }, { 8, 8, 3 }, { 10, 10, 5 }, { 13, 13, 3 }, { 8, 8, 8 } };
    for (const K& k : ks)
        for (const auto& d : pools) {
            SolverConfig c;
            k.set(c);
            float rr[4] = {};
            const PoolRead r = RestPool(c, d[0], d[1], d[2], &js4, rr);
            std::printf("[ ipbf boil ] %-26s %2dx%2dx%d rms 2/4/6/8 s %.4f %.4f %.4f %.4f, max 7-8 s %.4f, comp %.1f%%%s\n", k.what,
                        d[0], d[1], d[2], rr[0], rr[1], rr[2], rr[3], r.vWin, 100.0 * r.comp,
                        r.vWin < 0.05f && r.comp < 0.2f ? " REST" : "");
        }
}
// (pass 3b) STUDY, report only: where the rest fix's cost goes. The 32k blob, each config warmed 1 s with its own config
// or with the other's (the code's cost on the same state), the phases, neighbours per particle and the blend weights.
TEST(IpbfStudy, RestFixCost) {
    JobSystem js4(4);
    struct K { const char* what; void (*set)(SolverConfig&); };
    const K ks[] = {
        { "pre-fix", [](SolverConfig& c) { c = PreRestFixConfig(); } },
        { "defaults", [](SolverConfig&) {} },
        { "no own eps weight", [](SolverConfig& c) { c.epsRateUp = 0.f; } },
        { "no calmInit", [](SolverConfig& c) { c.calmInit = false; } },
        { "blend down 1/30", [](SolverConfig& c) { c.blendRateDown = 0.f; } },
        { "blend down 1/120", [](SolverConfig& c) { c.blendRateDown = 1.f / 120; } },
        { "settle 1.0 / 0.3", [](SolverConfig& c) { c.settleXsph = 1.0f; c.settleDampStar = 0.3f; } },
    };
    constexpr int nk = 7;
    SolverConfig cs[nk];
    for (int k = 0; k < nk; ++k) ks[k].set(cs[k]);
    std::vector<Solver> warm;
    for (int k = 0; k < nk; ++k) {
        warm.push_back(MakeBlob32k(cs[k]));
        warm.back().setJobs(&js4);
        for (int t = 0; t < 60; ++t) warm.back().step();
        warm.back().setJobs(nullptr);
    }
    // runs: (warm state, step config)
    const int runs[][2] = { { 0, 0 }, { 1, 1 }, { 0, 1 }, { 1, 0 }, { 2, 2 }, { 3, 3 }, { 4, 4 }, { 5, 5 }, { 6, 6 } };
    constexpr int nr = 9;
    double best[nr];
    StepProf bp[nr];
    for (int r = 0; r < nr; ++r) best[r] = 1e30;
    for (int round = 0; round < 5; ++round)
        for (int r = 0; r < nr; ++r) {
            Solver s = warm[runs[r][0]];
            s.setConfig(cs[runs[r][1]]);
            s.setJobs(&js4);
            StepProf p;
            s.setProf(&p);
            for (int t = 0; t < 10; ++t) s.step();
            s.setProf(nullptr);
            s.setJobs(nullptr);
            if (p.msTotal / p.steps < best[r]) { best[r] = p.msTotal / p.steps; bp[r] = p; }
        }
    for (int r = 0; r < nr; ++r) {
        const StepProf& p = bp[r];
        const double k = 1.0 / p.steps;
        const std::vector<float>& w = warm[runs[r][0]].calmWeights();
        int pos = 0, big = 0;
        for (float x : w) { pos += x > 0.f; big += x > 0.02f; }
        std::printf("[ ipbf rfcost ] warm %-18s step %-18s %6.2f ms/step: guess %.2f build %.2f density %.2f newton %.2f velocity %.2f "
                    "xsph %.2f compact %.2f; nbrs/p %.1f; w>0 %.1f%% w>0.02 %.1f%%\n",
                    ks[runs[r][0]].what, ks[runs[r][1]].what, best[r], p.msGuess * k, p.msBuild * k, p.msDensity * k, p.msNewton * k,
                    p.msVelocity * k, p.msXsph * k, p.msCompact * k, (double)p.neighbours / std::max<int64_t>(1, p.particleSteps),
                    100.0 * pos / std::max<size_t>(1, w.size()), 100.0 * big / std::max<size_t>(1, w.size()));
    }
}
// (pass 3b) STUDY, report only: the fused XSPH (xsphMode 2) resting boxes' creep against the settle targets.
TEST(IpbfStudy, FusedCreep) {
    const float tg[][2] = { { 1.3f, 0.6f }, { 1.0f, 0.3f }, { 1.0f, 0.6f }, { 1.3f, 0.3f }, { 1.15f, 0.6f }, { 1.15f, 0.45f }, { 1.3f, 0.45f } };
    for (const auto& t : tg)
        for (int q = 0; q < 2; ++q)
            for (const auto& d : { std::array<int, 3>{ 2, 2, 1 }, std::array<int, 3>{ 4, 4, 3 } }) {
                SolverConfig c = q == 0 ? RestingPreset() : SolverConfig{};
                c.search = 3; c.xsphMode = 2; c.laneSum = 1;
                c.fusedSettleXsph = t[0]; c.fusedSettleDampStar = t[1];
                const RestRead r = RestBox(c, d[0], d[1], d[2]);
                char w[96];
                std::snprintf(w, sizeof w, "fused %s %dx%dx%d settle %.2f/%.2f", q ? "blend" : "preset", d[0], d[1], d[2], t[0], t[1]);
                PrintRest(w, r);
            }
}
// (pass 3b) STUDY, report only: a fast fall of the calm weights above a speed (blendFastV), against the rest fix's cost
// (the dropped 32k blob) and on the gate pools plus extra ones (not tuned to the gate pools only).
namespace {
struct FastV { const char* what; float v, rate; bool eps; };
// round 1 (e94c13a1+1): off 12/13 (10x10x4 6.1 cm/s), +13.2%; 1.0 1/30 11/13 (8x8x8 boils), +0.2%; 1.5 1/30 9/13, +4.6%;
// 2.0 1/30 10/13, +6.0%; 1.5 1/10 9/13; 1.0 1/10 8/13; 1.5 1/30 blend only 8/13, +10.3%; 2.0 1/10 11/13 (10x10x4 5.9,
// 11x11x5 7.1 cm/s), +3.1%. Round 2 (72ee205d, below; cost against pre-fix): off 12/13, +17.5%; 2.5 1/10 10/13; 3.0 1/10
// 11/13; 2.5 1/5 10/13; 3.0 1/5 10/13; 2.0 1/5 11/13; 3.5 1/5 12/13 (only 10x10x4 at 6.1 cm/s, as with it off; 11 pools
// bit-identical to off), -1.2%; 2.5 1/20 12/13, -4.8%. Chosen: 3.5 1/5 (the fewest pools touched). Bench noise ~+-5%.
const FastV kFast[] = { { "fast off (defaults)", 0.f, 0.f, true }, { "fast 2.5 1/10", 2.5f, 1.f / 10, true },
                        { "fast 3.0 1/10", 3.0f, 1.f / 10, true }, { "fast 2.5 1/5", 2.5f, 1.f / 5, true },
                        { "fast 3.0 1/5", 3.0f, 1.f / 5, true }, { "fast 2.0 1/5", 2.0f, 1.f / 5, true },
                        { "fast 3.5 1/5", 3.5f, 1.f / 5, true }, { "fast 2.5 1/20", 2.5f, 1.f / 20, true } };
SolverConfig FastCfg(const FastV& f) {
    SolverConfig c;
    c.blendFastV = f.v; c.blendFastRate = f.rate > 0.f ? f.rate : c.blendFastRate; c.blendFastEps = f.eps;
    return c;
}
void FastPools(int a, int b) {
    JobSystem js4(4);
    const int pools[][3] = { { 4, 4, 2 }, { 4, 4, 5 }, { 8, 8, 2 }, { 8, 8, 3 }, { 10, 10, 5 }, { 13, 13, 3 }, { 8, 8, 8 },
                             { 10, 10, 4 }, { 11, 11, 5 }, { 12, 12, 2 }, { 6, 6, 4 }, { 16, 16, 2 }, { 5, 5, 7 } };
    for (int v = a; v < b; ++v) {
        int pass = 0, np = 0;
        float worst = 0;
        for (const auto& d : pools) {
            float rr[4] = {};
            const PoolRead r = RestPool(FastCfg(kFast[v]), d[0], d[1], d[2], &js4, rr);
            const bool ok = r.vWin < 0.05f && r.comp < 0.2f && r.n == r.n0;
            pass += ok; ++np; worst = std::max(worst, r.vWin);
            std::printf("[ ipbf fast ] %-26s %2dx%2dx%d rms 2/4/6/8 s %.4f %.4f %.4f %.4f, max 7-8 s %.4f, comp %.1f%%%s\n",
                        kFast[v].what, d[0], d[1], d[2], rr[0], rr[1], rr[2], rr[3], r.vWin, 100.0 * r.comp, ok ? " REST" : " FAIL");
        }
        std::printf("[ ipbf fast ] %-26s %d/%d pools rest, worst max %.4f\n", kFast[v].what, pass, np, worst);
    }
}
} // namespace
TEST(IpbfStudy, FastFallPoolsA) { FastPools(1, 5); }
TEST(IpbfStudy, FastFallPoolsB) { FastPools(5, 8); }
TEST(IpbfStudy, FastFallCost) {
    JobSystem js4(4);
    constexpr int nv = 9;
    std::vector<Solver> warm;
    for (int v = 0; v < nv; ++v) {
        warm.push_back(MakeBlob32k(v == 0 ? PreRestFixConfig() : FastCfg(kFast[v - 1])));
        warm.back().setJobs(&js4);
        for (int t = 0; t < 60; ++t) warm.back().step();
        warm.back().setJobs(nullptr);
    }
    double best[nv];
    StepProf bp[nv];
    for (int v = 0; v < nv; ++v) best[v] = 1e30;
    for (int round = 0; round < 5; ++round)
        for (int v = 0; v < nv; ++v) {
            Solver s = warm[v];
            s.setJobs(&js4);
            StepProf p;
            s.setProf(&p);
            for (int t = 0; t < 10; ++t) s.step();
            s.setProf(nullptr);
            s.setJobs(nullptr);
            if (p.msTotal / p.steps < best[v]) { best[v] = p.msTotal / p.steps; bp[v] = p; }
        }
    for (int v = 0; v < nv; ++v) {
        const StepProf& p = bp[v];
        const std::vector<float>& w = warm[v].calmWeights();
        int big = 0;
        for (float x : w) big += x > 0.02f;
        std::printf("[ ipbf fastcost ] %-26s %6.2f ms/step (%+.1f%%), newton %.2f, nbrs/p %.1f, w>0.02 %.1f%%\n",
                    v == 0 ? "pre-fix" : kFast[v - 1].what, best[v], 100.0 * (best[v] / best[0] - 1.0), p.msNewton / p.steps,
                    (double)p.neighbours / std::max<int64_t>(1, p.particleSteps), 100.0 * big / std::max<size_t>(1, w.size()));
    }
}
TEST(IpbfRestMatrix, Small) { RestMatrix({ { 4, 4, 2 }, { 4, 4, 5 }, { 8, 8, 2 }, { 8, 8, 3 } }); }
TEST(IpbfRestMatrix, Large) { RestMatrix({ { 10, 10, 5 }, { 13, 13, 3 }, { 8, 8, 8 } }); }
// (2.8c, #4210) PROBE, report only, throwaway branch (never a PR): what the particles of three scenes are doing, for the
// 2.8c design (S0 cells for big bodies and falls, particles only for the splash). Per step, per 1 m column: the bins of
// 0.25 m are counted; the column's "attached" run is the occupied bins from the column's ground (the first open cell,
// or the floor) upward without a gap. A particle in the run is ATTACHED (a 2D column or supported voxel cells can hold
// it); above a gap it is DETACHED: falling (vz < -1 m/s and |v_h| < 1.5 m/s: a jet or a falling blob, which S0's falling
// voxel cells model) or SPLASH (the rest: rising, or thrown sideways). Speed counts: |v| over 3 cm/s (sleep's line),
// 0.25, 1, 2, 3, 5 m/s. Per second: the mean and the max over its 60 steps. Without adds and removals (drop, dam break)
// also the per-step transitions attached -> detached (spawns, and those faster than 3 m/s) and detached -> attached.
namespace {
struct Census { int att = 0, attFast = 0, fall = 0, spl = 0, splUp = 0, sp[6] = {}; int river = 0, pool = 0; };
const float kSpd[6] = { 0.03f, 0.25f, 1.f, 2.f, 3.f, 5.f };
Census TakeCensus(const Solver& s, std::vector<uint8_t>* state, int* spawn, int* spawnFast, int* absorb) {
    const Domain& d = s.domain();
    const int nb = d.nz * 4, ncol = d.nx * d.ny;
    std::vector<uint16_t> occ((size_t)ncol * nb, 0);
    std::vector<int> top(ncol, -1), gb(ncol, 0);
    for (int j = 0; j < d.ny; ++j)
        for (int i = 0; i < d.nx; ++i) {
            int k = 0;
            while (k < d.nz && d.isSolid(i, j, k)) ++k;
            gb[j * d.nx + i] = k * 4;
        }
    const int n = s.count();
    std::vector<int> col(n), bin(n);
    for (int q = 0; q < n; ++q) {
        const Vec3 p = s.positions()[q];
        const int i = std::clamp((int)std::floor(p.x), 0, d.nx - 1), j = std::clamp((int)std::floor(p.y), 0, d.ny - 1);
        col[q] = j * d.nx + i;
        bin[q] = std::clamp((int)std::floor(p.z / kSpacing), 0, nb - 1);
        ++occ[(size_t)col[q] * nb + bin[q]];
    }
    for (int c = 0; c < ncol; ++c) {
        int b = gb[c];
        while (b < nb && occ[(size_t)c * nb + b]) ++b;
        top[c] = b - 1; // the last bin of the attached run (gb - 1: none)
    }
    Census r;
    if (spawn) *spawn = *spawnFast = *absorb = 0;
    if (state && (int)state->size() != n) state->assign(n, 255);
    for (int q = 0; q < n; ++q) {
        const Vec3 v = s.velocities()[q], p = s.positions()[q];
        const float sp = std::sqrt(dot(v, v)), vh = std::sqrt(v.x * v.x + v.y * v.y);
        for (int k = 0; k < 6; ++k) r.sp[k] += sp > kSpd[k];
        const bool att = bin[q] <= top[col[q]] && bin[q] >= gb[col[q]];
        if (att) { ++r.att; r.attFast += sp > 1.f; if (p.x < 3.f) ++r.river; else ++r.pool; }
        else if (v.z < -1.f && vh < 1.5f) ++r.fall;
        else { ++r.spl; r.splUp += v.z > 0.f; }
        if (state) {
            const uint8_t st = att ? 0 : 1, was = (*state)[q];
            if (spawn && was != 255) {
                if (was == 0 && st == 1) { ++*spawn; *spawnFast += sp > 3.f; }
                if (was == 1 && st == 0) ++*absorb;
            }
            (*state)[q] = st;
        }
    }
    return r;
}
struct CensusAcc {
    double sum[12] = {}; int mx[12] = {}; int steps = 0; double spawn = 0, spawnFast = 0, absorb = 0;
    void add(const Census& c, int sw = 0, int swf = 0, int ab = 0) {
        const int v[12] = { c.att, c.attFast, c.fall, c.spl, c.splUp, c.sp[0], c.sp[1], c.sp[2], c.sp[3], c.sp[4], c.sp[5], c.fall + c.spl };
        for (int k = 0; k < 12; ++k) { sum[k] += v[k]; mx[k] = std::max(mx[k], v[k]); }
        ++steps; spawn += sw; spawnFast += swf; absorb += ab;
    }
    void print(const char* what, int t, int n) const {
        const double k = 1.0 / std::max(1, steps);
        std::printf("[ ipbf 28c ] %-5s t %2d s n %5d | att %5.0f (fast>1 %5.0f) | detached fall %5.0f (max %5d) splash %5.0f "
                    "(max %5d, rising %4.0f) | |v|> 0.03 %5.0f (max %5d) 0.25 %5.0f 1 %5.0f 2 %5.0f (max %5d) 3 %5.0f (max %5d) "
                    "5 %5.0f (max %5d) | spawn/s %5.0f (>3 m/s %5.0f) absorb/s %5.0f\n", what, t, n, sum[0] * k, sum[1] * k,
                    sum[2] * k, mx[2], sum[3] * k, mx[3], sum[4] * k, sum[5] * k, mx[5], sum[6] * k, sum[7] * k, sum[8] * k, mx[8],
                    sum[9] * k, mx[9], sum[10] * k, mx[10], spawn, spawnFast, absorb);
    }
};
} // namespace
TEST(IpbfStudy, SplashCensus28c) {
    JobSystem js4(4);
    { // scene E (the waterfall into a pool), the steady state 20-25 s, with its zones
        SceneE e;
        e.s.setJobs(&js4);
        for (int t = 0; t < 15 * 60; ++t) e.step();
        for (int sec = 16; sec <= 25; ++sec) {
            CensusAcc a;
            double riv = 0, pool = 0;
            for (int st = 0; st < 60; ++st) {
                e.step();
                const Census c = TakeCensus(e.s, nullptr, nullptr, nullptr, nullptr);
                a.add(c);
                riv += c.river; pool += c.pool;
            }
            a.print("E", sec, e.s.count());
            std::printf("[ ipbf 28c ] E     t %2d s: attached river (x < 3) %.0f, pool (x >= 3) %.0f\n", sec, riv / 60, pool / 60);
        }
    }
    { // the 32k drop (MakeBlob32k: a 10 x 10 x 5 m block 1 m over the floor), 0-12 s
        Solver s = MakeBlob32k();
        s.setJobs(&js4);
        std::vector<uint8_t> state;
        TakeCensus(s, &state, nullptr, nullptr, nullptr);
        for (int sec = 1; sec <= 12; ++sec) {
            CensusAcc a;
            for (int st = 0; st < 60; ++st) {
                s.step();
                int sw = 0, swf = 0, ab = 0;
                const Census c = TakeCensus(s, &state, &sw, &swf, &ab);
                a.add(c, sw, swf, ab);
            }
            a.print("drop", sec, s.count());
        }
    }
    { // a dam break at scale: 8 x 8 x 4 m (256 m^3, 16,384 particles) at the west end of a 24 x 8 x 6 m tank, 0-10 s
        Solver s(Tank(24, 8, 6));
        Fill(s, 0, 8, 0, 8, 0, 4);
        s.setJobs(&js4);
        std::vector<uint8_t> state;
        TakeCensus(s, &state, nullptr, nullptr, nullptr);
        for (int sec = 1; sec <= 10; ++sec) {
            CensusAcc a;
            for (int st = 0; st < 60; ++st) {
                s.step();
                int sw = 0, swf = 0, ab = 0;
                const Census c = TakeCensus(s, &state, &sw, &swf, &ab);
                a.add(c, sw, swf, ab);
            }
            a.print("dam", sec, s.count());
        }
    }
}
// (2.8c) PROBE, report only: the same 32k drop (a 10 x 10 x 5 m block 1 m over the floor of a 20 x 20 x 10 m tank) as S0
// voxel cells (1 m, swe3d.h), 25 ms ticks, 4 threads: cost per tick (-O1, relative), substeps, airborne cells, the
// fastest cell, the wet footprint (columns holding over 1 cm), the mass error. Against the particle census above.
TEST(IpbfStudy, SweCellsDrop28c) {
    JobSystem js4(4);
    swe::Config3 c;
    c.nx = 20; c.ny = 20; c.nz = 10; c.cellMm = 1000;
    swe::Cells cl(c);
    cl.setJobs(&js4);
    for (int k = 1; k <= 5; ++k)
        for (int j = 5; j < 15; ++j)
            for (int i = 5; i < 15; ++i) cl.setFillUm(i, j, k, cl.capUm());
    const int64_t tot = cl.totalUm();
    for (int sec = 1; sec <= 12; ++sec) {
        double ms = 0, msMax = 0;
        int64_t sub0 = cl.substeps();
        int airMax = 0, wetCells = 0, foot = 0;
        double vMax = 0;
        for (int t = 0; t < 40; ++t) {
            const auto t0 = std::chrono::steady_clock::now();
            cl.step(25000);
            const double m = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
            ms += m; msMax = std::max(msMax, m);
            int air = 0;
            for (int k = 0; k < 10; ++k)
                for (int j = 0; j < 20; ++j)
                    for (int i = 0; i < 20; ++i)
                        if (cl.fillUm(i, j, k) > 0 && !cl.supported(i, j, k)) ++air;
            airMax = std::max(airMax, air);
        }
        wetCells = 0; foot = 0;
        for (int j = 0; j < 20; ++j)
            for (int i = 0; i < 20; ++i) {
                int64_t col = 0;
                for (int k = 0; k < 10; ++k) {
                    col += cl.fillUm(i, j, k);
                    wetCells += cl.fillUm(i, j, k) > 0;
                    double v2 = 0;
                    for (int a = 0; a < 3; ++a) { const double v = cl.velE9(i, j, k, a) * 1e-9; v2 += v * v; }
                    vMax = std::max(vMax, std::sqrt(v2));
                }
                foot += col > 10000;
            }
        std::printf("[ swe 28c ] cells drop t %2d s: %.3f ms/tick (max %.3f), %.2f substeps/tick, airborne cells max %d, wet cells %d, "
                    "footprint %d columns, fastest %.2f m/s, mass error %lld um (total %lld)\n", sec, ms / 40, msMax,
                    (cl.substeps() - sub0) / 40.0, airMax, wetCells, foot, vMax, (long long)(cl.totalUm() - tot),
                    (long long)cl.massErrorUm());
    }
}
// (2.8c) PROBE, report only: the impact front, IPBF (0.25 m particles) against S0 voxel cells (1 m), every 0.25 s.
// Drop (the 32k blob): footprint = 1 m columns holding water (a particle, or a cell column over 1 cm), front = the
// largest distance from the tank's centre to a wet column's centre. Dam break (8 x 8 x 4 m at the west end of a
// 24 x 8 x 6 m tank): front = the east edge of the wettest-reaching column (x + 1 of the last wet column), and the
// water height at the far wall (x 23..24: particles x 1/64 m^3 per m^2 / 8 m, or the cells' column water).
TEST(IpbfStudy, FrontCompare28c) {
    JobSystem js4(4);
    auto colsOfParticles = [](const Solver& s, int nx, int ny, std::vector<int>* cnt) {
        cnt->assign(nx * ny, 0);
        for (const Vec3& p : s.positions()) {
            const int i = std::clamp((int)std::floor(p.x), 0, nx - 1), j = std::clamp((int)std::floor(p.y), 0, ny - 1);
            ++(*cnt)[j * nx + i];
        }
    };
    auto colsOfCells = [](const swe::Cells& c, std::vector<int>* cnt) {
        cnt->assign(c.nx() * c.ny(), 0);
        for (int j = 0; j < c.ny(); ++j)
            for (int i = 0; i < c.nx(); ++i) {
                int64_t w = 0;
                for (int k = 0; k < c.nz(); ++k) w += c.fillUm(i, j, k);
                (*cnt)[j * c.nx() + i] = (int)std::min<int64_t>(w / 15625, 1 << 30); // in particle units
            }
    };
    auto dropRead = [](const std::vector<int>& cnt, int* foot, double* front) {
        *foot = 0; *front = 0;
        for (int j = 0; j < 20; ++j)
            for (int i = 0; i < 20; ++i)
                if (cnt[j * 20 + i] > 0) { ++*foot; *front = std::max(*front, std::hypot(i + 0.5 - 10.0, j + 0.5 - 10.0)); }
    };
    auto damRead = [](const std::vector<int>& cnt, double* front, double* wall) {
        int last = -1; int64_t w = 0;
        for (int i = 0; i < 24; ++i) for (int j = 0; j < 8; ++j) if (cnt[j * 24 + i] > 0) last = std::max(last, i);
        for (int j = 0; j < 8; ++j) w += cnt[j * 24 + 23];
        *front = last + 1; *wall = w * 0.015625 / 8.0;
    };
    Solver pd = MakeBlob32k();
    pd.setJobs(&js4);
    Solver pm(Tank(24, 8, 6));
    Fill(pm, 0, 8, 0, 8, 0, 4);
    pm.setJobs(&js4);
    swe::Config3 cd; cd.nx = 20; cd.ny = 20; cd.nz = 10; cd.cellMm = 1000;
    swe::Cells sd(cd); sd.setJobs(&js4);
    for (int k = 1; k <= 5; ++k) for (int j = 5; j < 15; ++j) for (int i = 5; i < 15; ++i) sd.setFillUm(i, j, k, sd.capUm());
    swe::Config3 cm; cm.nx = 24; cm.ny = 8; cm.nz = 6; cm.cellMm = 1000;
    swe::Cells sm(cm); sm.setJobs(&js4);
    for (int k = 0; k < 4; ++k) for (int j = 0; j < 8; ++j) for (int i = 0; i < 8; ++i) sm.setFillUm(i, j, k, sm.capUm());
    std::vector<int> cnt;
    for (int q = 1; q <= 24; ++q) { // 0.25 s each: 15 particle steps, 10 cell ticks; 6 s
        for (int st = 0; st < 15; ++st) { if (q <= 16) pd.step(); pm.step(); }
        for (int t = 0; t < 10; ++t) { if (q <= 16) sd.step(25000); sm.step(25000); }
        int fp = 0, fs = 0; double rp = 0, rs = 0, xp, xs, wp, ws;
        if (q <= 16) {
            colsOfParticles(pd, 20, 20, &cnt); dropRead(cnt, &fp, &rp);
            colsOfCells(sd, &cnt); dropRead(cnt, &fs, &rs);
        }
        colsOfParticles(pm, 24, 8, &cnt); damRead(cnt, &xp, &wp);
        colsOfCells(sm, &cnt); damRead(cnt, &xs, &ws);
        std::printf("[ front 28c ] t %.2f s | drop footprint ipbf %3d s0 %3d, front ipbf %5.2f s0 %5.2f m | dam front ipbf %4.1f "
                    "s0 %4.1f m, far-wall height ipbf %5.2f s0 %5.2f m\n", q * 0.25, fp, fs, rp, rs, xp, xs, wp, ws);
    }
}
#endif // RAYLIBGAME_UNIT_TESTS
