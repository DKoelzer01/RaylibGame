#pragma once
// Implicit Position-Based Fluids (Diaz et al., SIGGRAPH Asia 2025), part 2: the solver (#4210, S0 head-to-head #4176).
// Particles of kSpacing (0.25 m, 1/64 m^3 each) in a box of 1 m solid cells (the S0 3D box's geometry). Per step:
//   v += g dt; x = y = x + v dt (the inertial guess: alpha = 0, the iterations start from y and drop the momentum term)
//   `iterations` (2) relaxed Jacobi iterations: per particle one local Gauss-Newton step on the pressure energy
//   E = 1/2 sum_j C_j^2 over itself and its neighbours (C_j = max(0, rho_j / rho_rest - 1): no tension at a free
//   surface), dx = -omega H^-1 g with H = J^T J + lm tr(J^T J) / 3 I (the approximate Hessian: always invertible),
//   then the solids push particles out;
//   (pass e) H also gets epsRel * the bulk lattice's trace (PBF's relaxation: an unbounded C / |grad C| step shot particles
//   at 150-200 m/s), a step is at most maxStep, walls and solid faces add a ghost lattice's density, and an XSPH pass
//   damps relative motion. The resting box went from 50% collapse to 9-11% (the top layer sinking into the one below).
//   v = (x - x_old) / dt, but the last iteration's correction is damped out of v (lastDamp; the paper's last-iteration
//   damping: the stiff kick of a 2-iteration solve must not become velocity, or the fluid never comes to rest).
// Determinism: each particle reads the previous iterate only and writes its own slot (Jacobi); neighbour sums run in
// Grid::ForEachNeighbour's fixed order; emission and removal are serial and stable. Hashes match on any thread count.
// Mass: the particle count is exact; added() - removed() == count() always.
#include "ipbf.h"

#include <atomic>
#include <cstdint>
#include <functional>
#include <vector>

class JobSystem;

namespace Ipbf {

struct Domain {
    int nx = 1, ny = 1, nz = 1;         // in 1 m cells; the box spans [0, nx] x [0, ny] x [0, nz] m
    std::vector<uint8_t> solid;         // nx * ny * nz, (k * ny + j) * nx + i; empty = none
    float xMaxOpenAboveZ = 1e30f;       // the east face (x = nx) is open above this height: particles past it leave
    // (pass f) A terrain surface as a signed-distance callback: returns the distance from p to the surface (> 0 on the
    // fluid side, < 0 inside the ground) and writes the unit outward normal (the SDF's gradient) to *n. The real terrain
    // plugs in here (a heightfield: d ~ (z - h(x, y)) / sqrt(1 + |grad h|^2)). Particles are pushed out to d = kEps,
    // and a particle within kRadius of the surface gets the density of the frozen lattice behind it (the same table
    // as the box walls) with its gradient along n: without it a particle by the ground misses part of its kernel sum
    // and packs into it. Empty: no terrain (the box walls and solid cells only). The SDF is assumed locally planar
    // over a kernel radius (one surface); creases add the nearest surface only.
    std::function<float(Vec3 p, Vec3* n)> sdf;
    bool isSolid(int i, int j, int k) const {
        if (i < 0 || j < 0 || k < 0 || i >= nx || j >= ny || k >= nz) return false;
        return !solid.empty() && solid[((size_t)k * ny + j) * nx + i] != 0;
    }
};

struct SolverConfig {
    float dt = kDt;
    int iterations = 2;
    float omega = 1.0f;     // Jacobi relaxation (pass e: 1 with the regulariser)
    float lm = 0.1f;        // Hessian diagonal: lm * trace / 3
    float lastDamp = 0.0f;  // share of the last iteration's correction kept out of the velocity (pass e: 0; 1 left the
                            // box jittering at 0.2-0.4 m/s rms: a correction that moves x but not v is re-applied every step)
    float epsRel = 3.0f;    // (pass e) Hessian regulariser: + epsRel * the bulk lattice's trace of J^T J (PBF's relaxation
                            // epsilon: Newton's C / |grad C| has no bound where the gradient cancels)
    float maxStep = 0.5f * kSpacing; // (pass e) the longest move of one iteration, m
    float xsph = 0.5f;      // (pass e) the damping pass: v_i += xsph * sum_j (m / rho_j) (v_j - v_i) W_ij after the velocity
                            // update (XSPH; it takes relative motion only, so a falling sheet keeps its speed)
    bool inertia = false;   // (pass e) the implicit-Euler inertia term: E += eps/2 |x - y|^2 (eps the regulariser above), so
                            // the iterations solve implicit Euler (dissipative) instead of a proximal step from x
    bool wallGhosts = true;
    bool gradPoly6 = false; // (pass e) the constraint gradient from poly6, the kernel the density uses (false: spiky; poly6
                            // packed the resting box 15-18% against 9-11% with spiky) // (pass e) walls and solid faces add the density of a frozen lattice behind them (wallDensity)
    // (pass f) the paper's artificial damping (Diaz 2025 eq. 16-18): the last iteration also takes a step x* with a
    // stiffer momentum term (compliance alpha*: H* = H + kStar I, g* = g + kStar (x - y)); the final speed is brought
    // toward |x* - x_t| / dt where the stiff solve injected more energy than the soft one. kStar = dampStarRel * the bulk
    // trace hRef (the paper's alpha* m / dt^2 in our normalised energy); beta in kernel radii (paper: 60).
    bool paperDamp = false;
    float dampStarRel = 1.0f;
    float dampBeta = 60.f;
    Vec3 gravity{ 0.f, 0.f, -9.81f };
    // (pass g) the free-surface clamp, smoothed: with x = rho / rhoRest - 1, C = 0 for x <= 0, x^2 / (4 clampSoft) up to
    // x = 2 clampSoft, then x - clampSoft (C and dC/dx continuous). 0: the hard clamp max(0, x), whose on/off switch at
    // the free surface kicks surface particles step to step (the resting-box max-speed residual, pass f)
    // (pass i) default 0.02 (Planner board 2445: a bug fix of the resting box's surface kick; it moved the pinned hashes)
    float clampSoft = 0.02f;
    // (pass h) the boundary density model: 0 the frozen lattice table (pass e: ghost layers behind the plane, laterally
    // aligned with the particle, linearly interpolated in kWallTab bins); 1 the continuous boundary volume of a
    // half-space (an analytic, smooth function of the distance only, Koschier & Bender 2017 style; wallRho)
    int wallModel = 0;
    // (pass h) the wall's constraint gradient with the kernel gradient the fluid's neighbours use (spiky unless gradPoly6):
    // false = the poly6 derivative of the wall density (pass e), so at a floor the wall and the fluid push with different
    // kernels and a lattice particle there has a net gradient although its density is rhoRest
    // (pass i) default true (Planner board 2445: wallGradMatch and wallEdges are bug fixes, default with clampSoft 0.02)
    bool wallGradMatch = true;
    bool wallEdges = true;       // (pass h) take the doubly counted ghosts of an edge (two planes) out, the corner's back in
    bool wallBuriedSkip = false; // (pass h) with an SDF: a box or solid-cell face whose nearest point is in the ground adds nothing
    // (pass i) the resting jitter's root cause is the 2-iteration Jacobi solve under hydrostatic load (pass h). Fixes, all
    // off by default, per-particle and Jacobi (thread-count independent):
    // the iterate starts at the inertial guess plus the particle's last-step correction (x_final - y): 1 all of it (diverges:
    // the correction is already in the velocity, so it is applied twice), 2 its component against gravity only, capped at
    // the gravity step |g| dt^2 (the support of a resting particle)
    int warmStart = 0;
    int deepIters = 0;      // extra iterations for the loaded particles: those whose last-step density rho / rhoRest - 1 >
    float deepC = 0.02f;    // deepC (the others hold their iterate in the extra iterations; everyone's density is updated)
    int sleepSteps = 0;     // > 0: a particle slower than sleepV for sleepSteps steps sleeps (no gravity, no move, v = 0;
    float sleepV = 0.03f;   // it still adds density); it wakes when a neighbour is faster than wakeV (plan 2.8)
    float wakeV = 0.25f;
    // (plan 2.8a, #4210) the sleep's form with sleepSteps > 0. 0: per particle (pass i: a sleeper holds but still walks its
    // density; XSPH falls back to the grid walk). 1: sleeping interiors by cells (the 0.5 m grid of kRadius, domain-aligned;
    // "greedy meshing for particles"): a cell is calm when every particle in it has been slower than sleepV for sleepSteps
    // steps; a particle sleeps when its cell and all 26 neighbour cells are calm (so all its kernel neighbours are calm,
    // and a cell by the free surface, which has an empty neighbour, stays awake). A sleeper holds (no gravity, no move,
    // v = 0), skips Gauss-Newton and XSPH, and still walks its density for the awake particles that read its constraint;
    // a DEEP sleeper (every neighbour cell asleep too: no awake particle within a kernel radius) also skips the density
    // walk and keeps its last density. Wake: at the end of a step every particle with a particle faster than wakeV in its
    // 27 cells has its count reset (the front spreads at least one cell per step, ahead of the moving particle). Per-step
    // flags from serial cell passes and per-particle Jacobi updates: thread-count independent. Works with xsphMode 1
    // (xsphMode 2 falls back to 0). ApplyCellSleep sets the measured preset.
    int sleepMode = 0;
    bool sleepWalls = true; // (sleepMode 1) a neighbour cell that is a closed box face, a solid cell or buried in the SDF
                            // counts as calm, so water resting on a floor or against a wall can sleep (false: only cells
                            // surrounded by calm water sleep; every boundary layer stays awake)
    // (pass i) the damping trio on settled water only (Planner board 2445 item 1b fallback): a particle that, with all its
    // neighbours, has been slower than settleV for settleSteps steps takes XSPH settleXsph, the regulariser settleEpsRel and
    // the paper's damping with settleDampStar; the others keep xsph / epsRel / paperDamp. 0: off
    int settleSteps = 0;
    float settleV = 0.3f;
    // (pass 3, #4210) DEFAULT settleXsph 1.3 and settleDampStar 0.6 (were 1.0 / 0.3): the resting floor's outliers (a surface
    // particle sliding along a wall) stayed over 5 cm/s on 32k pools with the pass h targets (IpbfRestMatrix)
    float settleXsph = 1.3f, settleEpsRel = 6.f, settleDampStar = 0.6f;
    // (pass 3b) the targets with the fused XSPH (xsphMode 2, not a default): it damps less (its relative velocities lack
    // the last correction), and with 1.3 / 0.6 its resting boxes creep 5.0-5.7 mm in 3-5 s (gate 5 mm); with the pass h
    // 1.0 / 0.3 they creep 3.6-4.2 mm (RestingBoxAtRestCostKnobs, IpbfStudy.FusedCreep)
    float fusedSettleXsph = 1.0f, fusedSettleDampStar = 0.3f;
    // (pass k) the trio phased in smoothly (pass i's settled trio switched abruptly): each particle carries a calm weight w
    // in [0, 1] that moves toward smoothstep(blendV1 -> blendV0) of its own speed by at most blendRate per step; XSPH,
    // epsRel and the paper's damping alpha* are blended between the plain values and the settle* targets by w (alpha* =
    // w settleDampStar). Per particle and Jacobi: thread-count independent. 0: off. blendV1 <= blendV0: a step at blendV0
    // (calm at or under it). DEFAULT 1/30 (board 3012): the trio blend is on; blendRate 0 turns it off for the A/B.
    float blendRate = 1.f / 30.f;
    float blendV0 = 0.1f, blendV1 = 0.4f;
    // (pass 3, #4210) the regulariser's own calm weight. The blended epsRel moves a 2-iteration column's equilibrium
    // compression (eps 3 -> 6: 8.5% -> 10.4% at 2 m), so a speed-driven switch of it is an energy pump: soften, the column
    // sinks and speeds up, the weight drops, the stiffer solve pushes it back up, it slows, softens again (the 2 m pools
    // boiled at 0.3-0.5 m/s rms). epsRateUp > 0: epsRel follows a separate weight that rises by epsRateUp per step toward
    // smoothstep(epsV1 -> epsV0) of the speed (epsV1 0: blendV0/V1) and falls by at most epsRateDown. 0: the shared weight.
    // DEFAULT (pass 3): its own band 0.4-1.0 m/s (only real flow stiffens it; the resting jitter cannot reach it), up 1/30,
    // down 1/120. Off (epsRateUp 0) the 2 m pools boil again (PreRestFixConfig in the tests).
    float epsRateUp = 1.f / 30.f, epsRateDown = 1.f / 120.f;
    float epsV0 = 0.4f, epsV1 = 1.0f;
    // (pass 3) > 0: the blend weight falls by at most this per step (rises by blendRate). DEFAULT 1/240: the settling slosh
    // of a deep pool (0.5-1.3 m/s rms in its first 2 s at 8 m) keeps the damping instead of switching it off
    float blendRateDown = 1.f / 240.f;
    // (pass 3b) > 0: a particle faster than blendFastV loses its calm weights (blend and eps; blendFastEps false: blend
    // only) at blendFastRate per step instead of blendRateDown / epsRateDown: a slosh keeps its damping, a falling or
    // impacting body of water does not. DEFAULT 3.5 m/s, 1/5: with calmInit and the slow fall alone, water seeded at rest
    // and then dropped kept the settled damping and the soft regulariser through its impact (the 32k blob 1 s after its
    // 1 m drop: 100% of particles calm, 9% more neighbours, +11-17% ms/step against the pre-fix defaults); with it the
    // blob costs the same as before the rest fix. A resting pool's particles stay under 3.5 m/s, so 11 of 13 study pools
    // are bit-identical to blendFastV 0 (IpbfStudy.FastFall*: lower thresholds or slower falls broke deep pools)
    float blendFastV = 3.5f, blendFastRate = 1.f / 5.f;
    bool blendFastEps = true;
    // (pass 3) a new particle's calm weights start at its speed's targets (not at 0): water added at rest is calm from its
    // first step (a pool seeded at rest no longer collapses undamped for 30 steps); the inflow (1 m/s) starts at the
    // blend's 0 as before. DEFAULT true
    bool calmInit = true;
    // (pass g) speed knobs, measured A/B in IpbfBench.AB:
    bool nbrCache = true;   // the density pass stores each neighbour's index and kernel gradient; Gauss-Newton reads them
                            // instead of walking the grid again (same values in the same order: bit-identical results)
    float skin = 0.f;       // > 0: one candidate list per step from the inertial guess (cell kRadius + skin), filtered to
                            // r <= kRadius in each iteration and the XSPH pass (Verlet-style; no per-iteration grid
                            // build). Changes the sum order, so results differ from skin 0 (still thread-count independent)
    // (pass k) the neighbour search. 0: the grid walk with the per-particle cache above (nbrCache: ~16 B per neighbour,
    // ~800 B per particle); 1: sorted cell runs (Green 2008): the grid's positions gathered in cell order, each particle
    // walks the 9 contiguous x-runs of its stencil and recomputes W and grad W in Gauss-Newton and XSPH instead of storing
    // them (O(n) memory). The same candidates in the same order with the same arithmetic: bit-identical to 0 (hashes
    // pinned). 2: runs, and the density pass keeps each particle's neighbour slots (4 B each) for Gauss-Newton (no second
    // candidate scan; still bit-identical). Ignored with skin > 0.
    // (cost pass, #4210) 3: runs, and the density pass keeps each neighbour's slot (uint32) and its spiky gradient
    // coefficient (KernelGradCoef, 4 B): Gauss-Newton forms grad W = d * coef with no sqrt or division (8 B per neighbour,
    // half the pass g cache; still bit-identical to 0). With gradPoly6 it is search 2. The default (server -O3, 32k blob,
    // 4 threads: 37.7 -> 19.5 ms/step, Gauss-Newton 16.0 -> 3.1; 14.7 MB against search 1's 4.9 and the cache's 23).
    int search = 3;
    // (cost pass) the XSPH pass. 0: a grid build and stencil walk at the final positions (pinned hashes). With search 2/3
    // (and no skin, sleep, settle or deep iterations; else 0): 1 the last density walk's list at the final positions (no
    // grid build or candidate scan; a pair that came within kRadius in the last iteration is missed); 2 folded into the
    // last Gauss-Newton walk: the same list at the last iterate, relative velocities from the iterate's displacement
    // (x - x_old) / dt, so the last correction is not in them. Positions are bit-identical to 0; velocities are not (own
    // hashes, thread-count independent: Jacobi, fixed list order).
    // DEFAULT 1 (user ruling, board 3012; #4210); 2 stays off (its resting margin is thin); 0 for the A/B.
    int xsphMode = 1;
    // (cost pass) the density walk's sums (runs only, spiky only). 0: one sequential sum per particle (pinned hashes);
    // 1: 8 lanes in a fixed order (slot k of a run goes to lane (k - run start) % 8; lanes reduced (l0+l4 + l2+l6) +
    // (l1+l5 + l3+l7)), with AVX2 when the CPU has it; 2: the same lanes in scalar code (the AVX2 path's twin, bit-equal).
    // Own hashes, thread-count independent and CPU independent.
    // DEFAULT 1 (board 3012): AVX2 without FMA contraction, fixed reduction tree; 0 / 2 for the A/B (2 = the scalar twin).
    int laneSum = 1;
    // (pass k) with skin > 0: keep the candidate list (cell kRadius + skin) across iterations and steps until some particle
    // has moved more than skin / 2 from where the list was built, or the particle set changed (an add, a removal, a
    // reorder): a max over particles, so the trigger is thread-count independent. Own hashes (the skin's sum order).
    bool skinReuse = false;
    int reorderEvery = 0;   // > 0: every N steps sort the particles by (Morton key of their cell, index) for locality;
                            // lastPerm() gives the permutation (perm[new] = old)
};

// (pass f) Per-phase wall time of Solver::step, summed over steps (setProf). Serial phases: grid build, the x0/y copies,
// compaction. Parallel (forParts): the inertial guess, density, Gauss-Newton, velocity, XSPH.
struct StepProf {
    int steps = 0;
    double msReorder = 0, msGuess = 0, msBuild = 0, msDensity = 0, msNewton = 0, msVelocity = 0, msXsph = 0, msCompact = 0, msTotal = 0;
    int64_t particleSteps = 0;  // sum of count() over steps
    int64_t neighbours = 0;     // neighbour visits in the density pass (first iteration), summed over particles and steps
};

class Solver {
public:
    explicit Solver(Domain d, SolverConfig c = {});
    void setJobs(JobSystem* js) { jobs_ = js; }
    void setProf(StepProf* p) { prof_ = p; }
    // (pass g) the speed knobs only (nbrCache, skin, reorderEvery): the A/B bench switches them on a copied state
    void setSpeedKnobs(bool cache, float skin, int reorderEvery) { cfg_.nbrCache = cache; cfg_.skin = skin; cfg_.reorderEvery = reorderEvery; }
    void setSearch(int search, float skin, bool skinReuse) { cfg_.search = search; cfg_.skin = skin; cfg_.skinReuse = skinReuse; } // (pass k)
    void setCostKnobs(int xsphMode, int laneSum) { cfg_.xsphMode = xsphMode; cfg_.laneSum = laneSum; } // (cost pass)
    // (2.8a) the sleep knobs on a copied state (the bench's A/B): mode 0 with steps 0 is off
    void setSleepKnobs(int mode, int steps, bool walls) { cfg_.sleepMode = mode; cfg_.sleepSteps = steps; cfg_.sleepWalls = walls; }
    // (pass 3b) the bench swaps the whole config on a copied state (the carried weights pad lazily); the blend weights read
    void setConfig(const SolverConfig& c) { cfg_ = c; }
    const std::vector<float>& calmWeights() const { return calmW_; }
    int64_t forkJoins() const { return forkJoins_; }   // (#4905) parallel passes run (joins), and the jobs they submitted
    int64_t jobSubmits() const { return jobSubmits_; }
    int64_t skinBuilds() const { return skinBuilds_; } // (pass k) candidate-list builds (skin > 0)
    size_t workingSetBytes() const;     // (pass k) the solver's allocated state and scratch (vector capacities), bytes
    void add(Vec3 p, Vec3 v);           // counted in added()
    void step();                        // one dt
    int count() const { return (int)x_.size(); }
    // (#4902, tests) boundaryCalm calls that got past the box faces, and how many of them evaluated the solid / SDF test
    int64_t boundaryLookups() const { return bcLookups_.v.load(std::memory_order_relaxed); }
    int64_t boundaryEvals() const { return bcEvals_.v.load(std::memory_order_relaxed); }
    int sleeping() const;               // (pass i) particles asleep after the last step (sleepSteps > 0); sleepMode 1: in the last step
    int deepSleeping() const { return cfg_.sleepSteps > 0 && cfg_.sleepMode >= 1 ? lastDeep_ : 0; } // (2.8a, sleepMode 1) of those, the deep ones (no density walk) in the last step
    int settled() const;                // (pass i) particles settled after the last step (settleSteps > 0)
    int64_t added() const { return added_; }
    int64_t removed() const { return removed_; }
    const std::vector<Vec3>& positions() const { return x_; }
    const std::vector<Vec3>& velocities() const { return v_; }
    float restDensity() const { return rhoRest_; }
    float density(int i) const { return i < (int)rho_.size() ? rho_[i] : 0.f; } // as of the last iteration
    uint64_t hash() const;              // FNV-1a over count, positions and velocities (bit patterns)
    const Domain& domain() const { return dom_; }
    // (pass g) the reorder of the last step (empty when it did not reorder): positions()[k] was particle perm[k] before
    const std::vector<int>& lastPerm() const { return perm_; }
private:
    Vec3 project(Vec3 p) const;         // out of solids and closed faces
    // (pass e) The density the closed planes near p add (the frozen lattice behind each), and its gradient d rho / d p.
    // Without it a particle by a wall or the floor misses up to half its neighbourhood, so it packs until its own
    // neighbours make up rho0: a box 4 layers deep has every particle within a kernel radius of the floor or the
    // surface, and it lost about half its height (pass d).
    float wallDensity(Vec3 p, Vec3* grad) const;
    float wallRho(float d, float* dRho) const;
public:
    // (pass h) diagnostics (tests): the wall density at p and its gradient; the plane model at distance d
    float wallDensityAt(Vec3 p, Vec3* grad) const { return wallDensity(p, grad); }
    float wallRhoAt(float d, float* dRho) const { return wallRho(d, dRho); }
private:
    // (2.8a) the sleep cells: buildCells bins x_ into the domain's kRadius cells (pc_, cellN_, occ_); cellSleepStart sets
    // asleep_ (1 asleep, 2 deep) from sleep_; cellSleepEnd updates sleep_ from the final velocities (wake by hot cells)
    void buildCells(int n);
    bool boundaryCalm(int a, int b, int c) const;
    // (#4902) a byte / counter that parallel parts may write (relaxed) and that copies with the solver
    template <class T> struct Relaxed {
        mutable std::atomic<T> v{};
        Relaxed() = default;
        Relaxed(const Relaxed& o) : v(o.v.load(std::memory_order_relaxed)) {}
        Relaxed& operator=(const Relaxed& o) { v.store(o.v.load(std::memory_order_relaxed), std::memory_order_relaxed); return *this; }
    };
    void cellSleepStart(int n);
    void cellSleepEnd(int n);
    template <class F> void forParts(int n, F&& f);
    void buildGrid(Grid& g, const std::vector<Vec3>& pos, float cell = kRadius); // (#4906) Grid::Build on the job system
    template <class F> void forRanges(int n, F&& f); // f(part, begin, end); the split depends on n and the thread count only
    int partCount(int n) const;
    Vec3 gradW(Vec3 d, float r2) const;
    Domain dom_;
    SolverConfig cfg_;
    JobSystem* jobs_ = nullptr;
    StepProf* prof_ = nullptr;
    int64_t forkJoins_ = 0, jobSubmits_ = 0;
    Grid grid_;
    std::vector<Vec3> x_, v_, x0_, xn_, gs_, vn_, y_, xs_;
    std::vector<float> rho_, c_, cp_; // cp_: dC/dx (1 with the hard clamp where C > 0)
    std::vector<int> nbr_;
    // (pass i) per-particle state carried across steps (reordered and compacted with x_): the last correction, the
    // sleep counter; per-step flags: loaded (extra iterations), asleep
    std::vector<Vec3> corr_;
    std::vector<uint16_t> sleep_, sleepN_, calm_, calmN_;
    std::vector<uint8_t> deep_, asleep_, settled_;
    // (2.8a) the sleep cells (domain cells of kRadius: cx_ * cy_ * cz_), cleared through occ_ (the occupied ones)
    int cx_ = 0, cy_ = 0, cz_ = 0, lastAsleep_ = 0, lastDeep_ = 0;
    std::vector<int> pc_, cellN_, occ_;
    std::vector<uint8_t> occTmp_; // per occupied cell: the stage verdict before it is applied to cellF_
    std::vector<uint8_t> cellF_;
    std::vector<Vec3> cellV_; // (inv, sleepMode 2) per-cell mean velocity
    std::vector<uint8_t> coast_; // (inv, sleepMode 2) this step's coasting sleepers
    // (#4902) the persistent boundary verdict per in-domain cell (0 unknown, 1 calm, 2 not): the domain never changes, so the
    // solid / SDF part of boundaryCalm is evaluated once per cell for the solver's life, not per step. The cache holds the
    // value the evaluation returns, so the cell flags (and every hash) are the same with and without it.
    mutable std::vector<Relaxed<uint8_t>> bcCache_;
    mutable Relaxed<int64_t> bcLookups_, bcEvals_;
    // (pass g) per-part neighbour lists (parts are fixed index ranges for a given n, so producer and consumer agree)
    struct NbG { int j; Vec3 g; };      // a neighbour and gradW(x_j - x_i)
    std::vector<std::vector<int>> cand_;
    std::vector<std::vector<NbG>> nbg_;
    std::vector<int> candOff_, candCnt_, nbgOff_, nbgCnt_;
    Grid gridSkin_;
    std::vector<int> perm_;
    // (pass k) sorted runs: c_, cp_ by grid slot; XSPH's v and rho by slot. Skin reuse: where the list was built
    std::vector<float> cS_, cpS_, rhoS_, calmW_, calmE_;
    std::vector<Vec3> vS_, xBuild_;
    std::vector<uint8_t> partFlag_;
    std::vector<int> leaveFirst_; // (#4906) per part: the first particle past the open east face, or n
    std::vector<std::vector<uint32_t>> nbs_; // (pass k, search 2) per-part neighbour slots
    std::vector<std::vector<float>> nbc_;    // (cost pass, search 3) per-part gradient coefficients, parallel to nbs_
    std::vector<float> sx_, sy_, sz_;        // (cost pass, laneSum) the sorted positions as SoA, padded by 8
    std::vector<float> mrS_;                 // (cost pass, xsphMode 2) m / rho by slot
    std::vector<Vec3> dispS_, xsD_, xF_;     // (cost pass) the iterate's displacement by slot; XSPH's dv per particle; final x by slot
    bool skinValid_ = false;
    int64_t skinBuilds_ = 0;
    std::vector<uint64_t> keys_;
    std::vector<Vec3> tmpV_;
    std::vector<float> tmpF_;
    int64_t stepNo_ = 0;
    float rhoRest_ = kRho0, gradScale_ = 1.f, hRef_ = 0.f;
    static constexpr int kWallTab = 256;
    float wallG_[kWallTab + 1] = {};
    float wallGs_[kWallTab + 1] = {};   // (pass h) the ghosts' constraint gradient along the normal (the fluid's kernel)    // ghost density at distance d = kRadius * k / kWallTab from a plane
    int64_t added_ = 0, removed_ = 0;
};

// Scene E's box (swe_scenes.cpp: x 20..27 of the 2D grid, 8 x 12 x 14 m): rock below 10 m for its first 3 columns, a
// 10 m drop, the pool. The river comes in over the cliff top at the west face (3 m^3/s over 12 m, as S0's 2D river
// brings it); the 2D pool east of the box is stood in for by a sill: the east face is open above 1 m. Shared by the
// head-to-head test (ipbf_solver_test.cpp) and the debug view's scenario water/swe-debug-e-ipbf (pass e).
// (pass h/i) the damping trio of the pass h resting preset: XSPH 1.0, epsRel 6, the paper's damping with alpha* 0.3
inline void ApplyDampingTrio(SolverConfig& c) { c.xsph = 1.0f; c.epsRel = 6.f; c.paperDamp = true; c.dampStarRel = 0.3f; }
// (plan 2.8a) the sleeping-interior preset on top of a config (off by default: SolverConfig::sleepMode)
inline void ApplyCellSleep(SolverConfig& c, bool walls = true) {
    c.sleepMode = 1; c.sleepSteps = 30; c.sleepV = 0.05f; c.wakeV = 0.15f; c.sleepWalls = walls;
}

// (pass k) the 32k cost scene: a 10 x 10 x 5 m block (500 m^3, 32,000 particles) seeded at rest 1 m above the floor of a
// 20 x 20 x 10 m tank, dropped
Solver MakeBlob32k(SolverConfig c = {});

struct SceneE {
    Solver s;
    double acc = 0;
    int slot = 0;
    static Domain Make();
    explicit SceneE(SolverConfig c = {});
    void step(); // the inflow for one dt, then the solver step
};

} // namespace Ipbf
