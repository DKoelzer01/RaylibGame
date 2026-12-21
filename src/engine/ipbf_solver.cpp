#include "ipbf_solver.h"

#include "ipbf_lanes.h"
#include "ipbf_order.h"
#include "jobsystem.h"

#include <algorithm>
#include <atomic>
#include <memory>
#include <chrono>
#include <cmath>
#include <cstring>

namespace Ipbf {

namespace {
constexpr float kEps = 1e-3f; // m: how far outside a wall a pushed particle sits

// (pass e) d W_poly6(|d|) / d d: the exact gradient of the density the constraint uses (Newton needs the true gradient
// of its energy; the spiky one points the same way but with other magnitudes, so the iteration's fixed point is not C = 0).
Vec3 GradPoly6(Vec3 d, float r2) {
    const float h2 = kRadius * kRadius;
    if (r2 >= h2) return { 0.f, 0.f, 0.f };
    constexpr float h3 = kRadius * kRadius * kRadius;
    constexpr float k = 315.f / (64.f * 3.14159265358979323846f * h3 * h3 * h3);
    const float t = h2 - r2;
    return d * (-6.f * k * t * t);
}
} // namespace

Vec3 Solver::gradW(Vec3 d, float r2) const { return cfg_.gradPoly6 ? GradPoly6(d, r2) : KernelGradW(d, r2); }

Solver::Solver(Domain d, SolverConfig c) : dom_(std::move(d)), cfg_(c) {
    // The rest density the kernel gives a particle inside the cubic lattice of kSpacing (poly6 does not sum to rho0 at
    // h = 2 spacings): C = 0 at the lattice a fluid is seeded on.
    double s = 0;
    for (int z = -2; z <= 2; ++z)
        for (int y = -2; y <= 2; ++y)
            for (int x = -2; x <= 2; ++x) {
                const float r2 = (float)(x * x + y * y + z * z) * kSpacing * kSpacing;
                s += KernelW(r2);
            }
    rhoRest_ = (float)(kMass * s);
    gradScale_ = kMass / rhoRest_;
    // (pass e) the bulk scale of the Hessian: trace of sum_j grad C_j grad C_j^T over the lattice neighbours
    double tr = 0;
    for (int z = -2; z <= 2; ++z)
        for (int y = -2; y <= 2; ++y)
            for (int x = -2; x <= 2; ++x) {
                const Vec3 d{ x * kSpacing, y * kSpacing, z * kSpacing };
                const Vec3 g = gradW(d, dot(d, d)) * gradScale_;
                tr += dot(g, g);
            }
    hRef_ = (float)tr;
    // (pass e) the frozen lattice behind a plane: a particle at distance d from it, the ghost layers at d + s/2 + m s,
    // laterally aligned with it (as the real lattice is), so a particle of a lattice seeded against a wall sums rhoRest.
    for (int t = 0; t <= kWallTab; ++t) {
        const double d = (double)kRadius * t / kWallTab;
        double g = 0;
        for (int m = 0; m < 3; ++m)
            for (int b = -2; b <= 2; ++b)
                for (int a = -2; a <= 2; ++a) {
                    const double z = d + kSpacing * (0.5 + m);
                    g += KernelW((float)((a * a + b * b) * (double)kSpacing * kSpacing + z * z));
                }
        wallG_[t] = (float)(kMass * g);
        // (pass h) the same ghosts' constraint gradient along the plane's normal with the kernel gradient the fluid uses
        // (spiky by default): d rho / d d as Gauss-Newton sees the fluid's own neighbours
        double gs = 0;
        for (int m = 0; m < 3; ++m)
            for (int b = -2; b <= 2; ++b)
                for (int a = -2; a <= 2; ++a) {
                    const float z = (float)(d + kSpacing * (0.5 + m));
                    const Vec3 dv{ a * kSpacing, b * kSpacing, -z };
                    gs -= gradW(dv, dot(dv, dv)).z; // grad_xi W(xi - ghost) . n = -gradW(ghost - xi) . n
                }
        wallGs_[t] = (float)(kMass * gs);
    }
}

// The density a plane at distance d (< kRadius) adds and its derivative d rho / d d.
float Solver::wallRho(float d, float* dRho) const {
    d = std::max(d, 0.f);
    if (cfg_.wallModel == 1) {
        // (pass h) the continuous boundary volume (Koschier & Bender 2017 style, for a plane): rhoRest times the share of
        // the poly6 kernel's integral that lies behind the plane, Phi(u) = 315/256 int_u^1 (1 - s^2)^4 ds with u = d / h
        // (the kernel's integral over a slab at height z is pi k / 4 (h^2 - z^2)^4). A polynomial in d: C^3 at d = h,
        // no table, no bins, no lateral lattice; dPhi/dd = -315/256 (1 - u^2)^4 / h.
        const float u = std::min(d * (1.f / kRadius), 1.f), u2 = u * u;
        const float prim = u * (1.f + u2 * (-4.f / 3.f + u2 * (6.f / 5.f + u2 * (-4.f / 7.f + u2 * (1.f / 9.f)))));
        const float w = 1.f - u2, w2 = w * w;
        *dRho = -rhoRest_ * (315.f / 256.f) * (w2 * w2) * (1.f / kRadius);
        if (cfg_.wallGradMatch && !cfg_.gradPoly6) { // the spiky kernel's integral over the plane at d: 30 / h^6 (h (h-d)^4 / 4 - (h-d)^5 / 5)
            const float e = kRadius - std::min(d, kRadius), e4 = e * e * e * e;
            constexpr float h6 = kRadius * kRadius * kRadius * kRadius * kRadius * kRadius;
            *dRho = -rhoRest_ * (30.f / h6) * (kRadius * e4 * 0.25f - e4 * e * 0.2f);
        }
        return rhoRest_ * (315.f / 256.f) * (128.f / 315.f - prim);
    }
    const float u = d / kRadius * kWallTab;
    const int t = std::min((int)u, kWallTab - 1);
    const float f = u - t;
    if (cfg_.wallGradMatch) *dRho = wallGs_[t] + (wallGs_[t + 1] - wallGs_[t]) * f;
    else *dRho = (wallG_[t + 1] - wallG_[t]) * (kWallTab / kRadius);
    return wallG_[t] + (wallG_[t + 1] - wallG_[t]) * f;
}

float Solver::wallDensity(Vec3 p, Vec3* grad) const {
    *grad = Vec3{ 0, 0, 0 };
    if (!cfg_.wallGhosts) return 0.f;
    const int i = std::clamp((int)std::floor(p.x), 0, dom_.nx - 1), j = std::clamp((int)std::floor(p.y), 0, dom_.ny - 1),
              k = std::clamp((int)std::floor(p.z), 0, dom_.nz - 1);
    float rho = 0.f;
    // a plane at distance d with the fluid on the side of unit normal n (axis a, sign sg)
    // (pass h) the planes found, for the edge and corner terms
    int np = 0, pa[6];
    float pd[6], ps[6];
    auto plane = [&](float d, int a, float sg) {
        if (!(d < kRadius)) return;
        if (cfg_.wallBuriedSkip && dom_.sdf) { // a box face under the terrain surface is not a boundary of the fluid
            Vec3 foot = p, nn;
            const float c = sg > 0.f ? (a == 0 ? (float)i : a == 1 ? (float)j : (float)k)
                                     : (a == 0 ? (float)i + 1 : a == 1 ? (float)j + 1 : (float)k + 1);
            if (a == 0) foot.x = c; else if (a == 1) foot.y = c; else foot.z = c;
            if (dom_.sdf(foot, &nn) < 0.f) return;
        }
        pa[np] = a; pd[np] = std::max(d, 0.f); ps[np] = sg; ++np;
        float dr = 0.f;
        rho += wallRho(d, &dr);
        const float dg = dr * sg; // d rho / d p along the axis
        if (a == 0) grad->x += dg; else if (a == 1) grad->y += dg; else grad->z += dg;
    };
    const float fx = p.x - i, fy = p.y - j, fz = p.z - k;
    const bool eastClosed = p.z < dom_.xMaxOpenAboveZ;
    if (i == 0 || dom_.isSolid(i - 1, j, k)) plane(fx, 0, 1.f);
    if ((i == dom_.nx - 1 && eastClosed) || dom_.isSolid(i + 1, j, k)) plane(1.f - fx, 0, -1.f);
    if (j == 0 || dom_.isSolid(i, j - 1, k)) plane(fy, 1, 1.f);
    if (j == dom_.ny - 1 || dom_.isSolid(i, j + 1, k)) plane(1.f - fy, 1, -1.f);
    if (k == 0 || dom_.isSolid(i, j, k - 1)) plane(fz, 2, 1.f);
    if (k == dom_.nz - 1 || dom_.isSolid(i, j, k + 1)) plane(1.f - fz, 2, -1.f);
    if (cfg_.wallEdges && np >= 2) {
        // (pass h) two planes on different axes both add the ghosts of the quadrant behind both (an edge): take that
        // quadrant's ghosts out once; three planes (a corner) take each quadrant out, so the octant goes back in once
        // (inclusion-exclusion over the planes' ghost lattices, so a lattice seeded into an edge or corner sums rhoRest)
        auto ghosts = [&](int q0, int q1, int q2, float sign) {
            const int qs[3] = { q0, q1, q2 };
            const int nq = q2 >= 0 ? 3 : 2;
            int free = 3; // the axis no plane of the set has: the ghosts are laterally aligned with p along it
            bool used[3] = { false, false, false };
            for (int r = 0; r < nq; ++r) used[pa[qs[r]]] = true;
            for (int ax = 0; ax < 3; ++ax) if (!used[ax]) free = ax;
            const int mMax = 1, cMin = free < 3 ? -2 : 0, cMax = free < 3 ? 2 : 0;
            for (int m0 = 0; m0 <= mMax; ++m0)
                for (int m1 = 0; m1 <= mMax; ++m1)
                    for (int m2 = 0; m2 <= (nq == 3 ? mMax : 0); ++m2)
                        for (int cc = cMin; cc <= cMax; ++cc) {
                            float off[3] = { 0, 0, 0 };
                            const int ms[3] = { m0, m1, m2 };
                            for (int r = 0; r < nq; ++r)
                                off[pa[qs[r]]] = -ps[qs[r]] * (pd[qs[r]] + kSpacing * (0.5f + ms[r]));
                            if (free < 3) off[free] = cc * kSpacing;
                            const Vec3 dv{ off[0], off[1], off[2] };
                            const float r2 = dot(dv, dv);
                            if (r2 >= kRadius * kRadius) continue;
                            rho += sign * kMass * KernelW(r2);
                            *grad = *grad - gradW(dv, r2) * (sign * kMass);
                        }
        };
        for (int a = 0; a < np; ++a)
            for (int b = a + 1; b < np; ++b)
                if (pa[a] != pa[b]) ghosts(a, b, -1, -1.f);
        for (int a = 0; a < np; ++a)
            for (int b = a + 1; b < np; ++b)
                for (int c = b + 1; c < np; ++c)
                    if (pa[a] != pa[b] && pa[a] != pa[c] && pa[b] != pa[c]) ghosts(a, b, c, 1.f);
    }
    if (dom_.sdf) { // (pass f) the terrain surface: the same frozen lattice, along the SDF's normal
        Vec3 n{ 0, 0, 1 };
        float d = dom_.sdf(p, &n);
        if (d < kRadius) {
            float dr = 0.f;
            rho += wallRho(d, &dr);
            *grad = *grad + n * dr;
        }
    }
    return rho;
}

void Solver::add(Vec3 p, Vec3 v) {
    skinValid_ = false; // (pass k) the skin list's indices
    x_.push_back(p);
    v_.push_back(v);
    ++added_;
}

int Solver::partCount(int n) const { return jobs_ ? std::max(1, std::min(n, (int)jobs_->threadCount() * 4 + 4)) : 1; }

template <class F> void Solver::forRanges(int n, F&& f) {
    if (n <= 0) return;
    const int parts = partCount(n);
    if (parts <= 1) {
        f(0, 0, n);
        return;
    }
    // (#4905) The split stays n * p / parts (the same parts as before), but the parts are pulled from one counter by
    // the caller and at most threadCount() helper jobs, not one submitted job per part (4T+3 submits under the pool's
    // mutex a pass). Each part writes its own range, so which thread runs it changes nothing.
    ++forkJoins_;
    struct Shared { std::atomic<int> next{ 0 }, done{ 0 }; };
    auto sh = std::make_shared<Shared>();
    auto run = [&f, n, parts](int p) {
        const int a = (int)((int64_t)n * p / parts), e = (int)((int64_t)n * (p + 1) / parts);
        f(p, a, e);
    };
    const auto* runP = &run; // the helpers touch it only for a part they pulled, and the caller waits for every part
    auto pull = [](Shared& s, int np, const decltype(run)* r) { for (int p; (p = s.next.fetch_add(1)) < np;) { (*r)(p); s.done.fetch_add(1); } };
    const int helpers = std::min(parts - 1, (int)jobs_->threadCount());
    for (int k = 0; k < helpers; ++k) jobs_->submit(0.0f, [sh, parts, pull, runP] { pull(*sh, parts, runP); }, false, JobTag::Fluid);
    jobSubmits_ += helpers;
    pull(*sh, parts, runP);
    SpinWaitBackoff([sh, parts] { return sh->done.load() >= parts; });
}

void Solver::buildGrid(Grid& g, const std::vector<Vec3>& pos, float cell) {
    struct Par : ParRanges {
        Solver& s;
        explicit Par(Solver& sv) : s(sv) {}
        int parts(int n) const override { return s.partCount(n); }
        void ranges(int n, const std::function<void(int, int, int)>& f) override { s.forRanges(n, f); }
    } par(*this);
    g.Build(pos, cell, jobs_ ? &par : nullptr);
}

template <class F> void Solver::forParts(int n, F&& f) {
    forRanges(n, [&](int, int a, int e) {
        for (int i = a; i < e; ++i) f(i);
    });
}

Vec3 Solver::project(Vec3 p) const {
    const float X = (float)dom_.nx, Y = (float)dom_.ny, Z = (float)dom_.nz;
    p.x = std::max(p.x, kEps);
    p.y = std::min(std::max(p.y, kEps), Y - kEps);
    p.z = std::min(std::max(p.z, kEps), Z - kEps);
    if (p.x > X - kEps && p.z < dom_.xMaxOpenAboveZ) p.x = X - kEps;
    if (dom_.sdf) { // (pass f) out of the terrain along its normal
        Vec3 nn{ 0, 0, 1 };
        const float d = dom_.sdf(p, &nn);
        if (d < kEps) p = p + nn * (kEps - d);
    }
    const int i = (int)std::floor(p.x), j = (int)std::floor(p.y), k = (int)std::floor(p.z);
    if (!dom_.isSolid(i, j, k)) return p;
    // out by the shortest way into an open neighbour cell (fixed order of the candidates: -x +x -y +y -z +z)
    const float fx = p.x - i, fy = p.y - j, fz = p.z - k;
    const float dist[6] = { fx, 1.f - fx, fy, 1.f - fy, fz, 1.f - fz };
    const int di[6] = { -1, 1, 0, 0, 0, 0 }, dj[6] = { 0, 0, -1, 1, 0, 0 }, dk[6] = { 0, 0, 0, 0, -1, 1 };
    int best = -1;
    for (int q = 0; q < 6; ++q) {
        const int a = i + di[q], b = j + dj[q], c = k + dk[q];
        if (a < 0 || b < 0 || c < 0 || b >= dom_.ny || c >= dom_.nz || dom_.isSolid(a, b, c)) continue;
        if (best < 0 || dist[q] < dist[best]) best = q;
    }
    switch (best) {
    case 0: p.x = i - kEps; break;
    case 1: p.x = i + 1 + kEps; break;
    case 2: p.y = j - kEps; break;
    case 3: p.y = j + 1 + kEps; break;
    case 4: p.z = k - kEps; break;
    case 5: p.z = k + 1 + kEps; break;
    default: break; // buried in rock on all sides: leave it (never seeded so)
    }
    return p;
}

// (2.8a) cell flags
namespace {
constexpr uint8_t kCalm = 1, kHot = 2, kSleep = 4, kDeep = 8, kNearHot = 16;
}

void Solver::buildCells(int n) {
    const int X = std::max(1, (int)std::lround(dom_.nx / kRadius)), Y = std::max(1, (int)std::lround(dom_.ny / kRadius)),
              Z = std::max(1, (int)std::lround(dom_.nz / kRadius));
    if (X != cx_ || Y != cy_ || Z != cz_ || cellN_.empty()) {
        cx_ = X; cy_ = Y; cz_ = Z;
        cellN_.assign((size_t)X * Y * Z, 0);
        cellF_.assign((size_t)X * Y * Z, 0);
        bcCache_.assign((size_t)X * Y * Z, Relaxed<uint8_t>());
        occ_.clear();
    }
    for (int c : occ_) { cellN_[c] = 0; cellF_[c] = 0; }
    occ_.clear();
    pc_.resize(n);
    forParts(n, [&](int i) {
        const Vec3 p = x_[i];
        const int a = std::clamp((int)std::floor(p.x / kRadius), 0, cx_ - 1), b = std::clamp((int)std::floor(p.y / kRadius), 0, cy_ - 1),
                  c = std::clamp((int)std::floor(p.z / kRadius), 0, cz_ - 1);
        pc_[i] = (c * cy_ + b) * cx_ + a;
    });
    for (int i = 0; i < n; ++i) // serial: occ_ in first-touch order (flags only: the order does not enter a sum)
        if (cellN_[pc_[i]]++ == 0) occ_.push_back(pc_[i]);
}

// A cell around the water that counts as calm (sleepWalls): outside a closed box face, a solid 1 m cell, or wholly in the
// terrain (the SDF at its centre below minus its half diagonal)
bool Solver::boundaryCalm(int a, int b, int c) const {
    if (!cfg_.sleepWalls) return false;
    if (a < 0 || b < 0 || c < 0 || b >= cy_ || c >= cz_) return true;
    if (a >= cx_) return (c + 1) * kRadius <= dom_.xMaxOpenAboveZ; // the east face is open above xMaxOpenAboveZ
    // (#4902) the rest depends on the fixed domain only: memoise it per cell (a benign race: every writer stores the same value)
    const size_t q = ((size_t)c * cy_ + b) * cx_ + a;
    bcLookups_.v.fetch_add(1, std::memory_order_relaxed);
    if (q < bcCache_.size()) {
        const uint8_t got = bcCache_[q].v.load(std::memory_order_relaxed);
        if (got) return got == 1;
    }
    bcEvals_.v.fetch_add(1, std::memory_order_relaxed);
    bool calm = false;
    if (dom_.isSolid((int)(a * kRadius), (int)(b * kRadius), (int)(c * kRadius))) calm = true;
    else if (dom_.sdf) {
        Vec3 nn;
        const Vec3 m{ (a + 0.5f) * kRadius, (b + 0.5f) * kRadius, (c + 0.5f) * kRadius };
        calm = dom_.sdf(m, &nn) < -0.87f * kRadius;
    }
    if (q < bcCache_.size()) bcCache_[q].v.store(calm ? 1 : 2, std::memory_order_relaxed);
    return calm;
}

void Solver::cellSleepStart(int n) {
    asleep_.assign(n, 0);
    lastAsleep_ = lastDeep_ = 0;
    if (n == 0) return;
    buildCells(n);
    for (int c : occ_) cellF_[c] = kCalm;
    for (int i = 0; i < n; ++i)
        if (sleep_[i] < cfg_.sleepSteps) cellF_[pc_[i]] &= (uint8_t)~kCalm;
    // the 26 neighbours of an occupied cell must all hold `need` (occupied) or be calm boundary
    auto around = [&](int cell, uint8_t need) {
        const int a = cell % cx_, b = (cell / cx_) % cy_, c = cell / (cx_ * cy_);
        for (int dz = -1; dz <= 1; ++dz)
            for (int dy = -1; dy <= 1; ++dy)
                for (int dx = -1; dx <= 1; ++dx) {
                    if (!dx && !dy && !dz) continue;
                    const int x = a + dx, y = b + dy, z = c + dz;
                    const bool in = x >= 0 && y >= 0 && z >= 0 && x < cx_ && y < cy_ && z < cz_;
                    const int q = in ? (z * cy_ + y) * cx_ + x : -1;
                    if (in && cellN_[q] > 0) { if (!(cellF_[q] & need)) return false; }
                    else if (!boundaryCalm(x, y, z)) return false;
                }
        return true;
    };
    // The two scans (26 neighbours per occupied cell, boundaryCalm's SDF calls) run per part over occ_: each cell's verdict
    // reads the flags of the previous stage only and goes to occTmp_ (its own slot), then is applied, so no part reads a
    // byte another part writes and the flags do not depend on the partition.
    const int no = (int)occ_.size();
    occTmp_.resize(no);
    forParts(no, [&](int k) { const int c = occ_[k]; occTmp_[k] = (cellF_[c] & kCalm) && around(c, kCalm) ? kSleep : 0; });
    forParts(no, [&](int k) { cellF_[occ_[k]] |= occTmp_[k]; });
    forParts(no, [&](int k) { const int c = occ_[k]; occTmp_[k] = (cellF_[c] & kSleep) && around(c, kSleep) ? kDeep : 0; });
    forParts(no, [&](int k) { cellF_[occ_[k]] |= occTmp_[k]; });
    forParts(n, [&](int i) {
        const uint8_t f = cellF_[pc_[i]];
        asleep_[i] = (f & kDeep) ? 2 : (f & kSleep) ? 1 : 0;
    });
    for (int i = 0; i < n; ++i) { lastAsleep_ += asleep_[i] != 0; lastDeep_ += asleep_[i] == 2; }
}

void Solver::cellSleepEnd(int n) {
    buildCells(n); // at the final positions
    const float sv2 = cfg_.sleepV * cfg_.sleepV, wv2 = cfg_.wakeV * cfg_.wakeV;
    // (inv, mode 2: moving sleep) speeds are taken relative to the particle's cell mean velocity, and a cell whose mean
    // differs from an occupied neighbour cell's by more than wakeV (shear) is hot: a blob in coherent motion sleeps inside
    const bool mov = cfg_.sleepMode == 2;
    if (mov) {
        cellV_.resize(cellN_.size());
        for (int c : occ_) cellV_[c] = Vec3{ 0, 0, 0 };
        for (int i = 0; i < n; ++i) cellV_[pc_[i]] = cellV_[pc_[i]] + v_[i];
        for (int c : occ_) cellV_[c] = cellV_[c] * (1.f / cellN_[c]);
    }
    auto rel = [&](int i) { return mov ? v_[i] - cellV_[pc_[i]] : v_[i]; };
    for (int i = 0; i < n; ++i) {
        const Vec3 r = rel(i);
        if (dot(r, r) > wv2) cellF_[pc_[i]] |= kHot;
    }
    if (mov)
        for (int cell : occ_) {
            const int a = cell % cx_, b = (cell / cx_) % cy_, c = cell / (cx_ * cy_);
            for (int dz = -1; dz <= 1; ++dz)
                for (int dy = -1; dy <= 1; ++dy)
                    for (int dx = -1; dx <= 1; ++dx) {
                        const int x = a + dx, y = b + dy, z = c + dz;
                        if (x < 0 || y < 0 || z < 0 || x >= cx_ || y >= cy_ || z >= cz_) continue;
                        const int q = (z * cy_ + y) * cx_ + x;
                        if (cellN_[q] == 0) continue;
                        const Vec3 d = cellV_[q] - cellV_[cell];
                        if (dot(d, d) > wv2) cellF_[cell] |= kHot;
                    }
        }
    const int no = (int)occ_.size();
    occTmp_.resize(no);
    forParts(no, [&](int k) { // per occupied cell, reads kHot only; kNearHot goes through occTmp_ (see cellSleepStart)
        const int cell = occ_[k];
        const int a = cell % cx_, b = (cell / cx_) % cy_, c = cell / (cx_ * cy_);
        bool hot = false;
        for (int dz = -1; dz <= 1 && !hot; ++dz)
            for (int dy = -1; dy <= 1 && !hot; ++dy)
                for (int dx = -1; dx <= 1 && !hot; ++dx) {
                    const int x = a + dx, y = b + dy, z = c + dz;
                    if (x < 0 || y < 0 || z < 0 || x >= cx_ || y >= cy_ || z >= cz_) continue;
                    hot = (cellF_[(z * cy_ + y) * cx_ + x] & kHot) != 0;
                }
        occTmp_[k] = hot ? kNearHot : 0;
    });
    forParts(no, [&](int k) { cellF_[occ_[k]] |= occTmp_[k]; });
    forParts(n, [&](int i) { // Jacobi: each particle's own count from its own state and the flags
        if (cellF_[pc_[i]] & kNearHot) sleep_[i] = 0;
        else if (!asleep_[i]) sleep_[i] = dot(rel(i), rel(i)) < sv2 ? (uint16_t)std::min(sleep_[i] + 1, 65535) : (uint16_t)0;
    });
}

void Solver::step() {
    using Clock = std::chrono::steady_clock;
    auto t = Clock::now();
    const auto t0 = t;
    auto lap = [&](double StepProf::*f) {
        if (!prof_) return;
        const auto u = Clock::now();
        prof_->*f += std::chrono::duration<double, std::milli>(u - t).count();
        t = u;
    };
    // (pass g, A1) the Morton reorder of the state (x, v, rho) before the step
    // (pass i) the carried per-particle state, padded for the particles added since the last step
    const bool warm = cfg_.warmStart > 0, sleepOn = cfg_.sleepSteps > 0, deepOn = cfg_.deepIters > 0,
               settleOn = cfg_.settleSteps > 0, blendOn = cfg_.blendRate > 0.f, epsOwn = blendOn && cfg_.epsRateUp > 0.f;
    // (pass k) the blend's weight target from a speed: smoothstep(blendV1 -> blendV0)
    auto blendTarget = [&](float sp) {
        // (pass n) blendV1 <= blendV0 (no ramp): a step at blendV0, never a divide by zero
        const float span = cfg_.blendV1 - cfg_.blendV0;
        float u = span > 0.f ? std::clamp((cfg_.blendV1 - sp) / span, 0.f, 1.f) : (sp <= cfg_.blendV0 ? 1.f : 0.f);
        return u * u * (3.f - 2.f * u);
    };
    if (blendOn) {
        const size_t old = calmW_.size();
        calmW_.resize(x_.size(), 0.f);
        if (cfg_.calmInit)
            for (size_t i = old; i < x_.size(); ++i) calmW_[i] = blendTarget(std::sqrt(dot(v_[i], v_[i])));
    }
    // (pass 3) the regulariser's weight target from a speed: smoothstep(epsV1 -> epsV0) (epsV1 0: the blend's band)
    auto epsTarget = [&](float sp) {
        const float e0 = cfg_.epsV1 > 0.f ? cfg_.epsV0 : cfg_.blendV0, e1 = cfg_.epsV1 > 0.f ? cfg_.epsV1 : cfg_.blendV1;
        const float es = e1 - e0;
        float ue = es > 0.f ? std::clamp((e1 - sp) / es, 0.f, 1.f) : (sp <= e0 ? 1.f : 0.f);
        return ue * ue * (3.f - 2.f * ue);
    };
    if (epsOwn) {
        const size_t old = calmE_.size();
        calmE_.resize(x_.size(), 0.f);
        if (cfg_.calmInit)
            for (size_t i = old; i < x_.size(); ++i) calmE_[i] = epsTarget(std::sqrt(dot(v_[i], v_[i])));
    }
    if (warm) corr_.resize(x_.size(), Vec3{ 0, 0, 0 });
    const bool cellSleep = sleepOn && cfg_.sleepMode >= 1; // (inv) mode 2: moving sleep // (2.8a) the deep sleepers keep their density across steps
    if (sleepOn) sleep_.resize(x_.size(), 0);
    if (settleOn) calm_.resize(x_.size(), 0);
    if (deepOn || cellSleep) rho_.resize(x_.size(), cellSleep ? rhoRest_ : 0.f);
    perm_.clear();
    if (cfg_.reorderEvery > 0 && stepNo_ % cfg_.reorderEvery == 0 && count() > 1) {
        MortonOrder(x_, perm_, keys_);
        ApplyPerm(x_, perm_, tmpV_);
        ApplyPerm(v_, perm_, tmpV_);
        ApplyPerm(rho_, perm_, tmpF_);
        if (warm) ApplyPerm(corr_, perm_, tmpV_);
        if (sleepOn) ApplyPerm(sleep_, perm_, sleepN_);
        if (settleOn) ApplyPerm(calm_, perm_, calmN_);
        if (blendOn) ApplyPerm(calmW_, perm_, tmpF_);
        if (epsOwn) ApplyPerm(calmE_, perm_, tmpF_);
        skinValid_ = false;
    }
    ++stepNo_;
    lap(&StepProf::msReorder);
    const int n = count();
    const float dt = cfg_.dt;
    x0_ = x_;
    // (pass i) the loaded particles (extra iterations) by the last step's density; the sleepers
    if (deepOn) {
        deep_.assign(n, 0);
        for (int i = 0; i < n; ++i) deep_[i] = rho_[i] / rhoRest_ - 1.f > cfg_.deepC;
    }
    if (cellSleep) cellSleepStart(n);
    else if (sleepOn) {
        asleep_.assign(n, 0);
        for (int i = 0; i < n; ++i) asleep_[i] = sleep_[i] >= cfg_.sleepSteps;
    }
    auto isAsleep = [&](int i) { return sleepOn && asleep_[i]; };
    if (settleOn) {
        settled_.assign(n, 0);
        for (int i = 0; i < n; ++i) settled_[i] = calm_[i] >= cfg_.settleSteps;
    }
    auto isSettled = [&](int i) { return settleOn && settled_[i]; };
    // the inertial guess (pass f: per particle, in parts)
    // (pass k) the calm weight from the speed at the end of the last step, ramped by at most blendRate
    // (2.8a, pass 4) a sleeper's v is 0 (it held last step), so its calm weights move toward the targets of speed 0, i.e. 1:
    // it stays calm (a sleeper fell asleep under sleepV, far below blendV0 / epsV0, so an awake twin's targets are 1 too)
    // and wakes with the full calm damping. The weights are per particle: the Morton permutation and the compaction carry them.
    auto calmW = [&](int i) { return blendOn ? calmW_[i] : 0.f; };
    if (sleepOn) coast_.assign(n, 0);
    forParts(n, [&](int i) {
        if (blendOn) {
            const float sp = std::sqrt(dot(v_[i], v_[i]));
            const bool fast = cfg_.blendFastV > 0.f && sp > cfg_.blendFastV; // (pass 3b) real flow drops the weights fast
            const float down = fast ? cfg_.blendFastRate : cfg_.blendRateDown > 0.f ? cfg_.blendRateDown : cfg_.blendRate;
            calmW_[i] += std::clamp(blendTarget(sp) - calmW_[i], -down, cfg_.blendRate);
            if (epsOwn) { // (pass 3) the regulariser's own weight: its own band and an asymmetric ramp
                const float downE = fast && cfg_.blendFastEps ? std::max(cfg_.blendFastRate, cfg_.epsRateDown) : cfg_.epsRateDown;
                calmE_[i] += std::clamp(epsTarget(sp) - calmE_[i], -downE, cfg_.epsRateUp);
            }
        }
        if (isAsleep(i)) { // (inv) mode 2: an unloaded sleeper (no compression: free fall, a jet) coasts ballistically; a loaded one holds
            const bool coast = cfg_.sleepMode == 2 && rho_[i] <= 1.02f * rhoRest_;
            coast_[i] = coast;
            if (!coast) { v_[i] = Vec3{ 0, 0, 0 }; return; }
        }
        v_[i] = v_[i] + cfg_.gravity * dt;
        x_[i] = project(x_[i] + v_[i] * dt);
    });
    y_ = x_;
    if (warm) { // (pass i) the warm start: the iterate begins where the last step's solve moved the particle off its guess
        const float g2 = dot(cfg_.gravity, cfg_.gravity), gl = std::sqrt(g2);
        const Vec3 up = gl > 0.f ? cfg_.gravity * (-1.f / gl) : Vec3{ 0, 0, 1 };
        forParts(n, [&](int i) {
            if (isAsleep(i)) return;
            Vec3 c = corr_[i];
            if (cfg_.warmStart == 2) c = up * std::clamp(dot(c, up), 0.f, gl * dt * dt);
            x_[i] = project(y_[i] + c);
        });
    }
    if (!cellSleep) rho_.assign(n, 0.f); // (2.8a) else every non-deep particle overwrites its own
    c_.assign(n, 0.f);
    cp_.assign(n, 1.f);
    gs_.assign(n, Vec3{ 0, 0, 0 });
    xn_.resize(n);
    const bool damp = cfg_.paperDamp || settleOn || blendOn;
    if (damp) xs_.resize(n);
    if (prof_) nbr_.assign(n, 0);
    lap(&StepProf::msGuess);
    const bool useSkin = cfg_.skin > 0.f, runs = !useSkin && cfg_.search >= 1, slotList = runs && cfg_.search >= 2, cache = cfg_.nbrCache && !runs;
    // (cost pass) search 3: the slots keep the spiky gradient's coefficient; laneSum: the density walk's 8-lane sums;
    // xsphMode 1/2: XSPH reads the last density walk's list (the conditions in SolverConfig)
    const bool coefList = slotList && cfg_.search >= 3 && !cfg_.gradPoly6;
    const bool lanes = runs && cfg_.laneSum > 0 && !cfg_.gradPoly6, laneAvx = lanes && cfg_.laneSum == 1 && LanesAvx2Supported();
    // (2.8a) the cell sleep keeps xsphMode 1 (a sleeper skips XSPH; its neighbours read its v = 0); 2 falls back to 0
    const int xm = slotList && (!sleepOn || cellSleep) && !settleOn && !deepOn && (cfg_.xsph > 0.f || blendOn)
                 && !(cellSleep && cfg_.xsphMode == 2) ? cfg_.xsphMode : 0;
    // (pass 3b) the fused XSPH keeps its own (the pass h) settle targets
    const float sXsph = xm == 2 ? cfg_.fusedSettleXsph : cfg_.settleXsph, sDamp = xm == 2 ? cfg_.fusedSettleDampStar : cfg_.settleDampStar;
    const float h2 = kRadius * kRadius;
    const int parts = n > 0 ? partCount(n) : 1;
    if ((int)cand_.size() < parts) cand_.resize(parts);
    if ((int)nbg_.size() < parts) nbg_.resize(parts);
    if (cache || slotList) { nbgOff_.resize(n); nbgCnt_.resize(n); }
    if (slotList && (int)nbs_.size() < parts) nbs_.resize(parts);
    if (coefList && (int)nbc_.size() < parts) nbc_.resize(parts);
    if (xm == 2) { mrS_.resize(n); dispS_.resize(n); xsD_.resize(n); }
    // (pass g, A3) the candidate list (cell kRadius + skin); (pass k) with skinReuse kept until a particle moved > skin / 2
    auto skinBuild = [&]() {
        candOff_.resize(n);
        candCnt_.resize(n);
        buildGrid(gridSkin_, x_, kRadius + cfg_.skin);
        forRanges(n, [&](int p, int a, int e) {
            std::vector<int>& b = cand_[p];
            b.clear();
            for (int i = a; i < e; ++i) {
                candOff_[i] = (int)b.size();
                gridSkin_.ForEachNeighbour(i, [&](int j, Vec3) { b.push_back(j); });
                candCnt_[i] = (int)b.size() - candOff_[i];
            }
        });
        xBuild_ = x_;
        skinValid_ = true;
        ++skinBuilds_;
    };
    auto skinCheck = [&](bool start) {
        if (!useSkin || (!start && !cfg_.skinReuse)) return; // without reuse: one list per step (pass g)
        bool stale = !cfg_.skinReuse || !skinValid_ || (int)xBuild_.size() != n;
        if (!stale) {
            const float lim2 = 0.25f * cfg_.skin * cfg_.skin;
            partFlag_.assign(parts, 0);
            forRanges(n, [&](int p, int a, int e) {
                for (int i = a; i < e; ++i) {
                    const Vec3 d = x_[i] - xBuild_[i];
                    if (dot(d, d) > lim2) { partFlag_[p] = 1; break; }
                }
            });
            for (int p = 0; p < parts; ++p) stale = stale || partFlag_[p];
        }
        if (stale) skinBuild();
        lap(&StepProf::msBuild);
    };
    skinCheck(true);
    // the kernel neighbours of i in x_ (r <= kRadius), in a fixed order: the grid's, or the candidate list's (skin)
    auto forNbrs = [&](int p, int i, auto&& f) {
        if (!useSkin) { grid_.ForEachNeighbour(i, f); return; }
        const int* c = cand_[p].data() + candOff_[i];
        const Vec3 xi = x_[i];
        for (int k = 0, m = candCnt_[i]; k < m; ++k) {
            const int j = c[k];
            const Vec3 d = x_[j] - xi;
            if (dot(d, d) <= h2) f(j, d);
        }
    };
    const int iters = cfg_.iterations + (deepOn ? cfg_.deepIters : 0);
    for (int it = 0; it < iters; ++it) {
        const bool extra = it >= cfg_.iterations; // (pass i) only the loaded particles move
        if (!useSkin) {
            buildGrid(grid_, x_);
            if (lanes) { // (cost pass) the sorted positions as SoA for the lane walk, padded so a run's last 8 can load
                sx_.assign(n + 8, 0.f); sy_.assign(n + 8, 0.f); sz_.assign(n + 8, 0.f);
                const Vec3* spp = grid_.spos();
                forParts(n, [&](int k) { sx_[k] = spp[k].x; sy_[k] = spp[k].y; sz_[k] = spp[k].z; });
            }
            lap(&StepProf::msBuild);
        } else if (it > 0) skinCheck(false);
        const bool lastIt = it == iters - 1, fuse = xm == 2 && lastIt;
        // density, constraint and the gradient of the particle's own constraint
        const bool countNbr = prof_ && it == 0;
        if (runs) { cS_.resize(n); cpS_.resize(n); }
        const int* so = grid_.sorted().data();
        const Vec3* sp = grid_.spos();
        forRanges(n, [&](int p, int a, int e) {
            std::vector<NbG>& ng = nbg_[p];
            if (cache) ng.clear();
            std::vector<uint32_t>* ns = slotList ? &nbs_[p] : nullptr;
            std::vector<float>* nc = coefList ? &nbc_[p] : nullptr;
            // (cost pass) the list is written in place from a cursor into vectors that only grow (no push_back, no clear,
            // no zero-fill per step), and the sums run in locals: a store through the list's float pointer could alias a
            // captured accumulator and forced it through memory on every neighbour
            size_t cur = 0;
            auto grow = [&](auto* v, size_t need) { if (v->size() < need) v->resize(std::max(need, 2 * v->size())); };
            for (int t = a; t < e; ++t) {
                const int i = runs ? so[t] : t; // (pass k) runs: the particles in cell order
                float rho = kMass * KernelW(0.f);
                Vec3 g{ 0, 0, 0 };
                int nb = 0;
                if (cache) nbgOff_[i] = (int)ng.size();
                if (ns) nbgOff_[t] = (int)cur;
                const bool skip = cellSleep && asleep_[i] == 2; // (2.8a) a deep sleeper: no walk, its last density
                if (skip) {
                    if (ns) nbgCnt_[t] = 0;
                } else if (runs && (lanes || slotList)) {
                    const Vec3 xi = sp[t];
                    int rr[18], nr = 0, tot = 0;
                    grid_.ForEachRun(xi, [&](int k0, int k1) { rr[2 * nr] = k0; rr[2 * nr + 1] = k1; ++nr; tot += k1 - k0; });
                    uint32_t* ok = nullptr;
                    float* oc = nullptr;
                    if (ns) { grow(ns, cur + tot); ok = ns->data() + cur; }
                    if (nc) { grow(nc, cur + tot); oc = nc->data() + cur; }
                    if (lanes) { // (cost pass) the 8-lane sums (ipbf_lanes.h), AVX2 or its scalar twin
                        const LaneSums ls = laneAvx ? DensityLanesAvx2(sx_.data(), sy_.data(), sz_.data(), xi, t, rr, nr, ok, oc)
                                                    : DensityLanesScalar(sx_.data(), sy_.data(), sz_.data(), xi, t, rr, nr, ok, oc);
                        rho = rho + ls.rho;
                        g = ls.g;
                        nb = ls.count;
                    } else { // (pass k, search 2/3) the sequential sums: the same order and arithmetic as search 1
                        float rs = rho;
                        Vec3 gg = g;
                        int c = 0;
                        for (int r = 0; r < nr; ++r)
                            for (int k = rr[2 * r], k1 = rr[2 * r + 1]; k < k1; ++k) {
                                if (k == t) continue;
                                const Vec3 d = sp[k] - xi;
                                const float r2 = dot(d, d);
                                if (!(r2 <= h2)) continue;
                                rs += kMass * KernelW(r2);
                                if (oc) { // (cost pass) KernelGradW == d * KernelGradCoef inside (0, h^2); g - {0,0,0} == g
                                    const bool gz = r2 <= 0.f || r2 >= h2;
                                    const float cf = gz ? 0.f : KernelGradCoef(r2);
                                    if (!gz) gg = gg - d * cf;
                                    oc[c] = cf;
                                } else gg = gg - gradW(d, r2);
                                ok[c] = (uint32_t)k;
                                ++c;
                            }
                        rho = rs;
                        g = gg;
                        nb = c;
                    }
                    cur += nb;
                    if (ns) nbgCnt_[t] = nb;
                } else if (runs) {
                    const Vec3 xi = sp[t];
                    grid_.ForEachRun(xi, [&](int k0, int k1) {
                        for (int k = k0; k < k1; ++k) {
                            if (k == t) continue;
                            const Vec3 d = sp[k] - xi;
                            const float r2 = dot(d, d);
                            if (!(r2 <= h2)) continue;
                            rho += kMass * KernelW(r2);
                            g = g - gradW(d, r2);
                            ++nb;
                        }
                    });
                } else forNbrs(p, i, [&](int j, Vec3 d) {
                    const float r2 = dot(d, d);
                    rho += kMass * KernelW(r2);
                    const Vec3 gw = gradW(d, r2);
                    g = g - gw;                       // grad_xi W(|xi - xj|) = -KernelGradW(xj - xi)
                    if (cache) ng.push_back({ j, gw });
                    ++nb;
                });
                if (cache) nbgCnt_[i] = (int)ng.size() - nbgOff_[i];
                if (countNbr) nbr_[i] = nb;
                Vec3 gw{ 0, 0, 0 };
                if (skip) rho = rho_[i];
                else rho += wallDensity(x_[i], &gw);
                rho_[i] = rho;
                const float xc = rho / rhoRest_ - 1.f, sc = cfg_.clampSoft;
                if (sc > 0.f) { // (pass g) the smooth clamp
                    if (xc <= 0.f) { c_[i] = 0.f; cp_[i] = 0.f; }
                    else if (xc < 2.f * sc) { c_[i] = xc * xc / (4.f * sc); cp_[i] = xc / (2.f * sc); }
                    else { c_[i] = xc - sc; cp_[i] = 1.f; }
                } else {
                    c_[i] = std::max(0.f, xc);
                }
                gs_[i] = g * gradScale_ + gw * (1.f / rhoRest_);
                if (runs) { cS_[t] = c_[i]; cpS_[t] = cp_[i]; }
                if (fuse) { mrS_[t] = kMass / std::max(rho, 1e-3f * rhoRest_); dispS_[t] = sp[t] - x0_[i]; }
            }
        });
        lap(&StepProf::msDensity);
        // one local Gauss-Newton step per particle (Jacobi: reads x_, c_, gs_; writes xn_[i] and, last, xs_[i])
        forRanges(n, [&](int p, int a, int e) {
          for (int t = a; t < e; ++t) {
            const int i = runs ? so[t] : t;
            const bool hold = isAsleep(i) || (extra && !deep_[i]);
            const bool last = it == (deepOn && deep_[i] ? iters : cfg_.iterations) - 1; // the particle's own last iteration
            if (hold) {
                xn_[i] = x_[i];
                continue; // xs_ (paper damping) was set in this particle's last iteration, or below for a sleeper
            }
            float H[6] = { 0, 0, 0, 0, 0, 0 }; // xx yy zz xy xz yz
            Vec3 g{ 0, 0, 0 };
            auto row = [&](Vec3 a, float c) {
                H[0] += a.x * a.x; H[1] += a.y * a.y; H[2] += a.z * a.z;
                H[3] += a.x * a.y; H[4] += a.x * a.z; H[5] += a.y * a.z;
                g = g + a * c;
            };
            if (c_[i] > 0.f) row(gs_[i] * cp_[i], c_[i]); // cp_ 1 with the hard clamp: exact
            if (fuse) { // (cost pass, xsphMode 2) the last walk also sums XSPH over the same list at the iterate
                const Vec3 xi = sp[t], di = dispS_[t];
                const uint32_t* q = nbs_[p].data() + nbgOff_[t];
                const float* cq = coefList ? nbc_[p].data() + nbgOff_[t] : nullptr;
                Vec3 dd{ 0, 0, 0 };
                for (int m = 0, mc = nbgCnt_[t]; m < mc; ++m) {
                    const int k = (int)q[m];
                    const Vec3 d = sp[k] - xi;
                    const float r2 = dot(d, d);
                    dd = dd + (dispS_[k] - di) * (KernelW(r2) * mrS_[k]);
                    const float cj = cS_[k];
                    if (!(cj > 0.f)) continue;
                    const Vec3 gw = !cq ? gradW(d, r2) : (r2 <= 0.f || r2 >= h2) ? Vec3{ 0, 0, 0 } : d * cq[m];
                    row(gw * -gradScale_ * cpS_[k], cj);
                }
                xsD_[i] = dd;
            } else if (coefList) { // (cost pass, search 3) slot + coefficient: grad W = d * coef, no sqrt or division
                const Vec3 xi = sp[t];
                const uint32_t* q = nbs_[p].data() + nbgOff_[t];
                const float* cq = nbc_[p].data() + nbgOff_[t];
                for (int m = 0, mc = nbgCnt_[t]; m < mc; ++m) {
                    const int k = (int)q[m];
                    const float cj = cS_[k];
                    if (!(cj > 0.f)) continue;
                    const Vec3 d = sp[k] - xi;
                    const float r2 = dot(d, d);
                    const Vec3 gw = (r2 <= 0.f || r2 >= h2) ? Vec3{ 0, 0, 0 } : d * cq[m]; // == KernelGradW(d, r2)
                    row(gw * -gradScale_ * cpS_[k], cj);
                }
            } else if (slotList) { // (pass k) the density pass's slots (4 B each): no candidate scan, W' recomputed
                const Vec3 xi = sp[t];
                const uint32_t* q = nbs_[p].data() + nbgOff_[t];
                for (int m = 0, mc = nbgCnt_[t]; m < mc; ++m) {
                    const int k = q[m];
                    const float cj = cS_[k];
                    if (!(cj > 0.f)) continue;
                    const Vec3 d = sp[k] - xi;
                    row(gradW(d, dot(d, d)) * -gradScale_ * cpS_[k], cj);
                }
            } else if (runs) { // (pass k) the same candidates, order and arithmetic as the cache; W' recomputed
                const Vec3 xi = sp[t];
                grid_.ForEachRun(xi, [&](int k0, int k1) {
                    for (int k = k0; k < k1; ++k) {
                        if (k == t) continue;
                        const float cj = cS_[k];
                        if (!(cj > 0.f)) continue;
                        const Vec3 d = sp[k] - xi;
                        const float r2 = dot(d, d);
                        if (!(r2 <= h2)) continue;
                        row(gradW(d, r2) * -gradScale_ * cpS_[k], cj);
                    }
                });
            } else if (cache) { // (pass g) the density pass's list: the same neighbours, order and gradients
                const NbG* q = nbg_[p].data() + nbgOff_[i];
                for (int k = 0, m = nbgCnt_[i]; k < m; ++k)
                    if (c_[q[k].j] > 0.f) row(q[k].g * -gradScale_ * cp_[q[k].j], c_[q[k].j]);
            } else {
                forNbrs(p, i, [&](int j, Vec3 d) {
                    if (c_[j] <= 0.f) return;
                    row(gradW(d, dot(d, d)) * -gradScale_ * cp_[j], c_[j]); // grad_xi C_j = C' (m / rho) grad_xi W
                });
            }
            const float wc = calmW(i), we = epsOwn ? calmE_[i] : wc;
            const float epsRel = isSettled(i) ? cfg_.settleEpsRel : we > 0.f ? cfg_.epsRel + we * (cfg_.settleEpsRel - cfg_.epsRel) : cfg_.epsRel;
            const float tr = H[0] + H[1] + H[2], dl0 = cfg_.lm * tr / 3.f + epsRel * hRef_ / 3.f + 1e-12f;
            // dx = H^-1 g with H's diagonal + dl: the inverse of the symmetric 3x3 by cofactors
            auto solve = [&](Vec3 gg, float dl) -> Vec3 {
                if (gg.x == 0.f && gg.y == 0.f && gg.z == 0.f) return { 0, 0, 0 };
                const float a = H[0] + dl, b = H[1] + dl, c = H[2] + dl, xy = H[3], xz = H[4], yz = H[5];
                const float A = b * c - yz * yz, B = xz * yz - xy * c, C = xy * yz - b * xz;
                const float det = a * A + xy * B + xz * C;
                if (!(std::fabs(det) > 0.f)) return { 0, 0, 0 };
                const float D = a * c - xz * xz, E = xy * xz - a * yz, F = a * b - xy * xy, inv = 1.f / det;
                Vec3 st = Vec3{ (A * gg.x + B * gg.y + C * gg.z) * inv, (B * gg.x + D * gg.y + E * gg.z) * inv,
                                (C * gg.x + E * gg.y + F * gg.z) * inv } * cfg_.omega;
                const float len2 = dot(st, st);
                if (len2 > cfg_.maxStep * cfg_.maxStep) st = st * (cfg_.maxStep / std::sqrt(len2));
                return st;
            };
            Vec3 gm = g;
            if (cfg_.inertia) gm = gm + (x_[i] - y_[i]) * (epsRel * hRef_ / 3.f);
            const Vec3 st = solve(gm, dl0);
            xn_[i] = (st.x == 0.f && st.y == 0.f && st.z == 0.f) ? x_[i] : project(x_[i] - st);
            const bool dampI = cfg_.paperDamp || isSettled(i) || wc > 0.f;
            if (damp && last && !dampI) xs_[i] = xn_[i]; // no damping: x* = x
            if (damp && last && dampI) { // the soft solve x* (the paper's alpha*): a stiffer pull back to the inertial guess
                const float kStar = (cfg_.paperDamp ? cfg_.dampStarRel : isSettled(i) ? sDamp : wc * sDamp) * hRef_;
                const Vec3 ss = solve(g + (x_[i] - y_[i]) * kStar, dl0 + kStar);
                xs_[i] = (ss.x == 0.f && ss.y == 0.f && ss.z == 0.f) ? x_[i] : project(x_[i] - ss);
            }
          }
        });
        lap(&StepProf::msNewton);
        x_.swap(xn_); // xn_ now holds the iterate before this one
    }
    if (damp && sleepOn)
        for (int i = 0; i < n; ++i)
            if (asleep_[i]) xs_[i] = x_[i];
    if (warm) forParts(n, [&](int i) { corr_[i] = x_[i] - y_[i]; });
    // velocities; the last iteration's correction is damped out of them
    const float inv = 1.f / dt;
    forParts(n, [&](int i) {
        Vec3 v = (x_[i] - x0_[i]) * inv - (x_[i] - xn_[i]) * (cfg_.lastDamp * inv);
        if (isAsleep(i) && !(cfg_.sleepMode == 2 && coast_[i])) v = Vec3{ 0, 0, 0 };
        if (damp) { // Diaz 2025 eq. 16-18
            const Vec3 e = xs_[i] - x_[i];
            const float dist = std::sqrt(dot(e, e)), lim = cfg_.dampBeta * kRadius;
            const Vec3 vs = (xs_[i] - x0_[i]) * inv;
            const float v2 = dot(v, v), vs2 = dot(vs, vs);
            if (dist < lim && vs2 < v2 && v2 > 0.f) {
                const float d = 1.f - dist / lim;
                v = v * std::sqrt(std::max(0.f, 1.f - d * (v2 - vs2) / v2));
            }
        }
        v_[i] = v;
    });
    lap(&StepProf::msVelocity);
    // (pass e) the damping pass (XSPH, Jacobi: reads v_, writes vn_), on the final positions
    if ((cfg_.xsph > 0.f || settleOn || blendOn) && n > 0) {
        if (xm != 0) {} // (cost pass) the last density walk's list and grid: no build
        else if (!useSkin) {
            buildGrid(grid_, x_);
            lap(&StepProf::msBuild);
        } else skinCheck(false);
        vn_.resize(n);
        auto coef = [&](int i) {
            if (isSettled(i)) return sXsph;
            const float wc = calmW(i);
            return wc > 0.f ? cfg_.xsph + wc * (sXsph - cfg_.xsph) : cfg_.xsph;
        };
        if (xm == 2) { // (cost pass) summed in the last Gauss-Newton walk, in displacement units
            forParts(n, [&](int i) { vn_[i] = v_[i] + xsD_[i] * (inv * coef(i)); });
        } else if (xm == 1) { // (cost pass) the last density walk's list at the final positions
            const int* so = grid_.sorted().data();
            xF_.resize(n); vS_.resize(n); mrS_.resize(n);
            forParts(n, [&](int k) {
                const int i = so[k];
                xF_[k] = x_[i]; vS_[k] = v_[i]; mrS_[k] = kMass / std::max(rho_[i], 1e-3f * rhoRest_);
            });
            forRanges(n, [&](int p, int a, int e) {
                for (int t = a; t < e; ++t) {
                    if (sleepOn && asleep_[so[t]]) { vn_[so[t]] = v_[so[t]]; continue; } // (2.8a) a sleeper: v = 0, no XSPH
                    const Vec3 xi = xF_[t], vi = vS_[t];
                    const uint32_t* q = nbs_[p].data() + nbgOff_[t];
                    Vec3 dv{ 0, 0, 0 };
                    for (int m = 0, mc = nbgCnt_[t]; m < mc; ++m) {
                        const int k = (int)q[m];
                        const Vec3 d = xF_[k] - xi;
                        const float r2 = dot(d, d);
                        if (!(r2 <= h2)) continue;
                        dv = dv + (vS_[k] - vi) * (KernelW(r2) * mrS_[k]);
                    }
                    const int i = so[t];
                    vn_[i] = v_[i] + dv * coef(i);
                }
            });
        } else if (runs) { // (pass k) v and rho gathered in cell order; the same sum order as the grid walk
            const int* so = grid_.sorted().data();
            const Vec3* sp = grid_.spos();
            vS_.resize(n); rhoS_.resize(n);
            forParts(n, [&](int k) { vS_[k] = v_[so[k]]; rhoS_[k] = std::max(rho_[so[k]], 1e-3f * rhoRest_); });
            forRanges(n, [&](int, int a, int e) {
                for (int t = a; t < e; ++t) {
                    const int i = so[t];
                    const Vec3 xi = sp[t], vi = vS_[t];
                    Vec3 dv{ 0, 0, 0 };
                    grid_.ForEachRun(xi, [&](int k0, int k1) {
                        for (int k = k0; k < k1; ++k) {
                            if (k == t) continue;
                            const Vec3 d = sp[k] - xi;
                            const float r2 = dot(d, d);
                            if (!(r2 <= h2)) continue;
                            const float w = KernelW(r2) * kMass / rhoS_[k];
                            dv = dv + (vS_[k] - vi) * w;
                        }
                    });
                    vn_[i] = isAsleep(i) ? v_[i] : v_[i] + dv * coef(i);
                }
            });
        } else forRanges(n, [&](int p, int a, int e) {
            for (int i = a; i < e; ++i) {
                Vec3 dv{ 0, 0, 0 };
                forNbrs(p, i, [&](int j, Vec3 d) {
                    const float w = KernelW(dot(d, d)) * kMass / std::max(rho_[j], 1e-3f * rhoRest_);
                    dv = dv + (v_[j] - v_[i]) * w;
                });
                vn_[i] = isAsleep(i) ? v_[i] : v_[i] + dv * coef(i);
            }
        });
        v_.swap(vn_);
        lap(&StepProf::msXsph);
    }
    // (pass i) the sleep counters (Jacobi: reads sleep_ and v_, writes sleepN_): a neighbour faster than wakeV wakes
    if (settleOn && n > 0) { // (pass i) the settle counters, the same way with settleV
        const float cv2 = cfg_.settleV * cfg_.settleV;
        calmN_.resize(n);
        forRanges(n, [&](int p, int a, int e) {
            for (int i = a; i < e; ++i) {
                bool calm = dot(v_[i], v_[i]) < cv2;
                forNbrs(p, i, [&](int j, Vec3) { calm = calm && dot(v_[j], v_[j]) < cv2; });
                calmN_[i] = calm ? (uint16_t)std::min(calm_[i] + 1, 65535) : (uint16_t)0;
            }
        });
        calm_.swap(calmN_);
    }
    if (cellSleep && n > 0) cellSleepEnd(n);
    else if (sleepOn && n > 0) {
        if (!useSkin && !(cfg_.xsph > 0.f || settleOn)) buildGrid(grid_, x_);
        sleepN_.resize(n);
        const float sv2 = cfg_.sleepV * cfg_.sleepV, wv2 = cfg_.wakeV * cfg_.wakeV;
        forRanges(n, [&](int p, int a, int e) {
            for (int i = a; i < e; ++i) {
                bool wake = false;
                forNbrs(p, i, [&](int j, Vec3) { wake = wake || dot(v_[j], v_[j]) > wv2; });
                if (wake) sleepN_[i] = 0;
                else if (asleep_[i]) sleepN_[i] = sleep_[i];
                else sleepN_[i] = dot(v_[i], v_[i]) < sv2 ? (uint16_t)std::min(sleep_[i] + 1, 65535) : (uint16_t)0;
            }
        });
        sleep_.swap(sleepN_);
    }
    // the open east face: particles past it leave (stable compaction)
    // (#4906) the first leaver per part, found in parallel: nothing leaving skips the serial pass, and the serial pass
    // starts at the first leaver (the particles before it stay where they are)
    const float xOpen = (float)dom_.nx;
    int first = n;
    if (n > 0) {
        leaveFirst_.assign(partCount(n), n);
        forRanges(n, [&](int p, int a, int e) {
            for (int i = a; i < e; ++i)
                if (x_[i].x >= xOpen) { leaveFirst_[p] = i; break; }
        });
        for (int v : leaveFirst_) first = std::min(first, v);
    }
    int w = first;
    for (int i = first; i < n; ++i) {
        if (x_[i].x >= xOpen) { ++removed_; continue; }
        if (w != i) {
            x_[w] = x_[i]; v_[w] = v_[i]; rho_[w] = rho_[i];
            if (warm) corr_[w] = corr_[i];
            if (sleepOn) sleep_[w] = sleep_[i];
            if (settleOn) calm_[w] = calm_[i];
            if (blendOn) calmW_[w] = calmW_[i];
            if (epsOwn) calmE_[w] = calmE_[i];
        }
        ++w;
    }
    x_.resize(w); v_.resize(w); rho_.resize(w);
    if (warm) corr_.resize(w);
    if (sleepOn) sleep_.resize(w);
    if (settleOn) calm_.resize(w);
    if (blendOn) calmW_.resize(w);
    if (epsOwn) calmE_.resize(w);
    if (w != n) skinValid_ = false;
    lap(&StepProf::msCompact);
    if (prof_) {
        ++prof_->steps;
        prof_->particleSteps += n;
        for (int i = 0; i < n; ++i) prof_->neighbours += nbr_[i];
        prof_->msTotal += std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
    }
}

Domain SceneE::Make() {
    Domain d;
    d.nx = 8; d.ny = 12; d.nz = 14;
    d.solid.assign((size_t)8 * 12 * 14, 0);
    for (int k = 0; k < 10; ++k)
        for (int j = 0; j < 12; ++j)
            for (int i = 0; i < 3; ++i) d.solid[((size_t)k * 12 + j) * 8 + i] = 1;
    d.xMaxOpenAboveZ = 1.0f;
    return d;
}

size_t Solver::workingSetBytes() const {
    size_t b = grid_.bytes() + gridSkin_.bytes();
    auto v = [&](const auto& a) { b += a.capacity() * sizeof(a[0]); };
    v(x_); v(v_); v(x0_); v(xn_); v(gs_); v(vn_); v(y_); v(xs_); v(rho_); v(c_); v(cp_); v(nbr_); v(corr_);
    v(sleep_); v(sleepN_); v(calm_); v(calmN_); v(deep_); v(occTmp_); v(asleep_); v(settled_); v(candOff_); v(candCnt_); v(nbgOff_);
    v(nbgCnt_); v(perm_); v(keys_); v(tmpV_); v(tmpF_); v(cS_); v(cpS_); v(rhoS_); v(calmW_); v(calmE_); v(vS_); v(xBuild_);
    for (const auto& c : cand_) v(c);
    for (const auto& c : nbg_) v(c);
    for (const auto& c : nbs_) v(c);
    for (const auto& c : nbc_) v(c);
    v(sx_); v(sy_); v(sz_); v(mrS_); v(dispS_); v(xsD_); v(xF_);
    v(pc_); v(cellN_); v(occ_); v(cellF_);
    return b;
}

Solver MakeBlob32k(SolverConfig c) {
    Domain d;
    d.nx = 20; d.ny = 20; d.nz = 10;
    Solver s(d, c);
    for (float z = 1.f + kSpacing / 2; z < 6.f; z += kSpacing)
        for (float y = 5.f + kSpacing / 2; y < 15.f; y += kSpacing)
            for (float x = 5.f + kSpacing / 2; x < 15.f; x += kSpacing) s.add({ x, y, z }, { 0, 0, 0 });
    return s;
}

int Solver::sleeping() const {
    if (cfg_.sleepSteps > 0 && cfg_.sleepMode >= 1) return lastAsleep_;
    int k = 0;
    if (cfg_.sleepSteps > 0)
        for (uint16_t c : sleep_) k += c >= cfg_.sleepSteps;
    return k;
}

int Solver::settled() const {
    int k = 0;
    if (cfg_.settleSteps > 0)
        for (uint16_t c : calm_) k += c >= cfg_.settleSteps;
    return k;
}

SceneE::SceneE(SolverConfig c) : s(Make(), c) {
    for (float z = kSpacing / 2; z < 1.f; z += kSpacing) // the pool full to the sill: x 3..8, the whole width, 0..1 m
        for (float y = kSpacing / 2; y < 12.f; y += kSpacing)
            for (float x = 3.f + kSpacing / 2; x < 8.f; x += kSpacing) s.add({ x, y, z }, { 0, 0, 0 });
}

void SceneE::step() {
    // 3 m^3/s in 1/64 m^3 particles, a sheet one particle deep at 1 m/s over the 12 m width (48 slots)
    acc += 3.0 * kDt / (kSpacing * kSpacing * kSpacing);
    while (acc >= 1.0) {
        acc -= 1.0;
        s.add({ kSpacing / 2, (slot + 0.5f) * kSpacing, 10.f + kSpacing / 2 }, { 1.f, 0, 0 });
        slot = (slot + 1) % 48;
    }
    s.step();
}

uint64_t Solver::hash() const {
    uint64_t h = 1469598103934665603ull;
    auto mix = [&](const void* p, size_t n) {
        const unsigned char* b = (const unsigned char*)p;
        for (size_t k = 0; k < n; ++k) { h ^= b[k]; h *= 1099511628211ull; }
    };
    const int64_t n = count();
    mix(&n, sizeof n);
    mix(x_.data(), x_.size() * sizeof(Vec3));
    mix(v_.data(), v_.size() * sizeof(Vec3));
    return h;
}

} // namespace Ipbf
