#include "ipbf_solver.h"

#include "jobsystem.h"

#include <algorithm>
#include <cmath>
#include <cstring>

namespace Ipbf {

namespace {
constexpr float kEps = 1e-3f; // m: how far outside a wall a pushed particle sits
// The density kernel is spiky too, W = 15 / (pi h^6) (h - r)^3, consistent with KernelGradW: the local Newton step's
// length is C / |grad C|, and poly6 densities with spiky gradients made every step far too short (the resting box
// collapsed to half its height in 5 s whatever the knobs).
float SpikyW(float r2) {
    const float h = kRadius;
    if (r2 >= h * h) return 0.f;
    const float t = h - std::sqrt(r2);
    return 15.f / (3.14159265358979323846f * std::pow(h, 6)) * t * t * t;
}
}

Solver::Solver(Domain d, SolverConfig c) : dom_(std::move(d)), cfg_(c) {
    // The rest density the kernel gives a particle inside the cubic lattice of kSpacing (the kernel does not sum to rho0 at
    // h = 2 spacings): C = 0 at the lattice a fluid is seeded on.
    double s = 0;
    for (int z = -2; z <= 2; ++z)
        for (int y = -2; y <= 2; ++y)
            for (int x = -2; x <= 2; ++x) {
                const float r2 = (float)(x * x + y * y + z * z) * kSpacing * kSpacing;
                s += SpikyW(r2);
            }
    rhoRest_ = (float)(kMass * s);
    gradScale_ = kMass / rhoRest_;
}

void Solver::add(Vec3 p, Vec3 v) {
    x_.push_back(p);
    v_.push_back(v);
    ++added_;
}

template <class F> void Solver::forParts(int n, F&& f) {
    if (n <= 0) return;
    const int parts = jobs_ ? std::min(n, (int)jobs_->threadCount() * 4 + 4) : 1;
    if (parts <= 1) {
        for (int i = 0; i < n; ++i) f(i);
        return;
    }
    ParallelParts(*jobs_, parts, [&](int p) {
        const int a = (int)((int64_t)n * p / parts), e = (int)((int64_t)n * (p + 1) / parts);
        for (int i = a; i < e; ++i) f(i);
    }, 0.0f, JobTag::Fluid);
}

Vec3 Solver::project(Vec3 p) const {
    const float X = (float)dom_.nx, Y = (float)dom_.ny, Z = (float)dom_.nz;
    p.x = std::max(p.x, kEps);
    p.y = std::min(std::max(p.y, kEps), Y - kEps);
    p.z = std::min(std::max(p.z, kEps), Z - kEps);
    if (p.x > X - kEps && p.z < dom_.xMaxOpenAboveZ) p.x = X - kEps;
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

void Solver::step() {
    const int n = count();
    const float dt = cfg_.dt;
    x0_ = x_;
    // the inertial guess
    for (int i = 0; i < n; ++i) {
        v_[i] = v_[i] + cfg_.gravity * dt;
        x_[i] = project(x_[i] + v_[i] * dt);
    }
    rho_.assign(n, 0.f);
    c_.assign(n, 0.f);
    gs_.assign(n, Vec3{ 0, 0, 0 });
    xn_.resize(n);
    for (int it = 0; it < cfg_.iterations; ++it) {
        grid_.Build(x_);
        // density, constraint and the gradient of the particle's own constraint
        forParts(n, [&](int i) {
            float rho = kMass * SpikyW(0.f);
            Vec3 g{ 0, 0, 0 };
            grid_.ForEachNeighbour(i, [&](int, Vec3 d) {
                const float r2 = dot(d, d);
                rho += kMass * SpikyW(r2);
                g = g - KernelGradW(d, r2);       // grad_xi W(|xi - xj|) = -KernelGradW(xj - xi)
            });
            rho_[i] = rho;
            c_[i] = std::max(0.f, rho / rhoRest_ - 1.f);
            gs_[i] = g * gradScale_;
        });
        // one local Gauss-Newton step per particle (Jacobi: reads x_, c_, gs_; writes xn_[i])
        forParts(n, [&](int i) {
            float H[6] = { 0, 0, 0, 0, 0, 0 }; // xx yy zz xy xz yz
            Vec3 g{ 0, 0, 0 };
            auto row = [&](Vec3 a, float c) {
                H[0] += a.x * a.x; H[1] += a.y * a.y; H[2] += a.z * a.z;
                H[3] += a.x * a.y; H[4] += a.x * a.z; H[5] += a.y * a.z;
                g = g + a * c;
            };
            if (c_[i] > 0.f) row(gs_[i], c_[i]);
            grid_.ForEachNeighbour(i, [&](int j, Vec3 d) {
                if (c_[j] <= 0.f) return;
                row(KernelGradW(d, dot(d, d)) * -gradScale_, c_[j]); // grad_xi C_j = (m / rho) grad_xi W
            });
            if (g.x == 0.f && g.y == 0.f && g.z == 0.f) { xn_[i] = x_[i]; return; }
            const float tr = H[0] + H[1] + H[2], dl = cfg_.lm * tr / 3.f + 1e-12f;
            const float a = H[0] + dl, b = H[1] + dl, c = H[2] + dl, xy = H[3], xz = H[4], yz = H[5];
            // inverse of the symmetric 3x3 by cofactors
            const float A = b * c - yz * yz, B = xz * yz - xy * c, C = xy * yz - b * xz;
            const float det = a * A + xy * B + xz * C;
            if (!(std::fabs(det) > 0.f)) { xn_[i] = x_[i]; return; }
            const float D = a * c - xz * xz, E = xy * xz - a * yz, F = a * b - xy * xy, inv = 1.f / det;
            const Vec3 dx{ (A * g.x + B * g.y + C * g.z) * inv, (B * g.x + D * g.y + E * g.z) * inv,
                           (C * g.x + E * g.y + F * g.z) * inv };
            xn_[i] = project(x_[i] - dx * cfg_.omega);
        });
        x_.swap(xn_); // xn_ now holds the iterate before this one
    }
    // velocities; the last iteration's correction is damped out of them
    const float inv = 1.f / dt;
    for (int i = 0; i < n; ++i)
        v_[i] = (x_[i] - x0_[i]) * inv - (x_[i] - xn_[i]) * (cfg_.lastDamp * inv);
    // the open east face: particles past it leave (stable compaction)
    int w = 0;
    for (int i = 0; i < n; ++i) {
        if (x_[i].x >= (float)dom_.nx) { ++removed_; continue; }
        if (w != i) { x_[w] = x_[i]; v_[w] = v_[i]; rho_[w] = rho_[i]; }
        ++w;
    }
    x_.resize(w); v_.resize(w); rho_.resize(w);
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
