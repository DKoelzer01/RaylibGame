// DIAG (#6504), measuring only, never to be merged: cure C, one pressure solve for all full cells of a closed voxel box.
// Test-only and standalone: the game's Cells (swe3d.h) are untouched, so the cases can be run side by side.
//
// Differences from Cells: no slot (a cell holds at most its capacity), no suction limit, no receiver rule. Speeds live on
// the faces, so the pressure's force and the water's transfer use the same speed (the energy bound needs that).
// Fills and transfers are whole um (mass exact); speeds and pressures are double (a real build needs fixed point).
//
// Per cell one unknown x: up to cap it is the new fill; over cap the cell is full and the rest is pressure. Between cap and
// cap + D the cell only stops the water falling onto it (from free fall to resting); q(x) is what its sides feel.
// Solve f + inflow(x) = min(x, cap) for all cells: red-black sweeps, Chebyshev over-relaxation, factors fixed by the box height.
#ifdef RAYLIBGAME_UNIT_TESTS
#include "jobsystem.h"
#include "swe3d.h"

#include <gtest/gtest.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <memory>
#include <vector>

namespace {

constexpr double kGr = 9.81;

class CBox {
public:
    int nx, ny, nz;
    double dx, cap;                          // m, um
    int maxSubUs = 25000, maxSweeps = 60;
    double tolUm = 200;                      // a sweep's largest leftover to stop at
    double manning = 0.03, cfl = 0.45;
    JobSystem* js = nullptr;
    // measurements
    int64_t subs = 0, sweepsAll = 0, capped = 0;
    int sweepsMost = 0;
    size_t cellsMost = 0;
    double msMost = 0, msAll = 0, overMost = 0;

    CBox(int x, int y, int z, int cellMm = 1000) : nx(x), ny(y), nz(z), dx(cellMm * 1e-3), cap(cellMm * 1e3) {
        st[0] = 1; st[1] = nx + 2; st[2] = (size_t)(nx + 2) * (ny + 2);
        n = st[2] * (nz + 2);
        sol.assign(n, 1); sup.assign(n, 0); air.assign(n, 0);
        f.assign(n, 0); q.assign(n, 0); X.assign(n, 0); D.assign(n, 0); fc.assign(n, 0);
        for (int a = 0; a < 3; ++a) {
            u[a].assign(n, 0); us[a].assign(n, 0); T[a].assign(n, 0); kap[a].assign(n, 0); wp[a].assign(n, 0); wm[a].assign(n, 0); C[a].assign(n, 0);
        }
        for (int k = 0; k < nz; ++k) for (int j = 0; j < ny; ++j) for (int i = 0; i < nx; ++i) sol[at(i, j, k)] = 0;
    }
    size_t at(int i, int j, int k) const { return (size_t)(k + 1) * st[2] + (size_t)(j + 1) * st[1] + i + 1; }
    void solid(int i, int j, int k, bool s) { sol[at(i, j, k)] = s; if (s) f[at(i, j, k)] = 0; }
    bool isSolid(int i, int j, int k) const { return sol[at(i, j, k)] != 0; }
    void fill(int i, int j, int k, int64_t um) { f[at(i, j, k)] = um; }
    double fillM(int i, int j, int k) const { return f[at(i, j, k)] * 1e-6; }
    double headM(int i, int j, int k) const { return k * dx + q[at(i, j, k)] * 1e-6; }   // of a supported cell
    double speed(int a, int i, int j, int k) const { return u[a][at(i, j, k)]; }           // behind face
    int64_t total() const { int64_t s = 0; for (int64_t v : f) s += v; return s; }
    void hydrostatic() {                                                                     // the first guess
        for (size_t c = n - st[2]; c-- > st[2];) q[c] = sol[c] ? 0 : f[c] < cap ? f[c] : cap + (sol[c + st[2]] ? 0 : q[c + st[2]]);
    }
    double energy() const {                                                                  // J / (kg/m3), per m2 of cell
        double e = 0;
        for (int k = 0; k < nz; ++k) for (int j = 0; j < ny; ++j) for (int i = 0; i < nx; ++i) {
            const size_t c = at(i, j, k);
            const double h = f[c] * 1e-6;
            e += kGr * h * (k * dx + h / 2);
            for (int a = 0; a < 3; ++a) e += (f[c] + f[c - st[a]]) * 0.5e-6 * u[a][c] * u[a][c] / 2;
        }
        return e;
    }
    uint64_t hash() const {
        uint64_t x = 1469598103934665603ull;
        auto mixIn = [&](const void* p, size_t bytes) { const uint8_t* b = (const uint8_t*)p; for (size_t i = 0; i < bytes; ++i) x = (x ^ b[i]) * 1099511628211ull; };
        mixIn(f.data(), n * 8); mixIn(q.data(), n * 8);
        for (int a = 0; a < 3; ++a) mixIn(u[a].data(), n * 8);
        return x;
    }
    void step(int64_t us_) {
        for (int64_t rem = us_; rem > 0;) {
            double v = 0;
            for (int a = 0; a < 3; ++a) for (double w : u[a]) v = std::max(v, std::fabs(w));
            int64_t lim = maxSubUs;
            if (v > 0) lim = std::min<int64_t>(lim, (int64_t)(cfl * maxSubUs / 25000.0 * dx / v * 1e6)); // halved dt halves this too
            lim = std::max<int64_t>(lim, 100);
            const int64_t parts = (rem + lim - 1) / lim, d = (rem + parts - 1) / parts;
            const auto t0 = std::chrono::steady_clock::now();
            substep(d * 1e-6);
            const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
            msMost = std::max(msMost, ms); msAll += ms;
            rem -= d;
        }
    }

private:
    size_t st[3], n;
    std::vector<uint8_t> sol, sup, air;
    std::vector<int64_t> f, T[3];
    std::vector<double> q, X, D, fc, u[3], us[3], kap[3], wp[3], wm[3], C[3];
    std::vector<size_t> list[2];
    double G = 0, tau = 0;                   // speed per um of head, transfer (um) per speed

    template <class F> void par(size_t m, F&& fn) {
        const int parts = js && m > 256 ? (int)js->threadCount() + 1 : 1;
        if (parts == 1) { fn((size_t)0, m, 0); return; }
        ParallelParts(*js, parts, [&](int p) { fn(m * p / parts, m * (p + 1) / parts, p); }, 0.0f, JobTag::Fluid);
    }
    bool shut(int a, size_t c) const { return sol[c] || sol[c - st[a]]; }

    double qOf(size_t c, double x) const { return x <= cap ? x : std::max(cap, x - D[c]); }
    double side(size_t c, double qc) const { return sup[c] ? qc : std::max(0.0, qc - cap); }       // falling water: no head
    // The face speeds and transfers from the two cells' unknowns; dT: the transfer's slope against (behind's x, ahead's x)
    double sideT(int a, size_t c, double qb, double qc, double& v) const {
        v = us[a][c] + kap[a][c] * G * (qb - qc);
        return v * tau * (v > 0 ? wp[a][c] : wm[a][c]);
    }
    static constexpr double kRamp = 10000;   // a cell that has just filled passes its water on over 10 mm of head
    bool ramped(size_t t) const { return f[t] == 0 || f[t - st[2]] < cap - 20000; }
    double vertT(size_t t, double xb, double qt, double& v, double& sb, double& stt) const {
        const double k = kap[2][t], w = f[t] > 0 ? 1 : 0;
        const double pt = w == 0 ? qt : sup[t] ? qt - fc[t] : std::max(0.0, qt - cap);
        v = us[2][t] + G * (-cap * w + k * (std::max(0.0, xb - cap) - pt));
        const double ka = k * G * tau;
        if (v <= 0) { sb = xb > cap ? ka * wm[2][t] : 0; stt = w != 0 && !sup[t] && qt <= cap ? 0 : ka * wm[2][t]; return v * tau * wm[2][t]; }
        double r = 1, dr = 0;
        if (ramped(t)) { r = std::max(0.0, std::min(1.0, (xb - cap) / kRamp)); dr = r > 0 && r < 1 ? v * tau / kRamp : 0; }
        sb = (xb > cap ? ka * r : 0) + dr; stt = w != 0 && !sup[t] && qt <= cap ? 0 : ka * r;
        return v * tau * r;
    }
    // f + inflow(x) - min(x, cap), and its slope (<= 0)
    double left(size_t c, double x, double& slope) const {
        const double qc = qOf(c, x), sc = side(c, qc);
        const bool flat = x > cap && x < cap + D[c];
        const double dq = flat ? 0 : 1, ds = sup[c] ? dq : (x > cap + D[c] ? 1 : 0);
        double r = (double)f[c] - std::min(x, cap), v, sb, stt;
        slope = x < cap ? -1 : 0;
        for (int a = 0; a < 2; ++a) {
            const size_t e = c + st[a], b = c - st[a];
            if (!sol[b]) { r += sideT(a, c, side(b, q[b]), sc, v); slope -= ds * kap[a][c] * G * tau * (v > 0 ? wp[a][c] : wm[a][c]); }
            if (!sol[e]) { r -= sideT(a, e, sc, side(e, q[e]), v); slope -= ds * kap[a][e] * G * tau * (v > 0 ? wp[a][e] : wm[a][e]); }
        }
        if (!sol[c - st[2]]) { r += vertT(c, X[c - st[2]], qc, v, sb, stt); slope -= dq * stt; }
        if (!sol[c + st[2]]) { r -= vertT(c + st[2], x, q[c + st[2]], v, sb, stt); slope -= sb; }
        return r;
    }
    double relax(size_t c, double omega) {   // one cell; returns what was left over before
        const double x0 = X[c], bp[4] = { 0, cap, cap + kRamp, cap + D[c] };
        double x = x0, sl, first = 0;
        for (int it = 0; it < 10; ++it) {
            const double r = left(c, x, sl);
            if (it == 0) first = x <= 0 && r < 0 ? 0 : std::fabs(r);
            if (std::fabs(r) < 1e-3 || (x <= 0 && r < 0)) break;
            double to = sl < -1e-9 ? x - r / sl : r > 0 ? 1e18 : -1e18, stop = r > 0 ? 1e18 : 0;
            for (double b : bp) {
                if (r > 0 && b >= x && b < stop) stop = b;
                if (r < 0 && b <= x && b > stop) stop = b;
            }
            if (r > 0 && to > stop) to = stop + 1e-3;
            if (r < 0 && to < stop) to = std::max(0.0, stop - 1e-3);
            if (to > 1e17) break;                                      // shut in on all sides
            x = to;
        }
        const double top = cap + D[c];
        if (x0 > top && x > top) x = std::max(top, x0 + omega * (x - x0));
        X[c] = x; q[c] = qOf(c, x);
        return first;
    }

    void substep(double dt) {
        const double M = 1e-6;
        G = kGr * dt / dx * M; tau = dt / dx * cap;
        // momentum with the last transfers is already in us/u (advect at the end); now support, friction, face weights
        for (size_t c = st[2]; c < n - st[2]; ++c) {
            if (sol[c]) continue;
            const size_t b = c - st[2];
            sup[c] = sol[b] || (sup[b] && f[b] >= 0.95 * cap);
            air[c] = !sup[c] && (!sup[b] || f[b] < cap / 2);
            fc[c] = std::min<double>((double)f[c], cap);
        }
        par(n - 2 * st[2], [&](size_t lo, size_t hi, int) {
            for (size_t c = lo + st[2]; c < hi + st[2]; ++c)
                for (int a = 0; a < 3; ++a) {
                    const size_t b = c - st[a];
                    double& v = us[a][c];
                    kap[a][c] = wp[a][c] = wm[a][c] = 0;
                    if (shut(a, c) || (f[b] == 0 && f[c] == 0)) { v = 0; if (a < 2 || shut(a, c)) continue; }
                    else v = u[a][c];
                    if (v != 0 && manning > 0 && (sup[b] || sup[c])) {
                        double wall = 0, wet = 0;
                        for (size_t e : { b, c }) {
                            const double h = fc[e] / cap;
                            wet += h;
                            if (h > 0) wall += (sol[e - st[2]] ? 1 : 0) + (h >= 1 && sol[e + st[2]] ? 1 : 0) + h * (sol[e - 1] + sol[e + 1] + sol[e - st[1]] + sol[e + st[1]]);
                        }
                        if (wall > 0) v /= 1 + kGr * dt * manning * manning * std::fabs(v) / std::pow(wet / wall * dx, 4.0 / 3);
                    }
                    if (a == 2) {
                        const double h = fc[c] / cap;
                        if (f[c] == 0 && f[b] < cap) v = sup[b] ? std::max(0.0, std::min(v, std::max(0.0, u[2][b]))) : v;
                        kap[2][c] = 2 / (1 + h); wp[2][c] = 1; wm[2][c] = f[c] == 0 ? 0 : sup[c] ? 1 : h;
                    } else {
                        const double hb = fc[b] / cap, hc = fc[c] / cap;
                        wp[a][c] = air[b] ? 0 : hb; wm[a][c] = air[c] ? 0 : hc;
                        double w = v + G * (side(b, q[b]) - side(c, q[c])) > 0 ? wp[a][c] : wm[a][c];
                        if (w == 0) w = std::max(wp[a][c], wm[a][c]);
                        kap[a][c] = std::min(2.0, 2 * w / (hb + hc));
                    }
                }
        });
        list[0].clear(); list[1].clear();
        for (int k = 0; k < nz; ++k) for (int j = 0; j < ny; ++j) for (int i = 0; i < nx; ++i) {
            const size_t c = at(i, j, k), t = c + st[2];
            if (sol[c]) continue;
            D[c] = sol[t] || f[t] == 0 ? 0 : std::max(0.0, cap / kap[2][t] - fc[t]);
            const bool full = f[c] >= cap - 1000;
            q[c] = full ? std::max(q[c], cap) : (double)f[c];
            X[c] = q[c] > cap || (full && !sol[t] && f[t] > 0) ? q[c] + D[c] : q[c];
            bool on = f[c] > 0;
            for (int a = 0; a < 3 && !on; ++a) on = f[c - st[a]] > 0 || f[c + st[a]] > 0;
            if (on) list[(i + j + k) & 1].push_back(c);
        }
        cellsMost = std::max(cellsMost, list[0].size() + list[1].size());
        const double rho = std::cos(3.14159265358979 / (2 * nz + 1)), rho2 = rho * rho;
        double omega = 1;
        int s = 0;
        for (; s < maxSweeps;) {
            double worst = 0;
            for (int col = 0; col < 2; ++col) {
                double w[64] = {};
                par(list[col].size(), [&](size_t lo, size_t hi, int p) {
                    double m = 0;
                    for (size_t i = lo; i < hi; ++i) m = std::max(m, relax(list[col][i], omega));
                    w[p & 63] = m;
                });
                for (double m : w) worst = std::max(worst, m);
                omega = s == 0 && col == 0 ? 1 / (1 - rho2 / 2) : 1 / (1 - rho2 * omega / 4);
            }
            ++s;
            if (worst <= tolUm) break;
            if (s == maxSweeps) ++capped;
        }
        ++subs; sweepsAll += s; sweepsMost = std::max(sweepsMost, s);

        // the faces' speeds and whole-um transfers; a cell never gives more than it holds
        par(n - 2 * st[2], [&](size_t lo, size_t hi, int) {
            for (size_t c = lo + st[2]; c < hi + st[2]; ++c)
                for (int a = 0; a < 3; ++a) {
                    const size_t b = c - st[a];
                    double v = 0, t = 0, x1, x2;
                    if (!shut(a, c) && (f[b] > 0 || f[c] > 0)) t = a < 2 ? sideT(a, c, side(b, q[b]), side(c, q[c]), v) : vertT(c, X[b], q[c], v, x1, x2);
                    us[a][c] = v; T[a][c] = std::llround(t);
                }
        });
        for (size_t c = st[2]; c < n - st[2]; ++c) {
            if (sol[c]) continue;
            int64_t out = 0;
            for (int a = 0; a < 3; ++a) out += std::max<int64_t>(0, -T[a][c]) + std::max<int64_t>(0, T[a][c + st[a]]);
            if (out <= f[c]) continue;
            for (int a = 0; a < 3; ++a) {
                if (T[a][c] < 0) T[a][c] = T[a][c] * f[c] / out;
                if (T[a][c + st[a]] > 0) T[a][c + st[a]] = T[a][c + st[a]] * f[c] / out;
            }
        }
        advect();
    }

    // Each face's water (half of both its cells) moves with the mean transfers of those cells, so its mass is exact. Where the
    // flow speeds up along its way the carried speed is centred less the share that keeps the energy sum (theta = the Courant
    // number); where it slows, the donor's. Speeding up through a mouth costs no head, a sudden stop costs all of it.
    void advect() {
        auto flux = [&](int a, int d, size_t c) {                      // between face a of c and face a of c + st[d], um
            return d == a ? 0.5 * (T[a][c] + T[a][c + st[a]]) : 0.5 * (T[d][c - st[a] + st[d]] + T[d][c + st[d]]);
        };
        auto newF = [&](size_t c) { double s = (double)f[c]; for (int a = 0; a < 3; ++a) s += (double)(T[a][c] - T[a][c + st[a]]); return s; };
        const size_t lo0 = st[2], m = n - 2 * st[2];
        std::vector<double>& nf = fc;                                  // remade at the next substep
        par(m, [&](size_t lo, size_t hi, int) { for (size_t c = lo + lo0; c < hi + lo0; ++c) nf[c] = sol[c] ? 0 : newF(c); });
        par(m, [&](size_t lo, size_t hi, int) {
            for (size_t c = lo + lo0; c < hi + lo0; ++c)
                for (int a = 0; a < 3; ++a) {
                    if (shut(a, c)) { C[a][c] = 0; continue; }
                    double in = 0, out = 0;
                    for (int d = 0; d < 3; ++d) {
                        const double p = flux(a, d, c), o = flux(a, d, c - st[d]);
                        in += std::max(0.0, o) + std::max(0.0, -p); out += std::max(0.0, p) + std::max(0.0, -o);
                    }
                    const double mass = (nf[c] + nf[c - st[a]]) / 2;
                    C[a][c] = mass > 0 ? std::min(1.0, std::max(in, out) / mass) : 1;
                }
        });
        par(m, [&](size_t lo, size_t hi, int) {
            for (size_t c = lo + lo0; c < hi + lo0; ++c)
                for (int a = 0; a < 3; ++a) {
                    const double mass = (nf[c] + nf[c - st[a]]) / 2;
                    if (shut(a, c) || mass <= 0) { u[a][c] = 0; continue; }
                    auto carried = [&](size_t l, int d) {                // momentum through that interface, + ahead
                        const size_t r = l + st[d];
                        const double F = flux(a, d, l);
                        if (F == 0) return 0.0;
                        const double ud = F > 0 ? us[a][l] : us[a][r], ur = F > 0 ? us[a][r] : us[a][l];
                        if (ud * ur < 0 || std::fabs(ur) <= std::fabs(ud)) return F * ud;
                        const double th = std::max(C[a][l], C[a][r]);
                        return F * 0.5 * ((1 + th) * ud + (1 - th) * ur);
                    };
                    double p = us[a][c] * (double)(f[c] + f[c - st[a]]) / 2;
                    for (int d = 0; d < 3; ++d) p += carried(c - st[d], d) - carried(c, d);
                    u[a][c] = p / mass;
                }
        });
        for (size_t c = lo0; c < n - lo0; ++c)
            if (!sol[c]) { f[c] = (int64_t)nf[c]; overMost = std::max(overMost, nf[c] - cap); }
    }
};

struct Jet { double gain, vmax, tunnel, lake, spread, peak; uint64_t hash; int64_t massErr; };

// Case 1: 29 m lake, 20 columns, a plug, a dead-end tunnel of 10 cells (the opened plug is one) (Swe3Receiver.DeadEndJetStaysNearLakeLevel).
Jet RunJet(int subUs, JobSystem* js, const char* name, int sweeps = 60, double tolUm = 200) {
    const int R = 20, L = 10, nz = 34;
    CBox c(R + L, 1, nz);
    c.maxSubUs = subUs; c.js = js; c.maxSweeps = sweeps; c.tolUm = tolUm;
    for (int x = R; x < R + L; ++x) for (int k = 1; k < nz; ++k) c.solid(x, 0, k, true);
    c.solid(R, 0, 0, true);
    for (int x = 0; x < R; ++x) for (int k = 0; k < 29; ++k) c.fill(x, 0, k, 1000000);
    c.hydrostatic();
    for (int s = 0; s < 200; ++s) c.step(25000);
    const double eRest = c.energy();
    const int64_t m0 = c.total();
    c.solid(R, 0, 0, false);
    const double e0 = c.energy();
    Jet r{ 0, 0, 0, 0, 0, 0, 0, 0 };
    double most = e0;
    for (int s = 0; s < 1600; ++s) {
        c.step(25000);
        const double e = c.energy();
        most = std::max(most, e);
        double v = 0, h = 0;
        for (int x = R; x < R + L; ++x) { v = std::max(v, std::fabs(c.speed(0, x, 0, 0))); h = std::max(h, c.headM(x, 0, 0)); }
        r.vmax = std::max(r.vmax, v); r.peak = std::max(r.peak, h);
        if (s >= 1200) r.tunnel += c.headM(R + L - 1, 0, 0) / 400;      // the last 10 s
        if (s < 40 ? s % 4 == 3 : (s + 1) % 200 == 0)
            std::printf("[ C ] %s t %.2f s: energy %+.4f %%, tunnel speed %.2f m/s, dead end head %.3f m\n", name, (s + 1) * 0.025, 100 * (e / e0 - 1), v, c.headM(R + L - 1, 0, 0));
    }
    double lo = 1e9, hi = 0;
    for (int x = 0; x < R; ++x) {
        double h = 0;
        for (int k = 0; k < nz; ++k) h += c.fillM(x, 0, k);
        r.lake += h / R; lo = std::min(lo, h); hi = std::max(hi, h);
    }
    r.spread = hi - lo; r.gain = 100 * (most / e0 - 1); r.hash = c.hash(); r.massErr = c.total() - m0;
    std::printf("[ C ] %s: energy gain %.4f %% (rest %.3f), jet %.2f m/s, dead end head, last 10 s mean %.5f m, peak %.1f m, lake mean %.5f m, end spread %.5f m, mass error %lld um\n",
                name, r.gain, eRest, r.vmax, r.tunnel, r.peak, r.lake, r.spread, (long long)r.massErr);
    std::printf("[ C ] %s: substeps %lld, sweeps mean %.1f most %d, stopped at the sweep limit %lld times, cells solved %zu, ms per substep mean %.3f most %.3f, most over capacity %.0f um, hash %016llx\n",
                name, (long long)c.subs, (double)c.sweepsAll / c.subs, c.sweepsMost, (long long)c.capped, c.cellsMost, c.msAll / c.subs, c.msMost, c.overMost, (unsigned long long)r.hash);
    std::fflush(stdout);
    return r;
}

TEST(Swe3C, Case1DeadEndJet) {
    const Jet a = RunJet(25000, nullptr, "dt, serial");
    JobSystem j1(1), j4(4);
    const Jet t1 = RunJet(25000, &j1, "dt, 1 thread"), t4 = RunJet(25000, &j4, "dt, 4 threads");
    const Jet h = RunJet(12500, nullptr, "dt/2, serial");
    for (const Jet* r : { &a, &h }) {
        EXPECT_EQ(r->massErr, 0);
        EXPECT_LT(r->gain, 0.1);
        EXPECT_GE(r->vmax, 20.0);
        EXPECT_NEAR(r->tunnel, 28.50, 0.001);                          // 20 * 29 - 10 = 570 m3 over 20 columns
        EXPECT_NEAR(r->lake, 28.50, 0.001);
    }
    EXPECT_EQ(a.hash, t1.hash);
    EXPECT_EQ(a.hash, t4.hash);
    EXPECT_NEAR(h.vmax / a.vmax, 1.0, 0.1);
}

// The same case and scheme with the sweeps run out: is the jet's speed the solver's leftover or the scheme's?
TEST(Swe3C, Case1Converged) {
    RunJet(25000, nullptr, "dt, converged", 20000, 1);
    RunJet(12500, nullptr, "dt/2, converged", 20000, 1);
}

} // namespace
#endif
