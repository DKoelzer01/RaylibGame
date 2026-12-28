// (#6504 step 3) DIAG: checks and times the coarse-level pressure solver (src/engine/swe3d_coarse.h) against converged sweeps.
//   coarsebench [--dumps <folder>] [--repeat N] [--threads 4] [--depths] [--tol um] [--inner x] [--over x] [--cycles n] [--nosplit]
// Dumps (dump0.bin ..: a closed box's state before a substep, coordinator-7's CBox::save) stay on the machine; without them
// only the built cases run. The first part turns such a state into cure C's system, by the rule of the note
// 2026-12-27-c-flip-6504.md: support, friction and weights once, then at most 3 rounds of solve and decide.
#include "swe3d_coarse.h"
#include "jobsystem.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <map>
#include <string>
#include <vector>

namespace {
constexpr double kGr = 9.81;
double NowMs() { return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

struct State {
    int nx = 0, ny = 0, nz = 0; size_t st[3] = {}, n = 0;
    double dt = 0.025, dx = 1, cap = 1e6;
    std::vector<uint8_t> sol, own; std::vector<double> sh, cc, q, u[3]; std::vector<int64_t> f;
    void size(int x, int y, int z) {
        nx = x; ny = y; nz = z; st[0] = 1; st[1] = nx + 2; st[2] = (size_t)(nx + 2) * (ny + 2); n = st[2] * (nz + 2);
        sol.assign(n, 1); own.assign(n, 0); sh.assign(n, 0); cc.assign(n, cap); q.assign(n, 0); f.assign(n, 0); for (auto& v : u) v.assign(n, 0);
    }
    size_t at(int i, int j, int k) const { return (size_t)(k + 1) * st[2] + (size_t)(j + 1) * st[1] + i + 1; }
    void hydrostatic() { for (size_t c = n - st[2]; c-- > st[2];) q[c] = sol[c] ? 0 : (double)f[c] < cc[c] ? sh[c] + (double)f[c] : cap + (sol[c + st[2]] ? 0 : q[c + st[2]]); }
    bool read(const char* path) {
        FILE* o = std::fopen(path, "rb"); if (!o) return false;
        int d[3]; bool ok = std::fread(d, sizeof d, 1, o) == 1 && std::fread(&dt, 8, 1, o) == 1;
        if (ok) {
            size(d[0], d[1], d[2]);
            std::vector<double> skip(n);
            auto get = [&](void* p, size_t b) { ok = ok && std::fread(p, 1, b, o) == b; };
            get(sol.data(), n); get(sh.data(), n * 8); get(cc.data(), n * 8); get(f.data(), n * 8); get(q.data(), n * 8);
            for (auto& v : u) { get(v.data(), n * 8); for (int t = 0; t < 3; ++t) get(skip.data(), n * 8); }
            get(own.data(), n); ok = ok && std::fgetc(o) == EOF;
        }
        std::fclose(o); return ok;
    }
};

// One substep's system and the decisions between its rounds
struct Substep {
    const State& s; size_t n; const size_t* st;
    double G, tau, cap; bool wetSide = true;
    std::vector<double> us[3], kap[3], wp[3], wm[3], fc, q, D, off, fad, shr;
    std::vector<uint8_t> sup, air, pc, dec, gate;
    swe::CoarseSystem y;
    bool shut(int a, size_t c) const { return s.sol[c] || s.sol[c - st[a]]; }
    double side(size_t c, double v) const { return sup[c] ? v : std::max(0.0, v - cap); }
    double zb(int a, size_t c) const { return std::max(s.sh[c], s.sh[c - st[a]]); }
    bool bare(size_t t) const { const size_t b = t - st[2]; return !s.sol[t] && !s.sol[b] && s.f[t] == 0 && !sup[t] && s.f[b] > 0 && !sup[b]; }
    double pull(size_t t) const { const size_t b = t - st[2]; if (!sup[t] && (s.f[b] == 0 || !sup[b])) return s.f[t] > 0 ? 1 : 0; return s.f[t] > 0 ? 2 * fc[t] / (fc[b] + fc[t]) : 0; }
    double shift(size_t t) const { return s.f[t] > 0 && !sup[t] ? G * cap * pull(t) / 2 * fad[t] : 0; }
    double freeS(size_t t) const { if (bare(t)) { const size_t b = t - st[2]; return us[2][b] - G * cap * pull(b); } return us[2][t] - G * cap * pull(t) + shift(t); }
    double felt(size_t c) const { return !sup[c] ? 0 : dec[c] ? cap : s.sh[c] + fc[c]; }
    double pTop(size_t b) const { return y.lvl[b] ? std::max(0.0, y.Y[b] - cap) : y.Y[b]; }
    double faceT(int a, size_t c) const { const size_t b = c - st[a]; const double v = y.s0[a][c] + y.g[a][c] * ((a == 2 ? pTop(b) : y.Y[b]) - y.Y[c]); return v * (v > 0 ? y.up[a][c] : y.dn[a][c]); }

    explicit Substep(const State& s_) : s(s_), n(s_.n), st(s_.st), cap(s_.cap) {
        const double dt = s.dt; G = kGr * dt / s.dx * 1e-6; tau = dt / s.dx * cap;
        sup.assign(n, 0); air = pc = dec = gate = sup; fc.assign(n, 0); q = s.q; D = off = fc; fad.assign(n, 1); shr = fad;
        for (int a = 0; a < 3; ++a) { us[a] = s.u[a]; kap[a].assign(n, 0); wp[a] = wm[a] = kap[a]; }
        for (size_t c = st[2]; c < n - st[2]; ++c) if (!s.sol[c]) {
            const size_t b = c - st[2];
            sup[c] = s.sol[b] || (sup[b] && (double)s.f[b] >= 0.95 * s.cc[b]);
            air[c] = !sup[c] && (!sup[b] || (double)s.f[b] < s.cc[b] / 2);
            fc[c] = std::min((double)s.f[c], s.cc[c]);
            pc[c] = !sup[c] && s.f[c] > 0 && s.f[c] < 1000;
        }
        for (size_t c = st[2]; c < n - st[2]; ++c) for (int a = 0; a < 3; ++a) {
            const size_t b = c - st[a]; double& v = us[a][c];
            if (shut(a, c) || (s.f[b] == 0 && s.f[c] == 0)) { v = 0; if (a < 2 || shut(a, c)) continue; }
            if (v != 0 && (sup[b] || sup[c])) {
                double wall = 0, wet = 0;
                for (size_t e : { b, c }) {
                    const double h = fc[e] / cap; wet += h;
                    if (h > 0) wall += (s.sol[e - st[2]] ? 1 : 0) + (fc[e] + s.sh[e] >= cap && s.sol[e + st[2]] ? 1 : 0) + h * (s.sol[e - 1] + s.sol[e + 1] + s.sol[e - st[1]] + s.sol[e + st[1]]);
                }
                if (wall > 0) v /= 1 + kGr * dt * 0.03 * 0.03 * std::fabs(v) / std::pow(wet / wall * s.dx, 4.0 / 3);
            }
            if (a == 2) {
                const double h = fc[c] / cap;
                if (s.f[c] == 0 && (double)s.f[b] < s.cc[b]) v = sup[b] ? std::max(0.0, std::min(v, std::max(0.0, s.u[2][b]))) : v;
                kap[2][c] = 2 / (1 + h); wp[2][c] = pc[b] ? 0 : 1; wm[2][c] = s.f[c] == 0 || pc[c] ? 0 : sup[c] ? 1 : h;
            } else {
                const double hb = fc[b] / cap, hc = fc[c] / cap, z = zb(a, c);
                wp[a][c] = air[b] || pc[b] ? 0 : std::max(0.0, s.sh[b] + fc[b] - z) / cap; wm[a][c] = air[c] || pc[c] ? 0 : std::max(0.0, s.sh[c] + fc[c] - z) / cap;
                double w = v + G * (std::max(side(b, q[b]), z) - std::max(side(c, q[c]), z)) > 0 ? wp[a][c] : wm[a][c];
                if (w == 0) w = std::max(wp[a][c], wm[a][c]);
                kap[a][c] = std::min(2.0, 2 * w / (hb + hc));
            }
        }
        y.nx = s.nx; y.ny = s.ny; y.nz = s.nz; y.cap = cap; y.on.assign(n, 0); y.lvl = y.on; y.Y.assign(n, 0); y.f = y.Y; y.cc = s.cc; y.sh = s.sh;
        for (size_t c = 0; c < n; ++c) y.f[c] = (double)s.f[c];
        for (int a = 0; a < 3; ++a) y.s0[a] = y.g[a] = y.up[a] = y.dn[a] = std::vector<double>(n, 0);
        // heads to start from: in memory order, as the prototype (a side face above read the old ones)
        for (size_t c = st[2]; c < n - st[2]; ++c) if (!s.sol[c]) {
            const size_t t = c + st[2];
            D[c] = s.sol[t] || s.f[t] == 0 || pc[t] ? 0 : std::max(0.0, cap * pull(t) / kap[2][t] - fc[t]);
            q[c] = (double)s.f[c] >= s.cc[c] - 1000 ? std::max(q[c], cap) : s.sh[c] + (double)s.f[c];
            bool on = s.f[c] > 0;
            for (int a = 0; a < 3 && !on; ++a) on = s.f[c - st[a]] > 0 || s.f[c + st[a]] > 0;
            y.on[c] = on;
        }
        for (size_t c = st[2]; c < n - st[2]; ++c) if (!s.sol[c]) {
            const size_t t = c + st[2]; const double have = s.sh[c] + fc[c];
            bool level = sup[c] && (s.sol[t] || s.f[t] == 0 || pc[t]);
            for (int a = 0; a < 2 && level; ++a) for (size_t e : { c, c + st[a] }) if (!shut(a, e) && kap[a][e] > 0 && have < zb(a, e)) level = false;
            const bool full = (double)s.f[c] >= s.cc[c] - 1000;
            y.lvl[c] = level; dec[c] = full; y.Y[c] = level ? q[c] : full ? std::max(0.0, q[c] - cap) : 0;
            if (!s.sol[t] && freeS(t) > 0 && !pc[c] && (s.f[t] == 0 || pc[t] || (double)s.f[c] < s.cc[c] - 20000)) gate[t] = 1;
            if (full && q[c] > cap && sup[c] && !s.sol[t] && sup[t]) off[t] = D[c];
        }
    }
    void faces() {
        for (size_t c = st[2]; c < n - st[2]; ++c) for (int a = 0; a < 3; ++a) {
            if (shut(a, c)) continue;
            const size_t b = c - st[a]; const double g = kap[a][c] * G;
            y.g[a][c] = g; y.up[a][c] = tau * wp[a][c] * (a == 2 ? shr[c] : 1); y.dn[a][c] = tau * wm[a][c];
            if (a < 2) { const double z = zb(a, c); y.s0[a][c] = us[a][c] + g * ((y.lvl[b] ? 0 : std::max(felt(b), z)) - (y.lvl[c] ? 0 : std::max(felt(c), z))); }
            else { const double own = y.lvl[c] ? -(s.sh[c] + fc[c]) : sup[c] && dec[c] ? cap - fc[c] : 0; y.s0[2][c] = (gate[c] == 1 ? std::min(0.0, freeS(c)) : freeS(c)) + g * (off[c] - own); }
        }
    }
    int decide() {
        int changed = 0;
        for (size_t t = 2 * st[2]; t < n - st[2]; ++t) {
            const size_t b = t - st[2];
            if (shut(2, t) || (!y.on[t] && !y.on[b])) continue;
            const double pb = pTop(b), pt = y.lvl[t] ? 0 : y.Y[t];
            if (s.f[t] > 0 && !sup[t]) { const double nf = std::max(0.0, 1 - (pb + off[t] + pt) / cap); if (nf < fad[t] - 1e-6) { ++changed; fad[t] = nf; } }
            if (gate[t] && pb > 0) {
                const double T = faceT(2, t), fr = freeS(t), sh_ = fr > 0 ? std::min(1.0, T / (fr * tau)) : 1;
                if (T > 0 && (gate[t] == 1 || sh_ > shr[t] + 1e-6)) {
                    ++changed; shr[t] = gate[t] == 1 ? sh_ : std::max(shr[t], sh_); gate[t] = 2;
                    if (y.lvl[b]) { y.Y[b] = std::max(0.0, y.Y[b] - cap); y.lvl[b] = 0; }
                    dec[b] = 1;
                }
            }
            if (D[b] > 0 && pb > 0) { const double no = std::min(D[b], pb + off[t]); if (no > off[t] + 1) { ++changed; y.Y[b] = std::max(0.0, y.Y[b] - (no - off[t])); off[t] = no; } }
        }
        for (size_t c = 0; c < n; ++c) if (y.on[c] && !y.lvl[c] && !dec[c] && sup[c] && y.Y[c] > 0 && s.sh[c] + fc[c] < cap) { ++changed; dec[c] = 1; }
        return changed;
    }
};

long double Minimised(const swe::CoarseSystem& s) {
    long double v = 0;
    for (size_t c = 0; c < s.size(); ++c) if (s.on[c]) {
        if (s.lvl[c]) { const long double y = s.Y[c] - s.sh[c], r = s.cc[c]; v += (y < r ? y * y / 2 : r * r / 2 + r * (y - r)) - (long double)s.f[c] * y; }
        else v += ((long double)s.cc[c] - s.f[c]) * s.Y[c];
        for (int a = 0; a < 3; ++a) for (size_t e : { c, c + s.stride(a) }) {
            const size_t b = e - s.stride(a), o = e == c ? b : e;
            if (s.g[a][e] <= 0 || (s.on[o] && o < c)) continue;
            const long double w = s.s0[a][e] + s.g[a][e] * ((a == 2 && s.lvl[b] ? std::max(0.0, s.Y[b] - s.cap) : s.Y[b]) - s.Y[e]);
            v += w * w * (w > 0 ? s.up[a][e] : s.dn[a][e]) / (2 * s.g[a][e]);
        }
    }
    return v;
}
struct Diff { double water = 0, head = 0; int state = 0; double stateHead = 0; };
// water: the worst difference of a face's transfer or of what a cell ends up holding, um
Diff Compare(const swe::CoarseSystem& p, const swe::CoarseSystem& q) {
    Diff d;
    auto T = [](const swe::CoarseSystem& s, int a, size_t c) {
        const size_t b = c - s.stride(a); const double v = s.s0[a][c] + s.g[a][c] * ((a == 2 && s.lvl[b] ? std::max(0.0, s.Y[b] - s.cap) : s.Y[b]) - s.Y[c]);
        return v * (v > 0 ? s.up[a][c] : s.dn[a][c]);
    };
    auto held = [&](const swe::CoarseSystem& s, size_t c) { double v = s.f[c]; for (int a = 0; a < 3; ++a) v += (s.g[a][c] > 0 ? T(s, a, c) : 0) - (s.g[a][c + s.stride(a)] > 0 ? T(s, a, c + s.stride(a)) : 0); return v; };
    for (size_t c = 0; c < p.size(); ++c) if (p.on[c]) {
        for (int a = 0; a < 3; ++a) if (p.g[a][c] > 0) d.water = std::max(d.water, std::fabs(T(p, a, c) - T(q, a, c)));
        d.water = std::max(d.water, std::fabs(held(p, c) - held(q, c)));
        const double h = std::fabs(p.Y[c] - q.Y[c]); d.head = std::max(d.head, h);
        const double brim = p.lvl[c] ? p.cap : 0;                                                    // full: under pressure
        if ((p.Y[c] > brim) != (q.Y[c] > brim)) { ++d.state; d.stateHead = std::max(d.stateHead, h); }
    }
    return d;
}

struct Opt { int repeat = 1, threads = 4; double tol = 0.3, stale = 0, inner = 0.05, over = 1.6; int cycles = 1, dare = 4; bool nosplit = false; std::string dumps, only, systems; bool ticks = false; double loose = 3;   // 10 um was too loose: mine2 ended 3.2 um off
    bool trace = false, depths = false, ref = true; } opt;
struct Total { double one = 0, many = 0, setup = 0; int rounds = 0, bad = 0; };

void RunCase(const std::string& name, const State& st, Total& all, Total* again = nullptr) {
    if (!opt.only.empty() && name != opt.only) return;
    Substep b(st);
    swe::CoarseSolver s1, sn, rs; static JobSystem js(3); auto onTeam = [&](swe::CoarseSolver& v, int threads, auto&& fn) { swe::CoarseBoxes(&js, threads, { &v.team }, [&](int) { fn(); }); };
    for (auto* s : { &s1, &sn }) { s->over = opt.over; s->inner = opt.inner; s->cycleTimes = opt.cycles; s->splitBlocks = !opt.nosplit; s->stale = opt.stale; s->dare = opt.dare; }
    s1.trace = opt.trace; double ms1 = 0, msN = 0, msSet = 0;
    for (int round = 0; round < 3; ++round) {
        b.faces();
        const swe::CoarseSystem start = b.y;
        double best[2] = { 1e9, 1e9 }, load[2] = { 1e9, 1e9 }, fresh[2] = { 1e9, 1e9 }, set = 1e9; swe::CoarseStats r1, rn; swe::CoarseSystem y1, yn;
        for (int t = 0; t < opt.repeat; ++t) for (int w = 0; w < 2; ++w) {
            swe::CoarseSolver& s = w ? sn : s1; swe::CoarseSystem& y = w ? yn : y1; swe::CoarseStats& r = w ? rn : r1;
            y = start; const double t0 = NowMs(); if (round == 0) s.setup(y); const double t1 = NowMs();   // one set-up a substep: the cells stay the same between rounds
            onTeam(s, w ? opt.threads : 1, [&] { r = s.solve(y, opt.tol); });
            set = std::min(set, t1 - t0); best[w] = std::min(best[w], r.solveMs); load[w] = std::min(load[w], r.loadMs); fresh[w] = std::min(fresh[w], r.refreshMs);
        }
        const bool same = std::memcmp(y1.Y.data(), yn.Y.data(), y1.Y.size() * 8) == 0;
        std::printf("%-10s r%d %6zu cells %5zu blocks %d levels | steps %2d cg %3d half %d dared %d back %d gs %d left %.3f %s | set-up %.2f ms, 1 thr: load %.2f solve %.2f (slopes %.2f, sums %d times, linear %.2f, check %.2f), %d thr: load %.2f solve %.2f ms | bits %s", name.c_str(), round + 1,
                    r1.cells, r1.coarse, r1.levels, r1.steps, r1.rounds, r1.halvings, r1.dares, r1.backs, r1.sweeps, r1.left, r1.ok ? "ok" : "NOT CONVERGED", set, load[0], best[0], fresh[0], r1.refreshes, r1.linearMs, r1.checkMs, opt.threads, load[1], best[1], same ? "same" : "DIFFER");
        ms1 += best[0] + load[0]; msN += best[1] + load[1]; msSet += set; all.rounds += r1.rounds; if (!r1.ok || !same) ++all.bad;
        if (opt.ref) {
            swe::CoarseSystem a = start, c = start; double left, l2; if (round == 0) rs.setup(a); const double t0 = NowMs();
            int n1 = 0, n2 = 0; onTeam(rs, 4, [&] { n1 = rs.sweep(a, 1, 200000, true, left); }); const double t1 = NowMs();
            c = a; onTeam(rs, 4, [&] { n2 = rs.sweep(c, 2e-3, 400000, true, l2); });
            const Diff d = Compare(y1, c), e = Compare(a, c); const long double J0 = Minimised(start), J1 = Minimised(y1), Ja = Minimised(a), Jc = Minimised(c);
            std::printf(" | sweeps %d (%.1f ms, 4 thr), to %.3f um %d more; water differs %.4f um (the 1 um sweeps: %.4f), head %.3f um, other state %d cells (by at most %.4f um); function start %.6Lf, minus the 1 um sweeps' %.3Lg, minus the fine sweeps' %.3Lg", n1, t1 - t0, l2, n2, d.water, e.water, d.head, d.state, d.stateHead, J0, J1 - Ja, J1 - Jc);
        }
        std::printf("\n"); std::fflush(stdout);
        b.y.Y = y1.Y;
        if (round == 2 || b.decide() == 0) break;
    }
    std::printf("%-10s ALL ROUNDS: 1 thread %.2f ms, %d threads %.2f ms, set-up %.2f ms\n", name.c_str(), ms1, opt.threads, msN, msSet);
    if (again) {
        State w = st; for (size_t c = 0; c < w.n; ++c) if (b.y.on[c]) w.q[c] = b.y.lvl[c] ? b.y.Y[c] : b.y.Y[c] > 0 ? w.cap + b.y.Y[c] : w.q[c];
        RunCase(name + "w", w, *again);
    }
    all.one += ms1; all.many += msN; all.setup += msSet;
}

// A lake `depth` m deep over 32 x 32 columns; under it three rooms 4 m high joined by one-cell tunnels, the roof of one just opened (3 x 3) by a shaft of 6 m
State Lake(int depth, bool open) {
    State s; const int bed = 10; s.size(32, 32, bed + depth + 6);
    for (int k = 0; k < s.nz; ++k) for (int j = 0; j < 32; ++j) for (int i = 0; i < 32; ++i) {
        bool room = k < 4 && ((i > 3 && i < 11 && j > 3 && j < 11) || (i > 19 && i < 28 && j > 3 && j < 11) || (i > 11 && i < 19 && j > 19 && j < 28) || (k == 0 && j == 7 && i > 3 && i < 28) || (k == 0 && i == 15 && j > 6 && j < 28));
        if (open && k >= 4 && k < bed && i > 5 && i < 9 && j > 5 && j < 9) room = true;
        if (k < bed && !room) continue;
        const size_t c = s.at(i, j, k); s.sol[c] = 0;
        if (k >= bed && k < bed + depth) s.f[c] = 1000000;
        if (!open && k < 4) s.f[c] = 1000000;                                                       // rooms full, shut on all sides
    }
    s.hydrostatic(); return s;
}
// The lake after the rooms filled: everything full and joined by the shaft, water still moving down it at 1 m/s
State Filled(int depth) {
    State s = Lake(depth, true);
    for (int k = 0; k < 10; ++k) for (int j = 0; j < 32; ++j) for (int i = 0; i < 32; ++i) { const size_t c = s.at(i, j, k); if (!s.sol[c]) s.f[c] = 1000000; }
    s.hydrostatic();
    for (int k = 4; k <= 10; ++k) for (int j = 6; j < 9; ++j) for (int i = 6; i < 9; ++i) s.u[2][s.at(i, j, k)] = -1;
    return s;
}
// A small lake, n x n columns, with an open 3 x 3 hole into a room of n x n x 4 below
State Pool(int n, int depth) {
    State s; s.size(n, n, depth + 9);
    for (int k = 0; k < s.nz; ++k) for (int j = 0; j < n; ++j) for (int i = 0; i < n; ++i) {
        const int a = n / 2 - 1; const bool hole = i >= a && i < a + 3 && j >= a && j < a + 3;
        if (k >= 4 && k < 7 && !hole) continue;
        const size_t c = s.at(i, j, k); s.sol[c] = 0; if (k >= 7 && k < 7 + depth) s.f[c] = 1000000;
    }
    s.hydrostatic(); return s;
}

// All systems one box solves in a substep, in order. loose > 0: a round is first solved to that leftover; only if nothing is left to
// decide (or it is the third) is it carried on to opt.tol, and then decided again. No state is kept from one substep to the next.
struct Job { swe::CoarseSystem s; double tol; };
struct Plan { std::vector<Job> jobs; swe::CoarseSystem end; int rounds = 0, cg = 0; bool ok = true; size_t cells = 0; };
Plan Record(const State& st, double loose) {
    Substep b(st); swe::CoarseSolver s; Plan p;
    b.faces(); s.setup(b.y);
    for (int round = 0; round < 3; ++round) {
        ++p.rounds; if (round) b.faces();
        bool tight = loose <= opt.tol || round == 2;
        p.jobs.push_back({ b.y, tight ? opt.tol : loose });
        auto r = s.solve(b.y, p.jobs.back().tol); p.ok &= r.ok; p.cg += r.rounds; p.end = b.y; p.cells = r.cells;
        int left = round < 2 ? b.decide() : 0;
        if (!tight && left == 0) {
            p.jobs.push_back({ b.y, opt.tol });
            r = s.solve(b.y, opt.tol); p.ok &= r.ok; p.cg += r.rounds; p.end = b.y; left = b.decide();
        }
        if (left == 0) break;
    }
    return p;
}
double Load() { double v = -1; if (FILE* f = std::fopen("/proc/loadavg", "r")) { if (std::fscanf(f, "%lf", &v) != 1) v = -1; std::fclose(f); } return v; }

struct Times { double mid = 0, worst = 0; };
// One tick: every box's set-up and all its rounds. Not in it: turning the state into the system and the decisions (the prototype's part)
void Tick(const std::string& name, const std::vector<State>& boxes, std::vector<Times>& one, std::vector<Times>& many) {
    std::vector<Plan> plan; size_t cells = 0; int rounds = 0, cg = 0; double off = 0; int state = 0; double by = 0; bool ok = true, roundsSame = true;
    for (const State& b : boxes) {
        plan.push_back(Record(b, opt.loose)); const Plan& p = plan.back(); cells += p.cells; rounds += p.rounds; cg += p.cg; ok &= p.ok;
        if (opt.loose > 0) { const Plan t = Record(b, 0); const Diff d = Compare(p.end, t.end); off = std::max(off, d.water); state += d.state; by = std::max(by, d.stateHead); roundsSame &= t.rounds == p.rounds; }
    }
    std::sort(plan.begin(), plan.end(), [](const Plan& a, const Plan& b) { return a.cells > b.cells; });
    static JobSystem js(opt.threads - 1);
    std::vector<swe::CoarseSolver> solver(plan.size()); std::vector<swe::CoarseTeam*> teams; for (auto& s : solver) teams.push_back(&s.team);
    std::vector<double> ms[2]; bool same = true;
    for (int t = 0; t < opt.repeat; ++t) for (int w = 0; w < 2; ++w) {
        std::vector<std::vector<swe::CoarseSystem>> y(plan.size());
        for (size_t b = 0; b < plan.size(); ++b) for (const Job& q : plan[b].jobs) y[b].push_back(q.s);
        const double t0 = NowMs();
        swe::CoarseBoxes(&js, w ? opt.threads : 1, teams, [&](int b) {
            solver[b].setup(y[b][0]);
            for (size_t q = 0; q < y[b].size(); ++q) solver[b].solve(y[b][q], plan[b].jobs[q].tol);
        });
        ms[w].push_back(NowMs() - t0);
        for (size_t b = 0; b < plan.size(); ++b) {
            const auto& e = y[b].back().Y; const auto& want = plan[b].end.Y;                       // the recording's own bits
            same &= e.size() == want.size() && std::memcmp(e.data(), want.data(), e.size() * 8) == 0;
        }
    }
    Times r[2]; for (int w = 0; w < 2; ++w) { std::sort(ms[w].begin(), ms[w].end()); r[w] = { ms[w][ms[w].size() / 2], ms[w].back() }; }
    one.push_back(r[0]); many.push_back(r[1]);
    std::printf("TICK %-12s %zu boxes %6zu cells, largest %6zu, rounds %2d cg %3d %s | 1 thr median %.2f worst %.2f ms, %d thr median %.2f worst %.2f ms (%d runs) | bits %s", name.c_str(), boxes.size(), cells, plan[0].cells, rounds, cg, ok ? "ok" : "NOT CONVERGED",
                r[0].mid, r[0].worst, opt.threads, r[1].mid, r[1].worst, opt.repeat, same ? "same" : "DIFFER");
    if (opt.loose > 0) std::printf(" | loose %g: final water differs %.4f um, other state %d cells (by at most %.4f um), rounds %s", opt.loose, off, state, by, roundsSame ? "as before" : "OTHER");
    std::printf("\n"); std::fflush(stdout);
}
void Ticks() {
    std::printf("load before %.2f\n", Load());
    std::vector<Times> one, many;
    auto end = [&](const char* what) {
        if (one.empty()) return;
        double a = 0, b = 0, wa = 0, wb = 0; for (auto& t : one) { a += t.mid / one.size(); wa = std::max(wa, t.mid); } for (auto& t : many) { b += t.mid / many.size(); wb = std::max(wb, t.mid); }
        std::printf("TICKS %s: 1 thread average %.2f worst %.2f ms, %d threads average %.2f worst %.2f ms (of the medians)\n", what, a, wa, opt.threads, b, wb); one.clear(); many.clear();
    };
    std::vector<State> d;
    if (!opt.dumps.empty()) for (int i = 0; i < 8; ++i) { State s; if (s.read((opt.dumps + "/dump" + std::to_string(i) + ".bin").c_str())) d.push_back(s); }
    for (size_t i = 0; i < d.size(); ++i) Tick("mine" + std::to_string(i), { d[i] }, one, many);
    end("dumps, the one box each holds");
    // the size of c7's fullest tick (6 boxes, 18.9k cells): one box from a dump (or a built lake of that size) and five made-up small lakes
    auto with = [&](const State& s) { std::vector<State> v{ s }; for (int k = 0; k < 5; ++k) v.push_back(Pool(12, 9 + k)); return v; };
    for (size_t i = 0; i < d.size(); ++i) Tick("mine" + std::to_string(i) + "+5", with(d[i]), one, many);
    end("dumps, each with five made-up boxes");
    Tick("broken10+5", with(Lake(10, true)), one, many); Tick("filled10+5", with(Filled(10)), one, many);
    end("built only, six boxes");
    if (opt.depths) { for (int k : { 5, 10, 20, 30, 45, 60 }) { Tick("broken" + std::to_string(k), { Lake(k, true) }, one, many); Tick("filled" + std::to_string(k), { Filled(k) }, one, many); } end("built lakes 5-60 m, one box"); }
    std::printf("load after %.2f\n", Load());
}

// --systems <folder>: the Terrain lane's own files, one fixed system and its converged answer a round (FORMAT.txt there)
struct Given { swe::CoarseSystem s; std::vector<double> Y, water; std::vector<uint8_t> full; double tol = 0, F0 = 0, F1 = 0, left = 0; int sweeps = 0; };
bool ReadGiven(const std::string& path, Given& v) {
    FILE* o = std::fopen(path.c_str(), "rb"); if (!o) return false;
    int h[6]; double d[6]; bool ok = std::fread(h, sizeof h, 1, o) == 1 && std::fread(d, sizeof d, 1, o) == 1 && h[0] == 0x31535953;
    if (ok) {
        auto& s = v.s; s.nx = h[1]; s.ny = h[2]; s.nz = h[3]; v.sweeps = h[5]; s.cap = d[1]; v.tol = d[2]; v.F0 = d[3]; v.F1 = d[4]; v.left = d[5];
        const size_t n = s.size(); std::vector<uint8_t> kind(n);
        auto get = [&](auto& x) { x.resize(n); ok = ok && std::fread(x.data(), sizeof x[0], n, o) == n; };
        get(kind); get(s.f); get(s.cc); get(s.sh); get(s.Y); get(v.Y);
        for (int a = 0; a < 3; ++a) { get(s.s0[a]); get(s.g[a]); get(s.up[a]); get(s.dn[a]); for (size_t c = 0; c < n; ++c) { s.up[a][c] *= d[0]; s.dn[a][c] *= d[0]; } }
        get(v.water); get(v.full); ok = ok && std::fgetc(o) == EOF;
        s.on.resize(n); s.lvl.resize(n); for (size_t c = 0; c < n; ++c) { s.on[c] = kind[c] == 1 || kind[c] == 2; s.lvl[c] = kind[c] == 2 || kind[c] == 4; }
    }
    std::fclose(o); return ok;
}
double Held(const swe::CoarseSystem& s, size_t c) {
    double v = s.f[c];
    for (int a = 0; a < 3; ++a) for (size_t e : { c, c + s.stride(a) }) if (s.g[a][e] > 0) {
        const size_t b = e - s.stride(a); const double w = s.s0[a][e] + s.g[a][e] * ((a == 2 && s.lvl[b] ? std::max(0.0, s.Y[b] - s.cap) : s.Y[b]) - s.Y[e]);
        v += (e == c ? 1 : -1) * w * (w > 0 ? s.up[a][e] : s.dn[a][e]);
    }
    return v;
}
bool SameShape(const swe::CoarseSystem& p, const swe::CoarseSystem& q) {      // one set-up serves both
    if (p.nx != q.nx || p.ny != q.ny || p.nz != q.nz || p.on != q.on) return false;
    for (int a = 0; a < 3; ++a) for (size_t c = 0; c < p.size(); ++c) if ((p.g[a][c] > 0) != (q.g[a][c] > 0) || (p.up[a][c] > 0 || p.dn[a][c] > 0) != (q.up[a][c] > 0 || q.dn[a][c] > 0)) return false;
    return true;
}
int Systems() {
    std::map<std::string, std::vector<std::string>> group; std::vector<std::string> files;
    for (auto& e : std::filesystem::directory_iterator(opt.systems)) if (e.path().extension() == ".bin") files.push_back(e.path().stem().string());
    std::sort(files.begin(), files.end());
    for (auto& f : files) group[f.substr(0, f.rfind("-r"))].push_back(f);
    static JobSystem js(std::max(1, opt.threads - 1)); int bad = 0;
    double sum1 = 0, sumN = 0, top1 = 0, topN = 0; int count = 0;
    std::printf("load before %.2f\n", Load());
    for (auto& [name, rounds] : group) {
        std::vector<Given> g(rounds.size()); bool read = true;
        for (size_t i = 0; i < g.size(); ++i) read &= ReadGiven(opt.systems + "/" + rounds[i] + ".bin", g[i]);
        if (!read) { std::printf("%s: not readable\n", name.c_str()); ++bad; continue; }
        std::vector<std::vector<double>> answer; std::vector<uint8_t> fresh; int setups = 0; size_t cells = 0;
        for (size_t i = 0; i < g.size(); ++i) {
            fresh.push_back(i == 0 || !SameShape(g[i - 1].s, g[i].s)); setups += fresh.back();
            swe::CoarseSolver s; swe::CoarseSystem y = g[i].s; s.setup(y); const auto r = s.solve(y, opt.tol); answer.push_back(y.Y); cells = std::max(cells, (size_t)r.cells);
            if (!opt.ref) { bad += !r.ok; continue; }
            swe::CoarseSystem their = g[i].s, fine = their; their.Y = g[i].Y; fine.Y = g[i].Y; double left = 0; swe::CoarseSolver fs; fs.setup(fine);
            swe::CoarseBoxes(&js, opt.threads, { &fs.team }, [&](int) { fs.sweep(fine, 2e-3, 400000, true, left); });
            double water = 0, water2 = 0, read_ = 0, edge = 0; int full = 0, full2 = 0;
            auto isFull = [&](const swe::CoarseSystem& v, size_t c) { return v.lvl[c] ? v.Y[c] >= v.cap : v.Y[c] > 0; };
            for (size_t c = 0; c < y.size(); ++c) if (y.on[c]) {
                water = std::max(water, std::fabs(Held(y, c) - g[i].water[c])); water2 = std::max(water2, std::fabs(Held(y, c) - Held(fine, c))); read_ = std::max(read_, std::fabs(Held(their, c) - g[i].water[c]));
                if (isFull(y, c) != (g[i].full[c] != 0)) { ++full; edge = std::max(edge, std::fabs(y.Y[c] - g[i].Y[c])); }
                full2 += isFull(y, c) != isFull(fine, c);
            }
            const Diff toFine = Compare(y, fine), toTheirs = Compare(y, their); const long double F = Minimised(y), Ft = Minimised(their), Ff = Minimised(fine), Fs = Minimised(g[i].s);
            std::printf("SYS %-16s %6zu cells steps %2d cg %3d cut %d dared %d back %d %s | their %5d sweeps left %.2f | cell water to theirs %.4f, faces %.4f; to the fine sweeps (left %.4f) %.4f, faces %.4f um | full/open differ: theirs %d (Y by %.4f um), fine %d | F minus theirs %.3Lg, minus fine %.3Lg | format check: F start %.2Lg, end %.2Lg, water %.2g\n", rounds[i].c_str(), (size_t)r.cells, r.steps, r.rounds, r.halvings, r.dares, r.backs, r.ok ? "ok" : "NOT CONVERGED",
                        g[i].sweeps, g[i].left, water, toTheirs.water, left, water2, toFine.water, full, edge, full2, F - Ft, F - Ff, Fs - g[i].F0, Ft - g[i].F1, read_);
            bad += !r.ok; std::fflush(stdout);
        }
        // the whole substep: set-up where the shape changed, every round's solve; first all rounds to opt.tol, then all but the last to 3 um
        swe::CoarseSolver s; std::vector<double> ms[4]; bool same = true;
        for (int t = 0; t < opt.repeat; ++t) for (int w = 0; w < 4; ++w) {
            std::vector<swe::CoarseSystem> y; for (auto& v : g) y.push_back(v.s);
            const double t0 = NowMs();
            swe::CoarseBoxes(&js, w & 1 ? opt.threads : 1, { &s.team }, [&](int) { for (size_t i = 0; i < y.size(); ++i) { if (fresh[i]) s.setup(y[i]); s.solve(y[i], w > 1 && i + 1 < y.size() ? 3 : opt.tol); } });
            ms[w].push_back(NowMs() - t0);
            if (w < 2) for (size_t i = 0; i < y.size(); ++i) same &= std::memcmp(y[i].Y.data(), answer[i].data(), answer[i].size() * 8) == 0;
        }
        for (auto& v : ms) std::sort(v.begin(), v.end());
        auto mid = [&](int w) { return ms[w][ms[w].size() / 2]; };
        std::printf("SUBSTEP %-12s %6zu cells %zu rounds %d set-ups | 1 thr median %.2f worst %.2f, %d thr median %.2f worst %.2f ms | first rounds to 3 um: %.2f, %.2f ms | bits 1/%d threads %s\n", name.c_str(), cells, g.size(), setups, mid(0), ms[0].back(), opt.threads, mid(1), ms[1].back(), mid(2), mid(3), opt.threads, same ? "same" : "DIFFER"); std::fflush(stdout);
        bad += !same; ++count; sum1 += mid(0); sumN += mid(1); top1 = std::max(top1, mid(0)); topN = std::max(topN, mid(1));
    }
    if (count) std::printf("SUBSTEPS %d: 1 thread average %.2f worst %.2f, %d threads average %.2f worst %.2f ms (medians) | load after %.2f | bad %d\n", count, sum1 / count, top1, opt.threads, sumN / count, topN, Load(), bad);
    return bad ? 1 : 0;
}
} // namespace

int main(int argc, char** argv) {
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i]; auto next = [&] { return i + 1 < argc ? argv[++i] : "0"; };
        if (a == "--dumps") opt.dumps = next(); else if (a == "--repeat") opt.repeat = std::atoi(next()); else if (a == "--threads") opt.threads = std::atoi(next()); else if (a == "--tol") opt.tol = std::atof(next());
        else if (a == "--inner") opt.inner = std::atof(next()); else if (a == "--over") opt.over = std::atof(next()); else if (a == "--stale") opt.stale = std::atof(next()); else if (a == "--cycles") opt.cycles = std::atoi(next()); else if (a == "--nosplit") opt.nosplit = true;
        else if (a == "--depths") opt.depths = true; else if (a == "--only") opt.only = next(); else if (a == "--dare") opt.dare = std::atoi(next()); else if (a == "--ticks") opt.ticks = true; else if (a == "--loose") opt.loose = std::atof(next()); else if (a == "--systems") opt.systems = next(); else if (a == "--trace") opt.trace = true; else if (a == "--noref") opt.ref = false; else { std::fprintf(stderr, "coarsebench: unknown %s\n", a.c_str()); return 2; }
    }
    if (!opt.systems.empty()) return Systems();
    if (opt.ticks) { Ticks(); return 0; }
    Total dumps, built, warm;
    if (!opt.dumps.empty()) for (int i = 0; i < 8; ++i) {
        State s; const std::string p = opt.dumps + "/dump" + std::to_string(i) + ".bin";
        if (s.read(p.c_str())) RunCase("mine" + std::to_string(i), s, dumps, &warm); else if (i < 3) std::printf("%s: not there or not readable\n", p.c_str());
    }
    if (opt.depths) for (int d : { 5, 10, 20, 30, 45, 60 }) { RunCase("broken" + std::to_string(d), Lake(d, true), built); RunCase("filled" + std::to_string(d), Filled(d), built); }
    if (opt.dumps.empty() && !opt.depths) std::printf("nothing to do: --dumps <folder> or --depths\n");
    std::printf("TOTAL dumps again from their own pressures: cg rounds %d, 1 thread %.2f ms, %d threads %.2f ms, bad %d\n", warm.rounds, warm.one, opt.threads, warm.many, warm.bad);
    std::printf("TOTAL dumps: cg rounds %d, 1 thread %.2f ms, %d threads %.2f ms, set-up %.2f ms, bad %d | built cases: cg rounds %d, 1 thread %.2f ms, %d threads %.2f ms, set-up %.2f ms, bad %d\n", dumps.rounds, dumps.one, opt.threads, dumps.many, dumps.setup, dumps.bad, built.rounds, built.one, opt.threads, built.many, built.setup, built.bad);
    return dumps.bad + built.bad + warm.bad ? 1 : 0;
}
