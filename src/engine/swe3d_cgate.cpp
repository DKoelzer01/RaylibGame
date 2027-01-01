// (#6504 step 2b) DIAG, throwaway, never merged. See swe3d_cgate.h.
#include <algorithm>
#include <vector>
#include <cassert>
#include "diag6504time.h"
#include <iostream>
#ifndef RAYLIBGAME_UNIT_TESTS
#define ADD_FAILURE() std::cerr << "D6504C PIECE: "
#define ASSERT_EQ(a, b) assert((a) == (b))
#endif
#define CPROTO_CLASS_ONLY
#include "swe3d_cproto.cpp"

#include "swe3d_cgate.h"
#include "swe_tier.h"
#include "jobsystem.h"
#include "swe_state.h"
#include <cstring>
#include <optional>

#include <cstdint>
#include <map>
#include <string>

namespace swe {

CGateTotals gCGate;
bool CGateOn() {
    const char* old = std::getenv("RAYLIBGAME_6504_OLD"); // (14092 p.3) the old solver in the same scenario
    if (old && old[0] == '1') return false;
    const char* e = std::getenv("RAYLIBGAME_6504_C");
    return e && e[0] == '1';
}

namespace {
#ifdef CGATE_ORIG_TU
constexpr const char* kSide = "old";
#else
constexpr const char* kSide = "new";
#endif
struct TickStats { int64_t substeps = 0, rounds = 0, pending = 0, sweeps = 0, sweepsMost = 0, fullChanges = 0, unconverged = 0, leftUm = 0, overUm = 0, boxes = 0;
    int64_t openMost = 0, openPpm = 0, films = 0, filmUm = 0, filmSubs = 0, filmDtSubs = 0, filmMmS = 0; int64_t rejected[CBox::kRejectKinds] = {}, inRow = 0; }; // open: decisions after round 3; film*: hanging films
TickStats gTick; // boxes step one after another on the window's tick
struct SolverTick { double ms = 0, build = 0; int64_t subs = 0; int threads = 1; std::map<const void*, size_t> boxes; }; // (14145 p.4) boxes: cells solved, per box
SolverTick gSolve;
struct Ghost { size_t g, face; int a, in, port; int64_t f; bool sup; }; // in: +1 the face's axis points into the box
// (#6504) RAYLIBGAME_6504_GUARD: unset = the whole guard; net = the second nets only; off = none (the controls)
int GuardMode() {
    static const int m = [] { const char* e = std::getenv("RAYLIBGAME_6504_GUARD"); const std::string v = e ? e : ""; return v == "off" ? 0 : v == "net" ? 1 : 2; }();
    return m;
}
constexpr int64_t kOverSlackUm = 100000; // a cell that gained water and ends this far over its room: rejected (converged runs: 4 um)
const char* const kWhy[] = { "kept", "solve unconverged", "fill out of range", "overfill", "mass" };
int EnvInt(const char* n, int d) { const char* e = std::getenv(n); return e ? std::atoi(e) : d; }
// (#6504 time) RAYLIBGAME_6504_NOKEEP=1 (timing): no snapshot for a rejected substep; a rejection then ends the process
bool NoKeep() { static const bool on = EnvInt("RAYLIBGAME_6504_NOKEEP", 0) != 0; return on; }
// (#6504 halving) D6504_NOHALVE=1: as before the change (comparison runs)
bool HalveOff() { static const bool on = EnvInt("D6504_NOHALVE", 0) != 0; return on; }
struct HalveSum { // D6504_SUM=1: printed when the process ends
    ~HalveSum() {
        if (!EnvInt("D6504_SUM", 0)) return;
        const CGateTotals& g = gCGate;
        std::printf("HV SUM halving %s | accepted box substeps %lld, retried %lld, given up %lld, other rejections %lld | pieces at 1/1..1/64:", HalveOff() ? "OFF" : "on",
                    (long long)g.accepted, (long long)g.retried, (long long)g.givenUp, (long long)(g.rejected - g.givenUp));
        for (int l = 0; l < 7; ++l) std::printf(" %lld", (long long)g.level[l]);
        std::printf(" | box time asked %.6f s, lost %.6f s | donor limit cut a pressure cell in %lld accepted box substeps (Y > 0: %lld), largest %lld um (Y > 0: %lld um)\n",
                    g.askedUs * 1e-6, g.rejectedUs * 1e-6, (long long)g.cutSubs, (long long)g.cutSubsP, (long long)g.cutMostUm, (long long)g.cutMostPUm);
        std::fflush(stdout);
    }
} gHalveSum;
}

struct CGatePorts { // what of CBox the seam needs
    CBox b;
    std::vector<Ghost> gs;
    std::vector<int64_t> gp[3], gf;       // per cell: the momentum and fill last written to Cells (else: someone else did)
    std::vector<uint8_t> full;
    std::vector<uint8_t> kept;            // (#6504) the walked entries of arrays() as the substep found them, for a rejected one
    std::vector<uint32_t> keptAt;         // their indices, in the order saved
    std::vector<uint64_t> keptBits;
    std::vector<uint32_t> touched, before; // (used cells) every entry walked in this substep, and in the one before
    std::vector<uint64_t> geo, geoWas;    // (#6504 time) the ports' cells and floor shares, this substep's and the last's
    std::vector<uint64_t> walkBits;       // (#6504 time) the walked entries as bits, set for one substep's port speeds
    std::vector<uint8_t> solWas;          // the terrain the box arrays hold
    std::vector<int32_t> shareWas;
    int64_t inRow = 0; int lastWhy = 0;   // rejections in a row, and the last one's reason (the log; not state)
    void keepStart() { kept.clear(); keptAt.clear(); keptBits.assign((b.n + 63) / 64, 0); }
    void keep(const std::vector<uint32_t>& add) { // those not saved yet
        for (const uint32_t q : add) {
            if (keptBits[q >> 6] >> (q & 63) & 1) continue;
            keptBits[q >> 6] |= uint64_t(1) << (q & 63); keptAt.push_back(q);
            arrays([&](const auto& v) { const uint8_t* p = (const uint8_t*)(v.data() + q); kept.insert(kept.end(), p, p + sizeof v[0]); });
        }
    }
    void putBack() { size_t at = 0; for (const uint32_t q : keptAt) arrays([&](auto& v) { std::memcpy(v.data() + q, kept.data() + at, sizeof v[0]); at += sizeof v[0]; }); }
    void touch(const std::vector<uint32_t>& add) { std::vector<uint32_t> both; std::set_union(touched.begin(), touched.end(), add.begin(), add.end(), std::back_inserter(both)); touched.swap(both); }
    std::vector<int64_t> acc[3], left, in, mom[2], out; // per face; per external; per port
    size_t st(int a) const { return b.st[a]; }
    // every array the next substep reads (the prototype's CBox::io, and the seam's own)
    template <class Each> void arrays(Each&& each) {
        each(b.q); each(b.own); each(full); each(gf);
        for (int a = 0; a < 3; ++a) { each(gp[a]); each(b.u[a]); each(b.rem[a]); each(b.pv[a]); each(b.tr[a]); }
    }
    CGatePorts(int nx, int ny, int nz, int cellMm) : b(nx, ny, nz, cellMm) {
        b.sparse = true;
        b.gh.assign(b.n, 0); full.assign(b.n, 0); gf.assign(b.n, 0);
        for (int a = 0; a < 3; ++a) { gp[a].assign(b.n, 0); acc[a].assign(b.n, 0); }
        b.maxSweeps = EnvInt("RAYLIBGAME_6504_SWEEPS", 200000);
        b.tolUm = EnvInt("RAYLIBGAME_6504_TOL", 1);
    }
};

struct CGateState { CGatePorts p; };

namespace {
std::shared_ptr<CGateState> Make(const Config3& c) { std::printf("D6504B box %d x %d x %d, %d array entries\n", c.nx, c.ny, c.nz, (c.nx + 2) * (c.ny + 2) * (c.nz + 2)); return std::shared_ptr<CGateState>(new CGateState{ CGatePorts(c.nx, c.ny, c.nz, c.cellMm) }); }
}

// (#6504 halving, Planner) coarse only: a substep rejected for overfill is tried again at half length, down to 1/64, and the
// rest of the window's substep is still walked. A piece starts on a multiple of its own length; after an accepted piece
// the next is twice as long when the position allows that. Every window substep starts at full length, so the choice hangs
// on the box's state alone. Ports: the 2D heads stay the window substep's; what a column can give shrinks piece by piece.
void CGate::substep(Cells& c, int64_t dtUs) {
    if (!c.gate) c.gate = Make(c.cfg);
    if (!CBox::coarseOn() || HalveOff()) { attempt(c, dtUs, -1); return; }
    gCGate.askedUs += dtUs;
    const int least = gCGate.half; // (#6504 c-look) 1: no full-length attempt
    int r = least ? kRetry : attempt(c, dtUs, 0);
    if (r == kDone) { ++gCGate.level[0]; return; }
    if (r == kOther) return;
    std::vector<Cells::External> sum = c.exts;
    for (Cells::External& e : sum) { e.net = 0; e.out = 0; e.mOut[0] = e.mOut[1] = 0; }
    std::vector<int64_t> avail, in(c.ports.size(), 0);
    for (const Cells::External& e : c.exts) avail.push_back(e.avail);
    auto tx = c.tx; auto ty = c.ty; auto tz = c.tz;
    std::fill(tx.begin(), tx.end(), 0); std::fill(ty.begin(), ty.end(), 0); std::fill(tz.begin(), tz.end(), 0);
    const auto nSub = c.nSub;
    auto at = [&](int units) { return dtUs * units / 64; };
    int pos = 0, level = 1;
    while (pos < 64) {
        const int size = 64 >> level;
        r = attempt(c, at(pos + size) - at(pos), level);
        if (r == kRetry) { ++level; continue; }
        if (r != kDone) { // given up (or rejected for another reason, which has run its sources and clock): the rest is lost
            if (r == kOther) pos += size;
            const int64_t rest = dtUs - at(pos);
            if (rest > 0) { c.curDtUs = rest; c.applySources(); c.simUs += rest; gCGate.rejectedUs += rest; }
            break;
        }
        ++gCGate.level[level];
        for (size_t e = 0; e < sum.size(); ++e) {
            sum[e].net += c.exts[e].net; sum[e].out += c.exts[e].out;
            for (int a = 0; a < 2; ++a) sum[e].mOut[a] += c.exts[e].mOut[a];
            c.exts[e].avail = c.gate->p.left[e];
        }
        for (size_t q = 0; q < in.size(); ++q) in[q] += c.ports[q].lastIn;
        for (size_t q = 0; q < tx.size(); ++q) tx[q] += c.tx[q];
        for (size_t q = 0; q < ty.size(); ++q) ty[q] += c.ty[q];
        for (size_t q = 0; q < tz.size(); ++q) tz[q] += c.tz[q];
        pos += size;
        if (level > least && pos % (2 * size) == 0) --level;
    }
    for (size_t e = 0; e < sum.size(); ++e) {
        Cells::External& x = c.exts[e];
        x.net = sum[e].net; x.out = sum[e].out; x.mOut[0] = sum[e].mOut[0]; x.mOut[1] = sum[e].mOut[1]; x.avail = avail[e];
    }
    for (size_t q = 0; q < in.size(); ++q) c.ports[q].lastIn = in[q];
    c.tx = tx; c.ty = ty; c.tz = tz;
    c.nSub = nSub + 1; c.curDtUs = dtUs;
}

int CGate::attempt(Cells& c, int64_t dtUs, int level) {
    if (!c.gate) c.gate = Make(c.cfg);
    std::optional<d6504::Time> t6504;
    t6504.emplace(d6504::cin);
    std::optional<d6504::Time> tp;
    CGatePorts& P = c.gate->p;
    CBox& b = P.b;
    const int nx = c.cfg.nx, ny = c.cfg.ny, nz = c.cfg.nz;
    const int64_t cap = c.cap;
    b.js = c.jobs;
    c.curDtUs = dtUs; // applySources reads it
    b.guard = GuardMode();
    b.forceFail = gCGate.force == 1;
    tp.emplace(d6504::pKeep);
    tp.emplace(d6504::pIn);
    // (used cells) terrain changed: everything once. Else the entries near water (the game's or the box's) and near the ports
    const bool terrain = c.sol != P.solWas || c.share != P.shareWas;
    if (terrain) { P.solWas = c.sol; P.shareWas = c.share; b.all = true; }
    const bool whole = b.all;
    std::vector<Ghost> was; was.swap(P.gs);
    // 1. rock, shares and water as the game has them; the padding shut
    if (whole) {
        for (size_t q = 0; q < b.n; ++q) {
            if (b.gh[q]) { b.gh[q] = 0; b.f[q] = 0; b.sup[q] = 0; }
            b.sol[q] = 1;
        }
        b.thin.clear();
        for (int k = 0; k < nz; ++k) for (int j = 0; j < ny; ++j) for (int i = 0; i < nx; ++i) {
            const size_t q = b.at(i, j, k), m = c.idx(i, j, k);
            const int64_t s = c.shareAt(m);
            b.sol[q] = c.sol[m];
            b.sh[q] = (double)s; b.cc[q] = (double)(cap - s);
            if (!c.sol[m] && cap - s <= 1000) b.thin.push_back((uint32_t)q);
        }
    } else
        for (const Ghost& g : was) { b.gh[g.g] = 0; b.f[g.g] = 0; b.sup[g.g] = 0; b.sol[g.g] = 1; }
    // the ports' cells (the same test as step 2)
    b.ghostList.clear(); // (#6504 time) only the wet ones are walked for their own sake; a dry one when water is near it
    P.geo.clear();
    for (const Cells::Port& pt : c.ports) {
        const Cells::External& e = c.exts[pt.ext];
        const int a = pt.dir == PortDir::Down ? 2 : pt.dir == PortDir::West || pt.dir == PortDir::East ? 0 : 1;
        const bool far = pt.dir == PortDir::East || pt.dir == PortDir::North;
        const size_t cell = b.at(pt.i, pt.j, pt.k);
        if (b.sol[cell] || (a == 2 ? e.bed >= c.floorUm(pt.k) : e.bed >= c.floorUm(pt.k) + cap)) continue;
        const size_t g = far ? cell + P.st(a) : cell - P.st(a);
        const int64_t share = a == 2 ? 0 : std::max<int64_t>(0, e.bed - c.floorUm(pt.k));
        if (a == 2 ? e.head >= c.floorUm(pt.k) : std::min<int64_t>(e.head - c.floorUm(pt.k) - share, cap - share) > 0) b.ghostList.push_back((uint32_t)g);
        P.geo.push_back((uint64_t)g << 32 | (uint64_t)share);
    }
    std::vector<uint32_t> walk;
    if (whole) b.everything(walk);
    else {
        b.bits.resize((b.n + 63) / 64, 0);
        for (size_t m0 = 0, end = c.f.size(); m0 < end; m0 += 64) { // the game's water, found by blocks
            const size_t m1 = std::min(end, m0 + 64);
            int32_t any = 0;
            for (size_t m = m0; m < m1; ++m) any |= c.f[m];
            if (any) for (size_t m = m0; m < m1; ++m) if (c.f[m] != 0) b.near2(b.at((int)(m % nx), (int)(m / nx % ny), (int)(m / ((size_t)nx * ny))));
        }
        for (const uint32_t q : b.thin) b.near2(q);
        for (const uint32_t q : b.ghostList) b.near2(q);
        if (P.geo != P.geoWas) { // (#6504 time) a port that came, went or changed its floor: its neighbours once, wet or not
            std::vector<uint64_t> x = P.geo, y = P.geoWas, d;
            std::sort(x.begin(), x.end()); std::sort(y.begin(), y.end());
            std::set_symmetric_difference(x.begin(), x.end(), y.begin(), y.end(), std::back_inserter(d));
            for (const uint64_t v : d) b.near2((size_t)(v >> 32));
        }
        std::vector<uint32_t> now;
        b.collect(now);
        std::set_union(now.begin(), now.end(), b.U.begin(), b.U.end(), std::back_inserter(walk));
    }
    b.U = walk; P.touched = walk;
    P.geoWas.swap(P.geo);
    P.walkBits.assign((b.n + 63) / 64, 0);
    for (const uint32_t q : walk) P.walkBits[q >> 6] |= uint64_t(1) << (q & 63);
    if (std::getenv("RAYLIBGAME_6504_WALKLOG")) { // (#6504 time) how many entries the passes walk, every 100th box substep
        static int64_t calls = 0, sum = 0;
        sum += (int64_t)walk.size();
        if (++calls % 100 == 0) { std::printf("D6504W %s box substeps %lld walked a substep %lld\n", kSide, (long long)calls, (long long)(sum / 100)); sum = 0; }
    }
    const bool keep = b.guard && !NoKeep();
    if (keep) { P.keepStart(); P.keep(walk); } // before anything below writes q or u
    b.grew = [&] { P.touch(b.P); if (keep) P.keep(b.P); };
    auto inBox = [&](size_t q, int& i, int& j, int& k) {
        i = (int)(q % P.st(1)) - 1; j = (int)(q % P.st(2) / P.st(1)) - 1; k = (int)(q / P.st(2)) - 1;
        return i >= 0 && i < nx && j >= 0 && j < ny && k >= 0 && k < nz;
    };
    for (const uint32_t q : walk) {
        int i, j, k;
        if (!inBox(q, i, j, k)) continue;
        const size_t m = c.idx(i, j, k);
        b.f[q] = c.sol[m] ? 0 : c.f[m];
        if (c.sol[m]) b.q[q] = 0, b.pc[q] = 0, b.own[q] = 0;
    }
    for (size_t at_ = walk.size(); at_-- > 0;) { // a first guess where there is none yet, from the top down
        const size_t q = walk[at_], t = q + P.st(2);
        int i, j, k;
        if (!inBox(q, i, j, k)) continue;
        if (!b.sol[q] && b.q[q] == 0) b.q[q] = b.f[q] < b.cc[q] ? b.sh[q] + (double)b.f[q] : b.cap + (b.sol[t] ? 0 : b.q[t]);
    }
    tp.emplace(d6504::pPortsSet);
    // 2. the ports: a cell beyond the face, its head the 2D column's surface as it was before this substep
    for (int n = 0; n < (int)c.ports.size(); ++n) {
        const Cells::Port& pt = c.ports[n];
        const Cells::External& e = c.exts[pt.ext];
        const int a = pt.dir == PortDir::Down ? 2 : pt.dir == PortDir::West || pt.dir == PortDir::East ? 0 : 1;
        const bool far = pt.dir == PortDir::East || pt.dir == PortDir::North;
        const size_t cell = b.at(pt.i, pt.j, pt.k), g = far ? cell + P.st(a) : cell - P.st(a), face = far ? g : cell;
        const int64_t z = c.floorUm(pt.k);
        if (b.sol[cell]) continue;
        int64_t share, f, q;
        bool sup;
        if (a == 2) {
            if (e.bed >= z) continue;
            sup = e.head >= z;
            share = 0; f = sup ? cap : 0; q = sup ? e.head - z + cap : 0;
        } else {
            if (e.bed >= z + cap) continue;
            share = std::max<int64_t>(0, e.bed - z);
            f = std::max<int64_t>(0, std::min<int64_t>(e.head - z - share, cap - share));
            q = f > 0 ? e.head - z : share;
            sup = true;
        }
        b.sol[g] = 0; b.gh[g] = 1; b.sh[g] = (double)share; b.cc[g] = (double)(cap - share);
        b.f[g] = f; b.sup[g] = sup; b.q[g] = (double)q; b.X[g] = (double)(q - share); b.D[g] = 0;
        const int in = far ? -1 : 1;
        if (P.walkBits[face >> 6] >> (face & 63) & 1) b.u[a][face] = in * (double)pt.u * 1e-9;
        P.gs.push_back({ g, face, a, in, n, f, sup });
    }
    tp.emplace(d6504::pIn);
    // 3. what someone else did to a cell's velocity since the last substep (a pour, a column entering, a new box) goes to its faces
    auto delta = [&](int a, int i, int j, int k) {
        const size_t q = b.at(i, j, k), m = c.idx(i, j, k);
        const double now = c.f[m] > 0 ? (double)(c.p[a][m] / c.f[m]) : 0, was = P.gf[q] > 0 ? (double)(P.gp[a][q] / P.gf[q]) : 0;
        return (now - was) * 1e-9;
    };
    for (const uint32_t q_ : walk) {
        int i, j, k;
        if (!inBox(q_, i, j, k)) continue;
        for (int a = 0; a < 3; ++a) {
            const int bi = i - (a == 0), bj = j - (a == 1), bk = k - (a == 2);
            if (bi < 0 || bj < 0 || bk < 0 || b.sol[b.at(i, j, k)] || b.sol[b.at(bi, bj, bk)]) continue;
            const double d = (delta(a, i, j, k) + delta(a, bi, bj, bk)) / 2;
            if (d != 0) b.u[a][b.at(i, j, k)] += d;
        }
    }
    tp.emplace(d6504::pPortsSet);
    // 4. step, the ports put back before and limited after each of the prototype's own substeps
    P.left.assign(c.exts.size(), 0); P.in.assign(c.ports.size(), 0); P.out.assign(c.ports.size(), 0);
    for (int a = 0; a < 2; ++a) P.mom[a].assign(c.exts.size(), 0);
    for (size_t e = 0; e < c.exts.size(); ++e) P.left[e] = std::max<int64_t>(0, c.exts[e].avail);
    const double vmax = c.cfg.maxSpeedMmS * 1e-3;
    b.portsIn = [&] {
        for (const Ghost& g : P.gs) {
            b.f[g.g] = g.f; b.fc[g.g] = std::min<double>((double)g.f, b.cc[g.g]);
            b.sup[g.g] = g.sup; b.air[g.g] = 0; b.pc[g.g] = 0; b.own[g.g] = 0;
        }
        for (int a = 0; a < 3; ++a) for (const uint32_t q : b.P) { double& v = b.u[a][q]; v = std::max(-vmax, std::min(vmax, v)); }
    };
    b.portsOut = [&] {
        std::vector<int64_t> want(c.exts.size(), 0);
        for (const Ghost& g : P.gs) want[c.ports[g.port].ext] += std::max<int64_t>(0, g.in * b.T[g.a][g.face]);
        for (const Ghost& g : P.gs) {
            const int e = c.ports[g.port].ext;
            int64_t t = g.in * b.T[g.a][g.face];
            if (t > 0 && want[e] > P.left[e]) t = (int64_t)((__int128)t * P.left[e] / want[e]), b.rem[g.a][g.face] = 0;
            b.T[g.a][g.face] = g.in * t;
            P.in[g.port] += t;
            if (t < 0) {
                P.out[g.port] -= t;
                if (g.a < 2) P.mom[g.a][e] += -t * (int64_t)std::llround(b.us[g.a][g.face] * 1e9); // +axis
            }
        }
        for (const Ghost& g : P.gs) { const int e = c.ports[g.port].ext; if (want[e] > 0) { P.left[e] -= std::min(want[e], P.left[e]); want[e] = 0; } }
        for (int a = 0; a < 3; ++a) for (const uint32_t q : b.P) P.acc[a][q] += b.T[a][q];
    };
    // the fixed system (14019 p.2): a port is a level cell whose head never moves, no lower than the face's own lip
    b.portsFixed = [&] {
        for (const Ghost& g : P.gs) {
            const size_t in = g.in > 0 ? g.g + P.st(g.a) : g.g - P.st(g.a); // the box cell at the face
            b.lvl[g.g] = 1; b.dec[g.g] = 0; b.gate[g.g] = 0; b.off[g.g] = 0;
            b.Y[g.g] = g.a == 2 ? b.q[g.g] : std::max(b.q[g.g], std::max(b.sh[g.g], b.sh[in]));
        }
    };
    b.each = [&](double) {
        ++gTick.substeps; ++gCGate.substeps;
        gTick.rounds += b.fx.rounds; gTick.pending += b.fx.pending > 0;
        gTick.sweeps += b.lastSweeps; gCGate.sweeps += b.lastSweeps;
        gTick.sweepsMost = std::max<int64_t>(gTick.sweepsMost, b.lastSweeps);
        // (14044 p.2) a hanging film: 1-10 mm in a cell, air or rock above, a cell with room under it, its floor face falling under 0.5 m/s
        int64_t wet = 0, films = 0, filmUm = 0;
        double vAll = 0, vFilm = 0;
        const size_t up = P.st(2);
        for (int a = 0; a < 3; ++a) for (size_t q = up; q < b.n; ++q) if (std::max(b.f[q], b.f[q - P.st(a)]) >= 1000) vAll = std::max(vAll, std::fabs(b.u[a][q]));
        for (int k = 0; k < nz; ++k) for (int j = 0; j < ny; ++j) for (int i = 0; i < nx; ++i) {
            const size_t q = b.at(i, j, k);
            // full as the solve ended: a level cell over its room, a pressure cell with pressure
            const uint8_t now = !b.sol[q] && b.f[q] > 0 && !b.lvl.empty() && (b.lvl[q] ? b.Y[q] > b.cap : b.Y[q] > 0);
            if (now != P.full[q]) { P.full[q] = now; ++gTick.fullChanges; ++gCGate.fullChanges; }
            if (b.sol[q] || b.f[q] <= 0) continue;
            ++wet;
            if (k > 0 && b.f[q] >= 1000 && b.f[q] < 10000 && (b.sol[q + up] || b.f[q + up] == 0) && !b.sol[q - up] && (double)b.f[q - up] < b.cc[q - up] - 1000 && b.u[2][q] > -0.5) {
                ++films; filmUm += b.f[q];
                if (!b.sol[q + up]) vFilm = std::max(vFilm, std::fabs(b.u[2][q + up]));
            }
        }
        const int64_t open = b.fx.pending, ppm = wet ? open * 1000000 / wet : 0;
        gTick.openMost = std::max(gTick.openMost, open); gTick.openPpm = std::max(gTick.openPpm, ppm);
        gCGate.openMost = std::max<int64_t>(gCGate.openMost.load(), open); gCGate.openPpm = std::max<int64_t>(gCGate.openPpm.load(), ppm);
        if (films) {
            const bool setsDt = vFilm > 0 && vFilm >= vAll && b.cfl * b.maxSubUs / 25000.0 * b.dx / vFilm * 1e6 < (double)b.maxSubUs;
            gTick.films = std::max(gTick.films, films); gTick.filmUm = std::max(gTick.filmUm, filmUm);
            ++gTick.filmSubs; gTick.filmDtSubs += setsDt; gTick.filmMmS = std::max<int64_t>(gTick.filmMmS, (int64_t)(vFilm * 1000));
            gCGate.films = std::max<int64_t>(gCGate.films.load(), films); gCGate.filmUm = std::max<int64_t>(gCGate.filmUm.load(), filmUm);
            ++gCGate.filmSubs; gCGate.filmDtSubs += setsDt; gCGate.filmMmS = std::max<int64_t>(gCGate.filmMmS.load(), (int64_t)(vFilm * 1000));
        }
    };
    if (!d6504::diagOn()) b.each = nullptr;
    const int64_t capped = b.capped;
    b.cappedLeft = 0; b.overMost = 0;
    std::string sys; // (14073 p.4) RAYLIBGAME_6504_SYS=<prefix>, _SYS_AT=a,b: the a-th and b-th substep of a 32 x 32 box
    if (const char* pre = std::getenv("RAYLIBGAME_6504_SYS"); pre && nx == 32 && ny == 32) {
        static std::atomic<int> calls{ 0 };
        const int at = ++calls;
        int a0 = 0, a1 = 0;
        if (const char* w = std::getenv("RAYLIBGAME_6504_SYS_AT")) std::sscanf(w, "%d,%d", &a0, &a1);
        if (at == a0 || at == a1) { sys = std::string(pre) + "-call" + std::to_string(at); b.sysDump = sys.c_str(); }
    }
    b.solMs = b.buildMs = 0; b.solCells = 0;
    b.cutMost = b.cutMostP = 0; b.keepRaw = level == 6;
    const int64_t subs0 = gTick.substeps;
    tp.reset();
    t6504.reset();
    { D6504T_(cstep); b.step(dtUs); }
    t6504.emplace(d6504::cout);
    b.sysDump = nullptr;
    gSolve.ms += b.solMs; gSolve.build += b.buildMs; gSolve.subs += gTick.substeps - subs0; gSolve.threads = b.solveThreads();
    size_t& most = gSolve.boxes[&P];
    most = std::max(most, b.solCells);
    b.portsIn = nullptr; b.portsOut = nullptr; b.portsFixed = nullptr; b.each = nullptr; b.grew = nullptr;
    ++gTick.boxes;
    gTick.unconverged += b.capped - capped; gCGate.unconverged += b.capped - capped;
    gTick.leftUm = std::max(gTick.leftUm, (int64_t)b.cappedLeft);
    // (#6504, board 14421 p.2) a failed or overfilling solve leaves mass and state as they were: nothing is cut or clamped
    int why = b.rejected;
    tp.emplace(d6504::pNet);
    if (!why && b.guard) { // the second nets, on what is about to be written back: range, overfill, mass (exact)
        __int128 had = 0, has = 0, ports = 0;
        for (const int64_t v : P.in) ports += v;
        for (size_t at_ = 0; at_ < P.touched.size() && !why; ++at_) {
            const size_t q = P.touched[at_];
            int i, j, k;
            if (!inBox(q, i, j, k) || b.sol[q]) continue;
            const size_t m = c.idx(i, j, k);
            const int64_t f = b.f[q];
            if (f < 0 || f > INT32_MAX) why = CBox::kRange;
            else if (f > c.f[m] && (double)f > b.cc[q] + (double)kOverSlackUm) why = CBox::kOverfill;
            if (!std::isfinite(b.q[q]) || !std::isfinite(b.u[0][q]) || !std::isfinite(b.u[1][q]) || !std::isfinite(b.u[2][q])) why = CBox::kRange;
            had += c.f[m]; has += f;
        }
        if (!why && (has - had != ports || gCGate.force == 2)) why = CBox::kMass;
    }
    static bool inTrial = false;
    static int probed = 0;
    // (#6504 c2, print only) which cell each rejection is about, and what the watched cell holds in a trial substep
    static size_t watchQ = 0;
    static int64_t watchFill = 0;
    struct Seen {
        std::map<size_t, int64_t> worst; std::map<int, int64_t> cells; std::vector<int64_t> streaks; int64_t all = 0, other = 0, nx = 0, ny = 0;
        ~Seen() {
            if (!all && !other) return;
            std::printf("PC SUM overfill rejections %lld, other rejections %lld, runs in a row %zu, longest %lld\n", (long long)all, (long long)other, streaks.size(),
                        streaks.empty() ? 0ll : (long long)*std::max_element(streaks.begin(), streaks.end()));
            for (const auto& [q, n] : worst) std::printf("PC SUM worst cell %lld,%lld,%lld: %lld rejections\n", (long long)(q % nx) - 1, (long long)(q % ny / nx) - 1, (long long)(q / ny) - 1, (long long)n);
            for (const auto& [c, n] : cells) std::printf("PC SUM rejections with %d cells over the slack: %lld\n", c, (long long)n);
            std::fflush(stdout);
        }
    };
    static Seen seen;
    if (inTrial) watchFill = b.f[watchQ];
    if (CBox::probeOn() && !inTrial && why) {
        if (why != CBox::kOverfill) ++seen.other;
        else {
            int cells = 0; size_t worst = 0; int64_t most = INT64_MIN;
            for (const uint32_t q : P.touched) {
                int i, j, k;
                if (!inBox(q, i, j, k) || b.sol[q]) continue;
                const int64_t f = b.f[q];
                if (!(f > c.f[c.idx(i, j, k)] && (double)f > b.cc[q] + (double)kOverSlackUm)) continue;
                ++cells;
                if (f - (int64_t)b.cc[q] > most) most = f - (int64_t)b.cc[q], worst = q;
            }
            seen.nx = P.st(1); seen.ny = P.st(2);
            ++seen.all; ++seen.worst[worst]; ++seen.cells[cells];
            if (P.inRow == 0 || seen.streaks.empty()) seen.streaks.push_back(0);
            ++seen.streaks.back();
        }
    }
    // (#6504 C probe) D6504C_PROBE=1, print only: an overfilled box substep (the first 3 runs of rejections, then every 500th in a row)
    const bool probe = CBox::probeOn() && why == CBox::kOverfill && !inTrial && ((probed < 3 && P.inRow == 0) || P.inRow % 500 == 499);
    if (probe) {
        int cells = 0; size_t worst = 0, first = 0; int64_t most = 0; double sum = 0;
        for (const uint32_t q : P.touched) {
            int i, j, k;
            if (!inBox(q, i, j, k) || b.sol[q]) continue;
            const size_t m = c.idx(i, j, k);
            const int64_t f = b.f[q];
            if (!(f > c.f[m] && (double)f > b.cc[q] + (double)kOverSlackUm)) continue;
            const int64_t over = f - (int64_t)b.cc[q];
            if (!cells++) first = q;
            sum += (double)over;
            if (over > most) most = over, worst = q;
        }
        int wi, wj, wk; inBox(worst, wi, wj, wk);
        int64_t in = 0; for (const int64_t v : P.in) in += v;
        std::printf("PC REJECT tick %lld box (%d,%d) %dx%dx%d dt %lld us, prototype parts %d (last %.6f s), in a row before %lld: %d cells over cc + %lld um, their sum over %.0f um, worst %d,%d,%d over %lld um; ports %zu, port net in %lld um\n",
                    (long long)gCGate.atTick, gCGate.atX, gCGate.atY, nx, ny, nz, (long long)dtUs, b.probeParts, b.probeDt, (long long)P.inRow, cells, (long long)kOverSlackUm, sum, wi, wj, wk, (long long)most, c.ports.size(), (long long)in);
        ++probed;
        auto show = [&](size_t q) {
            int i, j, k; inBox(q, i, j, k);
            b.probeCell(q, c.f[c.idx(i, j, k)]);
            for (const Ghost& g : P.gs) {
                const size_t cellIn = g.in > 0 ? g.g + P.st(g.a) : g.g - P.st(g.a);
                if (cellIn != q) continue;
                const Cells::Port& pt = c.ports[g.port]; const Cells::External& e = c.exts[pt.ext];
                std::printf("PC  PORT on this cell: dir %d ext head %lld bed %lld avail %lld vel %.4f %.4f, ghost f %lld, port in %lld um\n", (int)pt.dir, (long long)e.head, (long long)e.bed, (long long)e.avail, e.vel[0] * 1e-9, e.vel[1] * 1e-9, (long long)g.f, (long long)P.in[g.port]);
            }
        };
        show(worst);
        if (first != worst) show(first);
        std::fflush(stdout);
    }
    if (why) {
        if (NoKeep()) { std::printf("D6504R REJECTED (%s) with no snapshot: the run is void\n", kWhy[why]); std::fflush(stdout); std::abort(); }
        const bool halve = level >= 0 && why == CBox::kOverfill;
        if (halve && level == 6) { // given up: the cell furthest over and its faces, before anything is put back
            static int printed = 0;
            size_t worst = 0; int64_t most = INT64_MIN;
            for (const uint32_t q : P.touched) {
                int i, j, k;
                if (inBox(q, i, j, k) && !b.sol[q] && b.f[q] > c.f[c.idx(i, j, k)] && (int64_t)b.f[q] - (int64_t)b.cc[q] > most) most = (int64_t)b.f[q] - (int64_t)b.cc[q], worst = q;
            }
            int i, j, k; inBox(worst, i, j, k);
            ++gCGate.givenUp;
            std::printf("HV GIVEN UP tick %lld box (%d,%d) piece %lld us (1/64): cell %d,%d,%d over its room by %lld um\n", (long long)gCGate.atTick, gCGate.atX, gCGate.atY, (long long)dtUs, i, j, k, (long long)most);
            if (printed++ < 20) b.probeCell(worst, c.f[c.idx(i, j, k)]);
            std::fflush(stdout);
        }
        P.putBack(); // the solver's own: face speeds, pressure start values, pieces
        for (auto& v : P.acc) std::fill(v.begin(), v.end(), 0);
        b.all = true; P.before.clear();
        if (halve && level < 6) { ++gCGate.retried; return kRetry; } // no clock, no sources: the caller walks this time again
        ++gTick.rejected[why];
        const int64_t n = ++gCGate.rejected;
        gCGate.rejectedUs += dtUs;
        ++P.inRow;
        gTick.inRow = std::max(gTick.inRow, P.inRow);
        gCGate.mostInRow = std::max<int64_t>(gCGate.mostInRow.load(), P.inRow);
        if (P.inRow == 1 || why != P.lastWhy || P.inRow % 1000 == 0) { // one line per box and run of rejections
            std::printf("D6504R tick %lld box (%d,%d) %dx%d: REJECTED (%s), %lld in a row, leftover %.3g um; state kept, no transfer; rejected so far %lld\n",
                        (long long)gCGate.atTick, gCGate.atX, gCGate.atY, nx, ny, kWhy[why], (long long)P.inRow, b.cappedLeft, (long long)n);
            std::fflush(stdout);
        }
        P.lastWhy = why;
        // nothing is booked on the 2D side; the cells (fills, momentum, heads, port speeds) and c.led.ports were not written
        for (Cells::External& e : c.exts) { e.net = 0; e.out = 0; e.mOut[0] = e.mOut[1] = 0; }
        std::fill(c.tx.begin(), c.tx.end(), 0); std::fill(c.ty.begin(), c.ty.end(), 0); std::fill(c.tz.begin(), c.tz.end(), 0);
        for (int j = 0; j < ny; ++j) { c.dirtyRow(j); c.rowAwake[j] = 1; } // tried again next substep, same step and tolerance
        if (probe) { // (#6504 c2 probe) the same substep again on copies of the box: dt / 1, 2, 4, 8, 16
            const int64_t rej0 = gCGate.rejected, us0 = gCGate.rejectedUs;
            watchQ = 0; int64_t most = INT64_MIN;
            for (const uint32_t q : P.touched) { // the cell furthest over in the rejected substep (b.f still holds it)
                int i, j, k;
                if (inBox(q, i, j, k) && !b.sol[q] && b.f[q] > c.f[c.idx(i, j, k)] && (int64_t)b.f[q] - (int64_t)b.cc[q] > most) most = (int64_t)b.f[q] - (int64_t)b.cc[q], watchQ = q;
            }
            const int64_t room = (int64_t)b.cc[watchQ];
            int wi, wj, wk; inBox(watchQ, wi, wj, wk);
            const int64_t had = c.f[c.idx(wi, wj, wk)];
            for (const int div : { 1, 2, 4, 8, 16 }) {
                Cells x = c;
                x.gate = std::make_shared<CGateState>(*c.gate);
                x.gate->p.b.coarse.reset();
                x.gate->p.inRow = 0;
                inTrial = true;
                int done = 0; const int64_t before = gCGate.rejected;
                int64_t first = 0, top = INT64_MIN, last = 0;
                for (; done < div && gCGate.rejected == before; ++done) {
                    CGate::attempt(x, std::max<int64_t>(1, dtUs / div), -1);
                    last = watchFill;
                    if (done == 0) first = watchFill - room;
                    top = std::max(top, watchFill - room);
                }
                inTrial = false;
                const bool no = gCGate.rejected != before;
                std::printf("PC TABLE dt/%d (%lld us): cell %d,%d,%d start %lld um, fill - room after the first substep %lld um, largest of %d substeps %lld um, last fill %lld um | %s, %d of %d substeps run\n",
                            div, (long long)(dtUs / div), wi, wj, wk, (long long)had, (long long)first, done, (long long)top, (long long)last, no ? "REJECTED" : "passes", done, div);
            }
            gCGate.rejected = rej0; gCGate.rejectedUs = us0;
            std::fflush(stdout);
        }
        c.applySources(); // the game's own inflow and the clock, not the solve's
        ++c.nSub;
        c.simUs += dtUs;
        return level == 6 && why == CBox::kOverfill ? kGivenUp : kOther;
    }
    ++gCGate.accepted;
    if (b.cutMost > 0) { ++gCGate.cutSubs; gCGate.cutMostUm = std::max<int64_t>(gCGate.cutMostUm.load(), b.cutMost); }
    if (b.cutMostP > 0) { ++gCGate.cutSubsP; gCGate.cutMostPUm = std::max<int64_t>(gCGate.cutMostPUm.load(), b.cutMostP); }
    if (P.inRow) {
        std::printf("D6504R tick %lld box (%d,%d): accepted again after %lld rejected in a row\n", (long long)gCGate.atTick, gCGate.atX, gCGate.atY, (long long)P.inRow);
        P.inRow = 0;
    }
    tp.emplace(d6504::pOut);
    // 5. back into the game's cells
    double speed = 0;
    for (int j = 0; j < ny; ++j) c.rowTop[j] = 0;
    std::vector<uint32_t> out_; // what this substep walked, and the last: what it wrote then may have to be written again
    std::set_union(P.touched.begin(), P.touched.end(), P.before.begin(), P.before.end(), std::back_inserter(out_));
    for (const uint32_t q_ : out_) {
        const size_t q = q_;
        int i, j, k;
        if (!inBox(q, i, j, k)) continue;
        const size_t m = c.idx(i, j, k);
        if (b.sol[q]) { c.sup[m] = 0; P.gf[q] = 0; for (int a = 0; a < 3; ++a) P.gp[a][q] = 0; continue; }
        const int64_t f = b.f[q], z = c.floorUm(k) + c.shareAt(m);
        c.f[m] = (int32_t)f;
        for (int a = 0; a < 3; ++a) {
            double v = (b.u[a][q] + b.u[a][q + P.st(a)]) / 2;
            v = std::max(-vmax, std::min(vmax, v));
            c.p[a][m] = f > 0 ? f * (int64_t)std::llround(v * 1e9) : 0;
            P.gp[a][q] = c.p[a][m];
            if (f >= 1000) speed = std::max({ speed, std::fabs(b.u[a][q]), std::fabs(b.u[a][q + P.st(a)]) });
        }
        P.gf[q] = f;
        c.sup[m] = b.sup[q];
        c.H[m] = f > 0 ? c.floorUm(k) + (int64_t)(b.sup[q] ? b.q[q] : std::max(0.0, b.q[q] - b.cap)) : z;
        if (f > 0) {
            c.rowTop[j] = std::max(c.rowTop[j], k + 1);
            gTick.overUm = std::max<int64_t>(gTick.overUm, f - (cap - c.shareAt(m)));
        }
    }
    gCGate.overMostUm = std::max<int64_t>(gCGate.overMostUm.load(), gTick.overUm);
    for (const uint32_t q_ : out_) {
        const size_t q = q_;
        const int i = (int)(q % P.st(1)) - 1, j = (int)(q % P.st(2) / P.st(1)) - 1, k = (int)(q / P.st(2)) - 1;
        if (i < 0 || j < 0 || k < 0 || i > nx || j > ny || k > nz) continue;
        if (j < ny && k < nz) c.tx[c.fxi(i, j, k)] = (int32_t)P.acc[0][q];
        if (i < nx && k < nz) c.ty[c.fyi(i, j, k)] = (int32_t)P.acc[1][q];
        if (i < nx && j < ny) c.tz[c.fzi(i, j, k)] = (int32_t)P.acc[2][q];
    }
    for (const uint32_t q : out_) for (int a = 0; a < 3; ++a) P.acc[a][q] = 0;
    P.before.swap(P.touched);
    // 6. the ports' books, as serialPortTotals
    for (Cells::External& e : c.exts) { e.net = 0; e.out = 0; e.mOut[0] = e.mOut[1] = 0; }
    for (Cells::Port& pt : c.ports) { pt.lastIn = 0; pt.u = 0; }
    for (const Ghost& g : P.gs) {
        Cells::Port& pt = c.ports[g.port];
        Cells::External& e = c.exts[pt.ext];
        pt.lastIn = P.in[g.port];
        pt.u = g.in * (int64_t)std::llround(b.u[g.a][g.face] * 1e9);
        e.net += pt.lastIn; e.total += pt.lastIn; e.out += P.out[g.port];
        c.led.ports += pt.lastIn;
    }
    for (size_t e = 0; e < c.exts.size(); ++e) for (int a = 0; a < 2; ++a) c.exts[e].mOut[a] = P.mom[a][e];
    tp.emplace(d6504::pRows);
    // 7. every row changed and stays awake; the window's substep from the fastest wet face
    for (int j = 0; j < ny; ++j) {
        c.dirtyRow(j);
        c.rowAwake[j] = 1;
        c.rowSpeed[j] = (int64_t)(speed * 1e6);
        if (c.rowAll[j]) { c.rowLo[j] = c.lowestOpen(j); c.rowAll[j] = 0; }
        c.rowHi[j] = std::max(0, c.wetHi(j));
    }
    c.applySources();
    ++c.nSub;
    c.simUs += dtUs;
    return kDone;
}

bool CGateShadowOn() {
    static const bool on = [] { const char* e = std::getenv("RAYLIBGAME_6504_SHADOW"); return e && e[0] == '1'; }();
    return on;
}

// The old code steps a copy of the box first, then the new code the box itself; everything a later substep or the game reads
// is compared byte for byte. RAYLIBGAME_6504_SHADOW_BREAK=<n>: one value is changed before the n-th comparison (does it see it?).
void CGateShadow::substep(Cells& c, int64_t dtUs) {
    Cells t = c;
    CGateOrig::substep(t, dtUs);
    c.gateOrig = t.gateOrig;
    CGate::substep(c, dtUs);
    static int64_t compared = 0, differing = 0, bytes = 0;
    ++compared;
    static const int64_t breakAt = [] { const char* e = std::getenv("RAYLIBGAME_6504_SHADOW_BREAK"); return e ? std::atoll(e) : 0; }();
    if (compared == breakAt && !c.f.empty()) t.f[t.f.size() / 2] ^= 1;
    std::string bad;
    auto same = [&](const char* name, const auto& a, const auto& b) {
        const size_t len = a.size() * sizeof(a[0]);
        bytes += (int64_t)len;
        if (a.size() != b.size() || (len && std::memcmp(a.data(), b.data(), len) != 0)) bad += std::string(" ") + name;
    };
    same("f", t.f, c.f); same("sup", t.sup, c.sup); same("H", t.H, c.H); same("tx", t.tx, c.tx); same("ty", t.ty, c.ty); same("tz", t.tz, c.tz);
    for (int a = 0; a < 3; ++a) same("p", t.p[a], c.p[a]);
    same("rowTop", t.rowTop, c.rowTop); same("rowHi", t.rowHi, c.rowHi); same("rowLo", t.rowLo, c.rowLo); same("rowSpeed", t.rowSpeed, c.rowSpeed); same("rowAwake", t.rowAwake, c.rowAwake);
    auto books = [](const Cells& x) {
        std::vector<int64_t> v;
        for (const Cells::External& e : x.exts) v.insert(v.end(), { e.net, e.out, e.total, e.mOut[0], e.mOut[1] });
        for (const Cells::Port& p : x.ports) v.insert(v.end(), { p.u, p.lastIn });
        for (const Cells::Source& s : x.sources) v.push_back(s.accMm3Us);
        v.insert(v.end(), { x.led.ports, x.led.sourced, x.nSub, x.simUs });
        return v;
    };
    same("books", books(t), books(c));
    std::vector<std::pair<const void*, size_t>> was, is;
    CGateOrig::spans(t, was); CGate::spans(c, is);
    if (compared == breakAt && !was.empty()) *(uint8_t*)was[0].first ^= 1;
    if (was.size() != is.size()) bad += " solver-arrays";
    else for (size_t n = 0; n < was.size(); ++n) {
        bytes += (int64_t)was[n].second;
        if (was[n].second != is[n].second || std::memcmp(was[n].first, is[n].first, was[n].second) != 0) bad += " solver-array-" + std::to_string(n);
    }
    if (!bad.empty()) {
        if (++differing <= 20) std::printf("D6504V DIFFERENT at box substep %lld (tick %lld):%s\n", (long long)compared, (long long)gCGate.atTick, bad.c_str());
    }
    if (compared % 50 == 0 || compared == 1) {
        std::printf("D6504V box substeps compared %lld, differing %lld, bytes %lld\n", (long long)compared, (long long)differing, (long long)bytes);
        std::fflush(stdout);
    }
}

void CGate::spans(const Cells& c, std::vector<std::pair<const void*, size_t>>& out) { // what capture() writes, as raw bytes
    out.clear();
    if (!c.gate) return;
    c.gate->p.arrays([&](const auto& v) { out.push_back({ v.data(), v.size() * sizeof v[0] }); });
}

void CGate::adopt(Cells& c, const Cells& o, int di, int dj) {
    if (!o.gate) return;
    if (!c.gate) c.gate = Make(c.cfg);
    CGatePorts &P = c.gate->p, &Q = o.gate->p;
    for (int k = 0; k < std::min(c.cfg.nz, o.cfg.nz); ++k)
        for (int j = 0; j < o.cfg.ny; ++j)
            for (int i = 0; i < o.cfg.nx; ++i) {
                if (!c.open(i + di, j + dj, k) || o.sol[o.idx(i, j, k)]) continue;
                const size_t a = Q.b.at(i, j, k), q = P.b.at(i + di, j + dj, k);
                P.b.all = true; P.b.q[q] = Q.b.q[a]; P.b.own[q] = Q.b.own[a]; P.full[q] = Q.full[a]; P.gf[q] = Q.gf[a];
                for (int ax = 0; ax < 3; ++ax) {
                    P.gp[ax][q] = Q.gp[ax][a]; P.b.pv[ax][q] = Q.b.pv[ax][a]; P.b.tr[ax][q] = Q.b.tr[ax][a];
                    const int bi = i - (ax == 0), bj = j - (ax == 1), bk = k - (ax == 2);
                    if (bi < 0 || bj < 0 || bk < 0 || o.sol[o.idx(bi, bj, bk)] || !c.open(bi + di, bj + dj, bk)) continue;
                    P.b.u[ax][q] = Q.b.u[ax][a]; P.b.rem[ax][q] = Q.b.rem[ax][a];
                }
            }
}

void CGate::capture(const Cells& c, StateOut& w) {
    w.u(c.gate != nullptr);
    if (!c.gate) return;
    c.gate->p.arrays([&](const auto& v) {
        w.u(v.size());
        for (const auto x : v) {
            uint64_t bits = 0;
            std::memcpy(&bits, &x, sizeof x);
            w.u(bits);
        }
    });
}

bool CGate::restore(Cells& c, StateIn& r) {
    if (r.u() == 0) return r.ok;
    c.gate = Make(c.cfg);
    c.gate->p.b.all = true;
    c.gate->p.arrays([&](auto& v) {
        if (r.u() != v.size()) r.fail();
        for (auto& x : v) {
            const uint64_t bits = r.u();
            std::memcpy(&x, &bits, sizeof x);
        }
    });
    return r.ok;
}

void CGatePrintTick(int64_t tick, int64_t raiseMostUm, int raisedCols, int64_t countedUm, int64_t countedMostUm) {
    static int64_t tiles0 = 0, refused0 = 0;
    const int64_t tiles = gPrintStats.tiles.load(), refused = gPrintStats.refused.load();
    std::printf("D6504C tick %lld: cap30 raise %.3f m in %d cols, counted %.3f m3 (most %.3f m); cell cap: tiles refused %lld edits refused %lld, peak %lld of %lld; "
                "boxes stepped %lld substeps %lld solver rounds %lld (decisions still open after 3 in %lld substeps) sweeps %lld most %lld full-changes %lld unconverged %lld left %.0f um overfill %.0f um; open most %lld (%.4f %% of wet cells); films most %lld (%lld um) in %lld substeps, face above to %lld mm/s, sets the step in %lld; rejected unconverged %lld range %lld overfill %lld mass %lld, most in a row %lld\n",
                (long long)tick, raiseMostUm * 1e-6, raisedCols, countedUm * 1e-6, countedMostUm * 1e-6, (long long)(tiles - tiles0), (long long)(refused - refused0),
                (long long)gPrintStats.peak.load(), (long long)gPrintStats.cap.load(), (long long)gTick.boxes, (long long)gTick.substeps, (long long)gTick.rounds, (long long)gTick.pending, (long long)gTick.sweeps,
                (long long)gTick.sweepsMost, (long long)gTick.fullChanges, (long long)gTick.unconverged, (double)gTick.leftUm, (double)gTick.overUm,
                (long long)gTick.openMost, gTick.openPpm * 1e-4, (long long)gTick.films, (long long)gTick.filmUm, (long long)gTick.filmSubs, (long long)gTick.filmMmS, (long long)gTick.filmDtSubs,
                (long long)gTick.rejected[CBox::kUnconverged], (long long)gTick.rejected[CBox::kRange], (long long)gTick.rejected[CBox::kOverfill], (long long)gTick.rejected[CBox::kMass], (long long)gTick.inRow);
    tiles0 = tiles; refused0 = refused;
    if (!gSolve.boxes.empty()) {
        static int64_t ticks = 0;
        static double sum = 0, worst = -1;
        static size_t worstBoxes = 0, worstCells = 0;
        size_t cells = 0;
        for (const auto& [box, c] : gSolve.boxes) cells += c;
        ++ticks; sum += gSolve.ms;
        if (gSolve.ms > worst) worst = gSolve.ms, worstBoxes = gSolve.boxes.size(), worstCells = cells;
        double load = -1;
        if (FILE* l = std::fopen("/proc/loadavg", "r")) { if (std::fscanf(l, "%lf", &load) != 1) load = -1; std::fclose(l); }
        std::printf("D6504T tick %lld: solver %s %.2f ms (filling the system %.2f ms more) boxes %zu cells %zu box-substeps %lld threads %d load %.1f | this process: ticks %lld average %.2f ms, worst %.2f ms (boxes %zu cells %zu)\n",
                    (long long)tick, CBox::coarseOn() ? "coarse" : "sweeps", gSolve.ms, gSolve.build, gSolve.boxes.size(), cells, (long long)gSolve.subs, gSolve.threads, load,
                    (long long)ticks, sum / ticks, worst, worstBoxes, worstCells);
    }
    gSolve = SolverTick{};
    gTick = TickStats{};
}

} // namespace swe

#ifdef RAYLIBGAME_UNIT_TESTS
// Checks of the seam as built, not the gate. A lake round a box of 8 x 8 columns: at rest, then with a sealed room under
// the box's floor broken open.
namespace {
template <class T> uint64_t HashOf(const T& t) { // FNV of the saved state
    std::vector<uint8_t> v; swe::StateOut w{ v }; t.captureState(w);
    uint64_t x = 1469598103934665603ull;
    for (const uint8_t b : v) x = (x ^ b) * 1099511628211ull;
    return x;
}
void SeamLake(bool room) {
    setenv("RAYLIBGAME_6504_C", "1", 1);
    swe::Config c2; c2.nx = 24; c2.ny = 24;
    swe::Config3 c3; c3.nx = 8; c3.ny = 8; c3.nz = 12;
    swe::Grid g(c2);
    swe::Cells c(c3);
    swe::Coupled s(g, c, 8, 8);
    const int64_t m = 1000000, level = 8 * m, floor = 4 * m;
    for (int j = 0; j < 24; ++j) for (int i = 0; i < 24; ++i) g.setBedUm(i, j, i >= 8 && i < 16 && j >= 8 && j < 16 ? swe::kBlockedBedUm : floor);
    for (int j = 0; j < 8; ++j) for (int i = 0; i < 8; ++i) for (int k = 0; k < 4; ++k)
        c.setSolid(i, j, k, !(room && i >= 2 && i < 5 && j >= 2 && j < 5 && k < 3));
    s.autoPorts(true, false);
    g.fillToLevelUm(level);
    for (int j = 0; j < 8; ++j) for (int i = 0; i < 8; ++i) for (int k = 4; k < 8; ++k) c.setFillUm(i, j, k, (int32_t)m);
    if (room) c.setSolid(3, 3, 3, false);
    const int64_t total = g.totalUm() + c.totalUm(), boxAt0 = c.totalUm();
    double high = -1e9, late = -1e9;
    const int64_t s0 = swe::gCGate.substeps, w0 = swe::gCGate.sweeps, u0 = swe::gCGate.unconverged, r0 = swe::gCGate.rejected;
    for (int t = 0; t < (room ? 600 : 200); ++t) {
        s.substep(25000);
        for (int j = 0; j < 8; ++j) for (int i = 0; i < 8; ++i)
            for (int k = c.nz() - 1; k >= 4; --k)
                if (c.fillUm(i, j, k) >= 10000) {
                    const double e = (k * m + c.fillUm(i, j, k) - level) * 1e-6;
                    high = std::max(high, e); if (t >= 200) late = std::max(late, e);
                    break;
                }
    }
    int64_t under = 0;
    for (int j = 0; j < 8; ++j) for (int i = 0; i < 8; ++i) for (int k = 0; k < 4; ++k) under += c.fillUm(i, j, k);
    const int64_t n = swe::gCGate.substeps - s0;
    std::printf("[ G ] %s: highest %+.4f m, after 5 s %+.4f; seam %lld um, under the floor %lld um, box gained %lld um; sweeps/substep %.0f over %lld substeps, unconverged %lld, rejected %lld, overfill %lld um, state %016llx grid %016llx\n",
                room ? "room broken open" : "rest", high, late, (long long)g.ledger().seam, (long long)under, (long long)(c.totalUm() - boxAt0),
                (double)(swe::gCGate.sweeps - w0) / (double)n, (long long)n, (long long)(swe::gCGate.unconverged - u0), (long long)(swe::gCGate.rejected - r0),
                (long long)swe::gCGate.overMostUm.load(), (unsigned long long)HashOf(c), (unsigned long long)HashOf(g));
    EXPECT_EQ(g.totalUm() + c.totalUm(), total);
    EXPECT_EQ(g.ledger().seam + c.ledger().ports, 0);
    if (room) { EXPECT_GT(under, 27 * m); }
    else { EXPECT_LT(std::llabs((long long)g.ledger().seam), 1000); EXPECT_LT(high, 0.001); }
    unsetenv("RAYLIBGAME_6504_C");
}
}
// (14442 p.2) a forced failure leaves cells, solver, grid and mass as before the box substep, at 1 / 4 / 16 threads.
// 1: the solve counts as unconverged (before any transfer); 2: the mass check fails after the whole substep. Red with
// RAYLIBGAME_6504_GUARD=off.
TEST(Swe3Gate, ForcedFailureLeavesState) {
    setenv("RAYLIBGAME_6504_C", "1", 1);
    swe::Config c2; c2.nx = 24; c2.ny = 24;
    swe::Config3 c3; c3.nx = 8; c3.ny = 8; c3.nz = 12;
    const int64_t m = 1000000, level = 8 * m, floor = 4 * m;
    for (int threads : { 1, 4, 16 }) {
        std::unique_ptr<JobSystem> js(threads > 1 ? new JobSystem(threads - 1) : nullptr);
        swe::Grid g(c2);
        swe::Cells c(c3);
        for (int j = 0; j < 24; ++j) for (int i = 0; i < 24; ++i) g.setBedUm(i, j, i >= 8 && i < 16 && j >= 8 && j < 16 ? swe::kBlockedBedUm : floor);
        for (int j = 0; j < 8; ++j) for (int i = 0; i < 8; ++i) for (int k = 0; k < 4; ++k) c.setSolid(i, j, k, !(i >= 2 && i < 5 && j >= 2 && j < 5 && k < 3));
        swe::Coupled s(g, c, 8, 8);
        s.setJobs(js.get());
        s.autoPorts(true, false);
        g.fillToLevelUm(level);
        for (int j = 0; j < 8; ++j) for (int i = 0; i < 8; ++i) for (int k = 4; k < 8; ++k) c.setFillUm(i, j, k, (int32_t)m);
        c.setSolid(3, 3, 3, false);
        const int64_t total = g.totalUm() + c.totalUm();
        for (int t = 0; t < 40; ++t) s.substep(25000);
        auto solver = [&] { std::vector<uint8_t> v; swe::StateOut w{ v }; swe::CGate::capture(c, w); return v; };
        for (int kind : { 1, 2 }) {
            s.readHeads();
            const uint64_t cells = c.stateHashFull(), grid = g.stateHashFull();
            const std::vector<uint8_t> own = solver();
            const int64_t had = g.totalUm() + c.totalUm(), ports = c.ledger().ports, r0 = swe::gCGate.rejected;
            swe::gCGate.force = kind;
            s.substepBox(25000);
            swe::gCGate.force = 0;
            EXPECT_EQ(c.stateHashFull(), cells) << kind << " " << threads;
            EXPECT_TRUE(solver() == own) << kind << " " << threads;
            EXPECT_EQ(g.stateHashFull(), grid) << kind << " " << threads;
            EXPECT_EQ(g.totalUm() + c.totalUm(), had) << kind << " " << threads;
            EXPECT_EQ(c.ledger().ports, ports) << kind << " " << threads;
            EXPECT_EQ(swe::gCGate.rejected - r0, 1) << kind << " " << threads;
            std::printf("[ G ] forced %d, %d threads: cells %016llx -> %016llx, grid %016llx -> %016llx, solver arrays equal %d, mass change %lld um\n", kind, threads,
                        (unsigned long long)cells, (unsigned long long)c.stateHashFull(), (unsigned long long)grid, (unsigned long long)g.stateHashFull(), (int)(solver() == own), (long long)(g.totalUm() + c.totalUm() - had));
        }
        for (int t = 0; t < 40; ++t) s.substep(25000);
        EXPECT_EQ(g.totalUm() + c.totalUm(), total);
        std::printf("[ G ] forced, %d threads: end state %016llx grid %016llx, mass change %lld um\n", threads, (unsigned long long)HashOf(c), (unsigned long long)HashOf(g), (long long)(g.totalUm() + c.totalUm() - total));
    }
    unsetenv("RAYLIBGAME_6504_C");
}
TEST(Swe3Gate, SeamLakeRests) { SeamLake(false); }
TEST(Swe3Gate, SeamRoomFills) { SeamLake(true); }
// (14092 p.5) a joint changes nothing: the room filling, state taken at substep 40, put into a fresh pair, both go on 100
TEST(Swe3Gate, StateJoin) {
    setenv("RAYLIBGAME_6504_C", "1", 1);
    swe::Config c2; c2.nx = 24; c2.ny = 24;
    swe::Config3 c3; c3.nx = 8; c3.ny = 8; c3.nz = 12;
    const int64_t m = 1000000, level = 8 * m, floor = 4 * m;
    auto make = [&](swe::Grid& g, swe::Cells& c) {
        for (int j = 0; j < 24; ++j) for (int i = 0; i < 24; ++i) g.setBedUm(i, j, i >= 8 && i < 16 && j >= 8 && j < 16 ? swe::kBlockedBedUm : floor);
        for (int j = 0; j < 8; ++j) for (int i = 0; i < 8; ++i) for (int k = 0; k < 4; ++k) c.setSolid(i, j, k, !(i >= 2 && i < 5 && j >= 2 && j < 5 && k < 3));
    };
    swe::Grid g(c2), g2(c2);
    swe::Cells c(c3), d(c3);
    make(g, c); make(g2, d);
    swe::Coupled s(g, c, 8, 8);
    s.autoPorts(true, false);
    g.fillToLevelUm(level);
    for (int j = 0; j < 8; ++j) for (int i = 0; i < 8; ++i) for (int k = 4; k < 8; ++k) c.setFillUm(i, j, k, (int32_t)m);
    c.setSolid(3, 3, 3, false); make(g2, d); d.setSolid(3, 3, 3, false);
    swe::Coupled s2(g2, d, 8, 8);
    s2.autoPorts(true, false);
    for (int t = 0; t < 40; ++t) s.substep(25000);
    std::vector<uint8_t> a, b;
    swe::StateOut wa{ a }, wb{ b };
    g.captureState(wa);
    c.captureState(wb);
    swe::StateIn ra{ a.data(), a.data() + a.size() }, rb{ b.data(), b.data() + b.size() };
    ASSERT_TRUE(g2.restoreState(ra));
    ASSERT_TRUE(d.restoreState(rb));
    for (int t = 0; t < 100; ++t) { s.substep(25000); s2.substep(25000); }
    std::vector<uint8_t> x, y, gx, gy;
    swe::StateOut wx{ x }, wy{ y }, wgx{ gx }, wgy{ gy };
    c.captureState(wx); d.captureState(wy);
    g.captureState(wgx); g2.captureState(wgy);
    std::printf("[ G ] join: cells state %zu bytes, equal %d; grid equal %d; state %016llx grid %016llx; rejected so far %lld\n", x.size(), (int)(x == y), (int)(gx == gy), (unsigned long long)HashOf(c), (unsigned long long)HashOf(g), (long long)swe::gCGate.rejected.load());
    EXPECT_TRUE(x == y);
    EXPECT_TRUE(gx == gy);
    unsetenv("RAYLIBGAME_6504_C");
}
#endif
