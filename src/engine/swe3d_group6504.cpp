// (#6504) DIAG, never merged: the test round of way (a), "group levels" (rules: coordinator-7 note 2026-12-31-6504-group-rules).
// Core: Cells::groups6504 / openings6504 / moves6504, behind Config3::group6504. Harness below: today's solver and the switch on
// the same cells.
#include "swe3d.h"
#include "swe_div.h"

#include <algorithm>

namespace swe {

using i128 = __int128;

// One face between a member and water (or air) outside its group, or a port of a member.
struct Opening6504 {
    size_t mem = 0, out = SIZE_MAX;  // the member; the cell outside, or SIZE_MAX at a port
    size_t face = 0;
    int axis = 0, sgn = 1;           // sgn: +1 when +axis runs into the group
    int port = -1, ext = -1;
    int64_t h = 0;                   // outside head
    int64_t wetIn = 0, wetOut = 0;   // wet height for water coming in (0: it only takes) and going out, um
    int64_t col = 0;                 // the outside column (ports: after all of the box's)
    int64_t in = 0, ou = 0;          // this substep's transfer, um, one of them 0
};

struct Group6504 {
    std::vector<int32_t> gid;        // per cell: its group + 1, 0 none
    std::vector<size_t> mem;         // members, group after group
    std::vector<size_t> memAt, opAt; // where a group's members and openings start (one more than there are groups)
    std::vector<Opening6504> op;
    std::vector<int64_t> L;          // per group: its level
    std::vector<uint8_t> flows;
    std::vector<size_t> off;         // scratch
    std::vector<int> ord, add;
    std::vector<int64_t> extIn;
    int top = 0;                     // st6504 is 0 at and over this layer
};

namespace {
// 0.6 sqrt(2 g dh) in um/s, dh in um; at most the solver's speed cap
inline int64_t OrificeUmS(int64_t dh, int64_t vmaxUmS) {
    return dh <= 0 ? 0 : std::min<int64_t>(vmaxUmS, (int64_t)ISqrt((uint64_t)(19620000ll * dh)) * 6 / 10);
}
inline int AxisOf6504(PortDir d) { return d == PortDir::West || d == PortDir::East ? 0 : d == PortDir::Down ? 2 : 1; }
} // namespace

// Members, their groups, each group's openings and its level. Serial, all rows, from the fills and the stored heads.
void Cells::groups6504() {
    if (!grp6504) { grp6504 = std::make_shared<Group6504>(); grp6504->gid.assign(f.size(), 0); st6504.assign(f.size(), 0); }
    Group6504& G = *grp6504;
    const int nx = cfg.nx, ny = cfg.ny, nz = cfg.nz;
    const size_t lay = (size_t)nx * ny;
    int top = 0;
    for (int j = 0; j < ny; ++j) top = std::max(top, rowTop[j]);
    for (int k = top; k < G.top; ++k) std::fill_n(st6504.begin() + (size_t)k * lay, lay, (uint8_t)0);
    G.top = top;
    for (size_t c : G.mem) G.gid[c] = 0;
    G.mem.clear(); G.memAt.assign(1, 0); G.op.clear(); G.opAt.assign(1, 0); G.L.clear(); G.flows.clear();
    for (int k = top - 1; k >= 0; --k) {
        uint8_t* s = &st6504[(size_t)k * lay];
        const size_t c0 = (size_t)k * lay;
        for (size_t q = 0; q < lay; ++q) {
            const size_t c = c0 + q;
            if (sol[c] || !sup[c] || f[c] < capAt(c) - ten[c]) { s[q] = 0; continue; }
            s[q] = k == nz - 1 || sol[c + lay] || st6504[c + lay] == 2 ? 2 : 1;
        }
    }
    const int64_t vmaxUmS = (int64_t)cfg.maxSpeedMmS * 1000;
    auto clampCap = [&](int64_t v) { return std::min<int64_t>(cap, std::max<int64_t>(0, v)); };
    for (size_t c0 = 0; c0 < (size_t)top * lay; ++c0) {
        if (st6504[c0] != 2 || G.gid[c0] != 0) continue;
        const int id = (int)G.memAt.size();
        size_t rd = G.mem.size();
        G.mem.push_back(c0); G.gid[c0] = id;
        while (rd < G.mem.size()) {
            const size_t c = G.mem[rd++];
            const int k = (int)(c / lay), j = (int)((c / nx) % ny), i = (int)(c % nx);
            auto join = [&](size_t n) { if (st6504[n] == 2 && G.gid[n] == 0) { G.gid[n] = id; G.mem.push_back(n); } };
            if (k > 0) join(c - lay);
            if (k + 1 < nz) join(c + lay);
            const int64_t fl = floorUm(k);
            for (int q = 0; q < 5; ++q) {                    // west, east, south, north; down (a port only)
                const int a = q / 2, up = q & 1;
                if (q == 4 && k > 0) break;
                const bool edge = q == 0 ? i == 0 : q == 1 ? i == nx - 1 : q == 2 ? j == 0 : q == 3 ? j == ny - 1 : true;
                Opening6504 o;
                o.mem = c; o.axis = a; o.sgn = up ? -1 : 1;
                o.face = a == 0 ? fxi(i + up, j, k) : a == 1 ? fyi(i, j + up, k) : fzi(i, j, 0);
                if (!edge) {
                    const size_t n = a == 0 ? (up ? c + 1 : c - 1) : (up ? c + nx : c - nx);
                    if (sol[n]) continue;
                    if (st6504[n] == 2) { join(n); continue; }
                    const int64_t zb = std::max(shareAt(c), shareAt(n));
                    o.out = n;
                    o.col = (int64_t)(n % lay);
                    o.h = std::max(sup[n] ? Hs[n] : fl + shareAt(n), fl + (zb + cap) / 2);
                    o.wetIn = sup[n] && f[n] > 0 ? clampCap(shareAt(n) + std::min(f[n], capAt(n)) - zb) : 0;
                    o.wetOut = cap - zb;
                } else {
                    const int pi = portAt(a, i + (a == 0 ? up : 0), j + (a == 1 ? up : 0), k);
                    if (pi < 0) continue;
                    const External& e = exts[ports[pi].ext];
                    const int64_t z = fl + shareAt(c);
                    o.port = pi; o.ext = ports[pi].ext;
                    o.col = (int64_t)lay + o.ext;
                    if (q == 4) {
                        if (e.bed >= z) continue;
                        o.h = std::max(e.head, z);
                        o.wetIn = e.head >= z && e.avail > 0 ? cap : 0;
                        o.wetOut = cap;
                    } else {
                        const int64_t bottom = std::max(z, e.bed), tp = fl + cap;
                        if (bottom >= tp) continue;
                        o.h = std::max(e.head, (bottom + tp) / 2);
                        o.wetIn = e.avail > 0 ? clampCap(std::min(e.head, tp) - bottom) : 0;
                        o.wetOut = clampCap(tp - bottom);
                    }
                }
                G.op.push_back(o);
            }
        }
        // the level at which what comes in goes out
        const size_t a = G.opAt.back(), b = G.op.size();
        int64_t lo = INT64_MAX, hi = INT64_MIN;
        for (size_t q = a; q < b; ++q) { lo = std::min(lo, G.op[q].h); if (G.op[q].wetIn > 0) hi = std::max(hi, G.op[q].h); }
        int64_t L = lo;
        bool flow = false;
        if (a < b && hi > lo) {
            auto net = [&](int64_t at) {                     // in - out at level at; falls as the level rises
                int64_t s = 0;
                for (size_t q = a; q < b; ++q) {
                    const Opening6504& o = G.op[q];
                    if (o.h > at) { if (o.wetIn > 0) s += OrificeUmS(o.h - at, vmaxUmS) * o.wetIn; }
                    else if (o.h < at) s -= OrificeUmS(at - o.h, vmaxUmS) * o.wetOut;
                }
                return s;
            };
            int64_t x = lo, y = hi;                          // net(x) >= 0
            while (y - x > 1) { const int64_t m = x + (y - x) / 2; if (net(m) >= 0) x = m; else y = m; }
            L = net(y) >= 0 ? y : x;
            bool in = false, out = false;
            for (size_t q = a; q < b; ++q) { in = in || (G.op[q].wetIn > 0 && G.op[q].h - L >= 2); out = out || L - G.op[q].h >= 2; }
            flow = in && out;
        }
        if (a < b) for (size_t q = G.memAt.back(); q < G.mem.size(); ++q) H[G.mem[q]] = L;
        G.L.push_back(L);
        G.flows.push_back(flow ? 1 : 0);
        G.memAt.push_back(G.mem.size());
        G.opAt.push_back(b);
    }
    // the rows of the openings that flow, and their neighbours, are computed too
    G.add.clear();
    for (size_t g = 0; g + 1 < G.opAt.size(); ++g) {
        if (!G.flows[g]) continue;
        for (size_t q = G.opAt[g]; q < G.opAt[g + 1]; ++q) {
            const Opening6504& o = G.op[q];
            const int j = (int)((o.mem / nx) % ny), jo = o.out == SIZE_MAX ? j : (int)((o.out / nx) % ny);
            for (int r = std::max(0, std::min(j, jo) - 1); r <= std::min(ny - 1, std::max(j, jo) + 1); ++r) G.add.push_back(r);
        }
    }
    std::sort(G.add.begin(), G.add.end());
    G.add.erase(std::unique(G.add.begin(), G.add.end()), G.add.end());
    size_t had = proc.size();
    for (int r : G.add)
        if (!std::binary_search(proc.begin(), proc.begin() + had, r)) { proc.push_back(r); dirtyRow(r); passHeads(r); }
    if (proc.size() > had) {
        std::sort(proc.begin(), proc.end());
        for (size_t g = 0; g + 1 < G.opAt.size(); ++g)       // passHeads wrote the members' own heads again
            if (G.opAt[g] < G.opAt[g + 1]) for (size_t q = G.memAt[g]; q < G.memAt[g + 1]; ++q) H[G.mem[q]] = G.L[g];
    }
}

// The transfers through the groups' openings. Serial, after passFaces (which left these faces at 0). In = out for each group.
void Cells::openings6504() {
    Group6504& G = *grp6504;
    const size_t lay = (size_t)cfg.nx * cfg.ny;
    const int64_t vmaxUmS = (int64_t)cfg.maxSpeedMmS * 1000;
    auto faceT = [&](const Opening6504& o) -> int32_t& { return o.axis == 0 ? tx[o.face] : o.axis == 1 ? ty[o.face] : tz[o.face]; };
    // what cell c gives (or gets) through its faces as they stand
    auto raw = [&](size_t c, bool in) {
        const int k = (int)(c / lay), j = (int)((c / cfg.nx) % cfg.ny), i = (int)(c % cfg.nx);
        const int64_t t[6] = { -(int64_t)tx[fxi(i, j, k)], tx[fxi(i + 1, j, k)], -(int64_t)ty[fyi(i, j, k)], ty[fyi(i, j + 1, k)],
                               -(int64_t)tz[fzi(i, j, k)], tz[fzi(i, j, k + 1)] };
        int64_t s = 0;
        for (int64_t v : t) s += std::max<int64_t>(0, in ? -v : v);
        return s;
    };
    G.extIn.assign(exts.size(), 0);
    for (const Port& pt : ports) {
        const int a = AxisOf6504(pt.dir), s = pt.dir == PortDir::West || pt.dir == PortDir::South || pt.dir == PortDir::Down ? 1 : -1;
        const int32_t T = a == 0 ? tx[fxi(pt.dir == PortDir::West ? 0 : cfg.nx, pt.j, pt.k)]
                        : a == 1 ? ty[fyi(pt.i, pt.dir == PortDir::South ? 0 : cfg.ny, pt.k)] : tz[fzi(pt.i, pt.j, 0)];
        G.extIn[pt.ext] += std::max<int64_t>(0, (int64_t)s * T);
    }
    for (size_t g = 0; g + 1 < G.opAt.size(); ++g) {
        if (!G.flows[g]) continue;
        const int a = (int)G.opAt[g], b = (int)G.opAt[g + 1];
        const int64_t L = G.L[g];
        int64_t hi = INT64_MIN, lo = INT64_MAX;
        for (int q = a; q < b; ++q) {
            Opening6504& o = G.op[q];
            o.in = o.ou = 0;
            if (o.h > L && o.wetIn > 0) { o.in = (int64_t)((i128)OrificeUmS(o.h - L, vmaxUmS) * curDtUs * o.wetIn / ((i128)1000000 * cap)); hi = std::max(hi, o.h); }
            else if (o.h < L) { o.ou = (int64_t)((i128)OrificeUmS(L - o.h, vmaxUmS) * curDtUs * o.wetOut / ((i128)1000000 * cap)); lo = std::min(lo, o.h); }
        }
        if (hi == INT64_MIN || lo == INT64_MAX) continue;
        // the openings of one side with the same key together move at most lim(key's first opening)
        auto cut = [&](int64_t Opening6504::*t, auto key, auto lim) {
            G.ord.clear();
            for (int q = a; q < b; ++q) if (G.op[q].*t > 0) G.ord.push_back(q);
            std::sort(G.ord.begin(), G.ord.end(), [&](int x, int y) { const int64_t kx = key(G.op[x]), ky = key(G.op[y]); return kx != ky ? kx < ky : x < y; });
            for (size_t x = 0; x < G.ord.size();) {
                size_t y = x;
                int64_t sum = 0, most = 0;
                const int64_t kk = key(G.op[G.ord[x]]);
                for (; y < G.ord.size() && key(G.op[G.ord[y]]) == kk; ++y) { sum += G.op[G.ord[y]].*t; most = std::max(most, lim(G.op[G.ord[y]])); }
                if (sum > most) for (size_t z = x; z < y; ++z) { int64_t& v = G.op[G.ord[z]].*t; v = (int64_t)((i128)v * most / sum); }
                x = y;
            }
        };
        auto gap = [&](const Opening6504& o) { return (int64_t)std::llabs(o.h - L) / 2; };
        auto column = [](const Opening6504& o) { return o.col; };
        cut(&Opening6504::in, column, gap);
        cut(&Opening6504::ou, column, gap);
        // donors: a cell outside gives what its other faces leave, a 2D column what its other ports leave, a member what it holds
        cut(&Opening6504::in, [](const Opening6504& o) { return o.ext >= 0 ? -1 - (int64_t)o.ext : (int64_t)o.out; },
            [&](const Opening6504& o) { return std::max<int64_t>(0, o.ext >= 0 ? exts[o.ext].avail - G.extIn[o.ext] : f[o.out] - raw(o.out, false)); });
        cut(&Opening6504::ou, [](const Opening6504& o) { return (int64_t)o.mem; }, [&](const Opening6504& o) { return (int64_t)f[o.mem]; });
        // receivers: a cell takes its room; a full one with open sky its column's (its excess goes up the column, moves6504)
        cut(&Opening6504::ou, [&](const Opening6504& o) { return o.ext >= 0 ? -1 - (int64_t)o.ext : st6504[o.out] == 1 ? (int64_t)(f.size() + o.out % lay) : (int64_t)o.out; },
            [&](const Opening6504& o) {
                if (o.ext >= 0) return INT64_MAX;
                int64_t room = (int64_t)capAt(o.out) - f[o.out] - raw(o.out, true);
                if (st6504[o.out] == 1)
                    for (size_t u = o.out + lay; u < f.size() && !sol[u]; u += lay) room += std::max<int64_t>(0, (int64_t)capAt(u) - f[u]);
                return std::max<int64_t>(0, room);
            });
        int64_t sIn = 0, sOut = 0;
        for (int q = a; q < b; ++q) sIn += G.op[q].in, sOut += G.op[q].ou;
        const int64_t M = std::min({ sIn, sOut, (hi - lo) / 2 });
        auto fit = [&](int64_t Opening6504::*t, int64_t sum) {
            if (sum <= M) return;
            int64_t left = M;
            G.ord.clear();
            for (int q = a; q < b; ++q) {
                int64_t& v = G.op[q].*t;
                if (v <= 0) continue;
                const int64_t w = (int64_t)((i128)v * M / sum);
                if (w < v) G.ord.push_back(q);
                v = w; left -= w;
            }
            for (int q : G.ord) { if (left == 0) break; ++(G.op[q].*t); --left; }   // the rounding, at most 1 um a face
        };
        fit(&Opening6504::in, sIn);
        fit(&Opening6504::ou, sOut);
        for (int q = a; q < b; ++q) {
            const Opening6504& o = G.op[q];
            faceT(o) = (int32_t)(o.sgn * (o.in - o.ou));
            if (o.ext >= 0) G.extIn[o.ext] += o.in;
        }
    }
}

void Cells::touch6504(size_t c) {
    const int k = (int)(c / ((size_t)cfg.nx * cfg.ny)), j = (int)((c / cfg.nx) % cfg.ny);
    wakeRow(j);
    if (f[c] > 0) { rowTop[j] = std::max(rowTop[j], k + 1); rowTopN[j] = std::max(rowTopN[j], k + 1); }
    const int64_t d = f[c] >= capAt(c) ? (int64_t)cfg.slotK * cap + f[c] : f[c];       // as applySources
    int64_t v = 0;
    if (f[c] > 0) for (const auto& a : p) v = std::max<int64_t>(v, std::llabs(a[c] / f[c]));
    rowSpeed[j] = std::max<int64_t>(rowSpeed[j], cflSpeed((int64_t)ISqrt((uint64_t)(9810000ll * d)), v / 1000));
}

// Takes up to want um from the top of the water that stands on cell c (itself last, if self) and puts it into cell to
// (SIZE_MAX: nowhere, the caller books it); keepXY: it keeps its sideways velocity. Returns what it took.
int64_t Cells::takeTop6504(size_t c, int64_t want, size_t to, bool keepXY, bool self) {
    const size_t lay = (size_t)cfg.nx * cfg.ny;
    size_t t = c;
    while (t + lay < f.size() && !sol[t + lay] && st6504[t + lay] == 1) t += lay;      // the full cells on it
    if (st6504[t] == 1 && t + lay < f.size() && !sol[t + lay] && sup[t + lay] && f[t + lay] > 0) t += lay;   // and the slab on them
    int64_t got = 0;
    for (; got < want && (t > c || (self && t == c)); t -= lay) {
        const int64_t x = std::min<int64_t>(want - got, f[t]);
        if (x > 0) {
            const int64_t was = f[t];
            for (int a = 0; a < 3; ++a) {
                const int64_t m = (int64_t)DivI128((i128)p[a][t] * x, was);
                p[a][t] = x == was ? 0 : p[a][t] - m;
                if (keepXY && a < 2 && to != SIZE_MAX) p[a][to] += m;
            }
            f[t] -= (int32_t)x;
            if (to != SIZE_MAX) f[to] += (int32_t)x;
            got += x;
            touch6504(t);
        }
        if (t < lay) break;
    }
    if (got > 0 && to != SIZE_MAX) touch6504(to);
    return got;
}

// Excess and deficit of the cells that were full at the start of the substep. Serial, after passCells.
void Cells::moves6504() {
    Group6504& G = *grp6504;
    const int nx = cfg.nx;
    const size_t lay = (size_t)nx * cfg.ny;
    // x um out of cell c into cell u, its sideways velocity kept or not
    auto move = [&](size_t c, size_t u, int64_t x, bool keepXY) {
        const int64_t was = f[c];
        for (int a = 0; a < 3; ++a) {
            const int64_t m = (int64_t)DivI128((i128)p[a][c] * x, was);
            p[a][c] = x == was ? 0 : p[a][c] - m;
            if (keepXY && a < 2) p[a][u] += m;
        }
        f[c] -= (int32_t)x; f[u] += (int32_t)x;
        touch6504(c); touch6504(u);
    };
    auto openSky = [&](auto&& one) {
        for (int k = 0; k < G.top; ++k)
            for (int j : proc)
                for (size_t c = idx(0, j, k), e = c + nx; c < e; ++c)
                    if (st6504[c] == 1 && f[c] != capAt(c)) one(c);
    };
    const size_t groups = G.L.size();
    auto offCap = [&](size_t g) {
        G.off.clear();
        for (size_t q = G.memAt[g]; q < G.memAt[g + 1]; ++q) if (f[G.mem[q]] != capAt(G.mem[q])) G.off.push_back(G.mem[q]);
        std::sort(G.off.begin(), G.off.end());
    };
    // the group's surfaces outside, by head, one per cell or 2D column
    std::vector<int> surf;
    auto surfaces = [&](size_t g, bool lowFirst) {
        surf.clear();
        for (size_t q = G.opAt[g]; q < G.opAt[g + 1]; ++q) surf.push_back((int)q);
        auto id = [&](int q) { const Opening6504& o = G.op[q]; return o.ext >= 0 ? (int64_t)f.size() + o.ext : (int64_t)o.out; };
        std::sort(surf.begin(), surf.end(), [&](int x, int y) {
            const int64_t hx = G.op[x].h, hy = G.op[y].h;
            return hx != hy ? (hx < hy) == lowFirst : id(x) != id(y) ? id(x) < id(y) : x < y;
        });
        surf.erase(std::unique(surf.begin(), surf.end(), [&](int x, int y) { return id(x) == id(y); }), surf.end());
    };
    // at a member's port: x um more into the box (or out of it), booked with the port's transfer; the water has no speed
    auto book = [&](const Opening6504& o, int64_t x) {
        (o.axis == 0 ? tx : o.axis == 1 ? ty : tz)[o.face] += (int32_t)(o.sgn * x);
        for (int a = 0; a < 3; ++a) (o.axis == 0 ? mx : o.axis == 1 ? my : mz)[a][o.face] = 0;
        wakeRow((int)((o.mem / nx) % cfg.ny));
    };

    // ---- All excess ----
    openSky([&](size_t c) {
        for (size_t u = c + lay; f[c] > capAt(c) && u < f.size() && !sol[u]; u += lay)
            if (const int64_t x = std::min<int64_t>(f[c] - capAt(c), capAt(u) - f[u]); x > 0) move(c, u, x, true);
    });
    for (size_t g = 0; g < groups; ++g) {
        offCap(g);
        if (G.off.empty()) continue;
        size_t lack = 0;
        bool ready = false;
        for (size_t c : G.off) {
            while (f[c] > capAt(c)) {                        // the members against each other first
                while (lack < G.off.size() && f[G.off[lack]] >= capAt(G.off[lack])) ++lack;
                if (lack == G.off.size()) break;
                const size_t u = G.off[lack];
                move(c, u, std::min<int64_t>(f[c] - capAt(c), capAt(u) - f[u]), false);
            }
            if (f[c] <= capAt(c)) continue;
            if (!ready) { surfaces(g, true); ready = true; }
            for (bool went = true; went && f[c] > capAt(c);) {
                went = false;
                for (int q : surf) {
                    const Opening6504& o = G.op[q];
                    int64_t x = f[c] - capAt(c);
                    if (x <= 0) break;
                    if (o.ext >= 0) { f[c] -= (int32_t)x; touch6504(c); book(o, -x); went = true; break; }
                    size_t u = o.out;
                    while (u < f.size() && !sol[u] && f[u] >= capAt(u)) u += lay;
                    if (u >= f.size() || sol[u]) continue;
                    move(c, u, std::min<int64_t>(x, capAt(u) - f[u]), false);
                    went = true;
                }
            }
        }
    }
    // ---- All deficit ----
    openSky([&](size_t c) { if (f[c] < capAt(c)) takeTop6504(c, (int64_t)capAt(c) - f[c], c, true, false); });
    bool extReady = false;
    for (size_t g = 0; g < groups; ++g) {
        offCap(g);
        bool ready = false;
        for (size_t c : G.off) {
            if (f[c] >= capAt(c)) continue;
            if (!ready) { surfaces(g, false); ready = true; }
            for (int q : surf) {
                const Opening6504& o = G.op[q];
                const int64_t want = (int64_t)capAt(c) - f[c];
                if (want <= 0) break;
                if (o.wetIn <= 0) continue;
                if (o.ext >= 0) {                            // no more than the column has left
                    if (!extReady) {
                        extReady = true;
                        G.extIn.assign(exts.size(), 0);
                        for (const Port& pt : ports) {
                            const int a = AxisOf6504(pt.dir), s = pt.dir == PortDir::West || pt.dir == PortDir::South || pt.dir == PortDir::Down ? 1 : -1;
                            const int32_t T = a == 0 ? tx[fxi(pt.dir == PortDir::West ? 0 : cfg.nx, pt.j, pt.k)]
                                            : a == 1 ? ty[fyi(pt.i, pt.dir == PortDir::South ? 0 : cfg.ny, pt.k)] : tz[fzi(pt.i, pt.j, 0)];
                            G.extIn[pt.ext] += std::max<int64_t>(0, (int64_t)s * T);
                        }
                    }
                    const int64_t x = std::min(want, exts[o.ext].avail - G.extIn[o.ext]);
                    if (x <= 0) continue;
                    G.extIn[o.ext] += x;
                    f[c] += (int32_t)x;
                    touch6504(c);
                    book(o, x);
                } else {
                    takeTop6504(o.out, want, c, false, true);
                }
            }
        }
    }
}

} // namespace swe

#ifdef RAYLIBGAME_UNIT_TESTS
#include "jobsystem.h"

#include <gtest/gtest.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <string>
#include <sys/stat.h>
#include <vector>

namespace {
using namespace swe;

constexpr double kTwoG = 19.62;

double Load() { double l = 0; if (FILE* f = std::fopen("/proc/loadavg", "r")) { if (std::fscanf(f, "%lf", &l) != 1) l = 0; std::fclose(f); } return l; }

// One scene: a box alone, or a box in a 2D grid (g and s set). Heights in metres on the box's datum.
struct Scene {
    std::unique_ptr<Grid> g;
    std::unique_ptr<Cells> c;
    std::unique_ptr<Coupled> s;
    int ox = 0, oy = 0;
    double lake = 0;                    // the lake's level at the start
    std::vector<uint8_t> room;          // per box cell: counts as the room
    double roomCap = 0;                 // m3
    int sliceJ = 0;                     // the row drawn
    void step() { if (s) s->step(25000); else c->step(25000); }
    int64_t massErr() const { return s ? std::max<int64_t>(std::llabs(s->massErrorUm()), std::llabs(s->seamErrorUm())) : std::llabs(c->massErrorUm()); }
    size_t at(int i, int j, int k) const { return ((size_t)k * c->ny() + j) * c->nx() + i; }
};

struct Sample {
    double top = -1e9, top50 = -1e9;    // highest water over the lake, m: any, and cells holding 0.5 m or more
    double head = -1e9;                 // highest head of a supported wet cell over the lake
    double over = 0;                    // supported cell over capacity, um: largest
    int overN = 0;                      // supported cells over by more than 1 mm
    double fallOver = 0, fallOverV = 0; // falling cells over capacity: largest um, and all of it m3
    double E = 0, room = 0, v = 0;
};

Sample Measure(const Scene& sc) {
    const Cells& c = *sc.c;
    Sample m;
    const double K = c.config().group6504 ? 0.0 : c.config().slotK;
    for (int k = 0; k < c.nz(); ++k)
        for (int j = 0; j < c.ny(); ++j)
            for (int i = 0; i < c.nx(); ++i) {
                const int64_t f = c.solid(i, j, k) ? 0 : c.fillUm(i, j, k);
                if (f <= 0) continue;
                const double fm = f * 1e-6, cc = c.openUm(i, j, k) * 1e-6, z = c.cellFloorUm(i, j, k) * 1e-6, o = std::max(0.0, fm - cc);
                const double t = z + std::min(fm, cc) - sc.lake;
                m.top = std::max(m.top, t);
                if (fm >= 0.5) m.top50 = std::max(m.top50, t);
                if (c.supported(i, j, k)) {
                    m.head = std::max(m.head, c.headUm(i, j, k) * 1e-6 - sc.lake);
                    m.over = std::max(m.over, o * 1e6);
                    if (o > 1e-3) ++m.overN;
                } else if (o > 0) { m.fallOver = std::max(m.fallOver, o * 1e6); m.fallOverV += o; }
                double v2 = 0;
                for (int a = 0; a < 3; ++a) { const double v = (double)c.momentum(i, j, k, a) / (double)f * 1e-9; v2 += v * v; }
                m.v = std::max(m.v, std::sqrt(v2));
                m.E += fm * (z + 0.5 * std::min(fm, cc)) + o * cc * 0.5 + 0.5 * K * o * o + fm * v2 / kTwoG;
                if (!sc.room.empty() && sc.room[sc.at(i, j, k)]) m.room += fm;
            }
    if (sc.g)
        for (int j = 0; j < sc.g->ny(); ++j)
            for (int i = 0; i < sc.g->nx(); ++i) {
                if (i >= sc.ox && i < sc.ox + c.nx() && j >= sc.oy && j < sc.oy + c.ny()) continue;
                const double d = sc.g->depthUm(i, j) * 1e-6;
                if (d <= 0) continue;
                const double t = sc.g->surfaceUm(i, j) * 1e-6 - sc.lake;
                m.top = std::max(m.top, t);
                if (d >= 0.5) m.top50 = std::max(m.top50, t);
            }
    return m;
}

// The lines, over a run
struct Result {
    double first5 = -1e9, after5 = -1e9, first5b = -1e9, after5b = -1e9, firstAt = 0, head = -1e9;
    double over = 0, overAt = 0, fallOver = 0, fallOverV = 0;
    int overTicks = 0, eTicks = 0;
    double eWorst = -1e9, eAt = 0;      // largest (energy change - head x volume let in) of a tick, m3 x m
    double roomEnd = 0, room95 = -1, vmax = 0;
    std::vector<double> ms;
    int64_t mass = 0, subs = 0;
    uint64_t hash = 0;
    double med() const { std::vector<double> q = ms; std::nth_element(q.begin(), q.begin() + q.size() / 2, q.end()); return q[q.size() / 2]; }
    double sum() const { double t = 0; for (double v : ms) t += v; return t; }
};

// The lines' tolerance for the energy: integer rounding only, 0.02 m3 x m a tick. Fixed before the first run.
constexpr double kETol = 0.02;

void DumpSlice(const Scene& sc, FILE* f, double t) {
    const Cells& c = *sc.c;
    std::fprintf(f, "T %.2f %d %d %.3f\n", t, c.nx(), c.nz(), sc.lake);
    for (int k = c.nz() - 1; k >= 0; --k) {
        for (int i = 0; i < c.nx(); ++i) std::fprintf(f, "%d ", c.solid(i, sc.sliceJ, k) ? -1 : c.fillUm(i, sc.sliceJ, k));
        std::fprintf(f, "\n");
    }
}

template <class F>
Result Play(Scene& sc, double seconds, const char* dump, F&& each) {
    Result r;
    FILE* df = nullptr;
    if (dump) {
        mkdir("/cache/6504group", 0777);
        df = std::fopen((std::string("/cache/6504group/") + dump).c_str(), "w");
        if (df) DumpSlice(sc, df, 0);
    }
    double e0 = Measure(sc).E, sup0 = sc.c->diagSupply;
    const int64_t sub0 = sc.c->substeps();
    const int n = (int)std::lround(seconds * 40);
    for (int q = 1; q <= n; ++q) {
        const auto a = std::chrono::steady_clock::now();
        sc.step();
        r.ms.push_back(std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count());
        const double t = q * 0.025;
        const Sample m = Measure(sc);
        if (q <= 200) { if (m.top > r.first5) r.first5 = m.top, r.firstAt = t; r.first5b = std::max(r.first5b, m.top50); }
        else { r.after5 = std::max(r.after5, m.top); r.after5b = std::max(r.after5b, m.top50); }
        r.head = std::max(r.head, m.head);
        if (m.over > r.over) r.over = m.over, r.overAt = t;
        r.overTicks += m.overN > 0;
        r.fallOver = std::max(r.fallOver, m.fallOver);
        r.fallOverV = std::max(r.fallOverV, m.fallOverV);
        r.vmax = std::max(r.vmax, m.v);
        const double de = m.E - e0 - (sc.c->diagSupply - sup0);
        if (de > r.eWorst) r.eWorst = de, r.eAt = t;
        r.eTicks += de > kETol;
        e0 = m.E; sup0 = sc.c->diagSupply;
        r.mass = std::max(r.mass, sc.massErr());
        r.roomEnd = m.room;
        if (r.room95 < 0 && m.room >= 0.95 * sc.roomCap) r.room95 = t;
        if (df && q <= 200 && q % 20 == 0) DumpSlice(sc, df, t);
        each(q, m);
    }
    r.subs = sc.c->substeps() - sub0;
    r.hash = sc.s ? sc.s->stateHash() : sc.c->stateHash();
    if (df) std::fclose(df);
    return r;
}
Result Play(Scene& sc, double seconds, const char* dump = nullptr) { return Play(sc, seconds, dump, [](int, const Sample&) {}); }

void Print(const char* name, bool grp, const Scene& sc, const Result& r) {
    std::printf("[ G ] %s %s: splash %.3f m (at %.2f s; cells >= 0.5 m: %.3f), after 5 s %.3f (%.3f) | head over lake %.2f | room %.2f of %.0f = %+.2f %%, 95 %% at %.2f s | mass %lld\n",
                name, grp ? "GROUP" : "today", r.first5, r.firstAt, r.first5b, r.after5, r.after5b, r.head, r.roomEnd, sc.roomCap,
                sc.roomCap > 0 ? 100 * (r.roomEnd / sc.roomCap - 1) : 0.0, r.room95, (long long)r.mass);
    std::printf("[ G ] %s %s: supported over cap %.1f um at %.2f s, in %d ticks; falling over cap %.1f um, %.3f m3 | energy over supply: worst tick %+.4f at %.2f s, %d ticks > %.2f | vmax %.1f | ms median %.3f sum %.0f, substeps %lld, load %.0f | hash %016llx\n",
                name, grp ? "GROUP" : "today", r.over, r.overAt, r.overTicks, r.fallOver, r.fallOverV, r.eWorst, r.eAt, r.eTicks, kETol, r.vmax,
                r.med(), r.sum(), (long long)r.subs, Load(), (unsigned long long)r.hash);
    std::fflush(stdout);
}

// The port case, after seed 1234's mine: the box covers only y < 0 of the hole at (0, 0); lake 20.8 m deep all round (2D), bed at
// 10 m. The hole: an r2 upright shaft from the bed down to 2 m; its rows y 0 and 1 are 2D columns (setBedUm), its row y -1
// box cells. The room: three r3 spheres, centres 5 m under the bed at (0, -3), (4, -3), (8, -3), box cells. Box 32 x 16
// at (-15, -16) as on 1234. At t = 0 the hole is dug: the lake's water stands as it did, the dug cells are dry, and the 2D
// columns keep their depth over the lowered bed. Chosen before the first run.
constexpr int kPBed = 10, kPLakeUm = 30800000;
Scene PortCase(bool grp, JobSystem* js, bool atRest = false) {
    Scene sc;
    Config c2;
    c2.nx = 64; c2.ny = 48; c2.cellMm = 1000;
    Config3 c3;
    c3.nx = 32; c3.ny = 16; c3.nz = 46; c3.group6504 = grp;
    sc.ox = 16; sc.oy = 12;                                   // the hole at grid (31, 28)
    const int hx = sc.ox + 15, hy = sc.oy + 16;
    sc.g = std::make_unique<Grid>(c2);
    sc.c = std::make_unique<Cells>(c3);
    sc.s = std::make_unique<Coupled>(*sc.g, *sc.c, sc.ox, sc.oy);
    sc.s->setJobs(js);
    sc.lake = kPLakeUm * 1e-6;
    sc.sliceJ = 13;                                           // y = -3, the room's middle
    auto shaft = [](int dx, int dy) { return dx * dx + dy * dy < 4; };
    for (int j = 0; j < c2.ny; ++j)
        for (int i = 0; i < c2.nx; ++i) {
            if (i >= sc.ox && i < sc.ox + c3.nx && j >= sc.oy && j < sc.oy + c3.ny) { sc.g->setBedUm(i, j, kBlockedBedUm); continue; }
            sc.g->setBedUm(i, j, kPBed * 1000000);
        }
    sc.g->fillToLevelUm(kPLakeUm);
    for (int dy = 0; dy < 2; ++dy)
        for (int dx = -1; dx <= 1; ++dx)
            if (shaft(dx, dy)) sc.g->setBedUm(hx + dx, hy + dy, 2000000);
    if (atRest) sc.g->fillToLevelUm(kPLakeUm);
    Cells& c = *sc.c;
    sc.room.assign((size_t)c3.nx * c3.ny * c3.nz, 0);
    for (int k = 0; k < c3.nz; ++k)
        for (int j = 0; j < c3.ny; ++j)
            for (int i = 0; i < c3.nx; ++i) {
                const int dx = i - 15, dy = j - 16;
                bool in = false;
                for (int q = 0; q < 3; ++q) {
                    const double z = k + 0.5 - (kPBed - 5), w = 9.0 - (dx - 4 * q) * (dx - 4 * q) - (dy + 3) * (dy + 3);
                    in = in || (w > 0.0625 && std::fabs(z) < std::sqrt(w));
                }
                const bool hole = k < kPBed && k >= 2 && shaft(dx, dy);
                if (k < kPBed && !in && !hole) { c.setSolid(i, j, k, true); continue; }
                if (k < kPBed && in) { sc.room[sc.at(i, j, k)] = 1; sc.roomCap += 1; }
                if (k >= kPBed || atRest) c.setFillUm(i, j, k, (int32_t)std::clamp<int64_t>(kPLakeUm - (int64_t)k * 1000000, 0, 1000000));
            }
    sc.s->autoPorts(true, false);
    return sc;
}

// What the port row at the hole does (e.vel toward the box against the free jet for the head at the cell's middle)
Result RunPort(Scene& sc, double seconds, const char* dump, bool talk) {
    double velMost = -1e9, velJet = 0, velAt = 0, uMost = 0, ratio = 0;
    Result r = Play(sc, seconds, dump, [&](int q, const Sample& m) {
        const Cells& c = *sc.c;
        for (int p = 0; p < c.portCount(); ++p) {
            int i, j, k; PortDir d;
            c.portFace(p, &i, &j, &k, &d);
            if (d != PortDir::North || i != 15 || k >= kPBed) continue;
            const double v = -c.extVelE9(c.portExt(p), 1) * 1e-9, jet = std::sqrt(kTwoG * std::max(0.0, sc.lake - (k + 0.5)));
            if (v > velMost) velMost = v, velJet = jet, velAt = q * 0.025;
            ratio = std::max(ratio, v / jet);
            uMost = std::max(uMost, c.portSpeedE9(p) * 1e-9);
            if (talk && k == 4 && (q <= 40 ? q % 4 == 0 : q <= 200 ? q % 20 == 0 : q % 400 == 0))
                std::printf("[ G ]   t %6.3f port cell (0,-1,k4): fill %.3f sup %d, port speed %.2f, e.vel to the box %.2f, free jet %.2f, 2D level %.2f | top %+.2f head %+.2f energy %.0f room %.1f\n",
                            q * 0.025, c.fillUm(i, j, k) * 1e-6, (int)c.supported(i, j, k), c.portSpeedE9(p) * 1e-9, v, jet, c.extHeadUm(c.portExt(p)) * 1e-6, m.top, m.head, m.E, m.room);
        }
    });
    std::printf("[ G ] port row under the bed: most e.vel toward the box %.2f m/s at %.2f s (free jet there %.2f), largest ratio %.2f; most port speed %.2f m/s; let in %.1f m3, head x volume %.0f\n",
                velMost, velAt, velJet, ratio, uMost, sc.c->diagIn, sc.c->diagSupply);
    return r;
}

// The gate of the round: today's solver must fail this case (water over 3 m above the lake, or a head over 1 m above it)
TEST(Group6504, PortCaseToday) {
    JobSystem js(4);
    Scene sc = PortCase(false, &js);
    const Result r = RunPort(sc, 60, "port_today.txt", true);
    Print("port case", false, sc, r);
    const bool fails = r.first5 > 3 || r.after5 > 3 || r.head > 1;
    std::printf("[ G ] today's solver %s the port case\n", fails ? "FAILS" : "PASSES");
    EXPECT_TRUE(fails) << "the case proves nothing";
}

// ---- The round ----

// The closed box: a flat lake of lakeM over an r2 hole at (sx, sy) into a room of three r3 spheres, centres roomM under the bed
// (RunThreeStart's geometry of diag/s0-c-tall-5887, room depth free). Room and hole dry, or (full) all water at rest at the level
Scene Closed(bool grp, int roomM, int lakeM, int sx, int sy, JobSystem* js, int64_t fullToUm = 0) {
    Scene sc;
    const int bed = roomM + 4;
    Config3 c3;
    c3.nx = 26; c3.ny = 9; c3.nz = bed + lakeM + 10; c3.group6504 = grp;
    sc.c = std::make_unique<Cells>(c3);
    sc.c->setJobs(js);
    sc.lake = fullToUm ? bed + fullToUm * 1e-6 : bed + lakeM;
    sc.sliceJ = 4;
    sc.room.assign((size_t)c3.nx * c3.ny * c3.nz, 0);
    for (int k = 0; k < c3.nz; ++k)
        for (int j = 0; j < c3.ny; ++j)
            for (int i = 0; i < c3.nx; ++i) {
                const int dx = i - 13, dy = j - 4;
                const double z = k + 0.5 - (bed - roomM);
                bool in = false;
                for (int q = 0; q < 3; ++q) {
                    const double w = 9.0 - (dx - 4 * q) * (dx - 4 * q) - dy * dy;
                    in = in || (w > 0.0625 && std::fabs(z) < std::sqrt(w));
                }
                in = in && k < bed;
                const bool hole = (dx - sx) * (dx - sx) + (dy - sy) * (dy - sy) < 4 && z > 0 && k < bed;
                if (k < bed && !in && !hole) { sc.c->setSolid(i, j, k, true); continue; }
                if (in) { sc.room[sc.at(i, j, k)] = 1; sc.roomCap += 1; }
                const int64_t level = fullToUm ? (int64_t)bed * 1000000 + fullToUm : (int64_t)(bed + lakeM) * 1000000;
                if (k >= bed || fullToUm) sc.c->setFillUm(i, j, k, (int32_t)std::clamp<int64_t>(level - (int64_t)k * 1000000, 0, 1000000));
            }
    return sc;
}

void RoomCase(const char* name, int roomM, int lakeM, int sx, int sy, const char* dump) {
    JobSystem js(4);
    for (const bool grp : { false, true }) {
        Scene sc = Closed(grp, roomM, lakeM, sx, sy, &js);
        const std::string file = dump ? std::string(dump) + (grp ? "_group.txt" : "_today.txt") : std::string();
        Print(name, grp, sc, Play(sc, 60, dump ? file.c_str() : nullptr));
    }
}
TEST(Group6504, Room20Lake30) { RoomCase("room 20 m, lake 30, hole a", 20, 30, 0, 0, nullptr); }
TEST(Group6504, Room298aLake30) { RoomCase("room 298 m3, lake 30, hole a", 10, 30, 0, 0, "a30"); }
TEST(Group6504, Room298bLake30) { RoomCase("room 298 m3, lake 30, hole b", 10, 30, 1, 0, nullptr); }
TEST(Group6504, Room298cLake30) { RoomCase("room 298 m3, lake 30, hole c", 10, 30, 0, 1, nullptr); }
TEST(Group6504, Room20Lake90) { RoomCase("room 20 m, lake 90, hole a", 20, 90, 0, 0, nullptr); }
TEST(Group6504, Room298aLake90) { RoomCase("room 298 m3, lake 90, hole a", 10, 90, 0, 0, nullptr); }
TEST(Group6504, Room298bLake90) { RoomCase("room 298 m3, lake 90, hole b", 10, 90, 1, 0, nullptr); }
TEST(Group6504, Room298cLake90) { RoomCase("room 298 m3, lake 90, hole c", 10, 90, 0, 1, nullptr); }

TEST(Group6504, PortCaseGroup) {
    JobSystem js(4);
    Scene sc = PortCase(true, &js);
    const Result r = RunPort(sc, 60, "port_group.txt", true);
    Print("port case", true, sc, r);
}

// Old and new in turns, 3 rounds of the first 10 s
TEST(Group6504, Timing) {
    JobSystem js(4);
    const char* names[4] = { "room 20 m, lake 30", "room 298 a, lake 30", "room 20 m, lake 90", "port case" };
    for (int w = 0; w < 4; ++w)
        for (int round = 0; round < 3; ++round)
            for (const bool grp : { false, true }) {
                Scene sc = w == 3 ? PortCase(grp, &js) : Closed(grp, w == 1 ? 10 : 20, w == 2 ? 90 : 30, 0, 0, &js);
                const double l0 = Load();
                const Result r = Play(sc, 10);
                std::printf("[ G ] time %s round %d %s: tick median %.3f ms, mean %.3f, substeps %lld, per substep %.3f ms, load %.0f..%.0f\n", names[w], round,
                            grp ? "GROUP" : "today", r.med(), r.sum() / r.ms.size(), (long long)r.subs, r.sum() / r.subs, l0, Load());
                std::fflush(stdout);
            }
}

TEST(Group6504, Threads) {
    for (int w = 0; w < 2; ++w)
        for (int n : { 1, 4, 16 }) {
            JobSystem js(n);
            Scene sc = w ? PortCase(true, n == 1 ? nullptr : &js) : Closed(true, 10, 30, 0, 0, n == 1 ? nullptr : &js);
            for (int q = 0; q < 400; ++q) sc.step();
            std::printf("[ G ] threads %d, %s, 10 s: hash %016llx\n", n, w ? "port case" : "room 298 a", (unsigned long long)(sc.s ? sc.s->stateHash() : sc.c->stateHash()));
        }
}

// A lake over a full room, 60 s: nothing moves
TEST(Group6504, Rest) {
    JobSystem js(4);
    for (int w = 0; w < 4; ++w) {
        Scene sc = w == 3 ? PortCase(true, &js, true) : Closed(true, w == 2 ? 10 : 20, 30, 0, 0, &js, w == 1 ? 30400000 : 30000000);
        std::vector<int32_t> was;
        auto fills = [&] {
            std::vector<int32_t> v;
            for (int k = 0; k < sc.c->nz(); ++k) for (int j = 0; j < sc.c->ny(); ++j) for (int i = 0; i < sc.c->nx(); ++i) v.push_back(sc.c->fillUm(i, j, k));
            if (sc.g) for (int j = 0; j < sc.g->ny(); ++j) for (int i = 0; i < sc.g->nx(); ++i) v.push_back((int32_t)sc.g->depthUm(i, j));
            return v;
        };
        was = fills();
        const Result r = Play(sc, 60);
        const std::vector<int32_t> now = fills();
        int64_t most = 0;
        for (size_t q = 0; q < now.size(); ++q) most = std::max<int64_t>(most, std::llabs((int64_t)now[q] - was[q]));
        std::printf("[ G ] rest %s: most change of a cell or column %lld um after 60 s, vmax %.9f m/s, awake rows %d, mass %lld\n",
                    w == 0 ? "room 20, lake 30.0" : w == 1 ? "room 20, lake 30.4" : w == 2 ? "room 298 a, lake 30.0" : "port case, lake 20.8",
                    (long long)most, r.vmax, sc.c->awakeRows(), (long long)r.mass);
    }
}

// A river of depthM at 1 m/s through a box with a 3 m pit under it (full); deck: rock from the start surface up over 3 of its columns
struct RiverOut { double v = 0, up = 0, near = 0, box = 0; };
RiverOut River(bool grp, int depthM, bool deck, JobSystem* js) {
    Scene sc;
    Config c2;
    c2.nx = 60; c2.ny = 6; c2.cellMm = 1000;
    c2.edge[East] = Edge::ManningOutflow;
    c2.edgeSlopeE6[East] = (int)std::lround(900.0 / std::pow(depthM, 4.0 / 3.0));       // 1 m/s at this depth, n 0.03
    Config3 c3;
    c3.nx = 10; c3.ny = 6; c3.nz = 3 + depthM + 3; c3.originZUm = -3000000; c3.group6504 = grp;
    sc.ox = 25; sc.oy = 0;
    sc.g = std::make_unique<Grid>(c2);
    sc.c = std::make_unique<Cells>(c3);
    sc.s = std::make_unique<Coupled>(*sc.g, *sc.c, 25, 0);
    sc.s->setJobs(js);
    sc.lake = depthM;
    for (int j = 0; j < 6; ++j)
        for (int i = 0; i < 60; ++i) {
            if (i >= 25 && i < 35) { sc.g->setBedUm(i, j, kBlockedBedUm); continue; }
            sc.g->setDepthUm(i, j, depthM * 1000000);
        }
    for (int j = 0; j < 6; ++j) {
        for (int i = 0; i <= 60; ++i) if (i < 25 || i > 35) sc.g->setFaceVelE9(0, i, j, 1000000000);
        sc.g->setSourceMm3s(0, j, (int64_t)depthM * 1000000000);
        for (int i = 0; i < 10; ++i)
            for (int k = 0; k < c3.nz; ++k) {
                if (k < 3 && (i < 2 || i > 7)) { sc.c->setSolid(i, j, k, true); continue; }
                if (deck && k >= 3 + depthM && i >= 4 && i <= 6) { sc.c->setSolid(i, j, k, true); continue; }
                if (k >= 3 + depthM) continue;
                sc.c->setFillUm(i, j, k, 1000000);
                if (k >= 3) sc.c->setVelE9(i, j, k, 0, 1000000000);
            }
    }
    sc.s->autoPorts(true, false);
    RiverOut o;
    int n = 0;
    int64_t flips = 0, lateFlips = 0, roofedTicks = 0;
    std::vector<uint8_t> was(18 * depthM, 0);
    double vLo = 1e9, vHi = -1e9;
    const Result r = Play(sc, 60, nullptr, [&](int q, const Sample&) {
        const Cells& c = *sc.c;
        if (deck) {
            size_t x = 0;
            for (int k = 3; k < 3 + depthM; ++k) for (int j = 0; j < 6; ++j) for (int i = 4; i <= 6; ++i, ++x) {
                const uint8_t now = c.roofed6504(i, j, k);
                roofedTicks += now;
                if (q > 1 && now != was[x]) { ++flips; if (q > 2200) ++lateFlips; }
                was[x] = now;
            }
        }
        if (q <= 2200) return;
        double p = 0, f = 0;
        for (int k = 3; k < c.nz(); ++k) for (int j = 0; j < 6; ++j) for (int i = 0; i < 10; ++i) if (!c.solid(i, j, k)) { p += c.momentum(i, j, k, 0) * 1e-9; f += c.fillUm(i, j, k); }
        const double v = f > 0 ? p / f : 0;
        vLo = std::min(vLo, v); vHi = std::max(vHi, v);
        o.v += v; ++n;
        double up = 0, nr = 0;
        for (int j = 0; j < 6; ++j) up += sc.g->surfaceUm(8, j) * 1e-6 / 6, nr += sc.g->surfaceUm(24, j) * 1e-6 / 6;
        o.up += up; o.near += nr; o.box += f * 1e-6 / (deck ? 42.0 + 18 : 60.0);
    });
    o.v /= n; o.up /= n; o.near /= n; o.box /= n;
    std::printf("[ G ] river %d m%s %s: mean speed in the box 55-60 s %.4f m/s (%.3f..%.3f), 2D level 17 m upstream %.4f, beside the box %.4f, water over the bed in the box %.4f m | splash %.3f | over cap %.1f um in %d ticks | energy worst %+.4f, %d ticks | mass %lld | ms median %.3f\n",
                depthM, deck ? " under a deck" : "", grp ? "GROUP" : "today", o.v, vLo, vHi, o.up, o.near, o.box, std::max(r.first5, r.after5), r.over, r.overTicks, r.eWorst, r.eTicks, (long long)r.mass, r.med());
    if (deck && grp) std::printf("[ G ] deck cells (%d): %lld changes roofed/open from tick to tick in 60 s, %lld of them in the last 5 s; roofed in %.1f %% of cell ticks\n",
                                 18 * depthM, (long long)flips, (long long)lateFlips, 100.0 * roofedTicks / (2400.0 * 18 * depthM));
    std::fflush(stdout);
    return o;
}
TEST(Group6504, River) {
    JobSystem js(4);
    for (int d : { 1, 2 }) {
        const RiverOut a = River(false, d, false, &js), b = River(true, d, false, &js);
        std::printf("[ G ] river %d m: speed GROUP / today %+.2f %%\n", d, 100 * (b.v / a.v - 1));
        if (d == 1) {
            const RiverOut da = River(false, d, true, &js), db = River(true, d, true, &js);
            std::printf("[ G ] deck backup beside the box: today %+.3f m, GROUP %+.3f m; 17 m upstream: today %+.3f, GROUP %+.3f\n", da.near - a.near, db.near - b.near, da.up - a.up, db.up - b.up);
        }
    }
}

// A closed full group with 1 m3/s put into its middle
TEST(Group6504, SourceInClosedGroup) {
    for (const bool grp : { false, true }) {
        Config3 c3;
        c3.nx = c3.ny = c3.nz = 5; c3.group6504 = grp;
        Cells c(c3);
        for (int k = 0; k < 5; ++k) for (int j = 0; j < 5; ++j) for (int i = 0; i < 5; ++i) c.setFillUm(i, j, k, 1000000);
        c.setSourceMm3s(2, 2, 2, 1000000000);
        double first = -1;
        for (int q = 1; q <= 400; ++q) {
            c.step(25000);
            int64_t most = 0, all = 0;
            for (int k = 0; k < 5; ++k) for (int j = 0; j < 5; ++j) for (int i = 0; i < 5; ++i) { const int64_t o = c.fillUm(i, j, k) - 1000000; most = std::max(most, o); all += o; }
            if (first < 0 && most > 1000) first = q * 0.025;
            if (q == 1 || q == 40 || q == 400)
                std::printf("[ G ] source 1 m3/s in a closed 125 m3 %s: t %.3f s, most in a cell %.3f mm over, all cells %.3f m3 over, over 1 mm from %.3f s, mass %lld\n",
                            grp ? "GROUP" : "today", q * 0.025, most * 1e-3, all * 1e-6, first, (long long)c.massErrorUm());
        }
    }
}

} // namespace
#endif
