// (#4176 b, c) 3D water cells with momentum and the seam to the 2D grid: see swe3d.h for the model and the units.
#include <cmath>
#include "swe3d.h"
#include "swe_div.h"

#include "jobsystem.h"

#include <algorithm>
#include <cstdlib>

namespace swe {

namespace {

using i128 = __int128;

constexpr int64_t kG = 9810;          // g = 9.81 m/s^2 as 1e-9 m/s of speed per microsecond
constexpr int64_t kE9 = 1000000000;   // 1e-9 m/s per m/s

constexpr int64_t kFilmUm = 1000;    // donors thinner than 1 mm round their transfer away from zero (else a film or a
                                     // droplet whose transfer is under half a micrometre never moves)
// The two shares below are per substep, whatever its length: finer steps brake the water more (known, #5365). Don't scale them with
// dt: with less mixing per substep, lakes over cells with a bottom share blow up (#5363; numbers at passLimit's mix).
constexpr int kFullMixShift = 4;     // full supported neighbours exchange 1/16 of their velocity difference per substep
constexpr int kSlabMixShift = 6;     // slabs sideways: biharmonic, 1/64 of 3 (vb - vc) - (va - vd) (passLimit)

// n / d rounded half away from zero (d > 0): mirror symmetric, so a mirrored scene gives a mirrored state.
inline int64_t RoundDiv(i128 n, i128 d) {
    return n >= 0 ? (int64_t)DivI128(n + d / 2, d) : -(int64_t)DivI128(-n + d / 2, d);
}
// n / d rounded away from zero (d > 0)
inline int64_t CeilDiv(i128 n, i128 d) { return n >= 0 ? (int64_t)DivI128(n + d - 1, d) : -(int64_t)DivI128(-n + d - 1, d); }
constexpr int kRemBits = 15;         // (#5365) a face's remainder is kept in 2^-15 um, at most half a micrometre either way
inline int64_t Clamp64(int64_t v, int64_t lo, int64_t hi) { return v < lo ? lo : v > hi ? hi : v; }

// Inward sign of a port: +1 when "into the box" is the +axis direction.
inline int InSign(PortDir d) { return (d == PortDir::West || d == PortDir::South || d == PortDir::Down) ? 1 : -1; }
inline int AxisOf(PortDir d) { return d == PortDir::West || d == PortDir::East ? 0 : d == PortDir::Down ? 2 : 1; }

} // namespace

Cells::Cells(const Config3& c) : cfg(c) {
    cfg.nx = std::max(1, cfg.nx); cfg.ny = std::max(1, cfg.ny); cfg.nz = std::max(1, cfg.nz);
    cfg.cellMm = std::max(1, cfg.cellMm);
    cfg.slotK = std::max(1, cfg.slotK);
    cfg.cflPressurePermille = std::max(1, cfg.cflPressurePermille);
    pressQ16 = ((int64_t)cfg.cflPermille << 16) / cfg.cflPressurePermille;
    cap = cfg.cellMm * 1000;
    tension = (int32_t)((int64_t)cap * std::max(0, std::min(999, cfg.tensionPermille)) / 1000);
    const int nx = cfg.nx, ny = cfg.ny, nz = cfg.nz;
    size_t cells = (size_t)nx * ny * nz;
    sol.assign(cells, 0); sup.assign(cells, 0);
    f.assign(cells, 0); fOut.assign(cells, 0); limRem.assign(cells, 0); limFace.assign(cells, 0); H.assign(cells, 0); Hs.assign(cells, 0); ten.assign(cells, tension);
    size_t fx = (size_t)(nx + 1) * ny * nz, fy = (size_t)nx * (ny + 1) * nz, fz = (size_t)nx * ny * (nz + 1);
    for (int a = 0; a < 3; ++a) {
        p[a].assign(cells, 0); pN[a].assign(cells, 0);
        mx[a].assign(fx, 0); my[a].assign(fy, 0); mz[a].assign(fz, 0);
    }
    tx.assign(fx, 0); ty.assign(fy, 0); tz.assign(fz, 0);
    rx.assign(fx, 0); ry.assign(fy, 0); rz.assign(fz, 0);
    rowRem.assign(ny, 0);
    qNum.assign(cells, 0); qDen.assign(cells, 0);
    cx.assign(fx, 0); cy.assign(fy, 0); cz.assign(fz, 0);
    rowCutN.assign(ny, 0); rowCutUm.assign(ny, 0);
    ax.assign(fx, 0); ay.assign(fy, 0); az.assign(fz, 0);
    portW.assign((size_t)ny * nz, -1); portE.assign((size_t)ny * nz, -1);
    portS.assign((size_t)nx * nz, -1); portN.assign((size_t)nx * nz, -1);
    portD.assign((size_t)nx * ny, -1);
    rowSpeed.assign(ny, 0);
    rowAwake.assign(ny, 1);
    rowIdleDtUs.assign(ny, 0);
    rowPorts.assign(ny, {});
    rowHash.assign(ny, 0);
    rowDirty.assign(ny, 1);                          // (#4908) no row hashed yet
    dirtyRows.resize(ny);
    for (int j = 0; j < ny; ++j) dirtyRows[j] = j;
    rowChg.assign(ny, 1);                            // (#4901) nothing read yet
    rowTop.assign(ny, 0); rowTopN.assign(ny, 0); rowHi.assign(ny, nz); rowLo.assign(ny, 0); rowAll.assign(ny, 1);
    bandHi.assign(ny, nz); bandLo.assign(ny, 0);
    rowExts.assign(ny, {});
}

// (#5813) The layers of row j a substep computes: from its lowest open layer to two above the highest water in it and its two
// neighbour rows, or in a 2D column beside or under one of its ports, and no less than the layers of its last computation
// (what water left is computed once more, to its empty value). rowAll: every layer, once, after the rock or everything changed.
void Cells::setBand(int j) {
    if (rowAll[j] || !cfg.skipDryLayers) { bandLo[j] = 0; bandHi[j] = cfg.nz; return; }
    bandLo[j] = rowLo[j];
    bandHi[j] = std::max(wetHi(j), rowHi[j]);
}

int Cells::wetHi(int j) const {
    int top = rowTop[j];
    if (j > 0) top = std::max(top, rowTop[j - 1]);
    if (j + 1 < cfg.ny) top = std::max(top, rowTop[j + 1]);
    for (int e : rowExts[j]) {
        const External& x = exts[e];
        if (x.head > cfg.originZUm && (x.head > x.bed || x.down))
            top = (int)std::max<int64_t>(top, std::min<int64_t>(cfg.nz, (x.head - cfg.originZUm + cap - 1) / cap));
    }
    return top == 0 ? 0 : std::min(cfg.nz, top + 2);
}

int Cells::lowestOpen(int j) const {
    for (int k = 0; k < cfg.nz; ++k)
        for (int i = 0; i < cfg.nx; ++i)
            if (!sol[idx(i, j, k)]) return k;
    return cfg.nz;
}

int64_t Cells::activeCells() const {
    int64_t n = 0;
    for (int j = 0; j < cfg.ny; ++j) n += std::max(0, wetHi(j) - (rowAll[j] ? lowestOpen(j) : rowLo[j]));
    return n * cfg.nx;
}

void Cells::takeChangedRows(std::vector<uint8_t>& out) {
    out = rowChg;
    std::fill(rowChg.begin(), rowChg.end(), 0);
}

bool Cells::open(int i, int j, int k) const {
    return i >= 0 && j >= 0 && k >= 0 && i < cfg.nx && j < cfg.ny && k < cfg.nz && !sol[idx(i, j, k)];
}

int Cells::portAt(int axis, int i, int j, int k) const {
    if (axis == 0) {
        if (i == 0) return portW[(size_t)k * cfg.ny + j];
        if (i == cfg.nx) return portE[(size_t)k * cfg.ny + j];
    } else if (axis == 1) {
        if (j == 0) return portS[(size_t)k * cfg.nx + i];
        if (j == cfg.ny) return portN[(size_t)k * cfg.nx + i];
    } else if (k == 0) {
        return portD[(size_t)j * cfg.nx + i];
    }
    return -1;
}

void Cells::forgetRemainders(int i, int j, int k) {
    rx[fxi(i, j, k)] = rx[fxi(i + 1, j, k)] = ry[fyi(i, j, k)] = ry[fyi(i, j + 1, k)] = rz[fzi(i, j, k)] = rz[fzi(i, j, k + 1)] = 0;
}

void Cells::setSolid(int i, int j, int k, bool s) {
    size_t c = idx(i, j, k);
    forgetRemainders(i, j, k);
    if (s) {
        led.edits -= f[c];
        f[c] = 0;
        for (auto& v : p) v[c] = 0;
    }
    sol[c] = s ? 1 : 0;
    if (nShares > 0) {
        if (s && share[c] != 0) { share[c] = 0; --nShares; }
        const size_t up = c + (size_t)cfg.nx * cfg.ny;     // a share lies on rock: without it, it is gone
        if (!s && k + 1 < cfg.nz && share[up] != 0) { share[up] = 0; --nShares; }
    }
    terrOk = false;
    for (int q = std::max(0, j - 1); q <= std::min(cfg.ny - 1, j + 1); ++q) rowAll[q] = 1;
    wakeRow(j);
}

bool Cells::setShareUm(int i, int j, int k, int32_t shareUm) {
    if (!open(i, j, k) || shareUm < 0 || shareUm > cap - cap / 4) return false;
    if (k > 0 ? !sol[idx(i, j, k - 1)] : portD[(size_t)j * cfg.nx + i] >= 0) return false;
    const size_t c = idx(i, j, k);
    if (shareAt(c) == shareUm) return true;
    if (share.empty()) share.assign(sol.size(), 0);
    nShares += (shareUm != 0) - (share[c] != 0);
    share[c] = shareUm;
    forgetRemainders(i, j, k);
    led.edits -= f[c];
    f[c] = 0;
    for (auto& v : p) v[c] = 0;
    for (int pi : rowPorts[j])
        if (ports[pi].i == i && ports[pi].k == k) ports[pi].u = 0;       // its water is gone, its side ports' speed with it
    terrOk = false;
    for (int q = std::max(0, j - 1); q <= std::min(cfg.ny - 1, j + 1); ++q) rowAll[q] = 1;
    wakeRow(j);
    return true;
}

void Cells::setFillUm(int i, int j, int k, int32_t fillUm) {
    size_t c = idx(i, j, k);
    if (sol[c]) return;
    fillUm = std::max(0, fillUm);
    led.edits += (int64_t)fillUm - f[c];
    wakeRow(j);
    f[c] = fillUm;
    if (fillUm > 0) rowTop[j] = std::max(rowTop[j], k + 1);
    for (auto& v : p) v[c] = 0;
    // keep the row's CFL cache at or above what this fill can need (the next substep recomputes it exactly)
    int64_t d = fillUm >= capAt(c) ? (int64_t)cfg.slotK * cap + fillUm : fillUm;
    rowSpeed[j] = std::max<int64_t>(rowSpeed[j], cflSpeed((int64_t)ISqrt((uint64_t)(9810000ll * d)), 0));
}

void Cells::setVelE9(int i, int j, int k, int axis, int64_t vE9) {
    size_t c = idx(i, j, k);
    if (sol[c] || axis < 0 || axis > 2) return;
    p[axis][c] = (int64_t)f[c] * vE9;
    wakeRow(j);
    rowSpeed[j] = std::max<int64_t>(rowSpeed[j], (vE9 < 0 ? -vE9 : vE9) / 1000);
}

int64_t Cells::changeFillUm(int i, int j, int k, int64_t deltaUm) {
    size_t c = idx(i, j, k);
    if (sol[c] || deltaUm == 0) return 0;
    int64_t nf = std::max<int64_t>(0, std::min<int64_t>(INT32_MAX, (int64_t)f[c] + deltaUm));
    if (nf < f[c])
        for (auto& v : p) v[c] = nf == 0 ? 0 : (int64_t)((__int128)v[c] * nf / f[c]);
    const int64_t moved = nf - f[c];
    f[c] = (int32_t)nf;
    if (nf > 0) rowTop[j] = std::max(rowTop[j], k + 1);
    wakeRow(j);
    int64_t d = nf >= capAt(c) ? (int64_t)cfg.slotK * cap + nf : nf;      // as setFillUm: the CFL cache sees the fill
    rowSpeed[j] = std::max<int64_t>(rowSpeed[j], cflSpeed((int64_t)ISqrt((uint64_t)(9810000ll * d)), 0));
    return moved;
}

void Cells::exchangeTierUm(int i, int j, int k, int64_t deltaUm) { led.ports += changeFillUm(i, j, k, deltaUm); }

int64_t Cells::editFillUm(int i, int j, int k, int64_t deltaUm) {
    const int64_t moved = changeFillUm(i, j, k, deltaUm);
    led.edits += moved;
    return moved;
}

int64_t Cells::enterColumnUm(int i, int j, int k0, int k1, int64_t depthUm, int64_t uE9, int64_t vE9, bool above) {
    int64_t rem = depthUm;
    int last = -1;
    for (int k = k0; k < k1 && rem > 0; ++k) {
        const int64_t put = std::min<int64_t>(rem, openUm(i, j, k));
        exchangeTierUm(i, j, k, put);
        rem -= put;
        last = k;
    }
    if (last < 0) return 0;
    int top = last;
    for (int k = k1; above && k < cfg.nz && rem > 0; ++k) {  // (#6562) the water that stands over the lid
        if (solid(i, j, k)) continue;
        const int64_t put = std::min<int64_t>(rem, openUm(i, j, k));
        exchangeTierUm(i, j, k, put);
        rem -= put;
        top = k;
    }
    exchangeTierUm(i, j, last, rem);                 // more than the run holds (a lid): overfill
    for (int k = k0; k <= top; ++k) { setVelE9(i, j, k, 0, uE9); setVelE9(i, j, k, 1, vE9); }
    return depthUm;
}

int64_t Cells::fitColumnUm(int i, int j, int64_t um) {
    int64_t have = 0;
    for (int k = 0; k < cfg.nz; ++k)
        if (!solid(i, j, k)) {
            // the cell on the floor holds less where the floor has a share: the rest is poured with the others
            if (openUm(i, j, k) < cap && fillUm(i, j, k) > openUm(i, j, k)) editFillUm(i, j, k, (int64_t)openUm(i, j, k) - fillUm(i, j, k));
            have += fillUm(i, j, k);
        }
    for (int k = 0; k < cfg.nz && have < um; ++k) {
        if (solid(i, j, k)) continue;
        const int64_t room = (int64_t)openUm(i, j, k) - fillUm(i, j, k);
        if (room > 0) have += editFillUm(i, j, k, std::min(um - have, room));
    }
    for (int k = cfg.nz - 1; k >= 0 && have > um; --k)
        if (!solid(i, j, k) && fillUm(i, j, k) > 0) have += editFillUm(i, j, k, um - have);
    return have;
}

int64_t Cells::leaveColumnUm(int i, int j, int64_t mom[2]) {
    int64_t sum = 0;
    mom[0] = mom[1] = 0;
    for (int k = 0; k < cfg.nz; ++k) {
        const int64_t fc = solid(i, j, k) ? 0 : fillUm(i, j, k);
        if (fc <= 0) continue;
        sum += fc;
        for (int a = 0; a < 2; ++a) mom[a] += momentum(i, j, k, a);
        exchangeTierUm(i, j, k, -fc);
    }
    return sum;
}

void Cells::adoptState(const Cells& o, int di, int dj) {
    for (int k = 0; k < std::min(cfg.nz, o.cfg.nz); ++k)
        for (int j = 0; j < o.cfg.ny; ++j)
            for (int i = 0; i < o.cfg.nx; ++i) {
                const int ni = i + di, nj = j + dj;
                if (!open(ni, nj, k) || o.sol[o.idx(i, j, k)]) continue;
                const size_t a = o.idx(i, j, k), c = idx(ni, nj, k);
                f[c] = o.f[a];
                if (f[c] > 0) rowTop[nj] = std::max(rowTop[nj], k + 1);
                rowAll[nj] = 1;
                for (int ax = 0; ax < 3; ++ax) p[ax][c] = o.p[ax][a];
                wakeRow(nj);
                int64_t d = f[c] >= capAt(c) ? (int64_t)cfg.slotK * cap + f[c] : f[c];
                int64_t v = f[c] > 0 ? std::max({ std::llabs(p[0][c] / f[c]), std::llabs(p[1][c] / f[c]), std::llabs(p[2][c] / f[c]) }) : 0;
                rowSpeed[nj] = std::max<int64_t>(rowSpeed[nj], cflSpeed((int64_t)ISqrt((uint64_t)(9810000ll * d)), v / 1000));
                // (#5365) the remainder of a face stays when the cells on both its sides came along
                auto both = [&](int bi, int bj, int bk) {
                    return bi >= 0 && bj >= 0 && bk >= 0 && !o.sol[o.idx(bi, bj, bk)] && open(bi + di, bj + dj, bk);
                };
                if (both(i - 1, j, k)) rx[fxi(ni, nj, k)] = o.rx[o.fxi(i, j, k)];
                if (both(i, j - 1, k)) ry[fyi(ni, nj, k)] = o.ry[o.fyi(i, j, k)];
                if (both(i, j, k - 1)) rz[fzi(ni, nj, k)] = o.rz[o.fzi(i, j, k)];
            }
    led = o.led;
}

void Cells::fillToLevelUm(int64_t levelUm) {
    const int64_t K = cfg.slotK;
    for (int j = 0; j < cfg.ny; ++j)
        for (int i = 0; i < cfg.nx; ++i) {
            bool aboveWater = false;
            int64_t hsAbove = 0;
            for (int k = cfg.nz - 1; k >= 0; --k) {
                if (sol[idx(i, j, k)]) { aboveWater = false; continue; }
                const int64_t z = cellFloorUm(i, j, k), cc = openUm(i, j, k);
                int64_t fill = Clamp64(levelUm - z, 0, cc), hs = z + fill;
                if (fill == cc) {
                    // the static head (the rule of passHeads); a capped cell below the level takes the overfill that
                    // lifts its head to the level (exact when the level is a multiple of K above originZ)
                    hs = aboveWater ? hsAbove : z + cc;
                    int64_t over = levelUm > hs ? (levelUm - hs + K / 2) / K : 0;
                    fill = cc + over;
                }
                setFillUm(i, j, k, (int32_t)fill);
                aboveWater = fill > 0;
                hsAbove = hs;
            }
        }
}

void Cells::setSourceMm3s(int i, int j, int k, int64_t rateMm3s) {
    int64_t cell = (int64_t)idx(i, j, k);
    auto it = std::lower_bound(sources.begin(), sources.end(), cell,
                               [](const Source& s, int64_t c) { return s.cell < c; });
    if (it != sources.end() && it->cell == cell) {
        if (rateMm3s == 0) sources.erase(it);
        else it->rateMm3s = rateMm3s;
    } else if (rateMm3s != 0) {
        sources.insert(it, Source{ cell, rateMm3s, 0 });
    }
    wakeRow(j);
}

int Cells::addExternal() {
    exts.push_back(External{});
    return (int)exts.size() - 1;
}

void Cells::setExternal(int ext, int64_t headUm, int64_t bedUm, int64_t availUm, int64_t velXE9, int64_t velYE9) {
    External& e = exts[ext];
    availUm = std::max<int64_t>(0, availUm);
    e.vel[0] = velXE9; e.vel[1] = velYE9;            // read by an inflowing port only (no wake of its own)
    if (e.head == headUm && e.bed == bedUm && e.avail == availUm) return;
    const bool part = (bedUm - cfg.originZUm) % cap != 0;
    nPartBeds += (int)part - (int)e.part;
    e.part = part;
    e.head = headUm; e.bed = bedUm; e.avail = availUm;
    for (int j : e.rows) wakeRow(j);                 // its ports' rows see a new neighbour
}

int Cells::addPort(int i, int j, int k, PortDir dir, int ext) {
    int32_t* slot = nullptr;
    switch (dir) {
    case PortDir::West:  if (i == 0) slot = &portW[(size_t)k * cfg.ny + j]; break;
    case PortDir::East:  if (i == cfg.nx - 1) slot = &portE[(size_t)k * cfg.ny + j]; break;
    case PortDir::South: if (j == 0) slot = &portS[(size_t)k * cfg.nx + i]; break;
    case PortDir::North: if (j == cfg.ny - 1) slot = &portN[(size_t)k * cfg.nx + i]; break;
    case PortDir::Down:  if (k == 0 && shareAt(idx(i, j, 0)) == 0) slot = &portD[(size_t)j * cfg.nx + i]; break;
    }
    if (!slot || *slot >= 0 || ext < 0 || ext >= (int)exts.size()) return -1;
    Port pt;
    pt.i = i; pt.j = j; pt.k = k; pt.dir = dir; pt.ext = ext;
    ports.push_back(pt);
    *slot = (int32_t)ports.size() - 1;
    rowPorts[j].push_back(*slot);
    std::vector<int>& rows = exts[ext].rows;
    if (std::find(rows.begin(), rows.end(), j) == rows.end()) { rows.push_back(j); rowExts[j].push_back(ext); }
    if (dir == PortDir::Down) exts[ext].down = true;
    rowAll[j] = 1;
    wakeRow(j);
    return *slot;
}

void Cells::remakePorts(const std::function<void()>& make) {
    const std::vector<Port> was = std::move(ports);
    ports.clear();
    exts.clear();
    nPartBeds = 0;
    for (auto* t : { &portW, &portE, &portS, &portN, &portD }) std::fill(t->begin(), t->end(), -1);
    for (int j = 0; j < cfg.ny; ++j) {
        rowPorts[j].clear();
        rowExts[j].clear();
        rowAll[j] = 1;
        wakeRow(j);
    }
    make();
    for (const Port& o : was) {
        const int axis = AxisOf(o.dir);
        const int q = portAt(axis, o.i + (o.dir == PortDir::East ? 1 : 0), o.j + (o.dir == PortDir::North ? 1 : 0), o.k);
        if (q < 0 || ports[q].dir != o.dir) continue;
        ports[q].u = o.u;
        ports[q].lastIn = o.lastIn;
    }
}

// ---- Reads ----

int64_t Cells::velE9(int i, int j, int k, int axis) const {
    size_t c = idx(i, j, k);
    return f[c] > 0 ? p[axis][c] / f[c] : 0;
}

int64_t Cells::totalUm() const {
    int64_t s = 0;
    for (int32_t v : f) s += v;
    return s;
}

int64_t Cells::totalMomentum(int axis) const {
    int64_t s = 0;
    for (int64_t v : p[axis]) s += v;
    return s;
}

namespace {
inline void HashMix(uint64_t& x, uint64_t v) { x ^= v; x *= 0x100000001b3ull; x ^= x >> 29; } // as Grid's
constexpr uint64_t kHashSeed = 0xcbf29ce484222325ull;
constexpr int kParallelHashRows = 8;   // fewer dirty rows than this are hashed on the calling thread
} // namespace

uint64_t Cells::hashRow(int j) const {
    const int nx = cfg.nx, nz = cfg.nz;
    uint64_t x = kHashSeed;
    for (int k = 0; k < nz; ++k)
        for (int i = 0; i < nx; ++i) HashMix(x, (uint64_t)(uint32_t)f[idx(i, j, k)]);
    for (const auto& a : p)
        for (int k = 0; k < nz; ++k)
            for (int i = 0; i < nx; ++i) HashMix(x, (uint64_t)a[idx(i, j, k)]);
    for (int pi : rowPorts[j]) HashMix(x, (uint64_t)ports[pi].u);
    return x;
}

// (#4908) The hashed state changes only in the rows a substep computes (port velocities included: a port is set in its
// row's face pass), in the sources' cells and through the edits and addPort; each marks its row (and drops the memo).
// Each dirty row is hashed on its own, so the pool's split changes nothing; the fold is in row order.
uint64_t Cells::stateHash() const {
    if (hashOk) return hashMemo;
    const int n = (int)dirtyRows.size();
    const int threads = jobs ? (int)jobs->threadCount() + 1 : 1;
    if (threads > 1 && n >= kParallelHashRows) {
        const int parts = std::min(threads, n);
        ParallelParts(*jobs, parts, [&](int q) {
            const int a = (int)((int64_t)n * q / parts), e = (int)((int64_t)n * (q + 1) / parts);
            for (int r = a; r < e; ++r) rowHash[dirtyRows[r]] = hashRow(dirtyRows[r]);
        }, 0.0f, JobTag::Fluid);
    } else {
        for (int j : dirtyRows) rowHash[j] = hashRow(j);
    }
    for (int j : dirtyRows) {
        rowDirty[j] = 0;
        hashWordsN += 4 * (int64_t)cfg.nx * cfg.nz + (int64_t)rowPorts[j].size();
    }
    hashRowsN += n;
    dirtyRows.clear();
    uint64_t x = kHashSeed;
    for (uint64_t v : rowHash) HashMix(x, v);
    x = foldTerrain(x);
    hashMemo = x;
    hashOk = true;
    return hashMemo;
}

uint64_t Cells::stateHashFull() const {
    uint64_t x = kHashSeed;
    for (int j = 0; j < cfg.ny; ++j) HashMix(x, hashRow(j));
    return foldTerrain(x);
}

// (#5334) Two machines whose terrain differs show it at once. Only while a share is not 0: a box of whole cells keeps the
// hash it had before shares existed.
uint64_t Cells::foldTerrain(uint64_t x) const {
    if (nShares == 0) return x;
    if (!terrOk) {
        terrHash = kHashSeed;
        for (size_t c = 0; c < sol.size(); ++c) HashMix(terrHash, ((uint64_t)sol[c] << 32) | (uint32_t)share[c]);
        terrOk = true;
    }
    HashMix(x, terrHash);
    return x;
}

int gDiv = 1, gShift = 0; // DIAG (#6504)
int64_t Cells::maxWaveSpeedUmS() const {
    int64_t m = 0;
    for (int64_t s : rowSpeed) m = std::max(m, s);
    return m;
}

int64_t Cells::cflLimitUs() const {
    int64_t s = maxWaveSpeedUmS(), lim = cfg.maxSubstepUs;
    if (s > 0) lim = std::min<int64_t>(lim, (int64_t)cfg.cflPermille * cfg.cellMm * 1000000ll / s);
    return std::max<int64_t>(lim / gDiv, 1);
}

// ---- Stepping ----

int Cells::step(int64_t dtUs) {
    int n = 0;
    int64_t rem = dtUs;
    while (rem > 0 && n < 100000) {
        int64_t lim = cflLimitUs();
        int64_t parts = (rem + lim - 1) / lim;
        int64_t d = (rem + parts - 1) / parts;
        substep(d);
        rem -= d;
        ++n;
    }
    return n;
}

template <class F> void Cells::forRows(F&& perRow) {
    const int n = (int)proc.size();
    if (n == 0) return;
    int parts = 1;
    if (jobs) parts = std::min(n, (int)jobs->threadCount() * 4 + 4);
    if (parts <= 1) {
        for (int j : proc) perRow(j);
        return;
    }
    ParallelParts(*jobs, parts, [&](int q) {
        int a = (int)((int64_t)n * q / parts), e = (int)((int64_t)n * (q + 1) / parts);
        for (int r = a; r < e; ++r) perRow(proc[r]);
    }, 0.0f, JobTag::Fluid);
}

int Cells::awakeRows() const {
    int n = 0;
    for (uint8_t a : rowAwake) n += a ? 1 : 0;
    return n;
}

double gStep[8];
double gBook[6], gRes[7]; // DIAG: pressure work on faces not matched: donor vs mean flux; the rest
void Cells::substep(int64_t dtUs) {
    if (dtUs <= 0) return;
    curDtUs = dtUs;
    // the rows to compute: every awake row and two on each side (see the header)
    const int ny = cfg.ny;
    proc.clear();
    for (int j = 0; j < ny; ++j) {
        bool on = !cfg.sleep;
        for (int q = std::max(0, j - 2); q <= std::min(ny - 1, j + 2) && !on; ++q)
            on = rowAwake[q] != 0 || dtUs > rowIdleDtUs[q];
        if (on) proc.push_back(j);
    }
    for (int j : proc) dirtyRow(j);                  // (#4908) the rows this substep computes (see stateHash)
    forRows([this](int j) { passHeads(j); });
    forRows([this](int j) { passFaces(j); });
    serialExternalLimits();
    forRows([this](int j) { passImpulse(j); });
    auto sum = [&](const std::vector<int64_t>* m, double* kx, double* kz, double* g, double* el) {
        *kx = *kz = *g = *el = 0;
        for (size_t c = 0; c < f.size(); ++c) {
            if (sol[c] || f[c] <= 0) continue;
            const double w = f[c] * 1e-6, k = floorUm((int)(c / ((size_t)cfg.nx * cfg.ny))) * 1e-6, in = std::min(w, 1.0), over = w - in;
            *kx += std::pow(m[0][c] * 1e-9 / f[c], 2) * w / 2;
            *kz += std::pow(m[2][c] * 1e-9 / f[c], 2) * w / 2;
            *kx += std::pow(m[1][c] * 1e-9 / f[c], 2) * w / 2; // DIAG y too
            *g += 9.81 * (in * (k + in / 2) + over * (k + 1));
            *el += 9.81 * 50 * over * over / 2;
        }
    };
    double x0, z0, g0, e0, x1, z1, g1, e1, x2, z2, g2, e2;
    sum(p, &x0, &z0, &g0, &e0);
    sum(pN, &x1, &z1, &g1, &e1);
    forRows([this](int j) { passDonor(j); });
    forRows([this](int j) { passRoom(j); });
    forRows([this](int j) { passLimit(j); });
    { // DIAG (#6504): per face between two supported cells, kinetic gained dv (m_b + m_c) / 2 against pressure energy released dv T / dt
        const size_t nx = cfg.nx, ny = cfg.ny, nz = cfg.nz;
        auto face = [&](size_t b, size_t c, int a, int64_t dv, int64_t T) {
            if (dv == 0 || sol[b] || sol[c] || f[b] <= 0 || f[c] <= 0) return;
            const double v = dv * 1e-9, mean = (p[a][b] + p[a][c]) * 1e-15 / 2, flux = (double)T / dtUs;
            const size_t d = T > 0 ? b : T < 0 ? c : (mean > 0 ? b : c);
            const double donor = p[a][d] * 1e-15;
            if (sup[b] && sup[c]) { gRes[0] += v * (mean - donor); gRes[1] += v * (donor - flux); }
            else gRes[sup[b] || sup[c] ? 2 : 3] += v * (mean - flux);
        };
        for (size_t c = 0; c < f.size(); ++c) { // forces on falling cells; the square of the velocity step, all cells
            if (sol[c] || f[c] <= 0) continue;
            for (int a = 0; a < 3; a += 2) {
                const double m0 = p[a][c] * 1e-15, m1 = pN[a][c] * 1e-15, w = f[c] * 1e-6;
                if (!sup[c]) gRes[a == 0 ? 4 : 6] += (m1 * m1 - m0 * m0) / w / 2;
                gRes[5] += (m1 - m0) * (m1 - m0) / w / 2;
            }
        }
        for (size_t k = 0; k < nz; ++k)
            for (size_t j = 0; j < ny; ++j)
                for (size_t i = 0; i < nx; ++i) {
                    const size_t c = idx((int)i, (int)j, (int)k);
                    if (i > 0) face(idx((int)i - 1, (int)j, (int)k), c, 0, ax[fxi((int)i, (int)j, (int)k)], tx[fxi((int)i, (int)j, (int)k)]);
                    if (k > 0) face(idx((int)i, (int)j, (int)k - 1), c, 2, az[fzi((int)i, (int)j, (int)k)], tz[fzi((int)i, (int)j, (int)k)]);
                }
    }
    forRows([this](int j) { passCells(j); });
    sum(p, &x2, &z2, &g2, &e2);
    gBook[0] += x1 - x0; gBook[1] += z1 - z0; gBook[2] += (x2 + z2) - (x1 + z1); gBook[3] += g2 - g0; gBook[4] += e2 - e0;
    for (int j : proc) {
        if (rowAll[j]) { rowLo[j] = lowestOpen(j); rowAll[j] = 0; }
        rowHi[j] = std::max(0, wetHi(j));                // the layers this row had water in or beside, before the substep
    }
    for (int j : proc) rowTop[j] = rowTopN[j];
    serialPortTotals();
    applySources();
    ++nSub;
    simUs += dtUs;
}

double Cells::diagEnergy() const { // DIAG (#6504), J per (kg/m3) per column m^2, absolute height
    double e = 0;
    for (size_t c = 0; c < f.size(); ++c) {
        if (sol[c] || f[c] <= 0) continue;
        const double w = f[c] * 1e-6, z = floorUm((int)(c / ((size_t)cfg.nx * cfg.ny))) * 1e-6, in = std::min(w, 1.0), over = w - in;
        e += 9.81 * (in * (z + in / 2) + over * (z + 1)) + 9.81 * 50 * over * over / 2;
        for (int a = 0; a < 3; ++a) e += std::pow(p[a][c] * 1e-9 / f[c], 2) * w / 2;
    }
    return e;
}
double Cells::diagPortPot() const { // DIAG: height of what the side ports moved into the box, last substep
    double e = 0;
    for (const Port& pt : ports) e += 9.81 * pt.lastIn * 1e-6 * (floorUm(pt.k) * 1e-6 + 0.5);
    return e;
}

// Pass 1 (row j): support bottom-up, then heads top-down, per column of cells.
void Cells::passHeads(int j) {
    setBand(j);
    const int nx = cfg.nx, k0 = bandLo[j], k1 = bandHi[j];
    const int64_t K = cfg.slotK;
    for (int i = 0; i < nx; ++i) {
        // (#4176 S0 deep water) the suction limit: tension, or deeper under water D / (K - 1) (D = the water above the
        // cell's top in its column, up to the first dry or solid cell; at most half a cell), so the underfilled head's
        // slope 1 + D / limit stays at most K: suction is never stiffer than overfill (95 at D = 4.7 m with a fixed 5 cm)
        int64_t w = 0;
        for (int k = k1 - 1; k >= k0; --k) {
            size_t c = idx(i, j, k);
            if (sol[c] || f[c] == 0) { w = 0; ten[c] = tension; continue; }
            ten[c] = K > 1 ? (int32_t)std::min<int64_t>(capAt(c) / 2, std::max<int64_t>(tension, w / (K - 1))) : tension;
            w += f[c];
        }
        for (int k = k0; k < k1; ++k) {
            size_t c = idx(i, j, k);
            if (sol[c]) { sup[c] = 0; continue; }
            bool s;
            if (k == 0) {
                int pd = portD[(size_t)j * nx + i];
                s = pd < 0 || exts[ports[pd].ext].head >= floorUm(0); // box floor, or 2D water up to the floor
            } else {
                size_t b = idx(i, j, k - 1);
                // under water, the cell below holds us down to its suction limit (cap - ten): a micrometre of
                // rounding must not drop a whole column into free fall
                s = sol[b] || (sup[b] && (f[b] >= capAt(b) || (f[c] > 0 && f[b] >= capAt(b) - ten[b])));
            }
            sup[c] = s ? 1 : 0;
        }
        // H = static head + K * the cell's own overfill (negative: suction). The static head propagates down a
        // connected column, the overfill does not: a compressed cell pushes the cell above up and the cell below down.
        bool aboveConn = false;
        int64_t hsAbove = 0;
        for (int k = k1 - 1; k >= k0; --k) {
            size_t c = idx(i, j, k);
            const int64_t z = floorUm(k) + shareAt(c), cc = capAt(c); // (#5334) the cell's own floor and capacity
            if (sol[c]) { H[c] = z; Hs[c] = z; aboveConn = false; continue; }
            int64_t fc = f[c], hs;
            if (!sup[c]) { H[c] = z; hs = z; }                         // falling water: no pressure
            else if (aboveConn && fc >= cc) { hs = hsAbove; H[c] = hs + K * (fc - cc); } // under water, full
            else if (aboveConn) {
                // under water with a gap of d = cc - f (d <= ten): the head goes from the full column's (d = 0) to
                // the bare slab's (d = ten, where the water above falls free), linearly: continuous at both ends
                hs = hsAbove;
                const int64_t d = cc - fc, t = ten[c];
                H[c] = z + fc + RoundDiv((i128)(hs - z - cc) * (t - d), t);
            }
            else if (fc >= cc) { hs = z + cc; H[c] = hs + K * (fc - cc); }
            else { hs = z + fc; H[c] = hs; }                           // a slab with its surface open
            Hs[c] = hs;
            aboveConn = fc > 0 && sup[c];
            hsAbove = hs;
        }
    }
}

// Pass 2 (row j's faces): the force on each face (velocity change this substep) and its raw transfer.
void Cells::passFaces(int j) {
    const int nx = cfg.nx, ny = cfg.ny, nz = cfg.nz, k0 = bandLo[j], k1 = bandHi[j];
    const int64_t dt = curDtUs, vmax = (int64_t)cfg.maxSpeedMmS * 1000000;
    const int64_t tDen = kE9 * cap, remUnit = tDen >> kRemBits;

    // The transfer of a donor with water fraction wet / cap at speed u for dt, whole um. (#5365) What the rounding leaves
    // over is the face's remainder: `rem` before this substep, `left` after it (0 unless a transfer sets it: a closed
    // face, one at rest and a film's, which rounds up, keep none; but a sideways face of falling water whose T is already
    // 0 keeps it). |rem| <= 1/2 um, so T never runs against u.
    int64_t rem = 0, left = 0;
    bool remMoved = false;
    auto transfer = [&](int64_t u, int64_t wet) -> int32_t {
        i128 n = (i128)u * dt * wet;
        if (wet < kFilmUm) return (int32_t)CeilDiv(n, tDen);
        n += (i128)rem * remUnit;
        const int64_t t = RoundDiv(n, tDen);
        left = (int64_t)(n - (i128)t * tDen) / remUnit;
        return (int32_t)t;
    };
    auto keep = [&](int16_t& r) { if (r != left) { r = (int16_t)left; remMoved = true; } };

    // An interior face between open cells b (behind) and c (ahead) along axis a with force acc: the donor is the side
    // the mass-weighted mean velocity (plus the force) comes from; it sends its water at its own velocity plus the force.
    auto interior = [&](size_t b, size_t c, int a, int64_t acc, int32_t& T, int64_t& A) {
        int64_t fb = f[b], fc = f[c];
        T = 0;
        if (fb == 0 && fc == 0) { A = 0; return; }
        A = acc;
        int64_t vm = (int64_t)DivI128((i128)p[a][b] + p[a][c], fb + fc) + acc;
        int64_t u = 0, wet = 0;
        if (vm > 0 && fb > 0) {
            u = p[a][b] / fb + acc;
            if (u > 0) wet = std::min<int64_t>(fb, cap);
            // (#5334) up out of a cell with a share: its water over what it holds, so a full thin cell wets the whole face
            if (u > 0 && a == 2 && shareAt(b) != 0) wet = std::min<int64_t>(cap, DivI128((i128)fb * cap, capAt(b)));
        } else if (vm < 0 && fc > 0) {
            u = p[a][c] / fc + acc;
            // (#4176 S0 vz) supported water moving down through its cell's floor lies on that floor: the whole face is
            // wet, as for a full cell below it moving up (an unsupported donor, falling water, keeps its water fraction).
            // With the fraction a 0.2 m surface slab drained down at a fifth of the rate the full cell under it filled it,
            // so a deep lake's surface rose fast and sank slowly: a 5.2 m lake pumped itself to a 34 cm surface range
            // and |vz| 5.6 m/s in 120 s (Swe3Deep.LakeHoldsLevel).
            if (u < 0) wet = a == 2 && sup[c] ? cap : std::min<int64_t>(fc, cap);
        }
        if (wet == 0) return;
        u = Clamp64(u, -vmax, vmax);
        T = transfer(u, wet);
    };
    // Water in the air: unsupported, over a cell that is falling too or less than half full (not a slab resting on
    // water that dipped under its suction limit for a moment: that one still flows sideways)
    const size_t layer = (size_t)nx * ny;
    auto airborne = [&](size_t d, int k) {
        if (sup[d] || k == 0) return false;
        const size_t u = d - layer;
        return sol[u] == 0 && (!sup[u] || f[u] < capAt(u) / 2);
    };
    const RecipU63 capDiv((uint64_t)cap);                        // RoundDiv(n, cap) by multiply-high (swe_div.h)
    auto horizontalAcc = [&](size_t b, size_t c) { return RoundDivBy((i128)kG * (H[b] - H[c]) * dt, capDiv); };
    // (#5334) A side face where a cell has a share: open from the higher floor zb up. As interior() with horizontalAcc, the
    // heads and the water taken over zb; a side whose water is wholly under zb has none at this face.
    auto shareFace = [&](size_t b, size_t c, int a, int k, int32_t& T, int64_t& A) {
        T = 0; A = 0;
        const int64_t zb = std::max(share[b], share[c]);
        const int64_t wb = share[b] + std::min(f[b], capAt(b)) - zb, wc = share[c] + std::min(f[c], capAt(c)) - zb;
        if (wb <= 0 && wc <= 0) return;
        const int64_t bottom = floorUm(k) + zb;
        const int64_t acc = RoundDivBy((i128)kG * (std::max(H[b], bottom) - std::max(H[c], bottom)) * dt, capDiv);
        A = acc;
        const int64_t fb = wb > 0 ? f[b] : 0, fc = wc > 0 ? f[c] : 0;
        const int64_t vm = (int64_t)DivI128((i128)(fb > 0 ? p[a][b] : 0) + (fc > 0 ? p[a][c] : 0), fb + fc) + acc;
        int64_t u = 0, wet = 0;
        if (vm > 0 && fb > 0) { u = p[a][b] / fb + acc; if (u > 0) wet = wb; }
        else if (vm < 0 && fc > 0) { u = p[a][c] / fc + acc; if (u < 0) wet = wc; }
        if (wet != 0) T = transfer(Clamp64(u, -vmax, vmax), wet);
    };
    auto side = [&](size_t b, size_t c, int a, int k, int32_t& T, int64_t& A) {
        if (nShares > 0 && (share[b] | share[c]) != 0) shareFace(b, c, a, k, T, A);
        else interior(b, c, a, horizontalAcc(b, c), T, A);
    };
    // t rests on b (sup[t] with b open: b full, or within its suction limit under t's water): pressure; else free
    // fall. (#4176 S0 deep water) An underfilled b pulls the water above with its own head, the head its floor face
    // pushes with (one pressure per cell: what one face takes from the column the other gives), but its suction never
    // pulls harder than free fall: g (H_b - H_t) / dx, at least g (Hs_b - H_t) / dx - g. The old law blended the face
    // above from the full column's force to free fall over the gap (a suction stiffness dx / tension = 20) while the
    // floor face felt the head's slope (1 + D / tension, 85 at a 5.2 m lake's floor): unequal forces on the two sides
    // of one cell put momentum into the column, and lakes 6.2 m and deeper blew up at the default 12.5 ms substep
    // (7.2 m even at 8 ms; Swe3Deep.TenMetreLakeHoldsLevel).
    auto verticalAcc = [&](size_t b, size_t t) -> int64_t {
        if (!sup[t]) return -kG * dt;
        const int64_t a = RoundDivBy((i128)kG * (H[b] - H[t]) * dt, capDiv);
        if (f[b] >= capAt(b) || f[t] == 0) return a;
        return std::max<int64_t>(a, RoundDivBy((i128)kG * (Hs[b] - H[t]) * dt, capDiv) - kG * dt);
    };

    // A port face: cell ci inside, the external outside. Hydrostatic reconstruction over the face bottom; outflow at the
    // cell's own velocity plus the force, inflow at the port's own (remembered) velocity plus the force, except through
    // a drowned side face (below).
    // (#4176 S0 seam pump) A side face drowned on both sides (the 2D surface over the cell's top, the cell full down to
    // its suction limit) takes inflow at the cell's velocity plus the force too, as an interior face whose far side
    // moves with the cell. The port's memory gathered the whole face force every substep, while outflow had the cell's
    // velocity (half of it: the mean of its two faces' forces) plus one substep's force; so any wobble of the head
    // across a drowned face (the deep cells' slot overfill and suction) let more in than out. In a 5.2 m lake whose east
    // half was a 3D box the box rose 5.205 -> 5.326 m in 90 s and the 2D half sank by as much, |vz| up to 0.6 m/s
    // (SweHybrid.SeamLakeHoldsLevel). A face with a free surface (the surface layer, a door into a slab or a dry cell)
    // keeps the memory: the 2D side's approach accelerates the inflow over substeps (with the cell's velocity there
    // scene G's door and windows stood 25.9 mm over the inside, gate 10 mm).
    auto port = [&](int pi, size_t ci, int k, int32_t& T, int64_t& A) {
        Port& pt = ports[pi];
        const External& e = exts[pt.ext];
        const int s = InSign(pt.dir), a = AxisOf(pt.dir);
        const int64_t z = floorUm(k) + shareAt(ci), cc = capAt(ci), top = floorUm(k) + cap;   // (#5334) the cell's own floor
        T = 0; A = 0;
        // the face is open from its bottom to the cell top; a Down port needs the 2D bed below the box floor
        int64_t bottom = pt.dir == PortDir::Down ? z : std::max(z, e.bed);
        if (bottom >= top || (pt.dir == PortDir::Down && e.bed >= z)) { pt.u = 0; return; }
        const int64_t fcell = f[ci];
        int64_t accIn, wetIn, wetOut;
        if (pt.dir == PortDir::Down) {
            bool held = e.head >= z;                       // the 2D surface reaches the box floor
            accIn = held ? RoundDivBy((i128)kG * (e.head - H[ci]) * dt, capDiv) : -kG * dt;
            wetIn = std::min<int64_t>(fcell, cap);
            wetOut = held && e.avail > 0 ? cap : 0;
        } else {
            accIn = RoundDivBy((i128)kG * (std::max(e.head, bottom) - std::max(H[ci], bottom)) * dt, capDiv);
            wetIn = Clamp64(z + std::min(fcell, cc) - bottom, 0, cap);
            wetOut = e.avail > 0 ? Clamp64(std::min(e.head, top) - bottom, 0, cap) : 0;
        }
        A = s * accIn;
        int64_t vOut = fcell > 0 ? -s * (p[a][ci] / fcell) : 0;   // the cell's velocity, outward positive
        int64_t cOut = vOut - accIn, cIn = pt.u + accIn;
        if (pt.dir != PortDir::Down && e.head >= top && fcell >= cc - ten[ci]) cIn = -cOut;  // drowned: as an interior face
        else if (pt.dir != PortDir::Down && cIn > 0) {
            // (#4176 S0 seam pump) a free-surface side face's inflow memory is advected from upwind, as a 2D face's
            // momentum is: semi-implicit, cIn = (cIn dx + L v_ref) / (dx + L), L = |u| dt. v_ref is the velocity of
            // the water coming at the box: the 2D column's (on its far face; its face on the seam is the box's) plus
            // this cell's shear about its column's mean (a surface roller drawn in over an outflow below is the box's
            // own circulation, not 2D water accelerated from rest). Without it the memory gathered the face force with
            // no advection, so 2D water at rest entered at full speed with no Bernoulli cost: a loop in at the surface,
            // out below (its momentum handed to 2D) gained energy every turn (scene G's corner slab ran at 4 m/s).
            // Falling water in the cell has no shear: it is this port's own inflow, so v_ref ran ahead of the port's speed
            // and a fall over the box's edge sped up without end (SweSeam.FallAtTheBoxEdgeKeepsItsSpeed).
            // (#6010) Where the 2D water comes at the box, at u2, the shear counts up to u2 either way: a linear profile with
            // no return flow holds 0 to 2 u2. More is no water of the column's, but again this port's own inflow: at the test
            // spot the surface water at a seam in mid-lake (u2 near 0) went from 4 m/s to the 40 m/s cap in 90 s. With no
            // shear at all a river over a pit's box stood 0.18 m higher upstream (S0Sites.ADigInAChannelHoldsNoWaterUp).
            // Where the 2D water leaves, the shear is the box's own (scene E's pool: out below, back in at the surface).
            const i128 L = (i128)std::llabs(pt.u) * dt, D = (i128)cap * 1000000000;
            const int64_t u2 = (int64_t)s * e.vel[a];
            int64_t vRef = u2;
            if (fcell > 0 && sup[ci]) {
                const size_t lay = (size_t)cfg.nx * cfg.ny, c0 = ci - (size_t)k * lay;
                i128 sp = 0; int64_t sf = 0;
                for (int kk = k0; kk < k1; ++kk) {
                    const size_t q = c0 + (size_t)kk * lay;
                    if (sol[q] || f[q] <= 0) continue;
                    sp += p[a][q]; sf += f[q];
                }
                if (sf > 0) {
                    const int64_t shear = (int64_t)s * (p[a][ci] / fcell - (int64_t)(sp / sf));
                    vRef += u2 > 0 ? Clamp64(shear, -u2, u2) : shear;
                }
            }
            cIn = (int64_t)DivI128((i128)cIn * D + L * vRef, D + L);
        }
        // pt.u is rewritten on every path below, every substep, drowned or not: -sp when out, sp when in (in drowned mode
        // the inflow speed just used, cIn = -cOut), else 0. A port going drowned -> free surface resumes at that speed.
        if (wetIn > 0 && cOut > 0) {
            int64_t sp = std::min(cOut, vmax);
            T = transfer(-s * sp, wetIn);
            pt.u = -sp;
        } else if (wetOut > 0 && cIn > 0) {
            int64_t sp = std::min(cIn, vmax);
            T = transfer(s * sp, wetOut);
            pt.u = sp;
        } else {
            pt.u = 0;
        }
    };

    for (int k = k0; k < k1; ++k) {
        // x faces of row j
        for (int i = 0; i <= nx; ++i) {
            size_t fi = fxi(i, j, k);
            int32_t& T = tx[fi];
            int64_t& A = ax[fi];
            rem = rx[fi]; left = 0;
            if (i == 0 || i == nx) {
                int pi = portAt(0, i, j, k);
                size_t ci = idx(i == 0 ? 0 : nx - 1, j, k);
                if (pi >= 0 && !sol[ci]) port(pi, ci, k, T, A);
                else { T = 0; A = 0; }
                keep(rx[fi]);
                continue;
            }
            size_t b = idx(i - 1, j, k), c = idx(i, j, k);
            if (sol[b] || sol[c]) { T = 0; A = 0; continue; }
            side(b, c, 0, k, T, A);
            if (T != 0 && airborne(T > 0 ? b : c, k)) T = 0, left = 0; // falling water falls in its column (see the header)
            keep(rx[fi]);
        }
        // y faces owned by row j: its south face, and the north boundary for the last row
        for (int jj = j; jj <= (j == ny - 1 ? ny : j); ++jj)
            for (int i = 0; i < nx; ++i) {
                size_t fi = fyi(i, jj, k);
                int32_t& T = ty[fi];
                int64_t& A = ay[fi];
                rem = ry[fi]; left = 0;
                if (jj == 0 || jj == ny) {
                    int pi = portAt(1, i, jj, k);
                    size_t ci = idx(i, jj == 0 ? 0 : ny - 1, k);
                    if (pi >= 0 && !sol[ci]) port(pi, ci, k, T, A);
                    else { T = 0; A = 0; }
                    keep(ry[fi]);
                    continue;
                }
                size_t b = idx(i, jj - 1, k), c = idx(i, jj, k);
                if (sol[b] || sol[c]) { T = 0; A = 0; continue; }
                side(b, c, 1, k, T, A);
                if (T != 0 && airborne(T > 0 ? b : c, k)) T = 0, left = 0;
                keep(ry[fi]);
            }
    }
    // z faces of row j (k = 0 is the box floor or a Down port; k = nz the box ceiling, a wall)
    for (int k = k0; k <= k1; ++k)
        for (int i = 0; i < nx; ++i) {
            size_t fi = fzi(i, j, k);
            int32_t& T = tz[fi];
            int64_t& A = az[fi];
            rem = rz[fi]; left = 0;
            if (k == 0 || k == nz) {
                int pi = k == 0 ? portAt(2, i, j, 0) : -1;
                size_t ci = idx(i, j, 0);
                if (pi >= 0 && !sol[ci]) port(pi, ci, 0, T, A);
                else { T = 0; A = 0; }
                keep(rz[fi]);
                continue;
            }
            size_t b = idx(i, j, k - 1), t = idx(i, j, k);
            if (sol[b] || sol[t]) { T = 0; A = 0; continue; }
            interior(b, t, 2, verticalAcc(b, t), T, A);
            // supported water in a partial cell lies on the cell's floor: it cannot rise through the cell's roof until
            // the cell is full (it rises by filling). Donor-cell would otherwise spray a rising slab's water into the
            // empty cell above, where it fell back and pulled the slab down with it (#4176: the U-bend circulation).
            if ((T > 0 || (T == 0 && left > 0)) && sup[b] && f[b] < capAt(b) && !(f[t] > 0 && sup[t])) T = 0, left = 0;
            keep(rz[fi]);
            // a partial slab lies on its cell's floor: with nothing above it, this face's neighbourhood holds no water
            // and pushes on nothing (the surface of a lake at rest)
            if (f[t] == 0 && f[b] < capAt(b)) A = 0;
        }
    rowRem[j] = remMoved ? 1 : 0;
}

// Serial: what each external would give through its ports, for its limiter (ports in index order).
void Cells::serialExternalLimits() {
    for (External& e : exts) e.give = 0;
    for (const Port& pt : ports) {
        int32_t T = pt.dir == PortDir::West ? tx[fxi(0, pt.j, pt.k)]
                  : pt.dir == PortDir::East ? tx[fxi(cfg.nx, pt.j, pt.k)]
                  : pt.dir == PortDir::South ? ty[fyi(pt.i, 0, pt.k)]
                  : pt.dir == PortDir::North ? ty[fyi(pt.i, cfg.ny, pt.k)]
                  : tz[fzi(pt.i, pt.j, 0)];
        int64_t in = (int64_t)InSign(pt.dir) * T;
        if (in > 0) exts[pt.ext].give += in;
    }
}

// Pass 3 (row j's cells): the forces' momentum change and the sum of each cell's raw outgoing transfers.
void Cells::passImpulse(int j) {
    const int nx = cfg.nx, ny = cfg.ny, nz = cfg.nz;
    const int64_t dt = curDtUs, vmax = (int64_t)cfg.maxSpeedMmS * 1000000;
    // (#6008) n * 1e4 for a cell's water: a river's bed counts by the depth of the water over the cell's floor (RiverBed)
    auto manning = [&](int i, int k) -> int64_t {
        const int64_t own = cfg.manningE4;
        const size_t q = (size_t)j * nx + i;
        if (!cfg.river || own <= 0 || cfg.river->nE4[q] <= own) return own;
        int64_t h = 0;
        for (int z = k; z < nz && !sol[idx(i, j, z)] && f[idx(i, j, z)] > 0 && sup[idx(i, j, z)]; ++z) h += f[idx(i, j, z)];
        return RiverBed::MixE4(cfg.river->nE4[q], cfg.river->over(q, own), cfg.river->levelUm[q] - floorUm(k) - shareAt(idx(i, j, k)), h);
    };
    // Is the face of cell (i, jj, k) on side dir (-1 behind, +1 ahead) along axis a a wall: a solid neighbour, or the
    // box boundary without a port?
    auto wall = [&](int a, int i, int jj, int k, int dir) {
        int ni = i + (a == 0 ? dir : 0), nj = jj + (a == 1 ? dir : 0), nk = k + (a == 2 ? dir : 0);
        if (ni >= 0 && nj >= 0 && nk >= 0 && ni < nx && nj < ny && nk < nz) return sol[idx(ni, nj, nk)] != 0;
        int up = dir > 0 ? 1 : 0;                          // face index: the cell's own (behind) or the next (ahead)
        return portAt(a, i + (a == 0 ? up : 0), jj + (a == 1 ? up : 0), k + (a == 2 ? up : 0)) < 0;
    };
    // (#5334) How high the floor beyond side face q (west, east, south, north) of cell (i, jj, k) stands in the cell's layer,
    // um: the neighbour's share, or at a port the 2D bed (a whole cell: the port is shut). 0 for rock and a box edge
    // without a port (wall()'s business).
    const bool steps = nShares > 0 || nPartBeds > 0;
    auto stepAt = [&](int q, int i, int jj, int k) -> int64_t {
        const int a = q / 2, up = q & 1;
        const int ni = i + (a == 0 ? 2 * up - 1 : 0), nj = jj + (a == 1 ? 2 * up - 1 : 0);
        if (ni >= 0 && nj >= 0 && ni < nx && nj < ny) return shareAt(idx(ni, nj, k));       // 0 in rock
        const int pi = portAt(a, i + (a == 0 ? up : 0), jj + (a == 1 ? up : 0), k);
        return pi < 0 ? 0 : Clamp64(exts[ports[pi].ext].bed - floorUm(k), 0, cap);
    };
    for (int k = bandLo[j]; k < bandHi[j]; ++k)
        for (int i = 0; i < nx; ++i) {
            size_t c = idx(i, j, k);
            if (sol[c] || f[c] == 0) {
                for (auto& v : pN) v[c] = 0;
                fOut[c] = 0;
                limRem[c] = 0;
                continue;
            }
            const int64_t fc = f[c], cc = capAt(c), wet = std::min<int64_t>(fc, cc);
            const size_t xw = fxi(i, j, k), xe = fxi(i + 1, j, k), ys = fyi(i, j, k), yn = fyi(i, j + 1, k);
            const size_t zd = fzi(i, j, k), zu = fzi(i, j, k + 1);
            int64_t dv[3];
            dv[0] = RoundDiv((i128)ax[xw] + ax[xe], 2);
            dv[1] = RoundDiv((i128)ay[ys] + ay[yn], 2);
            int64_t opn[4] = { wet, wet, wet, wet };                // its water over the floor beyond the west, east, south, north face
            if (steps) {
                const int64_t own = shareAt(c);
                int64_t st[4];
                for (int q = 0; q < 4; ++q) {
                    st[q] = stepAt(q, i, j, k);
                    if (st[q] > own) opn[q] = Clamp64(own + wet - st[q], 0, wet);
                }
                // a face's force counts by its open height over the cell's (none for water wholly under the step). By wet
                // heights instead, water behind a sill ran over it at a lower rate (Swe3Share.SillHoldsWaterBack: 24 mm
                // left over the sill after 120 s, 17 mm so, 8 mm in the 2D grid).
                auto part = [&](int q) -> int64_t { return opn[q] == wet ? cc : opn[q] > 0 ? cap - st[q] : 0; };
                if (opn[0] != wet || opn[1] != wet) dv[0] = RoundDiv((i128)ax[xw] * part(0) + (i128)ax[xe] * part(1), 2 * cc);
                if (opn[2] != wet || opn[3] != wet) dv[1] = RoundDiv((i128)ay[ys] * part(2) + (i128)ay[yn] * part(3), 2 * cc);
            }
            const bool underWater = k + 1 < nz && !sol[idx(i, j, k + 1)] && f[idx(i, j, k + 1)] > 0 && sup[idx(i, j, k + 1)];
            if (!sup[c]) {
                dv[2] = -kG * dt;                                   // free fall
                dv[0] = dv[1] = 0;                                  // (#6504 a) no sideways force on unsupported water
            } else if (fc < cc && !underWater && p[2][c] > 0) {
                // a rising surface slab (nothing presses it up but its own momentum) slows at g, down to rest (not
                // past it: overshooting a micro-velocity to -g dt slammed slabs into the water below)
                dv[2] = -std::min<int64_t>(kG * dt, p[2][c] / fc);
            } else {                                                // the mean of its two faces; a floor or roof gives 0
                int64_t lo = k == 0 ? (portD[(size_t)j * nx + i] >= 0 ? az[zd] : 0) : sol[idx(i, j, k - 1)] ? 0 : az[zd];
                // falling water above presses on nothing: its face's -g is its own free fall, not a force on this cell
                int64_t hi = (k == nz - 1 || sol[idx(i, j, k + 1)] || !sup[idx(i, j, k + 1)]) ? 0 : az[zu];
                dv[2] = RoundDiv((i128)lo + hi, 2);
            }
            // Wall friction (Manning, semi-implicit as the 2D faces): supported water touching walls slows by
            // 1 / (1 + g dt n^2 |v| / R^(4/3)), R = the cell's hydraulic radius = wet volume / wetted wall area (a
            // floor or a full cell's roof: the footprint; a side wall: the wet part of it). A slab on a floor gets the
            // 2D law (R = depth); a full 1 m pipe cell walled on four sides R = 0.25 m. Water away from walls and free
            // fall feel none. ds = g dt n^2 |v| / R^(4/3) * 1e9; |v| is the old speed (um/s, max over the axes).
            int64_t ds = 0;
            if (cfg.manningE4 > 0 && sup[c]) {
                int64_t aw = 0;                                          // wetted wall area, um over the footprint
                aw += wall(2, i, j, k, -1) ? cap : 0;
                aw += fc >= cc && wall(2, i, j, k, +1) ? cap : 0;
                for (int a = 0; a < 2; ++a) aw += (wall(a, i, j, k, -1) ? wet : wet - opn[2 * a]) + (wall(a, i, j, k, +1) ? wet : wet - opn[2 * a + 1]);
                int64_t sp = 0;
                for (int a = 0; a < 3; ++a) sp = std::max<int64_t>(sp, (p[a][c] < 0 ? -p[a][c] : p[a][c]) / fc / 1000);
                if (aw > 0 && sp > 0) {
                    const int64_t n = manning(i, k), kFric = 981 * n * n;   // g n^2 * 1e10 (g 981e-2, n^2 * 1e8)
                    const int64_t r = std::max<int64_t>(1, (int64_t)DivI128((i128)wet * cap, aw)); // hydraulic radius, um
                    ds = (int64_t)DivI128((i128)kFric * dt * sp, (i128)r * CbrtE4(r) * 1000);
                }
            }
            for (int a = 0; a < 3; ++a) {
                int64_t v = Clamp64(p[a][c] + fc * dv[a], -fc * vmax, fc * vmax);
                if (ds > 0) v = (int64_t)DivI128((i128)v * 1000000000, 1000000000 + ds);
                if (cfg.dragPermilleS > 0 && sup[c]) v -= RoundDiv((i128)v * cfg.dragPermilleS * dt, (i128)1000000000);
                // momentum into a wall or floor is dropped (inelastic)
                if (v < 0 && wall(a, i, j, k, -1)) v = 0;
                if (v > 0 && wall(a, i, j, k, +1)) v = 0;
                if (a < 2 && ((v < 0 && opn[2 * a] == 0) || (v > 0 && opn[2 * a + 1] == 0))) v = 0; // a step over its water
                pN[a][c] = v;
            }
            // outgoing raw transfers by face: 0 west, 1 east, 2 south, 3 north, 4 down, 5 up (= 2 axis + ahead)
            const int64_t o[6] = { tx[xw] < 0 ? -(int64_t)tx[xw] : 0, tx[xe] > 0 ? tx[xe] : 0,
                                   ty[ys] < 0 ? -(int64_t)ty[ys] : 0, ty[yn] > 0 ? ty[yn] : 0,
                                   tz[zd] < 0 ? -(int64_t)tz[zd] : 0, tz[zu] > 0 ? tz[zu] : 0 };
            int64_t out = 0;
            int big = 0;
            for (int q = 0; q < 6; ++q) { out += o[q]; if (o[q] > o[big]) big = q; }
            out = std::min<int64_t>(out, INT32_MAX);
            fOut[c] = (int32_t)out;
            // A limited cell gives all it holds: each outgoing face gets floor(T * have / want) (passLimit) and the
            // largest face also the rounding remainder. Without it a 1 um droplet moving down and sideways had both
            // faces truncated to 0 and hung in the air at the speed cap for ever (#4176: the settled U-bend).
            int32_t rem = 0;
            if (out > fc) {
                int64_t given = 0;
                for (int q = 0; q < 6; ++q) given += (int64_t)DivI128((i128)o[q] * fc, out);
                rem = (int32_t)(fc - given);
            }
            limRem[c] = rem;
            limFace[c] = (uint8_t)big;
        }
}

// Pass 4 (row j's faces): the donor limiters (a cell, or an external, never gives more than it holds).
void Cells::passDonor(int j) {
    const int nx = cfg.nx, ny = cfg.ny, nz = cfg.nz;
    if (rowCutUm[j] != 0) {                                    // the receiver rule's cuts on this row's faces, last substep
        for (int k = 0; k <= nz; ++k) {
            for (int i = 0; i <= nx && k < nz; ++i) cx[fxi(i, j, k)] = 0;
            for (int jj = j; jj <= (j == ny - 1 ? ny : j) && k < nz; ++jj)
                for (int i = 0; i < nx; ++i) cy[fyi(i, jj, k)] = 0;
            for (int i = 0; i < nx; ++i) cz[fzi(i, j, k)] = 0;
        }
        rowCutUm[j] = 0;
    }
    // giverCell: the donor cell index or SIZE_MAX for an external (pi: its port)
    auto limit = [&](int32_t& T, int16_t& left, size_t behind, size_t ahead, int pi, int a) {
        if (T == 0) return;
        size_t g = T > 0 ? behind : ahead;
        if (g == SIZE_MAX) {                                   // the external gives
            const External& e = exts[ports[pi].ext];
            if (e.give > e.avail) { T = (int32_t)DivI128((i128)T * e.avail, e.give); left = 0; }
            return;
        }
        int64_t want = fOut[g], have = f[g];
        if (want > have) {
            const bool pos = T > 0;
            int32_t r = limRem[g] != 0 && limFace[g] == 2 * a + (pos ? 1 : 0) ? limRem[g] : 0;
            T = (int32_t)DivI128((i128)T * have, want);
            T += pos ? r : -r;
            left = 0;                                          // (#5365) it gave all it held: nothing is owed
        }
    };
    for (int k = bandLo[j]; k < bandHi[j]; ++k) {
        for (int i = 0; i <= nx; ++i) {
            size_t fi = fxi(i, j, k);
            size_t b = i > 0 ? idx(i - 1, j, k) : SIZE_MAX, c = i < nx ? idx(i, j, k) : SIZE_MAX;
            limit(tx[fi], rx[fi], b, c, (i == 0 || i == nx) ? portAt(0, i, j, k) : -1, 0);
        }
        for (int jj = j; jj <= (j == ny - 1 ? ny : j); ++jj)
            for (int i = 0; i < nx; ++i) {
                size_t fi = fyi(i, jj, k);
                size_t b = jj > 0 ? idx(i, jj - 1, k) : SIZE_MAX, c = jj < ny ? idx(i, jj, k) : SIZE_MAX;
                limit(ty[fi], ry[fi], b, c, (jj == 0 || jj == ny) ? portAt(1, i, jj, k) : -1, 1);
            }
    }
    for (int k = bandLo[j]; k <= bandHi[j]; ++k)
        for (int i = 0; i < nx; ++i) {
            size_t fi = fzi(i, j, k);
            size_t b = k > 0 ? idx(i, j, k - 1) : SIZE_MAX, c = k < nz ? idx(i, j, k) : SIZE_MAX;
            limit(tz[fi], rz[fi], b, c, k == 0 ? portAt(2, i, j, 0) : -1, 2);
        }
}

// Pass 5 (row j's cells): the receiver rule (#6504). A cell accepts its room plus what it passes on in this substep; all
// its inflows are scaled by q = qNum / qDen, so several donors share in proportion (qDen 0: nothing is cut). Room ends at
// the fill whose pressure equals the highest total head pushing on the cell, H + v^2 / 2g of a neighbour with water (v
// toward the cell; a port: the 2D surface and velocity). A falling cell has no pressure: it is never overfilled.
void Cells::passRoom(int j) {
    const int nx = cfg.nx, ny = cfg.ny, nz = cfg.nz;
    const int64_t K = cfg.slotK;
    int cut = 0;
    auto velHead = [](int64_t v) -> int64_t { return v > 0 ? (int64_t)DivI128((i128)v * v, (i128)2 * kG * kE9) : 0; };
    for (int k = bandLo[j]; k < bandHi[j]; ++k)
        for (int i = 0; i < nx; ++i) {
            const size_t c = idx(i, j, k);
            qDen[c] = 0;
            if (sol[c]) continue;
            const int64_t t[6] = { tx[fxi(i, j, k)], -(int64_t)tx[fxi(i + 1, j, k)], ty[fyi(i, j, k)],
                                   -(int64_t)ty[fyi(i, j + 1, k)], tz[fzi(i, j, k)], -(int64_t)tz[fzi(i, j, k + 1)] }; // + in
            int64_t in = 0, out = 0;
            for (int64_t v : t) (v > 0 ? in : out) += v > 0 ? v : -v;
            const int64_t cc = capAt(c), fc = f[c];
            if (in == 0 || in <= std::max<int64_t>(0, cc - fc) + out) continue;
            int64_t lim = cc;
            if (sup[c]) {
                const int64_t z = floorUm(k) + shareAt(c), full = std::max(Hs[c], z + cc); // the head at just full
                int64_t most = full;
                for (int q = 0; q < 6; ++q) {
                    const int a = q / 2, s = q & 1 ? -1 : 1;           // s: the axis direction from that side into the cell
                    const int ni = i - (a == 0 ? s : 0), nj = j - (a == 1 ? s : 0), nk = k - (a == 2 ? s : 0);
                    if (ni >= 0 && nj >= 0 && nk >= 0 && ni < nx && nj < ny && nk < nz) {
                        const size_t n = idx(ni, nj, nk);
                        if (sol[n] || f[n] <= 0) continue;
                        most = std::max(most, H[n] + velHead(s * (pN[a][n] / f[n])));
                    } else {
                        const int pi = portAt(a, i + (a == 0 && s < 0), j + (a == 1 && s < 0), k + (a == 2 && s < 0));
                        if (pi < 0) continue;
                        const External& e = exts[ports[pi].ext];
                        if (e.avail <= 0 || e.head <= z) continue;
                        most = std::max(most, e.head + (a < 2 ? velHead(s * e.vel[a]) : 0));
                    }
                }
                lim += (most - full) / K;
            }
            const int64_t allow = std::max<int64_t>(0, lim - fc) + out;
            if (in > allow) { qNum[c] = allow; qDen[c] = in; ++cut; }
        }
    rowCutN[j] = cut;
}

// Pass 6 (row j's faces): the receiver's share of each transfer (one number per face: mass stays exact; what is refused
// stays with the donor) and the momentum each transfer carries: T * (the donor's velocity), the donor's momentum after
// this substep's forces.
void Cells::passLimit(int j) {
    const int nx = cfg.nx, ny = cfg.ny, nz = cfg.nz;
    int64_t cutUm = 0;
    // behind, ahead: the cell indices or SIZE_MAX for an external (pi: its port)
    auto limit = [&](int32_t& T, int16_t& left, int32_t& refused, int64_t* m, size_t behind, size_t ahead, int pi, int a) {
        for (int q = 0; q < 3; ++q) m[q] = 0;
        if (T == 0) return;
        const size_t g = T > 0 ? behind : ahead, r = T > 0 ? ahead : behind;
        const bool shared = r != SIZE_MAX && !sol[r] && qDen[r] != 0;
        if (shared) {
            const int32_t kept = (int32_t)DivI128((i128)T * qNum[r], qDen[r]); // toward 0
            refused = T - kept;
            cutUm += refused < 0 ? -(int64_t)refused : refused;
            T = kept;
            left = 0;
        }
        if (g == SIZE_MAX) {                                   // the external gives
            Port& pt = ports[pi];
            m[a] = (int64_t)T * InSign(pt.dir) * pt.u;         // its velocity: the port's, along the axis
            if (shared) pt.u = (int64_t)DivI128((i128)pt.u * qNum[r], qDen[r]); // refused as at a wall
            return;
        }
        const int64_t have = f[g];
        if (have > 0)
            for (int q = 0; q < 3; ++q) m[q] = (int64_t)DivI128((i128)T * pN[q][g], have);
    };
    // Between two full, supported cells (enclosed or deep water), and sideways between any two supported wet cells
    // (slabs too): a conservative exchange of 1/16 of their velocity difference per substep, weighted by the smaller
    // fill. Cell-centred momentum cannot see an odd-even (checkerboard) velocity mode through the face-mean forces;
    // this damps it, and stands in for friction in pipes and tunnels. Without it on slabs (pass 4, #4176) a steady
    // 0.28 m river in a 3D-only channel ran a self-sustained odd-even slosh of 8 cm rms in its levels and 0.46 m/s in its
    // velocities (Swe3Channel.SlabFlowSmooth), and scene F's seam stood 13.8 mm high. Vertically only full cells mix (a
    // slab over falling water or air must not be dragged).
    //
    // Pass d (#4176): the sideways mix of slabs (not both full) is biharmonic, not the Laplacian above. The Laplacian
    // (1/16 per substep at 1 m cells and 25 ms substeps: a viscosity of 2.5 m^2/s) damped smooth velocity gradients
    // too, and so the real flow: scene F's chamber filled at 268 s (197 s without it; a weir estimate for the 2 x 2 m
    // sinkhole, 0.3 m of head over its 8 m rim, gives 2.2 m^3/s of capacity, so it should swallow the whole 1 m^3/s
    // river) because the approach flow could not turn into the hole. The biharmonic flux b -> c, k (3 (vb - vc) -
    // (va - vd)) with a, d the cells behind b and ahead of c, is zero on any linear (and quadratic) velocity profile and
    // damps the odd-even mode at the same rate (8 k = 2/16 per face). A dry or unsupported (falling) a or d, such as
    // the rim of scene F's sinkhole, is extrapolated linearly (va = 2 vb - vc).
    // Unsupported (falling) cells never take part, as before, so a jet is not braked in the air.
    // The share is per substep, not per second (#5365): at 3.125 ms water creeps over a sill of cells with a bottom share more braked
    // than at 25 ms, and 1.75 mm stay over it. Scaled with dt below 12.5 ms that was 0.98 mm, but a 5.2 m lake over a flat 0.25 m bed
    // blew up at 3.125 ms (200 mm bump: 0.188 m/s at 60 s, 1.82 m/s at 120 s; #5363). Scaled from 25 ms, five gates failed.
    const size_t sx = 1, sy = (size_t)nx;
    auto wetSup = [&](size_t x, int64_t lo) { return x != SIZE_MAX && !sol[x] && sup[x] && f[x] >= lo; };
    auto mix = [&](int64_t* m, size_t b, size_t c, bool sideways, size_t a, size_t d) {
        if (b == SIZE_MAX || c == SIZE_MAX || sol[b] || sol[c] || !sup[b] || !sup[c]) return;
        const int64_t fb = f[b], fc = f[c];
        // (#5334) side by side only the water over the higher floor touches (all of the lesser fill without shares)
        int64_t w = std::min(fb, fc);
        if (sideways && nShares > 0) {
            w = std::min(share[b] + fb, share[c] + fc) - std::max(share[b], share[c]);
            if (w <= 0) return;
        }
        if (fb >= capAt(b) - ten[b] && fc >= capAt(c) - ten[c]) {
            for (int q = 0; q < 3; ++q)
                m[q] += (int64_t)DivI128((i128)(pN[q][b] / fb - pN[q][c] / fc) * w, 1 << (kFullMixShift + gShift));
            return;
        }
        if (!sideways || fb < 1 || fc < 1) return;
        bool ha = wetSup(a, 1), hd = wetSup(d, 1);
        bool ra = !ha && (a == SIZE_MAX || sol[a]), rd = !hd && (d == SIZE_MAX || sol[d]);    // rock or the box edge
        if (nShares > 0) {  // a step as high as the slab's surface is rock to it; water wholly under its floor is not joined
            if (a != SIZE_MAX && !sol[a]) { ra = share[a] >= share[b] + fb; ha = ha && !ra && share[a] + f[a] > share[b]; }
            if (d != SIZE_MAX && !sol[d]) { rd = share[d] >= share[c] + fc; hd = hd && !rd && share[d] + f[d] > share[c]; }
        }
        // A slab against rock or the box edge (a window, a door, a passage's end) keeps the Laplacian: with the
        // biharmonic there, scene G's seiche pumped its east windows to a 14 mm standing step (5.3 mm with this).
        if (ra || rd) {
            for (int q = 0; q < 3; ++q)
                m[q] += (int64_t)DivI128((i128)(pN[q][b] / fb - pN[q][c] / fc) * w, 1 << (kFullMixShift + gShift));
            return;
        }
        for (int q = 0; q < 3; ++q) {
            const int64_t vb = pN[q][b] / fb, vc = pN[q][c] / fc;
            const int64_t va = ha ? pN[q][a] / f[a] : 2 * vb - vc, vd = hd ? pN[q][d] / f[d] : 2 * vc - vb;
            m[q] += (int64_t)DivI128((i128)(3 * (vb - vc) - (va - vd)) * w, 1 << (kSlabMixShift + gShift));
        }
    };
    int64_t m[3];
    for (int k = bandLo[j]; k < bandHi[j]; ++k) {
        for (int i = 0; i <= nx; ++i) {
            size_t fi = fxi(i, j, k);
            size_t b = i > 0 ? idx(i - 1, j, k) : SIZE_MAX, c = i < nx ? idx(i, j, k) : SIZE_MAX;
            limit(tx[fi], rx[fi], cx[fi], m, b, c, (i == 0 || i == nx) ? portAt(0, i, j, k) : -1, 0);
            mix(m, b, c, true, i > 1 ? b - sx : SIZE_MAX, i + 1 < nx ? c + sx : SIZE_MAX);
            for (int q = 0; q < 3; ++q) mx[q][fi] = m[q];
        }
        for (int jj = j; jj <= (j == ny - 1 ? ny : j); ++jj)
            for (int i = 0; i < nx; ++i) {
                size_t fi = fyi(i, jj, k);
                size_t b = jj > 0 ? idx(i, jj - 1, k) : SIZE_MAX, c = jj < ny ? idx(i, jj, k) : SIZE_MAX;
                limit(ty[fi], ry[fi], cy[fi], m, b, c, (jj == 0 || jj == ny) ? portAt(1, i, jj, k) : -1, 1);
                mix(m, b, c, true, jj > 1 ? b - sy : SIZE_MAX, jj + 1 < ny ? c + sy : SIZE_MAX);
                for (int q = 0; q < 3; ++q) my[q][fi] = m[q];
            }
    }
    for (int k = bandLo[j]; k <= bandHi[j]; ++k)
        for (int i = 0; i < nx; ++i) {
            size_t fi = fzi(i, j, k);
            size_t b = k > 0 ? idx(i, j, k - 1) : SIZE_MAX, c = k < nz ? idx(i, j, k) : SIZE_MAX;
            limit(tz[fi], rz[fi], cz[fi], m, b, c, k == 0 ? portAt(2, i, j, 0) : -1, 2);
            mix(m, b, c, false, SIZE_MAX, SIZE_MAX);
            for (int q = 0; q < 3; ++q) mz[q][fi] = m[q];
        }
    rowCutUm[j] = cutUm;
}

// Pass 7 (row j's cells): continuity and momentum from the six faces; the row's CFL speed.
void Cells::passCells(int j) {
    const int nx = cfg.nx;
    int top = 0;
    const int64_t K = cfg.slotK, vmax = (int64_t)cfg.maxSpeedMmS * 1000000;
    int64_t smax = 0, cmax = 0;                     // max |v| + c; max c (its own CFL number: cflSpeed)
    bool moved = rowRem[j] != 0;                     // anything in this row changed or crossed a face (sleep); a remainder
                                                     // that changed counts: it will be a transfer
    for (int k = bandLo[j]; k < bandHi[j]; ++k)
        for (int i = 0; i < nx; ++i) {
            size_t c = idx(i, j, k);
            if (sol[c]) continue;
            const size_t xw = fxi(i, j, k), xe = fxi(i + 1, j, k), ys = fyi(i, j, k), yn = fyi(i, j + 1, k);
            const size_t zd = fzi(i, j, k), zu = fzi(i, j, k + 1);
            moved = moved || (tx[xw] | tx[xe] | ty[ys] | ty[yn] | tz[zd] | tz[zu]) != 0;
            // a force on a face this row owns (even one that rounded to no transfer) keeps it awake: forces scale with
            // dt, so only a row whose faces all push exactly nothing stays asleep at any shorter substep
            moved = moved || (ax[xw] | ax[xe] | ay[ys] | az[zd] | az[zu]) != 0 || (j == cfg.ny - 1 && ay[yn] != 0);
            // (#6504) refused water (the receiver rule): the donor keeps it and loses its momentum into that face, as at a wall
            int64_t drop[3] = { 0, 0, 0 };
            const int32_t cut[6] = { cx[xw], cx[xe], cy[ys], cy[yn], cz[zd], cz[zu] };
            if ((cut[0] | cut[1] | cut[2] | cut[3] | cut[4] | cut[5]) != 0) {
                moved = true;
                for (int q = 0; q < 6; ++q) {
                    const int a = q / 2;
                    const int64_t away = q & 1 ? cut[q] : -(int64_t)cut[q];    // > 0: this cell was the donor
                    if (away <= 0 || f[c] <= 0 || ((q & 1) ? pN[a][c] <= 0 : pN[a][c] >= 0)) continue;
                    drop[a] += (int64_t)DivI128((i128)pN[a][c] * away, f[c]);
                }
            }
            int64_t fc = (int64_t)f[c] + tx[xw] - tx[xe] + ty[ys] - ty[yn] + tz[zd] - tz[zu];
            f[c] = (int32_t)fc;
            int64_t vabs = 0;
            for (int q = 0; q < 3; ++q) {
                moved = moved || pN[q][c] != p[q][c] ||
                        (mx[q][xw] | mx[q][xe] | my[q][ys] | my[q][yn] | mz[q][zd] | mz[q][zu]) != 0;
                int64_t v = pN[q][c] - drop[q] + mx[q][xw] - mx[q][xe] + my[q][ys] - my[q][yn] + mz[q][zd] - mz[q][zu];
                v = fc > 0 ? Clamp64(v, -fc * vmax, fc * vmax) : 0;
                moved = moved || v != p[q][c];
                p[q][c] = v;
                if (fc > 0) vabs = std::max<int64_t>(vabs, (v < 0 ? -v : v) / fc);
            }
            if (fc > 0) {
                top = k + 1;
                const int64_t cc = capAt(c);
                int64_t d = !sup[c] ? 0 : fc >= cc - ten[c] ? K * cap + std::max<int64_t>(0, H[c] - floorUm(k)) : fc;
                // (#5334) a thin cell's suction limit stops at half of what it holds: its slope 1 + D / limit can pass K
                if (cc < cap && sup[c] && fc >= cc - ten[c] && ten[c] == cc / 2)
                    d += std::max<int64_t>(0, (int64_t)DivI128((i128)(Hs[c] - floorUm(k) - cap) * cap, ten[c]) + cap - K * cap);
                const int64_t cw = (int64_t)ISqrt((uint64_t)(9810000ll * d)); // um/s
                smax = std::max(smax, cw + vabs / 1000);
                cmax = std::max(cmax, cw);
            }
        }
    rowSpeed[j] = std::max(smax, cflSpeed(cmax, 0));
    rowAwake[j] = moved ? 1 : 0;
    if (!moved) rowIdleDtUs[j] = curDtUs;
    rowTopN[j] = top;
}

// Serial: each port's final transfer, the externals' nets and the ledger.
void Cells::serialPortTotals() {
    for (int j : proc) { nCutCells += rowCutN[j]; nCutUm += rowCutUm[j]; }
    for (External& e : exts) { e.net = 0; e.out = 0; e.mOut[0] = e.mOut[1] = 0; }
    for (Port& pt : ports) {
        size_t fi = pt.dir == PortDir::West ? fxi(0, pt.j, pt.k)
                  : pt.dir == PortDir::East ? fxi(cfg.nx, pt.j, pt.k)
                  : pt.dir == PortDir::South ? fyi(pt.i, 0, pt.k)
                  : pt.dir == PortDir::North ? fyi(pt.i, cfg.ny, pt.k)
                  : fzi(pt.i, pt.j, 0);
        const int a = AxisOf(pt.dir), s = InSign(pt.dir);
        const int32_t T = a == 0 ? tx[fi] : a == 1 ? ty[fi] : tz[fi];
        pt.lastIn = (int64_t)s * T;
        External& e = exts[pt.ext];
        e.net += pt.lastIn;
        e.total += pt.lastIn;
        led.ports += pt.lastIn;
        if (pt.lastIn != 0 || pt.u != 0) wakeRow(pt.j);
        if (pt.lastIn < 0) {
            // the face's momentum flux (+axis) is T * v of the donor cell; what left the box is minus its inward part
            const std::vector<int64_t>* m = a == 0 ? mx : a == 1 ? my : mz;
            e.mOut[0] -= s * m[0][fi];
            e.mOut[1] -= s * m[1][fi];
            e.out -= pt.lastIn;
        }
    }
}

// Sources and sinks, serial in cell order: integer fill per substep with the remainder carried (as Grid). Added water
// is at rest (it dilutes the cell's velocity); a sink takes water at the cell's velocity (keeps it).
void Cells::applySources() {
    if (sources.empty()) return;
    const int64_t unit = (int64_t)cfg.cellMm * cfg.cellMm * 1000;
    for (Source& s : sources) {
        size_t c = (size_t)s.cell;
        if (sol[c]) continue;
        s.accMm3Us += s.rateMm3s * curDtUs;
        int64_t dh = s.accMm3Us / unit;
        s.accMm3Us -= dh * unit;
        if (dh == 0) continue;                       // nothing this substep (an asleep row stays asleep)
        int32_t& d = f[c];
        if (dh >= 0) {
            d = (int32_t)std::min<int64_t>(INT32_MAX, d + dh);
            led.sourced += dh;
            const int sj = (int)((c / cfg.nx) % cfg.ny);
            rowTop[sj] = std::max(rowTop[sj], (int)(c / ((size_t)cfg.nx * cfg.ny)) + 1);
        } else {
            int64_t take = std::min<int64_t>(d, -dh), before = d;
            d = (int32_t)(d - take);
            led.sunk += take;
            for (auto& v : p) v[c] = before > 0 ? (int64_t)(((i128)v[c] * d) / before) : 0;
            if (take < -dh) s.accMm3Us = 0;
        }
        int j = (int)((c / cfg.nx) % cfg.ny);
        wakeRow(j);
        int64_t dd = d >= capAt(c) ? (int64_t)cfg.slotK * cap + d : d;
        rowSpeed[j] = std::max<int64_t>(rowSpeed[j], cflSpeed((int64_t)ISqrt((uint64_t)(9810000ll * dd)), 0));
    }
}

// ---- Coupled: the seam ----

Coupled::Coupled(Grid& g2, Cells& c3, int ox_, int oy_) : g(g2), c(c3), ox(ox_), oy(oy_) {}

int Coupled::externalFor(int i2, int j2) {
    int col = j2 * g.nx() + i2;
    for (size_t e = 0; e < extCol.size(); ++e)
        if (extCol[e] == col) return (int)e;
    extCol.push_back(col);
    g.holdFilm(i2, j2);               // (#4903) a film beside the box does not dry: the box may stand against it or feed it
    return c.addExternal();
}

void Coupled::autoPorts(bool lateral, bool down) {
    const int nx = c.nx(), ny = c.ny(), nz = c.nz();
    auto in2 = [&](int i2, int j2) { return i2 >= 0 && j2 >= 0 && i2 < g.nx() && j2 < g.ny(); };
    if (lateral)
        for (int k = 0; k < nz; ++k) {
            for (int j = 0; j < ny; ++j) {
                if (in2(ox - 1, oy + j) && !c.solid(0, j, k)) c.addPort(0, j, k, PortDir::West, externalFor(ox - 1, oy + j));
                if (in2(ox + nx, oy + j) && !c.solid(nx - 1, j, k))
                    c.addPort(nx - 1, j, k, PortDir::East, externalFor(ox + nx, oy + j));
            }
            for (int i = 0; i < nx; ++i) {
                if (in2(ox + i, oy - 1) && !c.solid(i, 0, k)) c.addPort(i, 0, k, PortDir::South, externalFor(ox + i, oy - 1));
                if (in2(ox + i, oy + ny) && !c.solid(i, ny - 1, k))
                    c.addPort(i, ny - 1, k, PortDir::North, externalFor(ox + i, oy + ny));
            }
        }
    if (down)
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i)
                if (in2(ox + i, oy + j) && !c.solid(i, j, 0)) c.addPort(i, j, 0, PortDir::Down, externalFor(ox + i, oy + j));
}

void Coupled::substep(int64_t dtUs) {
    if (dtUs <= 0) return;
    readHeads();
    g.substep(dtUs);
    substepBox(dtUs);
}

void Coupled::readHeads() {
    extHead.resize(extCol.size());
    for (size_t e = 0; e < extCol.size(); ++e) extHead[e] = g.surfaceUm(extCol[e] % g.nx(), extCol[e] / g.nx());
}

void Coupled::substepBox(int64_t dtUs) {
    if (dtUs <= 0) return;
    const int n2 = g.nx();
    for (size_t e = 0; e < extCol.size(); ++e) {
        int i2 = extCol[e] % n2, j2 = extCol[e] / n2;
        g.holdFilm(i2, j2);
        // the 2D velocity coming at the box: on the column's far face (its face on the seam is the box's, not the grid's)
        const int64_t d = g.depthUm(i2, j2);
        auto vel = [&](int64_t q) { return d > g.config().wetEpsUm ? (int64_t)((i128)q * 1000000 / d) : 0; };
        const int64_t vx = i2 < ox ? vel(g.qxE9(i2, j2)) : i2 >= ox + c.nx() ? vel(g.qxE9(i2 + 1, j2)) : 0;
        const int64_t vy = j2 < oy ? vel(g.qyE9(i2, j2)) : j2 >= oy + c.ny() ? vel(g.qyE9(i2, j2 + 1)) : 0;
        c.setExternal((int)e, extHead[e], g.bedUm(i2, j2), d, vx, vy);
    }
    c.substep(dtUs);
    for (size_t e = 0; e < extCol.size(); ++e) {
        int64_t net = c.externalNetUm((int)e);
        if (net != 0) g.exchangeSeamUm(extCol[e] % n2, extCol[e] / n2, -net);
        // after the mass: the column's depth now includes what arrived
        // (seamMomentum off: what arrives comes at rest, mixed in all the same; the A/B against momentum handed over)
        const bool sm = c.config().seamMomentum;
        const int64_t mX = sm ? c.externalOutMomentum((int)e, 0) : 0, mY = sm ? c.externalOutMomentum((int)e, 1) : 0;
        const int64_t out = c.externalOutUm((int)e);
        if (mX != 0 || mY != 0 || out != 0) g.addSeamMomentum(extCol[e] % n2, extCol[e] / n2, mX, mY, out);
    }
}

int Coupled::step(int64_t dtUs) {
    int n = 0;
    int64_t rem = dtUs;
    const Config& c2 = g.config();
    while (rem > 0 && n < 100000) {
        int64_t lim = std::min<int64_t>(c2.maxSubstepUs, c.cflLimitUs());
        int64_t s2 = g.maxWaveSpeedUmS();
        if (s2 > 0) lim = std::min<int64_t>(lim, (int64_t)c2.cflPermille * c2.cellMm * 1000000ll / s2);
        lim = std::max<int64_t>(lim, 1);
        int64_t parts = (rem + lim - 1) / lim;
        int64_t d = (rem + parts - 1) / parts;
        substep(d);
        rem -= d;
        ++n;
    }
    return n;
}

uint64_t Coupled::stateHash() const {
    uint64_t a = g.stateHash(), b = c.stateHash();
    return a ^ (b + 0x9e3779b97f4a7c15ull + (a << 6) + (a >> 2));
}

} // namespace swe

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#4176 b, c): the 3D cell gates and the seam gates ----
// Analytic references (free fall, Torricelli, levels) are evaluated in double here: only the kernels are integer.
#include <gtest/gtest.h>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <functional>
#include <future>
#include <memory>
#include <mutex>
#include <thread>

namespace swe { extern double gBook[6], gRes[7]; extern int gDiv, gShift; }
namespace {
using namespace swe;

constexpr double kGd = 9.81;

struct Lcg3 { // deterministic test noise
    uint64_t s;
    explicit Lcg3(uint64_t seed) : s(seed) {}
    uint32_t next() { s = s * 6364136223846793005ull + 1442695040888963407ull; return (uint32_t)(s >> 33); }
    int range(int lo, int hi) { return lo + (int)(next() % (uint32_t)(hi - lo + 1)); }
};

Config3 C3(int nx, int ny, int nz, int cellMm = 1000) {
    Config3 c;
    c.nx = nx; c.ny = ny; c.nz = nz; c.cellMm = cellMm;
    return c;
}

// Terrain with caves: a random floor, then random rock cells above it (overhangs, capped tunnels, closed pockets).
void CaveTerrain(Cells& c, uint64_t seed, int floorLo, int floorHi, int rockTop, int rockOneIn) {
    Lcg3 r(seed);
    for (int j = 0; j < c.ny(); ++j)
        for (int i = 0; i < c.nx(); ++i) {
            int h = r.range(floorLo, floorHi);
            for (int k = 0; k < c.nz(); ++k)
                if (k < h || (k < rockTop && r.range(1, rockOneIn) == 1)) c.setSolid(i, j, k, true);
        }
}

bool NoTransfers(const Cells& c) {
    for (int k = 0; k < c.nz(); ++k)
        for (int j = 0; j < c.ny(); ++j)
            for (int i = 0; i < c.nx(); ++i)
                if (c.transferXUm(i, j, k) || c.transferYUm(i, j, k) || c.transferZUm(i, j, k)) return false;
    return true;
}

// Surface of the water in one (i, j) column of cells: the top of the highest water, um (-1: dry).
int64_t SurfaceOf(const Cells& c, int i, int j) {
    for (int k = c.nz() - 1; k >= 0; --k)
        if (!c.solid(i, j, k) && c.fillUm(i, j, k) > 0)
            return c.floorUm(k) + std::min(c.fillUm(i, j, k), c.capUm());
    return -1;
}

// |v| of a cell's water, m/s.
double Speed3(const Cells& c, int i, int j, int k) {
    double v2 = 0;
    for (int a = 0; a < 3; ++a) { const double v = c.velE9(i, j, k, a) * 1e-9; v2 += v * v; }
    return std::sqrt(v2);
}

// Gate: a lake at rest in caves (overhangs, capped tunnels with their slot overfill, closed pockets) stays
// bit-identical, at a level inside a layer and at a layer boundary. No transfer anywhere.
TEST(Swe3LakeAtRest, CavesBitExact) {
    for (int64_t level : { 9500000ll, 10000000ll, 12250000ll }) {
        Cells c(C3(24, 20, 16));
        CaveTerrain(c, 11, 1, 4, 15, 5);
        c.fillToLevelUm(level);
        int capped = 0;
        for (int k = 0; k < 16; ++k)
            for (int j = 0; j < 20; ++j)
                for (int i = 0; i < 24; ++i) capped += c.fillUm(i, j, k) > c.capUm() ? 1 : 0;
        uint64_t h0 = c.stateHash();
        int64_t v0 = c.totalUm();
        for (int n = 0; n < 5000; ++n) c.substep(10000);
        EXPECT_EQ(c.stateHash(), h0) << "level " << level;
        EXPECT_EQ(c.totalUm(), v0);
        EXPECT_TRUE(NoTransfers(c));
        EXPECT_EQ(c.awakeRows(), 0) << "a lake at rest sleeps";
        EXPECT_EQ(c.processedRows(), 0);
        EXPECT_GT(capped, 20) << "the scene should hold capped (pressurised) cells";
        std::printf("[ swe3 ] lake at rest, level %.2f m: %d capped cells held, hash %016llx\n", level * 1e-6, capped,
                    (unsigned long long)h0);
    }
}

// The pop gate: a level that is not a multiple of the slot stiffness (capped cells get a rounded overfill), 2 s of
// 25 ms ticks: the largest surface change of any column under 1 cm.
TEST(Swe3LakeAtRest, NoPopFirstTwoSeconds) {
    Cells c(C3(24, 20, 16));
    CaveTerrain(c, 12, 1, 4, 15, 5);
    c.fillToLevelUm(9512345);
    std::vector<int64_t> s0;
    for (int j = 0; j < 20; ++j)
        for (int i = 0; i < 24; ++i) s0.push_back(SurfaceOf(c, i, j));
    for (int n = 0; n < 80; ++n) c.step(25000);
    int64_t worst = 0;
    for (int j = 0; j < 20; ++j)
        for (int i = 0; i < 24; ++i) worst = std::max<int64_t>(worst, std::llabs(SurfaceOf(c, i, j) - s0[j * 24 + i]));
    std::printf("[ swe3 ] pop: largest surface change in 2 s %lld um\n", (long long)worst);
    EXPECT_LT(worst, 10000);
    EXPECT_EQ(c.massErrorUm(), 0);
}

// Gate: exact mass with falls, a dam break in caves, sources and a sink that runs dry: the ledger at every substep.
TEST(Swe3Mass, ExactWithFallsSourcesSinks) {
    Cells c(C3(20, 16, 14, 500));
    CaveTerrain(c, 5, 0, 2, 12, 7);
    for (int k = 3; k < 12; ++k)
        for (int j = 2; j < 14; ++j)
            for (int i = 1; i < 7; ++i)
                if (!c.solid(i, j, k)) c.setFillUm(i, j, k, c.capUm()); // a block of water, released
    for (int i = 0; i < 20; ++i) c.setSolid(i, 8, 9, true);             // a ledge it pours over
    c.setSourceMm3s(15, 4, 13, 400000000);                              // 0.4 m^3/s near the ceiling: a fall
    c.setSourceMm3s(10, 12, 2, -200000000);                             // a drain
    int64_t worstErr = 0;
    int negatives = 0;
    for (int n = 0; n < 2000; ++n) {
        c.substep(5000);
        worstErr = std::max<int64_t>(worstErr, std::llabs(c.massErrorUm()));
    }
    for (int k = 0; k < 14; ++k)
        for (int j = 0; j < 16; ++j)
            for (int i = 0; i < 20; ++i) negatives += c.fillUm(i, j, k) < 0 ? 1 : 0;
    EXPECT_EQ(worstErr, 0);
    EXPECT_EQ(negatives, 0);
    EXPECT_GT(c.ledger().sourced, 0);
    EXPECT_GT(c.ledger().sunk, 0);
}

// Gate: falls carry velocity. A 1 m blob released in a 15 m shaft: no cell is supported, so the mean velocity
// (momentum over mass) is exactly g t, and the centre of mass follows z0 - g t^2 / 2.
TEST(Swe3Fall, FreeFallBlob) {
    const int nz = 60, cell = 250;                     // 0.25 m cells, 15 m shaft
    Cells c(C3(1, 1, nz, cell));
    for (int k = 48; k < 52; ++k) c.setFillUm(0, 0, k, c.capUm());
    auto com = [&]() {                                 // centre of mass (cell centres), m
        double m = 0, s = 0;
        for (int k = 0; k < nz; ++k) { double w = c.fillUm(0, 0, k); m += w; s += w * (k + 0.5) * cell * 1e-3; }
        return s / m;
    };
    const double z0 = com();
    for (int n = 0; n < 40; ++n) c.step(25000);        // 1 s: the blob falls 4.9 m, its front stays above the floor
    const double t = c.timeUs() * 1e-6;
    double v = (double)c.totalMomentum(2) / (double)c.totalUm() * 1e-9, want = -kGd * t;
    double dz = com() - z0, dzWant = -0.5 * kGd * t * t;
    std::printf("[ swe3 ] free fall after %.3f s: mean v %.4f m/s (g t %.4f, err %.3f%%), drop %.3f m (g t^2/2 %.3f, "
                "err %.2f%%)\n", t, v, want, 100 * std::fabs(v - want) / -want, dz, dzWant,
                100 * std::fabs(dz - dzWant) / -dzWant);
    EXPECT_LT(std::fabs(v - want) / -want, 0.005);
    EXPECT_LT(std::fabs(dz - dzWant) / -dzWant, 0.05);
    EXPECT_EQ(c.massErrorUm(), 0);
}

// Gate: a steady stream poured into a 21 m shaft reaches v = sqrt(2 g h) after falling h (Torricelli / Bernoulli).
TEST(Swe3Fall, SteadyStreamSqrt2gh) {
    const int nz = 84, cell = 250;                     // 21 m shaft of 0.25 m cells
    Cells c(C3(1, 1, nz, cell));
    c.setSourceMm3s(0, 0, nz - 1, 6250000);            // 0.00625 m^3/s (0.1 m/s of fill rate over 0.0625 m^2)
    c.setSourceMm3s(0, 0, 0, -1000000000000ll);        // the floor cell drains everything
    for (int n = 0; n < 240; ++n) c.step(25000);       // 6 s; the first water lands after ~2.1 s
    const double top = (nz - 0.5) * cell * 1e-3;       // the source cell's centre, m
    double worst = 0;
    for (double h : { 5.0, 10.0, 15.0, 20.0 }) {
        int k = (int)std::lround((top - h) / (cell * 1e-3) - 0.5); // the cell whose centre is h below the source
        double hk = top - (k + 0.5) * cell * 1e-3;
        double v = -c.velE9(0, 0, k, 2) * 1e-9, want = std::sqrt(2 * kGd * hk);
        worst = std::max(worst, std::fabs(v - want) / want);
        std::printf("[ swe3 ] stream: h %.3f m: v %.3f m/s, sqrt(2 g h) %.3f (err %.2f%%)\n", hk, v, want,
                    100 * std::fabs(v - want) / want);
    }
    EXPECT_LT(worst, 0.05);
    EXPECT_EQ(c.massErrorUm(), 0);
}

// (#6504) The receiver rule's hand cases, numbers from physics (1 m cells).

// A hole beside deep water: a closed 10 x 1 box, 9 columns 7 m deep, one empty. Level 9 * 7 / 10 = 6.30 m in the end; no
// cell takes more than the head that pushes on it holds, 1 + 7 / 50 = 1.14 m (and one substep's outflow).
TEST(Swe3Receiver, HoleBesideDeepWater) {
    Cells c(C3(10, 1, 10));
    for (int i = 0; i < 9; ++i)
        for (int k = 0; k < 7; ++k) c.setFillUm(i, 0, k, c.capUm());
    int32_t most = 0;
    int substeps = 0;
    for (int n = 0; n < 40 * 300; ++n) {
        substeps += c.step(25000);
        for (int k = 0; k < 10; ++k)
            for (int i = 0; i < 10; ++i) most = std::max(most, c.fillUm(i, 0, k));
    }
    double lo = 1e9, hi = 0;
    for (int i = 0; i < 10; ++i) {
        double m = 0;
        for (int k = 0; k < 10; ++k) m += c.fillUm(i, 0, k) * 1e-6;
        lo = std::min(lo, m); hi = std::max(hi, m);
    }
    std::printf("[ rule ] hole beside 7 m: fullest cell %.3f m, columns after 300 s %.3f..%.3f m, %d substeps\n", most * 1e-6,
                lo, hi, substeps);
    EXPECT_EQ(c.massErrorUm(), 0);
    EXPECT_LT(most, 1300000); // 1.14 m and one substep's outflow
    EXPECT_GT(lo, 6.25); // the bottom cells hold their slot overfill, so the columns stand a little over 6.30 m of fill
    EXPECT_LT(hi, 6.45);
}

// A dead-end tunnel, 10 roofed cells, its ceiling 20 m under a large reservoir (level 21 m over the floor): water enters at
// no more than sqrt(2 g 20) = 19.8 m/s and rests at 1 + 20 / 50 = 1.400 m per cell, 14.0 m3.
TEST(Swe3Receiver, DeadEndTunnelFillsToTheReservoirHead) {
    Cells c(C3(10, 1, 1));
    const int e = c.addExternal();
    c.addPort(0, 0, 0, PortDir::West, e);
    int64_t fastest = 0;
    int32_t most = 0;
    for (int n = 0; n < 40 * 120; ++n) {
        c.setExternal(e, 21000000, 0, 1000000000);
        c.step(25000);
        fastest = std::max<int64_t>(fastest, c.portSpeedE9(0));
        for (int i = 0; i < 10; ++i) most = std::max(most, c.fillUm(i, 0, 0));
    }
    int64_t lo = INT64_MAX, hi = 0;
    for (int i = 0; i < 10; ++i) { lo = std::min<int64_t>(lo, c.fillUm(i, 0, 0)); hi = std::max<int64_t>(hi, c.fillUm(i, 0, 0)); }
    std::printf("[ rule ] dead-end tunnel: inflow at most %.2f m/s, fullest cell %.3f m, after 120 s %.4f..%.4f m, %.3f m3\n",
                fastest * 1e-9, most * 1e-6, lo * 1e-6, hi * 1e-6, c.totalUm() * 1e-6);
    EXPECT_EQ(c.massErrorUm(), 0);
    EXPECT_LT(fastest, 19900000000ll);
    EXPECT_GT(lo, 1390000);
    EXPECT_LT(hi, 1410000);
}

// One full falling cell beside a wall, 20 m up: no sideways speed at all, down at 19.8 m/s when it lands at 2.02 s.
TEST(Swe3Receiver, FullFallingCellBesideAWallFallsStraight) {
    Cells c(C3(3, 1, 25));
    for (int k = 0; k < 25; ++k) c.setSolid(0, 0, k, true);
    c.setFillUm(1, 0, 20, c.capUm());
    int64_t vx = 0, vz = 0;
    int substeps = 0;
    for (int n = 0; n < 80; ++n) { // 2.0 s
        substeps += c.step(25000);
        if (c.fillUm(1, 0, 0) + c.fillUm(2, 0, 0) > c.capUm() / 2) break; // half of it has landed (a little runs ahead)
        for (int k = 1; k < 25; ++k)
            for (int i = 1; i < 3; ++i) {
                vx = std::max<int64_t>(vx, std::llabs((long long)c.velE9(i, 0, k, 0)));
                vz = std::max<int64_t>(vz, std::llabs((long long)c.velE9(i, 0, k, 2)));
            }
    }
    std::printf("[ rule ] falling cell beside a wall: max |vx| %.3f, max |vz| %.2f m/s, %d substeps\n", vx * 1e-9, vz * 1e-9,
                substeps);
    EXPECT_EQ(c.massErrorUm(), 0);
    EXPECT_EQ(vx, 0);
    EXPECT_NEAR(vz * 1e-9, 19.62, 0.6);
}

// An over-full falling cell beside a wall: no more sideways speed than before the receiver rule (0 and 6.1 m/s).
TEST(Swe3Receiver, OverfullFallingCellBesideAWallDoesNotRunAway) {
    struct Case { int nx, nz, k; int32_t fillUm; int steps; };
    for (const Case q : { Case{ 3, 60, 55, 3000000, 20 }, Case{ 16, 40, 20, 2000000, 160 } }) {
        Cells c(C3(q.nx, 1, q.nz));
        for (int k = 0; k < q.nz; ++k) c.setSolid(0, 0, k, true);
        c.setFillUm(1, 0, q.k, q.fillUm);
        int64_t most = 0;
        int substeps = 0;
        for (int n = 0; n < q.steps; ++n) {
            substeps += c.step(25000);
            for (int k = 0; k < q.nz; ++k)
                for (int i = 1; i < q.nx; ++i) most = std::max<int64_t>(most, std::llabs((long long)c.velE9(i, 0, k, 0)));
        }
        EXPECT_EQ(c.massErrorUm(), 0);
        std::printf("[ rule ] over-full fall beside a wall, %dx1x%d: max |vx| %.2f m/s, %d substeps\n", q.nx, q.nz, most * 1e-9,
                    substeps);
        EXPECT_LT(most, 8000000000ll);
    }
}

// A full pipe under steady heads is not choked: what goes in comes out, and it flows.
TEST(Swe3Receiver, FullPipeSteadyFlow) {
    Cells c(C3(20, 1, 1));
    const int a = c.addExternal(), b = c.addExternal();
    c.addPort(0, 0, 0, PortDir::West, a);
    c.addPort(19, 0, 0, PortDir::East, b);
    for (int i = 0; i < 20; ++i) c.setFillUm(i, 0, 0, c.capUm());
    int64_t in = 0, out = 0;
    for (int n = 0; n < 40 * 60; ++n) {
        c.setExternal(a, 6000000, 0, 1000000000);
        c.setExternal(b, 4000000, 0, 1000000000);
        const int64_t a0 = c.externalTotalUm(a), b0 = c.externalTotalUm(b);
        c.step(25000);
        if (n >= 40 * 50) { in += c.externalTotalUm(a) - a0; out -= c.externalTotalUm(b) - b0; }
    }
    std::printf("[ rule ] full pipe, 2 m of head over 20 m: in %.3f, out %.3f m3/s, mid cell %.3f m at %.2f m/s\n", in * 1e-7,
                out * 1e-7, c.fillUm(10, 0, 0) * 1e-6, c.velE9(10, 0, 0, 0) * 1e-9);
    EXPECT_EQ(c.massErrorUm(), 0);
    EXPECT_GT(out, 10000000); // over 1 m3/s
    EXPECT_NEAR((double)in, (double)out, 0.01 * out);
}

// A 29 m lake breaks into a closed 9-cell tunnel behind a plug (#6504's dead-end jet). The free jet is sqrt(2 g 28.5) = 23.6 m/s;
// at rest the tunnel's head is the lake level. A stop at the dead end may push back to about that: 10 m over is allowed,
// early and late.
TEST(Swe3Receiver, DeadEndJetStaysNearLakeLevel) {
    const int R = 20, T = 10, nz = 34;
    const int runs[3][2] = { { 1, 0 }, { 2, 1 }, { 4, 2 } }; // substep divisor, damping shift
    for (const auto& run : runs) {
        swe::gDiv = run[0]; swe::gShift = run[1];
        Cells c(C3(R + T, 1, nz));
        for (int x = R; x < R + T; ++x)
            for (int k = 1; k < nz; ++k) c.setSolid(x, 0, k, true);
        c.setSolid(R, 0, 0, true); // the plug
        for (int x = 0; x < R; ++x)
            for (int k = 0; k < 29; ++k) c.setFillUm(x, 0, k, c.capUm());
        for (int n = 0; n < 200; ++n) c.step(25000);
        c.setSolid(R, 0, 0, false);
        // kinetic, gravity, slot; [3] = the over-full water's height booked at the cell's middle instead of its top
        struct En { double k, g, s, mid, maxOver, maxV; double sum() const { return k + g + s; } };
        auto energy = [&] {
            En e{ 0, 0, 0, 0, 0, 0 };
            for (int k = 0; k < nz; ++k)
                for (int x = 0; x < R + T; ++x) {
                    const double f = c.fillUm(x, 0, k) * 1e-6, in = std::min(f, 1.0), over = f - in;
                    e.g += kGd * (in * (k + in / 2) + over * (k + 1));
                    e.s += kGd * 50 * over * over / 2;
                    e.mid -= kGd * over * 0.5;
                    double v2 = 0;
                    for (int a = 0; a < 3; ++a) v2 += std::pow(c.velE9(x, 0, k, a) * 1e-9, 2);
                    e.k += f * v2 / 2;
                    e.maxOver = std::max(e.maxOver, over);
                    if (f > 0.01) e.maxV = std::max(e.maxV, std::sqrt(v2));
                }
            return e;
        };
        for (double& b : swe::gBook) b = 0;
        for (double& b : swe::gRes) b = 0;
        const En e0 = energy();
        En most = e0, last = e0;
        double midMost = e0.sum() + e0.mid, peak[4] = { 0, 0, 0, 0 }, maxOver = 0, maxV = 0;
        int mostTick = 0, substeps = 0;
        double at[4] = { 0, 0, 0, 0 }, tun[4] = { 0, 0, 0, 0 };
        for (int n = 0; n < 1600; ++n) { // 40 s
            substeps += c.step(25000);
            last = energy();
            if (last.sum() > most.sum()) { most = last; mostTick = n + 1; }
            midMost = std::max(midMost, last.sum() + last.mid);
            maxOver = std::max(maxOver, last.maxOver);
            maxV = std::max(maxV, last.maxV);
            if ((n + 1) % 400 == 0) at[n / 400] = last.sum();
            for (int x = R; x < R + T; ++x) peak[n / 400] = std::max(peak[n / 400], 1 + 50 * (c.fillUm(x, 0, 0) * 1e-6 - 1));
            for (int x = R; x < R + T; ++x)
                if (c.fillUm(x, 0, 0) > 100000) tun[n / 400] = std::max(tun[n / 400], std::fabs(c.velE9(x, 0, 0, 0) * 1e-9));
        }
        std::printf("[ dt ] div %d shift %d: start %.0f; most %.0f (%+.1f %%) at tick %d = kin %.0f grav %.0f slot %.0f; over at cell middle %+.1f %%\n",
                    run[0], run[1], e0.sum(), most.sum(), 100 * (most.sum() / e0.sum() - 1), mostTick, most.k, most.g, most.s,
                    100 * (midMost / (e0.sum() + e0.mid) - 1));
        std::printf("[ dt ] div %d shift %d: energy at 10/20/30/40 s %.0f %.0f %.0f %.0f; tunnel peak head %.1f %.1f %.1f %.1f m; max over %.2f m, max v %.1f m/s, %d substeps\n",
                    run[0], run[1], at[0], at[1], at[2], at[3], peak[0], peak[1], peak[2], peak[3], maxOver, maxV, substeps);
        std::printf("[ dt ] div %d shift %d: booked by 40 s: forces kx %+.0f kz %+.0f, transfers kinetic %+.0f, height %+.0f, slot %+.0f\n",
                    run[0], run[1], swe::gBook[0], swe::gBook[1], swe::gBook[2], swe::gBook[3], swe::gBook[4]);
        std::printf("[ dt ] div %d shift %d: face pairing by 40 s: donor vs mean flux %+.0f, face force in the transfer %+.0f\n", run[0], run[1],
                    swe::gRes[0], swe::gRes[1]);
        std::printf("[ dt ] div %d shift %d: faces supported|falling %+.0f, falling|falling %+.0f; forces' kinetic on falling cells x %+.0f z %+.0f, velocity-step square %+.0f\n",
                    run[0], run[1], swe::gRes[2], swe::gRes[3], swe::gRes[4], swe::gRes[6], swe::gRes[5]);
        std::printf("[ dt ] div %d shift %d: tunnel max |vx| per 10 s %.1f %.1f %.1f %.1f m/s\n", run[0], run[1], tun[0], tun[1], tun[2], tun[3]);
        EXPECT_EQ(c.massErrorUm(), 0);
    }
    swe::gDiv = 1; swe::gShift = 0;
}

// DIAG (#6504): a full cell with an underfilled one below (falling) between two pressurised cells
TEST(Swe3Receiver, DiagFullFallingCellBetween) {
    Cells c(C3(3, 1, 4));
    const int32_t cap = c.capUm();
    for (int x : { 0, 2 }) c.setFillUm(x, 0, 0, cap);
    c.setFillUm(1, 0, 0, 200000);
    c.setFillUm(0, 0, 1, cap + 60000);
    c.setFillUm(1, 0, 1, cap);
    c.setFillUm(2, 0, 1, cap + 20000);
    c.setFillUm(0, 0, 2, cap);
    c.setFillUm(0, 0, 3, cap);
    for (int n = 1; n <= 1200; ++n) {
        c.step(25000);
        if (n <= 6 || n == 10 || n == 20 || n == 40 || n % 400 == 0)
            std::printf("[ between ] tick %d: fill k0 %.3f %.3f %.3f, k1 %.3f %.3f %.3f, k2 %.3f %.3f %.3f; vx k1 %.2f %.2f %.2f\n", n,
                        c.fillUm(0, 0, 0) * 1e-6, c.fillUm(1, 0, 0) * 1e-6, c.fillUm(2, 0, 0) * 1e-6, c.fillUm(0, 0, 1) * 1e-6,
                        c.fillUm(1, 0, 1) * 1e-6, c.fillUm(2, 0, 1) * 1e-6, c.fillUm(0, 0, 2) * 1e-6, c.fillUm(1, 0, 2) * 1e-6,
                        c.fillUm(2, 0, 2) * 1e-6, c.velE9(0, 0, 1, 0) * 1e-9, c.velE9(1, 0, 1, 0) * 1e-9, c.velE9(2, 0, 1, 0) * 1e-9);
    }
    EXPECT_EQ(c.massErrorUm(), 0);
}

// DIAG (#6504): a shaft (x 6) filling from a lake through openings at every height
TEST(Swe3Receiver, DiagShaftFilling) {
    const int nz = 16;
    Cells c(C3(7, 1, nz));
    for (int k = 0; k < nz; ++k) c.setSolid(5, 0, k, k % 3 != 0);
    for (int x = 0; x < 5; ++x)
        for (int k = 0; k < 12; ++k) c.setFillUm(x, 0, k, c.capUm());
    for (int n = 1; n <= 4800; ++n) {
        c.step(25000);
        if (n == 40 || n == 100 || n == 200 || n == 400 || n % 800 == 0) {
            double lake = 0, shaft = 0, v = 0;
            for (int k = 0; k < nz; ++k) {
                lake += c.fillUm(0, 0, k) * 1e-6, shaft += c.fillUm(6, 0, k) * 1e-6;
                if (c.fillUm(6, 0, k) > 100000) v = std::max(v, std::fabs(c.velE9(6, 0, k, 2) * 1e-9));
            }
            std::printf("[ shaft ] t %.1f s: lake column %.2f m, shaft %.2f m, shaft max |vz| %.2f m/s\n", n * 0.025, lake, shaft, v);
        }
    }
    EXPECT_EQ(c.massErrorUm(), 0);
}

// Pressure through enclosed water: two shafts joined by a capped tunnel (a U-bend). One starts full; the levels
// meet at the level the volume (with the tunnel's slot overfill) allows. A frictionless U-bend oscillates for ever
// (period ~5.6 s here); the Manning wall friction (n = 0.03, the default) damps it to the equilibrium.
// (Before the fix the shafts settled at 4.16 / 4.50 m: a rising surface slab sprayed water into the empty cell above,
// which fell back and, through the face force, pulled the slab down with -g: a circulation that drag could not stop.)
// In the end state no water hangs above the surfaces: 1 um droplets used to stay at the 40 m/s cap for ever, their
// down and sideways transfers both truncated to 0 by the limiter (it now gives a limited cell's remainder too).
TEST(Swe3Pressure, UTubeLevelsEqual) {
    Config3 cfg = C3(12, 1, 12);
    Cells c(cfg);
    for (int i = 2; i < 10; ++i)
        for (int k = 1; k < 12; ++k) c.setSolid(i, 0, k, true);           // rock over the tunnel (layer 0)
    for (int i = 0; i < 12; ++i) c.setFillUm(i, 0, 0, c.capUm());         // tunnel and both shaft bottoms full
    for (int i = 0; i < 2; ++i)
        for (int k = 1; k < 8; ++k) c.setFillUm(i, 0, k, c.capUm());      // shaft A to 8 m
    // final level L: 4 shaft columns to L, 8 tunnel cells full with overfill (L - 1 m) / K
    const double K = c.config().slotK, vol = c.totalUm() * 1e-6;
    const double L = (vol - 8.0 + 8.0 / K) / (4.0 + 8.0 / K);
    auto level = [&](int i) {                          // a shaft column's water as a level from the floor (spray counted)
        int64_t s = 0;
        for (int k = 0; k < 12; ++k) s += std::min(c.fillUm(i, 0, k), c.capUm());
        return s * 1e-6;
    };
    double meanA = 0, meanB = 0;
    int samples = 0;
    for (int n = 0; n < 4800; ++n) {                   // 120 s; average the last 20 s
        c.step(25000);
        if (n % 400 == 0)
            std::printf("[ swe3 ] U-tube t %5.1f s: A %.3f m, B %.3f m, top A %.3f m\n", c.timeUs() * 1e-6, level(0),
                        level(11), SurfaceOf(c, 0, 0) * 1e-6);
        if (n >= 4000) { meanA += level(0); meanB += level(11); ++samples; }
    }
    meanA /= samples; meanB /= samples;
    double a = level(0), b = level(11);
    std::printf("[ swe3 ] U-tube: level A %.4f m, B %.4f m (means %.4f / %.4f), expected %.4f m\n", a, b, meanA, meanB, L);
    EXPECT_NEAR(meanA, L, 0.01);
    EXPECT_NEAR(meanB, L, 0.01);
    EXPECT_NEAR(a, b, 0.01);
    EXPECT_EQ(c.massErrorUm(), 0);
    int airborne = 0;                                  // unsupported (falling) water anywhere
    for (int i = 0; i < 12; ++i)
        for (int k = 0; k < 12; ++k) airborne += !c.solid(i, 0, k) && c.fillUm(i, 0, k) > 0 && !c.supported(i, 0, k);
    std::printf("[ swe3 ] U-tube end state: %d cells of falling water\n", airborne);
    EXPECT_EQ(airborne, 0) << "droplets hanging above the settled surfaces";
}

// The friction law: uniform flow decays as Manning says, dv/dt = -g n^2 v^2 / R^(4/3), v(t) = v0 / (1 + a v0 t). Two
// cases: a full 1 m pipe (rock on four sides: R = 0.25 m) and a 0.5 m deep slab in the middle of a wide flat box (only
// the floor: R = the depth, the 2D grid's law). Read mid-length before the end walls' pressure waves arrive.
TEST(Swe3Friction, ManningDecay) {
    const double n = 0.03, v0 = 2.0, t = 2.0;
    auto expect = [&](double R) { double a = kGd * n * n / std::pow(R, 4.0 / 3.0); return v0 / (1 + a * v0 * t); };
    {   // the pipe: a capped tunnel 300 cells long, one cell wide and tall
        Config3 cfg = C3(300, 3, 3);
        Cells c(cfg);
        for (int i = 0; i < 300; ++i)
            for (int j = 0; j < 3; ++j)
                for (int k = 0; k < 3; ++k) {
                    if (j != 1 || k != 1) { c.setSolid(i, j, k, true); continue; }
                    c.setFillUm(i, j, k, c.capUm());
                    c.setVelE9(i, j, k, 0, (int64_t)(v0 * 1e9));
                }
        for (int s = 0; s < 80; ++s) c.step(25000);
        double v = 0;
        for (int i = 100; i < 200; ++i) v += c.velE9(i, 1, 1, 0) * 1e-9 / 100;
        double want = expect(0.25);
        std::printf("[ swe3 ] Manning pipe (R 0.25 m): v %.4f m/s after %.1f s, analytic %.4f (err %.2f%%)\n", v, t, want,
                    100 * std::fabs(v - want) / want);
        EXPECT_NEAR(v, want, want * 0.02);
        EXPECT_EQ(c.massErrorUm(), 0);
    }
    {   // the slab: 0.5 m of water on a flat floor, 120 x 40 cells, walls far away
        Config3 cfg = C3(120, 40, 2);
        Cells c(cfg);
        for (int j = 0; j < 40; ++j)
            for (int i = 0; i < 120; ++i) {
                c.setFillUm(i, j, 0, c.capUm() / 2);
                c.setVelE9(i, j, 0, 0, (int64_t)(v0 * 1e9));
            }
        for (int s = 0; s < 80; ++s) c.step(25000);
        double v = 0;
        for (int i = 50; i < 70; ++i) v += c.velE9(i, 20, 0, 0) * 1e-9 / 20;
        double want = expect(0.5);
        std::printf("[ swe3 ] Manning slab (R = depth 0.5 m): v %.4f m/s after %.1f s, analytic %.4f (err %.2f%%)\n", v, t,
                    want, 100 * std::fabs(v - want) / want);
        EXPECT_NEAR(v, want, want * 0.02);
        EXPECT_EQ(c.massErrorUm(), 0);
    }
}

// Pass 4 (#4176 scene F): steady flow in a 3D-only channel of partly filled cells (a slab on a flat floor, no seam). A
// source at the west end, a sink at the east end, 0.125 m^3/s per metre of width (scene F's river). The slab must run
// smooth: no standing checkerboard in its levels (odd-even mode) and no slosh in time once steady. Reads the middle
// row over 200-400 s: the odd-even level wiggle |f[i-1] - 2 f[i] + f[i+1]| / 4 and the time-rms of levels and velocities.
TEST(Swe3Channel, SlabFlowSmooth) {
    const int nx = 40, ny = 8;
    Cells c(C3(nx, ny, 1));
    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) c.setFillUm(i, j, 0, 280000);
        c.setSourceMm3s(0, j, 0, 125000000);
        c.setSourceMm3s(nx - 1, j, 0, -125000000);
    }
    const int j = ny / 2, i0 = 4, i1 = nx - 4;
    std::vector<double> sum(nx, 0), sq(nx, 0), vsum(nx, 0), vsq(nx, 0);
    double wiggle = 0;
    int n = 0;
    for (int t = 0; t < 400 * 40; ++t) {
        c.step(25000);
        if (t < 200 * 40) continue;
        ++n;
        for (int i = i0; i < i1; ++i) {
            double h = c.fillUm(i, j, 0) * 1e-6, v = c.velE9(i, j, 0, 0) * 1e-9;
            sum[i] += h; sq[i] += h * h; vsum[i] += v; vsq[i] += v * v;
            wiggle += std::fabs(c.fillUm(i - 1, j, 0) - 2.0 * c.fillUm(i, j, 0) + c.fillUm(i + 1, j, 0)) * 1e-6 / 4;
        }
    }
    double rms = 0, vrms = 0, meanWig = 0;
    for (int i = i0; i < i1; ++i) {
        double m = sum[i] / n, vm = vsum[i] / n;
        rms += std::sqrt(std::max(0.0, sq[i] / n - m * m)) / (i1 - i0);
        vrms += std::sqrt(std::max(0.0, vsq[i] / n - vm * vm)) / (i1 - i0);
        double mw = i > i0 && i + 1 < i1 ? std::fabs(sum[i - 1] - 2 * sum[i] + sum[i + 1]) / n / 4 : 0;
        meanWig = std::max(meanWig, mw);
    }
    wiggle /= (double)n * (i1 - i0);
    std::printf("[ swe3 ] channel slab: depth %.4f m at x %d, %.4f at x %d, u %.3f m/s mid; level rms in time %.2f mm, "
                "velocity rms %.3f m/s, odd-even wiggle %.2f mm instantaneous, %.2f mm in the time mean\n",
                sum[i0] / n, i0, sum[i1 - 1] / n, i1 - 1, vsum[nx / 2] / n, rms * 1e3, vrms, wiggle * 1e3, meanWig * 1e3);
    // before pass 4 (no sideways mix on slabs): level rms 86 mm, velocity rms 0.46 m/s, wiggle 31 mm / 3.4 mm
    EXPECT_LT(rms, 0.002) << "a steady river does not slosh";
    EXPECT_LT(vrms, 0.01);
    EXPECT_LT(wiggle, 0.001) << "no odd-even mode in the slab's levels";
    if (std::getenv("SWE_SCENE_DEBUG"))
        for (int i = i0; i < i1; ++i)
            std::printf("  x %2d: h %.4f (rms %.2f mm) u %.3f\n", i, sum[i] / n,
                        1e3 * std::sqrt(std::max(0.0, sq[i] / n - sum[i] * sum[i] / n / n)), vsum[i] / n);
    EXPECT_EQ(c.massErrorUm(), 0);
}

// Pass d (#4176): the sideways slab mix damps only the odd-even mode. A 0.3 m slab, transverse velocity vy(x) as a
// checkerboard or as a sine of 8 cells; one 25 ms step (flat level: no pressure force; vy uniform along y: no net
// advection in the middle rows). The Laplacian of pass 4 took 3.7% per substep off the 8-cell sine (a 2.5 m^2/s
// viscosity that braked real flow: scene F's chamber 268 s instead of 197 s); the biharmonic takes ~0.5%.
TEST(Swe3Channel, SlabMixOnlyOddEven) {
    auto keep = [](bool checker) {
        const int nx = 32, ny = 12;
        Cells c(C3(nx, ny, 1));
        auto v0 = [&](int i) { return checker ? ((i & 1) ? 50000000.0 : -50000000.0) : 50000000.0 * std::sin(i * M_PI / 4); };
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) { c.setFillUm(i, j, 0, 300000); c.setVelE9(i, j, 0, 1, (int64_t)v0(i)); }
        c.step(25000);
        double num = 0, den = 0;
        for (int j = 4; j < 8; ++j)
            for (int i = 8; i < 24; ++i) { num += c.velE9(i, j, 0, 1) * v0(i); den += v0(i) * v0(i); }
        EXPECT_EQ(c.massErrorUm(), 0);
        return num / den;
    };
    const double kc = keep(true), ks = keep(false);
    std::printf("[ swe3 ] slab mix: one step keeps %.4f of an odd-even vy, %.4f of an 8-cell sine\n", kc, ks);
    EXPECT_LT(kc, 0.9) << "the odd-even mode is damped";
    EXPECT_GT(ks, 0.985) << "smooth shear (the real flow) is not";
}

// Gate: the same state hash on 1, 3 and 8 threads (falls, caves, a dam break, sources).
uint64_t Scene3(JobSystem* js, bool sleep = true) {
    Config3 cfg = C3(20, 24, 12, 500);
    cfg.sleep = sleep;
    Cells c(cfg);
    c.setJobs(js);
    CaveTerrain(c, 9, 0, 2, 10, 6);
    for (int k = 4; k < 11; ++k)
        for (int j = 3; j < 20; ++j)
            for (int i = 2; i < 8; ++i)
                if (!c.solid(i, j, k)) c.setFillUm(i, j, k, c.capUm());
    c.setSourceMm3s(16, 5, 11, 300000000);
    c.setSourceMm3s(12, 20, 1, -100000000);
    for (int n = 0; n < 120; ++n) c.step(25000);
    EXPECT_EQ(c.massErrorUm(), 0);
    return c.stateHash();
}

TEST(Swe3Threads, HashIndependentOfThreads) {
    uint64_t ref = Scene3(nullptr);
    JobSystem js8(8);
    EXPECT_EQ(Scene3(&js8), ref) << "8 threads";
    JobSystem js3(3);
    EXPECT_EQ(Scene3(&js3), ref) << "3 threads";
    std::printf("[ swe3 ] thread scene hash %016llx\n", (unsigned long long)ref);
}

// Gate: sleep is exact. A long cave lake at rest, disturbed late at one end by a spring and a dropped block: the same
// hash with sleep on and off at every check, while sleep really skips the quiet rows (and all of them before the
// disturbance). Also the busy thread scene, on and off.
TEST(Swe3Sleep, ExactAndSkipsQuietRows) {
    EXPECT_EQ(Scene3(nullptr, true), Scene3(nullptr, false)) << "busy scene";
    Config3 on = C3(12, 48, 10), off = on;
    off.sleep = false;
    Cells a(on), b(off);
    for (Cells* c : { &a, &b }) {
        CaveTerrain(*c, 21, 1, 3, 9, 6);
        c->fillToLevelUm(6000000);
    }
    int minProc = 1 << 30, procBefore = -1;
    for (int n = 0; n < 400; ++n) {                  // 10 s of 25 ms ticks
        if (n == 80) {                               // after 2 s at rest: a spring and a dropped block at the far end
            for (Cells* c : { &a, &b }) {
                c->setSourceMm3s(5, 45, 9, 200000000);
                for (int i = 2; i < 6; ++i)
                    if (!c->solid(i, 42, 8)) c->setFillUm(i, 42, 8, c->capUm());
            }
            procBefore = a.processedRows();
        }
        a.step(25000);
        b.step(25000);
        if (n > 80) minProc = std::min(minProc, a.processedRows());
        if (n % 40 == 0) ASSERT_EQ(a.stateHash(), b.stateHash()) << "tick " << n;
    }
    EXPECT_EQ(a.stateHash(), b.stateHash());
    EXPECT_EQ(a.massErrorUm(), 0);
    std::printf("[ swe3 ] sleep: rows computed at rest %d of 48; after the disturbance at least %d, at the end %d (awake "
                "%d)\n", procBefore, minProc, a.processedRows(), a.awakeRows());
    EXPECT_EQ(procBefore, 0);
    EXPECT_LT(minProc, 48);
}

// (#5813) Skipping the layers without water changes nothing: a cave world with a source, a drop from the top layer, water taken
// and rock changed on the way gives the same hash every 10 substeps with every layer computed, and a stream in a tall box
// computes a small part of it.
TEST(Swe3Sleep, DryLayersSkippedExactly) {
    auto make = [](bool skip) {
        Config3 k = C3(24, 20, 40);
        k.skipDryLayers = skip;
        auto c = std::make_unique<Cells>(k);
        CaveTerrain(*c, 77u, 3, 9, 14, 6);
        for (int j = 0; j < 20; ++j)
            for (int i = 0; i < 24; ++i) {
                if (i < 8 && !c->solid(i, j, 14)) c->setFillUm(i, j, 14, 700000);
            }
        c->setSourceMm3s(12, 10, 39, 300000000);
        return c;
    };
    auto a = make(true), b = make(false);
    int64_t least = INT64_MAX;
    for (int s = 0; s < 1600; ++s) {
        for (Cells* c : { a.get(), b.get() }) {
            if (s == 300) for (int i = 4; i < 8; ++i) c->setFillUm(i, 5, 38, 900000);
            if (s == 500) c->setSourceMm3s(12, 10, 39, 0);
            if (s == 700) for (int k = 10; k < 14; ++k) c->setSolid(9, 9, k, false);
            if (s == 800) c->setSolid(15, 12, 15, true);
            if (s == 900) for (int k = 0; k < 40; ++k) c->editFillUm(3, 3, k, -1000000);
            c->substep(s % 3 == 0 ? 6000 : 12500);
        }
        if (s % 10 == 0) { ASSERT_EQ(a->stateHash(), b->stateHash()) << "substep " << s; }
        ASSERT_EQ(a->maxWaveSpeedUmS(), b->maxWaveSpeedUmS()) << "substep " << s;
        ASSERT_EQ(a->awakeRows(), b->awakeRows()) << "substep " << s;
        least = std::min(least, a->activeCells());
    }
    EXPECT_EQ(a->massErrorUm(), 0);
    EXPECT_EQ(a->stateHash(), a->stateHashFull());
    std::printf("[ swe3 ] dry layers: %lld of %d cells computed at the least\n", (long long)least, 24 * 20 * 40);
    EXPECT_LT(least, 24 * 20 * 40 * 6 / 10);
}

// (#4908) Cells keeps a hash per row and recomputes only the rows something changed. The cave lake of the sleep gate:
// every row on the first call, none at rest, the edited rows after an edit, and while the disturbance spreads no more
// than the rows the substeps since the last call computed. Every value is the full recompute's, the run is checked every
// tick and every 40 ticks (lockstep), on 1, 4 and 8 threads (48 rows: 8 or more dirty ones are hashed on the pool), and
// the final hash is the same for all of them.
TEST(Swe3Sleep, StateHashRowCacheMatchesFullWalk) {
    auto run = [](JobSystem* js, int every, bool counts) {
        Cells c(C3(12, 48, 10));
        c.setJobs(js);
        CaveTerrain(c, 21, 1, 3, 9, 6);
        c.fillToLevelUm(6000000);
        int bad = 0, part = 0, idle = 0;
        auto call = [&](int n) {
            const int64_t r0 = c.hashRows();
            const uint64_t v = c.stateHash();
            if (v != c.stateHashFull() && bad++ < 5) ADD_FAILURE() << "row cache differs at tick " << n;
            const int64_t rows = c.hashRows() - r0;
            if (rows > 0 && rows < 48) ++part;
            return rows;
        };
        if (counts) EXPECT_EQ(call(-1), 48) << "the first call hashes every row";
        for (int n = 0; n < 400; ++n) {
            if (n == 80) {
                c.setSourceMm3s(5, 45, 9, 200000000);
                for (int i = 2; i < 6; ++i)
                    if (!c.solid(i, 42, 8)) c.setFillUm(i, 42, 8, c.capUm());
                if (counts) {
                    const int64_t rows = call(n);
                    EXPECT_GE(rows, 1) << "the source's row and the block's";
                    EXPECT_LE(rows, 2) << "the source's row and the block's";
                }
            }
            const int64_t s0 = c.substeps();
            c.step(25000);
            const int64_t sub = c.substeps() - s0;
            if (n % every) continue;
            const int64_t rows = call(n);
            if (!counts) continue;
            if (n == 79) EXPECT_EQ(rows, 0) << "at rest before the disturbance";
            if (n < 80 && rows == 0) ++idle;
            // one substep since the last call: the rows it computed (and a source's row)
            if (sub == 1) EXPECT_LE(rows, c.processedRows() + 1) << "tick " << n;
        }
        EXPECT_EQ(bad, 0);
        EXPECT_EQ(c.massErrorUm(), 0);
        if (counts) {
            EXPECT_GT(part, 0) << "some calls hashed only some rows";
            EXPECT_GT(idle, 0) << "calls at rest hashed nothing";
        }
        return c.stateHash();
    };
    JobSystem js4(4), js8(8);
    const uint64_t a = run(nullptr, 1, true);
    EXPECT_EQ(run(nullptr, 40, false), a) << "every 40 ticks";
    EXPECT_EQ(run(&js4, 40, false), a) << "4 threads";
    EXPECT_EQ(run(&js8, 1, true), a) << "8 threads, every tick";
}

// ---- The seam ----

Config Cfg2(int nx, int ny, int cellMm, int manningE4 = 300) {
    Config c;
    c.nx = nx; c.ny = ny; c.cellMm = cellMm; c.manningE4 = manningE4;
    return c;
}

struct SeamScene {
    Grid g;
    Cells c;
    Coupled s;
    SeamScene(int ox, int oy, const Config& c2, const Config3& c3) : g(c2), c(c3), s(g, c, ox, oy) {}
};

// The block replaces its 2D columns: lift their bed above everything so they hold no 2D water.
void BlockOut(Grid& g, int ox, int oy, int nx, int ny) {
    for (int j = oy; j < oy + ny; ++j)
        for (int i = ox; i < ox + nx; ++i) g.setBedUm(i, j, kBlockedBedUm);
}

// Films (swe.h, kFilmDryUm) round a 3D box: none of the water of one inside the box (Cells has no drying rule) and one in
// the 2D column beside it dries while the box stands (it spreads through the ports); one two columns further does.
TEST(SweSeam, FilmInAndBesideABoxStays) {
    Config3 c3;
    c3.nx = 8; c3.ny = 8; c3.nz = 3;
    SeamScene sc(12, 12, Cfg2(32, 32, 1000), c3);
    BlockOut(sc.g, 12, 12, 8, 8);
    sc.s.autoPorts(true, false);
    sc.c.setFillUm(4, 4, 0, 600);
    sc.g.setDepthUm(11, 15, 600);
    sc.g.setDepthUm(9, 15, 600);
    for (int k = 0; k < 3200; ++k) sc.s.step(25000);          // 80 s
    EXPECT_GT(sc.c.totalUm(), 0) << "films are in the box";
    EXPECT_EQ(sc.s.totalUm(), 1200) << "the box's film and the one beside it, spread over the box and its rim";
    EXPECT_EQ(sc.g.depthUm(9, 15), 0);
    EXPECT_EQ(sc.g.ledger().evaporated, 600);
    EXPECT_EQ(sc.s.massErrorUm(), 0);
    EXPECT_EQ(sc.s.seamErrorUm(), 0);
}

// Gate (#4176 S0 vz): a deep open lake holds its level. A flat 5.2 m lake of 40 x 30 one-metre columns (five full
// layers under a 0.2 m surface slab), a 5 cm bump on its four west columns, 120 s of 25 ms ticks: the mean level stays
// within 1 mm of the start at every 10 s, every column ends within 1 mm of it, and no wet cell moves vertically at
// 1 cm/s or more at the end. Before the fix in passFaces (a supported slab drained down through its floor at its water
// fraction) the lake pumped itself up: mean level down 7 mm at 60 s (water stored as overfill), columns 4.948 to
// 5.289 m and |vz| 0.28 m/s in full cells (5.6 m/s in films) at 120 s. Also the hash on 1, 4 and 8 threads (20 s).
struct DeepLakeResult { double worstMean, worstCol, vz; int64_t mass; uint64_t hash; };
DeepLakeResult DeepLake(JobSystem* js, int seconds) {
    Cells c(C3(40, 30, 8));
    c.setJobs(js);
    c.fillToLevelUm(5200000);
    for (int j = 0; j < 30; ++j)
        for (int i = 0; i < 4; ++i) c.setFillUm(i, j, 5, c.fillUm(i, j, 5) + 50000);
    const int64_t cap = c.capUm();
    const double mean0 = 5.205;
    DeepLakeResult r{ 0, 0, 0, 0, 0 };
    for (int s = 1; s <= seconds * 40; ++s) {
        c.step(25000);
        r.mass = std::max<int64_t>(r.mass, std::llabs(c.massErrorUm()));
        if (s % 400 != 0 && s != seconds * 40) continue;
        double lvl = 0;
        r.worstCol = 0;
        r.vz = 0;
        for (int j = 0; j < 30; ++j)
            for (int i = 0; i < 40; ++i) {
                int64_t col = 0;
                for (int k = 0; k < 8; ++k) {
                    col += std::min<int64_t>(c.fillUm(i, j, k), cap);
                    if (c.fillUm(i, j, k) > 0) r.vz = std::max(r.vz, std::fabs(c.velE9(i, j, k, 2) * 1e-9));
                }
                lvl += col * 1e-6 / 1200;
                r.worstCol = std::max(r.worstCol, std::fabs(col * 1e-6 - mean0));
            }
        r.worstMean = std::max(r.worstMean, std::fabs(lvl - mean0));
    }
    r.hash = c.stateHash();
    return r;
}

TEST(Swe3Deep, LakeHoldsLevel) {
    DeepLakeResult r = DeepLake(nullptr, 120);
    std::printf("[ swe3 ] deep lake 5.2 m, 120 s: mean level off by at most %.3f mm, worst column at the end %.3f mm, "
                "max |vz| %.5f m/s\n", r.worstMean * 1e3, r.worstCol * 1e3, r.vz);
    EXPECT_LT(r.worstMean, 0.001) << "the mean level holds within 1 mm";
    EXPECT_LT(r.worstCol, 0.001) << "every column settles within 1 mm of the level";
    EXPECT_LT(r.vz, 0.01) << "at rest: |vz| under 1 cm/s";
    EXPECT_EQ(r.mass, 0);
    JobSystem js4(4), js8(8);
    const uint64_t h1 = DeepLake(nullptr, 20).hash;
    EXPECT_EQ(DeepLake(&js4, 20).hash, h1) << "4 threads";
    EXPECT_EQ(DeepLake(&js8, 20).hash, h1) << "8 threads";
}

// Gate (#4176 S0 deep water): the suction (underfilled) head is never stiffer than the overfill. Under D of water a
// cell underfilled by d has a head d * slope under the full column's, slope 1 + D / limit with the suction limit
// max(tension, D / (K - 1)): at most K at any depth. With a fixed 5 cm limit it was 95 at D = 4.7 m.
TEST(Swe3Deep, SuctionNoStifferThanOverfill) {
    for (int64_t D : { 500000ll, 2000000ll, 4700000ll, 9000000ll }) {
        Cells c(C3(1, 1, 12));
        const int64_t cap = c.capUm(), lvl = cap + D;
        c.fillToLevelUm(lvl);
        c.substep(1);
        const int64_t full = c.headUm(0, 0, 0), d = 2000;          // 2 mm under full, within any limit
        Cells u(C3(1, 1, 12));
        u.fillToLevelUm(lvl);
        u.setFillUm(0, 0, 0, (int32_t)(cap - d));
        u.substep(1);
        const double slope = (double)(full - u.headUm(0, 0, 0)) / d;
        std::printf("[ swe3 ] suction slope under %.1f m of water: %.1f (K %d)\n", D * 1e-6, slope, Config3{}.slotK);
        EXPECT_LE(slope, Config3{}.slotK + 0.01) << D;
        EXPECT_GE(slope, 1.0) << D;
    }
}

// Gate (#4176 S0 deep water): a 10 m lake holds at the default substep (step(25000): the CFL's 12.5 ms). 20 x 12
// columns, 12 layers, level 10.2 m, a 5 cm bump on two rows of columns, 120 s: the mean level (fill up to cap) within
// 1 mm at every second, every column within 1 mm at the end, |vz| under 1 cm/s, mass exact. Before the momentum-
// consistent face over an underfilled cell (verticalAcc) and the depth-scaled suction limit, 6.2 m blew up at 12.5 ms,
// 7.2 m even at 8 ms, and this lake reached the 40 m/s speed cap within 1 s (mean level 1.15 m off).
TEST(Swe3Deep, TenMetreLakeHoldsLevel) {
    Cells c(C3(20, 12, 12));
    const int64_t lvl = 10200000, cap = c.capUm();
    c.fillToLevelUm(lvl);
    for (int j = 0; j < 12; ++j)
        for (int i = 0; i < 2; ++i) c.setFillUm(i, j, 10, c.fillUm(i, j, 10) + 50000);
    const double mean0 = (lvl + 50000 / 10) * 1e-6;
    double worstMean = 0, worstCol = 0, vz = 0, v = 0, vEarly = 0, vLate = 0;
    int64_t minLim = INT64_MAX, mass = 0;
    for (int s = 1; s <= 120 * 40; ++s) {
        minLim = std::min<int64_t>(minLim, c.cflLimitUs());
        c.step(25000);
        mass = std::max<int64_t>(mass, std::llabs(c.massErrorUm()));
        if (s % 40) continue;
        double mean = 0;
        worstCol = 0; vz = 0; v = 0;
        for (int j = 0; j < 12; ++j)
            for (int i = 0; i < 20; ++i) {
                int64_t col = 0;
                for (int k = 0; k < 12; ++k) {
                    col += std::min<int64_t>(c.fillUm(i, j, k), cap);
                    if (c.fillUm(i, j, k) > 0) vz = std::max(vz, std::fabs(c.velE9(i, j, k, 2) * 1e-9));
                    if (c.fillUm(i, j, k) >= 10000) v = std::max(v, Speed3(c, i, j, k)); // not films
                }
                mean += col * 1e-6 / 240;
                worstCol = std::max(worstCol, std::fabs(col * 1e-6 - mean0));
            }
        worstMean = std::max(worstMean, std::fabs(mean - mean0));
        (s <= 60 * 40 ? vEarly : vLate) = std::max(s <= 60 * 40 ? vEarly : vLate, v);
    }
    std::printf("[ swe3 ] 10.2 m lake, 120 s at step(25000) (CFL limit at least %lld us): mean level off by at most %.3f mm, "
                "worst column at the end %.3f mm, |vz| at the end %.5f m/s; max |v| (cells of 1 cm or more, every second) %.5f m/s "
                "over the first 60 s, %.5f m/s over the last 60 s, %.5f m/s at the end\n", (long long)minLim, worstMean * 1e3,
                worstCol * 1e3, vz, vEarly, vLate, v);
    EXPECT_GE(minLim, 12500) << "the default substep: 25 ms in two";
    EXPECT_LT(worstMean, 0.001);
    EXPECT_LT(worstCol, 0.001);
    EXPECT_LT(vz, 0.01);
    EXPECT_LT(vEarly, 0.5) << "no blow-up (before the suction fix: the 40 m/s speed cap within 1 s)";
    EXPECT_LE(vLate, vEarly) << "no growing oscillation";
    EXPECT_LT(v, 0.01);
    EXPECT_EQ(mass, 0);
}

// Gate (#4176 S0 deep water): a lake stepped at the CFL's own limit (each substep as long as cflLimitUs() allows) settles
// at any depth. 20 x 12 columns, a bump on two rows of columns, 60 s; |v| at the end under 1 cm/s, mass exact. The
// explicit scheme holds a deep lake up to about 0.447 (a Courant number on the pressure wave c = sqrt(g (K dx + D)),
// sandbox -O1 bisection at 5-8 m: stable at 19.06 ms, not at 19.22 ms at 6.2 m), so with the CFL number 0.45 on |v| + c
// alone the limit sat on the edge: 5-8 m lakes kept or grew their seiche (|v| at 60 s 0.088 m/s at 6.2 m from a 5 cm
// bump, 0.043-0.047 m/s at 8.2 and 10.2 m from 50 cm). The pressure wave's own CFL number (cflPressurePermille 400)
// keeps it under the edge (0.0004-0.0027 m/s). Step(25000) still takes two substeps at any of these depths (the limit
// stays over 12.5 ms up to D + K dx of about 104 m), so the default substep and every existing hash are unchanged.
// Also the hash on 1, 4 and 8 threads (20 s).
struct AtLimitResult { double v; int64_t mass, minLim; uint64_t hash; };
AtLimitResult LakeAtCflLimit(int64_t lvl, int64_t bump, int seconds, JobSystem* js = nullptr) {
    const int nz = (int)(lvl / 1000000) + 2;
    Cells c(C3(20, 12, nz));
    c.setJobs(js);
    c.fillToLevelUm(lvl);
    const int64_t cap = c.capUm();
    for (int j = 0; j < 12; ++j)
        for (int i = 0; i < 2; ++i) {
            int64_t left = bump;
            for (int k = 0; k < nz && left > 0; ++k) {
                if (c.fillUm(i, j, k) >= cap) continue;
                const int64_t add = std::min<int64_t>(left, cap - c.fillUm(i, j, k));
                c.setFillUm(i, j, k, (int32_t)(c.fillUm(i, j, k) + add));
                left -= add;
            }
        }
    AtLimitResult r{ 0, 0, INT64_MAX, 0 };
    for (int64_t t = 0; t < seconds * 1000000ll;) {
        const int64_t d = c.cflLimitUs();
        r.minLim = std::min(r.minLim, d);
        c.substep(d);
        t += d;
        r.mass = std::max<int64_t>(r.mass, std::llabs(c.massErrorUm()));
    }
    for (int k = 0; k < nz; ++k)
        for (int j = 0; j < 12; ++j)
            for (int i = 0; i < 20; ++i)
                if (c.fillUm(i, j, k) >= 10000) r.v = std::max(r.v, Speed3(c, i, j, k));
    r.hash = c.stateHash();
    return r;
}

TEST(Swe3Deep, LakeAtCflLimitSettles) {
    struct Case { int64_t lvl, bump; };
    for (Case cs : { Case{ 5200000, 50000 }, Case{ 6200000, 50000 }, Case{ 6200000, 500000 }, Case{ 8200000, 500000 },
                     Case{ 10200000, 500000 } }) {
        const AtLimitResult r = LakeAtCflLimit(cs.lvl, cs.bump, 60);
        std::printf("[ swe3 ] lake %.1f m, %.2f m bump, 60 s at the CFL limit (substeps from %lld us): |v| at the end %.4f m/s\n",
                    cs.lvl * 1e-6, cs.bump * 1e-6, (long long)r.minLim, r.v);
        EXPECT_LT(r.v, 0.01) << cs.lvl << " " << cs.bump;
        EXPECT_GE(r.minLim, 12500) << "step(25000) stays at two substeps";
        EXPECT_EQ(r.mass, 0);
    }
    JobSystem js4(4), js8(8);
    const uint64_t h1 = LakeAtCflLimit(10200000, 500000, 20).hash;
    EXPECT_EQ(LakeAtCflLimit(10200000, 500000, 20, &js4).hash, h1) << "4 threads";
    EXPECT_EQ(LakeAtCflLimit(10200000, 500000, 20, &js8).hash, h1) << "8 threads";
}

// ---- Cells with a solid bottom share (#5334) ----

// The bed the cells can hold: at most 12.5 cm off at 1 m cells, a quarter of a cell or nothing open, never swapping two
// heights, so no column of a slope loses its way down (no new pits).
TEST(Swe3Share, SnapKeepsTheOrder) {
    const int64_t cap = 1000000;
    int64_t worst = 0, prev = INT64_MIN, moved = 0, n = 0;
    for (int64_t z = -2500000; z <= 2500000; z += 97, ++n) {
        const int64_t s = SnapBedUm(z, cap), r = ((s % cap) + cap) % cap;
        ASSERT_GE(s, prev) << z;
        ASSERT_LE(r, cap - cap / 4) << z;
        worst = std::max<int64_t>(worst, std::llabs(s - z));
        moved += s != z;
        prev = s;
    }
    EXPECT_LE(worst, 125000);
    EXPECT_EQ(SnapBedUm(3000000, cap), 3000000);
    std::printf("[ swe3 ] bed snap: at most %.1f cm, %.1f%% of heights moved\n", worst * 1e-4, 100.0 * moved / n);
    Lcg3 r(7);
    int pits = 0;
    for (int inv : { 100, 40, 10, 5 }) {
        std::vector<int64_t> z(64 * 64), s(64 * 64);
        for (int j = 0; j < 64; ++j)
            for (int i = 0; i < 64; ++i) {
                z[j * 64 + i] = (int64_t)(64 - i) * 1000000 / inv + r.range(0, 300000);
                s[j * 64 + i] = SnapBedUm(z[j * 64 + i], cap);
            }
        auto pit = [](const std::vector<int64_t>& b, int q) { return b[q] < b[q - 1] && b[q] < b[q + 1] && b[q] < b[q - 64] && b[q] < b[q + 64]; };
        for (int j = 1; j < 63; ++j)
            for (int i = 1; i < 63; ++i) pits += pit(s, j * 64 + i) && !pit(z, j * 64 + i);
    }
    EXPECT_EQ(pits, 0);
}

// A random bed in um (snapped) under a box: whole cells of rock, then the share.
void ShareBed(Cells& c, int i, int j, int64_t bedUm) {
    const int64_t cap = c.capUm(), z = SnapBedUm(bedUm, cap);
    const int k = (int)(z / cap);
    for (int q = 0; q < k; ++q) c.setSolid(i, j, q, true);
    EXPECT_TRUE(c.setShareUm(i, j, k, (int32_t)(z % cap)));
}
void ShareCaves(Cells& c, uint64_t seed, int bedLo, int bedHi, int rockTop, int rockOneIn) {
    Lcg3 r(seed);
    for (int j = 0; j < c.ny(); ++j)
        for (int i = 0; i < c.nx(); ++i) {
            const int z = r.range(bedLo, bedHi);
            ShareBed(c, i, j, z);
            for (int k = z / c.capUm() + 2; k < rockTop; ++k)
                if (r.range(1, rockOneIn) == 1) c.setSolid(i, j, k, true);
        }
}

// Which cells may have a share, what an edit does to it, and the hash: a box whose shares are all 0 again hashes as one
// that never had any; two beds under the same (no) water differ.
TEST(Swe3Share, SetUpAndTerrainInTheHash) {
    Cells a(C3(4, 4, 4)), b(C3(4, 4, 4));
    const uint64_t none = a.stateHash();
    EXPECT_FALSE(a.setShareUm(1, 1, 1, 300000)) << "nothing under it";
    EXPECT_FALSE(a.setShareUm(1, 1, 0, 750001)) << "less than a quarter open";
    a.setSolid(2, 2, 0, true);
    EXPECT_FALSE(a.setShareUm(2, 2, 0, 300000)) << "rock";
    EXPECT_TRUE(a.setShareUm(2, 2, 1, 300000));
    EXPECT_EQ(a.openUm(2, 2, 1), 700000);
    EXPECT_EQ(a.cellFloorUm(2, 2, 1), 1300000);
    a.setFillUm(2, 2, 1, 200000);
    a.setSolid(2, 2, 0, false);
    EXPECT_EQ(a.shareUm(2, 2, 1), 0) << "its rock is gone";
    EXPECT_EQ(a.massErrorUm(), 0);
    a.setFillUm(2, 2, 1, 0);
    EXPECT_EQ(a.stateHash(), none);
    EXPECT_TRUE(a.setShareUm(1, 1, 0, 300000));
    EXPECT_TRUE(b.setShareUm(1, 1, 0, 300001));
    EXPECT_NE(a.stateHash(), none);
    EXPECT_NE(a.stateHash(), b.stateHash()) << "beds 1 um apart";
    EXPECT_EQ(a.stateHash(), a.stateHashFull());
    EXPECT_TRUE(b.setShareUm(1, 1, 0, 300000));
    EXPECT_EQ(a.stateHash(), b.stateHash());
}

// Gate: a lake at rest over random shares, with overhangs and capped cells, stays bit-identical and falls asleep, at any
// thread count. Levels inside a layer, at a layer's edge and inside the shares themselves.
TEST(Swe3Share, LakeAtRestBitExact) {
    JobSystem js4(4), js8(8);
    for (int64_t level : { 9500000ll, 10000000ll, 2450000ll }) {
        uint64_t ref = 0;
        for (JobSystem* js : { (JobSystem*)nullptr, &js4, &js8 }) {
            Cells c(C3(24, 20, 16));
            c.setJobs(js);
            ShareCaves(c, 11, 500000, 4400000, 15, 5);
            c.fillToLevelUm(level);
            int thin = 0, capped = 0;
            for (int j = 0; j < 20; ++j)
                for (int i = 0; i < 24; ++i)
                    for (int k = 0; k < 16; ++k) {
                        thin += c.shareUm(i, j, k) > 0 && c.fillUm(i, j, k) > 0;
                        capped += c.fillUm(i, j, k) > c.openUm(i, j, k);
                    }
            const uint64_t h0 = c.stateHash();
            for (int n = 0; n < 2000; ++n) c.substep(10000);
            EXPECT_EQ(c.stateHash(), h0) << "level " << level;
            EXPECT_TRUE(NoTransfers(c));
            EXPECT_EQ(c.awakeRows(), 0);
            EXPECT_EQ(c.processedRows(), 0);
            EXPECT_EQ(c.massErrorUm(), 0);
            EXPECT_GT(thin, 50);
            if (level > 9000000) EXPECT_GT(capped, 20);
            if (!js) ref = h0;
            EXPECT_EQ(h0, ref);
        }
    }
}

// Gate (#5334's stop rule): deep lakes over thin bottom cells hold their level. 20 x 12 columns, three beds: 0.25 m open in
// every bottom cell, random shares, and a 1:5 slope (beds in five layers). A 5 cm bump on two rows of columns, 120 s of
// step(25000): the limits of Swe3Deep.TenMetreLakeHoldsLevel, unchanged. Suction in a 0.25 m cell is at its limit
// (cc / 2) from 6.1 m of water on.
enum class Bed3 { Thin, Random, Slope };
const char* const kBed3[3] = { "all 0.25 m open", "random shares", "slope 1:5" };
void LakeBed(Cells& c, Bed3 bed) {
    Lcg3 r(5);
    for (int j = 0; j < c.ny(); ++j)
        for (int i = 0; i < c.nx(); ++i)
            ShareBed(c, i, j, bed == Bed3::Thin ? 750000 : bed == Bed3::Random ? r.range(0, 1999999) : (int64_t)i * 200000 + r.range(0, 60000));
}
int64_t ColumnUm(const Cells& c, int i, int j) {   // the bed plus its water (up to each cell's capacity): the surface
    int64_t z = -1;
    for (int k = 0; k < c.nz(); ++k) {
        if (c.solid(i, j, k)) continue;
        if (z < 0) z = c.cellFloorUm(i, j, k);
        z += std::min(c.fillUm(i, j, k), c.openUm(i, j, k));
    }
    return z;
}
void Bump(Cells& c, int64_t bump) {
    for (int j = 0; j < c.ny(); ++j)
        for (int i = c.nx() - 2; i < c.nx(); ++i) {
            int64_t left = bump;
            for (int k = 0; k < c.nz() && left > 0; ++k) {
                if (c.solid(i, j, k) || c.fillUm(i, j, k) >= c.openUm(i, j, k)) continue;
                const int64_t add = std::min<int64_t>(left, c.openUm(i, j, k) - c.fillUm(i, j, k));
                c.setFillUm(i, j, k, (int32_t)(c.fillUm(i, j, k) + add));
                left -= add;
            }
        }
}

TEST(Swe3Share, DeepLakesOverThinCellsHoldLevel) {
    for (int64_t lvl : { 5200000ll, 6200000ll, 10200000ll })
        for (Bed3 bed : { Bed3::Thin, Bed3::Random, Bed3::Slope }) {
            Cells c(C3(20, 12, (int)(lvl / 1000000) + 2));
            LakeBed(c, bed);
            c.fillToLevelUm(lvl);
            Bump(c, 50000);
            const double mean0 = (lvl + 5000) * 1e-6;
            double worstMean = 0, worstCol = 0, vz = 0, v = 0, vEarly = 0, vLate = 0;
            int64_t minLim = INT64_MAX, mass = 0;
            for (int s = 1; s <= 120 * 40; ++s) {
                minLim = std::min<int64_t>(minLim, c.cflLimitUs());
                c.step(25000);
                mass = std::max<int64_t>(mass, std::llabs(c.massErrorUm()));
                if (s % 40) continue;
                double mean = 0;
                worstCol = vz = v = 0;
                for (int j = 0; j < 12; ++j)
                    for (int i = 0; i < 20; ++i) {
                        const double z = ColumnUm(c, i, j) * 1e-6;
                        mean += z / 240;
                        worstCol = std::max(worstCol, std::fabs(z - mean0));
                        for (int k = 0; k < c.nz(); ++k) {
                            if (c.fillUm(i, j, k) > 0) vz = std::max(vz, std::fabs(c.velE9(i, j, k, 2) * 1e-9));
                            if (c.fillUm(i, j, k) >= 10000) v = std::max(v, Speed3(c, i, j, k));
                        }
                    }
                worstMean = std::max(worstMean, std::fabs(mean - mean0));
                (s <= 60 * 40 ? vEarly : vLate) = std::max(s <= 60 * 40 ? vEarly : vLate, v);
            }
            std::printf("[ swe3 ] share lake %4.1f m, %-15s: mean off by at most %.3f mm, worst column at the end %.3f mm, |vz| %.5f, "
                        "|v| %.5f m/s at the end; max |v| %.4f first 60 s, %.4f last 60 s; CFL limit at least %lld us\n", lvl * 1e-6,
                        kBed3[(int)bed], worstMean * 1e3, worstCol * 1e3, vz, v, vEarly, vLate, (long long)minLim);
            EXPECT_GE(minLim, 12500) << "the default substep: 25 ms in two";
            EXPECT_LT(worstMean, 0.001);
            EXPECT_LT(worstCol, 0.001);
            EXPECT_LT(vz, 0.01);
            EXPECT_LT(vEarly, 0.5);
            EXPECT_LE(vLate, vEarly);
            EXPECT_LT(v, 0.01);
            EXPECT_EQ(mass, 0);
        }
}

// The same lakes stepped at the CFL's own limit (dtUs 0) or with substeps of dtUs (the limit if that is shorter); shares false:
// every share taken away. `speeds`: max |v| over each minute, looked at once a second.
double MaxSpeed(const Cells& c) {
    double v = 0;
    for (int k = 0; k < c.nz(); ++k)
        for (int j = 0; j < c.ny(); ++j)
            for (int i = 0; i < c.nx(); ++i)
                if (c.fillUm(i, j, k) >= 10000) v = std::max(v, Speed3(c, i, j, k));
    return v;
}
AtLimitResult ShareLakeAtLimit(Bed3 bed, int64_t lvl, int64_t bump, int seconds, JobSystem* js = nullptr, int64_t dtUs = 0, bool shares = true,
                               std::vector<double>* speeds = nullptr) {
    Cells c(C3(20, 12, (int)(lvl / 1000000) + 2));
    c.setJobs(js);
    LakeBed(c, bed);
    if (!shares)
        for (int k = 0; k < c.nz(); ++k)
            for (int j = 0; j < c.ny(); ++j)
                for (int i = 0; i < c.nx(); ++i)
                    if (c.shareUm(i, j, k) > 0) c.setShareUm(i, j, k, 0);
    c.fillToLevelUm(lvl);
    Bump(c, bump);
    AtLimitResult r{ 0, 0, INT64_MAX, 0 };
    int64_t look = 1000000;
    if (speeds) speeds->assign((size_t)(seconds + 59) / 60, 0.0);
    for (int64_t t = 0; t < seconds * 1000000ll;) {
        const int64_t lim = c.cflLimitUs(), d = dtUs > 0 ? std::min(dtUs, lim) : lim;
        r.minLim = std::min(r.minLim, lim);
        c.substep(d);
        t += d;
        r.mass = std::max<int64_t>(r.mass, std::llabs(c.massErrorUm()));
        if (speeds && t >= look) {
            double& v = (*speeds)[std::min<size_t>((size_t)((look - 1) / 60000000), speeds->size() - 1)];
            v = std::max(v, MaxSpeed(c));
            look += 1000000;
        }
    }
    r.v = MaxSpeed(c);
    r.hash = c.stateHash();
    return r;
}

// Switched off by the Planner's order (board 6659), limits unchanged: the target of #5363. Deep lakes keep a slow roller past
// 60 s without shares too; turn this on again with that fix. Until then the gate is the next test.
TEST(Swe3Share, DISABLED_DeepLakesAtCflLimitSettle) {  // #5363
    for (Bed3 bed : { Bed3::Thin, Bed3::Random, Bed3::Slope })
        for (int64_t lvl : { 5200000ll, 6200000ll, 8200000ll, 10200000ll }) {
            const AtLimitResult r = ShareLakeAtLimit(bed, lvl, 500000, 60);
            std::printf("[ swe3 ] share lake %4.1f m, %-15s, 0.5 m bump, 60 s at the CFL limit (from %lld us): |v| at the end %.4f m/s\n",
                        lvl * 1e-6, kBed3[(int)bed], (long long)r.minLim, r.v);
            EXPECT_LT(r.v, 0.01) << lvl;
            EXPECT_GE(r.minLim, 12500);
            EXPECT_EQ(r.mass, 0);
        }
    JobSystem js4(4), js8(8);
    const uint64_t h1 = ShareLakeAtLimit(Bed3::Random, 10200000, 500000, 20).hash;
    EXPECT_EQ(ShareLakeAtLimit(Bed3::Random, 10200000, 500000, 20, &js4).hash, h1) << "4 threads";
    EXPECT_EQ(ShareLakeAtLimit(Bed3::Random, 10200000, 500000, 20, &js8).hash, h1) << "8 threads";
}

// Gate (#5334 slice 1, until #5363 is fixed): every lake above is under 0.01 m/s at 120 s (highest measured .0095), mass exact, and
// the hash is the same on 1, 4 and 8 threads. How shares compare with whole cells was judged once over 240 pairs of lakes
// (5 bumps, 4 time steps; the Planner's rule, on #5334), not here: one pair is too erratic to be a gate.
TEST(Swe3Share, DeepLakesAtCflLimitSettleIn120s) {
    struct Case { Bed3 bed; int64_t lvl; std::future<AtLimitResult> r; };
    std::vector<Case> cases;
    for (Bed3 bed : { Bed3::Thin, Bed3::Random, Bed3::Slope })
        for (int64_t lvl : { 5200000ll, 6200000ll, 8200000ll, 10200000ll })
            cases.push_back({ bed, lvl, std::async(std::launch::async, [=] { return ShareLakeAtLimit(bed, lvl, 500000, 120); }) });
    for (Case& q : cases) {
        const AtLimitResult r = q.r.get();
        std::printf("[ swe3 ] share lake %4.1f m, %-15s, 0.5 m bump, 120 s at the CFL limit (from %lld us): |v| at the end %.4f m/s\n",
                    q.lvl * 1e-6, kBed3[(int)q.bed], (long long)r.minLim, r.v);
        EXPECT_LT(r.v, 0.01) << q.lvl << " " << kBed3[(int)q.bed];
        EXPECT_GE(r.minLim, 12500);
        EXPECT_EQ(r.mass, 0);
    }
    JobSystem js4(4), js8(8);
    const uint64_t h1 = ShareLakeAtLimit(Bed3::Random, 10200000, 500000, 20).hash;
    EXPECT_EQ(ShareLakeAtLimit(Bed3::Random, 10200000, 500000, 20, &js4).hash, h1) << "4 threads";
    EXPECT_EQ(ShareLakeAtLimit(Bed3::Random, 10200000, 500000, 20, &js8).hash, h1) << "8 threads";
}

// A study over many bumps and steps (#5334, #5363), one line per lake with its max |v| in each minute: SWE_LAKES=<beds: 0 thin,
// 1 random, 2 slope>, e.g. 012; SWE_LAKE_LEVELS_MM, SWE_LAKE_BUMPS_MM and SWE_LAKE_DT_US (0: the CFL limit) are comma lists;
// SWE_LAKE_SHARES (1; 0: the same lake without; or 1,0), SWE_LAKE_SECONDS (120), SWE_LAKE_THREADS (1).
TEST(Swe3Share, LakeStudy) {
    const char* beds = std::getenv("SWE_LAKES");
    if (!beds) GTEST_SKIP() << "a study: SWE_LAKES=012";
    auto list = [](const char* name, const char* def) {
        std::vector<int64_t> v;
        const char* p = std::getenv(name);
        for (p = p ? p : def; *p;) {
            char* e = nullptr;
            v.push_back(std::strtoll(p, &e, 10));
            if (e == p) break;
            p = *e ? e + 1 : e;
        }
        return v;
    };
    const int threads = (int)list("SWE_LAKE_THREADS", "1")[0], seconds = (int)list("SWE_LAKE_SECONDS", "120")[0];
    std::vector<std::function<void()>> runs;
    std::mutex out;
    for (const char* b = beds; *b; ++b)
        for (int64_t lvl : list("SWE_LAKE_LEVELS_MM", "5200,6200,8200,10200"))
            for (int64_t bump : list("SWE_LAKE_BUMPS_MM", "500"))
                for (int64_t dt : list("SWE_LAKE_DT_US", "0"))
                    for (int64_t shares : list("SWE_LAKE_SHARES", "1")) {
                        ASSERT_TRUE(*b >= '0' && *b <= '2');
                        const Bed3 bed = (Bed3)(*b - '0');
                        runs.push_back([=, &out] {
                            std::unique_ptr<JobSystem> js(threads > 1 ? new JobSystem(threads) : nullptr);
                            std::vector<double> v;
                            const AtLimitResult r = ShareLakeAtLimit(bed, lvl * 1000, bump * 1000, seconds, js.get(), dt, shares != 0, &v);
                            std::lock_guard<std::mutex> l(out);
                            std::printf("LAKE bed=%s shares=%d level_mm=%lld bump_mm=%lld dt_us=%lld threads=%d limit_us=%lld mass=%lld hash=%016llx "
                                        "end=%.7f minutes=", kBed3[(int)bed], (int)shares, (long long)lvl, (long long)bump, (long long)dt, threads,
                                        (long long)r.minLim, (long long)r.mass, (unsigned long long)r.hash, r.v);
                            for (double m : v) std::printf("%.7f ", m);
                            std::printf("\n");
                            std::fflush(stdout);
                            EXPECT_EQ(r.mass, 0);
                        });
                    }
    std::atomic<size_t> next{ 0 };
    std::vector<std::thread> pool;
    for (int w = 0; w < std::max(1, 6 / threads); ++w)          // the sandbox has 6 cores
        pool.emplace_back([&] { for (size_t n; (n = next++) < runs.size();) runs[n](); });
    for (std::thread& t : pool) t.join();
}

// Gate: exact mass, no negative fill, and the same hash with sleep off and on 1, 4 and 8 threads, for a dam break, a fall
// and a drain over random shares.
uint64_t ShareScene(JobSystem* js, bool sleep) {
    Config3 cfg = C3(20, 24, 12, 500);
    cfg.sleep = sleep;
    Cells c(cfg);
    c.setJobs(js);
    ShareCaves(c, 9, 0, 1300000, 10, 6);
    for (int k = 4; k < 11; ++k)
        for (int j = 3; j < 20; ++j)
            for (int i = 2; i < 8; ++i) c.setFillUm(i, j, k, c.openUm(i, j, k));
    c.setSourceMm3s(16, 5, 11, 300000000);
    c.setSourceMm3s(12, 20, 3, -100000000);
    int64_t worst = 0;
    int negative = 0;
    for (int n = 0; n < 240; ++n) {
        c.step(25000);
        worst = std::max<int64_t>(worst, std::llabs(c.massErrorUm()));
        for (int k = 0; k < 12; ++k)
            for (int j = 0; j < 24; ++j)
                for (int i = 0; i < 20; ++i) negative += c.fillUm(i, j, k) < 0;
        if (n % 40 == 0) EXPECT_EQ(c.stateHash(), c.stateHashFull());
    }
    EXPECT_EQ(worst, 0);
    EXPECT_EQ(negative, 0);
    return c.stateHash();
}

TEST(Swe3Share, MassSleepAndThreads) {
    const uint64_t ref = ShareScene(nullptr, true);
    EXPECT_EQ(ShareScene(nullptr, false), ref) << "sleep off";
    JobSystem js4(4), js8(8);
    EXPECT_EQ(ShareScene(&js4, true), ref) << "4 threads";
    EXPECT_EQ(ShareScene(&js8, true), ref) << "8 threads";
}

// Gate: sleep over shares skips quiet rows and is exact when a late spring wakes them.
TEST(Swe3Share, SleepExactAndSkipsQuietRows) {
    Config3 on = C3(12, 48, 10), off = on;
    off.sleep = false;
    Cells a(on), b(off);
    for (Cells* c : { &a, &b }) { ShareCaves(*c, 21, 500000, 3400000, 9, 6); c->fillToLevelUm(6000000); }
    int before = -1, minProc = 48;
    for (int n = 0; n < 400; ++n) {
        if (n == 80) {
            before = a.processedRows();
            for (Cells* c : { &a, &b }) c->setSourceMm3s(5, 45, 9, 200000000);
        }
        a.step(25000);
        b.step(25000);
        if (n > 80) minProc = std::min(minProc, a.processedRows());
        if (n % 40 == 0) ASSERT_EQ(a.stateHash(), b.stateHash()) << "tick " << n;
    }
    EXPECT_EQ(a.stateHash(), b.stateHash());
    EXPECT_EQ(before, 0);
    EXPECT_LT(minProc, 48);
}

// A sill of 0.6 m inside one layer: water 0.5 m deep behind it stays, water 0.9 m deep runs over until it stands at the sill.
TEST(Swe3Share, SillHoldsWaterBack) {
    for (int64_t depth : { 500000ll, 900000ll }) {
        Cells c(C3(12, 3, 3));
        for (int j = 0; j < 3; ++j) {
            ASSERT_TRUE(c.setShareUm(6, j, 0, 600000));
            for (int i = 0; i < 6; ++i) c.setFillUm(i, j, 0, (int32_t)depth);
        }
        for (int n = 0; n < 120 * 40; ++n) c.step(25000);
        double behind = 0, past = 0;
        for (int j = 0; j < 3; ++j)
            for (int i = 0; i < 12; ++i) (i < 6 ? behind : past) += c.fillUm(i, j, 0) * 1e-6 / (i < 6 ? 18 : 15) * (i == 6 ? 0 : 1);
        std::printf("[ swe3 ] sill 0.6 m, water %.1f m deep: after 120 s %.4f m behind it, %.4f m past it\n", depth * 1e-6, behind, past);
        EXPECT_EQ(c.massErrorUm(), 0);
        if (depth < 600000) { EXPECT_EQ(past, 0); EXPECT_NEAR(behind, 0.5, 1e-6); }
        else { EXPECT_NEAR(behind, 0.6, 0.02); EXPECT_GT(past, 0.2); }
    }
}

// (#5365) Water over a 0.6 m sill (a rock cell of 1 m in the whole-cell case) runs off until at most 2 mm stand over it, and a
// finer time step leaves no more: 2D grid, whole 3D cells, 3D cells with a share. Each runs until the water behind the sill
// has changed by under 0.5 um a minute for 5 minutes, or 2 hours. The second clause is waived for cells with a share (Planner,
// 12-22): the velocity mix is 1/16 per substep whatever its length (passLimit), so finer steps brake more, and 1.75 mm are left
// at 3.125 ms, none at 25 ms. Scaling the mix with dt made deep lakes blow up (#5363). The 2 mm hold for them too. Before a face kept what rounding its transfer leaves over,
// any flow under 1/2 um a substep stood still: 1.8, 2.2 and 3.0 mm at 25 ms, 4.8, 4.1 and 13.0 mm at 3.125 ms.
struct SillRest { double overMm = 0; int minutes = 0; bool still = false; int64_t massError = 0; };
SillRest RunSill(int kind, int64_t dt) {
    Grid g(Cfg2(12, 3, 1000));
    Cells c(C3(12, 3, 3));
    for (int j = 0; j < 3; ++j) {
        if (kind == 0) g.setBedUm(6, j, 600000);
        if (kind == 1) c.setSolid(6, j, 0, true);
        if (kind == 2) c.setShareUm(6, j, 0, 600000);
        for (int i = 0; i < 6; ++i) {
            if (kind == 0) g.setDepthUm(i, j, 900000);
            if (kind == 1) { c.setFillUm(i, j, 0, 1000000); c.setFillUm(i, j, 1, 300000); }
            if (kind == 2) c.setFillUm(i, j, 0, 900000);
        }
    }
    auto over = [&] {   // mean over the 18 columns behind the sill, mm
        int64_t s = 0;
        for (int j = 0; j < 3; ++j) for (int i = 0; i < 6; ++i) s += kind == 0 ? g.depthUm(i, j) : c.fillUm(i, j, 0) + c.fillUm(i, j, 1);
        return s / 18e3 - (kind == 1 ? 1000 : 600);
    };
    SillRest r;
    r.overMm = over();
    for (int same = 0; r.minutes < 120 && !r.still; ++r.minutes) {
        for (int64_t t = 0; t < 60000000; t += dt) { if (kind == 0) g.step(dt); else c.step(dt); }
        const double was = r.overMm;
        r.overMm = over();
        same = std::fabs(r.overMm - was) < 0.0005 ? same + 1 : 0;
        r.still = same >= 5;
    }
    r.massError = kind == 0 ? g.massErrorUm() : c.massErrorUm();
    return r;
}
TEST(Swe3Share, SillDrainsAtAnySubstep) {
    const char* name[3] = { "2D grid", "whole 3D cells", "3D cells with a share" };
    std::future<SillRest> runs[3][2];
    for (int kind = 0; kind < 3; ++kind)
        for (int f = 0; f < 2; ++f) runs[kind][f] = std::async(std::launch::async, RunSill, kind, f ? 3125 : 25000);
    for (int kind = 0; kind < 3; ++kind) {
        const SillRest a = runs[kind][0].get(), b = runs[kind][1].get();
        std::printf("[ swe3 ] sill, %s: over it %.4f mm at 25 ms (%s after %d min), %.4f mm at 3.125 ms (%s after %d min)\n", name[kind],
                    a.overMm, a.still ? "still" : "draining", a.minutes, b.overMm, b.still ? "still" : "draining", b.minutes);
        EXPECT_EQ(a.massError, 0);
        EXPECT_EQ(b.massError, 0);
        EXPECT_LE(a.overMm, 2.0) << name[kind];
        EXPECT_LE(b.overMm, 2.0) << name[kind];
        if (kind != 2) EXPECT_LE(b.overMm, a.overMm) << name[kind];   // waived for shares, see above
    }
}

// (#5365) An edited face starts without a remainder: a bed height, rock or a share set beside it (so also a column that goes
// from the 2D grid to 3D cells or back: its bed is set, and a new box has none). Not covered: the share setSolid(false)
// drops in the cell above leaves that cell's other faces their remainder (at most half a um).
TEST(Swe3Share, ClosedFacesForgetTheirRemainder) {
    Grid g(Cfg2(6, 1, 1000));
    Cells c(C3(6, 1, 3)), d(C3(6, 1, 3));
    for (int i = 0; i < 6; ++i) { g.setDepthUm(i, 0, 500000 + 7001 * i); c.setFillUm(i, 0, 0, 500000 + 7001 * i); d.setFillUm(i, 0, 0, 500000 + 7001 * i); }
    for (int n = 0; n < 7; ++n) { g.step(3125); c.step(3125); d.step(3125); }
    for (int i : { 3, 4 }) {
        ASSERT_NE(g.faceRemainder(0, i, 0), 0);
        ASSERT_NE(c.faceRemainder(0, i, 0, 0), 0);
        ASSERT_NE(d.faceRemainder(0, i, 0, 0), 0);
    }
    Cells moved(C3(6, 1, 3));
    moved.adoptState(c, 0, 0);
    EXPECT_EQ(moved.faceRemainder(0, 3, 0, 0), c.faceRemainder(0, 3, 0, 0)) << "3D on both sides before and after";
    g.setBedUm(3, 0, 100000000);
    c.setSolid(3, 0, 0, true);
    ASSERT_TRUE(d.setShareUm(3, 0, 0, 250000));
    for (int i : { 3, 4 }) {
        EXPECT_EQ(g.faceRemainder(0, i, 0), 0);
        EXPECT_EQ(c.faceRemainder(0, i, 0, 0), 0);
        EXPECT_EQ(d.faceRemainder(0, i, 0, 0), 0);
    }
    EXPECT_NE(g.faceRemainder(0, 2, 0), 0) << "the faces further off keep theirs";
}

// Measured for the seam slice, not a gate on the depth: a stream on a slope in 3D cells with shares beside the 2D grid on the
// same (snapped) bed. 80 x 4 columns, 0.25 m^2/s per metre of width; mean depth and speed over the middle 40 columns.
TEST(Swe3Share, StreamOnASlopeBesideTheGrid) {
    const int nx = 80, ny = 4;
    for (int inv : { 40, 20, 10 }) {
        const int nz = nx / inv + 3;
        Cells c(C3(nx, ny, nz));
        Config c2; c2.nx = nx; c2.ny = ny; c2.cellMm = 1000; c2.manningE4 = 300;
        Grid g(c2);
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                const int64_t z = (int64_t)(nx - 1 - i) * 1000000 / inv;
                ShareBed(c, i, j, z);
                g.setBedUm(i, j, (int32_t)SnapBedUm(z, 1000000));
            }
        auto bedK = [&](int i, int j) { int k = 0; while (c.solid(i, j, k)) ++k; return k; };
        for (int j = 0; j < ny; ++j) {
            c.setSourceMm3s(0, j, bedK(0, j), 250000000); g.setSourceMm3s(0, j, 250000000);
            c.setSourceMm3s(nx - 1, j, bedK(nx - 1, j), -2000000000); g.setSourceMm3s(nx - 1, j, -2000000000);
        }
        double d3 = 0, d2 = 0, gap = 0;
        int n = 0;
        int64_t sunk0 = 0, src0 = 0;
        for (int t = 0; t < 120 * 40; ++t) {
            c.step(25000); g.step(25000);
            if (t == 80 * 40) { sunk0 = c.ledger().sunk; src0 = c.ledger().sourced; }
            if (t < 80 * 40 || t % 10) continue;
            for (int j = 0; j < ny; ++j)
                for (int i = 20; i < 60; ++i, ++n) {
                    double w = 0;
                    for (int k = 0; k < nz; ++k) w += c.fillUm(i, j, k) * 1e-6;
                    d3 += w; d2 += g.depthUm(i, j) * 1e-6; gap += std::fabs(w - g.depthUm(i, j) * 1e-6);
                }
        }
        const double out = (double)(c.ledger().sunk - sunk0) / (c.ledger().sourced - src0);
        std::printf("[ swe3 ] stream 1:%d: mean depth %.4f m in 3D, %.4f m in 2D (normal depth on the plane %.4f), mean |difference| per "
                    "column %.4f m; outflow / inflow over 40 s %.3f\n", inv, d3 / n, d2 / n,
                    std::pow(0.25 * 0.03 / std::sqrt(1.0 / inv), 0.6), gap / n, out);
        EXPECT_NEAR(out, 1.0, 0.05) << "what goes in comes out";
        EXPECT_EQ(c.massErrorUm(), 0);
    }
}

// Gate: a lake at rest across the seam (2D lake on a random bed, 3D caves with capped cells, lateral ports on every
// side) stays bit-identical on both sides, and not one micrometre crosses the seam.
TEST(SweSeam, LakeAtRestBitExact) {
    for (int64_t level : { 5000000ll, 4000000ll, 4600050ll }) {
        SeamScene sc(15, 10, Cfg2(40, 30, 1000), C3(10, 10, 8));
        Lcg3 r(3);
        for (int j = 0; j < 30; ++j)
            for (int i = 0; i < 40; ++i) sc.g.setBedUm(i, j, r.range(0, 2500000));
        BlockOut(sc.g, 15, 10, 10, 10);
        CaveTerrain(sc.c, 4, 0, 2, 7, 4);
        sc.s.autoPorts(true, false);
        sc.g.fillToLevelUm(level);
        sc.c.fillToLevelUm(level);
        uint64_t h2 = sc.g.stateHash(), h3 = sc.c.stateHash();
        for (int n = 0; n < 3000; ++n) sc.s.substep(10000);
        EXPECT_EQ(sc.g.stateHash(), h2) << "2D, level " << level;
        EXPECT_EQ(sc.c.stateHash(), h3) << "3D, level " << level;
        EXPECT_EQ(sc.g.ledger().seam, 0);
        EXPECT_EQ(sc.c.ledger().ports, 0);
        EXPECT_GT(sc.c.portCount(), 50);
        EXPECT_EQ(sc.c.awakeRows(), 0) << "the box sleeps beside a 2D lake at rest";
    }
}

// Gate: exact mass across the seam. A 2D dam break runs into the cave block and round it, with sources and sinks on
// both sides: at every substep both ledgers close and what one side lost through the seam the other got.
TEST(SweSeam, MassExactAcrossSeam) {
    Config c2 = Cfg2(40, 24, 1000);
    c2.edge[East] = Edge::ManningOutflow; c2.edgeSlopeE6[East] = 1000;
    SeamScene sc(14, 6, c2, C3(10, 12, 6));
    BlockOut(sc.g, 14, 6, 10, 12);
    CaveTerrain(sc.c, 8, 0, 1, 5, 6);
    sc.s.autoPorts(true, false);
    for (int j = 0; j < 24; ++j)
        for (int i = 0; i < 12; ++i) sc.g.setDepthUm(i, j, 3000000);   // a 3 m wall of water west of the block
    sc.g.setSourceMm3s(2, 20, 1000000000);
    sc.g.setSourceMm3s(30, 3, -300000000);
    sc.c.setSourceMm3s(5, 6, 5, 200000000);                            // a spring near the cave roof: a fall
    int64_t worst = 0, moved = 0;
    for (int n = 0; n < 1500; ++n) {
        sc.s.substep(10000);
        worst = std::max<int64_t>(worst, std::llabs(sc.g.massErrorUm()));
        worst = std::max<int64_t>(worst, std::llabs(sc.c.massErrorUm()));
        worst = std::max<int64_t>(worst, std::llabs(sc.s.seamErrorUm()));
        for (int e = 0; e < sc.c.externalCount(); ++e) moved += std::llabs(sc.c.externalNetUm(e));
    }
    std::printf("[ swe3 ] seam mass: %.1f cell-m^3 crossed the seam in 15 s, worst ledger error %lld um\n",
                moved * 1e-6, (long long)worst);
    EXPECT_EQ(worst, 0);
    EXPECT_GT(moved, 10000000);                       // a real exchange happened (> 10 cell-m^3)
}

// Steady throughflow: a 2D channel runs through a capped 3D tunnel and on to a Manning outflow edge. After spin-up,
// the flow in through the upstream seam, out through the downstream seam and off the 2D edge all match the source.
TEST(SweSeam, SteadyThroughflow) {
    Config c2 = Cfg2(60, 6, 1000);
    c2.edge[East] = Edge::ManningOutflow; c2.edgeSlopeE6[East] = 1000;
    SeamScene sc(25, 0, c2, C3(10, 6, 4));
    BlockOut(sc.g, 25, 0, 10, 6);
    for (int j = 0; j < 6; ++j)
        for (int i = 0; i < 10; ++i)
            for (int k = 2; k < 4; ++k) sc.c.setSolid(i, j, k, true);   // the tunnel: 2 m tall, rock above
    sc.s.autoPorts(true, false);
    for (int j = 0; j < 6; ++j) sc.g.setSourceMm3s(0, j, 333333333);   // ~2 m^3/s over the six inflow columns
    for (int n = 0; n < 240 * 40; ++n) sc.s.step(25000);              // 240 s spin-up
    // over the next 60 s: in through the seam (externals that give), out through it (those that take), off the 2D edge
    const int ne = sc.c.externalCount();
    std::vector<int64_t> tot0(ne);
    for (int e = 0; e < ne; ++e) tot0[e] = sc.c.externalTotalUm(e);
    const int64_t left0 = sc.g.ledger().leftEdges, src0 = sc.g.ledger().sourced, v3 = sc.c.totalUm();
    for (int n = 0; n < 60 * 40; ++n) sc.s.step(25000);
    int64_t in = 0, out = 0;
    for (int e = 0; e < ne; ++e) {
        int64_t d = sc.c.externalTotalUm(e) - tot0[e];
        if (d > 0) in += d; else out -= d;
    }
    const double m3 = 1e-6;                           // 1 um over a 1 m^2 column
    double qSrc = (sc.g.ledger().sourced - src0) * m3, qIn = in * m3, qOut = out * m3;
    double qEdge = (sc.g.ledger().leftEdges - left0) * m3;
    std::printf("[ swe3 ] throughflow over 60 s: sourced %.3f m^3, seam in %.3f, seam out %.3f, off the edge %.3f, "
                "3D volume change %.4f m^3, %d ports\n", qSrc, qIn, qOut, qEdge, (sc.c.totalUm() - v3) * m3,
                sc.c.portCount());
    EXPECT_NEAR(qIn, qSrc, qSrc * 0.02);
    EXPECT_NEAR(qOut, qSrc, qSrc * 0.02);
    EXPECT_NEAR(qEdge, qSrc, qSrc * 0.02);
    EXPECT_EQ(sc.s.massErrorUm(), 0);
    EXPECT_EQ(sc.s.seamErrorUm(), 0);
}

// Scene E in miniature: a spring at the top of a 3D box pours down onto a 2D pool through the Down ports. The water
// arrives at sqrt(2 g h) and every micrometre that left the box is in the pool.
TEST(SweSeam, WaterfallIntoPool) {
    Config3 c3 = C3(4, 4, 12);
    c3.originZUm = 2000000;                           // the box floor 2 m above the pool bed
    SeamScene sc(8, 8, Cfg2(20, 20, 1000), c3);
    sc.s.autoPorts(false, true);
    sc.g.fillToLevelUm(1000000);                      // a 1 m pool, 1 m below the box floor
    sc.c.setSourceMm3s(1, 1, 11, 50000000);           // 0.05 m^3/s in the top cell
    for (int n = 0; n < 8 * 40; ++n) sc.s.step(25000);
    int port = -1;
    for (int p = 0; p < sc.c.portCount(); ++p)
        if (sc.c.portTransferUm(p) < 0 && (port < 0 || sc.c.portTransferUm(p) < sc.c.portTransferUm(port))) port = p;
    ASSERT_GE(port, 0);
    double v = -sc.c.portSpeedE9(port) * 1e-9, h = 11.5, want = std::sqrt(2 * kGd * h); // source centre to box floor
    std::printf("[ swe3 ] waterfall: speed at the pool %.3f m/s, sqrt(2 g h) %.3f (h %.1f m, err %.2f%%); pool gained "
                "%.3f m^3 of %.3f sourced\n", v, want, h, 100 * std::fabs(v - want) / want, sc.g.ledger().seam * 1e-6,
                sc.c.ledger().sourced * 1e-6);
    EXPECT_LT(std::fabs(v - want) / want, 0.08);
    EXPECT_EQ(sc.s.massErrorUm(), 0);
    EXPECT_EQ(sc.s.seamErrorUm(), 0);
    EXPECT_GT(sc.g.ledger().seam, 0);
}

// A 2D stream (0.4 m^2/s) pours over a ledge at the box's west side into a pool 8 m below: no water runs faster than the
// drop from the stream's energy level to the pool's bed gives.
TEST(SweSeam, FallAtTheBoxEdgeKeepsItsSpeed) {
    Config c2 = Cfg2(18, 4, 1000);
    c2.edge[East] = Edge::ManningOutflow; c2.edgeSlopeE6[East] = 20000;
    SeamScene sc(6, 0, c2, C3(6, 4, 12));
    for (int j = 0; j < 4; ++j) {
        for (int i = 0; i < 6; ++i) sc.g.setBedUm(i, j, 9000000);
        for (int i = 12; i < 18; ++i) sc.g.setBedUm(i, j, 1000000);
        for (int i = 0; i < 6; ++i) sc.c.setFillUm(i, j, 0, sc.c.capUm());   // the pool, up to the sill east of it
        sc.g.setSourceMm3s(0, j, 400000000);
    }
    BlockOut(sc.g, 6, 0, 6, 4);
    sc.s.autoPorts(true, false);
    double fastest = 0, stream = 0;
    for (int n = 0; n < 120 * 40; ++n) {
        sc.s.step(25000);
        if (n < 60 * 40) continue;                    // the stream's front over the dry ledge is past
        for (int k = 0; k < 12; ++k)
            for (int j = 0; j < 4; ++j)
                for (int i = 0; i < 6; ++i) {
                    if (sc.c.fillUm(i, j, k) < 10000) continue;
                    double v2 = 0;
                    for (int a = 0; a < 3; ++a) { const double v = sc.c.velE9(i, j, k, a) * 1e-9; v2 += v * v; }
                    fastest = std::max(fastest, std::sqrt(v2));
                }
        for (int i = 1; i < 6; ++i)
            if (const double d = sc.g.depthUm(i, 1) * 1e-6; d > 0.01) {
                const double u = sc.g.speedMmS(i, 1) * 1e-3;
                stream = std::max(stream, 9.0 + d + u * u / (2 * kGd));   // its energy level over the pool's bed, m
            }
    }
    const double most = std::sqrt(2 * kGd * stream);
    std::printf("[ swe3 ] fall at the box's edge, 60-120 s: fastest %.2f m/s, at most %.2f from an energy level of %.2f m\n", fastest, most, stream);
    EXPECT_GT(fastest, 8.0) << "the stream falls";
    EXPECT_LT(fastest, most);
    EXPECT_EQ(sc.s.massErrorUm(), 0);
    EXPECT_EQ(sc.s.seamErrorUm(), 0);
}

// (#6010) A 3D box in the middle of a deep lake, no walls near: a 5 cm bump on the box's west columns sends a
// wave across the box and out the east seam into still 2D water (u2 near 0). Before the shear clamp in the
// port inflow (passFaces), the surface cell at the east edge fed on its own inflow and ran from 4 m/s to the
// 40 m/s cap in 90 s. After the clamp, 120 s of waves must stay slow, with the box open, wet and mass-exact.
TEST(SweSeam, MidLakeBoxDoesNotBlowUp) {
    SeamScene sc(15, 10, Cfg2(40, 30, 1000), C3(10, 10, 8));
    BlockOut(sc.g, 15, 10, 10, 10);
    sc.s.autoPorts(true, false);
    sc.g.fillToLevelUm(5200000);
    sc.c.fillToLevelUm(5200000);
    for (int j = 0; j < 10; ++j)
        for (int i = 0; i < 4; ++i) sc.c.setFillUm(i, j, 5, sc.c.fillUm(i, j, 5) + 50000);
    int wet = 0;
    for (int k = 0; k < 8; ++k)
        for (int j = 0; j < 10; ++j)
            for (int i = 0; i < 10; ++i) wet += sc.c.fillUm(i, j, k) > 0 ? 1 : 0;
    double fastest = 0;
    int64_t worst = 0;
    for (int n = 0; n < 120 * 40; ++n) {
        sc.s.step(25000);
        worst = std::max<int64_t>(worst, std::llabs(sc.s.massErrorUm()));
        worst = std::max<int64_t>(worst, std::llabs(sc.s.seamErrorUm()));
        for (int k = 0; k < 8; ++k)
            for (int j = 0; j < 10; ++j)
                for (int i = 0; i < 10; ++i)
                    if (sc.c.fillUm(i, j, k) > 10000) fastest = std::max(fastest, Speed3(sc.c, i, j, k));
    }
    std::printf("[ swe3 ] mid-lake box, 120 s: fastest wet cell %.3f m/s, %d wet cells, %d ports, worst ledger error %lld um\n",
                fastest, wet, sc.c.portCount(), (long long)worst);
    EXPECT_GT(wet, 100) << "the box is wet";
    EXPECT_GT(sc.c.portCount(), 0) << "the box is open to the lake";
    EXPECT_GT(fastest, 0.05) << "the bump actually moved water";
    EXPECT_LT(fastest, 2.0) << "no speed blow-up at the seam";
    EXPECT_EQ(worst, 0);
    EXPECT_EQ(sc.s.massErrorUm(), 0);
    EXPECT_EQ(sc.s.seamErrorUm(), 0);
}

// Momentum across the seam: a dam break inside the box (4 m of water in its west half) surges east out through the
// East ports into a 1 m pool. With the momentum handed over the pool flows east faster than with mass alone (A/B by
// Config3::seamMomentum), and the mass stays exact either way.
struct SurgeResult { double qx; double handed; int64_t worst; };
SurgeResult SurgeIntoPool(bool momentum) {
    Config3 c3 = C3(6, 8, 4);
    c3.seamMomentum = momentum;
    SeamScene sc(0, 0, Cfg2(40, 8, 1000), c3);
    BlockOut(sc.g, 0, 0, 6, 8);
    sc.s.autoPorts(true, false);
    sc.g.fillToLevelUm(1000000);
    for (int j = 0; j < 8; ++j)
        for (int i = 0; i < 3; ++i)
            for (int k = 0; k < 4; ++k) sc.c.setFillUm(i, j, k, sc.c.capUm());
    SurgeResult r{ 0, 0, 0 };
    for (int n = 0; n < 3 * 40; ++n) {               // 3 s
        int64_t dt = 25000;
        while (dt > 0) {                             // as Coupled::step, but reading the momentum handed every substep
            int64_t d = std::min<int64_t>(dt, std::min<int64_t>(sc.c.cflLimitUs(), 25000));
            int64_t s2 = sc.g.maxWaveSpeedUmS();
            if (s2 > 0) d = std::min<int64_t>(d, 450ll * 1000 * 1000000 / s2);
            sc.s.substep(d);
            dt -= d;
            for (int e = 0; e < sc.c.externalCount(); ++e) r.handed += sc.c.externalOutMomentum(e, 0) * 1e-15; // m^3 m/s
            r.worst = std::max<int64_t>(r.worst, std::llabs(sc.s.massErrorUm()) + std::llabs(sc.s.seamErrorUm()));
        }
    }
    for (int j = 0; j < 8; ++j)
        for (int i = 6; i <= 40; ++i) r.qx += sc.g.qxE9(i, j) * 1e-9; // m^2/s summed over the pool's x faces
    return r;
}

TEST(SweSeam, SurgePushesPool) {
    SurgeResult on = SurgeIntoPool(true), off = SurgeIntoPool(false);
    std::printf("[ swe3 ] surge into pool after 3 s: pool sum qx %.3f m^2/s with momentum (%.3f m^3 m/s handed over), "
                "%.3f without\n", on.qx, on.handed, off.qx);
    EXPECT_GT(on.handed, 0.0);
    EXPECT_GT(on.qx, off.qx * 1.1);
    EXPECT_EQ(on.worst, 0);
    EXPECT_EQ(off.worst, 0);
}

// Gate: identical coupled hashes on 1 and 8 threads.
uint64_t SeamThreadScene(JobSystem* js, bool sleep = true) {
    Config c2 = Cfg2(40, 24, 1000);
    c2.edge[East] = Edge::FreeOutflow;
    Config3 c3 = C3(10, 12, 6);
    c3.sleep = sleep;
    SeamScene sc(14, 6, c2, c3);
    sc.s.setJobs(js);
    BlockOut(sc.g, 14, 6, 10, 12);
    CaveTerrain(sc.c, 8, 0, 1, 5, 6);
    sc.s.autoPorts(true, false);
    for (int j = 0; j < 24; ++j)
        for (int i = 0; i < 12; ++i) sc.g.setDepthUm(i, j, 2500000);
    sc.c.setSourceMm3s(5, 6, 5, 200000000);
    for (int n = 0; n < 200; ++n) sc.s.step(25000);
    EXPECT_EQ(sc.s.massErrorUm(), 0);
    return sc.s.stateHash();
}

TEST(SweSeam, HashIndependentOfThreads) {
    uint64_t ref = SeamThreadScene(nullptr);
    JobSystem js(8);
    EXPECT_EQ(SeamThreadScene(&js), ref);
    EXPECT_EQ(SeamThreadScene(nullptr, false), ref) << "3D sleep off";
}

// ---- The seam on the true bed (#5334, slice 2) ----

// A 2D grid with a 3D box in it, both on one bed (bedUm(i, j), snapped): cells with shares inside, the same height as the
// 2D bed outside. Lateral ports on every side.
template <class Bed> std::unique_ptr<SeamScene> SlopeSeam(const Config& c2, const Config3& c3, int ox, int oy, Bed&& bedUm, JobSystem* js = nullptr) {
    auto sc = std::make_unique<SeamScene>(ox, oy, c2, c3);
    for (int j = 0; j < c2.ny; ++j)
        for (int i = 0; i < c2.nx; ++i) sc->g.setBedUm(i, j, (int32_t)SnapBedUm(bedUm(i, j), c3.cellMm * 1000));
    BlockOut(sc->g, ox, oy, c3.nx, c3.ny);
    for (int j = 0; j < c3.ny; ++j)
        for (int i = 0; i < c3.nx; ++i) ShareBed(sc->c, i, j, bedUm(ox + i, oy + j));
    sc->s.autoPorts(true, false);
    sc->s.setJobs(js);
    return sc;
}

// Gate: a lake at rest over a seam on random beds (steps up and down across it, dry banks, shut ports, overhangs, capped
// cells): bit-identical on both sides, no transfer, and the box asleep. Levels inside a layer, at its edge, in the shares.
TEST(SweSeam, TrueBedLakeAtRestBitExact) {
    for (int64_t level : { 5000000ll, 4600050ll, 1450000ll }) {
        Lcg3 r(3);
        std::vector<int64_t> bed(40 * 30);
        for (int64_t& z : bed) z = r.range(0, 2500000);
        auto sc = SlopeSeam(Cfg2(40, 30, 1000), C3(10, 10, 8), 15, 10, [&](int i, int j) { return bed[(size_t)j * 40 + i]; });
        for (int j = 0; j < 10; ++j)
            for (int i = 0; i < 10; ++i)
                for (int k = 4; k < 7; ++k) if (r.range(1, 4) == 1) sc->c.setSolid(i, j, k, true);
        sc->g.fillToLevelUm(level);
        sc->c.fillToLevelUm(level);
        const uint64_t h2 = sc->g.stateHash(), h3 = sc->c.stateHash();
        for (int n = 0; n < 3000; ++n) sc->s.substep(10000);
        EXPECT_EQ(sc->g.stateHash(), h2) << "2D, level " << level;
        EXPECT_EQ(sc->c.stateHash(), h3) << "3D, level " << level;
        EXPECT_EQ(sc->g.ledger().seam, 0);
        EXPECT_TRUE(NoTransfers(sc->c));
        EXPECT_EQ(sc->c.awakeRows(), 0) << "the box sleeps beside a 2D lake at rest";
    }
}

// Gate: Swe3Share.SillDrainsAtAnySubstep's sill (0.6 m, column 6 of 12, water 0.9 m deep behind it, until it stands still for 5
// minutes or 2 hours) with the seam on the sill's upstream side: the box behind a 2D sill, and the 2D grid behind a sill in the
// box. At most 2 mm stay over it, as there. Water 0.5 m deep stays, bit-exact.
TEST(SweSeam, TrueBedSillAtTheSeam) {
    auto run = [](bool boxSill, int64_t depth) {
        auto sc = SlopeSeam(Cfg2(12, 3, 1000), C3(6, 3, 3), boxSill ? 6 : 0, 0, [](int i, int) -> int64_t { return i == 6 ? 600000 : 0; });
        for (int j = 0; j < 3; ++j)
            for (int i = 0; i < 6; ++i) { if (boxSill) sc->g.setDepthUm(i, j, (int32_t)depth); else sc->c.setFillUm(i, j, 0, (int32_t)depth); }
        const uint64_t h0 = sc->s.stateHash();
        auto over = [&] { return (boxSill ? sc->g.totalUm() : sc->c.totalUm()) / 18e3 - 600; };
        double was = over();
        int minutes = 0;
        for (int same = 0; minutes < 120 && same < 5; ++minutes) {
            for (int n = 0; n < 2400; ++n) sc->s.step(25000);
            const double now = over();
            same = std::fabs(now - was) < 0.0005 ? same + 1 : 0;
            was = now;
        }
        EXPECT_EQ(sc->s.massErrorUm(), 0);
        EXPECT_EQ(sc->s.seamErrorUm(), 0);
        if (depth < 600000) EXPECT_EQ(sc->s.stateHash(), h0);
        std::printf("[ swe3 ] sill at the seam, %s: water %.1f m deep behind it, %.4f mm over the sill after %d min\n",
                    boxSill ? "2D water, sill in the box" : "box water, 2D sill", depth * 1e-6, was, minutes);
        return was;
    };
    for (bool boxSill : { false, true }) {
        run(boxSill, 500000);
        EXPECT_LE(run(boxSill, 900000), 2.0);
    }
}

// Gate: exact mass and seam ledger every substep, no negative fill or depth, and one hash on 1, 4 and 8 threads and with 3D
// sleep off: a dam break into a box on a random sloping bed.
uint64_t TrueBedDam(JobSystem* js, bool sleep = true) {
    Config c2 = Cfg2(40, 24, 1000);
    c2.edge[East] = Edge::FreeOutflow;
    Config3 c3 = C3(10, 12, 7);
    c3.sleep = sleep;
    Lcg3 r(8);
    std::vector<int64_t> bed(40 * 24);
    for (int q = 0; q < 40 * 24; ++q) bed[q] = (39 - q % 40) * 50000 + r.range(0, 600000);
    auto sc = SlopeSeam(c2, c3, 14, 6, [&](int i, int j) { return bed[(size_t)j * 40 + i]; }, js);
    for (int j = 0; j < 24; ++j)
        for (int i = 0; i < 12; ++i) sc->g.setDepthUm(i, j, 2500000);
    sc->c.setSourceMm3s(5, 6, 6, 200000000);
    int64_t worst = 0, moved = 0;
    int negative = 0;
    for (int n = 0; n < 2000; ++n) {
        sc->s.substep(10000);
        worst = std::max<int64_t>(worst, std::llabs(sc->g.massErrorUm()) + std::llabs(sc->c.massErrorUm()) + std::llabs(sc->s.seamErrorUm()));
        for (int e = 0; e < sc->c.externalCount(); ++e) moved += std::llabs(sc->c.externalNetUm(e));
        if (n % 20) continue;
        for (int j = 0; j < 24; ++j) for (int i = 0; i < 40; ++i) negative += sc->g.depthUm(i, j) < 0;
        for (int k = 0; k < 7; ++k) for (int j = 0; j < 12; ++j) for (int i = 0; i < 10; ++i) negative += sc->c.fillUm(i, j, k) < 0;
    }
    EXPECT_EQ(worst, 0);
    EXPECT_EQ(negative, 0);
    EXPECT_GT(moved, 10000000) << "over 10 cell-m^3 crossed the seam";
    return sc->s.stateHash();
}
TEST(SweSeam, TrueBedMassAndThreads) {
    const uint64_t ref = TrueBedDam(nullptr);
    JobSystem js4(4), js8(8);
    EXPECT_EQ(TrueBedDam(&js4), ref) << "4 threads";
    EXPECT_EQ(TrueBedDam(&js8), ref) << "8 threads";
    EXPECT_EQ(TrueBedDam(nullptr, false), ref) << "3D sleep off";
}

// Gate: a lake on a slope goes 2D -> 3D -> 2D (the column calls Hybrid::rebuild uses): the level is the same on both sides, 20 s
// as cells change nothing, and every depth and the grid's hash come back bit-exact.
TEST(SweSeam, TrueBedLakeRoundTripBitExact) {
    auto bed = [](int i, int j) -> int64_t { return i * 100000 + j * 37000; };
    Grid ref(Cfg2(32, 24, 1000));
    for (int j = 0; j < 24; ++j) for (int i = 0; i < 32; ++i) ref.setBedUm(i, j, (int32_t)SnapBedUm(bed(i, j), 1000000));
    ref.fillToLevelUm(3456789);                     // the lake's shore crosses the box
    auto sc = SlopeSeam(Cfg2(32, 24, 1000), C3(16, 12, 6), 14, 6, bed);
    Grid& g = sc->g;
    Cells& c = sc->c;
    for (int j = 0; j < 24; ++j) for (int i = 0; i < 32; ++i) g.setDepthUm(i, j, ref.depthUm(i, j));
    int thin = 0;
    for (int j = 0; j < 12; ++j)
        for (int i = 0; i < 16; ++i) {
            const int kb = (int)(SnapBedUm(bed(14 + i, 6 + j), 1000000) / 1000000);
            const int32_t h = g.depthUm(14 + i, 6 + j);
            ASSERT_EQ(c.cellFloorUm(i, j, kb), ref.bedUm(14 + i, 6 + j));
            g.exchangeSeamUm(14 + i, 6 + j, -c.enterColumnUm(i, j, kb, 6, h, 0, 0));
            if (h > 0) { EXPECT_EQ(ColumnUm(c, i, j), 3456789); }
            thin += h > 0 && c.shareUm(i, j, kb) > 0;
        }
    EXPECT_GT(thin, 50);
    EXPECT_EQ(sc->s.seamErrorUm(), 0);
    const uint64_t h3 = c.stateHash();
    for (int n = 0; n < 800; ++n) sc->s.step(25000);
    EXPECT_EQ(c.stateHash(), h3);
    for (int j = 0; j < 12; ++j)
        for (int i = 0; i < 16; ++i) {
            int64_t mom[2];
            g.setBedUm(14 + i, 6 + j, ref.bedUm(14 + i, 6 + j));
            g.exchangeSeamUm(14 + i, 6 + j, c.leaveColumnUm(i, j, mom));
            EXPECT_EQ(mom[0] | mom[1], 0);
        }
    for (int j = 0; j < 24; ++j) for (int i = 0; i < 32; ++i) ASSERT_EQ(g.depthUm(i, j), ref.depthUm(i, j)) << i << ", " << j;
    EXPECT_EQ(g.stateHash(), ref.stateHash());
    EXPECT_EQ(g.ledger().seam, 0);
    EXPECT_EQ(sc->s.massErrorUm(), 0);
}

// Gates of SweHybrid.SeamLakeHoldsLevel and SeamCornerLakeStill, limits unchanged, on a sloping bed: a 40 x 30 lake, level
// 5.2 m, 1:20 along x and 1:50 along y with 6 cm of noise; the box over columns 20..39 (all rows, or 12..29: the corner).
struct SlopeLake { double worstAvg = 0, lateAvg = 0, vz = 0, vLate = 0, keEarly = 0, keLate = 0, worstCol = 0; int64_t err = 0; uint64_t hash = 0; };
SlopeLake RunSlopeLake(bool corner, int32_t bump, int seconds, JobSystem* js = nullptr) {
    Lcg3 r(5);
    std::vector<int64_t> bed(1200);
    for (int q = 0; q < 1200; ++q) bed[q] = q % 40 * 50000 + q / 40 * 20000 + r.range(0, 60000);
    const int oy = corner ? 12 : 0, ny = 30 - oy;
    auto sc = SlopeSeam(Cfg2(40, 30, 1000), C3(20, ny, 8), 20, oy, [&](int i, int j) { return bed[(size_t)j * 40 + i]; }, js);
    sc->g.fillToLevelUm(5200000);
    sc->c.fillToLevelUm(5200000);
    int bumped = 0;
    for (int j = 0; j < 30; ++j)
        for (int i = 0; i < 40; ++i) {
            if (!(i < 4 || (corner && j < 4))) continue;
            ++bumped;
            sc->g.setDepthUm(i, j, sc->g.depthUm(i, j) + bump);
        }
    const double level = 5.2 + bump * 1e-6 * bumped / 1200;
    SlopeLake o;
    std::vector<double> box;
    double late = 0;
    for (int s = 1; s <= seconds; ++s) {
        for (int q = 0; q < 40; ++q) sc->s.step(25000);
        o.err = std::max<int64_t>(o.err, std::llabs(sc->s.massErrorUm()) + std::llabs(sc->s.seamErrorUm()));
        double mean = 0, vz = 0, v = 0, ke = 0, col = 0;
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < 20; ++i) {
                double w = sc->c.cellFloorUm(i, j, (int)(SnapBedUm(bed[(size_t)(oy + j) * 40 + 20 + i], 1000000) / 1000000)) * 1e-6;
                for (int k = 0; k < 8; ++k) {
                    const int32_t f = sc->c.fillUm(i, j, k);
                    if (f == 0) continue;
                    w += f * 1e-6;
                    const double q = Speed3(sc->c, i, j, k);
                    vz = std::max(vz, std::fabs(sc->c.velE9(i, j, k, 2) * 1e-9));
                    v = std::max(v, q);
                    ke += 0.5 * q * q * f * 1e-6;
                }
                mean += w / (20 * ny);
                col = std::max(col, std::fabs(w - level));
            }
        box.push_back(mean);
        if (s >= 20) {
            double a = 0;
            for (int q = s - 20; q < s; ++q) a += box[(size_t)q] / 20;
            o.worstAvg = std::max(o.worstAvg, std::fabs(a - level));
        }
        if (s > seconds / 2) {
            o.vz = std::max(o.vz, vz); o.vLate = std::max(o.vLate, v); o.keLate = std::max(o.keLate, ke); o.worstCol = std::max(o.worstCol, col);
            late += (mean - level) / (seconds - seconds / 2);
        } else o.keEarly = std::max(o.keEarly, ke);
    }
    o.lateAvg = late;
    o.hash = sc->s.stateHash();
    std::printf("[ swe3 ] sloping lake, %s, %.1f cm bump, %d s: box level (20 s mean) off by at most %.3f mm, late mean %.3f mm, late |vz| %.4f |v| %.4f "
                "m/s, worst column %.3f mm, KE %.4f then %.4f\n", corner ? "corner box" : "east box", bump * 1e-4, seconds, o.worstAvg * 1e3, o.lateAvg * 1e3,
                o.vz, o.vLate, o.worstCol * 1e3, o.keEarly, o.keLate);
    return o;
}
TEST(SweSeam, TrueBedLakeHoldsLevel) {
    const SlopeLake a = RunSlopeLake(false, 5000, 120), b = RunSlopeLake(false, 50000, 120);
    EXPECT_LT(a.worstAvg, 0.001);
    EXPECT_LT(a.vz, 0.01);
    EXPECT_LT(std::fabs(b.lateAvg), 0.001);
    EXPECT_EQ(a.err + b.err, 0);
    JobSystem js4(4), js8(8);
    const uint64_t h1 = RunSlopeLake(false, 50000, 20).hash;
    EXPECT_EQ(RunSlopeLake(false, 50000, 20, &js4).hash, h1) << "4 threads";
    EXPECT_EQ(RunSlopeLake(false, 50000, 20, &js8).hash, h1) << "8 threads";
}
TEST(SweSeam, TrueBedCornerLakeStill) {
    const SlopeLake r = RunSlopeLake(true, 50000, 120);
    EXPECT_LT(r.vLate, 0.1);
    EXPECT_LT(r.keLate, r.keEarly);
    EXPECT_LT(r.keLate, 0.5);
    EXPECT_EQ(r.err, 0);
    JobSystem js4(4), js8(8);
    const uint64_t h1 = RunSlopeLake(true, 50000, 20).hash;
    EXPECT_EQ(RunSlopeLake(true, 50000, 20, &js4).hash, h1) << "4 threads";
    EXPECT_EQ(RunSlopeLake(true, 50000, 20, &js8).hash, h1) << "8 threads";
}

} // namespace
#endif
