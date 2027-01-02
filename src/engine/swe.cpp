// (#4176) S0 shallow-water kernel: see swe.h for the model, the units and why each choice was made.
#include "swe.h"
#include "swe_div.h"

#include "jobsystem.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdlib>
#include <functional>
#include <thread>

namespace swe {

namespace {

using i128 = __int128;

inline int64_t NowNs() {
    return std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

constexpr int kScale = 64;                       // binary scale of the per-substep coefficients
constexpr i128 kHalf = (i128)1 << (kScale - 1);

// v * 2^-64 rounded half away from zero (mirror symmetric: the same magnitude for +v and -v).
inline int64_t RoundShift(i128 v) {
    return v >= 0 ? (int64_t)((v + kHalf) >> kScale) : -(int64_t)((-v + kHalf) >> kScale);
}
inline int64_t Abs64(int64_t v) { return v < 0 ? -v : v; }
constexpr int kRemBits = 15;                     // (#5365) a face's remainder: 2^-15 um, at most half a micrometre either way

uint64_t ICbrt(uint64_t x) { // floor(cbrt(x)), integer Newton from above
    if (x < 8) return x ? 1 : 0;
    int bits = 64 - __builtin_clzll(x);
    uint64_t r = (uint64_t)1 << ((bits + 2) / 3); // >= cbrt(x)
    for (;;) {
        uint64_t y = (2 * r + x / (r * r)) / 3;
        if (y >= r) break;
        r = y;
    }
    while (r * r * r > x) --r;
    while ((r + 1) * (r + 1) * (r + 1) <= x) ++r;
    return r;
}

// Cube-root table: cbrt(m * 2^k * 2^48) for a 10-bit mantissa m (512..1023) and k = 0..2, i.e. cbrt(m * 2^k) * 2^16.
// Built with integers only, so every machine holds the same table.
struct CbrtTable {
    uint32_t t[3][512];
    CbrtTable() {
        for (int k = 0; k < 3; ++k)
            for (int m = 0; m < 512; ++m) t[k][m] = (uint32_t)ICbrt(((uint64_t)(512 + m) << k) << 48);
    }
};
const CbrtTable& Cbrts() { static const CbrtTable tab; return tab; }

} // namespace

uint64_t ISqrt(uint64_t x) {
    if (x < 2) return x;
    int bits = 64 - __builtin_clzll(x);
    uint64_t r = (uint64_t)1 << ((bits + 1) / 2); // >= sqrt(x)
    for (;;) {
        uint64_t y = (r + x / r) / 2;
        if (y >= r) break;
        r = y;
    }
    return r;
}

uint32_t CbrtE4(int64_t depthUm) {
    // (depthUm * 1e6) is the depth in units of 1e-12 m; its cube root is depth^(1/3) in units of 1e-4 m^(1/3).
    uint64_t x = (uint64_t)depthUm * 1000000ull;
    if (x < 1024) return (uint32_t)ICbrt(x);
    int bits = 64 - __builtin_clzll(x);
    int s = bits - 10;                             // x = m * 2^s, m in [512, 1023]
    uint32_t m = (uint32_t)(x >> s);
    uint64_t v = Cbrts().t[s % 3][m - 512];        // cbrt(m * 2^(s%3)) * 2^16
    return (uint32_t)((v << (s / 3)) >> 16);
}

Grid::Grid(const Config& c) : cfg(c) {
    if (cfg.nx < 1) cfg.nx = 1;
    if (cfg.ny < 1) cfg.ny = 1;
    if (cfg.tileSize < 1) cfg.tileSize = 1;
    if (cfg.cellMm < 1) cfg.cellMm = 1;
    tilesX = (cfg.nx + cfg.tileSize - 1) / cfg.tileSize;
    tilesY = (cfg.ny + cfg.tileSize - 1) / cfg.tileSize;
    size_t cols = (size_t)cfg.nx * cfg.ny;
    size_t fx = (size_t)(cfg.nx + 1) * cfg.ny, fy = (size_t)cfg.nx * (cfg.ny + 1);
    b.assign(cols, 0);
    h.assign(cols, 0);
    outSum.assign(cols, 0);
    fed.assign(cols, 0);
    filmRowPend.assign((size_t)cfg.ny, 0);   // (#5348) sized here, not at the first step: copyFrom writes it before any step
    qx.assign(fx, 0); ux.assign(fx, 0); tx.assign(fx, 0);
    qy.assign(fy, 0); uy.assign(fy, 0); ty.assign(fy, 0);
    rx.assign(fx, 0); ry.assign(fy, 0);
    int tiles = tilesX * tilesY;
    slotFaces = (size_t)2 * cfg.tileSize * (cfg.tileSize + 1);
    procSlot.assign(tiles, 0);
    active.assign(tiles, 1);                       // the first substep looks at everything
    tileSpeed.assign(tiles, 0);
    tileLeft.assign(tiles, 0);
    tileChg.assign(tiles, 0);
    hbX = (cfg.nx + kHashBlock - 1) / kHashBlock;
    hbY = (cfg.ny + kHashBlock - 1) / kHashBlock;
    blockHash.assign((size_t)hbX * hbY, 0);
    blockDirty.assign((size_t)hbX * hbY, 1);       // no block hashed yet
    blockChg.assign((size_t)hbX * hbY, 1);         // (#4901) nothing read yet
    dirtyBlocks.resize((size_t)hbX * hbY);
    for (int bl = 0; bl < hbX * hbY; ++bl) dirtyBlocks[bl] = bl;
    (void)Cbrts();                                 // build the table before any worker thread can race to it
}

void Grid::wake(int i, int j) {
    active[tileOf(i, j)] = 1;
    fed[idx(i, j)] |= kSupplied;                   // (#4903) and is no film left alone
    dirtyCol(i, j);                                // every edit wakes what it touched (#4908: and its hash block)
}

void Grid::dirtyCol(int i, int j) {
    const int bl = (j / kHashBlock) * hbX + i / kHashBlock;
    if (!blockDirty[bl]) { blockDirty[bl] = 1; dirtyBlocks.push_back(bl); }
    blockChg[bl] = 1;
    hashOk = false;
}

void Grid::takeChangedBlocks(std::vector<uint8_t>& out) {
    out = blockChg;
    std::fill(blockChg.begin(), blockChg.end(), 0);
}

// A tile's state (its columns' depths, its owned faces) lies in the blocks its columns overlap: an owned face's block is
// its column's (the east / north edge faces: the last column's), as the tile's.
void Grid::dirtyTile(int t) {
    const int x0 = (t % tilesX) * cfg.tileSize, y0 = (t / tilesX) * cfg.tileSize;
    const int x1 = std::min(cfg.nx, x0 + cfg.tileSize), y1 = std::min(cfg.ny, y0 + cfg.tileSize);
    for (int by = y0 / kHashBlock; by <= (y1 - 1) / kHashBlock; ++by)
        for (int bx = x0 / kHashBlock; bx <= (x1 - 1) / kHashBlock; ++bx)
            dirtyCol(bx * kHashBlock, by * kHashBlock);
}

void Grid::setBedUm(int i, int j, int32_t bedUm) {
    b[idx(i, j)] = bedUm;
    const size_t x = (size_t)j * (cfg.nx + 1) + i, y = idx(i, j);
    rx[x] = rx[x + 1] = ry[y] = ry[y + cfg.nx] = 0;    // (#5365) other faces now: nothing is left over from before
    wake(i, j);
}

void Grid::setLidUm(int i, int j, int32_t lidUm) {
    if (lidUm == this->lidUm(i, j)) return;
    if (lid.empty()) {
        lid.assign(h.size(), kNoLidUm);
        inSum.assign(h.size(), 0);
        roofT.assign(active.size(), 0);
    }
    lid[idx(i, j)] = lidUm;
    // the faces of the column: its tile's, and its east and north neighbours' tiles own two of them
    roofT[tileOf(i, j)] = roofT[tileOf(std::min(i + 1, cfg.nx - 1), j)] = roofT[tileOf(i, std::min(j + 1, cfg.ny - 1))] = 1;
    wake(i, j);
}

// ---- (#6092) cut columns ----

namespace {
// Of 16: the narrowest line across the open part on the way from side s to the column's middle, where it widens again behind it (a
// part that tapers off is no throat); 16 if there is none.
int Throat(const Cut& c, int s) {
    int line[kCutN];
    for (int k = 0; k < kCutN; ++k) {
        const int a = s == East || s == North ? kCutN - 1 - k : k;
        line[k] = 0;
        if (s == South || s == North) line[k] = __builtin_popcount(c.mask[a]);
        else for (uint16_t row : c.mask) line[k] += (row >> a) & 1;
    }
    int w = kCutN;
    for (int k = 0; k < kCutN / 2; ++k)
        if (line[k] > 0 && *std::max_element(line + k + 1, line + kCutN) > line[k]) w = std::min(w, line[k]);
    return w;
}
// w (0.7 + 0.3 w) for w = n / 16, of 4096. GUESS, fitted in the model of #6092 to gaps of 0.5 to 2 m
constexpr int Contracted(int n) { return n * (112 + 3 * n) * 8 / 5; }
static_assert(Contracted(kCutN) == 4096);
// The normal of the parts' side over the open part, from the samples along it: |x| and |y|, any scale; 0, 0: none
void Normal(const Cut& c, int64_t n[2]) {
    int64_t x = 0, y = 0;
    for (int k = 0; k < kCutN; ++k) {
        x += (c.mask[k] >> (kCutN - 1) & 1) - (c.mask[k] & 1);
        y += (c.mask[kCutN - 1] >> k & 1) - (c.mask[0] >> k & 1);
    }
    n[0] = Abs64(x); n[1] = Abs64(y);
}
int OwnWidth(const Cut& c, int s) { return std::min(__builtin_popcount(c.edge[s]), Throat(c, s)); }
} // namespace

void Grid::setCut(int i, int j, const Cut& cut) {
    if (cut == this->cut(i, j)) return;
    if (cutTop.empty()) {
        cutTop.assign(h.size(), INT32_MIN);
        cutShare.assign(h.size(), 256);
        cutX.assign(ux.size(), {});
        cutY.assign(uy.size(), {});
        cutT.assign(active.size(), 0);
    }
    const size_t k = idx(i, j);
    cutTop[k] = cut.topUm;
    cutShare[k] = 256;
    if (cut.topUm == INT32_MIN) cuts.erase(k);
    else {
        cuts[k] = cut;
        int n = 0, widest = 0;
        for (uint16_t row : cut.mask) n += __builtin_popcount(row);
        for (int s = 0; s < 4; ++s) widest = std::max(widest, Contracted(OwnWidth(cut, s)));
        cutShare[k] = (uint16_t)std::min(256, std::max({ n, 64, (widest + 31) / 32 }));   // widest / 4096 / 2 * 256
    }
    cutWidths(i, j);
    // the faces of the column: its tile's, and its east and north neighbours' tiles own two of them
    cutT[tileOf(i, j)] = cutT[tileOf(std::min(i + 1, cfg.nx - 1), j)] = cutT[tileOf(i, std::min(j + 1, cfg.ny - 1))] = 1;
    const size_t x = (size_t)j * (cfg.nx + 1) + i;
    rx[x] = rx[x + 1] = ry[k] = ry[k + cfg.nx] = 0;    // other faces now, as in setBedUm
    wake(i, j);
    const int t = tileOf(i, j);
    tileSpeed[t] = std::max(tileSpeed[t], waveUmS(k, h[k]));
}

void Grid::cutWidths(int i, int j) {
    auto face = [&](FaceWidth& w, int ai, int aj, int ci, int cj, int sa, int sc) {   // a's side sa is c's side sc
        w = {};
        if (ai < 0 || aj < 0 || ci >= cfg.nx || cj >= cfg.ny) return;
        const auto a = cuts.find(idx(ai, aj)), c = cuts.find(idx(ci, cj));
        const bool ha = a != cuts.end(), hc = c != cuts.end();
        if (!ha && !hc) return;
        const int wa = ha ? OwnWidth(a->second, sa) : kCutN, wc = hc ? OwnWidth(c->second, sc) : kCutN;
        w.one = (uint16_t)Contracted(!hc || (ha && a->second.topUm >= c->second.topUm) ? wa : wc);
        w.both = w.one;
        int64_t part = 0, of = 0;
        for (const auto& it : { a, c }) {
            if (it == cuts.end()) continue;
            int64_t m[2];
            Normal(it->second, m);
            const int64_t len = (int64_t)ISqrt((uint64_t)(m[0] * m[0] + m[1] * m[1]) << 20);     // 1024 times the length
            if (len > 0) { part += m[sa == East ? 0 : 1] * 1024 * 4096 / len; ++of; }
        }
        if (of > 0) w.crest = (uint16_t)std::max<int64_t>(1, std::min<int64_t>(4096, part / of));
        if (ha && hc) w.both = (uint16_t)Contracted(std::min({ wa, wc, __builtin_popcount(a->second.edge[sa] & c->second.edge[sc]) }));
    };
    const size_t x = (size_t)j * (cfg.nx + 1) + i, y = idx(i, j);
    face(cutX[x], i - 1, j, i, j, East, West);
    face(cutX[x + 1], i, j, i + 1, j, East, West);
    face(cutY[y], i, j - 1, i, j, North, South);
    face(cutY[y + cfg.nx], i, j, i, j + 1, North, South);
}

bool Grid::cutFace(const FaceWidth& w, size_t a, size_t c, CutFace& f) const {
    if (!isCut(a) && !isCut(c)) return false;
    f = { std::max(b[a], b[c]), std::min(cutTop[a], cutTop[c]), std::max(cutTop[a], cutTop[c]), w.both, w.one, 0, 0 };
    const int64_t ground = f.bed;
    if (f.w0 == 0) f.bed = std::max(f.bed, f.t0);
    if (f.w1 == 0) f.bed = std::max(f.bed, f.t1);
    if (f.bed > ground) f.crest = w.crest;
    const int s = std::min(cutShare[a], cutShare[c]);
    f.same = (256 + s - 1) / s;
    return true;
}

bool Grid::openFace(int axis, int i, int j, int64_t levelUm, int64_t& sillUm, uint16_t& open) const {
    const int ai = axis == 0 ? i - 1 : i, aj = axis == 0 ? j : j - 1;
    if (ai < 0 || aj < 0 || i >= cfg.nx || j >= cfg.ny) return false;
    const size_t a = idx(ai, aj), c = idx(i, j);
    CutFace f;
    if (!cutFace(axis == 0 ? cutX[(size_t)j * (cfg.nx + 1) + i] : cutY[c], a, c, f)) return false;
    sillUm = f.bed;
    const uint16_t ea = isCut(a) ? cuts.at(a).edge[axis == 0 ? East : North] : 0xffff, ec = isCut(c) ? cuts.at(c).edge[axis == 0 ? West : South] : 0xffff;
    open = levelUm > f.t1 ? 0xffff : levelUm > f.t0 ? (cutTop[a] >= cutTop[c] ? ea : ec) : (uint16_t)(ea & ec);
    if (!open) open = 0xffff;
    return true;
}

int64_t Grid::CutFace::capped(int64_t q, int64_t up, int64_t down) const {
    if (crest == 0) return q;
    const int64_t H = std::max<int64_t>(0, up - bed), s = H > 0 ? std::max<int64_t>(0, down - bed) * 1000 / H : 0;
    if (s >= 1000) return q;
    const int64_t most = 17 * H * (int64_t)ISqrt((uint64_t)H * 1000000) / 10000 / 4096 * crest * 1000 / (1000 - s * s / 1000);
    return std::max(-most, std::min(most, q));
}

int64_t Grid::waveUmS(size_t k, int64_t d) const {
    if (isCut(k)) d = 2 * (d + levelUm(k) - b[k] - h[k]);     // its true depth, and the wave sqrt(2) times faster
    return (int64_t)ISqrt((uint64_t)(9810000ll * d));
}

void Grid::setDepthUm(int i, int j, int32_t depthUm) {
    if (depthUm < 0) depthUm = 0;
    size_t k = idx(i, j);
    led.edits += (int64_t)depthUm - h[k];
    h[k] = depthUm;
    wake(i, j);
    // an edit can make a column deeper than anything the CFL cache has seen: raise the cache now (only ever up; the
    // next substep's column pass recomputes it exactly)
    int t = tileOf(i, j);
    tileSpeed[t] = std::max<int64_t>(tileSpeed[t], waveUmS(k, depthUm));
}

void Grid::fillToLevelUm(int64_t surfaceUm) {
    for (int j = 0; j < cfg.ny; ++j)
        for (int i = 0; i < cfg.nx; ++i) {
            int64_t d = volumeAt(idx(i, j), surfaceUm);
            setDepthUm(i, j, (int32_t)std::max<int64_t>(0, std::min<int64_t>(d, INT32_MAX)));
        }
}

void Grid::clearFlow() {
    for (auto* v : { &ux, &uy, &qx, &qy }) std::fill(v->begin(), v->end(), 0);
    std::fill(tx.begin(), tx.end(), 0); std::fill(ty.begin(), ty.end(), 0);
    std::fill(rx.begin(), rx.end(), 0); std::fill(ry.begin(), ry.end(), 0);
    std::fill(active.begin(), active.end(), 1);
    for (int t = 0; t < tilesX * tilesY; ++t) dirtyTile(t);
}

void Grid::setSourceMm3s(int i, int j, int64_t rateMm3s) {
    int64_t col = (int64_t)idx(i, j);
    auto it = std::lower_bound(sources.begin(), sources.end(), col,
                               [](const Source& s, int64_t c) { return s.col < c; });
    if (it != sources.end() && it->col == col) {
        if (rateMm3s == 0) sources.erase(it);
        else it->rateMm3s = rateMm3s;
    } else if (rateMm3s != 0) {
        sources.insert(it, Source{ col, rateMm3s, 0 });
    }
    wake(i, j);
}

void Grid::exchangeSeamUm(int i, int j, int64_t deltaUm) {
    if (deltaUm == 0) return;
    size_t k = idx(i, j);
    int64_t d = std::max<int64_t>(0, std::min<int64_t>(INT32_MAX, (int64_t)h[k] + deltaUm));
    led.seam += d - h[k];
    h[k] = (int32_t)d;
    wake(i, j);
    int t = tileOf(i, j);                          // as setDepthUm: keep the CFL cache at or above the truth
    tileSpeed[t] = std::max<int64_t>(tileSpeed[t], waveUmS(k, d));
}

void Grid::setFaceVelE9(int axis, int i, int j, int64_t vE9) {
    if (axis == 0) {
        if (i < 0 || i > cfg.nx || j < 0 || j >= cfg.ny) return;
        ux[(size_t)j * (cfg.nx + 1) + i] = vE9;
        rx[(size_t)j * (cfg.nx + 1) + i] = 0;
        wake(std::min(i, cfg.nx - 1), j);
    } else {
        if (i < 0 || i >= cfg.nx || j < 0 || j > cfg.ny) return;
        uy[(size_t)j * cfg.nx + i] = vE9;
        ry[(size_t)j * cfg.nx + i] = 0;
        wake(i, std::min(j, cfg.ny - 1));
    }
    int t = tileOf(std::min(i, cfg.nx - 1), std::min(j, cfg.ny - 1)); // the CFL cache sees the new speed at once
    tileSpeed[t] = std::max<int64_t>(tileSpeed[t], (vE9 < 0 ? -vE9 : vE9) / 1000);
}

bool Grid::absorb(const Grid& o, int di, int dj) {
    const int S = cfg.tileSize;
    if (o.cfg.tileSize != S || di < 0 || dj < 0 || di % S || dj % S || di + o.cfg.nx > cfg.nx || dj + o.cfg.ny > cfg.ny) return false;
    copyFrom(o, 0, 0, o.cfg.nx, o.cfg.ny, di, dj);
    return true;
}

bool Grid::stillColumn(int i, int j) const {
    const size_t x = (size_t)j * (cfg.nx + 1) + i, y = idx(i, j), n = y + cfg.nx;   // west, south and north face; east: x + 1
    return h[y] == 0 && (ux[x] | qx[x] | ux[x + 1] | qx[x + 1] | uy[y] | qy[y] | uy[n] | qy[n]) == 0;
}

bool Grid::still() const {
    if (!sources.empty()) return false;
    for (int j = 0; j < cfg.ny; ++j)
        for (int i = 0; i < cfg.nx; ++i)
            if (!stillColumn(i, j)) return false;
    return true;
}

bool Grid::crop(const Grid& o, int x0, int y0) {
    const int S = cfg.tileSize, x1 = x0 + cfg.nx, y1 = y0 + cfg.ny;
    if (o.cfg.tileSize != S || x0 < 0 || y0 < 0 || x0 % S || y0 % S || x1 > o.cfg.nx || y1 > o.cfg.ny) return false;
    for (int s = 0; s < 4; ++s)
        if (cfg.spongeCols[s] || o.cfg.spongeCols[s]) return false;
    auto in = [&](int i, int j) { return i >= x0 && i < x1 && j >= y0 && j < y1; };
    for (const Source& s : o.sources)
        if (!in((int)(s.col % o.cfg.nx), (int)(s.col / o.cfg.nx))) return false;
    for (int j = 0; j < o.cfg.ny; ++j)
        for (int i = 0; i < o.cfg.nx; ++i)
            if (!in(i, j) && !o.stillColumn(i, j)) return false;
    copyFrom(o, x0, y0, cfg.nx, cfg.ny, 0, 0);
    return true;
}

void Grid::copyFrom(const Grid& o, int si, int sj, int w, int d, int di, int dj) {
    const int onx = o.cfg.nx, nx = cfg.nx, S = cfg.tileSize;
    for (int j = 0; j < d; ++j)
        for (int i = 0; i < w; ++i) {
            const size_t k = idx(i + di, j + dj), a = o.idx(i + si, j + sj);
            b[k] = o.b[a];
            h[k] = o.h[a];
            setLidUm(i + di, j + dj, o.lid.empty() ? kNoLidUm : o.lid[a]);
            setCut(i + di, j + dj, o.cut(i + si, j + sj));
            wake(i + di, j + dj);
            fed[k] = (o.fed[a] & 7) | (fed[k] & kFilmPend);     // (#4903) a copy feeds nothing; (#5348) a mark already on the column stays, so a flag without a mark is never left behind
            if (h[k] > 0 && h[k] < kFilmDryUm) fed[k] |= kFilmPend;   // the copy's films are marked, as the scan would
            if (fed[k] & kFilmPend) filmRowPend[(size_t)(j + dj)] = 1;
        }
    for (int j = 0; j < d; ++j)
        for (int i = 0; i <= w; ++i) {
            const size_t k = (size_t)(j + dj) * (nx + 1) + i + di, a = (size_t)(j + sj) * (onx + 1) + i + si;
            ux[k] = o.ux[a]; qx[k] = o.qx[a]; rx[k] = o.rx[a];
        }
    for (int j = 0; j <= d; ++j)
        for (int i = 0; i < w; ++i) {
            const size_t k = (size_t)(j + dj) * nx + i + di, a = (size_t)(j + sj) * onx + i + si;
            uy[k] = o.uy[a]; qy[k] = o.qy[a]; ry[k] = o.ry[a];
        }
    // the copy's east and north edge faces are the west / south faces of the columns past it (their hash blocks)
    for (int j = 0; j < d; ++j) dirtyCol(std::min(w + di, nx - 1), j + dj);
    for (int i = 0; i < w; ++i) dirtyCol(i + di, std::min(d + dj, cfg.ny - 1));
    for (const Source& s : o.sources) {
        const int i = (int)(s.col % onx) - si, j = (int)(s.col / onx) - sj;
        if (i < 0 || j < 0 || i >= w || j >= d) continue;    // crop refuses these
        const int64_t col = (int64_t)idx(i + di, j + dj);
        auto it = std::lower_bound(sources.begin(), sources.end(), col, [](const Source& q, int64_t c) { return q.col < c; });
        if (it != sources.end() && it->col == col) *it = Source{ col, s.rateMm3s, s.accMm3Us };
        else sources.insert(it, Source{ col, s.rateMm3s, s.accMm3Us });
    }
    for (int y = 0; y * S < d; ++y)
        for (int x = 0; x * S < w; ++x) {
            const int nt = (y + dj / S) * tilesX + x + di / S;
            tileSpeed[nt] = std::max(tileSpeed[nt], o.tileSpeed[(y + sj / S) * o.tilesX + x + si / S]);
            active[nt] = 1;
        }
    led.edits += o.led.edits; led.sourced += o.led.sourced; led.sunk += o.led.sunk; led.leftEdges += o.led.leftEdges;
    led.seam += o.led.seam; led.spongeIn += o.led.spongeIn; led.spongeOut += o.led.spongeOut;
    led.evaporated += o.led.evaporated;
    filmUs = std::max(filmUs, o.filmUs);           // (#4903) the same in all of Sites' grids (startFilmClock)
    nSub = std::max(nSub, o.nSub);
    simUs = std::max(simUs, o.simUs);
}

void Grid::addSeamMomentum(int i, int j, int64_t momX, int64_t momY, int64_t outUm) {
    const size_t k = idx(i, j);
    const int64_t d = h[k], surf = levelUm(k), vmax = (int64_t)cfg.maxSpeedMmS * 1000000;
    if (d <= cfg.wetEpsUm) return;
    // is the face toward neighbour (ni, nj) open: inside the grid (or an open edge) and below this column's surface
    auto open = [&](int ni, int nj, Side side) {
        if (ni < 0 || nj < 0 || ni >= cfg.nx || nj >= cfg.ny) return cfg.edge[side] != Edge::Wall;
        return std::max(b[k], b[idx(ni, nj)]) < surf;
    };
    // A face's momentum control volume holds half of each column beside it, so M is shared between the open faces:
    // both get M / (2 h), one open face takes all of it, M / h. (Raising the column's mean velocity by M / h, i.e.
    // 2 M / h on a single open face, double-counted against the faces' upwind advection: at E's pool outflow the seam
    // column sat 11 mm under its downstream neighbours, the pressure that held back the extra momentum, #4176.)
    // (#4176 S0) Each face takes M - outUm * u: the water that arrived already sits in the column at the face's own
    // velocity u, so only its velocity over u is new momentum. Adding all of M counted outUm * u twice: a face already
    // running away from the box gained more, and scene E's pool turned into a jet down its middle and a return along
    // its banks, fed through the box (q 1-2 m^2/s against the 0.25 through-flow; the seam 12.5 mm over its gate).
    // (#5942) Past a shut side the solver takes half of the velocity out of what leaves by the open face: the water behind it
    // stands still there, for all the solver knows. The box's did not, so with Config::seamKeepsHead that comes back. Without
    // it a river stood 0.13 m too high (at 1.8 m/s) in the first column past a box, and so all through the box.
    auto push = [&](int64_t mom, int64_t& lo, int64_t& hi, bool oLo, bool oHi) {
        if ((mom == 0 && outUm == 0) || (!oLo && !oHi)) return;
        const i128 dd = (i128)d * (oLo && oHi ? 2 : 1);
        auto add = [&](int64_t& u) {                              // rounded half away from zero (mirror symmetric)
            const int64_t away = !cfg.seamKeepsHead || (oLo && oHi) ? 0 : oHi ? std::max<int64_t>(0, u - lo) : std::min<int64_t>(0, u - hi);
            const i128 n = (i128)mom - (i128)outUm * u + (i128)outUm * away / 2;
            const int64_t du = (int64_t)(n >= 0 ? (n + dd / 2) / dd : -((-n + dd / 2) / dd));
            u = std::max(-vmax, std::min(vmax, u + du));
        };
        if (oLo) add(lo);
        if (oHi) add(hi);
    };
    const size_t sx = (size_t)cfg.nx + 1;
    push(momX, ux[(size_t)j * sx + i], ux[(size_t)j * sx + i + 1], open(i - 1, j, West), open(i + 1, j, East));
    push(momY, uy[(size_t)j * cfg.nx + i], uy[(size_t)(j + 1) * cfg.nx + i], open(i, j - 1, South), open(i, j + 1, North));
    wake(i, j);
    dirtyCol(std::min(i + 1, cfg.nx - 1), j);     // (#4908) the east and north faces may be in other blocks
    dirtyCol(i, std::min(j + 1, cfg.ny - 1));
}

// ---- Reads ----

int32_t Grid::velXMmS(int i, int j) const {
    int32_t d = h[idx(i, j)];
    if (d <= cfg.wetEpsUm) return 0;
    // q (1e-9 m^2/s) / h (1e-6 m) = 1e-3 m/s: mm/s directly; mean of the two faces
    return (int32_t)((qxE9(i, j) + qxE9(i + 1, j)) / (2 * (int64_t)d));
}

int32_t Grid::velYMmS(int i, int j) const {
    int32_t d = h[idx(i, j)];
    if (d <= cfg.wetEpsUm) return 0;
    return (int32_t)((qyE9(i, j) + qyE9(i, j + 1)) / (2 * (int64_t)d));
}

int32_t Grid::speedMmS(int i, int j) const {
    int64_t u = velXMmS(i, j), v = velYMmS(i, j);
    return (int32_t)ISqrt((uint64_t)(u * u + v * v));
}

int64_t Grid::totalUm() const {
    int64_t s = 0;
    for (int32_t d : h) s += d;
    return s;
}

namespace {
// FNV-1a style over 64-bit words with an xor-shift (the mix every S0 hash uses)
inline void HashMix(uint64_t& x, uint64_t v) { x ^= v; x *= 0x100000001b3ull; x ^= x >> 29; }
constexpr uint64_t kHashSeed = 0xcbf29ce484222325ull;
constexpr int kParallelHashBlocks = 8;  // fewer dirty blocks than this are hashed on the calling thread
} // namespace

// (#4908) One block: its columns' depths, then its x faces, then its y faces, each in row order. The block owns the faces
// a tile would (the west / south faces of its columns, the edge faces on the grid's east / north side).
uint64_t Grid::hashBlock(int bl) const {
    const int nx = cfg.nx, ny = cfg.ny;
    const int x0 = (bl % hbX) * kHashBlock, y0 = (bl / hbX) * kHashBlock;
    const int x1 = std::min(nx, x0 + kHashBlock), y1 = std::min(ny, y0 + kHashBlock);
    const int fx1 = x1 == nx ? x1 + 1 : x1, fy1 = y1 == ny ? y1 + 1 : y1;
    uint64_t x = kHashSeed;
    for (int j = y0; j < y1; ++j)
        for (int i = x0; i < x1; ++i) HashMix(x, (uint64_t)(uint32_t)h[idx(i, j)]);
    for (int j = y0; j < y1; ++j)
        for (int i = x0; i < fx1; ++i) HashMix(x, (uint64_t)ux[(size_t)j * (nx + 1) + i]);
    for (int j = y0; j < fy1; ++j)
        for (int i = x0; i < x1; ++i) HashMix(x, (uint64_t)uy[(size_t)j * nx + i]);
    return x;
}

uint64_t Grid::foldBlocks(const std::vector<uint64_t>& bh) const {
    uint64_t x = kHashSeed;
    for (uint64_t v : bh) HashMix(x, v);
    for (const SpongeCol& c : sponge) { HashMix(x, (uint64_t)c.hRef); HashMix(x, (uint64_t)c.uxRef); HashMix(x, (uint64_t)c.uyRef); }
    return x;
}

// (#4908) The hashed state changes only in the tiles a substep changed (see tileChg), in the sources' and the sponge's
// columns and the sponge's means, and through the edits; each marks its blocks dirty (and drops the memo). Each dirty
// block is hashed on its own, so the pool's split changes nothing; the fold is in block order on the calling thread.
uint64_t Grid::stateHash() const {
    if (hashOk) return hashMemo;
    const int n = (int)dirtyBlocks.size();
    const int threads = jobs ? (int)jobs->threadCount() + 1 : 1;
    if (threads > 1 && n >= kParallelHashBlocks) {
        const int parts = std::min(threads, n);
        ParallelParts(*jobs, parts, [&](int p) {
            const int a = (int)((int64_t)n * p / parts), e = (int)((int64_t)n * (p + 1) / parts);
            for (int k = a; k < e; ++k) blockHash[dirtyBlocks[k]] = hashBlock(dirtyBlocks[k]);
        }, 0.0f, JobTag::Fluid);
    } else {
        for (int bl : dirtyBlocks) blockHash[bl] = hashBlock(bl);
    }
    for (int bl : dirtyBlocks) {
        blockDirty[bl] = 0;
        const int w = std::min(cfg.nx - (bl % hbX) * kHashBlock, kHashBlock);
        const int r = std::min(cfg.ny - (bl / hbX) * kHashBlock, kHashBlock);
        const bool east = (bl % hbX) == hbX - 1, north = (bl / hbX) == hbY - 1;
        hashWordsN += (int64_t)w * r + (int64_t)(w + (east ? 1 : 0)) * r + (int64_t)w * (r + (north ? 1 : 0));
    }
    hashBlocksN += n;
    hashWordsN += 3 * (int64_t)sponge.size();
    dirtyBlocks.clear();
    hashMemo = foldBlocks(blockHash);
    hashOk = true;
    return hashMemo;
}

uint64_t Grid::stateHashFull() const {
    std::vector<uint64_t> bh((size_t)hbX * hbY);
    for (int bl = 0; bl < hbX * hbY; ++bl) bh[bl] = hashBlock(bl);
    return foldBlocks(bh);
}

int Grid::awakeTiles() const {
    int n = 0;
    for (uint8_t a : active) n += a ? 1 : 0;
    return n;
}

int64_t Grid::maxWaveSpeedUmS() const {
    int64_t m = 0;
    for (int64_t s : tileSpeed) m = std::max(m, s);
    return m;
}

// ---- Stepping ----

void StepProf::add(const StepProf& o) {
    steps += o.steps; substeps += o.substeps; forkJoins += o.forkJoins; partsRun += o.partsRun;
    tilesProc += o.tilesProc; threadsUsed += o.threadsUsed;
    for (int k = 0; k < 5; ++k) {
        wallNs[k] += o.wallNs[k]; busyNs[k] += o.busyNs[k]; maxPartNs[k] += o.maxPartNs[k];
        startLagNs[k] += o.startLagNs[k]; joinNs[k] += o.joinNs[k];
    }
    buildNs += o.buildNs; ledgerNs += o.ledgerNs; cflNs += o.cflNs; stepNs += o.stepNs;
}

int Grid::step(int64_t dtUs) {
    const int64_t tStep = prof ? NowNs() : 0;
    int n = 0;
    int64_t rem = dtUs;
    while (rem > 0 && n < 100000) {
        const int64_t tC = prof ? NowNs() : 0;
        int64_t s = maxWaveSpeedUmS();
        if (prof) prof->cflNs += NowNs() - tC;
        int64_t lim = cfg.maxSubstepUs;
        if (s > 0) lim = std::min<int64_t>(lim, (int64_t)cfg.cflPermille * cfg.cellMm * 1000000ll / s);
        if (lim < 1) lim = 1;
        int64_t parts = (rem + lim - 1) / lim;     // equal substeps over what is left
        int64_t d = (rem + parts - 1) / parts;
        substep(d);
        rem -= d;
        ++n;
    }
    if (prof) { prof->stepNs += NowNs() - tStep; ++prof->steps; }
    return n;
}

void Grid::buildProcessedList() {
    proc.clear();
    if (!cfg.sleep) {
        for (int t = 0; t < tilesX * tilesY; ++t) proc.push_back(t);
        return;
    }
    for (int ty0 = 0; ty0 < tilesY; ++ty0)
        for (int tx0 = 0; tx0 < tilesX; ++tx0) {
            bool on = false;
            for (int dy = -1; dy <= 1 && !on; ++dy)
                for (int dx = -1; dx <= 1 && !on; ++dx) {
                    int a = tx0 + dx, c = ty0 + dy;
                    if (a >= 0 && a < tilesX && c >= 0 && c < tilesY && active[c * tilesX + a]) on = true;
                }
            if (on) proc.push_back(ty0 * tilesX + tx0);
        }
}

// (#4176 e) One job per thread (the pool's workers and the caller), each pulling chunks of the tile list from a shared
// counter until it is empty. Pass d made threads * 4 + 4 fixed parts, each a job submitted under the pool's mutex: 36
// submits a pass on 8 threads, and the fixed split by tile count left the threads with the wet tiles behind (the longest
// part was 2.4x the mean in the momentum pass). Which thread runs a tile changes nothing: each tile writes its own data.
// A pass of fewer than kSerialTiles tiles runs on the calling thread: its fork-join cost more than it saved.
template <class F> void Grid::forParts(int pass, F&& perTile) {
    constexpr int kSerialTiles = 4;
    const int n = (int)proc.size();
    if (n == 0) return;
    const int threads = jobs ? (int)jobs->threadCount() + 1 : 1;
    const int64_t t0 = prof ? NowNs() : 0;
    if (threads <= 1 || (n < kSerialTiles && !cfg.fixedParts)) {
        for (int t : proc) perTile(t);
        if (prof) {
            const int64_t w = NowNs() - t0;
            prof->wallNs[pass] += w; prof->busyNs[pass] += w; prof->maxPartNs[pass] += w;
            prof->partsRun += 1; prof->threadsUsed += 1;
        }
        return;
    }
    // pass d (fixedParts): threads * 4 + 4 parts of n / parts tiles, one job each
    const int jobsN = cfg.fixedParts ? std::min(n, (threads - 1) * 4 + 4) : std::min(threads, n);
    const int chunk = cfg.fixedParts ? 0 : std::max(1, n / (threads * 4)); // about 4 grabs a thread: evens out the wet tiles
    std::atomic<int> next{ 0 };
    if (prof) partT.assign((size_t)jobsN * 3, 0);
    ParallelParts(*jobs, jobsN, [&](int p) {
        const int64_t s0 = prof ? NowNs() : 0;
        if (chunk == 0) {
            const int a = (int)((int64_t)n * p / jobsN), e = (int)((int64_t)n * (p + 1) / jobsN);
            for (int k = a; k < e; ++k) perTile(proc[k]);
        } else {
            for (int a; (a = next.fetch_add(chunk, std::memory_order_relaxed)) < n;) {
                const int e = std::min(n, a + chunk);
                for (int k = a; k < e; ++k) perTile(proc[k]);
            }
        }
        if (prof) {
            partT[(size_t)p * 3] = s0 - t0;
            partT[(size_t)p * 3 + 1] = NowNs() - t0;
            partT[(size_t)p * 3 + 2] = (int64_t)std::hash<std::thread::id>{}(std::this_thread::get_id());
        }
    }, 0.0f, JobTag::Fluid);
    if (!prof) return;
    const int64_t w = NowNs() - t0;
    int64_t busy = 0, mx = 0, first = INT64_MAX, last = 0;
    std::vector<int64_t> tids;
    for (int p = 0; p < jobsN; ++p) {
        const int64_t s0 = partT[(size_t)p * 3], e0 = partT[(size_t)p * 3 + 1];
        busy += e0 - s0; mx = std::max(mx, e0 - s0); first = std::min(first, s0); last = std::max(last, e0);
        if (std::find(tids.begin(), tids.end(), partT[(size_t)p * 3 + 2]) == tids.end()) tids.push_back(partT[(size_t)p * 3 + 2]);
    }
    prof->wallNs[pass] += w; prof->busyNs[pass] += busy; prof->maxPartNs[pass] += mx;
    prof->startLagNs[pass] += first; prof->joinNs[pass] += w - last;
    prof->forkJoins += 1; prof->partsRun += jobsN; prof->threadsUsed += (int64_t)tids.size();
}

void StepGrids(Grid* const* g, int n, int64_t dtUs, JobSystem* js) {
    if (!js || n <= 1) {
        for (int k = 0; k < n; ++k) g[k]->step(dtUs);
        return;
    }
    ParallelParts(*js, n, [&](int k) { g[k]->step(dtUs); }, 0.0f, JobTag::Fluid);
}

int64_t RiverBed::MixE4(int64_t riverE4, int64_t ownE4, int64_t fullUm, int64_t hUm) {
    if (riverE4 <= ownE4 || fullUm <= 0) return ownE4;
    if (hUm <= fullUm) return riverE4;
    auto pow53 = [](int64_t h) { const i128 c = CbrtE4(h); return c * c * h; };
    const i128 low = pow53(fullUm), all = pow53(hUm);
    return (int64_t)DivI128(all * riverE4 * ownE4, low * ownE4 + (all - low) * riverE4);
}

void Grid::substep(int64_t dtUs) {
    if (dtUs <= 0) return;
    curDtUs = dtUs;
    if (!spongeInit) initSponge();
    const int64_t dx = cfg.cellMm;
    // Pressure: du(1e-9 m/s) = -g (hE* - hW*) / dx dt = -(981/100) dH(um) 1e-6 / (dx_mm 1e-3) dt_us 1e-6 * 1e9
    //         = -981 dH dt / (100 dx)
    kPress = (((i128)981 * dtUs) << kScale) / ((i128)100 * dx);
    // Transfer: T(um) = q(E9) 1e-9 dt 1e-6 / (dx 1e-3) * 1e6 = q dt / (1e6 dx)
    kT = ((i128)dtUs << kScale) / ((i128)1000000 * dx);
    qFed = std::max<int64_t>(1, (int64_t)cfg.filmFedNmPerS * dx / 1000);
    kFric = 981ll * dtUs * cfg.manningE4 * cfg.manningE4;

    const int64_t tB = prof ? NowNs() : 0;
    buildProcessedList();
    // (#4903) a scratch slot per processed tile (see fnew); its old contents are never read (the momentum pass writes every
    // face of its slot before the transfer pass reads it)
    const size_t need = proc.size() * slotFaces;
    if (need > fnew.size() || need * 4 < fnew.size()) std::vector<FaceNew>(need).swap(fnew);
    for (size_t k = 0; k < proc.size(); ++k) procSlot[proc[k]] = (int32_t)k;
    if (!sponge.empty()) hashOk = false;           // (#4908) its running means move every substep (see stateHash)
    if (prof) { prof->buildNs += NowNs() - tB; prof->tilesProc += (int64_t)proc.size(); ++prof->substeps; }
    forParts(0, [this](int t) { passVelocity(t); });
    forParts(1, [this](int t) { passMomentum(t); });
    forParts(2, [this](int t) { passOutflow(t); });
    forParts(3, [this](int t) { passTransfer(t); });
    forParts(4, [this](int t) { passColumns(t); });
    for (int t : proc)                             // (#4908) the tiles whose state may have changed: their hash blocks
        if (tileChg[t]) { tileChg[t] = 0; dirtyTile(t); }
    const int64_t tL = prof ? NowNs() : 0;
    for (int t : proc) { led.leftEdges += tileLeft[t]; tileLeft[t] = 0; }
    applySources();
    applySponge();
    dryFilms();
    if (prof) prof->ledgerNs += NowNs() - tL;
    ++nSub;
    simUs += dtUs;
}

// Tile bounds helper: columns [x0, x1) x [y0, y1); a tile owns the west/south faces of its columns, and the grid's
// east/north boundary faces when it touches them.
#define SWE_TILE_BOUNDS(t)                                                   \
    const int x0 = ((t) % tilesX) * cfg.tileSize, y0 = ((t) / tilesX) * cfg.tileSize; \
    const int x1 = std::min(cfg.nx, x0 + cfg.tileSize), y1 = std::min(cfg.ny, y0 + cfg.tileSize); \
    const int fx1 = (x1 == cfg.nx) ? x1 + 1 : x1; /* owned x-faces i in [x0, fx1) */ \
    const int fy1 = (y1 == cfg.ny) ? y1 + 1 : y1  /* owned y-faces j in [y0, fy1) */

// Pass 0's discharge for one face: q = h_up * u from the current velocity and depths, upwind reconstruction, cuts
// and edge walls. passVelocity writes it for every owned face; refreshFaceDischarge for one face after an edit.
int64_t Grid::faceDischarge(int axis, int i, int j, bool cutHere) const {
    const int nx = cfg.nx, ny = cfg.ny, eps = cfg.wetEpsUm;
    auto idx = [nx](int ci, int cj) -> size_t { return (size_t)cj * nx + ci; };
    auto upDepth = [&](size_t a, size_t c, int64_t u) -> int64_t { // the upwind side's depth over the face bed
        int64_t bm = std::max(b[a], b[c]);
        int64_t ea = (int64_t)b[a] + h[a], ec = (int64_t)b[c] + h[c];
        int64_t ha = std::max<int64_t>(0, ea - bm), hc = std::max<int64_t>(0, ec - bm);
        return u > 0 ? ha : u < 0 ? hc : std::max(ha, hc);
    };
    if (axis == 0) {
        const size_t f = (size_t)j * (nx + 1) + i;
        if (cutHere && i > 0 && i < nx) {
            CutFace cf;
            if (cutFace(cutX[f], idx(i - 1, j), idx(i, j), cf)) {
                const int64_t la = levelUm(idx(i - 1, j)), lc = levelUm(idx(i, j));
                const int64_t up = ux[f] > 0 ? la : ux[f] < 0 ? lc : std::max(la, lc);
                return up - cf.bed > eps
                    ? cf.capped((int64_t)DivI128((i128)ux[f] * cf.areaUm(up), 1000000), up, ux[f] > 0 ? lc : ux[f] < 0 ? la : std::min(la, lc))
                    : 0;
            }
        }
        int64_t hf;
        bool open = true;
        if (i == 0) { hf = h[idx(0, j)]; open = cfg.edge[West] != Edge::Wall; }
        else if (i == nx) { hf = h[idx(nx - 1, j)]; open = cfg.edge[East] != Edge::Wall; }
        else hf = upDepth(idx(i - 1, j), idx(i, j), ux[f]);
        return open && hf > eps ? (int64_t)DivI128((i128)ux[f] * hf, 1000000) : 0;
    }
    const size_t f = (size_t)j * nx + i;
    if (cutHere && j > 0 && j < ny) {
        CutFace cf;
        if (cutFace(cutY[f], idx(i, j - 1), idx(i, j), cf)) {
            const int64_t la = levelUm(idx(i, j - 1)), lc = levelUm(idx(i, j));
            const int64_t up = uy[f] > 0 ? la : uy[f] < 0 ? lc : std::max(la, lc);
            return up - cf.bed > eps
                ? cf.capped((int64_t)DivI128((i128)uy[f] * cf.areaUm(up), 1000000), up, uy[f] > 0 ? lc : uy[f] < 0 ? la : std::min(la, lc))
                : 0;
        }
    }
    int64_t hf;
    bool open = true;
    if (j == 0) { hf = h[idx(i, 0)]; open = cfg.edge[South] != Edge::Wall; }
    else if (j == ny) { hf = h[idx(i, ny - 1)]; open = cfg.edge[North] != Edge::Wall; }
    else hf = upDepth(idx(i, j - 1), idx(i, j), uy[f]);
    return open && hf > eps ? (int64_t)DivI128((i128)uy[f] * hf, 1000000) : 0;
}

void Grid::refreshFaceDischarge(int axis, int i, int j) {
    const int t = axis == 0 ? (j / cfg.tileSize) * tilesX + (std::min(i, cfg.nx - 1) / cfg.tileSize)
                            : (std::min(j, cfg.ny - 1) / cfg.tileSize) * tilesX + (i / cfg.tileSize);
    const bool cutHere = !cutT.empty() && cutT[t];
    if (axis == 0) qx[(size_t)j * (cfg.nx + 1) + i] = faceDischarge(0, i, j, cutHere);
    else qy[(size_t)j * cfg.nx + i] = faceDischarge(1, i, j, cutHere);
}

// Pass 0: face discharge q = h_up * u from the state (velocity u and the upwind side's reconstructed depth). The
// advection of the momentum pass reads it. Also resets the tile's activity.
void Grid::passVelocity(int t) {
    SWE_TILE_BOUNDS(t);
    // (#4908) A tile inactive before this substep and after it has the same state: inactive before means its owned
    // faces were all zero (u and q) when it was last computed and nothing touched it since (edits, sources and the sponge
    // set active, and mark their own blocks); inactive after means they are all zero again and no depth moved.
    tileChg[t] = active[t];
    active[t] = 0;
    const int nx = cfg.nx, ny = cfg.ny;
    const bool cutHere = !cutT.empty() && cutT[t]; // once per tile, as before the extraction
    for (int j = y0; j < y1; ++j)
        for (int i = x0; i < fx1; ++i) qx[(size_t)j * (nx + 1) + i] = faceDischarge(0, i, j, cutHere);
    for (int j = y0; j < fy1; ++j)
        for (int i = x0; i < x1; ++i) qy[(size_t)j * nx + i] = faceDischarge(1, i, j, cutHere);
}

// Pass A: momentum on every owned face, from the old state; result qn and the raw transfer T (before the limiter).
void Grid::passMomentum(int t) {
    SWE_TILE_BOUNDS(t);
    const int nx = cfg.nx, ny = cfg.ny;
    const int64_t eps = cfg.wetEpsUm, vmax = cfg.maxSpeedMmS, n = cfg.manningE4;
    const size_t sx = (size_t)nx + 1;
    auto QX = [&](int i, int j) { return qx[(size_t)j * sx + i]; };
    auto UX = [&](int i, int j) { return ux[(size_t)j * sx + i]; };
    auto QY = [&](int i, int j) { return qy[(size_t)j * nx + i]; };
    auto UY = [&](int i, int j) { return uy[(size_t)j * nx + i]; };
    const int64_t umax = vmax * 1000000;    // mm/s -> 1e-9 m/s
    FaceNew* const fn = slotOf(t);          // (#4903) x faces at (j - y0) * (S + 1) + i - x0, y faces after S * (S + 1)
    const int S = cfg.tileSize;
    FaceNew* const fnY = fn + (size_t)S * (S + 1);
    int64_t uNew = 0;                       // the velocity of the face just updated (out-parameter of update/edgeQ)

    // Interior face update shared by both directions (Stelling & Duinmeijer 2003, momentum-conservative upwind
    // advection; hydrostatic reconstruction for the pressure). hA/hC: reconstructed depths behind/ahead (+ direction),
    // u0 old velocity, adv: the upwind advection sum s * du (s = twice the mean discharge of the upwind cell or corner).
    // Returns the discharge h_up * u for the transfer; the velocity goes to uNew.
    // (#6008) the friction numerator of the face between columns a and c, water h deep over its bed bm
    const RiverBed* const river = n > 0 ? cfg.river.get() : nullptr;
    auto fric = [&](size_t a, size_t c, int64_t bm, int64_t h) -> int64_t {
        if (!river) return kFric;
        const size_t r = river->nE4[a] >= river->nE4[c] ? a : c;
        if (river->nE4[r] <= n) return kFric;
        const int64_t m = RiverBed::MixE4(river->nE4[r], river->over(r, n), (int64_t)river->levelUm[r] - bm, h);
        return 981ll * curDtUs * m * m;
    };
    auto update = [&](int64_t hA, int64_t hC, int64_t u0, i128 adv, size_t ca, size_t cc) -> int64_t {
        uNew = 0;
        if (std::max(hA, hC) <= eps) return 0;
        int64_t u = u0 - RoundShift(kPress * (hC - hA));                        // -g d(h*)/dx dt
        // -(q/h) du/dx dt (adv == 0 gives 0 / d = 0: skipped, d > 0 since max(hA, hC) > eps)
        if (adv != 0) u -= (int64_t)DivI128(adv * curDtUs, (i128)1000000 * cfg.cellMm * (hA + hC));
        int64_t hup = u > 0 ? hA : hC;
        if (hup <= eps) return 0;           // nothing can leave a side with no water above the face bed
        if (n > 0 && u0 != 0) {
            i128 ds = DivI128((i128)fric(ca, cc, std::max(b[ca], b[cc]), hup) * Abs64(u0), (i128)hup * CbrtE4(hup) * 1000000); // g dt n^2 |u| / h^(4/3), * 1e9
            u = (int64_t)DivI128((i128)u * 1000000000, 1000000000 + ds);
        }
        u = std::max(-umax, std::min(umax, u));
        uNew = u;
        return (int64_t)DivI128((i128)u * hup, 1000000);
    };
    // (#6092) The same at a face with a cut column, a behind and c ahead: pressure and friction from the levels, the
    // advection over the wetted areas (each at least a quarter of the face, or a sliver would take a push it cannot hold).
    // False: neither column is cut.
    const bool cutHere = !cutT.empty() && cutT[t];
    auto cutUpdate = [&](const FaceWidth& w, size_t ca, size_t cc, int64_t u0, i128 adv, int64_t& q) {
        CutFace f;
        if (!cutFace(w, ca, cc, f)) return false;
        uNew = q = 0;
        const int64_t la = levelUm(ca), lc = levelUm(cc);
        const int64_t hA = std::max<int64_t>(0, la - f.bed), hC = std::max<int64_t>(0, lc - f.bed);
        if (std::max(hA, hC) <= eps) return true;
        int64_t u = u0;
        if (Abs64(hC - hA) > f.same) u -= RoundShift(kPress * (hC - hA));
        if (adv != 0) u -= (int64_t)DivI128(adv * curDtUs, (i128)1000000 * cfg.cellMm *
                                            (std::max(f.areaUm(la), hA / 4) + std::max(f.areaUm(lc), hC / 4) + 1));
        const int64_t hup = u > 0 ? hA : hC;
        if (hup <= eps) return true;
        if (n > 0 && u0 != 0) {
            const i128 ds = DivI128((i128)fric(ca, cc, f.bed, hup) * Abs64(u0), (i128)hup * CbrtE4(hup) * 1000000);
            u = (int64_t)DivI128((i128)u * 1000000000, 1000000000 + ds);
        }
        uNew = std::max(-umax, std::min(umax, u));
        const int64_t up = uNew > 0 ? la : lc, area = f.areaUm(up);
        const int64_t free = (int64_t)DivI128((i128)uNew * area, 1000000);
        q = f.capped(free, up, uNew > 0 ? lc : la);
        if (q != free) uNew = area > 0 ? (int64_t)DivI128((i128)q * 1000000, area) : 0;    // the speed goes with it
        return true;
    };
    // A boundary face: d is the inside column's depth, inner the velocity of the face next to it, outwardSign -1 on
    // the west/south edges and +1 on the east/north ones. Outflow only. along: the inside column's velocity along the edge.
    auto edgeQ = [&](int side, int64_t d, int64_t inner, int64_t along, int64_t outwardSign) -> int64_t {
        uNew = 0;
        if (d <= eps) return 0;
        Edge e = cfg.edge[side];
        int64_t u = 0;
        if (e == Edge::ManningOutflow && n > 0) {
            uint64_t r = ISqrt((uint64_t)cfg.edgeSlopeE6[side] * 1000000ull); // sqrt(S) * 1e6
            uint64_t c = CbrtE4(d);
            // (1/n) h^(2/3) sqrt(S) = (1e4 / n) (c 1e-4)^2 (r 1e-6) m/s = c^2 r / (10 n) in 1e-9 m/s
            u = (int64_t)DivI128((i128)c * c * r, (i128)10 * n);
            // (#4176) that is the speed along the flow: only its part square to the face leaves (a river 59 degrees
            // from square drained twice too fast). Direction from the inner face and the column's own velocity, um/s.
            const int64_t a = Abs64(inner) / 1000, t = Abs64(along) / 1000;
            if (t != 0) u = (int64_t)DivI128((i128)u * a, (i128)ISqrt((uint64_t)(a * a + t * t)));
        } else if (e == Edge::FreeOutflow || e == Edge::ManningOutflow) {
            if (inner * outwardSign > 0) u = Abs64(inner);
        }
        u = std::min(u, umax);
        uNew = outwardSign * u;
        return outwardSign * (int64_t)DivI128((i128)u * d, 1000000);
    };

    // (#5365) q's transfer in whole um; what the rounding leaves over stays in r for the face's next substep. A face
    // that carries nothing forgets it. |r| <= 1/2 um, so a transfer never runs against q.
    auto whole = [&](int64_t q, int16_t& r) -> int32_t {
        if (q == 0) { r = 0; return 0; }
        const i128 v = kT * q + (i128)r * ((i128)1 << (kScale - kRemBits));
        const int64_t T = RoundShift(v);
        const i128 e = v - (i128)T * ((i128)1 << kScale);
        r = (int16_t)(e >= 0 ? (int64_t)(e >> (kScale - kRemBits)) : -(int64_t)(-e >> (kScale - kRemBits)));
        return (int32_t)T;
    };

    // x-faces
    for (int j = y0; j < y1; ++j)
        for (int i = x0; i < fx1; ++i) {
            size_t f = (size_t)j * sx + i;
            int64_t q;
            if (i == 0) q = edgeQ(West, h[idx(0, j)], nx > 1 ? UX(1, j) : 0, (UY(0, j) + UY(0, j + 1)) / 2, -1);
            else if (i == nx) q = edgeQ(East, h[idx(nx - 1, j)], nx > 1 ? UX(nx - 1, j) : 0, (UY(nx - 1, j) + UY(nx - 1, j + 1)) / 2, +1);
            else {
                size_t w = idx(i - 1, j), e = idx(i, j);
                int64_t bm = std::max(b[w], b[e]);
                int64_t hW = std::max<int64_t>(0, (int64_t)b[w] + h[w] - bm);
                int64_t hE = std::max<int64_t>(0, (int64_t)b[e] + h[e] - bm);
                const int64_t u = UX(i, j);
                // along x: the upwind column's mean discharge times the velocity difference from upwind
                int64_t sW = QX(i - 1, j) + QX(i, j), sE = QX(i, j) + QX(i + 1, j);
                i128 adv = (i128)std::max<int64_t>(sW, 0) * (u - UX(i - 1, j))
                         + (i128)std::min<int64_t>(sE, 0) * (UX(i + 1, j) - u);
                // across: the mean qy at the face's south and north corners, the velocity difference across rows
                int64_t pS = QY(i - 1, j) + QY(i, j), pN = QY(i - 1, j + 1) + QY(i, j + 1);
                if (j > 0) adv += (i128)std::max<int64_t>(pS, 0) * (u - UX(i, j - 1));
                if (j + 1 < ny) adv += (i128)std::min<int64_t>(pN, 0) * (UX(i, j + 1) - u);
                if (!cutHere || !cutUpdate(cutX[f], w, e, u, adv, q)) q = update(hW, hE, u, adv, w, e);
            }
            fn[(size_t)(j - y0) * (S + 1) + (i - x0)] = FaceNew{ uNew, q };
            tx[f] = whole(q, rx[f]);
        }
    // y-faces
    for (int j = y0; j < fy1; ++j)
        for (int i = x0; i < x1; ++i) {
            size_t f = (size_t)j * nx + i;
            int64_t q;
            if (j == 0) q = edgeQ(South, h[idx(i, 0)], ny > 1 ? UY(i, 1) : 0, (UX(i, 0) + UX(i + 1, 0)) / 2, -1);
            else if (j == ny) q = edgeQ(North, h[idx(i, ny - 1)], ny > 1 ? UY(i, ny - 1) : 0, (UX(i, ny - 1) + UX(i + 1, ny - 1)) / 2, +1);
            else {
                size_t s = idx(i, j - 1), c = idx(i, j);
                int64_t bm = std::max(b[s], b[c]);
                int64_t hS = std::max<int64_t>(0, (int64_t)b[s] + h[s] - bm);
                int64_t hN = std::max<int64_t>(0, (int64_t)b[c] + h[c] - bm);
                const int64_t v = UY(i, j);
                int64_t sS = QY(i, j - 1) + QY(i, j), sN = QY(i, j) + QY(i, j + 1);
                i128 adv = (i128)std::max<int64_t>(sS, 0) * (v - UY(i, j - 1))
                         + (i128)std::min<int64_t>(sN, 0) * (UY(i, j + 1) - v);
                int64_t pW = QX(i, j - 1) + QX(i, j), pE = QX(i + 1, j - 1) + QX(i + 1, j);
                if (i > 0) adv += (i128)std::max<int64_t>(pW, 0) * (v - UY(i - 1, j));
                if (i + 1 < nx) adv += (i128)std::min<int64_t>(pE, 0) * (UY(i + 1, j) - v);
                if (!cutHere || !cutUpdate(cutY[f], s, c, v, adv, q)) q = update(hS, hN, v, adv, s, c);
            }
            fnY[(size_t)(j - y0) * S + (i - x0)] = FaceNew{ uNew, q };
            ty[f] = whole(q, ry[f]);
        }
}

// Pass B: per column, the sum of its raw outgoing transfers (all four faces, whoever owns them).
void Grid::passOutflow(int t) {
    SWE_TILE_BOUNDS(t);
    (void)fx1; (void)fy1;
    const size_t sx = (size_t)cfg.nx + 1;
    const bool roofs = !roofT.empty() && roofT[t];
    for (int j = y0; j < y1; ++j)
        for (int i = x0; i < x1; ++i) {
            int64_t w = tx[(size_t)j * sx + i], e = tx[(size_t)j * sx + i + 1];
            int64_t s = ty[(size_t)j * cfg.nx + i], nn = ty[(size_t)(j + 1) * cfg.nx + i];
            outSum[idx(i, j)] = (w < 0 ? -w : 0) + (e > 0 ? e : 0) + (s < 0 ? -s : 0) + (nn > 0 ? nn : 0);
            if (roofs) inSum[idx(i, j)] = (w > 0 ? w : 0) + (e < 0 ? -e : 0) + (s > 0 ? s : 0) + (nn < 0 ? -nn : 0);
        }
}

// Pass C: the limiter. A face's transfer is scaled by its giver's ratio (holds / wants to give) when the giver would
// go negative; the discharge is scaled the same way so momentum stays consistent with what moved. A limited face forgets
// its remainder (#5365): its giver has no water left to owe.
void Grid::passTransfer(int t) {
    SWE_TILE_BOUNDS(t);
    const int nx = cfg.nx, ny = cfg.ny;
    const size_t sx = (size_t)nx + 1;
    bool any = false;
    int64_t left = 0;
    const int S = cfg.tileSize;
    const FaceNew* const fn = slotOf(t);    // (#4903) the momentum pass's results for this tile's faces
    const FaceNew* const fnY = fn + (size_t)S * (S + 1);
    auto limit = [&](int64_t& q, int64_t& u, int32_t& T, int16_t& r, size_t giver) {
        int64_t want = outSum[giver], have = h[giver];
        if (T != 0 && want > have) {
            T = (int32_t)DivI128((i128)T * have, want);
            q = (int64_t)DivI128((i128)q * have, want);
            u = (int64_t)DivI128((i128)u * have, want);
            r = 0;
        }
    };
    // (#6073) the same for a taker with a lid: what flows in is scaled to the room under it, whatever its giver had to spare (the
    // smaller of the two transfers counts). A full column's faces carry nothing inward, not even a speed. was: the face's
    // velocity before this substep. A face that stops here keeps its tile awake once more: from rest it may turn the other way.
    const bool roofs = !roofT.empty() && roofT[t];
    auto fit = [&](const FaceNew& raw, int32_t rawT, int64_t& q, int64_t& u, int32_t& T, int16_t& r, size_t taker, int64_t was) {
        if (raw.u == 0) return;
        const int64_t room = roomUm(taker), want = inSum[taker];
        if (room > 0) {
            if (want <= room || rawT == 0) return;
            const int32_t fits = (int32_t)DivI128((i128)rawT * room, want);
            if (Abs64(fits) >= Abs64(T)) return;
            T = fits;
            q = (int64_t)DivI128((i128)raw.q * room, want);
            u = (int64_t)DivI128((i128)raw.u * room, want);
        } else T = 0;
        r = 0;
        if (T != 0) return;
        q = u = 0;
        any |= was != 0;
    };
    for (int j = y0; j < y1; ++j)
        for (int i = x0; i < fx1; ++i) {
            size_t f = (size_t)j * sx + i;
            const FaceNew& r = fn[(size_t)(j - y0) * (S + 1) + (i - x0)];
            int64_t q = r.q, u = r.u;
            int32_t T = tx[f];
            if (i == 0) { if (T != 0) limit(q, u, T, rx[f], idx(0, j)); left += T < 0 ? -(int64_t)T : 0; }
            else if (i == nx) { if (T != 0) limit(q, u, T, rx[f], idx(nx - 1, j)); left += T > 0 ? T : 0; }
            else {
                if (T != 0) limit(q, u, T, rx[f], T > 0 ? idx(i - 1, j) : idx(i, j));
                if (roofs) fit(r, tx[f], q, u, T, rx[f], r.u > 0 ? idx(i, j) : idx(i - 1, j), ux[f]);
            }
            qx[f] = q;
            ux[f] = u;
            tx[f] = T;
            any |= (q | u) != 0;
        }
    for (int j = y0; j < fy1; ++j)
        for (int i = x0; i < x1; ++i) {
            size_t f = (size_t)j * nx + i;
            const FaceNew& r = fnY[(size_t)(j - y0) * S + (i - x0)];
            int64_t q = r.q, u = r.u;
            int32_t T = ty[f];
            if (j == 0) { if (T != 0) limit(q, u, T, ry[f], idx(i, 0)); left += T < 0 ? -(int64_t)T : 0; }
            else if (j == ny) { if (T != 0) limit(q, u, T, ry[f], idx(i, ny - 1)); left += T > 0 ? T : 0; }
            else {
                if (T != 0) limit(q, u, T, ry[f], T > 0 ? idx(i, j - 1) : idx(i, j));
                if (roofs) fit(r, ty[f], q, u, T, ry[f], r.u > 0 ? idx(i, j) : idx(i, j - 1), uy[f]);
            }
            qy[f] = q;
            uy[f] = u;
            ty[f] = T;
            any |= (q | u) != 0;
        }
    tileLeft[t] = left;
    if (any) active[t] = 1;
}

int64_t Grid::colSpeed(size_t k, int i, int j) const {
    const int64_t c = waveUmS(k, h[k]);                                                  // sqrt(g h), um/s
    return c + std::max(Abs64(ux[(size_t)j * (cfg.nx + 1) + i]), Abs64(uy[k])) / 1000;   // um/s
}

// Pass D: continuity per column (sum of its four faces' transfers), the tile's activity and its CFL speed.
void Grid::passColumns(int t) {
    SWE_TILE_BOUNDS(t);
    (void)fx1; (void)fy1;
    const int nx = cfg.nx;
    const size_t sx = (size_t)nx + 1;
    bool changed = false;
    int64_t smax = 0;
    for (int j = y0; j < y1; ++j)
        for (int i = x0; i < x1; ++i) {
            size_t k = idx(i, j);
            int64_t dh = (int64_t)tx[(size_t)j * sx + i] - tx[(size_t)j * sx + i + 1]
                       + ty[(size_t)j * nx + i] - ty[(size_t)(j + 1) * nx + i];
            if (dh != 0) { h[k] = (int32_t)(h[k] + dh); changed = true; }
            // CFL speed from the column's depth and the faces it owns (west, south): a function of what this tile
            // writes only, so the cache is the same whichever tiles sleep.
            int64_t d = h[k];
            if (d > 0) smax = std::max(smax, colSpeed(k, i, j));
            // (#4903) water moved through the column (see dryFilms). Not its velocity: a stalled sheet keeps one that moves
            // nothing, nor a flow under kFilmFedUmPerS. A skipped tile's columns moved none
            const size_t w = (size_t)j * sx + i;
            if (std::max({ Abs64(qx[w]), Abs64(qx[w + 1]), Abs64(qy[k]), Abs64(qy[k + nx]) }) >= qFed) fed[k] |= kMoved;
        }
    tileSpeed[t] = smax;
    if (changed) active[t] = 1;
    if (active[t]) tileChg[t] = 1;                 // (#4908) see passVelocity
}

#undef SWE_TILE_BOUNDS

// (#4176 m) The sponge (Config::spongeCols). Its columns and their rates, and the running means from the state at the
// first substep (after the caller's set-up).
void Grid::initSponge() {
    spongeInit = true;
    sponge.clear();
    const int nx = cfg.nx, ny = cfg.ny;
    if (cfg.spongeCols[0] <= 0 && cfg.spongeCols[1] <= 0 && cfg.spongeCols[2] <= 0 && cfg.spongeCols[3] <= 0) return;
    const size_t sx = (size_t)nx + 1;
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            int64_t rate = 0;
            auto side = [&](int s, int d) {
                const int64_t n = cfg.spongeCols[s];
                if (n <= 0 || d >= n) return;
                rate = std::max<int64_t>(rate, (int64_t)cfg.spongeRateE3 * 1000 * (n - d) * (n - d) / (n * n));
            };
            side(West, i); side(East, nx - 1 - i); side(South, j); side(North, ny - 1 - j);
            if (rate <= 0) continue;
            const size_t k = idx(i, j);
            sponge.push_back(SpongeCol{ (int64_t)k, rate, (int64_t)h[k] * 65536, ux[(size_t)j * sx + i] * 65536,
                                        uy[(size_t)j * nx + i] * 65536 });
        }
}

namespace {
// a * f / 2^32, truncated toward zero (f >= 0): the sponge's steps never overshoot and are mirror symmetric
inline int64_t MulQ32(int64_t a, int64_t f) {
    const i128 p = (i128)(a < 0 ? -a : a) * f;
    const int64_t m = (int64_t)(p >> 32);
    return a < 0 ? -m : m;
}
} // namespace

// (#4176 m) Serial in column order after the sources. Each sponge column relaxes its depth and its west and south face
// velocities (not the grid's boundary faces, which the edges set) toward their running means by rate * dt, then the
// means follow by dt / tau. The depth step is an integer counted in Ledger::spongeIn / spongeOut (never more than the
// column holds), so the mass stays exact; integer only, independent of threads and of which tiles sleep (it visits every
// sponge column every substep, and wakes the tile of any it changes).
void Grid::applySponge() {
    if (sponge.empty()) return;
    const int nx = cfg.nx;
    const size_t sx = (size_t)nx + 1;
    const int64_t dt = curDtUs;
    const int64_t gQ = (int64_t)std::min<i128>((i128)1 << 32, ((i128)dt << 32) / std::max<int64_t>(1, (int64_t)cfg.spongeTauMs * 1000));
    const int64_t vmax = (int64_t)cfg.maxSpeedMmS * 1000000;
    for (SpongeCol& s : sponge) {
        const int64_t fQ = (int64_t)std::min<i128>((i128)1 << 32, (((i128)s.rateE6 * dt) << 32) / (i128)1000000000000ll);
        const size_t k = (size_t)s.col;
        const int i = (int)(s.col % nx), j = (int)(s.col / nx);
        fed[k] |= kSupplied;                       // (#4903) the reach beyond the edge feeds it
        bool changed = false;
        int64_t d = h[k];
        int64_t dh = MulQ32(s.hRef - d * 65536, fQ) / 65536;
        if (dh < -d) dh = -d;
        if (d + dh > INT32_MAX) dh = INT32_MAX - d;
        if (dh > 0 && !lid.empty()) dh = std::min(dh, roomUm(k));
        if (dh != 0) {
            d += dh;
            h[k] = (int32_t)d;
            if (dh > 0) led.spongeIn += dh; else led.spongeOut -= dh;
            changed = true;
        }
        s.hRef += MulQ32(d * 65536 - s.hRef, gQ);
        auto relax = [&](int64_t& u, int64_t& ref) {
            const int64_t du = MulQ32(ref - u * 65536, fQ) / 65536;
            if (du != 0) { u = std::max(-vmax, std::min(vmax, u + du)); changed = true; }
            ref += MulQ32(u * 65536 - ref, gQ);
        };
        if (i > 0) relax(ux[(size_t)j * sx + i], s.uxRef);
        if (j > 0) relax(uy[(size_t)j * nx + i], s.uyRef);
        if (changed) {
            const int t = tileOf(i, j);
            active[t] = 1;
            dirtyCol(i, j);                        // (#4908)
            const int64_t c = waveUmS(k, d);
            tileSpeed[t] = std::max(tileSpeed[t], c + std::max(Abs64(ux[(size_t)j * sx + i]), Abs64(uy[(size_t)j * nx + i])) / 1000);
        }
    }
}

// Sources and sinks, serial in column order after the flux passes. Integer depth per substep with the remainder
// carried, so the long-run volume is exactly rate x time.
void Grid::applySources() {
    if (sources.empty()) return;
    const int64_t unit = (int64_t)cfg.cellMm * cfg.cellMm * 1000; // mm^3 * us per column-micrometre
    for (Source& s : sources) {
        s.accMm3Us += s.rateMm3s * curDtUs;
        int64_t dh = s.accMm3Us / unit;
        s.accMm3Us -= dh * unit;
        int32_t& d = h[(size_t)s.col];
        if (dh > 0 && !lid.empty() && dh > roomUm((size_t)s.col)) {   // (#6073) under a lid: no more than fits, and none is owed
            dh = roomUm((size_t)s.col);
            s.accMm3Us = 0;
        }
        if (dh >= 0) {
            d = (int32_t)std::min<int64_t>(INT32_MAX, d + dh);
            led.sourced += dh;
        } else {
            int64_t take = std::min<int64_t>(d, -dh);
            d = (int32_t)(d - take);
            led.sunk += take;
            if (take < -dh) s.accMm3Us = 0; // a dry sink takes nothing more; it does not owe water
        }
        int i = (int)(s.col % cfg.nx), j = (int)(s.col / cfg.nx);
        int t = tileOf(i, j);
        active[t] = 1;
        fed[(size_t)s.col] |= s.rateMm3s > 0 ? kSupplied : kMoved; // (#4903)
        dirtyCol(i, j);                            // (#4908)
        // keep the tile's CFL cache current (the source changed a depth after pass D)
        int64_t c = waveUmS((size_t)s.col, d);
        tileSpeed[t] = std::max(tileSpeed[t], c);
    }
}

// (#4903) Films dry up: see swe.h. At a window's end, over the tiles with water (tileSpeed 0: none, asleep or not): first
// which columns dry, from the depths before any of them does, then the loss. Each part writes only its own tiles'
// columns, so the split over the pool changes nothing; the ledger and the hash marks follow in tile order. A dry tile's
// marks stay as they are: water reaches a column only by ways that mark it.
void Grid::dryFilms() {
    // (#5348) the scan is spread over the window by row: each substep scans the rows whose slice of simulated time has
    // elapsed (j by filmUs, not by tile and not by tick count, so steps need not be 25 ms). The scan takes ONE decision
    // of its own: none. It only marks 0 < h < film with kFilmPend and flags the row, so no mark is read before the
    // window's end. Every drying decision is taken at the window's end, word for word as on staging, with the values of
    // now, so a mark, an edit or a supply that came after the scan still counts. A column that becomes a film after its
    // row's scan waits for the next window. The row cursor is a pure function of filmUs, so save and load need no extra
    // state: fed carries kFilmPend, and a load rebuilds the row flags from it, as the scan left them.
    const int64_t oldUs = filmUs;
    filmUs += curDtUs;
    if (!cfg.dryFilms) { filmUs %= kFilmDryWindowUs; return; }
    constexpr int32_t loss = (int32_t)(kFilmDryUmPerS * kFilmDryWindowUs / 1000000);
    constexpr int32_t film = kFilmDryUm;
    const int32_t eps = cfg.wetEpsUm;
    const int nx = cfg.nx, ny = cfg.ny, S = cfg.tileSize;
    // (#6220) the water of column `from` stands over the sill of its face to the 4-neighbour `to`, so that face is open to it
    auto over = [&](size_t from, size_t to) {
        int64_t sill = std::max(b[from], b[to]);
        if (isCut(from) || isCut(to)) {
            const size_t hi = std::max(from, to);                 // the face is hi's west or south one
            const bool alongX = nx > 1 && hi - std::min(from, to) == 1;
            CutFace f;
            cutFace(alongX ? cutX[hi + hi / (size_t)nx] : cutY[hi], from, to, f);
            sill = f.bed;
        }
        return levelUm(from) > sill;
    };
    auto parts = [&](int n, auto&& per) {                          // per(index in [0, n))
        const int threads = jobs ? (int)jobs->threadCount() + 1 : 1;
        if (threads <= 1 || n < 8) { for (int k = 0; k < n; ++k) per(k); return; }
        const int p = std::min(threads, n);
        ParallelParts(*jobs, p, [&](int q) {
            for (int k = (int)((int64_t)n * q / p), e = (int)((int64_t)n * (q + 1) / p); k < e; ++k) per(k);
        }, 0.0f, JobTag::Fluid);
    };
    auto scanRow = [&](int j) {                                    // mark "0 < h < film", nothing else
        for (int i = 0; i < nx; ++i) {
            const size_t k = (size_t)j * (size_t)nx + (size_t)i;
            if (h[k] > 0 && h[k] < film) { fed[k] |= kFilmPend; filmRowPend[(size_t)j] = 1; }
        }
    };
    auto windowEnd = [&]() {                                       // decisions, then walk, then takes, then flows / tileSpeed / ledger
        std::vector<int> wet;                                      // as on staging: only tiles that are wet are decided on
        for (int t = 0; t < tilesX * tilesY; ++t)
            if (tileSpeed[t] > 0) wet.push_back(t);
        std::vector<std::vector<size_t>> dry(wet.size()), thin(wet.size()), seed(wet.size());
        std::vector<uint8_t> flows(wet.size(), 0);
        std::vector<int64_t> lost(wet.size(), 0);
        for (int j = 0; j < ny; ++j) if (filmRowPend[(size_t)j])
            for (int i = 0; i < nx; ++i) {
                const size_t k = (size_t)j * (size_t)nx + (size_t)i;
                const int t = (j / S) * tilesX + (i / S);
                const auto w = std::lower_bound(wet.begin(), wet.end(), t) - wet.begin();
                if (w >= (int)wet.size() || wet[(size_t)w] != t) continue;   // a dry tile: decided next window, as on staging
                if (h[k] <= 0 || h[k] >= film) continue;   // a flagged row is decided on its films of now, not only on the scan's mark
                const int64_t level = levelUm(k);
                bool kept = false, deep = h[k] > eps, supplied = (fed[k] & kSupplied) != 0;
                auto side = [&](size_t n) {
                    kept |= (h[n] >= film && over(n, k)) || (h[n] > 0 && (fed[n] & (kMoved | kSupplied)));
                    deep |= h[n] > eps;
                    supplied |= h[n] >= film && levelUm(n) + kPuddleRiseUm >= level && over(n, k);
                };
                if (i > 0) side(k - 1);
                if (i + 1 < nx) side(k + 1);
                if (j > 0) side(k - (size_t)nx);
                if (j + 1 < ny) side(k + (size_t)nx);
                if (supplied) seed[(size_t)w].push_back(k);
                if (!(fed[k] & (kMoved | kSupplied)) && !kept) dry[(size_t)w].push_back(k);
                else if (cfg.dryPuddles && h[k] < kPuddleUm && !supplied) thin[(size_t)w].push_back(k);
                else continue;
                if (deep) flows[(size_t)w] = 1;
            }
        bool ask = false;                                          // (#6220) walk from the supplies, never up; serial, only if a puddle waits
        for (const auto& v : thin) ask |= !v.empty();
        if (ask) {
            std::vector<size_t> walk;
            for (const auto& v : seed)
                for (size_t k : v) { fed[k] |= kReached; walk.push_back(k); }
            while (!walk.empty()) {
                const size_t k = walk.back();
                walk.pop_back();
                const int i = (int)(k % (size_t)nx), j = (int)(k / (size_t)nx);
                const int64_t level = levelUm(k) + kPuddleRiseUm;
                auto side = [&](size_t n) {
                    if (h[n] <= 0 || h[n] >= film || (fed[n] & kReached) || levelUm(n) > level || !over(k, n)) return;
                    fed[n] |= kReached;
                    walk.push_back(n);
                };
                if (i > 0) side(k - 1);
                if (i + 1 < nx) side(k + 1);
                if (j > 0) side(k - (size_t)nx);
                if (j + 1 < ny) side(k + (size_t)nx);
            }
        }
        for (size_t w = 0; w < wet.size(); ++w) {                  // takes, then tileSpeed / flows / ledger as on staging
            const int t = wet[w];
            int64_t sum = 0, smax = 0;
            auto take = [&](size_t k, int32_t most) {
                const int32_t d = std::min(most, h[k]);
                h[k] -= d;
                sum += d;
            };
            for (size_t k : dry[w]) take(k, loss);
            for (size_t k : thin[w])
                if (!(fed[k] & kReached)) take(k, kPuddleLossUm);
            if (sum == 0) continue;
            const int x0 = (t % tilesX) * S, y0 = (t / tilesX) * S;
            for (int j = y0; j < std::min(ny, y0 + S); ++j)
                for (int i = x0; i < std::min(nx, x0 + S); ++i)
                    if (h[(size_t)j * (size_t)nx + (size_t)i] > 0)
                        smax = std::max(smax, colSpeed((size_t)j * (size_t)nx + (size_t)i, i, j));
            tileSpeed[t] = smax;
            if (flows[w]) active[t] = 1;
            lost[w] = sum;
        }
        std::vector<char> isWet((size_t)tilesX * (size_t)tilesY, 0);   // as on staging: wet tiles fed = 0, dry tiles only lose kFilmPend
        for (int t : wet) isWet[(size_t)t] = 1;
        for (int t : wet) {   // wet tiles: one block per row
            const int x0 = (t % tilesX) * S, y0 = (t / tilesX) * S;
            const int x1 = std::min(nx, x0 + S), y1 = std::min(ny, y0 + S);
            for (int j = y0; j < y1; ++j) std::fill(fed.begin() + (size_t)j * (size_t)nx + (size_t)x0, fed.begin() + (size_t)j * (size_t)nx + (size_t)x1, (uint8_t)0);
        }
        for (int j = 0; j < ny; ++j) {   // dry tiles: only flagged rows can hold a mark
            if (!filmRowPend[(size_t)j]) continue;
            for (int tx = 0; tx < tilesX; ++tx) {
                if (isWet[(size_t)(j / S) * (size_t)tilesX + (size_t)tx]) continue;
                const int x0 = tx * S, x1 = std::min(nx, x0 + S);
                for (int i = x0; i < x1; ++i) fed[(size_t)j * (size_t)nx + (size_t)i] &= (uint8_t)~kFilmPend;
            }
        }
        filmRowPend.assign((size_t)ny, 0);
        for (size_t w = 0; w < wet.size(); ++w)
            if (lost[w] > 0) { led.evaporated += lost[w]; dirtyTile(wet[w]); }
    };
    auto target = [&](int64_t us) { return (int)std::min<int64_t>(ny, (us * ny) / kFilmDryWindowUs); };
    int from = target(oldUs);
    while (filmUs >= kFilmDryWindowUs) {
        if (from < ny) parts(ny - from, [&](int q) { scanRow(from + q); });
        windowEnd();
        filmUs -= kFilmDryWindowUs;
        from = 0;
    }
    const int to = target(filmUs);
    if (from < to) parts(to - from, [&](int q) { scanRow(from + q); });
}
} // namespace swe

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#4176): the S0 gates of the design study 7.2 that the core alone can answer ----
// Analytic references (Stoker, Ritter, Manning, sqrt(g h)) are evaluated in double here: only the kernel is integer.
#include <gtest/gtest.h>
#include "swe_state.h"
#include <chrono>
#include <cmath>
#include <cstdio>
#include <future>
#include <memory>

namespace {
using namespace swe;

constexpr double kG = 9.81;

struct Lcg { // deterministic test noise
    uint64_t s;
    explicit Lcg(uint64_t seed) : s(seed) {}
    uint32_t next() { s = s * 6364136223846793005ull + 1442695040888963407ull; return (uint32_t)(s >> 33); }
    int32_t range(int32_t lo, int32_t hi) { return lo + (int32_t)(next() % (uint32_t)(hi - lo + 1)); }
};

Config Cfg(int nx, int ny, int cellMm, int manningE4 = 300) {
    Config c;
    c.nx = nx; c.ny = ny; c.cellMm = cellMm; c.manningE4 = manningE4;
    return c;
}

double XOf(const Grid& g, int i) { return (i + 0.5) * g.config().cellMm * 1e-3; } // column centre, m
double HOf(const Grid& g, int i, int j = 0) { return g.depthUm(i, j) * 1e-6; }   // depth, m

void RandomBed(Grid& g, uint64_t seed, int32_t loUm, int32_t hiUm) {
    Lcg r(seed);
    for (int j = 0; j < g.ny(); ++j)
        for (int i = 0; i < g.nx(); ++i) g.setBedUm(i, j, r.range(loUm, hiUm));
}

bool AllFacesZero(const Grid& g) {
    for (int j = 0; j < g.ny(); ++j)
        for (int i = 0; i <= g.nx(); ++i) if (g.qxE9(i, j) != 0) return false;
    for (int j = 0; j <= g.ny(); ++j)
        for (int i = 0; i < g.nx(); ++i) if (g.qyE9(i, j) != 0) return false;
    return true;
}

TEST(SweMath, IntegerRoots) {
    for (uint64_t x : { 0ull, 1ull, 2ull, 3ull, 4ull, 99ull, 100ull, 1ull << 40, (1ull << 62) + 12345ull }) {
        uint64_t r = ISqrt(x);
        EXPECT_LE(r * r, x);
        EXPECT_GT((r + 1) * (r + 1), x);
    }
    // CbrtE4(d um) = (d m)^(1/3) * 1e4 within the table's 0.07% (plus one unit of truncation)
    for (int64_t d : { 1000ll, 2000ll, 12345ll, 1000000ll, 2500000ll, 9999999ll, 100000000ll }) {
        double want = std::cbrt(d * 1e-6) * 1e4;
        EXPECT_NEAR(CbrtE4(d), want, want * 0.0008 + 1.0) << d;
    }
}

// (#4904) The fast divisions of swe_div.h against the plain __int128 expressions they replace, bit for bit: edge cases,
// the kernels' real operand extremes, and random operands of every magnitude (both fast paths and the fallbacks).
struct SplitMix { // deterministic test noise, full 64 bits
    uint64_t s;
    explicit SplitMix(uint64_t seed) : s(seed) {}
    uint64_t next() {
        uint64_t z = (s += 0x9e3779b97f4a7c15ull);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebull;
        return z ^ (z >> 31);
    }
    // a value of a random bit length in [0, maxBits] (maxBits <= 126), random sign when sign
    __int128 bits(int maxBits, bool sign) {
        const int b = (int)(next() % (uint64_t)(maxBits + 1));
        unsigned __int128 v = ((unsigned __int128)next() << 64) | next();
        v = b == 0 ? 0 : v >> (128 - b);
        return sign && (next() & 1) ? -(__int128)v : (__int128)v;
    }
};
std::string Hex128(__int128 v) {
    char buf[48];
    std::snprintf(buf, sizeof buf, "%s0x%016llx%016llx", v < 0 ? "-" : "", (unsigned long long)((v < 0 ? -(unsigned __int128)v : (unsigned __int128)v) >> 64),
                  (unsigned long long)(v < 0 ? -(unsigned __int128)v : (unsigned __int128)v));
    return buf;
}
int64_t OldRoundDiv(__int128 n, __int128 d) { // swe3d.cpp's RoundDiv before #4904
    return n >= 0 ? (int64_t)((n + d / 2) / d) : -(int64_t)((-n + d / 2) / d);
}

TEST(SweDiv, DivI128MatchesInt128Division) {
    const __int128 p63 = (__int128)1 << 63, p64 = (__int128)1 << 64, big = (__int128)1 << 126;
    std::vector<__int128> ns = { 0, 1, -1, 2, -2, 999999, 1000000, -1000000, INT64_MAX, INT64_MIN, (__int128)INT64_MIN + 1,
                                 (__int128)INT64_MAX - 1, p63, -p63 - 1, p63 + 1, p64, -p64, p64 - 1, big, -big, big - 1 };
    std::vector<__int128> ds = { 1, -1, 2, -2, 3, -3, 16, 64, 1000, 1000000, 1000000000, -1000000000, INT64_MAX, INT64_MIN,
                                 (__int128)INT64_MIN + 1, p63, -p63 - 1, p64, -p64, big, -big, 1000000000 + (__int128)INT64_MAX };
    // the kernels' extremes: speeds to INT32_MAX mm/s (1e-9 m/s: * 1e6), depths and fills to INT32_MAX um, dt to 1 s,
    // momenta f * v, Manning numerators 981 dt n^2 |u| with n to 65535e-4
    const __int128 umax = (__int128)INT32_MAX * 1000000, fric = (__int128)981 * 1000000 * 65535 * 65535;
    for (__int128 a : { umax, umax * INT32_MAX, umax * 1000000, fric * umax, fric, umax * 1000000000, (__int128)INT32_MAX * INT32_MAX })
        for (__int128 s : { 1, -1 }) ns.push_back(a * s), ns.push_back(a * s + 1), ns.push_back(a * s - 1);
    for (__int128 a : { (__int128)INT32_MAX, (__int128)INT32_MAX * 1000000, (__int128)2 * INT32_MAX, (__int128)1000000000 + fric * umax })
        ds.push_back(a), ds.push_back(a - 1);
    int64_t checked = 0;
    auto check = [&](__int128 n, __int128 d) {
        ++checked;
        const __int128 want = n / d, got = DivI128(n, d);
        if (got != want) ADD_FAILURE() << Hex128(n) << " / " << Hex128(d) << ": " << Hex128(got) << " want " << Hex128(want);
        return got == want;
    };
    for (__int128 n : ns)
        for (__int128 d : ds) check(n, d);
    SplitMix r(4904);
    for (int it = 0; it < 1500000; ++it) {
        const __int128 n = r.bits(it % 3 == 0 ? 126 : 64, true);
        __int128 d = it % 4 == 0 ? ds[r.next() % ds.size()] : r.bits(it % 3 == 1 ? 126 : 64, true);
        if (d == 0) d = 1;
        if (!check(n, d)) break;
        // the kernels' shapes: a 64-bit factor times a 32-bit one over a 32-bit or constant divisor
        const __int128 m = (__int128)(int64_t)r.next() * (int32_t)r.next();
        const int64_t c[] = { 1000000, 1000000000, 2, 16, 64, (int64_t)(r.next() % INT32_MAX) + 1 };
        if (!check(m, c[it % 6])) break;
    }
    std::printf("[ swe div ] DivI128 == __int128 division on %lld operand pairs\n", (long long)checked);
}

TEST(SweDiv, RoundDivByMatchesInt128RoundDiv) {
    const __int128 p63 = (__int128)1 << 63;
    // divisors: every cap = cellMm * 1000 that fits int32, small d, and arbitrary d up to 2^63 - 1
    std::vector<uint64_t> ds = { 1, 2, 3, 5, 7, 10, 1000, 2000, 3000, 7000, 1000000, 2147483000, 2147483647ull, 4294967295ull,
                                 4294967296ull, 4294967297ull, (1ull << 62) + 1, (1ull << 63) - 1, 1ull << 62, 1ull << 40 };
    SplitMix r(1904);
    for (int i = 0; i < 300; ++i) ds.push_back(1000 * (1 + r.next() % 2147483));
    for (int i = 0; i < 300; ++i) ds.push_back(1 + r.next() % 4096);
    for (int i = 0; i < 100; ++i) ds.push_back(1 + (r.next() >> (1 + r.next() % 63)));
    int64_t checked = 0;
    for (uint64_t d : ds) {
        const RecipU63 rc(d);
        const __int128 D = (__int128)d, lim = p63 - D / 2;
        auto check = [&](__int128 n) {
            ++checked;
            const int64_t want = OldRoundDiv(n, D), got = RoundDivBy(n, rc);
            if (got != want) ADD_FAILURE() << Hex128(n) << " / " << d << ": " << got << " want " << want;
            return got == want;
        };
        auto checkX = [&](uint64_t x) { // the bare reciprocal, x < 2^63
            ++checked;
            if (rc.div(x) != x / d) ADD_FAILURE() << x << " / " << d << ": " << rc.div(x) << " want " << x / d;
        };
        // around the fast path's limit, the rounding midpoints and the multiples of d (small and near 2^63)
        for (__int128 b : { (__int128)0, lim, p63, D / 2, D, 2 * D, (p63 - 1) / D * D, (p63 - 1) / D * D + D / 2 })
            for (__int128 o : { -2, -1, 0, 1, 2 })
                for (__int128 s : { 1, -1 }) check(s * (b + o));
        for (uint64_t x : std::initializer_list<uint64_t>{ 0, 1, d - 1, d, d + 1, (uint64_t)INT64_MAX, (uint64_t)INT64_MAX - (uint64_t)INT64_MAX % d,
                            (uint64_t)INT64_MAX - (uint64_t)INT64_MAX % d - 1 })
            if (x <= (uint64_t)INT64_MAX) checkX(x);
        // the kernels' operands: kG * dH * dt with heads to INT32_MAX um apart and dt to 1 s
        for (int i = 0; i < 200; ++i) check((__int128)9810 * (int32_t)r.next() * (int64_t)(r.next() % 1000001));
        for (int i = 0; i < 2000; ++i) {
            check(r.bits(i % 5 == 0 ? 100 : 64, true));
            checkX(r.next() >> (1 + r.next() % 63));
            const uint64_t q = r.next() >> (1 + r.next() % 63), x = q / d * d;
            checkX(x); if (x > 0) checkX(x - 1);
        }
    }
    std::printf("[ swe div ] RoundDivBy == __int128 RoundDiv on %lld cases, %zu divisors\n", (long long)checked, ds.size());
}

// Gate: a lake at rest stays bit-identical over 10,000 substeps on a random bed with dry islands; it sleeps.
TEST(SweLakeAtRest, RandomBedBitExact) {
    Grid g(Cfg(64, 48, 1000));
    RandomBed(g, 7, 0, 3000000);           // 0-3 m of random bed: about a third of it above the lake
    g.fillToLevelUm(2000000);
    uint64_t h0 = g.stateHash();
    int64_t v0 = g.totalUm();
    for (int k = 0; k < 10000; ++k) g.substep(10000);
    EXPECT_EQ(g.stateHash(), h0);
    EXPECT_EQ(g.totalUm(), v0);
    EXPECT_TRUE(AllFacesZero(g));
    EXPECT_EQ(g.awakeTiles(), 0);
}

// Stepped (terraced) beds, with the lake exactly at a terrace top and between terrace tops, at 1 m and 0.25 m columns.
TEST(SweLakeAtRest, SteppedBedBitExact) {
    for (int cell : { 1000, 250 })
        for (int64_t level : { 2000000ll, 2250000ll }) {
            Grid g(Cfg(40, 40, cell));
            for (int j = 0; j < 40; ++j)
                for (int i = 0; i < 40; ++i) g.setBedUm(i, j, (int32_t)((i / 5) * 500000 + (j / 10) * 250000));
            g.fillToLevelUm(level);
            uint64_t h0 = g.stateHash();
            for (int k = 0; k < 10000; ++k) g.substep(5000);
            EXPECT_EQ(g.stateHash(), h0) << "cell " << cell << " level " << level;
            EXPECT_TRUE(AllFacesZero(g));
        }
}

// The pop gate in its exact form: start at rest at the bed's level on a stepped bed, max surface change over 2 s of
// game ticks (25 ms) under 1 cm. With a well-balanced kernel it is zero.
TEST(SweLakeAtRest, NoPopFirstTwoSeconds) {
    Grid g(Cfg(48, 48, 1000));
    for (int j = 0; j < 48; ++j)
        for (int i = 0; i < 48; ++i) g.setBedUm(i, j, (int32_t)(((i + j) / 6) * 300000));
    g.fillToLevelUm(1500000);              // exactly the top of a terrace: those columns hold 0 depth
    std::vector<int64_t> eta0;
    for (int j = 0; j < 48; ++j)
        for (int i = 0; i < 48; ++i) eta0.push_back(g.surfaceUm(i, j));
    for (int k = 0; k < 80; ++k) g.step(25000);
    int64_t worst = 0;
    for (int j = 0; j < 48; ++j)
        for (int i = 0; i < 48; ++i) worst = std::max<int64_t>(worst, std::llabs(g.surfaceUm(i, j) - eta0[j * 48 + i]));
    EXPECT_LT(worst, 10000);               // 1 cm
    EXPECT_EQ(worst, 0);
}

// Gate: exact mass. Water not at rest on a random bed, sources and sinks, outflow edges, every substep.
TEST(SweMass, ExactWithSourcesSinksAndEdges) {
    Config c = Cfg(50, 40, 500);
    c.edge[East] = Edge::ManningOutflow; c.edgeSlopeE6[East] = 2000;
    c.edge[North] = Edge::FreeOutflow;
    Grid g(c);
    RandomBed(g, 11, 0, 800000);
    Lcg r(3);
    for (int j = 0; j < 40; ++j)
        for (int i = 0; i < 50; ++i) g.setDepthUm(i, j, i < 20 ? r.range(500000, 2500000) : r.range(0, 300000));
    g.setSourceMm3s(3, 5, 400000000);      // 0.4 m^3/s
    g.setSourceMm3s(10, 30, 123456789);
    g.setSourceMm3s(25, 20, -200000000);   // a pump that runs dry at times
    g.setSourceMm3s(45, 2, -7777777);
    for (int k = 0; k < 2000; ++k) {
        g.step(25000);
        ASSERT_EQ(g.massErrorUm(), 0) << "tick " << k;
    }
    EXPECT_GT(g.ledger().sourced, 0);
    EXPECT_GT(g.ledger().sunk, 0);
    EXPECT_GT(g.ledger().leftEdges, 0);
    for (int j = 0; j < 40; ++j)
        for (int i = 0; i < 50; ++i) ASSERT_GE(g.depthUm(i, j), 0);
}

TEST(SweMass, ExactClosedLongRun) {
    Grid g(Cfg(32, 32, 1000));
    RandomBed(g, 5, 0, 2000000);
    Lcg r(9);
    for (int j = 0; j < 32; ++j)
        for (int i = 0; i < 32; ++i) g.setDepthUm(i, j, r.range(0, 3000000));
    int64_t v0 = g.totalUm();
    for (int k = 0; k < 4000; ++k) g.step(25000);   // 100 s of sloshing
    EXPECT_EQ(g.totalUm() + g.ledger().evaporated, v0);
    EXPECT_EQ(g.massErrorUm(), 0);
}

// The long-run source volume equals rate x time exactly (the sub-micrometre remainder is carried).
TEST(SweMass, SourceVolumeMatchesRate) {
    Grid g(Cfg(8, 8, 1000));
    g.setSourceMm3s(4, 4, 333333333);      // 1/3 m^3/s
    for (int k = 0; k < 400; ++k) g.step(25000);    // 10 s
    // 10 s x 1/3 m^3/s = 3.33333333 m^3 = 3333333.33 column-um over 1 m^2 columns: floor
    EXPECT_EQ(g.ledger().sourced, 3333333);
    EXPECT_EQ(g.massErrorUm(), 0);
}

// Stoker's wet-bed dam break: the middle depth hm solves the rarefaction / shock match.
struct Stoker {
    double hl, hr, hm, um, cm, s;
    Stoker(double l, double r) : hl(l), hr(r) {
        double lo = hr, hi = hl;
        auto f = [&](double m) {
            return 2.0 * (std::sqrt(kG * hl) - std::sqrt(kG * m)) - (m - hr) * std::sqrt(kG * (m + hr) / (2.0 * m * hr));
        };
        for (int k = 0; k < 200; ++k) { double mid = 0.5 * (lo + hi); (f(mid) > 0 ? lo : hi) = mid; }
        hm = 0.5 * (lo + hi);
        um = 2.0 * (std::sqrt(kG * hl) - std::sqrt(kG * hm));
        cm = std::sqrt(kG * hm);
        s = um * hm / (hm - hr);           // mass across the bore: s (hm - hr) = um hm
    }
    double depth(double xi) const {        // xi = (x - x0) / t
        double cl = std::sqrt(kG * hl);
        if (xi <= -cl) return hl;
        if (xi <= um - cm) { double c = (2.0 * cl - xi) / 3.0; return c * c / kG; }
        if (xi <= s) return hm;
        return hr;
    }
};

// Gate: Stoker within 5% (front and level). 1D channel, 0.1 m columns, no friction, hl = 2 m, hr = 0.5 m.
TEST(SweDamBreak, StokerWetBed) {
    const int nx = 1000; const double x0 = 50.0, t = 5.0;
    Grid g(Cfg(nx, 1, 100, 0));
    for (int i = 0; i < nx; ++i) g.setDepthUm(i, 0, XOf(g, i) < x0 ? 2000000 : 500000);
    for (int k = 0; k < 200; ++k) g.step(25000);
    Stoker st(2.0, 0.5);
    // bore position: the last column above the mid level between hm and hr
    int front = 0;
    for (int i = 0; i < nx; ++i) if (HOf(g, i) > 0.5 * (st.hm + st.hr)) front = i;
    double xf = XOf(g, front) + 0.05, xfA = x0 + st.s * t;
    double frontErr = std::fabs(xf - xfA) / (xfA - x0);
    // plateau level: mean over the middle half of the analytic plateau
    double a = x0 + (st.um - st.cm) * t, e = xfA, sum = 0; int cnt = 0;
    for (int i = 0; i < nx; ++i) {
        double x = XOf(g, i);
        if (x > a + 0.25 * (e - a) && x < e - 0.25 * (e - a)) { sum += HOf(g, i); ++cnt; }
    }
    double hmNum = sum / cnt, levelErr = std::fabs(hmNum - st.hm) / st.hm;
    double l1 = 0, l1ref = 0;
    for (int i = 0; i < nx; ++i) {
        double ref = st.depth((XOf(g, i) - x0) / t);
        l1 += std::fabs(HOf(g, i) - ref); l1ref += std::fabs(ref - 0.5);
    }
    std::printf("[ swe ] Stoker: front %.2f m (analytic %.2f, err %.2f%%), plateau %.4f m (analytic %.4f, err %.2f%%), "
                "L1 profile error %.2f%% of the disturbance\n", xf, xfA, 100 * frontErr, hmNum, st.hm, 100 * levelErr,
                100 * l1 / l1ref);
    EXPECT_LT(frontErr, 0.05);
    EXPECT_LT(levelErr, 0.05);
    EXPECT_EQ(g.massErrorUm(), 0);
}

// Gate: Ritter's dry-bed dam break; depth at the dam 4/9 h0 within 5%.
// The front: Ritter's tip (2 sqrt(g h0)) is the limit of zero depth, which no depth threshold reaches; a first-order
// scheme smears the last centimetres of the tip and converges slowly (measured at h0 = 1 m, 4 s: the 1 mm front ran
// 5.03 / 5.11 / 5.19 / 5.32 m/s at 0.2 / 0.1 / 0.05 / 0.025 m columns, the 1 cm front 4.78 / 4.94 / 5.09 / 5.24 against
// Ritter's 5.32 for 1 cm). So the test holds the speed of the 1 cm and 10 cm depth contours to Ritter's speed for the
// same depth, 2 sqrt(g h0) - 3 sqrt(g h), within 10%, and prints the tip speed against 2 sqrt(g h0) for the report.
TEST(SweDamBreak, RitterDryBed) {
    const int nx = 1000; const double x0 = 50.0, t = 4.0;
    Grid g(Cfg(nx, 1, 100, 0));
    for (int i = 0; i < nx; ++i) g.setDepthUm(i, 0, XOf(g, i) < x0 ? 1000000 : 0);
    for (int k = 0; k < 160; ++k) g.step(25000);
    auto contourSpeed = [&](int32_t depthUm) {
        int last = 0;
        for (int i = 0; i < nx; ++i) if (g.depthUm(i, 0) > depthUm) last = i;
        return (XOf(g, last) + 0.05 - x0) / t;
    };
    const double c0 = std::sqrt(kG * 1.0), tip = 2.0 * c0;
    double tipSpeed = contourSpeed(g.config().wetEpsUm);
    for (double hc : { 0.01, 0.1 }) {
        double got = contourSpeed((int32_t)(hc * 1e6)), want = 2.0 * c0 - 3.0 * std::sqrt(kG * hc);
        std::printf("[ swe ] Ritter: %.0f cm contour speed %.3f m/s (analytic %.3f, err %.2f%%)\n", hc * 100, got, want,
                    100 * std::fabs(got - want) / want);
        EXPECT_LT(std::fabs(got - want) / want, 0.10) << hc;
    }
    double hDam = 0.5 * (HOf(g, 499) + HOf(g, 500));
    std::printf("[ swe ] Ritter: wet tip (> 1 mm) speed %.3f m/s against 2 sqrt(g h0) = %.3f (%.1f%% slower), depth at "
                "the dam %.4f m (analytic %.4f, err %.2f%%)\n", tipSpeed, tip, 100 * (tip - tipSpeed) / tip, hDam,
                4.0 / 9.0, 100 * std::fabs(hDam - 4.0 / 9.0) / (4.0 / 9.0));
    EXPECT_LT(std::fabs(hDam - 4.0 / 9.0) / (4.0 / 9.0), 0.05);
    EXPECT_EQ(g.massErrorUm(), 0);
}

// (#6008) A river's bed (RiverBed): its n up to its own level, the grid's for what stands over it; no step at the level.
TEST(SweRiverBed, TheRoughnessIsForTheRiversOwnWater) {
    using swe::RiverBed;
    EXPECT_EQ(RiverBed::MixE4(5000, 300, 800000, 1000), 5000);
    EXPECT_EQ(RiverBed::MixE4(5000, 300, 800000, 800000), 5000);
    EXPECT_NEAR((double)RiverBed::MixE4(5000, 300, 800000, 800100), 5000, 20);
    EXPECT_EQ(RiverBed::MixE4(5000, 300, 0, 800000), 300);      // the ground is over the river
    EXPECT_EQ(RiverBed::MixE4(200, 300, 800000, 800000), 300);  // never smoother than the grid
    EXPECT_NEAR((double)RiverBed::MixE4(10000, 300, 1000000, 2000000000), 300, 1); // deepest there is: no overflow
    // the flow at 1.6 m: 0.8^(5/3) / 0.5 + (1.6^(5/3) - 0.8^(5/3)) / 0.03
    const double low = std::pow(0.8, 5.0 / 3), all = std::pow(1.6, 5.0 / 3);
    EXPECT_NEAR((double)RiverBed::MixE4(5000, 300, 800000, 1600000), 1e4 * all / (low / 0.5 + (all - low) / 0.03), 2);
}

// (#6008) A river `fall` a metre that its bed (n) holds 0.8 m deep, 1 m columns; over its level the n of Froude 1.5
// (s0sites::RiverRoughness: 0.2 sqrt(fall)). `overM` more water in the first 60 m; rough false: n = 0.03 for all of it.
Grid HeldRiver(int nx, double fall, double n, bool rough, double overM) {
    constexpr double h0 = 0.8;
    const double u0 = std::pow(h0, 2.0 / 3) * std::sqrt(fall) / n;
    Config c = Cfg(nx, 1, 1000, 300);
    c.edge[East] = Edge::ManningOutflow;
    c.edgeSlopeE6[East] = (int)(1e6 * fall);
    auto bedOf = [&](int i) { return (int32_t)((nx - i) * 1000000 * fall); };
    if (rough) {
        auto river = std::make_shared<swe::RiverBed>();
        for (int i = 0; i < nx; ++i) {
            river->nE4.push_back((uint16_t)(n * 1e4));
            river->overE4.push_back((uint16_t)(2000 * std::sqrt(fall)));
            river->levelUm.push_back(bedOf(i) + (int32_t)(h0 * 1e6));
        }
        c.river = river;
    }
    Grid g(c);
    for (int i = 0; i < nx; ++i) {
        g.setBedUm(i, 0, bedOf(i));
        g.setDepthUm(i, 0, (int32_t)(1e6 * (h0 + (i < 60 ? overM : 0))));
        if (i > 0) g.setFaceVelE9(0, i, 0, (int64_t)(1e9 * u0));
    }
    g.setSourceMm3s(0, 0, (int64_t)(1e9 * u0 * h0));
    return g;
}

// (#6008) Ruling 2026-12-24: in a natural river's bed a wave may come up to 20% later than over the same water on n = 0.03 (the
// front: 0.3 m over the river). The limit is for beds up to 3 cm a metre. Real rivers here fall 5.9 to 11.6 too: there the wave is
// later than that (27% at 5, 36% at 8, 47% at 12), accepted the same day, as the n = 0.03 it is measured against runs over Froude 2.
TEST(SweRiverBed, AWaveInARiversBedIsAtMostAFifthLate) {
    const int where[3] = { 100, 160, 260 };
    for (const double over : { 1.0, 2.5 }) {
        double at[2][3] = { { -1, -1, -1 }, { -1, -1, -1 } };
        for (const bool rough : { false, true }) {
            Grid g = HeldRiver(400, 0.03, 0.5, rough, over);
            for (int t = 1; t <= 4800 && at[rough][2] < 0; ++t) {
                g.step(25000);
                for (int k = 0; k < 3; ++k)
                    if (at[rough][k] < 0 && HOf(g, where[k]) > 0.8 + 0.3) at[rough][k] = t * 0.025;
            }
            EXPECT_EQ(g.massErrorUm(), 0);
        }
        for (int k = 0; k < 3; ++k) {
            std::printf("[ swe ] a dam's wave %.1f m over a river: %.2f s, on n = 0.03 %.2f s (%+.1f%%)\n", over, at[1][k], at[0][k], 100 * (at[1][k] / at[0][k] - 1));
            ASSERT_GT(at[1][k], 0);
            EXPECT_LT(std::fabs(at[1][k] / at[0][k] - 1), 0.20) << over << " m, place " << k;
        }
    }
}

// (#6008) and everywhere else within 10%: a dam's wave down a valley floor 24 m wide, the river 4 m of it in a bed 0.8 m deep. The
// river stands at its level; the wave (0.3 m on the floor) on the floor 8 m from the river, against the same with no river's bed.
TEST(SweRiverBed, AWaveOnTheValleyFloorIsNotSlowed) {
    constexpr int nx = 300, ny = 24, kR0 = 10, kR1 = 14;
    constexpr double fall = 0.03;
    const int where[3] = { 100, 160, 260 };
    double at[2][3] = { { -1, -1, -1 }, { -1, -1, -1 } };
    for (const bool rough : { false, true }) {
        Config c = Cfg(nx, ny, 1000, 300);
        c.edge[East] = Edge::ManningOutflow;
        c.edgeSlopeE6[East] = 30000;
        auto floorOf = [&](int i) { return (int32_t)((nx - i) * 1000000 * fall) + 800000; };
        if (rough) {
            auto river = std::make_shared<swe::RiverBed>();
            for (int j = 0; j < ny; ++j)
                for (int i = 0; i < nx; ++i) {
                    const bool in = j >= kR0 && j < kR1;
                    river->nE4.push_back(in ? 5000 : 300);
                    river->overE4.push_back(in ? 346 : 300);
                    river->levelUm.push_back(in ? floorOf(i) : 0);
                }
            c.river = river;
        }
        Grid g(c);
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                const bool in = j >= kR0 && j < kR1;
                g.setBedUm(i, j, floorOf(i) - (in ? 800000 : 0));
                g.setDepthUm(i, j, (in ? 800000 : 0) + (i < 60 ? 2500000 : 0));
            }
        for (int t = 1; t <= 4000 && at[rough][2] < 0; ++t) {
            g.step(25000);
            for (int k = 0; k < 3; ++k)
                if (at[rough][k] < 0 && g.depthUm(where[k], 2) > 300000) at[rough][k] = t * 0.025;
        }
        EXPECT_EQ(g.massErrorUm(), 0);
    }
    for (int k = 0; k < 3; ++k) {
        std::printf("[ swe ] a dam's wave on a valley floor beside a river: %.2f s, without its bed %.2f s (%+.1f%%)\n", at[1][k], at[0][k], 100 * (at[1][k] / at[0][k] - 1));
        ASSERT_GT(at[0][k], 0);
        ASSERT_GT(at[1][k], 0);
        EXPECT_LT(std::fabs(at[1][k] / at[0][k] - 1), 0.10) << "place " << k;
    }
}

// (#6008) A river nobody touches has no surges, however steep: 5 minutes, the last of them within 10 cm of its level. (With
// n = 0.03 over the level, 8% made waves up to 0.85 m high.) A step in its discharge can still start some: feed x1.2 did at 5%.
TEST(SweRiverBed, ASteepRiverIsCalm) {
    for (const double fall : { 0.03, 0.05, 0.08, 0.12 })
        for (const double n : { 0.5, 0.2 }) {
            Grid g = HeldRiver(400, fall, n, true, 0);
            double lo = 0, hi = 0;
            for (int t = 1; t <= 12000; ++t) {
                g.step(25000);
                for (int i = 100; t > 9600 && i < 300; ++i) { lo = std::min(lo, HOf(g, i) - 0.8); hi = std::max(hi, HOf(g, i) - 0.8); }
            }
            std::printf("[ swe ] a river down %.0f%%, n %.1f: %+.3f..%+.3f m off its level\n", 100 * fall, n, lo, hi);
            EXPECT_GT(lo, -0.10) << fall << ", " << n;
            EXPECT_LT(hi, 0.10) << fall << ", " << n;
            EXPECT_EQ(g.massErrorUm(), 0);
        }
}

// Gate: Manning normal depth within 2%. A 300 m channel of 1 m columns at slope 1e-3, n = 0.03, 1 m^3/s per metre
// fed into the top column, a Manning rating at the outlet; started at 0.5 m, run 15 minutes of sim.
TEST(SweManning, NormalDepth) {
    const int nx = 300;
    Config c = Cfg(nx, 1, 1000, 300);
    c.edge[East] = Edge::ManningOutflow; c.edgeSlopeE6[East] = 1000;
    Grid g(c);
    for (int i = 0; i < nx; ++i) { g.setBedUm(i, 0, (nx - i) * 1000); g.setDepthUm(i, 0, 500000); }
    g.setSourceMm3s(0, 0, 1000000000);
    for (int k = 0; k < 36000; ++k) g.step(25000);
    double hn = std::pow(1.0 * 0.03 / std::sqrt(1e-3), 0.6), sum = 0, worst = 0;
    for (int i = 100; i < 200; ++i) { sum += HOf(g, i); worst = std::max(worst, std::fabs(HOf(g, i) - hn) / hn); }
    double mean = sum / 100.0, q = g.qxE9(150, 0) * 1e-9;
    std::printf("[ swe ] Manning: mean depth %.4f m over x 100-200 (analytic %.4f, err %.2f%%, worst column %.2f%%), "
                "q %.4f m^2/s\n", mean, hn, 100 * std::fabs(mean - hn) / hn, 100 * worst, q);
    EXPECT_LT(std::fabs(mean - hn) / hn, 0.02);
    EXPECT_LT(worst, 0.02);
    EXPECT_NEAR(q, 1.0, 0.02);
    EXPECT_EQ(g.massErrorUm(), 0);
}

// (#4176) A Manning outlet takes only the flow's part square to its face: uniform 1 m/s, 1 m deep, at 0, 30 and 59 degrees
// to square, on each side. What leaves the edge column is what comes in from the column behind, h V cos a. Straight flow gives
// the rating's own speed to the last bit.
TEST(SweManning, SlantedOutletPassesTheInflow) {
    constexpr int n = 16, m = n / 2;
    for (const Side side : { West, East, South, North })
        for (const double deg : { 0.0, 30.0, 59.0 }) {
            const bool x = side == West || side == East;
            const int out = side == West || side == South ? -1 : 1;
            Config c = Cfg(n, n, 1000, 300);
            c.edge[side] = Edge::ManningOutflow;
            c.edgeSlopeE6[side] = 900;      // sqrt(S) h^(2/3) / n = 1 m/s at 1 m
            const int64_t cbrt = CbrtE4(1000000), rating = cbrt * cbrt * 10; // 1e-9 m/s; CbrtE4 is 0.02% under here
            Grid g(c);
            for (int j = 0; j < n; ++j)
                for (int i = 0; i < n; ++i) g.setDepthUm(i, j, 1000000);
            const int64_t square = std::llround(1e9 * std::cos(deg * 3.14159265358979323846 / 180));
            const int64_t along = std::llround(1e9 * std::sin(deg * 3.14159265358979323846 / 180));
            for (int j = 0; j <= n; ++j)
                for (int i = 0; i <= n; ++i) {
                    g.setFaceVelE9(0, i, j, x ? out * square : along);
                    g.setFaceVelE9(1, i, j, x ? along : out * square);
                }
            g.step(1000);
            const int edge = out > 0 ? n : 0, col = out > 0 ? n - 1 : 0;
            const int64_t u = out * g.faceVelE9(x ? 0 : 1, x ? edge : m, x ? m : edge);
            if (deg == 0) EXPECT_EQ(u, rating) << "side " << side;
            EXPECT_NEAR((double)u, (double)square * rating / 1e9, 1e4) << "side " << side << ", " << deg;
            EXPECT_NEAR(g.depthUm(x ? col : m, x ? m : col), 1000000, 1) << "side " << side << ", " << deg;
            EXPECT_EQ(g.massErrorUm(), 0);
        }
}

// Gate: a small gravity wave crosses a flat 1 m pool at sqrt(g h) within 5%.
TEST(SweWave, SpeedSqrtGh) {
    const int nx = 800; const double x0 = 50.0;
    Grid g(Cfg(nx, 1, 250, 0));
    for (int i = 0; i < nx; ++i) {
        double d = XOf(g, i) - x0;
        g.setDepthUm(i, 0, (int32_t)std::lround(1e6 * (1.0 + 0.01 * std::exp(-d * d / (2.0 * 2.0 * 2.0)))));
    }
    auto peak = [&](void) {                // right-going crest, sub-column by a parabola through the top 3
        int best = -1;
        for (int i = 0; i < nx; ++i)
            if (XOf(g, i) > x0 + 1.0 && (best < 0 || g.depthUm(i, 0) > g.depthUm(best, 0))) best = i;
        double ym = HOf(g, best - 1), y0 = HOf(g, best), yp = HOf(g, best + 1);
        double den = ym - 2 * y0 + yp, off = den != 0 ? 0.5 * (ym - yp) / den : 0.0;
        return XOf(g, best) + off * 0.25;
    };
    for (int k = 0; k < 80; ++k) g.step(25000);     // 2 s
    double xa = peak();
    for (int k = 0; k < 240; ++k) g.step(25000);    // 8 s
    double xb = peak(), speed = (xb - xa) / 6.0, want = std::sqrt(kG * 1.0);
    std::printf("[ swe ] wave: crest speed %.4f m/s (sqrt(g h) %.4f, err %.2f%%)\n", speed, want,
                100 * std::fabs(speed - want) / want);
    EXPECT_LT(std::fabs(speed - want) / want, 0.05);
}

// Gate: identical state hash on 1 and 8 threads, at other tile sizes, and with sleep off. A 2D dam break over a random
// bed with sources, a sink and two outflow edges.
uint64_t ThreadScene(JobSystem* js, int tile, bool sleep, int* awake) {
    Config c = Cfg(96, 80, 1000);
    c.tileSize = tile; c.sleep = sleep;
    c.edge[East] = Edge::ManningOutflow; c.edgeSlopeE6[East] = 1000;
    c.edge[South] = Edge::FreeOutflow;
    Grid g(c);
    g.setJobs(js);
    RandomBed(g, 21, 0, 400000);
    for (int j = 0; j < 80; ++j)
        for (int i = 0; i < 96; ++i) if (i < 30 && j > 20) g.setDepthUm(i, j, 2500000 - g.bedUm(i, j));
    g.setSourceMm3s(5, 70, 2000000000);
    g.setSourceMm3s(60, 40, -300000000);
    for (int k = 0; k < 160; ++k) g.step(25000);
    EXPECT_EQ(g.massErrorUm(), 0);
    if (awake) *awake = g.awakeTiles();
    return g.stateHash();
}

TEST(SweThreads, HashIndependentOfThreadsTilesAndSleep) {
    int awake = 0;
    uint64_t ref = ThreadScene(nullptr, 16, true, &awake);
    JobSystem js(8), js4(4);
    EXPECT_EQ(ThreadScene(&js4, 16, true, nullptr), ref) << "4 threads";
    EXPECT_EQ(ThreadScene(&js, 16, true, nullptr), ref) << "8 threads";
    EXPECT_EQ(ThreadScene(&js, 7, true, nullptr), ref) << "8 threads, 7x7 tiles";
    EXPECT_EQ(ThreadScene(nullptr, 1000, true, nullptr), ref) << "one tile";
    EXPECT_EQ(ThreadScene(&js, 16, false, nullptr), ref) << "sleep off";
    std::printf("[ swe ] thread scene: hash %016llx, %d of %d tiles awake at the end\n", (unsigned long long)ref, awake,
                ((96 + 15) / 16) * ((80 + 15) / 16));
}

// ---- (#6073) columns with a lid ----
// Random beds, lids over a third of the columns, lakes, a source and a sink: no lidded column over its lid after any substep, mass
// exact, and the same state for any tile size, thread count and with sleep off.
struct RoofRun { uint64_t hash = 0; int64_t over = 0, mass = 0, full = 0; };
RoofRun RunRoofs(int tile, bool sleep, JobSystem* js) {
    Config c = Cfg(70, 53, 1000);
    c.tileSize = tile; c.sleep = sleep;
    Grid g(c);
    g.setJobs(js);
    RandomBed(g, 6073, 0, 3000000);
    Lcg r(77);
    for (int j = 0; j < g.ny(); ++j)
        for (int i = 0; i < g.nx(); ++i) {
            const bool roofed = r.range(0, 2) == 0;
            const int32_t head = r.range(0, 1500000);
            if (roofed) g.setLidUm(i, j, g.bedUm(i, j) + head);
            else if (i < 35) g.setDepthUm(i, j, std::max(0, 5000000 - g.bedUm(i, j)));
        }
    g.setSourceMm3s(50, 20, 2000000000);
    g.setSourceMm3s(10, 40, -1000000000);
    RoofRun out;
    for (int n = 0; n < 2400; ++n) {
        g.step(25000);
        out.mass = std::max<int64_t>(out.mass, std::llabs(g.massErrorUm()));
        out.full = 0;
        for (int j = 0; j < g.ny(); ++j)
            for (int i = 0; i < g.nx(); ++i) {
                if (g.lidUm(i, j) == kNoLidUm) continue;
                out.over = std::max(out.over, g.surfaceUm(i, j) - g.lidUm(i, j));
                out.full += g.surfaceUm(i, j) == g.lidUm(i, j);
            }
    }
    out.hash = g.stateHash();
    return out;
}

TEST(SweRoof, NeverOverTheLidAnySplit) {
    const RoofRun a = RunRoofs(16, true, nullptr);
    EXPECT_EQ(a.over, 0);
    EXPECT_EQ(a.mass, 0);
    EXPECT_GT(a.full, 0) << "the lids are reached (71 columns stand exactly at theirs at the end)";
    JobSystem js(3);
    EXPECT_EQ(RunRoofs(16, false, nullptr).hash, a.hash) << "sleep off";
    EXPECT_EQ(RunRoofs(8, true, nullptr).hash, a.hash) << "tile 8";
    EXPECT_EQ(RunRoofs(16, true, &js).hash, a.hash) << "4 threads";
}

// A row of columns: a lake, a full tunnel, and at its far end a lower pool or rock. Water goes through to the pool; at a dead end
// everything comes to rest and sleeps, the tunnel full to its lid and the lake above it. Taking the lids off lets it rise.
TEST(SweRoof, FullTunnelPassesWaterOrSleeps) {
    for (const bool pool : { true, false }) {
        Grid g(Cfg(48, 1, 1000));
        for (int i = 0; i < 48; ++i) {
            const bool tun = i >= 16 && i < 32;
            g.setBedUm(i, 0, i >= 32 && !pool ? 9000000 : 0);
            if (tun) g.setLidUm(i, 0, 1000000);
            g.setDepthUm(i, 0, i < 16 ? 4000000 : tun ? 1000000 : 0);
        }
        const int64_t start = g.totalUm();
        for (int n = 0; n < 40 * 600; ++n) {
            g.step(25000);
            for (int i = 16; i < 32; ++i) ASSERT_LE(g.depthUm(i, 0), 1000000) << "step " << n << " column " << i;
        }
        EXPECT_EQ(g.totalUm(), start);
        std::printf("[ roof ] %s: lake %.3f m, tunnel end %.3f m, past it %.3f m, %d tiles awake\n", pool ? "pool" : "dead end",
                    HOf(g, 2), HOf(g, 31), HOf(g, 40), g.awakeTiles());
        if (pool) {
            EXPECT_GT(g.depthUm(40, 0), 1000000) << "the pool fills through the tunnel";
            continue;
        }
        EXPECT_EQ(g.awakeTiles(), 0);
        for (int i = 16; i < 32; ++i) EXPECT_EQ(g.depthUm(i, 0), 1000000);
        for (int i = 16; i < 32; ++i) g.setLidUm(i, 0, kNoLidUm);
        for (int n = 0; n < 40 * 600; ++n) g.step(25000);
        EXPECT_NEAR(HOf(g, 31), 2.5, 0.05);
        EXPECT_EQ(g.totalUm(), start);
    }
}

// A sloshing lake beside a full tunnel moves bit for bit as beside a rock wall: the limit gives it no push and takes none.
TEST(SweRoof, FullTunnelIsAWallToTheLake) {
    auto scene = [](bool tunnel) {
        auto g = std::make_unique<Grid>(Cfg(32, 16, 1000));
        for (int j = 0; j < 16; ++j)
            for (int i = 0; i < 32; ++i) {
                const bool tun = tunnel && i >= 16 && j >= 6 && j < 9;
                g->setBedUm(i, j, i < 16 || tun ? 0 : 20000000);
                if (tun) g->setLidUm(i, j, 1000000);
                g->setDepthUm(i, j, i < 16 ? (i < 5 && j < 7 ? 6500000 : 5000000) : tun ? 1000000 : 0);
            }
        return g;
    };
    const auto a = scene(true), b = scene(false);
    for (int n = 0; n < 40 * 300; ++n) {
        a->step(25000);
        b->step(25000);
        for (int j = 0; j < 16; ++j)
            for (int i = 0; i < 16; ++i) ASSERT_EQ(a->depthUm(i, j), b->depthUm(i, j)) << "step " << n << " column " << i << ", " << j;
    }
    std::printf("[ roof ] lake corner %.3f m, middle %.3f m after 300 s\n", HOf(*a, 0, 0), HOf(*a, 8, 8));
}

// ---- (#6092) cut columns ----
namespace {
void RandomCuts(Grid& g, uint64_t seed) { // an open rectangle in a third of the columns, now and then an edge of it shut
    Lcg r(seed);
    for (int j = 0; j < g.ny(); ++j)
        for (int i = 0; i < g.nx(); ++i) {
            if (r.range(0, 2)) continue;
            Cut c;
            c.topUm = g.bedUm(i, j) + r.range(100000, 3000000);
            const int x0 = r.range(0, 8), x1 = r.range(x0 + 7, 15), y0 = r.range(0, 7), y1 = r.range(y0 + 8, 15);
            const uint16_t row = (uint16_t)((0xffffu >> (15 - x1)) & (0xffffu << x0));
            for (int y = y0; y <= y1; ++y) {
                c.mask[y] = row;
                if (x0 == 0) c.edge[West] |= (uint16_t)(1u << y);
                if (x1 == 15) c.edge[East] |= (uint16_t)(1u << y);
            }
            if (y0 == 0) c.edge[South] = row;
            if (y1 == 15) c.edge[North] = row;
            if (r.range(0, 4) == 0) c.edge[r.range(0, 3)] = 0;
            g.setCut(i, j, c);
        }
}
} // namespace

// The level and the volume are one another's inverse, over and under the parts' top, and the share is never under a quarter.
TEST(SweCut, LevelAndVolume) {
    Grid g(Cfg(40, 40, 1000));
    RandomBed(g, 3, 0, 1000000);
    RandomCuts(g, 4);
    Lcg r(5);
    for (int j = 0; j < 40; ++j)
        for (int i = 0; i < 40; ++i) {
            const int64_t level = g.bedUm(i, j) + r.range(0, 5000000);
            g.setDepthUm(i, j, (int32_t)g.volumeAtUm(i, j, level));
            EXPECT_LE(g.surfaceUm(i, j), level);
            EXPECT_GE(g.surfaceUm(i, j), level - 4);
        }
    EXPECT_EQ(g.massErrorUm(), 0);
}

// A lake at rest over random beds and cuts: no flow at all, asleep after a substep.
TEST(SweCut, LakeAtRestSleeps) {
    for (int seed = 1; seed <= 5; ++seed) {
        Grid g(Cfg(64, 48, 1000));
        RandomBed(g, (uint64_t)seed, 0, 4000000);
        RandomCuts(g, (uint64_t)seed + 100);
        g.fillToLevelUm(2500000);
        const uint64_t before = g.stateHashFull();
        for (int n = 0; n < 100; ++n) g.step(25000);
        EXPECT_EQ(g.stateHash(), before);
        EXPECT_EQ(g.awakeTiles(), 0);
        EXPECT_TRUE(AllFacesZero(g));
    }
}

struct CutRun { uint64_t hash = 0; int64_t mass = 0, low = 0; };
CutRun RunCuts(int tile, bool sleep, JobSystem* js) {
    Config c = Cfg(70, 53, 1000);
    c.tileSize = tile; c.sleep = sleep;
    Grid g(c);
    g.setJobs(js);
    RandomBed(g, 6092, 0, 3000000);
    RandomCuts(g, 12);
    Lcg r(13);
    for (int j = 0; j < g.ny(); ++j)
        for (int i = 0; i < g.nx(); ++i) {
            if (r.range(0, 9) == 0) g.setLidUm(i, j, g.bedUm(i, j) + r.range(0, 1500000));
            else if (i < 35) g.setDepthUm(i, j, (int32_t)std::max<int64_t>(0, g.volumeAtUm(i, j, 5000000)));
        }
    g.setSourceMm3s(50, 20, 2000000000);
    g.setSourceMm3s(10, 40, -1000000000);
    CutRun out;
    for (int n = 0; n < 400; ++n) {
        g.step(25000);
        out.mass = std::max<int64_t>(out.mass, std::llabs(g.massErrorUm()));
        if (n == 200) g.setCut(20, 20, Cut{});     // an edit in the water
    }
    for (int j = 0; j < g.ny(); ++j)
        for (int i = 0; i < g.nx(); ++i) out.low = std::min<int64_t>(out.low, g.depthUm(i, j));
    out.hash = g.stateHash();
    return out;
}

TEST(SweCut, MassAndHashAnySplit) {
    const CutRun a = RunCuts(16, true, nullptr);
    EXPECT_EQ(a.mass, 0);
    EXPECT_GE(a.low, 0);
    JobSystem js(3);
    EXPECT_EQ(RunCuts(16, false, nullptr).hash, a.hash) << "sleep off";
    EXPECT_EQ(RunCuts(8, true, nullptr).hash, a.hash) << "tile 8";
    EXPECT_EQ(RunCuts(16, true, &js).hash, a.hash) << "4 threads";
}

// A pond of two levels 0.1 m apart calms down over cuts as it does without: they feed no motion. (Neither falls asleep within an hour.)
TEST(SweCut, ASloshingPondCalmsDown) {
    for (const bool cuts : { false, true }) {
        Grid g(Cfg(24, 16, 1000));
        RandomBed(g, 31, 0, 200000);
        if (cuts) RandomCuts(g, 32);
        for (int j = 0; j < 16; ++j)
            for (int i = 0; i < 24; ++i) g.setDepthUm(i, j, (int32_t)g.volumeAtUm(i, j, i < 12 ? 500000 : 400000));
        auto fastest = [&](int seconds) { // face speed over the next seconds, mm/s
            int64_t v = 0;
            for (int n = 0; n < seconds * 40; ++n) {
                g.step(25000);
                for (int j = 0; j < 16; ++j)
                    for (int i = 0; i < 24; ++i) v = std::max({ v, (int64_t)std::llabs(g.faceVelE9(0, i, j)), (int64_t)std::llabs(g.faceVelE9(1, i, j)) });
            }
            return v / 1000000;
        };
        const int64_t first = fastest(60);
        for (int n = 0; n < 1200 * 40; ++n) g.step(25000);
        const int64_t last = fastest(60);
        std::printf("[ cut ] pond %s cuts: up to %lld mm/s in the first minute, %lld after 21 minutes\n", cuts ? "with" : "without",
                    (long long)first, (long long)last);
        EXPECT_LT(last * 2, first) << cuts;
        EXPECT_EQ(g.massErrorUm(), 0);
    }
}

// Cuts that lie under their column's bed, or were taken away again, leave the plain arithmetic: the same state bit for bit.
TEST(SweCut, NoOpenCutChangesNothing) {
    auto run = [](int mode) {
        Grid g(Cfg(40, 32, 1000));
        RandomBed(g, 9, 1000000, 3000000);
        if (mode) RandomCuts(g, 10);
        if (mode)
            for (int j = 0; j < 32; ++j)
                for (int i = 0; i < 40; ++i) {
                    Cut c = g.cut(i, j);
                    if (c.topUm == INT32_MIN) continue;
                    c.topUm = 900000;
                    g.setCut(i, j, mode == 1 ? c : Cut{});
                }
        for (int j = 0; j < 32; ++j)
            for (int i = 0; i < 15; ++i) g.setDepthUm(i, j, 4000000 - g.bedUm(i, j));
        for (int n = 0; n < 800; ++n) g.step(25000);
        return g.stateHash();
    };
    const uint64_t plain = run(0);
    EXPECT_EQ(run(1), plain);
    EXPECT_EQ(run(2), plain);
}

// A copy (Sites' absorb) takes the cuts along: both step on alike.
TEST(SweCut, AbsorbTakesTheCuts) {
    Grid a(Cfg(32, 32, 1000)), b(Cfg(32, 32, 1000));
    RandomBed(a, 21, 0, 2000000);
    RandomCuts(a, 22);
    for (int i = 0; i < 12; ++i) a.setDepthUm(i, 5, 3000000);
    for (int n = 0; n < 50; ++n) a.step(25000);
    ASSERT_TRUE(b.absorb(a, 0, 0));
    for (int n = 0; n < 200; ++n) { a.step(25000); b.step(25000); }
    EXPECT_EQ(a.stateHash(), b.stateHash());
}

// Sleep: a local disturbance in a big lake at rest wakes only the tiles the wave has reached.
TEST(SweSleep, LocalDisturbanceWakesOnlyNearbyTiles) {
    Grid g(Cfg(128, 128, 1000));
    g.fillToLevelUm(1000000);
    g.substep(10000);
    EXPECT_EQ(g.awakeTiles(), 0);
    g.setDepthUm(20, 20, 1010000);         // +1 cm in one column
    // 0.2 s: the wave has gone < 1 m; an explicit stencil reaches at most one column per substep (20 columns), so at
    // most the 3x3 tiles round column 20 can be awake out of 64
    for (int k = 0; k < 20; ++k) g.substep(10000);
    EXPECT_GT(g.awakeTiles(), 0);
    EXPECT_LE(g.awakeTiles(), 9);
    EXPECT_EQ(g.massErrorUm(), 0);
}

// ---- Films dry up (#4903, kFilmDryUm) ----
constexpr int kFilmWindowTicks = (int)(kFilmDryWindowUs / 25000);
constexpr int32_t kFilmLossUm = (int32_t)(kFilmDryUmPerS * kFilmDryWindowUs / 1000000);

// A film left alone keeps its water through the window it was put in, then loses kFilmLossUm a window until it is gone,
// all of it in the ledger. Films deep enough to flow (over wetEpsUm) sit in one-column hollows here, so nothing moves.
// kFilmDryUm (and more) is no film, and water that is none and stands against a film keeps it: a puddle's rim and a
// lake's shore (one column wide) stay to the micrometre; a film above the lake's level goes.
TEST(SweFilm, DriesAtTheSetRateNotAtAShore) {
    Grid g(Cfg(64, 48, 1000));
    for (int j = 0; j < 48; ++j)
        for (int i = 32; i < 64; ++i) g.setBedUm(i, j, i < 48 ? 0 : i == 48 ? 997000 : 2000000);  // a lake bed, its shore, a bank
    for (int j = 0; j < 48; ++j)
        for (int i = 32; i < 49; ++i) g.setDepthUm(i, j, (int32_t)(1000000 - g.bedUm(i, j)));     // the lake: 3 mm over its shore
    for (int j = 0; j < 48; ++j) g.setBedUm(31, j, 3000000);                                      // a wall west of it
    const int F[5] = { 1, 100, 999, 2550, kFilmDryUm - 1 };
    for (int f = 0; f < 5; ++f) { g.setBedUm(3 + 5 * f, 5, -F[f]); g.setDepthUm(3 + 5 * f, 5, F[f]); }
    g.setDepthUm(55, 20, 700);                    // on the bank, over the lake's level
    g.setBedUm(5, 20, 300 - kFilmDryUm);
    g.setDepthUm(5, 20, kFilmDryUm);              // a puddle exactly deep enough: no film
    for (int d : { -1, 1 }) { g.setDepthUm(5 + d, 20, 300); g.setDepthUm(5, 20 + d, 300); }      // its rim, at its level
    g.setDepthUm(7, 20, 300);                     // one further: a film beside a film
    const int64_t v0 = g.totalUm();
    int asleep = 0;
    const int windows = kFilmDryUm / kFilmLossUm + 3;
    for (int w = 1; w <= windows; ++w) {
        for (int k = 0; k < kFilmWindowTicks; ++k) { if (k == kFilmWindowTicks - 1) asleep += g.awakeTiles() == 0; g.step(25000); }
        const int32_t loss = (w - 1) * kFilmLossUm;
        for (int f = 0; f < 5; ++f) ASSERT_EQ(g.depthUm(3 + 5 * f, 5), std::max(0, F[f] - loss)) << "window " << w;
        ASSERT_EQ(g.depthUm(55, 20), std::max(0, 700 - loss));
        ASSERT_EQ(g.depthUm(7, 20), std::max(0, 300 - loss));
        ASSERT_EQ(g.depthUm(5, 20), kFilmDryUm);
        for (int d : { -1, 1 }) { ASSERT_EQ(g.depthUm(5 + d, 20), 300); ASSERT_EQ(g.depthUm(5, 20 + d), 300); }
        for (int j = 0; j < 48; ++j) ASSERT_EQ(g.depthUm(48, j), 3000) << "the shore";
        for (int j = 0; j < 48; ++j) ASSERT_EQ(g.depthUm(40, j), 1000000);
        ASSERT_EQ(g.totalUm() + g.ledger().evaporated, v0);
        ASSERT_EQ(g.massErrorUm(), 0);
        ASSERT_EQ(g.stateHash(), g.stateHashFull());
    }
    EXPECT_EQ(asleep, windows) << "a loss that wakes a tile does not keep it awake";
    EXPECT_EQ(g.ledger().evaporated, 1 + 100 + 999 + 2550 + kFilmDryUm - 1 + 700 + 300);
}

// A film no deeper than wetEpsUm, with nothing deeper beside it, dries with its tile asleep: the loss wakes nothing.
TEST(SweFilm, ThinFilmsDryAsleep) {
    Grid g(Cfg(64, 48, 1000));
    const int F[4] = { 1, 100, 550, g.config().wetEpsUm };
    for (int f = 0; f < 4; ++f) g.setDepthUm(3 + 5 * f, 5, F[f]);
    const int windows = g.config().wetEpsUm / kFilmLossUm + 2;
    for (int w = 1; w <= windows; ++w) {
        for (int k = 0; k < kFilmWindowTicks; ++k) g.step(25000);     // the last one takes the loss
        ASSERT_EQ(g.awakeTiles(), 0) << "window " << w;
        for (int f = 0; f < 4; ++f) ASSERT_EQ(g.depthUm(3 + 5 * f, 5), std::max(0, F[f] - (w - 1) * kFilmLossUm)) << "window " << w;
    }
    EXPECT_EQ(g.totalUm(), 0);
    EXPECT_EQ(g.massErrorUm(), 0);
}

// A sheet spreading from a small source on flat ground or a slope of 1 or 5 mm/m: nothing dries in the 1 to 10 minutes it is
// fed, whatever the sheet's depth. Once the source stops, its flow falls under kFilmFedUmPerS, which feeds nothing, and it
// dries completely. The same at 25 ms and at 6.25 ms a substep, and with the limit at 0.7 um/s (the margin below it).
TEST(SweFilm, FedSheetStaysStoppedSheetDries) {
    struct S { int64_t rate; int secs, slopeUm; };
    struct R { S s; int64_t dt; int fedNm; int films = 0, dryS = 0; int64_t driedFed = 0, left = 0, dried = 0, sourced = 0, massError = 0; bool still = false; int awake = 0; };
    auto run = [](S s, int64_t dt, int fedNm) {
        constexpr int n = 64;
        R r{ s, dt, fedNm };
        Config c = Cfg(n, n, 1000);
        c.filmFedNmPerS = fedNm;
        Grid g(c);
        for (int j = 0; j < n; ++j) for (int i = 0; i < n; ++i) g.setBedUm(i, j, (n - 1 - i) * s.slopeUm);
        const int si = s.slopeUm ? 12 : n / 2;
        const int perS = (int)(1000000 / dt);
        g.setSourceMm3s(si, n / 2, s.rate);
        for (int k = 0; k < s.secs * perS; ++k) g.step(dt);
        r.driedFed = g.ledger().evaporated;
        for (int k = 0; k < n * n; ++k) r.films += g.depthUm(k % n, k / n) > 0 && g.depthUm(k % n, k / n) < kFilmDryUm;
        g.setSourceMm3s(si, n / 2, 0);
        int k = 0;
        for (; k < 1200 * perS && g.totalUm() > 0; ++k) { g.step(dt); r.massError = std::max<int64_t>(r.massError, std::llabs(g.massErrorUm())); }
        r.dryS = k / perS;
        r.left = g.totalUm();
        r.dried = g.ledger().evaporated;
        r.sourced = g.ledger().sourced;
        for (int q = 0; q < 2; ++q) g.step(dt);
        r.still = g.still();
        r.awake = g.awakeTiles();
        return r;
    };
    std::vector<std::future<R>> runs;
    for (int fedNm : { kFilmFedUmPerS * 1000, 700 })
      for (int64_t dt : { 25000, 6250 })
        for (const S s : { S{ 16667, 600, 0 }, S{ 1000000, 600, 0 }, S{ 16667, 600, 1000 }, S{ 1000000, 60, 1000 }, S{ 16667, 600, 5000 }, S{ 1000000, 60, 5000 } })
            runs.push_back(std::async(std::launch::async, run, s, dt, fedNm));
    for (auto& f : runs) {
        const R r = f.get();
        std::printf("[ swe film ] fed from %d nm/s: source %lld mm3/s for %d s on %d um/m, substeps of %lld us: %d film columns, %lld um dried while fed; %s %d s after it stopped (%lld um left)\n",
                    r.fedNm, (long long)r.s.rate, r.s.secs, r.s.slopeUm, (long long)r.dt, r.films, (long long)r.driedFed, r.left ? "NOT dry" : "dry", r.dryS, (long long)r.left);
        EXPECT_GT(r.films, 0) << "the sheet has film columns";
        EXPECT_EQ(r.driedFed, 0) << "dried while fed";
        EXPECT_EQ(r.left, 0);
        EXPECT_EQ(r.dried, r.sourced);
        EXPECT_EQ(r.massError, 0);
        EXPECT_TRUE(r.still) << "no water and no velocity left";
        EXPECT_EQ(r.awake, 0);
    }
}

// (#5365) 1 L/min for an hour: on flat ground all of it stays; on a slope it runs 10 m to an open edge, and arrives. Nothing of it
// dries on its way, at 25 ms and at 6.25 ms a substep. (20 m take over an hour: the film
// it lays down first holds the water.)
TEST(SweFilm, TrickleArrives) {
    struct R { int slope; int64_t dt, dried, sourced, out, lastIn, lastOut, massError; int firstOut; };
    auto run = [](int slope, int64_t dt) {
        constexpr int n = 32;
        Config c = Cfg(n, n, 1000);
        if (slope) c.edge[East] = Edge::FreeOutflow;
        Grid g(c);
        for (int j = 0; j < n; ++j) for (int i = 0; i < n; ++i) g.setBedUm(i, j, (n - 1 - i) * slope);
        g.setSourceMm3s(slope ? n - 11 : n / 2, n / 2, 16667);
        R r{ slope, dt, 0, 0, 0, 0, 0, 0, -1 };
        const int perS = (int)(1000000 / dt);
        for (int s = 1; s <= 3600; ++s) {
            for (int k = 0; k < perS; ++k) g.step(dt);
            r.massError = std::max<int64_t>(r.massError, std::llabs(g.massErrorUm()));
            if (r.firstOut < 0 && g.ledger().leftEdges > 0) r.firstOut = s;
            if (s == 3000) { r.lastIn = g.ledger().sourced; r.lastOut = g.ledger().leftEdges; }
        }
        r.dried = g.ledger().evaporated;
        r.sourced = g.ledger().sourced;
        r.out = g.ledger().leftEdges;
        r.lastIn = r.sourced - r.lastIn;
        r.lastOut = r.out - r.lastOut;
        return r;
    };
    std::vector<std::future<R>> runs;
    for (int64_t dt : { 25000, 6250 }) for (int slope : { 0, 1000, 5000 }) runs.push_back(std::async(std::launch::async, run, slope, dt));
    for (auto& f : runs) {
        const R r = f.get();
        std::printf("[ swe film ] 1 L/min for 1 h on %d um/m, substeps of %lld us: %lld of %lld um dried, %lld out (first after %d s); last 600 s %lld in, %lld out\n",
                    r.slope, (long long)r.dt, (long long)r.dried, (long long)r.sourced, (long long)r.out, r.firstOut, (long long)r.lastIn, (long long)r.lastOut);
        EXPECT_EQ(r.dried, 0);
        EXPECT_EQ(r.massError, 0);
        if (r.slope) EXPECT_GT(r.out, 0) << "it arrives";
    }
}

// A lake's shore keeps the lake's water where one column of it is under kFilmDryUm (a 6 mm/m bank). A flatter bank has more
// than one, and the outer ones dry: the known limit (swe.h), printed.
TEST(SweFilm, LakeOnAGentleShore) {
    for (int slope : { 6000, 1000 }) {
        Grid g(Cfg(64, 8, 1000));
        for (int j = 0; j < 8; ++j)
            for (int i = 0; i < 64; ++i) g.setBedUm(i, j, i < 32 ? 0 : 490000 + (i - 31) * slope);
        g.fillToLevelUm(500000);
        const int64_t v0 = g.totalUm();
        for (int k = 0; k < 600 * 40; ++k) g.step(25000);
        std::printf("[ swe film ] lake 32 m wide, shore at %d um/m, 600 s: %lld of %lld um dried\n", slope, (long long)g.ledger().evaporated, (long long)v0);
        EXPECT_EQ(g.massErrorUm(), 0);
        if (slope == 6000) EXPECT_EQ(g.ledger().evaporated, 0);
    }
}

// (#6220) The window tick's worst case for the puddle walk (printed, not asserted): 1024 x 1024 of 1.5 mm film, every third
// column supplied, so the walk reaches every other one. Nothing dries.
TEST(SweFilm, WindowTickOnALargeFedFilm) {
    for (bool on : { false, true }) {
        Config c = Cfg(1024, 1024, 1000);
        c.dryPuddles = on;
        Grid g(c);
        for (int j = 0; j < 1024; ++j) for (int i = 0; i < 1024; ++i) g.setDepthUm(i, j, 1500);
        g.substep(25000);
        double sum = 0;
        for (int w = 0; w < 10; ++w) {
            for (int j = 0; j < 1024; ++j) for (int i = 0; i < 1024; i += 3) g.holdFilm(i, j);
            g.startFilmClock(kFilmDryWindowUs - 25000);
            const auto t0 = std::chrono::steady_clock::now();
            g.step(25000);
            sum += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        }
        std::printf("[ swe puddle ] window tick, 1024 x 1024 fed film, rule %s: mean %.2f ms\n", on ? "on" : "off", sum / 10);
        if (on) EXPECT_EQ(g.ledger().evaporated, 0);
    }
}

// (#6220) A bucket on flat ground, 64 x 64 m (16 sleep tiles), with the puddle rule off (today's) and on: litres left and
// tiles awake at 5, 10, 20 and 40 minutes. 1 um on a 1 m column is 1 ml.
TEST(SweFilm, PuddlesDryWhileTheySpread) {
    struct R { int litres; bool puddles; int64_t left[4]; int awake[4], goneS = -1; int64_t massError = 0; bool wall = false; };
    auto run = [](int litres, bool puddles) {
        constexpr int n = 64;
        Config c = Cfg(n, n, 1000);
        c.dryPuddles = puddles;
        Grid g(c);
        g.setDepthUm(n / 2, n / 2, litres * 1000);
        R r{ litres, puddles };
        const int mark[4] = { 300, 600, 1200, 2400 };
        for (int s = 1, m = 0; s <= 2400; ++s) {
            for (int k = 0; k < 40; ++k) g.step(25000);
            r.massError = std::max<int64_t>(r.massError, std::llabs(g.massErrorUm()));
            if (r.goneS < 0 && g.totalUm() == 0) r.goneS = s;
            for (int i = 0; i < n; ++i) r.wall |= g.depthUm(i, 0) > 0 || g.depthUm(i, n - 1) > 0 || g.depthUm(0, i) > 0 || g.depthUm(n - 1, i) > 0;
            if (m < 4 && s == mark[m]) { r.left[m] = g.totalUm(); r.awake[m] = g.awakeTiles(); ++m; }
        }
        return r;
    };
    std::vector<std::future<R>> runs;
    for (int litres : { 1000, 100 }) for (bool on : { false, true }) runs.push_back(std::async(std::launch::async, run, litres, on));
    for (auto& f : runs) {
        const R r = f.get();
        std::printf("[ swe puddle ] %d L, rule %s: left L / tiles awake at 5 min %.1f/%d, 10 min %.1f/%d, 20 min %.1f/%d, 40 min %.1f/%d; gone at %d s%s\n",
                    r.litres, r.puddles ? "on" : "off", r.left[0] / 1000.0, r.awake[0], r.left[1] / 1000.0, r.awake[1], r.left[2] / 1000.0, r.awake[2],
                    r.left[3] / 1000.0, r.awake[3], r.goneS, r.wall ? " (met a wall)" : "");
        EXPECT_EQ(r.massError, 0);
        if (r.puddles) { EXPECT_EQ(r.left[3], 0); EXPECT_EQ(r.awake[3], 0); }
    }
}

// (#6220) No water feeds a film through a wall. Column 4 is cut, its open half toward a 1 m lake and its east face shut.
TEST(SweFilm, ALakeBehindACutWallFeedsNoPuddle) {
    Cut wall;
    wall.topUm = 3000000;
    for (uint16_t& row : wall.mask) row = 0x00ff;
    wall.edge[West] = 0xffff;
    wall.edge[South] = wall.edge[North] = 0x00ff;
    { // the puddle against the wall dries to nothing
        Grid g(Cfg(8, 1, 1000));
        g.setCut(4, 0, wall);
        for (int i = 0; i <= 4; ++i) g.setDepthUm(i, 0, (int32_t)g.volumeAtUm(i, 0, 1000000));
        for (int i = 5; i < 8; ++i) g.setDepthUm(i, 0, 900);
        const int64_t v0 = g.totalUm();
        const int32_t atWall = g.depthUm(4, 0);
        for (int k = 0; k < 100 * 40; ++k) g.step(25000);
        for (int i = 0; i < 4; ++i) EXPECT_EQ(g.depthUm(i, 0), 1000000) << i;
        EXPECT_EQ(g.depthUm(4, 0), atWall);
        for (int i = 5; i < 8; ++i) EXPECT_EQ(g.depthUm(i, 0), 0) << i;
        EXPECT_EQ(g.ledger().evaporated, 3 * 900);
        EXPECT_EQ(g.totalUm() + g.ledger().evaporated, v0);
    }
    { // nor does the walk cross it: the lake's film in column 4 is fed, the one in column 5 (kept by a pit beside it) is not
        Grid g(Cfg(8, 1, 1000));
        for (int i = 4; i < 8; ++i) g.setBedUm(i, 0, i == 6 ? 990000 : 1000000);
        g.setCut(4, 0, wall);
        for (int i = 0; i <= 4; ++i) g.setDepthUm(i, 0, (int32_t)g.volumeAtUm(i, 0, 1000900));
        g.setDepthUm(5, 0, 900);
        g.setDepthUm(6, 0, 10300);
        const int64_t v0 = g.totalUm();
        const int32_t atWall = g.depthUm(4, 0);
        for (int k = 0; k < 20 * 40; ++k) g.step(25000);   // the first window has the edits as supplies
        EXPECT_EQ(g.depthUm(4, 0), atWall);
        EXPECT_EQ(g.depthUm(5, 0), 900 - kPuddleLossUm);
        EXPECT_EQ(g.totalUm() + g.ledger().evaporated, v0);
    }
}

// (#6220) A lake on a gentle bank loses no more in an hour with the puddle rule than without it.
TEST(SweFilm, PuddleRuleKeepsAGentleShore) {
    for (int slope : { 6000, 1000, 200 }) {
        auto run = [slope](bool on) {
            Config c = Cfg(64, 8, 1000);
            c.dryPuddles = on;
            Grid g(c);
            for (int j = 0; j < 8; ++j)
                for (int i = 0; i < 64; ++i) g.setBedUm(i, j, i < 32 ? 0 : 490000 + (i - 31) * slope);
            g.fillToLevelUm(500000);
            for (int k = 0; k < 3600 * 40; ++k) g.step(25000);
            EXPECT_EQ(g.massErrorUm(), 0);
            return g.ledger().evaporated;
        };
        const int64_t off = run(false), on = run(true);
        std::printf("[ swe puddle ] lake shore %d um/m, 1 h: dried %lld um without the rule, %lld with it\n", slope, (long long)off, (long long)on);
        EXPECT_LE(on, off);
    }
}

// (#6220) A dam break onto dry ground runs as fast with the puddle rule as without it: the front and the water moved.
TEST(SweFilm, PuddleRuleKeepsADryBedFront) {
    auto run = [](bool on) {
        Config c = Cfg(1024, 4, 1000);
        c.dryPuddles = on;
        Grid g(c);
        for (int j = 0; j < 4; ++j) for (int i = 0; i < 128; ++i) g.setDepthUm(i, j, 1000000);
        std::vector<int64_t> r;
        for (int s = 1; s <= 120; ++s) {
            for (int k = 0; k < 40; ++k) g.step(25000);
            if (s % 20) continue;
            int front = 0;
            for (int i = 0; i < 1024; ++i) if (g.depthUm(i, 1) > 0) front = i;
            int64_t past = 0;
            for (int i = 128; i < 1024; ++i) past += g.depthUm(i, 1);
            r.push_back(front); r.push_back(past);
        }
        r.push_back(g.ledger().evaporated);
        return r;
    };
    const std::vector<int64_t> off = run(false), on = run(true);
    for (size_t k = 0; k + 1 < on.size(); k += 2) {
        std::printf("[ swe puddle ] dam break at %d s: front column %lld / %lld, past the dam %lld / %lld um (without / with)\n", (int)(k / 2 + 1) * 20,
                    (long long)off[k], (long long)on[k], (long long)off[k + 1], (long long)on[k + 1]);
        EXPECT_NEAR((double)on[k], (double)off[k], 0.01 * (double)off[k]);
        EXPECT_NEAR((double)on[k + 1], (double)off[k + 1], 0.01 * (double)off[k + 1]);
    }
    std::printf("[ swe puddle ] dam break, dried: %lld um without, %lld with\n", (long long)off.back(), (long long)on.back());
}

// The window tick reads every wet column, asleep or not: its time on a 1024 x 1024 lake at rest (printed, not asserted;
// the number that counts is the -O3 build's), beside a tick of the sleeping lake. Nothing of the lake dries.
TEST(SweFilm, WindowTickOnALargeLake) {
    for (int threads : { 1, 4, 8 }) {
        std::unique_ptr<JobSystem> js(threads > 1 ? new JobSystem(threads) : nullptr);
        Grid g(Cfg(1024, 1024, 1000));
        g.setJobs(js.get());
        g.fillToLevelUm(2000000);
        g.substep(25000);                                     // all asleep after this one
        double asleep = 1e9, sum = 0, worst = 0;
        for (int w = 0; w < 10; ++w) {
            auto ms = [&](int64_t clockUs) {
                g.startFilmClock(clockUs);
                const auto t0 = std::chrono::steady_clock::now();
                g.step(25000);
                return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
            };
            asleep = std::min(asleep, ms(0));
            const double t = ms(kFilmDryWindowUs - 25000);
            sum += t;
            worst = std::max(worst, t);
        }
        std::printf("[ swe film ] window tick, 1024 x 1024 lake asleep, %d threads: mean %.2f ms, worst %.2f ms; other ticks %.3f ms\n",
                    threads, sum / 10, worst, asleep);
        EXPECT_EQ(g.ledger().evaporated, 0);
        EXPECT_EQ(g.awakeTiles(), 0);
    }
}

// A spread sheet with drying off thins to the depth that may flow, wetEpsUm, and does not stall above it. Flat ground and a
// 1 mm/m slope; the source runs, stops, and the water is left 1200 s, or until 10 s pass without a change. Before a face
// kept its remainder (#5365) these four stood still at 1.5 to 2.9 mm.
TEST(SweFilm, SpreadSheetsThinToTheWetDepth) {
    struct S { int64_t rate; int secs, slopeUm; };
    for (const S s : { S{ 16667, 600, 0 }, S{ 1000000, 300, 0 }, S{ 10000000, 30, 0 }, S{ 1000000, 60, 1000 } }) {
        constexpr int n = 64;
        Config c = Cfg(n, n, 1000);
        c.dryFilms = false;
        Grid g(c);
        for (int j = 0; j < n; ++j) for (int i = 0; i < n; ++i) g.setBedUm(i, j, (n - 1 - i) * s.slopeUm);
        const int si = s.slopeUm ? 12 : n / 2;
        g.setSourceMm3s(si, n / 2, s.rate);
        for (int k = 0; k < s.secs * 40; ++k) g.step(25000);
        g.setSourceMm3s(si, n / 2, 0);
        std::vector<int32_t> was((size_t)n * n, -1), now((size_t)n * n);
        int t = 0;
        for (; t < 1200 && was != now; t += 10) {
            was = now;
            for (int k = 0; k < 400; ++k) g.step(25000);
            for (int k = 0; k < n * n; ++k) now[(size_t)k] = g.depthUm(k % n, k / n);
        }
        int32_t deepest = 0;
        int wet = 0;
        for (int k = 0; k < n * n; ++k) {
            deepest = std::max(deepest, now[(size_t)k]);
            wet += now[(size_t)k] > 0;
            if (k % n == 0 || k % n == n - 1 || k / n == 0 || k / n == n - 1) ASSERT_EQ(now[(size_t)k], 0) << "it met a wall";
        }
        std::printf("[ swe film ] %lld mm3/s for %d s on %d um/m: after %d s up to %d um deep on %d columns, %d tiles awake\n",
                    (long long)s.rate, s.secs, s.slopeUm, t, deepest, wet, g.awakeTiles());
        EXPECT_LE(deepest, g.config().wetEpsUm + 10) << "deep enough to flow, and does not";
    }
}

// Drying beside moving water is the same for 1, 4 and 8 threads, any tile size and with sleep off.
TEST(SweFilm, HashIndependentOfThreadsTilesAndSleep) {
    struct R { uint64_t hash; int64_t dried; int awake; };
    auto run = [](JobSystem* js, int tile, bool sleep) {
        Config c = Cfg(96, 80, 1000);
        c.tileSize = tile; c.sleep = sleep;
        c.edge[South] = Edge::FreeOutflow;
        Grid g(c);
        g.setJobs(js);
        RandomBed(g, 21, 0, 400000);
        for (int j = 0; j < 80; ++j)
            for (int i = 0; i < 96; ++i) if (i < 30 && j > 20) g.setDepthUm(i, j, std::max(0, 500000 - g.bedUm(i, j)));
        Lcg r(4);
        for (int j = 0; j < 80; ++j)
            for (int i = 50; i < 96; ++i) if (r.next() % 3 == 0) g.setDepthUm(i, j, r.range(1, kFilmDryUm + 500));
        g.setSourceMm3s(5, 70, 100000000);
        g.setSourceMm3s(60, 40, 16667);
        for (int k = 0; k < 3000; ++k) {
            g.step(25000);
            if (g.massErrorUm() != 0) { ADD_FAILURE() << "mass at tick " << k; break; }
        }
        return R{ g.stateHash(), g.ledger().evaporated, g.awakeTiles() };
    };
    JobSystem js4(4), js8(8);
    const R a = run(nullptr, 16, true);
    EXPECT_GT(a.dried, 0);
    int n = 0;
    for (const R& b : { run(&js4, 16, true), run(&js8, 16, true), run(&js8, 7, true), run(nullptr, 1000, true), run(&js8, 16, false) }) {
        EXPECT_EQ(b.hash, a.hash) << "variant " << n;
        EXPECT_EQ(b.dried, a.dried) << "variant " << n++;
    }
    std::printf("[ swe film ] threads, tiles, sleep: hash %016llx, %lld um dried, %d tiles awake at the end\n",
                (unsigned long long)a.hash, (long long)a.dried, a.awake);
}

// (#5348) a save in the middle of a window restores the pending row decisions (they ride in fed) and the film clock,
// so the run steps on bit-identically past the window's end, ledger included.
TEST(SweFilm, SaveLoadInTheMiddleOfAWindow) {
    Config c = Cfg(96, 80, 1000);
    c.edge[South] = Edge::FreeOutflow;
    auto make = [&] {
        auto g = std::make_unique<Grid>(c);
        RandomBed(*g, 21, 0, 400000);
        for (int j = 0; j < 80; ++j)
            for (int i = 0; i < 96; ++i) if (i < 30 && j > 20) g->setDepthUm(i, j, std::max(0, 500000 - g->bedUm(i, j)));
        Lcg r(4);
        for (int j = 0; j < 80; ++j)
            for (int i = 50; i < 96; ++i) if (r.next() % 3 == 0) g->setDepthUm(i, j, r.range(1, kFilmDryUm + 500));
        g->setSourceMm3s(5, 70, 100000000);
        g->setSourceMm3s(60, 40, 16667);
        return g;
    };
    auto a = make(), b = make();
    for (int k = 0; k < 100; ++k) a->step(25000);          // 2.5 s: half the window's rows scanned, decisions pending
    std::vector<uint8_t> bytes;
    StateOut w{ bytes };
    a->captureState(w);
    StateIn r{ bytes.data(), bytes.data() + bytes.size() };
    ASSERT_TRUE(b->restoreState(r));
    EXPECT_EQ(r.left(), 0u);
    for (int k = 0; k < 3000; ++k) {                       // past several window ends, films drying
        ASSERT_EQ(b->stateHashFull(), a->stateHashFull()) << "tick " << k;
        a->step(25000);
        b->step(25000);
    }
    EXPECT_EQ(b->ledger().evaporated, a->ledger().evaporated);
    EXPECT_GT(a->ledger().evaporated, 0);
}

// (#5348) The load above goes into a fresh grid. A load into a grid that has already scanned rows of its own
// window must drop its stale row flags, or pending decisions in the saved fed are skipped at the window's end.
TEST(SweFilm, SaveLoadIntoAGridThatScannedRows) {
    Config c = Cfg(96, 80, 1000);                          // flat bed, films only: no flow, no marks, every scanned row decides dry
    auto make = [&] {
        auto g = std::make_unique<Grid>(c);
        Lcg r(4);
        for (int j = 0; j < 80; ++j)                                   // isolated columns: dry neighbours, discharge under the mark threshold
            for (int i = 0; i < 96; ++i) if (i % 3 == 0 && r.next() % 2 == 0) g->setDepthUm(i, j, r.range(1, kFilmDryUm / 2));
        return g;
    };
    auto a = make(), b = make();
    for (int k = 0; k < 100; ++k) a->step(25000);          // 2.5 s: rows 0-19 scanned, dry decisions pending
    for (int k = 0; k < 13; ++k) b->step(25000);           // the target's own window: only rows 0-1 scanned, flags set
    std::vector<uint8_t> bytes;
    StateOut w{ bytes };
    a->captureState(w);
    StateIn r{ bytes.data(), bytes.data() + bytes.size() };
    ASSERT_TRUE(b->restoreState(r));
    EXPECT_EQ(r.left(), 0u);
    for (int k = 0; k < 3000; ++k) {
        ASSERT_EQ(b->stateHashFull(), a->stateHashFull()) << "tick " << k;
        a->step(25000);
        b->step(25000);
    }
    EXPECT_EQ(b->ledger().evaporated, a->ledger().evaporated);
    EXPECT_GT(a->ledger().evaporated, 0);
}

// (#5348) The same scene with its rows shifted: a puddle beside a deep column that a slow source fills only after the
// early row's scan. Decisions are taken at the window's end, so both rows see the supply; on the scan-deciding form
// the early row's puddle dried. After 5 windows: same evaporated, same depths, shifted by the rows.
TEST(SweFilm, RowShiftGivesTheSameDrying) {
    auto make = [](int firstRow) {
        auto g = std::make_unique<Grid>(Cfg(96, 80, 1000));
        for (int j = 0; j < 80; ++j)
            for (int i = 0; i < 96; ++i) if (i % 3 == 0) g->setDepthUm(i, j, 500);   // same in every row, under wetEpsUm: no spreading, scan time does not matter
        g->setDepthUm(11, firstRow, 500);                    // the film beside the deep column (under kPuddleUm)
        g->setBedUm(12, firstRow, -4500);                    // the deep column sits low: its level stays under the film's until film depth, so no flow masks the rule
        g->setDepthUm(12, firstRow, 500);                    // 900 um/s, film depth at ~5 s
        g->setSourceMm3s(12, firstRow, 900000);              // the supply reaches the film only once the column is deep
        return g;
    };
    auto a = make(18), b = make(50);                        // both interior tiles, scanned at 2.25 s and 6.25 s
    for (int k = 0; k < 2000; ++k) { a->step(25000); b->step(25000); }   // 5 windows
    EXPECT_EQ(b->ledger().evaporated, a->ledger().evaporated);
    for (int i = 0; i < 96; ++i)                            // the source row, shifted by 32 rows
        EXPECT_EQ(b->depthUm(i, 50), a->depthUm(i, 18)) << "source row at " << i;
    EXPECT_EQ(a->massErrorUm(), 0);
    EXPECT_EQ(b->massErrorUm(), 0);
}

// (#5348) A column poured on after its row's scan is deep at the window's end, so it is not a film there and loses
// nothing in that window; the scan-deciding form took the loss from its scan-time depth.
TEST(SweFilm, PouredOnAfterTheScanLosesNothing) {
    Grid g(Cfg(96, 80, 1000));
    g.setDepthUm(10, 2, kFilmDryUm / 2);
    for (int k = 0; k < 20; ++k) g.step(25000);              // row 2 scanned at 0.375 s
    g.setDepthUm(10, 2, 2 * kFilmDryUm);                     // poured on, deep
    for (int k = 20; k < 400; ++k) g.step(25000);            // to the window's end
    EXPECT_EQ(g.ledger().evaporated, 0);
    EXPECT_GT(g.depthUm(10, 2), 0);
}

// (#5348) copyFrom in the middle of a window: the copy's films are marked for its window's end, as the source's are,
// so the copy dries exactly as the source does.
TEST(SweFilm, CopyFromInTheMiddleOfAWindow) {
    auto make = [](int nx) {
        auto g = std::make_unique<Grid>(Cfg(nx, 80, 1000));
        Lcg r(4);
        for (int j = 0; j < 80; ++j)
            for (int i = 0; i < 96; ++i) if (i % 3 == 0 && r.next() % 2 == 0) g->setDepthUm(i, j, r.range(1, kFilmDryUm / 2));
        return g;
    };
    auto a = make(96), b = make(192);                        // the target is wider; absorb puts the source in its left half
    for (int k = 0; k < 100; ++k) a->step(25000);            // source: rows 0-19 scanned
    for (int k = 0; k < 37; ++k) b->step(25000);             // target: its own window, rows 0-2 scanned
    ASSERT_TRUE(b->absorb(*a, 0, 0));
    for (int k = 0; k < 3000; ++k) {
        for (int j = 0; j < 80; ++j)
            for (int i = 0; i < 96; ++i) ASSERT_EQ(b->depthUm(i, j), a->depthUm(i, j)) << "tick " << k << " at " << i << "," << j;
        ASSERT_EQ(b->ledger().evaporated, a->ledger().evaporated) << "tick " << k;
        a->step(25000);
        b->step(25000);
    }
    EXPECT_GT(a->ledger().evaporated, 0);
}

// (#5348) absorb into a grid that has never stepped: its filmRowPend is sized in the constructor, so the copy's
// films are marked for its window's end. The copy must dry exactly as the source does.
TEST(SweFilm, AbsorbIntoANeverSteppedGrid) {
    auto make = [](int nx) {
        auto g = std::make_unique<Grid>(Cfg(nx, 80, 1000));
        Lcg r(4);
        for (int j = 0; j < 80; ++j)
            for (int i = 0; i < 96; ++i) if (i % 3 == 0 && r.next() % 2 == 0) g->setDepthUm(i, j, r.range(1, kFilmDryUm / 2));
        return g;
    };
    auto a = make(96), b = make(192);                        // the target never steps before the absorb
    for (int k = 0; k < 100; ++k) a->step(25000);            // source: rows 0-19 scanned
    ASSERT_TRUE(b->absorb(*a, 0, 0));
    for (int k = 0; k < 3000; ++k) {
        for (int j = 0; j < 80; ++j)
            for (int i = 0; i < 96; ++i) ASSERT_EQ(b->depthUm(i, j), a->depthUm(i, j)) << "tick " << k << " at " << i << "," << j;
        ASSERT_EQ(b->ledger().evaporated, a->ledger().evaporated) << "tick " << k;
        a->step(25000);
        b->step(25000);
    }
    EXPECT_GT(a->ledger().evaporated, 0);
}

// (#5348) carry in the middle of a window: the new grid takes fed with its kFilmPend marks, and carry flags the rows
// that come in with a pending or film column, so it dries exactly as the uncarried grid does.
TEST(SweFilm, CarryInTheMiddleOfAWindow) {
    auto make = [] {
        auto g = std::make_unique<Grid>(Cfg(96, 80, 1000));
        Lcg r(4);
        for (int j = 0; j < 80; ++j)
            for (int i = 0; i < 96; ++i) if (i % 3 == 0 && r.next() % 2 == 0) g->setDepthUm(i, j, r.range(1, kFilmDryUm / 2));
        return g;
    };
    auto a = make(), b = make();                        // the target is fresh, never stepped
    for (int k = 0; k < 100; ++k) a->step(25000);       // source: rows 0-19 scanned, decisions pending
    std::vector<uint8_t> keep(96 * 80, 1);
    b->carry(*a, 0, 0, keep);
    for (int k = 0; k < 3000; ++k) {
        for (int j = 0; j < 80; ++j)
            for (int i = 0; i < 96; ++i) ASSERT_EQ(b->depthUm(i, j), a->depthUm(i, j)) << "tick " << k << " at " << i << "," << j;
        ASSERT_EQ(b->ledger().evaporated, a->ledger().evaporated) << "tick " << k;
        a->step(25000);
        b->step(25000);
    }
    EXPECT_GT(a->ledger().evaporated, 0);
}

// (#5348) A film that appears after its row's scan in a row with no scanned films: the row is unflagged in the
// uninterrupted run, so it must wait for the next window there too. A load rebuilds the row flags from the saved
// kFilmPend marks, so it cannot decide it early by flagging every row.
TEST(SweFilm, SaveLoadFilmAppearsAfterTheScan) {
    auto make = [] {                                     // films at (30, j) for j != 5; a deep column at (14, 5) keeps tile (0,0) wet
        auto g = std::make_unique<Grid>(Cfg(96, 80, 1000));
        for (int j = 0; j < 80; ++j) if (j != 5) g->setDepthUm(30, j, 500);
        g->setDepthUm(14, 5, 20000);
        return g;
    };
    auto a = make(), b = make();
    for (int k = 0; k < 100; ++k) a->step(25000);       // rows 0-19 scanned; row 5 is unflagged (no film at its scan)
    a->setDepthUm(10, 5, 500);                          // a new isolated film in row 5, after its scan, unmarked in fed
    std::vector<uint8_t> bytes;
    StateOut w{ bytes };
    a->captureState(w);
    StateIn r{ bytes.data(), bytes.data() + bytes.size() };
    ASSERT_TRUE(b->restoreState(r));
    EXPECT_EQ(r.left(), 0u);
    for (int k = 0; k < 3000; ++k) {
        ASSERT_EQ(b->stateHashFull(), a->stateHashFull()) << "tick " << k;
        ASSERT_EQ(b->depthUm(10, 5), a->depthUm(10, 5)) << "tick " << k;
        ASSERT_EQ(b->ledger().evaporated, a->ledger().evaporated) << "tick " << k;
        a->step(25000);
        b->step(25000);
    }
    EXPECT_GT(a->ledger().evaporated, 0);
}

// (#5348) A carry with a y move at mid-window, saved at once: the carried grid and the loaded grid must dry the same.
// On 9d60c11ba carry flagged film rows without a mark, so the load lost the flag and waited one window more.
TEST(SweFilm, CarryThenSaveLoadMidWindow) {
    auto make = [](int ny) {
        auto g = std::make_unique<Grid>(Cfg(96, ny, 1000));
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < 96; ++i) if (i % 3 == 0) g->setDepthUm(i, j, 2000);   // isolated films, no supply
        return g;
    };
    auto a = make(80);
    for (int k = 0; k < 500; ++k) a->step(25000);       // one window over, drying begun, films still there
    auto b = make(48);
    std::vector<uint8_t> keep(96 * 48, 1);
    b->carry(*a, 0, 32, keep);
    std::vector<uint8_t> bytes;
    StateOut w{ bytes };
    b->captureState(w);
    auto c = make(48);
    StateIn r{ bytes.data(), bytes.data() + bytes.size() };
    ASSERT_TRUE(c->restoreState(r));
    EXPECT_EQ(r.left(), 0u);
    for (int k = 0; k < 1000; ++k) {
        ASSERT_EQ(c->stateHashFull(), b->stateHashFull()) << "tick " << k;
        for (int j = 0; j < 48; ++j)
            for (int i = 0; i < 96; ++i) ASSERT_EQ(c->depthUm(i, j), b->depthUm(i, j)) << "tick " << k << " at " << i << "," << j;
        ASSERT_EQ(c->ledger().evaporated, b->ledger().evaporated) << "tick " << k;
        b->step(25000);
        c->step(25000);
    }
    EXPECT_GT(b->ledger().evaporated, 0);
}

// (#5348) The rule itself: a row is flagged exactly when it holds a kFilmPend mark, after a scan, after carry,
// after copyFrom over marked columns, and after a load.
TEST(SweFilm, FlagFollowsMarkEverywhere) {
    auto make = [] {
        auto g = std::make_unique<Grid>(Cfg(96, 80, 1000));
        Lcg r(4);
        for (int j = 0; j < 80; ++j)
            for (int i = 0; i < 96; ++i) if (i % 3 == 0 && r.next() % 2 == 0) g->setDepthUm(i, j, r.range(1, kFilmDryUm / 2));
        return g;
    };
    auto a = make();
    for (int k = 0; k < 100; ++k) a->step(25000);
    EXPECT_EQ(a->filmFlagMismatches(), 0) << "after a scan";
    auto b = make();
    std::vector<uint8_t> keep(96 * 80, 1);
    b->carry(*a, 0, 0, keep);
    EXPECT_EQ(b->filmFlagMismatches(), 0) << "after carry";
    auto c = make();
    for (int k = 0; k < 100; ++k) c->step(25000);        // c's scan marks its films
    auto src = std::make_unique<Grid>(Cfg(96, 80, 1000));
    for (int j = 0; j < 80; ++j)
        for (int i = 0; i < 96; ++i) src->setDepthUm(i, j, 20000);  // deep: no kFilmPend in the source
    ASSERT_TRUE(c->absorb(*src, 0, 0));                  // copyFrom over columns c had marked
    EXPECT_EQ(c->filmFlagMismatches(), 0) << "after copyFrom over marked columns";
    std::vector<uint8_t> bytes;
    StateOut w{ bytes };
    a->captureState(w);
    auto d = make();
    StateIn r{ bytes.data(), bytes.data() + bytes.size() };
    ASSERT_TRUE(d->restoreState(r));
    EXPECT_EQ(d->filmFlagMismatches(), 0) << "after a load";
}

// (#5348) A dry tile's marks stay at the window's end, as on staging: only kFilmPend is cleared.
// A tile is dry when no column holds water (tileSpeed is the wave speed of any h > 0), so both columns
// are drained to zero before the window ends: (10,10) keeps its kMoved from the deep step, (11,10) loses
// the kFilmPend its scan set while it was a film.
TEST(SweFilm, DryTileKeepsItsMarksOverAWindowEnd) {
    auto g = std::make_unique<Grid>(Cfg(96, 80, 1000));
    g->setDepthUm(10, 10, 200000);                       // deep: flow marks this column kMoved
    g->step(25000);
    for (int di = -1; di <= 1; ++di) for (int dj = -1; dj <= 1; ++dj) g->setDepthUm(10 + di, 10 + dj, 0);  // drain the splash too
    g->setDepthUm(11, 10, 500);                          // a film, scanned before step 50
    for (int k = 0; k < 59; ++k) g->step(25000);
    g->setDepthUm(11, 10, 0);                            // drained too, mark stays until the window's end
    for (int k = 0; k < 340; ++k) g->step(25000);        // 400 steps in all: the window ends on the last one
    EXPECT_NE(g->fedAt(10, 10) & 1, 0) << "kMoved kept on a dry tile";
    EXPECT_EQ(g->fedAt(11, 10) & 8, 0) << "kFilmPend cleared on a dry tile";
}

// (#4903) The momentum pass's scratch is kept per processed tile, not per face of the domain: on a 512 x 512 lake (1024
// tiles of 16 x 16) every tile on the first substep, none once it sleeps, the 3 x 3 tiles round an edit's tile on the
// next substep, and at most the 5 x 5 round it while the wave stays in the 3 x 3. The arrays still sized by the domain
// are counted exactly; unx/uny/qnx/qny took another 32 B per face pair. The state equals the same run with sleep off
// (every tile processed every substep) on 4 threads.
TEST(SweSleep, MomentumScratchPerProcessedTile) {
    constexpr int n = 512;
    const size_t slot = (size_t)2 * 16 * 17 * sizeof(int64_t) * 2;    // a tile's x and y faces, u and q each
    const size_t fx = (size_t)(n + 1) * n, cols = (size_t)n * n;     // x faces; the y faces are as many
    auto run = [&](bool sleep, JobSystem* js, bool check) {
        Config c = Cfg(n, n, 1000);
        c.sleep = sleep;
        Grid g(c);
        g.setJobs(js);
        g.fillToLevelUm(1000000);
        g.substep(10000);
        if (check) {
            EXPECT_EQ(g.scratchBytes(), 1024 * slot) << "the first substep processes every tile";
            EXPECT_EQ(g.denseBytes(), cols * 4 * 2 + 2 * fx * 4 + 2 * fx * 2 + 4 * fx * 8 + cols * 8) << "b h, tx ty, rx ry, ux uy qx qy, outSum";
        }
        g.substep(10000);
        if (check) { EXPECT_EQ(g.awakeTiles(), 0); EXPECT_EQ(g.scratchBytes(), 0u) << "a lake at rest keeps none"; }
        g.setDepthUm(20, 20, 1010000);
        g.substep(10000);
        if (check) EXPECT_EQ(g.scratchBytes(), 9 * slot) << "the edit's tile and its 8 neighbours";
        size_t most = 0;
        for (int k = 0; k < 19; ++k) {
            g.substep(10000);
            if (!check) continue;
            EXPECT_GE(g.scratchBytes(), (size_t)g.processedTiles() * slot);
            most = std::max(most, g.scratchBytes());
        }
        if (check) {
            EXPECT_LE(most, 25 * slot);
            const size_t old = 4 * fx * 8;
            std::printf("[ swe ] momentum scratch, %d x %d lake: %zu B on the first substep, 0 at rest, at most %zu B while "
                        "a wave is out (%d tiles awake); unx/uny/qnx/qny took %zu B always; the domain-sized arrays %zu B "
                        "(%.1f B per column, %.1f before)\n", n, n, 1024 * slot, most, g.awakeTiles(), old,
                        g.denseBytes(), (double)g.denseBytes() / cols, (double)(g.denseBytes() + old) / cols);
        }
        EXPECT_EQ(g.massErrorUm(), 0);
        return g.stateHash();
    };
    JobSystem js4(4);
    const uint64_t ref = run(true, nullptr, true);
    EXPECT_EQ(run(false, &js4, false), ref) << "sleep off, 4 threads";
}

// (#4908) The work stateHash does per call, in hash blocks (16 x 16 columns) and words read: every block on the first
// call, none on a lake at rest (every tile asleep, however many substeps passed), the edited column's block after an
// edit, and while a wave spreads only the blocks of the tiles it changed (here the tiles are the blocks: at most the 3x3
// round the edit, of 64). Every value is the full recompute's.
TEST(SweSleep, StateHashWorkPerCall) {
    Grid g(Cfg(128, 128, 1000));
    g.fillToLevelUm(1000000);
    g.substep(10000);
    ASSERT_EQ(g.awakeTiles(), 0);
    ASSERT_EQ(g.hashBlockCount(), 64);
    const int64_t full = 128 * 128 + 129 * 128 + 128 * 129;    // h, ux, uy
    int64_t words = 0;
    auto call = [&g, &words](uint64_t* v) {
        const int64_t w = g.hashWords(), b = g.hashBlocks();
        *v = g.stateHash();
        EXPECT_EQ(*v, g.stateHashFull());
        words = g.hashWords() - w;
        return g.hashBlocks() - b;
    };
    uint64_t rest = 0, v = 0;
    EXPECT_EQ(call(&rest), 64) << "the first call hashes every block";
    EXPECT_EQ(words, full);
    for (int k = 0; k < 40; ++k) g.substep(10000);
    EXPECT_EQ(g.awakeTiles(), 0);
    EXPECT_EQ(call(&v), 0) << "asleep for 40 substeps: nothing hashed";
    EXPECT_EQ(v, rest);
    EXPECT_EQ(call(&v), 0) << "nothing between two calls";
    g.setDepthUm(20, 20, 1010000);                              // +1 cm in one column
    EXPECT_EQ(call(&v), 1) << "an edit: its block";
    EXPECT_EQ(words, 3 * 16 * 16);
    EXPECT_NE(v, rest);
    int64_t most = 0;
    for (int k = 0; k < 20; ++k) {
        g.substep(10000);
        const int64_t n = call(&v);
        EXPECT_GE(n, 1) << "awake, substep " << k;
        EXPECT_LE(n, 9) << "awake, substep " << k;
        most = std::max(most, n);
    }
    std::printf("[ swe ] hash work: 64 blocks on the first call, 0 at rest, 1 after an edit, at most %lld per call while "
                "%d tiles are awake\n", (long long)most, g.awakeTiles());
    EXPECT_GT(g.awakeTiles(), 0);
    EXPECT_EQ(g.massErrorUm(), 0);
}

// (#4908) Every way the hashed state changes marks its blocks: substeps over awake tiles, a source, a sink, the sponge
// (its running means move on a lake at rest), a face velocity, clearFlow, a seam exchange and seam momentum (whose east
// and north faces can be in the next block). Checked against the full recompute after every substep and every edit, with
// sleep tiles smaller than a block, straddling blocks (7) and equal to them, on 1, 4 and 8 threads (12 blocks: the dirty
// ones are hashed on the pool when there are 8 or more). The value is the same for all of them.
TEST(SweSleep, StateHashMemoMatchesFullWalk) {
    auto run = [](int tile, JobSystem* js) {
        Config c = Cfg(64, 48, 1000);
        c.tileSize = tile;
        c.edge[East] = Edge::FreeOutflow;
        c.spongeCols[East] = 6;
        Grid g(c);
        g.setJobs(js);
        RandomBed(g, 7, 0, 300000);
        g.fillToLevelUm(800000);
        int bad = 0, hits = 0, part = 0;
        auto check = [&](int k) {
            const int64_t w = g.hashWords(), b = g.hashBlocks();
            const uint64_t a = g.stateHash();
            if (g.hashWords() == w) ++hits;
            if (g.hashBlocks() - b > 0 && g.hashBlocks() - b < g.hashBlockCount()) ++part;
            if (a != g.stateHashFull() && bad++ < 5) ADD_FAILURE() << "tile " << tile << ": cache differs at " << k;
        };
        for (int k = 0; k < 400; ++k) {
            if (k == 40) g.setSourceMm3s(10, 10, 300000000);
            if (k == 80) g.setSourceMm3s(30, 20, -200000000);
            if (k == 120) { g.setSourceMm3s(10, 10, 0); g.setSourceMm3s(30, 20, 0); }
            if (k == 200) g.setFaceVelE9(0, 20, 30, 50000000);
            if (k == 250) g.clearFlow();
            if (k == 300) g.exchangeSeamUm(5, 5, 4000);
            if (k == 310) g.addSeamMomentum(15, 31, 4000000000ll, -3000000000ll);   // its east face in block (1, 1), north face in (0, 2)
            if (k == 320) g.setFaceVelE9(1, 40, 10, -30000000);
            if (k == 200 || k == 250 || k == 300 || k == 310 || k == 320) check(k);
            g.substep(10000);
            check(k);
            if (k % 3 == 0) check(k);                           // twice with nothing between: the memo's value
        }
        EXPECT_EQ(bad, 0);
        EXPECT_GT(hits, 0);
        EXPECT_GT(part, 0) << "some calls hashed only some blocks";
        EXPECT_EQ(g.massErrorUm(), 0);
        return g.stateHash();
    };
    JobSystem js4(4), js8(8);
    const uint64_t a = run(8, nullptr);
    EXPECT_EQ(run(7, &js4), a) << "7x7 tiles, 4 threads";
    EXPECT_EQ(run(16, &js8), a) << "16x16 tiles, 8 threads";
    EXPECT_EQ(run(5, nullptr), a) << "5x5 tiles";
}

} // namespace
#endif
