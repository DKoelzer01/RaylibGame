// (#5863) Rock that changes while the water runs: digging, dams, placed parts (Hybrid::setColumns, swe_tier.h). Integers
// throughout, on the calling thread, in column order: the same state for any thread count.

#include "s0parts.h"
#include "swe_tier.h"

#include <algorithm>
#include <array>
#include <iterator>

namespace swe {

namespace {
constexpr int64_t kSpreadUm = 50000;   // GUESS: water pushed out raises the columns round it by about 5 cm ...
constexpr int kSpreadCols = 4096;      // GUESS: ... or by more, over this many
} // namespace

// ---------------- the rock ----------------

int64_t GroundTopUm(std::vector<SolidSpan>& s, int nz, int64_t cellUm, size_t* used) {
    const int64_t top = nz * cellUm;
    for (SolidSpan& q : s) { q.z0Um = std::max<int64_t>(0, q.z0Um); q.z1Um = std::min(top, q.z1Um); }
    s.erase(std::remove_if(s.begin(), s.end(), [](const SolidSpan& q) { return q.z1Um <= q.z0Um; }), s.end());
    std::sort(s.begin(), s.end(), [](const SolidSpan& a, const SolidSpan& b) { return a.z0Um != b.z0Um ? a.z0Um < b.z0Um : a.z1Um < b.z1Um; });
    int64_t bed = 0;
    size_t n = 0;
    for (; n < s.size() && s[n].z0Um < bed + cellUm / 4; ++n) bed = std::max(bed, s[n].z1Um);
    if (used) *used = n;
    return bed;
}

RockRuns RunsOf(std::vector<SolidSpan> s, int nz, int64_t cellUm, bool exact) {
    size_t n = 0;
    const int64_t top = GroundTopUm(s, nz, cellUm, &n), bed = std::min(exact ? top : SnapBedUm(top, cellUm), nz * cellUm);
    RockRuns r;
    int kb = (int)(bed / cellUm);
    r.share = (int32_t)(bed % cellUm);
    if (kb > 0) r.runs = { 0, kb };
    for (; n < s.size(); ++n) {
        const int k0 = std::min(nz - 1, (int)((s[n].z0Um + cellUm / 2) / cellUm));
        const int k1 = std::min(nz, std::max(k0 + 1, (int)((s[n].z1Um + cellUm / 2) / cellUm)));
        if (k0 <= kb && r.runs.size() <= 2) {          // no layer left open between it and the ground
            kb = std::max(kb, k1);
            r.runs = { 0, kb };
            r.share = 0;
        } else if (!r.runs.empty() && k0 <= r.runs.back()) {
            r.runs.back() = std::max(r.runs.back(), k1);
        } else {
            r.runs.push_back(k0);
            r.runs.push_back(k1);
        }
    }
    return r;
}

RockRuns RockColumns::column(int i, int j) const {
    RockRuns r;
    r.runs.assign(runs.begin() + 2 * first(i, j), runs.begin() + 2 * (first(i, j) + count(i, j)));
    r.share = shareUm(i, j);
    return r;
}

std::vector<SolidSpan> RockColumns::spans(int i, int j) const {
    const RockRuns r = column(i, j);
    std::vector<SolidSpan> s;
    if (const int64_t bed = r.groundK() * cellUm + r.share) s.push_back({ 0, bed });
    for (size_t q = r.groundK() > 0 ? 2 : 0; q < r.runs.size(); q += 2) s.push_back({ r.runs[q] * cellUm, r.runs[q + 1] * cellUm });
    return s;
}

void RockColumns::replace(const std::map<size_t, RockRuns>& cols) {
    std::vector<uint32_t> o(off.size());
    std::vector<int32_t> n;
    n.reserve(runs.size() + 2 * cols.size());
    auto it = cols.begin();
    for (size_t q = 0; q + 1 < off.size(); ++q) {
        o[q] = (uint32_t)(n.size() / 2);
        if (it != cols.end() && it->first == q) {
            n.insert(n.end(), it->second.runs.begin(), it->second.runs.end());
            ++it;
        } else {
            n.insert(n.end(), runs.begin() + 2 * off[q], runs.begin() + 2 * off[q + 1]);
        }
    }
    o.back() = (uint32_t)(n.size() / 2);
    off = std::move(o);
    runs = std::move(n);
    for (const auto& [q, r] : cols) {
        if (r.share != 0 && share.empty()) share.assign((size_t)nx * ny, 0);
        if (!share.empty()) share[q] = r.share;
    }
    if (std::all_of(share.begin(), share.end(), [](int32_t v) { return v == 0; })) share.clear();   // as a terrain without any
}

void RockEdits::set(RockOf what, const ColumnRock& c) {
    Both& b = cols[{ c.j, c.i }];
    if (what == RockOf::Ground) { b.dug = true; b.ground = c.solid; b.underSea = c.underSea; }
    else { b.parts = c.solid; b.whole = c.whole; b.placed = c.placed; b.cut = c.cut; b.cells = c.cells; }
    b.shutUm = 0;
    if (!b.dug && b.parts.empty() && b.whole.empty() && b.cut == Cut{} && !b.cells) cols.erase({ c.j, c.i });
}

void RockEdits::unshut(int i, int j) {
    const auto it = cols.find({ j, i });
    if (it == cols.end()) return;
    Both& b = it->second;
    b.shutUm = 0;
    if (!b.dug && b.parts.empty() && b.whole.empty() && b.cut == Cut{} && !b.cells) cols.erase(it);
}

ColumnRock RockEdits::column(int i, int j, std::vector<SolidSpan> ground, bool open) const {
    const auto it = cols.find({ j, i });
    ColumnRock c{ i, j, {} };
    c.solid = it != cols.end() && it->second.dug ? it->second.ground : std::move(ground);
    if (it == cols.end()) return c;
    const Both& b = it->second;
    const bool cut = !(b.cut == Cut{});
    const std::vector<SolidSpan>& all = b.cells ? b.parts : b.whole;     // the parts over their whole square
    if (b.cells || !b.whole.empty() || cut) {          // a cut whose parts Tracker::Column does not see: ground alone, not empty
        c.whole = c.solid;
        if (c.whole.empty()) c.whole.push_back({ 0, 0 });
        c.whole.insert(c.whole.end(), all.begin(), all.end());
        if (b.shutUm > 0) c.whole.push_back({ 0, b.shutUm });
        if (!open) {
            c.solid = std::move(c.whole);
            c.whole.clear();
            return c;
        }
    }
    if (b.cells) {
        std::vector<SolidSpan> s = c.solid;
        const int64_t bed = GroundTopUm(s, 1 << 20, 1000000);
        const s0parts::Opening o = s0parts::OpeningOf(*b.cells, i, j, bed);
        c.solid.insert(c.solid.end(), o.solid.begin(), o.solid.end());
        c.cut = o.cut;
        c.placed = o.isCut || (!o.solid.empty() && o.solid.front().z0Um <= bed);      // else they only hang over it
    } else {
        c.solid.insert(c.solid.end(), b.parts.begin(), b.parts.end());
        c.placed = b.placed;
        c.cut = b.cut;
    }
    if (b.shutUm > 0) c.solid.push_back({ 0, b.shutUm });
    return c;
}

// ---------------- the water ----------------

int64_t Hybrid::levelUm(int i, int j) const {
    const int b = boxAt(i, j);
    if (b < 0) return bedUm(i, j) + g.surfaceUm(i, j) - g.bedUm(i, j);
    const Cells& c = *boxes[b].c;
    const int ci = i - boxes[b].r.x0, cj = j - boxes[b].r.y0;
    for (int k = c.topK(cj) - 1; k >= 0; --k)
        if (!c.solid(ci, cj, k) && c.fillUm(ci, cj, k) > 0) return c.cellFloorUm(ci, cj, k) + std::min(c.fillUm(ci, cj, k), c.openUm(ci, cj, k));
    return bedUm(i, j);
}

void Hybrid::openBoxes(const std::vector<int>& tiles, const std::vector<int>& keep) {
    const int S = mask.config().tileSize, TX = mask.tilesX(), nx = g.nx(), ny = g.ny();
    if (!probes.sized(nx, ny, S)) { probes.bind(dryTables()); probes.reset(nx, ny, S); }    // before the first evaluate
    std::vector<uint8_t> is3((size_t)mask.tileCount(), 0), src(is3);
    for (const Src& q : srcs)
        if (q.rate > 0 && onGrid(q)) src[(size_t)mask.tileOf(q.i, q.j)] = 1;
    for (size_t t = 0; t < partT.size(); ++t)
        if (partT[t] && !src[t]) src[t] = 3;
    auto tilesOf = [&](const Rect& r) { return Rect{ r.x0 / S, r.y0 / S, (r.x1 - 1) / S, (r.y1 - 1) / S }; };
    auto mark = [&](std::vector<uint8_t>& m, const Rect& q, uint8_t v) {
        for (int y = q.y0; y <= q.y1; ++y)
            for (int x = q.x0; x <= q.x1; ++x) m[(size_t)y * TX + x] = v;
    };
    for (const Box& b : boxes) mark(is3, tilesOf(b.r), 1);
    // the boxes that may close for room, the longest without a trigger first. The water is read here, not the last
    // evaluate's needs3D: a box may be newer than that
    std::vector<size_t> may;
    for (size_t b = 0; b < boxes.size(); ++b) {
        const Rect& r = boxes[b].r;
        bool ok = true;
        for (int t : keep) ok = ok && !r.in((t % TX) * S, (t / TX) * S);
        for (int j = r.y0; j < r.y1 && ok; ++j)       // nor one over a roof, dry or not: 2D would fill it over the roof
            for (int i = r.x0; i < r.x1 && ok; ++i) {
                const ColumnProbe p = probe(i, j);
                ok = !p.hidden && p.lidUm == INT64_MAX;
            }
        if (ok) may.push_back(b);
    }
    std::stable_sort(may.begin(), may.end(), [&](size_t a, size_t b) { return boxes[a].grownAt < boxes[b].grownAt; });
    std::vector<uint8_t> closed(boxes.size(), 0);
    std::vector<Rect> tr;
    const int64_t cap = mask.config().maxCells3;
    // the region with the tiles of `with` and the boxes not `shut`: true when it has no source and is under the cap
    auto fits = [&](const std::vector<uint8_t>& with, const std::vector<uint8_t>& shut, std::vector<uint8_t>& all, std::vector<Rect>& n) {
        std::vector<Rect> stay;
        for (size_t b = 0; b < boxes.size(); ++b)
            if (!shut[b]) stay.push_back(tilesOf(boxes[b].r));
        n = regionRects(with, stay);
        all = with;
        for (const Rect& q : n) mark(all, q, 1);
        for (size_t u = 0; u < all.size(); ++u)
            if (all[u] && src[u]) return false;
        return cap <= 0 || regionCells(n) <= cap;
    };
    for (int t : tiles) {
        if (is3[(size_t)t]) continue;
        std::vector<uint8_t> with = is3, shut = closed, all;
        std::vector<Rect> n;
        std::vector<size_t> took;
        with[(size_t)t] = 1;
        for (size_t next = 0;; ++next) {
            if (fits(with, shut, all, n)) {
                // a box that went and whose room is not needed stays
                for (size_t b : took) {
                    std::vector<uint8_t> w = with, s = shut, a;
                    std::vector<Rect> m;
                    s[b] = 0;
                    mark(w, tilesOf(boxes[b].r), 1);
                    if (!fits(w, s, a, m)) continue;
                    with = std::move(w); shut = std::move(s); all = std::move(a); n = std::move(m);
                }
                is3 = std::move(all);
                closed = std::move(shut);
                tr = std::move(n);
                break;
            }
            while (next < may.size() && shut[may[next]]) ++next;
            if (next >= may.size()) break;
            shut[may[next]] = 1;
            took.push_back(may[next]);
            mark(with, tilesOf(boxes[may[next]].r), 0);
        }
    }
    if (tr.empty()) return;
    for (size_t b = 0; b < boxes.size(); ++b) nCapClosed += closed[b];
    for (int t = 0; t < mask.tileCount(); ++t) {
        if (is3[(size_t)t]) mask.promoteNow(tickN, t);
        else mask.demoteNow(tickN, t);
    }
    std::vector<Rect> n;
    for (const Rect& q : tr) n.push_back(Rect{ q.x0 * S, q.y0 * S, std::min(nx, (q.x1 + 1) * S), std::min(ny, (q.y1 + 1) * S) });
    rebuild(n);
}

int64_t Hybrid::setBoxColumn(Box& b, int i, int j, const RockRuns& r, bool& edge) {
    Cells& c = *b.c;
    const int ci = i - b.r.x0, cj = j - b.r.y0, kb = r.groundK();
    int64_t out = 0;
    bool moved = false;
    size_t q = 0;
    for (int k = 0; k < c.nz(); ++k) {
        while (q < r.runs.size() && k >= r.runs[q + 1]) q += 2;
        const bool s = q < r.runs.size() && k >= r.runs[q];
        if (c.solid(ci, cj, k) == s) continue;
        if (s) out -= c.editFillUm(ci, cj, k, -(int64_t)c.fillUm(ci, cj, k));
        c.setSolid(ci, cj, k, s);
        moved = true;
    }
    for (int k = 0; k < c.nz(); ++k) {
        const int32_t share = k == kb ? r.share : 0;
        if (c.solid(ci, cj, k) || c.shareUm(ci, cj, k) == share) continue;
        const int64_t had = c.fillUm(ci, cj, k), v[3] = { c.velE9(ci, cj, k, 0), c.velE9(ci, cj, k, 1), c.velE9(ci, cj, k, 2) };
        c.editFillUm(ci, cj, k, -had);
        c.setShareUm(ci, cj, k, share);                  // drops a cell's water: put back what still fits, with its speed
        const int64_t back = c.editFillUm(ci, cj, k, std::min<int64_t>(had, c.openUm(ci, cj, k)));
        for (int a = 0; a < 3 && back > 0; ++a) c.setVelE9(ci, cj, k, a, v[a]);
        out += had - back;
    }
    b.ref.clear();                                       // not steady
    edge = moved && (ci == 0 || cj == 0 || ci == c.nx() - 1 || cj == c.ny() - 1);
    return out;
}

// um of water out of the columns `from` (one group of edited columns): over the wet columns round them that lie lower than
// the water it came from, walking through wet and edited columns, nearest first; else back onto its own columns; else to
// the nearest open column of all.
int64_t Hybrid::spreadUm(const std::vector<size_t>& from, int64_t um, const std::vector<uint8_t>& edited, const std::map<size_t, int64_t>& levels) {
    const int nx = g.nx(), ny = g.ny();
    const int64_t wet = mask.config().wetUm;
    auto pourOver = [&](const std::vector<size_t>& to) {
        for (bool any = true; any && um > 0;) {
            any = false;
            const int64_t each = (um + (int64_t)to.size() - 1) / std::max<int64_t>(1, (int64_t)to.size());
            for (size_t q : to) {
                const int64_t put = pourUm((int)(q % nx), (int)(q / nx), std::min(um, each));
                um -= put;
                any = any || put > 0;
            }
        }
    };
    auto walk = [&](bool all, size_t want) {
        std::vector<uint8_t> seen((size_t)nx * ny, 0);
        std::vector<size_t> queue = from, to;
        std::vector<int64_t> level;
        for (size_t q : from) { seen[q] = 1; level.push_back(levels.at(q)); }
        for (size_t a = 0; a < queue.size() && to.size() < want; ++a) {
            const int i = (int)(queue[a] % nx), j = (int)(queue[a] / nx);
            if (all || (!edited[queue[a]] && columnWaterUm(i, j) >= wet)) to.push_back(queue[a]);
            const int di[4] = { -1, 1, 0, 0 }, dj[4] = { 0, 0, -1, 1 };
            for (int s = 0; s < 4; ++s) {
                const int i2 = i + di[s], j2 = j + dj[s];
                if (i2 < 0 || j2 < 0 || i2 >= nx || j2 >= ny) continue;
                const size_t q = (size_t)j2 * nx + i2;
                if (seen[q] || !(all || edited[q] || (columnWaterUm(i2, j2) >= wet && bedOf(q) < level[a]))) continue;
                seen[q] = 1;
                queue.push_back(q);
                level.push_back(level[a]);
            }
        }
        return to;
    };
    pourOver(walk(false, (size_t)std::min<int64_t>(kSpreadCols, (um + kSpreadUm - 1) / kSpreadUm)));
    if (um > 0) pourOver(from);
    if (um > 0)
        for (size_t q : walk(true, (size_t)nx * ny)) um -= pourUm((int)(q % nx), (int)(q / nx), um);
    return um;
}

int64_t Hybrid::pourAroundUm(int i, int j, int64_t um) {
    if (i < 0 || j < 0 || i >= g.nx() || j >= g.ny() || um <= 0) return 0;
    return pourAroundUm({ { (size_t)j * g.nx() + i, levelUm(i, j) } }, um);
}

int64_t Hybrid::pourAroundUm(const std::map<size_t, int64_t>& levels, int64_t um) {
    if (levels.empty() || um <= 0) return 0;
    std::vector<size_t> from;
    std::vector<uint8_t> self((size_t)g.nx() * g.ny(), 0);
    for (const auto& [q, level] : levels) {
        from.push_back(q);
        self[q] = 1;
    }
    return um - spreadUm(from, um, self, levels);
}

namespace {
bool Roofed(const RockRuns& r) { return r.runs.size() > (r.groundK() > 0 ? 2u : 0u); }
}

void Hybrid::findPartTiles(const std::map<size_t, RockRuns>& want) {
    partT.clear();
    roofT.clear();
    if (placed.empty()) return;
    const int nx = g.nx(), ny = g.ny(), S = mask.config().tileSize, TX = mask.tilesX();
    std::vector<uint8_t> part((size_t)mask.tileCount(), 0), roof(part), own(part);     // own: a roof of parts
    auto tile = [&](size_t q) { return (size_t)mask.tileOf((int)(q % nx), (int)(q / nx)); };
    for (size_t q = 0; q < kl2.size(); ++q)
        if (kl2[q] < terr.nz && !roof[tile(q)] && !placed.count(q) && !want.count(q)) roof[tile(q)] = 1;
    for (const auto& [q, r] : want)
        if (Roofed(r) && !placed.count(q)) roof[tile(q)] = 1;
    for (const auto& [q, p] : placed) {
        if (!p.roof) continue;
        own[tile(q)] = 1;
        const int i = (int)(q % nx), j = (int)(q / nx);
        for (int b = std::max(0, j - 1); b <= std::min(ny - 1, j + 1); ++b)            // the walls that hold it
            for (int a = std::max(0, i - 1); a <= std::min(nx - 1, i + 1); ++a) {
                const size_t n = (size_t)b * nx + a;
                if (own[tile(n)]) continue;
                if (const auto it = placed.find(n); it != placed.end() && it->second.stands) own[tile(n)] = 1;
            }
    }
    for (const Rect& r : regionRects(own, {}))
        for (int y = r.y0; y <= r.y1; ++y)
            for (int x = r.x0; x <= r.x1; ++x) roof[(size_t)y * TX + x] = 1;
    for (const auto& [q, p] : placed) {
        if (!p.stands || roof[tile(q)]) continue;
        const int i = (int)(q % nx), j = (int)(q / nx), r = kPartHalo;                 // past the one column a cut needs
        for (int y = std::max(0, j - r) / S; y <= std::min(ny - 1, j + r) / S; ++y)
            for (int x = std::max(0, i - r) / S; x <= std::min(nx - 1, i + r) / S; ++x)
                if (!roof[(size_t)y * TX + x]) part[(size_t)y * TX + x] = 1;
    }
    partT = std::move(part);
    roofT = std::move(roof);
}

bool Hybrid::byRoof(size_t q) const {
    const int nx = g.nx(), ny = g.ny(), i = (int)(q % nx), j = (int)(q / nx);
    for (const int b : { std::max(0, j - 1), std::min(ny - 1, j + 1) })
        for (const int a : { std::max(0, i - 1), std::min(nx - 1, i + 1) })
            if (roofT[(size_t)mask.tileOf(a, b)]) return true;
    return false;
}

void Hybrid::leaveParts() {
    const int S = mask.config().tileSize, TX = mask.tilesX(), nx = g.nx(), ny = g.ny();
    if (partT.empty() || boxes.empty()) return;
    std::vector<uint8_t> is3((size_t)mask.tileCount(), 0), src(is3);
    std::vector<Rect> held;
    bool any = false;
    for (size_t t = 0; t < src.size(); ++t) src[t] = partT[t] ? 3 : 0;
    for (const Box& b : boxes) {
        const Rect q{ b.r.x0 / S, b.r.y0 / S, (b.r.x1 - 1) / S, (b.r.y1 - 1) / S };
        held.push_back(q);
        for (int y = q.y0; y <= q.y1; ++y)
            for (int x = q.x0; x <= q.x1; ++x) any = any || src[(size_t)y * TX + x];
    }
    if (!any) return;
    const std::vector<Rect> tr = cutRegion(is3, held, src);
    std::vector<Rect> n;
    for (const Rect& q : tr) {
        n.push_back(Rect{ q.x0 * S, q.y0 * S, std::min(nx, (q.x1 + 1) * S), std::min(ny, (q.y1 + 1) * S) });
        for (int y = q.y0; y <= q.y1; ++y)
            for (int x = q.x0; x <= q.x1; ++x) is3[(size_t)y * TX + x] = 1;
    }
    for (int t = 0; t < mask.tileCount(); ++t)
        if (!is3[(size_t)t]) mask.demoteNow(tickN, t);
    rebuild(n);
}

ColumnsDone Hybrid::setColumns(const std::vector<ColumnRock>& cols) {
    ColumnsDone done;
    const int nx = g.nx(), ny = g.ny(), nz = terr.nz;
    const int64_t cell = (int64_t)c3.cellMm * 1000, wet = mask.config().wetUm;
    std::map<size_t, RockRuns> want;                     // by column: the order of the list does not matter
    for (const ColumnRock& c : cols)
        if (c.i >= 0 && c.j >= 0 && c.i < nx && c.j < ny) want[(size_t)c.j * nx + c.i] = RunsOf(c.solid, nz, cell);
    // 0. (#6092) placed parts: which tiles no box may cover now, and how the columns stand there: cut and at their true height, or whole.
    // Boxes there give their water back first, still over the old rock
    std::map<size_t, Cut> cutOf;
    bool parts = !placed.empty();
    for (const ColumnRock& c : cols) parts = parts || c.placed || !c.whole.empty() || !(c.cut == Cut{});
    if (parts) {
        for (const ColumnRock& c : cols) {
            if (c.i < 0 || c.j < 0 || c.i >= nx || c.j >= ny) continue;
            const size_t q = (size_t)c.j * nx + c.i;
            std::vector<SolidSpan> s = c.solid;
            cutOf[q] = Cut{};
            const bool cut = c.cut.topUm > GroundTopUm(s, nz, cell);
            if (!cut && !c.placed && c.whole.empty()) { placed.erase(q); continue; }
            Placed p{ c.solid, c.whole, cut ? c.cut : Cut{} };
            // a cut without a shut sample only has a part on its edge: nothing stands in the column, and the next one is the wall
            bool full = cut;
            for (const uint16_t row : c.cut.mask) full = full && row == 0xffff;
            p.stands = (cut || c.placed) && !full;
            if (cut && p.whole.empty()) { p.whole = c.solid; p.whole.push_back({ 0, c.cut.topUm }); }
            p.roof = Roofed(p.whole.empty() ? want[q] : RunsOf(p.whole, nz, cell));
            placed[q] = std::move(p);
        }
        const std::vector<uint8_t> partWas = partT, roofWas = roofT;
        findPartTiles(want);
        leaveParts();
        std::vector<uint8_t> turned((size_t)mask.tileCount(), 0);   // tiles where columns not in cols may stand otherwise now
        for (size_t t = 0; t < partT.size(); ++t)
            turned[t] = partT[t] != (partWas.empty() ? 0 : partWas[t]) || roofT[t] != (roofWas.empty() ? 0 : roofWas[t]);
        const bool any = std::find(turned.begin(), turned.end(), 1) != turned.end();
        auto stand = [&](size_t q, const Placed& p) {
            const bool whole = byRoof(q), cut = !whole && !(p.cut == Cut{});
            // a cut column's bed is the ground: as the ground beside it
            const bool exact = p.stands && !cut && partT[(size_t)mask.tileOf((int)(q % nx), (int)(q / nx))];
            want[q] = RunsOf(whole && !p.whole.empty() ? p.whole : p.solid, nz, cell, exact);
            cutOf[q] = cut ? p.cut : Cut{};
        };
        if (any) {
            for (const auto& [q, p] : placed) {
                const int i = (int)(q % nx), j = (int)(q / nx);
                bool near = cutOf.count(q) != 0;
                for (const int b : { std::max(0, j - 1), std::min(ny - 1, j + 1) })
                    for (const int a : { std::max(0, i - 1), std::min(nx - 1, i + 1) }) near = near || turned[(size_t)mask.tileOf(a, b)];
                if (near) stand(q, p);
            }
        } else {
            for (const ColumnRock& c : cols)
                if (const auto it = placed.find((size_t)c.j * nx + c.i); c.i >= 0 && c.i < nx && it != placed.end()) stand(it->first, it->second);
        }
    }
    auto newCut = [&](size_t q) {
        const auto it = cutOf.find(q);
        return it == cutOf.end() ? g.cut((int)(q % nx), (int)(q / nx)) : it->second;
    };
    auto same = [&](size_t q, const RockRuns& r) {
        const RockRuns o = terr.column((int)(q % nx), (int)(q / nx));
        return o.runs == r.runs && o.share == r.share && (!parts || newCut(q) == g.cut((int)(q % nx), (int)(q / nx)));
    };
    auto dropSame = [&] {
        for (auto it = want.begin(); it != want.end();) it = same(it->first, it->second) ? want.erase(it) : std::next(it);
    };
    dropSame();
    if (want.empty()) return done;
    for (const auto& w : want) // (#6427) new rock ends a cellar mark: its water joins the column's
        if (const auto it = cellars.find(w.first); it != cellars.end()) {
            const int i = (int)(w.first % nx), j = (int)(w.first / nx);
            if (boxAt(i, j) < 0 && it->second.heldUm > 0) g.exchangeSeamUm(i, j, it->second.heldUm);
            cellars.erase(it);
            foldHeld();
        }

    // 1. water a 2D column would not keep where it is (over the first roof of the new rock) needs a box first
    auto overRoof = [&](size_t q, const RockRuns& r) {
        const int i = (int)(q % nx), j = (int)(q / nx);
        const size_t roof = r.groundK() > 0 ? 2 : 0;
        return boxAt(i, j) < 0 && roof < r.runs.size() && g.depthUm(i, j) > 0 && levelUm(i, j) > r.runs[roof + 1] * cell;
    };
    std::vector<int> tiles;
    for (const auto& [q, r] : want)
        if (overRoof(q, r)) tiles.push_back(mask.tileOf((int)(q % nx), (int)(q / nx)));
    if (!tiles.empty()) {
        std::sort(tiles.begin(), tiles.end());
        tiles.erase(std::unique(tiles.begin(), tiles.end()), tiles.end());
        std::vector<int> keep;                                // no box over an edited column closes
        for (const auto& [q, r] : want) keep.push_back(mask.tileOf((int)(q % nx), (int)(q / nx)));
        if (gDiag6504) gDiag6504(*this, "edit-before-open", (int64_t)tiles.size());
        openBoxes(tiles, keep);
        if (gDiag6504) gDiag6504(*this, "edit-opened", 0);
        for (auto& [q, r] : want) {
            if (!overRoof(q, r) || r.groundK() >= kb2[q]) continue;    // (a roof in the water: what is over it moves aside)
            std::vector<SolidSpan> s{ { 0, bedOf(q) } };               // no room: the opening under the water stays shut
            for (size_t a = 0; a < r.runs.size(); a += 2) s.push_back({ r.runs[a] * cell, r.runs[a + 1] * cell });
            r = RunsOf(std::move(s), nz, cell);
            ++done.shut;
            done.shutColumns.push_back((int)q);
        }
        dropSame();
        if (want.empty()) return done;
    }

    // 2. the rock, and what is kept of it per column. A tile without a block keeps the probes it had (as setSourceMm3s)
    std::vector<uint8_t> edited((size_t)nx * ny, 0);
    std::map<size_t, int64_t> levels, oldBed;            // before the edit
    bool sources = false;
    std::vector<int> edTiles;
    for (const auto& [q, r] : want) {
        const int i = (int)(q % nx), j = (int)(q / nx);
        edited[q] = 1;
        levels[q] = levelUm(i, j);
        oldBed[q] = bedOf(q);
        edTiles.push_back(mask.tileOf(i, j));
        if (const int b = boxAt(i, j); b >= 0 && kb2[q] < nz)          // a sink in a box sits on the bed's cell
            for (const Src& s : srcs)
                if (s.i == i && s.j == j) boxes[b].c->setSourceMm3s(i - boxes[b].r.x0, j - boxes[b].r.y0, kb2[q], 0);
    }
    for (const Src& s : srcs)
        if (s.i >= 0 && s.j >= 0 && s.i < nx && s.j < ny) sources = sources || edited[(size_t)s.j * nx + s.i];
    std::sort(edTiles.begin(), edTiles.end());
    edTiles.erase(std::unique(edTiles.begin(), edTiles.end()), edTiles.end());
    probes.bind(dryTables());
    for (int t : edTiles) probes.materialize(t);
    if (terr.share.empty()) terr.cellUm = cell;
    terr.replace(want);
    for (const auto& w : want) {
        const int i = (int)(w.first % nx), j = (int)(w.first / nx);
        kb2[w.first] = terr.groundK(i, j);
        kl2[w.first] = terr.lidK(i, j);
        g.setLidUm(i, j, (int32_t)std::min<int64_t>(lidOf(w.first), kNoLidUm));   // (#6073) also under a box: for when it closes
    }
    hashBeds();
    probes.bind(dryTables());
    for (int t : edTiles) { probes.recount(t); reprobeT[(size_t)t] = 1; waterT[(size_t)t] = 1; }
    spare.erase(std::remove_if(spare.begin(), spare.end(), [&](const Box& b) {      // cells made for a carry, of the old rock
        for (const auto& w : want) if (b.r.in((int)(w.first % nx), (int)(w.first / nx))) return true;
        return false;
    }), spare.end());

    // 3. each column: its water stays where it was, but for what the rock takes the place of
    std::map<size_t, int64_t> out;
    std::map<size_t, Cut> gone;
    std::vector<uint8_t> redo(boxes.size(), 0);
    for (const auto& [q, r] : want) {
        const int i = (int)(q % nx), j = (int)(q / nx), b = boxAt(i, j);
        int64_t um = 0;
        if (b >= 0) {
            bool edge = false;
            um = setBoxColumn(boxes[(size_t)b], i, j, r, edge);
            if (edge) redo[(size_t)b] = 1;
        } else {
            const int64_t had = g.depthUm(i, j), bed = bedOf(q);
            g.setBedUm(i, j, (int32_t)std::min<int64_t>(bed, kBlockedBedUm));
            bool other = false;                          // (#6092) the open part is now one on the wall's other side
            if (parts) {
                const Cut was = g.cut(i, j), is = newCut(q);
                g.setCut(i, j, is);
                if (was.topUm > oldBed[q] && is.topUm > bed) {
                    other = true;
                    for (int y = 0; y < kCutN; ++y) other = other && !(was.mask[y] & is.mask[y]);
                }
                if (other) gone[q] = was;
            }
            // what the column holds up to the level it had, but no more than it had
            int64_t keep = other ? 0 : std::max<int64_t>(0, std::min(had, g.volumeAtUm(i, j, levels[q])));
            if (kl2[q] < nz) keep = std::min(keep, g.volumeAtUm(i, j, lidOf(q)));
            if (keep != had) g.setDepthUm(i, j, (int32_t)keep);
            um = had - keep;
        }
        if (um > 0) out[q] = um;
        done.movedUm += um;
    }
    // (#6092) water of a part that is shut now goes to the columns that part touched, not through the wall
    for (const auto& [q, was] : gone) {
        const int i = (int)(q % nx), j = (int)(q / nx);
        const int di[4] = { -1, 1, 0, 0 }, dj[4] = { 0, 0, -1, 1 }, back[4] = { East, West, North, South };
        int64_t um = out.count(q) ? out[q] : 0;
        std::vector<std::array<int, 2>> to;
        for (int s = 0; s < 4; ++s) {
            const int i2 = i + di[s], j2 = j + dj[s];
            if (!was.edge[s] || i2 < 0 || j2 < 0 || i2 >= nx || j2 >= ny) continue;
            const Cut c = g.cut(i2, j2);
            if (c.topUm > bedOf((size_t)j2 * nx + i2) ? (c.edge[back[s]] & was.edge[s]) != 0 : bedOf((size_t)j2 * nx + i2) < levels[q]) to.push_back({ i2, j2 });
        }
        for (size_t n = 0; n < to.size(); ++n) um -= pourUm(to[n][0], to[n][1], um / (int64_t)(to.size() - n));
        if (um > 0) out[q] = um;
        else out.erase(q);
    }
    // a box whose edge opened or shut: new ports on the same cells (a new box took 10 to 20 ms for 48 x 48 x 32)
    bool ported = false;
    for (size_t b = 0; b < boxes.size(); ++b) {
        if (!redo[b]) continue;
        Box& box = boxes[b];
        box.c->remakePorts([&] {
            box.s = std::make_unique<Coupled>(g, *box.c, box.r.x0, box.r.y0);
            box.s->autoPorts(true, false);
            box.s->setJobs(jobs);
        });
        ported = true;
    }
    if (sources || ported) applySources();

    // 4. group by group of touching edited columns: the water pushed out, and the event
    std::vector<uint8_t> seen((size_t)nx * ny, 0);
    for (const auto& w : want) {
        if (seen[w.first]) continue;
        std::vector<size_t> group{ w.first }, from;
        seen[w.first] = 1;
        int x0 = nx, y0 = ny, x1 = 0, y1 = 0;
        int64_t um = 0;
        bool touches = false;
        for (size_t a = 0; a < group.size(); ++a) {
            const int i = (int)(group[a] % nx), j = (int)(group[a] / nx);
            x0 = std::min(x0, i); x1 = std::max(x1, i); y0 = std::min(y0, j); y1 = std::max(y1, j);
            if (const auto it = out.find(group[a]); it != out.end()) { from.push_back(group[a]); um += it->second; }
            for (int y = std::max(0, j - 1); y <= std::min(ny - 1, j + 1); ++y)
                for (int x = std::max(0, i - 1); x <= std::min(nx - 1, i + 1); ++x) {
                    const size_t q = (size_t)y * nx + x;
                    touches = touches || columnWaterUm(x, y) >= wet;
                    if (edited[q] && !seen[q]) { seen[q] = 1; group.push_back(q); }
                }
        }
        if (um > 0) {
            std::sort(from.begin(), from.end());
            done.lostUm += spreadUm(from, um, edited, levels);
        }
        if (touches || um > 0) mask.receiveEvent(tickN, x0, y0, x1, y1, 0);
    }
    done.changed = (int)want.size();
    if (gDiag6504) gDiag6504(*this, "edit-done", done.shut);
    return done;
}

} // namespace swe

#ifdef RAYLIBGAME_UNIT_TESTS
#include "jobsystem.h"
#include <gtest/gtest.h>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <memory>

namespace {
using namespace swe;

constexpr int64_t kM = 1000000;

ColumnRock To(int i, int j, int64_t bedUm) { return { i, j, { { 0, bedUm } } }; }

std::unique_ptr<Hybrid> World(int nx, int ny, int nz, const std::function<int64_t(int, int)>& bed, const TierConfig& tc = {},
                              Edge east = Edge::Wall) {
    Terrain3 t(nx, ny, nz);
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) t.setBedUm(i, j, bed(i, j));
    Config c;
    c.nx = nx; c.ny = ny;
    c.edge[East] = east;
    c.edgeSlopeE6[East] = 5000;
    return std::make_unique<Hybrid>(c, Config3{}, t, tc);
}

void FillTo(Hybrid& h, int i0, int j0, int i1, int j1, int64_t level) {
    for (int j = j0; j < j1; ++j)
        for (int i = i0; i < i1; ++i) h.setDepthUm(i, j, (int32_t)std::max<int64_t>(0, level - h.bedUm(i, j)));
    h.evaluate();
}

int64_t FastestMmS(const Hybrid& h) {
    int64_t v = 0;
    for (int j = 0; j < h.g.ny(); ++j)
        for (int i = 0; i < h.g.nx(); ++i)
            if (h.g.depthUm(i, j) >= 10000) v = std::max<int64_t>(v, h.g.speedMmS(i, j));
    for (int b = 0; b < h.boxCount(); ++b) {
        const Cells& c = *h.cells(b);
        for (int k = 0; k < c.nz(); ++k)
            for (int j = 0; j < c.ny(); ++j)
                for (int i = 0; i < c.nx(); ++i)
                    if (c.fillUm(i, j, k) >= 10000)
                        for (int a = 0; a < 3; ++a) v = std::max<int64_t>(v, std::llabs(c.velE9(i, j, k, a)) / 1000000);
    }
    return v;
}

// every table and cell agrees with the terrain, no water sits in rock, the hash caches and the ledgers hold
void ExpectWhole(const Hybrid& h) {
    const RockColumns& t = h.terrain();
    for (int j = 0; j < t.ny; ++j)
        for (int i = 0; i < t.nx; ++i) {
            ASSERT_EQ(h.bedUm(i, j), t.groundK(i, j) * kM + t.shareUm(i, j));
            const int b = h.boxAt(i, j);
            ASSERT_EQ(h.g.bedUm(i, j), b < 0 ? h.bedUm(i, j) : kBlockedBedUm);
            if (b < 0) continue;
            const Cells& c = *h.cells(b);
            for (int k = 0; k < c.nz(); ++k) {
                const int ci = i - h.boxX(b), cj = j - h.boxY(b);
                ASSERT_EQ(c.solid(ci, cj, k), t.solid(i, j, k)) << i << ", " << j << ", " << k;
                if (c.solid(ci, cj, k)) { ASSERT_EQ(c.fillUm(ci, cj, k), 0); continue; }
                ASSERT_EQ(c.shareUm(ci, cj, k), k == t.groundK(i, j) ? t.shareUm(i, j) : 0);
            }
        }
    EXPECT_EQ(h.stateHash(), h.stateHashFull());
    EXPECT_EQ(h.massErrorUm(), 0);
    EXPECT_EQ(h.seamErrorUm(), 0);
}

TEST(SweColumns, SpansToRuns) {
    auto runs = [](std::vector<SolidSpan> s) { return RunsOf(std::move(s), 10, kM); };
    using V = std::vector<int32_t>;
    EXPECT_EQ(runs({}).runs, V{});
    EXPECT_EQ(runs({ { 0, 3 * kM } }).runs, (V{ 0, 3 }));
    EXPECT_EQ(runs({ { 0, 3400000 } }).share, 400000);
    EXPECT_EQ(runs({ { 0, 3900000 } }).runs, (V{ 0, 4 }));                                    // SnapBedUm
    EXPECT_EQ(runs({ { 0, 99 * kM } }).runs, (V{ 0, 10 }));
    EXPECT_EQ(runs({ { 0, 3300000 }, { 3300000, 5500000 } }).share, 500000);                  // a wall on uneven ground
    EXPECT_EQ(runs({ { 0, 3300000 }, { 3300000, 5500000 } }).runs, (V{ 0, 5 }));
    EXPECT_EQ(runs({ { 6 * kM, 8 * kM }, { 0, 3 * kM } }).runs, (V{ 0, 3, 6, 8 }));           // any order
    EXPECT_EQ(runs({ { 0, 3 * kM }, { 6 * kM, 6100000 } }).runs, (V{ 0, 3, 6, 7 }));          // a thin floor is a layer
    EXPECT_EQ(runs({ { 0, 3 * kM }, { 3400000, 5 * kM } }).runs, (V{ 0, 5 }));                // no gap left under it
    EXPECT_EQ(runs({ { 0, 3 * kM }, { 5 * kM, 6 * kM }, { 6 * kM, 7 * kM } }).runs, (V{ 0, 3, 5, 7 }));
    EXPECT_EQ(runs({ { 6 * kM, 7 * kM } }).runs, (V{ 6, 7 }));                                // nothing under it
}

// Dry ground edited at run time is the ground it would have been from the start.
// (#6092) What RockEdits makes of parts sent with their cells: cut open over the ground there is now, or whole.
TEST(SweColumns, RockEditsCutsPartsOpenOverTheGround) {
    auto wall = [](int64_t z0, int64_t z1) {   // the west half of column (3, 2)
        return Footprint{ { 3 * kM, 3500000, 3500000, 3 * kM }, { 2 * kM, 2 * kM, 3 * kM, 3 * kM }, z0, z1 };
    };
    auto send = [](int64_t z0, int64_t z1, std::vector<Footprint> f) {
        ColumnRock c{ 3, 2, { { z0, z1 } } };
        c.cells = std::make_shared<const std::vector<Footprint>>(std::move(f));
        return c;
    };
    auto top = [](std::vector<SolidSpan> s) { return GroundTopUm(s, 20, kM); };
    RockEdits e;
    e.set(RockOf::Parts, send(2 * kM, 5 * kM, { wall(2 * kM, 5 * kM) }));
    ASSERT_TRUE(e.hasParts(3, 2));
    ColumnRock c = e.column(3, 2, { { 0, 2 * kM } });
    EXPECT_EQ(c.cut.topUm, 5 * kM);
    EXPECT_TRUE(c.placed);
    EXPECT_EQ(top(c.solid), 2 * kM);
    EXPECT_EQ(top(c.whole), 5 * kM);
    c = e.column(3, 2, { { 0, 2 * kM } }, false);
    EXPECT_TRUE(c.cut == Cut{} && !c.placed && c.whole.empty());
    EXPECT_EQ(top(c.solid), 5 * kM);
    e.set(RockOf::Ground, { 3, 2, { { 0, 500000 } } });          // dug out from under the wall: it hangs now, a roof
    c = e.column(3, 2, { { 0, 2 * kM } });
    EXPECT_TRUE(c.cut == Cut{});
    EXPECT_FALSE(c.placed);
    EXPECT_EQ(top(c.solid), 500000);
    EXPECT_EQ(top(c.whole), 500000);
    e.set(RockOf::Ground, { 3, 2, { { 0, 6 * kM } } });          // buried
    EXPECT_TRUE(e.column(3, 2, {}).cut == Cut{});
    ColumnRock gone{ 3, 2, {} };
    e.set(RockOf::Parts, gone);
    EXPECT_FALSE(e.hasParts(3, 2));
    RockEdits bare;                                              // a cut without cells or whole: the ground alone, never empty
    ColumnRock k{ 3, 2, {} };
    k.cut = c.cut;
    k.cut.topUm = 5 * kM;
    bare.set(RockOf::Parts, k);
    EXPECT_EQ(bare.column(3, 2, {}).whole.size(), 1u);
}

TEST(SweColumns, EditedGroundIsTheGroundFromTheStart) {
    auto bed = [](int i, int j) { return (int64_t)(3 + (i * 7 + j * 3) % 4) * kM + (i * 130000) % kM; };
    auto dug = [&](int i, int j) { return i % 5 == 0 ? bed(i, j) / 2 : i % 7 == 0 ? bed(i, j) + 2300000 : bed(i, j); };
    auto a = World(48, 48, 12, bed), b = World(48, 48, 12, dug), whole = World(48, 48, 12, bed);
    std::vector<ColumnRock> cols, back;
    for (int j = 47; j >= 0; --j)
        for (int i = 0; i < 48; ++i) { cols.push_back(To(i, j, dug(i, j))); back.push_back(To(i, j, bed(i, j))); }
    cols.push_back(To(-1, 3, kM)); cols.push_back(To(48, 3, kM));                             // outside: nothing
    const ColumnsDone d = a->setColumns(cols);
    EXPECT_GT(d.changed, 48 * 10);
    EXPECT_LT(d.changed, 48 * 20);
    EXPECT_EQ(d.movedUm, 0);
    EXPECT_EQ(a->terrain().runs, b->terrain().runs);
    EXPECT_EQ(a->terrain().share, b->terrain().share);
    EXPECT_EQ(a->stateHash(), b->stateHash());
    EXPECT_EQ(a->setColumns(cols).changed, 0) << "the same again";
    ExpectWhole(*a);
    a->setColumns(back);
    EXPECT_EQ(a->stateHash(), whole->stateHash());
}

// 6 x 6 x 1.5 m of rock into a lake 2 m deep, over a box's edge, in 2D and in a box: the water goes to the lake round it at
// once, not into a tower on the rock; exact; the lake comes to rest higher.
TEST(SweColumns, RockIntoALakeRaisesIt) {
    for (const bool box : { false, true }) {
        SCOPED_TRACE(box ? "3D" : "2D");
        auto h = World(64, 64, 12, [](int i, int j) { return i > 1 && j > 1 && i < 62 && j < 62 ? 2250000 : 9 * kM; });
        FillTo(*h, 2, 2, 62, 62, 4250000);
        if (box) { h->receiveDrop(24, 24, 24, 24, 0); h->tick(); }
        ASSERT_EQ(h->boxAt(30, 30) >= 0, box);
        const int64_t tot = h->totalUm();
        std::vector<ColumnRock> cols;
        for (int j = 29; j < 35; ++j)
            for (int i = 45; i < 51; ++i) cols.push_back(To(i, j, 3750000));                  // column 47/48: a tile's edge
        const ColumnsDone d = h->setColumns(cols);
        EXPECT_EQ(d.changed, 36);
        EXPECT_EQ(d.movedUm, 36ll * 1500000);
        EXPECT_EQ(d.lostUm, 0);
        EXPECT_EQ(h->totalUm(), tot);
        ExpectWhole(*h);
        int64_t top = 0;
        for (int j = 2; j < 62; ++j)
            for (int i = 2; i < 62; ++i) top = std::max(top, h->bedUm(i, j) + h->columnWaterUm(i, j));
        EXPECT_LE(top, 4250000 + 60000);
        int64_t fastest = 0;
        for (int t = 0; t < 3000; ++t) { h->tick(); if (t < 100 || t % 20 == 0) fastest = std::max(fastest, FastestMmS(*h)); }
        EXPECT_LT(fastest, 3000);
        EXPECT_EQ(h->totalUm(), tot);
        EXPECT_EQ(h->worstLedgerUm(), 0);
        const double want = 4250000 + 36.0 * 1500000 / 3600;
        for (const std::array<int, 2>& p : std::vector<std::array<int, 2>>{ { 5, 5 }, { 47, 31 }, { 58, 40 } })
            EXPECT_NEAR((double)(h->bedUm(p[0], p[1]) + h->columnWaterUm(p[0], p[1])), want, 30000) << p[0] << ", " << p[1];
        ExpectWhole(*h);
    }
}

// Rock over all of a pond: the water stands on it; over a whole walled basin up to the top layer: it goes to the nearest open column.
TEST(SweColumns, WaterWithNoNeighboursGoesUp) {
    auto pond = [](int i, int j) { return i >= 10 && i < 14 && j >= 10 && j < 14 ? 2 * kM : 5 * kM; };
    auto h = World(32, 32, 10, pond);
    FillTo(*h, 10, 10, 14, 14, 3 * kM);
    std::vector<ColumnRock> cols;
    for (int j = 10; j < 14; ++j)
        for (int i = 10; i < 14; ++i) cols.push_back(To(i, j, 5 * kM));
    EXPECT_EQ(h->setColumns(cols).movedUm, 16 * kM);
    for (int j = 10; j < 14; ++j)
        for (int i = 10; i < 14; ++i) EXPECT_EQ(h->columnWaterUm(i, j), kM);
    for (ColumnRock& c : cols) c = To(c.i, c.j, 10 * kM);
    const ColumnsDone d = h->setColumns(cols);
    EXPECT_EQ(d.lostUm, 0);
    EXPECT_EQ(h->columnWaterUm(11, 11), 0);
    EXPECT_EQ(h->totalUm(), 16 * kM);
    for (int t = 0; t < 200; ++t) h->tick();
    EXPECT_EQ(h->massErrorUm(), 0);
    EXPECT_EQ(h->worstLedgerUm(), 0);
}

// Gate: 1 m^3/s in a channel 6 m wide falling 1:200. A dam 2 m high across it, whole, as placed in one call; after 60 s a
// gap is dug in it; then it goes. Held water rises behind the dam, the bed below runs dry, the gap lets it through; exact
// mass every substep, no blow-up; one hash on 1, 4 and 8 threads and with the evaluate caches off.
TEST(SweColumns, DamInAStream) {
    auto bed = [](int i, int j) { return j >= 13 && j < 19 ? 3 * kM + (127 - i) * 5000 : 8 * kM; };
    auto run = [&](JobSystem* js, bool cache, bool print) {
        auto h = World(128, 32, 12, bed, {}, Edge::ManningOutflow);
        h->setJobs(js);
        h->setEvalCache(cache);
        for (int j = 13; j < 19; ++j)
            for (int i = 0; i < 128; ++i) h->setDepthUm(i, j, 250000);
        h->evaluate();
        for (int j = 13; j < 19; ++j) h->setSourceMm3s(1, j, 1000000000 / 6);
        int64_t fastest = 0;
        auto ticks = [&](int n) { for (int t = 0; t < n; ++t) { h->tick(); fastest = std::max(fastest, FastestMmS(*h)); } };
        ticks(1200);
        const int64_t flowing = h->columnWaterUm(100, 16);
        EXPECT_GT(flowing, 100000);
        std::vector<ColumnRock> dam, gap, none;
        for (int j = 13; j < 19; ++j)
            for (int i = 64; i < 66; ++i) {
                dam.push_back(To(i, j, bed(i, j) + 2 * kM));
                if (j == 15 || j == 16) gap.push_back(To(i, j, bed(i, j)));
                none.push_back(To(i, j, bed(i, j)));
            }
        const int64_t before = h->totalUm(), edits = h->massLedger().edits;
        const ColumnsDone d = h->setColumns(dam);
        EXPECT_EQ(d.changed, 12);
        EXPECT_GT(d.movedUm, 0);
        EXPECT_EQ(h->totalUm(), before);
        EXPECT_EQ(h->massLedger().edits, edits);
        ticks(2400);
        const int64_t held = h->columnWaterUm(60, 16), below = h->columnWaterUm(100, 16);
        EXPECT_GT(held, flowing + 200000);
        EXPECT_LT(below, flowing / 2);
        EXPECT_EQ(h->columnWaterUm(64, 16), 0) << "nothing comes over it yet";
        auto past = [](const Hybrid& w) {                        // the water that has come past the dam
            int64_t um = w.massLedger().leftEdges;
            for (int j = 13; j < 19; ++j)
                for (int i = 66; i < 128; ++i) um += w.columnWaterUm(i, j);
            return um;
        };
        const int64_t shut = past(*h);
        ticks(400);
        const int64_t opened = past(*h);
        EXPECT_LT(std::llabs(opened - shut), 10000) << "a dam lets nothing through";
        // the same water, at rest, behind a dam that has the gap from the start and behind one the gap is dug into
        const auto depths = [&] { std::vector<int64_t> d; for (int j = 13; j < 19; ++j) for (int i = 0; i < 128; ++i) d.push_back(h->columnWaterUm(i, j)); return d; }();
        auto fromRest = [&](bool dug) {
            auto w = World(128, 32, 12, [&](int i, int j) {
                const bool rock = (i == 64 || i == 65) && j >= 13 && j < 19 && (dug || (j != 15 && j != 16));
                return bed(i, j) + (rock ? 2 * kM : 0);
            }, {}, Edge::ManningOutflow);
            w->setJobs(js);
            for (int j = 13, n = 0; j < 19; ++j)
                for (int i = 0; i < 128; ++i) w->setDepthUm(i, j, depths[n++]);
            w->evaluate();
            for (int j = 13; j < 19; ++j) w->setSourceMm3s(1, j, 1000000000 / 6);
            if (dug) { EXPECT_EQ(w->setColumns(gap).changed, 4); }
            const int64_t was = past(*w);
            for (int t = 0; t < 1600; ++t) w->tick();
            return past(*w) - was;
        };
        if (print) {
            const int64_t built = fromRest(false), dug = fromRest(true);
            std::printf("[ swe columns ] from rest, 40 s: %.2f m^3 through a gap from the start, %.2f through a dug one\n", built * 1e-6, dug * 1e-6);
            EXPECT_GT(built, 0);
            EXPECT_NEAR((double)dug, (double)built, 0.1 * (double)built) << "a dug gap passes what a built one does";
        }
        h->setColumns(gap);
        ticks(1600);
        const int64_t through = past(*h) - opened;
        EXPECT_GT(through, 0);
        h->setColumns(none);
        ticks(400);
        if (print)
            std::printf("[ swe columns ] dam: %.2f m flowing, %.2f m held and %.3f m below after 60 s, %.1f m^3 through the gap in 40 s; fastest %.2f m/s, %d boxes, %d rebuilds\n",
                        flowing * 1e-6, held * 1e-6, below * 1e-6, through * 1e-6, fastest * 1e-3, h->boxCount(), h->rebuilds());
        EXPECT_LT(fastest, 12000);
        EXPECT_EQ(h->worstLedgerUm(), 0);
        ExpectWhole(*h);
        return h->stateHash();
    };
    JobSystem js1(1), js4(4), js8(8);
    const uint64_t a = run(&js1, true, true);
    EXPECT_EQ(run(&js4, true, false), a) << "4 threads";
    EXPECT_EQ(run(&js8, true, false), a) << "8 threads";
    EXPECT_EQ(run(nullptr, false, false), a) << "every column probed every tick";
}

// Digging from a dry pit into the lake beside it: the wall holds, then the water runs in and the levels meet.
TEST(SweColumns, DiggingIntoALakeLetsItIn) {
    auto run = [](JobSystem* js, bool settle) {
        auto h = World(64, 48, 12, [](int i, int j) {
            if (j < 8 || j >= 40) return 8 * kM;
            return i >= 4 && i < 30 ? 2400000 : i >= 32 && i < 60 ? 1 * kM : 8 * kM;
        });
        h->setJobs(js);
        FillTo(*h, 4, 8, 30, 40, 5 * kM);
        const int64_t tot = h->totalUm();
        for (int t = 0; t < 40; ++t) h->tick();
        EXPECT_EQ(h->columnWaterUm(34, 24), 0);
        // one block a call, from the pit's side
        for (const int i : { 31, 30 })
            for (int j = 14; j < 34; ++j) {
                h->setColumns({ To(i, j, 2 * kM) });
                h->tick();
            }
        for (int t = 0; t < 300; ++t) h->tick();
        const uint64_t hash = h->stateHash();
        ExpectWhole(*h);
        if (!settle) return hash;
        int64_t fastest = 0;
        for (int t = 0; t < 6000; ++t) { h->tick(); if (t % 20 == 0) fastest = std::max(fastest, FastestMmS(*h)); }
        EXPECT_LT(fastest, 15000);
        EXPECT_EQ(h->totalUm() + h->massLedger().evaporated, tot);
        EXPECT_EQ(h->worstLedgerUm(), 0);
        EXPECT_NEAR((double)(h->bedUm(10, 24) + h->columnWaterUm(10, 24)), (double)(h->bedUm(50, 24) + h->columnWaterUm(50, 24)), 100000);
        ExpectWhole(*h);
        return hash;
    };
    JobSystem js4(4), js8(8);
    const uint64_t a = run(nullptr, false);
    EXPECT_EQ(run(&js4, true), a);
    EXPECT_EQ(run(&js8, false), a);
}

// A chamber dug under a lake's bed, rock left between: a box is made at once and the water stays on the rock. With no room for a box
// the chamber stays shut. Then the rock between goes, and the lake fills the chamber.
TEST(SweColumns, AChamberUnderALake) {
    for (const bool room : { true, false }) {
        SCOPED_TRACE(room);
        TierConfig tc;
        if (!room) tc.maxCells3 = 1;
        auto h = World(48, 48, 12, [](int i, int j) { return i > 1 && j > 1 && i < 46 && j < 46 ? 7 * kM : 11 * kM; }, tc);
        FillTo(*h, 2, 2, 46, 46, 9 * kM);
        const int64_t tot = h->totalUm();
        std::vector<ColumnRock> dig, open;
        for (int j = 20; j < 24; ++j)
            for (int i = 20; i < 24; ++i) {
                dig.push_back({ i, j, { { 0, 2 * kM }, { 5 * kM, 7 * kM } } });
                open.push_back(To(i, j, 2 * kM));
            }
        const ColumnsDone d = h->setColumns(dig);
        EXPECT_EQ(d.shut, room ? 0 : 16);
        EXPECT_EQ(d.movedUm, 0);
        EXPECT_EQ(h->boxAt(21, 21) >= 0, room);
        EXPECT_EQ(h->bedUm(21, 21), room ? 2 * kM : 7 * kM);
        ExpectWhole(*h);
        for (int t = 0; t < 400; ++t) h->tick();
        EXPECT_NEAR((double)h->columnWaterUm(21, 21), 2e6, 20000);
        if (room) {
            const int b = h->boxAt(21, 21);
            ASSERT_GE(b, 0) << "2D cannot hold it: the box stays";
            EXPECT_EQ(h->cells(b)->fillUm(21 - h->boxX(b), 21 - h->boxY(b), 2), 0) << "dry";
        }
        EXPECT_EQ(h->setColumns(open).changed, 16);
        for (int t = 0; t < 2400; ++t) h->tick();
        EXPECT_NEAR((double)h->columnWaterUm(21, 21), 7e6 - 80e6 / 1936, 100000);
        EXPECT_EQ(h->totalUm(), tot);
        EXPECT_EQ(h->worstLedgerUm(), 0);
        ExpectWhole(*h);
    }
}

// (#6066) The box of an earlier dig, roofed and still dry, stays: with no room for both, the later dig's opening stays shut.
TEST(SweColumns, ARoofedBoxDoesNotCloseForRoom) {
    int64_t one = 0;                     // cells with the first dig's box, from the first run
    for (const int pass : { 0, 1 }) {
        SCOPED_TRACE(pass);
        TierConfig tc;
        tc.maxCells3 = pass == 0 ? 0 : one + 16;
        auto h = World(128, 48, 12, [](int i, int j) { return i > 1 && j > 1 && i < 126 && j < 46 ? 7 * kM : 11 * kM; }, tc);
        FillTo(*h, 2, 2, 126, 46, 9 * kM);
        auto chamber = [](int x) {
            std::vector<ColumnRock> dig;
            for (int j = 20; j < 24; ++j)
                for (int i = x; i < x + 4; ++i) dig.push_back({ i, j, { { 0, 2 * kM }, { 5 * kM, 7 * kM } } });
            return dig;
        };
        EXPECT_EQ(h->setColumns(chamber(20)).shut, 0);
        ASSERT_GE(h->boxAt(21, 21), 0);
        if (pass == 0) { one = h->cells3(); continue; }
        EXPECT_EQ(h->setColumns(chamber(100)).shut, 16);
        EXPECT_GE(h->boxAt(21, 21), 0) << "the first dig's box";
        EXPECT_LT(h->boxAt(101, 21), 0);
        EXPECT_LE(h->cells3(), tc.maxCells3);
        ExpectWhole(*h);
    }
}

// (#4176, #6066) With a fall's box holding nearly all the cap, a tunnel dug from under a lake still gets 3D cells and
// fills: beside the fall's box where it fits, else that box closes for it.
TEST(SweColumns, ATunnelUnderALakeWithAFallOpen) {
    auto bed = [](int i, int j) {
        if (j < 2 || j >= 46 || i < 2 || i >= 126) return 11 * kM;
        if (i < 46) return 7 * kM;       // the lake's
        if (i < 80) return 11 * kM;
        return i < 96 ? 8 * kM : 3 * kM; // a pool over a 5 m step
    };
    int64_t fall = 0;                    // cells of the fall's box, from the first run
    for (const int pass : { 0, 1, 2 }) { // no cap, room beside the fall, no room beside it
        SCOPED_TRACE(pass);
        TierConfig tc;
        tc.maxCells3 = pass == 0 ? 0 : pass == 1 ? fall * 10 / 9 + 8000 : fall * 10 / 9 + 16;
        auto h = World(128, 48, 12, bed, tc);
        FillTo(*h, 2, 2, 46, 46, 9 * kM);
        FillTo(*h, 80, 2, 96, 46, 10 * kM);
        for (int t = 0; t < 200 && !h->hasBox(); ++t) h->tick();
        for (int t = 0; t < 20; ++t) h->tick();
        ASSERT_GE(h->boxAt(96, 24), 0) << "the fall's box";
        if (pass == 0) { fall = h->cells3(); continue; }
        const int64_t tot = h->totalUm();
        std::vector<ColumnRock> dig;     // across three tiles: more than the fall's box leaves of the cap
        for (int j = 8; j < 40; ++j) {
            dig.push_back(To(19, j, 2 * kM));
            for (int i = 20; i < 24; ++i) dig.push_back({ i, j, { { 0, 2 * kM }, { 5 * kM, 7 * kM } } });
        }
        const ColumnsDone d = h->setColumns(dig);
        std::printf("[ edit box ] pass %d: fall %lld cells, cap %lld, after the dig %lld\n", pass, (long long)fall,
                    (long long)tc.maxCells3, (long long)h->cells3());
        EXPECT_EQ(d.shut, 0);
        EXPECT_GE(h->boxAt(22, 20), 0);
        EXPECT_EQ(h->boxAt(96, 24) >= 0, pass == 1);
        EXPECT_LE(h->cells3(), tc.maxCells3);
        for (int t = 0; t < 400; ++t) { h->tick(); ASSERT_LE(h->cells3(), tc.maxCells3) << t; }
        EXPECT_GT(h->columnWaterUm(23, 20), kM) << "water entered";
        EXPECT_EQ(h->totalUm() + h->massLedger().evaporated, tot);
        EXPECT_EQ(h->worstLedgerUm(), 0);
        ExpectWhole(*h);
    }
}

// A part is one more span: a wall through the lake parts it, a deck in the water leaves what is over and under it; taking the part away
// gives the ground back, dug in the meantime or not.
TEST(SweColumns, PartsAndGroundApart) {
    auto h = World(48, 48, 12, [](int i, int j) { return i > 1 && j > 1 && i < 46 && j < 46 ? 2300000 : 11 * kM; });
    FillTo(*h, 2, 2, 46, 46, 6 * kM);
    const RockColumns ground = h->terrain();
    const int64_t tot = h->totalUm();
    RockEdits e;
    auto put = [&](RockOf what, const std::vector<ColumnRock>& cols) {
        std::vector<ColumnRock> all;
        for (const ColumnRock& c : cols) { e.set(what, c); all.push_back(e.column(c.i, c.j, ground.spans(c.i, c.j))); }
        return h->setColumns(all);
    };
    std::vector<ColumnRock> wall, gone, deck;
    for (int j = 2; j < 46; ++j) { wall.push_back({ 24, j, { { 2300000, 8 * kM } } }); gone.push_back({ 24, j, {} }); }
    for (int i = 8; i < 12; ++i) deck.push_back({ i, 30, { { 4 * kM, 4200000 } } });
    EXPECT_EQ(put(RockOf::Parts, wall).changed, 44);
    EXPECT_EQ(h->bedUm(24, 20), 8 * kM);
    EXPECT_EQ(put(RockOf::Parts, deck).movedUm, 4 * kM) << "the deck's own layer";
    const int b = h->boxAt(9, 30);
    ASSERT_GE(b, 0);
    EXPECT_GT(h->cells(b)->fillUm(9 - h->boxX(b), 30 - h->boxY(b), 5), 900000) << "the water on the deck";
    EXPECT_EQ(put(RockOf::Ground, { To(24, 20, 1 * kM) }).changed, 1);
    EXPECT_EQ(h->bedUm(24, 20), 1 * kM) << "a wall that starts at the old bed: dug under";
    for (int t = 0; t < 200; ++t) h->tick();
    EXPECT_EQ(put(RockOf::Parts, gone).changed, 44);
    EXPECT_EQ(h->bedUm(24, 21), 2300000);
    EXPECT_EQ(h->bedUm(24, 20), 1 * kM);
    EXPECT_EQ(e.size(), 5u) << "the deck and the dug column";
    for (int t = 0; t < 1200; ++t) h->tick();
    EXPECT_EQ(h->totalUm(), tot);
    EXPECT_EQ(h->worstLedgerUm(), 0);
    ExpectWhole(*h);
}

// (#5863) Rock on a box's side changes: the box keeps its cells and gets new ports, one per open cell on a side, and a port
// that stays keeps its speed.
TEST(SweColumns, AnEditOnABoxSideRemakesItsPorts) {
    auto h = World(96, 96, 12, [](int i, int j) { return i > 1 && j > 1 && i < 94 && j < 94 ? 7 * kM : 11 * kM; });
    FillTo(*h, 2, 2, 94, 94, 9 * kM);
    h->setColumns({ { 40, 40, { { 0, 2 * kM }, { 5 * kM, 7 * kM } } } });
    for (int t = 0; t < 40; ++t) h->tick();
    const int b = h->boxAt(40, 40);
    ASSERT_GE(b, 0);
    const Cells* cells = h->cells(b);
    const int x0 = h->boxX(b), y0 = h->boxY(b), nx = cells->nx(), ny = cells->ny();
    ASSERT_GT(x0, 0);
    auto speeds = [&] {
        std::map<std::array<int, 4>, int64_t> m;
        for (int p = 0; p < cells->portCount(); ++p) {
            int i, j, k;
            PortDir d;
            cells->portFace(p, &i, &j, &k, &d);
            m[{ i, j, k, (int)d }] = cells->portSpeedE9(p);
        }
        return m;
    };
    const auto was = speeds();
    h->setColumns({ To(x0, y0 + 4, 9 * kM) }); // a west side column, 2 m up
    ASSERT_EQ(h->boxAt(40, 40), b);
    EXPECT_EQ(h->cells(b), cells) << "the same cells";
    const auto now = speeds();
    EXPECT_EQ(now.size() + 2, was.size());
    for (const auto& [face, u] : now) {
        ASSERT_TRUE(was.count(face));
        EXPECT_EQ(u, was.at(face));
    }
    int open = 0;
    for (int k = 0; k < cells->nz(); ++k) {
        for (int j = 0; j < ny; ++j) open += !cells->solid(0, j, k) + (x0 + nx < 96 && !cells->solid(nx - 1, j, k));
        for (int i = 0; i < nx; ++i) open += (y0 > 0 && !cells->solid(i, 0, k)) + (y0 + ny < 96 && !cells->solid(i, ny - 1, k));
    }
    EXPECT_EQ(cells->portCount(), open);
    const auto before = speeds();
    h->setColumns({ To(x0, y0 + 4, 3 * kM) }); // lowered: faces that were rock open
    ASSERT_EQ(h->boxAt(40, 40), b) << "still a 3D box";
    EXPECT_EQ(h->cells(b), cells);
    int added = 0;
    for (const auto& [face, u] : speeds()) {
        const auto old = before.find(face);
        added += old == before.end();
        EXPECT_EQ(u, old == before.end() ? 0 : old->second) << "a new port starts at rest";
    }
    EXPECT_GT(added, 0);
    for (int t = 0; t < 200; ++t) h->tick();
    ExpectWhole(*h);
}

// Gate: 120 random edits over a stream, a lake and boxes, up and down, with roofs: exact mass after each, everything agrees with the
// terrain, under the cap, one hash on 1, 4 and 8 threads.
TEST(SweColumns, RandomEditsStayExact) {
    auto run = [](JobSystem* js) {
        TierConfig tc;
        auto h = World(96, 64, 12, [](int i, int j) { return i > 1 && j > 1 && i < 94 && j < 62 ? 3 * kM + (int64_t)(i / 8) * 137000 : 10 * kM; }, tc);
        h->setJobs(js);
        FillTo(*h, 2, 2, 94, 62, 5 * kM);
        const int64_t tot = h->totalUm();
        uint64_t x = 12345;
        auto rnd = [&x](int n) { x = x * 6364136223846793005ull + 1442695040888963407ull; return (int)((x >> 33) % (uint64_t)n); };
        int64_t most = 0, shut = 0;
        for (int e = 0; e < 120; ++e) {
            const int ci = 2 + rnd(92), cj = 2 + rnd(60), r = rnd(4), z = rnd(9);
            const bool roof = rnd(4) == 0;
            std::vector<ColumnRock> cols;
            for (int j = std::max(2, cj - r); j <= std::min(61, cj + r); ++j)
                for (int i = std::max(2, ci - r); i <= std::min(93, ci + r); ++i) {
                    ColumnRock c = To(i, j, 500000 + z * 700000);
                    if (roof) c.solid.push_back({ 5 * kM + z * 200000, 7 * kM + z * 100000 });
                    cols.push_back(c);
                }
            const ColumnsDone d = h->setColumns(cols);
            shut += d.shut;
            EXPECT_EQ(d.lostUm, 0);
            EXPECT_EQ(h->totalUm() + h->massLedger().evaporated, tot) << "edit " << e;
            if (e % 25 == 0) ExpectWhole(*h);
            for (int t = 0; t < 5; ++t) h->tick();
            most = std::max(most, h->cells3());
        }
        std::printf("[ swe columns ] 120 random edits: at most %lld cells, %lld openings shut, fastest at the end %.2f m/s\n", (long long)most,
                    (long long)shut, FastestMmS(*h) * 1e-3);
        EXPECT_GT(most, 2000) << "boxes were edited";
        for (int t = 0; t < 200; ++t) h->tick();
        EXPECT_LT(FastestMmS(*h), 15000);
        EXPECT_EQ(h->totalUm() + h->massLedger().evaporated, tot);
        EXPECT_EQ(h->worstLedgerUm(), 0);
        ExpectWhole(*h);
        return h->stateHash();
    };
    JobSystem js4(4), js8(8);
    const uint64_t a = run(nullptr);
    EXPECT_EQ(run(&js4), a);
    EXPECT_EQ(run(&js8), a);
}

} // namespace
#endif
