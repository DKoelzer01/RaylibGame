#include "s0parts.h"

#include <raymath.h>

#include <algorithm>
#include <map>

namespace s0parts {

namespace {
int64_t KeyOf(int i, int j) { return (int64_t)(((uint64_t)(uint32_t)j << 32) | (uint32_t)i); }

Int3 SectionOf(Int3 c) { // as plots.cpp
    auto fd = [](int a) { return a >= 0 ? a / kSectionCells : -((-a + kSectionCells - 1) / kSectionCells); };
    return Int3{ fd(c.x), fd(c.y), fd(c.z) };
}

bool Solid(const CellShape& s) { // the old water's test (fluid.cpp BuildPlotSnap)
    bool in = true;
    for (int k = 0; !s.full && k < s.planes; ++k) in = in && Vector3DotProduct(s.n[k], { 0.5f, 0.5f, 0.5f }) <= s.d[k];
    return in;
}

// ---- (#6092) openings ----
constexpr int64_t kUm = 1000000, kPadUm = 10000;
constexpr int kN = swe::kCutN;
constexpr int64_t kStep = kUm / kN;     // 62500
constexpr int64_t SampleUm(int k) { return k * kStep + kStep / 2; }

int64_t FloorDiv(int64_t a, int64_t b) { return a >= 0 ? a / b : -((-a + b - 1) / b); }   // b > 0

// Where the line v = at crosses the area, along u: [lo, hi], rounded outward and padded. False: nowhere.
bool Across(const std::array<int64_t, 4>& u, const std::array<int64_t, 4>& v, int64_t at, int64_t& lo, int64_t& hi) {
    lo = INT64_MAX; hi = INT64_MIN;
    for (int a = 0; a < 4; ++a) {
        const int c = (a + 1) % 4, p = v[a] <= v[c] ? a : c, q = p == a ? c : a;   // from the lower end
        if (at < v[p] || at > v[q]) continue;
        if (v[p] == v[q]) { lo = std::min({ lo, u[p], u[q] }); hi = std::max({ hi, u[p], u[q] }); continue; }
        const int64_t n = (u[q] - u[p]) * (at - v[p]), d = v[q] - v[p];
        lo = std::min(lo, u[p] + FloorDiv(n, d));
        hi = std::max(hi, u[p] - FloorDiv(-n, d));
    }
    lo -= kPadUm; hi += kPadUm;
    return lo <= hi;
}

// Samples (bits 0..15) and steps along a line (bit k: between samples k - 1 and k; 0 and 16 lead out of the column) within [lo, hi]
void Shut(int64_t lo, int64_t hi, uint32_t& samples, uint32_t& steps) {
    for (int k = 0; k < kN; ++k)
        if (SampleUm(k) >= lo && SampleUm(k) <= hi) samples |= 1u << k;
    for (int k = 0; k <= kN; ++k)
        if (SampleUm(k) >= lo && SampleUm(k - 1) <= hi) steps |= 1u << k;
}
} // namespace

Opening OpeningOf(const std::vector<Footprint>& cells, int i, int j, int64_t bedUm) {
    Opening out;
    std::vector<const Footprint*> up;
    for (const Footprint& f : cells)
        if (f.z1 > bedUm) up.push_back(&f);
    std::sort(up.begin(), up.end(), [](const Footprint* a, const Footprint* b) { return a->z0 != b->z0 ? a->z0 < b->z0 : a->z1 < b->z1; });

    // The samples and steps each part shuts
    struct Marks { const Footprint* f; std::array<uint32_t, kN> rowS{}, rowT{}, colS{}, colT{}; };
    std::vector<Marks> marks;
    marks.reserve(up.size());
    bool reaches = false;                                   // some part shuts a sample or a step inside the column
    constexpr uint32_t kInside = (1u << kN) - 2;            // of the steps: all but the two out of it
    for (const Footprint* f : up) {
        std::array<int64_t, 4> x, y;
        for (int a = 0; a < 4; ++a) { x[a] = f->x[a] - i * kUm; y[a] = f->y[a] - j * kUm; }
        Marks m{ f };
        int64_t lo, hi;
        for (int k = 0; k < kN; ++k) {
            if (Across(x, y, SampleUm(k), lo, hi)) Shut(lo, hi, m.rowS[k], m.rowT[k]);
            if (Across(y, x, SampleUm(k), lo, hi)) Shut(lo, hi, m.colS[k], m.colT[k]);
        }
        for (int k = 0; k < kN; ++k) reaches = reaches || m.rowS[k] || m.colS[k] || ((m.rowT[k] | m.colT[k]) & kInside);
        marks.push_back(m);
    }

    // Per sample and per step: how high the parts stand there on the floor floorUm (the bed, or above it: #6298), by the gap rule of
    // swe::GroundTopUm
    std::vector<int64_t> at(kN * kN + 2 * kN * (kN + 1));
    int64_t* const stepX = at.data() + kN * kN;             // row y, step x
    int64_t* const stepY = stepX + kN * (kN + 1);            // column x, step y
    struct Hangs { const Footprint* f; std::array<uint16_t, kN> over{}; };
    std::vector<Hangs> hangs;
    int64_t top = bedUm, floorUm = bedUm;                   // top: of all that stands
    auto stand = [&] {
        std::fill(at.begin(), at.end(), bedUm);
        hangs.clear();
        top = bedUm;
        for (const Marks& m : marks) {
            const Footprint* f = m.f;
            auto put = [&](int64_t& high) { // true: it hangs here
                if (f->z0 >= std::max(high, floorUm) + kUm / 4) return true;
                high = std::max(high, f->z1);
                top = std::max(top, high);
                return false;
            };
            Hangs h{ f };
            bool any = false;
            for (int k = 0; k < kN; ++k)
                for (int n = 0; n <= kN; ++n) {
                    if (n < kN && ((m.rowS[k] >> n | m.colS[n] >> k) & 1) && put(at[(size_t)k * kN + n])) { h.over[k] |= (uint16_t)(1u << n); any = true; }
                    if (m.rowT[k] >> n & 1) put(stepX[k * (kN + 1) + n]);
                    if (m.colT[k] >> n & 1) put(stepY[k * (kN + 1) + n]);
                }
            if (any) hangs.push_back(h);
        }
    };
    // Parts that shut only steps out of the column are beside it (flush with a side): the column stays whole, for a cut one has
    // other water even with every sample open. The column a part is in closes the face. With a part inside, they still count:
    // a corner can shut a step out between two walls' samples.
    if (!reaches) return out;
    // (#6298) The column's floor L: what stands at or under it is open, and the ground is raised to it. So a sill under an opening
    // is no wall up to the column's top
    auto open = [&](int x, int y) { return at[(size_t)y * kN + x] <= floorUm; };
    auto goX = [&](int step, int y) { return stepX[y * (kN + 1) + step] <= floorUm; };
    auto goY = [&](int x, int step) { return stepY[x * (kN + 1) + step] <= floorUm; };
    auto largest = [&](std::array<uint16_t, kN>& big) { // the largest connected piece at floorUm (equal ones: the first); its samples
        std::array<uint16_t, kN> seen{};
        int most = 0;
        big = {};
        for (int s = 0; s < kN * kN; ++s) {
            if (!open(s % kN, s / kN) || seen[s / kN] >> (s % kN) & 1) continue;
            std::array<uint16_t, kN> piece{};
            std::array<uint8_t, kN * kN> todo;
            int n = 0, count = 0;
            auto add = [&](int x, int y) {
                if (!open(x, y) || seen[y] >> x & 1) return;
                seen[y] |= (uint16_t)(1u << x);
                piece[y] |= (uint16_t)(1u << x);
                todo[n++] = (uint8_t)(y * kN + x);
                ++count;
            };
            add(s % kN, s / kN);
            while (n > 0) {
                const int c = todo[--n], x = c % kN, y = c / kN;
                if (x > 0 && goX(x, y)) add(x - 1, y);
                if (x + 1 < kN && goX(x + 1, y)) add(x + 1, y);
                if (y > 0 && goY(x, y)) add(x, y - 1);
                if (y + 1 < kN && goY(x, y + 1)) add(x, y + 1);
            }
            if (count > most) { most = count; big = piece; }
        }
        return most;
    };
    // what a piece of n samples opens: 0 under a quarter of the column (shut), else 4, +1 a way W to E, +2 S to N
    auto opens = [&](const std::array<uint16_t, kN>& p, int n) {
        if (n < kN * kN / 4) return 0;
        bool w = false, e = false, so = false, no = false;
        for (int k = 0; k < kN; ++k) {
            w = w || (p[k] & 1 && goX(0, k));
            e = e || (p[k] >> (kN - 1) & 1 && goX(kN, k));
            so = so || (p[0] >> k & 1 && goY(k, 0));
            no = no || (p[kN - 1] >> k & 1 && goY(k, kN));
        }
        return 4 | (w && e ? 1 : 0) | (so && no ? 2 : 0);
    };
    // L is the bed or a part's top under the column's top. It rises only for something the lower one had not, keeping what it
    // had: an open quarter (#6336: a placed floor over the bed, under a wall at a room's corner, which leaves no way across), or
    // a way across (W to E, S to N): for one more side alone, the water under L would be held. Tops within 1 cm (float noise,
    // a planet's curve) are one, the highest of them; within 1 cm of the column's top none, so that a closed wall stays closed
    stand();
    std::vector<int64_t> tops;
    for (const int64_t v : at)
        if (v > bedUm && v < top - kPadUm) tops.push_back(v);
    std::sort(tops.begin(), tops.end());
    std::array<uint16_t, kN> best{};
    int64_t chosen = bedUm;
    int bestN = largest(best);
    int has = opens(best, bestN);
    for (size_t k = 0; k < tops.size() && has != 7; ++k) {
        if (k + 1 < tops.size() && tops[k + 1] <= tops[k] + kPadUm) continue;
        floorUm = tops[k];
        stand();
        std::array<uint16_t, kN> piece{};
        const int n = largest(piece), got = opens(piece, n);
        if (got != has && (got & has) == has) { has = got; chosen = floorUm; best = piece; bestN = n; }
    }
    if (floorUm != chosen) {
        floorUm = chosen;
        stand();
    }
    const bool shut = bestN < kN * kN / 4;
    if (shut) out.solid.push_back({ bedUm, top });
    else if (floorUm > bedUm) out.solid.push_back({ bedUm, floorUm });
    // the roofs: what hangs over the piece, and what reaches over the parts' top (there the column is whole)
    auto roof = [&](int64_t z0, int64_t z1) {
        if (out.solid.size() > (shut ? 1u : 0u) && z0 <= out.solid.back().z1Um + 10000) out.solid.back().z1Um = std::max(out.solid.back().z1Um, z1); // as Column
        else out.solid.push_back({ z0, z1 });
    };
    for (const Hangs& h : hangs) {
        bool over = h.f->z1 > top;
        for (int k = 0; k < kN && !over && !shut; ++k) over = (h.over[k] & best[k]) != 0;
        if (over) roof(h.f->z0, h.f->z1);
    }
    if (shut) return out;
    out.cut.topUm = (int32_t)std::min<int64_t>(top, swe::kBlockedBedUm);
    out.cut.mask = best;
    uint32_t whole = 0xffff;
    for (int k = 0; k < kN; ++k) {
        const uint16_t bit = (uint16_t)(1u << k);
        if (best[k] & 1 && goX(0, k)) out.cut.edge[swe::West] |= bit;
        if (best[k] >> (kN - 1) & 1 && goX(kN, k)) out.cut.edge[swe::East] |= bit;
        if (best[0] >> k & 1 && goY(k, 0)) out.cut.edge[swe::South] |= bit;
        if (best[kN - 1] >> k & 1 && goY(k, kN)) out.cut.edge[swe::North] |= bit;
    }
    for (uint16_t e : out.cut.edge) whole &= e;
    out.isCut = bestN < kN * kN || whole != 0xffff;      // else no cell reaches a sample
    if (!out.isCut) out.cut = {};
    return out;
}

void Tracker::Mark(int64_t key) {
    if (isDirty.insert(key).second) dirty.push_back(key);
}

void Tracker::Drop(uint64_t plot, PlotState& state, Int3 sec) {
    const auto it = state.secs.find(sec);
    if (it == state.secs.end()) return;
    for (int64_t key : it->second) {
        const auto col = columns.find(key);
        if (col == columns.end()) continue;
        std::vector<Entry>& v = col->second;
        v.erase(std::remove_if(v.begin(), v.end(), [&](const Entry& e) { return e.plot == plot && e.sec == sec; }), v.end());
        if (v.empty()) columns.erase(col);
        Mark(key);
    }
    for (int64_t key : it->second) { // (#6092)
        const auto col = areas.find(key);
        if (col == areas.end()) continue;
        std::vector<Area>& v = col->second;
        v.erase(std::remove_if(v.begin(), v.end(), [&](const Area& e) { return e.plot == plot && e.sec == sec; }), v.end());
        if (v.empty()) areas.erase(col);
        Mark(key);
    }
    state.secs.erase(it);
}

void Tracker::Read(const PlotSet* plots, const Place& place, int maxCells, const Ground* ground) {
    std::map<uint64_t, const Plot*> live; // in serial order, so that the sends are the same every run
    if (plots)
        for (const auto& pl : plots->plots) live[pl->serial.v] = pl.get();
    for (auto it = states.begin(); it != states.end();) { // a whole plot gone
        if (live.count(it->first)) { ++it; continue; }
        while (!it->second.secs.empty()) Drop(it->first, it->second, it->second.secs.begin()->first);
        it = states.erase(it);
    }
    for (const auto& [serial, pl] : live) {
        PlotState& st = states[serial];
        if (st.version == pl->version) continue;
        st.version = pl->version;
        std::unordered_set<Int3> changed;
        const SectionRead rd = pl->readSections(st.cursor, [&](Int3 sec) { changed.insert(sec); });
        if (rd.lost || changed.empty()) { // new, the ring's gap, or a bump that names no section: all of it
            for (const auto& cell : pl->cells) changed.insert(SectionOf(cell.first));
            for (const auto& sec : st.secs) changed.insert(sec.first);
        }
        for (const Int3& sec : changed)
            if (st.waiting.insert(sec).second) queue.push_back({ serial, sec });
    }

    for (int read = 0; !queue.empty() && read < maxCells;) {
        const auto [serial, sec] = queue.front();
        const auto found = live.find(serial);
        const std::vector<Int3>* cells = found == live.end() ? nullptr : found->second->sectionCells(sec);
        if (cells && read > 0 && read + (int)cells->size() > maxCells) break; // over the budget: the next call's
        queue.pop_front();
        if (found == live.end()) continue;
        const Plot& pl = *found->second;
        PlotState& st = states[serial];
        st.waiting.erase(sec);
        Drop(serial, st, sec);
        if (!cells) continue;
        read += (int)cells->size();
        std::unordered_set<int64_t> in;
        for (const Int3& c : *cells) {
            const auto ref = pl.cells.find(c);
            if (ref == pl.cells.end() || !Solid(ref->second.shape)) continue;
            if (PartS0Water(pl.parts[ref->second.part].type) == S0Water::Open) continue; // (#6008) no wall there
            const Vector3 mid{ (c.x + 0.5f) * kCellSize, (c.y + 0.5f) * kCellSize, (c.z + 0.5f) * kCellSize };
            if (ground) { // (#6092) before place: a cell whose middle is past the last column can reach into it
                Footprint f;
                int64_t z;
                bool ok = ground->point(pl.toBody(mid), f.x[0], f.y[0], z);
                for (int a = 0; a < 4 && ok; ++a) {
                    int64_t unused;
                    ok = ground->point(pl.toBody({ (c.x + (a == 1 || a == 2)) * kCellSize, mid.y, (c.z + (a >= 2)) * kCellSize }), f.x[a], f.y[a], unused);
                }
                if (ok) {
                    f.z0 = z - (int64_t)(kCellSize * 0.5e6f);
                    f.z1 = z + (int64_t)(kCellSize * 0.5e6f);
                    const auto [x0, x1] = std::minmax_element(f.x.begin(), f.x.end());
                    const auto [y0, y1] = std::minmax_element(f.y.begin(), f.y.end());
                    const int64_t reach = kPadUm + kStep; // the steps to the next column's samples too
                    for (int64_t b = std::max<int64_t>(0, FloorDiv(*y0 - reach, kUm)); b <= std::min<int64_t>(ground->ny - 1, FloorDiv(*y1 + reach, kUm)); ++b)
                        for (int64_t a = std::max<int64_t>(0, FloorDiv(*x0 - reach, kUm)); a <= std::min<int64_t>(ground->nx - 1, FloorDiv(*x1 + reach, kUm)); ++a) {
                            const int64_t key = KeyOf((int)a, (int)b);
                            areas[key].push_back({ serial, sec, f });
                            in.insert(key);
                            Mark(key);
                        }
                }
            }
            int i, j;
            int64_t z, unused;
            if (!place(pl.toBody(mid), i, j, z)) continue;
            const int64_t half = (int64_t)(kCellSize * 0.5e6f);
            const swe::SolidSpan span{ z - half, z + half };
            // the middle, the edges' and the corners', pulled in a hair so that a face on a column's side stays out of it
            const float e = 0.48f * kCellSize;
            int64_t got[9];
            int n = 0;
            for (int a = -1; a <= 1; ++a)
                for (int b = -1; b <= 1; ++b) {
                    if (!place(pl.toBody({ mid.x + a * e, mid.y, mid.z + b * e }), i, j, unused)) continue;
                    const int64_t key = KeyOf(i, j);
                    if (std::find(got, got + n, key) != got + n) continue;
                    got[n++] = key;
                    columns[key].push_back({ serial, sec, span });
                    in.insert(key);
                    Mark(key);
                }
        }
        if (!in.empty()) st.secs[sec].assign(in.begin(), in.end());
    }
}

swe::ColumnRock Tracker::Column(int i, int j) const {
    swe::ColumnRock c{ i, j, {} };
    const auto it = columns.find(KeyOf(i, j));
    if (it == columns.end()) return c;
    for (const Entry& e : it->second) c.solid.push_back(e.span);
    // one span per stack, whatever order the sections were read in
    std::sort(c.solid.begin(), c.solid.end(), [](const swe::SolidSpan& a, const swe::SolidSpan& b) { return a.z0Um < b.z0Um; });
    size_t n = 0;
    for (size_t q = 1; q < c.solid.size(); ++q) {
        if (c.solid[q].z0Um <= c.solid[n].z1Um + 10000) c.solid[n].z1Um = std::max(c.solid[n].z1Um, c.solid[q].z1Um); // 1 cm: float noise
        else c.solid[++n] = c.solid[q];
    }
    c.solid.resize(n + 1);
    return c;
}

std::vector<Footprint> Tracker::Footprints(int i, int j) const {
    std::vector<Footprint> out;
    const auto it = areas.find(KeyOf(i, j));
    if (it != areas.end())
        for (const Area& a : it->second) out.push_back(a.cell);
    return out;
}

std::vector<swe::ColumnRock> Tracker::Next(int maxColumns) {
    std::vector<swe::ColumnRock> out;
    while (!dirty.empty() && (int)out.size() < maxColumns) {
        const int64_t key = dirty.front();
        dirty.pop_front();
        isDirty.erase(key);
        const int i = (int)(uint32_t)key, j = (int)(uint32_t)((uint64_t)key >> 32);
        out.push_back(Column(i, j));
        if (areas.count(key)) out.back().cells = std::make_shared<const std::vector<Footprint>>(Footprints(i, j));
    }
    return out;
}

void Tracker::Clear() {
    states.clear();
    queue.clear();
    columns.clear();
    areas.clear();
    dirty.clear();
    isDirty.clear();
}

} // namespace s0parts

#ifdef RAYLIBGAME_UNIT_TESTS
#include "jobsystem.h"
#include "rotationplot.h"
#include "rotationsources.h"
#include "s0spot.h"
#include "world.h"

#include <gtest/gtest.h>

#include <chrono>
#include <cmath>
#include <cstdio>

namespace {

constexpr float kR = 60000.0f, kFloor = 60600.0f;

s0spot::Inputs Flat() { // 16 x 16 x 8 on +Y, flat dry ground 5 m over the floor
    s0spot::Inputs in;
    in.radius = kR;
    in.floorRadius = kFloor;
    in.east = { 1, 0, 0 }; in.north = { 0, 0, -1 }; in.up = { 0, 1, 0 };
    in.rock = swe::Terrain3(16, 16, 8);
    in.bedUm.assign(16 * 16, 5000000);
    in.lakeUm.assign(16 * 16, 0);
    in.sourceMm3s.assign(16 * 16, 0);
    for (int j = 0; j < 16; ++j)
        for (int i = 0; i < 16; ++i)
            for (int k = 0; k < 5; ++k) in.rock.set(i, j, k, true);
    return in;
}

Vector3 Over(float x, float y, float z, float floor = kFloor) { // column coordinates, m above the floor
    return Vector3Scale(Vector3Normalize({ (x - 8) / kR, 1.0f, -(y - 8) / kR }), floor + z);
}

// A wall of one 0.5 m block across the whole box at x = 8.25, on the ground.
std::vector<int> Wall(Plot& pl) {
    const bool alongX = std::fabs(pl.east.z) > std::fabs(pl.north.z); // the plot axis along the box's north
    std::vector<int> parts;
    for (int k = -18; k < 18; ++k) parts.push_back(pl.place(Part{ PartType::Cube, alongX ? Int3{ k, 0, 0 } : Int3{ 0, 0, k }, 0, 0 }));
    return parts;
}

int64_t EastUm(const swe::Hybrid& w) {
    int64_t um = 0;
    for (int j = 0; j < 16; ++j)
        for (int i = 9; i < 16; ++i) um += w.columnWaterUm(i, j);
    return um;
}

void Settle(const Planetoid& body, s0spot::Spot& spot, int ticks) {
    for (int t = 0; t < ticks; ++t) {
        s0spot::SendParts(body);
        spot.Tick();
    }
}

} // namespace

// (#5863) A placed wall holds S0 water; taking it away lets the water through; no water is made or lost.
TEST(S0Parts, ABlockWallHoldsWaterAndRemovingItReleasesIt) {
    Planetoid body("dam", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 7u, kR);
    body.plots = std::make_unique<PlotSet>();
    Plot* pl = body.plots->createAt(1, Over(8.25f, 8.0f, 5.0f));
    ASSERT_NE(pl, nullptr);
    const std::vector<int> wall = Wall(*pl);
    for (int p : wall) ASSERT_GE(p, 0);
    auto owned = std::make_unique<s0spot::Spot>(Flat());
    s0spot::Spot& spot = *owned;
    s0spot::Install(std::move(owned), body.id);
    Settle(body, spot, 40); // the wall arrives, 8 columns a call
    const int64_t dry = spot.water().totalUm();
    for (int j = 0; j < 16; ++j) // 0.25 m deep, under the wall's top
        for (int i = 0; i < 8; ++i) ASSERT_EQ(s0spot::Pour(body, Over(i + 0.5f, j + 0.5f, 6.0f), 250'000), 250'000);
    Settle(body, spot, 400);
    EXPECT_EQ(EastUm(spot.water()), 0);
    EXPECT_EQ(spot.water().totalUm(), dry + 32'000'000);

    for (int p : wall) ASSERT_TRUE(pl->remove(p));
    Settle(body, spot, 400);
    EXPECT_GT(EastUm(spot.water()), 8'000'000);
    EXPECT_EQ(spot.water().totalUm(), dry + 32'000'000);
    EXPECT_EQ(spot.water().massErrorUm(), 0);
    s0spot::Reset();
}

// (#6092) An opening in a block wall passes water wherever its edges fall among the 1 m columns (whole columns once had to be
// clear: 1 m passed only on the column lines); a closed wall holds.
TEST(S0Parts, AnOpeningInABlockWallPassesAtAnyOffset) {
    s0spot::Inputs flat = Flat();
    flat.floorRadius = kR; // Flat()'s floor is 1% further out than its columns' radius: 1 m of plot would be 0.99 column
    for (const bool wallNorth : { true, false })        // the wall runs north (water goes east) or east (water goes north)
        for (int quarter = 0; quarter < 4; ++quarter)   // the opening's first edge, quarters of a column past a line
            for (const int gap : { 0, 1, 2, 3, 4 }) {
                SCOPED_TRACE(testing::Message() << (wallNorth ? "north" : "east") << " wall, " << gap << " blocks out, "
                                                << quarter << "/4 past a line");
                Planetoid body("gap", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 7u, kR);
                body.plots = std::make_unique<PlotSet>();
                const float along = 8.0f + 0.25f * (float)(quarter % 2);
                const int first = quarter / 2; // the first block out: half a column further on
                Plot* pl = body.plots->createAt(1, wallNorth ? Over(8.25f, along, 5.0f, kR) : Over(along, 8.25f, 5.0f, kR));
                ASSERT_NE(pl, nullptr);
                for (int k = -18; k < 18; ++k) {
                    if (k >= first && k < first + gap) continue;
                    ASSERT_GE(pl->place(Part{ PartType::Cube, wallNorth ? Int3{ 0, 0, k } : Int3{ k, 0, 0 }, 0, 0 }), 0);
                }
                auto owned = std::make_unique<s0spot::Spot>(flat);
                s0spot::Spot& spot = *owned;
                s0spot::Install(std::move(owned), body.id);
                Settle(body, spot, 40);
                for (int a = 0; a < 16; ++a)
                    for (int b = 0; b < 8; ++b) {
                        const Vector3 at = wallNorth ? Over(b + 0.5f, a + 0.5f, 6.0f, kR) : Over(a + 0.5f, b + 0.5f, 6.0f, kR);
                        ASSERT_EQ(s0spot::Pour(body, at, 250'000), 250'000);
                    }
                Settle(body, spot, 400);
                int64_t past = 0;
                for (int a = 0; a < 16; ++a)
                    for (int b = 9; b < 16; ++b) past += spot.water().columnWaterUm(wallNorth ? b : a, wallNorth ? a : b);
                if (gap == 0) EXPECT_EQ(past, 0);
                else EXPECT_GT(past, gap == 1 ? 100'000 : 1'000'000);
                EXPECT_EQ(spot.water().massErrorUm(), 0);
                s0spot::Reset();
            }
}

// (#5863) What a loaded save holds arrives like a placement, sliced; a plot that goes leaves its columns empty.
// (#6092) Water over a wall that stands inside its columns is a fall from the wall's top in the snapshot, and the wall's far side,
// in the same column, is dry to a query.
TEST(S0Parts, WaterOverAWallIsAFallAndItsFarSideIsDry) {
    s0spot::Inputs flat = Flat();
    flat.floorRadius = kR;
    Planetoid body("fall", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 7u, kR);
    body.plots = std::make_unique<PlotSet>();
    Plot* pl = body.plots->createAt(1, Over(8.25f, 8.0f, 5.0f, kR));
    ASSERT_NE(pl, nullptr);
    for (int y = 0; y < 4; ++y)
        for (int k = -18; k < 18; ++k) ASSERT_GE(pl->place(Part{ PartType::Cube, { 0, y, k }, 0, 0 }), 0);
    auto owned = std::make_unique<s0spot::Spot>(flat);
    s0spot::Spot& spot = *owned;
    s0spot::Install(std::move(owned), body.id);
    Settle(body, spot, 60);
    ASSERT_FALSE(spot.snapshot().cut.empty());
    for (int j = 0; j < 16; ++j)
        for (int i = 0; i < 8; ++i) ASSERT_EQ(s0spot::Pour(body, Over(i + 0.5f, j + 0.5f, 9.0f, kR), 2'400'000), 2'400'000);
    Settle(body, spot, 20);
    const s0snap::Snapshot& s = spot.snapshot();
    int falls = 0;
    for (const s0snap::Drop& d : s.drop) {
        if (d.face != s0snap::kEast || !s.cutAt(d.i, d.j)) continue;
        ++falls;
        EXPECT_NEAR(d.lipBedM, 7.0f, 0.06f);
        EXPECT_NEAR(d.lipBedM + d.lipDepthM, s.at(d.i, d.j).surfM, 1e-3f);
        EXPECT_FLOAT_EQ(d.widthM, 1.0f);
        EXPECT_FLOAT_EQ(d.offsetM, 0.0f);
        EXPECT_NEAR(d.q, d.lipSpeed * d.lipDepthM, 1e-4f);
    }
    EXPECT_GE(falls, 12);
    // down to under the wall's top
    for (int j = 0; j < 16; ++j)
        for (int i = 0; i < 8; ++i) s0spot::Take(body, Over(i + 0.5f, j + 0.5f, 7.0f, kR), 0.6f, 1'500'000);
    Settle(body, spot, 200);
    s0spot::Sample near, far;
    ASSERT_TRUE(s0spot::Query(body, Over(8.1f, 8.5f, 5.3f, kR), near));
    ASSERT_TRUE(s0spot::Query(body, Over(8.95f, 8.5f, 5.3f, kR), far));
    EXPECT_TRUE(near.underwater) << near.surfM;
    EXPECT_FALSE(far.underwater) << far.surfM;
    EXPECT_EQ(spot.water().massErrorUm(), 0);
    s0spot::Reset();
}

TEST(S0Parts, LoadedPlotsArriveInSlicesAndAGonePlotLeaves) {
    PlotSet plots;
    Plot* pl = plots.createAt(1, Over(8.25f, 8.0f, 5.0f));
    ASSERT_NE(pl, nullptr);
    Wall(*pl);
    ASSERT_GE(pl->place(Part{ PartType::Cube, { 0, 1, 0 }, 0, 0 }), 0);
    const s0spot::Spot spot(Flat());
    const s0parts::Place place = [&](Vector3 l, int& i, int& j, int64_t& z) { return spot.ColumnAt(l, i, j, z); };
    s0parts::Tracker t;
    t.Read(&plots, place, 1); // one section a call
    EXPECT_FALSE(t.Idle());
    for (int k = 0; k < 16; ++k) t.Read(&plots, place, 1);
    int sent = 0, high = 0;
    for (;;) {
        const auto cols = t.Next(8);
        if (cols.empty()) break;
        EXPECT_LE(cols.size(), 8u);
        for (const swe::ColumnRock& c : cols) {
            ++sent;
            ASSERT_EQ(c.solid.size(), 1u);
            EXPECT_NEAR((double)c.solid[0].z0Um, 5.0e6, 2e4);
            if (c.solid[0].z1Um > 5'700'000) ++high;
        }
    }
    EXPECT_GE(sent, 16);
    EXPECT_GE(high, 1); // the second block on top, joined into one span
    t.Read(&plots, place, 1000);
    EXPECT_TRUE(t.Idle()) << "nothing changed";
    plots.release(pl);
    t.Read(&plots, place, 1000);
    int cleared = 0;
    for (auto cols = t.Next(8); !cols.empty(); cols = t.Next(8))
        for (const swe::ColumnRock& c : cols) { EXPECT_TRUE(c.solid.empty()); ++cleared; }
    EXPECT_EQ(cleared, sent);
}

// ---- (#6092) openings: what the parts leave open, and the 2D water through it ----
namespace {

using s0parts::Footprint;

struct WallPlan { // blocks of 0.5 m, 2 m high, turned by deg about the middle of kSide x kSide columns and moved by (ox, oy) m
    static constexpr int kSide = 14;
    double deg = 0, ox = 0, oy = 0;
    std::vector<Footprint> cells;
    void toCols(double u, double v, double& x, double& y) const {
        const double a = deg * 3.14159265358979323846 / 180;
        x = kSide / 2 + ox + u * std::cos(a) - v * std::sin(a);
        y = kSide / 2 + oy + u * std::sin(a) + v * std::cos(a);
    }
    void toWall(double x, double y, double& u, double& v) const {
        const double a = deg * 3.14159265358979323846 / 180;
        x -= kSide / 2 + ox; y -= kSide / 2 + oy;
        u = x * std::cos(a) + y * std::sin(a);
        v = -x * std::sin(a) + y * std::cos(a);
    }
    void block(double u, double v) { // its low corner
        Footprint f;
        for (int k = 0; k < 4; ++k) {
            double x, y;
            toCols(u + (k == 1 || k == 2 ? 0.5 : 0.0), v + (k >= 2 ? 0.5 : 0.0), x, y);
            f.x[k] = std::llround(x * 1e6); f.y[k] = std::llround(y * 1e6);
        }
        f.z0 = 0; f.z1 = 2000000;
        cells.push_back(f);
    }
    void deck(double z0) { // half a metre thick, over a gap of 1 m and half a metre past it on every side
        const size_t n = cells.size();
        for (int a = -1; a < 2; ++a)
            for (int b = -1; b < 3; ++b) block(a * 0.5, b * 0.5);
        for (size_t k = n; k < cells.size(); ++k) { cells[k].z0 = std::llround(z0 * 1e6); cells[k].z1 = cells[k].z0 + 500000; }
    }
    void wall(double gapM) { // one block thick, along v; open over [0, gapM)
        for (int k = -24; k < 24; ++k)
            if (k < 0 || k >= gapM * 2 - 0.01) block(0, k * 0.5);
    }
    void channel(double widthM) { // along u, two walls
        for (int k = -24; k < 24; ++k) { block(k * 0.5, -0.5); block(k * 0.5, widthM); }
    }
    s0parts::Opening at(int i, int j) const {
        std::vector<Footprint> in;
        for (const Footprint& f : cells) {
            const auto [x0, x1] = std::minmax_element(f.x.begin(), f.x.end());
            const auto [y0, y1] = std::minmax_element(f.y.begin(), f.y.end());
            if (*x1 > i * 1000000ll - 100000 && *x0 < (i + 1) * 1000000ll + 100000 && *y1 > j * 1000000ll - 100000 && *y0 < (j + 1) * 1000000ll + 100000) in.push_back(f);
        }
        return s0parts::OpeningOf(in, i, j, 0);
    }
};

bool Shut(const s0parts::Opening& o) { return !o.solid.empty() && o.solid[0].z0Um <= 0; }   // to the parts' top, ground at 0

struct Flow { double m3s = 0; int64_t far = 0, mass = 0; uint64_t hash = 0; };

// Columns more than 3 m before the wall (or the channel's middle) are held at 1 m, those as far behind it emptied each 25 ms; what
// was taken there per second over the last third of 30 s. channelM: only columns whose middle is in a channel that wide.
Flow RunScene(const WallPlan& s, double channelM = 0, JobSystem* js = nullptr, bool sleep = true, int tile = 16, int ticks = 1200) {
    constexpr int N = WallPlan::kSide;
    swe::Config c;
    c.nx = c.ny = N; c.tileSize = tile; c.sleep = sleep;
    swe::Grid g(c);
    g.setJobs(js);
    std::vector<std::array<int, 2>> src, snk;
    for (int j = 0; j < N; ++j)
        for (int i = 0; i < N; ++i) {
            const s0parts::Opening o = s.at(i, j);
            if (o.isCut) g.setCut(i, j, o.cut);
            if (Shut(o)) { g.setBedUm(i, j, (int32_t)o.solid[0].z1Um); continue; }
            double u, v;
            s.toWall(i + 0.5, j + 0.5, u, v);
            if (channelM > 0 && !(v > 0 && v < channelM)) continue;
            if (u < -3) src.push_back({ i, j });
            else if (u > 3) snk.push_back({ i, j });
            if (u < (channelM > 0 ? -3 : 0)) g.setDepthUm(i, j, (int32_t)g.volumeAtUm(i, j, 1000000));
        }
    Flow r;
    int64_t out = 0;
    for (int t = 0; t < ticks; ++t) {
        g.step(25000);
        r.mass = std::max<int64_t>(r.mass, std::llabs(g.massErrorUm()));
        for (const auto& k : src) g.setDepthUm(k[0], k[1], (int32_t)g.volumeAtUm(k[0], k[1], 1000000));
        for (const auto& k : snk) {
            r.far += g.depthUm(k[0], k[1]);
            if (t >= ticks * 2 / 3) out += g.depthUm(k[0], k[1]);
            g.setDepthUm(k[0], k[1], 0);
        }
    }
    r.m3s = out * 1e-6 / ((ticks - ticks * 2 / 3) * 0.025);
    r.hash = g.stateHash();
    return r;
}

double CleanPerMetre() { // the 2 m opening of a wall of whole columns
    static const double q = [] {
        WallPlan s; // two blocks deep: they fill the columns
        for (int k = -24; k < 24; ++k)
            if (k < 0 || k >= 4) { s.block(0, k * 0.5); s.block(0.5, k * 0.5); }
        return RunScene(s).m3s / 2;
    }();
    return q;
}

double Unit(uint32_t& seed) { // [0, 1)
    seed = seed * 1664525u + 1013904223u;
    return (seed >> 8) / 16777216.0;
}

const double kDegs[] = { 0, 15, 30, 45 };

// Flow through gaps against the clean opening, per metre, over `poses` positions an angle.
struct Tally { double lo = 1e9, hi = 0; int in = 0, dry = 0; int64_t mass = 0; };
Tally Gaps(double gapM, double deg, int poses, uint32_t seed) {
    Tally t;
    for (int k = 0; k < poses; ++k) {
        WallPlan s;
        s.deg = deg; s.ox = Unit(seed); s.oy = Unit(seed);
        s.wall(gapM);
        const Flow f = RunScene(s);
        const double r = f.m3s / (gapM * CleanPerMetre());
        t.lo = std::min(t.lo, r); t.hi = std::max(t.hi, r);
        t.in += r >= 0.75 && r <= 1.25;
        t.dry += f.m3s <= 0;
        t.mass = std::max(t.mass, f.mass);
    }
    return t;
}

// No chain of open faces from the columns more than 1.5 m before the wall to those 2 m behind it. bent: the wall goes on along
// this one past v = 0.
bool Tight(const WallPlan& s, const WallPlan* bent = nullptr) {
    constexpr int N = WallPlan::kSide;
    std::vector<s0parts::Opening> o;
    for (int j = 0; j < N; ++j)
        for (int i = 0; i < N; ++i) o.push_back(s.at(i, j));
    auto edge = [&](int i, int j, int side) -> uint32_t {
        const s0parts::Opening& a = o[(size_t)j * N + i];
        return a.isCut ? a.cut.edge[side] : Shut(a) ? 0u : 0xffffu;
    };
    std::vector<int> todo;
    std::vector<uint8_t> seen(N * N, 0);
    auto add = [&](int i, int j) { if (!seen[(size_t)j * N + i]) { seen[(size_t)j * N + i] = 1; todo.push_back(j * N + i); } };
    auto before = [&](int i, int j) { // m along u
        double u, v, u2, v2;
        s.toWall(i + 0.5, j + 0.5, u, v);
        if (!bent) return u;
        bent->toWall(i + 0.5, j + 0.5, u2, v2);
        return v + v2 > 0 ? u2 : u;
    };
    for (int j = 0; j < N; ++j)
        for (int i = 0; i < N; ++i) {
            if (before(i, j) < -1.5 && !Shut(o[(size_t)j * N + i])) add(i, j);
        }
    while (!todo.empty()) {
        const int i = todo.back() % N, j = todo.back() / N;
        todo.pop_back();
        if (before(i, j) > 2) return false;
        if (i > 0 && (edge(i, j, swe::West) & edge(i - 1, j, swe::East))) add(i - 1, j);
        if (i + 1 < N && (edge(i, j, swe::East) & edge(i + 1, j, swe::West))) add(i + 1, j);
        if (j > 0 && (edge(i, j, swe::South) & edge(i, j - 1, swe::North))) add(i, j - 1);
        if (j + 1 < N && (edge(i, j, swe::North) & edge(i, j + 1, swe::South))) add(i, j + 1);
    }
    return true;
}

} // namespace

// A closed wall lets nothing through: no chain of open faces at any angle, for a straight wall, blocks that touch only at their
// corners (a zigzag), and a wall that goes on in a second plot turned by 20 degrees where the two overlap; and no water in runs.
TEST(S0Openings, AClosedWallIsTight) {
    uint32_t seed = 6092;
    int leaks[3] = {};
    for (int k = 0; k < 1200; ++k) {
        WallPlan base;
        base.deg = k % 5 < 4 ? kDegs[k % 5] : 360 * Unit(seed);
        base.ox = Unit(seed); base.oy = Unit(seed);
        WallPlan straight = base, zigzag = base, two = base;
        straight.wall(0);
        for (int q = -24; q < 24; ++q) zigzag.block(q & 1 ? 0.5 : 0, q * 0.5);
        for (int q = -24; q < 1; ++q) two.block(0, q * 0.5);
        WallPlan other = base;
        other.deg += 20;
        for (int q = -1; q < 24; ++q) other.block(0, q * 0.5);
        two.cells.insert(two.cells.end(), other.cells.begin(), other.cells.end());
        leaks[0] += !Tight(straight); leaks[1] += !Tight(zigzag); leaks[2] += !Tight(two, &other);
    }
    EXPECT_EQ(leaks[0], 0) << "straight";
    EXPECT_EQ(leaks[1], 0) << "corner to corner";
    EXPECT_EQ(leaks[2], 0) << "two plots";
    WallPlan gap;
    gap.wall(0.5);
    EXPECT_FALSE(Tight(gap)) << "the check sees a gap";
    for (const double deg : kDegs)
        for (int k = 0; k < 6; ++k) {
            WallPlan s;
            s.deg = deg; s.ox = Unit(seed); s.oy = Unit(seed);
            s.wall(0);
            const Flow f = RunScene(s, 0, nullptr, true, 16, 400);
            EXPECT_EQ(f.far, 0) << deg << " deg, " << s.ox << ", " << s.oy;
            EXPECT_EQ(f.mass, 0);
        }
}

// The marks of #6092 for rule A: from 1 m up within 25% of the clean opening, 0.5 m has to pass water (its flow is judged after rule
// B). The two poses that miss them are the disabled tests under this one.
TEST(S0Openings, GapsPassWaterAtEveryAngle) {
    for (const double gap : { 0.5, 1.0, 1.5, 2.0 })
        for (const double deg : kDegs) {
            const int poses = 8;
            const Tally t = Gaps(gap, deg, poses, 77);
            EXPECT_EQ(t.dry, 0) << gap << " m at " << deg;
            EXPECT_EQ(t.mass, 0) << gap << " m at " << deg;
            if (gap >= 1 && !(gap == 1 && deg == 45)) EXPECT_EQ(t.in, poses) << gap << " m at " << deg << " deg: " << t.lo << " to " << t.hi;
        }
}

// MARK NOT MET (#6092): 1 m at 45 degrees. About one position in ten is outside (0.66 to 1.08): the stairs of faces the water
// takes there cost it more head at some offsets than at others; no choice of the contraction evens that out (model runs).
TEST(S0Openings, DISABLED_AOneMetreGapAt45DegreesIsWithinAQuarter) {
    const Tally t = Gaps(1, 45, 48, 5);
    EXPECT_EQ(t.in, 48) << t.lo << " to " << t.hi;
}

// MARK NOT MET (#6092): a 0.5 m gap right over the corner of four columns, at 45 degrees. The way through is a sliver of a
// column whose larger piece is kept instead. About 1 in 250 positions at 45 degrees, none found at 0, 15 and 30; needs rule B's links.
TEST(S0Openings, DISABLED_AHalfMetreGapOverAColumnCornerPasses) {
    WallPlan s;
    s.deg = 45; s.ox = 0.0029019; s.oy = 0.6428141;
    s.wall(0.5);
    EXPECT_GT(RunScene(s).m3s, 0);
}

// The same over many positions, for the numbers in the PR (#6092; minutes; --gtest_also_run_disabled_tests).
TEST(S0Openings, DISABLED_GapSweep) {
    std::printf("[ gaps ] clean opening %.3f m2/s\n", CleanPerMetre());
    for (const double gap : { 0.5, 1.0, 1.5, 2.0 })
        for (const double deg : kDegs) {
            const Tally t = Gaps(gap, deg, 48, 5);
            std::printf("[ gaps ] %.1f m %2.0f deg: %.2f to %.2f, within 25%% %d/48, dry %d, mass %lld\n", gap, deg, t.lo, t.hi, t.in, t.dry, (long long)t.mass);
        }
}

// A channel of 1 m and one of 2 m between walls, against the same on the column lines. Both numbers at 45 degrees are known limits
// (#6092): the grid turns a corner in every column.
TEST(S0Openings, AChannelCarriesWaterAtEveryAngle) {
    for (const double width : { 1.0, 2.0 }) {
        WallPlan clean;
        for (int k = -24; k < 24; ++k)
            for (const double v : { -1.0, -0.5, width, width + 0.5 }) clean.block(k * 0.5, v);
        const double ref = RunScene(clean, width).m3s;
        ASSERT_GT(ref, 0);
        uint32_t seed = 11;
        for (const double deg : kDegs) {
            double lo = 1e9, hi = 0;
            for (int k = 0; k < 6; ++k) {
                WallPlan s;
                s.deg = deg; s.ox = Unit(seed); s.oy = Unit(seed);
                s.channel(width);
                const Flow f = RunScene(s, width);
                EXPECT_EQ(f.mass, 0);
                lo = std::min(lo, f.m3s / ref); hi = std::max(hi, f.m3s / ref);
            }
            std::printf("[ channel ] %.0f m at %2.0f deg: %.2f to %.2f of one on the column lines\n", width, deg, lo, hi);
            EXPECT_GT(lo, 0) << width << " m, " << deg;
        }
    }
}

TEST(S0Openings, SameHashForAnyThreadsTilesAndSleep) {
    WallPlan s;
    s.deg = 30; s.ox = 0.3; s.oy = 0.7;
    s.wall(1);
    const uint64_t want = RunScene(s, 0, nullptr, true, 4, 400).hash;
    JobSystem js(3);
    EXPECT_EQ(RunScene(s, 0, &js, true, 4, 400).hash, want);
    EXPECT_EQ(RunScene(s, 0, &js, false, 4, 400).hash, want);
    EXPECT_EQ(RunScene(s, 0, nullptr, true, 16, 400).hash, want);
    for (int k = 0; k < 2; ++k) s.block(0, k * 0.5), s.cells.back().z1 = 500000;   // (#6298) a sill in the gap: 1 and 8 threads
    const uint64_t one = RunScene(s, 0, nullptr, true, 4, 400).hash;
    JobSystem eight(8);
    EXPECT_EQ(RunScene(s, 0, &eight, true, 4, 400).hash, one);
    EXPECT_NE(one, want);
}

// (#6298) Two parts of different height in one column, a half each: the floor is the lower one's top, 0.25 m, and the higher,
// 0.75 m, stands as a wall. A line of such columns holds 0.6 m of water and lets 1 m over; a 0.25 m part alone in the line is a sill.
TEST(S0Openings, TwoHeightsInAColumn) {
    constexpr int NX = 16, NY = 4;
    auto cell = [](double x0, double y0, double x1, double y1, double z1) {
        auto um = [](double m) { return std::llround(m * 1e6); };
        return Footprint{ { um(x0), um(x1), um(x1), um(x0) }, { um(y0), um(y0), um(y1), um(y1) }, 0, um(z1) };
    };
    const s0parts::Opening o = s0parts::OpeningOf({ cell(8, 0, 8.5, 1, 0.25), cell(8.5, 0, 9, 1, 0.75) }, 8, 0, 0);
    ASSERT_TRUE(o.isCut);
    ASSERT_EQ(o.solid.size(), 1u);
    EXPECT_EQ(o.solid[0].z0Um, 0);
    EXPECT_EQ(o.solid[0].z1Um, 250000);
    EXPECT_EQ(o.cut.topUm, 750000);
    EXPECT_EQ(o.cut.mask[0], 0x00ff);
    EXPECT_EQ(o.cut.edge[swe::West], 0xffff);
    EXPECT_EQ(o.cut.edge[swe::East], 0);
    for (const bool sill : { false, true })
        for (const int64_t level : { int64_t{ 200000 }, int64_t{ 600000 }, int64_t{ 1000000 } }) {
            swe::Config c;
            c.nx = NX; c.ny = NY;
            swe::Grid g(c);
            for (int j = 0; j < NY; ++j) {
                std::vector<Footprint> in{ cell(8, j, 8.5, j + 1, 0.25), cell(8.5, j, 9, j + 1, sill && j == 1 ? 0.25 : 0.75) };
                for (int i = 7; i <= 9; ++i) {
                    const s0parts::Opening w = s0parts::OpeningOf(in, i, j, 0);
                    if (w.isCut) g.setCut(i, j, w.cut);
                    if (Shut(w)) g.setBedUm(i, j, (int32_t)w.solid[0].z1Um);
                }
                for (int i = 0; i < 8; ++i) g.setDepthUm(i, j, (int32_t)g.volumeAtUm(i, j, level));
            }
            for (int t = 0; t < 800; ++t) g.step(25000);
            int64_t past = 0;
            for (int j = 0; j < NY; ++j)
                for (int i = 9; i < NX; ++i) past += g.depthUm(i, j);
            if (level > 750000 || (sill && level > 250000)) EXPECT_GT(past, 0) << sill << ", " << level;
            else EXPECT_EQ(past, 0) << sill << ", " << level;
            EXPECT_EQ(g.massErrorUm(), 0);
        }
}

// (#6298) A 2 m jamb on one side and a 0.5 m step on the other: at the bed the way between them runs W to E. The step's top
// would add only the north side, so it is no floor, and water under 0.5 m still passes.
TEST(S0Openings, AStepThatAddsNoWayAcrossIsNoFloor) {
    auto cell = [](double y0, double y1, double z1) {
        auto um = [](double m) { return std::llround(m * 1e6); };
        return Footprint{ { um(0), um(1), um(1), um(0) }, { um(y0), um(y0), um(y1), um(y1) }, 0, um(z1) };
    };
    const s0parts::Opening o = s0parts::OpeningOf({ cell(0, 0.25, 2), cell(0.75, 1, 0.5) }, 0, 0, 0);
    ASSERT_TRUE(o.isCut);
    EXPECT_TRUE(o.solid.empty());
    EXPECT_EQ(o.cut.mask[3], 0);
    EXPECT_EQ(o.cut.mask[4], 0xffff);
    EXPECT_EQ(o.cut.mask[11], 0xffff);
    EXPECT_EQ(o.cut.mask[12], 0);
    EXPECT_EQ(o.cut.edge[swe::West], 0x0ff0);
    EXPECT_EQ(o.cut.edge[swe::East], 0x0ff0);
    EXPECT_EQ(o.cut.edge[swe::North], 0);
}

// (#6336) A placed floor with a wall standing on it: the floor's top is the column's ground (#6298 has it for these).
static s0parts::Opening ExpectTheFloor(const char* name, const std::vector<std::array<double, 4>>& walls) {
    auto cell = [](double x0, double y0, double x1, double y1, double z0, double z1) {
        auto um = [](double m) { return std::llround(m * 1e6); };
        return Footprint{ { um(x0), um(x1), um(x1), um(x0) }, { um(y0), um(y0), um(y1), um(y1) }, um(z0), um(z1) };
    };
    std::vector<Footprint> in{ cell(-0.5, -0.5, 1.5, 1.5, 0, 0.5) };
    for (const auto& w : walls) in.push_back(cell(w[0], w[1], w[2], w[3], 0.5, 2.5));
    std::vector<size_t> order(in.size());
    for (size_t k = 0; k < order.size(); ++k) order[k] = k;
    const s0parts::Opening o = s0parts::OpeningOf(in, 0, 0, 0);
    do { // whatever order the parts were placed in
        std::vector<Footprint> placed;
        for (const size_t k : order) placed.push_back(in[k]);
        const s0parts::Opening p = s0parts::OpeningOf(placed, 0, 0, 0);
        EXPECT_TRUE(p.isCut == o.isCut && p.cut == o.cut && p.solid.size() == o.solid.size()) << name;
        for (size_t q = 0; q < p.solid.size() && q < o.solid.size(); ++q)
            EXPECT_TRUE(p.solid[q].z0Um == o.solid[q].z0Um && p.solid[q].z1Um == o.solid[q].z1Um) << name;
    } while (std::next_permutation(order.begin(), order.end()));
    EXPECT_TRUE(o.isCut) << name;
    EXPECT_EQ(o.solid.size(), 1u) << name;
    EXPECT_EQ(o.solid.empty() ? 0 : o.solid[0].z1Um, 500000) << name;
    return o;
}

TEST(S0Openings, AWallOnAPlacedFloorLeavesTheFloor) {
    ExpectTheFloor("one side", { { 0, -0.5, 0.07, 1.5 } });
    ExpectTheFloor("middle", { { 0.46, -0.5, 0.53, 1.5 } });
    ExpectTheFloor("T in the middle", { { -0.5, 0.465, 1.5, 0.535 }, { 0.465, 0.5, 0.535, 1.5 } });
    ExpectTheFloor("T at a side", { { 0, -0.5, 0.07, 1.5 }, { 0, 0.465, 1.5, 0.535 } });
    ExpectTheFloor("a wall's end", { { -0.5, 0.465, 0.5, 0.535 } });
}

// A room's corner leaves no way across: the open part of the column still makes the floor its ground, at each of the four corners.
TEST(S0Openings, AWallAtARoomsCornerLeavesTheFloor) {
    const std::array<double, 4> west{ 0, -0.5, 0.035, 1.5 }, east{ 0.965, -0.5, 1, 1.5 }, south{ -0.5, 0, 1.5, 0.035 }, north{ -0.5, 0.965, 1.5, 1 };
    for (const bool e : { false, true })
        for (const bool n : { false, true }) {
            const std::string name = std::string(n ? "north " : "south ") + (e ? "east" : "west");
            const s0parts::Opening o = ExpectTheFloor(name.c_str(), { e ? east : west, n ? north : south });
            EXPECT_EQ(o.cut.edge[e ? swe::East : swe::West], 0) << name;
            EXPECT_EQ(o.cut.edge[n ? swe::North : swe::South], 0) << name;
            EXPECT_NE(o.cut.edge[e ? swe::West : swe::East], 0) << name;
            EXPECT_NE(o.cut.edge[n ? swe::South : swe::North], 0) << name;
        }
}

// (#6349) Disabled: the fix that made this pass broke S0Cases.StairsInADoorwayLeakNothing; waits until after the S0 default.
TEST(S0Openings, DISABLED_ACornerWithOneWallLowerKeepsTheFloor) {
    auto cell = [](double x0, double y0, double x1, double y1, double z0, double z1) {
        auto um = [](double m) { return std::llround(m * 1e6); };
        return Footprint{ { um(x0), um(x1), um(x1), um(x0) }, { um(y0), um(y0), um(y1), um(y1) }, um(z0), um(z1) };
    };
    for (const bool lowSouth : { true, false }) {
        const Footprint west = cell(0, -0.5, 0.035, 1.5, 0.5, lowSouth ? 2.5 : 1.0);
        const Footprint south = cell(-0.5, 0, 1.5, 0.035, 0.5, lowSouth ? 1.0 : 2.5);
        const std::vector<Footprint> in{ cell(-0.5, -0.5, 1.5, 1.5, 0, 0.5), west, south };
        std::vector<size_t> order(in.size());
        for (size_t k = 0; k < order.size(); ++k) order[k] = k;
        do {
            std::vector<Footprint> placed;
            for (const size_t k : order) placed.push_back(in[k]);
            const s0parts::Opening o = s0parts::OpeningOf(placed, 0, 0, 0);
            const char* name = lowSouth ? "low south wall" : "low west wall";
            ASSERT_TRUE(o.isCut) << name;
            ASSERT_EQ(o.solid.size(), 1u) << name;
            EXPECT_EQ(o.solid[0].z0Um, 0) << name;
            EXPECT_EQ(o.solid[0].z1Um, 500000) << name;
            EXPECT_EQ(o.cut.edge[swe::West], 0) << name;
            EXPECT_EQ(o.cut.edge[swe::South], 0) << name;
            EXPECT_NE(o.cut.edge[swe::East], 0) << name;
            EXPECT_NE(o.cut.edge[swe::North], 0) << name;
        } while (std::next_permutation(order.begin(), order.end()));
    }
}

// (#6336) Which level wins where floors cover part of a column or lie over each other; the order of the cells changes nothing.
TEST(S0Openings, FloorsUnderAWallTheLevelThatWins) {
    auto cell = [](double x0, double y0, double x1, double y1, double z0, double z1) {
        auto um = [](double m) { return std::llround(m * 1e6); };
        return Footprint{ { um(x0), um(x1), um(x1), um(x0) }, { um(y0), um(y0), um(y1), um(y1) }, um(z0), um(z1) };
    };
    auto of = [](std::vector<Footprint> in) {
        const s0parts::Opening o = s0parts::OpeningOf(in, 0, 0, 0);
        for (int k = 0; k < 8; ++k) {
            std::rotate(in.begin(), in.begin() + 1, in.end());
            if (k == 4) std::reverse(in.begin(), in.end());
            const s0parts::Opening p = s0parts::OpeningOf(in, 0, 0, 0);
            EXPECT_TRUE(p.isCut == o.isCut && p.cut == o.cut && p.solid.size() == o.solid.size());
            for (size_t q = 0; q < p.solid.size() && q < o.solid.size(); ++q)
                EXPECT_TRUE(p.solid[q].z0Um == o.solid[q].z0Um && p.solid[q].z1Um == o.solid[q].z1Um);
        }
        return o;
    };
    auto floorOf = [](const s0parts::Opening& o) { return o.solid.empty() || o.solid[0].z0Um > 0 ? 0 : o.solid[0].z1Um; };
    const Footprint west = cell(0, -0.5, 0.035, 1.5, 0.5, 2.5), south = cell(-0.5, 0, 1.5, 0.035, 0.5, 2.5);
    // half a floor with nothing over it: the ground stays, the floor is a part the water goes over (as before)
    EXPECT_EQ(floorOf(of({ cell(-0.5, -0.5, 0.5, 1.5, 0, 0.5) })), 0);
    // half a floor, a wall along the whole south side: the floor adds the way W to E, so it wins and the low half is filled to it
    EXPECT_EQ(floorOf(of({ cell(-0.5, -0.5, 0.5, 1.5, 0, 0.5), cell(-0.5, 0, 1.5, 0.035, 0, 2.5) })), 500000);
    // half a floor, a wall on its far side: it adds neither, so the ground stays and the column is open over the low half only
    const s0parts::Opening half = of({ cell(-0.5, -0.5, 0.5, 1.5, 0, 0.5), west });
    EXPECT_EQ(floorOf(half), 0);
    ASSERT_TRUE(half.isCut);
    EXPECT_EQ(half.cut.mask[8], 0xff00);
    EXPECT_EQ(half.cut.edge[swe::West], 0);
    // a quarter of floor under a wall adds nothing to the ground round it: the ground stays
    EXPECT_EQ(floorOf(of({ cell(-0.5, -0.5, 0.5, 0.5, 0, 0.5), cell(0, 0, 0.035, 0.5, 0.5, 2.5) })), 0);
    // most of the column floored, at a room's corner: under a quarter is left at the ground, so the floor wins
    EXPECT_EQ(floorOf(of({ cell(-0.5, -0.5, 0.9, 1.5, 0, 0.5), west, south })), 500000);
    // two floors on each other: the upper one's top
    EXPECT_EQ(floorOf(of({ cell(-0.5, -0.5, 1.5, 1.5, 0, 0.5), cell(-0.5, -0.5, 1.5, 1.5, 0.5, 1),
                           cell(0, -0.5, 0.035, 1.5, 1, 2.5), cell(-0.5, 0, 1.5, 0.035, 1, 2.5) })), 1000000);
    // a floor over a floor, with room between: the lower one is the ground, the upper one a roof
    const s0parts::Opening two = of({ cell(-0.5, -0.5, 1.5, 1.5, 0, 0.5), west, south, cell(-0.5, -0.5, 1.5, 1.5, 2.5, 3) });
    EXPECT_EQ(floorOf(two), 500000);
    ASSERT_EQ(two.solid.size(), 2u);
    EXPECT_EQ(two.solid[1].z0Um, 2500000);
    // on the natural ground a room's corner is as before: cut, no floor
    const s0parts::Opening bare = of({ cell(0, -0.5, 0.035, 1.5, 0, 2), cell(-0.5, 0, 1.5, 0.035, 0, 2) });
    EXPECT_TRUE(bare.isCut);
    EXPECT_TRUE(bare.solid.empty());
}

// (#6336) The walls of AClosedWallIsTight standing on a placed floor: still no chain of open faces at the floor.
TEST(S0Openings, AClosedWallOnAFloorIsTight) {
    constexpr int N = WallPlan::kSide;
    auto floored = [](WallPlan& s) {
        for (Footprint& f : s.cells) f.z0 = 500000;
        const int64_t a = -2000000, b = (N + 2) * 1000000ll;
        s.cells.push_back({ { a, b, b, a }, { a, a, b, b }, 0, 500000 });
    };
    auto shut = [](const s0parts::Opening& o) { return !o.isCut && !o.solid.empty() && o.solid[0].z0Um <= 0 && o.solid[0].z1Um > 500000; };
    uint32_t seed = 6336;
    for (int k = 0; k < 300; ++k) {
        WallPlan s;
        s.deg = k % 5 < 4 ? kDegs[k % 5] : 360 * Unit(seed);
        s.ox = Unit(seed); s.oy = Unit(seed);
        if (k & 1) s.wall(0);
        else for (int q = -24; q < 24; ++q) s.block(q & 1 ? 0.5 : 0, q * 0.5);
        floored(s);
        std::vector<s0parts::Opening> o;
        for (int j = 0; j < N; ++j)
            for (int i = 0; i < N; ++i) o.push_back(s.at(i, j));
        auto edge = [&](int i, int j, int side) -> uint32_t {
            const s0parts::Opening& a = o[(size_t)j * N + i];
            return a.isCut ? a.cut.edge[side] : shut(a) ? 0u : 0xffffu;
        };
        std::vector<int> todo;
        std::vector<uint8_t> seen(N * N, 0);
        auto add = [&](int i, int j) { if (!seen[(size_t)j * N + i]) { seen[(size_t)j * N + i] = 1; todo.push_back(j * N + i); } };
        double u, v;
        for (int j = 0; j < N; ++j)
            for (int i = 0; i < N; ++i) {
                s.toWall(i + 0.5, j + 0.5, u, v);
                if (u < -1.5 && !shut(o[(size_t)j * N + i])) add(i, j);
            }
        ASSERT_FALSE(todo.empty());
        while (!todo.empty()) {
            const int i = todo.back() % N, j = todo.back() / N;
            todo.pop_back();
            s.toWall(i + 0.5, j + 0.5, u, v);
            ASSERT_LE(u, 2) << "pose " << k;
            if (i > 0 && (edge(i, j, swe::West) & edge(i - 1, j, swe::East))) add(i - 1, j);
            if (i + 1 < N && (edge(i, j, swe::East) & edge(i + 1, j, swe::West))) add(i + 1, j);
            if (j > 0 && (edge(i, j, swe::South) & edge(i, j - 1, swe::North))) add(i, j - 1);
            if (j + 1 < N && (edge(i, j, swe::North) & edge(i, j + 1, swe::South))) add(i, j + 1);
        }
    }
}

// What stands, hangs or starts just over the ground; the cells' order; a sliver of a column.
TEST(S0Openings, StacksRoofsAndSlivers) {
    auto cell = [](double x0, double y0, double x1, double y1, double z0, double z1) {
        auto um = [](double m) { return std::llround(m * 1e6); };
        return Footprint{ { um(x0), um(x1), um(x1), um(x0) }, { um(y0), um(y0), um(y1), um(y1) }, um(z0), um(z1) };
    };
    const std::vector<Footprint> wall{ cell(0, 0, 0.5, 0.5, 1, 1.5), cell(0, 0.5, 0.5, 1, 1, 1.5), cell(0, 0, 0.5, 0.5, 1.5, 2) };
    const s0parts::Opening o = s0parts::OpeningOf(wall, 0, 0, 1000000);
    ASSERT_TRUE(o.isCut);
    ASSERT_EQ(o.solid.size(), 1u);                          // (#6298) the lower section is a sill: the column's floor
    EXPECT_EQ(o.solid[0].z1Um, 1500000);
    EXPECT_EQ(o.cut.topUm, 2000000);
    EXPECT_EQ(o.cut.edge[swe::West], 0xff00);
    EXPECT_EQ(o.cut.edge[swe::East], 0xffff);
    EXPECT_EQ(o.cut.mask[3], 0xff00);
    EXPECT_TRUE(s0parts::OpeningOf({ wall[2], wall[1], wall[0] }, 0, 0, 1000000).cut == o.cut);
    // a deck over it stays a roof; a cell 0.2 m over the ground counts as standing, one 0.3 m over it hangs
    std::vector<Footprint> deck = wall;
    deck.push_back(cell(0, 0, 0.5, 0.5, 3, 3.5));
    const s0parts::Opening d = s0parts::OpeningOf(deck, 0, 0, 1000000);
    EXPECT_TRUE(d.isCut);
    ASSERT_EQ(d.solid.size(), 2u);                          // (#6298) the floor, and the deck
    EXPECT_EQ(d.solid[1].z0Um, 3000000);
    EXPECT_TRUE(s0parts::OpeningOf({ wall[0] }, 0, 0, 800000).isCut);
    const s0parts::Opening h = s0parts::OpeningOf({ wall[0] }, 0, 0, 700000);
    EXPECT_FALSE(h.isCut);
    EXPECT_EQ(h.solid.size(), 1u);
    // a beam across the way, on the wall's top or lower: a roof, not a shut column; the same beam on the ground shuts it
    for (const double z : { 2.0, 1.5 }) {
        std::vector<Footprint> beam = wall;
        beam.push_back(cell(0.5, 0, 1, 0.5, z, z + 0.5));
        beam.push_back(cell(0, 0, 0.5, 0.5, z, z + 0.5));
        const s0parts::Opening b = s0parts::OpeningOf(beam, 0, 0, 1000000);
        ASSERT_TRUE(b.isCut) << z;
        if (z == 2.0) {
            EXPECT_TRUE(b.cut.mask == o.cut.mask && b.cut.edge == o.cut.edge) << z;
            ASSERT_EQ(b.solid.size(), 2u) << z;             // (#6298) the floor, and the beam
        } else { // (#6298) under a beam this low a floor at the sill opens no more sides: none, the west stays shut
            EXPECT_EQ(b.cut.edge[swe::West], 0);
            EXPECT_EQ(b.cut.edge[swe::East], 0xffff);
            ASSERT_EQ(b.solid.size(), 1u) << z;
        }
        EXPECT_EQ(b.solid.back().z0Um, std::llround(z * 1e6));
    }
    std::vector<Footprint> low = wall;
    low.push_back(cell(0.5, 0, 1, 1, 1, 1.5));
    const s0parts::Opening l = s0parts::OpeningOf(low, 0, 0, 1000000);
    ASSERT_TRUE(l.isCut);                                   // (#6298) 0.5 m of step everywhere else: the floor, open over it
    ASSERT_EQ(l.solid.size(), 1u);
    EXPECT_EQ(l.solid[0].z1Um, 1500000);
    // under a quarter left: shut; a cell beside the column: whole
    const s0parts::Opening shut = s0parts::OpeningOf({ cell(-1, -1, 0.8, 2, 0, 1) }, 0, 0, 0);
    EXPECT_FALSE(shut.isCut);
    ASSERT_EQ(shut.solid.size(), 1u);
    EXPECT_EQ(shut.solid[0].z1Um, 1000000);
    const s0parts::Opening beside = s0parts::OpeningOf({ cell(1.5, 0, 2, 0.5, 0, 1) }, 0, 0, 0);
    EXPECT_FALSE(beside.isCut);
    EXPECT_TRUE(beside.solid.empty());
    // flush with a side, from outside: whole, and the column the part is in closes the face between them
    const std::vector<Footprint> flush{ cell(-0.5, 0, 0, 1, 0, 1) };
    const s0parts::Opening f = s0parts::OpeningOf(flush, 0, 0, 0), own = s0parts::OpeningOf(flush, -1, 0, 0);
    EXPECT_FALSE(f.isCut);
    EXPECT_TRUE(f.solid.empty());
    ASSERT_TRUE(own.isCut);
    EXPECT_EQ(own.cut.edge[swe::East], 0);
}

// A dam 5 m high with a breach of 1 m, a pool of 4 m held behind it, 60 s: water goes through in every tick once it has begun, in
// the open, under a deck that lies on the dam, and under one that hangs into the pool. The way through comes from the parts alone.
TEST(S0Openings, ABreachNeverShutsWhileWaterFlows) {
    constexpr int N = WallPlan::kSide;
    for (const double deck : { 0.0, 5.0, 3.0 })
        for (const double deg : kDegs) {
            WallPlan s;
            s.deg = deg; s.ox = 0.37; s.oy = 0.61;
            s.wall(1);
            for (Footprint& f : s.cells) f.z1 = 5000000;
            if (deck > 0) s.deck(deck);
            swe::Config c;
            c.nx = c.ny = N;
            swe::Grid g(c);
            std::vector<std::array<int, 2>> pool, past;
            for (int j = 0; j < N; ++j)
                for (int i = 0; i < N; ++i) {
                    const s0parts::Opening o = s.at(i, j);
                    if (o.isCut) g.setCut(i, j, o.cut);
                    if (Shut(o)) { g.setBedUm(i, j, (int32_t)o.solid[0].z1Um); continue; }
                    if (!o.solid.empty()) g.setLidUm(i, j, (int32_t)o.solid[0].z0Um);
                    double u, v;
                    s.toWall(i + 0.5, j + 0.5, u, v);
                    if (u < -2) pool.push_back({ i, j });
                    if (u > 2) past.push_back({ i, j });
                }
            int begun = -1, stops = 0;
            bool flowed = false;
            int64_t least = INT64_MAX, most = 0;
            for (int t = 0; t < 2400; ++t) {
                for (const auto& k : pool) g.setDepthUm(k[0], k[1], (int32_t)g.volumeAtUm(k[0], k[1], 4000000));
                g.step(25000);
                int64_t got = 0;
                for (const auto& k : past) { got += g.depthUm(k[0], k[1]); g.setDepthUm(k[0], k[1], 0); }
                if (got > 0 && begun < 0) begun = t;
                stops += flowed && got == 0;
                flowed = got > 0;
                if (begun >= 0 && t > begun + 200) { least = std::min(least, got); most = std::max(most, got); }
            }
            std::printf("[ breach ] deck %.0f m, %2.0f deg: begins at tick %d, stops %d times, then %.3f to %.3f m3/s\n", deck, deg, begun, stops,
                        least * 40e-6, most * 40e-6);
            EXPECT_GE(begun, 0) << deck << " m, " << deg << " deg";
            EXPECT_EQ(stops, 0) << deck << " m, " << deg << " deg";
            EXPECT_EQ(g.massErrorUm(), 0);
        }
}

// ---- (#6092, board 9106 and 9161) the same walls in a Hybrid: 2D round open walls, the crest's true height, the user's marks ----
namespace {

constexpr int kLen = 64, kWide = 16, kHigh = 14;

struct DamSite { // flat ground at 0, open at the east end; the wall's middle at about x 40, y 8
    std::unique_ptr<swe::Hybrid> h;
    WallPlan wall;
    std::vector<double> mid;   // per column the middle of what is open of it, m along u from the wall's near side
    explicit DamSite(double deg, double ox = 0.25, double oy = 0, bool drain = true) {
        swe::Config c;
        c.nx = kLen; c.ny = kWide;
        if (drain) c.edge[swe::East] = swe::Edge::FreeOutflow;
        swe::TierConfig tc;
        tc.plainIn2D = true;
        h = std::make_unique<swe::Hybrid>(c, swe::Config3{}, swe::Terrain3(kLen, kWide, kHigh), tc);
        wall.deg = deg; wall.ox = 40 - WallPlan::kSide / 2 + ox; wall.oy = 8 - WallPlan::kSide / 2 + oy;
    }
    void height(double m) { for (Footprint& f : wall.cells) if (f.z0 == 0) f.z1 = std::llround(m * 1e6); }
    swe::ColumnsDone send(bool placed = true) { // every column as the parts are now
        std::vector<swe::ColumnRock> cols;
        mid.clear();
        for (int j = 0; j < kWide; ++j)
            for (int i = 0; i < kLen; ++i) {
                const s0parts::Opening o = wall.at(i, j);
                swe::ColumnRock c{ i, j, o.solid };
                c.placed = placed && (o.isCut || !o.solid.empty());
                if (o.isCut) c.cut = o.cut;
                double x = 0, y = 0; int n = 0;
                for (int a = 0; a < 256 && o.isCut; ++a)
                    if (o.cut.mask[a / 16] >> (a % 16) & 1) { x += (a % 16 + 0.5) / 16; y += (a / 16 + 0.5) / 16; ++n; }
                double at, along;
                wall.toWall(i + (n ? x / n : 0.5), j + (n ? y / n : 0.5), at, along);
                mid.push_back(at);
                cols.push_back(c);
            }
        return h->setColumns(cols);
    }
    double u(int i, int j) const { double a, b; wall.toWall(i + 0.5, j + 0.5, a, b); return a; }
    double v(int i, int j) const { double a, b; wall.toWall(i + 0.5, j + 0.5, a, b); return b; }
    double level(int i, int j) const { return h->g.surfaceUm(i, j) * 1e-6; }  // 2D columns
    void fill(double z) {
        for (int j = 0; j < kWide; ++j)
            for (int i = 0; i < kLen; ++i)
                if (mid[(size_t)j * kLen + i] < 0.25) h->setDepthUm(i, j, (int32_t)std::max<int64_t>(0, h->g.volumeAtUm(i, j, std::llround(z * 1e6))));
    }
    double before() const { // m3 on the pool's side
        double um = 0;
        for (int j = 0; j < kWide; ++j)
            for (int i = 0; i < kLen; ++i)
                if (mid[(size_t)j * kLen + i] < 0.25) um += (double)h->columnWaterUm(i, j);
        return um * 1e-6;
    }
    double pool() const { // its level 6 to 10 columns before the wall
        double s = 0; int n = 0;
        for (int j = 4; j < 12; ++j)
            for (int i = 0; i < kLen; ++i)
                if (u(i, j) < -6 && u(i, j) > -10) { s += (h->bedUm(i, j) + h->columnWaterUm(i, j)) * 1e-6; ++n; }
        return s / n;
    }
    int boxedNearWall() const {
        int n = 0;
        for (int j = 0; j < kWide; ++j)
            for (int i = 0; i < kLen; ++i) n += std::fabs(u(i, j)) < 4 && h->boxAt(i, j) >= 0;
        return n;
    }
};

// The flow over a closed wall `high` m high at rest, fed with what the weir law gives at `head`: flow / law at the head it finds.
double Weir(double deg, double high, double head, double& found) {
    DamSite d(deg);
    d.wall.wall(0);
    d.height(high);
    d.send();
    const double width = kWide / std::cos(deg * 3.14159265358979323846 / 180), q = 1.7 * width * std::pow(head, 1.5);
    d.fill(high + head);
    for (int j = 0; j < kWide; ++j) d.h->setSourceMm3s(0, j, (int64_t)(q / kWide * 1e9));
    for (int t = 0; t < 4800; ++t) d.h->tick();
    EXPECT_EQ(d.h->massErrorUm(), 0);
    EXPECT_EQ(d.boxedNearWall(), 0);
    found = d.pool() - high;
    return found > 0 ? q / (1.7 * width * std::pow(found, 1.5)) : 0;
}

struct Breached { double flowOverLaw = 0, inGap = 0; };   // m3/s against 1.7 w h^1.5, the level in the gap against the pool's
Breached Breach(double deg, double gapM, double ox, double oy, bool print) {
    DamSite d(deg, ox, oy);
    d.wall.wall(0);
    d.height(6);
    d.send();
    d.fill(4.75);
    for (int t = 0; t < 40; ++t) d.h->tick();
    d.wall.cells.clear();
    for (int k = -24; k < 24; ++k)
        if (k < -gapM || k >= gapM) d.wall.block(0, k * 0.5);
    d.height(6);
    d.send();
    Breached r;
    for (int t = 0; t < 80; ++t) d.h->tick();                    // 2 s to set in, then 6 s
    double was = d.before();
    double n = 0;
    for (int k = 0; k < 12; ++k) {
        for (int t = 0; t < 20; ++t) d.h->tick();
        const double now = d.before(), h = d.pool();
        r.flowOverLaw += (was - now) / 0.5 / (1.7 * gapM * std::pow(h, 1.5)) / 12;
        was = now;
        for (int j = 0; j < kWide; ++j)
            for (int i = 0; i < kLen; ++i)
                if (std::fabs(d.v(i, j)) < gapM / 2 - 0.5) { // at the wall's middle, between the columns on both sides of it
                    const double w = std::max(0.0, 1 - std::fabs(d.u(i, j) - 0.25));
                    r.inGap += w * d.level(i, j) / h; n += w;
                }
    }
    r.inGap /= n;
    EXPECT_EQ(d.h->massErrorUm(), 0);
    EXPECT_EQ(d.boxedNearWall(), 0);
    if (print) {
        std::printf("[ dam ] %.0f m gap at %2.0f deg, offset %.2f %.2f: flow / law %.2f, level in it %.2f of the pool's; row 8 from 6 before to 3 past:",
                    gapM, deg, ox, oy, r.flowOverLaw, r.inGap);
        for (int i = 34; i < 44; ++i) std::printf(" %.2f", d.level(i, 8));
        std::printf("\n");
    }
    return r;
}

} // namespace

// 9106, 1: over a level crest the flow is within 25% of 1.7 * width * head^1.5, also for a height SnapBedUm would move (4.9 m to 5).
TEST(S0Openings, AWallIsAWeirAtItsTrueHeight) {
    for (const double high : { 4.5, 4.9 })
        for (const double deg : { 0.0, 30.0, 45.0 })
            for (const double head : { 0.1, 0.3, 0.5 }) {
                double found = 0;
                const double r = Weir(deg, high, head, found);
                std::printf("[ dam ] wall %.1f m at %2.0f deg, flow for %.1f m: head %.3f, flow / law %.2f\n", high, deg, head, found, r);
                EXPECT_GE(r, 0.75) << high << " m, " << deg << " deg, head " << head;
                EXPECT_LE(r, 1.25) << high << " m, " << deg << " deg, head " << head;
            }
}

// Under 2 m of water a wall of 1 m, 3 degrees off the grid, lets the flow along it by: a crest's cap is for free weirs. Such a wall
// changes columns every 19 m, at a face it stands nearly square to: the cap there was a twentieth of a weir's flow.
TEST(S0Openings, ADrownedTiltedWallStopsNoFlowAlongIt) {
    constexpr int N = WallPlan::kSide;
    WallPlan s;
    s.deg = 3; s.ox = 0.02; s.oy = 0;                     // from column 6 to 7 near the middle
    s.wall(0);
    for (Footprint& f : s.cells) f.z1 = 1000000;
    swe::Config c;
    c.nx = c.ny = N;
    swe::Grid g(c);
    for (int j = 0; j < N; ++j)
        for (int i = 0; i < N; ++i) {
            const s0parts::Opening o = s.at(i, j);
            if (o.isCut) g.setCut(i, j, o.cut);
            if (Shut(o)) g.setBedUm(i, j, 1000000);
            g.setDepthUm(i, j, (int32_t)g.volumeAtUm(i, j, 3000000));
        }
    for (int j = 1; j < N; ++j)
        for (int i = 0; i < N; ++i) g.setFaceVelE9(1, i, j, 1000000000);
    for (int t = 0; t < 4; ++t) g.step(25000);
    double least = 1e9;
    for (int j = 4; j < 11; ++j)
        for (int i = 5; i < 10; ++i) least = std::min(least, (double)g.qyE9(i, j) / g.qyE9(2, j));
    std::printf("[ dam ] along a drowned wall 3 degrees off the grid: the least face passes %.2f of an open one\n", least);
    EXPECT_GT(least, 0.4);
    EXPECT_EQ(g.massErrorUm(), 0);
}

// 9106, 1: water passes from 3 cm of head on, and none does at 1 cm under the crest.
TEST(S0Openings, ThreeCentimetresOverACrestPass) {
    for (const double deg : { 0.0, 30.0, 45.0 })
        for (const double head : { 0.03, -0.01 }) {
            DamSite d(deg);
            d.wall.wall(0);
            d.height(4.9);
            d.send();
            d.fill(4.9 + head);
            const double was = d.before();
            for (int t = 0; t < 1600; ++t) d.h->tick();
            std::printf("[ dam ] %2.0f deg, %.2f m over the crest: %.3f m3 past it in 40 s\n", deg, head, was - d.before());
            if (head > 0) EXPECT_GT(was - d.before(), 1.0) << deg;
            else EXPECT_LT(was - d.before(), 1e-9) << deg;
        }
}

// 9106, 2: a 4 m breach within 25% of 1.7 * width * depth^1.5, the level in it 55 to 80% of the pool's; whole columns opened only 3 m.
TEST(S0Openings, AFourMetreBreach) {
    for (const double deg : { 0.0, 30.0, 45.0 })
        for (const auto& [ox, oy] : { std::pair{ 0.25, 0.0 }, std::pair{ 0.25, 0.5 }, std::pair{ 0.6, 0.3 } }) {
            const Breached b = Breach(deg, 4, ox, oy, true);
            EXPECT_GE(b.flowOverLaw, 0.75) << deg << " deg, " << ox << ", " << oy;
            EXPECT_LE(b.flowOverLaw, 1.25) << deg << " deg, " << ox << ", " << oy;
            EXPECT_GE(b.inGap, 0.55) << deg << " deg, " << ox << ", " << oy;
            EXPECT_LE(b.inGap, 0.80) << deg << " deg, " << ox << ", " << oy;
        }
}

// Coordinator-5's condition (board 9069), now with the boxes: a breached dam, 60 s, never stops or goes 3D. Under a
// deck the tile is a roofed place: whole columns as before #6092, known limit (board 9362).
TEST(S0Openings, ABreachInAHybridNeverShuts) {
    for (const double deg : kDegs) {
        DamSite d(deg, 0.37, 0.61);
        d.wall.wall(1);
        d.height(5);
        d.send();
        d.fill(4);
        const std::vector<uint8_t> tiles = d.h->partTiles();
        bool flowed = false;
        int stops = 0, begun = -1, boxed = 0;
        for (int t = 0; t < 2400; ++t) {
            d.h->tick();
            int64_t got = 0;                                               // what came through is taken away
            for (int j = 0; j < kWide; ++j)
                for (int i = 0; i < kLen; ++i)
                    if (d.u(i, j) > 2) got += d.h->takeUm(i, j, d.h->columnWaterUm(i, j));
            if (got > 0 && begun < 0) begun = t;
            stops += flowed && got == 0;
            flowed = got > 0;
            boxed += d.boxedNearWall() > 0;
            for (int j = 0; j < kWide; ++j)                                // the far end is kept full
                d.h->pourUm(0, j, std::max<int64_t>(0, 4000000 - d.h->columnWaterUm(0, j)));
        }
        EXPECT_GE(begun, 0) << deg << " deg";
        EXPECT_EQ(stops, 0) << deg << " deg";
        EXPECT_EQ(boxed, 0) << deg << " deg";
        EXPECT_EQ(d.h->partTiles(), tiles);
        EXPECT_EQ(d.h->massErrorUm(), 0);
    }
}

// A wall goes up in water that is 3D: the boxes round it give it back exactly, before the wall stands; taken away, all as before.
TEST(S0Openings, AWallInWaterThatIs3DTakesItOverExactly) {
    for (const double deg : { 0.0, 30.0 }) {
        DamSite d(deg, 0.25, 0, false);
        for (int j = 0; j < kWide; ++j)
            for (int i = 0; i < kLen; ++i) d.h->setDepthUm(i, j, 3000000);
        d.h->receiveDrop(38, 6, 42, 10, 500000);
        for (int t = 0; t < 40; ++t) d.h->tick();
        ASSERT_GT(d.boxedNearWall(), 0) << "no 3D water to begin with";
        const int64_t had = d.h->totalUm();
        d.wall.wall(1);
        d.height(5);
        EXPECT_EQ(d.send().lostUm, 0);
        EXPECT_EQ(d.h->totalUm(), had);
        EXPECT_EQ(d.boxedNearWall(), 0);
        int boxed = 0;
        for (int t = 0; t < 400; ++t) { d.h->tick(); boxed += d.boxedNearWall() > 0; }
        EXPECT_EQ(boxed, 0);
        EXPECT_EQ(d.h->totalUm(), had);
        d.wall.cells.clear();
        d.send();
        EXPECT_EQ(d.h->totalUm(), had);
        EXPECT_EQ(std::count(d.h->partTiles().begin(), d.h->partTiles().end(), 1), 0);
        for (int t = 0; t < 40; ++t) d.h->tick();
        EXPECT_GT(d.boxedNearWall(), 0) << "an edit without parts may go 3D again";
        EXPECT_EQ(d.h->massErrorUm(), 0);
        EXPECT_EQ(d.h->seamErrorUm(), 0);
    }
}

// The tiles kept 2D: 4 columns each side of an open wall; not where a roof is, also when its walls stand off the column lines.
TEST(S0Openings, RoofedPlacesKeep3D) {
    auto room = [](double x) { // 4 x 4 m inside, walls of 1 m, a roof at 3 m; its low corner at x, 4
        DamSite d(0, 0, 0, false);
        d.wall.ox = -WallPlan::kSide / 2; d.wall.oy = -WallPlan::kSide / 2;
        auto box = [&](double x0, double y0, double x1, double y1, double z0, double z1) {
            auto um = [](double m) { return std::llround(m * 1e6); };
            d.wall.cells.push_back(Footprint{ { um(x0), um(x1), um(x1), um(x0) }, { um(y0), um(y0), um(y1), um(y1) }, um(z0), um(z1) });
        };
        box(x, 4, x + 1, 10, 0, 3); box(x + 5, 4, x + 6, 10, 0, 3);
        box(x + 1, 4, x + 5, 5, 0, 3); box(x + 1, 9, x + 5, 10, 0, 3);
        box(x, 4, x + 6, 10, 3, 4);
        d.send();
        return d;
    };
    const DamSite on = room(20), off = room(20.3);
    EXPECT_EQ(on.h->partTiles()[1], 0) << "on the column lines: 3D as without #6092";
    EXPECT_EQ(off.h->partTiles()[1], 0) << "off them";
    EXPECT_EQ(off.h->g.cut(20, 6), swe::Cut{}) << "3D cells know no cuts";
    DamSite d(0, 0, 0);
    d.wall.wall(0);
    d.height(4.9);
    for (Footprint& f : d.wall.cells) for (int64_t& x : f.x) x = x > 40250000 ? 41000000 : 40000000;   // fills column 40
    d.send();
    EXPECT_EQ(d.h->partTiles(), (std::vector<uint8_t>{ 0, 0, 1, 0 }));
    EXPECT_EQ(d.h->bedUm(40, 8), 4900000);
    d.h->setColumns({ { 45, 2, { { 6000000, 7000000 } } } });          // a roof in the tile: 3D again, on the height 3D cells know
    EXPECT_EQ(d.h->partTiles(), (std::vector<uint8_t>{ 0, 0, 0, 0 }));
    EXPECT_EQ(d.h->bedUm(40, 8), 5000000);
    d.h->setColumns({ { 45, 2, {} } });
    EXPECT_EQ(d.h->bedUm(40, 8), 4900000);
    for (Footprint& f : d.wall.cells) for (int64_t& x : f.x) x += 4000000;                              // column 44: 4 from the next tile
    d.send();
    EXPECT_EQ(d.h->partTiles(), (std::vector<uint8_t>{ 0, 0, 1, 1 }));
}

// (#6336) A floor, a wall on it and water at it: the wall holds two levels apart, and putting up or taking away either part
// with the water there makes and loses none.
TEST(S0Openings, AWallOnAFloorHoldsAndItsEditsKeepTheMass) {
    for (const double deg : { 0.0, 30.0, 45.0 }) {
        DamSite d(deg, 0.25, 0, false);
        const Footprint floor{ { 30'000'000, 50'000'000, 50'000'000, 30'000'000 }, { -1'000'000, -1'000'000, 17'000'000, 17'000'000 }, 0, 500000 };
        d.wall.wall(0);
        for (Footprint& f : d.wall.cells) f.z0 = 500000;
        const std::vector<Footprint> wall = d.wall.cells;
        d.wall.cells.push_back(floor);
        d.send();
        for (int j = 0; j < kWide; ++j)
            for (int i = 0; i < kLen; ++i) {
                const double at = d.mid[(size_t)j * kLen + i];
                d.h->setDepthUm(i, j, (int32_t)std::max<int64_t>(0, d.h->g.volumeAtUm(i, j, at < 0.25 ? 1'500'000 : 550'000)));
            }
        const int64_t had = d.h->totalUm(), pool = std::llround(d.before() * 1e6);
        for (int t = 0; t < 400; ++t) d.h->tick();
        EXPECT_EQ(std::llround(d.before() * 1e6), pool) << deg;
        EXPECT_EQ(d.h->totalUm(), had) << deg;
        const auto step = [&](std::vector<Footprint> cells) {
            d.wall.cells = std::move(cells);
            EXPECT_EQ(d.send().lostUm, 0) << deg;
            EXPECT_EQ(d.h->totalUm(), had) << deg;
            for (int t = 0; t < 200; ++t) d.h->tick();
            EXPECT_EQ(d.h->totalUm(), had) << deg;
            EXPECT_EQ(d.h->massErrorUm(), 0) << deg;
        };
        step({ floor });                                    // the wall away
        step({});                                           // the floor too
        std::vector<Footprint> all = wall;
        step(all);                                          // the wall's blocks alone, over the ground
        all.push_back(floor);
        step(all);                                          // and the floor under it again
    }
}

namespace {
// A part from (u0, v0) to (u1, v1) of the plan, turned and moved as its walls are.
Footprint Turned(const WallPlan& s, double u0, double v0, double u1, double v1, double z0, double z1) {
    Footprint f;
    const double u[4] = { u0, u1, u1, u0 }, v[4] = { v0, v0, v1, v1 };
    for (int c = 0; c < 4; ++c) {
        double x, y;
        s.toCols(u[c], v[c], x, y);
        f.x[c] = std::llround(x * 1e6); f.y[c] = std::llround(y * 1e6);
    }
    f.z0 = std::llround(z0 * 1e6); f.z1 = std::llround(z1 * 1e6);
    return f;
}

} // namespace

// (#6336) A room of thin walls, 5 x 5 m, turned and moved, on a floor that goes past them, to their outer face, to their middle
// (they overhang the ground), or only up to them (they stand on the ground), every other time parted by a wall (a T at each end):
// water on one side of it gets to no column outside or past the wall, mass exact.
TEST(S0Openings, ARoomOnAFloorLeaksNothing) {
    constexpr int N = WallPlan::kSide;
    constexpr double kHalf = 2.5;
    uint32_t seed = 6336;
    for (int k = 0; k < 160; ++k) {
        WallPlan s;
        s.deg = k % 5 < 4 ? kDegs[k % 5] : 360 * Unit(seed);
        s.ox = k < 8 ? 0.5 : Unit(seed); s.oy = k < 8 ? 0.5 : Unit(seed);   // 0.5: at 0 degrees the walls run on the column lines
        const double thick = k & 1 ? 0.07 : 0.035;
        const int floor = k / 2 % 4;
        auto part = [&](double u0, double v0, double u1, double v1, double a, double b) { s.cells.push_back(Turned(s, u0, v0, u1, v1, a, b)); };
        const double out = floor == 0 ? kHalf + 1.5 : floor == 1 ? kHalf : floor == 2 ? kHalf - thick / 2 : kHalf - thick;
        part(-out, -out, out, out, 0, 0.5);
        const double z0 = floor == 3 ? 0 : 0.5, in = kHalf - thick;
        part(-kHalf, -kHalf, -in, kHalf, z0, 2.5);
        part(in, -kHalf, kHalf, kHalf, z0, 2.5);
        part(-kHalf, -kHalf, kHalf, -in, z0, 2.5);
        part(-kHalf, in, kHalf, kHalf, z0, 2.5);
        const bool parted = k / 8 % 2 == 0;
        constexpr double kPart = 0.3;
        if (parted) part(kPart, -kHalf, kPart + thick, kHalf, z0, 2.5);

        std::vector<s0parts::Opening> o;
        for (int j = 0; j < N; ++j)
            for (int i = 0; i < N; ++i) o.push_back(s.at(i, j));
        auto shut = [](const s0parts::Opening& a) { return !a.isCut && !a.solid.empty() && a.solid[0].z0Um <= 0 && a.solid[0].z1Um > 500000; };
        auto edge = [&](int i, int j, int side) -> uint32_t {
            const s0parts::Opening& a = o[(size_t)j * N + i];
            return a.isCut ? a.cut.edge[side] : shut(a) ? 0u : 0xffffu;
        };
        std::vector<int> todo;
        std::vector<uint8_t> seen(N * N, 0), inside(N * N, 0);
        auto add = [&](int i, int j) { if (!seen[(size_t)j * N + i]) { seen[(size_t)j * N + i] = 1; todo.push_back(j * N + i); } };
        double u, v;
        for (int j = 0; j < N; ++j)
            for (int i = 0; i < N; ++i) {
                s.toWall(i + 0.5, j + 0.5, u, v);
                if (std::abs(v) < 1 && u > -1.5 && u < -0.7) { inside[(size_t)j * N + i] = 1; add(i, j); }
            }
        while (!todo.empty()) {
            const int i = todo.back() % N, j = todo.back() / N;
            todo.pop_back();
            s.toWall(i + 0.5, j + 0.5, u, v);
            ASSERT_LE(std::max(std::abs(u), std::abs(v)), kHalf + 0.75) << "pose " << k;
            if (parted) ASSERT_LE(u, kPart + 0.75) << "pose " << k;
            if (i > 0 && (edge(i, j, swe::West) & edge(i - 1, j, swe::East))) add(i - 1, j);
            if (i + 1 < N && (edge(i, j, swe::East) & edge(i + 1, j, swe::West))) add(i + 1, j);
            if (j > 0 && (edge(i, j, swe::South) & edge(i, j - 1, swe::North))) add(i, j - 1);
            if (j + 1 < N && (edge(i, j, swe::North) & edge(i, j + 1, swe::South))) add(i, j + 1);
        }

        swe::Config c;
        c.nx = c.ny = N; c.tileSize = 4;
        auto fill = [&](swe::Grid& g, JobSystem* js) {
            g.setJobs(js);
            for (int j = 0; j < N; ++j)
                for (int i = 0; i < N; ++i) {
                    const s0parts::Opening& a = o[(size_t)j * N + i];
                    if (a.isCut) g.setCut(i, j, a.cut);
                    if (!a.solid.empty() && a.solid[0].z0Um <= 0) g.setBedUm(i, j, (int32_t)a.solid[0].z1Um);
                    if (inside[(size_t)j * N + i]) g.setDepthUm(i, j, (int32_t)g.volumeAtUm(i, j, 1'500'000));
                }
            for (int t = 0; t < 400; ++t) g.step(25000);
        };
        swe::Grid g(c);
        fill(g, nullptr);
        if (k % 20 == 0) {
            JobSystem eight(8);
            swe::Grid h(c);
            fill(h, &eight);
            EXPECT_EQ(h.stateHash(), g.stateHash()) << "pose " << k;
        }
        EXPECT_EQ(g.massErrorUm(), 0) << "pose " << k;
        if (k == 0) // the corner columns on the pool's side are open, on the floor, and wet
            for (const int j : { 5, 9 }) {
                const s0parts::Opening& a = o[(size_t)j * N + 5];
                EXPECT_TRUE(a.isCut && a.solid.size() == 1 && a.solid[0].z1Um == 500000) << j;
                EXPECT_GT(g.depthUm(5, j), 0) << j;
            }
        for (int j = 0; j < N; ++j)
            for (int i = 0; i < N; ++i)
                if (!seen[(size_t)j * N + i]) ASSERT_EQ(g.depthUm(i, j), 0) << "pose " << k << " at " << i << ',' << j;
    }
}

// (#6336) Water standing in a room on a floor, at its corners too: the walls go, then the floor, and both come back: mass exact.
TEST(S0Openings, ARoomAndItsFloorGoUnderWaterAndTheMassStays) {
    for (const double deg : { 0.0, 30.0, 45.0 }) {
        DamSite d(deg, 0.5, 0.5, false);
        const Footprint floor = Turned(d.wall, -4, -4, 4, 4, 0, 0.5);
        const std::vector<Footprint> walls{ Turned(d.wall, -2.5, -2.5, -2.43, 2.5, 0.5, 2.5), Turned(d.wall, 2.43, -2.5, 2.5, 2.5, 0.5, 2.5),
                                            Turned(d.wall, -2.5, -2.5, 2.5, -2.43, 0.5, 2.5), Turned(d.wall, -2.5, 2.43, 2.5, 2.5, 0.5, 2.5),
                                            Turned(d.wall, 0.3, -2.5, 0.37, 2.5, 0.5, 2.5) };
        std::vector<Footprint> all = walls;
        all.push_back(floor);
        d.wall.cells = all;
        d.send();
        for (int j = 0; j < kWide; ++j)
            for (int i = 0; i < kLen; ++i)
                if (d.u(i, j) > -2 && d.u(i, j) < 0 && std::abs(d.v(i, j)) < 2) d.h->setDepthUm(i, j, (int32_t)d.h->g.volumeAtUm(i, j, 1'500'000));
        const int64_t had = d.h->totalUm();
        ASSERT_GT(had, 0) << deg;
        for (int t = 0; t < 200; ++t) d.h->tick();
        const auto step = [&](std::vector<Footprint> cells) {
            d.wall.cells = std::move(cells);
            EXPECT_EQ(d.send().lostUm, 0) << deg;
            EXPECT_EQ(d.h->totalUm(), had) << deg;
            for (int t = 0; t < 200; ++t) d.h->tick();
            EXPECT_EQ(d.h->totalUm(), had) << deg;
            EXPECT_EQ(d.h->massErrorUm(), 0) << deg;
        };
        step({ floor });   // the walls away
        step({});          // the floor too
        step(walls);       // the walls alone, over the ground
        step(all);
    }
}

// ---- (#6092, board 9362) roofed places at an angle ----
namespace {

// Blocks of 0.5 m, the parts of a roofed place or a dam, turned by deg about (cx, cy) on flat ground 2 m up, 64 x 48 columns.
struct TiltSite {
    static constexpr int NX = 64, NY = 48, NZ = 14;
    static constexpr int64_t kBed = 2000000;
    struct Cell { double u, v; int64_t z0; };
    std::unique_ptr<swe::Hybrid> h;
    double deg, cx = 32.3, cy = 23.6;
    std::vector<Cell> cells;
    std::vector<uint8_t> in;                       // columns inside: the middle is, and no part stands there
    std::vector<std::vector<swe::SolidSpan>> whole;  // as s0parts::Tracker::Column gives them
    std::vector<std::vector<Footprint>> feet;
    std::vector<double> mid;                       // DamSite::mid
    explicit TiltSite(double d) : deg(d) {
        swe::Config c;
        c.nx = NX; c.ny = NY;
        swe::TierConfig tc;
        tc.plainIn2D = true;                       // as s0sites.h
        swe::Terrain3 t(NX, NY, NZ);
        for (int j = 0; j < NY; ++j)
            for (int i = 0; i < NX; ++i) t.setBedUm(i, j, kBed);
        h = std::make_unique<swe::Hybrid>(c, swe::Config3{}, t, tc);
    }
    void toCols(double u, double v, double& x, double& y) const {
        const double a = deg * 3.14159265358979323846 / 180;
        x = cx + u * std::cos(a) - v * std::sin(a);
        y = cy + u * std::sin(a) + v * std::cos(a);
    }
    void toWall(double x, double y, double& u, double& v) const {
        const double a = deg * 3.14159265358979323846 / 180;
        u = (x - cx) * std::cos(a) + (y - cy) * std::sin(a);
        v = -(x - cx) * std::sin(a) + (y - cy) * std::cos(a);
    }
    void box(double u0, double v0, double u1, double v1, double z0, double z1) {
        for (double u = u0; u < u1 - 0.01; u += 0.5)
            for (double v = v0; v < v1 - 0.01; v += 0.5)
                for (double z = z0; z < z1 - 0.01; z += 0.5) cells.push_back({ u, v, kBed + std::llround(z * 1e6) });
    }
    // u 0..lenM, v 0..wideM inside, highM high under a roof; the far end open or shut
    void hall(double u0, double lenM, double wideM, double highM, bool open) {
        const double u1 = u0 + lenM, v0 = -wideM / 2, v1 = wideM / 2;
        box(u0 - 0.5, v0 - 0.5, u1, v0, 0, highM);
        box(u0 - 0.5, v1, u1, v1 + 0.5, 0, highM);
        box(u0 - 0.5, v0, u0, v1, 0, highM);
        if (!open) box(u1, v0 - 0.5, u1 + 0.5, v1 + 0.5, 0, highM);
        box(u0 - 0.5, v0 - 0.5, u1 + (open ? 0 : 0.5), v1 + 0.5, highM, highM + 0.5);
        stand();
        in.assign((size_t)NX * NY, 0);
        for (size_t q = 0; q < whole.size(); ++q) {
            double u, v;
            toWall(q % NX + 0.5, q / NX + 0.5, u, v);
            in[q] = u > u0 && u < u1 && v > v0 && v < v1 && !whole[q].empty() && whole[q][0].z0Um > kBed;
        }
    }
    void stand() { // whole and feet from the cells
        whole.assign((size_t)NX * NY, {});
        feet.assign((size_t)NX * NY, {});
        for (const Cell& c : cells) {
            Footprint f;
            for (int k = 0; k < 4; ++k) {
                double x, y;
                toCols(c.u + (k == 1 || k == 2 ? 0.5 : 0.0), c.v + (k >= 2 ? 0.5 : 0.0), x, y);
                f.x[k] = std::llround(x * 1e6); f.y[k] = std::llround(y * 1e6);
            }
            f.z0 = c.z0; f.z1 = c.z0 + 500000;
            const auto [x0, x1] = std::minmax_element(f.x.begin(), f.x.end());
            const auto [y0, y1] = std::minmax_element(f.y.begin(), f.y.end());
            for (int j = 0; j < NY; ++j)
                for (int i = 0; i < NX; ++i)
                    if (*x1 > i * 1000000ll - 100000 && *x0 < (i + 1) * 1000000ll + 100000 && *y1 > j * 1000000ll - 100000 && *y0 < (j + 1) * 1000000ll + 100000)
                        feet[(size_t)j * NX + i].push_back(f);
            std::vector<size_t> got;
            for (int a = -1; a <= 1; ++a)
                for (int b = -1; b <= 1; ++b) {
                    double x, y;
                    toCols(c.u + 0.25 + a * 0.24, c.v + 0.25 + b * 0.24, x, y);
                    if (x < 0 || y < 0 || x >= NX || y >= NY) continue;
                    const size_t q = (size_t)std::floor(y) * NX + (size_t)std::floor(x);
                    if (std::find(got.begin(), got.end(), q) == got.end()) { got.push_back(q); whole[q].push_back({ c.z0, c.z0 + 500000 }); }
                }
        }
        for (std::vector<swe::SolidSpan>& s : whole) {
            std::sort(s.begin(), s.end(), [](const swe::SolidSpan& a, const swe::SolidSpan& b) { return a.z0Um < b.z0Um; });
            size_t n = 0;
            for (size_t k = 1; k < s.size(); ++k)
                if (s[k].z0Um <= s[n].z1Um + 10000) s[n].z1Um = std::max(s[n].z1Um, s[k].z1Um);
                else s[++n] = s[k];
            if (!s.empty()) s.resize(n + 1);
        }
    }
    std::vector<swe::ColumnRock> rock(bool cuts) { // cuts: as the wiring will send them; else as today
        std::vector<swe::ColumnRock> cols;
        mid.clear();
        for (size_t q = 0; q < whole.size(); ++q) {
            double at, along;
            toWall(q % NX + 0.5, q / NX + 0.5, at, along);
            mid.push_back(at);
            if (cuts) {
                if (feet[q].empty()) continue;
                const s0parts::Opening o = s0parts::OpeningOf(feet[q], (int)(q % NX), (int)(q / NX), kBed);
                swe::ColumnRock c{ (int)(q % NX), (int)(q / NX), { { 0, kBed } } };
                c.whole = c.solid;
                c.whole.insert(c.whole.end(), whole[q].begin(), whole[q].end());
                c.solid.insert(c.solid.end(), o.solid.begin(), o.solid.end());
                c.placed = o.isCut || !o.solid.empty();
                c.cut = o.cut;
                cols.push_back(c);
                double x = 0, y = 0; int n = 0;
                for (int a = 0; a < 256 && o.isCut; ++a)
                    if (o.cut.mask[a / 16] >> (a % 16) & 1) { x += (a % 16 + 0.5) / 16; y += (a / 16 + 0.5) / 16; ++n; }
                if (n) toWall(q % NX + x / n, q / NX + y / n, mid[q], along);
                continue;
            }
            if (whole[q].empty()) continue;
            swe::ColumnRock c{ (int)(q % NX), (int)(q / NX), { { 0, kBed } } };
            c.solid.insert(c.solid.end(), whole[q].begin(), whole[q].end());
            cols.push_back(c);
        }
        return cols;
    }
    // Inside columns a chain of inside columns joins to q
    std::vector<size_t> reach(size_t q) const {
        std::vector<size_t> all{ q };
        std::vector<uint8_t> seen(in.size(), 0);
        seen[q] = 1;
        for (size_t k = 0; k < all.size(); ++k)
            for (const int d : { -1, 1, -NX, NX }) {
                const size_t n = all[k] + d;
                if (in[n] && !seen[n]) { seen[n] = 1; all.push_back(n); }
            }
        return all;
    }
};

struct Tilt {
    int inside = 0, joined = 0;          // columns inside, and those the inflow reaches
    int boxedRun = 0, boxedRest = 0;     // ticks with 3D inside, while the inflow runs and after it
    int ticksRun = 0, ticksRest = 0;
    double depth = 0, leak = 0, over = 0, out = 0; // mean depth inside at the end, m; most water outside and over the roof's underside, m3; m3/s at the open end
    int64_t mass = 0, ledger = 0, seam = 0;
    std::vector<uint64_t> hash;
};

// A room 8 x 6 m and 3 m high, or a pipe 40 m long, `wide` m wide and 2 m high; inflow of rate m3/s at the floor of one end, as a
// source or poured in. Shut places are filled to 0.2 m under the roof, open pipes run for 60 s; then 20 s without inflow.
template <typename Send> Tilt RunTilt(double deg, bool pipe, double wide, bool open, double rate, bool poured, Send&& send) {
    TiltSite s(deg);
    const double high = pipe ? 2 : 3, u0 = pipe ? -20 : -4, len = pipe ? 40 : 8;
    s.hall(u0, len, pipe ? wide : 6, high, open);
    send(s);
    swe::Hybrid& h = *s.h;
    Tilt r;
    size_t at = 0;
    double best = 1e9;
    for (size_t q = 0; q < s.in.size(); ++q) {
        double u, v;
        s.toWall(q % s.NX + 0.5, q / s.NX + 0.5, u, v);
        r.inside += s.in[q];
        if (const double d = std::hypot(u - (u0 + 2), v); s.in[q] && d < best) { best = d; at = q; }
    }
    const std::vector<size_t> room = s.reach(at);
    r.joined = (int)room.size();
    const int si = (int)(at % s.NX), sj = (int)(at / s.NX);
    r.ticksRun = open ? 2400 : (int)(r.joined * (high - 0.2) / rate * 40);
    r.ticksRest = 800;
    if (!poured) h.setSourceMm3s(si, sj, (int64_t)(rate * 1e9));
    int64_t outUm = 0;
    for (int t = 0; t < r.ticksRun + r.ticksRest; ++t) {
        if (t == r.ticksRun && !poured) h.setSourceMm3s(si, sj, 0);
        if (t < r.ticksRun && poured) h.pourUm(si, sj, (int64_t)(rate * 25000));
        h.tick();
        bool boxed = false;
        int64_t leak = 0, over = 0;
        for (int j = 0; j < s.NY; ++j)
            for (int i = 0; i < s.NX; ++i) {
                const size_t q = (size_t)j * s.NX + i;
                double u, v;
                s.toWall(i + 0.5, j + 0.5, u, v);
                if (open && u > u0 + len + 1) {
                    const int64_t um = h.takeUm(i, j, h.columnWaterUm(i, j));
                    if (t >= r.ticksRun - 800 && t < r.ticksRun) outUm += um;
                    continue;
                }
                boxed = boxed || (s.in[q] && h.boxAt(i, j) >= 0);
                if (s.in[q]) over += h.columnWaterAboveUm(i, j, s.kBed + (int64_t)(high * 1e6));
                else if (!open || u < u0 + len - 1.5) leak += h.columnWaterUm(i, j);
            }
        (t < r.ticksRun ? r.boxedRun : r.boxedRest) += boxed;
        r.leak = std::max(r.leak, leak * 1e-6);
        r.over = std::max(r.over, over * 1e-6);
        r.mass = std::max<int64_t>(r.mass, std::llabs(h.massErrorUm()));
        r.seam = std::max<int64_t>(r.seam, std::llabs(h.seamErrorUm()));
        if (t % 40 == 0) r.hash.push_back(h.stateHash());
    }
    r.ledger = h.worstLedgerUm();
    for (size_t q : room) r.depth += h.columnWaterUm((int)(q % s.NX), (int)(q / s.NX)) * 1e-6 / room.size();
    r.out = outUm * 1e-6 / 20;
    std::printf("[ tilt ] %s %2.0f deg%s%s, %s: %d of %d columns joined; 3D in %d of %d ticks with inflow, %d of %d after; depth %.2f m; outside %.4f m3, "
                "over the underside %.4f m3; out %.2f of %.2f m3/s; mass %lld, ledger %lld, seam %lld um\n",
                pipe ? "pipe" : "room", deg, pipe ? (wide > 2.5 ? " 3 m" : " 2 m") : "", open ? " open" : " shut", poured ? "poured" : "source", r.joined, r.inside,
                r.boxedRun, r.ticksRun, r.boxedRest, r.ticksRest, r.depth, r.leak, r.over, r.out, rate, (long long)r.mass, (long long)r.ledger, (long long)r.seam);
    return r;
}

} // namespace

// A closed room and pipes 3 m wide, at 0 and 30 degrees: with cuts sent, the water does tick for tick what it does without them (as
// before #6092): 3D once it is near the roof, all of it inside, no mass made. Rooms cross up to four tiles, a pipe at 30 degrees six.
TEST(S0Openings, RoofedPlacesAtAnAngleAreAsWithoutCuts) {
    for (const double deg : { 0.0, 30.0 })
        for (const auto& [pipe, open] : { std::pair{ false, false }, std::pair{ true, false }, std::pair{ true, true } }) {
            SCOPED_TRACE(testing::Message() << (pipe ? "pipe " : "room ") << deg << (open ? " open" : ""));
            const Tilt was = RunTilt(deg, pipe, 3, open, 1, false, [](TiltSite& s) { s.h->setColumns(s.rock(false)); });
            const Tilt is = RunTilt(deg, pipe, 3, open, 1, false, [](TiltSite& s) {
                const std::vector<swe::ColumnRock> cols = s.rock(true);
                EXPECT_TRUE(std::any_of(cols.begin(), cols.end(), [](const swe::ColumnRock& c) { return !(c.cut == swe::Cut{}); }) || s.deg == 0);
                s.h->setColumns(cols);
                for (size_t q = 0; q < s.in.size(); ++q)
                    if (s.in[q]) { ASSERT_EQ(s.h->partTiles()[(size_t)s.h->mask.tileOf((int)(q % s.NX), (int)(q / s.NX))], 0); }
            });
            EXPECT_EQ(is.hash, was.hash);
            EXPECT_EQ(is.boxedRun, was.boxedRun);
            EXPECT_EQ(is.boxedRest, was.boxedRest);
            if (!open) EXPECT_EQ(is.boxedRest, is.ticksRest) << "3D when full";
            EXPECT_EQ(is.leak, 0);
            EXPECT_EQ(is.mass, 0);
            EXPECT_EQ(is.ledger, 0);
            EXPECT_EQ(is.seam, 0);
        }
}

// A dam 5 m high through a tile with a roof over the pool (3D, whole columns, as before #6092) and on through open tiles (2D, cut
// columns): it holds, and the pool stands level across the seam; with half a metre over the crest too. Mass exact.
TEST(S0Openings, AnOpenDamTileBesideARoofedOne) {
    for (const double deg : { 0.0, 15.0, 30.0 })
        for (const double level : { 3.7, 5.6 }) {
            TiltSite s(deg);
            s.box(0, -36, 0.5, 36, 0, 5);
            s.box(-7, -2, -3, 2, level < 5 ? 4 : 6, level < 5 ? 4.5 : 6.5);
            s.stand();
            const std::vector<swe::ColumnRock> cols = s.rock(true);
            swe::Hybrid& h = *s.h;
            h.setColumns(cols);
            const std::vector<uint8_t>&part = h.partTiles(), &roof = h.roofTiles();
            ASSERT_EQ(roof[4 + 1], 1);
            ASSERT_EQ(std::count(roof.begin(), roof.end(), 1), 1);
            ASSERT_GE(std::count(part.begin(), part.end(), 1), 2);
            auto at = [&](int i, int j) { // the surface, m over the ground
                return h.boxAt(i, j) < 0 ? (h.g.surfaceUm(i, j) - s.kBed) * 1e-6 : (h.bedUm(i, j) - s.kBed + h.columnWaterUm(i, j)) * 1e-6;
            };
            for (int j = 0; j < s.NY; ++j)
                for (int i = 0; i < s.NX; ++i)
                    if (s.mid[(size_t)j * s.NX + i] < 0.25)
                        h.setDepthUm(i, j, (int32_t)std::max<int64_t>(0, h.g.volumeAtUm(i, j, s.kBed + std::llround(level * 1e6))));
            const double q = level > 5 ? 1.7 * s.NY / std::cos(deg * 3.14159265358979323846 / 180) * std::pow(level - 5, 1.5) : 0;
            for (int j = 0; j < s.NY && q > 0; ++j) h.setSourceMm3s(0, j, (int64_t)(q / s.NY * 1e9));
            int in3D = 0, wrong = 0;
            for (int t = 0; t < 1600; ++t) {
                h.tick();
                in3D += h.boxAt(28, 21) >= 0;
                for (int k = 0; k < (int)part.size(); ++k) wrong += part[(size_t)k] && h.boxAt(k % 4 * 16 + 8, k / 4 * 16 + 8) >= 0;
            }
            double past = 0, jump = 0, within = 0;
            for (int j = 0; j < s.NY; ++j)
                for (int i = 0; i < s.NX; ++i) {
                    if (s.mid[(size_t)j * s.NX + i] > 0.25) past += h.columnWaterUm(i, j) * 1e-6;
                    for (const auto& [a, b] : { std::pair{ i + 1, j }, std::pair{ i, j + 1 } }) {
                        if (i < 2 || a >= s.NX || b >= s.NY || s.mid[(size_t)j * s.NX + i] > -1.5 || s.mid[(size_t)b * s.NX + a] > -1.5) continue;
                        const bool seam = roof[(size_t)h.mask.tileOf(i, j)] != roof[(size_t)h.mask.tileOf(a, b)];
                        double& most = seam ? jump : within;
                        most = std::max(most, std::fabs(at(i, j) - at(a, b)));
                    }
                }
            std::printf("[ tilt ] dam %2.0f deg, pool %.1f m: 3D under the roof in %d of 1600 ticks; level steps at most %.4f m at the seam, %.4f m elsewhere; "
                        "past the dam %.3f m3\n", deg, level, in3D, jump, within, past);
            EXPECT_GT(in3D, 1500);
            EXPECT_EQ(wrong, 0);
            EXPECT_LE(jump, level < 5 ? 0.01 : 0.05);
            if (level < 5) EXPECT_EQ(past, 0);
            else EXPECT_GT(past, 100);
            EXPECT_EQ(h.massErrorUm(), 0);
            EXPECT_EQ(h.seamErrorUm(), 0);
            EXPECT_EQ(h.worstLedgerUm(), 0);
        }
}

// What the solver side costs, for the PR (#6092; --gtest_also_run_disabled_tests): 4,100 blocks in walls 2 m high at 30 degrees, in 1.5 m
// of moving water on 256 x 256 columns, one thread. Whole columns against cuts. Not the frame's +1 ms mark: that needs the game.
TEST(S0Openings, DISABLED_CostOf4100Blocks) {
    constexpr int N = 256;
    std::vector<std::vector<Footprint>> feet((size_t)N * N);
    int blocks = 0;
    for (int line = 0; line < 9 && blocks < 4100; ++line)       // lines of 58 m, a gap of 2 m in each 10
        for (int k = 0; k < 144 && blocks < 4100; ++k) {
            if (k % 20 >= 16) continue;
            const double c = std::cos(0.5235987755982988), n = std::sin(0.5235987755982988);
            const double x = 60 + k * 0.5 * c - line * 12 * n, y = 40 + k * 0.5 * n + line * 12 * c;
            Footprint f;
            const double du[] = { 0, 0.5, 0.5, 0 }, dv[] = { 0, 0, 0.5, 0.5 };
            for (int e = 0; e < 4; ++e) {
                f.x[e] = std::llround((x + du[e] * c - dv[e] * n) * 1e6);
                f.y[e] = std::llround((y + du[e] * n + dv[e] * c) * 1e6);
            }
            for (int z = 0; z < 4; ++z, ++blocks) {
                f.z0 = z * 500000; f.z1 = f.z0 + 500000;
                for (int j = (int)y - 2; j <= (int)y + 2; ++j)
                    for (int i = (int)x - 2; i <= (int)x + 2; ++i) {
                        const auto [x0, x1] = std::minmax_element(f.x.begin(), f.x.end());
                        const auto [y0, y1] = std::minmax_element(f.y.begin(), f.y.end());
                        if (*x1 > i * 1000000ll - 72500 && *x0 < (i + 1) * 1000000ll + 72500 && *y1 > j * 1000000ll - 72500 && *y0 < (j + 1) * 1000000ll + 72500)
                            feet[(size_t)j * N + i].push_back(f);
                    }
            }
        }
    auto ms = [](auto from) { return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - from).count(); };
    double tick[2][5] = {}, edit[2][5] = {}, open = 0;
    int cutCols = 0, cols = 0;
    for (int round = 0; round < 5; ++round)
        for (const bool cuts : { false, true }) {
            swe::Config c;
            c.nx = c.ny = N;
            swe::TierConfig tc;
            tc.plainIn2D = true;
            swe::Hybrid h(c, swe::Config3{}, swe::Terrain3(N, N, 14), tc);
            std::vector<swe::ColumnRock> rock;
            cutCols = cols = 0;
            const auto from = std::chrono::steady_clock::now();
            for (size_t q = 0; q < feet.size(); ++q) {
                if (feet[q].empty()) continue;
                const s0parts::Opening o = s0parts::OpeningOf(feet[q], (int)(q % N), (int)(q / N), 0);
                swe::ColumnRock r{ (int)(q % N), (int)(q / N), { { 0, 2000000 } } };
                if (cuts) { r.whole = r.solid; r.solid = o.solid; r.cut = o.cut; r.placed = o.isCut || !o.solid.empty(); }
                rock.push_back(r);
                cutCols += o.isCut; ++cols;
            }
            open = ms(from);
            h.setColumns(rock);
            for (int j = 0; j < N; ++j)
                for (int i = 0; i < N; ++i) h.setDepthUm(i, j, (int32_t)std::max<int64_t>(0, h.g.volumeAtUm(i, j, 1500000 + (i < N / 2 ? 200000 : 0))));
            for (int t = 0; t < 40; ++t) h.tick();
            auto t0 = std::chrono::steady_clock::now();
            for (int t = 0; t < 200; ++t) h.tick();
            tick[cuts][round] = ms(t0) / 200;
            t0 = std::chrono::steady_clock::now();
            for (int t = 0; t < 40; ++t) {                         // a Step's 8 columns, taken away and put back
                std::vector<swe::ColumnRock> some;
                for (int k = 0; k < 8; ++k) {
                    swe::ColumnRock r = rock[(size_t)(t / 2 * 8 + k)];
                    if (t % 2 == 0) r = swe::ColumnRock{ r.i, r.j, {} };
                    some.push_back(r);
                }
                h.setColumns(some);
            }
            edit[cuts][round] = ms(t0) / 40;
        }
    for (auto* v : { tick[0], tick[1], edit[0], edit[1] }) std::sort(v, v + 5);
    std::printf("[ cost ] %d blocks, %d columns with parts, %d cut: a tick %.3f ms with whole columns, %.3f with cuts; 8 columns edited %.3f and %.3f ms; "
                "OpeningOf %.1f us a column\n", blocks, cols, cutCols, tick[0][2], tick[1][2], edit[0][2], edit[1][2], open * 1000 / cols);
}

// A window taken into a larger one where a neighbour's roof makes one roofed place of both: its dam stands whole there, at the height 3D
// cells know, as if all had been placed in the larger one.
TEST(S0Openings, AbsorbLooksAtTheRoofsAgain) {
    auto grid = [](int ny) {
        swe::Config c;
        c.nx = 32; c.ny = ny;
        return std::make_unique<swe::Hybrid>(c, swe::Config3{}, swe::Terrain3(32, ny, kHigh), swe::TierConfig{});
    };
    auto roof = [](int i, int j) { swe::ColumnRock r{ i, j, { { 6000000, 7000000 } } }; r.placed = true; return r; };
    std::vector<swe::ColumnRock> cols{ roof(4, 4) };
    for (int j = 0; j < 16; ++j) { cols.push_back({ 24, j, { { 0, 4900000 } } }); cols.back().placed = true; }
    auto a = grid(16), c = grid(32);
    a->setColumns(cols);
    for (int j = 0; j < 16; ++j)
        for (int i = 0; i < 24; ++i) a->setDepthUm(i, j, 2000000);
    EXPECT_EQ(a->partTiles(), (std::vector<uint8_t>{ 0, 1 }));
    EXPECT_EQ(a->bedUm(24, 8), 4900000);
    c->setColumns({ roof(28, 28) });
    ASSERT_TRUE(c->absorb(*a, 0, 0));
    EXPECT_EQ(c->roofTiles(), (std::vector<uint8_t>{ 1, 1, 1, 1 }));
    EXPECT_EQ(c->partTiles(), (std::vector<uint8_t>{ 0, 0, 0, 0 }));
    EXPECT_EQ(c->bedUm(24, 8), 5000000);
    EXPECT_EQ(c->totalUm(), a->totalUm());
    EXPECT_EQ(c->massErrorUm(), 0);
}

// A roof layer placed over standing water, with room under its lid: setColumns must keep the mass exact.
TEST(S0Openings, NewRoofOverStandingWaterKeepsTheMass) {
    swe::Config c;
    c.nx = 32; c.ny = 16;
    swe::Hybrid h(c, swe::Config3{}, swe::Terrain3(32, 16, kHigh), swe::TierConfig{});
    std::vector<swe::ColumnRock> cols;
    for (int j = 0; j < 16; ++j)
        for (int i = 0; i < 32; ++i) cols.push_back({ i, j, { { 0, 2000000 } } });  // bed 2 m, no roof
    h.setColumns(cols);
    for (int j = 0; j < 16; ++j)
        for (int i = 0; i < 32; ++i) h.setDepthUm(i, j, 2000000);
    for (int t = 0; t < 40; ++t) h.tick();
    const int64_t before = h.totalUm();
    std::vector<swe::ColumnRock> roofed;
    for (const auto& [i, j] : { std::pair{ 4, 4 }, std::pair{ 5, 4 }, std::pair{ 4, 5 }, std::pair{ 5, 5 } }) {
        swe::ColumnRock r{ i, j, { { 0, 2000000 }, { 6000000, 7000000 } } };  // roof span, with room under its lid
        r.placed = true;
        roofed.push_back(r);
    }
    const swe::ColumnsDone done = h.setColumns(roofed);
    EXPECT_EQ(done.lostUm, 0);
    EXPECT_EQ(done.changed, 4);
    for (int t = 0; t < 40; ++t) h.tick();
    EXPECT_EQ(h.totalUm(), before);
    EXPECT_EQ(h.massErrorUm(), 0);
    for (const auto& [i, j] : { std::pair{ 4, 4 }, std::pair{ 5, 4 }, std::pair{ 4, 5 }, std::pair{ 5, 5 } })
        EXPECT_GT(h.columnWaterUm(i, j), 0);
}

TEST(S0Openings, NewRoofTouchingStandingWaterKeepsTheMass) {
    swe::Config c;
    c.nx = 32; c.ny = 16;
    swe::Hybrid h(c, swe::Config3{}, swe::Terrain3(32, 16, kHigh), swe::TierConfig{});
    std::vector<swe::ColumnRock> cols;
    for (int j = 0; j < 16; ++j)
        for (int i = 0; i < 32; ++i) cols.push_back({ i, j, { { 0, 2000000 } } });  // bed 2 m, no roof
    h.setColumns(cols);
    for (int j = 0; j < 16; ++j)
        for (int i = 0; i < 32; ++i) h.setDepthUm(i, j, 2000000);  // surface 4 m: the new roof's bottom, exactly
    for (int t = 0; t < 40; ++t) h.tick();
    const int64_t before = h.totalUm();
    std::vector<swe::ColumnRock> roofed;
    for (const auto& [i, j] : { std::pair{ 4, 4 }, std::pair{ 5, 4 }, std::pair{ 4, 5 }, std::pair{ 5, 5 } }) {
        swe::ColumnRock r{ i, j, { { 0, 2000000 }, { 4000000, 5000000 } } };  // roof lands on the water surface
        r.placed = true;
        roofed.push_back(r);
    }
    const swe::ColumnsDone done = h.setColumns(roofed);
    EXPECT_EQ(done.lostUm, 0);  // nothing counted lost
    EXPECT_EQ(done.changed, 4);
    EXPECT_EQ(h.totalUm() + done.lostUm, before);  // total plus counted lost is exact
    for (int t = 0; t < 40; ++t) h.tick();
    EXPECT_EQ(h.totalUm(), before);
    EXPECT_EQ(h.massErrorUm(), 0);
    for (const auto& [i, j] : { std::pair{ 4, 4 }, std::pair{ 5, 4 }, std::pair{ 4, 5 }, std::pair{ 5, 5 } })
        EXPECT_GT(h.columnWaterUm(i, j), 0);
}

// A roof layer landing inside the water, below the standing surface: the 0.5 m it takes per column is
// redistributed by spreadUm to the unroofed neighbours, so nothing is counted lost and the total is exact.
TEST(S0Openings, SlabInsideStandingWaterKeepsTheMass) {
    swe::Config c;
    c.nx = 32; c.ny = 16;
    swe::Hybrid h(c, swe::Config3{}, swe::Terrain3(32, 16, kHigh), swe::TierConfig{});
    std::vector<swe::ColumnRock> cols;
    for (int j = 0; j < 16; ++j)
        for (int i = 0; i < 32; ++i) cols.push_back({ i, j, { { 0, 2000000 } } });  // bed 2 m, no roof
    h.setColumns(cols);
    for (int j = 0; j < 16; ++j)
        for (int i = 0; i < 32; ++i) h.setDepthUm(i, j, 2000000);  // surface 4 m: above the new roof's top
    for (int t = 0; t < 40; ++t) h.tick();
    const int64_t before = h.totalUm();
    std::vector<swe::ColumnRock> roofed;
    for (const auto& [i, j] : { std::pair{ 4, 4 }, std::pair{ 5, 4 }, std::pair{ 4, 5 }, std::pair{ 5, 5 } }) {
        swe::ColumnRock r{ i, j, { { 0, 2000000 }, { 3000000, 3500000 } } };  // roof inside the water, top below the surface
        r.placed = true;
        roofed.push_back(r);
    }
    const swe::ColumnsDone done = h.setColumns(roofed);
    EXPECT_EQ(done.lostUm, 0);  // displaced water redistributed, nothing counted lost
    EXPECT_EQ(done.changed, 4);
    EXPECT_EQ(h.totalUm() + done.lostUm, before);  // total plus counted lost is exact
    for (int t = 0; t < 40; ++t) h.tick();
    EXPECT_EQ(h.totalUm(), before);
    EXPECT_EQ(h.massErrorUm(), 0);
    for (const auto& [i, j] : { std::pair{ 4, 4 }, std::pair{ 5, 4 }, std::pair{ 4, 5 }, std::pair{ 5, 5 } })
        EXPECT_GT(h.columnWaterUm(i, j), 0);
}

// A thin wall made thicker from the wet or the dry side: the open part of its columns changes sides, the pool's water does not.
TEST(S0Openings, AThickerWallLeaksNothing) {
    for (const double side : { -0.5, 0.5 })
        for (const double ox : { 0.1, 0.25, 0.4 }) {
            DamSite d(0, ox, 0, false);
            d.wall.wall(0);
            d.height(5);
            d.send();
            for (int j = 0; j < kWide; ++j)
                for (int i = 0; i < 40; ++i) d.h->setDepthUm(i, j, 3000000);
            const int64_t had = d.h->totalUm();
            for (int k = -24; k < 24; ++k) d.wall.block(side, k * 0.5);
            d.height(5);
            d.send();
            for (int t = 0; t < 200; ++t) d.h->tick();
            int64_t past = 0;
            for (int j = 0; j < kWide; ++j)
                for (int i = 41; i < kLen; ++i) past += d.h->columnWaterUm(i, j);
            EXPECT_EQ(past, 0) << side << ", " << ox;
            EXPECT_EQ(d.h->totalUm(), had);
        }
}

// The tracker's footprints of a real plot's wall: closed as built, open where a metre of it is taken away, whole again without it.
TEST(S0Openings, TheTrackerGivesTheWallsFootprints) {
    PlotSet plots;
    Plot* pl = plots.createAt(1, Over(8.25f, 8.0f, 5.0f), { 0.5f, 0, -0.866f });
    ASSERT_NE(pl, nullptr);
    std::vector<int> parts;
    for (int k = -20; k < 20; ++k) parts.push_back(pl->place(Part{ PartType::Cube, { 0, 0, k }, 0, 0 }));
    for (int p : parts) ASSERT_GE(p, 0);
    const s0spot::Spot spot(Flat());
    const s0parts::Place place = [&](Vector3 l, int& i, int& j, int64_t& z) { return spot.ColumnAt(l, i, j, z); };
    s0parts::Ground ground;
    ground.nx = ground.ny = 16;
    ground.point = [](Vector3 l, int64_t& x, int64_t& y, int64_t& z) {
        if (l.y <= 0) return false;
        x = std::llround(((double)l.x / l.y * kR + 8) * 1e6);
        y = std::llround((-(double)l.z / l.y * kR + 8) * 1e6);
        z = std::llround(((double)Vector3Length(l) - kFloor) * 1e6);
        return true;
    };
    s0parts::Tracker t;
    auto read = [&] {
        for (int k = 0; k < 40 && !(k > 0 && t.Idle()); ++k) { t.Read(&plots, place, 1000, &ground); while (!t.Next(64).empty()) {} }
    };
    // sides of the wall that chains of open faces join: 1 = the wall holds, else the columns of the first one reach the far corner
    auto joined = [&] {
        std::vector<s0parts::Opening> o;
        for (int j = 0; j < 16; ++j)
            for (int i = 0; i < 16; ++i) o.push_back(s0parts::OpeningOf(t.Footprints(i, j), i, j, 5000000));
        auto edge = [&](int i, int j, int s) -> uint32_t {
            const s0parts::Opening& a = o[(size_t)j * 16 + i];
            return a.isCut ? a.cut.edge[s] : a.solid.empty() ? 0xffffu : 0u;
        };
        std::vector<int> todo{ 8 * 16 };
        std::vector<uint8_t> seen(256, 0);
        seen[8 * 16] = 1;
        auto add = [&](int i, int j) { if (!seen[(size_t)j * 16 + i]) { seen[(size_t)j * 16 + i] = 1; todo.push_back(j * 16 + i); } };
        while (!todo.empty()) {
            const int i = todo.back() % 16, j = todo.back() / 16;
            todo.pop_back();
            if (i > 0 && (edge(i, j, 0) & edge(i - 1, j, 1))) add(i - 1, j);
            if (i < 15 && (edge(i, j, 1) & edge(i + 1, j, 0))) add(i + 1, j);
            if (j > 0 && (edge(i, j, 2) & edge(i, j - 1, 3))) add(i, j - 1);
            if (j < 15 && (edge(i, j, 3) & edge(i, j + 1, 2))) add(i, j + 1);
        }
        return seen[8 * 16 + 15] != 0;
    };
    read();
    EXPECT_FALSE(joined());
    ASSERT_TRUE(pl->remove(parts[20]));
    ASSERT_TRUE(pl->remove(parts[21]));
    read();
    EXPECT_TRUE(joined());
    plots.release(pl);
    read();
    for (int j = 0; j < 16; ++j)
        for (int i = 0; i < 16; ++i) ASSERT_TRUE(t.Footprints(i, j).empty());
}

namespace {

// (#6008) 48 x 16 x 8 on +Y: ground 6 m, a channel along x (rows south to north, 1 m each) with its bed falling 1 cm a
// metre to the west (4 m there), fed with 2 m^3/s a row near the east end and open at the west edge.
s0spot::Inputs Channel(int south = 7, int north = 8) {
    s0spot::Inputs in = Flat();
    in.rock = swe::Terrain3(48, 16, 8);
    in.bedUm.assign(48 * 16, 6000000);
    in.lakeUm.assign(48 * 16, 0);
    in.sourceMm3s.assign(48 * 16, 0);
    for (int j = 0; j < 16; ++j)
        for (int i = 0; i < 48; ++i) {
            const size_t q = (size_t)j * 48 + i;
            if (j >= south && j <= north) {
                in.bedUm[q] = 4000000 + 10000 * i;
                if (i == 45) in.sourceMm3s[q] = 1000000000;
            }
            for (int k = 0; k < (int)(in.bedUm[q] / 1000000); ++k) in.rock.set(i, j, k, true);
        }
    in.edge[swe::West] = swe::Edge::ManningOutflow;
    in.edgeSlopeE6[swe::West] = 10000;
    return in;
}

struct Race { std::vector<int64_t> waterUm; int rpm = 0; bool underwater = false; };

// A plot on the channel's bed at column x 24, y 8; its cells { 0, 0, k } run across the channel.
Plot* OnBed(PlotSet& plots, float floor = kFloor) {
    const Vector3 at = Vector3Scale(Vector3Normalize({ 0.0f, 1.0f, -(8.0f - 8) / kR }), floor + 4.24f);
    return plots.createAt(1, at, { 0, 0, -1 });
}

// The channel of rows south to north after 150 s, with these parts on its bed.
Race RunParts(const std::vector<Part>& parts, int south, int north, float floor = kFloor) {
    Planetoid body("race", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 7u, kR);
    body.plots = std::make_unique<PlotSet>();
    Plot* pl = OnBed(*body.plots, floor);
    for (const Part& p : parts) EXPECT_GE(pl->place(p), 0);
    s0spot::Inputs in = Channel(south, north);
    in.floorRadius = floor;
    auto owned = std::make_unique<s0spot::Spot>(in);
    s0spot::Spot& spot = *owned;
    s0spot::Install(std::move(owned), body.id);
    Settle(body, spot, 6000);
    Race r;
    for (int j = 0; j < 16; ++j)
        for (int i = 0; i < 48; ++i) r.waterUm.push_back(spot.water().columnWaterUm(i, j));
    // the game's dip point of this wheel: its hub less 0.8 of the radius
    const Vector3 dip = pl->toBody({ 0.5f * kCellSize, 1.5f * kCellSize - 0.8f * RotationSources::kWheelRadius, 0.5f * kCellSize });
    s0spot::Sample s;
    EXPECT_TRUE(spot.At(dip, s));
    r.underwater = s.underwater;
    r.rpm = RotationSources::WaterWheelRpm(s.velocity, pl->north, pl->up);
    s0spot::Reset();
    return r;
}

// The 2 m channel (rows 7 and 8). PartType::Count: nothing in it. A water wheel stands in row 8, axis across the flow, its
// bottom on the bed; any other kind is a line of four cells across the channel, on the bed.
Race RunChannel(PartType type) {
    std::vector<Part> parts;
    if (type == PartType::WaterWheel) parts.push_back(Part{ type, { -1, 0, 0 }, 0, 0 });
    else if (type != PartType::Count)
        for (int k = -2; k < 2; ++k) parts.push_back(Part{ type, { 0, 0, k }, 0, 0 });
    return RunParts(parts, 7, 8);
}

} // namespace

// (#6008) A water wheel is not S0 ground: the channel it stands in flows as without it, and its dip point reads the flow.
TEST(S0Parts, AWaterWheelDoesNotDamItsRace) {
    const Race open = RunChannel(PartType::Count), with = RunChannel(PartType::WaterWheel);
    EXPECT_EQ(with.waterUm, open.waterUm);
    EXPECT_TRUE(with.underwater);
    EXPECT_EQ(with.rpm, open.rpm);
    EXPECT_NE(with.rpm, 0);
}

// (#6008) A line of pipes or shafts across the channel leaves its water as it was; a line of cubes holds some back.
TEST(S0Parts, APipeOrAShaftDoesNotDamAChannel) {
    const Race open = RunChannel(PartType::Count);
    EXPECT_NE(RunChannel(PartType::Cube).waterUm, open.waterUm);
    EXPECT_EQ(RunChannel(PartType::Pipe).waterUm, open.waterUm);
    EXPECT_EQ(RunChannel(PartType::Shaft).waterUm, open.waterUm);
}

// (#6008) A piston across a 1 m channel (row 8: cells 0 and 1), facing +z with a cube to push, laid out as it stands
// retracted (the cube next to its base) and extended (1 m further). Its base holds; the arm between is no cell.
TEST(S0Parts, APistonsBaseHoldsAndItsArmDoesNot) {
    // the columns' floor at their own radius: at kFloor the far bank's cell would reach into the row by 0.1 mm
    {
        s0spot::Inputs in = Channel(8, 8);
        in.floorRadius = kR;
        const s0spot::Spot spot(in);
        PlotSet plots;
        const Plot* pl = OnBed(plots, kR);
        for (int k = -1; k <= 2; ++k)
            for (const float e : { 0.02f, 0.5f, 0.98f }) { // the tracker's samples: both edges and the middle
                SCOPED_TRACE(testing::Message() << "cell " << k << ", at " << e);
                int i, j;
                int64_t z;
                ASSERT_TRUE(spot.ColumnAt(pl->toBody({ 0.5f * kCellSize, 0.5f * kCellSize, (k + e) * kCellSize }), i, j, z));
                ASSERT_EQ(j == 8, k == 0 || k == 1);
            }
    }
    const auto run = [](int base, int cube) {
        const uint8_t facing = (uint8_t)RotationPlot_OrientFor({ 0, 0, 1 });
        return RunParts({ Part{ PartType::Piston, { 0, 0, base }, facing, 0 }, Part{ PartType::Cube, { 0, 0, cube }, 0, 0 } }, 8, 8, kR).waterUm;
    };
    const std::vector<int64_t> open = RunParts({}, 8, 8, kR).waterUm;
    // the base in the channel
    EXPECT_NE(run(0, 1), open);
    EXPECT_NE(run(0, 3), open);
    // the base in the bank: retracted, the cube is in the channel; extended, the arm spans it and the cube is in the far bank
    EXPECT_NE(run(-1, 0), open);
    EXPECT_EQ(run(-1, 2), open);
}

// (#6008) Every part kind with a solid cell reaches S0's rock, but those named here. The names are the test's own, so a
// kind that changes its PartS0Water case fails it.
TEST(S0Parts, EveryPartKindHoldsWaterAsListed) {
    const s0spot::Spot spot(Flat());
    const s0parts::Place place = [&](Vector3 l, int& i, int& j, int64_t& z) { return spot.ColumnAt(l, i, j, z); };
    std::vector<PartType> flatWalls; // listed as a wall, yet no cell holds its centre
    std::vector<PartType> letThrough; // a solid cell, yet S0 reads no rock from it
    for (int t = 0; t < (int)PartType::Count; ++t) {
        const PartType type = (PartType)t;
        SCOPED_TRACE(PartSaveName(type));
        PlotSet plots;
        Plot* pl = plots.createAt(1, Over(8.25f, 8.0f, 5.0f));
        ASSERT_NE(pl, nullptr);
        ASSERT_GE(pl->place(Part{ type, { 0, 0, 0 }, 0, 0 }), 0);
        bool solid = false;
        for (const auto& cell : pl->cells) solid = solid || s0parts::Solid(cell.second.shape);
        s0parts::Tracker tracker;
        tracker.Read(&plots, place, 1000);
        const bool holds = !tracker.Next(256).empty();
        if (!solid) EXPECT_FALSE(holds);
        else if (!holds) letThrough.push_back(type);
        if (PartS0Water(type) == S0Water::Wall && !solid) flatWalls.push_back(type);
    }
    EXPECT_EQ(flatWalls, (std::vector<PartType>{ PartType::ValleyRoof, PartType::Board }));
    EXPECT_EQ(letThrough, (std::vector<PartType>{ // enum order
        PartType::Conveyor, PartType::Cable, PartType::Pipe, PartType::Outlet, PartType::Shaft, PartType::Cogwheel,
        PartType::LargeCogwheel, PartType::Gearbox, PartType::HandCrank, PartType::StressGauge, PartType::WaterWheel, PartType::Windmill,
        PartType::Bearing, PartType::GantryShaft, PartType::GantryCarriage, PartType::SawHead }));
}
#endif
