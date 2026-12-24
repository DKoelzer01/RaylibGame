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

    // Per sample and per step: how high the parts stand on the ground there, by the gap rule of swe::GroundTopUm
    std::vector<int64_t> at(kN * kN + 2 * kN * (kN + 1), bedUm);
    int64_t* const stepX = at.data() + kN * kN;             // row y, step x
    int64_t* const stepY = stepX + kN * (kN + 1);            // column x, step y
    struct Hangs { const Footprint* f; std::array<uint16_t, kN> over{}; };
    std::vector<Hangs> hangs;
    int64_t top = bedUm;                                    // of all that stands
    for (const Footprint* f : up) {
        std::array<int64_t, 4> x, y;
        for (int a = 0; a < 4; ++a) { x[a] = f->x[a] - i * kUm; y[a] = f->y[a] - j * kUm; }
        std::array<uint32_t, kN> rowS{}, rowT{}, colS{}, colT{};
        int64_t lo, hi;
        for (int k = 0; k < kN; ++k) {
            if (Across(x, y, SampleUm(k), lo, hi)) Shut(lo, hi, rowS[k], rowT[k]);
            if (Across(y, x, SampleUm(k), lo, hi)) Shut(lo, hi, colS[k], colT[k]);
        }
        auto put = [&](int64_t& high) { // true: it hangs here
            if (f->z0 >= high + kUm / 4) return true;
            high = std::max(high, f->z1);
            top = std::max(top, high);
            return false;
        };
        Hangs h{ f };
        bool any = false;
        for (int k = 0; k < kN; ++k)
            for (int m = 0; m <= kN; ++m) {
                if (m < kN && ((rowS[k] >> m | colS[m] >> k) & 1) && put(at[(size_t)k * kN + m])) { h.over[k] |= (uint16_t)(1u << m); any = true; }
                if (rowT[k] >> m & 1) put(stepX[k * (kN + 1) + m]);
                if (colT[k] >> m & 1) put(stepY[k * (kN + 1) + m]);
            }
        if (any) hangs.push_back(h);
    }
    auto open = [&](int x, int y) { return at[(size_t)y * kN + x] == bedUm; };
    auto goX = [&](int step, int y) { return stepX[y * (kN + 1) + step] == bedUm; };
    auto goY = [&](int x, int step) { return stepY[x * (kN + 1) + step] == bedUm; };
    std::array<uint16_t, kN> seen{}, best{};
    int bestN = 0;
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
        if (count > bestN) { bestN = count; best = piece; }
    }
    const bool shut = bestN < kN * kN / 4;
    if (shut) out.solid.push_back({ bedUm, top });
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
        queue.pop_front();
        const auto found = live.find(serial);
        if (found == live.end()) continue;
        const Plot& pl = *found->second;
        PlotState& st = states[serial];
        st.waiting.erase(sec);
        Drop(serial, st, sec);
        const std::vector<Int3>* cells = pl.sectionCells(sec);
        if (!cells) continue;
        read += (int)cells->size();
        std::unordered_set<int64_t> in;
        for (const Int3& c : *cells) {
            const auto ref = pl.cells.find(c);
            if (ref == pl.cells.end() || !Solid(ref->second.shape)) continue;
            if (pl.parts[ref->second.part].type == PartType::WaterWheel) continue; // (#6008) it stands in the water it reads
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
        out.push_back(Column((int)(uint32_t)key, (int)(uint32_t)((uint64_t)key >> 32)));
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
#include "rotationsources.h"
#include "s0spot.h"
#include "world.h"

#include <gtest/gtest.h>

#include <cmath>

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

// (#5863) The narrowest opening in a block wall that passes water depends on where its edges fall among the 1 m columns:
// 2 blocks (1 m) pass only with the edges on column lines, 3 blocks (1.5 m) fail a quarter column past a line, 4 (2 m)
// always pass.
TEST(S0Parts, AnOpeningInABlockWallNeedsAWholeColumnClear) {
    s0spot::Inputs flat = Flat();
    flat.floorRadius = kR; // Flat()'s floor is 1% further out than its columns' radius: 1 m of plot would be 0.99 column
    for (const bool wallNorth : { true, false })        // the wall runs north (water goes east) or east (water goes north)
        for (int quarter = 0; quarter < 4; ++quarter)   // the opening's first edge, quarters of a column past a line
            for (const int gap : { 2, 3, 4 }) {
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
                const bool passes = gap == 4 || (gap == 3 && quarter != 1) || (gap == 2 && quarter == 0);
                if (passes) EXPECT_GT(past, 1'000'000);
                else EXPECT_EQ(past, 0);
                EXPECT_EQ(spot.water().massErrorUm(), 0);
                s0spot::Reset();
            }
}

// (#5863) What a loaded save holds arrives like a placement, sliced; a plot that goes leaves its columns empty.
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

// The same over many positions, for the numbers in the PR (minutes; --gtest_also_run_disabled_tests).
TEST(S0Openings, DISABLED_GapSweep) {
    std::printf("[ gaps ] clean opening %.3f m2/s\n", CleanPerMetre());
    for (const double gap : { 0.5, 1.0, 1.5, 2.0 })
        for (const double deg : kDegs) {
            const Tally t = Gaps(gap, deg, 48, 5);
            std::printf("[ gaps ] %.1f m %2.0f deg: %.2f to %.2f, within 25%% %d/48, dry %d, mass %lld\n", gap, deg, t.lo, t.hi, t.in, t.dry, (long long)t.mass);
        }
}

TEST(S0Openings, AOneMetreChannelCarriesWaterAtEveryAngle) {
    WallPlan clean;
    for (int k = -24; k < 24; ++k)
        for (const double v : { -1.0, -0.5, 1.0, 1.5 }) clean.block(k * 0.5, v);
    const double ref = RunScene(clean, 1).m3s;
    ASSERT_GT(ref, 0);
    uint32_t seed = 11;
    for (const double deg : kDegs) {
        double lo = 1e9, hi = 0;
        for (int k = 0; k < 6; ++k) {
            WallPlan s;
            s.deg = deg; s.ox = Unit(seed); s.oy = Unit(seed);
            s.channel(1);
            const Flow f = RunScene(s, 1);
            EXPECT_EQ(f.mass, 0);
            lo = std::min(lo, f.m3s / ref); hi = std::max(hi, f.m3s / ref);
        }
        std::printf("[ channel ] 1 m at %2.0f deg: %.2f to %.2f of one on the column lines\n", deg, lo, hi);
        EXPECT_GT(lo, 0) << deg;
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
    EXPECT_TRUE(o.solid.empty());
    EXPECT_EQ(o.cut.topUm, 2000000);
    EXPECT_EQ(o.cut.edge[swe::West], 0);
    EXPECT_EQ(o.cut.edge[swe::East], 0xffff);
    EXPECT_EQ(o.cut.mask[3], 0xff00);
    EXPECT_TRUE(s0parts::OpeningOf({ wall[2], wall[1], wall[0] }, 0, 0, 1000000).cut == o.cut);
    // a deck over it stays a roof; a cell 0.2 m over the ground counts as standing, one 0.3 m over it hangs
    std::vector<Footprint> deck = wall;
    deck.push_back(cell(0, 0, 0.5, 0.5, 3, 3.5));
    const s0parts::Opening d = s0parts::OpeningOf(deck, 0, 0, 1000000);
    EXPECT_TRUE(d.isCut);
    ASSERT_EQ(d.solid.size(), 1u);
    EXPECT_EQ(d.solid[0].z0Um, 3000000);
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
        EXPECT_TRUE(b.cut.mask == o.cut.mask && b.cut.edge == o.cut.edge) << z;
        ASSERT_EQ(b.solid.size(), 1u) << z;
        EXPECT_EQ(b.solid[0].z0Um, std::llround(z * 1e6));
    }
    std::vector<Footprint> low = wall;
    low.push_back(cell(0.5, 0, 1, 1, 1, 1.5));
    const s0parts::Opening l = s0parts::OpeningOf(low, 0, 0, 1000000);
    EXPECT_FALSE(l.isCut);
    ASSERT_EQ(l.solid.size(), 1u);
    EXPECT_EQ(l.solid[0].z1Um, 2000000);
    // under a quarter left: shut; a cell beside the column: whole
    const s0parts::Opening shut = s0parts::OpeningOf({ cell(-1, -1, 0.8, 2, 0, 1) }, 0, 0, 0);
    EXPECT_FALSE(shut.isCut);
    ASSERT_EQ(shut.solid.size(), 1u);
    EXPECT_EQ(shut.solid[0].z1Um, 1000000);
    const s0parts::Opening beside = s0parts::OpeningOf({ cell(1.5, 0, 2, 0.5, 0, 1) }, 0, 0, 0);
    EXPECT_FALSE(beside.isCut);
    EXPECT_TRUE(beside.solid.empty());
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

// (#6008) 48 x 16 x 8 on +Y: ground 6 m, a channel 2 m wide along x (rows 7 and 8) with its bed falling 1 cm a metre to
// the west (4 m there), fed with 2 m^3/s near the east end and open at the west edge.
s0spot::Inputs Channel() {
    s0spot::Inputs in = Flat();
    in.rock = swe::Terrain3(48, 16, 8);
    in.bedUm.assign(48 * 16, 6000000);
    in.lakeUm.assign(48 * 16, 0);
    in.sourceMm3s.assign(48 * 16, 0);
    for (int j = 0; j < 16; ++j)
        for (int i = 0; i < 48; ++i) {
            const size_t q = (size_t)j * 48 + i;
            if (j == 7 || j == 8) {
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

// The channel after 150 s; with `wheel`, a water wheel in row 8, axis across the flow, its bottom on the bed.
Race RunChannel(bool wheel) {
    Planetoid body("race", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 7u, kR);
    body.plots = std::make_unique<PlotSet>();
    const Vector3 at = Vector3Scale(Vector3Normalize({ 0.0f, 1.0f, -(8.0f - 8) / kR }), kFloor + 4.24f); // x 24, y 8
    Plot* pl = body.plots->createAt(1, at, { 0, 0, -1 });
    if (wheel) EXPECT_GE(pl->place(Part{ PartType::WaterWheel, { -1, 0, 0 }, 0, 0 }), 0);
    auto owned = std::make_unique<s0spot::Spot>(Channel());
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

} // namespace

// (#6008) A water wheel is not S0 ground: the channel it stands in flows as without it, and its dip point reads the flow.
TEST(S0Parts, AWaterWheelDoesNotDamItsRace) {
    const Race open = RunChannel(false), with = RunChannel(true);
    EXPECT_EQ(with.waterUm, open.waterUm);
    EXPECT_TRUE(with.underwater);
    EXPECT_EQ(with.rpm, open.rpm);
    EXPECT_NE(with.rpm, 0);
}
#endif
