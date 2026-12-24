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
} // namespace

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
    state.secs.erase(it);
}

void Tracker::Read(const PlotSet* plots, const Place& place, int maxCells) {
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
    dirty.clear();
    isDirty.clear();
}

} // namespace s0parts

#ifdef RAYLIBGAME_UNIT_TESTS
#include "rotationsources.h"
#include "s0spot.h"
#include "world.h"

#include <gtest/gtest.h>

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

// ---- (#6092, board 9362) roofed places at an angle ----
namespace {

// Blocks of 0.5 m turned by deg about (cx, cy) on flat ground 2 m up, 64 x 48 columns.
struct TiltSite {
    static constexpr int NX = 64, NY = 48, NZ = 14;
    static constexpr int64_t kBed = 2000000;
    struct Cell { double u, v; int64_t z0; };
    std::unique_ptr<swe::Hybrid> h;
    double deg, cx = 32.3, cy = 23.6;
    std::vector<Cell> cells;
    std::vector<uint8_t> in;                       // columns inside: the middle is, and no part stands there
    std::vector<std::vector<swe::SolidSpan>> whole; // as s0parts::Tracker::Column gives them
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
        whole.assign((size_t)NX * NY, {});
        for (const Cell& c : cells) {
            std::vector<size_t> got;
            for (int a = -1; a <= 1; ++a)
                for (int b = -1; b <= 1; ++b) {
                    double x, y;
                    toCols(c.u + 0.25 + a * 0.24, c.v + 0.25 + b * 0.24, x, y);
                    const size_t q = (size_t)std::floor(y) * NX + (size_t)std::floor(x);
                    if (std::find(got.begin(), got.end(), q) == got.end()) { got.push_back(q); whole[q].push_back({ c.z0, c.z0 + 500000 }); }
                }
        }
        in.assign((size_t)NX * NY, 0);
        for (size_t q = 0; q < whole.size(); ++q) {
            std::vector<swe::SolidSpan>& s = whole[q];
            std::sort(s.begin(), s.end(), [](const swe::SolidSpan& a, const swe::SolidSpan& b) { return a.z0Um < b.z0Um; });
            size_t n = 0;
            for (size_t k = 1; k < s.size(); ++k)
                if (s[k].z0Um <= s[n].z1Um + 10000) s[n].z1Um = std::max(s[n].z1Um, s[k].z1Um);
                else s[++n] = s[k];
            if (!s.empty()) s.resize(n + 1);
            double u, v;
            toWall(q % NX + 0.5, q / NX + 0.5, u, v);
            in[q] = u > u0 && u < u1 && v > v0 && v < v1 && !s.empty() && s[0].z0Um > kBed;
        }
    }
    std::vector<swe::ColumnRock> rock() const {
        std::vector<swe::ColumnRock> cols;
        for (size_t q = 0; q < whole.size(); ++q) {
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

TEST(S0Tilt, Premise) {
    auto send = [](TiltSite& s) { s.h->setColumns(s.rock()); };
    for (const double deg : { 0.0, 30.0 })
        for (const bool poured : { false, true }) {
            RunTilt(deg, false, 0, false, 1, poured, send);
            for (const double wide : { 2.0, 3.0 })
                for (const bool open : { false, true }) RunTilt(deg, true, wide, open, 1, poured, send);
        }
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
