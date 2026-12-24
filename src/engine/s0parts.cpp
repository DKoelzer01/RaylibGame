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

Vector3 Over(float x, float y, float z) { // column coordinates, m above the floor
    return Vector3Scale(Vector3Normalize({ (x - 8) / kR, 1.0f, -(y - 8) / kR }), kFloor + z);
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

namespace {

// (#6008) 48 x 16 x 8 on +Y: ground 6 m, a channel `width` m wide along x with its bed falling 1 cm a metre to the west
// (4.00 m there), fed with 2 m^3/s at the east end and open at the west edge.
s0spot::Inputs Channel(int width) {
    s0spot::Inputs in = Flat();
    in.rock = swe::Terrain3(48, 16, 8);
    in.bedUm.assign(48 * 16, 6000000);
    in.lakeUm.assign(48 * 16, 0);
    in.sourceMm3s.assign(48 * 16, 0);
    for (int j = 0; j < 16; ++j)
        for (int i = 0; i < 48; ++i) {
            const size_t q = (size_t)j * 48 + i;
            if (j >= 9 - width && j < 9) {
                in.bedUm[q] = 4000000 + 10000 * i;
                if (i == 45) in.sourceMm3s[q] = 2000000000 / width;
            }
            for (int k = 0; k < (int)(in.bedUm[q] / 1000000); ++k) in.rock.set(i, j, k, true);
        }
    in.edge[swe::West] = swe::Edge::ManningOutflow;
    in.edgeSlopeE6[swe::West] = 10000;
    return in;
}

// A wheel in the channel's column row 8, at x = 23..25, its axis across the flow, its bottom on the bed.
void RunChannel(int width, bool wheel) {
    Planetoid body("race", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 7u, kR);
    body.plots = std::make_unique<PlotSet>();
    const auto at = [](float x, float y, float z) {
        return Vector3Scale(Vector3Normalize({ (x - 24) / kR, 1.0f, -(y - 8) / kR }), kFloor + z);
    };
    Plot* pl = body.plots->createAt(1, at(24.0f, 8.25f - 0.25f, 4.24f), { 0, 0, -1 });
    ASSERT_NE(pl, nullptr);
    if (wheel) ASSERT_GE(pl->place(Part{ PartType::WaterWheel, { -1, 0, 0 }, 0, 0 }), 0);
    auto owned = std::make_unique<s0spot::Spot>(Channel(width));
    s0spot::Spot& spot = *owned;
    s0spot::Install(std::move(owned), body.id);
    Settle(body, spot, 6000);
    const swe::Hybrid& w = spot.water();
    printf("width %d m, %s\n", width, wheel ? "WHEEL" : "no wheel");
    for (const int i : { 36, 28, 25, 24, 23, 22, 16 })
        for (int j = 9 - width; j < 9; ++j) {
            const s0snap::Column& c = spot.snapshot().at(i, j);
            printf("  x %2d row %d: bed %.3f m, depth %.3f m, speed west %.3f m/s\n", i, j, c.bedM, c.depthM, -c.velX);
        }
    // the game's dip point of this wheel: its hub (cell 1, 1) less 0.8 of the radius
    const Vector3 dip = pl->toBody({ 0.5f * kCellSize, 1.5f * kCellSize - 0.75f * 0.8f, 0.5f * kCellSize });
    s0spot::Sample s;
    ASSERT_TRUE(spot.At(dip, s));
    printf("  dip point: height %.3f, bed %.3f, surface %.3f, underwater %d, velocity x %.3f, RPM %d\n", s.heightM, s.bedM,
           s.surfM, (int)s.underwater, s.velocity.x,
           RotationSources::WaterWheelRpm(s.velocity, pl->north, pl->up));
    s0spot::Reset();
}

} // namespace

TEST(S0Parts, ProbeWheelInAChannel) {
    for (const int width : { 2, 4 })
        for (const bool wheel : { false, true }) RunChannel(width, wheel);
}

// (#6008) which part kinds are S0 ground (and the old water's solid: the same test)
TEST(S0Parts, ProbeWhichPartsAreSolid) {
    for (int t = 0; t < (int)PartType::Count; ++t) {
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(Part{ (PartType)t, { 0, 0, 0 }, 0, 0 }, fp);
        int solid = 0;
        for (const auto& c : fp) solid += s0parts::Solid(c.second);
        printf("part %s: %d of %d cells solid\n", PartName((PartType)t), solid, (int)fp.size());
    }
}
#endif
