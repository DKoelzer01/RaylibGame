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
            if (PartS0Water(pl.parts[ref->second.part].type) == S0Water::Open) continue; // (#6008) no wall there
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
#include "rotationplot.h"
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
