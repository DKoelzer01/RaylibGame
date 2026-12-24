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

#ifdef RAYLIBGAME_UNIT_TESTS
// (#5863, board 9106) throwaway measurements on wip/9106-dam, not for merge.
#include <cstdio>
namespace {
namespace m9106 {

constexpr int kNx = 64, kNy = 16, kNz = 14;
constexpr float kWallX = 40.0f; // the wall's middle, column coordinates

s0spot::Inputs Ground5(bool box) {
    s0spot::Inputs in = Flat();
    in.floorRadius = kR;
    in.rock = swe::Terrain3(kNx, kNy, kNz);
    in.bedUm.assign(kNx * kNy, 5000000);
    in.lakeUm.assign(kNx * kNy, 0);
    in.sourceMm3s.assign(kNx * kNy, 0);
    for (int j = 0; j < kNy; ++j)
        for (int i = 0; i < kNx; ++i)
            for (int k = 0; k < 5; ++k) in.rock.set(i, j, k, true);
    in.edge[swe::East] = swe::Edge::FreeOutflow;
    in.tier.plainIn2D = true;
    if (!box) in.tier.maxCells3 = 1;
    return in;
}

Vector3 At(float x, float y, float z) { return Vector3Scale(Vector3Normalize({ (x - kNx / 2) / kR, 1.0f, -(y - kNy / 2) / kR }), kR + z); }

struct Dam {
    Planetoid body{ "w9106", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 7u, kR };
    Plot* pl = nullptr;
    s0spot::Spot* spot = nullptr;
    std::vector<std::pair<int, int>> parts; // (part, cell along the wall)
    float th = 0;
    // a wall `high` m, `deg` off the column lines, across the whole width, its middle at (kWallX, 8)
    Dam(s0spot::Inputs in, float deg, float high) {
        th = deg * DEG2RAD;
        body.plots = std::make_unique<PlotSet>();
        pl = body.plots->createAt(1, At(kWallX, 8.0f, 5.0f), { std::sin(th), 0.0f, -std::cos(th) });
        const Vector3 along{ std::sin(th), 0.0f, -std::cos(th) }; // column +y turned toward +x
        const bool alongX = std::fabs(Vector3DotProduct(pl->east, along)) > std::fabs(Vector3DotProduct(pl->north, along));
        const float sg = Vector3DotProduct(alongX ? pl->east : pl->north, along) > 0 ? 1.0f : -1.0f;
        const int half = (int)std::ceil((8.0f / std::cos(th) + 2.0f) / kCellSize);
        for (int a = -half; a < half; ++a) {
            const int c = sg > 0 ? a : -a - 1;
            for (int y = -1; y < (int)std::lround(high / kCellSize); ++y) {
                const int p = pl->place(Part{ PartType::Cube, alongX ? Int3{ c, y, 0 } : Int3{ 0, y, c }, 0, 0 });
                if (p >= 0) parts.push_back({ p, a });
            }
        }
        auto owned = std::make_unique<s0spot::Spot>(std::move(in));
        spot = owned.get();
        s0spot::Install(std::move(owned), body.id);
        for (int t = 0; t < 80; ++t) Tick();
    }
    ~Dam() { s0spot::Reset(); }
    void Tick() { s0spot::SendParts(body); spot->Tick(); }
    float WallAt(int j) const { return kWallX + ((float)j + 0.5f - 8.0f) * std::tan(th); }
    double Level(int i, int j) const { return (spot->water().bedUm(i, j) + spot->water().columnWaterUm(i, j)) * 1e-6; }
    double Bed(int i, int j) const { return spot->water().bedUm(i, j) * 1e-6; }
    void Fill(double level) { // upstream of the wall, to this height over the floor
        for (int j = 0; j < kNy; ++j)
            for (int i = 0; (float)i + 0.5f < WallAt(j) - 0.3f; ++i) {
                const int64_t um = (int64_t)std::llround(level * 1e6) - spot->water().bedUm(i, j) - spot->water().columnWaterUm(i, j);
                if (um > 0) s0spot::Pour(body, At((float)i + 0.5f, (float)j + 0.5f, (float)level + 0.3f), um);
            }
    }
    double Volume(bool upstream) const {
        double um = 0;
        for (int j = 0; j < kNy; ++j)
            for (int i = 0; i < kNx; ++i)
                if (((float)i + 0.5f < WallAt(j)) == upstream) um += (double)spot->water().columnWaterUm(i, j);
        return um * 1e-6;
    }
    double PoolLevel() const { // 6 to 10 columns upstream of the wall's line
        double s = 0; int n = 0;
        for (int j = 4; j < 12; ++j)
            for (int d = 6; d < 10; ++d) { s += Level((int)(WallAt(j)) - d, j); ++n; }
        return s / n;
    }
    // the highest bed of the wall's columns, per row: the least and most of it
    void Crest(double& lo, double& hi) const {
        lo = 1e9; hi = 0;
        for (int j = 0; j < kNy; ++j) {
            double top = 0;
            for (int i = (int)WallAt(j) - 2; i <= (int)WallAt(j) + 2; ++i) top = std::max(top, Bed(i, j));
            lo = std::min(lo, top); hi = std::max(hi, top);
        }
    }
};

} // namespace m9106
} // namespace

TEST(S0Dam9106, Weir) {
    using namespace m9106;
    for (const float high : { 4.5f, 4.9f })
    for (const bool box : { true, false })
        for (const float deg : { 0.0f, 30.0f, 45.0f })
            for (const double head : { 0.1, 0.3, 0.5 }) {
                if (high > 4.6f && (deg != 0.0f || head != 0.3)) continue;
                const double width = 16.0 / std::cos(deg * DEG2RAD), q = 1.7 * width * std::pow(head, 1.5);
                s0spot::Inputs in = Ground5(box);
                for (int j = 0; j < kNy; ++j) in.sourceMm3s[(size_t)j * kNx] = (int64_t)(q / kNy * 1e9);
                Dam d(std::move(in), deg, high);
                double lo, hi;
                d.Crest(lo, hi);
                d.Fill(5.0 + high + head);
                double before = 0, maxBox = 0;
                for (int t = 0; t < 4800; ++t) {
                    d.Tick();
                    if (t == 4000) before = d.PoolLevel();
                }
                const double level = d.PoolLevel(), h = level - (5.0 + high);
                double boxCols = 0;
                for (int j = 0; j < kNy; ++j) boxCols += d.spot->water().boxAt((int)d.WallAt(j), j) >= 0;
                std::printf("D9106 weir wall %.2f box %d deg %2.0f q %.2f m3/s (head law %.2f): crest bed %.3f..%.3f (true %.3f), "
                            "head over the true top %.3f m (20 s drift %+.3f), flow/law %.2f, over the solver crest %.3f, wall rows in 3D %.0f/16\n",
                            high, (int)box, deg, q, head, lo, hi, 5.0 + high, h, level - before, h > 0 ? q / (1.7 * width * std::pow(h, 1.5)) : -1.0,
                            level - hi, boxCols);
                std::printf("D9106   across row 8 from 4 before the wall to 3 past:");
                for (int i = (int)kWallX - 4; i <= (int)kWallX + 3; ++i)
                    std::printf(" [bed %.2f lvl %.2f %s]", d.Bed(i, 8) - 5.0, d.Level(i, 8) - 5.0, d.spot->water().boxAt(i, 8) >= 0 ? "3D" : "2D");
                std::printf("\n");
            }
}

TEST(S0Dam9106, Sill) {
    using namespace m9106;
    for (const bool box : { true, false })
        for (const float deg : { 0.0f, 30.0f })
            for (const double head : { 0.005, 0.03, 0.1 }) {
                Dam d(Ground5(box), deg, 4.5f);
                d.Fill(9.5 + head);
                const double up = d.Volume(true);
                for (int t = 0; t < 1600; ++t) d.Tick();
                std::printf("D9106 sill box %d deg %2.0f head %.3f: %.3f m3 passed in 40 s (upstream held %.1f m3), pool now %.3f over the top\n",
                            (int)box, deg, head, up - d.Volume(true), up, d.PoolLevel() - 9.5);
            }
}

TEST(S0Dam9106, Breach) {
    using namespace m9106;
    for (const bool box : { true, false })
        for (const float deg : { 0.0f, 30.0f })
            for (const int blocks : { 8, 2 }) {
                Dam d(Ground5(box), deg, 6.0f);
                d.Fill(5.0 + 4.75);
                for (int t = 0; t < 400; ++t) d.Tick();
                for (const auto& [p, a] : d.parts)
                    if (a >= -blocks / 2 && a < blocks / 2) d.pl->remove(p);
                double last = d.Volume(true);
                std::printf("D9106 breach box %d deg %2.0f gap %d blocks: pool %.2f deep, %.0f m3 upstream\n", (int)box, deg, blocks,
                            d.PoolLevel() - 5.0, last);
                for (int t = 1; t <= 400; ++t) {
                    d.Tick();
                    if (t % 20) continue;
                    const double v = d.Volume(true), q = (last - v) / 0.5, h = d.PoolLevel() - 5.0;
                    last = v;
                    if (t == 20 || t == 40 || t % 80 == 0) {
                        std::printf("D9106   t %4.1f s  pool %.2f  flow %.1f m3/s  (1.7 w h^1.5 with w %.1f m: %.1f)\n", t * 0.025, h, q,
                                    blocks * 0.5, 1.7 * blocks * 0.5 * std::pow(h, 1.5));
                        for (const int j : { 6, 7, 8, 9 }) {
                            const int w = (int)d.WallAt(j);
                            std::printf("D9106     row %d, wall column %d, -5..+4 bed/depth/box:", j, w);
                            for (int i = w - 5; i <= w + 4; ++i)
                                std::printf(" %.2f/%.2f/%c", d.Bed(i, j) - 5.0, d.Level(i, j) - d.Bed(i, j), d.spot->water().boxAt(i, j) >= 0 ? '3' : '2');
                            std::printf("\n");
                        }
                    }
                }
            }
}
#endif
