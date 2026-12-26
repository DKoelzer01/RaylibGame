// (#5854) Three S0 cases with no test before: a leak through a hole below the waterline, a second pour stacked on a first, and
// a pour on a 1:2 slope.
#ifdef RAYLIBGAME_UNIT_TESTS
#include "plots.h"
#include "s0parts.h"
#include "s0spot.h"
#include "world.h"

#include <gtest/gtest.h>
#include <raymath.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <functional>

namespace {

constexpr float kRadius = 60000.0f;
constexpr float kBox = 60600.0f; // the box floor's distance from the body's centre

// nx x ny columns, nz m high, the box floor at the columns' own radius (1 m of plot is 1 column).
s0spot::Inputs Box(int nx, int ny, int nz, const std::function<int64_t(int)>& bedUm) {
    s0spot::Inputs in;
    in.radius = kRadius;
    in.floorRadius = kRadius;
    in.east = { 1, 0, 0 }; in.north = { 0, 0, -1 }; in.up = { 0, 1, 0 };
    in.rock = swe::Terrain3(nx, ny, nz);
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) in.bedUm.push_back(bedUm(i));
    in.lakeUm.assign((size_t)nx * ny, 0);
    in.sourceMm3s.assign((size_t)nx * ny, 0);
    return in;
}

Vector3 Over(const s0spot::Inputs& in, float x, float y, float z) { // column coordinates, m above the floor
    return Vector3Scale(Vector3Normalize({ (x - 0.5f * in.rock.nx) / kRadius, 1.0f, -(y - 0.5f * in.rock.ny) / kRadius }), in.floorRadius + z);
}

// A spot with a plot of 0.5 m blocks on flat ground, installed as the world's spot so that the parts reach the water.
struct Built {
    Planetoid body{ "s0cases", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 7u, kBox };
    s0spot::Spot* spot = nullptr;
    int blocks = 0;

    // want(x, y, z): the block whose middle is there (columns, columns, m above the ground) is placed.
    // offX, offY: m the blocks stand past the column lines. type: a Panel is half a block thick.
    Built(s0spot::Inputs in, float ground, const std::function<bool(float, float, float)>& want, float offX = 0, float offY = 0,
          PartType type = PartType::Cube) {
        body.plots = std::make_unique<PlotSet>();
        Plot* pl = body.plots->createAt(1, Over(in, 8.0f + offX, 8.0f + offY, ground));
        auto owned = std::make_unique<s0spot::Spot>(std::move(in));
        spot = owned.get();
        s0spot::Install(std::move(owned), body.id);
        if (!pl) return;
        for (int a = -40; a < 40; ++a)
            for (int b = -40; b < 40; ++b)
                for (int h = 0; h < 8; ++h) {
                    const Vector3 mid = pl->toBody({ (a + 0.5f) * kCellSize, (h + 0.5f) * kCellSize, (b + 0.5f) * kCellSize });
                    int64_t x = 0, y = 0, z = 0;
                    if (!spot->PointAt(mid, x, y, z) || !want(x * 1e-6f, y * 1e-6f, z * 1e-6f - ground)) continue;
                    // half-metre blocks on the half-metre lines: their middles are a quarter off a line
                    EXPECT_NEAR(std::fabs(std::remainder(x * 1e-6 - offX, 0.5)), 0.25, 0.01);
                    EXPECT_NEAR(std::fabs(std::remainder(y * 1e-6 - offY, 0.5)), 0.25, 0.01);
                    if (pl->place(Part{ type, { a, h, b }, 0, 0 }) >= 0) ++blocks;
                }
        Run(80); // the parts arrive, 8 columns a call
    }
    ~Built() { s0spot::Reset(); }
    void Run(int ticks) {
        for (int t = 0; t < ticks; ++t) {
            s0spot::SendParts(body);
            spot->Tick();
        }
    }
    const swe::Hybrid& water() const { return spot->water(); }
};

// ---- a hole through a wall, under the waterline ----

// The pool is columns 0..7 (8 x 16 m), the wall starts at x = 8, east of it an open edge. The hole is 1 m wide
// (y 8 to 9), its sill 0.5 m over the ground. Orifice law: Q = 0.6 A sqrt(2 g h), h the level over the hole's middle.
// law: the flow against the orifice law over the first 20 s; else: where the level comes to rest.
void Leak(float holeM, bool law, float off = 0) { // off: Built's, the wall and its hole with it
    constexpr float kGround = 2.0f, kSill = 0.5f, kWide = 1.0f, kStart = 2.5f;
    s0spot::Inputs in = Box(16, 16, 8, [](int) { return int64_t{ 2'000'000 }; });
    in.edge[swe::East] = swe::Edge::FreeOutflow;
    Built b(std::move(in), kGround, [&](float x, float y, float z) {
        if (x < 8.0f + off || x >= 8.5f + off || y < -1.0f || y >= 17.0f || z >= 3.5f) return false;
        return !(y >= 8.0f + off && y < 8.0f + off + kWide && z >= kSill && z < kSill + holeM);
    }, off, off);
    ASSERT_GT(b.blocks, 200);
    int64_t poured = 0;
    for (int j = 0; j < 16; ++j)
        for (int i = 0; i < 8; ++i)
            poured += b.spot->Pour(Over(b.spot->inputs(), i + 0.5f, j + 0.5f, kGround + 3.0f), (int64_t)(kStart * 1e6f));
    ASSERT_EQ(poured, 128 * (int64_t)(kStart * 1e6f));

    auto pool = [&] { // m3
        int64_t um = 0;
        for (int j = 0; j < 16; ++j)
            for (int i = 0; i < 8; ++i) um += b.water().columnWaterUm(i, j);
        return um * 1e-6;
    };
    auto level = [&] { // over the ground, m: columns 0..3, away from the hole
        int64_t um = 0;
        for (int j = 0; j < 16; ++j)
            for (int i = 0; i < 4; ++i) um += b.water().columnWaterUm(i, j);
        return um * 1e-6 / 64;
    };

    // Flow against the law, 1 s samples from 2 s to 20 s.
    b.Run(80);
    double was = pool(), lvl = level(), sum = 0, lo = 1e9, hi = -1e9;
    constexpr int kSamples = 18;
    for (int k = 0; k < kSamples; ++k) {
        b.Run(40);
        const double now = pool(), next = level();
        const double head = 0.5 * (lvl + next) - (kSill + 0.5 * holeM);
        const double r = (was - now) / (0.6 * kWide * holeM * std::sqrt(2 * 9.81 * head));
        sum += r; lo = std::min(lo, r); hi = std::max(hi, r);
        was = now; lvl = next;
    }
    const double mean = sum / kSamples;
    std::printf("[ leak ] hole %.1f x %.1f m: flow / orifice law mean %.3f (samples %.3f to %.3f), level at 20 s %.3f m, boxes %d\n",
                kWide, holeM, mean, lo, hi, lvl, b.water().boxCount());
    if (law) {
        EXPECT_GE(mean, 0.4);
        EXPECT_LE(mean, 1.6);
        return;
    }

    // The level at rest: up to 900 s more, until it falls under 1 mm in 30 s.
    int seconds = 20;
    for (; seconds < 920; seconds += 30) {
        const double before = level();
        b.Run(1200);
        if (before - level() < 0.001) break;
    }
    const double rest = level();
    std::printf("[ leak ]   at %d s: level %.3f m over the ground (sill %.2f), pool %.2f of %.2f m3, mass error %lld um\n",
                seconds, rest, kSill, pool(), poured * 1e-6, (long long)b.water().massErrorUm());

    EXPECT_GE(rest, kSill - 0.02);
    EXPECT_LE(rest, kSill + 0.10);
    EXPECT_EQ(b.water().massErrorUm(), 0);
    EXPECT_LE(b.water().totalUm(), poured);
}

} // namespace

TEST(S0Cases, ALeakThroughALowHoleStopsAtItsSill) { Leak(0.5f, false); }
TEST(S0Cases, ALeakThroughATallHoleStopsAtItsSill) { Leak(1.0f, false); }
// (#5854) 0.48 of the law through the 0.5 m hole, 1.35 through the 1 m one, both on the column lines.
TEST(S0Cases, ALowHoleLeaksByTheOrificeLaw) { Leak(0.5f, true); }
TEST(S0Cases, ATallHoleLeaksByTheOrificeLaw) { Leak(1.0f, true); }
// (#6298) The same 1 x 1 m hole with the wall and the hole a quarter metre off the column lines.
TEST(S0Cases, Issue6298TallHoleOffTheColumnLinesLeaks) { Leak(1.0f, true, 0.25f); }

// ---- (#6298) openings against where the wall and the opening fall on the column lines ----

// The Leak box. The wall is columns' x in [8 + across, ...), the opening y in [8 + along, ...) from sill to top (m over the
// ground; top 99: open to the sky; wide 0: no opening). Water stands `start` m deep. sill > 0 and top < 99: orifice law, else
// broad-crested weir Q = 1.705 b h^1.5 over the sill.
struct Opening {
    const char* name;
    float wide, sill, top, start;
};

// 0.25 m walls are Panels: S0 takes a part cell's whole square, so they stand as 0.5 m ones.
constexpr float kThick[] = { 0.25f, 0.5f, 1.0f };
constexpr float kOffsets[][2] = { { 0, 0 }, { 0, 0.25f }, { 0, 0.5f }, { 0, 0.75f }, { 0.25f, 0 }, { 0.5f, 0 }, { 0.75f, 0 }, { 0.25f, 0.25f } };

// band: 0.4 to 1.6 of the law, or for no opening nothing past the wall; else printed only. rest: and the level of a notch comes
// to rest within 5 cm of its sill.
void Openings(const Opening& o, bool band, bool rest = false) {
    constexpr float kGround = 2.0f;
    for (const float thick : kThick)
        for (const auto& off : kOffsets) {
            const float across = off[0], along = off[1];
            SCOPED_TRACE(testing::Message() << o.name << ", wall " << thick << " m, across " << across << ", along " << along);
            s0spot::Inputs in = Box(16, 16, 8, [](int) { return int64_t{ 2'000'000 }; });
            in.edge[swe::East] = swe::Edge::FreeOutflow;
            const float x0 = 8.0f + across, y0 = 8.0f + along;
            Built b(std::move(in), kGround, [&](float x, float y, float z) {
                if (x < x0 || x >= x0 + std::max(thick, 0.5f) || y < -1.0f || y >= 17.0f || z >= 3.5f) return false;
                return !(y >= y0 && y < y0 + o.wide && z >= o.sill && z < o.top);
            }, across, along, thick < 0.5f ? PartType::Panel : PartType::Cube);
            ASSERT_GT(b.blocks, 200);
            int64_t poured = 0;
            for (int j = 0; j < 16; ++j)
                for (int i = 0; i < 8; ++i)
                    poured += b.spot->Pour(Over(b.spot->inputs(), i + 0.5f, j + 0.5f, kGround + 3.0f), (int64_t)(o.start * 1e6f));
            ASSERT_EQ(poured, 128 * (int64_t)(o.start * 1e6f));
            auto um = [&](int columns) { // in columns 0 .. columns - 1
                int64_t sum = 0;
                for (int j = 0; j < 16; ++j)
                    for (int i = 0; i < columns; ++i) sum += b.water().columnWaterUm(i, j);
                return sum;
            };
            auto level = [&] { return um(4) * 1e-6 / 64; };
            b.Run(80);
            const bool orifice = o.sill > 0 && o.top < 99;
            const int samples = orifice ? 18 : 8; // 1 s each, from 2 s
            double was = um(8) * 1e-6, lvl = level(), ratio = 0;
            for (int k = 0; k < samples; ++k) {
                b.Run(40);
                const double now = um(8) * 1e-6, next = level(), mid = 0.5 * (lvl + next);
                const double head = orifice ? mid - 0.5 * (o.sill + o.top) : mid - o.sill;
                const double law = orifice ? 0.6 * o.wide * (o.top - o.sill) * std::sqrt(2 * 9.81 * std::max(head, 1e-3))
                                           : 1.705 * o.wide * std::pow(std::max(head, 1e-3), 1.5);
                if (o.wide > 0) ratio += (was - now) / law / samples;
                was = now; lvl = next;
            }
            const int64_t past = poured - um(10);
            // Until the level falls under 1 mm a minute, 50 min at most: a weir at 0.4 of the law is then 2 cm over its sill, after
            // some 40 min (at 5 mm a minute it is still 6 cm over).
            double restAt = o.sill;
            for (int minute = 0; rest && minute < 50; ++minute) {
                const double before = level();
                b.Run(2400);
                restAt = level();
                if (before - restAt < 0.001) break;
            }
            std::printf("[ open ] %-14s wall %.2f across %.2f along %.2f: flow / law %.3f, past %.2f m3, level %.3f m (sill %.2f)\n",
                        o.name, thick, across, along, ratio, past * 1e-6, level(), o.sill);
            if (o.wide == 0) {
                EXPECT_EQ(past, 0);
            } else if (band) {
                EXPECT_GT(past, 0);
                EXPECT_GE(ratio, 0.4);
                EXPECT_LE(ratio, 1.6);
            }
            if (rest) EXPECT_NEAR(restAt, o.sill, 0.05);
            EXPECT_EQ(b.water().massErrorUm(), 0);
        }
}

// The 1 m notch of sill 0.5 m, its wall 30 degrees to the columns: the box's east and north are turned, the plot is not.
void TurnedNotch(bool closed) {
    constexpr float kGround = 2.0f, kSill = 0.5f;
    const float cs = std::cos(30 * DEG2RAD), sn = std::sin(30 * DEG2RAD);
    s0spot::Inputs in = Box(16, 16, 8, [](int) { return int64_t{ 2'000'000 }; });
    in.east = { cs, 0, -sn };
    in.north = { -sn, 0, -cs };
    in.edge[swe::East] = swe::Edge::FreeOutflow;
    const Vector3 east = in.east, north = in.north;
    auto over = [&](float x, float y, float z) {
        const Vector3 d = Vector3Add(Vector3Scale(east, (x - 8) / kRadius), Vector3Scale(north, (y - 8) / kRadius));
        return Vector3Scale(Vector3Normalize(Vector3Add({ 0, 1, 0 }, d)), kRadius + z);
    };
    auto across = [](Vector3 p) { return p.x / Vector3Length(p) * kRadius; }; // m from the wall's near face, in the plot
    Planetoid body{ "s0turn", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 7u, kBox };
    body.plots = std::make_unique<PlotSet>();
    Plot* pl = body.plots->createAt(1, { 0, kRadius + kGround, 0 });
    auto owned = std::make_unique<s0spot::Spot>(std::move(in));
    s0spot::Spot* spot = owned.get();
    s0spot::Install(std::move(owned), body.id);
    struct Uninstall {
        ~Uninstall() { s0spot::Reset(); }
    } uninstall;
    ASSERT_NE(pl, nullptr);
    int blocks = 0;
    for (int a = -40; a < 40; ++a)
        for (int b = -40; b < 40; ++b)
            for (int h = 0; h < 7; ++h) {
                const Vector3 mid = pl->toBody({ (a + 0.5f) * kCellSize, (h + 0.5f) * kCellSize, (b + 0.5f) * kCellSize });
                const float u = across(mid), v = -mid.z / Vector3Length(mid) * kRadius, z = Vector3Length(mid) - kRadius - kGround;
                if (u < 0 || u >= 0.5f || std::fabs(v) > 14 || z >= 3.5f || (!closed && v >= 0 && v < 1 && z >= kSill)) continue;
                if (pl->place(Part{ PartType::Cube, { a, h, b }, 0, 0 }) >= 0) ++blocks;
            }
    ASSERT_GT(blocks, 200);
    auto run = [&](int ticks) { for (int t = 0; t < ticks; ++t) { s0spot::SendParts(body); spot->Tick(); } };
    run(80);
    int64_t poured = 0, columns = 0;
    for (int j = 0; j < 16; ++j)
        for (int i = 0; i < 16; ++i)
            if (across(over(i + 0.5f, j + 0.5f, 0)) < -0.75f) {
                poured += spot->Pour(over(i + 0.5f, j + 0.5f, kGround + 3.0f), 2'500'000);
                ++columns;
            }
    ASSERT_EQ(poured, columns * 2'500'000);
    const swe::Hybrid& w = spot->water();
    auto sum = [&](float lo, float hi, int& n) { // the columns with their middle in [lo, hi) across
        int64_t um = 0;
        for (int j = 0; j < 16; ++j)
            for (int i = 0; i < 16; ++i)
                if (const float u = across(over(i + 0.5f, j + 0.5f, 0)); u >= lo && u < hi) { um += w.columnWaterUm(i, j); ++n; }
        return um;
    };
    auto level = [&] { int n = 0; const int64_t um = sum(-6, -2, n); return um * 1e-6 / n; };
    auto past = [&] { int n = 0; return poured - sum(-100, 1.5f, n); };
    run(80);
    double was = past() * 1e-6, lvl = level(), ratio = 0;
    for (int k = 0; k < 8; ++k) {
        run(40);
        const double now = past() * 1e-6, next = level();
        ratio += (now - was) / (1.705 * std::pow(std::max(0.5 * (lvl + next) - kSill, 1e-3), 1.5)) / 8;
        was = now; lvl = next;
    }
    std::printf("[ open ] 30 degrees %s: flow / law %.3f, past %.2f of %.2f m3\n", closed ? "closed" : "notch 1 m", closed ? 0.0 : ratio,
                past() * 1e-6, poured * 1e-6);
    if (closed) EXPECT_EQ(past(), 0);
    else EXPECT_GE(ratio, 0.05); // the mark is only that it flows; a leak by rounding does not reach this
    EXPECT_EQ(w.massErrorUm(), 0);
}

// (#6298) Openings in walls against the column lines. The 2 m door with a lintel passes about half off the lines (a part roof
// makes the tile 3D, whole columns).
TEST(S0Cases, Issue6298NotchOneMetre) { Openings({ "notch 1 m", 1, 0.5f, 99, 2.5f }, true, true); }
TEST(S0Cases, Issue6298NotchTwoMetres) { Openings({ "notch 2 m", 2, 0.5f, 99, 2.5f }, true, true); }
TEST(S0Cases, Issue6298HoleOneByOne) { Openings({ "hole 1x1 m", 1, 0.5f, 1.5f, 2.5f }, true); }
TEST(S0Cases, Issue6298DoorOneMetre) { Openings({ "door 1 m", 1, 0, 99, 2.5f }, true); }
TEST(S0Cases, Issue6298DoorTwoMetres) { Openings({ "door 2 m", 2, 0, 99, 2.5f }, true); }
TEST(S0Cases, Issue6298LintelDoorOneMetre) { Openings({ "lintel 1 m", 1, 0, 2.0f, 1.5f }, true); }
TEST(S0Cases, Issue6298LintelDoorTwoMetres) { Openings({ "lintel 2 m", 2, 0, 2.0f, 1.5f }, true); }
TEST(S0Cases, Issue6298ClosedWalls) { Openings({ "closed", 0, 0, 0, 2.5f }, true); }
TEST(S0Cases, DISABLED_Issue6298UnderOneMetreReportOnly) {
    Openings({ "notch 0.5 m", 0.5f, 0.5f, 99, 2.5f }, false);
    Openings({ "hole 0.5x0.5", 0.5f, 0.5f, 1.0f, 2.5f }, false);
    Openings({ "door 0.5 m", 0.5f, 0, 99, 2.5f }, false);
}
TEST(S0Cases, Issue6298NotchAtThirtyDegrees) {
    TurnedNotch(false);
    TurnedNotch(true);
}

// ---- (#6298) floors, steps, a low wall, and a wall edited against water ----

int64_t East(const Built& b, int from) { // um in columns from .. 15
    int64_t um = 0;
    for (int j = 0; j < 16; ++j)
        for (int i = from; i < 16; ++i) um += b.water().columnWaterUm(i, j);
    return um;
}

void PourWest(Built& b, float m) { // m of water on columns 0 .. 7
    for (int j = 0; j < 16; ++j)
        for (int i = 0; i < 8; ++i)
            ASSERT_EQ(b.spot->Pour(Over(b.spot->inputs(), i + 0.5f, j + 0.5f, 5.0f), (int64_t)(m * 1e6f)), (int64_t)(m * 1e6f));
}

// A wall across the box, its near face at x0 = 8 + off[0]. want: what stands, from x0 and y0 = 8 + off[1].
// m of water west of it for 30 s; past: whether any of it gets to columns 10 and on.
void Held(const char* name, const std::function<bool(float, float, float)>& want, float m, bool past) {
    for (const auto& off : kOffsets) {
        SCOPED_TRACE(testing::Message() << name << ", across " << off[0] << ", along " << off[1] << ", water " << m);
        const float x0 = 8.0f + off[0], y0 = 8.0f + off[1];
        Built b(Box(16, 16, 8, [](int) { return int64_t{ 2'000'000 }; }), 2.0f,
                [&](float x, float y, float z) { return y >= -1.0f && y < 17.0f && want(x - x0, y - y0, z); }, off[0], off[1]);
        ASSERT_GT(b.blocks, 30);
        PourWest(b, m);
        b.Run(1200);
        if (past) EXPECT_GT(East(b, 10), 100'000);
        else EXPECT_EQ(East(b, 10), 0);
        EXPECT_EQ(b.water().totalUm() + b.water().g.ledger().evaporated, 128 * (int64_t)(m * 1e6f)); // a film may dry (#6220)
        EXPECT_EQ(b.water().massErrorUm(), 0);
    }
}

bool Wall3(float x, float z) { return x >= 0 && x < 0.5f && z < 3.0f; }

TEST(S0Cases, AFloorSlabAgainstAWallLeaksNothing) {
    Held("slab behind", [](float x, float, float z) { return Wall3(x, z) || (x >= 0.5f && x < 1.5f && z < 0.5f); }, 2.5f, false);
    Held("slab before", [](float x, float, float z) { return Wall3(x, z) || (x >= -1.0f && x < 0 && z < 0.5f); }, 2.5f, false);
    Held("steps behind", [](float x, float, float z) {
        return Wall3(x, z) || (x >= 0.5f && x < 1.0f && z < 1.0f) || (x >= 1.0f && x < 1.5f && z < 0.5f);
    }, 2.5f, false);
}

// A wall 1 m thick with a door of 1 m, stairs of 0.5 and 1 m in it: under their top nothing passes, over it water does.
TEST(S0Cases, StairsInADoorwayLeakNothing) {
    auto stairs = [](float x, float y, float z) {
        if (x < 0 || x >= 1.0f) return false;
        if (y >= 0 && y < 1.0f) return z < (x < 0.5f ? 0.5f : 1.0f);
        return z < 3.0f;
    };
    Held("stairs", stairs, 0.8f, false);
    Held("stairs", stairs, 2.5f, true);
}

TEST(S0Cases, AHalfMetreWallHolds40CmAndOverflowsAt80Cm) {
    auto low = [](float x, float, float z) { return x >= 0 && x < 0.5f && z < 0.5f; };
    Held("low wall", low, 0.4f, false);
    Held("low wall", low, 0.8f, true);
}

// A notch of 1 m with a sill of 0.5 m cut into a wall that holds water, then closed again.
TEST(S0Cases, ANotchCutAndClosedAgainstWaterKeepsItsMass) {
    for (const auto& off : kOffsets) {
        SCOPED_TRACE(testing::Message() << "across " << off[0] << ", along " << off[1]);
        const float x0 = 8.0f + off[0], y0 = 8.0f + off[1];
        Built b(Box(16, 16, 8, [](int) { return int64_t{ 2'000'000 }; }), 2.0f, [&](float x, float y, float z) {
            return x >= x0 && x < x0 + 0.5f && y >= -1.0f && y < 17.0f && z < 3.0f;
        }, off[0], off[1]);
        PourWest(b, 2.0f);
        b.Run(400);
        ASSERT_EQ(East(b, 10), 0);
        const int64_t had = b.water().totalUm();
        Plot& pl = *b.body.plots->plots[0];
        std::vector<std::pair<Int3, int>> cut; // cell, part
        for (const auto& [c, ref] : pl.cells) {
            int64_t x = 0, y = 0, z = 0;
            ASSERT_TRUE(b.spot->PointAt(pl.toBody({ (c.x + 0.5f) * kCellSize, (c.y + 0.5f) * kCellSize, (c.z + 0.5f) * kCellSize }), x, y, z));
            if (y * 1e-6f >= y0 && y * 1e-6f < y0 + 1.0f && z * 1e-6f - 2.0f >= 0.5f) cut.push_back({ c, ref.part });
        }
        ASSERT_EQ(cut.size(), 2u * 5u);
        for (const auto& [c, part] : cut) ASSERT_TRUE(pl.remove(part));
        b.Run(400);
        EXPECT_GT(East(b, 10), 1'000'000);
        EXPECT_EQ(b.water().totalUm(), had);
        for (const auto& [c, part] : cut) ASSERT_GE(pl.place(Part{ PartType::Cube, c, 0, 0 }), 0);
        b.Run(1600);
        EXPECT_EQ(b.water().totalUm(), had);
        EXPECT_EQ(b.water().massErrorUm(), 0);
        int64_t west = 0;
        for (int j = 0; j < 16; ++j)
            for (int i = 0; i < 8; ++i) west += b.water().columnWaterUm(i, j);
        EXPECT_GT(west / 128 - East(b, 10) / 96, 300'000) << "the closed wall holds the two levels apart";
    }
}

// Two 3 m3 pours into a pen 4 x 4 m inside (columns 6..9), its walls 1 m thick and 1 m high: the second raises the level by
// volume / area, 187.5 mm.
TEST(S0Cases, ASecondPourStacksOnTheFirst) {
    constexpr float kGround = 2.0f;
    Built b(Box(16, 16, 8, [](int) { return int64_t{ 2'000'000 }; }), kGround, [](float x, float y, float z) {
        const bool outer = x >= 5 && x < 11 && y >= 5 && y < 11, inner = x >= 6 && x < 10 && y >= 6 && y < 10;
        return outer && !inner && z < 1.0f;
    });
    ASSERT_EQ(b.blocks, 160);
    ASSERT_EQ(b.water().totalUm(), 0);
    double levels[2] = {};
    for (int body = 0; body < 2; ++body) {
        for (int k = 0; k < 6; ++k) {
            ASSERT_EQ(b.spot->Pour(Over(b.spot->inputs(), 7.5f, 7.5f, kGround + 0.8f), 500'000), 500'000);
            b.Run(40);
        }
        b.Run(1200);
        int64_t in = 0, lo = INT64_MAX, hi = 0;
        for (int j = 6; j < 10; ++j)
            for (int i = 6; i < 10; ++i) {
                const int64_t d = b.water().columnWaterUm(i, j);
                in += d; lo = std::min(lo, d); hi = std::max(hi, d);
            }
        levels[body] = in / 16.0 * 1e-6;
        std::printf("[ stack ] after pour %d: level %.4f m (columns %.4f to %.4f), in the pen %.6f m3, total %.6f m3\n",
                    body + 1, levels[body], lo * 1e-6, hi * 1e-6, in * 1e-6, b.water().totalUm() * 1e-6);
        EXPECT_EQ(in, (body + 1) * 3'000'000);
        EXPECT_EQ(b.water().totalUm(), (body + 1) * 3'000'000);
        EXPECT_EQ(b.water().massErrorUm(), 0);
        if (body == 1) EXPECT_LE(hi - lo, 50'000); // um: no heap left. The first pour still sloshes here (57 mm)
    }
    EXPECT_NEAR(levels[1] - levels[0], 3.0 / 16.0, 0.005);
    for (int later = 30; later <= 90; later += 30) { // how still it gets: printed only
        b.Run(1200);
        int64_t lo = INT64_MAX, hi = 0;
        for (int j = 6; j < 10; ++j)
            for (int i = 6; i < 10; ++i) {
                const int64_t d = b.water().columnWaterUm(i, j);
                lo = std::min(lo, d); hi = std::max(hi, d);
            }
        std::printf("[ stack ]   %d s later: highest column over lowest %.1f mm\n", later, (hi - lo) * 1e-3);
    }
}

// 2 m3 poured on a 1:2 slope: a flat foot at 2 m (columns 0..11), then 0.5 m up per column to 12 m.
// collects: 65% of it is at the foot after 120 s (73% measured, 90% by 420 s). 0.19 m3 had dried as a thin film by 520 s:
// that is the puddle rule of #6220, so run this case again when it lands.
static void Slope(bool collects) {
    constexpr int kNx = 32, kNy = 16, kFoot = 12, kAt = 24;
    auto bed = [](int i) { return int64_t{ 2'000'000 } + 500'000 * std::max(0, i - (kFoot - 1)); };
    s0spot::Spot spot(Box(kNx, kNy, 16, bed));
    int64_t poured = 0, deepest = 0, above = 0;
    int fastest = 0, atFoot = -1;
    for (int t = 0; t < 4800; ++t) { // 120 s
        if (t > 0 && t % 800 == 0) { // every 20 s: what each column of the pour's row and all rows together hold, L
            int64_t sum[kNx] = {};
            for (int j = 0; j < kNy; ++j)
                for (int i = 0; i < kNx; ++i) sum[i] += spot.water().columnWaterUm(i, j);
            std::printf("[ slope ] %3d s, L per column 0..%d:", t / 40, kAt + 1);
            for (int i = 0; i <= kAt + 1; ++i) std::printf(" %lld", (long long)(sum[i] / 1000));
            std::printf("\n");
        }
        if (t < 320 && t % 40 == 0)
            poured += spot.Pour(Over(spot.inputs(), kAt + 0.5f, 8.5f, bed(kAt) * 1e-6f + 0.3f), 250'000);
        spot.Tick();
        const swe::Hybrid& w = spot.water();
        for (int j = 0; j < kNy; ++j)
            for (int i = 0; i < kNx; ++i) {
                const int64_t d = w.columnWaterUm(i, j);
                ASSERT_GE(d, 0) << i << ", " << j << " at tick " << t;
                ASSERT_LE(d, poured) << i << ", " << j << " at tick " << t;
                deepest = std::max(deepest, d);
                if (i > kAt) above = std::max(above, d);
                if (i < kFoot && d > 0 && atFoot < 0) atFoot = t;
                if (w.boxAt(i, j) < 0) fastest = std::max(fastest, w.g.speedMmS(i, j));
            }
    }
    const swe::Hybrid& w = spot.water();
    int64_t foot = 0;
    for (int j = 0; j < kNy; ++j)
        for (int i = 0; i < kFoot; ++i) foot += w.columnWaterUm(i, j);
    int64_t dried = w.g.ledger().evaporated;
    std::printf("[ slope ] poured %.3f m3: foot wet after %.2f s, at 120 s %.3f m3 at the foot, %.3f m3 still on the slope, %.3f m3 dried; "
                "deepest %.3f m, fastest 2D column %.2f m/s, above the pour %lld um, boxes %d\n",
                poured * 1e-6, atFoot * 0.025, foot * 1e-6, (w.totalUm() - foot) * 1e-6, dried * 1e-6, deepest * 1e-6,
                fastest * 1e-3, (long long)above, w.boxCount());
    EXPECT_EQ(poured, 2'000'000);
    if (collects) {
        EXPECT_GE(foot, poured * 65 / 100);
        return;
    }
    EXPECT_GE(atFoot, 0);
    EXPECT_GT(foot, poured / 2);
    EXPECT_EQ(above, 0);
    EXPECT_LT(fastest, 20000); // the solver's cap on a face's speed
    EXPECT_EQ(w.totalUm() + dried, poured);
    EXPECT_EQ(w.massErrorUm(), 0);
}

TEST(S0Cases, WaterOnAOneInTwoSlopeRunsDownAndNeverUp) { Slope(false); }
// (#5854) The rest creeps down after the 120 s.
TEST(S0Cases, WaterOnAOneInTwoSlopeCollectsAtTheFoot) { Slope(true); }
#endif
