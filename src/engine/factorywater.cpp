#include "factorywater.h"
#include "pipetanknet.h"
#include "s0spot.h"

#include <raymath.h>
#include <algorithm>
#include <cmath>

namespace factorywater {
namespace {
    static_assert(kNotS0 == s0spot::kNotS0 && kUmPerM3 == s0spot::kUmPerM3);

    // The um s0spot::Take would find within reachM of local, read from the live water (the snapshot Query reads is a tick
    // old). The same columns as s0spot::Spot::Take: keep the two alike.
    int64_t SpotHeld(const Planetoid& body, Vector3 local, float reachM) {
        if (s0spot::Take(body, local, reachM, 0) == kNotS0) return kNotS0; // moves nothing: whose point this is
        const s0spot::Inputs& in = s0spot::Active()->inputs();
        const swe::Hybrid& w = s0spot::Active()->water();
        const int nx = w.g.nx(), ny = w.g.ny();
        const float cellM = w.g.config().cellMm * 1e-3f, along = Vector3DotProduct(local, in.up);
        const float x = Vector3DotProduct(local, in.east) / along * in.radius / cellM + 0.5f * (float)nx;
        const float y = Vector3DotProduct(local, in.north) / along * in.radius / cellM + 0.5f * (float)ny;
        const float z = Vector3Length(local) - in.floorRadius, r = std::min(reachM / cellM, (float)(nx + ny));
        const int64_t lowUm = std::llround(((double)z - reachM) * 1e6), highUm = std::llround(((double)z + reachM) * 1e6);
        int64_t held = 0;
        for (int j = std::max(0, (int)(y - r - 1)); j <= std::min(ny - 1, (int)(y + r + 1)); ++j)
            for (int i = std::max(0, (int)(x - r - 1)); i <= std::min(nx - 1, (int)(x + r + 1)); ++i) {
                const float dx = (float)i + 0.5f - x, dy = (float)j + 0.5f - y;
                if (dx * dx + dy * dy <= r * r && w.bedUm(i, j) < highUm) held += w.columnWaterAboveUm(i, j, lowUm);
            }
        return held;
    }
    constexpr S0Side kSpot = { s0spot::Take, s0spot::Pour, SpotHeld };
    S0Side s0 = kSpot;
    // Taking back a short pour: all the depth, nearest first, so the column just poured into gives it back.
    constexpr float kUndoReachM = 1000.0f;
    int64_t Answer(int64_t r) { return r == kNotS0 || r >= 0 ? r : 0; }
}

void SetS0Side(const S0Side* side) { s0 = side ? *side : kSpot; }

int64_t Take(const Planetoid& body, Vector3 local, float reachM, int64_t wantUm) {
    return Answer(s0.take(body, local, reachM, wantUm));
}

int64_t Pour(const Planetoid& body, Vector3 local, int64_t um) { return Answer(s0.pour(body, local, um)); }

int64_t Scoop(const Planetoid& body, Vector3 local) {
    // Decided before taking: a short take could not go back where it came from (one column, maybe full or roofed).
    const int64_t held = s0.held(body, local, kBucketReachM);
    if (held == kNotS0) return kNotS0;
    return held < kUmPerM3 ? 0 : Take(body, local, kBucketReachM, kUmPerM3);
}

int64_t Tip(const Planetoid& body, Vector3 local) {
    const int64_t added = Pour(body, local, kUmPerM3);
    if (added == kNotS0 || added >= kUmPerM3) return added;
    if (added > 0) Take(body, local, kUndoReachM, added);
    return 0;
}

int64_t UmFromUnits(int64_t units, int64_t& carry) {
    const int64_t total = units * kPipeTankCellUnitMl + carry;
    carry = total % kPipeTankFillUnitsPerCell;
    return total / kPipeTankFillUnitsPerCell;
}

} // namespace factorywater

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <raymath.h>
#include "world.h"

namespace {
    int64_t columnUm = 0, pouredBackUm = 0; // the fake: one finite column
    int64_t FakeTake(const Planetoid&, Vector3, float, int64_t want) {
        const int64_t got = want < columnUm ? want : columnUm;
        columnUm -= got;
        return got;
    }
    int64_t roomUm = INT64_MAX;             // what pours can still add
    int64_t FakePour(const Planetoid&, Vector3, int64_t um) {
        const int64_t added = um < roomUm ? um : roomUm;
        roomUm -= added;
        columnUm += added;
        pouredBackUm += added;
        return added;
    }
    int64_t FakeHeld(const Planetoid&, Vector3, float) { return columnUm; }
    const factorywater::S0Side kFake = { FakeTake, FakePour, FakeHeld };
}

TEST(FactoryWater, NoSpotLeavesEveryPointToTheOldWater) { // (#5768)
    Planetoid body("stub", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 7u, 20.0f);
    factorywater::SetS0Side(nullptr);
    EXPECT_EQ(factorywater::Take(body, {}, 2.5f, 1000), factorywater::kNotS0);
    EXPECT_EQ(factorywater::Pour(body, {}, 1000), factorywater::kNotS0);
    EXPECT_EQ(factorywater::Scoop(body, {}), factorywater::kNotS0);
}

TEST(FactoryWater, ScoopTakesAWholeBucketElseNothing) { // (#5768)
    Planetoid body("scoop", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 7u, 20.0f);
    factorywater::SetS0Side(&kFake);
    pouredBackUm = 0; // by any pour
    columnUm = 1'700'000;
    EXPECT_EQ(factorywater::Scoop(body, {}), 1'000'000);
    EXPECT_EQ(columnUm, 700'000);
    EXPECT_EQ(factorywater::Scoop(body, {}), 0); // a part bucket: not touched
    EXPECT_EQ(columnUm, 700'000);
    EXPECT_EQ(pouredBackUm, 0);
    columnUm = 0;
    EXPECT_EQ(factorywater::Scoop(body, {}), 0); // dry
    factorywater::SetS0Side(nullptr);
}

TEST(FactoryWater, TipPoursAWholeBucketElseNothing) { // (#5768)
    Planetoid body("tip", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 7u, 20.0f);
    factorywater::SetS0Side(&kFake);
    columnUm = 0;
    roomUm = 1'700'000;
    EXPECT_EQ(factorywater::Tip(body, {}), 1'000'000);
    EXPECT_EQ(factorywater::Tip(body, {}), 0); // room for a part only: taken back
    EXPECT_EQ(columnUm, 1'000'000);
    roomUm = 0;
    EXPECT_EQ(factorywater::Tip(body, {}), 0); // no room
    EXPECT_EQ(columnUm, 1'000'000);
    roomUm = INT64_MAX;
    factorywater::SetS0Side(nullptr);
    EXPECT_EQ(factorywater::Tip(body, {}), factorywater::kNotS0);
}

TEST(FactoryWater, UnitsToUmKeepsTheRemainder) { // (#5768)
    int64_t carry = 0, um = 0;
    for (int i = 0; i < 255; ++i) um += factorywater::UmFromUnits(1, carry);
    EXPECT_EQ(um, 15625);
    EXPECT_EQ(carry, 0);
    EXPECT_EQ(factorywater::UmFromUnits(8160, carry), 500'000); // one water unit of a pump
}

TEST(FactoryWater, BucketOnTheRealSpotConservesWater) { // (#5768)
    constexpr float kR = 60000.0f, kFloor = 60600.0f;
    s0spot::Inputs in; // 16 x 16 x 8 on +Y, flat dry ground 5 m over the floor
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
    for (int k = 5; k < 8; ++k) in.rock.set(8, 12, k, true); // rock to the box's top: takes no water
    const auto over = [&](int i, int j, float z) { // z m above the floor, over the middle of column (i, j)
        return Vector3Scale(Vector3Normalize({ (i + 0.5f - 8) / kR, 1.0f, -(j + 0.5f - 8) / kR }), kFloor + z);
    };
    Planetoid body("spot", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 7u, kR);
    factorywater::SetS0Side(nullptr);
    s0spot::Install(std::make_unique<s0spot::Spot>(in), body.id);
    const swe::Hybrid& w = s0spot::Active()->water();
    const int64_t dry = w.totalUm(), m3 = factorywater::kUmPerM3;
    const Vector3 a = over(3, 3, 6.0f), b = over(12, 12, 5.2f);
    for (int i = 0; i < 3; ++i) EXPECT_EQ(factorywater::Tip(body, a), m3);
    EXPECT_EQ(factorywater::Tip(body, a), 0) << "full to the box's top";
    EXPECT_EQ(factorywater::Scoop(body, a), m3);
    EXPECT_EQ(s0spot::Pour(body, a, m3 / 2), m3 / 2);
    EXPECT_EQ(factorywater::Tip(body, a), 0) << "room for half a bucket: taken back";
    EXPECT_EQ(w.columnWaterUm(3, 3), 2 * m3 + m3 / 2);
    EXPECT_EQ(s0spot::Pour(body, b, 400'000), 400'000);
    EXPECT_EQ(s0spot::Pour(body, over(13, 12, 5.2f), 300'000), 300'000);
    EXPECT_EQ(factorywater::Scoop(body, b), 0) << "a puddle and a wet neighbour, short of a bucket";
    EXPECT_EQ(w.columnWaterUm(12, 12), 400'000);
    EXPECT_EQ(w.columnWaterUm(13, 12), 300'000);
    const Vector3 full = over(8, 12, 5.2f);
    EXPECT_EQ(s0spot::Pour(body, full, m3), 0);
    EXPECT_EQ(s0spot::Pour(body, over(9, 12, 5.2f), 300'000), 300'000);
    EXPECT_EQ(factorywater::Scoop(body, full), 0) << "over a full column, a short neighbour";
    EXPECT_EQ(w.columnWaterUm(8, 12), 0);
    EXPECT_EQ(w.columnWaterUm(9, 12), 300'000);
    EXPECT_EQ(w.totalUm(), dry + 2 * m3 + m3 / 2 + 1'000'000);
    EXPECT_EQ(s0spot::Pour(body, over(13, 12, 5.2f), 300'000), 300'000);
    EXPECT_EQ(factorywater::Scoop(body, b), m3) << "enough across the columns in reach";
    EXPECT_EQ(w.columnWaterUm(12, 12) + w.columnWaterUm(13, 12), 0);
    EXPECT_EQ(w.totalUm(), dry + 2 * m3 + m3 / 2 + 300'000);
    EXPECT_EQ(w.massErrorUm(), 0);
    s0spot::Reset();
}
#endif
