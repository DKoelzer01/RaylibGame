#include "factorywater.h"
#include "pipetanknet.h"

namespace factorywater {
namespace {
    int64_t StubTake(const Planetoid&, Vector3, float, int64_t) { return kNotS0; }
    int64_t StubPour(const Planetoid&, Vector3, int64_t) { return kNotS0; }
    constexpr S0Side kStub = { StubTake, StubPour };
    S0Side s0 = kStub;
    int64_t Answer(int64_t r) { return r == kNotS0 || r >= 0 ? r : 0; }
}

void SetS0Side(const S0Side* side) { s0 = side ? *side : kStub; }

int64_t Take(const Planetoid& body, Vector3 local, float reachM, int64_t wantUm) {
    return Answer(s0.take(body, local, reachM, wantUm));
}

int64_t Pour(const Planetoid& body, Vector3 local, int64_t um) { return Answer(s0.pour(body, local, um)); }

int64_t Scoop(const Planetoid& body, Vector3 local) {
    const int64_t got = Take(body, local, kBucketReachM, kUmPerM3);
    if (got == kNotS0 || got >= kUmPerM3 / 2) return got;
    if (got > 0) Pour(body, local, got);
    return 0;
}

int64_t Tip(const Planetoid& body, Vector3 local) {
    const int64_t added = Pour(body, local, kUmPerM3);
    if (added == kNotS0 || added >= kUmPerM3 / 2) return added;
    if (added > 0) Take(body, local, kBucketReachM, added);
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
    const factorywater::S0Side kFake = { FakeTake, FakePour };
}

TEST(FactoryWater, StubLeavesEveryPointToTheOldWater) { // (#5768)
    Planetoid body("stub", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 7u, 20.0f);
    factorywater::SetS0Side(nullptr);
    EXPECT_EQ(factorywater::Take(body, {}, 2.5f, 1000), factorywater::kNotS0);
    EXPECT_EQ(factorywater::Pour(body, {}, 1000), factorywater::kNotS0);
    EXPECT_EQ(factorywater::Scoop(body, {}), factorywater::kNotS0);
}

TEST(FactoryWater, ScoopTakesHalfABucketOrMoreElseNothing) { // (#5768)
    Planetoid body("scoop", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 7u, 20.0f);
    factorywater::SetS0Side(&kFake);
    pouredBackUm = 0;
    columnUm = 1'700'000;
    EXPECT_EQ(factorywater::Scoop(body, {}), 1'000'000);
    EXPECT_EQ(columnUm, 700'000);
    EXPECT_EQ(factorywater::Scoop(body, {}), 700'000); // a part bucket, over half
    EXPECT_EQ(columnUm, 0);
    EXPECT_EQ(factorywater::Scoop(body, {}), 0); // dry
    columnUm = 499'999;
    EXPECT_EQ(factorywater::Scoop(body, {}), 0); // under half: put back
    EXPECT_EQ(columnUm, 499'999);
    EXPECT_EQ(pouredBackUm, 499'999);
    factorywater::SetS0Side(nullptr);
}

TEST(FactoryWater, TipPoursHalfABucketOrMoreElseNothing) { // (#5768)
    Planetoid body("tip", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 7u, 20.0f);
    factorywater::SetS0Side(&kFake);
    columnUm = 0;
    roomUm = 1'700'000;
    EXPECT_EQ(factorywater::Tip(body, {}), 1'000'000);
    EXPECT_EQ(factorywater::Tip(body, {}), 700'000); // a part bucket, over half
    EXPECT_EQ(factorywater::Tip(body, {}), 0);       // no room
    EXPECT_EQ(columnUm, 1'700'000);
    roomUm = 499'999;
    EXPECT_EQ(factorywater::Tip(body, {}), 0); // under half: taken back
    EXPECT_EQ(columnUm, 1'700'000);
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
#endif
