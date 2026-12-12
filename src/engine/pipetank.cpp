#include "pipetank.h"

#include <algorithm>

bool PipeTank_MixOk(int fluidA, int fluidB) {
    return fluidA == kPipeTankEmpty || fluidB == kPipeTankEmpty || fluidA == fluidB;
}

bool PipeTank_Join(PipeTank& a, const PipeTank& b) {
    if (!PipeTank_MixOk(a.fluid, b.fluid)) return false; // mixed fluids are refused at build time (#3682)
    if (a.fluid == kPipeTankEmpty) a.fluid = b.fluid;    // an empty network takes the incoming kind
    a.amount += b.amount;
    a.capacity += b.capacity;
    return true;
}

bool PipeTank_Split(const PipeTank& t, const std::vector<int64_t>& weights, std::vector<PipeTank>& out) {
    out.clear();
    if (weights.empty()) return false;
    int64_t sumW = 0;
    for (const int64_t w : weights) {
        if (w < 0) return false;
        sumW += w;
    }
    if (sumW == 0) return false;

    out.resize(weights.size());
    for (size_t i = 0; i < weights.size(); i++) {
        out[i].fluid = t.fluid;
        out[i].amount = t.amount * weights[i] / sumW;
        out[i].capacity = t.capacity * weights[i] / sumW;
    }

    // The shares must sum to t.amount exactly (#3682 zero drift): the floors below the parts, then one ml each from the
    // first parts on while the remainder lasts. The capacity splits the same way.
    int64_t remA = t.amount;
    for (size_t i = 0; i < out.size(); i++) remA -= out[i].amount;
    int64_t remC = t.capacity;
    for (size_t i = 0; i < out.size(); i++) remC -= out[i].capacity;
    size_t i = 0;
    while (remA > 0) { out[i].amount++; remA--; i = (i + 1) % out.size(); }
    i = 0;
    while (remC > 0) { out[i].capacity++; remC--; i = (i + 1) % out.size(); }
    return true;
}

// Moves up to want ml from side A to side B (each: kind, amount, capacity), clamped by A's amount and B's free
// capacity; an empty B takes A's kind; mixed kinds move nothing. Integer, same tick (#3682).
static int64_t PipeTank_Exchange(int& fa, int64_t& aa, int64_t ca, int& fb, int64_t& ab, int64_t cb, int64_t want) {
    if (want <= 0 || !PipeTank_MixOk(fa, fb)) return 0;
    int64_t freeB = cb - ab;
    if (freeB < 0) freeB = 0;
    int64_t moved = std::min(want, std::min(aa, freeB));
    if (moved <= 0) return 0;
    aa -= moved;
    ab += moved;
    if (fb == kPipeTankEmpty) fb = fa;
    return moved;
}

int64_t PipeTank_Pump(PipeTank& from, PipeTank& to, int64_t want, PipeTankLedger* ledger) {
    int64_t moved = PipeTank_Exchange(from.fluid, from.amount, from.capacity, to.fluid, to.amount, to.capacity, want);
    if (moved > 0 && ledger) ledger->pumped += moved; // (#1885 pattern) cause "pumped"
    return moved;
}

int64_t PipeTank_FillFromSource(PipeTank& to, int fluid, int64_t want) {
    // Generated sources are the only infinite ones (#3682): they fill up to want ml, clamped by free capacity, and
    // never mix kinds. Not a ledger cause: a source fill is not an exchange between tanks.
    if (want <= 0 || !PipeTank_MixOk(to.fluid, fluid)) return 0;
    int64_t freeCap = to.capacity - to.amount;
    if (freeCap < 0) freeCap = 0;
    int64_t moved = std::min(want, freeCap);
    if (moved <= 0) return 0;
    to.amount += moved;
    if (to.fluid == kPipeTankEmpty) to.fluid = fluid;
    return moved;
}

int64_t PipeTank_Scoop(PipeTank& tank, PipeTankBucket& bucket, int64_t want, PipeTankLedger* ledger) {
    int64_t moved = PipeTank_Exchange(tank.fluid, tank.amount, tank.capacity, bucket.fluid, bucket.amount, bucket.capacity, want);
    if (moved > 0 && ledger) ledger->bucket += moved; // (#1885 pattern) cause "bucket"
    return moved;
}

int64_t PipeTank_Pour(PipeTank& tank, PipeTankBucket& bucket, int64_t want, PipeTankLedger* ledger) {
    int64_t moved = PipeTank_Exchange(bucket.fluid, bucket.amount, bucket.capacity, tank.fluid, tank.amount, tank.capacity, want);
    if (moved > 0 && ledger) ledger->bucket += moved; // (#1885 pattern) cause "bucket"
    return moved;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"

namespace {
PipeTank PT(int fluid, int64_t amount, int64_t capacity) {
    PipeTank t;
    t.fluid = fluid;
    t.amount = amount;
    t.capacity = capacity;
    return t;
}
} // namespace

TEST(PipeTank, MixOkPermitsEmptyAndSameKind) {
    EXPECT_TRUE(PipeTank_MixOk(kPipeTankEmpty, 0));
    EXPECT_TRUE(PipeTank_MixOk(0, kPipeTankEmpty));
    EXPECT_TRUE(PipeTank_MixOk(0, 0));
    EXPECT_TRUE(PipeTank_MixOk(kPipeTankEmpty, kPipeTankEmpty));
    EXPECT_FALSE(PipeTank_MixOk(0, 1));
    EXPECT_FALSE(PipeTank_MixOk(1, 0));
}

TEST(PipeTank, JoinSumsAmountAndCapacity) {
    PipeTank a = PT(0, 3000, 5000);
    const PipeTank b = PT(0, 2000, 3000);
    EXPECT_TRUE(PipeTank_Join(a, b));
    EXPECT_EQ(a.fluid, 0);
    EXPECT_EQ(a.amount, 5000);
    EXPECT_EQ(a.capacity, 8000);
    EXPECT_EQ(b.fluid, 0);
    EXPECT_EQ(b.amount, 2000);
    EXPECT_EQ(b.capacity, 3000);
}

TEST(PipeTank, JoinEmptyTakesTheOtherKind) {
    PipeTank a = PT(kPipeTankEmpty, 0, 1000);
    const PipeTank b = PT(0, 500, 2000);
    EXPECT_TRUE(PipeTank_Join(a, b));
    EXPECT_EQ(a.fluid, 0);
    EXPECT_EQ(a.amount, 500);
    EXPECT_EQ(a.capacity, 3000);
}

TEST(PipeTank, JoinRefusesMixedFluids) {
    PipeTank a = PT(0, 100, 1000);
    const PipeTank b = PT(1, 200, 1000);
    EXPECT_FALSE(PipeTank_Join(a, b));
    EXPECT_EQ(a.fluid, 0);
    EXPECT_EQ(a.amount, 100);
    EXPECT_EQ(a.capacity, 1000);
    EXPECT_EQ(b.fluid, 1);
    EXPECT_EQ(b.amount, 200);
    EXPECT_EQ(b.capacity, 1000);
}

TEST(PipeTank, PumpMovesClampsAndLedgers) {
    PipeTankLedger ledger;
    PipeTank from = PT(0, 1000, 4000);
    PipeTank to = PT(kPipeTankEmpty, 0, 4000);
    EXPECT_EQ(PipeTank_Pump(from, to, 2500, &ledger), 1000);
    EXPECT_EQ(from.amount, 0);
    EXPECT_EQ(to.fluid, 0);
    EXPECT_EQ(to.amount, 1000);
    EXPECT_EQ(to.capacity, 4000);
    EXPECT_EQ(ledger.pumped, 1000);
    EXPECT_EQ(PipeTank_Pump(from, to, 500, &ledger), 0);
    EXPECT_EQ(ledger.pumped, 1000);
    from.amount = 3000;
    EXPECT_EQ(PipeTank_Pump(from, to, 50000, &ledger), 3000);
    EXPECT_EQ(to.amount, 4000);
    EXPECT_EQ(to.capacity, 4000);
    EXPECT_EQ(ledger.pumped, 4000);
}

TEST(PipeTank, PumpRefusesMixedKinds) {
    PipeTankLedger ledger;
    PipeTank from = PT(0, 100, 1000);
    PipeTank to = PT(1, 0, 1000);
    EXPECT_EQ(PipeTank_Pump(from, to, 100, &ledger), 0);
    EXPECT_EQ(from.amount, 100);
    EXPECT_EQ(to.amount, 0);
    EXPECT_EQ(to.fluid, 1);
    EXPECT_EQ(ledger.pumped, 0);
}

TEST(PipeTank, SourceFillsToCapacityOnly) {
    PipeTank to = PT(kPipeTankEmpty, 0, 2500);
    EXPECT_EQ(PipeTank_FillFromSource(to, 0, 10000), 2500);
    EXPECT_EQ(to.fluid, 0);
    EXPECT_EQ(to.amount, 2500);
    EXPECT_EQ(to.capacity, 2500);
    EXPECT_EQ(PipeTank_FillFromSource(to, 0, 10000), 0);
    PipeTank t2 = PT(1, 0, 100);
    EXPECT_EQ(PipeTank_FillFromSource(t2, 0, 50), 0);
    EXPECT_EQ(t2.fluid, 1);
    EXPECT_EQ(t2.amount, 0);
    EXPECT_EQ(t2.capacity, 100);
}

TEST(PipeTank, ScoopAndPourMoveExactlyAndLedger) {
    PipeTankLedger ledger;
    PipeTank tank = PT(0, 1000000, 4000000);
    PipeTankBucket bucket;
    bucket.fluid = kPipeTankEmpty;
    bucket.amount = 0;
    bucket.capacity = kPipeTankBucketMl;
    EXPECT_EQ(PipeTank_Scoop(tank, bucket, 400000, &ledger), 400000);
    EXPECT_EQ(bucket.fluid, 0);
    EXPECT_EQ(bucket.amount, 400000);
    EXPECT_EQ(bucket.capacity, kPipeTankBucketMl);
    EXPECT_EQ(tank.amount, 600000);
    EXPECT_EQ(ledger.bucket, 400000);
    EXPECT_EQ(PipeTank_Scoop(tank, bucket, 400000, &ledger), 400000);
    EXPECT_EQ(bucket.amount, 800000);
    EXPECT_EQ(tank.amount, 200000);
    EXPECT_EQ(ledger.bucket, 800000);
    EXPECT_EQ(PipeTank_Pour(tank, bucket, 1000000, &ledger), 800000);
    EXPECT_EQ(bucket.amount, 0);
    EXPECT_EQ(tank.amount, 1000000);
    EXPECT_EQ(ledger.bucket, 1600000);
}

TEST(PipeTank, BucketRefusesMixedKinds) {
    PipeTankLedger ledger;
    PipeTank tank = PT(0, 500, 1000);
    PipeTankBucket bucket;
    bucket.fluid = 1;
    bucket.amount = 200;
    bucket.capacity = kPipeTankBucketMl;
    EXPECT_EQ(PipeTank_Scoop(tank, bucket, 100, &ledger), 0);
    EXPECT_EQ(PipeTank_Pour(tank, bucket, 100, &ledger), 0);
    EXPECT_EQ(tank.amount, 500);
    EXPECT_EQ(bucket.amount, 200);
    EXPECT_EQ(ledger.bucket, 0);
}

TEST(PipeTank, SplitApportionsRemainderToLowestIndexes) {
    const PipeTank t = PT(0, 10, 100);
    const std::vector<int64_t> weights = {1, 1, 1};
    std::vector<PipeTank> out;
    EXPECT_TRUE(PipeTank_Split(t, weights, out));
    ASSERT_EQ(out.size(), 3u);
    // Remainders of the even floor splits go one ml each to the lowest-index parts (#3682 zero drift).
    EXPECT_EQ(out[0].amount, 4);
    EXPECT_EQ(out[1].amount, 3);
    EXPECT_EQ(out[2].amount, 3);
    EXPECT_EQ(out[0].capacity, 34);
    EXPECT_EQ(out[1].capacity, 33);
    EXPECT_EQ(out[2].capacity, 33);
    EXPECT_EQ(out[0].fluid, 0);
    EXPECT_EQ(out[1].fluid, 0);
    EXPECT_EQ(out[2].fluid, 0);
}

TEST(PipeTank, SplitConservesAmountExactly) {
    // Amounts sum to t.amount exactly; the capacity splits the same way.
    const PipeTank t = PT(0, 7, 5);
    const std::vector<int64_t> weights = {2, 3};
    std::vector<PipeTank> out;
    EXPECT_TRUE(PipeTank_Split(t, weights, out));
    ASSERT_EQ(out.size(), 2u);
    EXPECT_EQ(out[0].amount, 3); // floor 2 plus remainder 1
    EXPECT_EQ(out[1].amount, 4); // floor 4, no remainder
    EXPECT_EQ(out[0].capacity, 2);
    EXPECT_EQ(out[1].capacity, 3);

    const PipeTank zeroCap = PT(0, 10, 0);
    const std::vector<int64_t> zeroFirst = {0, 5};
    std::vector<PipeTank> out2;
    EXPECT_TRUE(PipeTank_Split(zeroCap, zeroFirst, out2));
    ASSERT_EQ(out2.size(), 2u);
    EXPECT_EQ(out2[0].amount, 0);
    EXPECT_EQ(out2[1].amount, 10); // the whole remainder goes to the part that can hold it
    EXPECT_EQ(out2[0].capacity, 0);
    EXPECT_EQ(out2[1].capacity, 0);
}

TEST(PipeTank, SplitRefusesBadWeights) {
    const PipeTank t = PT(0, 10, 100);
    std::vector<PipeTank> out(1);
    const std::vector<int64_t> emptyWeights;
    EXPECT_FALSE(PipeTank_Split(t, emptyWeights, out));
    EXPECT_TRUE(out.empty());

    out.assign(1, PipeTank()); // one element before each bad split
    const std::vector<int64_t> allZero = {0, 0};
    EXPECT_FALSE(PipeTank_Split(t, allZero, out));
    EXPECT_TRUE(out.empty());

    out.assign(1, PipeTank());
    const std::vector<int64_t> negative = {-1, 2};
    EXPECT_FALSE(PipeTank_Split(t, negative, out));
    EXPECT_TRUE(out.empty());
}

TEST(PipeTank, ClosedLoopPumpsAndBucketConserveExactly) {
    // Four pipe-network segments and one bucket: integer same-tick exchange means the closed loop cannot gain or lose
    // a millilitre (#3682).
    PipeTank seg[4] = {
        PT(0, 1000000, 4000000), // 4 m^3 = 4000000 ml capacity each
        PT(0, 500000, 4000000),
        PT(0, 2500000, 4000000),
        PT(0, 0, 4000000),
    };
    PipeTankBucket bucket; // default: empty
    PipeTankLedger ledger;
    int64_t pumpMoved = 0;
    int64_t bucketMoved = 0;
    for (int tick = 0; tick < 1000; tick++) {
        for (int i = 0; i < 4; i++) {
            pumpMoved += PipeTank_Pump(seg[i], seg[(i + 1) % 4], 250000, &ledger);
        }
        bucketMoved += PipeTank_Scoop(seg[0], bucket, 250000, &ledger);
        bucketMoved += PipeTank_Pour(seg[3], bucket, 250000, &ledger);
    }
    EXPECT_GT(pumpMoved, 0);
    EXPECT_GT(bucketMoved, 0); // the loop really ran
    // Zero drift: total stays exactly 4000000 ml.
    EXPECT_EQ(seg[0].amount + seg[1].amount + seg[2].amount + seg[3].amount + bucket.amount, (int64_t)4000000);
    for (int i = 0; i < 4; i++) {
        EXPECT_GE(seg[i].amount, (int64_t)0);
        EXPECT_LE(seg[i].amount, seg[i].capacity);
    }
    // The ledger records exactly what moved.
    EXPECT_EQ(ledger.pumped, pumpMoved);
    EXPECT_EQ(ledger.bucket, bucketMoved);
}

TEST(PipeTank, ClosedLoopFilledFromSourceThenZeroDrift) {
    // Generated sources fill the loop, then the sealed loop drifts zero: integer same-tick exchange cannot gain or lose
    // a millilitre (#3682).
    PipeTank seg[3] = {
        PT(kPipeTankEmpty, 0, 1000000),
        PT(kPipeTankEmpty, 0, 1000000),
        PT(kPipeTankEmpty, 0, 1000000),
    };
    EXPECT_EQ(PipeTank_FillFromSource(seg[0], 0, 10000000), (int64_t)1000000); // infinite source clamped by capacity
    EXPECT_EQ(PipeTank_FillFromSource(seg[2], 0, 10000000), (int64_t)1000000);
    PipeTankLedger ledger;
    int64_t pumpMoved = 0;
    for (int tick = 0; tick < 500; tick++) {
        for (int i = 0; i < 3; i++) {
            pumpMoved += PipeTank_Pump(seg[i], seg[(i + 1) % 3], 333333, &ledger);
        }
    }
    EXPECT_GT(pumpMoved, 0); // fluid really circulated
    // Zero drift: total stays exactly 2000000 ml.
    EXPECT_EQ(seg[0].amount + seg[1].amount + seg[2].amount, (int64_t)2000000);
    for (int i = 0; i < 3; i++) {
        EXPECT_GE(seg[i].amount, (int64_t)0);
        EXPECT_LE(seg[i].amount, seg[i].capacity);
    }
    EXPECT_EQ(ledger.pumped, pumpMoved);
}
#endif // RAYLIBGAME_UNIT_TESTS
