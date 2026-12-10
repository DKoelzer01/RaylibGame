// (#3405) Micro ledger: charges and refunds of Micro bits against the centi inventory. See microledger.h.
#include "microledger.h"

#include <algorithm>

// Ledger units: 1 bit = 100 units, 1 centi = 4096 units, 1 item = 409600 units.
static constexpr int64_t kUnitsPerBit = 100;
static constexpr int64_t kUnitsPerCenti = 4096;

int MicroLedger_Charge(MicroLedger& l, int64_t bits) {
    if (bits <= 0) return 0; // nothing to charge: the ledger stays as it was
    const int64_t units = bits * kUnitsPerBit;
    if (l.credit >= units) { l.credit -= units; return 0; } // the credit covers the whole charge
    const int64_t need = units - l.credit;
    const int64_t centi = (need + kUnitsPerCenti - 1) / kUnitsPerCenti; // round up: the inventory never under-charges
    l.credit = l.credit + centi * kUnitsPerCenti - units; // the exact remainder stays as credit (0..4095 units)
    return (int)centi;
}

int MicroLedger_Refund(MicroLedger& l, int64_t bits) {
    if (bits <= 0) return 0; // nothing to refund: the ledger stays as it was
    l.credit += bits * kUnitsPerBit;
    const int64_t centi = l.credit / kUnitsPerCenti; // whole centi go back to the inventory
    l.credit %= kUnitsPerCenti;                      // the sub-centi remainder stays as credit (0..4095 units)
    return (int)centi;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {
// Fixed integer LCG (Knuth's constants): the test's only random source, so the steps are the same on every host.
uint64_t TestLcg(uint64_t* state) { *state = *state * 6364136223846793005ull + 1442695040888963407ull; return *state; }
}
TEST(MicroLedger, FullCellIsOneItem) {
    MicroLedger l;
    EXPECT_EQ(MicroLedger_Charge(l, 4096), 100); // one item = 100 centi, exactly
    EXPECT_EQ(l.credit, 0);
    EXPECT_EQ(MicroLedger_Refund(l, 4096), 100);
    EXPECT_EQ(l.credit, 0);
}

TEST(MicroLedger, OneBitKeepsCredit) {
    MicroLedger l;
    EXPECT_EQ(MicroLedger_Charge(l, 1), 1); // 1 bit = 100 units, charged as 1 centi = 4096 units
    EXPECT_EQ(l.credit, 3996);              // the exact remainder (4096 - 100 units) stays as credit
    EXPECT_EQ(MicroLedger_Charge(l, 39), 0); // 39 bits = 3900 units: the credit covers them, no centi taken
    EXPECT_EQ(l.credit, 96);                // 3996 - 3900 units
}

TEST(MicroLedger, RandomEditsNeverLoseResources) {
    uint64_t lcg = 12345;
    MicroLedger l;
    int64_t held = 0, paid = 0, refunded = 0; // bits held; centi charged; centi refunded
    for (int step = 0; step < 2000; ++step) {
        const int64_t bits = 1 + (int64_t)(TestLcg(&lcg) % 500); // 1..500 bits per edit
        if (TestLcg(&lcg) & 1) {
            paid += MicroLedger_Charge(l, bits);
            held += bits;
        } else {
            const int64_t give = std::min(bits, held); // never refund more than the player holds
            refunded += MicroLedger_Refund(l, give);
            held -= give;
        }
        ASSERT_GE(held, 0);
        // The invariant: centi paid minus centi refunded, in units, minus the credit, is exactly the bits held.
        ASSERT_EQ((paid - refunded) * 4096 - l.credit, held * 100) << "step " << step;
        ASSERT_GE(paid, refunded);
    }
    // Refund everything held: the centi paid total equals the centi refunded total plus the final credit's rounding.
    refunded += MicroLedger_Refund(l, held);
    held = 0;
    ASSERT_GE(paid, refunded);
    ASSERT_EQ((paid - refunded) * 4096, l.credit); // the whole remainder is the credit (0..4095 units)
    ASSERT_TRUE(paid == refunded || l.credit == 0);
    EXPECT_EQ(l.credit, 0); // an empty ledger holds no credit: every unit came back
}
#endif // RAYLIBGAME_UNIT_TESTS
