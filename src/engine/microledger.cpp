// (#3405) Micro ledger: charges and refunds of Micro bits against the centi inventory. See microledger.h.
#include "microledger.h"

#include <algorithm>
#include <cstdio>
#include <string>

// Ledger units: 1 bit = 100 units, 1 centi = 4096 units, 1 item = 409600 units.
static constexpr int64_t kUnitsPerBit = 100;
static constexpr int64_t kUnitsPerCenti = 4096;

int MicroLedger_Charge(MicroLedger& l, uint8_t material, int64_t bits) {
    if (bits <= 0) return 0; // nothing to charge: the ledger stays as it was
    const int64_t units = bits * kUnitsPerBit;
    if (l.credit[material] >= units) { l.credit[material] -= units; return 0; } // this material's credit covers the whole charge
    const int64_t need = units - l.credit[material];
    const int64_t centi = (need + kUnitsPerCenti - 1) / kUnitsPerCenti; // round up: the inventory never under-charges
    l.credit[material] = l.credit[material] + centi * kUnitsPerCenti - units; // the exact remainder stays as credit (0..4095 units)
    return (int)centi;
}

int MicroLedger_Refund(MicroLedger& l, uint8_t material, int64_t bits) {
    if (bits <= 0) return 0; // nothing to refund: the ledger stays as it was
    l.credit[material] += bits * kUnitsPerBit;
    const int64_t centi = l.credit[material] / kUnitsPerCenti; // whole centi go back to the inventory
    l.credit[material] %= kUnitsPerCenti;                      // the sub-centi remainder stays as credit (0..4095 units)
    return (int)centi;
}

void MicroLedger_PutBack(MicroLedger& l, uint8_t material, int centi) {
    if (centi <= 0) return; // nothing to put back: the credit stays as it was
    l.credit[material] += (int64_t)centi * kUnitsPerCenti; // a centi the inventory could not take waits as credit; the next Charge spends it first
}

std::string MicroLedger_SaveText(const MicroLedger& l) {
    std::string out;
    for (int m = 0; m < kMicroLedgerMaterials; ++m) {
        if (l.credit[m] == 0) continue; // a material with no credit gets no line
        out += std::string("micro_credit ") + std::to_string(m) + " " + std::to_string(l.credit[m]) + "\n";
    }
    return out; // "" when every material's credit is 0
}

bool MicroLedger_LoadLine(MicroLedger& l, const char* line) {
    int mat = -1;
    long long v = 0;
    const int n = sscanf(line, "micro_credit %d %lld", &mat, &v);
    if (n == 2) { // "micro_credit <material> <credit>"
        if (mat < 0 || mat >= kMicroLedgerMaterials) return false; // the material must be a build material index
        l.credit[mat] = std::clamp<long long>(v, 0, 4096000000LL); // a put-back credit can be larger than 4095, yet a corrupt save is capped
        return true;
    }
    if (n == 1) return true; // "micro_credit <n>": the old single-pool line, the credit is dropped
    return false;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {
// Fixed integer LCG (Knuth's constants): the test's only random source, so the steps are the same on every host.
uint64_t TestLcg(uint64_t* state) { *state = *state * 6364136223846793005ull + 1442695040888963407ull; return *state; }
}
TEST(MicroLedger, FullCellIsOneItem) {
    MicroLedger l;
    EXPECT_EQ(MicroLedger_Charge(l, 0, 4096), 100); // one item = 100 centi, exactly
    EXPECT_EQ(l.credit[0], 0);
    EXPECT_EQ(MicroLedger_Refund(l, 0, 4096), 100);
    EXPECT_EQ(l.credit[0], 0);
}

TEST(MicroLedger, OneBitKeepsCredit) {
    MicroLedger l;
    EXPECT_EQ(MicroLedger_Charge(l, 0, 1), 1); // 1 bit = 100 units, charged as 1 centi = 4096 units
    EXPECT_EQ(l.credit[0], 3996);              // the exact remainder (4096 - 100 units) stays as credit
    EXPECT_EQ(MicroLedger_Charge(l, 0, 39), 0); // 39 bits = 3900 units: the credit covers them, no centi taken
    EXPECT_EQ(l.credit[0], 96);                // 3996 - 3900 units
}

TEST(MicroLedger, RandomEditsNeverLoseResources) {
    uint64_t lcg = 12345;
    MicroLedger l;
    int64_t held = 0, paid = 0, refunded = 0; // bits held; centi charged; centi refunded
    for (int step = 0; step < 2000; ++step) {
        const int64_t bits = 1 + (int64_t)(TestLcg(&lcg) % 500); // 1..500 bits per edit
        if (TestLcg(&lcg) & 1) {
            paid += MicroLedger_Charge(l, 0, bits);
            held += bits;
        } else {
            const int64_t give = std::min(bits, held); // never refund more than the player holds
            refunded += MicroLedger_Refund(l, 0, give);
            held -= give;
        }
        ASSERT_GE(held, 0);
        // The invariant: centi paid minus centi refunded, in units, minus the credit, is exactly the bits held.
        ASSERT_EQ((paid - refunded) * 4096 - l.credit[0], held * 100) << "step " << step;
        ASSERT_GE(paid, refunded);
    }
    // Refund everything held: the centi paid total equals the centi refunded total plus the final credit's rounding.
    refunded += MicroLedger_Refund(l, 0, held);
    held = 0;
    ASSERT_GE(paid, refunded);
    ASSERT_EQ((paid - refunded) * 4096, l.credit[0]); // the whole remainder is the credit (0..4095 units)
    ASSERT_TRUE(paid == refunded || l.credit[0] == 0);
    EXPECT_EQ(l.credit[0], 0); // an empty ledger holds no credit: every unit came back
}

TEST(MicroLedger, CreditIsPerMaterial) {
    MicroLedger l;
    EXPECT_EQ(MicroLedger_Charge(l, 0, 1), 1);
    EXPECT_EQ(MicroLedger_Charge(l, 1, 39), 1); // material 0's credit must not pay for another material
    EXPECT_EQ(l.credit[0], 3996);
    EXPECT_EQ(l.credit[1], 196); // 4096 - 3900 units
    EXPECT_EQ(MicroLedger_Refund(l, 1, 39), 1);
    EXPECT_EQ(l.credit[1], 0);
    EXPECT_EQ(MicroLedger_Refund(l, 0, 1), 1);
    EXPECT_EQ(l.credit[0], 0);
}

TEST(MicroLedger, PlaceRemoveCycleReturnsExactlyPerMaterial) {
    const uint8_t mats[3] = { 0, 3, 7 };
    const int64_t bits[3] = { 1, 39, 5000 };
    MicroLedger l;
    int64_t charged[3] = {};
    for (int i = 0; i < 3; ++i) charged[i] = MicroLedger_Charge(l, mats[i], bits[i]);
    for (int i = 0; i < 3; ++i) {
        EXPECT_EQ(MicroLedger_Refund(l, mats[i], bits[i]), charged[i]); // the refund equals what was charged
        EXPECT_EQ(l.credit[mats[i]], 0);
    }
}

TEST(MicroLedger, SaveLoadKeepsCredit) {
    MicroLedger a;
    MicroLedger_Charge(a, 0, 1); // credit[0] now 3996 units
    MicroLedger_Charge(a, 5, 1); // credit[5] now 3996 units
    const std::string t = MicroLedger_SaveText(a);
    EXPECT_EQ(t, "micro_credit 0 3996\nmicro_credit 5 3996\n");
    MicroLedger b;
    size_t pos = 0;
    while (pos < t.size()) { // load each line into b
        const size_t nl = t.find('\n', pos);
        const std::string line = t.substr(pos, nl == std::string::npos ? std::string::npos : nl - pos + 1);
        pos = nl == std::string::npos ? t.size() : nl + 1;
        ASSERT_TRUE(MicroLedger_LoadLine(b, line.c_str()));
    }
    EXPECT_EQ(b.credit[0], a.credit[0]);
    EXPECT_EQ(b.credit[5], a.credit[5]);
}

TEST(MicroLedger, LoadClampsAndRejects) {
    MicroLedger c;
    EXPECT_TRUE(MicroLedger_LoadLine(c, "micro_credit 3 99999999999"));
    EXPECT_EQ(c.credit[3], 4096000000);
    EXPECT_TRUE(MicroLedger_LoadLine(c, "micro_credit 3 -5"));
    EXPECT_EQ(c.credit[3], 0);
    EXPECT_FALSE(MicroLedger_LoadLine(c, "micro_credit 300 5"));
    EXPECT_FALSE(MicroLedger_LoadLine(c, "hello 3"));
    MicroLedger z;
    EXPECT_TRUE(MicroLedger_LoadLine(z, "micro_credit 77")); // the old single-pool line: accepted, dropped
    for (int m = 0; m < kMicroLedgerMaterials; ++m) ASSERT_EQ(z.credit[m], 0);
    EXPECT_EQ(MicroLedger_SaveText(z), "");
}

TEST(MicroLedger, PutBackIsSpentFirst) {
    MicroLedger l;
    EXPECT_EQ(MicroLedger_Charge(l, 2, 4096), 100);
    EXPECT_EQ(MicroLedger_Refund(l, 2, 4096), 100);
    MicroLedger_PutBack(l, 2, 100);
    EXPECT_EQ(l.credit[2], 409600); // 100 centi = 409600 units wait as credit
    EXPECT_EQ(MicroLedger_Charge(l, 2, 4096), 0); // the put-back credit pays the next charge first
    EXPECT_EQ(l.credit[2], 0);
    EXPECT_EQ(l.credit[0], 0);
    MicroLedger_PutBack(l, 2, 0);
    MicroLedger_PutBack(l, 2, -3);
    EXPECT_EQ(l.credit[2], 0); // a non-positive centi puts nothing back
    MicroLedger_PutBack(l, 5, 3);
    EXPECT_EQ(MicroLedger_Refund(l, 5, 1), 3); // the credit is paid out again on a refund
    EXPECT_EQ(l.credit[5], 100);
}
#endif // RAYLIBGAME_UNIT_TESTS
