#include "elitefx.h"
#include "elites.h"

#include <algorithm>

// (#3355) Static helper: true when elite id `id` has the given modifier `key`.
// This avoids hard-coding ids; the id is just an index into the elites table.
static bool Is(int id, const char* key) {
    const EliteMod* m = Elites_Mod(id);
    return m && m->key == key;
}

CreatureSpec Elite_Spec(int id, const CreatureSpec& base) {
    CreatureSpec out = base;
    if (Is(id, "frenzied")) {
        const EliteMod* m = Elites_Mod(id);
        out.cooldown *= m->Num("cooldown", 1.0f);
        out.windUp *= m->Num("windup", 1.0f);
    } else if (Is(id, "tracker")) {
        const EliteMod* m = Elites_Mod(id);
        out.sight *= m->Num("sense_x", 1.0f);
        out.aggroRange *= m->Num("sense_x", 1.0f);
        out.chaseRange *= m->Num("forget_x", 1.0f);
        out.hearing *= m->Num("hear_x", 1.0f);
        if (m->Num("no_dark_penalty", 0.0f) > 0.0f) {
            out.darkSight = 1.0f;
        }
    }
    return out;
}

float Elite_SpeedMul(int id) {
    if (Is(id, "frenzied")) {
        return Elites_Mod(id)->Num("speed", 1.0f);
    }
    if (Is(id, "armoured")) {
        return Elites_Mod(id)->Num("slow", 1.0f);
    }
    return 1.0f;
}

float Elite_TakenMul(int id) {
    if (Is(id, "armoured")) {
        return 1.0f - Elites_Mod(id)->Num("resist_all", 0.0f);
    }
    return 1.0f;
}

StatusKind Elite_StrikeStatus(int id, StatusKind current) {
    if (Is(id, "venomous")) {
        return StatusKind::Poison;
    }
    return current;
}

float Elite_Leech(int id, float dealt, float maxHealth, float& leeched) {
    if (!Is(id, "vampiric")) {
        return 0.0f;
    }
    const EliteMod* m = Elites_Mod(id);
    float heal = dealt * m->Num("leech", 0.0f);
    const float cap = m->Num("heal_cap", 0.0f) * maxHealth;
    heal = std::min(heal, cap - leeched);
    if (heal < 0.0f) heal = 0.0f;
    leeched += heal;
    return heal;
}

uint8_t Elite_NetBits(int id) {
    if (id < 1 || id > 8) return 0;
    return static_cast<uint8_t>(8 | ((id - 1) << 4));
}

int Elite_FromNetBits(uint8_t flags) {
    if ((flags & 8) == 0) return 0;
    return ((flags >> 4) & 7) + 1;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

// Helper: scan 1..Elites_Count() for the id of a given modifier key.
static int FindId(const char* key) {
    for (int id = 1; id <= Elites_Count(); ++id) {
        const EliteMod* m = Elites_Mod(id);
        if (m && m->key == key) return id;
    }
    return -1;
}

TEST(EliteFx, Frenzied) {
    ASSERT_TRUE(Elites_Load());
    const int id = FindId("frenzied");
    ASSERT_GT(id, 0) << "frenzied elite not found in table";

    CreatureSpec base;
    base.cooldown = 1.2f;
    base.windUp = 0.5f;

    const CreatureSpec mod = Elite_Spec(id, base);
    EXPECT_FLOAT_EQ(mod.cooldown, 1.2f * 0.7f) << "1.2 * 0.7 = 0.84";
    EXPECT_FLOAT_EQ(mod.windUp, 0.5f * 0.85f) << "0.5 * 0.85 = 0.425";
    EXPECT_FLOAT_EQ(Elite_SpeedMul(id), 1.25f);
}

TEST(EliteFx, Tracker) {
    ASSERT_TRUE(Elites_Load());
    const int id = FindId("tracker");
    ASSERT_GT(id, 0) << "tracker elite not found in table";

    CreatureSpec base;
    base.sight = 20.0f;
    base.darkSight = 0.35f;
    base.hearing = 10.0f;
    base.aggroRange = 12.0f;
    base.chaseRange = 30.0f;

    const CreatureSpec mod = Elite_Spec(id, base);
    EXPECT_FLOAT_EQ(mod.sight, 40.0f) << "20 * 2.0 = 40";
    EXPECT_FLOAT_EQ(mod.darkSight, 1.0f) << "no_dark_penalty: set to 1";
    EXPECT_FLOAT_EQ(mod.hearing, 20.0f) << "10 * 2.0 = 20";
    EXPECT_FLOAT_EQ(mod.aggroRange, 24.0f) << "12 * 2.0 = 24";
    EXPECT_FLOAT_EQ(mod.chaseRange, 60.0f) << "30 * 2.0 = 60";

    // Plain id 0: unchanged.
    const CreatureSpec plain = Elite_Spec(0, base);
    EXPECT_FLOAT_EQ(plain.sight, base.sight);
    EXPECT_FLOAT_EQ(plain.darkSight, base.darkSight);
    EXPECT_FLOAT_EQ(plain.hearing, base.hearing);
    EXPECT_FLOAT_EQ(plain.aggroRange, base.aggroRange);
    EXPECT_FLOAT_EQ(plain.chaseRange, base.chaseRange);
}

TEST(EliteFx, Armoured) {
    ASSERT_TRUE(Elites_Load());
    const int id = FindId("armoured");
    ASSERT_GT(id, 0) << "armoured elite not found in table";

    EXPECT_FLOAT_EQ(Elite_TakenMul(id), 0.7f) << "1 - 0.3 = 0.7: a 10-point hit lands 7";
    EXPECT_FLOAT_EQ(Elite_SpeedMul(id), 0.9f);

    // Plain id 0: no change.
    EXPECT_FLOAT_EQ(Elite_TakenMul(0), 1.0f);
    EXPECT_FLOAT_EQ(Elite_SpeedMul(0), 1.0f);
}

TEST(EliteFx, Venomous) {
    ASSERT_TRUE(Elites_Load());
    const int id = FindId("venomous");
    ASSERT_GT(id, 0) << "venomous elite not found in table";

    EXPECT_EQ(Elite_StrikeStatus(id, StatusKind::None), StatusKind::Poison);

    // Plain id 0: returns the current one.
    EXPECT_EQ(Elite_StrikeStatus(0, StatusKind::None), StatusKind::None);
    EXPECT_EQ(Elite_StrikeStatus(0, StatusKind::Burn), StatusKind::Burn);
}

TEST(EliteFx, Vampiric) {
    ASSERT_TRUE(Elites_Load());
    const int id = FindId("vampiric");
    ASSERT_GT(id, 0) << "vampiric elite not found in table";

    const float maxHealth = 40.0f;
    float leeched = 0.0f;

    // First hit: 8 damage, leech 0.5 -> 4 healed.
    EXPECT_FLOAT_EQ(Elite_Leech(id, 8.0f, maxHealth, leeched), 4.0f);
    EXPECT_FLOAT_EQ(leeched, 4.0f);

    // Second hit: another 4 (total 8, cap is 0.25 * 40 = 10).
    EXPECT_FLOAT_EQ(Elite_Leech(id, 8.0f, maxHealth, leeched), 4.0f);
    EXPECT_FLOAT_EQ(leeched, 8.0f);

    // Third hit: only 2 more before the cap (8 + 2 = 10).
    EXPECT_FLOAT_EQ(Elite_Leech(id, 8.0f, maxHealth, leeched), 2.0f);
    EXPECT_FLOAT_EQ(leeched, 10.0f);

    // Fourth hit: cap reached, no more healing.
    EXPECT_FLOAT_EQ(Elite_Leech(id, 8.0f, maxHealth, leeched), 0.0f);
    EXPECT_FLOAT_EQ(leeched, 10.0f);

    // Plain id 0: always 0.
    float l0 = 0.0f;
    EXPECT_FLOAT_EQ(Elite_Leech(0, 100.0f, maxHealth, l0), 0.0f);
    EXPECT_FLOAT_EQ(l0, 0.0f);
}

TEST(EliteFx, NetBits) {
    for (int id = 0; id <= 8; ++id) {
        EXPECT_EQ(Elite_FromNetBits(Elite_NetBits(id)), id);
    }
    for (int id = 1; id <= 8; ++id) {
        const uint8_t bits = Elite_NetBits(id);
        EXPECT_EQ(bits & ~(8 | 16 | 32 | 64), 0);
        EXPECT_NE(bits & 8, 0);
    }
    EXPECT_EQ(Elite_NetBits(0), 0);
    EXPECT_EQ(Elite_NetBits(9), 0);
    EXPECT_EQ(Elite_FromNetBits(1 | 2 | 4), 0);
    EXPECT_EQ(Elite_FromNetBits(static_cast<uint8_t>(1 | 2 | 4 | Elite_NetBits(6))), 6);
}
#endif
