#include "eliteshield.h"

#include "elites.h"

#include <algorithm>

// (#3355 PR B) The shielded row of the elite table. Its id is the row whose key is "shielded", found by scanning: an id
// in the table is never renumbered, but the row's own key is what says the mod is the shielded one. A table with no
// such row leaves every function the identity (no elite wears a barrier).
namespace {
int ShieldedId() {
    for (int id = 1; id <= Elites_Count(); ++id) {
        const EliteMod* m = Elites_Mod(id);
        if (m && m->key == "shielded") return id;
    }
    return 0;
}
} // namespace

float EliteShield_Max(int id, float maxHealth) {
    if (id == 0 || id != ShieldedId()) return 0; // no barrier on any other creature (id 0 also when the table has no shielded row)
    return Elites_Mod(id)->Num("shield_hp") * maxHealth; // a share of the creature's max health
}

float EliteShield_Now(int id, float maxHealth, float shieldHp, double hitAt, double now) {
    if (id == 0 || id != ShieldedId()) return 0;
    const EliteMod* m = Elites_Mod(id);
    const float max = m->Num("shield_hp") * maxHealth;
    if (shieldHp < 0) return max; // never set: the barrier is full
    const double regenS = std::max(0.0, now - (hitAt + m->Num("regen_delay"))); // the s since the delay ran out
    return std::min(max, shieldHp + m->Num("regen_rate") * maxHealth * (float)regenS);
}

// The shield is not saved: a load starts at shieldHp = -1, that is the barrier full.
float EliteShield_Absorb(int id, float maxHealth, float& shieldHp, double& hitAt, double now, float amount) {
    if (id == 0 || id != ShieldedId()) return amount; // no barrier: the whole hit goes through
    const float cur = EliteShield_Now(id, maxHealth, shieldHp, hitAt, now);
    const float absorbed = std::min(cur, amount);
    shieldHp = cur - absorbed;
    if (amount > 0) hitAt = now; // the hit lands: the regen's delay restarts from now
    return amount - absorbed;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

// (#3355 PR B) The barrier absorbs, then regens: 40 max health carries a 16 shield (shield_hp 0.40).
TEST(EliteShield, AbsorbsThenRegens) {
    int shielded = 0; // the row's id, by its key: never by its number
    for (int id = 1; id <= Elites_Count(); ++id)
        if (Elites_Mod(id)->key == "shielded") shielded = id;
    ASSERT_NE(shielded, 0) << "no shielded row in the table";

    const float maxHealth = 40;
    EXPECT_FLOAT_EQ(EliteShield_Max(shielded, maxHealth), 16.0f);
    EXPECT_FLOAT_EQ(EliteShield_Now(shielded, maxHealth, -1, 0, 0), 16.0f) << "never set: full";

    // A hit of 100 at 10 s: 16 of it stops on the barrier, 84 go through, and the barrier starts empty at 10 s.
    float shieldHp = -1;
    double hitAt = 0;
    EXPECT_FLOAT_EQ(EliteShield_Absorb(shielded, maxHealth, shieldHp, hitAt, 10.0, 100.0f), 84.0f);
    EXPECT_FLOAT_EQ(shieldHp, 0.0f);
    EXPECT_DOUBLE_EQ(hitAt, 10.0);

    EXPECT_FLOAT_EQ(EliteShield_Now(shielded, maxHealth, shieldHp, hitAt, 15.9), 0.0f) << "inside the 6 s delay";
    EXPECT_FLOAT_EQ(EliteShield_Now(shielded, maxHealth, shieldHp, hitAt, 17.0), 0.05f * 40.0f * 1.0f)
        << "1 s of regen past the delay";
    EXPECT_FLOAT_EQ(EliteShield_Now(shielded, maxHealth, shieldHp, hitAt, 1000.0), 16.0f) << "capped at Max";

    // A full barrier swallows a small hit whole and keeps the rest.
    float full = -1;
    double lastHit = 0;
    full = EliteShield_Now(shielded, maxHealth, -1, lastHit, 0);
    ASSERT_FLOAT_EQ(full, 16.0f);
    EXPECT_FLOAT_EQ(EliteShield_Absorb(shielded, maxHealth, full, lastHit, 0.0, 5.0f), 0.0f);
    EXPECT_FLOAT_EQ(full, 11.0f);
    EXPECT_DOUBLE_EQ(lastHit, 0.0) << "a hit that landed: the delay restarts from now";

    // No barrier on any other elite: the whole hit goes through and nothing is touched.
    float plainHp = 3;
    double plainHit = 7;
    EXPECT_FLOAT_EQ(EliteShield_Absorb(0, maxHealth, plainHp, plainHit, 12.0, 5.0f), 5.0f);
    EXPECT_FLOAT_EQ(plainHp, 3.0f);
    EXPECT_DOUBLE_EQ(plainHit, 7.0);
}
#endif // RAYLIBGAME_UNIT_TESTS
