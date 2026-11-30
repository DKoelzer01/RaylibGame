#include "spelleffects.h"

#include <string>
#include <vector>

namespace {
struct Entry { std::string key; SpellEffectFn fn; };
std::vector<Entry>& Registry() { static std::vector<Entry> r; return r; }
}

void SpellEffects_Register(const char* key, SpellEffectFn fn) {
    if (!key || !fn) return;
    for (const Entry& e : Registry()) if (e.key == key && e.fn == fn) return;
    Registry().push_back({ key, fn });
}

void SpellEffects_Run(SpellEffectArgs& a) {
    if (!a.token) return;
    const std::vector<Entry> snapshot = Registry();   // a handler may register more; they run next time
    for (const Entry& e : snapshot) if (a.token->Is(e.key.c_str())) e.fn(a);
}

void SpellEffects_Clear() { Registry().clear(); }

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

#include "mana.h"

namespace {
std::string gSeen;
void OnDamage(SpellEffectArgs&) { gSeen += "d"; }
void OnStatus(SpellEffectArgs&) { gSeen += "s"; }
void OnHeal(SpellEffectArgs& a) { gSeen += "h"; a.powerPermille = 0; }
}

TEST(SpellEffects, HandlersRunByKeyInRegistrationOrder) {
    ASSERT_TRUE(Mana_Load());
    ASSERT_TRUE(SpellTokens_Load());
    SpellEffects_Clear();
    SpellEffects_Register("status", OnStatus);
    SpellEffects_Register("damage", OnDamage);
    SpellEffects_Register("damage", OnDamage);   // twice: once
    SpellEffects_Register("heal", OnHeal);

    SpellEffectArgs burn; burn.token = &SpellTokens_All()[SpellTokens_Find("burn")];
    gSeen.clear();
    SpellEffects_Run(burn);
    EXPECT_EQ(gSeen, "sd") << "burn has a status and damage, in registration order";

    SpellEffectArgs heal; heal.token = &SpellTokens_All()[SpellTokens_Find("heal")];
    gSeen.clear();
    SpellEffects_Run(heal);
    EXPECT_EQ(gSeen, "h");
    EXPECT_EQ(heal.powerPermille, 0) << "handlers get the arguments by reference";

    SpellEffectArgs none;   // no token: nothing
    gSeen.clear();
    SpellEffects_Run(none);
    EXPECT_EQ(gSeen, "");
    SpellEffects_Clear();
}
#endif
