// (#3433) Ability runtime: see ability.h. Pure logic: no raylib, no UI.
#include "ability.h"

#include <algorithm>
#include <cstdio>

AbilityRuntime gAbility; // this player's runtime

namespace {
// One of the kind's params, 0 when the table line left it out.
double Param(const AbilityDef& d, size_t i) { return i < d.params.size() ? d.params[i] : 0.0; }
}

const AbilityDef* Ability_DefOf(const SkillState& s, const std::string& family) {
    const std::string* bound = Skills_BoundAbility(s, family);
    if (!bound) return nullptr;                                  // unbound
    auto it = s.ranks.find(*bound);
    if (it == s.ranks.end() || it->second < 1) return nullptr;   // learnt but no rank spent
    const PerkDef* p = Skills_FindPerk(*bound);
    if (!p || p->ability.empty()) return nullptr;                // the perk carries no ability
    return Skills_FindAbility(p->ability);
}

double Ability_Window(const AbilityDef& d) { // s; the kinds that end at once (heavy, wave, leap, unknown) give 0
    if (d.kind == "spin") return Param(d, 0);
    if (d.kind == "flurry") return Param(d, 0) * Param(d, 1);
    if (d.kind == "rush") return Param(d, 1);
    return 0.0;
}

AbilityCheck Ability_CanCast(const AbilityRuntime& r, const AbilityDef* d, float stamina, double now) {
    AbilityCheck c;
    if (!d) { c.why = "not bound"; return c; }
    if (!r.active.empty() && now < r.activeUntil) { c.why = "busy"; return c; }
    if (now < r.cooldownUntil) {
        char buf[48];
        snprintf(buf, sizeof(buf), "cooldown %.1f s", r.cooldownUntil - now); // s left
        c.why = buf;
        return c;
    }
    if (stamina < d->stamina) { c.why = "too tired"; return c; } // stamina costs (stamina points)
    c.ok = true;
    return c;
}

bool Ability_Start(AbilityRuntime& r, const AbilityDef& d, double now) {
    const bool busy = !r.active.empty() && now < r.activeUntil;
    if (busy || now < r.cooldownUntil) return false; // r stays as it was
    r.active = d.id;
    r.activeKind = d.kind;
    r.activeUntil = now + Ability_Window(d); // s
    r.cooldownUntil = now + d.cooldown;      // s
    return true;
}

double Ability_CooldownLeft(const AbilityRuntime& r, double now) { return std::max(0.0, r.cooldownUntil - now); }

bool Ability_Active(const AbilityRuntime& r, double now, const char* kind) {
    return now < r.activeUntil && (!kind || r.activeKind == kind);
}

std::string Ability_HudText(const SkillState& s, const std::string& family, const AbilityRuntime& r, double now) {
    const AbilityDef* d = Ability_DefOf(s, family);
    if (!d) return ""; // nothing bound: the hotbar draws nothing
    const std::string* bound = Skills_BoundAbility(s, family); // for the perk's name
    const PerkDef* p = bound ? Skills_FindPerk(*bound) : nullptr;
    std::string out = p ? p->name : d->id;
    const double left = Ability_CooldownLeft(r, now); // s
    if (left > 0.0 || Ability_Active(r, now)) {
        char buf[24];
        snprintf(buf, sizeof(buf), "%.1f", left); // s, one decimal
        out += " ";
        out += buf;
        out += " s";
    }
    return out;
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#3433): the binding lookup, the window and cooldown bookkeeping, and the refusal reasons ----
#include "unit_helpers.h"

namespace {
const char* kTestAbility = R"(
skill blades "Blades" combat
perk whirlwind_ks blades 1 1 1 "Whirlwind" "spin ability"
kind whirlwind_ks ability
ability whirlwind_ks whirlwind
family whirlwind_ks blades
ability_def whirlwind blades 30 8.0 spin 1.25
ability_def flurry blades 25 6.0 flurry 0.5 2.0
ability_def rusher blades 20 5.0 rush 0.4 2.5
)";
}

TEST(Ability, DefOfFollowsTheBinding) {
    ASSERT_TRUE(Skills_LoadText(kTestAbility));
    SkillState s;
    EXPECT_EQ(Ability_DefOf(s, "blades"), nullptr) << "unbound";
    s.abilityBind["blades"] = "whirlwind_ks";
    EXPECT_EQ(Ability_DefOf(s, "blades"), nullptr) << "bound but no rank";
    s.ranks["whirlwind_ks"] = 1;
    ASSERT_TRUE(Skills_BindAbility(s, "blades", "whirlwind_ks"));
    const AbilityDef* d = Ability_DefOf(s, "blades");
    ASSERT_NE(d, nullptr);
    EXPECT_EQ(d->id, "whirlwind");
    EXPECT_EQ(d->kind, "spin");
    EXPECT_FLOAT_EQ(d->stamina, 30.0f);
    EXPECT_EQ(Ability_DefOf(s, "mining"), nullptr) << "no family bound";
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
}

TEST(Ability, StartSetsWindowAndCooldown) {
    ASSERT_TRUE(Skills_LoadText(kTestAbility));
    const AbilityDef* d = Skills_FindAbility("whirlwind");
    ASSERT_NE(d, nullptr);
    AbilityRuntime r;
    ASSERT_TRUE(Ability_Start(r, *d, 100.0));
    EXPECT_EQ(r.active, "whirlwind");
    EXPECT_EQ(r.activeKind, "spin");
    EXPECT_DOUBLE_EQ(r.activeUntil, 101.25);
    EXPECT_DOUBLE_EQ(r.cooldownUntil, 108.0);
    EXPECT_TRUE(Ability_Active(r, 101.24));
    EXPECT_FALSE(Ability_Active(r, 101.25));
    EXPECT_TRUE(Ability_Active(r, 100.0, "spin"));
    EXPECT_FALSE(Ability_Active(r, 100.0, "flurry"));
    EXPECT_DOUBLE_EQ(Ability_CooldownLeft(r, 105.0), 3.0);
    EXPECT_DOUBLE_EQ(Ability_CooldownLeft(r, 200.0), 0.0);
    const AbilityDef* flurry = Skills_FindAbility("flurry");
    ASSERT_NE(flurry, nullptr);
    EXPECT_DOUBLE_EQ(Ability_Window(*flurry), 1.0); // 0.5 s between hits x 2 hits
    const AbilityDef* rusher = Skills_FindAbility("rusher");
    ASSERT_NE(rusher, nullptr);
    EXPECT_DOUBLE_EQ(Ability_Window(*rusher), 2.5);
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
}

TEST(Ability, RefusalsNameTheReason) {
    ASSERT_TRUE(Skills_LoadText(kTestAbility));
    const AbilityDef* d = Skills_FindAbility("whirlwind");
    ASSERT_NE(d, nullptr);
    AbilityRuntime r;
    AbilityCheck c = Ability_CanCast(r, nullptr, 100.0f, 10.0);
    EXPECT_FALSE(c.ok);
    EXPECT_EQ(c.why, "not bound");
    r.active = "whirlwind";
    r.activeKind = "spin";
    r.activeUntil = 11.0;
    r.cooldownUntil = 0;
    c = Ability_CanCast(r, d, 0.0f, 10.0);
    EXPECT_FALSE(c.ok);
    EXPECT_EQ(c.why, "busy") << "busy beats too tired";
    r.activeUntil = 9.0;
    r.cooldownUntil = 13.2;
    c = Ability_CanCast(r, d, 0.0f, 10.0);
    EXPECT_FALSE(c.ok);
    EXPECT_EQ(c.why, "cooldown 3.2 s");
    r.cooldownUntil = 0;
    c = Ability_CanCast(r, d, 29.9f, 10.0);
    EXPECT_FALSE(c.ok);
    EXPECT_EQ(c.why, "too tired");
    c = Ability_CanCast(r, d, 30.0f, 10.0);
    EXPECT_TRUE(c.ok);
    EXPECT_EQ(c.why, "");
    AbilityRuntime busy;
    busy.active = "whirlwind";
    busy.activeKind = "spin";
    busy.activeUntil = 11.0;
    EXPECT_FALSE(Ability_Start(busy, *d, 10.0));
    EXPECT_EQ(busy.active, "whirlwind");
    EXPECT_DOUBLE_EQ(busy.activeUntil, 11.0);
    EXPECT_DOUBLE_EQ(busy.cooldownUntil, 0);
    AbilityRuntime cool;
    cool.active = "whirlwind";
    cool.activeKind = "spin";
    cool.cooldownUntil = 12.0;
    EXPECT_FALSE(Ability_Start(cool, *d, 10.0));
    EXPECT_DOUBLE_EQ(cool.activeUntil, 0);
    EXPECT_DOUBLE_EQ(cool.cooldownUntil, 12.0);
    EXPECT_TRUE(Ability_Start(cool, *d, 12.5));
    EXPECT_DOUBLE_EQ(cool.cooldownUntil, 20.5);
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
}

TEST(Ability, InstantKindsHaveNoWindow) {
    const char* kInstant[4] = { "heavy", "wave", "leap", "bogus" }; // the kinds that end at once
    for (const char* kind : kInstant) {
        AbilityDef d;
        d.id = "x";
        d.kind = kind;
        d.params = { 1.5 };
        EXPECT_DOUBLE_EQ(Ability_Window(d), 0.0) << kind;
    }
    AbilityDef spin;
    spin.id = "spin0";
    spin.kind = "spin";
    EXPECT_DOUBLE_EQ(Ability_Window(spin), 0.0) << "no params";
    AbilityDef flurry;
    flurry.id = "flurry0";
    flurry.kind = "flurry";
    flurry.params = { 0.5 };
    EXPECT_DOUBLE_EQ(Ability_Window(flurry), 0.0) << "one param of two";
    AbilityDef rush;
    rush.id = "rush0";
    rush.kind = "rush";
    rush.params = { 0.4 };
    EXPECT_DOUBLE_EQ(Ability_Window(rush), 0.0) << "one param of two";
    AbilityDef spin1;
    spin1.id = "spin1";
    spin1.kind = "spin";
    spin1.params = { 1.25 };
    EXPECT_DOUBLE_EQ(Ability_Window(spin1), 1.25);
    AbilityDef h;
    h.id = "slam";
    h.kind = "heavy";
    h.cooldown = 10.0;
    AbilityRuntime r;
    ASSERT_TRUE(Ability_Start(r, h, 50.0));
    EXPECT_DOUBLE_EQ(r.activeUntil, 50.0) << "an instant kind has no window";
    EXPECT_FALSE(Ability_Active(r, 50.0));
    EXPECT_DOUBLE_EQ(Ability_CooldownLeft(r, 55.0), 5.0);
}

TEST(Ability, HudTextShowsTheCooldown) { // (#3433) slice B: the hotbar's label
    ASSERT_TRUE(Skills_LoadText(R"(
skill blades "Blades" combat
perk whirlwind_ks blades 1 1 1 "Whirlwind" "An ability"
kind whirlwind_ks ability
ability whirlwind_ks whirlwind
family whirlwind_ks blades
ability_def whirlwind blades 30 8.0 spin 1.2 1.8
)"));
    SkillState s;
    s.ranks["whirlwind_ks"] = 1;
    ASSERT_TRUE(Skills_BindAbility(s, "blades", "whirlwind_ks"));
    const AbilityDef* d = Skills_FindAbility("whirlwind");
    ASSERT_NE(d, nullptr);
    AbilityRuntime r;
    ASSERT_TRUE(Ability_Start(r, *d, 0.0)); // cooldown 8.0 s from now = 0
    EXPECT_EQ(Ability_HudText(s, "blades", r, 0.0), "Whirlwind 8.0 s");
    EXPECT_EQ(Ability_HudText(s, "blades", r, 8.0), "Whirlwind");
    EXPECT_EQ(Ability_HudText(s, "mining", r, 0.0), "") << "unbound family";
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt")); // later tests must not see the swap
}
#endif
