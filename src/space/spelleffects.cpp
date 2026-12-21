#include "spelleffects.h"

#include <string>
#include <vector>
#include <cstdio>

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

// ---- The handlers of phase 1 (#2596; spec 4.3) ----

#include "animals.h"
#include "combat.h"
#include "conjurefield.h"
#include "hostserver.h"
#include "mana.h"
#include "netproto.h"
#include "player.h"
#include "playersession.h"
#include "simclock.h"
#include "spellfx.h"
#include "spellhost.h"
#include "spellworld.h"
#include "survival.h"
#include "worldtypes.h"

#include <algorithm>

DamageEvent SpellEffects_DamageOf(const SpellToken& t, int powerPermille) {
    DamageEvent e;
    e.amount = (float)t.damage * (float)powerPermille / 1000.0f;
    e.kind = DamageKind::Other;
    e.type = t.damageType >= 0 ? (DamageType)t.damageType : DamageType::Blunt;
    e.status = (StatusKind)t.status;
    e.parryable = false;
    return e;
}

float SpellEffects_Healed(float health, const SpellToken& t, int powerPermille) {
    return std::min(100.0f, health + (float)t.heal * (float)powerPermille / 1000.0f);
}

namespace {
// (#2820) Damage on another player: only where the server's rule lets it (SpellWorld_Hostile: pvp on, another team, no claim
// protecting the target; the interpreter asked already, the server's copy is asked again here), never on the caster. The
// target's own shield and resistances apply as for any hit; a parry does not turn a spell.
void DamagePlayer(SpellEffectArgs& a) {
    if (!a.world || a.target.id == a.caster->id || !SpellWorld_Hostile(*a.world, a.caster->id, a.target.id)) return;
    DamageEvent ev = SpellEffects_DamageOf(*a.token, a.powerPermille);
    ev.sourceId = (NetId)a.caster->id;
    uint64_t body = 0;
    Vector3 feet{};
    if (SpellWorld_Feet(*a.world, a.caster->id, body, feet)) {
        if (const Planetoid* b = Planetoid::findNet(body)) { ev.hasSource = true; ev.source = b->toWorldD(DVec3(feet)); }
    }
    if (a.target.id == kSpellLocalCaster) Combat_Damage(LocalSession(), ev);                          // the host's own player
    else if (gAnimalDamageRemote) gAnimalDamageRemote((uint32_t)a.target.id, ev);                    // a joined one: the server's copy, and the hit to its client
}

// Damage reaches creatures, and players the caster may hurt (above).
void Damage(SpellEffectArgs& a) {
    if (!a.token || !a.caster) return;
    if (a.target.kind == SpellTarget::Player) { DamagePlayer(a); return; }
    if (a.target.kind != SpellTarget::Creature) return;
    const DamageEvent ev = SpellEffects_DamageOf(*a.token, a.powerPermille);
    if (a.caster->conn != 0) { Host_HitCreature((uint32_t)a.caster->id, a.target.id, ev); return; }   // a joined player's: the host's checks, credit and drops
    const int i = Animals_FindNet(a.target.id);
    if (i >= 0) Animals_HitEvent(i, ev);
}

void Heal(SpellEffectArgs& a) {
    if (!a.token || !a.caster || a.target.kind != SpellTarget::Player) return;
    SurvivalState* s = nullptr;
    if (a.target.id == a.caster->id) s = a.caster->survival;
    else if (a.world) {
        SpellCaster other; std::string item, data;
        if (SpellWorld_Caster(*a.world, a.target.id, other, item, data)) s = other.survival;
    }
    if (s && !s->dead) s->health = SpellEffects_Healed(s->health, *a.token, a.powerPermille);
}

void Light(SpellEffectArgs& a) {
    if (!a.token || !a.caster) return;
    const int tenths = a.token->lightTenths * a.ctx.durationPermille / 1000;   // (#2899) the duration modifier
    SpellFx_Light(a.caster->player ? a.caster->player->nearest : nullptr, a.at.toFloat(), a.token->lightDm, tenths,
                  a.token->kind >= 0 ? Mana_Kind(a.token->kind).colour : 0xFFFFFFu);
    // (#2597) and on the clients near it (the colour comes from the token's mana kind there)
    if (a.world) SpellWorld_SendFx(a.caster->id, a.castId, kNetSpellFxLight, a.token->code, a.at, a.target.id, a.token->lightDm, tenths);
}

constexpr float kConjureRadiusM = 6.0f;    // m (GUESS: kConjuredFieldMaxRadius)
constexpr double kConjureSeconds = 60.0;   // s (GUESS: a minute)

// (#5127) Conjure: a timed mana field of the token's `kind` at `at`.
void Conjure(SpellEffectArgs& a) {
    if (!a.token || !a.caster) return;
    const int kind = a.token->kind;   // the token's `kind` param, a Mana_Find index
    if (kind < 0) { printf("spelleffects: conjure token '%s' has no mana kind; nothing conjured\n", a.token->id.c_str()); return; }
    Planetoid* body = Planetoid::findNet(a.ctx.body);   // the caster's body NetId
    if (!body) return;
    ConjuredField_Conjure(*body, a.at.toFloat(), kConjureRadiusM, kConjureSeconds, SimTime(), kind);
}
}

void SpellEffects_RegisterBuiltins() {
    SpellEffects_Register("damage", Damage);
    SpellEffects_Register("heal", Heal);
    SpellEffects_Register("light", Light);
    SpellEffects_Register("conjure", Conjure);
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

#include <memory>

#include "conjurefield.h"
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

namespace {
const SpellToken& Tok(const char* id) { return SpellTokens_All()[SpellTokens_Find(id)]; }
void Builtins() {
    ASSERT_TRUE(Mana_Load());
    ASSERT_TRUE(SpellTokens_Load());
    SpellEffects_Clear();
    SpellEffects_RegisterBuiltins();
}
}

TEST(SpellEffects, BurnDamageScalesWithPower) {
    Builtins();
    const DamageEvent e = SpellEffects_DamageOf(Tok("burn"), 1000);
    EXPECT_FLOAT_EQ(e.amount, 12.0f);
    EXPECT_EQ(e.type, DamageType::Heat);
    EXPECT_EQ(e.status, StatusKind::Burn);
    EXPECT_EQ(e.kind, DamageKind::Other);
    EXPECT_FLOAT_EQ(SpellEffects_DamageOf(Tok("burn"), 1500).amount, 18.0f);
    SpellEffects_Clear();
}

TEST(SpellEffects, HealCapsAt100AndSkipsTheDead) {
    Builtins();
    SurvivalState sv; sv.health = 40.0f;
    SpellCaster c; c.id = 7; c.survival = &sv;
    SpellEffectArgs a; a.token = &Tok("heal"); a.caster = &c; a.target.kind = SpellTarget::Player; a.target.id = 7;
    SpellEffects_Run(a);
    EXPECT_FLOAT_EQ(sv.health, 65.0f);
    SpellEffects_Run(a); SpellEffects_Run(a);
    EXPECT_FLOAT_EQ(sv.health, 100.0f) << "capped";
    sv.health = 0.0f; sv.dead = true;
    SpellEffects_Run(a);
    EXPECT_FLOAT_EQ(sv.health, 0.0f) << "the dead are not healed";
    sv.dead = false; sv.health = 40.0f;
    a.target.kind = SpellTarget::Creature;
    SpellEffects_Run(a);
    EXPECT_FLOAT_EQ(sv.health, 40.0f) << "a creature target is not the caster";
    a.target.kind = SpellTarget::Player; a.caster = nullptr;
    SpellEffects_Run(a);
    EXPECT_FLOAT_EQ(sv.health, 40.0f) << "no caster: nothing";
    SpellEffects_Clear();
}

TEST(SpellEffects, LightAddsAnFxLight) {
    Builtins();
    SpellFx_Clear();
    SpellCaster c; c.id = 7;
    SpellEffectArgs a; a.token = &Tok("light"); a.caster = &c;
    SpellEffects_Run(a);
    EXPECT_EQ(SpellFx_LightCount(), 1);
    SpellFx_Clear();
    SpellEffects_Clear();
}

TEST(SpellEffects, ConjureBuildsAFieldOfTheTokensKind) {
    Builtins();
    ConjuredField_Clear();
    auto body = std::make_unique<Planetoid>("unit", DVec3{}, Vector3{}, 1.0f, 46u, 60000.0f);
    body->netId = 464646;
    SpellCaster c; c.id = 7;
    SpellEffectArgs a; a.token = &Tok("conjure"); a.caster = &c;
    a.ctx.body = 464646; a.at = DVec3{ 1.0, 2.0, 3.0 };
    SpellEffects_Run(a);
    EXPECT_EQ(ConjuredField_Count(), 1);
    EXPECT_EQ(ConjuredField_KindInBox(body->id, { 1.0f, 2.0f, 3.0f }, { 1.0f, 2.0f, 3.0f }), Mana_Find("fire"));
    ConjuredField_Clear();
    SpellEffects_Clear();
}

TEST(SpellEffects, ConjureWithUnknownKindIsANoOp) {
    Builtins();
    ConjuredField_Clear();
    SpellToken t; t.id = "conjure_x"; t.code = "cz"; t.cls = TokenClass::Effect; t.kind = -1; t.area = 1;   // the marker, no kind
    SpellCaster c; c.id = 7;
    SpellEffectArgs a; a.token = &t; a.caster = &c; a.ctx.body = 464646;
    SpellEffects_Run(a);
    EXPECT_EQ(ConjuredField_Count(), 0);
    SpellEffects_Clear();
}

TEST(SpellEffects, BuiltinsRegisterOnce) {
    Builtins();
    SpellEffects_RegisterBuiltins();
    SurvivalState sv; sv.health = 40.0f;
    SpellCaster c; c.id = 7; c.survival = &sv;
    SpellEffectArgs a; a.token = &Tok("heal"); a.caster = &c; a.target.kind = SpellTarget::Player; a.target.id = 7;
    SpellEffects_Run(a);
    EXPECT_FLOAT_EQ(sv.health, 65.0f) << "one heal handler, not two";
    SpellEffects_Clear();
}
#endif
