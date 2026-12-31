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
#include "claims.h"
#include "combat.h"
#include "conjurefield.h"
#include "gameui.h"
#include "headless.h"
#include "hostserver.h"
#include "mana.h"
#include "net.h"
#include "netproto.h"
#include "player.h"
#include "playersession.h"
#include "projectiles.h"
#include "simclock.h"
#include "skillplay.h"
#include "spellfx.h"
#include "spellhost.h"
#include "spellworld.h"
#include "survival.h"
#include "worldtypes.h"

#include <raymath.h>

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
    if (a.caster->conn != 0) { Host_SpellHitCreature((uint32_t)a.caster->id, a.target.id, ev); return; }   // a joined player's: the host's checks, credit, drops and XP
    const int i = Animals_FindNet(a.target.id);
    if (i >= 0) SkillPlay_SpellHitCreature(i, ev);                                                   // (#3675) pays Arcane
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

constexpr float kConjureRadiusM = 2.0f;    // m (GUESS: under a touch's 3 m reach)
constexpr float kConjureClearM = 1.0f;     // m kept free of players and animals beyond the radius (GUESS)
constexpr double kConjureSeconds = 60.0;   // s (GUESS: a minute)

// (#5127, #343) Does the field's sphere reach a claim the caster's team may not act in? Probes the centre and the six axis
// ends. A joined player's: the host's rule (ops may); the local player's: the same rule by team.
bool ConjureClaimed(const SpellCaster& caster, const Planetoid& body, Vector3 centre) {
    const float r = kConjureRadiusM;
    const Vector3 offsets[7] = { { 0, 0, 0 }, { r, 0, 0 }, { -r, 0, 0 }, { 0, r, 0 }, { 0, -r, 0 }, { 0, 0, r }, { 0, 0, -r } };
    for (const Vector3& o : offsets) {
        const Vector3 p = Vector3Add(centre, o);
        if (caster.id < kSpellLocalCaster) {
            if (Host_SpellClaimBlocks((uint32_t)caster.id, body.netId, p)) return true;
        } else if (const Claim* c = Claims_At(body.name, p)) {
            if (!Claims_Allows(c->team, caster.team)) return true;
        }
    }
    return false;
}

// (#5127) Is a player or an animal close enough to be shut inside the field? The field is solid to players.
bool ConjureOccupied(const Planetoid& body, Vector3 centre) {
    const float clear = kConjureRadiusM + kConjureClearM;
    const auto player = [&](Vector3 feet) {   // the capsule's axis, feet to head
        const Vector3 up = Vector3Normalize(feet);
        const float h = std::clamp(Vector3DotProduct(Vector3Subtract(centre, feet), up), 0.0f, kProjPlayerHeight);
        return Vector3Distance(centre, Vector3Add(feet, Vector3Scale(up, h))) < clear;
    };
    const Player& local = LocalSession().player;   // (a dedicated server has none)
    if (!(gHeadless && gNetRole == NetRole::Host) && local.nearest == &body && player(body.toLocalD(local.position).toFloat())) return true;
    for (const AnimalTarget& t : gAnimalTargets) if (t.body == body.netId && player(t.local)) return true;   // joined players
    for (int i = 0; i < Animals_Count(); ++i)
        if (Animals_Body(i) == body.name && Vector3Distance(Animals_Position(i), centre) < clear) return true;
    return false;
}

// (#5330) Why a cast did nothing, to its caster: a toast for the host's own player, a chat line to a joined one (the path of the
// host's other refusals).
void TellCaster(const SpellCaster& caster, const char* why) {
    if (caster.id == kSpellLocalCaster) GameUI_Toast(why);
    else if (caster.id != 0) Host_Say(why, 0, (uint32_t)caster.id);   // (to session 0 it would go to everyone)
}

// (#5127) Conjure: a timed mana field of the token's `kind` at `at`.
void Conjure(SpellEffectArgs& a) {
    if (!a.token || !a.caster) return;
    const int kind = a.token->kind;   // the token's `kind` param, a Mana_Find index
    if (kind < 0) {
        printf("spelleffects: conjure token '%s' has no mana kind; nothing conjured\n", a.token->id.c_str());
        TellCaster(*a.caster, "Nothing was conjured: the spell has no mana kind");
        return;
    }
    Planetoid* body = Planetoid::findNet(a.ctx.body);   // the caster's body NetId
    if (!body) return;
    const Vector3 at = a.at.toFloat();
    if (ConjureClaimed(*a.caster, *body, at)) { TellCaster(*a.caster, "Nothing was conjured: it would reach claimed land"); return; }
    if (ConjureOccupied(*body, at)) { TellCaster(*a.caster, "Nothing was conjured: a player or an animal is too close"); return; }
    ConjuredField_Conjure(*body, at, kConjureRadiusM, kConjureSeconds, SimTime(), kind);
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
#include "gameui.h"
#include "mana.h"
#include "unit_helpers.h"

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

namespace {
// A body, no claims, fields, animals or players near: all restored on the way out, also after a failed ASSERT.
struct ConjureRig {
    std::unique_ptr<Planetoid> body = std::make_unique<Planetoid>("unit", DVec3{}, Vector3{}, 1.0f, 46u, 60000.0f);
    Planetoid* savedNearest = LocalSession().player.nearest;
    DVec3 savedPosition = LocalSession().player.position;
    ConjureRig() { body->netId = 464646; Clear(); }
    ~ConjureRig() {
        Clear();
        LocalSession().player.nearest = savedNearest;
        LocalSession().player.position = savedPosition;
        SpellEffects_Clear();
    }
    static void Clear() {
        ConjuredField_Clear();
        Claims_Reset();
        Animals_Reset();
        gAnimalTargets.clear();
        LocalSession().player.nearest = nullptr;
    }
    // Casts `token` at `at`; how many fields stand afterwards (each cast starts with none).
    int Cast(SpellCaster& caster, const SpellToken& token, Vector3 at) {
        ConjuredField_Clear();
        SpellEffectArgs a; a.token = &token; a.caster = &caster; a.ctx.body = body->netId; a.at = DVec3(at);
        SpellEffects_Run(a);
        return ConjuredField_Count();
    }
};
}

TEST(SpellEffects, ConjureBuildsAFieldOfTheTokensKind) {
    Builtins();
    ConjureRig rig;
    SpellCaster c; c.id = 7;
    EXPECT_EQ(rig.Cast(c, Tok("conjure"), { 1.0f, 2.0f, 3.0f }), 1);
    const auto fields = ConjuredField_InBox(rig.body->id, { 1.0f, 2.0f, 3.0f }, { 1.0f, 2.0f, 3.0f });
    ASSERT_EQ(fields.size(), 1u);
    EXPECT_EQ(fields[0].kind, Mana_Find("fire"));
}

TEST(SpellEffects, ConjureWithUnknownKindIsANoOp) {
    Builtins();
    ConjureRig rig;
    SpellToken t; t.id = "conjure_x"; t.code = "cz"; t.cls = TokenClass::Effect; t.kind = -1; t.area = 1;   // the marker, no kind
    SpellCaster c; c.id = 7;
    EXPECT_EQ(rig.Cast(c, t, { 1.0f, 2.0f, 3.0f }), 0);
}

TEST(SpellEffects, ConjureKeepsOutOfOtherTeamsClaims) {
    Builtins();
    ConjureRig rig;
    std::string why;
    // Up is +x at this claim, so its 50 m run along y and z.
    ASSERT_NE(Claims_Make(2, 99, "unit", { 1000.0f, 0.0f, 0.0f }, 50.0f, 1000, why), 0u) << why;
    SpellCaster host; host.id = kSpellLocalCaster; host.team = 1;
    SpellCaster joined; joined.id = 7;
    for (SpellCaster* c : { &host, &joined }) {
        EXPECT_EQ(rig.Cast(*c, Tok("conjure"), { 1000.0f, 0.0f, 0.0f }), 0) << "inside, caster " << c->id;
        EXPECT_EQ(rig.Cast(*c, Tok("conjure"), { 1000.0f, 51.0f, 0.0f }), 0) << "the sphere reaches in, caster " << c->id;
        EXPECT_EQ(rig.Cast(*c, Tok("conjure"), { 1000.0f, 53.0f, 0.0f }), 1) << "clear of it, caster " << c->id;
    }
    host.team = 2;
    EXPECT_EQ(rig.Cast(host, Tok("conjure"), { 1000.0f, 0.0f, 0.0f }), 1) << "its own team's claim";
}

TEST(SpellEffects, ConjureShutsNobodyIn) {
    Builtins();
    ConjureRig rig;
    SpellCaster c; c.id = kSpellLocalCaster;
    const Vector3 feet{ 1000.0f, 0.0f, 0.0f };   // up is +x
    const Vector3 near{ 1000.0f, 2.9f, 0.0f }, far{ 1000.0f, 3.1f, 0.0f }, overhead{ 1004.0f, 0.0f, 0.0f };
    // The local player.
    LocalSession().player.nearest = rig.body.get();
    LocalSession().player.position = rig.body->toWorldD(DVec3(feet));
    EXPECT_EQ(rig.Cast(c, Tok("conjure"), near), 0);
    EXPECT_EQ(rig.Cast(c, Tok("conjure"), overhead), 0) << "2.3 m over its head";
    EXPECT_EQ(rig.Cast(c, Tok("conjure"), far), 1);
    LocalSession().player.nearest = nullptr;
    // A joined player.
    gAnimalTargets.push_back({ rig.body->netId, feet, 7 });
    EXPECT_EQ(rig.Cast(c, Tok("conjure"), near), 0);
    EXPECT_EQ(rig.Cast(c, Tok("conjure"), far), 1);
    gAnimalTargets.clear();
    // An animal.
    FILE* f = UnitTest::ScratchFile();
    fprintf(f, "animal thornback unit 1000 0 0 0 500 1 0 0 0\n");
    rewind(f);
    char tok[64];
    while (fscanf(f, " %63s", tok) == 1) Animals_LoadLine(tok, f);
    fclose(f);
    ASSERT_EQ(Animals_Count(), 1);
    EXPECT_EQ(rig.Cast(c, Tok("conjure"), near), 0);
    EXPECT_EQ(rig.Cast(c, Tok("conjure"), far), 1);
}

TEST(SpellEffects, ConjureTellsTheLocalCasterWhyItWasRefused) {
    Builtins();
    ConjureRig rig;
    SpellCaster host; host.id = kSpellLocalCaster;
    const Vector3 at{ 1000.0f, 0.0f, 0.0f };
    SpellToken unknown; unknown.id = "conjure_x"; unknown.code = "cz"; unknown.cls = TokenClass::Effect; unknown.kind = -1; unknown.area = 1;
    int toasts = GameUI_TestToastCount();
    EXPECT_EQ(rig.Cast(host, Tok("conjure"), at), 1);
    EXPECT_EQ(GameUI_TestToastCount(), toasts) << "a field that stands says nothing";
    EXPECT_EQ(rig.Cast(host, unknown, at), 0);
    EXPECT_EQ(GameUI_TestToastCount(), ++toasts) << "unknown kind";
    gAnimalTargets.push_back({ rig.body->netId, at, 7 });
    EXPECT_EQ(rig.Cast(host, Tok("conjure"), at), 0);
    EXPECT_EQ(GameUI_TestToastCount(), ++toasts) << "somebody too close";
    SpellCaster joined; joined.id = 7;
    EXPECT_EQ(rig.Cast(joined, Tok("conjure"), at), 0);
    EXPECT_EQ(GameUI_TestToastCount(), toasts) << "a joined player's refusal is not the host's toast";
    gAnimalTargets.clear();
    std::string why;
    ASSERT_NE(Claims_Make(2, 99, "unit", at, 50.0f, 1000, why), 0u) << why;
    host.team = 1;
    EXPECT_EQ(rig.Cast(host, Tok("conjure"), at), 0);
    EXPECT_EQ(GameUI_TestToastCount(), ++toasts) << "claimed land";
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
