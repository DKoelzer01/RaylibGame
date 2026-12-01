// (#2596, the spell grammar #2578; spec 4.4) The world side of a cast: who the casters are (the local session or a host's remote
// player) and what a spell does to the world (aim, touch, tests, effects). Positions and directions are body-local on the body the
// caster stands on. spellhost.cpp uses these unless a test rig is set.

#include "spellworld.h"

#include "animals.h"
#include "hostserver.h"
#include "playerrecord.h"
#include "playersession.h"
#include "scene.h"
#include "simclock.h"
#include "spellcarriers.h"
#include "spelleffects.h"
#include "spellfx.h"
#include "spelltokens.h"
#include "survival.h"
#include "worldtypes.h"

#include "netproto.h"

#include <raymath.h>

#include <algorithm>

bool SpellWorld_Caster(Scene& world, uint64_t id, SpellCaster& out, std::string& heldItem, std::string& heldData) {
    (void)world;
    out = SpellCaster{};
    heldItem.clear();
    heldData.clear();
    if (id == kSpellLocalCaster) {
        PlayerSession& s = LocalSession();
        out.id = id;
        out.magic = &s.magic;
        out.survival = &s.survival;
        out.inventory = &s.inventory;
        out.player = &s.player;
        out.team = Teams_Of(PlayerId_Local());
        out.conn = 0;
        const int cell = Inventory::kGrid + s.hotbar.selected;
        const std::vector<InvSlot>& g = s.inventory.grid();
        if (cell >= 0 && cell < (int)g.size()) {
            heldItem = g[cell].id;
            heldData = g[cell].data;
        }
        return true;
    }
    if (id < kSpellLocalCaster) {
        HostSpellCaster h;
        if (!Host_SpellCaster((uint32_t)id, h)) return false;
        out.id = id;
        out.magic = h.magic;
        out.survival = h.survival;
        out.inventory = h.inventory;
        out.player = h.player;
        out.team = h.team;
        out.conn = h.conn;
        heldItem = h.held;
        heldData = h.heldData;
        return true;
    }
    return false;
}

// The caster's feet and view direction, body-local. False: not on a body, or no such caster.
static bool FeetAndDir(Scene& world, uint64_t caster, Vector3& feet, Vector3& dir) {
    if (caster == kSpellLocalCaster) {
        Player& p = LocalSession().player;
        if (!p.nearest) return false;
        feet = p.nearest->toLocalOf(p.position, world.renderOrigin);
        dir = Vector3Normalize(p.nearest->dirToLocal(p.forward));
        return true;
    }
    if (caster < kSpellLocalCaster) {
        HostSpellCaster h;
        if (!Host_SpellCaster((uint32_t)caster, h) || h.body == 0) return false;
        feet = h.feet;
        dir = Vector3Normalize(h.forwardLocal);
        return true;
    }
    return false;
}

bool SpellWorld::Alive(uint64_t caster) {
    SpellCaster c;
    std::string item, data;
    if (!SpellWorld_Caster(world_, caster, c, item, data)) return false;
    return c.survival != nullptr && !c.survival->dead;
}

void SpellWorld::Aim(uint64_t caster, DVec3& eye, Vector3& dir) {
    Vector3 feet{}, d{};
    if (!FeetAndDir(world_, caster, feet, d)) return;
    const Vector3 up = Vector3Normalize(feet);
    eye = DVec3(Vector3Add(feet, Vector3Scale(up, kSpellEyeHeightM)));
    dir = d;
}

bool SpellWorld::Touch(const SpellCtx& from, float reachM, SpellTarget& hit, DVec3& at) {
    at = DVec3(from.origin.x + (double)from.dir.x * (double)reachM,
               from.origin.y + (double)from.dir.y * (double)reachM,
               from.origin.z + (double)from.dir.z * (double)reachM);
    hit = SpellTarget{};
    if (from.hint == 0) return false;
    if (from.caster < kSpellLocalCaster) {
        Vector3 a{};
        if (!Host_SpellTouch((uint32_t)from.caster, from.hint, from.origin.toFloat(), reachM + kSpellTouchSlackM, a)) return false;
        at = DVec3(a);
    } else {
        const int i = Animals_FindNet(from.hint);
        if (i < 0) return false;
        const Planetoid* nearest = LocalSession().player.nearest;
        if (!nearest) return false;
        if (Animals_Body(i) != nearest->name) return false;
        const Vector3 pos = Animals_Position(i);
        if (Vector3Distance(pos, from.origin.toFloat()) > reachM + kSpellTouchSlackM) return false;
        at = DVec3(pos);
    }
    hit.kind = SpellTarget::Creature;
    hit.id = from.hint;
    return true;
}

bool SpellWorld::Test(const SpellCtx& ctx, SpellCond cond) {
    switch (cond) {
    case SpellCond::Hurt: {
        SpellCaster c;
        std::string item, data;
        if (!SpellWorld_Caster(world_, ctx.caster, c, item, data)) return false;
        // GUESS: "hurt" is the caster's own health below full.
        return c.survival != nullptr && c.survival->health < 100.0f;
    }
    case SpellCond::Creature: {
        if (ctx.target.kind != SpellTarget::None) return ctx.target.kind == SpellTarget::Creature;   // a payload: what its trigger met
        // (#2767) At the cast press: the creature the caster aims at (the hint), alive on its body and near enough.
        SpellTarget hit;
        DVec3 at;
        return Touch(ctx, kIfCreatureRangeM - kSpellTouchSlackM, hit, at);
    }
    case SpellCond::None:
    default:
        return true;
    }
}

void SpellWorld::Apply(const SpellCtx& ctx, const SpellTarget& target, const DVec3& at, int effectToken, int powerPermille, uint32_t castId) {
    if (effectToken < 0 || effectToken >= (int)SpellTokens_All().size()) return;
    SpellCaster c;
    std::string item, data;
    if (!SpellWorld_Caster(world_, ctx.caster, c, item, data)) return;
    SpellEffectArgs a;
    a.token = &SpellTokens_All()[effectToken];
    a.ctx = ctx;
    a.target = target;
    a.at = at;
    a.powerPermille = powerPermille;
    a.castId = castId;
    a.caster = &c;
    a.world = &world_;
    SpellEffects_Run(a);
    if (c.player && c.player->nearest) SpellFx_Deliver(a.token->code, *c.player->nearest, at.toFloat());
    SpellWorld_SendFx(ctx.caster, castId, kNetSpellFxDeliver, a.token->code, at, target.id, 0, 0);   // (#2597) and on the clients near it
}

void SpellWorld_SendFx(uint64_t caster, uint32_t castId, int kind, const std::string& code, const DVec3& at, uint64_t target, int a, int b) {
    MsgSpellFx m;
    if (caster == kSpellLocalCaster) {
        const Planetoid* body = LocalSession().player.nearest;
        m.body = body ? body->netId : 0;
    } else if (caster < kSpellLocalCaster) {
        HostSpellCaster h;
        if (Host_SpellCaster((uint32_t)caster, h)) m.body = h.body;
    }
    if (m.body == 0) return;
    m.castId = castId; m.kind = (uint8_t)kind;
    m.code[0] = code.size() > 0 ? code[0] : 0; m.code[1] = code.size() > 1 ? code[1] : 0;
    m.x = at.x; m.y = at.y; m.z = at.z; m.target = target;
    m.a = (uint16_t)std::min(65535, std::max(0, a)); m.b = (uint16_t)std::min(65535, std::max(0, b));
    Host_SpellFx(caster, m);
}

uint32_t SpellWorld::Launch(const SpellCtx& from, int carrierToken, int manaKind, uint8_t finds, uint32_t castId) {
    (void)castId;
    if (carrierToken < 0 || carrierToken >= (int)SpellTokens_All().size()) return 0;
    // The interpreter's context names no body: a bolt flies on the body its caster stands on now.
    SpellCtx ctx = from;
    uint32_t session = 0;                // ProjHit numbering: 0 the local player, else a remote's session
    if (from.caster == kSpellLocalCaster) {
        const Planetoid* body = LocalSession().player.nearest;
        ctx.body = body ? body->netId : 0;
    } else if (from.caster < kSpellLocalCaster) {
        HostSpellCaster h;
        ctx.body = Host_SpellCaster((uint32_t)from.caster, h) ? h.body : 0;
        session = (uint32_t)from.caster;
    }
    if (ctx.body == 0) return 0;
    // The ends of bolts go to the cast host, queued for its next step: the sim tick steps the shots (Animals_Update) before
    // SpellHost_Step, so an arrival is applied on the tick of the hit.
    SpellCarriers_Init([](const SpellCarrierEnd& e) { SpellHost_OnCarrier(e.carrier, e.what, e.target, e.at, SimTick()); });
    return SpellCarriers_Launch(ctx, SpellTokens_All()[carrierToken], manaKind, finds, false, session);
}

DVec3 SpellWorld::EndCarrier(uint32_t carrier) { return SpellCarriers_End(carrier); }

// ---- P6 (#2820): other players ----

// STUBS (#2820): the tests come first.
bool SpellWorld_HostileRule(bool pvp, int casterTeam, int targetTeam, bool claimProtects) {
    (void)pvp; (void)casterTeam; (void)targetTeam; (void)claimProtects;
    return false;
}

bool SpellWorld_ClaimProtects(const std::string& body, Vector3 local, int casterTeam, int targetTeam) {
    (void)body; (void)local; (void)casterTeam; (void)targetTeam;
    return false;
}

bool SpellWorld_Hostile(Scene& world, uint64_t caster, uint64_t player) {
    (void)world; (void)caster; (void)player;
    return false;
}

void SpellWorld_Players(Scene& world, uint64_t body, std::vector<SpellPlayerAt>& out) {
    (void)world; (void)body;
    out.clear();
}

bool SpellWorld_PickPlayer(const std::vector<SpellPlayerAt>& players, uint64_t caster, uint64_t body, Vector3 origin, Vector3 dir,
                           float reachM, uint64_t& id, Vector3& at) {
    (void)players; (void)caster; (void)body; (void)origin; (void)dir; (void)reachM; (void)id; (void)at;
    return false;
}

bool SpellWorld::Hostile(uint64_t caster, uint64_t player) { return SpellWorld_Hostile(world_, caster, player); }

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#2820; spec build/spec-spell-phase2.md 8.1, suite SpellHost: the rules of spells on other players) ----
#include <gtest/gtest.h>

#include "claims.h"

TEST(SpellHost, HostileNeedsPvpAndAnotherTeam) {
    // The four combinations of pvp and team.
    EXPECT_FALSE(SpellWorld_HostileRule(false, 1, 1, false)) << "pvp off, a teammate";
    EXPECT_FALSE(SpellWorld_HostileRule(false, 1, 2, false)) << "pvp off, another team";
    EXPECT_FALSE(SpellWorld_HostileRule(true, 1, 1, false)) << "pvp on, a teammate";
    EXPECT_TRUE(SpellWorld_HostileRule(true, 1, 2, false)) << "pvp on, another team";
    // Team 0 is no team: nobody's teammate.
    EXPECT_TRUE(SpellWorld_HostileRule(true, 0, 0, false));
    EXPECT_TRUE(SpellWorld_HostileRule(true, 0, 2, false));
    EXPECT_TRUE(SpellWorld_HostileRule(true, 1, 0, false));
    EXPECT_FALSE(SpellWorld_HostileRule(false, 0, 0, false));
    // A claim that protects the target ends it, whatever else holds.
    EXPECT_FALSE(SpellWorld_HostileRule(true, 1, 2, true));
    EXPECT_FALSE(SpellWorld_HostileRule(true, 0, 0, true));

    // Which claims protect. Team 2 holds a claim 100 m across at A, team 3 one at B (far from A), on "terra".
    Claims_Reset();
    const Vector3 a{ 1000.0f, 0.0f, 0.0f }, b{ 0.0f, 1000.0f, 0.0f }, open{ 0.0f, 0.0f, 1000.0f };
    std::string why;
    ASSERT_NE(Claims_Make(2, 99, "terra", a, 50.0f, 1000, why), 0u) << why;
    ASSERT_NE(Claims_Make(3, 99, "terra", b, 50.0f, 1000, why), 0u) << why;
    const Vector3 inA{ 1000.0f, 10.0f, 0.0f }, inB{ 10.0f, 1000.0f, 0.0f };
    EXPECT_TRUE(SpellWorld_ClaimProtects("terra", inA, 1, 2)) << "the target stands in its own team's claim";
    EXPECT_FALSE(SpellWorld_ClaimProtects("terra", open, 1, 2)) << "open land protects nobody";
    EXPECT_FALSE(SpellWorld_ClaimProtects("luna", inA, 1, 2)) << "another body";
    EXPECT_TRUE(SpellWorld_ClaimProtects("terra", inB, 1, 2)) << "a third team's claim the caster may not act in";
    EXPECT_FALSE(SpellWorld_ClaimProtects("terra", inB, 3, 2)) << "an intruder in the caster's own claim is not protected";
    EXPECT_TRUE(SpellWorld_ClaimProtects("terra", inA, 3, 2)) << "the claim's own team is protected in it";
    Claims_SetAlly(2, 1, true);   // team 2 lets team 1 build on its claims
    EXPECT_TRUE(SpellWorld_ClaimProtects("terra", inA, 1, 2)) << "an ally may build there, not hurt its owners";
    Claims_SetAlly(3, 1, true);
    EXPECT_FALSE(SpellWorld_ClaimProtects("terra", inB, 1, 2)) << "where the caster's team may act, a stranger is not protected";
    // The whole rule with a claim: pvp on, other teams, the target at home.
    EXPECT_FALSE(SpellWorld_HostileRule(true, 1, 2, SpellWorld_ClaimProtects("terra", inA, 1, 2)));
    EXPECT_TRUE(SpellWorld_HostileRule(true, 1, 2, SpellWorld_ClaimProtects("terra", open, 1, 2)));
    Claims_Reset();
}

TEST(SpellHost, TouchFindsAPlayerWhenNoCreatureIsHinted) {
    // A body whose up is +x here. The caster (1) stands at 1000 m; its aim leaves from the eye, level, along +z.
    const uint64_t body = 77;
    const Vector3 eye{ 1000.0f + kSpellEyeHeightM, 0.0f, 0.0f }, dir{ 0.0f, 0.0f, 1.0f };
    std::vector<SpellPlayerAt> players;
    players.push_back({ 1, body, Vector3{ 1000.0f, 0.0f, 0.0f } });    // the caster: the aim starts inside its own capsule
    uint64_t id = 0;
    Vector3 at{};
    EXPECT_FALSE(SpellWorld_PickPlayer(players, 1, body, eye, dir, 3.0f, id, at)) << "a touch never finds its caster";

    players.push_back({ 9, body, Vector3{ 1000.0f, 0.0f, 2.0f } });    // a player 2 m ahead
    ASSERT_TRUE(SpellWorld_PickPlayer(players, 1, body, eye, dir, 3.0f, id, at));
    EXPECT_EQ(id, 9u);
    EXPECT_NEAR(at.z, 2.0f, 0.01f) << "the point of the aim nearest to it";
    EXPECT_NEAR(at.x, eye.x, 0.01f);

    players.push_back({ 8, body, Vector3{ 1000.0f, 0.0f, 2.8f } });    // another behind it, a lower id: the nearer one still
    ASSERT_TRUE(SpellWorld_PickPlayer(players, 1, body, eye, dir, 3.0f, id, at));
    EXPECT_EQ(id, 9u) << "the nearest along the aim";
    players.push_back({ 4, body, Vector3{ 1000.0f, 0.0f, 2.0f } });    // two at the same place: the lower id
    ASSERT_TRUE(SpellWorld_PickPlayer(players, 1, body, eye, dir, 3.0f, id, at));
    EXPECT_EQ(id, 4u);

    // Out of reach, off the line, on another body, above the head: nothing.
    std::vector<SpellPlayerAt> one{ { 9, body, Vector3{ 1000.0f, 0.0f, 5.0f } } };
    EXPECT_FALSE(SpellWorld_PickPlayer(one, 1, body, eye, dir, 3.0f, id, at)) << "5 m away, a 3 m touch";
    EXPECT_TRUE(SpellWorld_PickPlayer(one, 1, body, eye, dir, 4.6f, id, at)) << "the capsule's near side is within 4.6 m";
    one[0].feet = Vector3{ 1000.0f, 1.0f, 2.0f };
    EXPECT_FALSE(SpellWorld_PickPlayer(one, 1, body, eye, dir, 3.0f, id, at)) << "1 m beside the aim";
    one[0].feet = Vector3{ 1000.0f, 0.3f, 2.0f };
    EXPECT_TRUE(SpellWorld_PickPlayer(one, 1, body, eye, dir, 3.0f, id, at)) << "within the capsule's radius";
    one[0].feet = Vector3{ 1000.0f, 0.0f, 2.0f };
    EXPECT_FALSE(SpellWorld_PickPlayer(one, 1, body + 1, eye, dir, 3.0f, id, at)) << "the caster's body is another one";
    one[0].feet = Vector3{ 997.0f, 0.0f, 2.0f };
    EXPECT_FALSE(SpellWorld_PickPlayer(one, 1, body, eye, dir, 3.0f, id, at)) << "3 m below: the aim passes over its head";
    EXPECT_FALSE(SpellWorld_PickPlayer({}, 1, body, eye, dir, 3.0f, id, at));
    EXPECT_FALSE(SpellWorld_PickPlayer(one, 1, body, eye, Vector3{ 0.0f, 0.0f, 0.0f }, 3.0f, id, at)) << "no aim";
}
#endif

void SpellWorld::Refund(uint64_t caster, int tenths, float costFactor, uint32_t castId, int reason) {
    (void)caster; (void)tenths; (void)costFactor; (void)castId; (void)reason;   // the host pays refunds itself
}
