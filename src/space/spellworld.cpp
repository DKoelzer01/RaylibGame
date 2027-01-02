// (#2596, the spell grammar #2578; spec 4.4) The world side of a cast: who the casters are (the local session or a host's remote
// player) and what a spell does to the world (aim, touch, tests, effects). Positions and directions are body-local on the body the
// caster stands on. spellhost.cpp uses these unless a test rig is set.

#include "spellworld.h"

#include "animals.h"
#include "claims.h"
#include "hostserver.h"
#include "magic.h"
#include "magicdiscovery.h"
#include "mana.h"
#include "melee.h"
#include "player.h"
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
#include <cmath>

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
        out.heldCell = cell;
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
        uint64_t body = 0;
        if (!SpellWorld_Feet(world, caster, body, feet)) return false;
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
// (#2918) The caster's cast context as a cast press builds it: body, eye (feet + kSpellEyeHeightM along the body's up) and view direction, body-local; false when the caster is not on a body.
bool SpellWorld_AimCtx(Scene& world, uint64_t caster, SpellCtx& out) {
    uint64_t body = 0;
    Vector3 feet{}, dir{};
    if (!SpellWorld_Feet(world, caster, body, feet) || !FeetAndDir(world, caster, feet, dir)) return false;
    const Vector3 up = Vector3Normalize(feet);
    out = SpellCtx{};
    out.caster = caster;
    out.body = body;
    out.origin = DVec3(Vector3Add(feet, Vector3Scale(up, kSpellEyeHeightM)));
    out.dir = dir;
    return true;
}

bool SpellWorld::Touch(const SpellCtx& from, float reachM, SpellTarget& hit, DVec3& at) {
    at = DVec3(from.origin.x + (double)from.dir.x * (double)reachM,
               from.origin.y + (double)from.dir.y * (double)reachM,
               from.origin.z + (double)from.dir.z * (double)reachM);
    hit = SpellTarget{};
    // The creature the caster's client aimed at (the hint), when the server agrees it is in reach.
    bool creature = false;
    Vector3 a{};
    if (from.hint != 0) {
        if (from.caster < kSpellLocalCaster) {
            creature = Host_SpellTouch((uint32_t)from.caster, from.hint, from.origin.toFloat(), reachM + kSpellTouchSlackM, a);
        } else {
            const int i = Animals_FindNet(from.hint);
            const Planetoid* nearest = LocalSession().player.nearest;
            if (i >= 0 && nearest && Animals_Body(i) == nearest->name) {
                a = Animals_Position(i);
                creature = Vector3Distance(a, from.origin.toFloat()) <= reachM + kSpellTouchSlackM;
            }
        }
    }
    if (creature) {
        at = DVec3(a);
        hit.kind = SpellTarget::Creature;
        hit.id = from.hint;
        return true;
    }
    // (#2820) No creature hint holds: the nearest other player the aim crosses within the reach, from the server's own positions
    // (no hint from the client is taken for a player).
    uint64_t body = 0, id = 0;
    Vector3 feet{};
    if (!SpellWorld_Feet(world_, from.caster, body, feet)) return false;
    std::vector<SpellPlayerAt> players;
    SpellWorld_Players(world_, body, players);
    if (!SpellWorld_PickPlayer(players, from.caster, body, from.origin.toFloat(), from.dir, reachM, id, a)) return false;
    at = DVec3(a);
    hit.kind = SpellTarget::Player;
    hit.id = id;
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
        return Touch(ctx, kIfCreatureRangeM - kSpellTouchSlackM, hit, at) && hit.kind == SpellTarget::Creature;   // (#2820: a touch finds players too)
    }
    case SpellCond::Ground:
    case SpellCond::Wet:
    case SpellCond::Dark:
    case SpellCond::Ley: {   // (#2902) the caster's state now
        SpellCaster c;
        std::string item, data;
        uint64_t bodyId = 0;
        Vector3 feet{};
        if (!SpellWorld_Caster(world_, ctx.caster, c, item, data) || !c.player || !SpellWorld_Feet(world_, ctx.caster, bodyId, feet)) return false;
        const Planetoid* body = Planetoid::findNet(bodyId);
        if (!body || Vector3Length(feet) < 1.0f) return false;
        const float sunUp = Vector3DotProduct(Vector3Normalize(world_.sunDirection), body->dirToWorld(Vector3Normalize(feet)));
        bool nearLey = false;
        if (cond == SpellCond::Ley) { const ManaField* f = Magic_FieldFor(*body); nearLey = f && MagicDiscovery_NearLine(*f, feet, kSpellLeyRangeM); }
        return SpellWorld_StateHolds(cond, c.player->grounded, c.player->inWater, sunUp, nearLey);
    }
    case SpellCond::None:
    default:
        return true;
    }
}

bool SpellWorld_StateHolds(SpellCond cond, bool grounded, bool inWater, float sunUp, bool nearLey) {
    switch (cond) {
    case SpellCond::Ground: return grounded;
    case SpellCond::Wet: return inWater;
    case SpellCond::Dark: return sunUp < 0.0f;
    case SpellCond::Ley: return nearLey;
    default: return false;
    }
}

void SpellWorld::Apply(const SpellCtx& ctx, const SpellTarget& target, const DVec3& at, int effectToken, int powerPermille, uint32_t castId) {
    if (effectToken < 0 || effectToken >= (int)SpellTokens_All().size()) { FlushRing("", 0); return; }
    // (#2808) A burst's ring takes the colour of the first effect the burst applies (another caster's effect: it goes plain).
    FlushRing(ring_.on && ring_.caster == ctx.caster ? SpellTokens_All()[effectToken].code : std::string(), castId);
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
    if (from.caster == kSpellLocalCaster) {
        const Planetoid* body = LocalSession().player.nearest;
        ctx.body = body ? body->netId : 0;
    } else if (from.caster < kSpellLocalCaster) {
        HostSpellCaster h;
        ctx.body = Host_SpellCaster((uint32_t)from.caster, h) ? h.body : 0;
    }
    if (ctx.body == 0) return 0;
    // The ends of bolts go to the cast host, queued for its next step: the sim tick steps the shots (Animals_Update) before
    // SpellHost_Step, so an arrival is applied on the tick of the hit.
    SpellCarriers_Init([](const SpellCarrierEnd& e) { SpellHost_OnCarrier(e.carrier, e.what, e.target, e.at, SimTick()); });
    // (#2820) It meets players when it carries something for them or the server plays pvp; its caster never (the bolt leaves
    // from the eye, inside the caster's capsule). A payload's bolt skips the caster too, not the player its trigger met.
    return SpellCarriers_Launch(ctx, SpellTokens_All()[carrierToken], manaKind, finds, Host_Pvp(), SpellCarriers_SkipOf(from.caster));
}

DVec3 SpellWorld::EndCarrier(uint32_t carrier) { return SpellCarriers_End(carrier); }

// (#2898) The interpreter asks only for carriers it launched and has not seen end: the shot's place on its body, now.
bool SpellWorld::Where(uint32_t carrier, DVec3& at) { return Projectiles_Where(carrier, at); }

bool SpellWorld::Steer(uint32_t carrier, uint64_t hint, float rangeM) { return SpellCarriers_Seek(carrier, hint, rangeM); }

// The NetId of the body `caster` stands on now (0: none).
static uint64_t BodyOf(uint64_t caster) {
    if (caster == kSpellLocalCaster) {
        const Planetoid* body = LocalSession().player.nearest;
        return body ? body->netId : 0;
    }
    HostSpellCaster h;
    return caster < kSpellLocalCaster && Host_SpellCaster((uint32_t)caster, h) ? h.body : 0;
}

int SpellWorld::Burst(const SpellCtx& from, float radiusM, int max, std::vector<SpellTarget>& hits, std::vector<DVec3>& at) {
    FlushRing("", 0);                    // an earlier burst that applied nothing
    hits.clear();
    at.clear();
    // The interpreter's context names no body: a burst is on the body its caster stands on now (as a bolt, Launch).
    SpellCtx ctx = from;
    ctx.body = BodyOf(from.caster);
    if (ctx.body == 0) return 0;
    SpellCarriers_Burst(world_, ctx, radiusM, max, from.caster, hits, at);
    // (#2596, as Host_SpellTouch) A joined player's spell does not reach a creature inside a claim that is not theirs to use.
    if (from.caster < kSpellLocalCaster) {
        size_t keep = 0;
        for (size_t i = 0; i < hits.size(); ++i) {
            if (hits[i].kind == SpellTarget::Creature && Host_SpellClaimBlocks((uint32_t)from.caster, ctx.body, at[i].toFloat())) continue;   // (#2820: a player is not dropped here; SpellWorld_Hostile decides its damage)
            hits[keep] = hits[i]; at[keep] = at[i]; ++keep;
        }
        hits.resize(keep); at.resize(keep);
    }
    ring_.on = true; ring_.caster = from.caster; ring_.at = from.origin;
    ring_.radiusDm = (int)lroundf(radiusM * 10.0f);
    return (int)hits.size();
}

void SpellWorld::FlushRing(const std::string& code, uint32_t castId) {
    if (!ring_.on) return;
    ring_.on = false;
    const int t = code.empty() ? -1 : SpellTokens_FindCode(code);
    const int kind = t >= 0 ? SpellTokens_All()[t].kind : -1;
    const uint64_t body = BodyOf(ring_.caster);
    // Here (a host shows its own; a server with no window just ages it), and on the clients near it.
    if (body != 0) SpellFx_Ring(Planetoid::findNet(body), ring_.at.toFloat(), ring_.radiusDm, kind >= 0 ? Mana_Kind(kind).colour : 0xFFFFFFu);
    SpellWorld_SendFx(ring_.caster, castId, kNetSpellFxBurst, code, ring_.at, 0, ring_.radiusDm, 0);
}

SpellWorld::~SpellWorld() { FlushRing("", 0); }

void SpellWorld::Refund(uint64_t caster, int tenths, float costFactor, uint32_t castId, int reason) {
    (void)caster; (void)tenths; (void)costFactor; (void)castId; (void)reason;   // the host pays refunds itself
}

// ---- P6 (#2820): other players ----

bool SpellWorld_HostileRule(bool pvp, int casterTeam, int targetTeam, bool claimProtects) {
    if (!pvp || claimProtects) return false;
    return casterTeam == 0 || casterTeam != targetTeam;
}

bool SpellWorld_ClaimProtects(const std::string& body, Vector3 local, int casterTeam, int targetTeam) {
    const Claim* c = Claims_At(body, local);
    if (!c) return false;
    if (targetTeam != 0 && c->team == targetTeam) return true;   // at home: nobody's spell hurts it there, an ally's neither
    return !Claims_Allows(c->team, casterTeam);                  // a claim the caster's team may not act in
}

// A player's body (NetId) and feet (body-local) as the server has them. False: no such player, or on no body.
bool SpellWorld_Feet(Scene& world, uint64_t id, uint64_t& body, Vector3& feet) {
    if (id == kSpellLocalCaster) {
        const Player& p = LocalSession().player;
        if (!p.nearest) return false;
        body = p.nearest->netId;
        feet = p.nearest->toLocalOf(p.position, world.renderOrigin);
        return true;
    }
    if (id < kSpellLocalCaster) {
        HostSpellCaster h;
        if (!Host_SpellCaster((uint32_t)id, h) || h.body == 0) return false;
        body = h.body;
        feet = h.feet;
        return true;
    }
    return false;
}

bool SpellWorld_Hostile(Scene& world, uint64_t caster, uint64_t player) {
    if (caster == player) return false;
    SpellCaster c, t;
    std::string item, data;
    if (!SpellWorld_Caster(world, caster, c, item, data) || !SpellWorld_Caster(world, player, t, item, data)) return false;
    if (!t.survival || t.survival->dead || (t.player && t.player->flyMode)) return false;   // (a flying player is in creative)
    uint64_t body = 0;
    Vector3 feet{};
    if (!SpellWorld_Feet(world, player, body, feet)) return false;
    const Planetoid* b = Planetoid::findNet(body);
    if (!b) return false;
    return SpellWorld_HostileRule(Host_Pvp(), c.team, t.team, SpellWorld_ClaimProtects(b->name, feet, c.team, t.team));
}

void SpellWorld_Players(Scene& world, uint64_t body, std::vector<SpellPlayerAt>& out) {
    out.clear();
    if (body == 0) return;
    if (!gAnimalsReplicated) {   // (the rule of the projectile core, projectiles.cpp: the local player, unless this is a client)
        PlayerSession& s = LocalSession();
        uint64_t on = 0;
        Vector3 feet{};
        if (SpellWorld_Feet(world, kSpellLocalCaster, on, feet) && on == body && !s.survival.dead && !s.player.flyMode)
            out.push_back({ kSpellLocalCaster, body, feet });
    }
    // A host's remote players, the list the creatures and the projectile core use (hostserver.cpp SetAnimalTargets), each at the
    // feet the server's anchored state has (a remote not stepped lately has a stale world position, #2643).
    for (const AnimalTarget& t : gAnimalTargets) {
        if (!t.vulnerable) continue;
        uint64_t on = t.body;
        Vector3 feet = t.local;
        HostSpellCaster h;
        if (Host_SpellCaster(t.session, h) && h.body != 0) { on = h.body; feet = h.feet; }
        if (on == body) out.push_back({ (uint64_t)t.session, body, feet });
    }
}

bool SpellWorld_PickPlayer(const std::vector<SpellPlayerAt>& players, uint64_t caster, uint64_t body, Vector3 origin, Vector3 dir,
                           float reachM, uint64_t& id, Vector3& at) {
    const float len = Vector3Length(dir);
    if (len < 1e-4f || reachM <= 0.0f) return false;
    const Vector3 d = Vector3Scale(dir, 1.0f / len);
    const Vector3 end = Vector3Add(origin, Vector3Scale(d, reachM));
    bool found = false;
    float best = 0.0f;
    for (const SpellPlayerAt& p : players) {
        if (p.id == caster || p.body != body) continue;
        const Vector3 head = Vector3Add(p.feet, Vector3Scale(Vector3Normalize(p.feet), kProjPlayerHeight));
        Vector3 on{};
        if (Melee_SegmentDistance(origin, end, p.feet, head, &on) >= kProjPlayerRadius) continue;
        const float along = Vector3DotProduct(Vector3Subtract(on, origin), d);
        const bool same = found && fabsf(along - best) <= 1e-3f;
        if (found && !same && along > best) continue;
        if (same && p.id > id) continue;
        found = true; best = same ? best : along; id = p.id; at = on;
    }
    return found;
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

TEST(SpellWorld, StateConditionsFollowTheCastersState) {   // (#2902)
    EXPECT_TRUE(SpellWorld_StateHolds(SpellCond::Ground, true, false, 1.0f, false));
    EXPECT_FALSE(SpellWorld_StateHolds(SpellCond::Ground, false, true, 1.0f, true));
    EXPECT_TRUE(SpellWorld_StateHolds(SpellCond::Wet, false, true, 1.0f, false));
    EXPECT_FALSE(SpellWorld_StateHolds(SpellCond::Wet, true, false, -1.0f, true));
    EXPECT_TRUE(SpellWorld_StateHolds(SpellCond::Dark, true, false, -0.2f, false)) << "the sun is down";
    EXPECT_FALSE(SpellWorld_StateHolds(SpellCond::Dark, true, false, 0.2f, false));
    EXPECT_TRUE(SpellWorld_StateHolds(SpellCond::Ley, false, false, 1.0f, true));
    EXPECT_FALSE(SpellWorld_StateHolds(SpellCond::Ley, true, true, -1.0f, false));
    EXPECT_FALSE(SpellWorld_StateHolds(SpellCond::Hurt, true, true, -1.0f, true)) << "not a state condition";
}
#endif
