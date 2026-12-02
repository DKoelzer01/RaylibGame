#include "spellcarriers.h"

#include "animals.h"
#include "mana.h"
#include "spellgraph.h"
#include "spellhost.h"
#include "spellworld.h"
#include "worldtypes.h"

#include <raymath.h>

#include <algorithm>
#include <map>

namespace {
constexpr uint8_t kSpellListener = 1;   // projectiles.h: 0 creature shots, 1 spells, 2 and 3 the players' weapons (ranged.cpp)

std::map<uint32_t, DVec3> live;         // carriers in flight -> where each was launched (what End answers when the shot is gone)
SpellCarrierSink sink;
bool listening = false;

// Listener 1. Whatever a bolt meets ends it: a creature or a player it cannot hurt still stops it ("your friend blocked it");
// passing through is phase 3's `pierce`.
ProjNext OnShotEvent(const ProjHit& h) {
    SpellCarrierEnd e;
    if (!SpellCarriers_MapEvent(h, Animals_NetId, e)) return ProjNext::Stop;
    if (h.what == ProjEvent::Creature && h.pierceLeft > 0) {   // (#2899) `pierce`: it strikes this one and flies on
        if (live.count(h.id) > 0 && sink) { e.what = CarrierEnd::Pass; sink(e); }
        return ProjNext::Continue;
    }
    if ((h.what == ProjEvent::Terrain || h.what == ProjEvent::Part) && h.bouncesLeft > 0) {   // (#2786, #2899) `bounce`: off the surface, on
        if (live.count(h.id) > 0 && sink) { e.what = CarrierEnd::Bounce; sink(e); }
        return ProjNext::Bounce;
    }
    const bool ours = live.erase(h.id) > 0;
    Animals_FxEnded(h.id);          // a host's clients end their copy
    if (ours && sink) sink(e);
    return ProjNext::Stop;
}
}

void SpellCarriers_Init(SpellCarrierSink s) {
    sink = std::move(s);
    if (listening) return;
    listening = true;
    Projectiles_SetListener(kSpellListener, OnShotEvent);
}

ProjKind SpellCarriers_Row(const std::string& flies, int manaKind) {
    ProjKind k = ProjKind::Stone;
    if (manaKind >= 0 && manaKind < Mana_Count() && Proj_KindNamed(flies + "_" + Mana_Kind(manaKind).id, k)) return k;
    if (Proj_KindNamed(flies, k)) return k;
    return ProjKind::Stone;
}

bool SpellCarriers_MapEvent(const ProjHit& h, const std::function<uint64_t(int)>& netOf, SpellCarrierEnd& out) {
    if (!h.authoritative) return false;
    out = SpellCarrierEnd();
    out.carrier = h.id;
    out.at = h.pos;
    switch (h.what) {
        case ProjEvent::Terrain:
        case ProjEvent::Part:
            out.what = CarrierEnd::Solid;
            out.at = h.rest;              // a payload starts from the last free point, not from inside the rock
            break;
        case ProjEvent::Creature:
            out.what = CarrierEnd::Creature;
            out.target = SpellTarget{ SpellTarget::Creature, netOf ? netOf(h.creature) : 0 };
            break;
        case ProjEvent::Player:
            out.what = CarrierEnd::Player;
            out.target = SpellTarget{ SpellTarget::Player, h.session == 0 ? kSpellLocalCaster : (uint64_t)h.session };
            break;
        case ProjEvent::Expire:
            out.what = CarrierEnd::Expire;
            break;
    }
    return true;
}

uint32_t SpellCarriers_SkipOf(uint64_t caster) {
    if (caster == kSpellLocalCaster) return 0;
    return caster < kSpellLocalCaster ? (uint32_t)caster : 0xFFFFFFFFu;
}

ProjSpawn SpellCarriers_Spawn(const SpellCtx& from, const SpellToken& carrier, int manaKind, uint8_t finds, bool pvp, uint32_t skipSession) {
    const Vector3 dir = Vector3Normalize(from.dir);
    ProjSpawn s;
    s.body = from.body;
    s.pos = from.origin;
    if (from.target.kind == SpellTarget::None) s.pos = s.pos + Vector3Scale(dir, kSpellBoltStartM);   // the cast press: out of the hand
    s.vel = Vector3Scale(dir, (float)carrier.speedDm / 10.0f * (float)from.speedPermille / 1000.0f);   // (#2899) the speed modifier
    s.pierce = (uint8_t)std::clamp(from.pierce, 0, 8);   // (#2899)
    s.gravityScale = from.flat ? 0.0f : 1.0f;
    s.bounces = (uint8_t)std::clamp(from.bounces, 0, 8);   // (#2786, #2899)
    s.kind = SpellCarriers_Row(carrier.flies, manaKind);
    s.owner = from.caster;
    s.damage = 0.0f;                      // the effects do the damage
    s.listener = kSpellListener;
    // (#2820) Players stop a bolt only when it has something for them: an effect that does something to a player (a heal), or
    // damage on a pvp server (whether that player may be hurt is decided at the hit: SpellWorldApi::Hostile). Its caster never.
    s.targets = kProjHitsCreatures;
    if ((finds & kFindPlayer) != 0 || pvp) s.targets |= kProjHitsPlayers;
    s.skipSession = skipSession;
    s.authoritative = true;
    return s;
}

int SpellCarriers_PreviewArc(const std::string& program, const SpellCtx& from, DVec3* out, int maxPoints, bool* hit) {
    SpellGraph g;
    if (!SpellGraph_Parse(program, g)) return 0;
    if (from.body == 0) return 0;
    for (const auto& n : g.nodes) {
        if (n.token < 0 || n.token >= (int)SpellTokens_All().size()) continue;
        const SpellToken& t = SpellTokens_All()[n.token];
        if (t.cls != TokenClass::Carrier || t.flies.empty() || t.speedDm <= 0) continue;
        return Proj_PreviewShot(SpellCarriers_Spawn(from, t, -1, 0, false, 0xFFFFFFFFu), out, maxPoints, hit);
    }
    return 0;
}

uint32_t SpellCarriers_Launch(const SpellCtx& from, const SpellToken& carrier, int manaKind, uint8_t finds, bool pvp, uint32_t skipSession) {
    if (from.body == 0 || carrier.flies.empty() || carrier.speedDm <= 0) return 0;
    if (Vector3LengthSqr(Vector3Normalize(from.dir)) < 0.5f) return 0;
    const ProjSpawn s = SpellCarriers_Spawn(from, carrier, manaKind, finds, pvp, skipSession);
    const uint32_t id = Projectiles_Spawn(s);
    if (id == 0) return 0;
    live[id] = s.pos;
    // A host's clients fly it too. Owner 0: a client must not take it for its own predicted shot (Animals_ApplyFx).
    Animals_FxShot(id, s.body, s.pos, s.vel, s.kind, 0);
    return id;
}

DVec3 SpellCarriers_End(uint32_t carrier) {
    const auto it = live.find(carrier);
    if (it == live.end()) return {};
    DVec3 at = it->second;
    Projectiles_Where(carrier, at);       // (gone with its body: the launch point stays)
    live.erase(it);
    Projectiles_End(carrier);
    Animals_FxEnded(carrier);
    return at;
}

int SpellCarriers_BurstPick(std::vector<SpellBurstCand> cands, float radiusM, int max, std::vector<SpellTarget>& hits, std::vector<DVec3>& at) {
    hits.clear();
    at.clear();
    cands.erase(std::remove_if(cands.begin(), cands.end(), [radiusM](const SpellBurstCand& c) { return !(c.distM <= radiusM); }), cands.end());
    // The interpreter's order (spellrun.h, Burst): nearest first, ties to the lower id. Stable, so equal ones keep their order.
    std::stable_sort(cands.begin(), cands.end(), [](const SpellBurstCand& a, const SpellBurstCand& b) {
        return a.distM != b.distM ? a.distM < b.distM : a.target.id < b.target.id;
    });
    for (const SpellBurstCand& c : cands) {
        if ((int)hits.size() >= max) break;
        hits.push_back(c.target);
        at.push_back(c.at);
    }
    return (int)hits.size();
}

SpellBurstCand SpellCarriers_BurstPlayer(uint64_t id, Vector3 feet, Vector3 centre, float scale) {
    // The nearest point of the player's capsule axis (feet .. head) to the centre.
    const Vector3 axis = Vector3Scale(Vector3Normalize(feet), kProjPlayerHeight);
    const float t = std::min(1.0f, std::max(0.0f, Vector3DotProduct(Vector3Subtract(centre, feet), axis) / (kProjPlayerHeight * kProjPlayerHeight)));
    const Vector3 on = Vector3Add(feet, Vector3Scale(axis, t));
    SpellBurstCand c;
    c.target = SpellTarget{ SpellTarget::Player, id };
    c.at = DVec3(on);
    c.distM = Vector3Distance(on, centre) * scale;
    return c;
}

int SpellCarriers_Burst(Scene& world, const SpellCtx& from, float radiusM, int max, uint64_t caster, std::vector<SpellTarget>& hits, std::vector<DVec3>& at) {
    (void)caster;                         // the caster is one of the players it reaches: what an effect does to it is the interpreter's rule
    hits.clear();
    at.clear();
    const Planetoid* body = from.body ? Planetoid::findNet(from.body) : nullptr;
    if (!body || radiusM <= 0.0f || max <= 0) return 0;
    const Vector3 centre = from.origin.toFloat();
    std::vector<SpellBurstCand> cands;
    for (int i = 0, n = Animals_Count(); i < n; ++i) {
        if (Animals_Body(i) != body->name) continue;
        const Vector3 pos = Animals_Position(i);
        SpellBurstCand c;
        c.distM = Vector3Distance(pos, centre) * (float)body->scale;   // body-local units x the body's scale: metres
        if (c.distM > radiusM) continue;
        c.target = SpellTarget{ SpellTarget::Creature, Animals_NetId(i) };
        c.at = DVec3(pos);
        cands.push_back(c);
    }
    // (#2820) And the players on that body, the caster included (a heal nova heals its caster; damage never reaches the caster
    // and reaches another player only where SpellWorldApi::Hostile says so).
    std::vector<SpellPlayerAt> players;
    SpellWorld_Players(world, from.body, players);
    for (const SpellPlayerAt& p : players) {
        const SpellBurstCand c = SpellCarriers_BurstPlayer(p.id, p.feet, centre, (float)body->scale);
        if (c.distM <= radiusM) cands.push_back(c);
    }
    return SpellCarriers_BurstPick(std::move(cands), radiusM, max, hits, at);
}

bool SpellCarriers_SeekPick(const std::vector<SpellBurstCand>& cands, uint64_t hint, float rangeM, SpellBurstCand& out) {
    if (hint != 0)
        for (const SpellBurstCand& c : cands)
            if (c.target.kind == SpellTarget::Creature && c.target.id == hint) { out = c; return true; }
    bool found = false;
    for (const SpellBurstCand& c : cands) {
        if (c.target.kind != SpellTarget::Creature || !(c.distM <= rangeM)) continue;
        if (!found || c.distM < out.distM || (c.distM == out.distM && c.target.id < out.target.id)) { out = c; found = true; }
    }
    return found;
}

Vector3 SpellCarriers_Turn(Vector3 vel, Vector3 toward, float maxRad) {
    const float speed = Vector3Length(vel), tl = Vector3Length(toward);
    if (speed < 1e-4f || tl < 1e-4f) return vel;
    const Vector3 a = Vector3Scale(vel, 1.0f / speed), b = Vector3Scale(toward, 1.0f / tl);
    const float cosA = std::clamp(Vector3DotProduct(a, b), -1.0f, 1.0f);
    const float ang = acosf(cosA);
    if (ang <= maxRad) return Vector3Scale(b, speed);
    // Rotate a toward b by maxRad: the part of b square to a gives the turn's plane (a straight-back target turns about up).
    Vector3 perp = Vector3Subtract(b, Vector3Scale(a, cosA));
    if (Vector3Length(perp) < 1e-4f) perp = Vector3CrossProduct(a, Vector3{ 0.0f, 1.0f, 0.0f });
    if (Vector3Length(perp) < 1e-4f) perp = Vector3CrossProduct(a, Vector3{ 1.0f, 0.0f, 0.0f });
    perp = Vector3Normalize(perp);
    return Vector3Scale(Vector3Add(Vector3Scale(a, cosf(maxRad)), Vector3Scale(perp, sinf(maxRad))), speed);
}

bool SpellCarriers_Seek(uint32_t carrier, uint64_t hint, float rangeM) {
    if (live.count(carrier) == 0) return false;
    Vector3 vel{};
    const uint64_t bodyId = Projectiles_BodyOf(carrier, &vel);
    DVec3 pos;
    const Planetoid* body = bodyId ? Planetoid::findNet(bodyId) : nullptr;
    if (!body || !Projectiles_Where(carrier, pos)) return false;
    std::vector<SpellBurstCand> cands;
    for (int i = 0, n = Animals_Count(); i < n; ++i) {
        if (Animals_Body(i) != body->name || !Animals_Hostile(i)) continue;
        SpellBurstCand c;
        c.target = SpellTarget{ SpellTarget::Creature, Animals_NetId(i) };
        c.at = DVec3(Animals_Position(i));
        c.distM = Vector3Distance(Animals_Position(i), pos.toFloat()) * (float)body->scale;
        cands.push_back(c);
    }
    SpellBurstCand pick;
    if (!SpellCarriers_SeekPick(cands, hint, rangeM, pick)) return false;
    const Vector3 turned = SpellCarriers_Turn(vel, Vector3Subtract(pick.at.toFloat(), pos.toFloat()), kSpellSeekTurnRad);
    return Projectiles_Steer(carrier, turned);
}

int SpellCarriers_Live() { return (int)live.size(); }

void SpellCarriers_Reset() {
    for (const auto& kv : live) { Projectiles_End(kv.first); Animals_FxEnded(kv.first); }
    live.clear();
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#2767; spec build/spec-spell-phase2.md 8.1, suite SpellCarriers) ----
#include <gtest/gtest.h>

namespace {
void Tables() { ASSERT_TRUE(Mana_Load()); ASSERT_TRUE(SpellTokens_Load()); }
std::string RowId(const std::string& flies, int kind) { return Proj_Kind(SpellCarriers_Row(flies, kind)).id; }
}

TEST(SpellCarriers, RowFollowsTheFirstEffectsKind) {
    Tables();
    EXPECT_EQ(RowId("spell_bolt", Mana_Find("fire")), "spell_bolt_fire");
    EXPECT_EQ(RowId("spell_bolt", Mana_Find("frost")), "spell_bolt_frost");
    EXPECT_EQ(RowId("spell_bolt", Mana_Find("rot")), "spell_bolt_rot");
    ProjKind k;
    ASSERT_FALSE(Proj_KindNamed("spell_bolt_" + Mana_Kind(Mana_Aether()).id, k)) << "Aether has no row of its own";
    EXPECT_EQ(RowId("spell_bolt", Mana_Aether()), "spell_bolt") << "a kind with no row flies as the plain one";
    EXPECT_EQ(RowId("spell_bolt", -1), "spell_bolt") << "no effect: the plain one";
    EXPECT_EQ(RowId("spell_bolt", 9999), "spell_bolt") << "no such kind: the plain one";
    EXPECT_EQ(SpellCarriers_Row("no_such_row", Mana_Find("fire")), ProjKind::Stone) << "no such row: row 0";
}

TEST(SpellCarriers, ShippedFliesRowsExist) {
    Tables();
    int flying = 0;
    for (const SpellToken& t : SpellTokens_All()) {
        if (t.flies.empty()) continue;
        ++flying;
        ProjKind k;
        ASSERT_TRUE(Proj_KindNamed(t.flies, k)) << t.id << " flies as a row projectiles.txt does not have";
        EXPECT_GE(Proj_Kind(k).life * 60.0f, 900.0f) << t.id << ": the row's life is a backstop above the interpreter's";
        EXPECT_EQ(t.Shape(), CarrierShape::Bolt) << t.id;
    }
    EXPECT_GE(flying, 1) << "the bolt ships";
    const int bolt = SpellTokens_Find("bolt");
    ASSERT_GE(bolt, 0);
    EXPECT_EQ(SpellTokens_All()[bolt].code, "bo");
    EXPECT_EQ(SpellTokens_All()[bolt].flies, "spell_bolt");
    EXPECT_EQ(SpellTokens_All()[bolt].reachDm, 900);
    EXPECT_EQ(SpellTokens_All()[bolt].speedDm, 300);
}

TEST(SpellCarriers, SpeedModifierScalesTheLaunchVelocity) {   // (#2899)
    Tables();
    const int bolt = SpellTokens_Find("bolt"); ASSERT_GE(bolt, 0);
    SpellCtx ctx; ctx.body = 1; ctx.dir = Vector3{ 0.0f, 0.0f, 1.0f };
    EXPECT_NEAR(Vector3Length(SpellCarriers_Spawn(ctx, SpellTokens_All()[bolt], -1, kFindCreature, false, 0).vel), 30.0f, 0.01f) << "300 dm/s";
    ctx.speedPermille = 1500;
    EXPECT_NEAR(Vector3Length(SpellCarriers_Spawn(ctx, SpellTokens_All()[bolt], -1, kFindCreature, false, 0).vel), 45.0f, 0.01f) << "x 1.5";
    EXPECT_EQ(SpellCarriers_Spawn(ctx, SpellTokens_All()[bolt], -1, kFindCreature, false, 0).pierce, 0);
    EXPECT_EQ(SpellCarriers_Spawn(ctx, SpellTokens_All()[bolt], -1, kFindCreature, false, 0).gravityScale, 1.0f);
    ctx.pierce = 2; ctx.flat = true;   // (#2899)
    const ProjSpawn s = SpellCarriers_Spawn(ctx, SpellTokens_All()[bolt], -1, kFindCreature, false, 0);
    EXPECT_EQ(s.pierce, 2);
    EXPECT_EQ(s.gravityScale, 0.0f) << "flat: no gravity";
}

TEST(SpellCarriers, ShippedOrbRows) {
  Tables();   // existing helper: loads mana and spell tokens
  const int orb = SpellTokens_Find("orb"); ASSERT_GE(orb, 0);
  EXPECT_EQ(SpellTokens_All()[orb].flies, "spell_orb") << "the orb flies as spell_orb";
  EXPECT_EQ(SpellTokens_All()[orb].speedDm, 20) << "the orb's speedDm is 20";
  EXPECT_EQ(SpellTokens_All()[orb].reachDm, 120) << "the orb's reachDm is 120";
  EXPECT_EQ(RowId("spell_orb", Mana_Find("fire")), "spell_orb_fire") << "fire row";
  EXPECT_EQ(RowId("spell_orb", Mana_Find("frost")), "spell_orb_frost") << "frost row";
  EXPECT_EQ(RowId("spell_orb", Mana_Find("rot")), "spell_orb_rot") << "rot row";
  EXPECT_EQ(RowId("spell_orb", -1), "spell_orb") << "no mana: the plain one";
  EXPECT_EQ(RowId("spell_orb", Mana_Aether()), "spell_orb") << "Aether: the plain one";
  ProjKind k; ASSERT_TRUE(Proj_KindNamed("spell_orb", k));
  EXPECT_GE(Proj_Kind(k).life * 60.0f, 900.0f) << "the row's life is a backstop above the interpreter's";
}

TEST(SpellCarriers, ListenerMapsEvents) {
    const auto netOf = [](int index) { return (uint64_t)(1000 + index); };
    ProjHit h;
    h.id = 12; h.pos = DVec3{ 1.0, 2.0, 3.0 }; h.rest = DVec3{ 0.5, 2.0, 3.0 };
    SpellCarrierEnd e;

    h.what = ProjEvent::Terrain;
    ASSERT_TRUE(SpellCarriers_MapEvent(h, netOf, e));
    EXPECT_EQ(e.carrier, 12u);
    EXPECT_EQ(e.what, CarrierEnd::Solid);
    EXPECT_EQ(e.target.kind, SpellTarget::None);
    EXPECT_DOUBLE_EQ(e.at.x, 0.5) << "the ground: the last free point, not inside the rock";

    h.what = ProjEvent::Part;
    ASSERT_TRUE(SpellCarriers_MapEvent(h, netOf, e));
    EXPECT_EQ(e.what, CarrierEnd::Solid);
    EXPECT_DOUBLE_EQ(e.at.x, 0.5);

    h.what = ProjEvent::Creature; h.creature = 4;
    ASSERT_TRUE(SpellCarriers_MapEvent(h, netOf, e));
    EXPECT_EQ(e.what, CarrierEnd::Creature);
    EXPECT_EQ(e.target.kind, SpellTarget::Creature);
    EXPECT_EQ(e.target.id, 1004u) << "the creature's NetId, not its index";
    EXPECT_DOUBLE_EQ(e.at.x, 1.0);

    h.what = ProjEvent::Player; h.creature = -1; h.session = 0;
    ASSERT_TRUE(SpellCarriers_MapEvent(h, netOf, e));
    EXPECT_EQ(e.what, CarrierEnd::Player);
    EXPECT_EQ(e.target.kind, SpellTarget::Player);
    EXPECT_EQ(e.target.id, kSpellLocalCaster) << "session 0 is the local player";
    h.session = 5;
    ASSERT_TRUE(SpellCarriers_MapEvent(h, netOf, e));
    EXPECT_EQ(e.target.id, 5u) << "a remote player's caster id is its session";

    h.what = ProjEvent::Expire;
    ASSERT_TRUE(SpellCarriers_MapEvent(h, netOf, e));
    EXPECT_EQ(e.what, CarrierEnd::Expire);
    EXPECT_EQ(e.target.kind, SpellTarget::None);
    EXPECT_DOUBLE_EQ(e.at.x, 1.0);

    h.authoritative = false;
    EXPECT_FALSE(SpellCarriers_MapEvent(h, netOf, e)) << "a client's copy ends nothing";
}

TEST(SpellCarriers, LaunchFliesAShotAndEndStopsIt) {
    Tables();
    Projectiles_Reset();
    SpellCarriers_Reset();
    const int bolt = SpellTokens_Find("bolt");
    ASSERT_GE(bolt, 0);
    const SpellToken& tok = SpellTokens_All()[bolt];
    SpellCtx from;
    from.caster = kSpellLocalCaster; from.body = 77;
    from.origin = DVec3{ 100.0, 0.0, 0.0 };
    from.dir = Vector3{ 0.0f, 1.0f, 0.0f };

    const uint32_t id = SpellCarriers_Launch(from, tok, Mana_Find("fire"), kFindCreature, false, 0);
    ASSERT_NE(id, 0u);
    EXPECT_EQ(Projectiles_Count(), 1);
    EXPECT_EQ(SpellCarriers_Live(), 1);
    DVec3 at;
    ASSERT_TRUE(Projectiles_Where(id, at));
    EXPECT_NEAR(at.y, kSpellBoltStartM, 1e-6) << "a cast's bolt starts a little along the aim";
    const DVec3 was = SpellCarriers_End(id);
    EXPECT_NEAR(was.x, 100.0, 1e-6);
    EXPECT_NEAR(was.y, kSpellBoltStartM, 1e-6);
    EXPECT_EQ(Projectiles_Count(), 0);
    EXPECT_EQ(SpellCarriers_Live(), 0);

    from.target = SpellTarget{ SpellTarget::Creature, 9 };   // a payload's bolt starts where its trigger's carrier ended
    const uint32_t second = SpellCarriers_Launch(from, tok, -1, kFindCreature, false, 0);
    ASSERT_NE(second, 0u);
    EXPECT_NE(second, id);
    ASSERT_TRUE(Projectiles_Where(second, at));
    EXPECT_NEAR(at.y, 0.0, 1e-6);

    from.body = 0;
    EXPECT_EQ(SpellCarriers_Launch(from, tok, -1, kFindCreature, false, 0), 0u) << "no body: no bolt";
    from.body = 77;
    EXPECT_EQ(SpellCarriers_Launch(from, SpellTokens_All()[SpellTokens_Find("touch")], -1, kFindCreature, false, 0), 0u) << "a touch does not fly";
    SpellCarriers_Reset();
    EXPECT_EQ(Projectiles_Count(), 0) << "a reset ends what flies";
    EXPECT_EQ(SpellCarriers_Live(), 0);
}

// (#2820; spec 8.1, suite SpellHost) A bolt meets players only when it carries something for them or the server plays pvp, and
// never the caster it leaves from.
TEST(SpellHost, BoltSkipsItsCaster) {
    Tables();
    const int bolt = SpellTokens_Find("bolt");
    ASSERT_GE(bolt, 0);
    const SpellToken& tok = SpellTokens_All()[bolt];
    SpellCtx from;
    from.caster = kSpellLocalCaster; from.body = 77;
    from.origin = DVec3{ 100.0, 0.0, 0.0 };
    from.dir = Vector3{ 0.0f, 1.0f, 0.0f };

    EXPECT_EQ(SpellCarriers_SkipOf(kSpellLocalCaster), 0u) << "the local caster is player 0 to the projectile core";
    EXPECT_EQ(SpellCarriers_SkipOf(5), 5u) << "a remote caster is its session";
    EXPECT_EQ(SpellCarriers_SkipOf(kSpellLocalCaster + 1), 0xFFFFFFFFu) << "nobody";

    // Bolt -> Burn, pvp off: as P4, creatures only.
    ProjSpawn s = SpellCarriers_Spawn(from, tok, Mana_Find("fire"), kFindCreature, false, SpellCarriers_SkipOf(from.caster));
    EXPECT_EQ(s.targets, kProjHitsCreatures);
    EXPECT_EQ(s.listener, 1);
    EXPECT_TRUE(s.authoritative);
    EXPECT_FLOAT_EQ(s.damage, 0.0f);
    s = SpellCarriers_Spawn(from, tok, Mana_Find("fire"), kFindCreature | kFindPoint, false, 0);
    EXPECT_EQ(s.targets, kProjHitsCreatures) << "a light is nothing a player stops";

    // Bolt -> Heal: players are in the mask, the caster is skipped.
    s = SpellCarriers_Spawn(from, tok, Mana_Find("life"), kFindPlayer, false, SpellCarriers_SkipOf(from.caster));
    EXPECT_EQ(s.targets, kProjHitsCreatures | kProjHitsPlayers);
    EXPECT_EQ(s.skipSession, 0u) << "the local caster's bolt never hits the local player";

    // Bolt -> Burn with pvp on, from a remote caster: players in the mask, its own session skipped.
    from.caster = 5;
    s = SpellCarriers_Spawn(from, tok, Mana_Find("fire"), kFindCreature, true, SpellCarriers_SkipOf(from.caster));
    EXPECT_EQ(s.targets, kProjHitsCreatures | kProjHitsPlayers);
    EXPECT_EQ(s.skipSession, 5u);
    EXPECT_NE(s.skipSession, 0xFFFFFFFFu) << "a bolt that can meet players always skips someone";
}

// (#2820) A burst measures a player from the nearest point of its capsule axis (feet to head). A body whose up is +x here.
TEST(SpellCarriers, BurstMeasuresAPlayerFromItsAxis) {
    const Vector3 feet{ 1000.0f, 0.0f, 0.0f };
    SpellBurstCand c = SpellCarriers_BurstPlayer(9, feet, Vector3{ 1001.6f, 0.0f, 0.0f }, 1.0f);   // a nova at the caster's own eye
    EXPECT_EQ(c.target.kind, SpellTarget::Player);
    EXPECT_EQ(c.target.id, 9u);
    EXPECT_NEAR(c.distM, 0.0f, 1e-3f);
    EXPECT_NEAR(c.at.x, 1001.6, 1e-3);
    c = SpellCarriers_BurstPlayer(9, feet, Vector3{ 1000.85f, 0.0f, 3.0f }, 1.0f);                 // 3 m beside its middle
    EXPECT_NEAR(c.distM, 3.0f, 1e-3f);
    EXPECT_NEAR(c.at.x, 1000.85, 1e-3);
    c = SpellCarriers_BurstPlayer(9, feet, Vector3{ 1003.7f, 0.0f, 0.0f }, 1.0f);                  // 2 m above its head
    EXPECT_NEAR(c.distM, 2.0f, 1e-3f);
    c = SpellCarriers_BurstPlayer(9, feet, Vector3{ 998.0f, 0.0f, 0.0f }, 1.0f);                   // 2 m under its feet
    EXPECT_NEAR(c.distM, 2.0f, 1e-3f);
    EXPECT_NEAR(c.at.x, 1000.0, 1e-3);
    c = SpellCarriers_BurstPlayer(9, feet, Vector3{ 1000.0f, 0.0f, 3.0f }, 2.0f);                  // a body at scale 2
    EXPECT_NEAR(c.distM, 6.0f, 1e-3f);
}

// ---- P5 (#2808): the burst ----

namespace {
SpellBurstCand Cand(uint64_t id, float distM) {
    SpellBurstCand c;
    c.target = SpellTarget{ SpellTarget::Creature, id };
    c.at = DVec3{ (double)id, 0.0, 0.0 };   // told apart by its id
    c.distM = distM;
    return c;
}
}

TEST(SpellCarriers, BurstReachesTheNearestFirst) {
    std::vector<SpellTarget> hits{ SpellTarget{ SpellTarget::Point, 99 } };   // what was there is replaced
    std::vector<DVec3> at{ DVec3{} };
    const int n = SpellCarriers_BurstPick({ Cand(5, 3.0f), Cand(2, 1.0f), Cand(4, 5.0f), Cand(9, 2.0f) }, 4.0f, 8, hits, at);
    ASSERT_EQ(n, 3) << "the one 5 m away is outside a 4 m burst";
    ASSERT_EQ(hits.size(), 3u);
    ASSERT_EQ(at.size(), 3u);
    EXPECT_EQ(hits[0].id, 2u);
    EXPECT_EQ(hits[1].id, 9u);
    EXPECT_EQ(hits[2].id, 5u);
    for (size_t i = 0; i < hits.size(); ++i) {
        EXPECT_EQ(hits[i].kind, SpellTarget::Creature);
        EXPECT_DOUBLE_EQ(at[i].x, (double)hits[i].id) << "each hit keeps its own place";
    }
}

TEST(SpellCarriers, BurstTiesGoToTheLowerId) {
    std::vector<SpellTarget> hits;
    std::vector<DVec3> at;
    ASSERT_EQ(SpellCarriers_BurstPick({ Cand(8, 1.0f), Cand(3, 1.0f), Cand(6, 1.0f), Cand(7, 0.5f) }, 4.0f, 8, hits, at), 4);
    EXPECT_EQ(hits[0].id, 7u);
    EXPECT_EQ(hits[1].id, 3u);
    EXPECT_EQ(hits[2].id, 6u);
    EXPECT_EQ(hits[3].id, 8u);
}

TEST(SpellCarriers, BurstCapsAtItsArea) {
    std::vector<SpellBurstCand> ten;
    for (uint64_t id = 20; id > 10; --id) ten.push_back(Cand(id, 1.0f));
    std::vector<SpellTarget> hits;
    std::vector<DVec3> at;
    ASSERT_EQ(SpellCarriers_BurstPick(ten, 4.0f, 8, hits, at), 8);
    ASSERT_EQ(hits.size(), 8u);
    EXPECT_EQ(hits.front().id, 11u);
    EXPECT_EQ(hits.back().id, 18u) << "the two highest ids are the ones left out";
    EXPECT_EQ(SpellCarriers_BurstPick(ten, 4.0f, 0, hits, at), 0);
    EXPECT_TRUE(hits.empty());
    EXPECT_TRUE(at.empty());
}

TEST(SpellCarriers, BurstEdgeIsInsideAndNothingIsNothing) {
    std::vector<SpellTarget> hits;
    std::vector<DVec3> at;
    EXPECT_EQ(SpellCarriers_BurstPick({ Cand(1, 4.0f), Cand(2, 4.01f) }, 4.0f, 8, hits, at), 1) << "at the radius: reached";
    ASSERT_EQ(hits.size(), 1u);
    EXPECT_EQ(hits[0].id, 1u);
    EXPECT_EQ(SpellCarriers_BurstPick({}, 4.0f, 8, hits, at), 0);
    EXPECT_TRUE(hits.empty());
}

TEST(SpellCarriers, SeekPrefersTheHintThenTheNearestInRange) {   // (#2900)
    SpellBurstCand out;
    const std::vector<SpellBurstCand> cands = { Cand(5, 4.0f), Cand(3, 4.0f), Cand(9, 20.0f), Cand(2, 11.0f) };
    ASSERT_TRUE(SpellCarriers_SeekPick(cands, 0, 12.0f, out));
    EXPECT_EQ(out.target.id, 3u) << "nearest within 12 m, the tie to the lower id";
    ASSERT_TRUE(SpellCarriers_SeekPick(cands, 9, 12.0f, out));
    EXPECT_EQ(out.target.id, 9u) << "the caster aimed at it: any distance";
    ASSERT_TRUE(SpellCarriers_SeekPick(cands, 77, 12.0f, out));
    EXPECT_EQ(out.target.id, 3u) << "a hint that is not there is no hint";
    EXPECT_FALSE(SpellCarriers_SeekPick({ Cand(9, 20.0f) }, 0, 12.0f, out)) << "nothing within range";
    EXPECT_FALSE(SpellCarriers_SeekPick({}, 5, 12.0f, out));
}

TEST(SpellCarriers, TurnKeepsTheSpeedAndLimitsTheAngle) {   // (#2900)
    const Vector3 vel{ 0.0f, 0.0f, 30.0f };
    Vector3 r = SpellCarriers_Turn(vel, Vector3{ 0.0f, 0.1f, 5.0f }, 1.05f);   // 1.1 degrees off: straight at it
    EXPECT_NEAR(Vector3Length(r), 30.0f, 1e-3f);
    EXPECT_NEAR(Vector3DotProduct(Vector3Normalize(r), Vector3Normalize(Vector3{ 0.0f, 0.1f, 5.0f })), 1.0f, 1e-4f);
    r = SpellCarriers_Turn(vel, Vector3{ 10.0f, 0.0f, 0.0f }, 0.5f);           // 90 degrees off: only 0.5 rad
    EXPECT_NEAR(Vector3Length(r), 30.0f, 1e-3f);
    EXPECT_NEAR(acosf(Vector3DotProduct(Vector3Normalize(r), Vector3Normalize(vel))), 0.5f, 1e-3f);
    EXPECT_GT(r.x, 0.0f) << "toward it";
    r = SpellCarriers_Turn(vel, Vector3{ 0.0f, 0.0f, -4.0f }, 0.5f);           // straight back: it still turns
    EXPECT_NEAR(acosf(Vector3DotProduct(Vector3Normalize(r), Vector3Normalize(vel))), 0.5f, 1e-3f);
    r = SpellCarriers_Turn(vel, Vector3{}, 0.5f);
    EXPECT_NEAR(r.z, 30.0f, 1e-4f) << "no target: no turn";
}

TEST(SpellCarriers, ShippedBurstRow) {
    Tables();
    const int burst = SpellTokens_Find("burst");
    ASSERT_GE(burst, 0) << "the burst ships";
    const SpellToken& t = SpellTokens_All()[burst];
    EXPECT_EQ(t.code, "br");
    EXPECT_EQ(t.Shape(), CarrierShape::Burst);
    EXPECT_EQ(t.reachDm, 40) << "its radius: 4 m";
    EXPECT_EQ(t.area, 8) << "at most eight targets";
    EXPECT_TRUE(t.flies.empty());
    EXPECT_EQ(t.finds, (uint8_t)(kFindCreature | kFindPlayer | kFindPoint));
}

TEST(SpellCarriers, PreviewArcNeedsABoltAndABody) {
    Tables();
    SpellCtx c; c.body = 1; DVec3 out[8];
    EXPECT_EQ(SpellCarriers_PreviewArc("garbage", c, out, 8), 0);
    const std::string starter = SpellGraph_Text(SpellGraph_Starter());
    EXPECT_EQ(SpellCarriers_PreviewArc(starter, c, out, 8), 0);
    const int bolt = SpellTokens_Find("bolt"); ASSERT_GE(bolt, 0);
    SpellGraph g; GraphNode root; root.token = SpellTokens_Root();
    GraphNode b; b.token = bolt;
    g.nodes = { root, b };
    g.wires = { GraphWire{ 0, 0, 1 } };
    const std::string text = SpellGraph_Text(g);
    SpellCtx none; none.body = 0;
    EXPECT_EQ(SpellCarriers_PreviewArc(text, none, out, 8), 0);
    EXPECT_EQ(SpellCarriers_PreviewArc(text, c, out, 8), 0);
}
#endif
