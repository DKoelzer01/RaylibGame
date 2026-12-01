#include "spellcarriers.h"

#include "animals.h"
#include "mana.h"
#include "spellhost.h"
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
    const bool ours = live.erase(h.id) > 0;
    Animals_FxEnded(h.id);                // a host's clients end their copy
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

uint32_t SpellCarriers_Launch(const SpellCtx& from, const SpellToken& carrier, int manaKind, uint8_t finds, bool pvp, uint32_t skipSession) {
    (void)finds; (void)pvp;               // P6: with a player effect or pvp the mask gains kProjHitsPlayers
    if (from.body == 0 || carrier.flies.empty() || carrier.speedDm <= 0) return 0;
    const Vector3 dir = Vector3Normalize(from.dir);
    if (Vector3LengthSqr(dir) < 0.5f) return 0;
    ProjSpawn s;
    s.body = from.body;
    s.pos = from.origin;
    if (from.target.kind == SpellTarget::None) s.pos = s.pos + Vector3Scale(dir, kSpellBoltStartM);   // the cast press: out of the hand
    s.vel = Vector3Scale(dir, (float)carrier.speedDm / 10.0f);
    s.kind = SpellCarriers_Row(carrier.flies, manaKind);
    s.owner = from.caster;
    s.damage = 0.0f;                      // the effects do the damage
    s.listener = kSpellListener;
    s.targets = kProjHitsCreatures;
    s.skipSession = skipSession;
    s.authoritative = true;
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

int SpellCarriers_Burst(Scene& world, const SpellCtx& from, float radiusM, int max, uint64_t caster, std::vector<SpellTarget>& hits, std::vector<DVec3>& at) {
    (void)world; (void)caster;            // P6: the players within it, the caster included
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
    return SpellCarriers_BurstPick(std::move(cands), radiusM, max, hits, at);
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
#endif
