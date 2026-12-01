// (#2596, the spell grammar #2578; spec 4.4) The world side of a cast: who the casters are (the local session or a host's remote
// player) and what a spell does to the world (aim, touch, tests, effects). Positions and directions are body-local on the body the
// caster stands on. spellhost.cpp uses these unless a test rig is set.

#include "spellworld.h"

#include "animals.h"
#include "hostserver.h"
#include "mana.h"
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
            if (Host_SpellClaimBlocks((uint32_t)from.caster, ctx.body, at[i].toFloat())) continue;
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
