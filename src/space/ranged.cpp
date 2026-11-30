// The player's ranged weapons (#1221): see ranged.h.
#include "ranged.h"

#include "animals.h"
#include "audio.h"
#include "buildtool.h"
#include "combat.h"
#include "fluid.h"
#include "gameui.h"
#include "hotbar.h"
#include "instancebatch.h"
#include "inventory.h"
#include "melee.h"
#include "net.h"
#include "netproto.h"
#include "player.h"
#include "playerinput.h"
#include "projectiles.h"
#include "scene.h"
#include "survival.h"
#include "terraintool.h"
#include "tools.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"

#include <raymath.h>
#include <rlgl.h>
#include <algorithm>
#include <cstdlib>

namespace {
constexpr uint8_t kListener = 2;        // the player's weapons (0: creature shots, 1: spells)
constexpr uint8_t kRemoteListener = 3;  // (#1222) a host: its joined players' weapons
constexpr float kMinAim = 0.1f;         // s of RMB before LMB throws (a tap of both is not a throw)
constexpr double kCooldown = 0.6;       // s between throws (GUESS)
constexpr float kStaminaCost = 8.0f;    // a throw (GUESS: a light swing's cost)
constexpr float kSpearDamageScale = 1.25f; // a thrown spear: its thrust's damage x this (GUESS: committing the spear pays)
constexpr float kArcStep = 1.0f / 30.0f, kArcTime = 3.0f; // s: the shown arc's step and length
// A bow (combat doc section 7): a full draw takes 0.8 s and shoots 60 m/s (a quick shot: the arrow row's 45). Half the
// damage on a quick shot, all of it drawn (GUESS); the view narrows to 70 % while drawn (GUESS).
constexpr float kBowDraw = 0.8f, kBowFullSpeed = 60.0f, kBowQuickDamage = 0.5f, kBowZoom = 0.7f;

bool gAiming = false;
float gAimFor = 0.0f, gDraw = 0.0f, gFov = 1.0f;
double gNextThrow = 0.0;
int gThrows = 0, gHits = 0, gRemoteHits = 0;
// The aimed arc, body-local, for the draw.
uint64_t gArcBody = 0;
std::vector<DVec3> gArc;

// What the held item shoots: the kind, and the ammo it uses (the held item itself for a thrown one; "" none carried).
struct Shot {
    ProjKind kind{};
    std::string ammo;
    bool fromCell = false; // thrown: the selected cell itself (a composed spear keeps its record)
    bool bow = false;
};
// `inv`: whose ammo (the local player's, or a joined player's as the server keeps it, #1222).
bool ShotFor(const std::string& held, const Inventory& inv, Shot& out) {
    out = Shot{};
    if (held == "throwing_stone" || held == "weapon_spear") {
        out.ammo = held; out.fromCell = true;
        return Proj_KindNamed(held == "throwing_stone" ? "thrown_stone" : "thrown_spear", out.kind);
    }
    if (held == "weapon_sling") { // (GUESS: throwing stones first, then plain stone, then gravel)
        for (const char* a : { "throwing_stone", "stone", "gravel" }) if (inv.count(a) >= 1) { out.ammo = a; break; }
        return Proj_KindNamed("sling_stone", out.kind);
    }
    if (held == "weapon_bow") { // the best arrow carried (GUESS); each arrow is its own kind (its row's id)
        out.bow = true;
        for (const char* a : { "arrow_iron", "arrow_bronze", "arrow_flint" }) if (inv.count(a) >= 1) { out.ammo = a; break; }
        return Proj_KindNamed(out.ammo.empty() ? "arrow_flint" : out.ammo, out.kind);
    }
    return false;
}
float ShotSpeed(const Shot& shot, float draw) {
    const ProjKindSpec& spec = Proj_Kind(shot.kind);
    return shot.bow ? spec.speed + (kBowFullSpeed - spec.speed) * draw : spec.speed;
}
const char* NoAmmoText(const Shot& shot) { return shot.bow ? "No arrows" : "Nothing to sling: carry stones or gravel"; }
DamageEvent ShotDamage(const ProjHit& h, Planetoid* body) {
    const ProjKindSpec& spec = Proj_Kind(h.kind);
    DamageEvent e;
    e.amount = h.damage;
    e.kind = DamageKind::Projectile;
    e.type = spec.type;
    e.knockback = spec.knockback;
    e.poise = h.damage; // (GUESS: a light swing's poise per damage)
    e.hasSource = body != nullptr;
    if (body) e.source = body->toWorldD(h.from);
    e.sourceId = h.owner;
    return e;
}

void Land(const ProjHit& h, Planetoid* body) {
    const ProjKindSpec& spec = Proj_Kind(h.kind);
    if (spec.recover.empty() || h.what == ProjEvent::Expire || !body) return;
    if (Proj_Breaks(h.id, h.kind)) { Audio_Play(Sfx::Dig, 0.25f, 2.2f); return; }
    InvSlot s;
    s.id = spec.recover == "self" ? h.item : spec.recover;
    s.data = spec.recover == "self" ? h.itemData : std::string();
    s.centi = 100;
    if (!s.id.empty()) Combat_DropFor(body->name, h.rest, s, std::string());
}

// Listener 2: the player's shots. A creature hit deals the shot's damage; then (and on terrain or a part) what was thrown
// lands where it stopped, unless it breaks.
ProjNext PlayerShotEvent(const ProjHit& h) {
    if (!h.authoritative) return ProjNext::Stop;
    Planetoid* body = Planetoid::findNet(h.body);
    if (h.what == ProjEvent::Creature && h.creature >= 0 && h.creature < Animals_Count()) {
        survival.lastDealtAt = SimTime();
        ++gHits;
        Animals_HitEvent(h.creature, ShotDamage(h, body));
    }
    Land(h, body);
    Animals_FxEnded(h.id); // (a host's clients fly it too)
    return ProjNext::Stop;
}

// (#1222) Listener 3, on a host: a joined player's shots (owner: the session). A creature hit goes through the server's
// kill credit (gRemoteShotHit: Host_HitCreature); what was shot lands the same way.
ProjNext RemoteShotEvent(const ProjHit& h) {
    if (!h.authoritative) return ProjNext::Stop;
    Planetoid* body = Planetoid::findNet(h.body);
    if (h.what == ProjEvent::Creature && h.creature >= 0 && h.creature < Animals_Count()) {
        DamageEvent e = ShotDamage(h, body);
        e.sourceId = 0; // (owner is a session here, not a percept id)
        ++gRemoteHits;
        if (gRemoteShotHit) gRemoteShotHit((uint32_t)h.owner, h.creature, e);
    }
    Land(h, body);
    Animals_FxEnded(h.id);
    return ProjNext::Stop;
}
void Listen() {
    static bool listening = false;
    if (listening) return;
    listening = true;
    Projectiles_SetListener(kListener, PlayerShotEvent);
    Projectiles_SetListener(kRemoteListener, RemoteShotEvent);
}
}

std::function<void(const MsgFire&)> gFireRequest;
std::function<void(uint32_t, int, const DamageEvent&)> gRemoteShotHit;

bool Ranged_MakeShot(const std::string& held, Inventory& inv, int cell, uint64_t body, const DVec3& from, Vector3 dir, float draw,
                     uint64_t owner, ProjSpawn& out, std::string& why) {
    Shot shot;
    if (!ShotFor(held, inv, shot)) { why = "not a ranged weapon"; return false; }
    if (shot.ammo.empty()) { why = NoAmmoText(shot); return false; }
    draw = shot.bow ? std::clamp(draw, 0.0f, 1.0f) : 0.0f;
    const ProjKindSpec& spec = Proj_Kind(shot.kind);
    out = ProjSpawn{};
    out.body = body; out.pos = from; out.vel = Vector3Scale(Vector3Normalize(dir), ShotSpeed(shot, draw)); out.kind = shot.kind;
    out.owner = owner; out.listener = owner ? kRemoteListener : kListener;
    out.targets = kProjHitsCreatures; // (no friendly fire: other players are never hit; PvP is a server setting, off by default)
    out.item = shot.ammo;
    if (shot.fromCell) { // thrown itself: that cell (a composed spear keeps its record)
        if (cell < 0) for (int i = 0; i < (int)inv.grid().size(); ++i) if (inv.grid()[i].id == held) { cell = i; break; }
        if (cell < 0 || cell >= (int)inv.grid().size() || inv.grid()[cell].id != held) { why = "not carried"; return false; }
        if (inv.grid()[cell].hasData()) out.itemData = inv.takeInstance(cell).data;
        else if (!inv.removeAmount(held, 1.0)) { why = "not carried"; return false; }
    } else if (!inv.removeAmount(shot.ammo, 1.0)) { why = NoAmmoText(shot); return false; }
    out.damage = spec.damage > 0.0f ? spec.damage : kSpearDamageScale * Weapon_BaseDamage(held, out.itemData);
    if (shot.bow) out.damage *= kBowQuickDamage + (1.0f - kBowQuickDamage) * draw;
    return true;
}

double Ranged_Cooldown() { return kCooldown; }
float Ranged_StaminaCost() { return kStaminaCost; }
int Ranged_RemoteHits() { return gRemoteHits; }

uint32_t Ranged_Spawn(const ProjSpawn& s) {
    Listen();
    const uint32_t id = Projectiles_Spawn(s);
    Animals_FxShot(id, s.body, s.pos, s.vel, s.kind, s.owner); // (a host's clients fly it too)
    return id;
}

bool Combat7_On() {
    static const bool on = !(getenv("RAYLIBGAME_COMBAT7") && getenv("RAYLIBGAME_COMBAT7")[0] == '0');
    return on;
}

bool Ranged_RmbAims(const std::string& held) { return Combat7_On() && (held == "throwing_stone" || held == "weapon_sling" || held == "weapon_bow"); }
float Ranged_Draw() { return gDraw; }
float Ranged_FovScale() { return gFov; }
bool Ranged_Aiming() { return gAiming; }
int Ranged_Throws() { return gThrows; }
int Ranged_Hits() { return gHits; }

void Ranged_Frame(Scene& world, const PlayerInput& in, Planetoid* here) {
    Listen();
    static double clock = -1.0;
    const double now = SimTime();
    const float dt = clock < 0.0 ? 0.0f : (float)std::clamp(now - clock, 0.0, 0.1);
    clock = now;
    const bool was = gAiming;
    gAiming = false;
    terrainTool.aimingThrow = false;
    gArc.clear();
    Shot shot;
    // The selected hotbar cell (a plain item like a stone never becomes terrainTool.heldTool; a spear does).
    const int sel = Hotbar_Selected();
    const int cell = Inventory::kGrid + sel;
    const std::string held = sel >= 0 ? inventory.grid()[cell].id : std::string();
    const bool can =Combat7_On() && here && here->field && in.enabled && !player.flyMode && !buildTool.active && !survival.dead &&
                     ShotFor(held, inventory, shot) && (Ranged_RmbAims(held) || !terrainTool.rmbBlocks);
    // The bow's zoom eases in and out (about 0.15 s).
    auto ease = [&](float target) { gFov += (target - gFov) * std::min(1.0f, dt * 12.0f); };
    if (!can || !in.down(Act::Secondary)) { gAimFor = 0.0f; gDraw = 0.0f; ease(1.0f); return; }
    gAiming = true;
    terrainTool.aimingThrow = true;
    gAimFor = was ? gAimFor + dt : 0.0f;
    gDraw = shot.bow ? std::clamp(gAimFor / kBowDraw, 0.0f, 1.0f) : 0.0f;
    ease(shot.bow ? 1.0f - (1.0f - kBowZoom) * gDraw : 1.0f);

    const ProjKindSpec& spec = Proj_Kind(shot.kind);
    const float speed = ShotSpeed(shot, gDraw);
    const DVec3 eye = here->toLocalRenderD(world.camera.position, world.renderOrigin);
    const Vector3 look = here->dirToLocal(Vector3Normalize(Vector3Subtract(world.camera.target, world.camera.position)));
    const DVec3 from = eye + Vector3Scale(look, 0.5f);
    const Vector3 vel = Vector3Scale(look, speed);

    // The arc: the same integration as the flight, sampled for the draw (terrain only: a part the shot would hit is shown
    // by the shot).
    {
        DVec3 p = from; Vector3 v = vel;
        const Vector3 up = Vector3Normalize(p.toFloat());
        const float g = 9.81f * Fluid::GravityScale(*here) * spec.gravity;
        auto solid = [&](const DVec3&, const DVec3& b) { return here->densityAt(b.toFloat()) >= ISO_LEVEL; };
        gArcBody = here->netId;
        for (float t = 0.0f; t < kArcTime; t += kArcStep) {
            gArc.push_back(p);
            if (Proj_Integrate(p, v, up, g, kArcStep, solid, nullptr, spec.drag)) { gArc.push_back(p); break; }
        }
    }

    if (!in.hit(Act::Primary) || gAimFor < kMinAim || SimTime() < gNextThrow) return;
    gPrimaryLatch.consume(); // (the press is the throw's: no dig or swing on the same hold)
    if (shot.ammo.empty()) { GameUI_Toast(NoAmmoText(shot)); Audio_Play(Sfx::Error, 0.3f); return; }
    if (survival.stamina < kStaminaCost) { GameUI_Toast("Too tired to throw"); return; }

    if (gNetRole == NetRole::Client) {
        // (#1222) A joined player: the server throws (it pays the ammo from the inventory it keeps, which comes back as
        // inventory deltas, and judges the hits); its flight comes back with the creature fx. The feel stays here.
        if (!gFireRequest) return;
        MsgFire f;
        f.body = here->netId; f.pos = from; f.dir = look; f.draw = gDraw;
        gFireRequest(f);
    } else {
        ProjSpawn s;
        std::string why;
        if (!Ranged_MakeShot(held, inventory, cell, here->netId, from, look, gDraw, 0, s, why)) return;
        Ranged_Spawn(s);
    }
    survival.stamina = std::max(0.0f, survival.stamina - kStaminaCost);
    survival.staminaUsedAt = SimTime();
    gNextThrow = SimTime() + kCooldown;
    ++gThrows;
    ++terrainTool.swings; // (the hands animate a swing)
    Audio_Play(Sfx::Jump, 0.35f, 1.7f);
}

void Ranged_Draw3D(Scene& world) {
    if (!gAiming || gArc.size() < 2) return;
    Planetoid* body = Planetoid::findNet(gArcBody);
    if (!body) return;
    // One matrix at the arc's start (doubles), the points as float offsets from it (the arc is under ~50 m long).
    const DVec3 o = gArc.front();
    rlPushMatrix();
    rlMultMatrixf(MatrixToFloat(body->localModel(o, world.renderOrigin)));
    for (size_t i = 2; i < gArc.size(); i += 2) { // every other sample: dots ~0.5-1.3 m apart
        const Vector3 p = (gArc[i] - o).toFloat();
        const bool last = i + 2 >= gArc.size();
        IB_Cube(p, last ? Vector3{ 0.12f, 0.12f, 0.12f } : Vector3{ 0.04f, 0.04f, 0.04f }, last ? Color{ 255, 220, 120, 255 } : Color{ 235, 235, 225, 255 }, true);
    }
    rlPopMatrix();
}
