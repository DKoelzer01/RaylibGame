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
int gThrows = 0, gHits = 0;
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
bool ShotFor(const std::string& held, Shot& out) {
    out = Shot{};
    if (held == "throwing_stone" || held == "weapon_spear") {
        out.ammo = held; out.fromCell = true;
        return Proj_KindNamed(held == "throwing_stone" ? "thrown_stone" : "thrown_spear", out.kind);
    }
    if (held == "weapon_sling") { // (GUESS: throwing stones first, then plain stone, then gravel)
        for (const char* a : { "throwing_stone", "stone", "gravel" }) if (inventory.count(a) >= 1) { out.ammo = a; break; }
        return Proj_KindNamed("sling_stone", out.kind);
    }
    if (held == "weapon_bow") { // the best arrow carried (GUESS); each arrow is its own kind (its row's id)
        out.bow = true;
        for (const char* a : { "arrow_iron", "arrow_bronze", "arrow_flint" }) if (inventory.count(a) >= 1) { out.ammo = a; break; }
        return Proj_KindNamed(out.ammo.empty() ? "arrow_flint" : out.ammo, out.kind);
    }
    return false;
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
        survival.lastDealtAt = SimTime();
        ++gHits;
        Animals_HitEvent(h.creature, e);
    }
    Land(h, body);
    return ProjNext::Stop;
}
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
    static bool listening = false;
    if (!listening) { listening = true; Projectiles_SetListener(kListener, PlayerShotEvent); }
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
                     ShotFor(held, shot) && (Ranged_RmbAims(held) || !terrainTool.rmbBlocks);
    // The bow's zoom eases in and out (about 0.15 s).
    auto ease = [&](float target) { gFov += (target - gFov) * std::min(1.0f, dt * 12.0f); };
    if (!can || !in.down(Act::Secondary)) { gAimFor = 0.0f; gDraw = 0.0f; ease(1.0f); return; }
    gAiming = true;
    terrainTool.aimingThrow = true;
    gAimFor = was ? gAimFor + dt : 0.0f;
    gDraw = shot.bow ? std::clamp(gAimFor / kBowDraw, 0.0f, 1.0f) : 0.0f;
    ease(shot.bow ? 1.0f - (1.0f - kBowZoom) * gDraw : 1.0f);

    const ProjKindSpec& spec = Proj_Kind(shot.kind);
    const float speed = shot.bow ? spec.speed + (kBowFullSpeed - spec.speed) * gDraw : spec.speed;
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
    if (gNetRole == NetRole::Client) { // (#1222 makes the server throw for a joined player)
        GameUI_Toast("Throwing works in single player and on a host for now");
        Audio_Play(Sfx::Error, 0.3f);
        return;
    }
    if (shot.ammo.empty()) { GameUI_Toast(shot.bow ? "No arrows" : "Nothing to sling: carry stones or gravel"); Audio_Play(Sfx::Error, 0.3f); return; }
    if (survival.stamina < kStaminaCost) { GameUI_Toast("Too tired to throw"); return; }

    ProjSpawn s;
    s.body = here->netId; s.pos = from; s.vel = vel; s.kind = shot.kind;
    s.owner = 0; s.listener = kListener; s.targets = kProjHitsCreatures; // (no friendly fire: other players are never hit, #1222 adds PvP's rule)
    s.item = shot.ammo;
    if (shot.fromCell) {
        InvSlot& slot = inventory.grid()[cell];
        if (slot.empty()) return;
        if (slot.hasData()) { // a composed spear: that one, record and all
            const InvSlot taken = inventory.takeInstance(cell);
            s.itemData = taken.data;
        } else if (!inventory.removeAmount(held, 1.0)) return;
    } else if (!inventory.removeAmount(shot.ammo, 1.0)) return;
    s.damage = spec.damage > 0.0f ? spec.damage : kSpearDamageScale * Weapon_BaseDamage(held, s.itemData);
    if (shot.bow) s.damage *= kBowQuickDamage + (1.0f - kBowQuickDamage) * gDraw;

    Projectiles_Spawn(s);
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
