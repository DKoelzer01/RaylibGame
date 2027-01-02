// The player's ranged weapons (#1221): see ranged.h.
#include "ranged.h"

#include "creatures.h"
#include "simclock.h"
#include "animals.h"
#include "audio.h"
#include "playercues.h"
#include "buildtool.h"
#include "combat.h"
#include "damagenumbers.h"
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
#include "playersession.h"
#include "projectiles.h"
#include "rangedweapons.h"
#include "scene.h"
#include "skillplay.h"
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
constexpr float kArcStep = 1.0f / 30.0f, kArcTime = 3.0f; // s: the shown arc's step and length

bool gAiming = false;
float gAimFor = 0.0f, gDraw = 0.0f, gFov = 1.0f;
double gNextThrow = 0.0;
int gThrows = 0, gHits = 0, gRemoteHits = 0;
// The aimed arc, body-local, for the draw.
uint64_t gArcBody = 0;
std::vector<DVec3> gArc;

// What the held item shoots: the launcher, the kind, and the ammo it uses (the held item itself for a thrown one;
// "" none carried).
struct Shot {
    ProjKind kind{};
    std::string ammo;
    bool fromCell = false; // thrown: the selected cell itself (a composed spear keeps its record)
    const Launcher* launcher = nullptr; // the row that says what it fires and what it costs
    bool draws() const { return launcher && launcher->draw > 0.0f; }
};
// `inv`: whose ammo (the local player's, or a joined player's as the server keeps it, #1222).
bool ShotFor(const std::string& held, const Inventory& inv, Shot& out) {
    out = Shot{};
    const Launcher* l = Launcher_ForItem(held);
    if (!l) return false;
    out.launcher = l;
    if (!l->ammo.empty() && l->ammo[0] == "self") { out.ammo = held; out.fromCell = true; }
    else { for (const std::string& a : l->ammo) if (inv.count(a) >= 1) { out.ammo = a; break; } }
    const std::string kindId = !l->kind.empty() ? l->kind : (!out.ammo.empty() ? out.ammo : l->dryKind);
    return Proj_KindNamed(kindId, out.kind);
}
float ShotSpeed(const Shot& shot, float draw) {
    const ProjKindSpec& spec = Proj_Kind(shot.kind);
    return Launcher_Speed(*shot.launcher, spec.speed, draw);
}
const char* NoAmmoText(const Shot& shot) {
    return shot.launcher->noAmmo.empty() ? "No ammo" : shot.launcher->noAmmo.c_str();
}
// (#3386) The record of the launcher copy that fires: the cell if it holds `held`, else the first carried copy with a record ("" for a plain one).
std::string LauncherData(const Inventory& inv, const std::string& held, int cell) {
    const std::vector<InvSlot>& g = inv.grid();
    if (cell >= 0 && cell < (int)g.size() && g[cell].id == held) return g[cell].data;
    for (const InvSlot& s : g) if (s.id == held && s.hasData()) return s.data;
    return std::string();
}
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
    if (h.addedAmount > 0.0f) { e.extraAmount = h.addedAmount; e.extraType = h.addedType; } // (#3386) the launcher's added elemental damage
    Crit_Roll(e, CritStats{ h.critChance, h.critBonus }); // (#3356) one roll per hit, both components
    return e;
}

// (#3359) The local player's ranged-skill perks on a hit: the launcher's damage stat on both damage components, its poise stat on the poise.
void ApplyShotPerks(DamageEvent& e, const std::string& launcher) { const float d = (float)SkillPlay_RangedStat(launcher, "damage"); e.amount *= d; e.extraAmount *= d; e.poise *= (float)SkillPlay_RangedStat(launcher, "poise"); }
// (#3359) The draw fraction after `aimFor` s of RMB: the launcher's draw time shortened by the draw stat (Quick Draw).
float DrawAmount(const std::string& launcher, float aimFor, float drawTime) { return std::clamp(aimFor * (float)SkillPlay_RangedStat(launcher, "draw") / drawTime, 0.0f, 1.0f); }

void Land(const ProjHit& h, Planetoid* body) {
    const ProjKindSpec& spec = Proj_Kind(h.kind);
    // (#3557) An expired shot lands too: what it carries drops at its rest (the expiry point, mid-flight) and falls.
    if (spec.recover.empty() || !body) return;
    if (Proj_Breaks(h.id, h.kind, h.recoverBonus)) { Audio_Play(Sfx::ShotBreak, 0.25f, 2.2f); return; }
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
        {
            // (#3355) the species id and elite flag read before the hit: after a kill the creature is gone.
            const std::string speciesId = Animals_SpeciesOf(h.creature).first;
            const bool elite = Animals_EliteOf(h.creature) != 0;
            float maxHp = 0.0f, w = 0.0f, r = 0.0f;
            Animals_SpeciesStats(speciesId, maxHp, w, r); // (#3359) the XP tier's health
            const float hpBefore = Animals_HealthOf(h.creature); double paid = Animals_XpPaidOf(h.creature); // (#3477) the XP is paid by the share of its health the shot took
            DamageEvent se = ShotDamage(h, body);
            ApplyShotPerks(se, h.launcher); // (#3359) the launcher's ranged perks
            float dealt = 0.0f;
            const bool fell = Animals_HitEvent(h.creature, se, &dealt);
            survival.lastDealtDamage = dealt; // (#3758) record the dealt damage for the hit-stop
            SkillPlay_RangedHitXp(h.launcher, h.damage, maxHp, fell, speciesId, elite, dealt, hpBefore, &paid); // (#3359) the shot pays the launcher's skill
            if (!fell) Animals_SetXpPaid(h.creature, paid); // (a kill removed it)
            if (body) DamageNumbers_FromHit(h.body, h.pos, body->dirToWorld(Vector3Normalize(h.pos.toFloat())), se, dealt, se.crit, false);
        }
    }
    Land(h, body);
    Animals_FxEnded(h.id); // (a host's clients fly it too)
    return ProjNext::Stop;
}

// (#1222) Listener 3, on a host: a joined player's shots (owner: the session). A creature hit goes through the server's
// kill credit and XP (gRemoteShotHit: Host_RemoteShotHit, #3433); what was shot lands the same way.
ProjNext RemoteShotEvent(const ProjHit& h) {
    if (!h.authoritative) return ProjNext::Stop;
    Planetoid* body = Planetoid::findNet(h.body);
    if (h.what == ProjEvent::Creature && h.creature >= 0 && h.creature < Animals_Count()) {
        DamageEvent e = ShotDamage(h, body);
        e.sourceId = 0; // (owner is a session here, not a percept id)
        ++gRemoteHits;
        if (gRemoteShotHit) gRemoteShotHit((uint32_t)h.owner, h.creature, e, h.launcher, h.damage);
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
uint32_t gFireSession = 0;
std::function<void(uint32_t, int, const DamageEvent&, const std::string&, float)> gRemoteShotHit;

uint32_t ShotPredictor::Fire(uint8_t kind, double now) {
    Shot s;
    s.local = next++;
    if (next == 0) next = 0x80000000u;
    s.kind = kind; s.at = now;
    shots.push_back(s);
    return s.local;
}
uint32_t ShotPredictor::Claim(uint32_t server, uint8_t kind, double now) {
    for (Shot& s : shots) // (oldest first: shots go out and come back in order)
        if (!s.server && s.kind == kind && now - s.at <= kWait) { s.server = server; return s.local; }
    return 0;
}
uint32_t ShotPredictor::Ended(uint32_t server) {
    for (size_t i = 0; i < shots.size(); ++i)
        if (shots[i].server == server) { const uint32_t l = shots[i].local; shots.erase(shots.begin() + i); return l; }
    return 0;
}
void ShotPredictor::Expire(double now, std::vector<uint32_t>& end) {
    for (size_t i = 0; i < shots.size();) {
        const Shot& s = shots[i];
        if (!s.server && now - s.at > kWait) end.push_back(s.local); // (refused: it never flew)
        else if (!(s.server && now - s.at > kKeep)) { ++i; continue; }
        shots.erase(shots.begin() + i);
    }
}
ShotPredictor& Ranged_Predictor() { static ShotPredictor p; return p; }

bool Ranged_MakeShot(const std::string& held, Inventory& inv, const std::string& data, uint64_t body, const DVec3& from, Vector3 dir, float draw,
                     uint64_t owner, ProjSpawn& out, std::string& why, const SkillState* skills) {
    Shot shot;
    if (!ShotFor(held, inv, shot)) { why = "not a ranged weapon"; return false; }
    if (shot.ammo.empty()) { why = NoAmmoText(shot); return false; }
    int cell = inv.findInstance(held, data); // (#3472) the client's copy by its record: grid layouts of client and server differ, so a cell number means nothing here
    // No copy has that record (or data is empty), so cell stays -1 and the fallbacks below take the first copy with the held
    // id: safe, the id is still checked against what the player carries, so the worst case is the copy the server chose
    // before #3397, never an item the player does not own.
    draw = shot.draws() ? std::clamp(draw, 0.0f, 1.0f) : 0.0f;
    const ProjKindSpec& spec = Proj_Kind(shot.kind);
    out = ProjSpawn{};
    out.body = body; out.pos = from; out.vel = Vector3Scale(Vector3Normalize(dir), ShotSpeed(shot, draw)); out.kind = shot.kind;
    out.owner = owner; out.listener = owner ? kRemoteListener : kListener;
    out.targets = kProjHitsCreatures; // (no friendly fire: other players are never hit; PvP is a server setting, off by default)
    out.item = shot.ammo;
    out.launcher = held; // (#3359) the shot carries its launcher: the ranged skill's key
    if (shot.fromCell) { // thrown itself: that cell (a composed spear keeps its record)
        if (cell < 0) for (int i = 0; i < (int)inv.grid().size(); ++i) if (inv.grid()[i].id == held) { cell = i; break; }
        if (cell < 0 || cell >= (int)inv.grid().size() || inv.grid()[cell].id != held) { why = "not carried"; return false; }
        if (inv.grid()[cell].hasData()) out.itemData = inv.takeInstance(cell).data;
        else if (!inv.removeAmount(held, 1.0)) { why = "not carried"; return false; }
    } else if (!inv.removeAmount(shot.ammo, 1.0)) { why = NoAmmoText(shot); return false; }
    out.damage = (spec.damage > 0.0f ? spec.damage : Weapon_BaseDamage(held, out.itemData)) * shot.launcher->damage * Launcher_DamageShare(*shot.launcher, draw);
    { // (#3386) the launcher copy's added elemental damage rides on the shot; a quick bow shot scales it like the primary (GUESS)
        const AddedDamage ad = Weapon_AddedDamage(held, shot.fromCell ? out.itemData : LauncherData(inv, held, cell));
        out.addedAmount = ad.amount * Launcher_DamageShare(*shot.launcher, draw);
        out.addedType = ad.type;
    }
    { const CritStats cs = Weapon_CritStats(held, shot.fromCell ? out.itemData : LauncherData(inv, held, cell)); out.critChance = cs.chance; out.critBonus = cs.bonus; } // (#3356)
    if (skills) SkillPlay_ApplyShotLaunch(*skills, held, out); // (#3433) speed, crit and recovery perks
    return true;
}

// The player's held item decides the cooldown and the stamina cost; what is not a launcher falls back to the struct defaults.
double Ranged_Cooldown(const std::string& held) { const Launcher* l = Launcher_ForItem(held); return (double)(l ? l->rate : Launcher{}.rate); }
float Ranged_StaminaCost(const std::string& held) { const Launcher* l = Launcher_ForItem(held); return l ? l->stamina : Launcher{}.stamina; }
int Ranged_RemoteHits() { return gRemoteHits; }

uint32_t Ranged_Spawn(const ProjSpawn& s) {
    Listen();
    const uint32_t id = Projectiles_Spawn(s);
    if (const Launcher* l = Launcher_ForItem(s.launcher); l && (l->cls == LauncherClass::Firearm || l->cls == LauncherClass::Energy))
        if (const Planetoid* pb = Planetoid::findNet(s.body); pb) // (#3690) s.body is a NetId; the menace loop compares Planetoid::id
            Noise_Emit(pb->id, s.pos.toFloat(), NoiseTune::kShot, Animals_Clock(), kPlayerSource | s.owner); // (#3690) gunfire and energy fire scare the cave
    Animals_FxShot(id, s.body, s.pos, s.vel, s.kind, s.owner); // (a host's clients fly it too)
    return id;
}

bool Combat7_On() {
    static const bool on = !(getenv("RAYLIBGAME_COMBAT7") && getenv("RAYLIBGAME_COMBAT7")[0] == '0');
    return on;
}

bool Ranged_RmbAims(const std::string& held) {
    const Launcher* l = Launcher_ForItem(held);
    return Combat7_On() && l && l->aimRmb;
}
float Ranged_Draw() { return gDraw; }
float Ranged_FovScale() { return gFov; }
bool Ranged_Aiming() { return gAiming; }
int Ranged_Throws() { return gThrows; }
int Ranged_Hits() { return gHits; }

void Ranged_Frame(Scene& world, const PlayerInput& in, Planetoid* here) {
    Listen();
    static double clock = -1.0;
    const double now = SimTime();
    if (!Ranged_Predictor().shots.empty()) { // (#2682) our shots the server refused: gone
        std::vector<uint32_t> end;
        Ranged_Predictor().Expire(now, end);
        for (uint32_t id : end) Projectiles_End(id);
    }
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
    gDraw = shot.draws() ? DrawAmount(held, gAimFor, shot.launcher->draw) : 0.0f; // (#3359) Quick Draw shortens it
    ease(shot.draws() ? 1.0f - (1.0f - shot.launcher->zoom) * gDraw : 1.0f);

    const ProjKindSpec& spec = Proj_Kind(shot.kind);
    const float speed = ShotSpeed(shot, gDraw) * (float)SkillPlay_RangedStat(held, "speed"); // (#3433) Light Shafts: the aim arc and a joined client's predicted flight match the server's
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
    if (survival.stamina < shot.launcher->stamina) { GameUI_Toast("Too tired to throw"); return; }

    if (gNetRole == NetRole::Client) {
        // (#1222) A joined player: the server throws (it pays the ammo from the inventory it keeps, which comes back as
        // inventory deltas, and judges the hits). The feel stays here, and (#2682) so does its flight, at once: the server's
        // copy in the creature fx is matched to it (Animals_ApplyFx), and the server's end ends it.
        if (!gFireRequest) return;
        MsgFire f;
        f.body = here->netId; f.pos = from; f.dir = look; f.draw = gDraw; f.item = held; f.data = inventory.grid()[cell].data; // (#3472) the copy fired by its record, which of two same-id copies
        gFireRequest(f);
        ProjSpawn s;
        s.body = here->netId; s.pos = from; s.vel = vel; s.kind = shot.kind; s.owner = gFireSession;
        s.item = shot.ammo; s.authoritative = false; s.listener = 0; // (a flight only, as the server's copies)
        s.id = Ranged_Predictor().Fire((uint8_t)shot.kind, now);
        Projectiles_Spawn(s);
    } else {
        ProjSpawn s;
        std::string why;
        if (!Ranged_MakeShot(held, inventory, inventory.grid()[cell].data, here->netId, from, look, gDraw, 0, s, why, &LocalSession().skills)) return;
        Ranged_Spawn(s);
    }
    survival.stamina = std::max(0.0f, survival.stamina - shot.launcher->stamina);
    survival.staminaUsedAt = SimTime();
    gNextThrow = SimTime() + shot.launcher->rate;
    ++gThrows;
    ++terrainTool.swings; // (the hands animate a swing)
    const bool bow = shot.launcher->cls == LauncherClass::Bow || shot.launcher->cls == LauncherClass::Crossbow;
    PlayerCue_Play(bow ? PlayerCue::BowShot : PlayerCue::Throw);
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

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#2682): a client's own shots matched to the server's copies ----
#include <gtest/gtest.h>

TEST(ShotPredictor, TheServersCopyOfOurShotIsMatchedOldestFirstAndItsEndEndsOurs) {
    ShotPredictor p;
    const uint32_t a = p.Fire(3, 10.0), b = p.Fire(3, 10.7);
    EXPECT_NE(a, b);
    EXPECT_GE(a, 0x80000000u) << "a local id never meets a server's";
    EXPECT_EQ(p.Claim(17, 3, 10.1), a) << "the first copy back is the first shot";
    EXPECT_EQ(p.Claim(18, 3, 10.8), b);
    EXPECT_EQ(p.Claim(19, 3, 10.9), 0u) << "a third copy is not ours (no shot waits)";
    EXPECT_EQ(p.Ended(18), b);
    EXPECT_EQ(p.Ended(18), 0u) << "(ended once)";
    EXPECT_EQ(p.Ended(17), a);
    EXPECT_TRUE(p.shots.empty());
}

TEST(ShotPredictor, AnotherKindOrALateCopyIsNotOurs) {
    ShotPredictor p;
    const uint32_t a = p.Fire(3, 10.0);
    EXPECT_EQ(p.Claim(17, 4, 10.1), 0u) << "another kind: someone else's shot";
    EXPECT_EQ(p.Claim(17, 3, 10.0 + ShotPredictor::kWait + 0.1), 0u) << "past the wait: not this one";
    EXPECT_EQ(p.Claim(17, 3, 10.2), a);
}

TEST(ShotPredictor, AShotTheServerNeverSendsEndsAfterTheWaitAMatchedOneIsKept) {
    ShotPredictor p;
    const uint32_t a = p.Fire(3, 10.0), b = p.Fire(3, 10.2);
    EXPECT_EQ(p.Claim(17, 3, 10.1), a);
    std::vector<uint32_t> end;
    p.Expire(10.0 + ShotPredictor::kWait - 0.1, end);
    EXPECT_TRUE(end.empty()) << "still waiting";
    p.Expire(10.2 + ShotPredictor::kWait + 0.1, end);
    ASSERT_EQ(end.size(), 1u);
    EXPECT_EQ(end[0], b) << "the refused one ends; the matched one waits for the server's end";
    EXPECT_EQ(p.shots.size(), 1u);
    end.clear();
    p.Expire(10.0 + ShotPredictor::kKeep + 1.0, end);
    EXPECT_TRUE(end.empty()) << "a matched one is dropped from the list, not ended (its flight ends on its own)";
    EXPECT_TRUE(p.shots.empty());
}

// ---- Unit tests: the host's cooldown and stamina cost come from the held item's launcher row ----
TEST(Launcher, HostCooldownUsesHeldRow) {
    Launcher* sling = const_cast<Launcher*>(Launcher_Find("sling"));
    ASSERT_NE(sling, nullptr);
    const float oldRate = sling->rate, oldStamina = sling->stamina;
    struct Restore { Launcher* l; float rate, stamina; ~Restore() { l->rate = rate; l->stamina = stamina; } } restore{ sling, oldRate, oldStamina };
    sling->rate = 1.5f;
    sling->stamina = 11.0f;
    EXPECT_DOUBLE_EQ(Ranged_Cooldown("weapon_sling"), 1.5);
    EXPECT_FLOAT_EQ(Ranged_StaminaCost("weapon_sling"), 11.0f);
    EXPECT_DOUBLE_EQ(Ranged_Cooldown("no_such_item"), (double)Launcher{}.rate) << "not a launcher: the struct defaults";
    EXPECT_FLOAT_EQ(Ranged_StaminaCost("no_such_item"), Launcher{}.stamina);
}

// ---- Unit tests (#3386): the launcher copy's added elemental damage rides on the shot and on its hit ----
#include "composed.h"
#include "gear.h"
#include "itemdata.h"

TEST(Ranged, AddedDamageRidesTheShot) { // (#3386)
    ASSERT_TRUE(Composed_Load());
    const std::string copy = ItemData::Set(ItemData::Set("", "r", "2"), "a", "add_cold:3000");
    Inventory inv;
    const int cell = inv.addInstance("weapon_bow", copy);
    ASSERT_GE(cell, 0);
    inv.add("arrow_flint", 3);
    ProjSpawn s; std::string why;
    ASSERT_TRUE(Ranged_MakeShot("weapon_bow", inv, copy, 1, DVec3{}, Vector3{ 0, 0, 1 }, 1.0f, 0, s, why)) << why;
    EXPECT_NEAR(s.addedAmount, 3.0f, 1e-4f);
    EXPECT_EQ(s.addedType, DamageType::Cold);
    ProjHit h; h.kind = s.kind; h.damage = s.damage; h.addedAmount = s.addedAmount; h.addedType = s.addedType;
    const DamageEvent e = ShotDamage(h, nullptr);
    EXPECT_EQ(e.extraType, DamageType::Cold);
    Resistances res; res.r[(int)DamageType::Cold] = 0.5f;
    EXPECT_NEAR(Damage_ApplyEvent(e.amount, e.type, e.extraAmount, e.extraType, res), Damage_Apply(e.amount, e.type, res) + 1.5f, 1e-3f);
    Inventory plain; // a bow with no affix: exactly what it did before
    plain.addInstance("weapon_bow", ItemData::Set("", "r", "1"));
    plain.add("arrow_flint", 3);
    ProjSpawn p;
    ASSERT_TRUE(Ranged_MakeShot("weapon_bow", plain, std::string(), 1, DVec3{}, Vector3{ 0, 0, 1 }, 1.0f, 0, p, why)) << why;
    EXPECT_FLOAT_EQ(p.addedAmount, 0.0f);
    EXPECT_FLOAT_EQ(p.damage, s.damage);
    ProjHit ph; ph.kind = p.kind; ph.damage = p.damage;
    EXPECT_FLOAT_EQ(ShotDamage(ph, nullptr).extraAmount, 0.0f);
}

// ---- Unit tests (#3356): the launcher copy's crit stats ride on the shot and multiply its damage ----
TEST(Ranged, CritStatsRideTheShot) { // (#3356)
    ASSERT_TRUE(Composed_Load());
    const std::string copy = ItemData::Set(ItemData::Set("", "r", "2"), "a", "crit_chance:50000,crit_dmg:50000");
    Inventory inv;
    const int cell = inv.addInstance("weapon_bow", copy);
    ASSERT_GE(cell, 0);
    inv.add("arrow_flint", 3);
    ProjSpawn s; std::string why;
    ASSERT_TRUE(Ranged_MakeShot("weapon_bow", inv, copy, 1, DVec3{}, Vector3{ 0, 0, 1 }, 1.0f, 0, s, why)) << why;
    EXPECT_GT(s.critChance, 0.05f);
    EXPECT_GT(s.critBonus, 0.2f);
    Inventory plain; // a bow with no crit affix never crits
    plain.addInstance("weapon_bow", ItemData::Set("", "r", "1"));
    plain.add("arrow_flint", 3);
    ProjSpawn p;
    ASSERT_TRUE(Ranged_MakeShot("weapon_bow", plain, std::string(), 1, DVec3{}, Vector3{ 0, 0, 1 }, 1.0f, 0, p, why)) << why;
    EXPECT_FLOAT_EQ(p.critChance, 0.0f);
    EXPECT_FLOAT_EQ(p.critBonus, 0.0f);
}

TEST(Ranged, CritMultipliesAShotsDamage) { // (#3356)
    ASSERT_TRUE(Composed_Load());
    const std::string copy = ItemData::Set(ItemData::Set("", "r", "2"), "a", "crit_chance:50000,crit_dmg:50000");
    Inventory inv;
    const int cell = inv.addInstance("weapon_bow", copy);
    ASSERT_GE(cell, 0);
    inv.add("arrow_flint", 3);
    ProjSpawn s; std::string why;
    ASSERT_TRUE(Ranged_MakeShot("weapon_bow", inv, copy, 1, DVec3{}, Vector3{ 0, 0, 1 }, 1.0f, 0, s, why)) << why;
    ProjHit h; h.kind = s.kind; h.damage = s.damage; h.addedAmount = 2.0f;
    h.critChance = 1.0f; h.critBonus = 0.5f;
    const DamageEvent e = ShotDamage(h, nullptr);
    ASSERT_TRUE(e.crit);
    EXPECT_NEAR(e.amount, h.damage * 2.0f, 1e-4f);
    EXPECT_NEAR(e.extraAmount, 4.0f, 1e-4f);
    h.critChance = 0.0f; // no chance: no crit, the damage rides plain
    const DamageEvent plain = ShotDamage(h, nullptr);
    EXPECT_FALSE(plain.crit);
    EXPECT_NEAR(plain.amount, h.damage, 1e-4f);
}

TEST(Ranged, AddedDamageOnAThrownSpear) { // (#3386)
    ASSERT_TRUE(Composed_Load());
    const std::string copy = ItemData::Set(ItemData::Set(Composed_MakeData("bronze"), "r", "2"), "a", "add_heat:2000");
    Inventory inv;
    const int cell = inv.addInstance("weapon_spear", copy);
    ASSERT_GE(cell, 0);
    ProjSpawn s; std::string why;
    ASSERT_TRUE(Ranged_MakeShot("weapon_spear", inv, copy, 1, DVec3{}, Vector3{ 0, 0, 1 }, 0.0f, 0, s, why)) << why;
    EXPECT_NEAR(s.addedAmount, 2.0f, 1e-4f);
    EXPECT_EQ(s.addedType, DamageType::Heat);
    ProjHit h; h.kind = s.kind; h.damage = s.damage; h.addedAmount = s.addedAmount; h.addedType = s.addedType;
    const DamageEvent e = ShotDamage(h, nullptr);
    EXPECT_NEAR(e.extraAmount, 2.0f, 1e-4f);
    EXPECT_EQ(e.extraType, DamageType::Heat);
    Inventory plain; // the same spear without an affix throws exactly what it did before
    const std::string plainData = Composed_MakeData("bronze");
    const int pc = plain.addInstance("weapon_spear", plainData);
    ASSERT_GE(pc, 0);
    ProjSpawn p;
    ASSERT_TRUE(Ranged_MakeShot("weapon_spear", plain, plainData, 1, DVec3{}, Vector3{ 0, 0, 1 }, 0.0f, 0, p, why)) << why;
    EXPECT_FLOAT_EQ(p.addedAmount, 0.0f);
    EXPECT_FLOAT_EQ(p.damage, s.damage);
}

// ---- Unit tests (#3472): the record of the launcher copy the shot is fired from picks the copy whose affix rides on it ----
TEST(Ranged, FireRecordPicksTheCopy) {
    ASSERT_TRUE(Composed_Load());
    Inventory inv;
    inv.add("arrow_flint", 6);
    const std::string coldData = ItemData::Set(ItemData::Set("", "r", "2"), "a", "add_cold:3000");
    const std::string heatData = ItemData::Set(ItemData::Set("", "r", "2"), "a", "add_heat:2000");
    const int cold = inv.addInstance("weapon_bow", coldData);
    const int heat = inv.addInstance("weapon_bow", heatData);
    ASSERT_GE(cold, 0);
    ASSERT_GE(heat, 0);
    ASSERT_NE(cold, heat);
    ProjSpawn s; std::string why;
    ASSERT_TRUE(Ranged_MakeShot("weapon_bow", inv, heatData, 1, DVec3{}, Vector3{ 0, 0, 1 }, 1.0f, 0, s, why)) << why;
    EXPECT_NEAR(s.addedAmount, 2.0f, 1e-4f);
    EXPECT_EQ(s.addedType, DamageType::Heat);
    ASSERT_TRUE(Ranged_MakeShot("weapon_bow", inv, coldData, 1, DVec3{}, Vector3{ 0, 0, 1 }, 1.0f, 0, s, why)) << why;
    EXPECT_NEAR(s.addedAmount, 3.0f, 1e-4f);
    EXPECT_EQ(s.addedType, DamageType::Cold);
    // No record is no hint: the first copy with a record (the cold one) fires instead.
    const std::string bad[] = { "", "r=9;a=add_heat:1" }; // (none, and a record no copy carries)
    for (int i = 0; i < (int)(sizeof(bad) / sizeof(bad[0])); ++i) {
        ProjSpawn b;
        ASSERT_TRUE(Ranged_MakeShot("weapon_bow", inv, bad[i], 1, DVec3{}, Vector3{ 0, 0, 1 }, 1.0f, 0, b, why)) << why;
        EXPECT_NEAR(b.addedAmount, 3.0f, 1e-4f) << "record '" << bad[i] << "'";
        EXPECT_EQ(b.addedType, DamageType::Cold) << "record '" << bad[i] << "'";
    }
}

TEST(Ranged, FireNoRecordForAThrownSpear) {
    ASSERT_TRUE(Composed_Load());
    Inventory inv;
    const int a = inv.addInstance("weapon_spear", ItemData::Set(ItemData::Set(Composed_MakeData("bronze"), "r", "2"), "a", "add_heat:2000"));
    ASSERT_GE(a, 0);
    inv.add("arrow_flint", 1); // another cell exists, so the spear is not the only thing carried
    ProjSpawn s; std::string why;
    ASSERT_TRUE(Ranged_MakeShot("weapon_spear", inv, std::string(), 1, DVec3{}, Vector3{ 0, 0, 1 }, 0.0f, 0, s, why)) << why;
    EXPECT_NEAR(s.addedAmount, 2.0f, 1e-4f);
    EXPECT_EQ(s.addedType, DamageType::Heat);
}

// ---- Unit tests (#3472): the copy the record picks is the one thrown; the grid layout of client and server differs ----
TEST(Ranged, FireTwoSpearsAfterALayoutMismatch) {
    ASSERT_TRUE(Composed_Load());
    const std::string rare = ItemData::Set(ItemData::Set(Composed_MakeData("bronze"), "r", "2"), "a", "add_heat:2000");
    const std::string plain = Composed_MakeData("bronze");
    Inventory inv; // rare first: the plain one lands in another cell than the server's grid would say
    inv.addInstance("weapon_spear", rare);
    inv.addInstance("weapon_spear", plain);
    ProjSpawn s; std::string why;
    ASSERT_TRUE(Ranged_MakeShot("weapon_spear", inv, plain, 1, DVec3{}, Vector3{ 0, 0, 1 }, 0.0f, 0, s, why)) << why;
    EXPECT_EQ(s.itemData, plain);
    EXPECT_FLOAT_EQ(s.addedAmount, 0.0f); // the plain copy adds nothing
    EXPECT_LT(inv.findInstance("weapon_spear", plain), 0) << "the thrown one left";
    EXPECT_GE(inv.findInstance("weapon_spear", rare), 0) << "the rare one is still carried";
    Inventory inv2; // the other layout: plain first, rare second; the record still picks the rare one
    inv2.addInstance("weapon_spear", plain);
    inv2.addInstance("weapon_spear", rare);
    ASSERT_TRUE(Ranged_MakeShot("weapon_spear", inv2, rare, 1, DVec3{}, Vector3{ 0, 0, 1 }, 0.0f, 0, s, why)) << why;
    EXPECT_EQ(s.itemData, rare);
    EXPECT_NEAR(s.addedAmount, 2.0f, 1e-4f);
    EXPECT_EQ(s.addedType, DamageType::Heat);
    EXPECT_GE(inv2.findInstance("weapon_spear", plain), 0) << "the plain one is still carried";
    EXPECT_LT(inv2.findInstance("weapon_spear", rare), 0) << "the thrown one left";
}

TEST(Ranged, FireUnknownRecordTakesTheFirstCopy) {
    ASSERT_TRUE(Composed_Load());
    const std::string rare = ItemData::Set(ItemData::Set(Composed_MakeData("bronze"), "r", "2"), "a", "add_heat:2000");
    const std::string plain = Composed_MakeData("bronze");
    Inventory inv;
    inv.addInstance("weapon_spear", rare);
    inv.addInstance("weapon_spear", plain);
    int first = -1; // the first grid cell holding weapon_spear: the record "r=9;a=add_cold:1" no copy carries
    for (int i = 0; i < (int)inv.grid().size(); ++i) if (inv.grid()[i].id == "weapon_spear") { first = i; break; }
    ASSERT_GE(first, 0);
    const std::string firstData = inv.grid()[first].data; // read before the shot: the thrown copy's cell is emptied
    ProjSpawn s; std::string why;
    ASSERT_TRUE(Ranged_MakeShot("weapon_spear", inv, "r=9;a=add_cold:1", 1, DVec3{}, Vector3{ 0, 0, 1 }, 0.0f, 0, s, why)) << why;
    EXPECT_EQ(s.itemData, firstData) << "the first copy's record was left in out.itemData";
    EXPECT_EQ(s.itemData, rare); // rare is added first, so it sits in that cell
}

TEST(Ranged, FireRecordPicksTheBowCopy) {
    ASSERT_TRUE(Composed_Load());
    const std::string rare = ItemData::Set(ItemData::Set(Composed_MakeData("bronze"), "r", "2"), "a", "add_heat:2000");
    const std::string plainBow = ItemData::Set("", "r", "1");
    Inventory inv; // a bow pair: rare first, plain second, plus arrows
    inv.addInstance("weapon_bow", rare);
    inv.addInstance("weapon_bow", plainBow);
    inv.add("arrow_flint", 3);
    ProjSpawn s; std::string why;
    ASSERT_TRUE(Ranged_MakeShot("weapon_bow", inv, plainBow, 1, DVec3{}, Vector3{ 0, 0, 1 }, 1.0f, 0, s, why)) << why;
    EXPECT_FLOAT_EQ(s.addedAmount, 0.0f); // the plain copy adds nothing
    ASSERT_TRUE(Ranged_MakeShot("weapon_bow", inv, rare, 1, DVec3{}, Vector3{ 0, 0, 1 }, 1.0f, 0, s, why)) << why;
    EXPECT_NEAR(s.addedAmount, 2.0f, 1e-4f);
    EXPECT_EQ(s.addedType, DamageType::Heat);
}

// ---- Unit tests (#3359): the shot carries its launcher, and the local player's ranged perks ride on the hit ----
#include "skills.h"
#include "playersession.h"

TEST(Ranged, ShotCarriesItsLauncher) {
    ASSERT_TRUE(Composed_Load());
    Inventory inv;
    inv.add("arrow_flint", 3);
    const std::string bowData = ItemData::Set("", "r", "1");
    const int cell = inv.addInstance("weapon_bow", bowData);
    ASSERT_GE(cell, 0);
    ProjSpawn s; std::string why;
    ASSERT_TRUE(Ranged_MakeShot("weapon_bow", inv, bowData, 1, DVec3{}, Vector3{ 0, 0, 1 }, 1.0f, 0, s, why)) << why;
    EXPECT_EQ(s.launcher, "weapon_bow");
    Inventory thrown; // a spear is thrown itself: the held cell is the launcher
    const std::string spearData = Composed_MakeData("bronze");
    const int pc = thrown.addInstance("weapon_spear", spearData);
    ASSERT_GE(pc, 0);
    ProjSpawn t;
    ASSERT_TRUE(Ranged_MakeShot("weapon_spear", thrown, spearData, 1, DVec3{}, Vector3{ 0, 0, 1 }, 0.0f, 0, t, why)) << why;
    EXPECT_EQ(t.launcher, "weapon_spear");
}

TEST(Ranged, PerksScaleTheHit) {
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    LocalSession().skills.ranks["steady_aim"] = 10; // a bow's damage +20%
    ProjHit h; h.kind = ProjKind::Stone; h.damage = 10.0f;
    DamageEvent e = ShotDamage(h, nullptr);
    e.extraAmount = 4.0f;
    ApplyShotPerks(e, "weapon_bow");
    EXPECT_NEAR(e.amount, 12.0f, 1e-4f);
    EXPECT_NEAR(e.extraAmount, 4.8f, 1e-4f);
    DamageEvent plain = ShotDamage(h, nullptr); // a sling's damage: no thrown perk yet, so nothing scales
    ApplyShotPerks(plain, "weapon_sling");
    EXPECT_FLOAT_EQ(plain.amount, 10.0f);
    DamageEvent none = ShotDamage(h, nullptr); // a shot from no launcher at all
    ApplyShotPerks(none, "");
    EXPECT_FLOAT_EQ(none.amount, 10.0f);
    LocalSession().skills.ranks.erase("steady_aim");
    LocalSession().skills.ranks["strong_arm"] = 10; // a sling's damage +20%
    DamageEvent thrown = ShotDamage(h, nullptr);
    ApplyShotPerks(thrown, "weapon_sling");
    EXPECT_NEAR(thrown.amount, 12.0f, 1e-4f);
    DamageEvent bow = ShotDamage(h, nullptr); // Ball Weight is a firearms poise stat: a bow's poise stays
    LocalSession().skills.ranks["ball_weight"] = 5;
    ApplyShotPerks(bow, "weapon_bow");
    EXPECT_FLOAT_EQ(bow.poise, h.damage);
    LocalSession().skills.ranks.erase("strong_arm");
    LocalSession().skills.ranks.erase("ball_weight");
}

TEST(Ranged, QuickDrawShortensTheDraw) {
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    EXPECT_NEAR(DrawAmount("weapon_bow", 0.4f, 0.8f), 0.5f, 1e-4f); // no perk: 0.4 s of an 0.8 s draw
    LocalSession().skills.ranks["quick_draw"] = 5; // +15% draw
    EXPECT_NEAR(DrawAmount("weapon_bow", 0.4f, 0.8f), 0.575f, 1e-4f);
    EXPECT_FLOAT_EQ(DrawAmount("weapon_bow", 2.0f, 0.8f), 1.0f); // (never past full)
    LocalSession().skills.ranks.erase("quick_draw");
}

#include <memory>
#include "unit_helpers.h"

TEST(Projectiles, AnExpiredShotDropsItsItemWhereItExpired) { // (#3557)
    ProjKind k;
    ASSERT_TRUE(Proj_KindNamed("thrown_spear", k)); // recover "self", breakChance 0: the drop is deterministic
    EXPECT_EQ(Proj_Kind(k).recover, "self");
    EXPECT_FLOAT_EQ(Proj_Kind(k).breakChance, 0.0f);
    auto body = std::make_unique<Planetoid>("expire-drop", DVec3{0, 0, 0}, Vector3{0, 0, 0}, 1.0f, 42u, 1000.0f);
    body->netId = 0x3557D1;
    ProjHit got; bool seen = false;
    Projectiles_Reset();
    Projectiles_SetListener(kListener, [&](const ProjHit& h) { got = h; seen = true; return PlayerShotEvent(h); });
    ProjSpawn s; s.body = body->netId; s.kind = k; s.pos = {0, 40000, 0}; s.vel = {10, 0, 0}; s.targets = 0; s.listener = kListener;
    s.item = "weapon_spear";
    Projectiles_Spawn(s);
    for (int i = 0; i < 31; ++i) Projectiles_Step(UnitTest::FieldOnlyScene(), 1.0f); // life 30 s at 1 g (projectiles.txt): expired in flight
    EXPECT_EQ(Projectiles_Count(), 0);
    ASSERT_TRUE(seen);
    EXPECT_EQ(got.what, ProjEvent::Expire);
    std::vector<InvSlot> items;
    EXPECT_TRUE(Combat_TakePileNear(body->name, got.rest.toFloat(), 1.0f, items)) << "the expired spear's item drops where it expired";
    ASSERT_EQ(items.size(), 1u);
    EXPECT_EQ(items[0].id, "weapon_spear");
    EXPECT_EQ(items[0].centi, 100);
    Projectiles_SetListener(kListener, PlayerShotEvent); // leave the slot as Listen() would
    Projectiles_Reset();
}
#endif
