#include "skillplay.h"
#include "animals.h" // (#3675) the spell hit
#include "../engine/factory.h"
#include "combat.h"
#include "projectiles.h" // (#3433) ProjSpawn: the shot the launcher's speed, crit and recover perks change
#include "creaturetier.h"
#include "skills.h"
#include "survival.h"
#include "playersession.h"
#include "terraintool.h"
#include "tools.h"
#include "gameui.h"
#include "simclock.h"
#include "net.h"
#include "world.h"
#include "player.h"
#include "plots.h"
#include <algorithm>
#include <raymath.h>
#include <cmath>
#include <cstring>
#include <vector>

namespace {
    // A stroke's or fill's cell for the anti-farming share: the body-local point on a 1 m grid (a fill sphere's size).
    uint64_t CellKey(Vector3 local) {
        const auto q = [](float v) { return (uint64_t)(uint32_t)(int32_t)std::floor(v) & 0x1FFFFFull; };
        return q(local.x) | (q(local.y) << 21) | (q(local.z) << 42);
    }
    bool IsStroke(const char* e) { return !strcmp(e, "rock_stroke") || !strcmp(e, "ore_stroke") || !strcmp(e, "soil_stroke"); }
    int levelUps = 0;

    void OnEvent(const char* event, double n, Vector3 local) {
        if (gNetRole == NetRole::Client) return; // (#920) joined: the server counts our XP (its SkillState replaces ours)
        SkillState& s = LocalSession().skills;
        if (!strcmp(event, "fill")) { // (no XP: it marks the ground as ours: the cells round its centre, where a dig would hit it)
            for (int dz = -1; dz <= 1; ++dz) for (int dy = -1; dy <= 1; ++dy) for (int dx = -1; dx <= 1; ++dx)
                Skills_NoteFill(s, CellKey(Vector3Add(local, Vector3{ (float)dx, (float)dy, (float)dz })), SimTime());
            return;
        }
        if (IsStroke(event)) n *= Skills_DigShare(s, CellKey(local), SimTime()); // ground we filled, dug out again, pays little
        std::vector<std::string> up;
        const int k = Skills_Event(s, event, n, worldXpRate, &up);
        if (k <= 0) return;
        levelUps += k;
        for (const std::string& id : up) {
            const SkillDef* d = Skills_Find(id);
            const int lv = Skills_Level(s, id);
            GameUI_Toast(TextFormat("%s %d: a point to spend (Skills)", d ? d->name.c_str() : id.c_str(), lv));
        }
    }
    float OnStat(const char* stat) { return (float)Skills_Stat(LocalSession().skills, stat); }
    double wearCarry = 0.0;
    double stationDist = -1.0, nextStationScan = 0.0; // (#3376) m to the nearest camp/bed/bench, -1 for none; next scan's sim time
}

bool SkillPlay_IsStationPart(PartType t) {
    return t == PartType::Campfire || t == PartType::Bed || t == PartType::ResearchTable ||
           t == PartType::Furnace || t == PartType::Kiln || t == PartType::Anvil;
}

// (#3376) m from bodyLocal (body-local) to the nearest station part on body; -1 when there is none.
double SkillPlay_StationDistanceAt(const Planetoid& body, Vector3 bodyLocal) {
    if (!body.plots) return -1.0;
    double best = -1.0;
    for (auto& plot : body.plots->plots) {
        for (size_t i = 0; i < plot->parts.size(); ++i) {
            const Part& part = plot->parts[i];
            if (!SkillPlay_IsStationPart(part.type)) continue;
            const Int3 c = part.origin;
            const Vector3 at = plot->toBody({ (c.x + 1) * kCellSize, (c.y + 1) * kCellSize, (c.z + 1) * kCellSize });
            const double d = Vector3Distance(at, bodyLocal);
            if (best < 0.0 || d < best) best = d;
        }
    }
    return best;
}

// (#3376) m from the local player's feet to the nearest station part on the body they are on; -1 when none.
double SkillPlay_StationDistance(Scene& world) {
    Player::NetState feet;
    if (!LocalSession().player.netState(world, feet)) return -1.0;
    const Planetoid* body = Planetoid::findNet(feet.body);
    return body ? SkillPlay_StationDistanceAt(*body, feet.local.toFloat()) : -1.0;
}

void SkillPlay_Init() {
    Skills_Load();
    gSkillEvent = OnEvent;
    gSkillStat = OnStat;
    gFactoryCooked = [](uint32_t to, int count) { if (!to && gSkillEvent) gSkillEvent("cook", count, Vector3{}); }; // (#3361) our own cook
    // (#3376) Why: the Skills tab and the host ask each frame, the scan runs 4x a second.
    gSkillNearestStation = []() { return stationDist; };
}

int SkillPlay_WearStrokes(const std::string& toolId, int strokes) {
    if (strokes <= 0) return 0;
    // Each tool's wear stat: Mining's Light Hands (picks), (#919) Digging's for shovels and hoes, Woodcutting's for axes.
    const ToolType t = ToolOf(toolId).type;
    const char* stat = t == ToolType::Pickaxe ? "pick_wear" : t == ToolType::Shovel || t == ToolType::Hoe ? "shovel_wear" : t == ToolType::Axe ? "axe_wear" : nullptr;
    if (!stat) return strokes;
    wearCarry += strokes * Skills_Stat(LocalSession().skills, stat); // fewer strokes wear the tool
    const int n = (int)wearCarry;
    wearCarry -= n;
    return n;
}

int SkillPlay_LevelUps() { return levelUps; }

// (#3358) Combat skills.
// (#3433) The held item's melee stat in any player's SkillState: the local one is only the default the host calls for its own player.
double SkillPlay_MeleeStatOf(const SkillState& s, const std::string& heldItem, const char* suffix) {
    const std::string skill = Skills_WeaponSkill(heldItem);
    if (skill.empty()) return 1.0;
    return Skills_Stat(s, skill + "_" + suffix);
}

double SkillPlay_MeleeStat(const std::string& heldItem, const char* suffix) {
    return SkillPlay_MeleeStatOf(LocalSession().skills, heldItem, suffix);
}

// (#3355) The XP n of one melee hit: the species' real tier (Creature_Tier; an empty species id falls back to the
// health band) and the elite flag, not the max-health stand-in.
double SkillPlay_MeleeXp(float baseDamage, float targetMaxHealth, const std::string& speciesId, bool elite) {
    return Skills_CombatXpScale(Creature_Tier(speciesId, targetMaxHealth), Skills_WeaponTier(baseDamage), elite);
}

// (#3433) The perks of a landed melee hit on its event: the held item's damage stat on the health, its poise stat on the
// poise, and the backstab stat on the health only when the hit landed on the target's back.
void SkillPlay_ApplyMeleePerks(const SkillState& s, const std::string& heldItem, DamageEvent& e) {
    e.amount *= (float)SkillPlay_MeleeStatOf(s, heldItem, "damage");
    e.poise *= (float)SkillPlay_MeleeStatOf(s, heldItem, "poise");
    if (e.fromBehind) e.amount *= (float)SkillPlay_MeleeStatOf(s, heldItem, "backhit");
}

void SkillPlay_ApplyRiposte(const SkillState& s, SurvivalState& sv, const std::string& heldItem, DamageEvent& e) {
    if (Skills_WeaponSkill(heldItem) != "blades") return;
    const double window = Skills_Stat(s, "riposte_window") - 1.0; // 0 while the synergy is off
    if (window <= 0.0 || SimTime() - sv.riposteParryAt > window) return;
    const float bonus = (float)Skills_Stat(s, "riposte_bonus");
    e.amount *= bonus;
    e.extraAmount *= bonus;
    sv.riposteParryAt = -1e9; // one hit
}

// (#3433) The slotted combat keystones' conditions on one landed hit: the stat of each condition, the held item's skill for the
// knife poison, and the flags. Only e.amount, e.status (when still None) and e.crit change.
void SkillPlay_ApplyKeystoneHit(const SkillState& s, const std::string& heldItem, DamageEvent& e, float targetHealthFrac, float targetFlatArmour, float playerHealthFrac, bool airborneOrDodged, bool fromFront) {
    const auto stat = [&s](const char* name) { return (float)Skills_Stat(s, name); };
    const auto flag = [&s](const char* name) { return Skills_Flag(s, name); };
    // A status the keystones add never replaces one the hit already carries (a preset, a type or the heavy / back flags).
    if (flag("bleed_on_hit") && e.status == StatusKind::None) e.status = StatusKind::Bleed;
    if (flag("poison_on_knife") && Skills_WeaponSkill(heldItem) == "knives_unarmed" && e.status == StatusKind::None) e.status = StatusKind::Poison;
    e.amount *= targetHealthFrac < 0.30f ? stat("low_health_dmg") : stat("not_low_health_dmg");
    if (targetHealthFrac < 0.50f) e.amount *= stat("half_health_dmg");
    if (targetFlatArmour > 0.0f) e.amount *= stat("armoured_dmg");
    e.amount *= 1.0f + (stat("berserk_dmg") - 1.0f) * (1.0f - playerHealthFrac) * 0.5f; // half of the stat's part above 1, at no health left
    if (airborneOrDodged) e.amount *= stat("after_dodge_dmg");
    if (!airborneOrDodged && !e.heavy) e.amount *= stat("grounded_light_dmg"); // (#3433) Dragoon: grounded light attacks hit softer
    if (fromFront) e.amount *= stat("front_dmg");
    if (flag("backhit_crit") && e.fromBehind && !e.crit) { // (#3433) Assassin: the hit on its back crits
        const float k = kCritBaseMultiplier + std::max((float)(SkillPlay_MeleeStatOf(s, heldItem, "crit_dmg") - 1.0), 0.0f); // the multiplier a rolled crit uses (Crit_Roll, combat.cpp ~168): the base 1.5 plus the crit_dmg stat's part above 1
        e.amount *= k; e.extraAmount *= k; // both components, as Crit_Roll does; poise is left alone
        e.crit = true;
    }
}

namespace {
    // (#3477) One hit's events for `skill`, in a fight worth `fight` in all (SkillPlay_MeleeXp x kFightHits).
    std::vector<SkillXpEvent> FightEvents(const std::string& skill, double fight, float targetMaxHealth, bool killed, float dealt, float healthBefore, double* paid, int element) {
        std::vector<SkillXpEvent> out;
        double frac = 1.0;
        if (dealt >= 0.0f && healthBefore >= 0.0f && targetMaxHealth > 0.0f) frac = std::clamp((double)std::min(dealt, healthBefore) / targetMaxHealth, 0.0, 1.0); // overkill does not count
        double share = frac * kHitShare;
        if (paid) { share = std::min(share, std::max(0.0, kHitShare - *paid)); *paid += share; } // a healer cannot be farmed past the hit share
        if (share > 0.0) out.push_back({ "hit_" + skill, fight * share, element });
        if (killed) out.push_back({ "kill_" + skill, fight * (1.0 - kHitShare), element }); // melee too now
        return out;
    }
}

// (#3433) (#3477) The XP events of one landed hit, in order: melee and ranged both pay the hit; both pay the kill too when it took
// the last health. A whole fight pays SkillPlay_MeleeXp x kFightHits: kHitShare of it in hits (the hit's damage share of the
// creature's max health, capped by `paid` across the fight's hits), the rest in the kill. Nothing when the item trains no skill.
std::vector<SkillXpEvent> SkillPlay_HitEvents(bool ranged, const std::string& item, float damage, float targetMaxHealth, bool killed, const std::string& speciesId, bool elite, float dealt, float healthBefore, double* paid) {
    const std::string skill = ranged ? Skills_RangedSkill(item) : Skills_WeaponSkill(item);
    if (skill.empty()) return {};
    const double fight = SkillPlay_MeleeXp(damage, targetMaxHealth, speciesId, elite) * kFightHits; // (#3355) melee and ranged share the XP formula
    return FightEvents(skill, fight, targetMaxHealth, killed, dealt, healthBefore, paid, -1);
}

std::vector<SkillXpEvent> SkillPlay_SpellHitEvents(DamageType element, float targetMaxHealth, bool killed, const std::string& speciesId, bool elite, float dealt, float healthBefore, double* paid) {
    const double fight = SkillPlay_MeleeXp(0.0f, targetMaxHealth, speciesId, elite) * kFightHits; // damage 0: the lowest gear tier, so no penalty
    return FightEvents("arcane", fight, targetMaxHealth, killed, dealt, healthBefore, paid, (int)element);
}

void SkillPlay_SpellHitCreature(int creature, const DamageEvent& e) {
    // (#3355) read before the hit: after a kill the creature is gone.
    const std::string speciesId = Animals_SpeciesOf(creature).first;
    const bool elite = Animals_EliteOf(creature) != 0;
    const float hpBefore = Animals_HealthOf(creature);
    double paid = Animals_XpPaidOf(creature);
    float maxHp = 0.0f, walk = 0.0f, run = 0.0f;
    Animals_SpeciesStats(speciesId, maxHp, walk, run);
    float dealt = 0.0f;
    const bool fell = Animals_HitEvent(creature, e, &dealt);
    for (const SkillXpEvent& ev : SkillPlay_SpellHitEvents(e.type, maxHp, fell, speciesId, elite, dealt, hpBefore, &paid))
        if (gSkillEvent) gSkillEvent(ev.event.c_str(), ev.n, Vector3{});
    if (!fell) Animals_SetXpPaid(creature, paid);
}

void SkillPlay_MeleeHitXp(const std::string& heldItem, float baseDamage, float targetMaxHealth, const std::string& speciesId, bool elite, bool killed, float dealt, float healthBefore, double* paid) {
    for (const SkillXpEvent& ev : SkillPlay_HitEvents(false, heldItem, baseDamage, targetMaxHealth, killed, speciesId, elite, dealt, healthBefore, paid))
        if (gSkillEvent) gSkillEvent(ev.event.c_str(), ev.n, Vector3{});
}

// (#3359) Ranged combat.
// (#3433) The launcher's stat in any player's SkillState, the same way as the melee one.
double SkillPlay_RangedStatOf(const SkillState& s, const std::string& launcherItem, const char* suffix) {
    const std::string skill = Skills_RangedSkill(launcherItem);
    if (skill.empty()) return 1.0;
    return Skills_Stat(s, skill + "_" + suffix);
}

double SkillPlay_RangedStat(const std::string& launcherItem, const char* suffix) {
    return SkillPlay_RangedStatOf(LocalSession().skills, launcherItem, suffix);
}

// (#3433) The perks of a landed shot on its event: the launcher's damage stat on both components, its poise stat on the poise.
void SkillPlay_ApplyShotPerks(const SkillState& s, const std::string& launcherItem, DamageEvent& e) {
    const float d = (float)SkillPlay_RangedStatOf(s, launcherItem, "damage");
    e.amount *= d;
    e.extraAmount *= d;
    e.poise *= (float)SkillPlay_RangedStatOf(s, launcherItem, "poise");
}

// (#3433) The item's skill crit perks on the weapon's own crit: the stat is a multiplier of the base (1: no ranks), so only
// its part above 1 is added. ranged: the launcher's ranged skill (a bow is Bows); else the held item's melee skill.
CritStats SkillPlay_CritStatsOf(const SkillState& s, const std::string& item, bool ranged, CritStats base) {
    const double chance = ranged ? SkillPlay_RangedStatOf(s, item, "crit_chance") : SkillPlay_MeleeStatOf(s, item, "crit_chance");
    const double bonus = ranged ? SkillPlay_RangedStatOf(s, item, "crit_dmg") : SkillPlay_MeleeStatOf(s, item, "crit_dmg");
    return CritStats{ base.chance + (float)(chance - 1.0), base.bonus + (float)(bonus - 1.0) };
}

// (#3433) The launcher's perks as the shot leaves the hand: the "speed" stat on its velocity (m/s), the crit stats as
// SkillPlay_CritStatsOf adds them, and the "recover" stat on the chance the shot is recovered (arrow_saver, recovery).
void SkillPlay_ApplyShotLaunch(const SkillState& s, const std::string& launcherItem, ProjSpawn& out) {
    const float speed = (float)SkillPlay_RangedStatOf(s, launcherItem, "speed");
    out.vel = Vector3Scale(out.vel, speed);
    const CritStats crit = SkillPlay_CritStatsOf(s, launcherItem, true, CritStats{ out.critChance, out.critBonus });
    out.critChance = crit.chance;
    out.critBonus = crit.bonus;
    out.recoverBonus += (float)(SkillPlay_RangedStatOf(s, launcherItem, "recover") - 1.0);
}

void SkillPlay_RangedHitXp(const std::string& launcherItem, float shotDamage, float targetMaxHealth, bool killed, const std::string& speciesId, bool elite, float dealt, float healthBefore, double* paid) {
    for (const SkillXpEvent& ev : SkillPlay_HitEvents(true, launcherItem, shotDamage, targetMaxHealth, killed, speciesId, elite, dealt, healthBefore, paid))
        if (gSkillEvent) gSkillEvent(ev.event.c_str(), ev.n, Vector3{});
}

void SkillPlay_DefendXp(const char* kind, float damage, const char* loadClass) {
    std::string event;
    if (!strcmp(kind, "armour_hit")) {
        event = std::string("armour_hit_") + loadClass;
    } else {
        event = kind;
    }
    const double n = Skills_CombatXpScale(Skills_DamageTier(damage), 0);
    if (gSkillEvent) gSkillEvent(event.c_str(), n, Vector3{});
}

int SkillPlay_WalkEvents(double& walked, const Player& p, float dt) {
    if (!p.grounded || p.flyMode) return 0;
    const Vector3 flat = Vector3Subtract(p.velocity, Vector3Scale(p.up, Vector3DotProduct(p.velocity, p.up)));
    walked += std::min(Vector3Length(flat), 20.0f) * dt; // (capped: a fling across the ground is not a walk)
    int n = 0;
    while (walked >= 10.0) { walked -= 10.0; ++n; }
    return n;
}

// (#919) Athletics and Survival XP from the player's own step: distance walked on the ground (not flying, not in a
// vehicle: this runs on foot only), and a night lived through.
void SkillPlay_Step(Scene& world, float dt) {
    static double walked = 0.0, nightFor = 0.0;
    static bool night = false;
    Player& p = LocalSession().player;
    Factory::SetCookSpeed(0, (int)std::lround(Skills_Stat(LocalSession().skills, "cook_speed") * 100.0)); // (#3361)
    // (#3376) The nearest station, scanned 4x a second (the Skills tab asks every frame); a sim clock that went back
    // means a new world or a load, so the scan starts over.
    if (SimTime() < nextStationScan - 1.0) nextStationScan = 0.0;
    if (SimTime() >= nextStationScan) { nextStationScan = SimTime() + 0.25; stationDist = SkillPlay_StationDistance(world); }
    if (LocalSession().survival.dead) { nightFor = 0.0; night = false; return; } // (a death breaks the night)
    for (int n = SkillPlay_WalkEvents(walked, p, dt); n > 0; --n)
        if (gSkillEvent) gSkillEvent("walk_10m", 1.0, Vector3{});
    // The sun's height over the player's horizon: down below -0.05, up over +0.05 (the band between: dusk and dawn).
    const float sunUp = Vector3DotProduct(Vector3Normalize(p.up), Vector3Normalize(world.sunDirection));
    if (sunUp < -0.05f) { night = true; nightFor += dt; }
    else if (sunUp > 0.05f && night) {
        if (nightFor >= 60.0 && gSkillEvent) gSkillEvent("night", 1.0, Vector3{});
        night = false; nightFor = 0.0;
    }
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#3359): the ranged hooks' events and stat ----
#include <gtest/gtest.h>
#include <utility>

namespace {
// The events a hook pays, in order: gSkillEvent is saved, replaced by a recorder and put back (RAII).
struct SkillEventRecorder {
    std::vector<std::pair<std::string, double>> events;
    std::function<void(const char*, double, Vector3)> old = gSkillEvent;
    SkillEventRecorder() {
        gSkillEvent = [this](const char* event, double n, Vector3) { events.push_back({ event, n }); };
    }
    ~SkillEventRecorder() { gSkillEvent = old; }
};
}

TEST(SkillPlaySpell, HitAndKillPayArcaneAndKeepTheElement) { // (#3675)
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    EXPECT_EQ(Skills_Find("arcane")->group, "combat");
    double paid = 0.0;
    const std::vector<SkillXpEvent> ev = SkillPlay_SpellHitEvents(DamageType::Heat, 40.0f, true, "", false, 40.0f, 40.0f, &paid);
    ASSERT_EQ(ev.size(), 2u);
    EXPECT_EQ(ev[0].event, "hit_arcane");
    EXPECT_EQ(ev[1].event, "kill_arcane");
    EXPECT_NEAR(ev[0].n + ev[1].n, SkillPlay_MeleeXp(9.0f, 40.0f) * kFightHits, 1e-9) << "a whole fight pays what a sword's does";
    EXPECT_EQ(ev[0].element, (int)DamageType::Heat);
    EXPECT_EQ(ev[1].element, (int)DamageType::Heat);
    SkillState s;
    for (const SkillXpEvent& e : ev) Skills_Event(s, e.event, e.n);
    EXPECT_GT(s.xp["arcane"], 0.0);
    EXPECT_TRUE(SkillPlay_SpellHitEvents(DamageType::Cold, 40.0f, false, "", false, 20.0f, 40.0f, &paid).empty()) << "a healed creature pays no hit twice";
}

TEST(SkillPlayRanged, HitPaysTheLaunchersSkill) {
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    SkillEventRecorder rec;
    SkillPlay_RangedHitXp("weapon_bow", 9.0f, 40.0f, false);
    ASSERT_EQ(rec.events.size(), 1u);
    EXPECT_EQ(rec.events[0].first, "hit_bows");
    EXPECT_NEAR(rec.events[0].second, 9.72, 1e-9) << "creature tier 3 x weapon tier 3: 1.8^2, x kFightHits x kHitShare";
}

TEST(SkillPlayRanged, KillPaysABonus) {
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    SkillEventRecorder rec;
    SkillPlay_RangedHitXp("weapon_bow", 9.0f, 40.0f, true);
    ASSERT_EQ(rec.events.size(), 2u);
    EXPECT_EQ(rec.events[0].first, "hit_bows");
    EXPECT_NEAR(rec.events[0].second, 9.72, 1e-9);
    EXPECT_EQ(rec.events[1].first, "kill_bows");
    EXPECT_NEAR(rec.events[1].second, 6.48, 1e-9) << "3.24 x kFightHits x (1 - kHitShare)";
}

TEST(SkillPlayRanged, LowTierCap) {
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    SkillEventRecorder rec;
    SkillPlay_RangedHitXp("weapon_sling", 30.0f, 10.0f, false);
    ASSERT_EQ(rec.events.size(), 1u);
    EXPECT_EQ(rec.events[0].first, "hit_thrown");
    EXPECT_NEAR(rec.events[0].second, 0.3, 1e-9) << "creature tier 1, weapon tier 5: the 10% cap, x kFightHits x kHitShare";
}

TEST(SkillPlayRanged, ThrownSpearIsThrown) {
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    SkillEventRecorder rec;
    SkillPlay_RangedHitXp("weapon_spear", 5.0f, 20.0f, false);
    ASSERT_EQ(rec.events.size(), 1u);
    EXPECT_EQ(rec.events[0].first, "hit_thrown") << "a thrown spear is Thrown, not Polearms";
    EXPECT_NEAR(rec.events[0].second, 5.4, 1e-9) << "tier 2 target, weapon tier 2, x kFightHits x kHitShare";
}

TEST(SkillPlayRanged, NoSkillNoXp) {
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    SkillEventRecorder rec;
    SkillPlay_RangedHitXp("weapon_sword", 9.0f, 40.0f, true);
    SkillPlay_RangedHitXp("", 9.0f, 40.0f, true);
    EXPECT_TRUE(rec.events.empty());
}

// (#3355) A ranged hit pays the species' real tier (the creature tier file) and the elite flag - not the max-health
// band - the same way the melee hit does.
TEST(SkillPlayRanged, RealTierAndElite) {
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    SkillEventRecorder rec;
    const double w = Skills_WeaponTier(9.0f); // the shot's weapon tier at a damage of 9
    // (a) hornhide is tier 2 in creature_tiers.txt; its 40 max health is band 3, so the two scales differ.
    SkillPlay_RangedHitXp("weapon_bow", 9.0f, 40.0f, false, "hornhide");
    ASSERT_EQ(rec.events.size(), 1u);
    EXPECT_EQ(rec.events[0].first, "hit_bows");
    EXPECT_DOUBLE_EQ(rec.events[0].second, Skills_CombatXpScale(2, (int)w) * kFightHits * kHitShare);
    // (b) an elite pays exactly 3x the plain value (Skills_CombatXpScale's elite factor).
    SkillPlay_RangedHitXp("weapon_bow", 9.0f, 40.0f, false, "hornhide", true);
    ASSERT_EQ(rec.events.size(), 2u);
    EXPECT_DOUBLE_EQ(rec.events[1].second, 3.0 * Skills_CombatXpScale(2, (int)w) * kFightHits * kHitShare);
    // (c) no species id: the health band.
    SkillPlay_RangedHitXp("weapon_bow", 9.0f, 40.0f, false, "");
    ASSERT_EQ(rec.events.size(), 3u);
    EXPECT_NEAR(rec.events[2].second, 9.72, 1e-9) << "creature tier 3 x weapon tier 3: 1.8^2, x kFightHits x kHitShare";
}

TEST(SkillPlayRanged, StatReadsLocalRanks) {
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    LocalSession().skills.ranks["steady_aim"] = 10;
    EXPECT_NEAR(SkillPlay_RangedStat("weapon_bow", "damage"), 1.2, 1e-9);
    EXPECT_DOUBLE_EQ(SkillPlay_RangedStat("weapon_sling", "damage"), 1.0);
    EXPECT_DOUBLE_EQ(SkillPlay_RangedStat("weapon_sword", "damage"), 1.0);
    LocalSession().skills.ranks.erase("steady_aim");
}

namespace {
struct SkillPlayTierGuard { // the shipped tier table back after a test swaps it through CreatureTiers_LoadText
    ~SkillPlayTierGuard() { CreatureTiers_Load(); }
};
}

// (#3355) Melee kill XP reads the species' real tier (the creature tier file), the elite flag and the held weapon's
// tier - not the creature's max-health band - and falls back to the band when the species is not listed.
TEST(SkillPlayXp, RealTierAndElite) {
    SkillPlayTierGuard guard;
    ASSERT_TRUE(CreatureTiers_Load());
    const double weapon = Skills_WeaponTier(8.0f); // the held weapon's tier at a base damage of 8
    // (a) the species' file tier wins over the health band: cave_scavenger is tier 1 in the file, its 40 max health is
    // band 3, so the two scales differ (1.8^0 vs 1.8^2) and the file's tier is the one paid.
    EXPECT_DOUBLE_EQ(SkillPlay_MeleeXp(8.0f, 40.0f, "cave_scavenger"), Skills_CombatXpScale(1, (int)weapon));
    EXPECT_NE(SkillPlay_MeleeXp(8.0f, 40.0f, "cave_scavenger"), Skills_CombatXpScale(Skills_CreatureTier(40.0f), (int)weapon))
        << "the file's tier 1 beats the band's tier 3";
    // (b) another species reads its own row: lost_miner is tier 2.
    EXPECT_DOUBLE_EQ(SkillPlay_MeleeXp(8.0f, 40.0f, "lost_miner"), Skills_CombatXpScale(2, (int)weapon));
    // (c) an unlisted species falls back to the old band formula.
    EXPECT_DOUBLE_EQ(SkillPlay_MeleeXp(8.0f, 40.0f, "x_unlisted"), Skills_CombatXpScale(Skills_CreatureTier(40.0f), (int)weapon));
    // (d) an elite pays exactly 3x the plain value (Skills_CombatXpScale's elite factor).
    EXPECT_DOUBLE_EQ(SkillPlay_MeleeXp(8.0f, 40.0f, "lost_miner", true), 3.0 * SkillPlay_MeleeXp(8.0f, 40.0f, "lost_miner"));
    // (e) an empty species id is no species: the band.
    EXPECT_DOUBLE_EQ(SkillPlay_MeleeXp(8.0f, 40.0f, ""), Skills_CombatXpScale(Skills_CreatureTier(40.0f), (int)weapon));
}

// ---- Unit tests (#3433): the pure helpers, on a SkillState of their own (the host's joined players) ----
TEST(SkillPlayJoined, HitEventsMelee) {
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    const std::vector<SkillXpEvent> ev = SkillPlay_HitEvents(false, "weapon_sword", 8.0f, 40.0f, true, "", false);
    ASSERT_EQ(ev.size(), 2u) << "melee pays the kill too (#3477)";
    EXPECT_EQ(ev[0].event, "hit_" + Skills_WeaponSkill("weapon_sword"));
    EXPECT_DOUBLE_EQ(ev[0].n, SkillPlay_MeleeXp(8.0f, 40.0f) * kFightHits * kHitShare);
    EXPECT_EQ(ev[1].event, "kill_" + Skills_WeaponSkill("weapon_sword"));
    EXPECT_DOUBLE_EQ(ev[1].n, SkillPlay_MeleeXp(8.0f, 40.0f) * kFightHits * (1.0 - kHitShare));
}

TEST(SkillPlayJoined, HitEventsRanged) {
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    const std::vector<SkillXpEvent> ev = SkillPlay_HitEvents(true, "weapon_bow", 9.0f, 40.0f, true, "", false);
    ASSERT_EQ(ev.size(), 2u);
    EXPECT_EQ(ev[0].event, "hit_bows");
    EXPECT_NEAR(ev[0].n, 9.72, 1e-9);
    EXPECT_EQ(ev[1].event, "kill_bows");
    EXPECT_NEAR(ev[1].n, 6.48, 1e-9);
    EXPECT_EQ(SkillPlay_HitEvents(true, "weapon_bow", 9.0f, 40.0f, false, "", false).size(), 1u) << "no kill, no kill event";
    EXPECT_TRUE(SkillPlay_HitEvents(true, "weapon_sword", 9.0f, 40.0f, true, "", false).empty()) << "a sword trains no ranged skill";
}

TEST(SkillPlayJoined, JoinedGetsOnlyTheirXp) {
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    LocalSession().skills = SkillState{}; // the host keeps a joined player's skills of its own: not here
    SkillState joined, host;
    for (const SkillXpEvent& ev : SkillPlay_HitEvents(true, "weapon_bow", 9.0f, 40.0f, false, "", false))
        Skills_Event(joined, ev.event, ev.n, 1.0);
    const std::string skill = Skills_RangedSkill("weapon_bow");
    EXPECT_GT(joined.xp[skill], 0.0) << "the joined player earned the bows XP on its own state";
    EXPECT_TRUE(host.xp.empty());
    EXPECT_TRUE(LocalSession().skills.xp.empty());
}

TEST(SkillPlayJoined, PerksScaleTheirHit) {
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    SkillState s;
    s.ranks["steady_aim"] = 10;
    DamageEvent e;
    e.amount = 10.0f;
    e.extraAmount = 5.0f;
    e.poise = 10.0f;
    SkillPlay_ApplyShotPerks(s, "weapon_bow", e);
    EXPECT_NEAR(e.amount, 12.0, 1e-6) << "damage +2% a rank x 10 ranks";
    EXPECT_NEAR(e.extraAmount, 6.0, 1e-6);
    EXPECT_DOUBLE_EQ(e.poise, 10.0f * (float)SkillPlay_RangedStatOf(s, "weapon_bow", "poise"));
    DamageEvent plain; // no ranks: the stat is 1 and the event is unchanged
    plain.amount = 10.0f;
    plain.extraAmount = 5.0f;
    plain.poise = 10.0f;
    SkillState none;
    SkillPlay_ApplyShotPerks(none, "weapon_bow", plain);
    EXPECT_DOUBLE_EQ(plain.amount, 10.0f);
    EXPECT_DOUBLE_EQ(plain.extraAmount, 5.0f);
    EXPECT_DOUBLE_EQ(plain.poise, 10.0f);
    EXPECT_DOUBLE_EQ(SkillPlay_RangedStat("weapon_bow", "damage"), 1.0) << "the helper never touches the local player's state";
}

TEST(SkillPlayJoined, MeleePerksScale) {
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    SkillState s;
    s.ranks["keen_edge"] = 10; // slice A: Blades' damage, +2% a rank
    const float dmg = (float)SkillPlay_MeleeStatOf(s, "weapon_sword", "damage");
    EXPECT_GT(dmg, 1.0f);
    DamageEvent e;
    e.amount = 10.0f;
    e.poise = 10.0f;
    SkillPlay_ApplyMeleePerks(s, "weapon_sword", e);
    EXPECT_DOUBLE_EQ(e.amount, 10.0f * dmg);
    EXPECT_DOUBLE_EQ(e.poise, 10.0f * (float)SkillPlay_MeleeStatOf(s, "weapon_sword", "poise"));
}

// ---- Unit tests (#3477): how a landed hit's share of the fight is paid ----
namespace {
double fight(double dmg, double hp) { return SkillPlay_MeleeXp((float)dmg, (float)hp) * kFightHits; }
}

TEST(SkillPlayDamageShare, TenPercentPaysTenPercentOfTheHitShare) {
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    // dealt 4 of the creature's 40 max health, no cap on what this creature has already paid.
    const std::vector<SkillXpEvent> ev = SkillPlay_HitEvents(false, "weapon_sword", 8.0f, 40.0f, false, "", false, 4.0f, 40.0f, nullptr);
    ASSERT_EQ(ev.size(), 1u);
    EXPECT_NEAR(ev[0].n, fight(8.0, 40.0) * kHitShare * 0.1, 1e-9) << "the 4-health share of the fight, x kHitShare";
}

TEST(SkillPlayDamageShare, ChipOnAPennedAnimalPaysAlmostNothing) {
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    // 1 health chipped off a 400 max-health creature: its share of the fight is tiny.
    const std::vector<SkillXpEvent> ev = SkillPlay_HitEvents(false, "weapon_sword", 8.0f, 400.0f, false, "", false, 1.0f, 400.0f, nullptr);
    ASSERT_EQ(ev.size(), 1u);
    EXPECT_LT(ev[0].n, 0.01 * fight(8.0, 400.0) * kHitShare) << "a chip pays almost nothing";
}

TEST(SkillPlayDamageShare, WholeFightTotalsFightXp) {
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    double paid = 0.0;
    double sum = 0.0;
    for (int k = 0; k < 5; ++k) { // five 8-health hits kill the 40 max-health creature on the last one
        const std::vector<SkillXpEvent> ev = SkillPlay_HitEvents(false, "weapon_sword", 8.0f, 40.0f, k == 4, "", false, 8.0f, 40.0f - 8.0f * k, &paid);
        for (const SkillXpEvent& e : ev) sum += e.n;
    }
    EXPECT_NEAR(sum, fight(8.0, 40.0), 0.01 * fight(8.0, 40.0)) << "the hits' shares plus the kill total the fight";
}

TEST(SkillPlayDamageShare, OverkillPaysNoExtra) {
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    // 999 damage dealt to a 5-health creature left: the last health's share only, not the overkill.
    const std::vector<SkillXpEvent> ev = SkillPlay_HitEvents(false, "weapon_sword", 8.0f, 40.0f, true, "", false, 999.0f, 5.0f, nullptr);
    ASSERT_FALSE(ev.empty());
    EXPECT_NEAR(ev[0].n, fight(8.0, 40.0) * kHitShare * (5.0 / 40.0), 1e-9);
}

TEST(SkillPlayDamageShare, PerCreatureCapHolds) {
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    double paid = 0.0;
    double sum = 0.0;
    for (int k = 0; k < 10; ++k) { // ten full-share hits on one creature, healed back to full each time: the hits pay no more than the hit share
        const std::vector<SkillXpEvent> ev = SkillPlay_HitEvents(false, "weapon_sword", 8.0f, 40.0f, false, "", false, 20.0f, 40.0f, &paid);
        for (const SkillXpEvent& e : ev) sum += e.n;
    }
    EXPECT_LE(sum, fight(8.0, 40.0) * kHitShare + 1e-9) << "a healer cannot be farmed past the hit share";
    EXPECT_NEAR(paid, kHitShare, 1e-9) << "the creature's paid share fills to the cap";
    const std::vector<SkillXpEvent> ev = SkillPlay_HitEvents(false, "weapon_sword", 8.0f, 40.0f, false, "", false, 20.0f, 40.0f, &paid);
    EXPECT_TRUE(ev.empty()) << "an 11th hit pays no event once the cap holds";
}

TEST(SkillPlayDamageShare, HostAndRangedFollowTheSameRule) {
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    // (a) a 4-health shot off a 40 max-health creature: the same share rule as melee, in bows.
    const std::vector<SkillXpEvent> ev = SkillPlay_HitEvents(true, "weapon_bow", 9.0f, 40.0f, false, "", false, 4.0f, 40.0f, nullptr);
    ASSERT_EQ(ev.size(), 1u);
    EXPECT_EQ(ev[0].event, "hit_bows");
    EXPECT_NEAR(ev[0].n, fight(9.0, 40.0) * kHitShare * 0.1, 1e-9);
    // (b) the kill shot: 36 of the creature's 40 health taken, a tenth of the hit share already paid.
    double paid = 0.1 * kHitShare;
    const std::vector<SkillXpEvent> kill = SkillPlay_HitEvents(true, "weapon_bow", 9.0f, 40.0f, true, "", false, 36.0f, 36.0f, &paid);
    ASSERT_EQ(kill.size(), 2u);
    EXPECT_NEAR(kill[0].n, fight(9.0, 40.0) * std::min(kHitShare * (36.0 / 40.0), kHitShare - 0.1 * kHitShare), 1e-9) << "the hit's share, capped by what the creature has paid";
    EXPECT_NEAR(kill[1].n, fight(9.0, 40.0) * (1.0 - kHitShare), 1e-9);
    // (c) a joined player's own state gains the bows XP of the first shot's event.
    SkillState joined;
    for (const SkillXpEvent& e : ev) Skills_Event(joined, e.event, e.n, 1.0);
    EXPECT_GT(joined.xp["bows"], 0.0);
}

// ---- Unit tests (#3433 PR 2): the backstab, crit and shot-launch hooks on a SkillState of their own ----
TEST(SkillPlayExtras, BackHitOnlyFromBehind) {
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    SkillState s;
    s.ranks["backstab"] = 10; // Knives and Unarmed: back-hit damage +4% a rank
    DamageEvent e;
    e.amount = 10.0f;
    e.fromBehind = true;
    SkillPlay_ApplyMeleePerks(s, "weapon_knife", e);
    EXPECT_NEAR(e.amount, 14.0, 1e-5) << "damage 10 x backhit 1.4 (+4% x 10 ranks)";
    DamageEvent front;
    front.amount = 10.0f;
    front.fromBehind = false;
    SkillPlay_ApplyMeleePerks(s, "weapon_knife", front);
    EXPECT_NEAR(front.amount, 10.0, 1e-5) << "no back, no backstab";
    DamageEvent sword;
    sword.amount = 10.0f;
    sword.fromBehind = true;
    SkillPlay_ApplyMeleePerks(s, "weapon_sword", sword);
    EXPECT_NEAR(sword.amount, 10.0, 1e-5) << "Blades has no backstab";
}

TEST(SkillPlayExtras, CritStatsAdd) {
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    SkillState s;
    s.ranks["vital_points"] = 5; // crit chance +1% a rank
    s.ranks["ambush"] = 5;       // crit damage +6% a rank
    const CritStats r = SkillPlay_CritStatsOf(s, "weapon_knife", false, CritStats{ 0.1f, 0.5f });
    EXPECT_NEAR(r.chance, 0.15, 1e-5) << "0.1 + 5 x 0.01";
    EXPECT_NEAR(r.bonus, 0.8, 1e-5) << "0.5 + 5 x 0.06";
    const CritStats plain = SkillPlay_CritStatsOf(s, "weapon_sword", false, CritStats{ 0.1f, 0.5f });
    EXPECT_FLOAT_EQ(plain.chance, 0.1f) << "Blades has no crit perk";
    EXPECT_FLOAT_EQ(plain.bonus, 0.5f);
    SkillState s2;
    s2.ranks["shot_placement"] = 10; // Firearms crit chance +0.5% a rank
    const CritStats bow = SkillPlay_CritStatsOf(s2, "weapon_bow", true, CritStats{});
    EXPECT_FLOAT_EQ(bow.chance, 0.0f) << "a bow is Bows, not Firearms";
    EXPECT_FLOAT_EQ(bow.bonus, 0.0f);
}

TEST(SkillPlayExtras, ShotLaunch) {
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    SkillState s;
    s.ranks["light_shafts"] = 4; // bows: arrows fly 4% faster a rank
    s.ranks["arrow_saver"] = 5;  // bows: arrows are recovered 3% more often a rank
    ProjSpawn p;
    p.vel = Vector3{ 0.0f, 0.0f, 10.0f };
    SkillPlay_ApplyShotLaunch(s, "weapon_bow", p);
    EXPECT_NEAR(p.vel.z, 11.6, 1e-4) << "10 m/s x 1.16 (4 ranks x 4%)";
    EXPECT_NEAR(p.recoverBonus, 0.15, 1e-4) << "5 ranks x 3%";
    EXPECT_FLOAT_EQ(p.critChance, 0.0f) << "Bows has no crit perk";
    ProjSpawn plain;
    plain.vel = Vector3{ 0.0f, 0.0f, 10.0f };
    SkillPlay_ApplyShotLaunch(SkillState{}, "weapon_bow", plain);
    EXPECT_FLOAT_EQ(plain.vel.z, 10.0f);
    EXPECT_FLOAT_EQ(plain.recoverBonus, 0.0f);
    SkillState s3;
    s3.ranks["recovery"] = 5; // thrown: thrown weapons are recovered 4% more often a rank
    ProjSpawn thrown;
    thrown.vel = Vector3{ 0.0f, 0.0f, 10.0f };
    SkillPlay_ApplyShotLaunch(s3, "weapon_spear", thrown);
    EXPECT_NEAR(thrown.recoverBonus, 0.2, 1e-4) << "5 ranks x 4%";
}

// ---- Unit tests (#3433 PR 3): the keystone conditions on a landed hit ----
namespace {
// One Blades keystone: ranks["id"] = 1, slotted in the Combat loadout; "weapon_sword" trains Blades. The table (one line per
// keystone: kind <id> keystone / effect <id> <stat> <value>) is the caller's.
SkillState KeystoneHitState(const std::string& id) {
    SkillState s;
    s.ranks[id] = 1;
    s.slotted[0].push_back(id);
    return s;
}
// The chunk's keystones, one line each: kind <id> keystone / effect <id> <stat> <value>.
bool LoadKeystoneTable() {
    return Skills_LoadText(R"(
skill blades "Blades" combat
perk reaver blades 1 1 1 "Reaver" "x"
kind reaver keystone
effect reaver bleed_on_hit 1
perk venom blades 1 1 1 "Venom" "x"
kind venom keystone
effect venom poison_on_knife 1
perk lowhealth blades 1 1 1 "Low Health" "x"
kind lowhealth keystone
effect lowhealth low_health_dmg 0.5
effect lowhealth not_low_health_dmg -0.15
perk halfhealth blades 1 1 1 "Half Health" "x"
kind halfhealth keystone
effect halfhealth half_health_dmg 0.25
perk armoured blades 1 1 1 "Armoured" "x"
kind armoured keystone
effect armoured armoured_dmg 0.3
perk berserk blades 1 1 1 "Berserk" "x"
kind berserk keystone
effect berserk berserk_dmg 1.0
perk dodger blades 1 1 1 "Dodger" "x"
kind dodger keystone
effect dodger after_dodge_dmg 0.4
perk assassin blades 1 1 1 "Assassin" "x"
kind assassin keystone
effect assassin front_dmg -0.3
perk backhit blades 1 1 1 "Backhit" "x"
kind backhit keystone
effect backhit backhit_crit 1
)");
}
}

TEST(SkillPlayKeystone, StatusOnHit) {
    ASSERT_TRUE(Skills_LoadText(R"(
skill blades "Blades" combat
perk reaver blades 1 1 1 "Reaver" "x"
kind reaver keystone
effect reaver bleed_on_hit 1
perk venom blades 1 1 1 "Venom" "x"
kind venom keystone
effect venom poison_on_knife 1
)"));
    SkillState reaver = KeystoneHitState("reaver");
    SkillState venom = KeystoneHitState("venom");
    DamageEvent bleed;
    bleed.amount = 10.0f;
    SkillPlay_ApplyKeystoneHit(reaver, "weapon_sword", bleed, 1.0f, 0.0f, 1.0f, false, false);
    EXPECT_EQ(bleed.status, StatusKind::Bleed) << "bleed_on_hit";
    DamageEvent poison;
    poison.amount = 10.0f;
    SkillPlay_ApplyKeystoneHit(venom, "weapon_knife", poison, 1.0f, 0.0f, 1.0f, false, false);
    EXPECT_EQ(poison.status, StatusKind::Poison) << "poison_on_knife on a knife";
    DamageEvent sword;
    sword.amount = 10.0f;
    SkillPlay_ApplyKeystoneHit(venom, "weapon_sword", sword, 1.0f, 0.0f, 1.0f, false, false);
    EXPECT_EQ(sword.status, StatusKind::None) << "a sword is Blades: the knife flag stays off";
    SkillState both = KeystoneHitState("reaver");
    both.slotted[0].push_back("venom");
    DamageEvent preset;
    preset.amount = 10.0f;
    preset.status = StatusKind::Burn;
    SkillPlay_ApplyKeystoneHit(both, "weapon_knife", preset, 1.0f, 0.0f, 1.0f, false, false);
    EXPECT_EQ(preset.status, StatusKind::Burn) << "a preset status is never replaced";
}

TEST(SkillPlayKeystone, DamageByCondition) {
    ASSERT_TRUE(LoadKeystoneTable());
    const auto hit = [](const char* id, float frac, float armour, float playerFrac, bool dodged, bool front) {
        SkillState s = KeystoneHitState(id);
        DamageEvent e;
        e.amount = 10.0f;
        SkillPlay_ApplyKeystoneHit(s, "weapon_sword", e, frac, armour, playerFrac, dodged, front);
        return e.amount;
    };
    EXPECT_NEAR(hit("lowhealth", 0.2f, 0.0f, 1.0f, false, false), 15.0, 1e-4) << "10 x (1 + 0.5) below 30% health";
    EXPECT_NEAR(hit("lowhealth", 0.5f, 0.0f, 1.0f, false, false), 8.5, 1e-4) << "10 x (1 - 0.15) at 30% and above";
    EXPECT_NEAR(hit("halfhealth", 0.4f, 0.0f, 1.0f, false, false), 12.5, 1e-4) << "10 x 1.25 below half health";
    EXPECT_NEAR(hit("halfhealth", 0.6f, 0.0f, 1.0f, false, false), 10.0, 1e-4) << "10 at half health and above";
    EXPECT_NEAR(hit("armoured", 1.0f, 2.0f, 1.0f, false, false), 13.0, 1e-4) << "10 x 1.3 on flat armour";
    EXPECT_NEAR(hit("armoured", 1.0f, 0.0f, 1.0f, false, false), 10.0, 1e-4) << "no armour, no bonus";
    EXPECT_NEAR(hit("berserk", 1.0f, 0.0f, 0.0f, false, false), 15.0, 1e-4) << "10 x (1 + 0.5) at no health left";
    EXPECT_NEAR(hit("berserk", 1.0f, 0.0f, 1.0f, false, false), 10.0, 1e-4) << "full health";
    EXPECT_NEAR(hit("dodger", 1.0f, 0.0f, 1.0f, true, false), 14.0, 1e-4) << "10 x 1.4 after a dodge";
    EXPECT_NEAR(hit("assassin", 1.0f, 0.0f, 1.0f, false, true), 7.0, 1e-4) << "10 x (1 - 0.3) from the front";
    EXPECT_NEAR(hit("assassin", 1.0f, 0.0f, 1.0f, false, false), 10.0, 1e-4) << "not from the front";
    DamageEvent none;
    none.amount = 10.0f;
    SkillPlay_ApplyKeystoneHit(SkillState{}, "weapon_sword", none, 1.0f, 0.0f, 1.0f, false, false);
    EXPECT_NEAR(none.amount, 10.0, 1e-4) << "no keystone slotted: nothing changes";
}

TEST(SkillPlayKeystone, BackhitCritAndNoKeystone) {
    ASSERT_TRUE(LoadKeystoneTable());
    SkillState backhit = KeystoneHitState("backhit");
    DamageEvent behind;
    behind.amount = 10.0f;
    behind.extraAmount = 4.0f;
    behind.fromBehind = true;
    SkillPlay_ApplyKeystoneHit(backhit, "weapon_sword", behind, 1.0f, 0.0f, 1.0f, false, false);
    EXPECT_TRUE(behind.crit) << "backhit_crit on the target's back";
    EXPECT_NEAR(behind.amount, 15.0, 1e-4) << "10 x 1.5: the back hit crits for the rolled-crit multiplier";
    EXPECT_NEAR(behind.extraAmount, 6.0, 1e-4) << "the added damage scales with the back-hit crit like a rolled crit";
    DamageEvent front;
    front.amount = 10.0f;
    SkillPlay_ApplyKeystoneHit(backhit, "weapon_sword", front, 1.0f, 0.0f, 1.0f, false, false);
    EXPECT_FALSE(front.crit) << "not from behind";
    EXPECT_NEAR(front.amount, 10.0, 1e-4) << "not from behind: no crit, no multiplier";
    DamageEvent none;
    none.amount = 10.0f;
    none.fromBehind = true;
    SkillPlay_ApplyKeystoneHit(SkillState{}, "weapon_sword", none, 1.0f, 0.0f, 1.0f, false, false);
    EXPECT_FALSE(none.crit) << "no keystone: no crit";
    EXPECT_NEAR(none.amount, 10.0, 1e-4) << "no keystone: nothing changes";
}

TEST(SkillPlayKeystone, GroundedLightAndAirborne) { // (#3433) Dragoon: the airborne window and the grounded-light drawback
    ASSERT_TRUE(Skills_LoadText(R"(
skill polearms "Polearms" combat
perk dragoon polearms 4 1 1 "Dragoon" "x"
kind dragoon keystone
effect dragoon after_dodge_dmg 0.6
effect dragoon grounded_light_dmg -0.25
)"));
    const auto hit = [](bool heavy, bool airborne) {
        SkillState s = KeystoneHitState("dragoon");
        DamageEvent e;
        e.amount = 10.0f;
        e.heavy = heavy;
        SkillPlay_ApplyKeystoneHit(s, "weapon_spear", e, 1.0f, 0.0f, 1.0f, airborne, false);
        return e.amount;
    };
    EXPECT_NEAR(hit(false, false), 7.5, 1e-4) << "grounded light: 10 x 0.75";
    EXPECT_NEAR(hit(true, false), 10.0, 1e-4) << "grounded heavy: unchanged";
    EXPECT_NEAR(hit(false, true), 16.0, 1e-4) << "airborne light: 10 x 1.6";
    EXPECT_NEAR(hit(true, true), 16.0, 1e-4) << "airborne heavy: 10 x 1.6";
}

TEST(SkillPlayRiposte, OneBladeHitInsideTheWindow) { // (#3362)
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    const auto to = [](int level) { double t = 0.0; for (int k = 1; k <= level; ++k) t += Skills_XpForLevel(k); return t; };
    SkillState s;
    s.xp["blades"] = to(30);
    s.xp["shields"] = to(29);
    SurvivalState sv;
    const auto hit = [&](double sinceParry, const char* item) {
        sv.riposteParryAt = SimTime() - sinceParry;
        DamageEvent e;
        e.amount = 10.0f;
        e.extraAmount = 4.0f;
        SkillPlay_ApplyRiposte(s, sv, item, e);
        EXPECT_FLOAT_EQ(e.extraAmount, e.amount * 0.4f) << "both parts scale together";
        return e.amount;
    };
    EXPECT_FLOAT_EQ(hit(0.0, "weapon_sword"), 10.0f) << "locked at 29 and 30";
    s.xp["shields"] = to(30);
    EXPECT_FLOAT_EQ(hit(1.9, "weapon_sword"), 12.5f) << "unlocked at 30 and 30, 1.9 s after the parry";
    DamageEvent second;
    second.amount = 10.0f;
    SkillPlay_ApplyRiposte(s, sv, "weapon_sword", second);
    EXPECT_FLOAT_EQ(second.amount, 10.0f) << "one hit uses it up";
    EXPECT_FLOAT_EQ(hit(2.1, "weapon_sword"), 10.0f) << "2.1 s after the parry";
    EXPECT_FLOAT_EQ(hit(0.5, "weapon_mace"), 10.0f) << "not a blade";
    DamageEvent blade;
    blade.amount = 10.0f;
    SkillPlay_ApplyRiposte(s, sv, "weapon_sword", blade);
    EXPECT_FLOAT_EQ(blade.amount, 12.5f) << "the mace hit left it for the next blade hit";
}
#endif
