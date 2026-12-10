#include "skillplay.h"
#include "creaturetier.h"
#include "skills.h"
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
double SkillPlay_MeleeStat(const std::string& heldItem, const char* suffix) {
    const std::string skill = Skills_WeaponSkill(heldItem);
    if (skill.empty()) return 1.0;
    return Skills_Stat(LocalSession().skills, skill + "_" + suffix);
}

// (#3355) The XP n of one melee hit: the species' real tier (Creature_Tier; an empty species id falls back to the
// health band) and the elite flag, not the max-health stand-in.
double SkillPlay_MeleeXp(float baseDamage, float targetMaxHealth, const std::string& speciesId, bool elite) {
    return Skills_CombatXpScale(Creature_Tier(speciesId, targetMaxHealth), Skills_WeaponTier(baseDamage), elite);
}

void SkillPlay_MeleeHitXp(const std::string& heldItem, float baseDamage, float targetMaxHealth, const std::string& speciesId, bool elite) {
    const std::string skill = Skills_WeaponSkill(heldItem);
    if (skill.empty()) return;
    const std::string event = "hit_" + skill;
    const double n = SkillPlay_MeleeXp(baseDamage, targetMaxHealth, speciesId, elite);
    if (gSkillEvent) gSkillEvent(event.c_str(), n, Vector3{});
}

// (#3359) Ranged combat.
double SkillPlay_RangedStat(const std::string& launcherItem, const char* suffix) {
    const std::string skill = Skills_RangedSkill(launcherItem);
    if (skill.empty()) return 1.0;
    return Skills_Stat(LocalSession().skills, skill + "_" + suffix);
}

void SkillPlay_RangedHitXp(const std::string& launcherItem, float shotDamage, float targetMaxHealth, bool killed, const std::string& speciesId, bool elite) {
    const std::string skill = Skills_RangedSkill(launcherItem);
    if (skill.empty()) return;
    const double n = SkillPlay_MeleeXp(shotDamage, targetMaxHealth, speciesId, elite); // (#3355) melee and ranged share the XP formula
    if (gSkillEvent) gSkillEvent(("hit_" + skill).c_str(), n, Vector3{});
    if (killed && gSkillEvent) gSkillEvent(("kill_" + skill).c_str(), n, Vector3{});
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

// (#919) Athletics and Survival XP from the player's own step: distance walked on the ground (not flying, not in a
// vehicle: this runs on foot only), and a night lived through.
void SkillPlay_Step(Scene& world, float dt) {
    static double walked = 0.0, nightFor = 0.0;
    static bool night = false;
    Player& p = LocalSession().player;
    // (#3376) The nearest station, scanned 4x a second (the Skills tab asks every frame); a sim clock that went back
    // means a new world or a load, so the scan starts over.
    if (SimTime() < nextStationScan - 1.0) nextStationScan = 0.0;
    if (SimTime() >= nextStationScan) { nextStationScan = SimTime() + 0.25; stationDist = SkillPlay_StationDistance(world); }
    if (LocalSession().survival.dead) { nightFor = 0.0; night = false; return; } // (a death breaks the night)
    if (p.grounded && !p.flyMode) {
        const Vector3 flat = Vector3Subtract(p.velocity, Vector3Scale(p.up, Vector3DotProduct(p.velocity, p.up)));
        walked += std::min(Vector3Length(flat), 20.0f) * dt; // (capped: a fling across the ground is not a walk)
        while (walked >= 10.0) { walked -= 10.0; if (gSkillEvent) gSkillEvent("walk_10m", 1.0, Vector3{}); }
    }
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

TEST(SkillPlayRanged, HitPaysTheLaunchersSkill) {
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    SkillEventRecorder rec;
    SkillPlay_RangedHitXp("weapon_bow", 9.0f, 40.0f, false);
    ASSERT_EQ(rec.events.size(), 1u);
    EXPECT_EQ(rec.events[0].first, "hit_bows");
    EXPECT_NEAR(rec.events[0].second, 3.24, 1e-9) << "creature tier 3 x weapon tier 3: 1.8^2";
}

TEST(SkillPlayRanged, KillPaysABonus) {
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    SkillEventRecorder rec;
    SkillPlay_RangedHitXp("weapon_bow", 9.0f, 40.0f, true);
    ASSERT_EQ(rec.events.size(), 2u);
    EXPECT_EQ(rec.events[0].first, "hit_bows");
    EXPECT_NEAR(rec.events[0].second, 3.24, 1e-9);
    EXPECT_EQ(rec.events[1].first, "kill_bows");
    EXPECT_NEAR(rec.events[1].second, 3.24, 1e-9);
}

TEST(SkillPlayRanged, LowTierCap) {
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    SkillEventRecorder rec;
    SkillPlay_RangedHitXp("weapon_sling", 30.0f, 10.0f, false);
    ASSERT_EQ(rec.events.size(), 1u);
    EXPECT_EQ(rec.events[0].first, "hit_thrown");
    EXPECT_NEAR(rec.events[0].second, 0.1, 1e-9) << "creature tier 1, weapon tier 5: the 10% cap";
}

TEST(SkillPlayRanged, ThrownSpearIsThrown) {
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    SkillEventRecorder rec;
    SkillPlay_RangedHitXp("weapon_spear", 5.0f, 20.0f, false);
    ASSERT_EQ(rec.events.size(), 1u);
    EXPECT_EQ(rec.events[0].first, "hit_thrown") << "a thrown spear is Thrown, not Polearms";
    EXPECT_NEAR(rec.events[0].second, 1.8, 1e-9) << "tier 2 target, weapon tier 2";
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
    EXPECT_DOUBLE_EQ(rec.events[0].second, Skills_CombatXpScale(2, (int)w));
    // (b) an elite pays exactly 3x the plain value (Skills_CombatXpScale's elite factor).
    SkillPlay_RangedHitXp("weapon_bow", 9.0f, 40.0f, false, "hornhide", true);
    ASSERT_EQ(rec.events.size(), 2u);
    EXPECT_DOUBLE_EQ(rec.events[1].second, 3.0 * Skills_CombatXpScale(2, (int)w));
    // (c) no species id: the health band.
    SkillPlay_RangedHitXp("weapon_bow", 9.0f, 40.0f, false, "");
    ASSERT_EQ(rec.events.size(), 3u);
    EXPECT_NEAR(rec.events[2].second, 3.24, 1e-9) << "creature tier 3 x weapon tier 3: 1.8^2";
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
#endif
