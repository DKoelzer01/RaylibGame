#include "skills.h"
#include "inventory.h"
#include "melee.h"
#include "rangedweapons.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>

namespace {
    std::vector<SkillDef> skills;
    std::vector<PerkDef> perks;
    std::vector<AbilityDef> abilityDefs;
    std::vector<SynergyDef> synergies;
    bool loaded = false;
    // Old ids from saves made before a rename, mapped to the new id (skills.txt's legacy_skill / legacy_perk lines).
    std::map<std::string, std::string> legacySkills, legacyPerks;

    // A line's fields: words, and "quoted strings" as one field.
    std::vector<std::string> Fields(const std::string& line) {
        std::vector<std::string> out;
        size_t i = 0;
        while (i < line.size()) {
            while (i < line.size() && isspace((unsigned char)line[i])) ++i;
            if (i >= line.size() || line[i] == '#') break;
            if (line[i] == '"') { const size_t e = line.find('"', i + 1); out.push_back(line.substr(i + 1, (e == std::string::npos ? line.size() : e) - i - 1)); i = e == std::string::npos ? line.size() : e + 1; }
            else { size_t e = i; while (e < line.size() && !isspace((unsigned char)line[e])) ++e; out.push_back(line.substr(i, e - i)); i = e; }
        }
        return out;
    }
    SkillDef* FindSkillMut(const std::string& id) { for (SkillDef& d : skills) if (d.id == id) return &d; return nullptr; }
    PerkDef* FindPerkMut(const std::string& id) { for (PerkDef& p : perks) if (p.id == id) return &p; return nullptr; }
    SynergyDef* FindSynergyMut(const std::string& id) { for (SynergyDef& y : synergies) if (y.id == id) return &y; return nullptr; }
}

bool Skills_LoadText(const std::string& text) {
    skills.clear(); perks.clear(); abilityDefs.clear(); synergies.clear(); legacySkills.clear(); legacyPerks.clear();
    std::istringstream in(text);
    std::string line;
    bool ok = true;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        const std::vector<std::string> f = Fields(line);
        if (f.empty()) continue;
        if (f[0] == "skill" && f.size() >= 3) {
            SkillDef d; d.id = f[1]; d.name = f[2];
            if (f.size() >= 4) { if (f[3] != "combat" && f[3] != "work") ok = false; else d.group = f[3]; }
            skills.push_back(std::move(d));
        }
        else if (f[0] == "xp" && f.size() >= 4) { if (SkillDef* d = FindSkillMut(f[1])) d->xp[f[2]] = atof(f[3].c_str()); else ok = false; }
        else if (f[0] == "perk" && f.size() >= 8) {
            PerkDef p; p.id = f[1]; p.skill = f[2]; p.tier = std::clamp(atoi(f[3].c_str()), 1, kSkillTiers); p.cost = std::max(1, atoi(f[4].c_str()));
            p.ranks = std::max(1, atoi(f[5].c_str())); p.name = f[6]; p.text = f[7];
            if (!FindSkillMut(p.skill)) ok = false; else perks.push_back(std::move(p));
        } else if (f[0] == "needs" && f.size() >= 3) { if (PerkDef* p = FindPerkMut(f[1])) p->needs.push_back(f[2]); else ok = false; }
        else if (f[0] == "effect" && f.size() >= 4) { if (PerkDef* p = FindPerkMut(f[1])) p->effects.push_back({ f[2], atof(f[3].c_str()) }); else if (SynergyDef* y = FindSynergyMut(f[1])) y->effects.push_back({ f[2], atof(f[3].c_str()) }); else ok = false; }
        else if (f[0] == "synergy" && f.size() >= 7) { // (#3362)
            SynergyDef y; y.id = f[1]; y.skill[0] = f[2]; y.skill[1] = f[3]; y.level = std::max(1, atoi(f[4].c_str())); y.name = f[5]; y.text = f[6];
            if (!FindSkillMut(y.skill[0]) || !FindSkillMut(y.skill[1])) ok = false; else synergies.push_back(std::move(y));
        }
        else if (f[0] == "ability" && f.size() >= 3) { if (PerkDef* p = FindPerkMut(f[1])) p->ability = f[2]; else ok = false; }
        else if (f[0] == "kind" && f.size() >= 3) {
            PerkDef* p = FindPerkMut(f[1]);
            if (!p) ok = false;
            else if (f[2] == "passive") p->kind = PerkKind::Passive;
            else if (f[2] == "keystone") p->kind = PerkKind::Keystone;
            else if (f[2] == "ability") p->kind = PerkKind::Ability;
            else if (f[2] == "capstone") p->kind = PerkKind::Capstone;
            else if (f[2] == "infinite") { p->kind = PerkKind::Infinite; p->ranks = 1000000; } // one rank per level past 100
            else ok = false;
        }
        else if (f[0] == "family" && f.size() >= 3) { if (PerkDef* p = FindPerkMut(f[1])) p->family = f[2]; else ok = false; }
        else if (f[0] == "ability_def" && f.size() >= 6) { AbilityDef d; d.id = f[1]; d.family = f[2]; d.stamina = (float)atof(f[3].c_str()); d.cooldown = atof(f[4].c_str()); d.kind = f[5]; for (size_t i = 6; i < f.size(); ++i) d.params.push_back(atof(f[i].c_str())); abilityDefs.push_back(std::move(d)); }
        else if (f[0] == "legacy_skill" && f.size() >= 3) { if (FindSkillMut(f[2])) legacySkills[f[1]] = f[2]; else ok = false; }
        else if (f[0] == "legacy_perk" && f.size() >= 3) { if (FindPerkMut(f[2])) legacyPerks[f[1]] = f[2]; else ok = false; }
        else ok = false;
    }
    loaded = true;
    return ok;
}

bool Skills_Load(const char* path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) { loaded = true; return false; }
    std::stringstream ss; ss << f.rdbuf();
    return Skills_LoadText(ss.str());
}

const std::vector<SkillDef>& Skills_All() { if (!loaded) Skills_Load(); return skills; }
const std::vector<PerkDef>& Skills_Perks() { if (!loaded) Skills_Load(); return perks; }
const std::vector<SynergyDef>& Skills_Synergies() { if (!loaded) Skills_Load(); return synergies; }
const char* Skills_StatName(const std::string& stat) {
    static const struct { const char* id; const char* name; } kNames[] = {
        { "rock_speed", "Rock strokes" }, { "ore_speed", "Ore strokes" }, { "rock_radius", "Rock stroke reach" },
        { "ore_yield", "Ore per stroke" }, { "stone_yield", "Stone of the rock's kind" },
        { "gem_sense", "Gem formations in the ore scan" }, { "pick_wear", "Pick wear" },
        { "soil_speed", "Soil strokes" }, { "soil_radius", "Soil stroke reach" }, { "shovel_wear", "Shovel wear" },
        { "chop_speed", "Chops" }, { "log_yield", "Logs per tree" }, { "axe_wear", "Axe wear" },
        { "fibre_yield", "Fibre per bush" }, { "stone_find", "Loose stone" }, { "crop_yield", "Crop per harvest" },
        { "seed_yield", "Seeds per harvest" }, { "break_speed", "Taking parts down" }, { "walk_speed", "Walk" },
        { "fall_safe", "Safe landing speed" }, { "hunger", "Hunger" }, { "cold", "Cold felt" },
        { "cook_speed", "Campfire cooking speed" }, { "food_value", "Food from cooked meals" },
        { "forge_cap", "Forge quality cap" }, { "forge_repair", "Anvil repair" }, { "forge_save", "Metal saved" },
        { "breed_speed", "Breeding speed" }, { "animal_yield", "Animal product yield" }, { "jump_speed", "Jump" },
        { "sprint_speed", "Sprint" }, { "dodge_distance", "Dodge distance" }, { "dodge_stamina", "Dodge stamina cost" },
        { "blades_damage", "Blade damage" }, { "blades_stamina", "Blade stamina cost" },
        { "blades_speed", "Blade swing speed" }, { "blades_arc", "Blade sweep" },
        { "blades_poise", "Blade poise damage" }, { "blades_crit_chance", "Blade crit chance" },
        { "blunt_damage", "Blunt damage" }, { "blunt_poise", "Blunt poise damage" },
        { "blunt_stamina", "Blunt stamina cost" }, { "blunt_speed", "Blunt swing speed" },
        { "polearms_damage", "Polearm damage" }, { "polearms_reach", "Polearm reach" },
        { "polearms_arc", "Polearm sweep" }, { "polearms_poise", "Polearm poise damage" },
        { "polearms_crit_dmg", "Polearm crit damage" }, { "knives_unarmed_speed", "Knife and fist speed" },
        { "knives_unarmed_damage", "Knife and fist damage" }, { "knives_unarmed_poise", "Knife and fist poise damage" },
        { "knives_unarmed_backhit", "Knife and fist back-hit damage" },
        { "knives_unarmed_crit_chance", "Knife and fist crit chance" },
        { "knives_unarmed_crit_dmg", "Knife and fist crit damage" }, { "shields_block", "Shield blocking" },
        { "shields_parry_window", "Parry window" }, { "armour_load", "Armour load cost" },
        { "armour_light_load", "Light armour load cost" }, { "armour_heavy_flat", "Heavy armour protection" },
        { "armour_medium_stamina_regen", "Medium armour stamina regen" }, { "bows_damage", "Bow damage" },
        { "bows_draw", "Bow draw speed" }, { "bows_speed", "Arrow speed" }, { "bows_recover", "Arrow recovery" },
        { "firearms_damage", "Firearm damage" }, { "firearms_poise", "Firearm poise damage" },
        { "firearms_crit_chance", "Firearm crit chance" }, { "thrown_damage", "Thrown damage" },
        { "thrown_recover", "Thrown weapon recovery" }, { "parry_refund", "Parry stamina refund" },
        { "bleed_on_hit", "Hits cause bleeding" }, { "poison_on_knife", "Knife hits poison" },
        { "free_melee_stamina", "Free knife and fist swings" }, { "backhit_crit", "Back hits crit" },
        { "light_stagger_immune", "No stagger from light hits" },
        { "low_health_dmg", "Damage to targets under 30% health" }, { "not_low_health_dmg", "Damage to other targets" },
        { "half_health_dmg", "Damage to targets under half health" }, { "armoured_dmg", "Damage to armoured targets" },
        { "front_dmg", "Damage from the front" }, { "after_dodge_dmg", "Damage after a jump or dodge" },
        { "grounded_light_dmg", "Grounded light attack damage" }, { "no_block", "No blocking" },
        { "no_parry", "No parrying" }, { "no_dodge_roll", "No dodge-roll" }, { "no_sprint", "No sprinting" },
        { "no_charge_heavy", "No heavy charge" },
        { "riposte_window", "Riposte window" }, { "riposte_bonus", "Riposte hit damage" },
    };
    for (const auto& n : kNames) if (stat == n.id) return n.name;
    return stat.c_str();
}
const SkillDef* Skills_Find(const std::string& id) { for (const SkillDef& d : Skills_All()) if (d.id == id) return &d; return nullptr; }
const PerkDef* Skills_FindPerk(const std::string& id) { for (const PerkDef& p : Skills_Perks()) if (p.id == id) return &p; return nullptr; }
const std::vector<AbilityDef>& Skills_Abilities() { if (!loaded) Skills_Load(); return abilityDefs; }
const AbilityDef* Skills_FindAbility(const std::string& id) { for (const AbilityDef& d : Skills_Abilities()) if (d.id == id) return &d; return nullptr; }

namespace {
    // The RuneScape curve: total XP to reach level L is floor(S/4.0), S = sum over n = 1..L-1 of floor(n + 300 x 2^(n/7.0))
    // (each term floored, summed as a double); total(1) = 0. Level 99 = 13,034,431 XP; no cap.
    constexpr int kCurveCached = 500; // levels kept in the cache below; above it, keep summing in a loop
    double CurveTotal(int l) { // total XP to reach level l (l >= 1); total(1) = 0
        if (l <= 1) return 0.0;
        static const std::vector<double> totals = [] {
            std::vector<double> t(kCurveCached + 1, 0.0);
            double sum = 0.0;
            for (int n = 1; n <= kCurveCached; ++n) {
                t[n] = std::floor(sum / 4.0);
                if (n < kCurveCached) sum += std::floor((double)n + 300.0 * std::pow(2.0, (double)n / 7.0));
            }
            return t;
        }();
        if (l <= kCurveCached) return totals[l];
        double sum = totals[kCurveCached] * 4.0; // the cached terms are floored: x4 undoes the floor of total(500)
        for (int n = kCurveCached; n < l; ++n) sum += std::floor((double)n + 300.0 * std::pow(2.0, (double)n / 7.0));
        return std::floor(sum / 4.0);
    }
}

double Skills_XpForLevel(int n) { return n <= 1 ? 0.0 : CurveTotal(n) - CurveTotal(n - 1); }

int Skills_LevelOf(double xp) { // the largest level >= 1 whose total XP is <= xp (a skill with no XP is level 1)
    if (xp <= 0.0) return 1;
    int n = 1;
    while (CurveTotal(n + 1) <= xp) ++n;
    return n;
}

double Skills_Progress(double xp) {
    const int n = Skills_LevelOf(xp);
    const double step = Skills_XpForLevel(n + 1);
    return step > 0.0 ? (xp - CurveTotal(n)) / step : 0.0;
}

int Skills_AddXp(SkillState& s, const std::string& skill, double xp, double rate) {
    if (xp <= 0.0 || rate <= 0.0 || !Skills_Find(skill)) return 0;
    double& have = s.xp[skill];
    const int before = Skills_LevelOf(have);
    have += xp * rate * (double)WorldLengthFactor(); // (#4284) the preset scales every XP the world pays
    return Skills_LevelOf(have) - before;
}

int Skills_Event(SkillState& s, const std::string& event, double n, double rate, std::vector<std::string>* levelled) {
    int up = 0;
    for (const SkillDef& d : Skills_All()) {
        auto it = d.xp.find(event);
        if (it == d.xp.end()) continue;
        const int k = Skills_AddXp(s, d.id, it->second * n, rate);
        if (k > 0 && levelled) levelled->push_back(d.id);
        up += k;
    }
    return up;
}

// (#3358) Combat XP: the creature's max-health band, the hit taken, the held weapon's light-hit damage.
int Skills_CreatureTier(float maxHealth) {
    if (maxHealth <= 15.0f) return 1;
    if (maxHealth <= 30.0f) return 2;
    if (maxHealth <= 50.0f) return 3;
    if (maxHealth <= 80.0f) return 4;
    return 5;
}

int Skills_DamageTier(float amount) {
    if (amount <= 8.0f) return 1;
    if (amount <= 14.0f) return 2;
    if (amount <= 24.0f) return 3;
    if (amount <= 40.0f) return 4;
    return 5;
}

int Skills_WeaponTier(float baseDamage) {
    if (baseDamage < 5.0f) return 1;
    if (baseDamage < 8.0f) return 2;
    if (baseDamage < 12.0f) return 3;
    if (baseDamage < 18.0f) return 4;
    return 5;
}

double Skills_CombatXpScale(int targetTier, int gearTier, bool elite) {
    double s = std::pow(1.8, std::max(1, targetTier) - 1);
    if (elite) s *= 3.0;
    if (gearTier > 0 && targetTier + 2 < gearTier) s *= 0.1;
    return s;
}

std::string Skills_WeaponSkill(const std::string& itemId) {
    if (itemId.empty()) return "knives_unarmed";
    switch (Weapon_ClassOf(itemId)) {
        case WeaponClass::Sword:
        case WeaponClass::Axe:
            return "blades";
        case WeaponClass::Mace:
            return "blunt";
        case WeaponClass::Spear:
            return "polearms";
        case WeaponClass::Knife:
            return "knives_unarmed";
        case WeaponClass::TwoHanded:
            return itemId.find("maul") != std::string::npos ? "blunt" : "blades";
        default: // Tools
            return "";
    }
}

std::string Skills_LauncherSkill(int launcherClass) {
    switch ((LauncherClass)launcherClass) {
        case LauncherClass::Thrown:
        case LauncherClass::Sling:
            return "thrown";
        case LauncherClass::Bow:
        case LauncherClass::Crossbow:
            return "bows";
        case LauncherClass::Firearm:
            return "firearms";
        default: // Energy, Turret, Cast
            return "";
    }
}

std::string Skills_RangedSkill(const std::string& itemId) {
    const Launcher* l = Launcher_ForItem(itemId);
    return l ? Skills_LauncherSkill((int)l->cls) : std::string();
}

namespace { constexpr double kFillWindow = 600.0; } // s: ground the player filled stays "theirs" this long
void Skills_NoteFill(SkillState& s, uint64_t cell, double now) {
    if (s.filledCells.size() > 4096) // (old ones out now and then: the map stays small)
        for (auto it = s.filledCells.begin(); it != s.filledCells.end();) { if (now - it->second > kFillWindow) it = s.filledCells.erase(it); else ++it; }
    s.filledCells[cell] = now;
}

double Skills_DigShare(const SkillState& s, uint64_t cell, double now) {
    auto it = s.filledCells.find(cell);
    return it != s.filledCells.end() && now - it->second < kFillWindow ? 0.1 : 1.0;
}

void Skills_NoteMachineRemoved(SkillState& s, int partType) { s.machineRemovals[partType] += 1; }

bool Skills_MachinePlacePays(SkillState& s, int partType) {
    auto it = s.machineRemovals.find(partType);
    if (it == s.machineRemovals.end() || it->second <= 0) return true;
    if (--it->second == 0) s.machineRemovals.erase(it); // one credit per removal, spent
    return false;
}

double Skills_TeamShare(double n, double distance) {
    static const double range = getenv("RAYLIBGAME_TEAM_XP_RANGE") ? atof(getenv("RAYLIBGAME_TEAM_XP_RANGE")) : -1.0;
    return n > 0.0 && distance <= (range >= 0.0 ? range : teamXpRange) ? n * kTeamXpShare : 0.0;
}

void Skills_OnDeath(SkillState& s, double share) {
    share = std::clamp(share, 0.0, 1.0);
    for (auto& [id, xp] : s.xp) {
        const int n = Skills_LevelOf(xp);
        double floor = 0.0; // the XP the current level started at
        for (int k = 1; k <= n; ++k) floor += Skills_XpForLevel(k);
        xp = floor + (xp - floor) * (1.0 - share);
    }
}

int Skills_Level(const SkillState& s, const std::string& skill) { auto it = s.xp.find(skill); return Skills_LevelOf(it == s.xp.end() ? 0.0 : it->second); }

int Skills_SmithingCap(int level) { return level >= 25 ? 130 : 105; } // (#1613) the quality ceiling (%) at a Smithing level
int Skills_ForgePercent(const SkillState& s, const std::string& stat) { return (int)std::lround((Skills_Stat(s, stat) - 1.0) * 100.0); }
int Skills_SmithingCapOf(const SkillState& s) { return std::min(130, Skills_SmithingCap(Skills_Level(s, "smithing")) + Skills_ForgePercent(s, "forge_cap")); }

int Skills_CombatLevel(const SkillState& s) {
    int n = 0;
    for (const SkillDef& d : Skills_All()) if (d.group == "combat") n += Skills_Level(s, d.id);
    return n;
}

int Skills_PointsSpent(const SkillState& s, const std::string& skill) {
    int n = 0;
    for (const auto& [id, r] : s.ranks) if (const PerkDef* p = Skills_FindPerk(id); p && p->skill == skill) n += r * p->cost;
    return n;
}

int Skills_PointsFree(const SkillState& s, const std::string& skill) { return std::max(0, Skills_Level(s, skill) - Skills_PointsSpent(s, skill)); }

bool Skills_TreePending(const std::string& skill) { // (#3675) arcane's tree comes with #2407; (#3361) engineering's tree is a later slice. Explicit, not "no perks": a skill that lost its tree by mistake must still fail the coverage test.
    return skill == "arcane" || skill == "engineering";
}

std::string Skills_LevelUpText(const std::string& skill, int level) {
    const std::string name = Skills_Find(skill) ? Skills_Find(skill)->name : skill;
    return Skills_TreePending(skill) ? name + " " + std::to_string(level)
        : name + " " + std::to_string(level) + ": a point to spend (Skills)";
}

std::string Skills_CanBuy(const SkillState& s, const std::string& perk) {
    const PerkDef* p = Skills_FindPerk(perk);
    if (!p) return "No such perk";
    auto rit = s.ranks.find(perk);
    const int rank = rit == s.ranks.end() ? 0 : rit->second;
    if (rank >= p->ranks) return "Fully learnt";
    const int need = p->kind == PerkKind::Infinite ? kInfiniteLevel : kSkillTierLevel[p->tier - 1];
    if (Skills_Level(s, p->skill) < need) return "Needs " + (Skills_Find(p->skill) ? Skills_Find(p->skill)->name : p->skill) + " level " + std::to_string(need);
    for (const std::string& q : p->needs) {
        auto it = s.ranks.find(q);
        if (it == s.ranks.end() || it->second < 1) { const PerkDef* qd = Skills_FindPerk(q); return "Needs " + (qd ? qd->name : q); }
    }
    if (Skills_PointsFree(s, p->skill) < p->cost) return p->cost == 1 ? "Needs a free point" : "Needs " + std::to_string(p->cost) + " free points";
    return "";
}

bool Skills_Buy(SkillState& s, const std::string& perk) {
    if (!Skills_CanBuy(s, perk).empty()) return false;
    ++s.ranks[perk];
    return true;
}

Loadout Skills_LoadoutOf(const std::string& skill) {
    const SkillDef* d = Skills_Find(skill);
    return d && d->group == "combat" ? Loadout::Combat : Loadout::Work;
}

std::string Skills_Family(const PerkDef& p) {
    return p.family.empty() ? p.skill : p.family;
}

int Skills_SlotCount(const SkillState& s, Loadout l) {
    const std::string group = l == Loadout::Combat ? "combat" : "work";
    int n = 2;
    for (const SkillDef& d : Skills_All())
        if (d.group == group && Skills_Level(s, d.id) >= 99) ++n;
    return n;
}

bool Skills_IsSlotted(const SkillState& s, const std::string& perk) {
    return std::find(s.slotted[0].begin(), s.slotted[0].end(), perk) != s.slotted[0].end()
        || std::find(s.slotted[1].begin(), s.slotted[1].end(), perk) != s.slotted[1].end();
}

std::string Skills_CanSlot(const SkillState& s, const std::string& perk) {
    const PerkDef* p = Skills_FindPerk(perk);
    if (!p) return "No such perk";
    if (p->kind != PerkKind::Keystone) return "Only keystones can be slotted";
    auto it = s.ranks.find(perk);
    if (it == s.ranks.end() || it->second < 1) return "Not learnt";
    if (Skills_IsSlotted(s, perk)) return "Already slotted";
    const int loadout = (int)Skills_LoadoutOf(p->skill);
    if ((int)s.slotted[loadout].size() >= Skills_SlotCount(s, (Loadout)loadout)) return "No free slot";
    const std::string family = Skills_Family(*p);
    for (int l = 0; l < 2; ++l)
        for (const std::string& q : s.slotted[l]) {
            const PerkDef* qd = Skills_FindPerk(q);
            if (qd && Skills_Family(*qd) == family) return "Another " + family + " keystone is slotted";
        }
    return "";
}

bool Skills_Slot(SkillState& s, const std::string& perk) {
    if (!Skills_CanSlot(s, perk).empty()) return false;
    const PerkDef* p = Skills_FindPerk(perk);
    s.slotted[(int)Skills_LoadoutOf(p->skill)].push_back(perk);
    return true;
}

bool Skills_Unslot(SkillState& s, const std::string& perk) {
    for (int l = 0; l < 2; ++l) {
        auto it = std::find(s.slotted[l].begin(), s.slotted[l].end(), perk);
        if (it != s.slotted[l].end()) {
            s.slotted[l].erase(it);
            return true;
        }
    }
    return false;
}

std::string Skills_CanBind(const SkillState& s, const std::string& family, const std::string& perk) {
    const PerkDef* p = Skills_FindPerk(perk);
    if (!p) return "no such perk";
    if (p->kind != PerkKind::Ability || p->ability.empty()) return "not an ability";
    auto it = s.ranks.find(perk);
    if (it == s.ranks.end() || it->second < 1) return "not learnt";
    if (Skills_Family(*p) != family) return "wrong family";
    return "";
}

bool Skills_BindAbility(SkillState& s, const std::string& family, const std::string& perk) {
    if (!Skills_CanBind(s, family, perk).empty()) return false;
    s.abilityBind[family] = perk;
    return true;
}

const std::string* Skills_BoundAbility(const SkillState& s, const std::string& family) {
    auto it = s.abilityBind.find(family);
    if (it == s.abilityBind.end() || it->second.empty()) return nullptr;
    return &it->second;
}

std::string Skills_SwapBlockedAt(double stationDist) { // metres to the nearest camp, bed or bench; negative: none nearby
    if (stationDist < 0.0 || stationDist > kSkillSwapRange) return "Swap keystones at a camp, bed or bench";
    return "";
}

std::string Skills_SwapBlocked() {
    return Skills_SwapBlockedAt(gSkillNearestStation ? gSkillNearestStation() : -1.0);
}

bool Skills_ApplySlot(SkillState& s, const std::string& perk, bool slot, double stationDist, std::string* why) {
    std::string r = Skills_SwapBlockedAt(stationDist);
    if (!r.empty()) { if (why) *why = r; return false; }
    if (slot) {
        r = Skills_CanSlot(s, perk);
        if (!r.empty()) { if (why) *why = r; return false; }
        Skills_Slot(s, perk);
    } else {
        if (!Skills_IsSlotted(s, perk)) { if (why) *why = "Not slotted"; return false; }
        Skills_Unslot(s, perk);
    }
    Skills_ValidateSlots(s);
    return true;
}

void Skills_Respec(SkillState& s, const std::string& skill) {
    for (auto it = s.ranks.begin(); it != s.ranks.end();) {
        const PerkDef* p = Skills_FindPerk(it->first);
        if (p && p->skill == skill) {
            Skills_Unslot(s, it->first);
            it = s.ranks.erase(it);
        } else ++it;
    }
}

bool Skills_Retrain(SkillState& s, Inventory& inv, const std::string& skill) {
    if (Skills_PointsSpent(s, skill) <= 0 || !inv.remove("retraining_manual", 1)) return false;
    Skills_Respec(s, skill);
    return true;
}

double Skills_InfiniteBonus(double maxBonus, int rank) {
    return rank <= 0 ? 0.0 : maxBonus * (1.0 - std::pow(0.97, (double)rank));
}

std::string Skills_RankText(const PerkDef& p, int rank) {
    if (p.kind != PerkKind::Infinite) return "rank " + std::to_string(rank) + "/" + std::to_string(p.ranks);
    std::string out = "rank " + std::to_string(rank);
    char buf[32];
    for (size_t i = 0; i < p.effects.size(); ++i) {
        snprintf(buf, sizeof(buf), "%s%+.1f%%", i == 0 ? "  " : ", ", 100.0 * Skills_InfiniteBonus(p.effects[i].second, rank));
        out += buf;
    }
    return out;
}

std::string Skills_CostText(const PerkDef& p) {
    const std::string cost = std::to_string(p.cost) + (p.cost == 1 ? " point a rank, " : " points a rank, ");
    if (p.kind == PerkKind::Infinite) return cost + "no rank cap";
    return cost + std::to_string(p.ranks) + (p.ranks == 1 ? " rank" : " ranks");
}

std::vector<std::string> Skills_SlotCandidates(const SkillState& s, const std::string& skill, Loadout l) {
    std::vector<std::string> out;
    if (Skills_LoadoutOf(skill) != l) return out;
    for (const PerkDef& p : Skills_Perks()) {
        auto it = s.ranks.find(p.id);
        if (p.skill == skill && p.kind == PerkKind::Keystone && it != s.ranks.end() && it->second > 0 && !Skills_IsSlotted(s, p.id)) out.push_back(p.id);
    }
    return out;
}

float Skills_NodeHeight(float fontPx, float descPx, int footerRows) { // pad 0.4, name line 1.25, footer rows 0.8 * 1.15, pad 0.4 (font heights)
    return std::max(5.0f * fontPx, (0.4f + 1.25f + (float)footerRows * 0.8f * 1.15f + 0.4f) * fontPx + descPx);
}

SkillsFooter Skills_Footer(float fontPx, float innerW, float statusW, float rankW) {
    const bool stacked = statusW + 0.4f * fontPx + rankW > innerW;
    return { stacked ? 2 : 1, stacked ? 0.8f * 1.15f * fontPx : 0.0f, std::max(0.0f, innerW - rankW) };
}

bool Skills_SynergyActive(const SkillState& s, const SynergyDef& y) {
    return Skills_Level(s, y.skill[0]) >= y.level && Skills_Level(s, y.skill[1]) >= y.level;
}

double Skills_Stat(const SkillState& s, const std::string& stat) {
    double m = 1.0;
    for (const auto& [id, r] : s.ranks) {
        const PerkDef* p = Skills_FindPerk(id);
        if (!p || r <= 0) continue;
        if (p->kind == PerkKind::Keystone && !Skills_IsSlotted(s, id)) continue;
        for (const auto& [st, per] : p->effects) if (st == stat)
            m += p->kind == PerkKind::Infinite ? Skills_InfiniteBonus(per, r) : per * std::min(r, p->ranks); // capped by the perk's ranks
    }
    for (const SynergyDef& y : Skills_Synergies())
        for (const auto& [st, v] : y.effects) if (st == stat && Skills_SynergyActive(s, y)) m += v; // (#3362)
    return std::max(0.1, m);
}

bool Skills_Flag(const SkillState& s, const std::string& flag) {
    return Skills_Stat(s, flag) > 1.0; // (#3433) a drawback is written as effect <id> <flag> 1; Skills_Stat counts a keystone only while slotted
}

std::string Skills_SaveText(const SkillState& s) {
    std::string out;
    char buf[160];
    for (const auto& [id, xp] : s.xp) if (xp > 0.0) { snprintf(buf, sizeof(buf), "skill_xp %s %.3f\n", id.c_str(), xp); out += buf; }
    for (const auto& [id, r] : s.ranks) if (r > 0) { snprintf(buf, sizeof(buf), "perk %s %d\n", id.c_str(), r); out += buf; }
    for (int l = 0; l < 2; ++l) for (const std::string& id : s.slotted[l]) { snprintf(buf, sizeof(buf), "keystone_slot %s %s\n", l == 0 ? "combat" : "work", id.c_str()); out += buf; }
    for (const auto& [fam, id] : s.abilityBind) if (!id.empty()) { snprintf(buf, sizeof(buf), "ability_bind %s %s\n", fam.c_str(), id.c_str()); out += buf; }
    for (const auto& [partType, count] : s.machineRemovals) if (count > 0) { snprintf(buf, sizeof(buf), "machine_removed %d %d\n", partType, count); out += buf; }
    return out;
}

bool Skills_LoadLine(SkillState& s, const char* line) {
    char id[96] = {};
    double xp = 0.0;
    int r = 0;
    if (sscanf(line, "skill_xp %95s %lf", id, &xp) == 2) {
        auto it = legacySkills.find(id); // an old save's id: its XP pours into the skill it became
        if (it != legacySkills.end()) s.xp[it->second] += std::max(0.0, xp);
        else s.xp[id] = std::max(0.0, xp);
        return true;
    }
    if (sscanf(line, "perk %95s %d", id, &r) == 2) {
        if (r > 0) {
            auto it = legacyPerks.find(id); // an old save's id: the rank lands on the perk it became, never below one already there
            const std::string key = it != legacyPerks.end() ? it->second : id;
            auto have = s.ranks.find(key);
            s.ranks[key] = std::max(have == s.ranks.end() ? 0 : have->second, r);
        }
        return true;
    }
    char loadout[16] = {};
    if (sscanf(line, "keystone_slot %15s %95s", loadout, id) == 2) {
        if (strcmp(loadout, "combat") == 0) s.slotted[(int)Loadout::Combat].push_back(id);
        else if (strcmp(loadout, "work") == 0) s.slotted[(int)Loadout::Work].push_back(id);
        return true;
    }
    char fam[64] = {};
    if (sscanf(line, "ability_bind %63s %95s", fam, id) == 2) { if (id[0]) s.abilityBind[fam] = id; else s.abilityBind.erase(fam); return true; }
    int partType = 0, count = 0;
    if (sscanf(line, "machine_removed %d %d", &partType, &count) == 2) { if (count > 0) s.machineRemovals[partType] = std::max(0, count); return true; }
    return false;
}

void Skills_ValidateSlots(SkillState& s) { // a loaded state's slots may be stale: the table changed, or a line was bogus
    std::vector<std::string> kept[2];
    for (int l = 0; l < 2; ++l) {
        for (const std::string& id : s.slotted[l]) {
            const PerkDef* p = Skills_FindPerk(id);
            if (!p || p->kind != PerkKind::Keystone) continue; // unknown or not a keystone
            auto it = s.ranks.find(id);
            if (it == s.ranks.end() || it->second < 1) continue; // not learnt
            if (Skills_LoadoutOf(p->skill) != (Loadout)l) continue; // slotted in the wrong loadout
            if (kept[0].end() != std::find(kept[0].begin(), kept[0].end(), id)
                || kept[1].end() != std::find(kept[1].begin(), kept[1].end(), id)) continue; // already kept
            const std::string family = Skills_Family(*p);
            bool sameFamily = false;
            for (int k = 0; k < 2 && !sameFamily; ++k)
                for (const std::string& q : kept[k]) {
                    const PerkDef* qd = Skills_FindPerk(q);
                    if (qd && Skills_Family(*qd) == family) { sameFamily = true; break; }
                }
            if (sameFamily) continue; // another keystone of the same family is already kept
            if ((int)kept[l].size() >= Skills_SlotCount(s, (Loadout)l)) continue; // over the slots this loadout has
            kept[l].push_back(id);
        }
        s.slotted[l] = kept[l];
    }
    for (auto it = s.abilityBind.begin(); it != s.abilityBind.end();) {
        if (it->second.empty() || !Skills_CanBind(s, it->first, it->second).empty()) it = s.abilityBind.erase(it);
        else ++it;
    }
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#883): the curve, XP and events, anti-farming, death, perks and their rules, stats, saves ----
#include "unit_helpers.h"

namespace {
const char* kTestSkills = R"(
skill mining "Mining"
skill digging "Digging"
xp mining rock_stroke 1
xp mining ore_stroke 3
xp digging soil_stroke 1
xp digging rock_stroke 0.5
perk quick_pick mining 1 1 3 "Quick Pick" "Rock strokes 10% faster"
effect quick_pick rock_speed 0.10
perk light_hands mining 1 1 2 "Light Hands" "Picks wear 10% slower"
effect light_hands pick_wear -0.10
perk gem_eye mining 2 2 2 "Gem Eye" "Gem formations in the ore scan"
needs gem_eye quick_pick
effect gem_eye gem_sense 1
)";
struct SkillsTest : ::testing::Test { void SetUp() override { ASSERT_TRUE(Skills_LoadText(kTestSkills)); } };
double XpToReach(int n) { double t = 0.0; for (int k = 1; k <= n; ++k) t += Skills_XpForLevel(k); return t; }
}

TEST_F(SkillsTest, CurveFollowsTheDesign) {
    EXPECT_DOUBLE_EQ(XpToReach(2), 83.0);
    EXPECT_DOUBLE_EQ(XpToReach(50), 101333.0);
    EXPECT_DOUBLE_EQ(XpToReach(92), 6517253.0);
    EXPECT_DOUBLE_EQ(XpToReach(99), 13034431.0) << "level 99 = 13,034,431 XP";
    EXPECT_EQ(Skills_LevelOf(0.0), 1) << "a skill with no XP is level 1";
    EXPECT_EQ(Skills_LevelOf(82.9), 1);
    EXPECT_EQ(Skills_LevelOf(83.0), 2);
    EXPECT_EQ(Skills_LevelOf(13034431.0), 99);
    EXPECT_EQ(Skills_LevelOf(13034430.0), 98);
    EXPECT_NEAR(Skills_Progress(83.0 + Skills_XpForLevel(3) / 2.0), 0.5, 1e-9);
    EXPECT_EQ(Skills_LevelOf(XpToReach(200)), 200) << "no cap";
}

TEST_F(SkillsTest, EventsPayEverySkillThatCountsThemAtTheWorldRate) {
    SkillState s;
    std::vector<std::string> up;
    EXPECT_EQ(Skills_Event(s, "rock_stroke", 100.0, 1.0, &up), 1);
    EXPECT_NEAR(s.xp["mining"], 100.0, 1e-9);
    EXPECT_NEAR(s.xp["digging"], 50.0, 1e-9) << "a rock stroke counts for digging too";
    ASSERT_EQ(up.size(), 1u); EXPECT_EQ(up[0], "mining");
    Skills_Event(s, "ore_stroke", 10.0, 2.0);
    EXPECT_NEAR(s.xp["mining"], 160.0, 1e-9) << "3 XP x 10 x the 2x world rate";
    EXPECT_EQ(Skills_Event(s, "nothing_counts_this"), 0);
    EXPECT_EQ(Skills_AddXp(s, "no_such_skill", 1000.0), 0);
}

TEST_F(SkillsTest, LengthPresetScalesXpAndFactor) {
    World_SetLength(WorldLength::Normal);
    { SkillState s; EXPECT_NEAR(WorldLengthFactor(), 1.0, 1e-6); Skills_AddXp(s, "mining", 100.0, 2.0); EXPECT_NEAR(s.xp["mining"], 200.0, 1e-9); }
    World_SetLength(WorldLength::Long);
    { SkillState s; EXPECT_NEAR(WorldLengthFactor(), 1.5, 1e-6); Skills_AddXp(s, "mining", 100.0, 2.0); EXPECT_NEAR(s.xp["mining"], 300.0, 1e-9); }
    World_SetLength(WorldLength::Short);
    { SkillState s; EXPECT_NEAR(WorldLengthFactor(), 0.6, 1e-6); Skills_AddXp(s, "mining", 100.0, 2.0); EXPECT_NEAR(s.xp["mining"], 120.0, 1e-5); }
    World_SetLength(WorldLength::Normal);
}

TEST_F(SkillsTest, GroundYouFilledPaysLittleWhenDugOutAgain) {
    SkillState s;
    EXPECT_DOUBLE_EQ(Skills_DigShare(s, 42, 0.0), 1.0) << "untouched ground pays in full";
    EXPECT_DOUBLE_EQ(Skills_DigShare(s, 42, 1.0), 1.0) << "digging the same spot again (a hole going down) still pays";
    Skills_NoteFill(s, 42, 10.0);
    EXPECT_DOUBLE_EQ(Skills_DigShare(s, 42, 70.0), 0.1) << "ground you filled, dug out again within 10 minutes";
    EXPECT_DOUBLE_EQ(Skills_DigShare(s, 43, 70.0), 1.0) << "another cell";
    EXPECT_DOUBLE_EQ(Skills_DigShare(s, 42, 700.0), 1.0) << "after 10 minutes it is ground like any other";
}

TEST_F(SkillsTest, EngineeringPlaceRemovePaysOnce) {
    ASSERT_TRUE(Skills_LoadText("skill engineering \"Engineering\"\nxp engineering machine_place 5\n"));
    auto place = [](SkillState& s, int partType) {
        if (!Skills_MachinePlacePays(s, partType)) return;
        Skills_Event(s, "machine_place");
    };
    auto xpOf = [](const SkillState& s) { auto it = s.xp.find("engineering"); return it == s.xp.end() ? 0.0 : it->second; };
    SkillState s;
    double before = xpOf(s);
    place(s, 7);
    EXPECT_NEAR(xpOf(s) - before, 5.0 * WorldLengthFactor(), 1e-9) << "first place of type 7 pays 5 XP";
    Skills_NoteMachineRemoved(s, 7);
    before = xpOf(s);
    place(s, 7);
    EXPECT_NEAR(xpOf(s) - before, 0.0, 1e-9) << "re-placing a removed type 7 pays 0";
    before = xpOf(s);
    place(s, 9);
    EXPECT_NEAR(xpOf(s) - before, 5.0 * WorldLengthFactor(), 1e-9) << "a place of type 9 still pays 5";
    Skills_NoteMachineRemoved(s, 7);
    before = xpOf(s);
    place(s, 7);
    EXPECT_NEAR(xpOf(s) - before, 0.0, 1e-9) << "a second removal of type 7 pays 0 again";
    before = xpOf(s);
    place(s, 7);
    EXPECT_NEAR(xpOf(s) - before, 5.0 * WorldLengthFactor(), 1e-9) << "one credit used per removal";
    SkillState credit;
    Skills_NoteMachineRemoved(credit, 7);
    SkillState loaded;
    std::istringstream in(Skills_SaveText(credit));
    std::string line;
    while (std::getline(in, line)) EXPECT_TRUE(Skills_LoadLine(loaded, line.c_str()));
    before = xpOf(loaded);
    place(loaded, 7);
    EXPECT_NEAR(xpOf(loaded) - before, 0.0, 1e-9) << "the saved credit survives the round trip";
    before = xpOf(loaded);
    place(loaded, 7);
    EXPECT_NEAR(xpOf(loaded) - before, 5.0 * WorldLengthFactor(), 1e-9);
    ASSERT_TRUE(Skills_LoadText(kTestSkills));
}

TEST_F(SkillsTest, DeathCostsProgressNeverALevel) {
    SkillState s;
    s.xp["mining"] = XpToReach(5) + Skills_XpForLevel(6) * 0.8;
    Skills_OnDeath(s, 0.25);
    EXPECT_EQ(Skills_Level(s, "mining"), 5);
    EXPECT_NEAR(Skills_Progress(s.xp["mining"]), 0.6, 1e-6);
    s.xp["digging"] = XpToReach(3); // exactly at a level: nothing to lose
    Skills_OnDeath(s, 0.5);
    EXPECT_EQ(Skills_Level(s, "digging"), 3);
}

TEST_F(SkillsTest, PerksNeedTheTierLevelPrerequisitesAndPoints) {
    SkillState s;
    EXPECT_EQ(Skills_CanBuy(s, "quick_pick"), ""); // tier 1 opens at level 1
    s.xp["mining"] = XpToReach(5);
    EXPECT_EQ(Skills_PointsFree(s, "mining"), 5) << "level 5, nothing spent";
    EXPECT_TRUE(Skills_Buy(s, "quick_pick"));
    EXPECT_EQ(Skills_PointsFree(s, "mining"), 4);
    EXPECT_TRUE(Skills_Buy(s, "quick_pick"));
    EXPECT_TRUE(Skills_Buy(s, "quick_pick"));
    EXPECT_EQ(Skills_CanBuy(s, "quick_pick"), "Fully learnt");
    EXPECT_EQ(Skills_PointsFree(s, "mining"), 2) << "level 5, 3 points spent";
    EXPECT_EQ(Skills_CanBuy(s, "gem_eye"), "Needs Mining level 15") << "tier 2";
    s.xp["mining"] = XpToReach(15);
    SkillState fresh; fresh.xp["mining"] = XpToReach(15);
    EXPECT_EQ(Skills_CanBuy(fresh, "gem_eye"), "Needs Quick Pick");
    EXPECT_TRUE(Skills_Buy(s, "gem_eye"));
    EXPECT_EQ(Skills_PointsSpent(s, "mining"), 5) << "3 ranks x 1 + 1 rank x 2";
    EXPECT_EQ(Skills_PointsFree(s, "digging"), 1) << "points belong to their own skill; level 1 gives a point";
    Skills_Respec(s, "mining");
    EXPECT_EQ(Skills_PointsFree(s, "mining"), 15);
    EXPECT_TRUE(s.ranks.empty());
}

TEST_F(SkillsTest, RetrainTakesOneManualAndNeedsSpentPoints) { // (#5648) single player and the host share it
    SkillState s;
    Inventory inv;
    inv.add("retraining_manual", 2);
    EXPECT_FALSE(Skills_Retrain(s, inv, "mining")); // nothing spent: the manual stays
    EXPECT_EQ((int)inv.count("retraining_manual"), 2);
    s.ranks["quick_pick"] = 1;
    EXPECT_TRUE(Skills_Retrain(s, inv, "mining"));
    EXPECT_EQ(Skills_PointsSpent(s, "mining"), 0);
    EXPECT_EQ((int)inv.count("retraining_manual"), 1);
}

TEST_F(SkillsTest, StatsMultiplyByRanksAndWearNeverDropsBelowATenth) {
    SkillState s;
    EXPECT_DOUBLE_EQ(Skills_Stat(s, "rock_speed"), 1.0);
    s.ranks["quick_pick"] = 2;
    EXPECT_NEAR(Skills_Stat(s, "rock_speed"), 1.2, 1e-9) << "+10% a rank";
    s.ranks["quick_pick"] = 9; // more than its ranks (a hand-edited save): capped
    EXPECT_NEAR(Skills_Stat(s, "rock_speed"), 1.3, 1e-9);
    s.ranks["light_hands"] = 2;
    EXPECT_NEAR(Skills_Stat(s, "pick_wear"), 0.8, 1e-9);
    const double suitModule = 1.5; // (Q8) a module's multiplier and a perk's stack: both multiply
    EXPECT_NEAR(suitModule * Skills_Stat(s, "rock_speed"), 1.95, 1e-9);
}

TEST(SkillsTiers, OpenAtTheirLevels) { // six tiers per tree, plus one infinite perk per skill
    ASSERT_TRUE(Skills_LoadText(R"(
skill blades "Blades" combat
skill hands "Hands"
perk t1 blades 1 1 1 "T1" "x"
perk t2 blades 2 1 1 "T2" "x"
perk t3 blades 3 1 1 "T3" "x"
perk t4 blades 4 1 1 "T4" "x"
perk t5 blades 5 1 1 "T5" "x"
perk t6 blades 6 1 1 "T6" "x"
perk inf blades 6 1 1 "Inf" "x"
kind inf infinite
effect inf blade_dmg 0.15
)"));
    const int open[kSkillTiers] = { 1, 15, 30, 50, 75, 99 };
    const int levels[] = { 1, 14, 15, 29, 30, 49, 50, 74, 75, 98, 99 };
    for (int level : levels) {
        SkillState s; s.xp["blades"] = XpToReach(level);
        ASSERT_EQ(Skills_Level(s, "blades"), level);
        for (int tier = 1; tier <= kSkillTiers; ++tier) {
            const std::string id = "t" + std::to_string(tier);
            const std::string why = Skills_CanBuy(s, id);
            if (level >= open[tier - 1]) EXPECT_EQ(why, "") << id << " at level " << level;
            else EXPECT_EQ(why.rfind("Needs", 0), 0u) << id << " at level " << level;
        }
    }
    SkillState s99; s99.xp["blades"] = XpToReach(99);
    EXPECT_EQ(Skills_CanBuy(s99, "inf"), "Needs Blades level 100");
    SkillState s100; s100.xp["blades"] = XpToReach(100);
    EXPECT_EQ(Skills_CanBuy(s100, "inf"), "");
    EXPECT_EQ(Skills_Find("blades")->group, "combat");
    EXPECT_EQ(Skills_Find("hands")->group, "work") << "no group field: work";
    ASSERT_TRUE(Skills_LoadText("skill mining \"Mining\"\nperk ks mining 1 1 1 \"KS\" \"x\"\nkind ks keystone\n"));
    EXPECT_TRUE(Skills_FindPerk("ks"));
    EXPECT_EQ(Skills_FindPerk("ks")->kind, PerkKind::Keystone);
}

TEST(SkillsInfinite, BonusDiminishesTowardItsMax) { // 0.97^rank: each rank past the first adds a little less
    ASSERT_TRUE(Skills_LoadText(R"(
skill blades "Blades" combat
perk inf blades 6 1 1 "Inf" "x"
kind inf infinite
effect inf blade_dmg 0.15
)"));
    EXPECT_DOUBLE_EQ(Skills_InfiniteBonus(0.15, 0), 0.0);
    EXPECT_NEAR(Skills_InfiniteBonus(0.15, 10), 0.0393864, 1e-5);
    EXPECT_NEAR(Skills_InfiniteBonus(0.15, 100), 0.142867, 1e-5);
    SkillState s; s.xp["blades"] = XpToReach(100); s.ranks["inf"] = 10; // the table above: inf, max bonus 0.15
    EXPECT_NEAR(Skills_Stat(s, "blade_dmg"), 1.0393864, 1e-5);
}

TEST_F(SkillsTest, SaveTextRoundTrips) {
    SkillState a;
    a.xp["mining"] = 1234.5; a.xp["digging"] = 7.25; a.ranks["quick_pick"] = 2;
    SkillState b;
    std::istringstream in(Skills_SaveText(a));
    std::string line;
    int lines = 0;
    while (std::getline(in, line)) { EXPECT_TRUE(Skills_LoadLine(b, line.c_str())); ++lines; }
    EXPECT_EQ(lines, 3);
    EXPECT_NEAR(b.xp["mining"], 1234.5, 1e-3);
    EXPECT_NEAR(b.xp["digging"], 7.25, 1e-3);
    EXPECT_EQ(b.ranks["quick_pick"], 2);
    EXPECT_FALSE(Skills_LoadLine(b, "team 3 something"));
}

TEST(SkillsData, TheShippedTableLoadsCleanly) {
    UnitTest::EnsureItemDB();
    EXPECT_TRUE(Skills_Load("resources/data/skills.txt"));
    for (const PerkDef& p : Skills_Perks()) {
        EXPECT_NE(Skills_Find(p.skill), nullptr) << p.id;
        for (const std::string& q : p.needs) EXPECT_NE(Skills_FindPerk(q), nullptr) << p.id << " needs " << q;
    }
}

#include <set>
TEST(SkillsData, EveryPerkStatHasADisplayName) { // the Stats panel prints an unnamed stat's id
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    for (const PerkDef& p : Skills_Perks())
        for (const auto& [stat, per] : p.effects) EXPECT_NE(Skills_StatName(stat), stat.c_str()) << p.id << ": " << stat;
    for (const SynergyDef& y : Skills_Synergies())
        for (const auto& [stat, v] : y.effects) EXPECT_NE(Skills_StatName(stat), stat.c_str()) << y.id << ": " << stat;
}

TEST(SkillsData, EverySkillHasATreeAndEveryStatIsReadByTheGame) { // (#919)
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    std::set<std::string> withTree;
    // The stats the game reads (terraintool, skillplay, buildtool, farming, suit, survival): a typo in skills.txt would be a
    // perk that does nothing. (#3433) the last group is the keystone hooks.
    static const std::set<std::string> kRead = { "rock_speed", "ore_speed", "rock_radius", "ore_yield", "stone_yield", "gem_sense", "pick_wear",
        "soil_speed", "soil_radius", "shovel_wear", "chop_speed", "log_yield", "axe_wear", "fibre_yield", "stone_find", "crop_yield", "seed_yield",
        "break_speed", "walk_speed", "fall_safe", "hunger", "cold", "cook_speed", "food_value", "breed_speed", "animal_yield",
        "blades_damage", "blades_stamina", "blades_speed", "blades_arc", "blades_poise",
        "blunt_damage", "blunt_poise", "blunt_stamina", "blunt_speed",
        "polearms_damage", "polearms_reach", "polearms_arc", "polearms_poise",
        "knives_unarmed_speed", "knives_unarmed_damage", "knives_unarmed_poise",
        "shields_block", "shields_parry_window",
        "armour_load", "armour_light_load", "armour_heavy_flat",
        "bows_damage", "bows_draw", "firearms_damage", "firearms_poise", "thrown_damage",
        "knives_unarmed_backhit", "knives_unarmed_crit_chance", "knives_unarmed_crit_dmg", "bows_recover", "bows_speed", "thrown_recover", "firearms_crit_chance", "armour_medium_stamina_regen",
        "no_block", "no_parry", "no_dodge_roll", "no_sprint", "no_charge_heavy", // (#3433) drawback flags; mobility stats read in Combat_MoveStepFor
        "jump_speed", "sprint_speed", "dodge_distance", "dodge_stamina",
        "forge_cap", "forge_repair", "forge_save", // (#3361 slice 2) forgeplay and hostserver, into the factory
        // (#3433) keystone hooks
        "parry_refund", "bleed_on_hit", "poison_on_knife", "free_melee_stamina",
        "backhit_crit", "light_stagger_immune", "low_health_dmg", "not_low_health_dmg", "half_health_dmg", "armoured_dmg",
        "front_dmg", "blades_crit_chance", "polearms_crit_dmg", "after_dodge_dmg", "grounded_light_dmg",
        "riposte_window", "riposte_bonus" };
    for (const PerkDef& p : Skills_Perks()) {
        withTree.insert(p.skill);
        for (const auto& [stat, per] : p.effects) EXPECT_TRUE(kRead.count(stat)) << p.id << ": " << stat << " is read nowhere";
        for (const std::string& q : p.needs) { const PerkDef* n = Skills_FindPerk(q); if (n) EXPECT_EQ(n->skill, p.skill) << p.id << " needs " << q << " of another skill"; }
    }
    for (const SynergyDef& y : Skills_Synergies()) // (#3362)
        for (const auto& [stat, v] : y.effects) EXPECT_TRUE(kRead.count(stat)) << y.id << ": " << stat << " is read nowhere";
    for (const SkillDef& s : Skills_All())
        if (!withTree.count(s.id)) EXPECT_TRUE(Skills_TreePending(s.id)) << s.id << " has no perks and is not a known tree-pending skill";
}

TEST(SkillsData, LevelUpTextOmitsPointForTreelessSkills) {
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    EXPECT_EQ(Skills_LevelUpText("engineering", 5), "Engineering 5");
    EXPECT_EQ(Skills_LevelUpText("arcane", 3), "Arcane 3");
    EXPECT_EQ(Skills_LevelUpText("excavation", 5), "Excavation 5: a point to spend (Skills)");
    EXPECT_TRUE(Skills_TreePending("engineering"));
    EXPECT_FALSE(Skills_TreePending("excavation"));
}

TEST(SkillsSynergy, LockedUntilBothSkillsReach30AndSurvivesTheSave) { // (#3362)
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    ASSERT_EQ(Skills_Synergies().size(), 4u);
    const struct { const char* a; const char* b; const char* stat; double on; } rows[] = {
        { "polearms", "shields", "polearms_poise", 1.15 }, { "blunt", "armour", "armour_load", 0.90 }, { "knives_unarmed", "thrown", "thrown_damage", 1.08 },
        { "blades", "shields", "riposte_bonus", 1.25 } };
    const auto to = [](int level) { double t = 0.0; for (int k = 1; k <= level; ++k) t += Skills_XpForLevel(k); return t; };
    for (const auto& row : rows) {
        SkillState s;
        s.xp[row.a] = to(30);
        s.xp[row.b] = to(29);
        EXPECT_DOUBLE_EQ(Skills_Stat(s, row.stat), 1.0) << row.stat << ": one skill at 29";
        s.xp[row.b] = to(30);
        EXPECT_DOUBLE_EQ(Skills_Stat(s, row.stat), row.on) << row.stat << ": 30 and 30";
        SkillState loaded;
        std::istringstream in(Skills_SaveText(s));
        for (std::string line; std::getline(in, line);) Skills_LoadLine(loaded, line.c_str());
        EXPECT_DOUBLE_EQ(Skills_Stat(loaded, row.stat), Skills_Stat(s, row.stat));
    }
}

TEST(SkillsCombatData, NineTreesLoad) { // (#3358)
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    const char* ids[] = { "blades", "blunt", "polearms", "knives_unarmed", "shields", "armour", "bows", "firearms", "thrown" };
    for (const char* id : ids) {
        const SkillDef* d = Skills_Find(id);
        ASSERT_NE(d, nullptr) << id;
        EXPECT_EQ(d->group, "combat") << id;
        int count = 0;
        for (const PerkDef& p : Skills_Perks()) if (p.skill == id) ++count;
        EXPECT_GE(count, 2) << id << " has fewer than 2 perks";
    }
}

TEST(SkillsCombatData, CombatLevelSumsThem) { // (#3358)
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    SkillState s;
    EXPECT_EQ(Skills_CombatLevel(s), 10) << "unstarted counts 1 per skill";
    s.xp["blades"] = Skills_XpForLevel(2);
    EXPECT_EQ(Skills_CombatLevel(s), 11);
    s.xp["shields"] = Skills_XpForLevel(2) + Skills_XpForLevel(3);
    const char* ids[] = { "blades", "blunt", "polearms", "knives_unarmed", "shields", "armour", "bows", "firearms", "thrown", "arcane" };
    int expected = 0;
    for (const char* id : ids) expected += Skills_Level(s, id);
    EXPECT_EQ(Skills_CombatLevel(s), expected);
}

TEST(SkillsCombatData, EventsPayTheirSkill) { // (#3358)
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    SkillState s;
    Skills_Event(s, "hit_blades", 3.24);
    EXPECT_NEAR(s.xp["blades"], 12.96, 1e-9);
    EXPECT_EQ(s.xp.count("shields"), 0u);
    Skills_Event(s, "block", 1.8);
    EXPECT_NEAR(s.xp["shields"], 5.4, 1e-9);
    Skills_Event(s, "parry", 1.0);
    EXPECT_NEAR(s.xp["shields"], 11.4, 1e-9);
    Skills_Event(s, "armour_hit_heavy", 1.8);
    EXPECT_NEAR(s.xp["armour"], 10.8, 1e-9);
    Skills_Event(s, "armour_hit_light", 1.0);
    EXPECT_NEAR(s.xp["armour"], 14.8, 1e-9);
    Skills_Event(s, "hit_blunt", 1.0);
    EXPECT_NEAR(s.xp["blunt"], 4.0, 1e-9);
    SkillState s2;
    Skills_Event(s2, "hit_blunt", 1.0, 2.0);
    EXPECT_NEAR(s2.xp["blunt"], 8.0, 1e-9);
}

TEST(SkillsCombatData, StatsFromRanks) { // (#3358)
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    SkillState s;
    s.ranks["keen_edge"] = 5;
    EXPECT_NEAR(Skills_Stat(s, "blades_damage"), 1.10, 1e-9);
    s.ranks["light_footwork"] = 5;
    EXPECT_NEAR(Skills_Stat(s, "blades_stamina"), 0.85, 1e-9);
    s.ranks["plated"] = 5;
    EXPECT_NEAR(Skills_Stat(s, "armour_heavy_flat"), 1.15, 1e-9);
    s.ranks["parry_timing"] = 5;
    EXPECT_NEAR(Skills_Stat(s, "shields_parry_window"), 1.065, 1e-9);
    EXPECT_DOUBLE_EQ(Skills_Stat(s, "blunt_damage"), 1.0);
}

TEST(SkillsCombatData, SaveRoundTrip) { // (#3358)
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    SkillState a;
    a.xp["blades"] = 1234.5;
    a.xp["armour"] = 77.0;
    a.ranks["keen_edge"] = 3;
    a.ranks["plated"] = 2;
    std::string t = Skills_SaveText(a);
    SkillState b;
    std::istringstream in(t);
    std::string line;
    while (std::getline(in, line)) {
        if (!line.empty()) EXPECT_TRUE(Skills_LoadLine(b, line.c_str()));
    }
    EXPECT_NEAR(b.xp["blades"], 1234.5, 1e-3);
    EXPECT_NEAR(b.xp["armour"], 77.0, 1e-3);
    EXPECT_EQ(b.ranks["keen_edge"], 3);
    EXPECT_EQ(b.ranks["plated"], 2);
}

TEST(SkillsData, ExcavationMergesMiningAndDigging) { // (#167) the two skills are one tree now; old saves pour into it
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    const SkillDef* e = Skills_Find("excavation");
    ASSERT_NE(e, nullptr);
    EXPECT_EQ(e->group, "work");
    EXPECT_EQ(Skills_Find("mining"), nullptr);
    EXPECT_EQ(Skills_Find("digging"), nullptr);
    EXPECT_EQ(Skills_FindPerk("quick_pick")->skill, "excavation");
    EXPECT_EQ(Skills_FindPerk("quick_spade")->skill, "excavation");
    EXPECT_EQ(Skills_All().size(), 21u); // (#1613) smithing, (#3361) husbandry, cooking and engineering, (#3675) arcane
    SkillState s;
    ASSERT_TRUE(Skills_LoadLine(s, "skill_xp mining 2478.5"));
    ASSERT_TRUE(Skills_LoadLine(s, "skill_xp digging 12.25"));
    ASSERT_TRUE(Skills_LoadLine(s, "perk quick_pick 2"));
    ASSERT_TRUE(Skills_LoadLine(s, "perk quick_spade 1"));
    EXPECT_NEAR(s.xp["excavation"], 2490.75, 1e-3) << "both old skills' XP pours into the new one";
    EXPECT_EQ(s.ranks["quick_pick"], 2);
    EXPECT_EQ(s.ranks["quick_spade"], 1);
}

TEST(Skills, SmithingLevelRaisesTheCapTo130At25) { // (#1613)
    EXPECT_EQ(Skills_SmithingCap(1), 105);
    EXPECT_EQ(Skills_SmithingCap(24), 105);
    EXPECT_EQ(Skills_SmithingCap(25), 130);
    EXPECT_EQ(Skills_SmithingCap(50), 130) << "the cap holds at 130";
}

TEST(Skills, SmithingTreeRaisesTheCapAndSurvivesASave) { // (#3361 slice 2)
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    SkillState s;
    for (int n = 1; n <= 30; ++n) s.xp["smithing"] += Skills_XpForLevel(n);
    for (const char* p : { "steady_hand", "careful_mending", "bar_saver", "master_mender", "thrifty_smith" }) EXPECT_TRUE(Skills_Buy(s, p)) << p;
    EXPECT_EQ(Skills_ForgePercent(s, "forge_cap"), 2);
    EXPECT_EQ(Skills_ForgePercent(s, "forge_repair"), 10);
    EXPECT_EQ(Skills_ForgePercent(s, "forge_save"), 10);
    EXPECT_EQ(Skills_SmithingCapOf(s), 130) << "never past the normal cap";
    SkillState young;
    young.ranks["steady_hand"] = 3;
    young.ranks["fine_work"] = 3;
    EXPECT_EQ(Skills_SmithingCapOf(young), 120);
    SkillState loaded;
    std::istringstream lines(Skills_SaveText(s));
    for (std::string line; std::getline(lines, line);) Skills_LoadLine(loaded, line.c_str());
    EXPECT_EQ(loaded.ranks, s.ranks);
}

TEST(Skills, ForgeStrokeXpLevelsSmithing) { // (#1613) a stroke pays the table's smithing XP
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    const SkillDef* d = Skills_Find("smithing");
    ASSERT_NE(d, nullptr);
    ASSERT_TRUE(d->xp.count("forge_stroke") > 0);
    World_SetLength(WorldLength::Normal);
    SkillState s;
    const double need = Skills_XpForLevel(2);
    EXPECT_EQ(Skills_Event(s, "forge_stroke", need / d->xp.at("forge_stroke")), 1);
    EXPECT_EQ(Skills_Level(s, "smithing"), 2);
    EXPECT_NEAR(s.xp["smithing"], need, 1e-6);
    World_SetLength(WorldLength::Normal);
}

TEST(SkillsData, TheNewTreesStackRankByRank) { // (#919) about +10% a rank, added across perks (then times the suit's)
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    SkillState s;
    EXPECT_DOUBLE_EQ(Skills_Stat(s, "walk_speed"), 1.0) << "no perks: no change";
    s.ranks["long_stride"] = 3; s.ranks["marathon"] = 1;
    EXPECT_NEAR(Skills_Stat(s, "walk_speed"), 1.25, 1e-9) << "Long Stride 3 and Marathon";
    s.ranks["iron_stomach"] = 3; s.ranks["hardy"] = 1;
    EXPECT_LT(Skills_Stat(s, "hunger"), 0.8) << "hunger perks slow it";
    EXPECT_GT(Skills_Stat(s, "hunger"), 0.5);
}

TEST(SkillsData, TheOldTreesReachTheUpperTiers) { // (#3361 slice 1) tier 4, 5 and infinite nodes, locked below 50, 75 and 100
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    for (const char* skill : { "excavation", "woodcutting", "foraging", "farming", "building", "athletics", "survival" }) {
        int found[3] = {};
        for (const PerkDef& p : Skills_Perks()) {
            const bool infinite = p.kind == PerkKind::Infinite;
            if (p.skill != skill || (!infinite && p.tier != 4 && p.tier != 5)) continue;
            ++found[infinite ? 2 : p.tier - 4];
            const int need = infinite ? kInfiniteLevel : kSkillTierLevel[p.tier - 1];
            double total = 0.0; // the XP that reaches `need`
            for (int n = 1; n <= need; ++n) total += Skills_XpForLevel(n);
            SkillState s;
            s.xp[skill] = total - 1.0;
            EXPECT_NE(Skills_CanBuy(s, p.id), "") << p.id << " opens before level " << need;
            s.xp[skill] = total;
            EXPECT_TRUE(Skills_Buy(s, p.id)) << p.id;
            SkillState loaded;
            std::istringstream lines(Skills_SaveText(s));
            for (std::string line; std::getline(lines, line);) Skills_LoadLine(loaded, line.c_str());
            EXPECT_EQ(loaded.ranks[p.id], 1) << p.id;
            for (const auto& [stat, per] : p.effects) EXPECT_NE(Skills_Stat(loaded, stat), 1.0) << p.id << " " << stat;
        }
        EXPECT_GT(found[0], 0) << skill << " tier 4";
        EXPECT_GT(found[1], 0) << skill << " tier 5";
        EXPECT_GT(found[2], 0) << skill << " infinite";
    }
}

TEST_F(SkillsTest, TeamShareIsATenthWithinRange) { // (#920)
    EXPECT_DOUBLE_EQ(Skills_TeamShare(2.0, 10.0), 0.2);
    EXPECT_DOUBLE_EQ(Skills_TeamShare(2.0, teamXpRange), 0.2) << "the edge counts";
    EXPECT_DOUBLE_EQ(Skills_TeamShare(2.0, teamXpRange + 1.0), 0.0) << "too far: nothing";
    EXPECT_DOUBLE_EQ(Skills_TeamShare(0.0, 1.0), 0.0);
    SkillState earner, mate;
    Skills_Event(earner, "rock_stroke", 10.0);
    Skills_Event(mate, "rock_stroke", Skills_TeamShare(10.0, 5.0));
    EXPECT_NEAR(mate.xp["mining"], 0.1 * earner.xp["mining"], 1e-9) << "a tenth of the XP";
}

namespace {
const char* kTestLoadouts = R"(
skill blades "Blades" combat
skill bows "Bows" combat
skill blunt "Blunt" combat
skill mining "Mining" work
perk duellist blades 4 1 1 "Duellist" "x"
kind duellist keystone
effect duellist duel_stat 0.5
perk reaver blades 4 1 1 "Reaver" "x"
kind reaver keystone
effect reaver duel_stat 0.7
perk longbow bows 4 1 1 "Longbow" "x"
kind longbow keystone
perk vein mining 4 1 1 "Vein" "x"
kind vein keystone
perk blunt_ks blunt 4 1 1 "Blunt KS" "x"
kind blunt_ks keystone
perk keen blades 1 1 1 "Keen" "x"
kind keen passive
effect keen dmg 0.1
)";
struct SkillsLoadoutTest : ::testing::Test { void SetUp() override { ASSERT_TRUE(Skills_LoadText(kTestLoadouts)); } };
}

TEST_F(SkillsLoadoutTest, SlotCandidatesSitUnderTheirOwnLoadout) { // (#3379)
    SkillState s;
    s.ranks["duellist"] = 1; s.ranks["reaver"] = 1; s.ranks["vein"] = 1;
    EXPECT_EQ(Skills_SlotCandidates(s, "blades", Loadout::Combat), (std::vector<std::string>{ "duellist", "reaver" }));
    EXPECT_TRUE(Skills_SlotCandidates(s, "blades", Loadout::Work).empty()) << "a combat keystone is never a Work candidate";
    EXPECT_EQ(Skills_SlotCandidates(s, "mining", Loadout::Work), (std::vector<std::string>{ "vein" }));
    EXPECT_TRUE(Skills_SlotCandidates(s, "mining", Loadout::Combat).empty());
    ASSERT_TRUE(Skills_Slot(s, "duellist"));
    EXPECT_EQ(Skills_SlotCandidates(s, "blades", Loadout::Combat), (std::vector<std::string>{ "reaver" }));
    s.ranks.erase("reaver");
    EXPECT_TRUE(Skills_SlotCandidates(s, "blades", Loadout::Combat).empty()) << "not learnt";
}

TEST(SkillsText, InfinitePerksShowRankAndBonusNotACap) { // (#3379)
    ASSERT_TRUE(Skills_LoadText(R"(
skill blades "Blades" combat
perk keen blades 1 1 3 "Keen" "x"
perk inf blades 6 1 1 "Inf" "x"
kind inf infinite
effect inf blade_dmg 0.15
perk infw blades 6 2 1 "InfW" "x"
kind infw infinite
effect infw wear -0.15
)"));
    EXPECT_EQ(Skills_RankText(*Skills_FindPerk("keen"), 2), "rank 2/3");
    EXPECT_EQ(Skills_RankText(*Skills_FindPerk("inf"), 0), "rank 0  +0.0%");
    EXPECT_EQ(Skills_RankText(*Skills_FindPerk("inf"), 10), "rank 10  +3.9%");
    EXPECT_EQ(Skills_RankText(*Skills_FindPerk("infw"), 10), "rank 10  -3.9%");
    EXPECT_EQ(Skills_CostText(*Skills_FindPerk("keen")), "1 point a rank, 3 ranks");
    EXPECT_EQ(Skills_CostText(*Skills_FindPerk("inf")), "1 point a rank, no rank cap");
    EXPECT_EQ(Skills_CostText(*Skills_FindPerk("infw")), "2 points a rank, no rank cap");
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
}

TEST(SkillsText, NodeHeightFitsTheWholeDescription) { // (#3379) tiles grew from a fixed 5 font heights, which clipped a third line
    const float fh = 20.0f, line = 0.85f * fh;
    EXPECT_FLOAT_EQ(Skills_NodeHeight(fh, line), 100.0f) << "short text: the old height";
    for (int lines = 1; lines <= 6; ++lines) {
        const float h = Skills_NodeHeight(fh, lines * line);
        const float room = h - (0.4f + 0.8f * 1.15f) * fh - (0.4f + 1.25f) * fh; // the clip bottom less the text's top, as gameui draws
        EXPECT_GE(room + 1e-3f, lines * line) << lines << " lines";
    }
}

TEST(SkillsText, FooterStateAndRankNeverOverlap) { // (#3379) "locked" was cut to "loc" by the rank text
    const float fh = 20.0f, inner = 150.0f;
    for (float statusW : { 0.0f, 40.0f, 80.0f, 140.0f }) {
        for (float rankW : { 30.0f, 60.0f, 110.0f }) {
            const SkillsFooter f = Skills_Footer(fh, inner, statusW, rankW);
            EXPECT_FLOAT_EQ(f.rankX + rankW, inner) << "right-aligned";
            if (f.rows == 1) EXPECT_LT(statusW, f.rankX) << statusW << " " << rankW;
            else EXPECT_GE(f.statusUp, 0.8f * fh) << "a whole text line above the rank";
        }
    }
    EXPECT_EQ(Skills_Footer(fh, inner, 40.0f, 60.0f).rows, 1);
    EXPECT_EQ(Skills_Footer(fh, inner, 80.0f, 110.0f).rows, 2);
    EXPECT_NEAR(Skills_NodeHeight(fh, 80.0f, 2) - Skills_NodeHeight(fh, 80.0f, 1), 0.8f * 1.15f * fh, 1e-3f) << "the second row has its own room";
}

TEST_F(SkillsLoadoutTest, SlotCountsAndRules) {
    SkillState s;
    EXPECT_EQ(Skills_SlotCount(s, Loadout::Combat), 2);
    EXPECT_EQ(Skills_SlotCount(s, Loadout::Work), 2);
    s.xp["blades"] = XpToReach(99);
    EXPECT_EQ(Skills_SlotCount(s, Loadout::Combat), 3);
    EXPECT_EQ(Skills_SlotCount(s, Loadout::Work), 2);

    s.ranks["duellist"] = 1;
    EXPECT_TRUE(Skills_Slot(s, "duellist"));
    EXPECT_TRUE(Skills_IsSlotted(s, "duellist"));
    EXPECT_NEAR(Skills_Stat(s, "duel_stat"), 1.5, 1e-9);
    EXPECT_TRUE(Skills_Unslot(s, "duellist"));
    EXPECT_FALSE(Skills_IsSlotted(s, "duellist"));
    EXPECT_NEAR(Skills_Stat(s, "duel_stat"), 1.0, 1e-9);

    s.ranks["reaver"] = 1;
    EXPECT_EQ(Skills_CanSlot(s, "reaver"), "");
    EXPECT_TRUE(Skills_Slot(s, "duellist"));
    EXPECT_EQ(Skills_CanSlot(s, "reaver"), "Another blades keystone is slotted");
    EXPECT_TRUE(Skills_Unslot(s, "duellist"));
    EXPECT_EQ(Skills_CanSlot(s, "reaver"), "");
    EXPECT_TRUE(Skills_Slot(s, "reaver"));
    s.ranks["reaver"] = 0;
    EXPECT_EQ(Skills_CanSlot(s, "reaver"), "Not learnt");
    EXPECT_EQ(Skills_CanSlot(s, "keen"), "Only keystones can be slotted");

    SkillState s2;
    s2.ranks["duellist"] = 1; s2.ranks["longbow"] = 1; s2.ranks["vein"] = 1;
    EXPECT_TRUE(Skills_Slot(s2, "duellist"));
    EXPECT_TRUE(Skills_Slot(s2, "longbow"));
    EXPECT_EQ(Skills_CanSlot(s2, "vein"), "");
    EXPECT_TRUE(Skills_Slot(s2, "vein"));

    SkillState s3;
    s3.ranks["duellist"] = 1; s3.ranks["longbow"] = 1; s3.ranks["blunt_ks"] = 1;
    EXPECT_TRUE(Skills_Slot(s3, "duellist"));
    EXPECT_TRUE(Skills_Slot(s3, "longbow"));
    EXPECT_EQ(Skills_CanSlot(s3, "blunt_ks"), "No free slot");

    Skills_Respec(s3, "blades");
    EXPECT_FALSE(Skills_IsSlotted(s3, "duellist"));
    EXPECT_TRUE(Skills_IsSlotted(s3, "longbow"));
}

TEST_F(SkillsLoadoutTest, FlagIsTrueOnlyWhileASlottedKeystoneCarriesIt) { // (#3433)
    ASSERT_TRUE(Skills_LoadText(R"(
skill blades "Blades" combat
perk drawback blades 4 1 1 "Drawback" "x"
kind drawback keystone
effect drawback no_parry 1
)"));
    SkillState s;
    EXPECT_FALSE(Skills_Flag(s, "no_parry")); // not learnt
    s.ranks["drawback"] = 1;
    EXPECT_FALSE(Skills_Flag(s, "no_parry")); // learnt, not slotted
    ASSERT_TRUE(Skills_Slot(s, "drawback"));
    EXPECT_TRUE(Skills_Flag(s, "no_parry")); // a slotted keystone carries it
    EXPECT_FALSE(Skills_Flag(s, "no_block")); // another flag: the keystone does not carry it
    EXPECT_TRUE(Skills_Unslot(s, "drawback"));
    EXPECT_FALSE(Skills_Flag(s, "no_parry"));
}

TEST_F(SkillsLoadoutTest, BadSlotsAreDroppedAfterALoad) {
    SkillState s;
    s.ranks["duellist"] = 1; s.ranks["reaver"] = 1; s.ranks["longbow"] = 1; s.ranks["blunt_ks"] = 1; s.ranks["keen"] = 1; // vein 0
    ASSERT_TRUE(Skills_LoadLine(s, "keystone_slot combat duellist"));
    ASSERT_TRUE(Skills_LoadLine(s, "keystone_slot combat reaver"));
    ASSERT_TRUE(Skills_LoadLine(s, "keystone_slot combat keen"));
    ASSERT_TRUE(Skills_LoadLine(s, "keystone_slot combat nope"));
    ASSERT_TRUE(Skills_LoadLine(s, "keystone_slot combat duellist"));
    ASSERT_TRUE(Skills_LoadLine(s, "keystone_slot combat longbow"));
    ASSERT_TRUE(Skills_LoadLine(s, "keystone_slot combat blunt_ks"));
    ASSERT_TRUE(Skills_LoadLine(s, "keystone_slot work vein"));
    ASSERT_TRUE(Skills_LoadLine(s, "keystone_slot work longbow"));
    Skills_ValidateSlots(s);
    // reaver: same family as duellist; keen: not a keystone; nope: unknown; the second duellist: a duplicate;
    // blunt_ks: over the 2 combat slots. Work: vein not learnt; longbow already kept and the wrong loadout.
    EXPECT_EQ(s.slotted[0], (std::vector<std::string>{ "duellist", "longbow" }));
    EXPECT_TRUE(s.slotted[1].empty());

    SkillState good; // a valid state comes back unchanged
    good.ranks["duellist"] = 1; good.ranks["longbow"] = 1; good.ranks["vein"] = 1;
    good.slotted[0] = { "duellist", "longbow" };
    good.slotted[1] = { "vein" };
    Skills_ValidateSlots(good);
    EXPECT_EQ(good.slotted[0], (std::vector<std::string>{ "duellist", "longbow" }));
    EXPECT_EQ(good.slotted[1], (std::vector<std::string>{ "vein" }));
}

namespace {
const char* kTestSlotNet = R"(
skill blades "Blades" combat
skill mining "Mining"
perk duellist blades 1 1 1 "Duellist" "x"
kind duellist keystone
perk reaver blades 1 1 1 "Reaver" "y"
kind reaver keystone
perk keen blades 1 1 3 "Keen" "z"
)";
struct SkillsSlotNetTest : ::testing::Test { void SetUp() override { ASSERT_TRUE(Skills_LoadText(kTestSlotNet)); } };
}

TEST_F(SkillsSlotNetTest, SwapBlockedAtUsesTheRange) { // (#3377) the swap range, given the distance in metres
    EXPECT_FALSE(Skills_SwapBlockedAt(-1.0).empty()) << "negative: no camp, bed or bench nearby";
    EXPECT_TRUE(Skills_SwapBlockedAt(2.0).empty());
    EXPECT_TRUE(Skills_SwapBlockedAt(kSkillSwapRange).empty()) << "the range itself still counts";
    EXPECT_FALSE(Skills_SwapBlockedAt(kSkillSwapRange + 0.1).empty());
}

TEST_F(SkillsSlotNetTest, ApplySlotRules) {
    SkillState s;
    s.ranks["duellist"] = 1; s.ranks["keen"] = 2;
    std::string why;
    EXPECT_FALSE(Skills_ApplySlot(s, "duellist", true, 6.0, &why));
    EXPECT_EQ(why, Skills_SwapBlockedAt(6.0));
    EXPECT_FALSE(Skills_IsSlotted(s, "duellist")) << "too far from a camp, bed or bench: nothing slotted";
    EXPECT_TRUE(Skills_ApplySlot(s, "duellist", true, 3.0));
    EXPECT_TRUE(Skills_IsSlotted(s, "duellist"));
    EXPECT_FALSE(Skills_ApplySlot(s, "keen", true, 3.0, &why));
    EXPECT_FALSE(Skills_IsSlotted(s, "keen")) << "not a keystone";
    EXPECT_FALSE(Skills_ApplySlot(s, "reaver", true, 3.0, &why));
    EXPECT_EQ(why, "Not learnt");
    EXPECT_FALSE(Skills_ApplySlot(s, "duellist", false, 6.0));
    EXPECT_TRUE(Skills_IsSlotted(s, "duellist")) << "too far: it stays slotted";
    EXPECT_TRUE(Skills_ApplySlot(s, "duellist", false, 3.0));
    EXPECT_FALSE(Skills_IsSlotted(s, "duellist"));
    EXPECT_FALSE(Skills_ApplySlot(s, "duellist", false, 3.0, &why));
    EXPECT_EQ(why, "Not slotted");
}

TEST(SkillsMigration, OldSkillsPourIntoTheNewOne) {
    ASSERT_TRUE(Skills_LoadText(R"(
skill excavation "Excavation"
perk quick_pick excavation 1 1 3 "Quick Pick" "x"
perk wide_scoop excavation 2 2 2 "Wide Scoop" "x"
legacy_skill mining excavation
legacy_skill digging excavation
legacy_perk old_scoop wide_scoop
)"));
    SkillState s;
    ASSERT_TRUE(Skills_LoadLine(s, "skill_xp mining 2478.5"));
    ASSERT_TRUE(Skills_LoadLine(s, "skill_xp digging 12.25"));
    ASSERT_TRUE(Skills_LoadLine(s, "perk quick_pick 2"));
    ASSERT_TRUE(Skills_LoadLine(s, "perk old_scoop 1"));
    EXPECT_NEAR(s.xp["excavation"], 2490.75, 1e-3) << "both old skills' XP pours into the new one";
    EXPECT_EQ(s.xp.count("mining"), 0u);
    EXPECT_EQ(s.xp.count("digging"), 0u);
    EXPECT_EQ(s.ranks["quick_pick"], 2) << "an id that maps nowhere loads as it is";
    EXPECT_EQ(s.ranks["wide_scoop"], 1);
    EXPECT_EQ(s.ranks.count("old_scoop"), 0u);
}

TEST(SkillsMigration, LegacyLineNeedsTheNewIdDefined) {
    EXPECT_TRUE(Skills_LoadText("skill excavation \"Excavation\"\nlegacy_skill mining excavation\n"));
    EXPECT_FALSE(Skills_LoadText("skill digging \"Digging\"\nlegacy_skill mining excavation\n")) << "excavation is not defined";
    EXPECT_FALSE(Skills_LoadText("skill digging \"Digging\"\nlegacy_perk old_scoop wide_scoop\n")) << "wide_scoop is not defined";
}

#include "terraintool.h"
#include "voxel.h"
TEST(TerrainToolPerks, StrokeScaleFollowsTheMaterialAndTool) { // (#1043) shared by the local stroke and the server's check
    const auto stat = [](const char* n) {
        const std::string s = n;
        return s == "rock_radius" ? 1.2f : s == "rock_speed" ? 1.3f : s == "ore_speed" ? 1.1f : s == "soil_speed" ? 1.4f : s == "soil_radius" ? 1.5f : 1.0f;
    };
    const DigPerkScale ore = TerrainTool_DigPerkScale(true, (int)VoxelMaterial::Ore, stat);
    EXPECT_FLOAT_EQ(ore.radius, 1.2f);
    EXPECT_NEAR(ore.rate, 1.43f, 1e-5f);
    const DigPerkScale handsOnRock = TerrainTool_DigPerkScale(false, (int)VoxelMaterial::Granite, stat);
    EXPECT_FLOAT_EQ(handsOnRock.radius, 1.0f) << "Mining's perks need a pick";
    EXPECT_FLOAT_EQ(handsOnRock.rate, 1.0f);
    const DigPerkScale soil = TerrainTool_DigPerkScale(true, (int)VoxelMaterial::Regolith, stat);
    EXPECT_FLOAT_EQ(soil.radius, 1.5f);
    EXPECT_FLOAT_EQ(soil.rate, 1.4f);
    EXPECT_FLOAT_EQ(TerrainTool_DigPerkScale(true, (int)VoxelMaterial::Ore, nullptr).rate, 1.0f) << "no stats: no perks";
    DigYield y;
    y.items["granite"] = 1.0f; y.items["dirt"] = 1.0f;
    TerrainTool_ScaleYield(y, 2.0f, 1.5f);
    EXPECT_FLOAT_EQ(y.items["granite"], 1.5f);
    EXPECT_FLOAT_EQ(y.items["dirt"], 1.0f);
}

TEST(SkillsCombat, CreatureTierBands) {
    EXPECT_EQ(Skills_CreatureTier(6.0f), 1);
    EXPECT_EQ(Skills_CreatureTier(15.0f), 1);
    EXPECT_EQ(Skills_CreatureTier(20.0f), 2);
    EXPECT_EQ(Skills_CreatureTier(40.0f), 3);
    EXPECT_EQ(Skills_CreatureTier(60.0f), 4);
    EXPECT_EQ(Skills_CreatureTier(200.0f), 5);
}

TEST(SkillsCombat, DamageTierBands) {
    EXPECT_EQ(Skills_DamageTier(8.0f), 1);
    EXPECT_EQ(Skills_DamageTier(10.0f), 2);
    EXPECT_EQ(Skills_DamageTier(20.0f), 3);
    EXPECT_EQ(Skills_DamageTier(30.0f), 4);
    EXPECT_EQ(Skills_DamageTier(80.0f), 5);
}

TEST(SkillsCombat, WeaponTierBands) {
    EXPECT_EQ(Skills_WeaponTier(4.0f), 1);
    EXPECT_EQ(Skills_WeaponTier(9.0f), 3);
    EXPECT_EQ(Skills_WeaponTier(12.0f), 4);
    EXPECT_EQ(Skills_WeaponTier(30.0f), 5);
}

TEST(SkillsCombat, XpScale) {
    EXPECT_DOUBLE_EQ(Skills_CombatXpScale(1, 0), 1.0);
    EXPECT_NEAR(Skills_CombatXpScale(3, 3), 3.24, 1e-9);
    EXPECT_NEAR(Skills_CombatXpScale(3, 3, true), 9.72, 1e-9);
    EXPECT_DOUBLE_EQ(Skills_CombatXpScale(1, 4), 0.1);
    EXPECT_DOUBLE_EQ(Skills_CombatXpScale(2, 4), 1.8) << "exactly 2 below is not capped";
    EXPECT_DOUBLE_EQ(Skills_CombatXpScale(1, 0), 1.0) << "gear 0 never capped";
}

TEST(SkillsCombat, WeaponSkill) {
    EXPECT_EQ(Skills_WeaponSkill("weapon_sword"), "blades");
    EXPECT_EQ(Skills_WeaponSkill("weapon_greatsword"), "blades");
    EXPECT_EQ(Skills_WeaponSkill("stone_axe"), "blades");
    EXPECT_EQ(Skills_WeaponSkill("weapon_mace"), "blunt");
    EXPECT_EQ(Skills_WeaponSkill("weapon_maul"), "blunt");
    EXPECT_EQ(Skills_WeaponSkill("weapon_spear"), "polearms");
    EXPECT_EQ(Skills_WeaponSkill("weapon_knife"), "knives_unarmed");
    EXPECT_EQ(Skills_WeaponSkill(""), "knives_unarmed");
    EXPECT_EQ(Skills_WeaponSkill("tool_pickaxe"), "");
}

TEST(SkillsCombat, RangedSkillMapping) {
    EXPECT_EQ(Skills_LauncherSkill((int)LauncherClass::Thrown), "thrown");
    EXPECT_EQ(Skills_LauncherSkill((int)LauncherClass::Sling), "thrown");
    EXPECT_EQ(Skills_LauncherSkill((int)LauncherClass::Bow), "bows");
    EXPECT_EQ(Skills_LauncherSkill((int)LauncherClass::Crossbow), "bows");
    EXPECT_EQ(Skills_LauncherSkill((int)LauncherClass::Firearm), "firearms");
    EXPECT_EQ(Skills_LauncherSkill((int)LauncherClass::Energy), "");
    EXPECT_EQ(Skills_LauncherSkill((int)LauncherClass::Turret), "");
    EXPECT_EQ(Skills_LauncherSkill((int)LauncherClass::Cast), "");

    EXPECT_EQ(Skills_RangedSkill("weapon_bow"), "bows");
    EXPECT_EQ(Skills_RangedSkill("weapon_sling"), "thrown");
    EXPECT_EQ(Skills_RangedSkill("throwing_stone"), "thrown");
    EXPECT_EQ(Skills_RangedSkill("weapon_spear"), "thrown");
    EXPECT_EQ(Skills_RangedSkill("weapon_sword"), "");
    EXPECT_EQ(Skills_RangedSkill(""), "");
}

TEST(SkillsCombatData, RangedEventsAndStats) {
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));

    SkillState s;
    Skills_Event(s, "hit_bows", 1.8);
    EXPECT_NEAR(s.xp["bows"], 7.2, 1e-9);
    Skills_Event(s, "kill_bows", 1.0);
    EXPECT_NEAR(s.xp["bows"], 13.2, 1e-9);
    Skills_Event(s, "hit_firearms", 1.0);
    EXPECT_NEAR(s.xp["firearms"], 4.0, 1e-9);
    Skills_Event(s, "hit_thrown", 1.0);
    EXPECT_NEAR(s.xp["thrown"], 4.0, 1e-9);
    Skills_Event(s, "kill_thrown", 1.0);
    EXPECT_NEAR(s.xp["thrown"], 10.0, 1e-9);
    EXPECT_EQ(s.xp.count("blades"), 0u);

    s.ranks["steady_aim"] = 5;
    EXPECT_NEAR(Skills_Stat(s, "bows_damage"), 1.10, 1e-9);

    s.ranks["quick_draw"] = 5;
    s.ranks["quiver_discipline"] = 10;
    EXPECT_NEAR(Skills_Stat(s, "bows_draw"), 1.0 + 0.15 + 0.20, 1e-9);

    s.ranks["strong_arm"] = 10;
    s.ranks["precision_toss"] = 9;
    EXPECT_NEAR(Skills_Stat(s, "thrown_damage"), 1.38, 1e-9);

    s.ranks["ball_weight"] = 5;
    EXPECT_NEAR(Skills_Stat(s, "firearms_poise"), 1.20, 1e-9);

    EXPECT_DOUBLE_EQ(Skills_Stat(s, "blunt_damage"), 1.0);
}

TEST(SkillsData, AbilityDefsParseFromTable) { // (#3433) slice B: ability_def lines land in the table
    ASSERT_TRUE(Skills_LoadText("skill blades \"Blades\" combat\nability_def whirlwind blades 30 8.0 spin 1.2 1.8\n"));
    ASSERT_EQ(Skills_Abilities().size(), 1u);
    const AbilityDef& d = Skills_Abilities()[0];
    EXPECT_EQ(d.id, "whirlwind");
    EXPECT_EQ(d.family, "blades");
    EXPECT_EQ(d.kind, "spin");
    EXPECT_FLOAT_EQ(d.stamina, 30.0f);
    EXPECT_DOUBLE_EQ(d.cooldown, 8.0);
    ASSERT_EQ(d.params.size(), 2u);
    EXPECT_DOUBLE_EQ(d.params[0], 1.2);
    EXPECT_DOUBLE_EQ(d.params[1], 1.8);
    EXPECT_NE(Skills_FindAbility("whirlwind"), nullptr);
    EXPECT_EQ(Skills_FindAbility("nope"), nullptr);
    EXPECT_FALSE(Skills_LoadText("ability_def whirlwind blades")) << "a short ability_def is not ok";
    // Reload the real table so later tests never see the swap.
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    EXPECT_NE(Skills_FindAbility("seismic_slam"), nullptr);
    EXPECT_NE(Skills_FindAbility("leap"), nullptr);
}

TEST(SkillsBind, BindsRoundTripAndValidate) { // (#3433) slice B: ability_bind save/load and validate
    const char* tbl = R"(
skill blades "Blades" combat
perk whirlwind_ks blades 1 1 1 "Whirlwind" "An ability"
kind whirlwind_ks ability
ability whirlwind_ks whirlwind
family whirlwind_ks blades
ability_def whirlwind blades 30 8.0 spin 1.2 1.8
skill blunt "Blunt" combat
perk blunt_ks blunt 1 1 1 "Blunt KS" "Blunt keystone"
kind blunt_ks keystone
)";
    ASSERT_TRUE(Skills_LoadText(tbl));

    SkillState s;
    s.ranks["whirlwind_ks"] = 1;
    EXPECT_EQ(Skills_CanBind(s, "blades", "whirlwind_ks"), "");
    EXPECT_TRUE(Skills_BindAbility(s, "blades", "whirlwind_ks"));
    ASSERT_NE(Skills_BoundAbility(s, "blades"), nullptr);
    EXPECT_EQ(*Skills_BoundAbility(s, "blades"), "whirlwind_ks");

    std::string saved = Skills_SaveText(s);
    EXPECT_NE(saved.find("ability_bind blades whirlwind_ks"), std::string::npos);

    SkillState s2;
    EXPECT_TRUE(Skills_LoadLine(s2, "ability_bind blades whirlwind_ks"));
    ASSERT_NE(Skills_BoundAbility(s2, "blades"), nullptr);
    EXPECT_EQ(*Skills_BoundAbility(s2, "blades"), "whirlwind_ks");

    // Refusals
    SkillState s3;
    s3.ranks["whirlwind_ks"] = 1;
    EXPECT_FALSE(Skills_BindAbility(s3, "blunt", "whirlwind_ks")) << "wrong family";
    SkillState s4;
    EXPECT_FALSE(Skills_BindAbility(s4, "blades", "whirlwind_ks")) << "not learnt";
    SkillState s5;
    s5.ranks["blunt_ks"] = 1;
    EXPECT_FALSE(Skills_BindAbility(s5, "blunt", "blunt_ks")) << "passive/keystone not an ability";

    // Stale: reload table without the perk lines; ValidateSlots drops the bind
    ASSERT_TRUE(Skills_LoadText(R"(
skill blades "Blades" combat
skill blunt "Blunt" combat
)"));
    SkillState s6;
    s6.abilityBind["blades"] = "whirlwind_ks";
    Skills_ValidateSlots(s6);
    EXPECT_EQ(Skills_BoundAbility(s6, "blades"), nullptr) << "stale bind dropped";

    // Reload the real table so later tests never see the swap
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
}

TEST(Skills, HusbandryPaysXpAndItsPerksSaveByName) { // (#3361)
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    SkillState s;
    Skills_Event(s, "animal_feed", 1.0);
    Skills_Event(s, "animal_product", 1.0);
    EXPECT_NEAR(s.xp["husbandry"], 8.0 * WorldLengthFactor(), 1e-9);
    SkillState t;
    ASSERT_TRUE(Skills_LoadLine(t, "perk kind_hand 3"));
    ASSERT_TRUE(Skills_LoadLine(t, "perk broody 1"));
    ASSERT_TRUE(Skills_LoadLine(t, "perk careful_hands 3"));
    ASSERT_TRUE(Skills_LoadLine(t, "perk good_keeper 1"));
    EXPECT_NEAR(Skills_Stat(t, "breed_speed"), 1.55, 1e-9);
    EXPECT_NEAR(Skills_Stat(t, "animal_yield"), 1.55, 1e-9);
}
#endif
