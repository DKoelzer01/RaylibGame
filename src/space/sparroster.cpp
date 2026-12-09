// (#3246) The sparring-bot roster: see sparroster.h.
#include "sparroster.h"
#include "animals.h"
#include "melee.h"
#include "defense.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

namespace {
const char* const kStyleNames[(int)SparStyle::Count] = { "spammer", "turtle", "heavy", "dodger", "kiter", "counter" };
const char* const kTierNames[(int)SparTier::Count] = { "novice", "mid", "competent", "expert" };
const char* const kKitNames[(int)SparKit::Count] = { "sword_shield", "spear", "two_hander", "unarmed" };

// The styles each draw set may pick from, in enum order (set 2: every style, kAll).
const SparStyle kTrain[] = { SparStyle::Spammer, SparStyle::Turtle, SparStyle::Heavy, SparStyle::Dodger };
const SparStyle kHeld[] = { SparStyle::Kiter, SparStyle::Counter };
const SparStyle kAll[] = { SparStyle::Spammer, SparStyle::Turtle, SparStyle::Heavy,
                           SparStyle::Dodger, SparStyle::Kiter, SparStyle::Counter };

// (#3246) One tier's policy as written. Reaction, timing error, guard odds, stamina floor, turning and vision are
// the human-like numbers (GUESS); swingPerSec rises with skill (novice < mid < competent < expert, values GUESS,
// #3251 review) and is the calibration lever for the Scavenger gym bands (D2, #3089); re-tune when the creature
// weights change.
struct TierRow { float reactMin, reactMax, timingErr, pDodge, pBlock, swingPerSec, staminaFloor, turnRate, visionDeg; };
const TierRow kTiers[(int)SparTier::Count] = {
    { 0.45f, 0.85f, 0.20f, 0.05f, 0.15f, 0.35f, 0.0f, 2.4f,  90.0f }, // novice: slow, mistimed, barely guards, swings rarely (GUESS 0.35/s)
    { 0.35f, 0.65f, 0.15f, 0.10f, 0.25f, 0.65f, 15.0f, 3.2f, 100.0f }, // mid: tuned so 3 Scavengers with the thrower win about 30% (mean of the 4 training styles, sword and shield, seed 7)
    { 0.30f, 0.55f, 0.12f, 0.10f, 0.30f, 0.85f, 25.0f, 3.5f, 100.0f }, // competent: swing rate raised from 0.45 to 0.85 so the rates rise with skill (GUESS: the old 0.45 was tuned to the old weights, #3251 review); the lone-Scavenger band numbers need a re-tune
    { 0.15f, 0.30f, 0.03f, 0.30f, 0.50f, 2.0f, 30.0f, 5.5f, 120.0f }, // expert: the old full-strength bot (level 1.0), quicker senses
};

// One style's change over the tier row, applied in this order; the kit's rule and the odds' 1.0 cap come last
// (SparRoster_Policy).
struct StyleRow {
    float swingMul = 1.0f, pDodgeMul = 1.0f, pBlockMul = 1.0f;
    float pBlockSet = -1.0f, pDodgeSet = -1.0f; // <0: no rule
    float heavyOdds = 0.0f, spacing = 0.0f, counterBoost = 1.0f;
};
const StyleRow kStyles[(int)SparStyle::Count] = {
    { 1.6f, 1.0f, 0.5f },                                    // Spammer: swings often, guards little
    { 0.6f, 0.5f, -1.0f, 0.9f },                             // Turtle: a wall behind the shield, swings rarely
    { 0.5f, 1.0f, 1.0f, -1.0f, -1.0f, 0.7f },                // Heavy: slow, most swings held into a heavy
    { 1.0f, 2.2f, 0.4f },                                    // Dodger: it answers by not being there
    { 1.0f, 1.5f, 0.6f, -1.0f, -1.0f, 0.0f, 0.85f },         // Kiter: keeps its distance and out-dodges
    { 0.35f, 1.0f, 1.0f, -1.0f, -1.0f, 0.0f, 0.0f, 6.0f },   // Counter: waits, then answers fast (counterBoost)
};
}

const char* SparStyle_Name(SparStyle s) {
    const int i = (int)s;
    return (i >= 0 && i < (int)SparStyle::Count) ? kStyleNames[i] : "";
}
const char* SparTier_Name(SparTier t) {
    const int i = (int)t;
    return (i >= 0 && i < (int)SparTier::Count) ? kTierNames[i] : "";
}
const char* SparKit_Name(SparKit k) {
    const int i = (int)k;
    return (i >= 0 && i < (int)SparKit::Count) ? kKitNames[i] : "";
}

bool SparStyle_HeldOut(SparStyle s) { return s == SparStyle::Kiter || s == SparStyle::Counter; }

uint8_t SparRoster_ParseTiers(const char* list) {
    if (list == nullptr) return 0;
    std::string s(list);
    for (auto& c : s) c = (char)std::tolower((unsigned char)c); // the CLI and the save are not case-sensitive
    // The comma-separated tokens, blanks dropped: each names one tier, "all" names every tier, and a name it does not
    // know gives no roster at all.
    std::vector<std::string> tok;
    size_t at = 0;
    while (at <= s.size()) {
        const size_t to = s.find(',', at);
        const size_t end = to == std::string::npos ? s.size() : to;
        size_t last = end;
        while (last > at && (s[last - 1] == ' ' || s[last - 1] == '\t' || s[last - 1] == '\r' || s[last - 1] == '\n')) --last;
        if (last > at) tok.push_back(s.substr(at, last - at));
        if (to == std::string::npos) break;
        at = to + 1;
    }
    if (tok.empty()) return 0;
    uint8_t bits = 0;
    for (const std::string& name : tok) {
        if (name == "all") {
            for (int t = 0; t < (int)SparTier::Count; ++t) bits |= (uint8_t)(1u << t);
            continue;
        }
        bool known = false;
        for (int t = 0; t < (int)SparTier::Count; ++t) if (name == kTierNames[t]) { bits |= (uint8_t)(1u << t); known = true; }
        if (!known) return 0; // an unknown name: no roster rather than a half-read list
    }
    return bits;
}

SparRosterEntry SparRoster_Draw(uint32_t seed, uint8_t tiers, int set) {
    // Integer math only, in a fixed order: the same seed, tiers and set give the same cell (the gym replays it).
    uint32_t h = seed * 2654435761u ^ ((uint32_t)tiers << 8) ^ ((uint32_t)set << 20);
    h ^= h >> 15;
    h *= 2246822519u;
    h ^= h >> 13;

    // The styles this set draws from, in enum order: set 0 the training ones, set 1 the held-out ones, set 2 every style.
    const SparStyle* const styles = set == 1 ? kHeld : kAll;
    const int n = set == 1 ? (int)(sizeof(kHeld) / sizeof(kHeld[0])) : (set == 2 ? (int)SparStyle::Count : (int)(sizeof(kTrain) / sizeof(kTrain[0])));

    // The tiers asked for, lowest first; none asked for: the Competent middle of the roster.
    int bits[(int)SparTier::Count], k = 0;
    for (int t = 0; t < (int)SparTier::Count; ++t) if (tiers & (1u << t)) bits[k++] = t;
    if (k == 0) { bits[0] = (int)SparTier::Competent; k = 1; }

    SparRosterEntry e;
    e.style = styles[(h % (uint32_t)n)];
    e.tier = (SparTier)bits[(h >> 8) % (uint32_t)k];
    e.kit = (SparKit)((h >> 16) % 4u);
    return e;
}

// The cell's policy: the tier row, then the style, then the kit, then the run's own noise.
SparPolicy SparRoster_Policy(const SparRosterEntry& e, uint32_t jitterSeed) {
    const TierRow& row = kTiers[std::clamp((int)e.tier, 0, (int)SparTier::Count - 1)];
    SparPolicy p;
    p.reactMin = row.reactMin; p.reactMax = row.reactMax; p.timingErr = row.timingErr;
    p.pDodge = row.pDodge; p.pBlock = row.pBlock; p.swingPerSec = row.swingPerSec;
    p.staminaFloor = row.staminaFloor; p.turnRate = row.turnRate; p.visionDeg = row.visionDeg;
    // leadMin, leadMax and faces stay as SparPolicy's defaults: the roster does not touch the swing's lead.

    const StyleRow& st = kStyles[std::clamp((int)e.style, 0, (int)SparStyle::Count - 1)];
    if (st.pBlockSet >= 0.0f) p.pBlock = st.pBlockSet; else p.pBlock *= st.pBlockMul;
    if (st.pDodgeSet >= 0.0f) p.pDodge = st.pDodgeSet; else p.pDodge *= st.pDodgeMul;
    p.swingPerSec *= st.swingMul;
    p.heavyOdds = st.heavyOdds; p.spacing = st.spacing; p.counterBoost = st.counterBoost;

    // A kit with no shield (all but the sword and shield) cannot block: what the guard would have stopped it dodges instead.
    if (e.kit != SparKit::SwordShield) {
        p.pDodge = std::min(0.9f, p.pDodge + p.pBlock);
        p.pBlock = 0.0f;
    }
    // It answers with one thing only: the two odds share the answer, scaled down when they ask for more than all of it.
    const float sum = p.pDodge + p.pBlock;
    if (sum > 1.0f) { const float k = 1.0f / sum; p.pDodge *= k; p.pBlock *= k; }

    // The run's own noise (jitterSeed 0: the table as written): +-15% on the times and the swing rate.
    if (jitterSeed != 0u) {
        uint32_t rng = jitterSeed | 1u;
        auto roll = [&rng]() { return 0.85f + 0.30f * Move_Rand01(rng); };
        p.reactMin *= roll(); p.reactMax *= roll(); p.timingErr *= roll(); p.swingPerSec *= roll();
        p.reactMax = std::max(p.reactMin, p.reactMax); // the window keeps its order whatever the rolls did
    }
    return p;
}

// The cell's gear: the kit's weapon class, the shield only with the sword, and the damage.
void SparRoster_Equip(SparBot& b, const SparRosterEntry& e, float baseDamage) {
    switch (e.kit) {
        case SparKit::Spear: b.weapon = Weapon_Spec(WeaponClass::Spear); break;
        case SparKit::TwoHander: b.weapon = Weapon_Spec(WeaponClass::TwoHanded); break;
        case SparKit::Unarmed: b.weapon = Weapon_Spec(WeaponClass::Tools); break;
        case SparKit::SwordShield: b.weapon = Weapon_Spec(WeaponClass::Sword); break;
        default: b.weapon = Weapon_Spec(WeaponClass::Sword); break;
    }
    // Only the sword and shield carries a shield: the other kits fight with two hands and a body.
    b.shield = e.kit == SparKit::SwordShield ? Shield_Of("wooden_shield") : nullptr;
    // Unarmed hits with its hands (Weapon_BaseDamage("", ""): the hands' own damage), the other kits with the fight's number.
    b.baseDamage = e.kit == SparKit::Unarmed ? Weapon_BaseDamage("", "") : baseDamage;
}

// (#3282) The kit tables.
bool Gym_KitHeldOut(const GymKit& k) {
    return k.weapon == WeaponClass::Mace && k.shield;
}

GymKit Gym_KitDraw(uint32_t seed, int mode) {
    // Integer math only, in a fixed order: the same seed and mode give the same kit (the gym replays it).
    uint32_t h = seed * 2654435761u ^ 0x9E3779B9u;
    h ^= h >> 15;
    h *= 2246822519u;
    h ^= h >> 13;

    const WeaponClass weapons[] = { WeaponClass::Knife, WeaponClass::Sword, WeaponClass::Axe, WeaponClass::Mace, WeaponClass::Spear, WeaponClass::TwoHanded };
    static const uint8_t kArmourSets[] = { 0, 0, 1, 2 }; // none, none, hide, bronze (the old 0,0,1,2 draw, now the data's sets)

    GymKit k;
    k.weapon = weapons[h % 6];
    k.shield = ((h >> 8) & 1) && k.weapon != WeaponClass::Spear && k.weapon != WeaponClass::TwoHanded;
    k.armourSet = kArmourSets[(h >> 12) & 3];
    if (k.armourSet > 0) {
        const std::vector<std::string> sets = Armour_Sets();
        if (k.armourSet <= sets.size()) k.armour = std::round(Armour_SetResist(sets[k.armourSet - 1]).armour * 100.0f) / 100.0f;
    }
    k.ranged = (uint8_t)((h >> 16) % 3);

    if (mode == 1) {
        if (Gym_KitHeldOut(k)) k.shield = false;
    } else if (mode == 2) {
        k.weapon = WeaponClass::Mace;
        k.shield = true;
    }

    return k;
}

std::string Gym_KitName(const GymKit& k) {
    const char* weaponNames[] = { "tools", "knife", "sword", "axe", "mace", "spear", "two_handed" };
    std::string name = weaponNames[(int)k.weapon];
    if (k.shield) name += "+shield";
    name += "+a" + std::to_string((int)k.armour);
    if (k.ranged == 1) name += "+sling";
    else if (k.ranged == 2) name += "+bow";
    return name;
}

void Gym_KitEquip(SparBot& b, const GymKit& k, float baseDamage) {
    b.weapon = Weapon_Spec(k.weapon);
    b.shield = k.shield ? Shield_Of("wooden_shield") : nullptr;
    b.resist.armour = k.armour;
    if (k.armourSet > 0) {
        const std::vector<std::string> sets = Armour_Sets();
        if (k.armourSet <= sets.size()) b.resist = Armour_SetResist(sets[k.armourSet - 1]);
    }
    b.baseDamage = baseDamage;

    if (!k.shield) {
        b.pol.pDodge = std::min(0.9f, b.pol.pDodge + b.pol.pBlock);
        b.pol.pBlock = 0.0f;
    } else if (b.pol.pBlock <= 0.0f) {
        b.pol.pBlock = std::min(0.25f, 1.0f - b.pol.pDodge);
    }
}

SparCell SparRoster_RunCell(const SparRosterEntry& e, const std::string& creature, int group, int fights, uint32_t seed) {
    SparCell cell;
    cell.e = e;
    const CreatureSpec* c = Creature_Spec(creature);
    if (!c || fights <= 0) return cell;

    // Resolve creature stats from the species data as Gym_RunAll does.
    float h, w, ru;
    if (!Animals_SpeciesStats(creature, h, w, ru)) return cell;

    GymConfig cfg;
    cfg.creature = creature;
    cfg.seed = seed;
    cfg.fights = fights;
    cfg.creatureHealth = h;
    cfg.walk = w;
    cfg.run = ru;
    cfg.group = group;
    cfg.rosterTiers = (uint8_t)(1u << (int)e.tier);
    cfg.rosterFixed = &e;

    int creatureWins = 0, botWins = 0;
    double secondsSum = 0.0, pressureSum = 0.0, swingsSum = 0.0;
    long moveTotals[(int)MoveKind::Count] = { 0 };

    for (int i = 0; i < fights; ++i) {
        const uint32_t fightSeed = seed * 2654435761u + (uint32_t)i * 40503u + 1u;
        const GymFight f = Gym_RunFight(*c, cfg, fightSeed);

        if (f.winner == 2) ++creatureWins;
        else if (f.winner == 1) ++botWins;

        secondsSum += f.seconds;
        const float botHp = std::clamp(f.botHealth, 0.0f, 100.0f);
        pressureSum += (100.0 - (double)botHp) / 100.0;
        swingsSum += (double)f.botSwings;

        for (int m = 0; m < (int)MoveKind::Count; ++m) moveTotals[m] += f.moves[m];
    }

    cell.fights = fights;
    cell.creatureWin = (double)creatureWins / fights;
    cell.botWin = (double)botWins / fights;
    cell.pressure = pressureSum / fights;
    cell.meanSeconds = secondsSum / fights;
    cell.swingsPerSec = swingsSum / std::max(1.0, secondsSum);

    long moveSum = 0;
    for (int m = 0; m < (int)MoveKind::Count; ++m) moveSum += moveTotals[m];
    if (moveSum > 0) {
        for (int m = 0; m < (int)MoveKind::Count; ++m) cell.moveMix[m] = (double)moveTotals[m] / moveSum;
    }

    return cell;
}

int SparRoster_Report(const std::string& creature, int group, int fights, uint32_t seed, uint8_t tiers, int set, FILE* out) {
    const CreatureSpec* c = Creature_Spec(creature);
    if (!c) return 1;

    // The styles this set covers, in enum order (set 0 training, 1 held-out, 2 all).
    const SparStyle* styles = (set == 1) ? kHeld : kAll;
    const int nStyles = (set == 1) ? (int)(sizeof(kHeld) / sizeof(kHeld[0]))
                                   : (set == 2 ? (int)SparStyle::Count : (int)(sizeof(kTrain) / sizeof(kTrain[0])));

    // The tiers asked for, lowest first; none asked for: Competent only.
    int tierBits[(int)SparTier::Count], nTiers = 0;
    for (int t = 0; t < (int)SparTier::Count; ++t) if (tiers & (1u << t)) tierBits[nTiers++] = t;
    if (nTiers == 0) { tierBits[0] = (int)SparTier::Competent; nTiers = 1; }

    // Run every cell.
    std::vector<std::vector<SparCell>> cells(nStyles, std::vector<SparCell>(nTiers * (int)SparKit::Count));
    for (int si = 0; si < nStyles; ++si) {
        for (int ti = 0; ti < nTiers; ++ti) {
            for (int k = 0; k < (int)SparKit::Count; ++k) {
                SparRosterEntry e;
                e.style = styles[si];
                e.tier = (SparTier)tierBits[ti];
                e.kit = (SparKit)k;
                cells[si][ti * (int)SparKit::Count + k] = SparRoster_RunCell(e, creature, group, fights, seed);
            }
        }
    }

    auto printRow = [&](const char* prefix, const char* styleName, const char* tierName, const char* kitName, const SparCell& cell) {
        fprintf(out, "%s %s %s %s n=%d creature_win=%.3f bot_win=%.3f pressure=%.3f secs=%.2f mix(",
            prefix, styleName, tierName, kitName, cell.fights, cell.creatureWin, cell.botWin, cell.pressure, cell.meanSeconds);
        for (int m = 0; m < (int)MoveKind::Count; ++m) {
            if (m > 0) fprintf(out, "/");
            fprintf(out, "%.3f", cell.moveMix[m]);
        }
        fprintf(out, ")\n");
    };

    // Per-cell lines.
    for (int si = 0; si < nStyles; ++si) {
        for (int ti = 0; ti < nTiers; ++ti) {
            for (int k = 0; k < (int)SparKit::Count; ++k) {
                printRow("roster:", SparStyle_Name(styles[si]), SparTier_Name((SparTier)tierBits[ti]), SparKit_Name((SparKit)k),
                    cells[si][ti * (int)SparKit::Count + k]);
            }
        }
    }

    // Per-tier means.
    for (int ti = 0; ti < nTiers; ++ti) {
        SparCell mean;
        mean.fights = 0;
        for (int si = 0; si < nStyles; ++si) {
            for (int k = 0; k < (int)SparKit::Count; ++k) {
                const SparCell& c = cells[si][ti * (int)SparKit::Count + k];
                mean.creatureWin += c.creatureWin;
                mean.botWin += c.botWin;
                mean.pressure += c.pressure;
                mean.meanSeconds += c.meanSeconds;
                mean.swingsPerSec += c.swingsPerSec;
                for (int m = 0; m < (int)MoveKind::Count; ++m) mean.moveMix[m] += c.moveMix[m];
                mean.fights += c.fights;
            }
        }
        const double n = (double)(nStyles * (int)SparKit::Count);
        mean.creatureWin /= n;
        mean.botWin /= n;
        mean.pressure /= n;
        mean.meanSeconds /= n;
        mean.swingsPerSec /= n;
        for (int m = 0; m < (int)MoveKind::Count; ++m) mean.moveMix[m] /= n;
        printRow("roster-tier:", "-", SparTier_Name((SparTier)tierBits[ti]), "-", mean);
    }

    // Per-style means.
    for (int si = 0; si < nStyles; ++si) {
        SparCell mean;
        mean.fights = 0;
        for (int ti = 0; ti < nTiers; ++ti) {
            for (int k = 0; k < (int)SparKit::Count; ++k) {
                const SparCell& c = cells[si][ti * (int)SparKit::Count + k];
                mean.creatureWin += c.creatureWin;
                mean.botWin += c.botWin;
                mean.pressure += c.pressure;
                mean.meanSeconds += c.meanSeconds;
                mean.swingsPerSec += c.swingsPerSec;
                for (int m = 0; m < (int)MoveKind::Count; ++m) mean.moveMix[m] += c.moveMix[m];
                mean.fights += c.fights;
            }
        }
        const double n = (double)(nTiers * (int)SparKit::Count);
        mean.creatureWin /= n;
        mean.botWin /= n;
        mean.pressure /= n;
        mean.meanSeconds /= n;
        mean.swingsPerSec /= n;
        for (int m = 0; m < (int)MoveKind::Count; ++m) mean.moveMix[m] /= n;
        printRow("roster-style:", SparStyle_Name(styles[si]), "-", "-", mean);
    }

    return 0;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <set>
#include <string>

TEST(SparRoster, NamesAndParse) {
    std::set<std::string> names;
    for (int i = 0; i < (int)SparStyle::Count; ++i) {
        const char* n = SparStyle_Name((SparStyle)i);
        ASSERT_NE(n, nullptr);
        ASSERT_GT(strlen(n), 0u);
        EXPECT_TRUE(names.insert(n).second) << n;
    }
    for (int i = 0; i < (int)SparTier::Count; ++i) {
        const char* n = SparTier_Name((SparTier)i);
        ASSERT_NE(n, nullptr);
        ASSERT_GT(strlen(n), 0u);
        EXPECT_TRUE(names.insert(n).second) << n;
    }
    for (int i = 0; i < (int)SparKit::Count; ++i) {
        const char* n = SparKit_Name((SparKit)i);
        ASSERT_NE(n, nullptr);
        ASSERT_GT(strlen(n), 0u);
        EXPECT_TRUE(names.insert(n).second) << n;
    }
    EXPECT_EQ(SparRoster_ParseTiers("all"), 15);
    EXPECT_EQ(SparRoster_ParseTiers("novice,mid"), 3);
    EXPECT_EQ(SparRoster_ParseTiers("expert"), 8);
    EXPECT_EQ(SparRoster_ParseTiers("bogus"), 0);
    int heldOut = 0;
    for (int i = 0; i < (int)SparStyle::Count; ++i) heldOut += SparStyle_HeldOut((SparStyle)i) ? 1 : 0;
    EXPECT_TRUE(SparStyle_HeldOut(SparStyle::Kiter));
    EXPECT_TRUE(SparStyle_HeldOut(SparStyle::Counter));
    EXPECT_EQ(heldOut, 2);
}

TEST(SparRoster, DrawIsDeterministicForASeed) {
    std::set<int> styles, tiers, kits;
    for (uint32_t seed = 1; seed <= 200; ++seed) {
        auto a = SparRoster_Draw(seed, 15, 2);
        auto b = SparRoster_Draw(seed, 15, 2);
        EXPECT_EQ((int)a.style, (int)b.style) << "seed " << seed;
        EXPECT_EQ((int)a.tier, (int)b.tier) << "seed " << seed;
        EXPECT_EQ((int)a.kit, (int)b.kit) << "seed " << seed;
        styles.insert((int)a.style);
        tiers.insert((int)a.tier);
        kits.insert((int)a.kit);
    }
    EXPECT_GE(styles.size(), 5u);
    EXPECT_EQ(tiers.size(), 4u);
    EXPECT_EQ(kits.size(), 4u);
}

TEST(SparRoster, HeldOutStylesNeverTrain) {
    bool set2HasHeldOut = false, set2HasTrain = false;
    for (uint32_t seed = 1; seed <= 5000; ++seed) {
        auto e0 = SparRoster_Draw(seed, 15, 0);
        EXPECT_FALSE(SparStyle_HeldOut(e0.style)) << "seed " << seed << " set 0";
        auto e1 = SparRoster_Draw(seed, 15, 1);
        EXPECT_TRUE(SparStyle_HeldOut(e1.style)) << "seed " << seed << " set 1";
        auto e2 = SparRoster_Draw(seed, 15, 2);
        if (SparStyle_HeldOut(e2.style)) set2HasHeldOut = true;
        else set2HasTrain = true;
    }
    EXPECT_TRUE(set2HasHeldOut);
    EXPECT_TRUE(set2HasTrain);
}

TEST(SparRoster, TierReactionTimeIsHonoured) {
    // reactMin strictly increases Expert < Competent < Mid < Novice
    float prev = -1e9f;
    for (int t = (int)SparTier::Expert; t >= 0; --t) {
        SparRosterEntry e; e.style = SparStyle::Turtle; e.tier = (SparTier)t; e.kit = SparKit::SwordShield;
        auto p = SparRoster_Policy(e, 0);
        EXPECT_GT(p.reactMin, prev) << "tier " << t;
        prev = p.reactMin;
    }

    // For each tier and style Turtle, kit SwordShield: check Spar_Think honours reactMin/reactMax
    for (int t = 0; t < (int)SparTier::Count; ++t) {
        SparRosterEntry e; e.style = SparStyle::Turtle; e.tier = (SparTier)t; e.kit = SparKit::SwordShield;
        auto p = SparRoster_Policy(e, 0);
        for (uint32_t rngSeed = 1; rngSeed <= 60; ++rngSeed) {
            SparBot b;
            b.pol = p;
            b.rng = rngSeed | 1u;
            b.pos = { 0.0f, 0.0f, 0.0f };
            SparSense s;
            s.windUpStarted = true;
            s.windUp = 1.0f;
            s.target = { 0.0f, 0.0f, 1.5f };
            s.dist = 1.5f;
            s.now = 10.0;
            Spar_Think(b, 10.0, 1.0f / 60.0f, s);
            double reaction = b.noticeAt - 10.0;
            EXPECT_GE(reaction, (double)p.reactMin - 1e-6) << "tier " << t << " rngSeed " << rngSeed;
            EXPECT_LE(reaction, (double)p.reactMax + 1e-6) << "tier " << t << " rngSeed " << rngSeed;
        }
    }
}

TEST(SparRoster, TierSwingRatesRiseWithSkill) {
    // swingPerSec strictly rises Novice < Mid < Competent < Expert (Dodger swingMul 1.0, so the tier row shows through)
    float rate[(int)SparTier::Count];
    for (int t = 0; t < (int)SparTier::Count; ++t) {
        SparRosterEntry e; e.style = SparStyle::Dodger; e.tier = (SparTier)t; e.kit = SparKit::SwordShield;
        rate[t] = SparRoster_Policy(e, 0).swingPerSec;
    }
    for (int i = 0; i + 1 < (int)SparTier::Count; ++i) EXPECT_LT(rate[i], rate[i + 1]) << "tiers " << i << "," << (i + 1);
}

TEST(SparRoster, EquipUsesTheGameWeapons) {
    // SwordShield
    {
        SparBot b;
        SparRosterEntry e; e.kit = SparKit::SwordShield;
        SparRoster_Equip(b, e, 9.0f);
        auto ws = Weapon_Spec(WeaponClass::Sword);
        EXPECT_FLOAT_EQ(b.weapon.reach, ws.reach);
        EXPECT_FLOAT_EQ(b.weapon.windUp, ws.windUp);
        EXPECT_NE(b.shield, nullptr);
        EXPECT_FLOAT_EQ(b.baseDamage, 9.0f);
    }
    // Spear
    {
        SparBot b;
        SparRosterEntry e; e.kit = SparKit::Spear;
        SparRoster_Equip(b, e, 9.0f);
        auto ws = Weapon_Spec(WeaponClass::Spear);
        EXPECT_FLOAT_EQ(b.weapon.reach, ws.reach);
        EXPECT_EQ(b.shield, nullptr);
        EXPECT_FLOAT_EQ(b.baseDamage, 9.0f);
    }
    // TwoHander
    {
        SparBot b;
        SparRosterEntry e; e.kit = SparKit::TwoHander;
        SparRoster_Equip(b, e, 9.0f);
        auto ws = Weapon_Spec(WeaponClass::TwoHanded);
        EXPECT_FLOAT_EQ(b.weapon.reach, ws.reach);
        EXPECT_TRUE(b.weapon.twoHanded);
        EXPECT_EQ(b.shield, nullptr);
        EXPECT_FLOAT_EQ(b.baseDamage, 9.0f);
    }
    // Unarmed
    {
        SparBot b;
        SparRosterEntry e; e.kit = SparKit::Unarmed;
        SparRoster_Equip(b, e, 9.0f);
        EXPECT_FLOAT_EQ(b.weapon.reach, Weapon_Spec(WeaponClass::Tools).reach);
        EXPECT_FLOAT_EQ(b.baseDamage, 2.0f);
        EXPECT_EQ(b.shield, nullptr);
    }
}

TEST(SparRoster, ShieldlessKitsDoNotBlock) {
    for (int s = 0; s < (int)SparStyle::Count; ++s) {
        for (int t = 0; t < (int)SparTier::Count; ++t) {
            // Spear kit
            SparRosterEntry e; e.style = (SparStyle)s; e.tier = (SparTier)t; e.kit = SparKit::Spear;
            auto p = SparRoster_Policy(e, 0);
            EXPECT_FLOAT_EQ(p.pBlock, 0.0f) << "style " << s << " tier " << t << " Spear";
            EXPECT_LE(p.pDodge + p.pBlock, 1.0001f) << "style " << s << " tier " << t << " Spear";

            // SwordShield kit
            e.kit = SparKit::SwordShield;
            auto p2 = SparRoster_Policy(e, 0);
            EXPECT_LE(p2.pDodge + p2.pBlock, 1.0001f) << "style " << s << " tier " << t << " SwordShield";
        }
    }
}

TEST(SparRoster, JitterIsSeededAndBounded) {
    // Same jitterSeed twice gives identical policy
    SparRosterEntry e; e.style = SparStyle::Spammer; e.tier = SparTier::Competent; e.kit = SparKit::SwordShield;
    auto p77a = SparRoster_Policy(e, 77);
    auto p77b = SparRoster_Policy(e, 77);
    EXPECT_FLOAT_EQ(p77a.reactMin, p77b.reactMin);
    EXPECT_FLOAT_EQ(p77a.swingPerSec, p77b.swingPerSec);

    // Differs from jitterSeed 0
    auto p0 = SparRoster_Policy(e, 0);
    EXPECT_NE(p77a.reactMin, p0.reactMin);

    // reactMin within 0.85..1.15 of the table value
    // Table value for Competent Spammer: tier row reactMin=0.22, style Spammer swingMul=1.6, pDodgeMul=1.0, pBlockMul=0.5
    // reactMin is not modified by style, so table reactMin = 0.22 (from tier row)
    const float tableReactMin = SparRoster_Policy({ SparStyle::Spammer, SparTier::Competent, SparKit::SwordShield }, 0).reactMin;
    EXPECT_GE(p77a.reactMin, tableReactMin * 0.85f) << "jitterSeed 77 reactMin too low";
    EXPECT_LE(p77a.reactMin, tableReactMin * 1.15f) << "jitterSeed 77 reactMin too high";
}

TEST(SparRoster, CellRunsAndReportPrints) {
    const SparRosterEntry e{ SparStyle::Spammer, SparTier::Competent, SparKit::SwordShield };
    const SparCell a = SparRoster_RunCell(e, "cave_scavenger", 1, 10, 3);
    const SparCell b = SparRoster_RunCell(e, "cave_scavenger", 1, 10, 3);
    EXPECT_EQ(a.fights, 10);
    EXPECT_EQ(b.fights, 10);
    EXPECT_DOUBLE_EQ(a.pressure, b.pressure);
    EXPECT_DOUBLE_EQ(a.creatureWin, b.creatureWin);
    EXPECT_LE(a.creatureWin + a.botWin, 1.0001);
    EXPECT_GE(a.pressure, 0.0);
    EXPECT_LE(a.pressure, 1.0);

    FILE* tmp = tmpfile();
    ASSERT_NE(tmp, nullptr);
    EXPECT_EQ(SparRoster_Report("cave_scavenger", 1, 2, 3, 4, 1, tmp), 0);
    fflush(tmp);
    rewind(tmp);
    int lines = 0;
    char buf[1024];
    while (fgets(buf, sizeof(buf), tmp)) ++lines;
    EXPECT_GE(lines, 8); // 2 held-out styles x 4 kits
    fclose(tmp);

    EXPECT_EQ(SparRoster_Report("unknown_creature", 1, 2, 3, 4, 1, nullptr), 1);
}

TEST(GymKit, DrawIsDeterministic) {
    for (uint32_t seed = 1; seed <= 200; ++seed) {
        for (int mode = 1; mode <= 3; ++mode) {
            auto a = Gym_KitDraw(seed, mode);
            auto b = Gym_KitDraw(seed, mode);
            EXPECT_EQ((int)a.weapon, (int)b.weapon) << "seed " << seed << " mode " << mode;
            EXPECT_EQ(a.shield, b.shield) << "seed " << seed << " mode " << mode;
            EXPECT_FLOAT_EQ(a.armour, b.armour) << "seed " << seed << " mode " << mode;
            EXPECT_EQ(a.ranged, b.ranged) << "seed " << seed << " mode " << mode;
        }
    }
}

TEST(GymKit, ArmourComesFromTheData) {
    ASSERT_TRUE(Armour_Load()); // other tests swap the table for their own rows
    for (uint32_t seed = 1; seed <= 500; ++seed) {
        for (int mode = 1; mode <= 3; ++mode) {
            const GymKit k = Gym_KitDraw(seed, mode);
            if (k.armourSet == 1) EXPECT_FLOAT_EQ(k.armour, 1.0f);
            else if (k.armourSet == 2) EXPECT_FLOAT_EQ(k.armour, 2.0f);
            else EXPECT_FLOAT_EQ(k.armour, 0.0f);
        }
    }
    SparBot b;
    Gym_KitEquip(b, GymKit{ WeaponClass::Sword, false, 2.0f, 0, 2 }, 9.0f);
    EXPECT_NEAR(b.resist.armour, 2.0f, 0.01f);
    EXPECT_NEAR(b.resist.r[(int)DamageType::Slash], 0.45f, 0.01f);
    EXPECT_NEAR(b.resist.r[(int)DamageType::Blunt], 0.20f, 0.01f);
}

TEST(GymKit, DrawArmourIsCapped) {
    ASSERT_TRUE(Armour_Load()); // other tests swap the table for their own rows
    int zero = 0, one = 0, two = 0;
    for (uint32_t seed = 1; seed <= 2000; ++seed) {
        for (int mode = 1; mode <= 3; ++mode) {
            auto k = Gym_KitDraw(seed, mode);
            EXPECT_TRUE(k.armour == 0.0f || k.armour == 1.0f || k.armour == 2.0f) << "seed " << seed << " mode " << mode;
            if (mode == 3) { if (k.armour == 0.0f) ++zero; else if (k.armour == 1.0f) ++one; else ++two; }
        }
    }
    EXPECT_GT(zero, one);
    EXPECT_GT(zero, two);
    EXPECT_GT(one, 0);
    EXPECT_GT(two, 0);
}

TEST(GymKit, TrainingNeverDrawsTheHeldOut) {
    for (uint32_t seed = 1; seed <= 2000; ++seed) {
        auto k1 = Gym_KitDraw(seed, 1);
        EXPECT_FALSE(Gym_KitHeldOut(k1)) << "seed " << seed << " mode 1";
        auto k2 = Gym_KitDraw(seed, 2);
        EXPECT_TRUE(Gym_KitHeldOut(k2)) << "seed " << seed << " mode 2";
    }
    std::set<int> weapons, rangeds;
    bool hasHeldOut = false;
    for (uint32_t seed = 1; seed <= 2000; ++seed) {
        auto k3 = Gym_KitDraw(seed, 3);
        weapons.insert((int)k3.weapon);
        rangeds.insert((int)k3.ranged);
        if (Gym_KitHeldOut(k3)) hasHeldOut = true;
    }
    EXPECT_EQ(weapons.size(), 6u);
    EXPECT_GE(rangeds.size(), 3u);
    EXPECT_TRUE(hasHeldOut);
}

TEST(GymKit, NameAndEquip) {
    EXPECT_EQ(Gym_KitName({ WeaponClass::Mace, true, 4.0f, 2 }), "mace+shield+a4+bow");
    EXPECT_EQ(Gym_KitName({ WeaponClass::Spear, false, 0.0f, 0 }), "spear+a0");

    SparBot b;
    b.pol.pBlock = 0.3f;
    b.pol.pDodge = 0.5f;
    GymKit k{ WeaponClass::Knife, false, 6.0f, 0 };
    Gym_KitEquip(b, k, 9.0f);
    EXPECT_FLOAT_EQ(b.weapon.reach, Weapon_Spec(WeaponClass::Knife).reach);
    EXPECT_EQ(b.shield, nullptr);
    EXPECT_FLOAT_EQ(b.resist.armour, 6.0f);
    EXPECT_FLOAT_EQ(b.pol.pBlock, 0.0f);
    EXPECT_GT(b.pol.pDodge, 0.5f);
}
#endif // RAYLIBGAME_UNIT_TESTS
