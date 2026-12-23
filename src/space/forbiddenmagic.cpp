#include "forbiddenmagic.h"

#include <algorithm>
#include <map>

#include "animals.h"
#include "burden.h"
#include "factionmemory.h"
#include "magicsight.h"
#include "survival.h"
#include "world.h"

namespace {
constexpr float kTaintMax = 100.0f;
constexpr float kTaintDecayPerSec = 100.0f / 1800.0f; // a full bar fades in 30 sim minutes
constexpr float kMarkedAt = 1.0f, kTaintedAt = 30.0f, kCondemnedAt = 70.0f;
constexpr float kBurdenMulMax = 0.5f; // +50% mana strain at full taint
constexpr float kTaintPerRing = 10.0f; // GUESS (#3799) taint per ring
constexpr float kCautionSeconds = 20.0f; // GUESS (#3799) witness flee seconds

// (#3799) Each faction's memory of players, by index into Factions(). Belongs to the loaded world.
std::map<int, FactionMemory>& Memories() {
    static std::map<int, FactionMemory> memories;
    static const bool hooked = (World_AddUnloadHook([] { ForbiddenMagic_ForgetFactions(); }), true);
    (void)hooked;
    return memories;
}
}

FactionMemory* ForbiddenMagic_FactionMemoryOf(int factionIdx) {
    const auto it = Memories().find(factionIdx);
    return it == Memories().end() ? nullptr : &it->second;
}

void ForbiddenMagic_ForgetFactions() {
    Memories().clear();
}

void Forbidden_Record(ForbiddenState& s, float severity) {
    if (severity <= 0.0f) return;
    s.taint = std::min(kTaintMax, s.taint + severity);
}

void Forbidden_Tick(ForbiddenState& s, float dt) {
    if (dt <= 0.0f) return;
    s.taint = std::max(0.0f, s.taint - kTaintDecayPerSec * dt);
}

float Forbidden_BurdenMul(const ForbiddenState& s) {
    return 1.0f + kBurdenMulMax * (s.taint / kTaintMax);
}

ForbiddenCosts Forbidden_Costs(int rings) {
    ForbiddenCosts c;
    if (rings <= 0) return c;
    c.strain = 10.0f * (float)rings; // GUESS (#3799): strain per forbidden ring
    c.burden = 4.0f * (float)rings;  // GUESS (#3799): burden per forbidden ring
    return c;
}

ForbiddenLevel Forbidden_Level(const ForbiddenState& s) {
    if (s.taint >= kCondemnedAt) return ForbiddenLevel::Condemned;
    if (s.taint >= kTaintedAt) return ForbiddenLevel::Tainted;
    if (s.taint >= kMarkedAt) return ForbiddenLevel::Marked;
    return ForbiddenLevel::None;
}

const char* Forbidden_LevelName(ForbiddenLevel l) {
    switch (l) {
        case ForbiddenLevel::None: return "None";
        case ForbiddenLevel::Marked: return "Marked";
        case ForbiddenLevel::Tainted: return "Tainted";
        case ForbiddenLevel::Condemned: return "Condemned";
    }
    return "";
}

void ForbiddenMagic_Report(Scene& world, MagicPlayerState& caster, float& health, const ForbiddenCastEvent& ev, bool localQuest) {
    const ForbiddenCosts costs = Forbidden_Costs(ev.rings);
    const float mul = Forbidden_BurdenMul(caster.forbidden); // taint before the record
    Forbidden_Record(caster.forbidden, kTaintPerRing * (float)ev.rings);
    if (localQuest) QuestBook_Count("forbidden_cast", 1);
    if (Strain_Add(caster, costs.strain * mul)) health = Burden_BacklashHealth(health, 100.0f); // (#5633)
    Burden_Add(caster, costs.burden * mul);
    std::vector<int> factions; // one record per faction, however many of its creatures saw it
    for (const uint64_t id : ev.witnessCreatures) {
        Animals_BumpCaution(world, id, kCautionSeconds);
        const int f = Animals_FactionOf(id);
        if (f >= 0 && std::find(factions.begin(), factions.end(), f) == factions.end()) factions.push_back(f);
    }
    for (const int f : factions) FactionMemory_RecordForbidden(Memories()[f], ev.casterId, ev.day);
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "unit_helpers.h"

TEST(ForbiddenMagic, RecordRaisesAndClamps) {
    ForbiddenState s;
    Forbidden_Record(s, 5.0f);
    EXPECT_FLOAT_EQ(s.taint, 5.0f);
    Forbidden_Record(s, 200.0f);
    EXPECT_FLOAT_EQ(s.taint, 100.0f);
    Forbidden_Record(s, -1.0f);
    EXPECT_FLOAT_EQ(s.taint, 100.0f);
}

TEST(ForbiddenMagic, TickDecaysSlowly) {
    ForbiddenState s;
    s.taint = 100.0f;
    Forbidden_Tick(s, 1800.0f);
    EXPECT_NEAR(s.taint, 0.0f, 0.001f);
    s.taint = 100.0f;
    Forbidden_Tick(s, -5.0f);
    EXPECT_FLOAT_EQ(s.taint, 100.0f);
    s.taint = 60.0f;
    const float before = s.taint;
    Forbidden_Tick(s, 60.0f);
    EXPECT_NEAR(s.taint, before - 60.0f * kTaintDecayPerSec, 0.001f);
    EXPECT_GT(s.taint, 0.0f);
}

TEST(ForbiddenMagic, LevelsAtThresholds) {
    ForbiddenState s;
    s.taint = 0.0f;
    EXPECT_EQ(Forbidden_Level(s), ForbiddenLevel::None);
    s.taint = 0.9f;
    EXPECT_EQ(Forbidden_Level(s), ForbiddenLevel::None);
    s.taint = 1.0f;
    EXPECT_EQ(Forbidden_Level(s), ForbiddenLevel::Marked);
    s.taint = 29.9f;
    EXPECT_EQ(Forbidden_Level(s), ForbiddenLevel::Marked);
    s.taint = 30.0f;
    EXPECT_EQ(Forbidden_Level(s), ForbiddenLevel::Tainted);
    s.taint = 69.9f;
    EXPECT_EQ(Forbidden_Level(s), ForbiddenLevel::Tainted);
    s.taint = 70.0f;
    EXPECT_EQ(Forbidden_Level(s), ForbiddenLevel::Condemned);
    s.taint = 100.0f;
    EXPECT_EQ(Forbidden_Level(s), ForbiddenLevel::Condemned);
    EXPECT_STREQ(Forbidden_LevelName(ForbiddenLevel::None), "None");
    EXPECT_STREQ(Forbidden_LevelName(ForbiddenLevel::Marked), "Marked");
    EXPECT_STREQ(Forbidden_LevelName(ForbiddenLevel::Tainted), "Tainted");
    EXPECT_STREQ(Forbidden_LevelName(ForbiddenLevel::Condemned), "Condemned");
}

TEST(ForbiddenMagic, BurdenMultiplierIsMonotonic) {
    ForbiddenState s;
    s.taint = 0.0f;
    EXPECT_FLOAT_EQ(Forbidden_BurdenMul(s), 1.0f);
    s.taint = 100.0f;
    EXPECT_FLOAT_EQ(Forbidden_BurdenMul(s), 1.5f);
    s.taint = 30.0f;
    const float mul30 = Forbidden_BurdenMul(s);
    s.taint = 10.0f;
    const float mul10 = Forbidden_BurdenMul(s);
    s.taint = 0.0f;
    const float mul0 = Forbidden_BurdenMul(s);
    EXPECT_GT(mul30, mul10);
    EXPECT_GT(mul10, mul0);
}

TEST(ForbiddenMagic, EventDefaultsAndCostsScaleWithRings) {
    ForbiddenCastEvent ev;
    EXPECT_EQ(ev.casterId, 0u);
    EXPECT_EQ(ev.day, 0);
    EXPECT_EQ(ev.rings, 1);
    EXPECT_TRUE(ev.witnessCreatures.empty());
    const ForbiddenCosts c1 = Forbidden_Costs(1);
    EXPECT_FLOAT_EQ(c1.strain, 10.0f);
    EXPECT_FLOAT_EQ(c1.burden, 4.0f);
    const ForbiddenCosts c3 = Forbidden_Costs(3);
    EXPECT_FLOAT_EQ(c3.strain, 30.0f);
    EXPECT_FLOAT_EQ(c3.burden, 12.0f);
    const ForbiddenCosts c0 = Forbidden_Costs(0);
    EXPECT_FLOAT_EQ(c0.strain, 0.0f);
    EXPECT_FLOAT_EQ(c0.burden, 0.0f);
    const ForbiddenCosts cneg = Forbidden_Costs(-2);
    EXPECT_FLOAT_EQ(cneg.strain, 0.0f);
    EXPECT_FLOAT_EQ(cneg.burden, 0.0f);
}

TEST(ForbiddenMagic, ReportTaintsAndWitnessFlee) {
    const double q0 = QuestBook_CountOf("forbidden_cast");
    MagicPlayerState caster; caster.forbidden.taint = 20.0f;
    float health = 100.0f;
    ForbiddenCastEvent ev; ev.rings = 2;
    ForbiddenMagic_Report(UnitTest::FieldOnlyScene(), caster, health, ev);
    EXPECT_FLOAT_EQ(caster.forbidden.taint, 40.0f);
    EXPECT_DOUBLE_EQ(QuestBook_CountOf("forbidden_cast"), q0 + 1.0);
    EXPECT_FLOAT_EQ(caster.strain, 22.0f);
    EXPECT_FLOAT_EQ(caster.burden, 8.8f);
    // witness: add thornback net id 8901 via the animal save test's tmpfile pattern in animals.cpp:
    // lines "animal thornback earth 1 2 3 0 20 1 0 0 0" + "animal_id 8901" read into Animals_LoadLine.
    FILE* f = UnitTest::ScratchFile();
    ASSERT_NE(f, nullptr);
    fprintf(f, "animal thornback earth 1 2 3 0 20 1 0 0 0\nanimal_id 8901\n");
    fflush(f);
    rewind(f);
    Animals_Reset();
    char tok[64];
    while (fscanf(f, " %63s", tok) == 1) Animals_LoadLine(tok, f);
    fclose(f);
    
    MagicPlayerState caster2;
    ForbiddenCastEvent ev2; ev2.rings = 1; ev2.witnessCreatures = { 8901 };
    ForbiddenMagic_Report(UnitTest::FieldOnlyScene(), caster2, health, ev2);
    EXPECT_FLOAT_EQ(Animals_FleeTimerOf(8901), 20.0f);
    ASSERT_TRUE(Animals_Despawn(8901));
    ForbiddenMagic_ForgetFactions();
    QuestBook_Reset();
}

TEST(ForbiddenMagic, BacklashFromForbiddenStrainHurtsTheCaster) {
    MagicPlayerState caster; caster.strain = 95.0f; caster.pool = 40.0f;
    float health = 100.0f;
    ForbiddenCastEvent ev; // 1 ring: 10 strain, past the backlash point
    ForbiddenMagic_Report(UnitTest::FieldOnlyScene(), caster, health, ev);
    EXPECT_FLOAT_EQ(health, Burden_BacklashHealth(100.0f, 100.0f));
    EXPECT_FLOAT_EQ(caster.pool, 0.0f);
    EXPECT_FLOAT_EQ(caster.strain, 50.0f) << "every backlash resets the strain to half";
    QuestBook_Reset();
}

TEST(ForbiddenMagic, WitnessFactionsRememberTheCasterOncePerCast) {
    ForbiddenMagic_ForgetFactions();
    Animals_Reset();
    FILE* f = UnitTest::ScratchFile();
    ASSERT_NE(f, nullptr);
    fprintf(f, "animal thornback earth 1 2 3 0 20 1 0 0 0\nanimal_id 8901\n"
               "animal thornback earth 2 2 3 0 20 1 0 0 0\nanimal_id 8902\n");
    fflush(f);
    rewind(f);
    char tok[64];
    while (fscanf(f, " %63s", tok) == 1) Animals_LoadLine(tok, f);
    fclose(f);
    const int faction = Animals_FactionOf(8901);
    ASSERT_GE(faction, 0);
    EXPECT_EQ(Animals_FactionOf(8902), faction);
    EXPECT_EQ(Animals_FactionOf(1), -1);

    MagicPlayerState caster;
    float health = 100.0f;
    ForbiddenCastEvent ev; ev.casterId = 7; ev.day = 12; ev.witnessCreatures = { 1 }; // no such animal
    ForbiddenMagic_Report(UnitTest::FieldOnlyScene(), caster, health, ev);
    EXPECT_EQ(ForbiddenMagic_FactionMemoryOf(faction), nullptr);
    ev.witnessCreatures = { 8901, 8902 };
    ForbiddenMagic_Report(UnitTest::FieldOnlyScene(), caster, health, ev);
    FactionMemory* m = ForbiddenMagic_FactionMemoryOf(faction);
    ASSERT_NE(m, nullptr);
    PlayerMemory* p = FactionMemory_Find(*m, 7);
    ASSERT_NE(p, nullptr);
    EXPECT_EQ(p->forbiddenCasts, 1);
    EXPECT_EQ(p->lastForbiddenDay, 12);

    ForbiddenMagic_ForgetFactions();
    EXPECT_EQ(ForbiddenMagic_FactionMemoryOf(faction), nullptr);
    Animals_Reset();
    QuestBook_Reset();
}
#endif
