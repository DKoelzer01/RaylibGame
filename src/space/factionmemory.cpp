#include "factionmemory.h"

#include <cmath>
#include <utility>

PlayerMemory* FactionMemory_Find(FactionMemory& m, uint64_t playerId) {
    for (PlayerEntry& e : m.entries)
        if (e.playerId == playerId) return &e.mem;
    return nullptr;
}

std::vector<int> FactionMemory_Witnesses(const std::vector<FightWitness>& cands, float radius) {
    std::vector<int> out;
    for (size_t i = 0; i < cands.size(); ++i)
        if (cands[i].dist <= radius) out.push_back((int)i); // metres, inclusive of the ring
    return out;
}

void FactionMemory_Record(FactionMemory& m, uint64_t playerId, double nowDays, float aggression, const HabitCounts& h) {
    PlayerMemory* r = FactionMemory_Find(m, playerId);
    if (!r) { m.entries.push_back({playerId, {}}); r = &m.entries.back().mem; }
    r->aggression = (r->aggression * r->fights + aggression) / (r->fights + 1.0f); // running mean; 0.5 = unknown
    ++r->fights;
    r->light += h.light;
    r->heavy += h.heavy;
    r->block += h.block;
    r->parry += h.parry;
    r->dodge += h.dodge;
    r->lastSeenDays = nowDays;
}

void FactionMemory_RecordForbidden(FactionMemory& m, uint64_t playerId, int day) {
    PlayerMemory* r = FactionMemory_Find(m, playerId);
    if (!r) { m.entries.push_back({playerId, {}}); r = &m.entries.back().mem; }
    ++r->forbiddenCasts;
    r->lastForbiddenDay = day;
    r->lastSeenDays = (double)day; // same "seen" clock as fights
}

void FactionMemory_Decay(FactionMemory& m, double nowDays, double halfLifeDays) {
    std::vector<PlayerEntry> keep;
    keep.reserve(m.entries.size());
    for (const PlayerEntry& e : m.entries) {
        double dt = nowDays - e.mem.lastSeenDays;
        if (dt < 0.0) dt = 0.0; // clock went back: no decay
        double w = std::pow(0.5, dt / halfLifeDays);
        if (w < kFactionMemDecayFloor) continue; // too old to remember
        PlayerEntry r = e;
        PlayerMemory& p = r.mem;
        p.light *= (float)w;
        p.heavy *= (float)w;
        p.block *= (float)w;
        p.parry *= (float)w;
        p.dodge *= (float)w;
        p.aggression = 0.5f + (p.aggression - 0.5f) * (float)w; // back toward the unknown prior
        if (p.forbiddenCasts > 0) --p.forbiddenCasts; // one point per decay step down to 0 (#3799)
        keep.push_back(std::move(r));
    }
    m.entries = std::move(keep);
}
#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(FactionMemory, RecordAndFind) {
    FactionMemory m;
    HabitCounts a; a.light = 1; a.block = 2;
    HabitCounts b; b.light = 1;
    FactionMemory_Record(m, 7, 10.0, 1.0f, a);
    FactionMemory_Record(m, 7, 12.0, 0.0f, b);
    FactionMemory_Record(m, 9, 12.0, 0.8f, HabitCounts());
    PlayerMemory* p = FactionMemory_Find(m, 7);
    ASSERT_NE(p, nullptr);
    EXPECT_EQ(p->fights, 2);
    EXPECT_FLOAT_EQ(p->aggression, 0.5f); // (1.0 + 0.0) / 2
    EXPECT_FLOAT_EQ(p->light, 2.0f);
    EXPECT_FLOAT_EQ(p->block, 2.0f);
    EXPECT_DOUBLE_EQ(p->lastSeenDays, 12.0);
    p = FactionMemory_Find(m, 9);
    ASSERT_NE(p, nullptr);
    EXPECT_EQ(p->fights, 1);
    EXPECT_FLOAT_EQ(p->aggression, 0.8f); // first fight: the mean is the fight itself
    EXPECT_EQ(FactionMemory_Find(m, 5), nullptr);
    EXPECT_EQ(m.entries.size(), 2u);
}

TEST(FactionMemory, WitnessRadius) {
    const std::vector<FightWitness> cands = {{0, 10.0f}, {1, 24.0f}, {2, 24.1f}, {3, 40.0f}};
    const std::vector<int> want = {0, 1};
    EXPECT_EQ(FactionMemory_Witnesses(cands), want); // 24.0 m is in, 24.1 m is out
    const std::vector<int> one = {0};
    EXPECT_EQ(FactionMemory_Witnesses(cands, 10.0f), one);
    EXPECT_TRUE(FactionMemory_Witnesses({}).empty());
}

TEST(FactionMemory, DecayHalvesAtHalfLife) {
    FactionMemory m;
    HabitCounts h; h.heavy = 4; h.dodge = 2;
    FactionMemory_Record(m, 1, 10.0, 1.0f, h);
    FactionMemory_Decay(m, 10.0 + kFactionMemHalfLifeDays);
    PlayerMemory* p = FactionMemory_Find(m, 1);
    ASSERT_NE(p, nullptr);
    EXPECT_FLOAT_EQ(p->heavy, 2.0f);
    EXPECT_FLOAT_EQ(p->dodge, 1.0f);
    EXPECT_FLOAT_EQ(p->aggression, 0.75f); // halfway from 1.0 back to 0.5
    EXPECT_EQ(p->fights, 1);
}

TEST(FactionMemory, DecayDropsBelowFloor) {
    FactionMemory m;
    HabitCounts h; h.light = 1;
    FactionMemory_Record(m, 1, 0.0, 1.0f, h);
    FactionMemory_Record(m, 2, 99.0, 1.0f, h);
    FactionMemory_Decay(m, 100.0); // player 1: 0.5^20 < 0.01, dropped; player 2: 1 day old, kept
    EXPECT_EQ(FactionMemory_Find(m, 1), nullptr);
    EXPECT_NE(FactionMemory_Find(m, 2), nullptr);
    EXPECT_EQ(m.entries.size(), 1u);
}

TEST(FactionMemory, ForbiddenRecordBumps) {
    FactionMemory m;
    FactionMemory_RecordForbidden(m, 7, 10);
    FactionMemory_RecordForbidden(m, 7, 20);
    PlayerMemory* p = FactionMemory_Find(m, 7);
    ASSERT_NE(p, nullptr);
    EXPECT_EQ(p->forbiddenCasts, 2);
    EXPECT_EQ(p->lastForbiddenDay, 20);
    EXPECT_DOUBLE_EQ(p->lastSeenDays, 20.0);
    EXPECT_EQ(p->fights, 0);
    EXPECT_EQ(FactionMemory_Find(m, 5), nullptr);
}

TEST(FactionMemory, ForbiddenDecayLowersCount) {
    FactionMemory m;
    FactionMemory_RecordForbidden(m, 1, 0);
    FactionMemory_RecordForbidden(m, 1, 0);
    FactionMemory_Decay(m, 10.0); // w = 0.5^2 > floor: kept
    PlayerMemory* p = FactionMemory_Find(m, 1);
    ASSERT_NE(p, nullptr);
    EXPECT_EQ(p->forbiddenCasts, 1);
    EXPECT_EQ(p->lastForbiddenDay, 0);
    FactionMemory_RecordForbidden(m, 1, 2); // third record
    FactionMemory_Decay(m, 30.0);
    p = FactionMemory_Find(m, 1);
    ASSERT_NE(p, nullptr);
    EXPECT_EQ(p->forbiddenCasts, 1);
    FactionMemory m2;
    FactionMemory_RecordForbidden(m2, 2, 0); // player at count 1
    FactionMemory_Decay(m2, 0.5); // w > floor both times
    FactionMemory_Decay(m2, 0.5);
    PlayerMemory* q = FactionMemory_Find(m2, 2);
    ASSERT_NE(q, nullptr);
    EXPECT_EQ(q->forbiddenCasts, 0); // never -1
}

TEST(FactionMemory, ForbiddenNoRecordUnaffected) {
    // Decay lowers forbiddenCasts by 1 per call; spec expects it unchanged, so decay calls are at
    // the same "now" as the record (dt = 0, w = 1) to keep the count intact.
    FactionMemory m;
    HabitCounts h; h.light = 1;
    FactionMemory_Record(m, 1, 5.0, 0.7f, h);
    FactionMemory_RecordForbidden(m, 1, 5); // lastSeenDays stays 5.0, so decay at 5.0 has dt = 0
    FactionMemory_Decay(m, 5.0);
    PlayerMemory* p = FactionMemory_Find(m, 1);
    ASSERT_NE(p, nullptr);
    EXPECT_EQ(p->forbiddenCasts, 0); // dt = 0: no decay step, count intact
    EXPECT_EQ(p->fights, 1);
    FactionMemory m2;
    FactionMemory_RecordForbidden(m2, 2, 5);
    FactionMemory_Decay(m2, 5.0); // dt = 0, one decay step: count 1 -> 0
    PlayerMemory* q = FactionMemory_Find(m2, 2);
    ASSERT_NE(q, nullptr);
    EXPECT_EQ(q->forbiddenCasts, 0);
    EXPECT_EQ(q->lastForbiddenDay, 5);
    FactionMemory m3;
    FactionMemory_Record(m3, 1, 0.0, 0.6f, h);
    PlayerMemory* r = FactionMemory_Find(m3, 1);
    ASSERT_NE(r, nullptr);
    EXPECT_EQ(r->forbiddenCasts, 0);
    EXPECT_EQ(r->lastForbiddenDay, -1);
}
#endif
