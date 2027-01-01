#include "menace.h"

#include <algorithm>
#include <cstdlib>

float Menace_Level(const Menace& m, double now) {
    return std::max(0.0f, m.level - MenaceTune::kDecay * (float)std::max(0.0, now - m.at));
}

void Menace_Noise(Menace& m, float loudness, double now) {
    if (loudness <= 0.0f || Menace_Withdrawing(m, now)) return;
    m.level = Menace_Level(m, now);
    m.at = now;
    float add = loudness;
    if (now - m.batchAt < MenaceTune::kBatch) add = std::max(0.0f, loudness - m.batchLoud);
    else { m.batchAt = now; m.batchLoud = 0.0f; }
    m.batchLoud = std::max(m.batchLoud, loudness);
    m.level += add * MenaceTune::kPerLoudness;
    if (m.level >= MenaceTune::kCap) { m.level = 0.0f; m.withdrawUntil = now + MenaceTune::kWithdrawFor; }
}

bool Menace_On() {
    static const bool on = !(getenv("RAYLIBGAME_MENACE") && getenv("RAYLIBGAME_MENACE")[0] == '0');
    return on;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "creatures.h"

TEST(Menace, NoiseRaisesAndQuietLowers) {
    Menace m;
    Menace_Noise(m, 2.0f, 10.0);
    EXPECT_FLOAT_EQ(Menace_Level(m, 10.0), 10.0f);
    EXPECT_FLOAT_EQ(Menace_Level(m, 12.0), 4.0f);
    EXPECT_FLOAT_EQ(Menace_Level(m, 100.0), 0.0f);
}

TEST(Menace, NewLoudnessValuesArePinned) {
    EXPECT_FLOAT_EQ(NoiseTune::kShot, 3.0f);
    EXPECT_FLOAT_EQ(NoiseTune::kExplosion, 4.0f);
    Menace m;
    Menace_Noise(m, NoiseTune::kShot, 10.0);
    EXPECT_FLOAT_EQ(Menace_Level(m, 10.0), 15.0f);
}

TEST(Menace, NoisesCloseTogetherCountOnce) {
    Menace m;
    Menace_Noise(m, 1.0f, 10.0);
    Menace_Noise(m, 1.0f, 10.0);
    Menace_Noise(m, 2.0f, 10.0); // the louder one tops the batch up
    EXPECT_FLOAT_EQ(Menace_Level(m, 10.0), 10.0f);
}

TEST(Menace, TheCapSendsThemHomeThenItStartsAgain) {
    Menace m;
    double t = 0.0;
    for (int i = 0; i < 40 && !Menace_Withdrawing(m, t); ++i) { t += 0.5; Menace_Noise(m, 2.0f, t); }
    ASSERT_TRUE(Menace_Withdrawing(m, t));
    EXPECT_LT(t, 8.0);
    Menace_Noise(m, 2.0f, t + 1.0); // ignored while they are away
    EXPECT_FLOAT_EQ(Menace_Level(m, t + 1.0), 0.0f);
    EXPECT_FALSE(Menace_Withdrawing(m, t + MenaceTune::kWithdrawFor + 0.1));
}

namespace {
BrainInput CaveInput(double now, float dist) {
    BrainInput in; in.now = now; in.cave = true; in.home = { 30.0f, 0.0f, 0.0f };
    Percept p; p.id = kPlayerSource; p.pos = { dist, 0.0f, 0.0f }; p.dist = dist; p.faction = Faction_Player(); p.seen = true;
    in.others.push_back(p);
    return in;
}
CreatureSpec CaveSpec() {
    CreatureSpec c;
    EXPECT_TRUE(Creatures_ParseLine("x | lurker | aggro=predator range=24 sight=30 damage=9 reach=1.5 windup=0.4 habitat=cave", c));
    c.factionIdx = Factions().find(c.faction); // the parse leaves it -1: neutral to everyone
    return c;
}
}

TEST(Menace, ACaveCreatureWarnsBeforeItAttacks) {
    const CreatureSpec c = CaveSpec();
    BrainState s;
    BrainOut o = Brain_Step(s, c, CaveInput(1.0, 1.0f), 0.1f);
    EXPECT_EQ(o.mood, Mood::Warn);
    EXPECT_TRUE(o.warnStarted);
    EXPECT_FALSE(o.windUpStarted);
    o = Brain_Step(s, c, CaveInput(2.0, 1.0f), 0.1f);
    EXPECT_EQ(o.mood, Mood::Warn);
    EXPECT_FALSE(o.warnStarted);
    o = Brain_Step(s, c, CaveInput(3.1, 1.0f), 0.1f);
    EXPECT_EQ(o.mood, Mood::Attack);
    EXPECT_TRUE(o.windUpStarted);
}

TEST(Menace, FarOffItClosesInAndAHitEndsTheWarning) {
    const CreatureSpec c = CaveSpec();
    BrainState s;
    EXPECT_EQ(Brain_Step(s, c, CaveInput(1.0, 11.0f), 0.1f).mood, Mood::Chase);
    BrainInput in = CaveInput(2.0, 1.0f);
    in.hurt = true; in.hurtBy = kPlayerSource;
    EXPECT_EQ(Brain_Step(s, c, in, 0.1f).mood, Mood::Attack);
}

TEST(Menace, OtherCreaturesDoNotWarn) {
    const CreatureSpec c = CaveSpec();
    BrainState s;
    BrainInput in = CaveInput(1.0, 1.0f);
    in.cave = false;
    EXPECT_EQ(Brain_Step(s, c, in, 0.1f).mood, Mood::Attack);
}

TEST(Menace, AtTheCapItGoesHomeAndFightsOnlyWhenHit) {
    const CreatureSpec c = CaveSpec();
    BrainState s;
    BrainInput in = CaveInput(1.0, 1.0f);
    in.withdraw = true;
    BrainOut o = Brain_Step(s, c, in, 0.1f);
    EXPECT_EQ(o.mood, Mood::Withdraw);
    EXPECT_TRUE(o.move);
    EXPECT_FLOAT_EQ(o.goal.x, 30.0f);
    in.self = in.home;
    EXPECT_FALSE(Brain_Step(s, c, in, 0.1f).move);
    in.hurt = true; in.hurtBy = kPlayerSource; in.now = 2.0;
    EXPECT_EQ(Brain_Step(s, c, in, 0.1f).mood, Mood::Attack);
    in.hurt = false; in.now = 8.0; // 5 s on, it leaves again
    EXPECT_EQ(Brain_Step(s, c, in, 0.1f).mood, Mood::Withdraw);
}

TEST(Menace, BackingOffKeepsTheWarningAndEachPlayerGetsOne) {
    const CreatureSpec c = CaveSpec();
    BrainState s;
    EXPECT_EQ(Brain_Step(s, c, CaveInput(1.0, 7.0f), 0.1f).mood, Mood::Warn);
    EXPECT_EQ(Brain_Step(s, c, CaveInput(2.0, 11.0f), 0.1f).mood, Mood::Warn); // past the warn range: no charge yet
    EXPECT_EQ(Brain_Step(s, c, CaveInput(3.1, 1.0f), 0.1f).mood, Mood::Attack);
    BrainInput in = CaveInput(4.0, 1.0f);
    in.others[0].id = kPlayerSource | 1; // the target is now another player
    const BrainOut o = Brain_Step(s, c, in, 0.1f);
    EXPECT_EQ(o.mood, Mood::Warn);
    EXPECT_TRUE(o.warnStarted);
}

TEST(Menace, AlternatingTargetsAreWarnedOnceEach) {
    const CreatureSpec c = CaveSpec();
    BrainState s;
    const auto step = [&](double now, uint64_t id) {
        BrainInput in = CaveInput(now, 1.0f);
        in.others[0].id = id;
        return Brain_Step(s, c, in, 0.1f);
    };
    const uint64_t a = kPlayerSource, b = kPlayerSource | 1;
    EXPECT_TRUE(step(1.0, a).warnStarted);
    EXPECT_TRUE(step(1.5, b).warnStarted);
    const BrainOut back = step(2.0, a);
    EXPECT_EQ(back.mood, Mood::Warn);
    EXPECT_FALSE(back.warnStarted);
    EXPECT_FALSE(step(2.5, b).warnStarted);
    const BrainOut o = step(3.6, a); // 2 s after the second one's began
    EXPECT_EQ(o.mood, Mood::Attack);
    EXPECT_FALSE(o.warnStarted);
    EXPECT_EQ(step(3.7, b).mood, Mood::Attack);
}
#endif
