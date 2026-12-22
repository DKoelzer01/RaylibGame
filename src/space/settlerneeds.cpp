#include "settlerneeds.h"

// v0 balance defaults (#3777), coordinator-ruled, revertible. Rates per day, timer in days.
static constexpr double kMoodDecayPerDay = 0.25;    // mood lost per day per unmet need
static constexpr double kMoodRecoveryPerDay = 0.15; // mood gained per day, all needs met
static constexpr double kLeaveMood = 0.25;          // below this the leaving timer runs
static constexpr double kLeaveAfterDays = 2.0;      // days low before leaving

void SettlerNeeds_Tick(SettlerNeeds& n, const NeedsEnv& env, double dt, double dayLengthSeconds) {
    n.hunger += dt;
    if (env.mealMet) n.hunger = 0.0;
    int unmet = 0;
    if (!env.bedMet) ++unmet;
    // mealMet marks the eating tick only. '>' because the caller feeds at hunger >= a day on the next tick.
    if (n.hunger > dayLengthSeconds) ++unmet;
    if (!env.safeMet) ++unmet;
    if (!env.restMet) ++unmet;
    if (unmet > 0) n.mood -= kMoodDecayPerDay * unmet * dt / dayLengthSeconds;
    else n.mood += kMoodRecoveryPerDay * dt / dayLengthSeconds;
    if (n.mood < 0.0) n.mood = 0.0;
    if (n.mood > 1.0) n.mood = 1.0;
    if (n.mood < kLeaveMood) n.lowMoodFor += dt;
    else n.lowMoodFor = 0.0;
    if (n.lowMoodFor >= kLeaveAfterDays * dayLengthSeconds) n.leaving = true; // stays true
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(SettlerNeeds, UnfedSettlerMoodDropsAndLeaves) {
    NeedsEnv env{ false, false, false, false };
    SettlerNeeds m{};
    for (int i = 0; i < 150; ++i) SettlerNeeds_Tick(m, env, 1.0, 100.0);
    EXPECT_FALSE(m.leaving);
    EXPECT_LT(m.mood, 0.25);
    EXPECT_DOUBLE_EQ(m.hunger, 150.0);

    SettlerNeeds n{};
    for (int i = 0; i < 300; ++i) SettlerNeeds_Tick(n, env, 1.0, 100.0);
    EXPECT_TRUE(n.leaving);
    EXPECT_LT(n.mood, 0.25);
    EXPECT_DOUBLE_EQ(n.hunger, 300.0);
}

TEST(SettlerNeeds, FedHousedSafeSettlerStays) {
    NeedsEnv env{ true, true, true, true };
    SettlerNeeds n{};
    for (int i = 0; i < 1000; ++i) SettlerNeeds_Tick(n, env, 1.0, 100.0);
    EXPECT_DOUBLE_EQ(n.mood, 1.0);
    EXPECT_DOUBLE_EQ(n.hunger, 0.0);
    EXPECT_DOUBLE_EQ(n.lowMoodFor, 0.0);
    EXPECT_FALSE(n.leaving);
}

TEST(SettlerNeeds, MealResetsHunger) {
    NeedsEnv fed{ false, true, false, false };
    NeedsEnv hungry{ false, false, false, false };
    SettlerNeeds n{};
    SettlerNeeds_Tick(n, fed, 50.0, 100.0);
    EXPECT_DOUBLE_EQ(n.hunger, 0.0);
    SettlerNeeds_Tick(n, hungry, 30.0, 100.0);
    EXPECT_DOUBLE_EQ(n.hunger, 30.0);
}

TEST(SettlerNeeds, MoodRecoversAfterNeedsMet) {
    NeedsEnv env{ true, true, true, true };
    SettlerNeeds n{};
    n.mood = 0.5;
    for (int i = 0; i < 10; ++i) SettlerNeeds_Tick(n, env, 10.0, 100.0);
    EXPECT_NEAR(n.mood, 0.65, 1e-9);
    EXPECT_DOUBLE_EQ(n.lowMoodFor, 0.0);
    EXPECT_FALSE(n.leaving);
}

TEST(SettlerNeeds, OneMealADayKeepsMoodFull) {
    SettlerNeeds n{};
    int meals = 0;
    for (int i = 0; i < 350; ++i) {
        const bool eats = n.hunger >= 100.0; // the Settlements_Tick rule
        if (eats) ++meals;
        SettlerNeeds_Tick(n, NeedsEnv{ true, eats, true, true }, 1.0, 100.0);
        ASSERT_DOUBLE_EQ(n.mood, 1.0) << "tick " << i;
    }
    EXPECT_EQ(meals, 3);
    // the food runs out: mood drops once a full day has passed since the last meal
    for (int i = 0; i < 100; ++i) SettlerNeeds_Tick(n, NeedsEnv{ true, false, true, true }, 1.0, 100.0);
    EXPECT_LT(n.mood, 1.0);
}

#endif // RAYLIBGAME_UNIT_TESTS
