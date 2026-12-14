// Settler-lite schedule (#3776 slice 2 part 2): the definitions of settlersched.h.
#include "settlersched.h"
#include <algorithm> // std::clamp: the needs stay in 0..1
#include <cmath>     // fmod: the hour wraps at 24
#include <raymath.h> // Vector3Distance: the nearest goal point
#include <vector>

std::vector<SettlerSched>& SettlerSched_All() { static std::vector<SettlerSched> v; return v; }

SettlerSched& SettlerSched_For(uint64_t netId) {
    static std::vector<SettlerSched>& all = SettlerSched_All();
    for (size_t i = 0; i < all.size(); ++i) if (all[i].netId == netId) return all[i];
    all.push_back(SettlerSched{}); // a fresh entry: a settler's schedule starts when it is first asked for
    all.back().netId = netId;
    return all.back();
}

double Schedule_Hour(double simTime, float spinDegPerSec) {
    const double dayLength = spinDegPerSec > 1e-6f ? 360.0 / spinDegPerSec : 1200.0; // (s for one turn; 1200 s as elsewhere with no spin)
    return fmod(simTime / dayLength * 24.0, 24.0);
}

Duty Schedule_Duty(double hour, float hunger, float fatigue) {
    // GUESS (#3776): the bands are the animals.cpp:2434-2435 day shape, checked in the order below; the needs
    // override the clock, hunger before fatigue.
    if (hunger >= 0.85f) return Duty::Eat;
    if (fatigue >= 0.85f) return Duty::Sleep;
    if (hour >= 21.0 || hour < 6.0) return Duty::Sleep;
    if ((hour >= 7.0 && hour < 8.0) || (hour >= 18.0 && hour < 19.0)) return Duty::Eat;
    if (hour >= 8.0 && hour < 18.0) return Duty::Work;
    return Duty::Idle;
}

Vector3 Schedule_Goal(Duty duty, const SettlerGoals& goals, const Vector3& from) {
    if (duty == Duty::Idle) return from;
    const std::vector<Vector3>& list = duty == Duty::Sleep ? goals.bed : duty == Duty::Eat ? goals.table : goals.work;
    if (list.empty()) return from; // no point of that kind: the settler stays where it is
    Vector3 goal = list[0];
    float best = Vector3Distance(goal, from);
    for (size_t i = 1; i < list.size(); ++i) { // the nearest, ties to the earlier point
        const float d = Vector3Distance(list[i], from);
        if (d < best) { best = d; goal = list[i]; }
    }
    return goal;
}

void SettlerSched_StepNeeds(SettlerSched& s, double hour, double dt) {
    // GUESS: the rates below are ours, no design note yet (#3776): working or walking burns about three times as
    // fast as idling, and a duty puts its own need back over a minute or so.
    const bool active = s.duty == Duty::Work || s.walking;
    s.hunger += (float)(dt / (active ? 600.0 : 1800.0));
    s.fatigue += (float)(dt / (active ? 450.0 : 1800.0));
    if (s.duty == Duty::Eat) s.hunger -= (float)(dt / 20.0);    // eating over ~20 s
    if (s.duty == Duty::Sleep) s.fatigue -= (float)(dt / 60.0); // resting over ~60 s
    s.hunger = std::clamp(s.hunger, 0.0f, 1.0f);
    s.fatigue = std::clamp(s.fatigue, 0.0f, 1.0f);
    s.duty = Schedule_Duty(hour, s.hunger, s.fatigue);
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "unit_helpers.h"

TEST(SettlerSched, HourUsesDayLengthAndFallback) {
    EXPECT_DOUBLE_EQ(Schedule_Hour(0.0, 90.0f), 0.0);
    EXPECT_DOUBLE_EQ(Schedule_Hour(1.0, 90.0f), 6.0); // 360 / 90 = 4 s a day, so 1 s is a quarter of it
    EXPECT_DOUBLE_EQ(Schedule_Hour(4.0, 90.0f), 0.0); // the day closes and wraps
    EXPECT_DOUBLE_EQ(Schedule_Hour(300.0, 0.0f), 6.0); // no spin: the 1200 s fallback day
}

TEST(SettlerSched, DutyFollowsLocalDayHours) {
    EXPECT_EQ(Schedule_Duty(21.9, 0.3f, 0.2f), Duty::Sleep);
    EXPECT_EQ(Schedule_Duty(22.0, 0.3f, 0.2f), Duty::Sleep);
    EXPECT_EQ(Schedule_Duty(0.0, 0.3f, 0.2f), Duty::Sleep);
    EXPECT_EQ(Schedule_Duty(5.9, 0.3f, 0.2f), Duty::Sleep);
    EXPECT_EQ(Schedule_Duty(6.0, 0.3f, 0.2f), Duty::Idle);
    EXPECT_EQ(Schedule_Duty(19.0, 0.3f, 0.2f), Duty::Idle);
    EXPECT_EQ(Schedule_Duty(20.0, 0.3f, 0.2f), Duty::Idle);
    EXPECT_EQ(Schedule_Duty(7.0, 0.3f, 0.2f), Duty::Eat);
    EXPECT_EQ(Schedule_Duty(7.9, 0.3f, 0.2f), Duty::Eat);
    EXPECT_EQ(Schedule_Duty(18.0, 0.3f, 0.2f), Duty::Eat);
    EXPECT_EQ(Schedule_Duty(18.9, 0.3f, 0.2f), Duty::Eat);
    EXPECT_EQ(Schedule_Duty(8.0, 0.3f, 0.2f), Duty::Work);
    EXPECT_EQ(Schedule_Duty(17.9, 0.3f, 0.2f), Duty::Work);
}

TEST(SettlerSched, NeedsOverrideTheHours) {
    EXPECT_EQ(Schedule_Duty(12.0, 0.85f, 0.2f), Duty::Eat);
    EXPECT_EQ(Schedule_Duty(12.0, 0.3f, 0.85f), Duty::Sleep);
    EXPECT_EQ(Schedule_Duty(12.0, 0.9f, 0.9f), Duty::Eat); // hunger comes first
}

TEST(SettlerSched, StepNeedsDriftsAndRecovers) {
    SettlerSched s;
    s.duty = Duty::Work;
    SettlerSched_StepNeeds(s, 12.0, 100.0);
    EXPECT_GT(s.hunger, 0.3f);
    EXPECT_GT(s.fatigue, 0.2f);
    EXPECT_EQ(s.duty, Duty::Work); // still well inside 0..1 after 100 s
    SettlerSched e;
    e.hunger = 0.9f;
    e.duty = Duty::Eat;
    SettlerSched_StepNeeds(e, 7.5, 20.0);
    EXPECT_GE(e.hunger, 0.0f);
    EXPECT_LT(e.hunger, 0.9f);
}

TEST(SettlerSched, SideTableKeyedByNetId) {
    SettlerSched_All().clear();
    SettlerSched_For(1).hunger = 0.9f;
    EXPECT_FLOAT_EQ(SettlerSched_For(2).hunger, 0.3f); // its own fresh entry
    EXPECT_FLOAT_EQ(SettlerSched_For(1).hunger, 0.9f); // the earlier one is untouched
    EXPECT_EQ(SettlerSched_All().size(), 2u);
}

TEST(SettlerSched, GoalIsNearestPointOfTheDuty) {
    SettlerGoals g;
    g.bed = { {0,0,0}, {10,0,0} };
    g.table = { {5,0,0} };
    g.work = { {20,0,0} };
    Vector3 sleepGoal = Schedule_Goal(Duty::Sleep, g, {9,0,0});
    EXPECT_LT(Vector3Distance(sleepGoal, {10,0,0}), 1e-3f);
    EXPECT_LT(Vector3Distance(Schedule_Goal(Duty::Eat, g, {0,0,0}), {5,0,0}), 1e-3f);
    EXPECT_LT(Vector3Distance(Schedule_Goal(Duty::Work, g, {0,0,0}), {20,0,0}), 1e-3f);
    EXPECT_EQ(Schedule_Goal(Duty::Idle, g, {3,0,0}).x, 3.0f);
    SettlerGoals empty;
    EXPECT_EQ(Schedule_Goal(Duty::Sleep, empty, {7,0,0}).x, 7.0f);
}
#endif // RAYLIBGAME_UNIT_TESTS
