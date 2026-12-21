// Per-stage delta-v (#1012 slice 1): the rocket equation, stage by stage and stack by stack. Pure arithmetic,
// no game state: numbers in (kg, s), m/s out.
#include "deltav.h"

#include <algorithm> // std::reverse, std::stable_sort: the stage order the callers read
#include <cmath>     // std::log: the mass ratio of the rocket equation
#include <vector>    // the stack and the stages it splits into

float StageDeltaV(float dryMassKg, float fuelKg, float ispS) {
    // The rocket equation: nothing to say about a stage without a dry mass to burn fuel away, without fuel
    // to burn, or with no engine to burn it with.
    if (dryMassKg <= 0.0f || fuelKg <= 0.0f || ispS <= 0.0f) return 0.0f;
    return (float)(ispS * kDeltaVG0 * log((double)(dryMassKg + fuelKg) / (double)dryMassKg)); // m/s
}

std::vector<float> StageDeltaVs(const std::vector<StageSpec>& bottomUp) {
    // Stage i burns while stages i..last are still attached, so its mass starts at the summed (dry + fuel) of
    // the stages from i up and ends with stage i's own fuel gone. Walked top-down to carry that sum.
    std::vector<float> dv;
    dv.reserve(bottomUp.size());
    double massAbove = 0.0; // kg of stage i and everything above it
    for (size_t i = bottomUp.size(); i-- > 0;) {
        const StageSpec& s = bottomUp[i];
        massAbove += (double)s.dryMass + (double)s.fuel; // kg: this stage's own mass joins the stack
        if (s.isp <= 0.0f) { dv.push_back(0.0f); continue; } // no engine on this stage: no delta-v
        const double after = massAbove - (double)s.fuel; // kg once this stage's fuel is burned
        dv.push_back(after > 0.0 ? (float)(s.isp * kDeltaVG0 * log(massAbove / after)) : 0.0f); // m/s
    }
    std::reverse(dv.begin(), dv.end()); // bottom stage first, the order the input came in
    return dv;
}

std::vector<StageSpec> SplitStages(const std::vector<StagePart>& parts) {
    // The stack reads bottom-up along the stack axis; stable_sort keeps two parts at the same cell in the order
    // the plot listed them.
    std::vector<StagePart> sorted = parts;
    std::stable_sort(sorted.begin(), sorted.end(), [](const StagePart& a, const StagePart& b) { return a.stackPos < b.stackPos; });

    std::vector<StageSpec> stages;
    bool have = false; // has the first engine been reached?
    for (const StagePart& p : sorted) {
        // Every engine starts a stage of its own and belongs to it; what sits below the first engine joins that
        // first stage, so a stack with no engine at all stays one stage.
        if (p.engine || !have) { stages.push_back(StageSpec{}); have = true; }
        StageSpec& s = stages.back();
        s.dryMass += p.dryMass; // kg of structure
        s.fuel += p.tankFuel;   // kg of fuel capacity
        s.isp += p.isp * p.thrust; // s * N: the thrust-weighted sum, divided by the stage's thrust below
    }
    // The thrust to divide by is the stage's own: from its first part up to its engine (the parts above the
    // next engine have dropped away when this stage burns).
    size_t from = 0;  // the first part of the stage being closed: 0, or the part above the last engine
    size_t stage = 0; // the stage being closed
    for (size_t i = 0; i < sorted.size() && stage < stages.size(); ++i) {
        if (!sorted[i].engine) continue;
        double thrust = 0.0; // N
        for (size_t j = from; j <= i; ++j) thrust += sorted[j].thrust;
        stages[stage].isp = thrust > 0.0 ? (float)(stages[stage].isp / thrust) : 0.0f; // s; 0 without engines
        ++stage;
        from = i + 1; // the parts above this engine join the next stage
    }
    return stages;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"

TEST(StageDeltaV, RocketEquation) {
    // isp 300 s over a 3:1 mass ratio: 300 * 9.80665 * ln 3.
    EXPECT_NEAR(StageDeltaV(1000, 2000, 300), 3232.1, 1.0); // m/s
}

TEST(StageDeltaV, ZeroCases) {
    // Nothing to burn (no dry mass, no fuel) or nothing to burn it with (no engine): the delta-v is 0, not a NaN.
    EXPECT_EQ(StageDeltaV(0, 1000, 300), 0.0f);
    EXPECT_EQ(StageDeltaV(1000, 0, 300), 0.0f);
    EXPECT_EQ(StageDeltaV(1000, -5, 300), 0.0f);
    EXPECT_EQ(StageDeltaV(1000, 1000, 0), 0.0f);
}

TEST(StageDeltaVs, TwoStageStack) {
    // Bottom-up: each stage 1000 kg dry and 1000 kg of fuel, 300 s engines.
    const std::vector<StageSpec> stack = { { 1000.0f, 1000.0f, 300.0f }, { 500.0f, 500.0f, 300.0f } };
    const std::vector<float> dv = StageDeltaVs(stack);
    ASSERT_EQ(dv.size(), 2u);
    // The top stage carries only itself: ln(2:1). The bottom stage carries the top stage too: ln(4:2).
    EXPECT_NEAR(dv[1], 2039.2, 1.0); // m/s
    EXPECT_NEAR(dv[0], 1192.9, 1.0); // m/s
    // Empty in, empty out.
    EXPECT_TRUE(StageDeltaVs({}).empty());
}

TEST(SplitStages, EngineRowsSplitTheStack) {
    // Engine, tank, engine, tank along the stack axis (y), 600 kg engine rows and 1500 kg tank fuel above them.
    const std::vector<StagePart> parts = {
        { 0.0f, 600.0f, 0.0f, 300.0f, 120000.0f, true },  // engine at y0
        { 2.0f, 200.0f, 1500.0f, 0.0f, 0.0f, false },     // tank at y2
        { 6.0f, 600.0f, 0.0f, 300.0f, 120000.0f, true },  // engine at y6
        { 8.0f, 200.0f, 1500.0f, 0.0f, 0.0f, false },     // tank at y8
    };
    const std::vector<StageSpec> stages = SplitStages(parts);
    ASSERT_EQ(stages.size(), 2u);
    for (size_t i = 0; i < stages.size(); ++i) {
        EXPECT_EQ(stages[i].dryMass, 800.0f) << "stage " << i << ": 600 kg of engine + 200 kg of tank";
        EXPECT_EQ(stages[i].fuel, 1500.0f) << "stage " << i << ": the tank's capacity";
        EXPECT_NEAR(stages[i].isp, 300.0f, 1e-3f) << "stage " << i << ": one engine, so its own isp";
    }
    // The same parts in any order: the stack is sorted by stackPos before it is split.
    std::vector<StagePart> shuffled = { parts[3], parts[2], parts[1], parts[0] }; // y8, y6, y2, y0
    const std::vector<StageSpec> fromShuffled = SplitStages(shuffled);
    ASSERT_EQ(fromShuffled.size(), 2u);
    for (size_t i = 0; i < stages.size(); ++i) {
        EXPECT_EQ(fromShuffled[i].dryMass, stages[i].dryMass);
        EXPECT_EQ(fromShuffled[i].fuel, stages[i].fuel);
        EXPECT_EQ(fromShuffled[i].isp, stages[i].isp);
    }
    // No engine at all: the two tanks stay one stage, and a stage without engines carries isp 0.
    const std::vector<StagePart> tanks = {
        { 0.0f, 200.0f, 1500.0f, 0.0f, 0.0f, false },
        { 4.0f, 200.0f, 1500.0f, 0.0f, 0.0f, false },
    };
    const std::vector<StageSpec> oneStage = SplitStages(tanks);
    ASSERT_EQ(oneStage.size(), 1u);
    EXPECT_EQ(oneStage[0].dryMass, 400.0f); // kg
    EXPECT_EQ(oneStage[0].fuel, 3000.0f);   // kg
    EXPECT_EQ(oneStage[0].isp, 0.0f);       // s
}

#endif // RAYLIBGAME_UNIT_TESTS