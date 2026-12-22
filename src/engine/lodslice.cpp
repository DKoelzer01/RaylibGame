#include "lodslice.h"

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(LodSlice, NothingToDoWhileNotNeeded) {
    LodSlice s;
    EXPECT_EQ(s.Step(false, false), 0u);
    EXPECT_EQ(s.Step(false, true), 0u);
}

TEST(LodSlice, NotSlicingRunsEveryPartAtOnce) {
    LodSlice s;
    EXPECT_EQ(s.Step(true, false), (unsigned)LodSlice::kAll);
    EXPECT_EQ(s.Step(true, false), (unsigned)LodSlice::kAll);
}

TEST(LodSlice, SlicingRunsOnePartAFrameInOrder) {
    LodSlice s;
    for (int round = 0; round < 2; ++round) {
        EXPECT_EQ(s.Step(true, true), (unsigned)LodSlice::kCollect);
        EXPECT_EQ(s.Step(true, true), (unsigned)LodSlice::kDraw);
        EXPECT_EQ(s.Step(true, true), (unsigned)LodSlice::kSweep);
    }
}

TEST(LodSlice, APendingSelectionFinishesThoughNothingNewIsNeeded) {
    LodSlice s;
    EXPECT_EQ(s.Step(true, true), (unsigned)LodSlice::kCollect);
    EXPECT_EQ(s.Step(false, true), (unsigned)LodSlice::kDraw);
    EXPECT_EQ(s.Step(false, true), (unsigned)LodSlice::kSweep);
    EXPECT_EQ(s.Step(false, true), 0u);
}

TEST(LodSlice, SlicingSwitchedOffUnderWayRunsAWholeSelection) {
    LodSlice s;
    EXPECT_EQ(s.Step(true, true), (unsigned)LodSlice::kCollect);
    EXPECT_EQ(s.Step(false, false), (unsigned)LodSlice::kAll);
    EXPECT_EQ(s.Step(false, false), 0u);
    EXPECT_EQ(s.Step(true, true), (unsigned)LodSlice::kCollect); // and it starts from the first part again
}
#endif
