#include "tubesim.h"

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"
#include "beltsim.h" // kBeltGap, for the kTubeGap == kBeltGap assert

TEST(TubeSim, TypesDefault) {
    TubePacket p;
    EXPECT_EQ(p.item, 0);
    EXPECT_EQ(p.gap, 0);
    EXPECT_EQ(p.dest, -1);
    TubeLine l;
    EXPECT_EQ(l.id, 0);
    EXPECT_TRUE(l.end == TubeEnd::None);
    EXPECT_FALSE(l.asleep);
    EXPECT_EQ(l.rr, 0);
    EXPECT_EQ(kTubeGap, kBeltGap);
}
#endif
