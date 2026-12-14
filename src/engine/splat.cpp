#include "splat.h"

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#3834): the splat layout is the SSBO contract ----
#include <gtest/gtest.h>
#include <cstddef>

TEST(SplatPLY, LayoutIs32BytesPacked) {
    EXPECT_EQ(sizeof(Splat), 32u);
    EXPECT_EQ(offsetof(Splat, sx), 12u);
    EXPECT_EQ(offsetof(Splat, qw), 24u);
    EXPECT_EQ(offsetof(Splat, r), 28u);
    EXPECT_EQ(offsetof(Splat, opacity), 31u);
}
#endif
