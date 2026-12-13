#ifdef RAYLIBGAME_UNIT_TESTS
// (#3715) Unit tests of the planted-fault switch (plantedfault.h).
#include <gtest/gtest.h>
#include "plantedfault.h"
#include <cstdlib>
#include <string>

TEST(PlantedFault, IsTrueOnlyForNamesInRaylibgamePlant) {
    const char* old = std::getenv("RAYLIBGAME_PLANT");
    const std::string saved = old ? old : "";
    ASSERT_FALSE(PlantedFault("combat-damage-half")); // unset: nothing is planted
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_PLANT", "combat-damage-half,deposits-no-miner-reach");
#else
    ASSERT_EQ(setenv("RAYLIBGAME_PLANT", "combat-damage-half,deposits-no-miner-reach", 1), 0);
#endif
    const bool half = PlantedFault("combat-damage-half");
    const bool reach = PlantedFault("deposits-no-miner-reach");
    const bool other = PlantedFault("animals-skip-lost-miner");
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_PLANT", saved.empty() ? "" : saved.c_str()); // an empty value removes it
#else
    if (saved.empty()) unsetenv("RAYLIBGAME_PLANT");
    else ASSERT_EQ(setenv("RAYLIBGAME_PLANT", saved.c_str(), 1), 0);
#endif
    EXPECT_TRUE(half);
    EXPECT_TRUE(reach);
    EXPECT_FALSE(other);
}
#endif
