#include "presetknobs.h"
#include "foliage.h"
#include "trees.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>

float PresetKnob_Parse(const char* text, float def, float lo, float hi) {
    if (!text || !text[0]) return def;
    char* end = nullptr;
    const float v = std::strtof(text, &end);
    if (end == text || *end || std::isnan(v)) return def;
    return std::clamp(v, lo, hi);
}

int PresetKnob_ShadowMapSize() {
    return (int)PresetKnob_Parse(std::getenv("RAYLIBGAME_SHADOW_MAP"), 2048.0f, 256.0f, 4096.0f);
}

void PresetKnobs_ApplyEnv() {
    const char* shadow = std::getenv("RAYLIBGAME_SHADOW_MAP");
    const char* tree = std::getenv("RAYLIBGAME_TREE_DIST");
    const char* grass = std::getenv("RAYLIBGAME_GRASS_DIST");
    kTreeDrawDistance = PresetKnob_Parse(tree, kTreeDrawDistance, 100.0f, 10000.0f);
    kGrassDrawDistance = PresetKnob_Parse(grass, kGrassDrawDistance, 10.0f, 200.0f);
    if ((shadow && shadow[0]) || (tree && tree[0]) || (grass && grass[0]))
        std::printf("preset knobs: shadow_map=%d tree_dist=%g grass_dist=%g\n", PresetKnob_ShadowMapSize(), kTreeDrawDistance, kGrassDrawDistance);
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(PresetKnobs, ParseKeepsTheDefaultOrClamps) {
    for (const char* bad : { (const char*)nullptr, "", "abc", "12m", "nan" }) EXPECT_FLOAT_EQ(PresetKnob_Parse(bad, 100.0f, 10.0f, 200.0f), 100.0f);
    EXPECT_FLOAT_EQ(PresetKnob_Parse("60", 100.0f, 10.0f, 200.0f), 60.0f);
    EXPECT_FLOAT_EQ(PresetKnob_Parse("0", 100.0f, 10.0f, 200.0f), 10.0f);
    EXPECT_FLOAT_EQ(PresetKnob_Parse("-5", 100.0f, 10.0f, 200.0f), 10.0f);
    EXPECT_FLOAT_EQ(PresetKnob_Parse("1e9", 100.0f, 10.0f, 200.0f), 200.0f);
    EXPECT_FLOAT_EQ(PresetKnob_Parse("inf", 100.0f, 10.0f, 200.0f), 200.0f);
}

namespace {
void SetKnobEnv(const char* name, const char* value) { // nullptr removes the variable
#ifdef _WIN32
    _putenv_s(name, value ? value : ""); // w64devkit has no setenv/unsetenv; an empty value removes it
#else
    if (value) setenv(name, value, 1);
    else unsetenv(name);
#endif
}
} // namespace

TEST(PresetKnobs, EnvSetsShadowMapAndDrawDistances) {
    const float tree = kTreeDrawDistance, grass = kGrassDrawDistance;
    for (const char* name : { "RAYLIBGAME_SHADOW_MAP", "RAYLIBGAME_TREE_DIST", "RAYLIBGAME_GRASS_DIST" }) SetKnobEnv(name, nullptr);
    PresetKnobs_ApplyEnv();
    EXPECT_EQ(PresetKnob_ShadowMapSize(), 2048);
    EXPECT_FLOAT_EQ(kTreeDrawDistance, tree);
    EXPECT_FLOAT_EQ(kGrassDrawDistance, grass);
    SetKnobEnv("RAYLIBGAME_SHADOW_MAP", "1024"); SetKnobEnv("RAYLIBGAME_TREE_DIST", "800"); SetKnobEnv("RAYLIBGAME_GRASS_DIST", "60");
    PresetKnobs_ApplyEnv();
    EXPECT_EQ(PresetKnob_ShadowMapSize(), 1024);
    EXPECT_FLOAT_EQ(kTreeDrawDistance, 800.0f);
    EXPECT_FLOAT_EQ(kGrassDrawDistance, 60.0f);
    for (const char* name : { "RAYLIBGAME_SHADOW_MAP", "RAYLIBGAME_TREE_DIST", "RAYLIBGAME_GRASS_DIST" }) SetKnobEnv(name, nullptr);
    kTreeDrawDistance = tree; kGrassDrawDistance = grass;
}
#endif
