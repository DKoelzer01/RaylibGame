// Combat step 4 (#1218): see defense.h.
#include "defense.h"

#include <cstdlib>
#include <fstream>
#include <string>

bool Combat4_On() {
    static const bool on = !(getenv("RAYLIBGAME_COMBAT4") && getenv("RAYLIBGAME_COMBAT4")[0] == '0');
    return on;
}

// The combat doc's shields (section 3, guesses).
// (#1218 playtest 2026-11-22: "could not parry") Parry windows doubled, GUESS: raising on the wind-up's telegraph (0.4-0.6 s, plus
// ~0.25 s to react) landed ~0.25 s before the strike, outside 0.15 s: an ordinary block every time. Was 0.22 / 0.15 / 0.10.
// (#3688, GUESS) parry window = kParryBaseWindow x the multiplier in shield_classes.txt; defaults match the file:
static ShieldSpec kBuckler = { "buckler", 0.55f, 45.0f, 0.55f, 1.0f };
static ShieldSpec kRound = { "round shield", 0.75f, 60.0f, 0.33f, 1.0f };
static ShieldSpec kTower = { "tower shield", 0.95f, 75.0f, 0.0f, 0.7f };
static double gMissedTapGrace = 0.15; // (#3688) s, GUESS; the grace row overrides it

static bool gShieldClassesLoaded = false;
static void ShieldClasses_Load() {
    if (gShieldClassesLoaded) return;
    gShieldClassesLoaded = true;
    std::ifstream f("resources/data/shield_classes.txt", std::ios::binary);
    if (!f) return; // missing file: the code defaults stand
    std::string line;
    while (std::getline(f, line)) {
        if (line.empty() || line[0] == '#') continue;
        const size_t bar = line.find('|');
        if (bar == std::string::npos) continue;
        std::string name = line.substr(0, bar);
        while (!name.empty() && (name.back() == ' ' || name.back() == '\t' || name.back() == '\r')) name.pop_back();
        float mult = 0.0f;
        try { mult = std::stof(line.substr(bar + 1)); } catch (...) { continue; }
        if (name == "buckler") kBuckler.parryWindow = DefenseTune::kParryBaseWindow * mult;
        else if (name == "round") kRound.parryWindow = DefenseTune::kParryBaseWindow * mult;
        else if (name == "tower") kTower.parryWindow = DefenseTune::kParryBaseWindow * mult;
        else if (name == "grace") gMissedTapGrace = mult;
    }
}

const ShieldSpec* Shield_Of(const std::string& id) {
    ShieldClasses_Load();
    if (id.find("buckler") != std::string::npos) return &kBuckler;
    if (id.find("tower_shield") != std::string::npos) return &kTower;
    if (id.find("shield") != std::string::npos && id.find("heat_shield") == std::string::npos) return &kRound;
    return nullptr;
}

bool Parry_InWindow(double blockStartedAt, double now, const ShieldSpec& s) {
    const double since = now - blockStartedAt;
    return since >= 0.0 && since <= s.parryWindow + 1e-6;
}

double Defense_MissedTapGrace() { ShieldClasses_Load(); return gMissedTapGrace; }

// (#3688) Missed-tap rule: a tap whose parry window closed at windowClosedAt without a parry still counts as a
// block for graceSeconds after it closed. Pure: grace seconds left at now; 0 before the window closed, after
// the grace passed, or when graceSeconds <= 0.
double MissedTap_GraceLeft(double windowClosedAt, double now, double graceSeconds) {
    if (graceSeconds <= 0.0 || now < windowClosedAt) return 0.0;
    const double left = graceSeconds - (now - windowClosedAt);
    return left > 0.0 ? left : 0.0;
}

int DoubleTap::press(int dir, double now) {
    if (dir < 0 || dir > 3) return -1;
    if (now - last[dir] <= DefenseTune::kDoubleTap) { last[dir] = -1e9; return dir; }
    last[dir] = now;
    return -1;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
TEST(Defense, Shields) {
    EXPECT_EQ(Shield_Of("stone"), nullptr);
    EXPECT_EQ(Shield_Of("heat_shield_tile"), nullptr);
    ASSERT_NE(Shield_Of("wooden_shield"), nullptr);
    EXPECT_FLOAT_EQ(Shield_Of("wooden_shield")->stops, 0.75f);  // today's
    EXPECT_FLOAT_EQ(Shield_Of("iron_buckler")->parryWindow, 0.55f); // (#3688) 0.22 x 2.5
    EXPECT_FLOAT_EQ(Shield_Of("steel_tower_shield")->raisedWalk, 0.7f);
}

TEST(Defense, ShieldClassData) {
    EXPECT_FLOAT_EQ(Shield_Of("iron_buckler")->parryWindow, DefenseTune::kParryBaseWindow * 2.5f);
    EXPECT_FLOAT_EQ(Shield_Of("wooden_shield")->parryWindow, DefenseTune::kParryBaseWindow * 1.5f);
    EXPECT_FLOAT_EQ(Shield_Of("steel_tower_shield")->parryWindow, 0.0f); // tower: block only
    std::ifstream f("resources/data/shield_classes.txt");
    ASSERT_TRUE(f) << "tests run from the repo root";
    std::string line; int found = 0;
    while (std::getline(f, line)) {
        if (line.rfind("buckler |", 0) == 0) { EXPECT_FLOAT_EQ(std::stof(line.substr(9)), 2.5f); ++found; }
        else if (line.rfind("round |", 0) == 0) { EXPECT_FLOAT_EQ(std::stof(line.substr(7)), 1.5f); ++found; }
        else if (line.rfind("tower |", 0) == 0) { EXPECT_FLOAT_EQ(std::stof(line.substr(7)), 0.0f); ++found; }
    }
    EXPECT_EQ(found, 3);
}

TEST(Defense, ParryWindow) {
    const ShieldSpec& round = *Shield_Of("wooden_shield");
    EXPECT_TRUE(Parry_InWindow(10.0, 10.1, round));
    EXPECT_TRUE(Parry_InWindow(10.0, 10.3, round));              // (#1218: a reaction to the telegraph)
    EXPECT_FALSE(Parry_InWindow(10.0, 10.4, round));             // too early a raise: an ordinary block
    EXPECT_TRUE(Parry_InWindow(10.0, 10.4, *Shield_Of("buckler"))); // a buckler's window is wider
    EXPECT_FALSE(Parry_InWindow(10.0, 9.9, round));              // raised after the hit
}

TEST(Defense, MissedTapGrace) {
    EXPECT_DOUBLE_EQ(MissedTap_GraceLeft(2.0, 2.125, 0.25), 0.125);
    EXPECT_DOUBLE_EQ(MissedTap_GraceLeft(2.0, 2.3125, 0.25), 0.0);
    EXPECT_DOUBLE_EQ(MissedTap_GraceLeft(2.0, 1.9, 0.25), 0.0);
    EXPECT_DOUBLE_EQ(MissedTap_GraceLeft(2.0, 2.05, 0.0), 0.0);
    EXPECT_NEAR(Defense_MissedTapGrace(), 0.15, 1e-7);
    std::ifstream f("resources/data/shield_classes.txt");
    ASSERT_TRUE(f) << "tests run from the repo root";
    std::string line; int found = 0;
    while (std::getline(f, line)) {
        if (line.rfind("grace |", 0) == 0) { EXPECT_FLOAT_EQ(std::stof(line.substr(7)), 0.15f); ++found; }
    }
    EXPECT_EQ(found, 1);
}

TEST(Defense, DoubleTap) {
    DoubleTap d;
    EXPECT_EQ(d.press(2, 1.0), -1);
    EXPECT_EQ(d.press(2, 1.2), 2);   // within 0.25 s
    EXPECT_EQ(d.press(2, 1.3), -1);  // the pair was used up
    EXPECT_EQ(d.press(3, 2.0), -1);
    EXPECT_EQ(d.press(3, 2.4), -1);  // too slow
    EXPECT_EQ(d.press(0, 3.0), -1);
    EXPECT_EQ(d.press(1, 3.1), -1);  // a different direction
}
#endif
