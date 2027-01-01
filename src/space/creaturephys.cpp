#include "creaturephys.h"

#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <sstream>

bool CreaturePhys_Parse(const std::string& column, CreaturePhysics& out, std::string* error) {
    std::istringstream in(column);
    std::string word;
    while (in >> word) {
        const size_t eq = word.find('=');
        const std::string key = word.substr(0, eq), value = eq == std::string::npos ? "" : word.substr(eq + 1);
        char* end = nullptr;
        const float v = strtof(value.c_str(), &end);
        const bool number = !value.empty() && end && !*end && std::isfinite(v) && v >= 0.0f;
        float* share = key == "manaresist" ? &out.manaResist : key == "reflect" ? &out.reflect : key == "dispel" ? &out.dispel : nullptr;
        if (number && key == "mass" && v > 0.0f) out.mass = v;
        else if (number && share && v <= KnockTune::kCounterMax) *share = v;
        else {
            if (error) *error = "bad creature physics key: " + word;
            return false;
        }
    }
    return true;
}

float CreaturePhys_DefaultMass(Vector3 size) { return std::max(1.0f, size.x * size.y * size.z * KnockTune::kDensity); }

float CreaturePhys_MassAt(float adultMass, float age) {
    const float s = 0.6f + 0.4f * std::clamp(age, 0.0f, 1.0f);
    return adultMass * s * s * s;
}

Vector3 Knock_Dv(Vector3 impulse, float mass) { return mass > 0.0f ? Vector3Scale(impulse, 1.0f / mass) : Vector3{ 0, 0, 0 }; }

Vector3 Knock_Add(Vector3 velocity, Vector3 dv) {
    if (!std::isfinite(dv.x) || !std::isfinite(dv.y) || !std::isfinite(dv.z)) return velocity;
    const Vector3 sum = Vector3Add(velocity, dv);
    const float speed = Vector3Length(sum);
    return speed > KnockTune::kMaxSpeed ? Vector3Scale(sum, KnockTune::kMaxSpeed / speed) : sum;
}

Vector3 Knock_Friction(Vector3 velocity, Vector3 up, float dt) {
    const float vUp = Vector3DotProduct(velocity, up);
    const Vector3 level = Vector3Subtract(velocity, Vector3Scale(up, vUp));
    const float speed = Vector3Length(level);
    const float left = std::max(0.0f, speed - KnockTune::kFriction * dt);
    return Vector3Add(Vector3Scale(up, vUp), speed > 0.0f ? Vector3Scale(level, left / speed) : Vector3{ 0, 0, 0 });
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <cstdio>
#include <cstring>

TEST(CreaturePhys, ParsesTheColumn) { // (#2787)
    CreaturePhysics p;
    ASSERT_TRUE(CreaturePhys_Parse("mass=60 manaresist=0.25 reflect=0.1 dispel=0.5", p));
    EXPECT_FLOAT_EQ(p.mass, 60.0f);
    EXPECT_FLOAT_EQ(p.manaResist, 0.25f);
    EXPECT_FLOAT_EQ(p.reflect, 0.1f);
    EXPECT_FLOAT_EQ(p.dispel, 0.5f);
    CreaturePhysics none;
    EXPECT_TRUE(CreaturePhys_Parse("", none));
    EXPECT_FLOAT_EQ(none.manaResist, 0.0f);
}

TEST(CreaturePhys, RejectsBadKeysAndImmunity) {
    for (const char* bad : { "weight=3", "mass=0", "mass=-1", "mass=heavy", "mass", "manaresist=1", "reflect=0.95", "dispel=nan" }) {
        CreaturePhysics p;
        std::string why;
        EXPECT_FALSE(CreaturePhys_Parse(bad, p, &why)) << bad;
        EXPECT_FALSE(why.empty()) << bad;
    }
}

TEST(CreaturePhys, ImpulseScalesWithMass) {
    const Vector3 impulse{ 480, 0, 0 };
    EXPECT_FLOAT_EQ(Knock_Dv(impulse, 60.0f).x, 8.0f);
    EXPECT_FLOAT_EQ(Knock_Dv(impulse, 240.0f).x, 2.0f);
    EXPECT_FLOAT_EQ(Knock_Dv(impulse, 0.0f).x, 0.0f);
    EXPECT_FLOAT_EQ(CreaturePhys_MassAt(100.0f, 1.0f), 100.0f);
    EXPECT_NEAR(CreaturePhys_MassAt(100.0f, 0.0f), 21.6f, 1e-3f);
    EXPECT_FLOAT_EQ(CreaturePhys_DefaultMass({ 1.0f, 2.0f, 0.5f }), 100.0f);
}

TEST(CreaturePhys, VelocityIsCappedAndSlidesToRest) {
    EXPECT_FLOAT_EQ(Knock_Add({ 20, 0, 0 }, { 40, 0, 0 }).x, KnockTune::kMaxSpeed);
    EXPECT_FLOAT_EQ(Knock_Add({ 2, 0, 0 }, { NAN, 0, 0 }).x, 2.0f);
    const Vector3 up{ 0, 1, 0 };
    const Vector3 v = Knock_Friction({ 8, 3, 0 }, up, 0.1f);
    EXPECT_FLOAT_EQ(v.x, 8.0f - KnockTune::kFriction * 0.1f);
    EXPECT_FLOAT_EQ(v.y, 3.0f); // friction leaves the vertical speed alone
    EXPECT_FLOAT_EQ(Knock_Friction({ 0.5f, 0, 0 }, up, 1.0f).x, 0.0f);
}

TEST(CreaturePhys, EveryShippedSpeciesHasAValidColumn) {
    FILE* f = fopen("resources/data/animals.txt", "r");
    ASSERT_TRUE(f) << "resources/data/animals.txt is missing";
    char buf[1024];
    int rows = 0;
    while (fgets(buf, sizeof buf, f)) {
        if (buf[0] == '#' || buf[0] == '\n' || buf[0] == '\r') continue;
        std::string line = buf;
        while (!line.empty() && (line.back() == '\n' || line.back() == '\r')) line.pop_back();
        ASSERT_EQ(std::count(line.begin(), line.end(), '|'), 15) << line;
        CreaturePhysics p;
        std::string why;
        EXPECT_TRUE(CreaturePhys_Parse(line.substr(line.rfind('|') + 1), p, &why)) << why;
        EXPECT_GT(p.mass, 0.0f) << line;
        ++rows;
    }
    fclose(f);
    EXPECT_GT(rows, 0);
}
#endif
