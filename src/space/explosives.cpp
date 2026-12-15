#include "explosives.h"

#include <raymath.h>

TerrainEdit Explosives_CraterEdit(Vector3 centre, float radius) {
    TerrainEdit e{};
    e.center = centre;
    e.radius = radius;
    e.carve = true; // strength unused for a carve
    return e;
}

Explosives_Falloff Explosives_BlastAt(float dist, float radius, float damage) {
    Explosives_Falloff f;
    if (radius > 0.0f && dist < radius) { // linear falloff (GUESS, #4235)
        f.hit = true;
        f.damage = damage * (1.0f - dist / radius);
    }
    return f;
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#4235): the crater edit carves the ground and stops at the mantle; the falloff ----
#include "unit_helpers.h"
#include "terraindeltas.h"
#include "voxel.h"

TEST(Explosives, CraterCarvesGroundAndKeepsTheMantle) {
    PlanetField::tIgnoreBake = true;
    PlanetField f(42u, 32000.0f, false);
    static const int kDirs[8][3] = { { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 }, { 1, 1, 0 },
                                     { 1, 0, 1 }, { 0, 1, 1 }, { 2, 1, 0 }, { 1, 2, 3 } };
    Vector3 ground{ 0, 0, 0 };
    Vector3 dir{ 1, 0, 0 };
    bool found = false;
    for (int k = 0; k < 8 && !found; ++k) {
        const Vector3 d = Vector3Normalize({ (float)kDirs[k][0], (float)kDirs[k][1], (float)kDirs[k][2] });
        if (f.elevation(d) > 1.0f) { // land, not sea floor
            dir = d; ground = Vector3Scale(d, f.radius + f.elevation(d)); found = true;
        }
    }
    ASSERT_TRUE(found) << "none of the 8 fixed directions is land on seed 42";
    const Vector3 centre = Vector3Subtract(ground, Vector3Scale(dir, 1.2f)); // the meteor sinks its crater centre 1.2 m
    const TerrainEdit e = Explosives_CraterEdit(centre, 3.5f);
    EXPECT_TRUE(e.carve);
    EXPECT_FLOAT_EQ(e.radius, 3.5f);
    TerrainDeltas empty;
    TerrainDeltasBuilder b(empty);
    b.apply(e, f);
    const auto d = b.finish();
    EXPECT_LT(f.density(centre, d.get(), 0.0f), ISO_LEVEL) << "the crater centre is still solid";
    const Vector3 far = Vector3Add(ground, Vector3Scale(dir, 500.0f)); // 500 m away: untouched
    EXPECT_FLOAT_EQ(f.density(far, d.get(), 0.0f), f.density(far, nullptr, 0.0f));
    // The mantle: PlanetField::editable refuses points inside it, so no chunk is created there at all.
    TerrainDeltasBuilder b2(TerrainDeltas{});
    b2.apply(Explosives_CraterEdit({ 0, 0, 0 }, 3.5f), f);
    EXPECT_TRUE(b2.finish()->chunks.empty());
    PlanetField::tIgnoreBake = false;
}

TEST(Explosives, DamageFallsOffWithinRadius) {
    Explosives_Falloff a = Explosives_BlastAt(0.0f, 5.0f, 20.0f);
    EXPECT_TRUE(a.hit);
    EXPECT_FLOAT_EQ(a.damage, 20.0f); // at the centre: all of it
    Explosives_Falloff b = Explosives_BlastAt(2.5f, 5.0f, 20.0f);
    EXPECT_TRUE(b.hit);
    EXPECT_FLOAT_EQ(b.damage, 10.0f); // linear, so half the radius is half the damage
    Explosives_Falloff c = Explosives_BlastAt(4.9f, 5.0f, 20.0f);
    EXPECT_TRUE(c.hit);
    EXPECT_LT(c.damage, 20.0f);
    EXPECT_GT(c.damage, 0.0f);
    EXPECT_FLOAT_EQ(kExplosivesKnockback, 6.0f); // m/s
}

TEST(Explosives, NothingBeyondRadius) {
    EXPECT_FALSE(Explosives_BlastAt(5.0f, 5.0f, 20.0f).hit);  // at the radius: nothing
    EXPECT_FLOAT_EQ(Explosives_BlastAt(5.0f, 5.0f, 20.0f).damage, 0.0f);
    EXPECT_FALSE(Explosives_BlastAt(50.0f, 5.0f, 20.0f).hit); // far outside
    EXPECT_FLOAT_EQ(Explosives_BlastAt(50.0f, 5.0f, 20.0f).damage, 0.0f);
    EXPECT_FALSE(Explosives_BlastAt(0.0f, 0.0f, 20.0f).hit);  // a zero radius blasts nothing
}
#endif
