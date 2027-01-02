#include "explosives.h"
#include "animals.h"
#include "creatures.h"
#include "audio.h"
#include "combat.h"
#include "hostserver.h"
#include "netproto.h" // kChargeFxBlast
#include "particles.h"
#include "player.h"
#include "playersession.h"
#include "scene.h"
#include "trees.h"
#include "world.h"
#include "worldtypes.h"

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

void Explosives_Fx(const Planetoid& body, const Vector3& centre, float radius) {
    ParticleBurst dust;
    dust.kind = ParticleKind::Dust; dust.color = { 110, 95, 80, 220 }; dust.count = 60;
    dust.size = 1.2f; dust.life = 4.0f; dust.speed = 7.0f; dust.spread = 0.8f;
    Particles_Emit(body, centre, dust);
    const DVec3 at = body.toWorldD(DVec3(centre));
    const float pitch = radius > 5.0f ? 1.2f : 1.6f; // a bigger charge booms lower (GUESS)
    if (const int boom = Audio_Sound("thunder_near"); boom >= 0) Audio_PlaySoundAt(boom, at, AudioBus::Effects, AudioPriority::High, 1.0f, pitch);
    else Audio_PlayAt(Sfx::Dig, at, 1.0f, 0.4f);
}

Explosives_BlastStats Explosives_Explode(Scene& world, Planetoid& body, DVec3 centre, float radius, float damage, uint32_t attackerSession) {
    Explosives_BlastStats stats;
    const Vector3 local = body.toLocalOf(centre, world.renderOrigin); // body-local

    // Crater, trees, dust: the meteor pattern (events.cpp:122-135); EditCause::Crater reused.
    const TerrainEdit c = Explosives_CraterEdit(local, radius);
    ApplyTerrainEdit(body, c, EditCause::Crater);
    stats.craterEdits = 1;
    if (body.trees) body.trees->addClearing(local, radius); // GUESS: clearing radius = blast radius
    Explosives_Fx(body, local, radius);
    Noise_Emit(body.id, local, NoiseTune::kExplosion, Animals_Clock(), kPlayerSource | attackerSession); // (#3690) a blast scares the cave
    Host_ChargeFx(body.netId, kChargeFxBlast, local, radius, 0); // the joined players near it (nobody when not hosting)

    // One event per victim: Other skips armour/dodge/parry (combat.cpp:232); source is absolute world.
    auto event = [&](float dmg) {
        DamageEvent e;
        e.amount = dmg; e.kind = DamageKind::Other; e.hasSource = true; e.source = centre;
        e.knockback = kExplosivesKnockback; e.sourceId = attackerSession; // no status effects
        return e;
    };

    // Creatures first, high index to low: Kill shifts indices (animals.cpp:911).
    for (int i = Animals_Count() - 1; i >= 0; --i) {
        if (Animals_Body(i) != body.name) continue;
        const Explosives_Falloff f = Explosives_BlastAt(Vector3Distance(Animals_Position(i), local), radius, damage);
        if (!f.hit) continue;
        Animals_HitBySession(i, event(f.damage), attackerSession);
        ++stats.creaturesHit;
    }

    // The local player (events.cpp:142), then remote ones via the hooks (animals.cpp:952-958).
    if (player.nearest == &body) {
        const Vector3 pl = body.toLocalOf(player.position, world.renderOrigin);
        const Explosives_Falloff f = Explosives_BlastAt(Vector3Distance(pl, local), radius, damage);
        if (f.hit) { Combat_Damage(LocalSession(), event(f.damage)); ++stats.playersHit; }
    }
    for (const AnimalTarget& t : gAnimalTargets) {
        Planetoid* b = Planetoid::findNet(t.body);
        if (t.session == 0 || !b || b->name != body.name) continue;
        const Explosives_Falloff f = Explosives_BlastAt(Vector3Distance(t.local, local), radius, damage);
        if (!f.hit) continue;
        if (gAnimalDamageRemote) { gAnimalDamageRemote(t.session, event(f.damage)); ++stats.playersHit; }
    }
    return stats;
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
    TerrainDeltas mantleBase;
    TerrainDeltasBuilder b2(mantleBase);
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
