#ifndef EXPLOSIVES_H
#define EXPLOSIVES_H

// #4235 The blast core (crater, trees, dust, damage falloff). Parts 3-4 call Explosives_Explode;
// this module changes no save, no protocol, no items.

#include "dvec3.h"
#include "voxel.h" // TerrainEdit
#include <cstdint>

class Scene;
class Planetoid;

struct Explosives_BlastStats { // the blast's tally, for callers and tests
    int craterEdits = 0; // terrain edits applied (0 or 1)
    int creaturesHit = 0;
    int playersHit = 0;  // local and remote
};

// The crater edit: a carved sphere (CSG) of `radius` at body-local `centre`; the depth is the field's
// own (edits never reach the mantle). Cause: EditCause::Crater.
TerrainEdit Explosives_CraterEdit(Vector3 centre, float radius);

struct Explosives_Falloff { bool hit = false; float damage = 0.0f; };
// Linear falloff (GUESS, #4235): damage * (1 - dist / radius) inside the radius; nothing at or beyond it.
Explosives_Falloff Explosives_BlastAt(float dist, float radius, float damage);

constexpr float kExplosivesKnockback = 6.0f; // m/s (GUESS: the methane blast's value, survival.cpp:307)

// The blast's dust and boom at body-local `centre`: Explosives_Explode shows it here, and a joined client on ChargeFx.
void Explosives_Fx(const Planetoid& body, const Vector3& centre, float radius);

// Detonates at `centre` (absolute world space - DamageEvent::source semantics): carves the crater, clears
// trees, bursts dust, damages creatures and players within `radius` with linear falloff and knockback.
// No status effects. Returns the tally.
Explosives_BlastStats Explosives_Explode(Scene& world, Planetoid& body, DVec3 centre, float radius, float damage, uint32_t attackerSession);

#endif
