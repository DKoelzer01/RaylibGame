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
