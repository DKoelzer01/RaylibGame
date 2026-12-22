#ifndef CREATUREPHYS_H
#define CREATUREPHYS_H

// (#2787, spell phase 6a) A creature's mass and counter-magic data, and the pure parts of being pushed: the column of
// animals.txt, dv = impulse / mass, and one step of the velocity. Animals_Impulse (animals.h) applies it in the world.
// The counter-magic fields are data hooks (user ruling round 6 on #2578): nothing reads them yet, and no creature is
// immune, so each share stops at kCounterMax.

#include <raylib.h>
#include <string>

struct CreaturePhysics {
    float mass = 0.0f;       // kg, adult; 0 in a row: from its size (CreaturePhys_DefaultMass)
    float manaResist = 0.0f; // share of a spell it shrugs off
    float reflect = 0.0f;    // chance a spell bounces back
    float dispel = 0.0f;     // chance it ends a spell effect on it
};

namespace KnockTune {                       // (all GUESS)
constexpr float kDensity = 100.0f;          // kg per m3 of the body's box, for a row without mass=
constexpr float kCounterMax = 0.9f;         // no creature is immune (ruling round 4)
constexpr float kFriction = 10.0f;          // m/s^2 a sliding creature loses on the ground
constexpr float kMaxSpeed = 30.0f;          // m/s: the most one impulse, or a sum of them, gives
constexpr float kRest = 0.1f;               // m/s: under this on the ground it is its own again
}

// The column: "mass=60 manaresist=0.2 reflect=0.1 dispel=0.1", every key optional. false (and why) on an unknown key or a
// value that is no number or out of range; the keys before it are kept.
bool CreaturePhys_Parse(const std::string& column, CreaturePhysics& out, std::string* error = nullptr);
float CreaturePhys_DefaultMass(Vector3 size);
float CreaturePhys_MassAt(float adultMass, float age); // a young one is 0.6..1 of the size, so its mass goes by the cube
Vector3 Knock_Dv(Vector3 impulse, float mass);         // impulse (kg m/s) / mass; zero for no mass
Vector3 Knock_Add(Vector3 velocity, Vector3 dv);       // the sum, at most kMaxSpeed; a non-finite dv is ignored
// Sliding on the ground (up: the unit normal of the body there): the level speed drops by kFriction * dt, to zero.
Vector3 Knock_Friction(Vector3 velocity, Vector3 up, float dt);

#endif
