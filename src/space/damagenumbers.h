#ifndef DAMAGENUMBERS_H
#define DAMAGENUMBERS_H

// Floating combat damage numbers (#3388): ring-buffer of transient text labels that fade out.

#include "damage.h"
#include "dvec3.h"

#include <raylib.h>
#include <cstdint>
#include <string>

class Scene;
struct DamageEvent;

struct DamageNumber {
    bool used = false;
    uint64_t body = 0;
    DVec3 pos{};
    Vector3 up{0, 1, 0};
    float value = 0, extra = 0;
    DamageType type = DamageType::Blunt, extraType = DamageType::Heat;
    bool crit = false, taken = false;
    float age = 0;
    uint32_t seed = 0;
};

constexpr int kDamageNumberRing = 64;
constexpr float kDamageNumberLife = 0.8f; // s, real time

// body: Planetoid netId pos is local to; 0: absolute world
void DamageNumbers_Spawn(uint64_t body, const DVec3& pos, const Vector3& up, float value, DamageType type, float extra, DamageType extraType, bool crit, bool taken);

// Split(dealt, e.amount, e.extraAmount) then Spawn(.., p1, e.type, p2, e.extraType, ..)
void DamageNumbers_FromHit(uint64_t body, const DVec3& pos, const Vector3& up, const DamageEvent& e, float dealt, bool crit, bool taken);

// A hit on the local player: the number sits 1.0 m above the player, shifted 0.8 m toward the source along the ground (so it is not on the crosshair). playerPos and sourceWorld are absolute world; up is the player's world up.
void DamageNumbers_Taken(const DVec3& playerPos, const Vector3& up, bool hasSource, const DVec3& sourceWorld, float value, DamageType type, float extra, DamageType extraType);

// (#3473) A hit on the local player: body is the Planetoid netId the player is on, playerLocal / sourceLocal body-local (doubles:
// a planet-scale position does not fit a float). The number sits 1.0 m above the player along the local up (= playerLocal normalised,
// +Y when playerLocal is the zero vector), shifted 0.8 m toward the source along the ground. It keeps the body-local point and the
// draw applies the body's pose each frame, so it turns with the planet.
void DamageNumbers_Taken(uint64_t body, const DVec3& playerLocal, bool hasSource, const DVec3& sourceLocal, float value, DamageType type, float extra, DamageType extraType);

void DamageNumbers_Split(float dealt, float amount, float extra, float& primary, float& second);

float DamageNumbers_Alpha(float age);

void DamageNumbers_Layout(float w1, float w2, float gap, float& x1, float& x2);

void DamageNumbers_Update(float dt);
void DamageNumbers_Draw(Scene& world);
void DamageNumbers_Reset();

int DamageNumbers_Live();
int DamageNumbers_Spawned();
const DamageNumber* DamageNumbers_At(int slot); // At: nullptr when slot outside [0,64)

bool DamageNumbers_LoadText(const std::string& text);
bool DamageNumbers_Load(const char* path = "resources/data/damage_colours.txt");
Color DamageNumbers_Colour(DamageType t);

#endif // DAMAGENUMBERS_H
