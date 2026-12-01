#pragma once

// Spell effects on each client (#2703; the spell grammar spec, phase 1, sections 4.3 and 5.1). What a cast looks like:
// the server sends a SpellFx message per effect (with F2, #2597; until then the effect hooks call these directly) and
// every client shows it here. No world state: particles (particles.h) and short-lived point lights only.
//  - Deliver: the particle bursts of an effect code, from resources/data/spellfx.txt (data, not code).
//  - Light: a point light that lasts `tenths` x 0.1 s and fades out over its last second, added to Scene::localLights
//    every frame (that list is refilled each frame).
// Positions are body-local, so a light stays on the spinning ground; the body must outlive the light (SpellFx_Clear on a
// world change).

#include <cstdint>
#include <string>
#include <raylib.h>

class Planetoid;
class Scene;

// The burst table. Load replaces the table only on success; the game loads it at start (and a missing file just means
// no particles).
bool SpellFx_LoadText(const std::string& text, std::string& error);
bool SpellFx_Load(const char* path = "resources/data/spellfx.txt");
int SpellFx_BurstCount(const std::string& code); // lines for a code (0: unknown, shows nothing)

// The particles of effect `code` at `local` (false: no bursts for that code; ignored, as the message's unknown codes are).
bool SpellFx_Deliver(const std::string& code, const Planetoid& body, Vector3 local);
// A light of radius `radiusDm` decimetres for `tenths` x 0.1 s in colour 0xRRGGBB (the mana kind's).
void SpellFx_Light(const Planetoid* body, Vector3 local, int radiusDm, int tenths, uint32_t colour);

// (#2808, SpellFx kind 2) A burst's ring: flat on the ground plane at `local` (its normal is the body's up there), growing to
// `radiusDm` decimetres in kSpellRingGrowS and gone at kSpellRingLifeS, in colour 0xRRGGBB (the mana kind's). Plain until P7.
void SpellFx_Ring(const Planetoid* body, Vector3 local, int radiusDm, uint32_t colour);
constexpr float kSpellRingGrowS = 0.3f;   // spec 6: the ring reaches the burst's radius in 0.3 s
constexpr float kSpellRingLifeS = 0.45f;  // GUESS: then it fades for 0.15 s
float SpellFx_RingRadius(float age, float radiusM);   // the rule: 0 at age 0, radiusM from kSpellRingGrowS on
float SpellFx_RingAlpha(float age);                   // 1 while it grows, then down to 0 at kSpellRingLifeS
void SpellFx_Draw3D(Scene& world);       // the live rings (inside the 3D pass, with the creatures' shots)
int SpellFx_RingCount();
int SpellFx_RingsMade();                 // (tests) rings started since the program began

void SpellFx_Update(float dt);           // ages the lights and the rings (game time)
void SpellFx_AddLights(Scene& world);    // the live lights into world.localLights (after it is refilled)
int SpellFx_LightCount();
void SpellFx_Clear();
