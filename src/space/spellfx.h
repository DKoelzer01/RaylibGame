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
#include <vector>
#include <raylib.h>

#include "dvec3.h"

class Planetoid;
class Scene;

// The table (#2703 bursts, #2770 marks). Load replaces it only on success; the game loads it at start (and a missing file
// just means no effects).
bool SpellFx_LoadText(const std::string& text, std::string& error);
bool SpellFx_Load(const char* path = "resources/data/spellfx.txt");
int SpellFx_BurstCount(const std::string& code); // lines for a code (0: unknown, shows nothing)
int SpellFx_BurstSprite(const std::string& code, int line); // (#2770) its `sprite` atlas cell (particles.h), -1 none
bool SpellFx_HasMark(const std::string& code);
std::vector<std::string> SpellFx_Codes();        // every code with a row, sorted (visual/spellfx shows each)

// (#2770) A bolt's trail: a ribbon through where the shot was over the last `life` s, `width` m wide at the shot and
// narrowing to nothing at the tail, in the projectile row's colour, added (unlit) at `alpha` fading toward the tail.
struct SpellTrail { float life = 0.15f, width = 0.12f, alpha = 0.5f; };
constexpr float kSpellTrailMaxLife = 0.25f; // s: the history a shot keeps (15 samples at 60 Hz)
// The trail of projectile row `projId` (projectiles.txt): its own `trail` row, else `trail default`; nullptr: none.
const SpellTrail* SpellFx_TrailFor(const std::string& projId);

// The particles and ground mark of effect `code` at `local` (false: no row for that code; ignored, as the message's
// unknown codes are). (#2770) Spell particles share a budget per frame (kSpellParticlesPerFrame): past it a burst shrinks,
// so a volley of casts cannot flood the particle pool.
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
int SpellFx_RingCount();
int SpellFx_RingsMade();                 // (tests) rings started since the program began

// (#2770) The local caster's wind-up: a ring of the spell's glyphs (spellicons.txt keys: the next step's carrier and effect
// tokens) before the casting hand, facing the view, its glyphs lighting one by one and its rim drawing round as `fraction`
// 0..1 fills. Call every frame of the wind-up; a drawn frame without the call has no ring. SpellFx_CastFlash when the cast
// fires: the ring, all lit, swells and fades over kSpellFlashS. Only the local caster's (other casters' wind-ups are not
// sent to clients yet).
void SpellFx_WindUp(float fraction, const std::vector<std::string>& glyphs);
void SpellFx_CastFlash();
constexpr float kSpellFlashS = 0.25f;                      // GUESS
constexpr float kSpellWindUpRim = 0.11f;                   // m: the rim's radius (GUESS; 0.7 m from the eye)
Vector3 SpellFx_WindUpCentre(const Camera3D& cam);        // render space: around the held focus's tip
float SpellFx_GlyphAlpha(int i, int n, float fraction);   // glyph i of n: 0 until fraction i/n, 1 from (i+1)/n
int SpellFx_GlyphsDrawn();               // tests: wind-up glyphs drawn in the last SpellFx_Draw3D
int SpellFx_FlashesMade();               // tests: cast flashes started since the program began
bool SpellFx_Flashing();                 // a cast flash is showing

void SpellFx_Update(float dt);           // ages the lights, marks and rings (game time); a new frame's particle budget
void SpellFx_AddLights(Scene& world);    // the live lights into world.localLights (after it is refilled)
int SpellFx_LightCount();
// (#2770) Ground marks (scorch, frost, crystal...): a soft disc on the ground below the effect, in the row's colour, lit
// by the day like the ground (its `glow` part added unlit), fading out over its last third. At most kMaxMarks, the oldest
// dropped. Drawn in the 3D pass (depth-tested, no depth write).
// The marks, the burst rings, then the wind-up ring; once, from onDraw3DLate (after the glass, before the particles over them).
void SpellFx_Draw3D(Scene& world);
int SpellFx_MarkCount();
int SpellFx_MarksDrawn(); // tests: mark quads (lit and glow passes) past the view cull in the last SpellFx_Draw3D
void SpellFx_Clear();
// (#2918) Dots along a flight path, every spacingM metres of path length from its start (the first at distance 0, so a path
// whose length is a whole number of spacings gets its end point too), at most maxOut; returns the count. n < 2, spacingM <= 0
// or maxOut <= 0: 0. Pure: the aim preview draws one quad on each.
int SpellFx_AimDots(const DVec3* pts, int n, float spacingM, DVec3* out, int maxOut);
