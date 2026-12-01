#ifndef PARTICLES_H
#define PARTICLES_H

// Particles: camera-facing soft sprites for rocket exhaust, smoke, dust and debris from digging,
// wood chips, embers, rain splashes and fireflies. Each particle lives in the local frame of a body
// (a planet or moon), so it stays put on the spinning ground and across floating-origin shifts;
// gravity pulls toward that body's centre (scaled per kind; smoke rises). One pooled array (oldest
// replaced when full), updated on the main thread; drawn in two batches (alpha-blended, sorted far to
// near, lit by the day/night light times the sky they see, plus the headlamp, torches and lamps (particles.fs, #2087);
// then additive glow for fire, sparks and fireflies), depth-tested without depth writes.

#include <raylib.h>
#include "dvec3.h"

class Scene;
class Planetoid;

enum class ParticleKind : unsigned char {
    Smoke,      // grows, fades, rises and drifts
    Fire,       // additive, shrinks, yellow -> red
    Dust,       // a puff of the ground's colour, settles slowly
    Debris,     // small chunks thrown out, fall and bounce once
    Spark,      // additive, fast, falls
    Splash,     // water droplets: fall, gone on landing
    Firefly,    // additive, slow wander, blinks
    Count
};

struct ParticleBurst {
    ParticleKind kind = ParticleKind::Dust;
    Color color = WHITE;
    int count = 8;
    float size = 0.15f;            // m (start; smoke grows, fire shrinks)
    float life = 1.0f;             // s (each particle +-30%)
    float speed = 1.0f;            // m/s, along `dir` plus a random cone of `spread`
    float spread = 0.6f;           // 0 = straight along dir, 1 = any direction
    Vector3 dir = { 0, 0, 0 };     // body-local; zero (the default, #1859 L8) = away from the body centre ("up")
    Vector3 baseVel = { 0, 0, 0 }; // body-local velocity added to every particle (a moving emitter)
    // (#2770) A cell of Art's spell atlas (resources/textures/fx/spell_sprites.png, #2814: four 32 px cells in a row,
    // white, tinted by `color`) instead of the soft round sprite; -1 the round one (also while the atlas is missing).
    int sprite = -1;
};
enum ParticleSprite { kSpriteSpark = 0, kSpritePuff, kSpriteRing, kSpriteRune, kSpriteCells };

void Particles_Emit(const Planetoid& body, Vector3 local, const ParticleBurst& b);
// The same from a world-space point (absolute, double) and a world-space direction / velocity.
void Particles_EmitWorld(const Planetoid& body, const DVec3& world, const ParticleBurst& b, Vector3 worldDir, Vector3 worldBaseVel);
void Particles_Update(Scene& world, float dt);
void Particles_Draw(Scene& world);  // inside BeginMode3D (render space)
// (#2265) The sprite and the lit shader now (GL thread, at startup): compiled on the first puff, a cold driver cache made
// that frame 172 ms (an RTX 2060 laptop).
void Particles_Preload();
void Particles_Clear();
int Particles_Count();
void Particles_Unload();
// (#1126) A billboard of `size` m whose centre is `dist` m from the eye: 1 shown, falling to 0 as it nears the eye, so a
// puff drifting into the camera fades instead of filling the screen. RAYLIBGAME_PARTICLE_NEAR_FADE=0: always 1 (A/B).
float Particles_NearFade(float dist, float size);
// (#2581) Particles draw after the translucent queue (Scene::onDraw3DLate), so glass behind them does not paint over them.
// RAYLIBGAME_PARTICLES_LATE=0: before it, in onDraw3D (A/B).
bool Particles_DrawLate();
// (#2087, tests) The sky a burst emitted there sees (1 open .. 0 buried); whether the last draw lit its smoke and dust
// through particles.fs (false: RAYLIBGAME_PARTICLE_LIGHT=0, the shader failed, or none drawn).
float Particles_SkyAt(const Planetoid& body, Vector3 local);
bool Particles_LastDrawLit();
int Particles_DrawnCount(); // tests (#2140): particles past the distance and view culls in the last Particles_Draw
int Particles_SpritesDrawn(); // tests (#2770): of those, the ones drawn with an atlas cell

#endif
