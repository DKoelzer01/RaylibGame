#pragma once

// Ward and rune visuals (#2776, the magic graphics #2769): ward domes and glowing rune marks. The ward and rune rules
// themselves (#1257, #2398, #2409) come later; they call this. Domes and runes are submitted every frame by whoever owns
// them (no saved state here); hits and triggers are remembered by the caller's id for their ripple or pulse.
// Sizes in metres, times in game seconds (WardFx_Update gets the game's dt, so a paused game stops the ripples).

#include "dvec3.h"
#include <raylib.h>
#include <cstdint>
#include <string>

class Planetoid;
class Scene;

// Where a dome or rune stands. Either a render-space matrix built in double (Planetoid::localModel, or Plot::cellModel times
// a translation) during this frame's draw, or a body and a body-local point: the matrix is then built at the draw. Use the
// body form from anything that runs before the world's update (gameplay, scenario steps): render space moves with the
// player as the body orbits, so a matrix built then is a frame stale, metres off at orbital speed (visual/ward-dome).
struct WardFxAt {
    WardFxAt(const Matrix& m) : model(m) {}
    WardFxAt(const Planetoid& b, const DVec3& p) : body(&b), local(p) {}
    Matrix model{};
    const Planetoid* body = nullptr;
    DVec3 local{};
};

// A dome of `radiusM` round `at` (WardFxAt). Put it on the ground: `up` is the ground's up in its axes (the body's, for the
// body form), and the dome fades out towards the plane through its centre (no hard rim where it meets the ground). `id`
// keys its hits (any number the caller keeps stable, e.g. a part id).
void WardFx_Dome(uint32_t id, const WardFxAt& at, Vector3 up, float radiusM, uint32_t colour);
// A hit on dome `id`: a ripple runs out over the dome from `dir` (a direction from its centre, the model's axes).
void WardFx_Hit(uint32_t id, Vector3 dir);
// A rune mark: a glyph of the spell icon atlas (`glyph`, a spellicons.txt key), `sizeM` across, lying flat on the plane
// whose normal is `normal` (its axes) at `at`. `id` keys its trigger pulse.
void WardFx_Rune(uint32_t id, const WardFxAt& at, Vector3 normal, const std::string& glyph, float sizeM, uint32_t colour);
void WardFx_RuneTrigger(uint32_t id);

constexpr float kWardRippleS = 1.2f;     // s: a hit's ripple runs over the dome this long
constexpr float kWardRippleSpeed = 2.6f; // rad/s: how fast its ring runs round from the hit point (half way in 1.2 s)
constexpr int kWardMaxHits = 4;          // ripples per dome at once (the shader's array); the oldest gives way
constexpr float kRunePulseS = 0.8f;      // s: a triggered rune's flash
// The ripple's ring (angle from the hit point, rad) and strength (1 .. 0) at `age` s.
float WardFx_RippleAngle(float age);
float WardFx_RippleStrength(float age);
// A rune's glow at game time `t` (s), `sinceTrigger` s after its last trigger (negative: never): a slow breath, a flash on trigger.
float WardFx_RuneGlow(float t, float sinceTrigger);

void WardFx_Update(float dt);          // ages the hits and pulses (game time)
void WardFx_Draw3D(Scene& world);      // onDraw3DLate: draws and then forgets this frame's domes and runes
void WardFx_Clear();
int WardFx_DomesDrawn();               // tests: in the last WardFx_Draw3D
int WardFx_RunesDrawn();
int WardFx_HitCount(uint32_t id);      // tests: live ripples on a dome
