#pragma once
// (#3088) Creature legs, visual only: every client works them out from the creature's drawn place; the sim, saves and
// the protocol never see them. One controller for the code models (animals.cpp DrawAnimalModel) and the .glb rigs
// (Animals_SubmitArt through RigLayout/ApplyToRig: any "shin*" node under its parent "leg*"/"thigh*" is a leg).
//   1. Stride-locked cycle: a planted foot moves back exactly as fast as the body moves on (legik::StrideCycle), the
//      stride sized to the leg (a stance sweep of 20-30 degrees) rather than the sim's gait clock, so feet never slide.
//   2. Near (kNearRange): each foot's landing is probed on the density surface; a planted foot stays locked at its
//      body-local point (Plan 11) until it lifts; the body pitches, rolls and sinks to the planted feet.
//   3. Far: the same cycle on flat ground, no probes (a few flops a leg).
// Gaits: quadrupeds walk, trot and gallop by speed (legik::QuadGait); bipeds alternate; six legs move in tripods.
#include "dvec3.h"

#include <raylib.h>
#include <cstdint>

struct Planetoid;
namespace art { struct ArtModel; struct Pose; }

namespace legs {

constexpr int kMaxLegs = 6;
constexpr float kNearRange = 35.0f; // m: full IK within (probes, locks, tilt); beyond, the flat cycle. GUESS (#3088)

// A creature's legs in its animal frame (x to its side, y up, z forward; metres before the age scale), standing.
struct Layout {
    int n = 0;
    Vector3 hip[kMaxLegs]{};          // hip joints
    float upper[kMaxLegs]{}, lower[kMaxLegs]{};
    float sole[kMaxLegs]{};           // the foot joint's height over the ground (a hoof's thickness)
    float out[kMaxLegs]{};            // the foot's neutral place sideways from under the hip (splayed legs: + outward)
    Vector3 pole[kMaxLegs]{};         // which way the knee bends
    int side[kMaxLegs]{};             // +1: x > 0
    int row[kMaxLegs]{};              // 0 front .. back
    float crouch = 0.95f;             // standing hip height over the foot = crouch * the leg's reach. GUESS
};

struct Input {
    const Planetoid* body = nullptr;
    DVec3 at;                          // body-local place, as drawn (interpolated)
    Vector3 r{ 1, 0, 0 }, u{ 0, 1, 0 }, f{ 0, 0, 1 }; // body-local unit axes of the animal frame
    float k = 1.0f;                    // age scale (the frame's metres are k world metres)
    float gait = 0.0f;                 // Animal::gait: 2 pi per simCycle metres walked
    float simCycle = 1.0f;
    float speed = 0.0f, walk = 1.0f, run = 2.0f; // m/s: now, the species' walk and run
    bool near = true;                  // within kNearRange of the camera
    bool active = true;                // false (resting, clinging): the legs ease out of IK
    double clock = 0.0;                // GameClock(): solved once per value
};

struct Result {
    float weight = 0.0f;               // how much IK to use (0: the creature's own pose)
    Vector3 foot[kMaxLegs]{};          // foot joint targets, in the tilted frame (before `figure`)
    Matrix figure{};                   // the body's tilt and height in the animal frame: draw the body through it
    float run = 0.0f;                  // 0 walk .. 1 gallop
};

// Updates creature `id`'s leg state (once per clock value) and gives this frame's targets.
void Solve(uint64_t id, const Layout& L, const Input& in, Result& out);
// The legs of a .glb rig (cached per model generation and placement). False: no legs found.
bool RigLayout(const art::ArtModel& m, const Matrix& placement, Layout& out);
// Bends the rig's leg chains in `pose` to the targets (a two-bone solve per leg, rotations about the joints).
void ApplyToRig(const art::ArtModel& m, const Matrix& placement, const Result& r, art::Pose& pose);
// Once a frame: forgets creatures not solved for a few seconds.
void EndFrame();
// Counters for the perf line (#1650): solves, probes and the time spent this frame (ms).
struct Stats { int solves = 0, probes = 0; double ms = 0.0; };
Stats LastFrameStats();

} // namespace legs
