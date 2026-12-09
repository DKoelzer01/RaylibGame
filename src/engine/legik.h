#pragma once
// Creature leg IK (#3088): pure maths, no GL, in whatever frame the caller works in (the creature's
// animal frame or a rig's model space: src/space/creaturelegs.cpp); lengths in that frame's units.
#include <raylib.h>

namespace legik {

// Where a two-bone leg puts its knee and foot to reach `target`: the foot is pulled back onto the
// reachable ring, the knee bends toward `pole` (a direction hint, not a point).
struct TwoBone { Vector3 knee; Vector3 foot; bool reached; };
TwoBone SolveTwoBone(Vector3 hip, Vector3 target, float upper, float lower, Vector3 pole);

// One leg's stride at cycle phase `phase` (cycles, any value; the fractional part is used). `along`
// is the foot's offset along the body's travel as a fraction of the stride length (the stance slides
// backwards at ground speed), `lift` its height above the ground, `planted` whether it touches down.
struct StridePhase { float along; float lift; bool planted; float t; };
StridePhase StrideCycle(float phase, float duty);

// A quad's gait: each leg's duty factor and its phase offset within the cycle (0 left-back,
// 1 right-back, 2 left-front, 3 right-front).
struct Gait { float duty; float offset[4]; };
Gait QuadGait(float run); // run 0 walk .. 1 gallop

} // namespace legik
