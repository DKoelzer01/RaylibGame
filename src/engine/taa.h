#ifndef TAA_H
#define TAA_H

// TAA groundwork (#3410, part B1 of #1924): the maths a temporal resolve needs, with no GL, so unit tests cover it.
//   - the jitter: a Halton(2, 3) sequence in pixels of the RENDER target, applied through the projection's off-centre terms;
//   - the previous camera, kept in the ground body's frame (body-local doubles, not render space: the render origin moves
//     every 1024 m and the ground spins and orbits), and the matrix that maps this frame's un-jittered clip space to the
//     previous frame's, built from both cameras in THIS frame's render space.
// SceneTarget owns the state (scenetarget.cpp); scene.cpp feeds it the camera.
#include <raylib.h>
#include "dvec3.h"

struct Planetoid;

namespace Taa {

// Halton radical inverse of index >= 1 in the given base: (0, 1).
double Halton(int index, int base);
// Phases of the sequence: 8 at 1:1, 8 x (output area / render area) when upscaling, at most 32 (18 at 67 % per side).
int PhaseCount(int renderW, int renderH, int outW, int outH);
// Frame index -> the sub-pixel offset the image is shifted by, in render pixels, each in [-0.5, 0.5] (+x right, +y up).
void Jitter(int frameIndex, int phases, float& jx, float& jy);
// Shifts the picture by (jx, jy) render pixels: clip x gains m8 * z with w = -z, so the NDC offset is -m8 (depth, m14 and
// m11, is untouched: reverse-Z and the infinite far plane are unaffected).
void ApplyJitter(Matrix& proj, float jx, float jy, int renderW, int renderH);

// A camera in one frame of reference (this frame's render space): the eye and the axes (right, up, back = +z, as columns
// of camera-to-world) and the un-jittered reversed projection's terms (m0, m5, near).
struct Pose {
    double eye[3] = {};
    float right[3] = { 1, 0, 0 }, up[3] = { 0, 1, 0 }, back[3] = { 0, 0, 1 };
    float m0 = 1.0f, m5 = 1.0f, nearZ = 0.1f;
};
// The camera of this frame from raylib's view matrix (rotation rows are right, up, back) and the eye in render space.
Pose PoseFromView(const Matrix& view, const Vector3& eyeRender, float m0, float m5, float nearZ);

// What is kept from one frame to the next: the camera in the ground body's frame (body == 0: no body, world axes).
struct Stored {
    bool valid = false;
    unsigned long long body = 0;  // Planetoid::id
    double eyeLocal[3] = {};      // body-local (units of the body), or absolute world metres when body == 0
    float axesLocal[9] = {};      // right, up, back as directions in the body's axes
    float m0 = 1.0f, m5 = 1.0f, nearZ = 0.1f;
};
// Stores this frame's camera in the body's frame (body may be null).
Stored Store(const Planetoid* body, const DVec3& renderOrigin, const Pose& cur);
// The stored camera in the render space of a frame whose body pose and render origin are the given ones.
Pose PoseNow(const Stored& s, const Planetoid* body, const DVec3& renderOrigin);

// Maps this frame's un-jittered clip coordinates (homogeneous: (ndc.xy * w, near, w) for a pixel with depth near / w) to the
// previous frame's clip coordinates; both cameras in the same render space. Computed in doubles from the eye DIFFERENCE, so
// it is exact at any distance from the render origin. Returned as a raylib Matrix (m[c * 4 + r] = row r, column c).
Matrix Reprojection(const Pose& prev, const Pose& cur);
// The history cannot be trusted: the eye jumped more than 50 m or the view turned more than 60 degrees in one frame
// (teleport, respawn, load, warp), or the frame gap is over 0.25 s (alt-tab, a hitch). GUESS thresholds (design 3.3).
bool IsCut(const Pose& prev, const Pose& cur, double dtSeconds);

} // namespace Taa

#endif
