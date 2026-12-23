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
// raylib's Matrix names its fields mN with N = column * 4 + row (m12, m13, m14 the translation) but DECLARES them row by
// row (m0, m4, m8, m12, m1, ...): so a pointer walk over it is not column-major. These read and write by name.
inline float& MatAt(Matrix& m, int row, int col) {
    static float Matrix::* const f[16] = { &Matrix::m0, &Matrix::m1, &Matrix::m2, &Matrix::m3, &Matrix::m4, &Matrix::m5, &Matrix::m6, &Matrix::m7,
                                           &Matrix::m8, &Matrix::m9, &Matrix::m10, &Matrix::m11, &Matrix::m12, &Matrix::m13, &Matrix::m14, &Matrix::m15 };
    return m.*f[col * 4 + row];
}
inline float MatAt(const Matrix& m, int row, int col) { return MatAt(const_cast<Matrix&>(m), row, col); }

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
// (#4842) The Hi-Z guard distance around the eye: the pyramid was seen from where the eye was one frame ago, and the parallax
// error of a hidden-looking occluder is about eyeStep / distance, so the guard grows with the step: max(base, 24 * step). A
// teleport or respawn is a huge step, so it turns the Hi-Z test off for that frame without any extra flag. Same units as base.
float HiZGuard(float base, float eyeStep);

// (#3430, B2) The resolve's maths on the CPU, the same expressions as resources/post/taa.fs, so a unit test can pin the
// conventions the shader relies on.
// The previous frame's NDC (px, py) of a pixel with this frame's un-jittered NDC and reverse-Z depth (near / w; 0 = at infinity:
// the lookup is then by direction only). Homogeneous (ndc.x, ndc.y, depth, 1) is the clip position divided by w. False: the point
// is behind the previous camera.
bool ReprojectNdc(const Matrix& reproj, float ndcX, float ndcY, float depth, float& px, float& py);
// Weight of the render pixel at offset (dx, dy) (render pixels, +y up) from the pixel being resolved when this frame's image is
// shifted by (jx, jy): the pixel's sample sits at (dx - jx, dy - jy) from the target pixel's centre. A Gaussian that
// approximates Blackman-Harris (Karis, "High Quality Temporal Supersampling", 2014): it un-jitters the current frame.
float SampleWeight(float dx, float dy, float jx, float jy);
// The weight of the current frame in the blend: kCurrentWeight with a valid history, 1 without (a reset, or a reprojection
// that left the screen: nothing to blend with).
constexpr float kCurrentWeight = 0.07f; // GUESS (the published scene value, design 3.4): ~14 frames to converge
float BlendWeight(bool historyUsable);
// (#4829) Motion factor from the reprojection matrix: 2.5 when still, falling to 1 with motion.
// taa.fs relaxes the clip box by it; keep the GLSL mirror identical.
float MotionFactor(const Matrix& m);
// (#4829) Disocclusion, one-sided: true when last frame's depth at the reprojected spot (the farthest of its 3x3, reverse-Z)
// is over 2% nearer than the depth the point should have had there. taa.fs holds the same expression.
bool Disoccluded(float expectedDepth, float farthestPrevDepth);

} // namespace Taa

#endif
