#include "taa.h"
#include "world.h" // Planetoid: toLocalD / toWorldD / dirToLocal / dirToWorld (the double pose of the body)
#include <algorithm>
#include <cmath>
#include <cstring>

namespace Taa {

namespace {
    struct M4 { double a[4][4]; };
    M4 Mul(const M4& A, const M4& B) {
        M4 r;
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) {
                double s = 0.0;
                for (int k = 0; k < 4; ++k) s += A.a[i][k] * B.a[k][j];
                r.a[i][j] = s;
            }
        return r;
    }
    Vector3 V3(const float* v) { return { v[0], v[1], v[2] }; }
}

double Halton(int index, int base) {
    double f = 1.0, r = 0.0;
    for (int i = std::max(index, 1); i > 0; i /= base) { f /= base; r += f * (i % base); }
    return r;
}

int PhaseCount(int renderW, int renderH, int outW, int outH) {
    const double render = std::max(1.0, (double)renderW * renderH), out = std::max(1.0, (double)outW * outH);
    return std::clamp((int)std::lround(8.0 * std::max(1.0, out / render)), 8, 32);
}

void Jitter(int frameIndex, int phases, float& jx, float& jy) {
    const int i = (std::max(frameIndex, 0) % std::max(phases, 1)) + 1; // Halton's index 0 is the origin: start at 1
    jx = (float)(Halton(i, 2) - 0.5);
    jy = (float)(Halton(i, 3) - 0.5);
}

void ApplyJitter(Matrix& proj, float jx, float jy, int renderW, int renderH) {
    proj.m8 -= 2.0f * jx / (float)std::max(renderW, 1);
    proj.m9 -= 2.0f * jy / (float)std::max(renderH, 1);
}

Pose PoseFromView(const Matrix& v, const Vector3& eye, float m0, float m5, float nearZ) {
    Pose p;
    p.eye[0] = eye.x; p.eye[1] = eye.y; p.eye[2] = eye.z;
    p.right[0] = v.m0; p.right[1] = v.m4; p.right[2] = v.m8;
    p.up[0] = v.m1;    p.up[1] = v.m5;    p.up[2] = v.m9;
    p.back[0] = v.m2;  p.back[1] = v.m6;  p.back[2] = v.m10;
    p.m0 = m0; p.m5 = m5; p.nearZ = nearZ;
    return p;
}

Stored Store(const Planetoid* body, const DVec3& renderOrigin, const Pose& cur) {
    Stored s;
    s.valid = true;
    s.body = body ? body->id : 0ull;
    const DVec3 eyeWorld = renderOrigin + DVec3(cur.eye[0], cur.eye[1], cur.eye[2]);
    const DVec3 eyeLocal = body ? body->toLocalD(eyeWorld) : eyeWorld;
    s.eyeLocal[0] = eyeLocal.x; s.eyeLocal[1] = eyeLocal.y; s.eyeLocal[2] = eyeLocal.z;
    const float* axes[3] = { cur.right, cur.up, cur.back };
    for (int k = 0; k < 3; ++k) {
        const Vector3 d = body ? body->dirToLocal(V3(axes[k])) : V3(axes[k]);
        s.axesLocal[k * 3 + 0] = d.x; s.axesLocal[k * 3 + 1] = d.y; s.axesLocal[k * 3 + 2] = d.z;
    }
    s.m0 = cur.m0; s.m5 = cur.m5; s.nearZ = cur.nearZ;
    return s;
}

Pose PoseNow(const Stored& s, const Planetoid* body, const DVec3& renderOrigin) {
    Pose p;
    const DVec3 local(s.eyeLocal[0], s.eyeLocal[1], s.eyeLocal[2]);
    const DVec3 r = (body ? body->toWorldD(local) : local) - renderOrigin;
    p.eye[0] = r.x; p.eye[1] = r.y; p.eye[2] = r.z;
    float* axes[3] = { p.right, p.up, p.back };
    for (int k = 0; k < 3; ++k) {
        const Vector3 l = V3(&s.axesLocal[k * 3]);
        const Vector3 d = body ? body->dirToWorld(l) : l;
        axes[k][0] = d.x; axes[k][1] = d.y; axes[k][2] = d.z;
    }
    p.m0 = s.m0; p.m5 = s.m5; p.nearZ = s.nearZ;
    return p;
}

Matrix Reprojection(const Pose& p, const Pose& c) {
    // clip(cur) -> cur view: the inverse of the reversed projection ((x m0, y m5, near w, -z) for a view point (x, y, z, w)).
    const M4 pinv = {{ { 1.0 / c.m0, 0, 0, 0 }, { 0, 1.0 / c.m5, 0, 0 }, { 0, 0, 0, -1.0 }, { 0, 0, 1.0 / c.nearZ, 0 } }};
    // cur view -> the world, relative to the PREVIOUS eye: the eye difference is small whatever the distance to the origin.
    const double d[3] = { c.eye[0] - p.eye[0], c.eye[1] - p.eye[1], c.eye[2] - p.eye[2] };
    const M4 w = {{ { c.right[0], c.up[0], c.back[0], d[0] }, { c.right[1], c.up[1], c.back[1], d[1] },
                    { c.right[2], c.up[2], c.back[2], d[2] }, { 0, 0, 0, 1 } }};
    // the world (relative to the previous eye) -> the previous view, then the previous projection.
    const M4 v = {{ { p.right[0], p.right[1], p.right[2], 0 }, { p.up[0], p.up[1], p.up[2], 0 },
                    { p.back[0], p.back[1], p.back[2], 0 }, { 0, 0, 0, 1 } }};
    const M4 pp = {{ { p.m0, 0, 0, 0 }, { 0, p.m5, 0, 0 }, { 0, 0, 0, p.nearZ }, { 0, 0, -1.0, 0 } }};
    const M4 m = Mul(pp, Mul(v, Mul(w, pinv)));
    Matrix out;
    for (int col = 0; col < 4; ++col)
        for (int row = 0; row < 4; ++row) MatAt(out, row, col) = (float)m.a[row][col];
    return out;
}

bool IsCut(const Pose& p, const Pose& c, double dt) {
    const double d0 = c.eye[0] - p.eye[0], d1 = c.eye[1] - p.eye[1], d2 = c.eye[2] - p.eye[2];
    const double dot = (double)c.back[0] * p.back[0] + (double)c.back[1] * p.back[1] + (double)c.back[2] * p.back[2];
    return d0 * d0 + d1 * d1 + d2 * d2 > 50.0 * 50.0 || dot < 0.5 /* cos 60 degrees */ || dt > 0.25;
}

float HiZGuard(float base, float eyeStep) {
    if (!(eyeStep > 0.0f)) return base; // also NaN
    return std::max(base, 24.0f * eyeStep);
}

bool ReprojectNdc(const Matrix& m, float x, float y, float d, float& px, float& py) {
    const double c[4] = { x, y, d, 1.0 };
    double r[4];
    for (int row = 0; row < 4; ++row) r[row] = (double)MatAt(m, row, 0) * c[0] + MatAt(m, row, 1) * c[1] + MatAt(m, row, 2) * c[2] + MatAt(m, row, 3) * c[3];
    if (!(r[3] > 1e-12)) return false;
    px = (float)(r[0] / r[3]); py = (float)(r[1] / r[3]);
    return true;
}

float SampleWeight(float dx, float dy, float jx, float jy) {
    const float ex = dx - jx, ey = dy - jy;
    return std::exp(-2.29f * (ex * ex + ey * ey));
}

float BlendWeight(bool historyUsable) { return historyUsable ? kCurrentWeight : 1.0f; }

float MotionFactor(const Matrix& m) {
    // reproj column 2 = eye step over the current near plane; 4x4 trace = 2 + 2 cos(turn).
    const double tr = (double)MatAt(m, 0, 0) + MatAt(m, 1, 1) + MatAt(m, 2, 2) + MatAt(m, 3, 3);
    const double turn = std::acos(std::clamp((tr - 2.0) * 0.5, -1.0, 1.0)); // rad
    const double ux = MatAt(m, 0, 2), uy = MatAt(m, 1, 2), uz = MatAt(m, 3, 2);
    const double u = std::sqrt(ux * ux + uy * uy + uz * uz); // near-plane units
    const double s = std::clamp((u - 0.1) / 0.95, 0.0, 1.0);
    const double a = std::clamp((turn - 0.008726646) / 0.078539816, 0.0, 1.0); // 0.5 deg .. 5 deg
    return (float)(1.0 + 1.5 * (1.0 - std::max(s, a))); // 2.5 still .. 1 moving
}

bool Disoccluded(float expected, float farthestPrev) { return farthestPrev * 0.98f > expected; }

} // namespace Taa

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#3410): the jitter sequence and the reprojection; no GL ----
#include <gtest/gtest.h>
#include <raymath.h>
#include <set>
#include <utility>

namespace {
using namespace Taa;

struct H4 { double v[4]; };
// A column-vector product with a raylib Matrix (field mN: column N / 4, row N % 4).
H4 Apply(const Matrix& m, const H4& x) {
    H4 r;
    for (int row = 0; row < 4; ++row) r.v[row] = MatAt(m, row, 0) * x.v[0] + MatAt(m, row, 1) * x.v[1] + MatAt(m, row, 2) * x.v[2] + MatAt(m, row, 3) * x.v[3];
    return r;
}
// A world point (render space) -> this camera's un-jittered clip coordinates.
H4 Clip(const Pose& p, const double w[3]) {
    const double d[3] = { w[0] - p.eye[0], w[1] - p.eye[1], w[2] - p.eye[2] };
    double v[3];
    for (int k = 0; k < 3; ++k) {
        const float* ax = k == 0 ? p.right : k == 1 ? p.up : p.back;
        v[k] = ax[0] * d[0] + ax[1] * d[1] + ax[2] * d[2];
    }
    return { { p.m0 * v[0], p.m5 * v[1], p.nearZ, -v[2] } };
}
Pose Yawed(double eyeX, double eyeY, double eyeZ, double yawDeg) { // looking along -back, turned about +y
    Pose p;
    const double a = yawDeg * 3.14159265358979 / 180.0;
    p.eye[0] = eyeX; p.eye[1] = eyeY; p.eye[2] = eyeZ;
    p.right[0] = (float)cos(a); p.right[2] = (float)-sin(a);
    p.back[0] = (float)sin(a);  p.back[2] = (float)cos(a);
    p.m0 = 0.75f; p.m5 = 1.3f; p.nearZ = 0.05f;
    return p;
}
void ExpectSameNdc(const H4& a, const H4& b, double tol) {
    EXPECT_NEAR(a.v[0] / a.v[3], b.v[0] / b.v[3], tol);
    EXPECT_NEAR(a.v[1] / a.v[3], b.v[1] / b.v[3], tol);
    EXPECT_NEAR(a.v[2] / a.v[3], b.v[2] / b.v[3], tol * 0.01 + 1e-9); // reverse-Z depth near / w
}
}

TEST(Taa, HaltonMatchesTheKnownRadicalInverses) {
    EXPECT_DOUBLE_EQ(Halton(1, 2), 0.5);
    EXPECT_DOUBLE_EQ(Halton(2, 2), 0.25);
    EXPECT_DOUBLE_EQ(Halton(3, 2), 0.75);
    EXPECT_DOUBLE_EQ(Halton(4, 2), 0.125);
    EXPECT_NEAR(Halton(1, 3), 1.0 / 3.0, 1e-15);
    EXPECT_NEAR(Halton(2, 3), 2.0 / 3.0, 1e-15);
    EXPECT_NEAR(Halton(3, 3), 1.0 / 9.0, 1e-15);
}

TEST(Taa, JitterStaysInsideAPixelAndRepeatsPerPhase) {
    for (int phases : { 8, 18, 32 }) {
        std::set<std::pair<float, float>> seen;
        for (int f = 0; f < phases * 3; ++f) {
            float jx, jy; Jitter(f, phases, jx, jy);
            EXPECT_GE(jx, -0.5f); EXPECT_LE(jx, 0.5f);
            EXPECT_GE(jy, -0.5f); EXPECT_LE(jy, 0.5f);
            float kx, ky; Jitter(f + phases, phases, kx, ky);
            EXPECT_EQ(jx, kx); EXPECT_EQ(jy, ky);
            seen.insert({ jx, jy });
        }
        EXPECT_EQ((int)seen.size(), phases) << "every phase is a different offset";
    }
    float jx, jy; Jitter(0, 8, jx, jy);
    EXPECT_FLOAT_EQ(jx, 0.0f);                 // Halton(1, 2) - 0.5
    EXPECT_NEAR(jy, 1.0 / 3.0 - 0.5, 1e-6);
}

TEST(Taa, PhaseCountFollowsTheUpscaleRatio) {
    EXPECT_EQ(PhaseCount(1920, 1080, 1920, 1080), 8);
    EXPECT_EQ(PhaseCount(1280, 720, 1920, 1080), 18);   // 67 % per side: 8 x 2.25
    EXPECT_EQ(PhaseCount(960, 540, 1920, 1080), 32);    // 50 %: 8 x 4
    EXPECT_EQ(PhaseCount(480, 270, 1920, 1080), 32);    // capped
    EXPECT_EQ(PhaseCount(2560, 1440, 1920, 1080), 8);   // never below 8
}

TEST(Taa, TheJitterShiftsTheImageByTheGivenRenderPixelsAndLeavesDepthAlone) {
    // The reversed projection SceneTarget_ApplyProjection builds, then the jitter.
    Matrix p = {};
    p.m0 = 0.75f; p.m5 = 1.3f; p.m14 = 0.05f; p.m11 = -1.0f;
    const Matrix plain = p;
    const int W = 640, Hh = 360;
    ApplyJitter(p, 0.25f, -0.4f, W, Hh);
    const double view[4] = { 3.0, -2.0, -10.0, 1.0 }; // x, y, z (-z in front), w
    auto project = [&](const Matrix& m) {
        const H4 c = Apply(m, { { view[0], view[1], view[2], view[3] } });
        return H4{ { c.v[0] / c.v[3], c.v[1] / c.v[3], c.v[2] / c.v[3], 1.0 } };
    };
    const H4 a = project(plain), b = project(p);
    EXPECT_NEAR((b.v[0] - a.v[0]) * W * 0.5, 0.25, 1e-4) << "x: +0.25 px right";
    EXPECT_NEAR((b.v[1] - a.v[1]) * Hh * 0.5, -0.4, 1e-4) << "y: 0.4 px down";
    EXPECT_DOUBLE_EQ(b.v[2], a.v[2]) << "depth is not touched";
    EXPECT_EQ(p.m14, plain.m14); EXPECT_EQ(p.m11, plain.m11);
    Matrix none = plain; ApplyJitter(none, 0.0f, 0.0f, W, Hh);
    EXPECT_EQ(0, std::memcmp(&none, &plain, sizeof none)) << "no jitter: the matrix is unchanged bit for bit";
}

TEST(Taa, ReprojectionOfAStaticPointLandsOnItsPreviousClipPosition) {
    const Pose prev = Yawed(10.0, 1.7, -4.0, 0.0);
    Pose cur = Yawed(12.5, 1.9, -6.0, 14.0);
    cur.m0 = 0.7f; cur.m5 = 1.2f; // a changed field of view needs no special handling
    const Matrix rp = Reprojection(prev, cur);
    const double pts[3][3] = { { 11.0, 1.0, -30.0 }, { 5.0, 3.0, -12.0 }, { 40.0, -2.0, -80.0 } };
    for (const auto& w : pts) ExpectSameNdc(Apply(rp, Clip(cur, w)), Clip(prev, w), 1e-5);
    const Matrix id = Reprojection(cur, cur);
    for (const auto& w : pts) ExpectSameNdc(Apply(id, Clip(cur, w)), Clip(cur, w), 1e-6);
}

TEST(Taa, ReprojectionDoesNotDependOnWhereTheRenderOriginIs) {
    // The same two cameras 1 km (and 1000 km) from the render origin: the matrix comes from the eye difference only.
    const Matrix near0 = Reprojection(Yawed(0.0, 0.0, 0.0, 0.0), Yawed(0.3, 0.0, -0.8, 2.0));
    for (double off : { 1024.0, 1.0e6 }) {
        const Matrix far = Reprojection(Yawed(off, off * 0.5, -off, 0.0), Yawed(off + 0.3, off * 0.5, -off - 0.8, 2.0));
        const float* a = &near0.m0; const float* b = &far.m0;
        for (int i = 0; i < 16; ++i) EXPECT_NEAR(a[i], b[i], 1e-5f * (1.0f + std::fabs(a[i]))) << "element " << i << " at " << off;
    }
}

TEST(Taa, AStaticBodyLocalPointKeepsItsUvAcrossARenderOriginShiftAndOneFrameOfSpinAndOrbit) {
    // A ground body 1.5e8 km out on its orbit, the player standing at 60 km from its centre (the float-precision worst case),
    // turning with the body. Frame 1 and frame 2: the body spun 0.4 deg and moved 30 m along its orbit, and the render origin
    // moved by 1024 m between them (updateFloatingOrigin). A static body-local point must land on the same uv.
    Planetoid body("taa-test", DVec3{ 1.5e11, 0.0, 0.0 }, Vector3{ 10.0f, 25.0f, -5.0f }, 1.0f, 7u, 20.0f);
    const DVec3 eyeLocal(0.0, 60000.0, 0.0), pointLocal(30.0, 60000.0, -40.0);
    const DVec3 origin1 = body.toWorldD(eyeLocal) + DVec3(3.0, 0.0, 0.0);
    // Frame 1: the camera in render space 1.7 m... (3 m from the origin), looking along the local -z (a horizontal view).
    Pose cur1;
    {
        const DVec3 e = body.toWorldD(eyeLocal) - origin1;
        cur1.eye[0] = e.x; cur1.eye[1] = e.y; cur1.eye[2] = e.z;
        const Vector3 r = body.dirToWorld({ 1, 0, 0 }), u = body.dirToWorld({ 0, 1, 0 }), b = body.dirToWorld({ 0, 0, 1 });
        cur1.right[0] = r.x; cur1.right[1] = r.y; cur1.right[2] = r.z;
        cur1.up[0] = u.x; cur1.up[1] = u.y; cur1.up[2] = u.z;
        cur1.back[0] = b.x; cur1.back[1] = b.y; cur1.back[2] = b.z;
        cur1.m0 = 0.75f; cur1.m5 = 1.33f; cur1.nearZ = 0.1f;
    }
    const Stored kept = Store(&body, origin1, cur1);
    ASSERT_TRUE(kept.valid);
    const DVec3 pointWorld1 = body.toWorldD(pointLocal);
    const double p1[3] = { (pointWorld1 - origin1).x, (pointWorld1 - origin1).y, (pointWorld1 - origin1).z };
    const H4 clip1 = Clip(cur1, p1);

    // Frame 2: the body spun and moved; the player stands at the same body-local place and view; the origin shifted.
    body.rotation.y += 0.4f;
    body.worldPos = body.worldPos + DVec3(0.0, 0.0, 30.0);
    const DVec3 origin2 = origin1 + DVec3(1024.0, -512.0, 2048.0);
    Pose cur2;
    {
        const DVec3 e = body.toWorldD(eyeLocal) - origin2;
        cur2.eye[0] = e.x; cur2.eye[1] = e.y; cur2.eye[2] = e.z;
        const Vector3 r = body.dirToWorld({ 1, 0, 0 }), u = body.dirToWorld({ 0, 1, 0 }), b = body.dirToWorld({ 0, 0, 1 });
        cur2.right[0] = r.x; cur2.right[1] = r.y; cur2.right[2] = r.z;
        cur2.up[0] = u.x; cur2.up[1] = u.y; cur2.up[2] = u.z;
        cur2.back[0] = b.x; cur2.back[1] = b.y; cur2.back[2] = b.z;
        cur2.m0 = 0.75f; cur2.m5 = 1.33f; cur2.nearZ = 0.1f;
    }
    const Pose prevInNow = PoseNow(kept, &body, origin2); // frame 1's camera, in frame 2's render space
    const DVec3 pointWorld2 = body.toWorldD(pointLocal);
    const double p2[3] = { (pointWorld2 - origin2).x, (pointWorld2 - origin2).y, (pointWorld2 - origin2).z };
    const Matrix rp = Reprojection(prevInNow, cur2);
    // The point's clip position now, reprojected, is where it was in frame 1 (a static point on the ground).
    const H4 back = Apply(rp, Clip(cur2, p2));
    EXPECT_NEAR(back.v[0] / back.v[3], clip1.v[0] / clip1.v[3], 2e-4) << "same u";
    EXPECT_NEAR(back.v[1] / back.v[3], clip1.v[1] / clip1.v[3], 2e-4) << "same v";
    // And it is a still camera: the reprojection is the identity (a grounded, standing player shows no motion).
    const Matrix naive = Reprojection(cur1, cur2); // what a render-space-stored previous camera would give
    const H4 smear = Apply(naive, Clip(cur2, p2));
    EXPECT_GT(std::fabs(smear.v[0] / smear.v[3] - clip1.v[0] / clip1.v[3]) + std::fabs(smear.v[1] / smear.v[3] - clip1.v[1] / clip1.v[3]), 0.01)
        << "a camera kept in render space would smear (the control: the test can fail)";
}

TEST(Taa, PoseFromViewReadsRaylibsLookAtAxes) {
    const Vector3 eye = { 3.0f, 2.0f, 1.0f }, target = { 4.0f, 2.0f, 0.0f }, up = { 0, 1, 0 };
    const Pose p = PoseFromView(MatrixLookAt(eye, target, up), eye, 0.75f, 1.3f, 0.05f);
    const Vector3 vz = Vector3Normalize(Vector3Subtract(eye, target)), vx = Vector3Normalize(Vector3CrossProduct(up, vz)), vy = Vector3CrossProduct(vz, vx);
    EXPECT_NEAR(p.back[0], vz.x, 1e-6); EXPECT_NEAR(p.back[1], vz.y, 1e-6); EXPECT_NEAR(p.back[2], vz.z, 1e-6);
    EXPECT_NEAR(p.right[0], vx.x, 1e-6); EXPECT_NEAR(p.right[1], vx.y, 1e-6); EXPECT_NEAR(p.right[2], vx.z, 1e-6);
    EXPECT_NEAR(p.up[0], vy.x, 1e-6); EXPECT_NEAR(p.up[1], vy.y, 1e-6); EXPECT_NEAR(p.up[2], vy.z, 1e-6);
    // And the clip position of a point in front of it, through the same two cameras' reprojection, is the identity map.
    const Matrix id = Reprojection(p, p);
    const H4 c = { { 0.3, -0.2, 0.05, 7.0 } };
    const H4 r = Apply(id, c);
    for (int k = 0; k < 4; ++k) EXPECT_NEAR(r.v[k], c.v[k], 1e-5);
}

TEST(Taa, CutsAreTeleportsTurnsAndLongGaps) {
    const Pose a = Yawed(0, 0, 0, 0);
    EXPECT_FALSE(IsCut(a, Yawed(1.0, 0, 0, 5.0), 1.0 / 60.0));
    EXPECT_TRUE(IsCut(a, Yawed(80.0, 0, 0, 0.0), 1.0 / 60.0)) << "moved 80 m in a frame";
    EXPECT_TRUE(IsCut(a, Yawed(0, 0, 0, 90.0), 1.0 / 60.0)) << "turned 90 degrees in a frame";
    EXPECT_TRUE(IsCut(a, a, 0.5)) << "a half-second frame gap";
}

TEST(Taa, HiZGuardGrowsWithTheEyeStep) {
    EXPECT_FLOAT_EQ(HiZGuard(64.0f, 0.0f), 64.0f);
    EXPECT_FLOAT_EQ(HiZGuard(64.0f, 0.1f), 64.0f) << "walking: unchanged";
    EXPECT_FLOAT_EQ(HiZGuard(64.0f, 2.0f), 64.0f) << "2 m/frame: 48 < 64";
    EXPECT_FLOAT_EQ(HiZGuard(64.0f, 10.0f), 240.0f) << "600 m/s at 60 fps";
    EXPECT_GT(HiZGuard(64.0f, 5000.0f), 1e5f) << "a teleport disables the test";
    EXPECT_FLOAT_EQ(HiZGuard(64.0f, std::nanf("")), 64.0f);
}

TEST(Taa, StoredOnNoBodyRoundTripsInTheWorldFrame) {
    Pose cur = Yawed(5.0, 6.0, 7.0, 33.0);
    const DVec3 origin(1000.0, 2000.0, 3000.0);
    const Stored s = Store(nullptr, origin, cur);
    const Pose back = PoseNow(s, nullptr, origin + DVec3(1024.0, 0.0, 0.0)); // origin moved by 1024 m in x
    EXPECT_NEAR(back.eye[0], 5.0 - 1024.0, 1e-9);
    EXPECT_NEAR(back.eye[1], 6.0, 1e-9);
    EXPECT_NEAR(back.back[0], cur.back[0], 1e-6);
}

// The resolve shader sends (ndc.x, ndc.y, depth, 1) through the reprojection matrix: the same as the full clip position.
TEST(Taa, ReprojectNdcMatchesTheFullClipProductAndHandlesTheSky) {
    const Pose prev = Yawed(10.0, 1.7, -4.0, 0.0);
    const Pose cur = Yawed(12.5, 1.9, -6.0, 14.0);
    const Matrix rp = Reprojection(prev, cur);
    const double pts[3][3] = { { 11.0, 1.0, -30.0 }, { 5.0, 3.0, -12.0 }, { 40.0, -2.0, -80.0 } };
    for (const auto& w : pts) {
        const H4 c = Clip(cur, w), want = Clip(prev, w);
        float px = 0, py = 0;
        ASSERT_TRUE(ReprojectNdc(rp, (float)(c.v[0] / c.v[3]), (float)(c.v[1] / c.v[3]), (float)(c.v[2] / c.v[3]), px, py));
        EXPECT_NEAR(px, want.v[0] / want.v[3], 1e-4);
        EXPECT_NEAR(py, want.v[1] / want.v[3], 1e-4);
    }
    // At infinity (depth 0) only the camera's turn counts, not its movement: moving the eye leaves the lookup unchanged.
    const Pose turned = Yawed(10.0, 1.7, -4.0, 14.0), moved = Yawed(300.0, 9.0, 80.0, 14.0);
    float ax = 0, ay = 0, bx = 0, by = 0;
    ASSERT_TRUE(ReprojectNdc(Reprojection(prev, turned), 0.2f, -0.1f, 0.0f, ax, ay));
    ASSERT_TRUE(ReprojectNdc(Reprojection(Yawed(10.0, 1.7, -4.0, 0.0), moved), 0.2f, -0.1f, 0.0f, bx, by));
    EXPECT_NEAR(ax, bx, 1e-5); EXPECT_NEAR(ay, by, 1e-5);
    // A pixel straight behind the previous camera has no lookup.
    float px = 0, py = 0;
    EXPECT_FALSE(ReprojectNdc(Reprojection(Yawed(0, 0, 0, 0), Yawed(0, 0, 0, 180.0)), 0.0f, 0.0f, 0.5f, px, py));
}

// (#4829) The z row of the reprojection gives the previous frame's depth, and the test rejects only a nearer history.
TEST(Taa, DisocclusionRejectsOnlyANearerHistory) {
    const Pose prev = Yawed(10.0, 1.7, -4.0, 0.0), cur = Yawed(10.5, 1.7, -4.4, 3.0);
    const double w[3] = { 11.0, 1.0, -30.0 };
    const H4 c = Clip(cur, w), want = Clip(prev, w);
    const H4 r = Apply(Reprojection(prev, cur), { { c.v[0] / c.v[3], c.v[1] / c.v[3], c.v[2] / c.v[3], 1.0 } });
    const float expected = (float)(r.v[2] / r.v[3]), stored = (float)(want.v[2] / want.v[3]);
    EXPECT_NEAR(expected, stored, stored * 1e-4f);
    EXPECT_FALSE(Disoccluded(expected, stored)) << "the same surface";
    EXPECT_FALSE(Disoccluded(expected, stored * 1.01f)) << "1 % nearer: within the margin";
    EXPECT_TRUE(Disoccluded(expected, stored * 1.1f)) << "something stood in front";
    EXPECT_FALSE(Disoccluded(expected, stored * 0.5f)) << "a farther history is not rejected (one-sided)";
    EXPECT_TRUE(Disoccluded(0.0f, stored)) << "sky now, a surface before";
    EXPECT_FALSE(Disoccluded(0.0f, 0.0f)) << "sky both frames";
}

TEST(Taa, SampleWeightsUnJitterTheCurrentFrame) {
    EXPECT_FLOAT_EQ(SampleWeight(0, 0, 0, 0), 1.0f);
    // The sample nearest the true position weighs most: with the image shifted right by 0.4 px, content at pixel offset +1 sits at
    // +0.6 and the pixel at 0 sits at -0.4... the centre pixel's own content lies at -0.4, so the pixel at -1 (at -1.4) is farther
    // than the pixel at 0 and the pixel at +1 (at +0.6).
    EXPECT_GT(SampleWeight(0, 0, 0.4f, 0), SampleWeight(1, 0, 0.4f, 0));
    EXPECT_GT(SampleWeight(1, 0, 0.4f, 0), SampleWeight(-1, 0, 0.4f, 0));
    // The weights of a 3 x 3 neighbourhood sum to a stable total whatever the offset (no brightness change from the jitter).
    for (float j : { -0.5f, 0.0f, 0.3f, 0.5f }) {
        float s = 0.0f;
        for (int y = -1; y <= 1; ++y) for (int x = -1; x <= 1; ++x) s += SampleWeight((float)x, (float)y, j, -j);
        EXPECT_GT(s, 1.1f); EXPECT_LT(s, 1.9f);
    }
}

TEST(Taa, BlendWeightIsTheCurrentFrameAloneWithoutHistory) {
    EXPECT_FLOAT_EQ(BlendWeight(false), 1.0f);
    EXPECT_FLOAT_EQ(BlendWeight(true), kCurrentWeight);
    EXPECT_GT(kCurrentWeight, 0.0f); EXPECT_LT(kCurrentWeight, 0.5f);
}

TEST(Taa, MotionFactorIsRelaxedWhenStillAndTightensWithMotion) {
    Pose p = Yawed(10.0, 1.7, -4.0, 0.0); p.nearZ = 0.35f;
    EXPECT_NEAR(MotionFactor(Reprojection(p, p)), 2.5f, 1e-5f);
    Pose c = Yawed(10.02, 1.7, -4.0, 0.0); c.nearZ = 0.35f; // 2 cm: inside the ramp foot
    EXPECT_NEAR(MotionFactor(Reprojection(p, c)), 2.5f, 1e-4f);
    c = Yawed(10.5, 1.7, -4.0, 0.0); c.nearZ = 0.35f; // 50 cm: past the ramp
    const float moved = MotionFactor(Reprojection(p, c));
    EXPECT_GE(moved, 1.0f); EXPECT_LT(moved, 1.1f);
    c = Yawed(10.0, 1.7, -4.0, 6.0); c.nearZ = 0.35f; // 6 deg of turn
    const float turned = MotionFactor(Reprojection(p, c));
    EXPECT_GE(turned, 1.0f); EXPECT_LT(turned, 1.1f);
}
#endif
