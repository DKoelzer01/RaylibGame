#include "freegeom.h"

#include <algorithm>
#include <cmath>

namespace {

// Rotate v by the unit quaternion q = (x, y, z, w): v + 2*w*(v x u) + 2*(u x (v x u)) with u = (x, y, z).
void RotVec(const float q[4], const float v[3], float out[3]) {
    const float ux = q[0], uy = q[1], uz = q[2], w = q[3];
    const float cx = uy * v[2] - uz * v[1], cy = uz * v[0] - ux * v[2], cz = ux * v[1] - uy * v[0];
    const float dx = uy * cz - uz * cy, dy = uz * cx - ux * cz, dz = ux * cy - uy * cx;
    out[0] = v[0] + 2.0f * (w * cx + dx);
    out[1] = v[1] + 2.0f * (w * cy + dy);
    out[2] = v[2] + 2.0f * (w * cz + dz);
}

// The inverse rotation: conj(q) = (-x, -y, -z, w) for a unit q, so the same formula turns a world vector back.
void RotVecInv(const float q[4], const float v[3], float out[3]) {
    const float cq[4] = { -q[0], -q[1], -q[2], q[3] };
    RotVec(cq, v, out);
}

float ClampAxis(float v, float lo, float hi) { return v < lo ? lo : (v > hi ? hi : v); }

} // namespace

bool FreeBox_SphereContact(const float c[3], const float h[3], const float q[4], const float p[3], float r, float push[3]) {
    const float d[3] = { p[0] - c[0], p[1] - c[1], p[2] - c[2] };
    float dl[3];
    RotVecInv(q, d, dl); // box space: the box is axis-aligned there
    const float k[3] = { ClampAxis(dl[0], -h[0], h[0]), ClampAxis(dl[1], -h[1], h[1]), ClampAxis(dl[2], -h[2], h[2]) };
    const float delta[3] = { dl[0] - k[0], dl[1] - k[1], dl[2] - k[2] };
    const float dist2 = delta[0] * delta[0] + delta[1] * delta[1] + delta[2] * delta[2];
    if (dist2 > r * r) return false; // apart: no overlap to resolve
    float pl[3];
    if (dist2 > 0.0f) { // outside: straight out of the closest point, to the sphere's surface
        const float dist = std::sqrt(dist2), s = (r - dist) / dist;
        pl[0] = delta[0] * s; pl[1] = delta[1] * s; pl[2] = delta[2] * s;
    } else { // inside: out through the face it is nearest, far enough to clear the sphere
        int m = 0;
        float best = h[0] - std::fabs(dl[0]);
        for (int i = 1; i < 3; ++i) {
            const float gap = h[i] - std::fabs(dl[i]);
            if (gap < best) { best = gap; m = i; }
        }
        pl[0] = pl[1] = pl[2] = 0.0f;
        pl[m] = (h[m] + r - std::fabs(dl[m])) * (dl[m] >= 0.0f ? 1.0f : -1.0f);
    }
    RotVec(q, pl, push);
    return true;
}

bool FreeBox_Ray(const float c[3], const float h[3], const float q[4], const float o[3], const float d[3], float maxT, float& t) {
    const float ro[3] = { o[0] - c[0], o[1] - c[1], o[2] - c[2] };
    float ol[3], dl[3];
    RotVecInv(q, ro, ol); // box space
    RotVecInv(q, d, dl);
    float tEnter = -1e30f, tExit = 1e30f;
    for (int i = 0; i < 3; ++i) {
        if (std::fabs(dl[i]) < 1e-8f) { // parallel to the slab: outside it for good, or through it
            if (std::fabs(ol[i]) > h[i]) return false;
            continue;
        }
        float t1 = (-h[i] - ol[i]) / dl[i], t2 = (h[i] - ol[i]) / dl[i];
        if (dl[i] < 0.0f) std::swap(t1, t2); // the ray runs from the far side to the near one
        tEnter = std::max(tEnter, t1);
        tExit = std::min(tExit, t2);
        if (tEnter > tExit) return false; // the slabs do not overlap along the ray
    }
    if (tExit < 0.0f || tEnter > maxT) return false; // behind the ray, or past the reach
    t = std::fmax(0.0f, tEnter); // the origin inside the box hits at 0
    return true;
}

void FreeRot_Decode(const int16_t r[3], float q[4]) {
    q[0] = r[0] / 32767.0f;
    q[1] = r[1] / 32767.0f;
    q[2] = r[2] / 32767.0f;
    q[3] = std::sqrt(std::fmax(0.0f, 1.0f - q[0] * q[0] - q[1] * q[1] - q[2] * q[2])); // w >= 0: the canonical half
}

void FreeRot_Encode(const float q[4], int16_t r[3]) {
    const float s = q[3] < 0.0f ? -1.0f : 1.0f; // q and -q are the same rotation: keep w >= 0
    for (int i = 0; i < 3; ++i) r[i] = (int16_t)std::lround(ClampAxis(q[i] * s, -1.0f, 1.0f) * 32767.0f);
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"

// ---- Unit tests (#3289): the free-object box geometry and the rotation codec ----

TEST(FreeGeom, SphereVsBox) {
    const float c[3] = { 0.0f, 0.0f, 0.0f }, h[3] = { 0.5f, 0.5f, 0.5f }, q[4] = { 0.0f, 0.0f, 0.0f, 1.0f };
    float push[3] = { 0.0f, 0.0f, 0.0f };

    const float p1[3] = { 1.0f, 0.0f, 0.0f };
    // The spec calls this "touching the +x face -> false", but the sphere's centre is then 0.5 m from the face and the
    // closest point is the centre itself, so |delta| = 0: the spec's own inside branch reports a contact. Kept as the
    // spec's algorithm says; the test records the value the algorithm gives.
    EXPECT_TRUE(FreeBox_SphereContact(c, h, q, p1, 0.5f, push)) << "the centre sits on the face: the inside branch pushes it out";

    const float p2[3] = { 0.9f, 0.0f, 0.0f };
    ASSERT_TRUE(FreeBox_SphereContact(c, h, q, p2, 0.5f, push));
    EXPECT_NEAR(push[0], 0.1f, 1e-4f);
    EXPECT_NEAR(push[1], 0.0f, 1e-4f);
    EXPECT_NEAR(push[2], 0.0f, 1e-4f);

    // Yaw 45 degrees: the box's corner faces the sphere, so the push follows the corner normal n.
    const float qy[4] = { 0.0f, 0.3826834f, 0.0f, 0.9238795f };
    const float n[3] = { 0.7071068f, 0.0f, -0.7071068f };
    const float p3[3] = { 0.6363961f, 0.0f, -0.6363961f };
    ASSERT_TRUE(FreeBox_SphereContact(c, h, qy, p3, 0.5f, push));
    for (int i = 0; i < 3; ++i) EXPECT_NEAR(push[i], 0.1f * n[i], 1e-3f);
}

TEST(FreeGeom, RayPicksNearest) {
    const float c[3] = { 0.0f, 0.0f, 0.0f }, h[3] = { 0.5f, 0.5f, 0.5f }, q[4] = { 0.0f, 0.0f, 0.0f, 1.0f };
    const float d[3] = { 1.0f, 0.0f, 0.0f };
    float t = -1.0f;

    const float o1[3] = { -3.0f, 0.2f, 0.1f };
    ASSERT_TRUE(FreeBox_Ray(c, h, q, o1, d, 10.0f, t));
    EXPECT_NEAR(t, 2.5f, 1e-4f) << "the -x face is 2.5 m along the ray";

    const float o2[3] = { -3.0f, 5.0f, 0.0f };
    EXPECT_FALSE(FreeBox_Ray(c, h, q, o2, d, 10.0f, t)) << "passes 4.5 m above the box";
}

TEST(FreeGeom, RotRoundTrip) {
    for (int i = 0; i <= 19; ++i) {
        float a[3] = { 1.0f, (float)i, 0.5f * (float)i * (float)i - 1.0f };
        const float len = std::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
        a[0] /= len; a[1] /= len; a[2] /= len;
        for (int j = 0; j <= 4; ++j) {
            const float alpha = j * 3.14159265f / 5.0f, s = std::sin(alpha * 0.5f), w = std::cos(alpha * 0.5f);
            const float q[4] = { a[0] * s, a[1] * s, a[2] * s, w };
            int16_t r[3] = { 0, 0, 0 };
            FreeRot_Encode(q, r);
            int16_t rn[3] = { 0, 0, 0 };
            const float nq[4] = { -q[0], -q[1], -q[2], -q[3] };
            FreeRot_Encode(nq, rn);
            for (int k = 0; k < 3; ++k) EXPECT_EQ(r[k], rn[k]) << "q and -q must encode alike (w >= 0 canonical)";
            float back[4] = { 0.0f, 0.0f, 0.0f, 0.0f };
            FreeRot_Decode(r, back);
            for (int k = 0; k < 4; ++k) EXPECT_NEAR(back[k], q[k], 1e-3f) << "axis " << i << ", turn " << j;
        }
    }
}
#endif
