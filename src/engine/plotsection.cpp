#include "plotsection.h"
#include <raymath.h>

const Vector3 kFaceN[6] = { { -1, 0, 0 }, { 1, 0, 0 }, { 0, -1, 0 }, { 0, 1, 0 }, { 0, 0, -1 }, { 0, 0, 1 } };
const Int3 kFaceD[6] = { { -1, 0, 0 }, { 1, 0, 0 }, { 0, -1, 0 }, { 0, 1, 0 }, { 0, 0, -1 }, { 0, 0, 1 } };

void Clip(std::vector<Vector3>& poly, Vector3 n, float d) {
    if (poly.empty()) return;
    std::vector<Vector3> out;
    for (size_t i = 0; i < poly.size(); ++i) {
        const Vector3 a = poly[i], b = poly[(i + 1) % poly.size()];
        const float da = Vector3DotProduct(n, a) - d, db = Vector3DotProduct(n, b) - d;
        if (da <= 0.0f) out.push_back(a);
        if ((da < 0.0f && db > 0.0f) || (da > 0.0f && db < 0.0f)) out.push_back(Vector3Lerp(a, b, da / (da - db)));
    }
    poly.swap(out);
}

std::vector<Vector3> CubeFace(int f) {
    // Corners of face f of the unit cube, counter-clockwise seen from outside.
    switch (f) {
        case 0: return { { 0, 0, 0 }, { 0, 0, 1 }, { 0, 1, 1 }, { 0, 1, 0 } };
        case 1: return { { 1, 0, 0 }, { 1, 1, 0 }, { 1, 1, 1 }, { 1, 0, 1 } };
        case 2: return { { 0, 0, 0 }, { 1, 0, 0 }, { 1, 0, 1 }, { 0, 0, 1 } };
        case 3: return { { 0, 1, 0 }, { 0, 1, 1 }, { 1, 1, 1 }, { 1, 1, 0 } };
        case 4: return { { 0, 0, 0 }, { 0, 1, 0 }, { 1, 1, 0 }, { 1, 0, 0 } };
        default: return { { 0, 0, 1 }, { 1, 0, 1 }, { 1, 1, 1 }, { 0, 1, 1 } };
    }
}

float PolyArea(const std::vector<Vector3>& p) {
    Vector3 s = { 0, 0, 0 };
    for (size_t i = 0; i < p.size(); ++i) s = Vector3Add(s, Vector3CrossProduct(p[i], p[(i + 1) % p.size()]));
    return 0.5f * Vector3Length(s);
}

void EmitPoly(const std::vector<Vector3>& poly, Vector3 n, Vector3 base, Color col,
              std::vector<float>& pos, std::vector<float>& nrm, std::vector<unsigned char>& colr) {
    if (poly.size() < 3) return;
    // Order the fan so its winding faces n in render space. The plot frame (east, up, north =
    // up x east) is left-handed, which mirrors winding, so the fan winds clockwise about n here.
    Vector3 cr = Vector3CrossProduct(Vector3Subtract(poly[1], poly[0]), Vector3Subtract(poly[2], poly[0]));
    const bool flip = Vector3DotProduct(cr, n) > 0.0f;
    for (size_t i = 1; i + 1 < poly.size(); ++i) {
        const Vector3 tri[3] = { poly[0], flip ? poly[i + 1] : poly[i], flip ? poly[i] : poly[i + 1] };
        for (const Vector3& v : tri) {
            const Vector3 p = Vector3Scale(Vector3Add(base, v), kCellSize);
            pos.insert(pos.end(), { p.x, p.y, p.z });
            nrm.insert(nrm.end(), { n.x, n.y, n.z });
            colr.insert(colr.end(), { col.r, col.g, col.b, col.a });
        }
    }
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(PlotSectionMesh, CubeFaceAndClip) {
    EXPECT_EQ(CubeFace(0).size(), 4);
    EXPECT_FLOAT_EQ(PolyArea(CubeFace(0)), 1.0f);
    std::vector<Vector3> poly = CubeFace(0);
    Clip(poly, { 0, 1, 0 }, 0.5f);
    EXPECT_EQ(poly.size(), 4);
}

TEST(PlotSectionMesh, SunShutPackFlags) {
    auto never = [](Int3) { return false; };
    EXPECT_FLOAT_EQ(SunShutPack(false, never, Int3{ 0, 0, 0 }, 0.1f), 0.0f);
    EXPECT_FLOAT_EQ(SunShutPack(true, never, Int3{ 0, 0, 0 }, 0.1f), 2.0f);
    EXPECT_FLOAT_EQ(SunShutPack(true, never, Int3{ 0, 0, 0 }, 1.0f), 0.0f);
    auto atDy3 = [](Int3 c) { return c.y == 3; };
    EXPECT_FLOAT_EQ(SunShutPack(true, atDy3, Int3{ 0, 0, 0 }, 1.0f), 2.0f);
}
#endif // RAYLIBGAME_UNIT_TESTS
