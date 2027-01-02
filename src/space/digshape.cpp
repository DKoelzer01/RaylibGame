#include "digshape.h"

#include <algorithm>
#include <cmath>

namespace digshape {
namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kLayerMetres = 0.5; // depth layer thickness, and max tile arc length

// Face frame: U x V = N for every face, so V is always the "up" tangent of a
// face-centre aim and the six faces tile the sphere without overlap.
const Vector3 kNormal[6] = {{1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}};
const Vector3 kAxisU[6] = {{0, 1, 0}, {0, 1, 0}, {0, 0, 1}, {0, 0, 1}, {1, 0, 0}, {1, 0, 0}};
const Vector3 kAxisV[6] = {{0, 0, 1}, {0, 0, -1}, {1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}};

double Dot(const DVec3& a, const DVec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
double Dot(const DVec3& a, const Vector3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
DVec3 ToD(const Vector3& v) { return {v.x, v.y, v.z}; }
DVec3 Normalize(const DVec3& v) {
    const double len = v.length();
    return len > 0.0 ? v * (1.0 / len) : v;
}
Vector3 ToF(const DVec3& v) { return {(float)v.x, (float)v.y, (float)v.z}; }
DVec3 Cross(const DVec3& a, const DVec3& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

// Point on the shell at shellRadius (the layer centre) at face-local angles.
DVec3 CornerPoint(double shellRadius, uint8_t face, double a, double b) {
    const DVec3 d = ToD(kNormal[face]) + ToD(kAxisU[face]) * std::tan(a) + ToD(kAxisV[face]) * std::tan(b);
    return Normalize(d) * shellRadius;
}

} // namespace

int TilesPerEdge(double radius) {
    int n = 2;
    // Smallest even n keeping the face's quarter-circumference arc per tile <= 0.5 m.
    while (radius * (kPi / 2.0) / n > kLayerMetres) n += 2;
    return n;
}

Id AimToId(double radius, const DVec3& aim, int size) {
    Id id;
    id.size = (size == 2) ? 2 : 1;
    const DVec3 dir = Normalize(aim);
    int best = 0;
    double bestDot = Dot(dir, ToD(kNormal[0]));
    for (int f = 1; f < 6; ++f) {
        const double d = Dot(dir, ToD(kNormal[f]));
        if (d > bestDot) { bestDot = d; best = f; }
    }
    id.face = (uint8_t)best;
    const int n = TilesPerEdge(radius);
    const double da = (kPi / 2.0) / n; // radians per tile
    const double a = std::atan(Dot(dir, ToD(kAxisU[best])) / bestDot);
    const double b = std::atan(Dot(dir, ToD(kAxisV[best])) / bestDot);
    id.i = (uint32_t)std::clamp((int)std::floor((a + kPi / 4.0) / da), 0, n - 1);
    id.j = (uint32_t)std::clamp((int)std::floor((b + kPi / 4.0) / da), 0, n - 1);
    if (id.size == 2) {
        // A 2x2 block is anchored on an even tile so it never straddles a quad boundary.
        id.i = std::min(id.i & ~1u, (uint32_t)(n - 2));
        id.j = std::min(id.j & ~1u, (uint32_t)(n - 2));
    }
    id.depth = (int)std::floor((aim.length() - radius) / kLayerMetres); // signed
    return id;
}

Box BoxFromId(double radius, const Id& id) {
    const int n = TilesPerEdge(radius);
    const double da = (kPi / 2.0) / n; // radians per tile
    const double a0 = -kPi / 4.0 + id.i * da;
    const double a1 = -kPi / 4.0 + (id.i + id.size) * da;
    const double b0 = -kPi / 4.0 + id.j * da;
    const double b1 = -kPi / 4.0 + (id.j + id.size) * da;
    const double midA = 0.5 * (a0 + a1);
    const double midB = 0.5 * (b0 + b1);

    const double layerCentre = radius + (id.depth + 0.5) * kLayerMetres;
    const double layerTop = radius + (id.depth + 1) * kLayerMetres;
    const DVec3 c00 = CornerPoint(layerCentre, id.face, a0, b0);
    const DVec3 c01 = CornerPoint(layerCentre, id.face, a0, b1);
    const DVec3 c10 = CornerPoint(layerCentre, id.face, a1, b0);
    const DVec3 c11 = CornerPoint(layerCentre, id.face, a1, b1);
    DVec3 centre = (c00 + c01 + c10 + c11) * 0.25;

    const DVec3 uDir = Normalize(CornerPoint(layerCentre, id.face, a1, midB) -
                                 CornerPoint(layerCentre, id.face, a0, midB));
    // Orthogonalise the V edge against U so the box is a true square, not a parallelogram.
    const DVec3 vRaw = CornerPoint(layerCentre, id.face, midA, b1) - CornerPoint(layerCentre, id.face, midA, b0);
    const DVec3 vDir = Normalize(vRaw - uDir * Dot(vRaw, uDir));

    // Lift the centre along axisUp onto the layer centre so the top reaches layerTop.
    const DVec3 upDir = Normalize(Cross(uDir, vDir));
    centre += upDir * (layerCentre - Dot(centre, upDir));

    Box box;
    box.centre = centre;
    box.axisU = ToF(uDir);
    box.axisV = ToF(vDir);
    box.axisUp = ToF(upDir);
    // Half extent is the largest corner offset along either tangent axis: the
    // box then covers the whole spherical quad, neighbours included, with no widening.
    double h = 0.0;
    for (const DVec3* c : {&c00, &c01, &c10, &c11}) {
        const DVec3 d = *c - centre;
        h = std::max(h, std::max(std::abs(Dot(d, uDir)), std::abs(Dot(d, vDir))));
    }
    // Scale the layer-centre extent to the layer's top face.
    h *= layerTop / layerCentre;
    box.halfU = h;
    box.halfV = h;
    // The bottom face is a plane, but the layer's bottom is spherical: its
    // corners sag below the bottom plane by curvature, so size halfUp from
    // the lowest bottom corner instead of a flat half layer.
    const double layerBottom = radius + id.depth * kLayerMetres;
    double minUp = layerBottom;
    const std::pair<double, double> corners[4] = {{a0, b0}, {a0, b1}, {a1, b0}, {a1, b1}};
    for (const auto& ab : corners) {
        minUp = std::min(minUp, Dot(CornerPoint(layerBottom, id.face, ab.first, ab.second), upDir));
    }
    box.halfUp = std::max(0.5 * kLayerMetres, layerCentre - minUp);
    return box;
}

Box AimBox(double radius, const DVec3& aim, int size) { return BoxFromId(radius, AimToId(radius, aim, size)); }

bool Contains(const Box& box, const DVec3& p, double eps) {
    const DVec3 d = p - box.centre;
    return std::abs(Dot(d, box.axisU)) <= box.halfU + eps &&
           std::abs(Dot(d, box.axisV)) <= box.halfV + eps &&
           std::abs(Dot(d, box.axisUp)) <= box.halfUp + eps;
}

} // namespace digshape

#ifdef RAYLIBGAME_UNIT_TESTS
#include <cstdio>
#include <vector>
#include <gtest/gtest.h>

namespace {

constexpr double kTestPi = 3.14159265358979323846;
const Vector3 kTestNormal[6] = {{1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}};
const Vector3 kTestU[6] = {{0, 1, 0}, {0, 1, 0}, {0, 0, 1}, {0, 0, 1}, {1, 0, 0}, {1, 0, 0}};
const Vector3 kTestV[6] = {{0, 0, 1}, {0, 0, -1}, {1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}};

DVec3 TestPoint(double radius, uint8_t face, double a, double b) {
    const DVec3 d{(double)kTestNormal[face].x + (double)kTestU[face].x * std::tan(a) +
                      (double)kTestV[face].x * std::tan(b),
                  (double)kTestNormal[face].y + (double)kTestU[face].y * std::tan(a) +
                      (double)kTestV[face].y * std::tan(b),
                  (double)kTestNormal[face].z + (double)kTestU[face].z * std::tan(a) +
                      (double)kTestV[face].z * std::tan(b)};
    return d * ((radius + 0.25) / d.length());
}

} // namespace

TEST(DigShape, TilesPerEdgeIsEvenAndLargestAtMostCell) {
    for (double radius : {1.0, 10.0, 100.0, 1000.0, 6371000.0}) {
        const int n = digshape::TilesPerEdge(radius);
        EXPECT_GE(n, 2);
        EXPECT_EQ(n % 2, 0);
        EXPECT_LE(radius * (kTestPi / 2.0) / n, 0.5 + 1e-12);
        if (n > 2) EXPECT_GT(radius * (kTestPi / 2.0) / (n - 2), 0.5); // smallest such even n
    }
}

TEST(DigShape, SameTileAimPointsGiveIdenticalBox) {
    const double radius = 100.0;
    const int n = digshape::TilesPerEdge(radius);
    const double da = (kTestPi / 2.0) / n;
    const double a = -kTestPi / 4.0 + (n / 2 + 0.3) * da;
    const double b = -kTestPi / 4.0 + (n / 2 + 0.6) * da;
    const digshape::Id id1 = digshape::AimToId(radius, TestPoint(radius, 0, a, b), 1);
    const digshape::Id id2 = digshape::AimToId(radius, TestPoint(radius, 0, a + 0.2 * da, b - 0.2 * da), 1);
    EXPECT_EQ(id1, id2);
    const digshape::Box box1 = digshape::BoxFromId(radius, id1);
    const digshape::Box box2 = digshape::BoxFromId(radius, id2);
    EXPECT_DOUBLE_EQ(box1.centre.x, box2.centre.x);
    EXPECT_DOUBLE_EQ(box1.centre.y, box2.centre.y);
    EXPECT_DOUBLE_EQ(box1.centre.z, box2.centre.z);
    EXPECT_DOUBLE_EQ(box1.halfU, box2.halfU);
    EXPECT_DOUBLE_EQ(box1.halfV, box2.halfV);
}

TEST(DigShape, RadialMoveChangesNoGridLine) {
    const double radius = 100.0;
    const int n = digshape::TilesPerEdge(radius);
    const double da = (kTestPi / 2.0) / n;
    const double a = -kTestPi / 4.0 + (n / 2 + 0.3) * da;
    const double b = -kTestPi / 4.0 + (n / 2 + 0.6) * da;
    const DVec3 nearPoint = TestPoint(radius, 2, a, b);
    const DVec3 farPoint = nearPoint * ((radius + 3.0) / (radius + 0.25));
    const digshape::Id idNear = digshape::AimToId(radius, nearPoint, 1);
    const digshape::Id idFar = digshape::AimToId(radius, farPoint, 1);
    EXPECT_EQ(idNear.face, idFar.face);
    EXPECT_EQ(idNear.i, idFar.i);
    EXPECT_EQ(idNear.j, idFar.j);
    EXPECT_EQ(idNear.size, idFar.size);
}

TEST(DigShape, SizeTwoAnchorsEvenAndDoublesWidth) {
    const double radius = 100.0;
    const int n = digshape::TilesPerEdge(radius);
    const double da = (kTestPi / 2.0) / n;
    // Centre of tile 2 in both axes: the centre of the 2x2 block anchored at 2.
    const double a = -kTestPi / 4.0 + 3.0 * da;
    const double b = -kTestPi / 4.0 + 3.0 * da;
    const DVec3 aim = TestPoint(radius, 0, a, b);
    const digshape::Id id2 = digshape::AimToId(radius, aim, 2);
    EXPECT_EQ(id2.size, 2);
    EXPECT_EQ(id2.i % 2u, 0u);
    EXPECT_EQ(id2.j % 2u, 0u);
    const digshape::Box wide = digshape::BoxFromId(radius, id2);
    const digshape::Box narrow = digshape::BoxFromId(radius, digshape::AimToId(radius, aim, 1));
    EXPECT_GT(wide.halfU, 1.5 * narrow.halfU);
    EXPECT_LT(wide.halfU, 2.5 * narrow.halfU);
    EXPECT_GT(wide.halfV, 1.5 * narrow.halfV);
}

TEST(DigShape, NeighboursLeaveNoGap) {
    const double radius = 100.0; // m
    const int n = digshape::TilesPerEdge(radius);
    const double da = (kTestPi / 2.0) / n; // radians per tile
    for (int face = 0; face < 6; ++face) {
        for (const int depth : {-2, -1, 0, 1, 2}) {
            for (const int size : {1, 2}) {
                // Size 2 needs an even anchor; n/2 is even at R=100. Size 1 also
                // covers the corner anchor (0, 0) as well as the centre anchor.
                std::vector<std::pair<uint32_t, uint32_t>> anchorList;
                if (size == 2) {
                    anchorList = {{(uint32_t)(n / 2), (uint32_t)(n / 2)}};
                } else {
                    anchorList = {{(uint32_t)(n / 2), (uint32_t)(n / 2)}, {0, 0}};
                }
                for (const auto& anchor : anchorList) {
                    const digshape::Id id{(uint8_t)face, anchor.first, anchor.second, depth, (uint8_t)size};
                    const digshape::Box box = digshape::BoxFromId(radius, id);
                    const double a0 = -kTestPi / 4.0 + id.i * da;
                    const double a1 = -kTestPi / 4.0 + (id.i + id.size) * da;
                    const double b0 = -kTestPi / 4.0 + id.j * da;
                    const double b1 = -kTestPi / 4.0 + (id.j + id.size) * da;
                    // Bottom and top faces of the 0.5 m layer, in m from the centre.
                    for (const double r : {radius + depth * 0.5, radius + (depth + 1) * 0.5}) {
                        for (int sa = 0; sa < 11; ++sa) {
                            for (int sb = 0; sb < 11; ++sb) {
                                const double a = a0 + (a1 - a0) * sa / 10.0;
                                const double b = b0 + (b1 - b0) * sb / 10.0;
                                // TestPoint returns radius + 0.25 m; rescale to r.
                                const DVec3 point = TestPoint(radius, id.face, a, b) * (r / (radius + 0.25));
                                EXPECT_TRUE(digshape::Contains(box, point, 1e-4))
                                    << "face " << (int)id.face << " i " << id.i << " j " << id.j
                                    << " depth " << depth;
                            }
                        }
                    }
                }
            }
        }
    }
}

 // Planner board #17828: 0.39 across a cube-corner seam; 1/3 holds only same-face.
TEST(DigShape, NeighbourOverlapPrintedSameFaceThirdSeam039) {
    const double radius = 100.0; // m
    const int n = digshape::TilesPerEdge(radius);
    const uint32_t hn = (uint32_t)(n / 2);
    struct Pair { const char* label; digshape::Id first; digshape::Id second; bool seam; };
    const std::vector<Pair> pairs = {
        {"same-face centre", {0, hn, hn, 0, 1}, {0, hn + 1, hn, 0, 1}, false},
        {"same-face corner i", {0, 0, 0, 0, 1}, {0, 1, 0, 0, 1}, false},
        {"same-face corner j", {0, 0, 0, 0, 1}, {0, 0, 1, 0, 1}, false},
        {"same-face far corner", {5, (uint32_t)(n - 1), (uint32_t)(n - 1), 0, 1}, {5, (uint32_t)(n - 2), (uint32_t)(n - 1), 0, 1}, false},
        {"seam 0-3", {0, 0, 0, 0, 1}, {3, 0, 0, 0, 1}, true},
        {"seam 0-5", {0, 0, 0, 0, 1}, {5, (uint32_t)(n - 1), (uint32_t)(n - 1), 0, 1}, true},
        {"seam 5-3", {5, (uint32_t)(n - 1), (uint32_t)(n - 1), 0, 1}, {3, 0, 0, 0, 1}, true},
    };
    for (const Pair& pair : pairs) {
        const digshape::Box box1 = digshape::BoxFromId(radius, pair.first);
        const digshape::Box neighbour = digshape::BoxFromId(radius, pair.second);
        int inside = 0;
        for (int su = 0; su < 21; ++su) {
            for (int sv = 0; sv < 21; ++sv) {
                const double u = -box1.halfU + 2.0 * box1.halfU * su / 20.0;
                const double v = -box1.halfV + 2.0 * box1.halfV * sv / 20.0;
                const DVec3 p = box1.centre + DVec3(box1.axisU) * u + DVec3(box1.axisV) * v;
                if (digshape::Contains(neighbour, p, 0.0)) ++inside;
            }
        }
        const double fraction = inside / 441.0;
        std::printf("digshape overlap %s: %.4f\n", pair.label, fraction);
        if (!pair.seam) {
            EXPECT_LE(fraction, 1.0 / 3.0) << pair.label;
        } else {
            // A true square keeps gaps closed but a Python replica measured
            // 0.384 (face 5 corner 0.383) across a seam, so 1/3 is
            // unattainable across seams without gaps; 0.39 is the measured
            // maximum plus margin, not a silent loosening.
            EXPECT_LE(fraction, 0.39) << pair.label;
        }
    }
}

TEST(DigShape, AimToIdTileAngleRangeContainsAim) {
    const double radius = 100.0;
    const double da = (kTestPi / 2.0) / digshape::TilesPerEdge(radius); // radians per tile
    auto dotV = [](const DVec3& d, const Vector3& v) {
        return d.x * (double)v.x + d.y * (double)v.y + d.z * (double)v.z;
    };
    for (const DVec3 aim : {DVec3(100.2, 1, 0), DVec3(100.2, 99, 0), DVec3(100.2, 101, 0),
                            DVec3(100.2, -3, 4), DVec3(-100.2, 2, -1), DVec3(0, 100.2, 3),
                            DVec3(0, 0, -100.2)}) {
        const digshape::Id id = digshape::AimToId(radius, aim, 1);
        const DVec3 dir = aim * (1.0 / aim.length());
        int face = 0;
        double best = dotV(dir, kTestNormal[0]);
        for (int f = 1; f < 6; ++f) {
            const double d = dotV(dir, kTestNormal[f]);
            if (d > best) { best = d; face = f; }
        }
        EXPECT_EQ(id.face, (uint8_t)face) << "aim " << aim.x << "," << aim.y << "," << aim.z;
        const double a = std::atan(dotV(dir, kTestU[face]) / dotV(dir, kTestNormal[face]));
        const double b = std::atan(dotV(dir, kTestV[face]) / dotV(dir, kTestNormal[face]));
        EXPECT_GE(a, -kTestPi / 4.0 + (double)id.i * da - 1e-12);
        EXPECT_LT(a, -kTestPi / 4.0 + (double)(id.i + 1) * da + 1e-6);
        EXPECT_GE(b, -kTestPi / 4.0 + (double)id.j * da - 1e-12);
        EXPECT_LT(b, -kTestPi / 4.0 + (double)(id.j + 1) * da + 1e-6);
    }
}

TEST(DigShape, AimToIdDepthFollowsHalfMetreSlabs) {
    // Depth counts whole 0.5 m slabs above the surface radius.
    for (const double h : {0.1, 0.4, 0.5, 0.6, 1.2, 2.3}) {
        EXPECT_EQ(digshape::AimToId(100.0, DVec3(100.0 + h, 1.0, 0.0), 1).depth,
                  (int)std::floor(h / 0.5)) << "h=" << h;
    }
    EXPECT_EQ(digshape::AimToId(100.0, DVec3(99.8, 1, 0), 1).depth, -1); // signed: below the surface
}

TEST(DigShape, BoxContainsAimAtEveryDepthLayer) {
    for (const double h : {-2.3, -1.2, -0.6, -0.2, 0.1, 0.4, 0.5, 0.6, 1.2, 2.3}) {
        const DVec3 aim(100.0 + h, 1.0, 0.0);
        const digshape::Id id = digshape::AimToId(100.0, aim, 1);
        EXPECT_EQ(id.depth, (int)std::floor((aim.length() - 100.0) / 0.5)) << "h=" << h;
        EXPECT_TRUE(digshape::Contains(digshape::BoxFromId(100.0, id), aim, 1e-4))
            << "h=" << h << " depth=" << id.depth;
    }
}

TEST(DigShape, SeamAimPointsGiveExpectedFaceAndBoxContains) {
    // Seam and corner points sit on shared edges; the lowest face / tile wins
    // the exact tie, a hair past the seam lands in the neighbouring tile.
    const double eps = 1e-3; // m
    for (const double radius : {100.0, 60000.0}) {
        const int n = digshape::TilesPerEdge(radius);
        const int hn = n / 2;
        const double da = (kTestPi / 2.0) / n; // radians per tile
        const double s = radius + 0.25;        // m, just above the surface
        auto check = [&](const DVec3& aim, int face, int i, int j) {
            // Depth follows the radial 0.5 m slabs (as in AimToIdDepthFollowsHalfMetreSlabs);
            // Cartesian seam points lie at sqrt(2)*s or sqrt(3)*s radially, not at depth 0.
            const int depth = (int)std::floor((aim.length() - radius) / 0.5);
            const digshape::Id expected{(uint8_t)face, (uint32_t)i, (uint32_t)j, depth, 1};
            const digshape::Id id = digshape::AimToId(radius, aim, 1);
            EXPECT_EQ(id, expected);
            EXPECT_EQ(digshape::AimToId(radius, aim, 1), expected); // deterministic
            EXPECT_TRUE(digshape::Contains(digshape::BoxFromId(radius, id), aim, 1e-4));
        };
        // Face seam 0-2.
        check(DVec3(s, s, 0.0), 0, n - 1, hn);
        check(DVec3(s + eps, s, 0.0), 0, n - 1, hn);
        check(DVec3(s, s + eps, 0.0), 2, hn, n - 1);
        // Tile seam in face 0 at a=0.
        const double b = -kTestPi / 4.0 + (hn + 0.5) * da;
        const double delta = eps / (radius + 0.25); // rad, 1e-3 m arc
        check(TestPoint(radius, 0, 0.0, b), 0, hn, hn);
        check(TestPoint(radius, 0, -delta, b), 0, hn - 1, hn);
        check(TestPoint(radius, 0, delta, b), 0, hn, hn);
        // Cube corner shared by faces 0, 2 and 4.
        check(DVec3(s, s, s), 0, n - 1, n - 1);
        check(DVec3(s + eps, s, s), 0, n - 1, n - 1);
        check(DVec3(s, s + eps, s), 2, n - 1, n - 1);
        check(DVec3(s, s, s + eps), 4, n - 1, n - 1);
        check(DVec3(s - eps, s, s), 2, n - 1, n - 1);
        check(DVec3(s, s - eps, s), 0, n - 1, n - 1);
        check(DVec3(s, s, s - eps), 0, n - 1, n - 1);
    }
}

TEST(DigShape, NeighbourOverlapLimitsBothRadiiAndDepths) {
    auto dotV = [](const DVec3& d, const Vector3& v) {
        return d.x * (double)v.x + d.y * (double)v.y + d.z * (double)v.z;
    };
    // Fraction of a 21x21 grid over box1 that also lies in box2.
    auto fraction = [](const digshape::Box& box1, const digshape::Box& box2) {
        int inside = 0;
        for (int su = 0; su < 21; ++su) {
            for (int sv = 0; sv < 21; ++sv) {
                const double u = -box1.halfU + 2.0 * box1.halfU * su / 20.0;
                const double v = -box1.halfV + 2.0 * box1.halfV * sv / 20.0;
                const DVec3 p = box1.centre + DVec3(box1.axisU) * u + DVec3(box1.axisV) * v;
                if (digshape::Contains(box2, p, 0.0)) ++inside;
            }
        }
        return inside / 441.0;
    };
    for (const double radius : {100.0, 60000.0}) { // m
        const int n = digshape::TilesPerEdge(radius);
        const int hn = n / 2;
        const double da = (kTestPi / 2.0) / n; // radians per tile
        for (const int depth : {-2, -1, 0, 1}) {
            auto checkPair = [&](const digshape::Id& a, const digshape::Id& b, double limit,
                                 const char* what) {
                const digshape::Box boxA = digshape::BoxFromId(radius, a);
                const digshape::Box boxB = digshape::BoxFromId(radius, b);
                const double fab = fraction(boxA, boxB);
                EXPECT_LE(fab, limit) << what << " radius=" << radius << " depth=" << depth
                                      << " fraction(a,b)=" << fab;
                const double fba = fraction(boxB, boxA);
                EXPECT_LE(fba, limit) << what << " radius=" << radius << " depth=" << depth
                                      << " fraction(b,a)=" << fba;
            };
            // Same-face, limit 1/3: mid-face neighbours on face 0.
            checkPair({0, (uint32_t)hn, (uint32_t)hn, depth, 1},
                      {0, (uint32_t)(hn + 1), (uint32_t)hn, depth, 1}, 1.0 / 3.0, "same-face mid i");
            checkPair({0, (uint32_t)hn, (uint32_t)hn, depth, 1},
                      {0, (uint32_t)hn, (uint32_t)(hn + 1), depth, 1}, 1.0 / 3.0, "same-face mid j");
            // Same-face and seam pairs at all 8 cube corners.
            for (const int sx : {-1, 1}) {
                for (const int sy : {-1, 1}) {
                    for (const int sz : {-1, 1}) {
                        const DVec3 sign{(double)sx, (double)sy, (double)sz};
                        struct CornerTile { int face; int i; int j; };
                        std::vector<CornerTile> corners;
                        for (int f = 0; f < 6; ++f) {
                            if (dotV(sign, kTestNormal[f]) != 1.0) continue; // face not at this corner
                            const int i = dotV(sign, kTestU[f]) > 0.0 ? n - 1 : 0;
                            const int j = dotV(sign, kTestV[f]) > 0.0 ? n - 1 : 0;
                            corners.push_back({f, i, j});
                            checkPair({(uint8_t)f, (uint32_t)i, (uint32_t)j, depth, 1},
                                      {(uint8_t)f, (uint32_t)(i + (i == 0 ? 1 : -1)), (uint32_t)j, depth, 1},
                                      1.0 / 3.0, "same-face corner i");
                            checkPair({(uint8_t)f, (uint32_t)i, (uint32_t)j, depth, 1},
                                      {(uint8_t)f, (uint32_t)i, (uint32_t)(j + (j == 0 ? 1 : -1)), depth, 1},
                                      1.0 / 3.0, "same-face corner j");
                        }
                        for (std::size_t a = 0; a < corners.size(); ++a) {
                            for (std::size_t b = a + 1; b < corners.size(); ++b) {
                                checkPair({(uint8_t)corners[a].face, (uint32_t)corners[a].i,
                                           (uint32_t)corners[a].j, depth, 1},
                                          {(uint8_t)corners[b].face, (uint32_t)corners[b].i,
                                           (uint32_t)corners[b].j, depth, 1},
                                          0.39, "seam corner");
                            }
                        }
                    }
                }
            }
            // Seam, limit 0.39: mid-edge tile of every pair of faces sharing an edge.
            for (int f = 0; f < 6; ++f) {
                for (int g = f + 1; g < 6; ++g) {
                    const double ndot = (double)kTestNormal[f].x * kTestNormal[g].x +
                                        (double)kTestNormal[f].y * kTestNormal[g].y +
                                        (double)kTestNormal[f].z * kTestNormal[g].z;
                    if (ndot != 0.0) continue; // opposite faces share no edge
                    const DVec3 d = DVec3((double)kTestNormal[f].x + (double)kTestNormal[g].x,
                                          (double)kTestNormal[f].y + (double)kTestNormal[g].y,
                                          (double)kTestNormal[f].z + (double)kTestNormal[g].z) *
                                    (1.0 / std::sqrt(2.0)); // Normalize(Nf + Ng)
                    auto tileOn = [&](int face) {
                        const double a = std::atan(dotV(d, kTestU[face]) / dotV(d, kTestNormal[face]));
                        const double b = std::atan(dotV(d, kTestV[face]) / dotV(d, kTestNormal[face]));
                        return std::pair<int, int>{
                            std::clamp((int)std::floor((a + kTestPi / 4.0) / da), 0, n - 1),
                            std::clamp((int)std::floor((b + kTestPi / 4.0) / da), 0, n - 1)};
                    };
                    const auto tf = tileOn(f);
                    const auto tg = tileOn(g);
                    checkPair({(uint8_t)f, (uint32_t)tf.first, (uint32_t)tf.second, depth, 1},
                              {(uint8_t)g, (uint32_t)tg.first, (uint32_t)tg.second, depth, 1},
                              0.39, "seam mid-edge");
                }
            }
        }
    }
}

TEST(DigShape, HalfUpIsHalfLayerPlusSmallSag) {
    for (const double radius : {100.0, 60000.0}) { // m
        const int n = digshape::TilesPerEdge(radius);
        const uint32_t hn = (uint32_t)(n / 2);
        // Half a 0.5 m layer is 0.25 m; curvature sag adds only a little.
        EXPECT_NEAR(digshape::BoxFromId(radius, digshape::Id{0, hn, hn, 0, 1}).halfUp, 0.25, 0.005)
            << "radius=" << radius << " size 1";
        EXPECT_NEAR(digshape::BoxFromId(radius, digshape::Id{0, hn & ~1u, hn & ~1u, 0, 2}).halfUp, 0.25, 0.005)
            << "radius=" << radius << " size 2";
    }
}

#endif // RAYLIBGAME_UNIT_TESTS
