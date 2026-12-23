#include "fallstrands.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <utility>

namespace fallstrands {
namespace {

constexpr float kGravity = 9.81f;

// The face's two ends as grid corners (lower x or y first) and its outward direction.
struct FaceEdge {
    std::pair<int, int> a, b;
    int outX, outY;
};

FaceEdge EdgeOf(const s0snap::Drop& d) {
    const int i = d.i, j = d.j;
    switch (d.face) {
    case s0snap::kWest: return { { i, j }, { i, j + 1 }, -1, 0 };
    case s0snap::kEast: return { { i + 1, j }, { i + 1, j + 1 }, 1, 0 };
    case s0snap::kSouth: return { { i, j }, { i + 1, j }, 0, -1 };
    default: return { { i, j + 1 }, { i + 1, j + 1 }, 0, 1 };
    }
}

bool Wet(const s0snap::Drop& d) { return d.q > 0 && d.lipDepthM > 0; }

struct Corner {
    float sum = 0, lo = 0, hi = 0;
    int n = 0;
};

} // namespace

std::vector<Strand> Build(const s0snap::Snapshot& s, const std::vector<int64_t>& groundUm) {
    // water is drawn as drawn ground plus depth: what that adds to a height over the solver's bed of column (i, j)
    const auto lift = [&](int i, int j) {
        return groundUm.empty() ? 0.0f : (float)groundUm[(size_t)j * s.nx + i] * 1e-6f - s.at(i, j).bedM;
    };
    const auto LipTop = [&](const s0snap::Drop& d) { return d.lipBedM + d.lipDepthM + lift(d.i, d.j); };
    std::map<std::pair<int, int>, Corner> corners;
    for (const s0snap::Drop& d : s.drop) {
        if (!Wet(d)) continue;
        const FaceEdge e = EdgeOf(d);
        for (const auto& key : { e.a, e.b }) {
            Corner& c = corners[key];
            const float top = LipTop(d);
            c.lo = c.n ? std::min(c.lo, top) : top;
            c.hi = c.n ? std::max(c.hi, top) : top;
            c.sum += top;
            ++c.n;
        }
    }

    std::vector<Strand> out;
    for (const s0snap::Drop& d : s.drop) {
        if (!Wet(d)) continue;
        const FaceEdge e = EdgeOf(d);
        const auto cornerZ = [&](const std::pair<int, int>& key) {
            const Corner& c = corners.at(key);
            return c.hi - c.lo <= kJoinM ? c.sum / c.n : LipTop(d);
        };
        const float za = cornerZ(e.a), zb = cornerZ(e.b);
        const float landM = d.landM + lift(d.li, d.lj);
        const float ax = e.a.first * s.cellM, ay = e.a.second * s.cellM;
        const float dx = e.b.first * s.cellM - ax, dy = e.b.second * s.cellM - ay;

        Strand st;
        st.i = d.i;
        st.j = d.j;
        st.face = d.face;
        for (int r = 0; r <= kRows; ++r) {
            const float f = (float)r / kRows;
            for (int side = 0; side < 2; ++side) {
                const float along = (float)side;
                const float lipZ = side ? zb : za;
                const float fall = f * std::max(0.0f, lipZ - landM);
                const float lean = std::min(kMaxLeanM, std::max(0.0f, d.lipSpeed) * std::sqrt(2 * fall / kGravity));
                const Vertex at = { ax + along * dx + e.outX * lean, ay + along * dy + e.outY * lean, lipZ - fall };
                const float past = (side ? kFringeM : -kFringeM) / s.cellM; // in faces
                st.v[2 * r + side] = at;
                st.fringe[2 * r + side] = { at.x + past * dx, at.y + past * dy, at.z };
            }
        }
        out.push_back(st);
    }
    return out;
}

bool ShowsFall(const s0snap::Snapshot& s, const std::vector<Strand>& strands, float x, float y, float reach, float midZ) {
    if (!(x >= 0 && y >= 0 && x < s.nx * s.cellM && y < s.ny * s.cellM)) return false;
    for (const Strand& st : strands) {
        const float dx = 0.5f * (st.v[0].x + st.v[1].x) - x, dy = 0.5f * (st.v[0].y + st.v[1].y) - y;
        if (dx * dx + dy * dy <= reach * reach && st.v[2 * kRows].z < midZ) return true;
    }
    return false;
}

} // namespace fallstrands

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {

int SharedLipVertices(const fallstrands::Strand& a, const fallstrands::Strand& b) {
    int n = 0;
    for (int p = 0; p < 2; ++p)
        for (int r = 0; r < 2; ++r)
            n += a.v[p].x == b.v[r].x && a.v[p].y == b.v[r].y && a.v[p].z == b.v[r].z;
    return n;
}

} // namespace

TEST(FallStrands, OneStrandPerWetFaceAndNoneOnADryOne) {
    s0snap::Snapshot s = s0snap::BuildMockSnapshot();
    ASSERT_EQ(fallstrands::Build(s).size(), 13u);
    s.drop[3].q = 0;
    s.drop[7].lipDepthM = 0;
    const auto strands = fallstrands::Build(s);
    ASSERT_EQ(strands.size(), 11u);
    for (const fallstrands::Strand& st : strands) {
        EXPECT_NE(st.j, s.drop[3].j);
        EXPECT_NE(st.j, s.drop[7].j);
    }
}

TEST(FallStrands, TheOldSheetGivesWayOnlyToStrandsOfThatFall) {
    s0snap::Snapshot s = s0snap::BuildMockSnapshot(); // lip at x = 80, y 58..71, from 19.2 m to 12.8 m
    const auto strands = fallstrands::Build(s);
    EXPECT_TRUE(fallstrands::ShowsFall(s, strands, 80.0f, 64.5f, 8.0f, 16.0f));
    EXPECT_FALSE(fallstrands::ShowsFall(s, strands, 40.0f, 64.5f, 8.0f, 16.0f));   // another fall in the box
    EXPECT_FALSE(fallstrands::ShowsFall(s, strands, 80.0f, 64.5f, 8.0f, 12.0f));   // only a step above this fall
    EXPECT_FALSE(fallstrands::ShowsFall(s, strands, 130.0f, 64.5f, 80.0f, 16.0f)); // its lip outside the box
    for (s0snap::Drop& d : s.drop) d.q = 0;                                        // no water at the lip yet
    EXPECT_FALSE(fallstrands::ShowsFall(s, fallstrands::Build(s), 80.0f, 64.5f, 8.0f, 16.0f));
}

TEST(FallStrands, LipHasNoGapAndTheRunHasNoHoles) {
    s0snap::Snapshot s = s0snap::BuildMockSnapshot();
    const auto strands = fallstrands::Build(s);
    for (size_t k = 1; k < strands.size(); ++k) {
        EXPECT_EQ(SharedLipVertices(strands[k - 1], strands[k]), 1) << k;
        for (int r = 0; r <= fallstrands::kRows; ++r) {
            EXPECT_FLOAT_EQ(strands[k - 1].v[2 * r + 1].y, strands[k].v[2 * r].y) << k << " row " << r;
            EXPECT_FLOAT_EQ(strands[k - 1].v[2 * r + 1].x, strands[k].v[2 * r].x) << k << " row " << r;
            EXPECT_FLOAT_EQ(strands[k - 1].v[2 * r + 1].z, strands[k].v[2 * r].z) << k << " row " << r;
        }
    }
}

TEST(FallStrands, NearHeightsJoinAndAHigherFaceSplits) {
    s0snap::Snapshot s = s0snap::BuildMockSnapshot();
    s.drop[5].lipDepthM += 0.1f;
    auto strands = fallstrands::Build(s);
    EXPECT_EQ(SharedLipVertices(strands[4], strands[5]), 1);
    s.drop[5].lipDepthM += 1.0f;
    strands = fallstrands::Build(s);
    EXPECT_EQ(SharedLipVertices(strands[4], strands[5]), 0);
    EXPECT_EQ(SharedLipVertices(strands[5], strands[6]), 0);
}

TEST(FallStrands, WidthIsTheLipCellWhateverTheFlow) {
    s0snap::Snapshot s = s0snap::BuildMockSnapshot();
    const float q[] = { 0.001f, 0.15f, 0.3f, 2.0f };
    for (int k = 0; k < 4; ++k) s.drop[k].q = q[k];
    const auto strands = fallstrands::Build(s);
    for (int k = 0; k < 4; ++k)
        for (int r = 0; r <= fallstrands::kRows; ++r)
            EXPECT_NEAR(strands[k].v[2 * r + 1].y - strands[k].v[2 * r].y, s.cellM, 1e-5f) << k << " row " << r;
}

TEST(FallStrands, SoftEdgesReachOverTheNeighbours) {
    const s0snap::Snapshot s = s0snap::BuildMockSnapshot();
    const auto strands = fallstrands::Build(s);
    for (const fallstrands::Strand& st : strands)
        for (int r = 0; r <= fallstrands::kRows; ++r) {
            EXPECT_NEAR(st.v[2 * r].y - st.fringe[2 * r].y, fallstrands::kFringeM, 1e-5f);
            EXPECT_NEAR(st.fringe[2 * r + 1].y - st.v[2 * r + 1].y, fallstrands::kFringeM, 1e-5f);
            for (int side = 0; side < 2; ++side) {
                EXPECT_EQ(st.fringe[2 * r + side].x, st.v[2 * r + side].x);
                EXPECT_EQ(st.fringe[2 * r + side].z, st.v[2 * r + side].z);
            }
        }
    for (size_t k = 1; k < strands.size(); ++k)
        EXPECT_GT(strands[k - 1].fringe[3].y, strands[k].v[2].y) << k;
}

TEST(FallStrands, FallsToTheLandingWithCappedLeanOnEveryFace) {
    s0snap::Snapshot s = s0snap::BuildMockSnapshot();
    const float outX[] = { -1, 1, 0, 0 }, outY[] = { 0, 0, -1, 1 };
    for (size_t k = 0; k < s.drop.size(); ++k) {
        s.drop[k].face = (uint8_t)(k % 4);
        s.drop[k].lipSpeed = 5.0f; // a throw far over the cap
    }
    const auto strands = fallstrands::Build(s);
    ASSERT_EQ(strands.size(), s.drop.size());
    for (size_t k = 0; k < strands.size(); ++k) {
        const auto& v = strands[k].v;
        const int face = strands[k].face;
        for (size_t p = 0; p < v.size(); ++p) {
            const float lean = (v[p].x - v[p % 2].x) * outX[face] + (v[p].y - v[p % 2].y) * outY[face];
            EXPECT_GE(lean, 0);
            EXPECT_LE(lean, fallstrands::kMaxLeanM + 1e-5f);
            if (p >= 2) EXPECT_LT(v[p].z, v[p - 2].z);
        }
        EXPECT_FLOAT_EQ(v[2 * fallstrands::kRows].z, s.drop[k].landM);
        EXPECT_FLOAT_EQ(v[2 * fallstrands::kRows + 1].z, s.drop[k].landM);
    }
}

TEST(FallStrands, LipAndFootSitOnTheDrawnGround) {
    const s0snap::Snapshot s = s0snap::BuildMockSnapshot();
    const s0snap::Drop& d = s.drop[0];
    std::vector<int64_t> groundUm(s.col.size());
    for (size_t q = 0; q < s.col.size(); ++q) groundUm[q] = std::llround((double)s.col[q].bedM * 1e6);
    groundUm[(size_t)d.j * s.nx + d.i] += 125000; // drawn over the solver's bed at the lip,
    groundUm[(size_t)d.lj * s.nx + d.li] -= 100000; // under it at the foot
    const auto was = fallstrands::Build(s), now = fallstrands::Build(s, groundUm);
    EXPECT_NEAR(now[0].v[0].z - was[0].v[0].z, 0.125f, 1e-5f);
    EXPECT_NEAR(now[0].v[2 * fallstrands::kRows].z - was[0].v[2 * fallstrands::kRows].z, -0.1f, 1e-5f);
}

TEST(FallStrands, Deterministic) {
    const s0snap::Snapshot s = s0snap::BuildMockSnapshot();
    const auto a = fallstrands::Build(s), b = fallstrands::Build(s);
    ASSERT_EQ(a.size(), b.size());
    for (size_t k = 0; k < a.size(); ++k)
        for (size_t p = 0; p < a[k].v.size(); ++p) {
            EXPECT_EQ(a[k].v[p].x, b[k].v[p].x);
            EXPECT_EQ(a[k].v[p].y, b[k].v[p].y);
            EXPECT_EQ(a[k].v[p].z, b[k].v[p].z);
        }
}
#endif
