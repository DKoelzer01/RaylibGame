#include "s0snapshot.h"

#include <algorithm>

namespace s0snap {

Snapshot BuildMockSnapshot(int64_t tick) {
    constexpr float g = 9.81f, level = 12.8f, riverBed = 19.0f, riverDepth = 0.2f, flow = 3.3f;
    constexpr int lipI = 80, j0 = 58, j1 = 70; // the lip column, the channel rows
    constexpr float q = flow / (j1 - j0 + 1), lipSpeed = q / riverDepth;

    Snapshot s;
    s.tick = tick;
    s.nx = s.ny = 128;
    s.nz = 32;
    s.col.resize((size_t)s.nx * s.ny);
    for (int j = 0; j < s.ny; ++j)
        for (int i = 0; i < s.nx; ++i) {
            Column& c = s.col[(size_t)j * s.nx + i];
            const bool channel = j >= j0 && j <= j1;
            const int dx = i - 62, dy = j - 64;
            c.bedM = 20.0f; // bank
            if (i < lipI && (dx * dx + dy * dy <= 18 * 18 || (channel && i >= 62))) { // lake, up to the foot of the fall
                c.bedM = level - 10.0f;
                c.depthM = 10.0f;
            } else if (channel && i >= lipI) { // river above the fall
                c.bedM = riverBed;
                c.depthM = riverDepth;
                c.velX = -lipSpeed;
            } else if (channel && i < 62) { // outflow to the west edge
                c.bedM = level - 0.5f;
                c.depthM = 0.5f;
                c.velX = -q / 0.5f;
            }
            if (c.depthM > 0) c.surfM = c.bedM + c.depthM;
        }

    const float top = riverBed + riverDepth, fallS = std::sqrt(2 * g * (top - level)) / g;
    const float footDown = g * fallS;

    Box3 b;
    b.x0 = 64;
    b.y0 = 48;
    b.nx = b.ny = 32;
    b.nz = s.nz;
    b.cells.resize((size_t)b.nx * b.ny * b.nz);
    for (int j = b.y0; j < b.y0 + b.ny; ++j)
        for (int i = b.x0; i < b.x0 + b.nx; ++i) {
            Column& c = s.col[(size_t)j * s.nx + i];
            c.box = 0;
            const bool falling = i == lipI - 1 && j >= j0 && j <= j1;
            for (int k = 0; k < b.nz; ++k) {
                Cell& e = b.cells[((size_t)k * b.ny + (j - b.y0)) * b.nx + (i - b.x0)];
                const float z = (float)k;
                if (z + 1 <= c.bedM) {
                    e.flags = kCellSolid;
                    continue;
                }
                e.shareM = std::max(0.0f, c.bedM - z);
                const float zf = z + e.shareM;
                if (c.depthM > 0 && zf < c.surfM) {
                    e.flags = kCellSupported;
                    e.fillM = std::min(z + 1, c.surfM) - zf;
                    e.velX = c.velX;
                } else if (falling && z < top) {
                    // the share of the fall's water in this layer: flow times the time it spends crossing it
                    // (the cell holding the lake surface counts as lake: the cell above takes the fall down to the surface)
                    const float hi = std::min(z + 1, top), lo = z - 1 < level ? level : z;
                    if (hi <= lo) continue;
                    e.fillM = q * (std::sqrt(2 * (top - lo) / g) - std::sqrt(2 * (top - hi) / g));
                    e.velX = -lipSpeed;
                    e.velZ = -std::sqrt(2 * g * (top - 0.5f * (lo + hi)));
                }
            }
            if (falling) s.air.push_back({ (uint16_t)i, (uint16_t)j, top, level, q * fallS, footDown });
        }
    s.box.push_back(std::move(b));

    for (int j = j0; j <= j1; ++j) {
        Drop d;
        d.i = lipI;
        d.j = d.lj = (uint16_t)j;
        d.li = lipI - 1;
        d.face = kWest;
        d.flags = kDropFrom3D | kDropOnWater;
        d.lipBedM = riverBed;
        d.lipDepthM = riverDepth;
        d.widthM = s.cellM;
        d.q = q;
        d.lipSpeed = lipSpeed;
        d.landM = level;
        d.footSpeed = std::sqrt(footDown * footDown + lipSpeed * lipSpeed);
        s.drop.push_back(d);
    }
    return s;
}

} // namespace s0snap

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(S0Snapshot, MockHasLakeRiverAndOneFall) {
    const s0snap::Snapshot s = s0snap::BuildMockSnapshot(7);
    ASSERT_EQ(s.tick, 7);
    ASSERT_EQ(s.col.size(), (size_t)128 * 128);
    ASSERT_EQ(s.box.size(), 1u);
    EXPECT_FLOAT_EQ(s.at(62, 64).depthM, 10.0f);     // lake
    EXPECT_LT(s.at(100, 64).velX, 0);                // river flows west
    EXPECT_TRUE(std::isnan(s.at(100, 20).surfM));    // bank is dry
    EXPECT_EQ(s.at(100, 20).box, -1);

    ASSERT_EQ(s.drop.size(), 13u);
    float flow = 0;
    for (const s0snap::Drop& d : s.drop) {
        flow += d.q * s.cellM;
        EXPECT_GT(s.at(d.i, d.j).depthM, 0);
        EXPECT_FLOAT_EQ(d.landM, s.at(d.li, d.lj).surfM);
        EXPECT_GT(d.lipBedM, d.landM);
        EXPECT_GT(d.footSpeed, d.lipSpeed);
    }
    EXPECT_NEAR(flow, 3.3f, 1e-3f);

    // a box column's cells hold its supported water and its falling water, nothing else
    const s0snap::Box3& b = s.box[0];
    ASSERT_EQ(s.air.size(), 13u);
    for (int j = b.y0; j < b.y0 + b.ny; ++j)
        for (int i = b.x0; i < b.x0 + b.nx; ++i) {
            float resting = 0, falling = 0, air = 0;
            for (int k = 0; k < b.nz; ++k) {
                const s0snap::Cell& c = b.at(i, j, k);
                EXPECT_LE(c.fillM + c.shareM, s.cellM + 1e-5f);
                (c.flags & s0snap::kCellSupported ? resting : falling) += c.fillM;
            }
            for (const s0snap::Air& a : s.air)
                if (a.i == i && a.j == j) air += a.waterM;
            EXPECT_NEAR(resting, s.at(i, j).depthM, 1e-4f) << i << "," << j;
            EXPECT_NEAR(falling, air, 1e-4f) << i << "," << j;
        }
}
#endif
