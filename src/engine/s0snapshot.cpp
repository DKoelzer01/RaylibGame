#include "s0snapshot.h"

#include <algorithm>

namespace s0snap {

bool Snapshot::BodyBandVelocity(int i, int j, float zLo, float zHi, float& vx, float& vy) const {
    if (i < 0 || i >= nx || j < 0 || j >= ny || zHi <= zLo) return false;
    const Column& c = at(i, j);
    if (c.box < 0 || c.box >= (int16_t)box.size()) return false;
    const Box3& b = box[(size_t)c.box];
    if (b.cells.empty()) return false; // a snapshot without detail: the column mean stands
    const int k0 = std::max(0, (int)std::floor(zLo / cellM)), k1 = std::min(b.nz - 1, (int)std::floor(zHi / cellM));
    double w = 0, mx = 0, my = 0;
    for (int k = k0; k <= k1; ++k) {
        const Cell& e = b.at(i, j, k);
        if ((e.flags & kCellSolid) || !(e.flags & kCellSupported) || e.fillM <= 0) continue;
        const float bot = (float)k * cellM, top = bot + e.fillM; // the water in the cell
        if (top <= c.bedM) continue; // buried under the bed (a cellar's water sits under the roof: no current)
        const float overlap = std::min(top, zHi) - std::max(bot, zLo);
        if (overlap <= 0) continue;
        const double wt = overlap; // the overlap already ends at the cell's water surface: fill is not counted twice
        w += wt;
        mx += wt * e.velX;
        my += wt * e.velY;
    }
    if (w <= 0) return false;
    vx = (float)(mx / w);
    vy = (float)(my / w);
    return true;
}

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

Section SectionAt(const Snapshot& s, float x, float y, float dx, float dy, float backM) {
    Section out;
    const float len = std::sqrt(dx * dx + dy * dy);
    if (!(len > 1e-6f) || !(s.cellM > 0)) return out;
    dx /= len;
    dy /= len;
    auto wet = [&](float px, float py) -> const Column* { // of the column under a point
        const int i = (int)std::floor(px / s.cellM), j = (int)std::floor(py / s.cellM);
        if (i < 0 || j < 0 || i >= s.nx || j >= s.ny) return nullptr;
        const Column& c = s.at(i, j);
        return c.depthM > 0 && c.surfM > c.bedM ? &c : nullptr;
    };
    out.s0 = x >= 0 && y >= 0 && x < (float)s.nx * s.cellM && y < (float)s.ny * s.cellM;
    if (!out.s0 || !wet(x, y)) return out;
    for (const float side : { 1.0f, -1.0f })
        for (int k = side > 0 ? 0 : 1; k <= kMaxHalfM; ++k) {
            const Column* c = wet(x - side * (float)k * dy, y + side * (float)k * dx);
            if (!c) break; // the bank
            out.dischargeM3s += c->depthM * (c->velX * dx + c->velY * dy);
        }
    auto surf = [&](float along, float& z) {
        const float px = x + along * dx, py = y + along * dy;
        const Column* c = wet(px, py);
        if (!c) return false;
        const float gx = px / s.cellM - 0.5f, gy = py / s.cellM - 0.5f, fx = gx - std::floor(gx), fy = gy - std::floor(gy);
        float sum = 0, w = 0;
        for (int b = 0; b < 2; ++b)
            for (int a = 0; a < 2; ++a) {
                const Column* n = wet((std::floor(gx) + (float)a + 0.5f) * s.cellM, (std::floor(gy) + (float)b + 0.5f) * s.cellM);
                const float part = (a ? fx : 1 - fx) * (b ? fy : 1 - fy);
                if (n) { sum += part * n->surfM; w += part; }
            }
        z = w > 0 ? sum / w : c->surfM;
        return true;
    };
    if (out.dischargeM3s == 0.0f) return out;
    const float on = out.dischargeM3s > 0 ? backM : -backM;
    float up, down;
    if (surf(-on, up) && surf(on, down)) {
        out.upSurfM = up;
        out.downSurfM = down;
    }
    return out;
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

// (#6647) One box column, slow below and fast above: a body in the top layer gets the fast water, in the bottom the
// slow, across the line something between, and moving the feet a little moves the mean by at most the share moved.
TEST(S0Snapshot, BodyBandTakesTheLayersTheBodySpans) {
    s0snap::Snapshot s;
    s.nx = s.ny = 1;
    s.nz = 4;
    s.cellM = 1.0f;
    s.col.resize(1);
    s.col[0].box = 0;
    s.col[0].bedM = 0.0f;
    s.col[0].depthM = 4.0f;
    s.col[0].velX = 0.9f; // the column mean: 2 m slow, 2 m fast
    s.box.resize(1);
    s0snap::Box3& b = s.box[0];
    b.nx = b.ny = 1;
    b.nz = 4;
    b.cells.resize(4);
    for (int k = 0; k < 4; ++k) {
        s0snap::Cell& e = b.cells[(size_t)k];
        e.fillM = 1.0f;
        e.flags = s0snap::kCellSupported;
        e.velX = k < 2 ? 0.2f : 1.6f;
    }
    float vx, vy;
    ASSERT_TRUE(s.BodyBandVelocity(0, 0, 0.2f, 1.8f, vx, vy)); // wholly in the slow layers
    EXPECT_NEAR(vx, 0.2f, 1e-5f);
    ASSERT_TRUE(s.BodyBandVelocity(0, 0, 2.2f, 3.8f, vx, vy)); // wholly in the fast layers
    EXPECT_NEAR(vx, 1.6f, 1e-5f);
    ASSERT_TRUE(s.BodyBandVelocity(0, 0, 0.9f, 2.1f, vx, vy)); // across the line: between, not the column mean
    EXPECT_GT(vx, 0.2f);
    EXPECT_LT(vx, 1.6f);
    EXPECT_NEAR(vx, (0.2f * 1.1f + 1.6f * 0.1f) / 1.2f, 1e-5f);
    float prev = 0;
    for (float feet = 1.0f; feet <= 2.0f + 1e-6f; feet += 0.1f) { // a body 1 m tall crossing the line
        ASSERT_TRUE(s.BodyBandVelocity(0, 0, feet, feet + 1.0f, vx, vy));
        if (feet > 1.0f) EXPECT_LE(std::fabs(vx - prev), 0.1f * 1.4f + 1e-4f) << "feet " << feet; // the share moved times the layer gap
        prev = vx;
    }
    s.col[0].box = -1; // no box: the column mean stands, there is no band
    EXPECT_FALSE(s.BodyBandVelocity(0, 0, 0.2f, 1.8f, vx, vy));
    s.col[0].box = 0;
    s.box[0].cells.clear(); // a snapshot without detail: no cells to read
    EXPECT_FALSE(s.BodyBandVelocity(0, 0, 0.2f, 1.8f, vx, vy));
}

// (#6647) A cellar column: its water sits under the roof (bedM), so a band in it has no velocity.
TEST(S0Snapshot, BodyBandUnderARoofIsNoCurrent) {
    s0snap::Snapshot s;
    s.nx = s.ny = 1;
    s.nz = 4;
    s.cellM = 1.0f;
    s.col.resize(1);
    s.col[0].box = 0;
    s.col[0].bedM = 2.0f; // the roof's top; the cellar's water is below it
    s.box.resize(1);
    s0snap::Box3& b = s.box[0];
    b.nx = b.ny = 1;
    b.nz = 4;
    b.cells.resize(4);
    for (int k = 0; k < 4; ++k) {
        s0snap::Cell& e = b.cells[(size_t)k];
        e.fillM = 1.0f;
        e.flags = s0snap::kCellSupported;
        e.velX = 0.5f;
    }
    float vx, vy;
    EXPECT_FALSE(s.BodyBandVelocity(0, 0, 0.2f, 1.8f, vx, vy));
}

// (#6647) The weight is the overlap alone: the overlap already ends at the water's surface in the cell, so a
// half-full surface cell over a full one weighs half as much, not a quarter.
TEST(S0Snapshot, BodyBandWeightsByOverlapAlone) {
    s0snap::Snapshot s;
    s.nx = s.ny = 1;
    s.nz = 2;
    s.cellM = 1.0f;
    s.col.resize(1);
    s.col[0].box = 0;
    s.col[0].bedM = 0.0f;
    s.box.resize(1);
    s0snap::Box3& b = s.box[0];
    b.nx = b.ny = 1;
    b.nz = 2;
    b.cells.resize(2);
    b.cells[0].fillM = 1.0f; // full, slow
    b.cells[0].flags = s0snap::kCellSupported;
    b.cells[0].velX = 0.2f;
    b.cells[1].fillM = 0.5f; // half full, fast: water from 1.0 to 1.5
    b.cells[1].flags = s0snap::kCellSupported;
    b.cells[1].velX = 1.6f;
    float vx, vy;
    ASSERT_TRUE(s.BodyBandVelocity(0, 0, 0.0f, 2.0f, vx, vy));
    EXPECT_NEAR(vx, (0.2f * 1.0f + 1.6f * 0.5f) / 1.5f, 1e-5f); // overlaps 1.0 and 0.5, not fills times overlaps
}

// (#6647) Feet below the bed still take the band's current: the sample point decides, the band is feet..head.
TEST(S0Snapshot, BodyBandWithFeetBelowTheBedTakesTheWaterAboveIt) {
    s0snap::Snapshot s;
    s.nx = s.ny = 1;
    s.nz = 4;
    s.cellM = 1.0f;
    s.col.resize(1);
    s.col[0].box = 0;
    s.col[0].bedM = 1.0f; // the bed: water sits from 1.0 up
    s.box.resize(1);
    s0snap::Box3& b = s.box[0];
    b.nx = b.ny = 1;
    b.nz = 4;
    b.cells.resize(4);
    for (int k = 0; k < 4; ++k) {
        s0snap::Cell& e = b.cells[(size_t)k];
        e.fillM = 1.0f;
        e.flags = s0snap::kCellSupported;
        e.velX = k < 2 ? 0.2f : 1.6f;
    }
    float vx, vy;
    ASSERT_TRUE(s.BodyBandVelocity(0, 0, 0.7f, 2.7f, vx, vy)); // feet 0.3 under the bed, head 1.7 over it
    EXPECT_NEAR(vx, (0.2f * 1.0f + 1.6f * 0.7f) / 1.7f, 1e-5f); // cell 1 slow over [1,2], cell 2 fast over [2,2.7]
}

// (#6008) A river 9 m wide, 1 m deep at 0.5 m/s, falling 2 cm a metre, along the grid and at a slant: 4.5 m^3/s and the drop.
TEST(S0Snapshot, ASectionsDischargeAndTheSurfacesEitherSide) {
    for (const float deg : { 0.0f, 30.0f, 45.0f, 200.0f }) {
        SCOPED_TRACE(deg);
        const float dx = std::cos(deg * 0.0174533f), dy = std::sin(deg * 0.0174533f);
        s0snap::Snapshot s;
        s.nx = s.ny = 64;
        s.nz = 16;
        s.col.resize(64 * 64);
        for (int j = 0; j < 64; ++j)
            for (int i = 0; i < 64; ++i) {
                s0snap::Column& c = s.col[(size_t)j * 64 + i];
                const float x = i + 0.5f - 32, y = j + 0.5f - 32;
                c.bedM = 5 - 0.02f * (x * dx + y * dy);
                if (std::fabs(y * dx - x * dy) > 4.5f) { c.bedM += 3; continue; }
                c.depthM = 1;
                c.surfM = c.bedM + 1;
                c.velX = 0.5f * dx;
                c.velY = 0.5f * dy;
            }
        const s0snap::Section q = s0snap::SectionAt(s, 32.5f, 32.5f, 3 * dx, 3 * dy, 1.5f);
        ASSERT_TRUE(q.s0);
        EXPECT_NEAR(q.dischargeM3s, 4.5f, 0.51f); // a column more or less at the banks
        EXPECT_NEAR(q.dropM(), 0.06f, 0.002f);
        EXPECT_NEAR(0.5f * (q.upSurfM + q.downSurfM), 6 - 0.01f * (dx + dy), 0.002f);
        const s0snap::Section back = s0snap::SectionAt(s, 32.5f, 32.5f, -dx, -dy, 1.5f); // asked against the flow
        EXPECT_NEAR(back.dischargeM3s, -q.dischargeM3s, 0.51f);
        EXPECT_NEAR(back.dropM(), q.dropM(), 1e-4f);
        EXPECT_EQ(s0snap::SectionAt(s, 32.5f - 12 * dy, 32.5f + 12 * dx, dx, dy, 1.5f).dischargeM3s, 0.0f) << "the bank";
        EXPECT_FALSE(s0snap::SectionAt(s, -3, 5, dx, dy, 1.5f).s0);
    }
}

// (#6008) A river 56 m wide, 1 m deep at 0.5 m/s, asked for a metre from either bank: all of its 28 m^3/s.
TEST(S0Snapshot, ASectionReachesAcrossTheWidestRiver) {
    s0snap::Snapshot s;
    s.nx = s.ny = 64;
    s.nz = 16;
    s.col.resize(64 * 64);
    for (int j = 4; j < 60; ++j)
        for (int i = 0; i < 64; ++i) {
            s0snap::Column& c = s.col[(size_t)j * 64 + i];
            c.depthM = c.surfM = 1;
            c.velX = 0.5f;
        }
    for (const float y : { 5.5f, 32.5f, 58.5f }) EXPECT_NEAR(s0snap::SectionAt(s, 32.5f, y, 1, 0, 1.5f).dischargeM3s, 28.0f, 1e-3f) << y;
}
#endif
