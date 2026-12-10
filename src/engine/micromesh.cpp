// (#3405) Micro: the greedy face mesher of a MicroCell. Pure data and integer math (deterministic, no GL).
#include "micromesh.h"
#include "plots.h" // MicroMask

namespace {
// One step in the face direction: face 0..5 -> axis 0,0,1,1,2,2 and sign +1,-1,+1,-1,+1,-1.
int Axis(int face) { return face / 2; }
int Sign(int face) { return (face % 2) == 0 ? 1 : -1; }
// The u,v axes of a face: cyclic on the other two axes (face axis x -> u=y,v=z; y -> u=z,v=x; z -> u=x,v=y).
void UV(int face, int& u, int& v) {
    const int a = Axis(face);
    u = (a + 1) % 3;
    v = (a + 2) % 3;
}
// Is the bit just beyond (x,y,z) in the face direction set? Inside the cell: any layer (MicroCell::get);
// beyond the cell edge: the wrapped coordinate in the adjacent cell, or the adjacent cell's part shape raster.
bool Beyond(const MicroCell& c, const MicroNeighbors& n, int face, int x, int y, int z) {
    const int d[3] = { x, y, z };
    const int a = Axis(face);
    const int s = Sign(face);
    const int nb = d[a] + s;
    if (nb >= 0 && nb < kMicroBits) { int q[3] = { x, y, z }; q[a] = nb; return c.get(q[0], q[1], q[2]); } // still inside this cell
    const int wrapped = nb < 0 ? kMicroBits - 1 : 0; // the coordinate wraps to the far edge of the neighbour
    int w[3] = { x, y, z };
    w[a] = wrapped;
    if (n.cell[face] && n.cell[face]->get(w[0], w[1], w[2])) return true;
    if (n.part[face]) { // the mask raster is rows[y][z], bit x, in the neighbour's own coordinates
        if ((n.part[face]->rows[w[1]][w[2]] >> w[0]) & 1u) return true;
    }
    return false;
}
} // namespace

void MicroMesh_Build(const MicroCell& c, const MicroNeighbors& n, std::vector<MicroQuad>& out) {
    for (const MicroLayer& l : c.layers) {
        for (int f = 0; f < 6; ++f) {
            const int a = Axis(f);
            const int s = Sign(f);
            int u = 0, v = 0;
            UV(f, u, v);
            for (int sl = 0; sl < kMicroBits; ++sl) { // the slice along the face axis
                uint16_t g[kMicroBits] = {}; // g[v] = bits of u in this slice that are exposed
                for (int vv = 0; vv < kMicroBits; ++vv) {
                    for (int uu = 0; uu < kMicroBits; ++uu) {
                        int p[3] = {};
                        p[a] = sl; p[u] = uu; p[v] = vv;
                        if (!(((l.rows[p[1]][p[2]] >> p[0]) & 1u))) continue; // not this layer's bit
                        if (Beyond(c, n, f, p[0], p[1], p[2])) continue; // the bit beyond is set: the face is hidden
                        g[vv] = (uint16_t)(g[vv] | (uint16_t)(1u << uu));
                    }
                }
                // Greedy merge: v ascending, one rectangle per run.
                for (int vv = 0; vv < kMicroBits; ++vv) {
                    while (g[vv]) {
                        int uu = 0;
                        while (!((g[vv] >> uu) & 1u)) ++uu; // the lowest set bit
                        int w = 0;
                        while (uu + w < kMicroBits && ((g[vv] >> (uu + w)) & 1u)) ++w; // the run of 1s from uu
                        int h = 1;
                        while (vv + h < kMicroBits && (g[vv + h] & (uint16_t)(((1u << w) - 1u) << uu)) == (uint16_t)(((1u << w) - 1u) << uu)) ++h; // all w bits below
                        for (int k = 0; k < h; ++k) g[vv + k] = (uint16_t)(g[vv + k] & (uint16_t)~(((1u << w) - 1u) << uu)); // clear them
                        MicroQuad q;
                        q.face = (uint8_t)f;
                        q.material = l.material;
                        q.du = (uint8_t)w;
                        q.dv = (uint8_t)h;
                        // (x,y,z) = min corner in bits on the face plane; +x face of bit x sits at x+1, -x at x.
                        int corner[3] = {};
                        corner[a] = s > 0 ? sl + 1 : sl;
                        corner[u] = uu;
                        corner[v] = vv;
                        q.x = (uint8_t)corner[0];
                        q.y = (uint8_t)corner[1];
                        q.z = (uint8_t)corner[2];
                        out.push_back(q);
                    }
                }
            }
        }
    }
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(MicroMesh, SingleBitSixQuads) {
    MicroCell c;
    c.setBox(3, 4, 5, 4, 5, 6, 1); // one bit at (3,4,5)
    MicroNeighbors n;
    std::vector<MicroQuad> out;
    MicroMesh_Build(c, n, out);
    ASSERT_EQ(out.size(), 6u); // one bit, six faces
    int faces[6] = {};
    for (const MicroQuad& q : out) {
        EXPECT_LT(q.face, 6u);
        faces[q.face]++;
        EXPECT_EQ(q.material, 1);
        EXPECT_EQ(q.du, 1);
        EXPECT_EQ(q.dv, 1);
    }
    for (int f = 0; f < 6; ++f) EXPECT_EQ(faces[f], 1) << "face " << f;
    for (const MicroQuad& q : out)
        if (q.face == 0) { // the +x face of bit x sits at x+1
            EXPECT_EQ(q.x, 4);
            EXPECT_EQ(q.y, 4);
            EXPECT_EQ(q.z, 5);
        }
}

TEST(MicroMesh, BoxMergesToSixQuads) {
    MicroCell c;
    c.setBox(0, 0, 0, 16, 16, 2, 1); // a full 16 x 16 board, 2 bits deep in z
    MicroNeighbors n;
    std::vector<MicroQuad> out;
    MicroMesh_Build(c, n, out);
    ASSERT_EQ(out.size(), 6u); // one merged rectangle per face
    for (const MicroQuad& q : out) {
        EXPECT_EQ(q.material, 1);
        if (q.face == 4) { // the +z face of bit z = 1 sits at z = 2
            EXPECT_EQ(q.x, 0);
            EXPECT_EQ(q.y, 0);
            EXPECT_EQ(q.z, 2);
            EXPECT_EQ(q.du, 16);
            EXPECT_EQ(q.dv, 16);
        }
    }
}

TEST(MicroMesh, BoardBackCulledAgainstWall) {
    MicroCell c;
    c.setBox(0, 0, 0, 16, 16, 2, 1); // the same board
    MicroNeighbors n;
    MicroMask wall{}; // the wall behind the -z face: every row full
    for (int y = 0; y < 16; ++y)
        for (int z = 0; z < 16; ++z)
            wall.rows[y][z] = 0xFFFF;
    n.part[5] = &wall;
    std::vector<MicroQuad> out;
    MicroMesh_Build(c, n, out);
    EXPECT_EQ(out.size(), 5u); // the -z face is culled by the wall
    for (const MicroQuad& q : out) EXPECT_NE(q.face, 5);
}

TEST(MicroMesh, NeighbourBitsCullFace) {
    MicroCell c;
    c.setBox(15, 4, 5, 16, 5, 6, 1); // one bit at x = 15
    MicroCell nb;
    nb.setBox(0, 4, 5, 1, 5, 6, 1); // the neighbour holds the bit at (0,4,5)
    MicroNeighbors n;
    n.cell[0] = &nb;
    std::vector<MicroQuad> out;
    MicroMesh_Build(c, n, out);
    EXPECT_EQ(out.size(), 5u); // the +x face is culled by the neighbour's bit
    for (const MicroQuad& q : out) EXPECT_NE(q.face, 0);
}

TEST(MicroMesh, TwoMaterialsNoHiddenFaces) {
    MicroCell c;
    c.setBox(0, 0, 0, 8, 4, 4, 1); // material 1: x 0..7
    c.setBox(8, 0, 0, 16, 4, 4, 2); // material 2: x 8..15
    MicroNeighbors n;
    std::vector<MicroQuad> out;
    MicroMesh_Build(c, n, out);
    EXPECT_EQ(out.size(), 10u); // 10 faces: the shared plane hides nothing, the two outer x faces cull
    for (const MicroQuad& q : out) {
        if (q.material == 1) EXPECT_NE(q.face, 0); // the +x side is taken by material 2
        if (q.material == 2) EXPECT_NE(q.face, 1); // the -x side is taken by material 1
    }
}

TEST(MicroMesh, LShapeMerges) {
    MicroCell c;
    c.setBox(0, 0, 0, 16, 2, 2, 1); // the long arm: x 0..15, y 0..1, z 0..1
    c.setBox(0, 2, 0, 2, 4, 2, 1); // the short arm: x 0..1, y 2..3, z 0..1
    MicroNeighbors n;
    std::vector<MicroQuad> out;
    MicroMesh_Build(c, n, out);
    int area = 0;
    for (const MicroQuad& q : out) {
        EXPECT_GE(q.du, 1);
        EXPECT_GE(q.dv, 1);
        if (q.face == 4) area += (int)q.du * (int)q.dv; // the +z face of bit z = 1 sits at z = 2
    }
    EXPECT_EQ(area, 16 * 2 + 2 * 2); // the L's footprint: 32 + 4 bits
}
#endif // RAYLIBGAME_UNIT_TESTS
