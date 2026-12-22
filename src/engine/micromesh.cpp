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

namespace {
// The six face directions: +x,-x,+y,-y,+z,-z.
const int kDir[6][3] = { {1,0,0}, {-1,0,0}, {0,1,0}, {0,-1,0}, {0,0,1}, {0,0,-1} };
}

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

MicroCell MicroCell_Downsample(const MicroCell& c) {
    MicroCell out;
    // Split the 16x16x16 cell into 4x4x4-bit blocks (bx, by, bz in 0..3).
    // Iterate blocks x, then y, then z ascending to be deterministic.
    for (int bx = 0; bx < 4; ++bx) {
        for (int by = 0; by < 4; ++by) {
            for (int bz = 0; bz < 4; ++bz) {
                // Count bits in this 4x4x4 block (64 bits total) per material.
                int counts[256] = {};
                int total = 0;
                for (int dx = 0; dx < 4; ++dx) {
                    for (int dy = 0; dy < 4; ++dy) {
                        for (int dz = 0; dz < 4; ++dz) {
                            const int x = bx * 4 + dx;
                            const int y = by * 4 + dy;
                            const int z = bz * 4 + dz;
                            if (c.get(x, y, z)) {
                                const int mat = c.materialAt(x, y, z);
                                if (mat >= 0) {
                                    counts[mat]++;
                                    total++;
                                }
                            }
                        }
                    }
                }
                // A block becomes solid if at least 16 of its 64 bits are set.
                if (total >= 16) {
                    // Find the material with the most bits; ties go to the lower layer index.
                    int bestMat = -1;
                    int bestCount = -1;
                    for (int li = 0; li < (int)c.layers.size(); ++li) {
                        const int mat = c.layers[li].material;
                        if (counts[mat] > bestCount) {
                            bestCount = counts[mat];
                            bestMat = mat;
                        }
                    }
                    // Set the full 4x4x4 box of bits at the block's original position.
                    out.setBox(bx * 4, by * 4, bz * 4, bx * 4 + 4, by * 4 + 4, bz * 4 + 4, (uint8_t)bestMat);
                }
            }
        }
    }
    return out;
}

void MicroSection_Mesh(const MicroSectionInput& in, MicroSectionMesh& out) {
    const int base = in.key.x * kSectionCells;
    const int baseY = in.key.y * kSectionCells;
    const int baseZ = in.key.z * kSectionCells;
    const float scale = kCellSize / 16.0f; // metres per bit

    // Far LOD: downsample all cells (including ring neighbours) before meshing.
    std::unordered_map<Int3, MicroCell> downsampled;
    if (in.far) {
        for (const auto& pair : in.cells) {
            downsampled[pair.first] = MicroCell_Downsample(pair.second);
        }
    }

    for (int ix = 0; ix < kSectionCells; ++ix) {
        for (int iy = 0; iy < kSectionCells; ++iy) {
            for (int iz = 0; iz < kSectionCells; ++iz) {
                const Int3 key{base + ix, baseY + iy, baseZ + iz};
                auto it = in.cells.find(key);
                if (it == in.cells.end()) continue;
                
                const MicroCell* cPtr = nullptr;
                if (in.far) {
                    auto dsIt = downsampled.find(key);
                    if (dsIt != downsampled.end()) cPtr = &dsIt->second;
                } else {
                    cPtr = &it->second;
                }
                if (!cPtr) continue;
                const MicroCell& c = *cPtr;

                MicroNeighbors n;
                for (int f = 0; f < 6; ++f) {
                    Int3 nb{key.x + kDir[f][0], key.y + kDir[f][1], key.z + kDir[f][2]};
                    if (in.far) {
                        auto dsIt = downsampled.find(nb);
                        if (dsIt != downsampled.end()) n.cell[f] = &dsIt->second;
                    } else {
                        auto cellIt = in.cells.find(nb);
                        if (cellIt != in.cells.end()) n.cell[f] = &cellIt->second;
                    }
                    auto maskIt = in.masks.find(nb);
                    if (maskIt != in.masks.end()) n.part[f] = &maskIt->second;
                }

                std::vector<MicroQuad> quads;
                MicroMesh_Build(c, n, quads);

                float skyValue = 1.0f;
                auto skyIt = in.sky.find(key);
                if (skyIt != in.sky.end()) skyValue = skyIt->second;
                const float skyPush = 1.0f - skyValue;
                const float sunPush = skyPush + (in.sunShut.count(key) ? 2.0f : 0.0f); // (#4881)

                for (const MicroQuad& q : quads) {
                    Color col{200, 200, 200, 0};
                    if (q.material < in.matColor.size()) col = in.matColor[q.material];

                    float shade = 0.85f;
                    if (q.face == 2) shade = 1.0f;
                    else if (q.face == 3) shade = 0.7f;
                    else shade = 0.85f + 0.05f * (float)(q.face & 1);

                    const unsigned char r = (unsigned char)(col.r * shade);
                    const unsigned char g = (unsigned char)(col.g * shade);
                    const unsigned char b = (unsigned char)(col.b * shade);

                    int p[4][3];
                    const int du = q.du;
                    const int dv = q.dv;
                    int corner[3] = {q.x, q.y, q.z};
                    int u = 0, v = 0;
                    UV(q.face, u, v);
                    // p0 = start, p1 = +du, p2 = +du and +dv, p3 = +dv.
                    p[0][0] = corner[0]; p[0][1] = corner[1]; p[0][2] = corner[2];
                    int tmp[3] = {corner[0], corner[1], corner[2]}; tmp[u] += du;
                    p[1][0] = tmp[0]; p[1][1] = tmp[1]; p[1][2] = tmp[2];
                    tmp[v] += dv; // p2 = +du +dv
                    p[2][0] = tmp[0]; p[2][1] = tmp[1]; p[2][2] = tmp[2];
                    tmp[u] -= du; // p3 = +dv
                    p[3][0] = tmp[0]; p[3][1] = tmp[1]; p[3][2] = tmp[2];

                    const int faceAxis = Axis(q.face);
                    const float nx = faceAxis == 0 ? (float)Sign(q.face) : 0.0f;
                    const float ny = faceAxis == 1 ? (float)Sign(q.face) : 0.0f;
                    const float nz = faceAxis == 2 ? (float)Sign(q.face) : 0.0f;

                    auto emit = [&](int idx) {
                        const int* pt = p[idx];
                        out.pos.push_back(((float)ix * 16.0f + pt[0]) * scale);
                        out.pos.push_back(((float)iy * 16.0f + pt[1]) * scale);
                        out.pos.push_back(((float)iz * 16.0f + pt[2]) * scale);
                        out.nrm.push_back(nx);
                        out.nrm.push_back(ny);
                        out.nrm.push_back(nz);
                        out.sky.push_back(skyPush);
                        out.sky.push_back(sunPush);
                        out.col.push_back(r);
                        out.col.push_back(g);
                        out.col.push_back(b);
                        out.col.push_back(col.a);
                    };

                    // Winding: ensure cross product dot normal < 0 for every emitted triangle.
                    auto checkAndEmit = [&](int i0, int i1, int i2) {
                        const float ax = (float)(p[i1][0] - p[i0][0]) * scale;
                        const float ay = (float)(p[i1][1] - p[i0][1]) * scale;
                        const float az = (float)(p[i1][2] - p[i0][2]) * scale;
                        const float bx = (float)(p[i2][0] - p[i0][0]) * scale;
                        const float by = (float)(p[i2][1] - p[i0][1]) * scale;
                        const float bz = (float)(p[i2][2] - p[i0][2]) * scale;
                        const float crx = ay * bz - az * by;
                        const float cry = az * bx - ax * bz;
                        const float crz = ax * by - ay * bx;
                        const float dot = crx * nx + cry * ny + crz * nz;
                        if (dot > 0.0f) {
                            // Swap i1 and i2 to reverse winding.
                            emit(i0); emit(i2); emit(i1);
                        } else {
                            emit(i0); emit(i1); emit(i2);
                        }
                    };

                    checkAndEmit(0, 1, 2);
                    checkAndEmit(0, 2, 3);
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
        if (q.material == 1) { EXPECT_NE(q.face, 0); } // the +x side is taken by material 2
        if (q.material == 2) { EXPECT_NE(q.face, 1); } // the -x side is taken by material 1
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

TEST(MicroSectionMesh, OneBitMakesSixQuads) {
    MicroSectionInput in;
    in.key = Int3{0, 0, 0};
    MicroCell c;
    c.setBox(3, 4, 5, 4, 5, 6, 1);
    in.cells[Int3{1, 2, 3}] = c;
    in.matColor = {Color{0,0,0,0}, Color{100, 200, 50, 7}};

    MicroSectionMesh out;
    MicroSection_Mesh(in, out);

    EXPECT_EQ(out.pos.size(), 108u); // 36 vertices * 3 floats
    EXPECT_EQ(out.triangles(), 12);

    // Cell x 1 means bits 16..31. Bit 3 is at 16+3 to 16+4.
    // kCellSize/16 = 0.5/16 = 0.03125.
    const float min_x = 19.0f * 0.03125f;
    const float max_x = 20.0f * 0.03125f;
    for (size_t i = 0; i < out.pos.size(); i += 3) {
        EXPECT_GE(out.pos[i], min_x);
        EXPECT_LE(out.pos[i], max_x);
    }

    for (size_t i = 0; i < out.col.size(); i += 4) {
        EXPECT_LE(out.col[i], 100); // first colour byte (red)
        EXPECT_EQ(out.col[i + 3], 7); // alpha
    }

    for (float s : out.sky) {
        EXPECT_EQ(s, 0.0f);
    }
}

TEST(MicroSectionMesh, WindingFacesAway) {
    MicroSectionInput in;
    in.key = Int3{0, 0, 0};
    MicroCell c;
    c.setBox(1, 1, 1, 5, 5, 5, 1);
    in.cells[Int3{0, 0, 0}] = c;
    in.matColor = {Color{255, 255, 255, 255}};

    MicroSectionMesh out;
    MicroSection_Mesh(in, out);

    for (size_t t = 0; t < out.pos.size(); t += 9) {
        const float* p0 = &out.pos[t];
        const float* p1 = &out.pos[t + 3];
        const float* p2 = &out.pos[t + 6];
        const float* nrm = &out.nrm[t];

        float v1[3] = {p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]};
        float v2[3] = {p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]};

        float cr[3] = {
            v1[1] * v2[2] - v1[2] * v2[1],
            v1[2] * v2[0] - v1[0] * v2[2],
            v1[0] * v2[1] - v1[1] * v2[0]
        };

        float dot = cr[0] * nrm[0] + cr[1] * nrm[1] + cr[2] * nrm[2];
        EXPECT_LE(dot, 0.0f);
    }
}

TEST(MicroSectionMesh, NeighbourCellCulls) {
    MicroSectionInput in;
    in.key = Int3{0, 0, 0};

    MicroCell c1;
    c1.setBox(15, 0, 0, 16, 1, 1, 1); // bit at x=15
    in.cells[Int3{1, 2, 3}] = c1;

    MicroCell c2;
    c2.setBox(0, 0, 0, 1, 1, 1, 1); // bit at x=0
    in.cells[Int3{2, 2, 3}] = c2;

    in.matColor = {Color{255, 255, 255, 255}};

    MicroSectionMesh out;
    MicroSection_Mesh(in, out);

    // 10 quads = 60 vertices.
    EXPECT_EQ(out.pos.size(), 180u);
}

TEST(MicroSectionMesh, OutsideSectionSkipped) {
    MicroSectionInput in;
    in.key = Int3{0, 0, 0};

    MicroCell c1;
    c1.setBox(15, 0, 0, 16, 1, 1, 1);
    in.cells[Int3{15, 0, 0}] = c1;

    MicroCell c2;
    c2.setBox(0, 0, 0, 1, 1, 1, 1);
    in.cells[Int3{16, 0, 0}] = c2; // outside section

    in.matColor = {Color{255, 255, 255, 255}};

    MicroSectionMesh out;
    MicroSection_Mesh(in, out);

    // Only c1 emits, but its +x face is culled by c2.
    // 5 quads = 30 vertices.
    EXPECT_EQ(out.pos.size(), 90u);
}

TEST(MicroDownsample, FullCellStaysFull) {
    MicroCell c;
    c.setBox(0, 0, 0, 16, 16, 16, 1); // full 16x16x16 cell
    MicroCell ds = MicroCell_Downsample(c);
    
    // Every 4x4x4 block should have 64 bits, which is >= 16, so all blocks become solid.
    // The downsampled cell should have all bits set.
    for (int x = 0; x < 16; ++x) {
        for (int y = 0; y < 16; ++y) {
            for (int z = 0; z < 16; ++z) {
                EXPECT_TRUE(ds.get(x, y, z)) << "bit (" << x << "," << y << "," << z << ") should be set";
            }
        }
    }
}

TEST(MicroDownsample, RodSurvives) {
    MicroCell c;
    c.setBox(4, 4, 0, 8, 8, 16, 1); // a 4 x 4 bit rod fills whole blocks: 64 bits each
    const MicroCell ds = MicroCell_Downsample(c);
    EXPECT_TRUE(ds.get(5, 5, 0));
    EXPECT_TRUE(ds.get(7, 7, 15));
    EXPECT_FALSE(ds.get(0, 0, 0));
    // A 2 x 2 bit rod holds 4 bits in a block's column of 4: below the 16 of 64, it vanishes.
    MicroCell thin;
    thin.setBox(7, 7, 0, 9, 9, 16, 1);
    EXPECT_TRUE(MicroCell_Downsample(thin).empty());
}

TEST(MicroDownsample, SparseVanishes) {
    MicroCell c;
    // Three single bits, far apart.
    c.setBox(0, 0, 0, 1, 1, 1, 1);
    c.setBox(8, 8, 8, 9, 9, 9, 1);
    c.setBox(15, 15, 15, 16, 16, 16, 1);
    MicroCell ds = MicroCell_Downsample(c);
    
    // Each bit is alone in its block, so no block reaches 16 bits.
    EXPECT_TRUE(ds.empty());
}

TEST(MicroDownsample, MajorityMaterial) {
    MicroCell c;
    // Block (0,0,0) covers bits x=0..3, y=0..3, z=0..3.
    // Set 10 bits of material 1 and 20 bits of material 2 in this block.
    // Material 2 should win (20 > 10).
    c.setBox(0, 0, 0, 2, 2, 2, 1);  // 8 bits of material 1 (x=0..1, y=0..1, z=0..1)
    c.setBox(0, 2, 2, 4, 4, 4, 2);  // more bits of material 2
    c.setBox(2, 0, 0, 4, 2, 2, 2);  // even more bits of material 2
    
    MicroCell ds = MicroCell_Downsample(c);
    
    // The box should have material 2.
    EXPECT_EQ(ds.materialAt(0, 0, 0), 2);
}

TEST(MicroDownsample, FarMeshHasFewerTriangles) {
    MicroSectionInput nearIn;
    nearIn.key = Int3{0, 0, 0};
    MicroCell c;
    // A staircase of 1-bit steps: 16 bits of setBox(i,i,0,i+1,i+1,16,1) for i 0..15.
    for (int i = 0; i < 16; ++i) {
        c.setBox(i, i, 0, i + 1, i + 1, 16, 1);
    }
    nearIn.cells[Int3{0, 0, 0}] = c;
    nearIn.matColor = {Color{0,0,0,0}, Color{100, 200, 50, 7}};
    
    MicroSectionMesh nearOut;
    MicroSection_Mesh(nearIn, nearOut);
    
    MicroSectionInput farIn = nearIn;
    farIn.far = true;
    MicroSectionMesh farOut;
    MicroSection_Mesh(farIn, farOut);
    
    EXPECT_LT(farOut.triangles(), nearOut.triangles());
}

// (#3405) The quad's four corners form a rectangle: the triangles of a 16 x 16 bit board's +z face sum to its area (a swapped
// corner made two skewed slivers that a winding test alone does not see).
TEST(MicroSectionMesh, QuadsAreFullRectangles) {
    MicroSectionInput in;
    in.key = Int3{0, 0, 0};
    MicroCell c;
    c.setBox(0, 0, 0, 16, 16, 2, 1);
    in.cells[Int3{0, 0, 0}] = c;
    in.matColor = {Color{255, 255, 255, 255}, Color{255, 255, 255, 255}};
    MicroSectionMesh out;
    MicroSection_Mesh(in, out);
    double area[3] = {};
    for (size_t t = 0; t < out.pos.size(); t += 9) {
        const float* p0 = &out.pos[t]; const float* p1 = &out.pos[t + 3]; const float* p2 = &out.pos[t + 6];
        const float v1[3] = {p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]}, v2[3] = {p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]};
        const float cr[3] = {v1[1] * v2[2] - v1[2] * v2[1], v1[2] * v2[0] - v1[0] * v2[2], v1[0] * v2[1] - v1[1] * v2[0]};
        const float len = std::sqrt(cr[0] * cr[0] + cr[1] * cr[1] + cr[2] * cr[2]);
        const int axis = std::fabs(out.nrm[t + 2]) > 0.5f ? 2 : std::fabs(out.nrm[t + 1]) > 0.5f ? 1 : 0;
        area[axis] += 0.5 * len;
    }
    const double m = 0.5; // the cell is 0.5 m
    EXPECT_NEAR(area[2], 2 * m * m, 1e-4) << "the +z and -z faces: 16 x 16 bits each";
    EXPECT_NEAR(area[0], 2 * m * (m / 8), 1e-4) << "the x faces: 16 x 2 bits each";
    EXPECT_NEAR(area[1], 2 * m * (m / 8), 1e-4);
}
#endif // RAYLIBGAME_UNIT_TESTS
