#include "swedbg.h"
#include "swe.h"
#include "envflag.h"
#include "scene.h" // Scene, Material waterMaterial (the debug quads reuse the water shader)
#include <raymath.h>
#include <cmath>
#include <algorithm>

namespace swedbg {

static const swe::Grid* g_grid = nullptr;
static SurfaceQuads g_quads;
static Matrix g_place{};
static bool g_hasPlace = false;
static bool g_seam = false;

bool Active() { return EnvFlag("RAYLIBGAME_SWE_DEBUG"); }

static constexpr int kMaxDebugQuads = 16384; // uint16_t indices cap: 16384 quads * 4 verts = 65536 max base
static int g_skippedQuads = 0; // wet columns skipped past the cap; reset each BuildSurfaceQuads call

void BuildSurfaceQuads(const swe::Grid& g, SurfaceQuads* out) {
    out->pos.clear(); out->nrm.clear(); out->uv.clear(); out->col.clear(); out->idx.clear(); out->wet = 0; g_skippedQuads = 0;

    for (int j = 0; j < g.ny(); ++j) {
        for (int i = 0; i < g.nx(); ++i) {
            if (g.depthUm(i, j) <= 0) continue;

            if ((int)(out->idx.size() / 6) >= kMaxDebugQuads) { ++g_skippedQuads; continue; } // cap: stop adding quads past 16384

            const float dx = g.config().cellMm * 1e-3f;
            const float x0 = i * dx;
            const float y0 = j * dx;
            const float z  = g.surfaceUm(i, j) * 1e-6f;

            // 4 vertices
            const float base_vx[] = { x0, x0 + dx, x0 + dx, x0 };
            const float base_vy[] = { y0, y0, y0 + dx, y0 + dx };
            for (int vi = 0; vi < 4; ++vi) {
                out->pos.push_back(base_vx[vi]);
                out->pos.push_back(base_vy[vi]);
                out->pos.push_back(z);

                out->nrm.push_back(0.0f);
                out->nrm.push_back(0.0f);
                out->nrm.push_back(1.0f);

                out->uv.push_back(g.depthUm(i, j) * 1e-6f);
                out->uv.push_back(0.0f);

                // Water flow encoding (voxel.cpp:4963-4964)
                const float u = g.velXMmS(i, j) * 1e-3f;
                const float v = g.velYMmS(i, j) * 1e-3f;
                const float sp = g.speedMmS(i, j) * 1e-3f;
                const float len = std::sqrt(u * u + v * v);
                float dirx = 0.0f, diry = 0.0f, dirz = 0.0f;
                if (len > 1e-6f) { dirx = u / len; diry = v / len; dirz = 0.0f; }
                auto enc = [](float c) { return (unsigned char)std::clamp((int)std::lroundf((c * 0.5f + 0.5f) * 255.0f), 0, 255); };
                out->col.push_back(enc(dirx));
                out->col.push_back(enc(diry));
                out->col.push_back(enc(dirz));
                out->col.push_back((unsigned char)std::clamp((int)std::lroundf(sp / 4.0f * 255.0f), 0, 255));
            }

            // Two triangles
            const uint16_t base = (uint16_t)(out->pos.size() / 3 - 4);
            out->idx.push_back(base + 0);
            out->idx.push_back(base + 1);
            out->idx.push_back(base + 2);
            out->idx.push_back(base + 0);
            out->idx.push_back(base + 2);
            out->idx.push_back(base + 3);

            ++out->wet;
        }
    }
}

void Load(const swe::Grid* grid) {
    g_grid = grid;
    if (!grid) g_quads = SurfaceQuads{};
}

void Step(int64_t dtUs) {
    if (!g_grid) return;
    BuildSurfaceQuads(*g_grid, &g_quads);
    (void)dtUs; // slice 1: the rebuild is stateless
}

void Place(Vector3 origin, Vector3 up, Matrix* out) {
    Vector3 ref = (std::fabs(up.z) < 0.9f) ? Vector3{0, 0, 1} : Vector3{1, 0, 0};
    Vector3 right = Vector3Normalize(Vector3CrossProduct(ref, up));
    Vector3 fwd = Vector3CrossProduct(up, right);
    g_place = Matrix{
        right.x, right.y, right.z, 0,
        fwd.x, fwd.y, fwd.z, 0,
        up.x, up.y, up.z, 0,
        origin.x, origin.y, origin.z, 1
    };
    g_hasPlace = true;
    if (out) *out = g_place;
}

int WetCount() { return g_quads.wet; }

void SetSeamOverlay(bool on) { g_seam = on; } // stub: nothing drawn (#4339 slice 2)

void Draw3D(Scene& world) {
    if (!Active() || !g_grid || !g_hasPlace || g_quads.pos.empty()) return; // no-op when the debug view is off
    Shader& ws = world.waterMaterial.shader; // scene.h:74 Material waterMaterial{}
    if (!ws.id) return; // shader not loaded (headless)
    Mesh m{};
    m.vertexCount = (int)(g_quads.pos.size() / 3);
    m.triangleCount = (int)(g_quads.idx.size() / 3);
    m.vertices = g_quads.pos.data(); m.normals = g_quads.nrm.data();
    m.texcoords = g_quads.uv.data(); m.colors = g_quads.col.data();
    m.indices = (unsigned short*)g_quads.idx.data();
    UploadMesh(&m, false); // copies to the GPU; the CPU pointers stay alive for DrawMesh below
    BeginShaderMode(ws);
    static int clipLoc = 0, texLoc = 0, occlLoc = 0, hfLoc = 0; // 0 = not fetched (a location 0 just refetches; harmless)
    if (!clipLoc) { clipLoc = GetShaderLocation(ws, "chunkClipMax"); texLoc = GetShaderLocation(ws, "chunkTexOrigin"); occlLoc = GetShaderLocation(ws, "sunOccluder"); hfLoc = GetShaderLocation(ws, "hfMode"); }
    const float noClip[3] = { 1e9f, 1e9f, 1e9f }; // water.fs:139 discards fragChunkPos (= vertexPosition, water.vs:28) above chunkClipMax; the debug quads are grid-local metres, never clipped (precedent waterhf.cpp:426-427)
    const float zero3[3] = { 0, 0, 0 };
    const float occl4[4] = { 0, 0, 0, 0 }; // w = 0: no sun occluder
    const int hf0 = 0; // 0 = normal water mesh (1 holds back the heightfield top surface, worldtypes.h:78)
    SetShaderValue(ws, clipLoc, noClip, SHADER_UNIFORM_VEC3);
    SetShaderValue(ws, texLoc, zero3, SHADER_UNIFORM_VEC3);
    SetShaderValue(ws, occlLoc, occl4, SHADER_UNIFORM_VEC4);
    SetShaderValue(ws, hfLoc, &hf0, SHADER_UNIFORM_INT);
    rlDisableBackfaceCulling(); // the quads are single-sided from above
    DrawMesh(m, world.waterMaterial, g_place);
    rlEnableBackfaceCulling();
    EndShaderMode();
    // raylib DrawMesh draws indexed only if mesh.indices != NULL (rmodels.c:1613,1635) - with indices NULL it draws
    // plain triangles (wrong geometry); UnloadMesh RL_FREEs CPU pointers when set, so null them before UnloadMesh and
    // the vector-owned g_quads memory is not freed. This order cannot be unit-tested headlessly (needs a GPU and the
    // water shader).
    m.vertices = nullptr; m.normals = nullptr;
    m.texcoords = nullptr; m.colors = nullptr; m.indices = nullptr;
    UnloadMesh(m);
}

} // namespace swedbg

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "swe.h"

TEST(SweDbg, SurfaceQuadEncoding) {
    swe::Config c;
    c.nx = 4;
    c.ny = 4;
    c.cellMm = 1000;
    swe::Grid g(c);
    g.setDepthUm(0, 0, 2000000);
    g.setDepthUm(1, 0, 500000);
    g.setDepthUm(0, 1, 1000000);
    // rest dry

    swedbg::SurfaceQuads q;
    swedbg::BuildSurfaceQuads(g, &q);

    EXPECT_EQ(q.wet, 3);
    EXPECT_EQ(q.pos.size(), 36u);  // 3 quads * 4 vertices * 3 floats
    EXPECT_EQ(q.nrm.size(), 36u);
    EXPECT_EQ(q.uv.size(), 24u);   // 3 quads * 4 vertices * 2 floats
    EXPECT_EQ(q.col.size(), 48u);  // 3 quads * 4 vertices * 4 bytes
    EXPECT_EQ(q.idx.size(), 18u);  // 3 quads * 6 indices

    // Quad 0 (column 0,0, surface 2 m): z == 2.0f on all 4 vertices
    EXPECT_FLOAT_EQ(q.pos[2], 2.0f);
    EXPECT_FLOAT_EQ(q.pos[5], 2.0f);
    EXPECT_FLOAT_EQ(q.pos[8], 2.0f);
    EXPECT_FLOAT_EQ(q.pos[11], 2.0f);

    // xy corners (0,0),(1,0),(1,1),(0,1)
    EXPECT_FLOAT_EQ(q.pos[0], 0.0f);
    EXPECT_FLOAT_EQ(q.pos[1], 0.0f);
    EXPECT_FLOAT_EQ(q.pos[3], 1.0f);
    EXPECT_FLOAT_EQ(q.pos[4], 0.0f);
    EXPECT_FLOAT_EQ(q.pos[6], 1.0f);
    EXPECT_FLOAT_EQ(q.pos[7], 1.0f);
    EXPECT_FLOAT_EQ(q.pos[9], 0.0f);
    EXPECT_FLOAT_EQ(q.pos[10], 1.0f);

    // uv {2.0f, 0.0f} for all vertices of quad 0
    EXPECT_FLOAT_EQ(q.uv[0], 2.0f);
    EXPECT_FLOAT_EQ(q.uv[1], 0.0f);

    // col {128,128,128,0} (no velocity setter: flow 0, enc(0) = 128)
    EXPECT_EQ(q.col[0], 128);
    EXPECT_EQ(q.col[1], 128);
    EXPECT_EQ(q.col[2], 128);
    EXPECT_EQ(q.col[3], 0);

    // nrm z == 1.0f for all vertices of quad 0
    for (int v = 0; v < 4; ++v) {
        EXPECT_FLOAT_EQ(q.nrm[v * 3 + 2], 1.0f);
    }

    // idx {0,1,2,0,2,3}
    EXPECT_EQ(q.idx[0], 0);
    EXPECT_EQ(q.idx[1], 1);
    EXPECT_EQ(q.idx[2], 2);
    EXPECT_EQ(q.idx[3], 0);
    EXPECT_EQ(q.idx[4], 2);
    EXPECT_EQ(q.idx[5], 3);

    // Quad 1 (column 1,0): first vertex (1.0f, 0.0f, 0.5f), uv {0.5f, 0.0f}
    EXPECT_FLOAT_EQ(q.pos[12], 1.0f);
    EXPECT_FLOAT_EQ(q.pos[13], 0.0f);
    EXPECT_FLOAT_EQ(q.pos[14], 0.5f);
    EXPECT_FLOAT_EQ(q.uv[12], 0.5f);
    EXPECT_FLOAT_EQ(q.uv[13], 0.0f);

    // Quad 2 (column 0,1): first vertex (0.0f, 1.0f, 1.0f)
    EXPECT_FLOAT_EQ(q.pos[24], 0.0f);
    EXPECT_FLOAT_EQ(q.pos[25], 1.0f);
    EXPECT_FLOAT_EQ(q.pos[26], 1.0f);
}

TEST(SweDbg, DryColumnsSkipped) {
    swe::Config c;
    c.nx = 4;
    c.ny = 4;
    c.cellMm = 1000;
    swe::Grid g(c);
    g.setBedUm(3, 2, 500000);
    g.setDepthUm(3, 2, 1000000);
    // only one wet column

    swedbg::SurfaceQuads q;
    swedbg::BuildSurfaceQuads(g, &q);

    EXPECT_EQ(q.wet, 1);
    EXPECT_EQ(q.pos.size(), 12u); // 1 quad * 4 vertices * 3 floats

    // z == 1.5f (bed 0.5 m + depth 1 m)
    EXPECT_FLOAT_EQ(q.pos[2], 1.5f);

    // first vertex (3.0f, 2.0f, 1.5f)
    EXPECT_FLOAT_EQ(q.pos[0], 3.0f);
    EXPECT_FLOAT_EQ(q.pos[1], 2.0f);
    EXPECT_FLOAT_EQ(q.pos[2], 1.5f);

    // A fresh grid with no depths: wet == 0; all buffers empty
    swe::Grid g2(c);
    swedbg::SurfaceQuads q2;
    swedbg::BuildSurfaceQuads(g2, &q2);
    EXPECT_EQ(q2.wet, 0);
    EXPECT_TRUE(q2.pos.empty());
    EXPECT_TRUE(q2.nrm.empty());
    EXPECT_TRUE(q2.uv.empty());
    EXPECT_TRUE(q2.col.empty());
    EXPECT_TRUE(q2.idx.empty());
}

TEST(SweDbg, QuadIndicesStayInVertexRange) {
    swe::Config c;
    c.nx = 4;
    c.ny = 4;
    c.cellMm = 1000;
    swe::Grid g(c);
    for (int j = 0; j < g.ny(); ++j)
        for (int i = 0; i < g.nx(); ++i)
            g.setDepthUm(i, j, 1000000); // every column wet
    swedbg::SurfaceQuads q;
    swedbg::BuildSurfaceQuads(g, &q);
    const int vertexCount = (int)(q.pos.size() / 3);
    EXPECT_EQ(q.wet, 16);
    ASSERT_EQ(vertexCount, 64);
    EXPECT_EQ(q.idx[5 * 6 + 0], 20); // quad 5 starts at vertex 20, not at index count 30
    uint16_t maxIdx = 0;
    for (uint16_t v : q.idx) if (v > maxIdx) maxIdx = v;
    EXPECT_EQ((int)maxIdx, vertexCount - 1); // last quad's indices stay in range
}

TEST(SweDbg, QuadCapStopsAt16384) {
    swe::Config c;
    c.nx = 130;
    c.ny = 130;
    c.cellMm = 1000;
    swe::Grid g(c);
    for (int j = 0; j < g.ny(); ++j)
        for (int i = 0; i < g.nx(); ++i)
            g.setDepthUm(i, j, 1000000); // 16900 wet columns
    swedbg::SurfaceQuads q;
    swedbg::BuildSurfaceQuads(g, &q);
    EXPECT_EQ(q.wet, 16384);                   // capped: first 16384 wet columns only
    EXPECT_EQ(q.pos.size(), 16384u * 4u * 3u); // 65536 vertices
    const int vertexCount = (int)(q.pos.size() / 3);
    ASSERT_EQ(vertexCount, 65536);
    uint16_t maxIdx = 0;
    for (uint16_t v : q.idx) if (v > maxIdx) maxIdx = v;
    EXPECT_LT((int)maxIdx, vertexCount);       // every index fits uint16_t, stays in range
    EXPECT_EQ((int)maxIdx, vertexCount - 1);
}

#endif // RAYLIBGAME_UNIT_TESTS
