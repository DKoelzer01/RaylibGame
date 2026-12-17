#include "swedbg.h"
#include "swe.h"
#include "swe3d.h"
#include "ipbf_solver.h"
#include "envflag.h"
#include "scene.h" // Scene, Material waterMaterial (the debug quads reuse the water shader)
#include "worldtypes.h" // Planetoid::localModel (grid placement -> render space)
#include "dvec3.h"
#include <raymath.h>
#include "rlgl.h"
#include <cmath>
#include <cstdint>
#include <algorithm>

namespace swedbg {

static const swe::Grid* g_grid = nullptr;
static SurfaceQuads g_quads;
static const swe::Cells* g_cells = nullptr;
static int g_ox = 0, g_oy = 0;
static CellView g_view;
static Matrix g_place{}; // grid-local -> planet-local (Place)
static Matrix g_rot{};   // its rotation alone (Draw3D anchors the translation through the planet, in double)
static Vector3 g_origin{};
static bool g_hasPlace = false;
static ViewOpts g_opts;
static LevelMeans g_means;
static int g_draws = 0;
static const Ipbf::Solver* g_ipbf = nullptr; // (pass e) LoadParticles
static int g_pox = 0, g_poy = 0;
static float g_pz = 0.f;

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

namespace {
unsigned char Lerp8(unsigned char a, unsigned char b, double t) { return (unsigned char)std::lround(a + (b - a) * t); }
// water: deep blue (supported) or pale cyan (falling), tending to white-yellow with speed (6 m/s saturates)
Color WaterCol(double speedMs, bool falling) {
    const double t = std::clamp(speedMs / 6.0, 0.0, 1.0);
    const Color c0 = falling ? Color{ 140, 210, 255, 150 } : Color{ 25, 80, 200, 190 };
    return Color{ Lerp8(c0.r, 255, t), Lerp8(c0.g, 240, t), Lerp8(c0.b, 150, t), c0.a };
}
Color BedCol(double above) { // bed height above the lowest bed, m: dark brown to sand over 15 m
    const double t = std::clamp(above / 15.0, 0.0, 1.0);
    return Color{ Lerp8(90, 200, t), Lerp8(75, 175, t), Lerp8(50, 115, t), 255 };
}
constexpr int64_t kBlockedBedUm = 50000000; // 2D columns under the box are blocked out (BlockOut: bed 100 m): not drawn
} // namespace

Color DevCol(double devM, double scaleM) {
    const double t = std::clamp(scaleM > 0 ? devM / scaleM : 0.0, -1.0, 1.0);
    const Color mid{ 235, 235, 235, 215 }, lo{ 20, 60, 255, 215 }, hi{ 255, 30, 20, 215 };
    const Color e = t < 0 ? lo : hi;
    const double a = std::fabs(t);
    return Color{ Lerp8(mid.r, e.r, a), Lerp8(mid.g, e.g, a), Lerp8(mid.b, e.b, a), mid.a };
}

double BoxColumnLevelM(const swe::Cells& c, int i, int j) {
    for (int k = c.nz() - 1; k >= 0; --k)
        if (!c.solid(i, j, k) && c.fillUm(i, j, k) > 0 && c.supported(i, j, k))
            return (c.floorUm(k) + std::min<int64_t>(c.fillUm(i, j, k), c.capUm())) * 1e-6;
    return std::nan("");
}

void TrackLevels(const swe::Grid& g, const swe::Cells* c, int64_t dtUs, float tauS, LevelMeans* m) {
    const size_t n2 = (size_t)g.nx() * g.ny(), n3 = c ? (size_t)c->nx() * c->ny() : 0;
    if (m->col2d.size() != n2) m->col2d.assign(n2, std::nan(""));
    if (m->col3d.size() != n3) m->col3d.assign(n3, std::nan(""));
    const double a = std::clamp(tauS > 0 ? dtUs * 1e-6 / tauS : 1.0, 0.0, 1.0);
    auto fold = [a](double& mean, double x) {
        if (std::isnan(x)) return;               // dry now: the mean waits
        mean = std::isnan(mean) ? x : mean + (x - mean) * a;
    };
    for (int j = 0; j < g.ny(); ++j)
        for (int i = 0; i < g.nx(); ++i)
            fold(m->col2d[(size_t)j * g.nx() + i], g.depthUm(i, j) > 0 ? g.surfaceUm(i, j) * 1e-6 : std::nan(""));
    for (int j = 0; c && j < c->ny(); ++j)
        for (int i = 0; i < c->nx(); ++i) fold(m->col3d[(size_t)j * c->nx() + i], BoxColumnLevelM(*c, i, j));
    m->seconds += dtUs * 1e-6;
}

void BuildCellView(const swe::Grid& g, const swe::Cells* c, int ox, int oy, bool seam, CellView* out) {
    ViewOpts o;
    o.seam = seam;
    BuildCellView(g, c, ox, oy, o, nullptr, out);
}

void BuildCellView(const swe::Grid& g, const swe::Cells* c, int ox, int oy, const ViewOpts& opts, const LevelMeans* means,
                   CellView* out) {
    const bool seam = opts.seam;
    const bool dev = opts.deviation && means && means->col2d.size() == (size_t)g.nx() * g.ny();
    out->water.clear(); out->rock.clear(); out->bed.clear(); out->seam.clear(); out->dev2d.clear();
    out->wetCells = out->portsIn = out->portsOut = 0;
    const float dx = g.config().cellMm * 1e-3f;
    auto inBox = [&](int i, int j) { return c && i >= ox && j >= oy && i < ox + c->nx() && j < oy + c->ny(); };
    int64_t minBed = INT64_MAX;
    for (int j = 0; j < g.ny(); ++j)
        for (int i = 0; i < g.nx(); ++i)
            if (!inBox(i, j) && g.bedUm(i, j) < kBlockedBedUm) minBed = std::min<int64_t>(minBed, g.bedUm(i, j));
    if (minBed == INT64_MAX) minBed = 0;
    const float bottom = minBed * 1e-6f - 0.5f;
    for (int j = 0; j < g.ny(); ++j)
        for (int i = 0; i < g.nx(); ++i) {
            if (inBox(i, j) || g.bedUm(i, j) >= kBlockedBedUm) continue;
            const float bz = g.bedUm(i, j) * 1e-6f;
            out->bed.push_back(Box{ i * dx, j * dx, bottom, (i + 1) * dx, (j + 1) * dx, bz, BedCol(bz - minBed * 1e-6) });
            const double mean = dev ? means->col2d[(size_t)j * g.nx() + i] : 0;
            if (dev && g.depthUm(i, j) > 0 && !std::isnan(mean)) {
                const double lvl = g.surfaceUm(i, j) * 1e-6;
                out->dev2d.push_back(Box{ i * dx, j * dx, bz, (i + 1) * dx, (j + 1) * dx, (float)lvl, DevCol(lvl - mean, opts.devScaleM) });
            }
        }
    if (!c) return;
    const bool dev3 = dev && means->col3d.size() == (size_t)c->nx() * c->ny();
    const float cap = (float)c->capUm();
    for (int k = 0; k < c->nz(); ++k)
        for (int j = 0; j < c->ny(); ++j)
            for (int i = 0; i < c->nx(); ++i) {
                const float x0 = (ox + i) * dx, y0 = (oy + j) * dx, z0 = c->floorUm(k) * 1e-6f;
                if (c->solid(i, j, k)) { out->rock.push_back(Box{ x0, y0, z0, x0 + dx, y0 + dx, z0 + dx, Color{ 150, 140, 130, 255 } }); continue; }
                const int32_t f = c->fillUm(i, j, k);
                if (f <= 0) continue;
                double v2 = 0;
                for (int a = 0; a < 3; ++a) { const double v = c->velE9(i, j, k, a) * 1e-9; v2 += v * v; }
                const bool falling = !c->supported(i, j, k);
                const float frac = std::min(1.0f, f / cap);
                Color col = WaterCol(std::sqrt(v2), falling);
                if (falling && opts.fallingSheet) { // the whole cell, alpha by fill: a jet reads as one sheet
                    col.a = (unsigned char)std::lround(40 + 200 * std::sqrt(frac));
                    out->water.push_back(Box{ x0, y0, z0, x0 + dx, y0 + dx, z0 + dx, col });
                    ++out->wetCells;
                    continue;
                }
                const float h = std::max(0.002f, frac * dx);  // at least 2 mm: a film stays visible
                const float zb = falling ? z0 + dx - h : z0;  // falling water hangs from the roof
                if (!falling && dev3) {
                    const double mean = means->col3d[(size_t)j * c->nx() + i], lvl = BoxColumnLevelM(*c, i, j);
                    if (!std::isnan(mean) && !std::isnan(lvl)) col = DevCol(lvl - mean, opts.devScaleM);
                }
                out->water.push_back(Box{ x0, y0, zb, x0 + dx, y0 + dx, zb + h, col });
                ++out->wetCells;
            }
    if (!seam) return;
    constexpr float kT = 0.025f; // half the overlay slab's thickness
    for (int p = 0; p < c->portCount(); ++p) {
        int i, j, k; swe::PortDir d;
        c->portFace(p, &i, &j, &k, &d);
        const float x0 = (ox + i) * dx, y0 = (oy + j) * dx, z0 = c->floorUm(k) * 1e-6f;
        Box b{ x0, y0, z0, x0 + dx, y0 + dx, z0 + dx, {} };
        switch (d) {
        case swe::PortDir::West:  b.x0 = x0 - kT; b.x1 = x0 + kT; break;
        case swe::PortDir::East:  b.x0 = x0 + dx - kT; b.x1 = x0 + dx + kT; break;
        case swe::PortDir::South: b.y0 = y0 - kT; b.y1 = y0 + kT; break;
        case swe::PortDir::North: b.y0 = y0 + dx - kT; b.y1 = y0 + dx + kT; break;
        case swe::PortDir::Down:  b.z0 = z0 - kT; b.z1 = z0 + kT; break;
        }
        const int64_t t = c->portTransferUm(p);
        if (t > 0) { b.col = Color{ 40, 230, 60, 170 }; ++out->portsIn; }
        else if (t < 0) { b.col = Color{ 255, 140, 20, 170 }; ++out->portsOut; }
        else b.col = Color{ 220, 220, 220, 50 };
        out->seam.push_back(b);
    }
}

void Load(const swe::Grid* grid) {
    g_grid = grid;
    if (!grid) { g_quads = SurfaceQuads{}; g_view = CellView{}; g_cells = nullptr; g_ipbf = nullptr; }
}

void Load3D(const swe::Cells* cells, int ox, int oy) { g_cells = cells; g_ox = ox; g_oy = oy; }

void Track(int64_t dtUs) {
    if (g_grid && g_opts.deviation) TrackLevels(*g_grid, g_cells, dtUs, g_opts.devTauS, &g_means);
}

void LoadParticles(const Ipbf::Solver* s, int ox, int oy, float floorZ) { g_ipbf = s; g_pox = ox; g_poy = oy; g_pz = floorZ; }

void BuildParticleBoxes(const Ipbf::Solver& s, int ox, int oy, float dx, float floorZ, std::vector<Box>* out) {
    out->clear();
    const auto& x = s.positions();
    const auto& v = s.velocities();
    out->reserve(x.size());
    const float r = 0.1f;
    for (size_t k = 0; k < x.size(); ++k) {
        const float sp = std::sqrt(v[k].x * v[k].x + v[k].y * v[k].y + v[k].z * v[k].z);
        const float t = std::min(1.f, sp / 12.f);
        const Color col{ (unsigned char)(40 + 215 * t), (unsigned char)(110 + 145 * t), 255, 255 };
        const float px = ox * dx + x[k].x, py = oy * dx + x[k].y, pz = floorZ + x[k].z;
        out->push_back(Box{ px - r, py - r, pz - r, px + r, py + r, pz + r, col });
    }
}

void Step(int64_t dtUs) {
    if (!g_grid) return;
    Track(dtUs);
    BuildSurfaceQuads(*g_grid, &g_quads);
    BuildCellView(*g_grid, g_cells, g_ox, g_oy, g_opts, &g_means, &g_view);
    if (g_ipbf) BuildParticleBoxes(*g_ipbf, g_pox, g_poy, g_grid->config().cellMm * 1e-3f, g_pz, &g_view.particles);
    else g_view.particles.clear();
}

void Place(Vector3 origin, Vector3 up, Matrix* out) {
    Vector3 ref = (std::fabs(up.z) < 0.9f) ? Vector3{0, 0, 1} : Vector3{1, 0, 0};
    Vector3 right = Vector3Normalize(Vector3CrossProduct(ref, up));
    Vector3 fwd = Vector3CrossProduct(up, right);
    // raylib's Matrix lists its fields row by row (m0 m4 m8 m12, m1 ...): columns are the images of local x, y, z and
    // the translation is m12..m14 (Vector3Transform: x' = m0 x + m4 y + m8 z + m12)
    g_rot = Matrix{
        right.x, fwd.x, up.x, 0,
        right.y, fwd.y, up.y, 0,
        right.z, fwd.z, up.z, 0,
        0, 0, 0, 1
    };
    g_place = g_rot;
    g_place.m12 = origin.x; g_place.m13 = origin.y; g_place.m14 = origin.z;
    g_origin = origin;
    g_hasPlace = true;
    if (out) *out = g_place;
}

int WetCount() { return g_quads.wet; }
int DrawCount() { return g_draws; }
int CellCount() { return g_view.wetCells; }
const CellView& View() { return g_view; }

void SetSeamOverlay(bool on) { g_opts.seam = on; }
void SetFallingSheet(bool on) { g_opts.fallingSheet = on; }
void SetDeviation(bool on, float scaleM, float tauS) {
    if (on && !g_opts.deviation) g_means = LevelMeans{};
    g_opts.deviation = on; g_opts.devScaleM = scaleM; g_opts.devTauS = tauS;
}

static void DrawBoxes(const std::vector<Box>& v, bool wires) {
    for (const Box& b : v) {
        const Vector3 c{ (b.x0 + b.x1) * 0.5f, (b.y0 + b.y1) * 0.5f, (b.z0 + b.z1) * 0.5f };
        if (wires) DrawCubeWires(c, b.x1 - b.x0, b.y1 - b.y0, b.z1 - b.z0, b.col);
        else DrawCube(c, b.x1 - b.x0, b.y1 - b.y0, b.z1 - b.z0, b.col);
    }
}

void Draw3D(Scene& world) {
    if (!Active() || !g_grid || !g_hasPlace) return; // no-op when the debug view is off
    Planetoid* body = world.objects.empty() ? nullptr : dynamic_cast<Planetoid*>(world.objects[0].get());
    if (!body) return;
    ++g_draws;
    // grid-local -> planet-local (rotation; the origin is the anchor) -> render space, the anchor placed in double
    const Matrix model = MatrixMultiply(g_rot, body->localModel(DVec3(g_origin), world.renderOrigin));
    rlPushMatrix();
    rlMultMatrixf(MatrixToFloat(model));
    DrawBoxes(g_view.bed, false);
    DrawBoxes(g_view.rock, true);
    DrawBoxes(g_view.particles, false); // (pass e) IPBF particles, opaque
    rlDisableBackfaceCulling();
    DrawBoxes(g_view.dev2d, false);
    for (const Box& b : g_view.water) // the denser water first, writing depth
        if (b.col.a >= 190) DrawCube(Vector3{ (b.x0 + b.x1) * 0.5f, (b.y0 + b.y1) * 0.5f, (b.z0 + b.z1) * 0.5f }, b.x1 - b.x0, b.y1 - b.y0, b.z1 - b.z0, b.col);
    rlDrawRenderBatchActive();
    rlDisableDepthMask(); // thin falling sheets: blended, never hiding what is behind them
    for (const Box& b : g_view.water)
        if (b.col.a < 190) DrawCube(Vector3{ (b.x0 + b.x1) * 0.5f, (b.y0 + b.y1) * 0.5f, (b.z0 + b.z1) * 0.5f }, b.x1 - b.x0, b.y1 - b.y0, b.z1 - b.z0, b.col);
    rlDrawRenderBatchActive();
    rlEnableDepthMask();
    for (const Box& b : g_view.seam) { // active ports filled, idle ones (alpha 50) as faint wires
        const Vector3 c{ (b.x0 + b.x1) * 0.5f, (b.y0 + b.y1) * 0.5f, (b.z0 + b.z1) * 0.5f };
        if (b.col.a > 60) DrawCube(c, b.x1 - b.x0, b.y1 - b.y0, b.z1 - b.z0, b.col);
        else DrawCubeWires(c, b.x1 - b.x0, b.y1 - b.y0, b.z1 - b.z0, b.col);
    }
    rlPopMatrix();
    rlDrawRenderBatchActive();
    rlEnableBackfaceCulling();
    if (g_quads.pos.empty() || g_opts.deviation) return; // deviation mode: the 2D columns are the dev2d boxes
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
    DrawMesh(m, world.waterMaterial, model);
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
#include "swe_scenes.h"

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

TEST(SweDbg, PlaceMapsLocalAxes) {
    Matrix m;
    swedbg::Place(Vector3{ 10, 20, 30 }, Vector3{ 0, 1, 0 }, &m);
    const Vector3 o = Vector3Transform(Vector3{ 0, 0, 0 }, m), z = Vector3Transform(Vector3{ 0, 0, 2 }, m);
    const Vector3 x = Vector3Transform(Vector3{ 1, 0, 0 }, m), y = Vector3Transform(Vector3{ 0, 1, 0 }, m);
    EXPECT_FLOAT_EQ(o.x, 10); EXPECT_FLOAT_EQ(o.y, 20); EXPECT_FLOAT_EQ(o.z, 30); // the origin is the translation
    EXPECT_FLOAT_EQ(z.x, 10); EXPECT_FLOAT_EQ(z.y, 22); EXPECT_FLOAT_EQ(z.z, 30); // local z runs along up
    EXPECT_FLOAT_EQ(x.x, 9);  EXPECT_FLOAT_EQ(x.y, 20); EXPECT_FLOAT_EQ(x.z, 30); // right = (0,0,1) x up = -x
    EXPECT_FLOAT_EQ(y.x, 10); EXPECT_FLOAT_EQ(y.y, 20); EXPECT_FLOAT_EQ(y.z, 31); // fwd = up x right = +z
}

TEST(SweDbg, CellViewSceneH) {
    auto sc = swe::MakeScene('H');
    ASSERT_TRUE(sc);
    swedbg::CellView v;
    swedbg::BuildCellView(sc->g, &sc->c, sc->ox, sc->oy, true, &v);
    EXPECT_EQ(v.rock.size(), 240u);   // the wall over the tunnel: x 2..7, 8 rows, layers 1-5
    EXPECT_EQ(v.wetCells, 128);       // west columns 4 cells deep (64), east columns 1 (16), the tunnel (48)
    EXPECT_EQ(v.water.size(), 128u);
    EXPECT_EQ(v.bed.size(), 240u);    // 40 x 8 columns less the box's 10 x 8 footprint
    EXPECT_FLOAT_EQ(v.bed[0].z1, 0.0f);
    EXPECT_FLOAT_EQ(v.bed[0].z0, -0.5f);
    EXPECT_EQ((int)v.seam.size(), sc->c.portCount());
    EXPECT_GT(sc->c.portCount(), 0);
    EXPECT_EQ(v.portsIn + v.portsOut, 0); // nothing has moved yet
    // a west-face port of box column 0 sits on x = (ox + 0) m
    int i, j, k; swe::PortDir d;
    sc->c.portFace(0, &i, &j, &k, &d);
    if (d == swe::PortDir::West) EXPECT_NEAR(v.seam[0].x0 + 0.025f, (float)(sc->ox + i), 1e-4f);
    // without the overlay no seam faces; the first water box (cell 0,0,0, full) spans its whole cell
    swedbg::BuildCellView(sc->g, &sc->c, sc->ox, sc->oy, false, &v);
    EXPECT_TRUE(v.seam.empty());
    EXPECT_FLOAT_EQ(v.water[0].x0, 15.0f);
    EXPECT_FLOAT_EQ(v.water[0].z0, 0.0f);
    EXPECT_FLOAT_EQ(v.water[0].z1, 1.0f);
    // after the U-bend runs, water crosses the seam (the 4 m west pool drains toward the 1 m east pool)
    sc->s.step(2000000);
    swedbg::BuildCellView(sc->g, &sc->c, sc->ox, sc->oy, true, &v);
    EXPECT_GT(v.portsIn, 0);
    EXPECT_GT(v.portsOut, 0);
}

// pass c: a falling cell spans its whole cell, its alpha rising with its fill; off, the old roof-hung slab
TEST(SweDbg, FallingSheetFullHeight) {
    auto sc = swe::MakeScene('H');
    ASSERT_TRUE(sc);
    swe::Cells& c = sc->c;
    // a fresh box: nothing supported yet, so every wet cell counts as falling. A thin and a thick one, the same column.
    c.setFillUm(8, 0, 4, 100000);  // 10%
    c.setFillUm(8, 0, 5, 900000);  // 90%
    swedbg::ViewOpts o;
    swedbg::CellView v;
    swedbg::BuildCellView(sc->g, &c, sc->ox, sc->oy, o, nullptr, &v);
    const swedbg::Box* thin = nullptr; const swedbg::Box* thick = nullptr;
    const float x = (float)(sc->ox + 8);
    for (const swedbg::Box& b : v.water)
        if (b.x0 == x && b.y0 == 0.0f) { if (b.z0 == 4.0f) thin = &b; if (b.z0 == 5.0f) thick = &b; }
    ASSERT_TRUE(thin && thick);
    EXPECT_FLOAT_EQ(thin->z1, 5.0f);  // the whole cell
    EXPECT_FLOAT_EQ(thick->z1, 6.0f);
    EXPECT_LT(thin->col.a, thick->col.a);
    EXPECT_GE(thin->col.a, 40);
    o.fallingSheet = false;           // the old view: hung from the roof, fill * dx high
    swedbg::BuildCellView(sc->g, &c, sc->ox, sc->oy, o, nullptr, &v);
    thin = nullptr;
    for (const swedbg::Box& b : v.water)
        if (b.x0 == x && b.y0 == 0.0f && b.z1 == 5.0f) thin = &b;
    ASSERT_TRUE(thin);
    EXPECT_NEAR(thin->z0, 4.9f, 1e-5f);
}

// pass c: the deviation colouring: a column above its running mean turns red, below it blue, on it near white
TEST(SweDbg, DeviationColours) {
    const Color z = swedbg::DevCol(0, 0.02), hi = swedbg::DevCol(0.05, 0.02), lo = swedbg::DevCol(-0.01, 0.02);
    EXPECT_EQ(z.r, z.b);
    EXPECT_EQ(hi.r, 255); EXPECT_LT(hi.b, 40);     // saturated red
    EXPECT_GT(lo.b, lo.r); EXPECT_GT(lo.r, 20);    // half-way to blue
    auto sc = swe::MakeScene('H');
    ASSERT_TRUE(sc);
    sc->s.step(25000);                             // the box's supported flags
    swedbg::LevelMeans m;
    for (int t = 0; t < 10; ++t) swedbg::TrackLevels(sc->g, &sc->c, 25000, 30.0f, &m);
    ASSERT_EQ(m.col2d.size(), 320u);
    ASSERT_EQ(m.col3d.size(), 80u);
    EXPECT_NEAR(m.seconds, 0.25, 1e-9);
    EXPECT_NEAR(m.col2d[4 * 40 + 5], sc->g.surfaceUm(5, 4) * 1e-6, 1e-12);
    EXPECT_NEAR(m.col3d[0], swedbg::BoxColumnLevelM(sc->c, 0, 0), 1e-12);
    EXPECT_TRUE(std::isnan(m.col2d[0 * 40 + 20]));  // under the box: never wet in 2D
    // raise one 2D column 3 cm and lower box column (9, 0)'s top cell 1 cm (its mean stays: no Track since)
    sc->g.setDepthUm(5, 4, sc->g.depthUm(5, 4) + 30000);
    int kTop = -1;
    for (int k = sc->c.nz() - 1; k >= 0 && kTop < 0; --k)
        if (!sc->c.solid(9, 0, k) && sc->c.fillUm(9, 0, k) > 0 && sc->c.supported(9, 0, k)) kTop = k;
    ASSERT_GE(kTop, 0);
    sc->c.setFillUm(9, 0, kTop, sc->c.fillUm(9, 0, kTop) - 10000);
    swedbg::ViewOpts o;
    o.deviation = true;
    swedbg::CellView v;
    swedbg::BuildCellView(sc->g, &sc->c, sc->ox, sc->oy, o, &m, &v);
    EXPECT_EQ(v.dev2d.size(), 240u);               // every wet 2D column outside the box
    bool red = false, white = false, blue = false;
    for (const swedbg::Box& b : v.dev2d) {
        if (b.x0 == 5.0f && b.y0 == 4.0f) { red = b.col.r == 255 && b.col.b < 40; EXPECT_NEAR(b.z1, sc->g.surfaceUm(5, 4) * 1e-6, 1e-5); }
        if (b.x0 == 6.0f && b.y0 == 4.0f) white = b.col.r == b.col.b;
    }
    for (const swedbg::Box& b : v.water)
        if (b.x0 == (float)(sc->ox + 9) && b.y0 == 0.0f && b.z0 == (float)kTop) blue = b.col.b > b.col.r;
    EXPECT_TRUE(red);
    EXPECT_TRUE(white);
    EXPECT_TRUE(blue);
    o.deviation = false;                           // off: no dev2d boxes
    swedbg::BuildCellView(sc->g, &sc->c, sc->ox, sc->oy, o, &m, &v);
    EXPECT_TRUE(v.dev2d.empty());
}

TEST(SweDbg, MakeSceneLetters) {
    for (char id : { 'E', 'F', 'G', 'H' }) {
        auto sc = swe::MakeScene(id);
        ASSERT_TRUE(sc) << id;
        EXPECT_GT(sc->c.portCount(), 0) << id;
        EXPECT_GT(sc->seconds, 0) << id;
    }
    EXPECT_FALSE(swe::MakeScene('A'));
}

#endif // RAYLIBGAME_UNIT_TESTS
