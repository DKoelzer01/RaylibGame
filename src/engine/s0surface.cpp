#include "s0surface.h"

#include "envflag.h"
#include "fallstrands.h"
#include "object.h"
#include "s0spot.h"
#include "s0terrain.h"
#include "voxel.h"
#include "world.h"

#include <raymath.h>
#include <rlgl.h>
#include <algorithm>
#include <cmath>
#include <set>
#include <tuple>

namespace s0surface {
namespace {

bool Wet(const s0snap::Column& c) { return c.depthM >= kMinDepthM && std::isfinite(c.surfM); }

// The corners of a column: 0 (i, j), 1 (i + 1, j), 2 (i, j + 1), 3 (i + 1, j + 1).
constexpr int kCx[4] = { 0, 1, 0, 1 }, kCy[4] = { 0, 0, 1, 1 };

} // namespace

Mesh Build(const s0snap::Snapshot& s, const std::vector<int64_t>& groundUm) {
    const int nx = s.nx, ny = s.ny;
    Mesh out;
    out.drawn.assign((size_t)nx * ny, 0);
    out.ground.resize((size_t)nx * ny);
    const auto inside = [&](int i, int j) { return i >= 0 && j >= 0 && i < nx && j < ny; };

    // Each column's water as drawn: on the drawn ground, which is up to cell / 8 off the solver's bed (swe::SnapBedUm).
    std::vector<float> surf((size_t)nx * ny);
    for (size_t q = 0; q < surf.size(); ++q) {
        const s0snap::Column& c = s.col[q];
        out.ground[q] = groundUm.empty() ? c.bedM : (float)groundUm[q] * 1e-6f;
        const float thin = std::clamp((kDeepM - c.depthM) / (kDeepM - kThinM), 0.0f, 1.0f);
        surf[q] = c.surfM + thin * (out.ground[q] - c.bedM);
    }

    // Each drawn column's level: its surface, or (a dry bank whose ground is over the water beside it) that water's.
    std::vector<float> level((size_t)nx * ny, 0.0f);
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            const s0snap::Column& c = s.at(i, j);
            const size_t q = (size_t)j * nx + i;
            if (Wet(c)) { level[q] = surf[q]; out.drawn[q] = 1; continue; }
            if (c.depthM > 0) continue;
            float sum = 0;
            int n = 0;
            for (int dj = -1; dj <= 1; ++dj)
                for (int di = -1; di <= 1; ++di) {
                    if (!inside(i + di, j + dj)) continue;
                    const size_t o = (size_t)(j + dj) * nx + i + di;
                    if (Wet(s.col[o]) && surf[o] <= out.ground[q]) { sum += surf[o]; ++n; }
                }
            if (n) { level[q] = sum / n; out.drawn[q] = 1; }
        }

    std::vector<Vertex> corner((size_t)nx * ny * 4); // column * 4 + corner
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            const size_t q = (size_t)j * nx + i;
            if (!out.drawn[q]) continue;
            for (int k = 0; k < 4; ++k) {
                const int cx = i + kCx[k], cy = j + kCy[k];
                Vertex v;
                v.x = cx * s.cellM;
                v.y = cy * s.cellM;
                float z = 0;
                int n = 0;
                for (int m = 0; m < 4; ++m) {
                    const int a = cx - kCx[m], b = cy - kCy[m];
                    if (!inside(a, b)) continue;
                    const s0snap::Column& c = s.at(a, b);
                    const float at = surf[(size_t)b * nx + a];
                    if (!Wet(c) || std::fabs(at - level[q]) > kJoinM) continue;
                    z += at;
                    v.depth += c.depthM;
                    v.velX += c.velX;
                    v.velY += c.velY;
                    ++n;
                }
                v.z = level[q];
                if (n) { v.z = z / n; v.depth /= n; v.velX /= n; v.velY /= n; }
                corner[q * 4 + k] = v;
            }
        }

    // Normals: the mean of the quads that meet at a corner at the same height.
    std::vector<Vector3> quad((size_t)nx * ny, Vector3{ 0, 0, 1 });
    for (size_t q = 0; q < quad.size(); ++q) {
        if (!out.drawn[q]) continue;
        const Vertex* c = &corner[q * 4];
        const float dx = (c[1].z + c[3].z - c[0].z - c[2].z) / (2 * s.cellM);
        const float dy = (c[2].z + c[3].z - c[0].z - c[1].z) / (2 * s.cellM);
        quad[q] = Vector3Normalize({ -dx, -dy, 1.0f });
    }
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            const size_t q = (size_t)j * nx + i;
            if (!out.drawn[q]) continue;
            Vertex v[4];
            for (int k = 0; k < 4; ++k) {
                v[k] = corner[q * 4 + k];
                const int cx = i + kCx[k], cy = j + kCy[k];
                Vector3 n{};
                for (int m = 0; m < 4; ++m) {
                    const int a = cx - kCx[m], b = cy - kCy[m];
                    if (!inside(a, b)) continue;
                    const size_t o = (size_t)b * nx + a;
                    if (out.drawn[o] && std::fabs(corner[o * 4 + m].z - v[k].z) < 1e-3f) n = Vector3Add(n, quad[o]);
                }
                n = Vector3Normalize(n);
                v[k].nx = n.x; v[k].ny = n.y; v[k].nz = n.z;
            }
            for (int k : { 0, 1, 3, 0, 3, 2 }) out.verts.push_back(v[k]);
        }

    // Walls: neighbours average different columns round a shared corner, so their edges can part there, not only at a step.
    std::set<std::tuple<int, int, int>> falls;
    for (const s0snap::Drop& d : s.drop)
        if (d.q > 0 && d.lipDepthM > 0) falls.insert({ d.i, d.j, d.face });
    // Per face (s0snap::Face): the neighbour's step, this column's two corners with its outside on their right, and the
    // neighbour's corners at the same two places.
    constexpr struct { int di, dj, a, b, na, nb; } kFaces[4] = { { -1, 0, 2, 0, 3, 1 }, { 1, 0, 1, 3, 0, 2 },
                                                                { 0, -1, 0, 1, 2, 3 }, { 0, 1, 3, 2, 1, 0 } };
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            const size_t q = (size_t)j * nx + i;
            if (!out.drawn[q]) continue;
            for (int f = 0; f < 4; ++f) {
                const auto& face = kFaces[f];
                if (!inside(i + face.di, j + face.dj)) continue;
                const size_t o = (size_t)(j + face.dj) * nx + i + face.di;
                if (!out.drawn[o] || falls.count({ i, j, f })) continue;
                const Vertex top[2] = { corner[q * 4 + face.a], corner[q * 4 + face.b] };
                const Vertex low[2] = { corner[o * 4 + face.na], corner[o * 4 + face.nb] };
                if (top[0].z - low[0].z < 1e-3f && top[1].z - low[1].z < 1e-3f) continue; // the other side draws it, or none
                Vertex v[4] = { top[0], top[1], top[0], top[1] };
                for (int k = 0; k < 2; ++k) v[2 + k].z = std::min(top[k].z, low[k].z);
                for (Vertex& w : v) { w.nx = (float)face.di; w.ny = (float)face.dj; w.nz = 0; }
                for (int k : { 2, 3, 1, 2, 1, 0 }) out.verts.push_back(v[k]);
                ++out.walls;
            }
        }
    return out;
}

std::vector<int> Mask(const s0snap::Snapshot& s, const Mesh& m) {
    std::vector<uint32_t> bits((size_t)kMaxColumns * 4, 0);
    for (int j = 0; j < std::min(s.ny, kMaxColumns); ++j)
        for (int i = 0; i < std::min(s.nx, kMaxColumns); ++i)
            if (m.drawn[(size_t)j * s.nx + i]) bits[(size_t)j * 4 + i / 32] |= 1u << (i & 31);
    return std::vector<int>(bits.begin(), bits.end());
}

std::array<float, kTiles * kTiles> Low(const s0snap::Snapshot& s, const Mesh& m) {
    std::array<float, kTiles * kTiles> low;
    low.fill(1e9f);
    for (int j = 0; j < std::min(s.ny, kMaxColumns); ++j)
        for (int i = 0; i < std::min(s.nx, kMaxColumns); ++i) {
            const size_t q = (size_t)j * s.nx + i;
            float& at = low[(size_t)(j / kTile) * kTiles + i / kTile];
            if (m.drawn[q]) at = std::min(at, m.ground[q] - 0.5f);
        }
    return low;
}

// ---- GL ----
namespace {

::Mesh gMesh{};                      // buffers of gRoom vertices, of which vertexCount are drawn
int gRoom = 0;
std::vector<int> gMask;
std::array<float, kTiles * kTiles> gLow{};
const s0spot::Spot* gSpot = nullptr; // whose tick gMesh holds
int64_t gTick = -1;
float gLo[3], gHi[3];                // the drawn quads' bounds, box metres

// Box metres to body-local (s0spot::Spot::At's inverse).
DVec3 Local(const s0spot::Inputs& in, const s0snap::Snapshot& s, float bx, float by, float bz) {
    const double x = ((double)bx - 0.5 * s.nx * s.cellM) / in.radius;
    const double y = ((double)by - 0.5 * s.ny * s.cellM) / in.radius;
    const double dx = in.up.x + in.east.x * x + in.north.x * y;
    const double dy = in.up.y + in.east.y * x + in.north.y * y;
    const double dz = in.up.z + in.east.z * x + in.north.z * y;
    const double k = ((double)in.floorRadius + bz) / std::sqrt(dx * dx + dy * dy + dz * dz);
    return DVec3(dx, dy, dz) * k;
}

DVec3 Anchor(const s0spot::Inputs& in) { return DVec3(in.up.x, in.up.y, in.up.z) * (double)in.floorRadius; }

void Upload(const s0spot::Spot& spot) {
    const s0snap::Snapshot& s = spot.snapshot();
    const s0spot::Inputs& in = spot.inputs();
    const Mesh m = Build(s, in.groundUm);
    gMask = Mask(s, m);
    gLow = Low(s, m);
    gMesh.vertexCount = (int)m.verts.size();
    gMesh.triangleCount = gMesh.vertexCount / 3;
    if (m.verts.empty()) return;
    const DVec3 anchor = Anchor(in);
    std::vector<float> pos, normal, uv;
    std::vector<unsigned char> color;
    for (int k = 0; k < 3; ++k) { gLo[k] = 1e9f; gHi[k] = -1e9f; }
    for (const Vertex& v : m.verts) {
        const float at[3] = { v.x, v.y, v.z };
        for (int k = 0; k < 3; ++k) { gLo[k] = std::min(gLo[k], at[k]); gHi[k] = std::max(gHi[k], at[k]); }
        const Vector3 p = (Local(in, s, v.x, v.y, v.z) - anchor).toFloat();
        const Vector3 n = Vector3Add(Vector3Add(Vector3Scale(in.east, v.nx), Vector3Scale(in.north, v.ny)), Vector3Scale(in.up, v.nz));
        const Vector3 flow = Vector3Add(Vector3Scale(in.east, v.velX), Vector3Scale(in.north, v.velY));
        const float speed = Vector3Length(flow);
        const Vector3 dir = speed > 0.01f ? Vector3Scale(flow, 1.0f / speed) : Vector3{ 0, 0, 0 };
        pos.insert(pos.end(), { p.x, p.y, p.z });
        normal.insert(normal.end(), { n.x, n.y, n.z });
        uv.insert(uv.end(), { v.depth, 0.0f }); // water.vs: the depth, and kind 0 (water) without flags
        for (float c : { dir.x, dir.y, dir.z }) color.push_back((unsigned char)std::lround((c * 0.5f + 0.5f) * 255.0f));
        color.push_back((unsigned char)std::lround(std::min(1.0f, speed > 0.01f ? speed / 4.0f : 0.0f) * 255.0f));
    }
    if (gMesh.vertexCount > gRoom) { // new buffers only when it outgrows them, with room to spare
        if (gMesh.vaoId) UnloadMesh(gMesh);
        gMesh = ::Mesh{};
        gRoom = ((int)m.verts.size() * 3 / 2 + 2) / 3 * 3;
        pos.resize((size_t)gRoom * 3);
        normal.resize((size_t)gRoom * 3);
        uv.resize((size_t)gRoom * 2);
        color.resize((size_t)gRoom * 4);
        gMesh.vertexCount = gRoom;
        gMesh.vertices = pos.data();
        gMesh.normals = normal.data();
        gMesh.texcoords = uv.data();
        gMesh.colors = color.data();
        UploadMesh(&gMesh, true);
        gMesh.vertices = gMesh.normals = gMesh.texcoords = nullptr; // the vectors' memory: UnloadMesh must not free it
        gMesh.colors = nullptr;
        gMesh.vertexCount = (int)m.verts.size();
        gMesh.triangleCount = gMesh.vertexCount / 3;
        return;
    }
    // raylib's buffer order: 0 positions, 1 texture coordinates, 2 normals, 3 colours
    UpdateMeshBuffer(gMesh, 0, pos.data(), (int)(pos.size() * sizeof(float)), 0);
    UpdateMeshBuffer(gMesh, 1, uv.data(), (int)(uv.size() * sizeof(float)), 0);
    UpdateMeshBuffer(gMesh, 2, normal.data(), (int)(normal.size() * sizeof(float)), 0);
    UpdateMeshBuffer(gMesh, 3, color.data(), (int)color.size(), 0);
}

} // namespace

Pass::Pass(const Planetoid& b, const RenderContext& c) : body(b), ctx(c) {
    static const bool on = EnvFlag("RAYLIBGAME_FALLS_DRAW");
    if (!on || !ctx.waterMaterial) return;
    const s0spot::Spot* spot = s0spot::Active();
    const PlanetField* pf = dynamic_cast<const PlanetField*>(body.field.get());
    if (!spot || !pf || pf->terrainSeed() != s0terrain::kFieldSeed) return;
    const s0snap::Snapshot& s = spot->snapshot();
    if (s.nx > kMaxColumns || s.ny > kMaxColumns) return;
    if (spot != gSpot || s.tick != gTick) {
        gSpot = spot;
        gTick = s.tick;
        Upload(*spot);
    }
    if (!gMesh.vertexCount) return;
    todo = active = true;
    // The camera in box metres, then its distance to the drawn bounds.
    const s0spot::Inputs& in = spot->inputs();
    const Vector3 cam = body.toLocal(ctx.cameraPos);
    const float along = std::max(1.0f, Vector3DotProduct(cam, in.up));
    const float at[3] = { Vector3DotProduct(cam, in.east) / along * in.radius + 0.5f * s.nx * s.cellM,
                          Vector3DotProduct(cam, in.north) / along * in.radius + 0.5f * s.ny * s.cellM,
                          Vector3Length(cam) - in.floorRadius };
    for (int k = 0; k < 3; ++k) {
        const float d = std::max({ gLo[k] - at[k], at[k] - gHi[k], 0.0f }) * body.scale;
        d2 += d * d;
    }
    hide(ctx, 1);
}

Pass::~Pass() {
    if (!active) return;
    hide(ctx, 0);
    rlDisableShader(); // SetShaderValue leaves a program bound
}

void Pass::hide(const RenderContext& c, int on) const {
    const s0spot::Spot* spot = s0spot::Active();
    Shader* programs[2] = { &c.waterMaterial->shader, c.waterSurfaceShader };
    for (Shader* sh : programs) {
        if (!sh || !sh->id) continue;
        SetShaderValue(*sh, GetShaderLocation(*sh, "s0Hide"), &on, SHADER_UNIFORM_INT);
        if (!on || !spot) continue;
        const s0spot::Inputs& in = spot->inputs();
        const s0snap::Snapshot& s = spot->snapshot();
        const Vector3 anchor = (body.toWorldD(Anchor(in)) - c.renderOrigin).toFloat();
        // Render space to body metres: the axes over the body's scale.
        const Vector3 axis[3] = { Vector3Scale(body.dirToWorld(in.east), 1.0f / body.scale),
                                  Vector3Scale(body.dirToWorld(in.north), 1.0f / body.scale),
                                  Vector3Scale(body.dirToWorld(in.up), 1.0f / body.scale) };
        const float frame[4] = { in.radius / s.cellM, in.floorRadius, (float)s.nx, (float)s.ny };
        const float top = (float)s.nz;
        SetShaderValue(*sh, GetShaderLocation(*sh, "s0Anchor"), &anchor, SHADER_UNIFORM_VEC3);
        SetShaderValue(*sh, GetShaderLocation(*sh, "s0East"), &axis[0], SHADER_UNIFORM_VEC3);
        SetShaderValue(*sh, GetShaderLocation(*sh, "s0North"), &axis[1], SHADER_UNIFORM_VEC3);
        SetShaderValue(*sh, GetShaderLocation(*sh, "s0Up"), &axis[2], SHADER_UNIFORM_VEC3);
        SetShaderValue(*sh, GetShaderLocation(*sh, "s0Frame"), frame, SHADER_UNIFORM_VEC4);
        SetShaderValue(*sh, GetShaderLocation(*sh, "s0Top"), &top, SHADER_UNIFORM_FLOAT);
        SetShaderValueV(*sh, GetShaderLocation(*sh, "s0Wet"), gMask.data(), SHADER_UNIFORM_IVEC4, kMaxColumns);
        SetShaderValueV(*sh, GetShaderLocation(*sh, "s0Low"), gLow.data(), SHADER_UNIFORM_VEC4, (int)gLow.size() / 4);
    }
}

void Pass::draw(const RenderContext& c, ChunkBatch& batch) {
    if (!todo) return;
    todo = false;
    const s0spot::Spot* spot = s0spot::Active();
    if (!spot) return;
    batch.rebind();
    const DVec3 anchor = Anchor(spot->inputs());
    const double period = 1.0 / std::max(c.texScale, 1e-6f);
    const auto wrap = [period](double v) { return (float)(fmod(fmod(v, period) + period, period)); };
    const Vector3 tex = { wrap(anchor.x), wrap(anchor.y), wrap(anchor.z) };
    const float noClip[3] = { 1e9f, 1e9f, 1e9f };
    const int own = 0, all = 0;
    const int loc = GetShaderLocation(c.waterMaterial->shader, "s0Hide");
    batch.setUniform(loc, &own, SHADER_UNIFORM_INT); // its own surface is not the old water
    batch.setUniform(c.waterHandLoc, &all, SHADER_UNIFORM_INT);
    batch.setUniform(c.waterTexOriginLoc, &tex, SHADER_UNIFORM_VEC3);
    batch.setUniform(c.waterClipLoc, noClip, SHADER_UNIFORM_VEC3);
    batch.draw(gMesh, body.localModel(anchor, c.renderOrigin));
    const int on = 1;
    batch.setUniform(loc, &on, SHADER_UNIFORM_INT);
    if (c.drawCalls) ++*c.drawCalls;
}

} // namespace s0surface

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {

// A flat box: bed 1 m everywhere, dry.
s0snap::Snapshot Flat(int n) {
    s0snap::Snapshot s;
    s.nx = s.ny = n;
    s.nz = 8;
    s.col.assign((size_t)n * n, s0snap::Column{});
    for (s0snap::Column& c : s.col) c.bedM = 1;
    return s;
}

void Fill(s0snap::Snapshot& s, int i, int j, float bed, float depth) {
    s0snap::Column& c = s.col[(size_t)j * s.nx + i];
    c.bedM = bed;
    c.depthM = depth;
    c.surfM = bed + depth;
}

} // namespace

TEST(S0Surface, WetColumnsAndTheirBanksOnly) {
    s0snap::Snapshot s = Flat(8);
    for (s0snap::Column& c : s.col) c.bedM = 3; // ground over the water round the pool
    Fill(s, 3, 3, 1, 1);
    Fill(s, 6, 6, 1, 0.01f);
    const s0surface::Mesh m = s0surface::Build(s, {});
    for (int j = 0; j < 8; ++j)
        for (int i = 0; i < 8; ++i) EXPECT_EQ(m.drawn[j * 8 + i] != 0, i >= 2 && i <= 4 && j >= 2 && j <= 4) << i << "," << j;
    ASSERT_EQ(m.verts.size(), 9u * 6);
    for (const s0surface::Vertex& v : m.verts) {
        EXPECT_FLOAT_EQ(v.z, 2.0f); // level over the bank too
        EXPECT_FLOAT_EQ(v.nz, 1.0f);
    }
}

TEST(S0Surface, NoBankOverLowerGroundAndNothingInADryBox) {
    s0snap::Snapshot s = Flat(8);
    EXPECT_TRUE(s0surface::Build(s, {}).verts.empty());
    Fill(s, 3, 3, 1, 1); // its neighbours' beds (1 m) are under its surface: no bank
    EXPECT_EQ(s0surface::Build(s, {}).verts.size(), 6u);
}

TEST(S0Surface, NeighboursShareCornersAndADropKeepsEachLevel) {
    s0snap::Snapshot s = Flat(8);
    Fill(s, 2, 2, 1, 1.0f);
    Fill(s, 3, 2, 1, 1.2f);
    s0surface::Mesh m = s0surface::Build(s, {});
    ASSERT_EQ(m.verts.size(), 12u);
    EXPECT_EQ(m.walls, 0);
    EXPECT_FLOAT_EQ(m.verts[1].z, 2.1f); // (3, 2) from the west column
    EXPECT_FLOAT_EQ(m.verts[6].z, 2.1f); // and from the east one
    Fill(s, 3, 2, 1, 4.0f);
    m = s0surface::Build(s, {});
    EXPECT_FLOAT_EQ(m.verts[1].z, 2.0f);
    EXPECT_FLOAT_EQ(m.verts[6].z, 5.0f);
}

// A wall closes a step on each of the four sides, facing out over the lower water; none where a drop falls.
TEST(S0Surface, AWallClosesAStepButNotAFall) {
    const int di[4] = { -1, 1, 0, 0 }, dj[4] = { 0, 0, -1, 1 }; // s0snap::Face
    for (int f = 0; f < 4; ++f) {
        s0snap::Snapshot s = Flat(8);
        Fill(s, 3, 3, 1, 4.0f);
        Fill(s, 3 + di[f], 3 + dj[f], 1, 1.0f);
        s0surface::Mesh m = s0surface::Build(s, {});
        ASSERT_EQ(m.walls, 1) << f;
        ASSERT_EQ(m.verts.size(), 18u) << f;
        const s0surface::Vertex* w = &m.verts[12];
        float lo = 1e9f, hi = -1e9f;
        for (int k = 0; k < 6; ++k) { lo = std::min(lo, w[k].z); hi = std::max(hi, w[k].z); }
        EXPECT_FLOAT_EQ(lo, 2.0f);
        EXPECT_FLOAT_EQ(hi, 5.0f);
        const Vector3 a = { w[1].x - w[0].x, w[1].y - w[0].y, w[1].z - w[0].z }, b = { w[2].x - w[0].x, w[2].y - w[0].y, w[2].z - w[0].z };
        const Vector3 n = Vector3Normalize(Vector3CrossProduct(a, b));
        EXPECT_NEAR(n.x, di[f], 1e-5f) << f; // counter-clockwise seen from the lower side
        EXPECT_NEAR(n.y, dj[f], 1e-5f) << f;
        s0snap::Drop d;
        d.i = d.j = 3;
        d.face = (uint8_t)f;
        d.q = 1;
        d.lipDepthM = 4;
        s.drop.push_back(d);
        m = s0surface::Build(s, {});
        EXPECT_EQ(m.walls, 0) << f;
    }
}

// Every edge two drawn columns share is closed, whatever their levels: both sides' heights are equal, or a wall spans them.
TEST(S0Surface, NoOpenSlitBetweenColumns) {
    s0snap::Snapshot s = Flat(12);
    uint32_t r = 1;
    for (int j = 0; j < 12; ++j)
        for (int i = 0; i < 12; ++i) { r = r * 1664525u + 1013904223u; Fill(s, i, j, 1, 0.1f + (r >> 24) / 100.0f); }
    const s0surface::Mesh m = s0surface::Build(s, {});
    const size_t quads = 12 * 12 * 6;
    ASSERT_EQ(m.verts.size(), quads + 6 * (size_t)m.walls);
    const auto z = [&](int i, int j, int k) { // corner k of column (i, j), from its quad's order 0 1 3 0 3 2
        const int at[4] = { 0, 1, 5, 2 };
        return m.verts[((size_t)j * 12 + i) * 6 + at[k]].z;
    };
    const auto closed = [&](float x, float y, float a, float b) {
        if (std::fabs(a - b) < 2e-3f) return true;
        bool lo = false, hi = false;
        for (size_t v = quads; v < m.verts.size(); ++v) {
            if (m.verts[v].x != x || m.verts[v].y != y) continue;
            lo = lo || std::fabs(m.verts[v].z - std::min(a, b)) < 2e-3f;
            hi = hi || std::fabs(m.verts[v].z - std::max(a, b)) < 2e-3f;
        }
        return lo && hi;
    };
    for (int j = 0; j < 12; ++j)
        for (int i = 0; i < 12; ++i) {
            if (i < 11) {
                EXPECT_TRUE(closed(i + 1, j, z(i, j, 1), z(i + 1, j, 0))) << i << "," << j;
                EXPECT_TRUE(closed(i + 1, j + 1, z(i, j, 3), z(i + 1, j, 2))) << i << "," << j;
            }
            if (j < 11) {
                EXPECT_TRUE(closed(i, j + 1, z(i, j, 2), z(i, j + 1, 0))) << i << "," << j;
                EXPECT_TRUE(closed(i + 1, j + 1, z(i, j, 3), z(i, j + 1, 1))) << i << "," << j;
            }
        }
}

// Thin water lies on the drawn ground; deep water keeps the solver's level, so a lake over an uneven bed is flat.
TEST(S0Surface, ThinWaterFollowsTheDrawnGroundAndALakeIsFlat) {
    s0snap::Snapshot s = Flat(8);
    std::vector<int64_t> ground(64, 1100000); // drawn 0.1 m over the solver's bed
    Fill(s, 1, 1, 1, 0.2f);
    Fill(s, 5, 5, 1, 2.0f);
    const s0surface::Mesh m = s0surface::Build(s, ground);
    ASSERT_EQ(m.verts.size(), 12u);
    EXPECT_NEAR(m.verts[0].z, 1.3f, 1e-5f);
    EXPECT_NEAR(m.verts[6].z, 3.0f, 1e-5f);
}

TEST(S0Surface, MeetsAFallsSheetAtItsLip) {
    const s0snap::Snapshot s = s0snap::BuildMockSnapshot();
    fallstrands::Landed landed;
    const auto sheets = fallstrands::Build(s, {}, landed);
    const s0surface::Mesh m = s0surface::Build(s, {});
    ASSERT_FALSE(sheets.empty());
    for (const fallstrands::Sheet& sh : sheets)
        for (int k = 0; k <= sh.faces; ++k) { // its first row lies over the lip column: the surface there is as high
            float best = 1e9f;
            for (const s0surface::Vertex& v : m.verts)
                if (std::fabs(v.x - sh.v[k].x) <= 1 && std::fabs(v.y - sh.v[k].y) <= 1) best = std::min(best, std::fabs(v.z - sh.v[k].z));
            EXPECT_LT(best, 0.05f) << k;
        }
}

// Old water in a cave under the river stays: the hidden heights start just under the drawn bed.
TEST(S0Surface, OldWaterUnderTheBedIsKept) {
    s0snap::Snapshot s = Flat(16);
    Fill(s, 1, 1, 6, 1);
    Fill(s, 2, 1, 5, 1);
    Fill(s, 9, 9, 2, 1);
    const auto low = s0surface::Low(s, s0surface::Build(s, {}));
    EXPECT_FLOAT_EQ(low[0], 4.5f);
    EXPECT_FLOAT_EQ(low[s0surface::kTiles + 1], 1.5f);
    EXPECT_GT(low[1], 1e8f);
}

TEST(S0Surface, TheMaskHasTheDrawnColumnsOnly) {
    s0snap::Snapshot s = Flat(64);
    Fill(s, 0, 0, 1, 1);
    Fill(s, 63, 40, 1, 1);
    const std::vector<int> bits = s0surface::Mask(s, s0surface::Build(s, {}));
    ASSERT_EQ(bits.size(), (size_t)s0surface::kMaxColumns * 4);
    EXPECT_EQ(bits[0], 1);
    EXPECT_EQ((uint32_t)bits[40 * 4 + 1], 0x80000000u);
    int set = 0;
    for (int b : bits) set += b != 0;
    EXPECT_EQ(set, 2);
}
#endif
