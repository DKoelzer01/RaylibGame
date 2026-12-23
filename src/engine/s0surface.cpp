#include "s0surface.h"

#include "envflag.h"
#include "object.h"
#include "s0spot.h"
#include "s0terrain.h"
#include "voxel.h"
#include "world.h"

#include <raymath.h>
#include <rlgl.h>
#include <algorithm>
#include <cmath>
#include <map>

namespace s0surface {
namespace {

bool Wet(const s0snap::Column& c) { return c.depthM >= kMinDepthM && std::isfinite(c.surfM); }

// The corners of a column: 0 (i, j), 1 (i + 1, j), 2 (i, j + 1), 3 (i + 1, j + 1).
constexpr int kCx[4] = { 0, 1, 0, 1 }, kCy[4] = { 0, 0, 1, 1 };

} // namespace

Mesh Build(const s0snap::Snapshot& s, const std::vector<fallstrands::Strand>& strands) {
    const int nx = s.nx, ny = s.ny;
    Mesh out;
    out.drawn.assign((size_t)nx * ny, 0);
    const auto inside = [&](int i, int j) { return i >= 0 && j >= 0 && i < nx && j < ny; };

    // Each drawn column's level: its surface, or (a dry bank whose ground is over the water beside it) that water's.
    std::vector<float> level((size_t)nx * ny, 0.0f);
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            const s0snap::Column& c = s.at(i, j);
            const size_t q = (size_t)j * nx + i;
            if (Wet(c)) { level[q] = c.surfM; out.drawn[q] = 1; continue; }
            if (c.depthM > 0) continue;
            float sum = 0;
            int n = 0;
            for (int dj = -1; dj <= 1; ++dj)
                for (int di = -1; di <= 1; ++di) {
                    if (!inside(i + di, j + dj)) continue;
                    const s0snap::Column& b = s.at(i + di, j + dj);
                    if (Wet(b) && b.surfM <= c.bedM) { sum += b.surfM; ++n; }
                }
            if (n) { level[q] = sum / n; out.drawn[q] = 1; }
        }

    // The lip heights the strands start at, by grid corner.
    std::multimap<std::pair<int, int>, float> lips;
    for (const fallstrands::Strand& st : strands)
        for (int e = 0; e < 2; ++e)
            lips.insert({ { (int)std::lround(st.v[e].x / s.cellM), (int)std::lround(st.v[e].y / s.cellM) }, st.v[e].z });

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
                    if (!Wet(c) || std::fabs(c.surfM - level[q]) > kJoinM) continue;
                    z += c.surfM;
                    v.depth += c.depthM;
                    v.velX += c.velX;
                    v.velY += c.velY;
                    ++n;
                }
                v.z = level[q];
                if (n) { v.z = z / n; v.depth /= n; v.velX /= n; v.velY /= n; }
                float best = kJoinM;
                const auto range = lips.equal_range({ cx, cy });
                for (auto it = range.first; it != range.second; ++it)
                    if (std::fabs(it->second - level[q]) <= best) { best = std::fabs(it->second - level[q]); v.z = it->second; }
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
    return out;
}

std::vector<int> Mask(const s0snap::Snapshot& s, const Mesh& m) {
    std::vector<uint32_t> bits((size_t)kMaxColumns * 4, 0);
    for (int j = 0; j < std::min(s.ny, kMaxColumns); ++j)
        for (int i = 0; i < std::min(s.nx, kMaxColumns); ++i)
            if (m.drawn[(size_t)j * s.nx + i]) bits[(size_t)j * 4 + i / 32] |= 1u << (i & 31);
    return std::vector<int>(bits.begin(), bits.end());
}

// ---- GL ----
namespace {

::Mesh gMesh{};
std::vector<int> gMask;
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
    const Mesh m = Build(s, fallstrands::Build(s));
    gMask = Mask(s, m);
    if (gMesh.vaoId) UnloadMesh(gMesh);
    gMesh = ::Mesh{};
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
    gMesh.vertexCount = (int)m.verts.size();
    gMesh.triangleCount = gMesh.vertexCount / 3;
    gMesh.vertices = pos.data();
    gMesh.normals = normal.data();
    gMesh.texcoords = uv.data();
    gMesh.colors = color.data();
    UploadMesh(&gMesh, false);
    gMesh.vertices = gMesh.normals = gMesh.texcoords = nullptr; // the vectors' memory: UnloadMesh must not free it
    gMesh.colors = nullptr;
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
    if (!gMesh.vaoId) return;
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
    EXPECT_FLOAT_EQ(m.verts[1].z, 2.1f); // (3, 2) from the west column
    EXPECT_FLOAT_EQ(m.verts[6].z, 2.1f); // and from the east one
    Fill(s, 3, 2, 1, 4.0f);
    m = s0surface::Build(s, {});
    EXPECT_FLOAT_EQ(m.verts[1].z, 2.0f);
    EXPECT_FLOAT_EQ(m.verts[6].z, 5.0f);
}

TEST(S0Surface, EndsOnTheStrandsLipWithNoGap) {
    const s0snap::Snapshot s = s0snap::BuildMockSnapshot();
    const auto strands = fallstrands::Build(s);
    const s0surface::Mesh m = s0surface::Build(s, strands);
    ASSERT_FALSE(strands.empty());
    for (const fallstrands::Strand& st : strands)
        for (int e = 0; e < 2; ++e) {
            bool met = false;
            for (const s0surface::Vertex& v : m.verts)
                met = met || (v.x == st.v[e].x && v.y == st.v[e].y && std::fabs(v.z - st.v[e].z) < 0.01f);
            EXPECT_TRUE(met) << (int)st.i << "," << (int)st.j;
        }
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
