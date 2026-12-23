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
#include <functional>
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
        surf[q] = c.surfM + fallstrands::DrawnLift(out.ground[q], c.bedM, c.depthM);
    }

    // Water on a cliff's face: ground over it on one side, a drop on the other. The drawn ground slopes through such a
    // column, so a level quad would stick out of the cliff, and its water is a step of the fall's sheet.
    const auto step = [&](int i, int j) {
        const s0snap::Column& c = s.at(i, j);
        const auto from = [&](int di, int dj) {
            if (!inside(i + di, j + dj) || !inside(i - di, j - dj)) return false;
            const s0snap::Column& up = s.at(i + di, j + dj);
            const s0snap::Column& down = s.at(i - di, j - dj);
            return up.bedM - c.surfM > fallstrands::kDropStepM &&
                   c.bedM - (down.depthM > 0 ? down.surfM : down.bedM) > fallstrands::kDropStepM;
        };
        return from(1, 0) || from(-1, 0) || from(0, 1) || from(0, -1);
    };
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
            if (Wet(s.at(i, j))) out.drawn[(size_t)j * nx + i] = step(i, j) ? kHidesOnly : kQuad;

    // Whether the drawn ground of a dry column hides a quad at z out to its edges, but for those the water itself is at.
    const auto hidden = [&](int i, int j, float z) {
        constexpr int di[4] = { -1, 1, 0, 0 }, dj[4] = { 0, 0, -1, 1 };
        for (int f = 0; f < 4; ++f) {
            if (!inside(i + di[f], j + dj[f])) continue;
            const size_t o = (size_t)(j + dj[f]) * nx + i + di[f];
            if (Wet(s.col[o]) && std::fabs(surf[o] - z) <= kJoinM) continue;
            if (0.5f * (out.ground[(size_t)j * nx + i] + out.ground[o]) < z - kJoinM) return false;
        }
        return true;
    };

    // Each drawn column's level: its surface, or (a dry bank whose ground is over the water beside it) that water's: the
    // highest its ground hides, never a mean of two waters a step apart, which would float between them.
    std::vector<float> level((size_t)nx * ny, 0.0f);
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            const s0snap::Column& c = s.at(i, j);
            const size_t q = (size_t)j * nx + i;
            if (Wet(c)) { level[q] = surf[q]; continue; }
            if (c.depthM > 0) continue;
            float beside[8];
            int n = 0;
            for (int dj = -1; dj <= 1; ++dj)
                for (int di = -1; di <= 1; ++di) {
                    if (!inside(i + di, j + dj)) continue;
                    const size_t o = (size_t)(j + dj) * nx + i + di;
                    if (Wet(s.col[o]) && out.drawn[o] == kQuad && surf[o] <= out.ground[q]) beside[n++] = surf[o];
                }
            if (n) out.drawn[q] = kHidesOnly;
            std::sort(beside, beside + n, std::greater<float>());
            for (int a = 0, b = 0; a < n; a = b) {
                float sum = 0;
                for (; b < n && beside[a] - beside[b] <= kJoinM; ++b) sum += beside[b];
                level[q] = sum / (b - a);
                if (hidden(i, j, level[q])) { out.drawn[q] = kQuad; break; }
            }
        }

    std::vector<Vertex> corner((size_t)nx * ny * 4); // column * 4 + corner
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            const size_t q = (size_t)j * nx + i;
            if (out.drawn[q] != kQuad) continue;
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
        if (out.drawn[q] != kQuad) continue;
        const Vertex* c = &corner[q * 4];
        const float dx = (c[1].z + c[3].z - c[0].z - c[2].z) / (2 * s.cellM);
        const float dy = (c[2].z + c[3].z - c[0].z - c[1].z) / (2 * s.cellM);
        quad[q] = Vector3Normalize({ -dx, -dy, 1.0f });
    }
    const auto addQuad = [&](int i, int j) {
            const size_t q = (size_t)j * nx + i;
            Vertex v[4];
            for (int k = 0; k < 4; ++k) {
                v[k] = corner[q * 4 + k];
                const int cx = i + kCx[k], cy = j + kCy[k];
                Vector3 n{};
                for (int m = 0; m < 4; ++m) {
                    const int a = cx - kCx[m], b = cy - kCy[m];
                    if (!inside(a, b)) continue;
                    const size_t o = (size_t)b * nx + a;
                    if (out.drawn[o] == kQuad && std::fabs(corner[o * 4 + m].z - v[k].z) < 1e-3f) n = Vector3Add(n, quad[o]);
                }
                n = Vector3Normalize(n);
                v[k].nx = n.x; v[k].ny = n.y; v[k].nz = n.z;
            }
            for (int k : { 0, 1, 3, 0, 3, 2 }) out.verts.push_back(v[k]);
    };

    // Walls: neighbours average different columns round a shared corner, so their edges can part there, not only at a step.
    std::set<std::tuple<int, int, int>> falls;
    for (const s0snap::Drop& d : s.drop)
        if (d.q > 0 && d.lipDepthM > 0) falls.insert({ d.i, d.j, d.face });
    // Per face (s0snap::Face): the neighbour's step, this column's two corners with its outside on their right, and the
    // neighbour's corners at the same two places.
    constexpr struct { int di, dj, a, b, na, nb; } kFaces[4] = { { -1, 0, 2, 0, 3, 1 }, { 1, 0, 1, 3, 0, 2 },
                                                                { 0, -1, 0, 1, 2, 3 }, { 0, 1, 3, 2, 1, 0 } };
    const auto addWalls = [&](int i, int j) {
        const size_t q = (size_t)j * nx + i;
        int n = 0;
        for (int f = 0; f < 4; ++f) {
            const auto& face = kFaces[f];
            if (!inside(i + face.di, j + face.dj)) continue;
            const size_t o = (size_t)(j + face.dj) * nx + i + face.di;
            const bool quad = out.drawn[o] == kQuad;
            const bool fall = falls.count({ i, j, f }) > 0 || (out.drawn[o] == kHidesOnly && out.ground[o] < level[q]);
            if (!quad && !fall) continue;
            const Vertex top[2] = { corner[q * 4 + face.a], corner[q * 4 + face.b] };
            float low[2] = { out.ground[q], out.ground[q] };
            if (quad) { low[0] = corner[o * 4 + face.na].z; low[1] = corner[o * 4 + face.nb].z; }
            if (fall) for (float& z : low) z = std::max(z, out.ground[q]);
            if (top[0].z - low[0] < 1e-3f && top[1].z - low[1] < 1e-3f) continue; // the other side draws it, or none
            Vertex v[4] = { top[0], top[1], top[0], top[1] };
            for (int k = 0; k < 2; ++k) v[2 + k].z = std::min(top[k].z, low[k]);
            for (Vertex& w : v) { w.nx = (float)face.di; w.ny = (float)face.dj; w.nz = 0; }
            for (int k : { 2, 3, 1, 2, 1, 0 }) out.verts.push_back(v[k]);
            ++n;
        }
        return n;
    };

    for (int tj = 0; tj < ny; tj += kTile)
        for (int ti = 0; ti < nx; ti += kTile) {
            Mesh::Tile t;
            t.first = (int)out.verts.size();
            const auto each = [&](const auto& add) {
                for (int j = tj; j < std::min(ny, tj + kTile); ++j)
                    for (int i = ti; i < std::min(nx, ti + kTile); ++i)
                        if (out.drawn[(size_t)j * nx + i] == kQuad) add(i, j);
            };
            each([&](int i, int j) {
                addQuad(i, j);
                ++t.quads;
                t.x += (i + 0.5f) * s.cellM;
                t.y += (j + 0.5f) * s.cellM;
                t.z += level[(size_t)j * nx + i];
            });
            if (!t.quads) continue;
            each([&](int i, int j) { t.walls += addWalls(i, j); });
            t.x /= t.quads; t.y /= t.quads; t.z /= t.quads;
            out.walls += t.walls;
            out.tiles.push_back(t);
        }
    return out;
}

std::vector<float> Floor(const s0snap::Snapshot& s, const Mesh& m) {
    std::vector<float> floor((size_t)kMaxColumns * kMaxColumns, 1e9f);
    for (int j = 0; j < std::min(s.ny, kMaxColumns); ++j)
        for (int i = 0; i < std::min(s.nx, kMaxColumns); ++i) {
            const size_t q = (size_t)j * s.nx + i;
            if (m.drawn[q]) floor[(size_t)j * kMaxColumns + i] = m.ground[q] - 0.5f;
        }
    return floor;
}

// ---- GL ----
namespace {

::Mesh gMesh{};                      // buffers of gRoom vertices, of which vertexCount are drawn
int gRoom = 0;
std::vector<Mesh::Tile> gTiles;
std::vector<Vector3> gMiddle;        // of each tile, from the anchor, body-local
unsigned int gFloor = 0;             // the texture Floor fills
constexpr int kFloorUnit = 19;       // past the height surface's tiles and the light grid (18)
const s0spot::Spot* gSpot = nullptr; // whose tick gMesh holds
int64_t gTick = -1;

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
    gTiles = m.tiles;
    gMesh.vertexCount = (int)m.verts.size();
    gMesh.triangleCount = gMesh.vertexCount / 3;
    if (m.verts.empty()) return;
    const std::vector<float> floor = Floor(s, m);
    if (!gFloor) gFloor = rlLoadTexture(floor.data(), kMaxColumns, kMaxColumns, RL_PIXELFORMAT_UNCOMPRESSED_R32, 1);
    else rlUpdateTexture(gFloor, 0, 0, kMaxColumns, kMaxColumns, RL_PIXELFORMAT_UNCOMPRESSED_R32, floor.data());
    const DVec3 anchor = Anchor(in);
    gMiddle.clear();
    for (const Mesh::Tile& t : gTiles) gMiddle.push_back((Local(in, s, t.x, t.y, t.z) - anchor).toFloat());
    std::vector<float> pos, normal, uv;
    std::vector<unsigned char> color;
    for (const Vertex& v : m.verts) {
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
    active = true;
    model = body.localModel(Anchor(spot->inputs()), ctx.renderOrigin);
    for (size_t t = 0; t < gTiles.size(); ++t)
        order.push_back({ Vector3DistanceSqr(Vector3Transform(gMiddle[t], model), ctx.cameraPos), (int)t });
    std::sort(order.begin(), order.end());
    rlActiveTextureSlot(kFloorUnit);
    rlEnableTexture(gFloor);
    rlActiveTextureSlot(0);
    hide(ctx, 1);
}

Pass::~Pass() {
    if (!active) return;
    hide(ctx, 0);
    rlActiveTextureSlot(kFloorUnit);
    rlDisableTexture();
    rlActiveTextureSlot(0);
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
        SetShaderValue(*sh, GetShaderLocation(*sh, "s0Floor"), &kFloorUnit, SHADER_UNIFORM_INT);
    }
}

void Pass::draw(const RenderContext& c, ChunkBatch& batch, float d2) {
    if (next >= order.size() || order[next].first > d2) return;
    const s0spot::Spot* spot = s0spot::Active();
    if (!spot) return;
    batch.rebind();
    const DVec3 anchor = Anchor(spot->inputs());
    const double period = 1.0 / std::max(c.texScale, 1e-6f);
    const auto wrap = [period](double v) { return (float)(fmod(fmod(v, period) + period, period)); };
    const Vector3 tex = { wrap(anchor.x), wrap(anchor.y), wrap(anchor.z) };
    const float noClip[3] = { 1e9f, 1e9f, 1e9f };
    const int own = 0, all = 0, on = 1;
    const s0spot::Inputs& in = spot->inputs(); // the walls are counter-clockwise in the box's frame, which can be left-handed
    const bool rightHanded = Vector3DotProduct(Vector3CrossProduct(in.east, in.north), in.up) > 0;
    const int loc = GetShaderLocation(c.waterMaterial->shader, "s0Hide");
    batch.setUniform(loc, &own, SHADER_UNIFORM_INT); // its own surface is not the old water
    batch.setUniform(c.waterHandLoc, &all, SHADER_UNIFORM_INT);
    batch.setUniform(c.waterTexOriginLoc, &tex, SHADER_UNIFORM_VEC3);
    batch.setUniform(c.waterClipLoc, noClip, SHADER_UNIFORM_VEC3);
    for (; next < order.size() && order[next].first <= d2; ++next) {
        const Mesh::Tile& t = gTiles[order[next].second];
        // The walls that face the camera are in front of the tile's surface they overlap; those that face away are behind
        // it (the far side of the water one looks into), and are seen only from under water.
        const auto walls = [&](bool facing) {
            if (!t.walls) return;
            rlEnableBackfaceCulling();
            rlSetCullFace(facing == rightHanded ? RL_CULL_FACE_BACK : RL_CULL_FACE_FRONT);
            batch.drawPart(gMesh, model, t.first + t.quads * 6, t.walls * 6);
            rlSetCullFace(RL_CULL_FACE_BACK);
            rlDisableBackfaceCulling(); // as the water pass has it
        };
        walls(true);
        batch.drawPart(gMesh, model, t.first, t.quads * 6);
        walls(false);
        if (c.drawCalls) *c.drawCalls += t.walls ? 3 : 1;
    }
    batch.setUniform(loc, &on, SHADER_UNIFORM_INT);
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

void Dry(s0snap::Snapshot& s, int i, int j, float bed) {
    s.col[(size_t)j * s.nx + i] = s0snap::Column{};
    s.col[(size_t)j * s.nx + i].bedM = bed;
}

// The test spot's fall, heights as measured there at tick 1200: the river at x >= 5, one column half way down the cliff, the
// pool at x < 4. Rows 2..5 are wet, the others are the banks.
s0snap::Snapshot Cliff() {
    s0snap::Snapshot s = Flat(8);
    for (int j = 0; j < 8; ++j)
        for (int i = 0; i < 8; ++i) {
            const bool wet = j >= 2 && j <= 5;
            Fill(s, i, j, i >= 5 ? 21.46f : i == 4 ? 17.27f : 11.0f, i >= 5 ? 0.16f : i == 4 ? 0.14f : 1.73f);
            if (!wet) Dry(s, i, j, i >= 5 ? 21.70f : i == 4 ? 17.50f : 13.0f);
        }
    return s;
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

// A wall closes a step on each of the four sides, facing out over the lower water; where a drop falls, only the lip's water.
TEST(S0Surface, AWallClosesAStepAndTheFrontOfALip) {
    const int di[4] = { -1, 1, 0, 0 }, dj[4] = { 0, 0, -1, 1 }; // s0snap::Face
    for (int f = 0; f < 4; ++f) {
        s0snap::Snapshot s = Flat(8);
        Fill(s, 3, 3, 4, 1.0f);
        Fill(s, 3 + di[f], 3 + dj[f], 1, 1.0f);
        const auto wall = [&](float bottom) {
            const s0surface::Mesh m = s0surface::Build(s, {});
            ASSERT_EQ(m.walls, 1) << f;
            ASSERT_EQ(m.verts.size(), 18u) << f;
            ASSERT_EQ(m.tiles.size(), 1u);
            EXPECT_EQ(m.tiles[0].quads, 2);
            const s0surface::Vertex* w = &m.verts[12];
            float lo = 1e9f, hi = -1e9f;
            for (int k = 0; k < 6; ++k) { lo = std::min(lo, w[k].z); hi = std::max(hi, w[k].z); }
            EXPECT_FLOAT_EQ(lo, bottom) << f;
            EXPECT_FLOAT_EQ(hi, 5.0f) << f;
            const Vector3 a = { w[1].x - w[0].x, w[1].y - w[0].y, w[1].z - w[0].z }, b = { w[2].x - w[0].x, w[2].y - w[0].y, w[2].z - w[0].z };
            const Vector3 n = Vector3Normalize(Vector3CrossProduct(a, b));
            EXPECT_NEAR(n.x, di[f], 1e-5f) << f; // counter-clockwise seen from the lower side
            EXPECT_NEAR(n.y, dj[f], 1e-5f) << f;
        };
        wall(2.0f); // the lower water
        s0snap::Drop d;
        d.i = d.j = 3;
        d.face = (uint8_t)f;
        d.q = 1;
        d.lipDepthM = 1;
        s.drop.push_back(d);
        wall(4.0f); // the lip's bed
        s.col[(size_t)(3 + dj[f]) * 8 + 3 + di[f]] = s0snap::Column{}; // a dry foot: the lip's front is still closed
        const s0surface::Mesh m = s0surface::Build(s, {});
        EXPECT_EQ(m.walls, 1) << f;
    }
}

// No lid half way down the fall and no walls from it to the pool: that water is the sheet's. The old water stays out there.
TEST(S0Surface, NothingLevelOnACliffsFace) {
    const s0snap::Snapshot s = Cliff();
    const s0surface::Mesh m = s0surface::Build(s, {});
    ASSERT_FALSE(m.verts.empty());
    for (const s0surface::Vertex& v : m.verts) EXPECT_TRUE(v.z < 12.8f || v.z > 21.4f) << v.x << "," << v.y << "," << v.z;
    const std::vector<float> floor = s0surface::Floor(s, m);
    for (int j = 2; j <= 5; ++j) {
        EXPECT_EQ(m.drawn[(size_t)j * 8 + 4], s0surface::kHidesOnly);
        EXPECT_FLOAT_EQ(floor[(size_t)j * s0surface::kMaxColumns + 4], 16.77f);
        int front = 0; // the lip's water is closed towards the cliff though no drop is listed
        for (const s0surface::Mesh::Tile& t : m.tiles)
            for (int k = t.first + t.quads * 6; k < t.first + (t.quads + t.walls) * 6; k += 6)
                front += m.verts[k].nx == -1 && m.verts[k].x == 5 && std::min(m.verts[k].y, m.verts[k + 1].y) == j;
        EXPECT_EQ(front, 1) << j;
    }
}

// A dry bank beside two waters a step apart takes the level of one, not a height between them, and none where the drawn
// ground falls away from under it (the bank at the lip's corner).
TEST(S0Surface, ABankNeverFloatsBetweenTwoWaters) {
    s0snap::Snapshot s = Cliff();
    s0surface::Mesh m = s0surface::Build(s, {});
    EXPECT_EQ(m.drawn[1 * 8 + 4], s0surface::kQuad); // on the cliff: at the pool's level
    EXPECT_EQ(m.drawn[1 * 8 + 5], s0surface::kHidesOnly);
    EXPECT_EQ(m.drawn[1 * 8 + 6], s0surface::kQuad);
    s = Flat(8); // a ridge at x = 4 between a pool at 4 m and one at 2 m
    for (int j = 0; j < 8; ++j)
        for (int i = 0; i < 8; ++i) {
            if (i == 4) s.col[(size_t)j * 8 + i].bedM = 5;
            else Fill(s, i, j, i < 4 ? 3.5f : 1.0f, i < 4 ? 0.5f : 1.0f);
        }
    m = s0surface::Build(s, {});
    EXPECT_EQ(m.drawn[3 * 8 + 4], s0surface::kQuad);
    for (const s0surface::Vertex& v : m.verts) EXPECT_TRUE(std::fabs(v.z - 2) < 1e-4f || std::fabs(v.z - 4) < 1e-4f) << v.z;
}

TEST(S0Surface, NoOpenSlitBetweenColumns) {
    constexpr int kN = 12; // two tiles a side, so their seams are in it
    s0snap::Snapshot s = Flat(kN);
    uint32_t r = 1;
    for (int j = 0; j < kN; ++j)
        for (int i = 0; i < kN; ++i) { r = r * 1664525u + 1013904223u; Fill(s, i, j, 1, 0.1f + (r >> 24) / 100.0f); }
    const s0surface::Mesh m = s0surface::Build(s, {});
    ASSERT_EQ(m.tiles.size(), 4u);
    ASSERT_GT(m.walls, 0);
    const auto z = [&](int i, int j, int k) { // corner k of column (i, j), from its quad's order 0 1 3 0 3 2
        const int at[4] = { 0, 1, 5, 2 }, ti = i / 8, tj = j / 8, wide = std::min(8, kN - ti * 8);
        return m.verts[m.tiles[(size_t)tj * 2 + ti].first + ((j - tj * 8) * wide + i - ti * 8) * 6 + at[k]].z;
    };
    const auto closed = [&](float x, float y, float a, float b) {
        if (std::fabs(a - b) < 2e-3f) return true;
        bool lo = false, hi = false;
        for (const s0surface::Mesh::Tile& t : m.tiles)
            for (int v = t.first + t.quads * 6; v < t.first + (t.quads + t.walls) * 6; ++v) {
                if (m.verts[v].x != x || m.verts[v].y != y) continue;
                lo = lo || std::fabs(m.verts[v].z - std::min(a, b)) < 2e-3f;
                hi = hi || std::fabs(m.verts[v].z - std::max(a, b)) < 2e-3f;
            }
        return lo && hi;
    };
    for (int j = 0; j < kN; ++j)
        for (int i = 0; i < kN; ++i) {
            if (i + 1 < kN) {
                EXPECT_TRUE(closed(i + 1, j, z(i, j, 1), z(i + 1, j, 0))) << i << "," << j;
                EXPECT_TRUE(closed(i + 1, j + 1, z(i, j, 3), z(i + 1, j, 2))) << i << "," << j;
            }
            if (j + 1 < kN) {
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
    std::vector<int64_t> ground(s.col.size());
    for (size_t q = 0; q < ground.size(); ++q) ground[q] = std::llround((double)s.col[q].bedM * 1e6) + 125000;
    fallstrands::Landed landed;
    const auto sheets = fallstrands::Build(s, ground, landed);
    const s0surface::Mesh m = s0surface::Build(s, ground);
    ASSERT_FALSE(sheets.empty());
    for (const fallstrands::Sheet& sh : sheets)
        for (int k = 0; k <= sh.faces; ++k) { // its first row lies over the lip column: the surface there is as high
            float best = 1e9f;
            for (const s0surface::Vertex& v : m.verts)
                if (std::fabs(v.x - sh.v[k].x) <= 1 && std::fabs(v.y - sh.v[k].y) <= 1) best = std::min(best, std::fabs(v.z - sh.v[k].z));
            EXPECT_LT(best, 0.05f) << k;
        }
}

// Old water in a cave under the river stays, also under the high side of a drop: the floor is each column's own.
TEST(S0Surface, OldWaterUnderTheBedIsKept) {
    s0snap::Snapshot s = Flat(16);
    Fill(s, 1, 1, 6, 1);
    Fill(s, 2, 1, 2, 1);
    const std::vector<float> floor = s0surface::Floor(s, s0surface::Build(s, {}));
    ASSERT_EQ(floor.size(), (size_t)s0surface::kMaxColumns * s0surface::kMaxColumns);
    EXPECT_FLOAT_EQ(floor[s0surface::kMaxColumns + 1], 5.5f);
    EXPECT_FLOAT_EQ(floor[s0surface::kMaxColumns + 2], 1.5f);
    int drawn = 0;
    for (float z : floor) drawn += z < 1e8f;
    EXPECT_EQ(drawn, 2);
}

// Every vertex is in exactly one tile, and each tile holds its own columns only.
TEST(S0Surface, TilesShareOutTheVertices) {
    const s0snap::Snapshot s = s0snap::BuildMockSnapshot();
    const s0surface::Mesh m = s0surface::Build(s, {});
    ASSERT_GT(m.tiles.size(), 1u);
    int at = 0;
    for (const s0surface::Mesh::Tile& t : m.tiles) {
        EXPECT_EQ(t.first, at);
        at += (t.quads + t.walls) * 6;
        const float x0 = std::floor(t.x / 8) * 8, y0 = std::floor(t.y / 8) * 8;
        for (int k = t.first; k < at; ++k) {
            EXPECT_TRUE(m.verts[k].x >= x0 && m.verts[k].x <= x0 + 8 && m.verts[k].y >= y0 && m.verts[k].y <= y0 + 8);
        }
    }
    EXPECT_EQ((size_t)at, m.verts.size());
}
#endif
