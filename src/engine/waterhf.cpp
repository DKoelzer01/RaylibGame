#include "waterhf.h"
#include "fluid.h"
#include "gpucompute.h"
#include "object.h"
#include "waterfield.h"
#include "worldtypes.h"
#include "external/glad.h"

#include <raymath.h>
#include <rlgl.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <utility>
#include <vector>

namespace {

using Fluid::kTileWords; using Fluid::kTileCur; using Fluid::kTileNbr; using Fluid::kNoTile;
constexpr int kColumns = 256, kTileVertices = kColumns * 6; // two triangles a column
constexpr int kTilesUnit = 18; // the buffer texture's unit: past the SSR's (16, 17), the haze LUT (15) and the local lights (13, 14)
// How far out a tile is drawn (m, to its centre): where level-0 chunks are (GUESS, user 2026-12-10: "about 40-56 m"). The
// design takes it from the live level-of-detail factor; here it is a constant.
constexpr float kRange = 56.0f;
constexpr float kBrickUnits = 4080.0f; // 16 rows of 255 fill units
constexpr float kHandOver = 0.25f;     // water_surface.vs HAND_OVER

// ---------------------------------------------------------------------------------------------
// The corner rule on the CPU: water_surface.vs line for line (the miplands join rule, MIT; the notice is in the shader's
// header and in THIRD_PARTY_NOTICES.md). Floats as the shader's, so the two agree to rounding.
// ---------------------------------------------------------------------------------------------
struct Tiles {
    const uint32_t* w; int cap;
    uint32_t word(uint32_t t, int i) const { return t < (uint32_t)cap ? w[(size_t)t * kTileWords + i] : 0u; }
    uint32_t step(uint32_t t, int face) const { return t == kNoTile || t >= (uint32_t)cap ? kNoTile : word(t, kTileNbr + face); }
    uint32_t lateral(uint32_t t, int dx, int dy) const {
        const int fx = dx < 0 ? 0 : 1, fy = dy < 0 ? 2 : 3;
        if (dx == 0) return dy == 0 ? t : step(t, fy);
        if (dy == 0) return step(t, fx);
        const uint32_t a = step(step(t, fx), fy);
        return a != kNoTile ? a : step(step(t, fy), fx);
    }
    uint32_t tileAt(uint32_t t, int dx, int dy, int dz) const {
        if (dz == 0) return lateral(t, dx, dy);
        const int fz = dz < 0 ? 4 : 5;
        const uint32_t a = step(lateral(t, dx, dy), fz);
        return a != kNoTile ? a : lateral(step(t, fz), dx, dy);
    }
};
struct Col { bool ok = false; float bed = 0.0f, top = 0.0f; Vector2 flow{}; uint32_t kind = 0; uint32_t tile = kNoTile; int col = 0; float lift = 0.0f; };

inline bool Simple(uint32_t r) { return ((r >> 27) & 3u) == 1u; }

Col ColOf(const Tiles& T, uint32_t t, int c, float lift, float cellSize) {
    const uint32_t r = T.word(t, kTileCur + 2 * c);
    float bed = (float)((r >> 12) & 0xFFFu);
    if ((r >> 29) & 1u) {
        const uint32_t td = T.step(t, 4);
        const uint32_t rd = td != kNoTile ? T.word(td, kTileCur + 2 * c) : 0u;
        bed = rd != 0u ? (float)((rd >> 12) & 0xFFFu) - kBrickUnits : -kBrickUnits;
    }
    const uint32_t f = T.word(t, kTileCur + 2 * c + 1);
    const float m = cellSize / 255.0f;
    Col o;
    o.ok = true; o.bed = (bed + lift) * m; o.top = ((float)(r & 0xFFFu) + lift) * m;
    o.flow = { (float)(int16_t)(f & 0xFFFFu) * 0.01f, (float)(int16_t)(f >> 16) * 0.01f };
    o.kind = (r >> 24) & 7u; o.tile = t; o.col = c; o.lift = lift;
    return o;
}

Col ColumnAt(const Tiles& T, uint32_t base, int x, int y, float cellSize) {
    const int dx = x < 0 ? -1 : (x > 15 ? 1 : 0), dy = y < 0 ? -1 : (y > 15 ? 1 : 0);
    const int c = (x - 16 * dx) + 16 * (y - 16 * dy);
    const uint32_t t0 = T.lateral(base, dx, dy);
    const uint32_t r = t0 != kNoTile ? T.word(t0, kTileCur + 2 * c) : 0u;
    const uint32_t cls = (r >> 27) & 3u;
    if (cls == 1u) return ColOf(T, t0, c, 0.0f, cellSize);
    if (cls == 0u) {
        const uint32_t tu = T.tileAt(base, dx, dy, 1);
        if (tu != kNoTile && Simple(T.word(tu, kTileCur + 2 * c))) return ColOf(T, tu, c, kBrickUnits, cellSize);
        if (((r >> 30) & 1u) == 0u) {
            const uint32_t td = T.tileAt(base, dx, dy, -1);
            if (td != kNoTile && Simple(T.word(td, kTileCur + 2 * c))) return ColOf(T, td, c, -kBrickUnits, cellSize);
        }
    }
    return Col{};
}

inline float Mix(float a, float b, float t) { return a * (1.0f - t) + b * t; }
inline float Smoothstep(float e0, float e1, float x) { const float t = std::clamp((x - e0) / (e1 - e0), 0.0f, 1.0f); return t * t * (3.0f - 2.0f * t); }
struct Edge { float foot, joined; };
// a, b: (bed, surface) in either order.
Edge EdgeOf(float aBed, float aTop, float bBed, float bTop, float cellSize) {
    const bool aHigh = aTop >= bTop;
    const float highBed = aHigh ? aBed : bBed, highTop = aHigh ? aTop : bTop, lowTop = aHigh ? bTop : aTop;
    const float under = highBed - lowTop;
    if (under <= 0.0f) return { highTop, 1.0f };
    const float joined = 1.0f - Smoothstep(0.0f, kHandOver * cellSize, under);
    return { Mix(lowTop, highTop, joined), joined };
}

struct Around { float top, deep; Vector2 slope, flow; Col cols[4]; };
Around AroundCorner(const Tiles& T, uint32_t tile, int cx, int cy, const Col& own, float cellSize) {
    Around A{};
    float grounds[4] = {}, surfaces[4] = {}, heights[4] = { -1e9f, -1e9f, -1e9f, -1e9f }, joined[4] = {};
    bool wet[4] = {};
    Vector2 flows[4] = {};
    for (int n = 0; n < 4; ++n) {
        const Col c = ColumnAt(T, tile, cx - (n & 1), cy - (n >> 1), cellSize);
        A.cols[n] = c;
        if (!c.ok || c.kind != own.kind) { A.cols[n].ok = false; continue; }
        wet[n] = true;
        grounds[n] = c.bed; surfaces[n] = c.top; flows[n] = c.flow;
        if (c.top <= own.top) { heights[n] = c.top; joined[n] = 1.0f; }
        else { const Edge e = EdgeOf(c.bed, c.top, own.bed, own.top, cellSize); heights[n] = e.foot; joined[n] = e.joined; }
    }
    for (int link = 0; link < 3; ++link)
        for (int n = 0; n < 4; ++n)
            for (int m = 0; m < 4; ++m) {
                if (!wet[n] || !wet[m] || joined[m] <= 0.0f || joined[n] >= 1.0f || surfaces[n] <= surfaces[m]) continue;
                const float j = joined[m] * EdgeOf(grounds[n], surfaces[n], grounds[m], surfaces[m], cellSize).joined;
                heights[n] = std::max(heights[n], Mix(heights[m], surfaces[n], j));
                joined[n] = std::max(joined[n], j);
            }
    float top = -1e9f, shares = 0.0f, sumDeep = 0.0f;
    Vector2 sumFlow{};
    for (int n = 0; n < 4; ++n) {
        if (joined[n] <= 0.0f) continue;
        top = std::max(top, heights[n]);
        float share = joined[n];
        if (surfaces[n] < own.top) share *= EdgeOf(own.bed, own.top, grounds[n], surfaces[n], cellSize).joined;
        sumDeep += (surfaces[n] - grounds[n]) * share;
        sumFlow.x += flows[n].x * share; sumFlow.y += flows[n].y * share;
        shares += share;
    }
    float body = wet[0] && wet[1] && wet[2] && wet[3] ? 1.0f : 0.0f;
    for (int side = 0; side < 4 && body > 0.0f; ++side) {
        const int n = side < 2 ? side * 2 : side - 2, m = n + (side < 2 ? 1 : 2);
        body = std::min(body, EdgeOf(grounds[n], surfaces[n], grounds[m], surfaces[m], cellSize).joined);
    }
    float hs[4];
    for (int n = 0; n < 4; ++n) hs[n] = joined[n] > 0.0f ? heights[n] : top;
    if (body > 0.0f) {
        const float sx = (surfaces[0] + surfaces[2] - surfaces[1] - surfaces[3]) * 0.5f, sy = (surfaces[0] + surfaces[1] - surfaces[2] - surfaces[3]) * 0.5f;
        const float plane = (surfaces[0] + surfaces[1] + surfaces[2] + surfaces[3]) * 0.25f + (fabsf(sx) + fabsf(sy)) * 0.5f;
        top = Mix(top, plane, body);
        for (int n = 0; n < 4; ++n) hs[n] = Mix(hs[n], surfaces[n], body);
    }
    float lip = -1e9f, open = 0.0f;
    for (int n = 0; n < 4; ++n) {
        if (!wet[n]) continue;
        for (int k = 1; k < 3; ++k) {
            const int m = n ^ k;
            if (!wet[m] || surfaces[m] >= surfaces[n]) continue;
            const float j = EdgeOf(grounds[n], surfaces[n], grounds[m], surfaces[m], cellSize).joined;
            if (j >= 1.0f) continue;
            lip = std::max(lip, surfaces[n]);
            open = std::max(open, 1.0f - j);
        }
    }
    if (open > 0.0f) top = Mix(top, std::min(top, lip), open);
    const float mean = 1.0f / std::max(shares, 1e-4f);
    A.top = top; A.deep = sumDeep * mean;
    A.slope = { (hs[0] + hs[2] - hs[1] - hs[3]) * 0.5f, (hs[0] + hs[1] - hs[2] - hs[3]) * 0.5f };
    A.flow = { sumFlow.x * mean, sumFlow.y * mean };
    return A;
}

// ---------------------------------------------------------------------------------------------
// GL: the grid's vertices (which corner of which column), the buffer texture over the tile buffer.
// ---------------------------------------------------------------------------------------------
struct GlState {
    unsigned vao = 0, vbo = 0, tex = 0;
    int maxTexels = -1;      // GL_MAX_TEXTURE_BUFFER_SIZE, read once
    bool tooBigLogged = false;
    WaterHF::Totals totals;
} G;

void MakeGrid() {
    if (G.vao) return;
    std::vector<float> v;
    v.reserve((size_t)kTileVertices * 3);
    static const int kCorner[6][2] = { { 0, 0 }, { 1, 0 }, { 1, 1 }, { 0, 0 }, { 1, 1 }, { 0, 1 } };
    for (int c = 0; c < kColumns; ++c)
        for (const auto& k : kCorner) { v.push_back((float)k[0]); v.push_back((float)k[1]); v.push_back((float)c); }
    G.vao = rlLoadVertexArray();
    rlEnableVertexArray(G.vao);
    G.vbo = rlLoadVertexBuffer(v.data(), (int)(v.size() * sizeof(float)), false);
    rlSetVertexAttribute(0, 3, RL_FLOAT, false, 0, 0); // vertexPosition: rlgl binds it to location 0
    rlEnableVertexAttribute(0);
    rlDisableVertexArray();
    rlDisableVertexBuffer();
}

// The tile buffer as a texture of uint texels on kTilesUnit; false when it cannot be (no buffer textures that large:
// nothing is drawn, the marched mesh shows as without the switch). Leaves the active unit at kTilesUnit.
bool BindTiles(const Fluid::SurfaceTiles& st) {
    if (G.maxTexels < 0) { G.maxTexels = 0; glGetIntegerv(GL_MAX_TEXTURE_BUFFER_SIZE, &G.maxTexels); }
    if ((long long)st.capacity * kTileWords > (long long)G.maxTexels) {
        if (!G.tooBigLogged) { G.tooBigLogged = true; TraceLog(LOG_WARNING, "Water height surface: %d tiles need a buffer texture of %lld texels, the limit is %d: not drawn", st.capacity, (long long)st.capacity * kTileWords, G.maxTexels); }
        return false;
    }
    if (!G.tex) glGenTextures(1, &G.tex);
    glActiveTexture(GL_TEXTURE0 + kTilesUnit);
    glBindTexture(GL_TEXTURE_BUFFER, G.tex);
    // Attached again each time: the store replaces its buffer when it grows or a world loads (no storage is made here).
    glTexBuffer(GL_TEXTURE_BUFFER, GL_R32UI, st.buffer);
    return true;
}
void UnbindTiles() {
    glBindTexture(GL_TEXTURE_BUFFER, 0);
    glActiveTexture(GL_TEXTURE0);
}

// The feedback program of RunProbe: the real vertex shader, linked to capture what it gives the fragment shader.
unsigned gProbeProgram = 0;
bool MakeProbeProgram() {
    if (gProbeProgram) return true;
    char* vs = LoadFileText("resources/water_surface.vs");
    if (!vs) return false;
    static const char* kFs = "#version 330\nout vec4 finalColor;\nvoid main() { finalColor = vec4(0.0); }\n";
    const unsigned v = rlCompileShader(vs, RL_VERTEX_SHADER), f = rlCompileShader(kFs, RL_FRAGMENT_SHADER);
    UnloadFileText(vs);
    if (!v || !f) return false;
    const unsigned p = glCreateProgram();
    glAttachShader(p, v); glAttachShader(p, f);
    glBindAttribLocation(p, 0, "vertexPosition");
    static const char* kVaryings[] = { "fragChunkPos", "fragNormal", "fragDepth" };
    glTransformFeedbackVaryings(p, 3, kVaryings, GL_INTERLEAVED_ATTRIBS);
    glLinkProgram(p);
    int ok = 0;
    glGetProgramiv(p, GL_LINK_STATUS, &ok);
    glDeleteShader(v); glDeleteShader(f);
    if (!ok) { glDeleteProgram(p); return false; }
    gProbeProgram = p;
    return true;
}

} // namespace

WaterHF::Corner WaterHF::CornerAt(const uint32_t* tiles, int capacity, int tile, int col, int kx, int ky, float cellSize) {
    Corner out;
    const Tiles T{ tiles, capacity };
    if (tile < 0 || tile >= capacity || !Simple(T.word((uint32_t)tile, kTileCur + 2 * col))) return out;
    const Col own = ColOf(T, (uint32_t)tile, col, 0.0f, cellSize);
    const Around a = AroundCorner(T, (uint32_t)tile, (col & 15) + kx, (col >> 4) + ky, own, cellSize);
    out.drawn = true; out.top = a.top; out.deep = a.deep; out.slope = a.slope; out.flow = a.flow;
    return out;
}

WaterHF::Totals WaterHF::GetTotals() { Totals t = G.totals; t.rangeMetres = (int)kRange; return t; }

void WaterHF::Draw(const Planetoid& body, const RenderContext& ctx, const float sunOccluder[4]) {
    if (!ctx.waterSurfaceShader || !ctx.waterSurfaceShader->id) return;
    const Fluid::SurfaceTiles st = Fluid::GetSurfaceTiles();
    if (!st.buffer || !st.tiles || st.tiles->empty()) return;
    const std::vector<Fluid::SurfaceTile>& tiles = *st.tiles;
    const float cs = WaterField::CellSize(), half = 8.0f * cs;
    // The body's tiles in range and in view, nearest first. They are placed from an anchor (the first tile's low corner),
    // whose render-space position the body works out in doubles; a tile's offset from it (a site reaches 256 m) is a float.
    static std::vector<std::pair<float, int>> order;
    order.clear();
    DVec3 anchor{};
    Matrix model{};
    bool have = false;
    for (int i = 0; i < (int)tiles.size(); ++i) {
        const Fluid::SurfaceTile& t = tiles[i];
        if (t.body != body.id) continue;
        if (!have) { have = true; anchor = t.origin; model = body.localModel(anchor, ctx.renderOrigin); }
        const Vector3 off = (t.origin - anchor).toFloat();
        const Vector3 centre = Vector3Transform(Vector3Add(off, Vector3Scale(Vector3Add(Vector3Add(t.e, t.n), t.u), half)), model);
        const float r = half * 1.7320508f * body.scale;
        const float d2 = Vector3DistanceSqr(centre, ctx.cameraPos);
        if (d2 > (kRange + r) * (kRange + r)) continue;
        if (frustumCullingEnabled && ctx.frustum && !ctx.frustum->sphereVisible(centre, r)) continue;
        order.push_back({ d2, i });
    }
    if (order.empty()) return;
    std::sort(order.begin(), order.end());
    MakeGrid();
    if (!BindTiles(st)) { UnbindTiles(); return; }

    Shader& sh = *ctx.waterSurfaceShader;
    rlEnableShader(sh.id);
    const Matrix mvp = MatrixMultiply(model, MatrixMultiply(rlGetMatrixModelview(), rlGetMatrixProjection()));
    rlSetUniformMatrix(rlGetLocationUniform(sh.id, "mvp"), mvp);
    rlSetUniformMatrix(rlGetLocationUniform(sh.id, "matModel"), model);
    const int unit = kTilesUnit;
    rlSetUniform(rlGetLocationUniform(sh.id, "tiles"), &unit, RL_SHADER_UNIFORM_INT, 1);
    rlSetUniform(rlGetLocationUniform(sh.id, "cellSize"), &cs, RL_SHADER_UNIFORM_FLOAT, 1);
    const float noClip[3] = { 1e9f, 1e9f, 1e9f }; // water.fs's overlap clip is the chunks': none here
    rlSetUniform(rlGetLocationUniform(sh.id, "chunkClipMax"), noClip, RL_SHADER_UNIFORM_VEC3, 1);
    rlSetUniform(rlGetLocationUniform(sh.id, "sunOccluder"), sunOccluder, RL_SHADER_UNIFORM_VEC4, 1);
    if (ctx.bindSunLighting) ctx.bindSunLighting(sh); // shadows on the water, as the chunks' (leaves unit 0 active)
    Fluid::BindKindUniforms(sh);
    const int locTile = rlGetLocationUniform(sh.id, "tile"), locOrigin = rlGetLocationUniform(sh.id, "tileOrigin"), locTex = rlGetLocationUniform(sh.id, "chunkTexOrigin");
    const int locE = rlGetLocationUniform(sh.id, "siteE"), locN = rlGetLocationUniform(sh.id, "siteN"), locU = rlGetLocationUniform(sh.id, "siteU");
    const double period = 1.0 / std::max(ctx.texScale, 1e-6f);
    const auto wrap = [period](double v) { return (float)(fmod(fmod(v, period) + period, period)); };
    rlEnableVertexArray(G.vao);
    for (const auto& o : order) {
        const Fluid::SurfaceTile& t = tiles[o.second];
        const Vector3 off = (t.origin - anchor).toFloat();
        const Vector3 tex = { wrap(t.origin.x), wrap(t.origin.y), wrap(t.origin.z) };
        rlSetUniform(locTile, &t.tile, RL_SHADER_UNIFORM_INT, 1);
        rlSetUniform(locOrigin, &off, RL_SHADER_UNIFORM_VEC3, 1);
        rlSetUniform(locTex, &tex, RL_SHADER_UNIFORM_VEC3, 1);
        rlSetUniform(locE, &t.e, RL_SHADER_UNIFORM_VEC3, 1);
        rlSetUniform(locN, &t.n, RL_SHADER_UNIFORM_VEC3, 1);
        rlSetUniform(locU, &t.u, RL_SHADER_UNIFORM_VEC3, 1);
        rlDrawVertexArray(0, kTileVertices);
    }
    rlDisableVertexArray();
    glActiveTexture(GL_TEXTURE0 + kTilesUnit);
    UnbindTiles();
    rlDisableShader();
    if (ctx.drawCalls) *ctx.drawCalls += (int)order.size();
    ++G.totals.frames;
    G.totals.tiles += (long long)order.size();
    G.totals.vertices += (long long)order.size() * kTileVertices;
}

WaterHF::Probe WaterHF::RunProbe(const Planetoid& body, Vector3 centre, float radius) {
    Probe P;
    const Fluid::SurfaceTiles st = Fluid::GetSurfaceTiles();
    if (!Compute_Available() || !st.buffer || !st.tiles || st.tiles->empty() || !MakeProbeProgram()) return P;
    const float cs = WaterField::CellSize();
    // The tile buffer as the shader reads it.
    std::vector<uint32_t> words((size_t)st.capacity * kTileWords);
    glBindBuffer(GL_SHADER_STORAGE_BUFFER, st.buffer);
    glGetBufferSubData(GL_SHADER_STORAGE_BUFFER, 0, (GLsizeiptr)(words.size() * 4), words.data());
    glBindBuffer(GL_SHADER_STORAGE_BUFFER, 0);

    // Each tile through the real vertex shader, in the brick's own frame (+x, +y, +z = east, north, up): position, normal
    // and depth of its 1536 vertices.
    constexpr int kFloats = 7;
    std::vector<int> slotOf((size_t)st.capacity, -1); // tile -> its place in `got`
    std::vector<const Fluid::SurfaceTile*> list;
    for (const Fluid::SurfaceTile& t : *st.tiles) if (t.body == body.id && t.tile >= 0 && t.tile < st.capacity) { slotOf[t.tile] = (int)list.size(); list.push_back(&t); }
    if (list.empty()) return P;
    std::vector<float> got((size_t)list.size() * kTileVertices * kFloats);
    MakeGrid();
    if (!BindTiles(st)) { UnbindTiles(); return P; }
    unsigned fb = 0;
    glGenBuffers(1, &fb);
    glBindBuffer(GL_ARRAY_BUFFER, fb);
    glBufferData(GL_ARRAY_BUFFER, (GLsizeiptr)(kTileVertices * kFloats * sizeof(float)), nullptr, GL_STREAM_READ);
    glBindBuffer(GL_ARRAY_BUFFER, 0);
    glUseProgram(gProbeProgram);
    const Matrix id = MatrixIdentity();
    rlSetUniformMatrix(glGetUniformLocation(gProbeProgram, "mvp"), id);
    rlSetUniformMatrix(glGetUniformLocation(gProbeProgram, "matModel"), id);
    glUniform1i(glGetUniformLocation(gProbeProgram, "tiles"), kTilesUnit);
    glUniform1f(glGetUniformLocation(gProbeProgram, "cellSize"), cs);
    glUniform3f(glGetUniformLocation(gProbeProgram, "tileOrigin"), 0.0f, 0.0f, 0.0f);
    glUniform3f(glGetUniformLocation(gProbeProgram, "chunkTexOrigin"), 0.0f, 0.0f, 0.0f);
    glUniform3f(glGetUniformLocation(gProbeProgram, "siteE"), 1.0f, 0.0f, 0.0f);
    glUniform3f(glGetUniformLocation(gProbeProgram, "siteN"), 0.0f, 1.0f, 0.0f);
    glUniform3f(glGetUniformLocation(gProbeProgram, "siteU"), 0.0f, 0.0f, 1.0f);
    rlEnableVertexArray(G.vao);
    glEnable(GL_RASTERIZER_DISCARD);
    for (size_t i = 0; i < list.size(); ++i) {
        glUniform1i(glGetUniformLocation(gProbeProgram, "tile"), list[i]->tile);
        glBindBufferBase(GL_TRANSFORM_FEEDBACK_BUFFER, 0, fb);
        glBeginTransformFeedback(GL_TRIANGLES);
        glDrawArrays(GL_TRIANGLES, 0, kTileVertices);
        glEndTransformFeedback();
        glBindBufferBase(GL_TRANSFORM_FEEDBACK_BUFFER, 0, 0);
        glBindBuffer(GL_ARRAY_BUFFER, fb);
        glGetBufferSubData(GL_ARRAY_BUFFER, 0, (GLsizeiptr)(kTileVertices * kFloats * sizeof(float)), &got[i * kTileVertices * kFloats]);
        glBindBuffer(GL_ARRAY_BUFFER, 0);
    }
    glDisable(GL_RASTERIZER_DISCARD);
    rlDisableVertexArray();
    glUseProgram(0);
    glActiveTexture(GL_TEXTURE0 + kTilesUnit);
    UnbindTiles();
    glDeleteBuffers(1, &fb);

    // A column's corner (kx, ky) as the shader drew it: the vertex of the grid's first or second triangle that holds it.
    static const int kVertexOf[2][2] = { { 0, 5 }, { 1, 2 } }; // [kx][ky] -> vertex of MakeGrid's six
    const auto drawn = [&](int slot, int col, int kx, int ky) { return &got[((size_t)slot * kTileVertices + (size_t)col * 6 + kVertexOf[kx][ky]) * kFloats]; };
    const Tiles T{ words.data(), st.capacity };
    P.ran = true;
    P.tiles = (int)list.size();
    double regionSum = 0.0; int regionCorners = 0;
    P.regionMin = 1e9f; P.regionMax = -1e9f;
    for (size_t i = 0; i < list.size(); ++i) {
        const Fluid::SurfaceTile& t = *list[i];
        // The region's centre in the brick's frame (m from its low corner), worked out in doubles.
        const DVec3 dc = DVec3(centre) - t.origin;
        const float rx = (float)(dc.x * t.e.x + dc.y * t.e.y + dc.z * t.e.z), ry = (float)(dc.x * t.n.x + dc.y * t.n.y + dc.z * t.n.z), rz = (float)(dc.x * t.u.x + dc.y * t.u.y + dc.z * t.u.z);
        for (int col = 0; col < kColumns; ++col) {
            const int x = col & 15, y = col >> 4;
            const bool simple = Simple(T.word((uint32_t)t.tile, kTileCur + 2 * col));
            const bool gpuDrawn = drawn((int)i, col, 0, 0)[6] > 0.0f; // fragDepth: at least 0.3 where drawn, 0 for a collapsed column
            if (simple != gpuDrawn) { ++P.drawnDiffers; continue; }
            if (!simple) continue;
            ++P.columns;
            const Col own = ColOf(T, (uint32_t)t.tile, col, 0.0f, cs);
            const bool inRegion = ((x + 0.5f) * cs - rx) * ((x + 0.5f) * cs - rx) + ((y + 0.5f) * cs - ry) * ((y + 0.5f) * cs - ry) <= radius * radius;
            if (inRegion) ++P.regionColumns;
            for (int ky = 0; ky < 2; ++ky)
                for (int kx = 0; kx < 2; ++kx) {
                    const float* g = drawn((int)i, col, kx, ky);
                    const Around a = AroundCorner(T, (uint32_t)t.tile, x + kx, y + ky, own, cs);
                    ++P.vertices;
                    P.maxTwinDiff = std::max(P.maxTwinDiff, fabsf(g[2] - a.top));
                    const Vector3 nrm = Vector3Normalize({ -a.slope.x, -a.slope.y, cs });
                    P.maxTwinSlopeDiff = std::max({ P.maxTwinSlopeDiff, fabsf(g[3] - nrm.x), fabsf(g[4] - nrm.y), fabsf(g[5] - nrm.z) });
                    float lo = 1e9f, hi = -1e9f;
                    for (const Col& c : a.cols) if (c.ok) { lo = std::min(lo, c.top); hi = std::max(hi, c.top); }
                    // Four joined columns meet on a plane (mean + half the two slopes), which passes the highest of
                    // them by up to a quarter of their range where three stand high and one low.
                    const float past = 0.25f * (hi - lo) + 0.001f;
                    if (g[2] < lo - past || g[2] > hi + past) ++P.outOfRange;
                    if (inRegion) {
                        const float h = g[2] - rz;
                        P.regionMin = std::min(P.regionMin, h); P.regionMax = std::max(P.regionMax, h);
                        regionSum += h; ++regionCorners;
                        P.regionMaxTilt = std::max(P.regionMaxTilt, acosf(std::clamp(g[5], -1.0f, 1.0f)) * RAD2DEG);
                    }
                }
            // Its +x and +y neighbours, where simple and of its kind: the two corners they share.
            for (int side = 0; side < 2; ++side) {
                const Col nb = ColumnAt(T, (uint32_t)t.tile, x + (side == 0 ? 1 : 0), y + (side == 1 ? 1 : 0), cs);
                if (!nb.ok || nb.kind != own.kind || nb.tile >= (uint32_t)st.capacity || slotOf[nb.tile] < 0) continue;
                const bool joined = EdgeOf(own.bed, own.top, nb.bed, nb.top, cs).joined >= 1.0f;
                float step = 0.0f;
                for (int k = 0; k < 2; ++k) {
                    // The shared corners: this column's (1, k) and the neighbour's (0, k) for +x; (k, 1) and (k, 0) for +y.
                    const float mine = (side == 0 ? drawn((int)i, col, 1, k) : drawn((int)i, col, k, 1))[2];
                    const float theirs = (side == 0 ? drawn(slotOf[nb.tile], nb.col, 0, k) : drawn(slotOf[nb.tile], nb.col, k, 0))[2] + nb.lift * cs / 255.0f;
                    step = std::max(step, fabsf(mine - theirs));
                }
                if (joined) { ++P.joinedPairs; if (nb.tile != (uint32_t)t.tile) ++P.joinedBorderPairs; P.maxJoinedStep = std::max(P.maxJoinedStep, step); }
                else { ++P.openPairs; P.maxOpenStep = std::max(P.maxOpenStep, step); }
            }
        }
    }
    if (regionCorners > 0) P.regionMean = (float)(regionSum / regionCorners);
    else P.regionMin = P.regionMax = 0.0f;
    return P;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {
constexpr float kCs = 0.25f, kUnit = 0.25f / 255.0f; // a cell, a fill unit (m)
uint32_t Rec(int surface, int bed, uint32_t cls = 1u, uint32_t kind = 0u, bool joinsBelow = false, bool joinsAbove = false) {
    return (uint32_t)surface | ((uint32_t)bed << 12) | (kind << 24) | (cls << 27) | ((joinsBelow ? 1u : 0u) << 29) | ((joinsAbove ? 1u : 0u) << 30);
}
// `n` tiles, all dry, no neighbours.
std::vector<uint32_t> DryTiles(int n) {
    std::vector<uint32_t> w((size_t)n * kTileWords, 0u);
    for (int t = 0; t < n; ++t) for (int f = 0; f < 6; ++f) w[(size_t)t * kTileWords + kTileNbr + f] = kNoTile;
    return w;
}
void Set(std::vector<uint32_t>& w, int tile, int x, int y, uint32_t rec) { w[(size_t)tile * kTileWords + kTileCur + 2 * (x + 16 * y)] = rec; }
void Link(std::vector<uint32_t>& w, int a, int face, int b) { w[(size_t)a * kTileWords + kTileNbr + face] = (uint32_t)b; w[(size_t)b * kTileWords + kTileNbr + (face ^ 1)] = (uint32_t)a; }
float Top(const std::vector<uint32_t>& w, int tile, int x, int y, int kx, int ky) {
    const WaterHF::Corner c = WaterHF::CornerAt(w.data(), (int)(w.size() / kTileWords), tile, x + 16 * y, kx, ky, kCs);
    EXPECT_TRUE(c.drawn);
    return c.top;
}
}

TEST(WaterHeightSurface, ALevelPoolIsLevelAtEveryCornerAlsoAtItsBanks) {
    auto w = DryTiles(1);
    for (int y = 4; y < 12; ++y) for (int x = 4; x < 12; ++x) Set(w, 0, x, y, Rec(1000, 500));
    for (int y = 4; y < 12; ++y)
        for (int x = 4; x < 12; ++x)
            for (int k = 0; k < 4; ++k) {
                const WaterHF::Corner c = WaterHF::CornerAt(w.data(), 1, 0, x + 16 * y, k & 1, k >> 1, kCs);
                ASSERT_TRUE(c.drawn);
                EXPECT_FLOAT_EQ(c.top, 1000 * kUnit);
                EXPECT_FLOAT_EQ(c.deep, 500 * kUnit);
                EXPECT_FLOAT_EQ(c.slope.x, 0.0f);
                EXPECT_FLOAT_EQ(c.slope.y, 0.0f);
            }
    EXPECT_FALSE(WaterHF::CornerAt(w.data(), 1, 0, 0, 0, 0, kCs).drawn); // a dry column draws nothing
}

TEST(WaterHeightSurface, ColumnsOfOneBodyShareTheirCornersOnASlope) {
    // A stream falling 20 units (2 cm) a column along +x, 100 units deep: each corner is one height for the columns
    // round it, and the surface keeps the slope.
    auto w = DryTiles(1);
    for (int y = 0; y < 16; ++y) for (int x = 0; x < 16; ++x) Set(w, 0, x, y, Rec(2000 - 20 * x, 1900 - 20 * x));
    for (int y = 1; y < 15; ++y)
        for (int x = 1; x < 15; ++x) {
            const float a = Top(w, 0, x, y, 1, 1);
            EXPECT_NEAR(a, Top(w, 0, x + 1, y, 0, 1), 1e-6f);
            EXPECT_NEAR(a, Top(w, 0, x, y + 1, 1, 0), 1e-6f);
            EXPECT_NEAR(a, Top(w, 0, x + 1, y + 1, 0, 0), 1e-6f);
            EXPECT_NEAR(a, (2000 - 20 * x) * kUnit, 1e-6f); // the higher side's level: the plane through the four tops, half a cell uphill
            EXPECT_NEAR(Top(w, 0, x, y, 0, 1) - a, 20 * kUnit, 1e-6f);
            EXPECT_NEAR(WaterHF::CornerAt(w.data(), 1, 0, x + 16 * y, 1, 1, kCs).slope.x, -20 * kUnit, 1e-6f);
        }
}

TEST(WaterHeightSurface, CornersMatchAcrossABrickBorderThroughTheNeighbourWords) {
    auto w = DryTiles(2);
    Link(w, 0, 1, 1); // tile 1 is tile 0's +x neighbour
    for (int y = 0; y < 16; ++y) { Set(w, 0, 15, y, Rec(1000 + 3 * y, 400)); Set(w, 1, 0, y, Rec(1010 + 2 * y, 380)); }
    for (int y = 0; y < 16; ++y)
        for (int k = 0; k < 2; ++k) EXPECT_NEAR(Top(w, 0, 15, y, 1, k), Top(w, 1, 0, y, 0, k), 1e-6f) << "row " << y;
    // Without the link each tile sees a bank there: its own level, or its higher neighbour along the border.
    auto alone = DryTiles(2);
    for (int y = 0; y < 16; ++y) { Set(alone, 0, 15, y, Rec(1000, 400)); Set(alone, 1, 0, y, Rec(1200, 380)); }
    EXPECT_FLOAT_EQ(Top(alone, 0, 15, 5, 1, 0), 1000 * kUnit);
    EXPECT_FLOAT_EQ(Top(alone, 1, 0, 5, 0, 0), 1200 * kUnit);
}

TEST(WaterHeightSurface, AnOpenDropKeepsEachSideAtItsOwnLevelAndClosesOverTheLastQuarterCell) {
    // A ledge pool (bed 2800, surface 3000) beside a lower pool whose surface (1000) is far under the ledge's bed.
    auto w = DryTiles(1);
    for (int y = 0; y < 16; ++y) for (int x = 0; x < 16; ++x) Set(w, 0, x, y, x < 8 ? Rec(3000, 2800) : Rec(1000, 800));
    EXPECT_FLOAT_EQ(Top(w, 0, 7, 5, 1, 0), 3000 * kUnit); // the lip
    EXPECT_FLOAT_EQ(Top(w, 0, 8, 5, 0, 0), 1000 * kUnit); // the pool under it
    // The lower surface 32 units (half of the quarter cell) under the higher bed: half joined, its corner drawn part of
    // the way up to the lip, which stays where it is.
    for (int y = 0; y < 16; ++y) for (int x = 8; x < 16; ++x) Set(w, 0, x, y, Rec(2768, 800));
    EXPECT_GT(Top(w, 0, 8, 5, 0, 0), (2768 + 100) * kUnit);
    EXPECT_LT(Top(w, 0, 8, 5, 0, 0), (3000 - 30) * kUnit);
    EXPECT_FLOAT_EQ(Top(w, 0, 7, 5, 1, 0), 3000 * kUnit);
    // The lower surface at the higher bed: one body, one corner height.
    for (int y = 0; y < 16; ++y) for (int x = 8; x < 16; ++x) Set(w, 0, x, y, Rec(2800, 800));
    EXPECT_FLOAT_EQ(Top(w, 0, 8, 5, 0, 0), Top(w, 0, 7, 5, 1, 0));
}

TEST(WaterHeightSurface, OnlySimpleColumnsOfTheSameKindCount) {
    auto w = DryTiles(1);
    Set(w, 0, 5, 5, Rec(1000, 900));
    Set(w, 0, 6, 5, Rec(1500, 900, 2u));      // complex: the marched mesh's
    Set(w, 0, 4, 5, Rec(1500, 900, 3u));      // generated
    Set(w, 0, 5, 6, Rec(1500, 900, 1u, 1u));  // another fluid
    Set(w, 0, 5, 4, Rec(1500, 900, 0u));      // a film under FilmMinFill
    for (int k = 0; k < 4; ++k) EXPECT_FLOAT_EQ(Top(w, 0, 5, 5, k & 1, k >> 1), 1000 * kUnit);
    EXPECT_FALSE(WaterHF::CornerAt(w.data(), 1, 0, 6 + 16 * 5, 0, 0, kCs).drawn);
}

TEST(WaterHeightSurface, AStreamChangingBrickLayerJoinsTheColumnInTheTileOverOrUnder) {
    // Tile 0 with tile 1 beside it (+x); tile 2 lies over tile 1. The stream's column at tile 0's edge fills its top row;
    // beside it the brick at that layer is dry there and the water is in the brick above (surface 100 units over its floor).
    auto w = DryTiles(3);
    Link(w, 0, 1, 1); Link(w, 1, 5, 2);
    Set(w, 0, 15, 3, Rec(4080, 3900));
    Set(w, 2, 0, 3, Rec(100, 0));
    const float low = Top(w, 0, 15, 3, 1, 0), high = Top(w, 2, 0, 3, 0, 0);
    EXPECT_FLOAT_EQ(low, 4180 * kUnit);           // the upper column's surface, in tile 0's frame
    EXPECT_NEAR(low, high + 16 * kCs, 1e-5f);     // and the same point seen from the tile above (a brick is 16 cells high)
    // A run that goes on into the brick below takes its bed from that tile: tile 1's column joins tile 2's bed.
    Set(w, 2, 1, 3, Rec(100, 0, 1u, 0u, true));
    Set(w, 1, 1, 3, Rec(4080, 3000, 0u, 0u, false, true));
    EXPECT_FLOAT_EQ(WaterHF::CornerAt(w.data(), 3, 2, 1 + 16 * 3, 1, 1, kCs).deep, (100 + 4080 - 3000) * kUnit);
}
#endif
