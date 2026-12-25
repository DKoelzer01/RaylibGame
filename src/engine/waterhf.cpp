#include "waterhf.h"
#include "envflag.h"
#include "fluid.h"
#include "fluid_render.h"
#include "gpucompute.h"
#include "object.h"
#include "scene.h"
#include "shadercheck.h"
#include "waterfield.h"
#include "worldtypes.h"
#include "external/glad.h"

#include <raymath.h>
#include <rlgl.h>
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <utility>
#include <vector>

namespace {

using Fluid::kTileWords; using Fluid::kTileCur; using Fluid::kTileTick; using Fluid::kTileNbr; using Fluid::kNoTile;
constexpr int kColumns = 256, kTileVertices = kColumns * 6; // two triangles a column
constexpr int kTilesUnit = 18; // the buffer texture's unit: past the SSR's (16, 17), the haze LUT (15) and the local lights (13, 14)
// How far out a tile is drawn (m, to its centre): where level-0 chunks are (GUESS, user 2026-12-10: "about 40-56 m"). The
// design takes it from the live level-of-detail factor; here it is a constant.
constexpr float kRange = 56.0f;
constexpr float kBrickUnits = 4080.0f; // 16 rows of 255 fill units
constexpr float kHandOver = 0.25f;     // water_surface.vs HAND_OVER
// RunProbe's "thin sheet on a slope" (tests): every simple column round the corner under kSheetDeep, and the surfaces
// round it at least kSheetRise apart (m).
constexpr float kSheetDeep = 0.08f, kSheetRise = 0.02f;

// ---------------------------------------------------------------------------------------------
// The corner rule on the CPU: water_surface.vs line for line (the miplands join rule, MIT; the notice is in the shader's
// header and in THIRD_PARTY_NOTICES.md). Floats as the shader's, so the two agree to rounding.
// ---------------------------------------------------------------------------------------------
struct Tiles {
    const uint32_t* w; int cap;
    bool prev = false; uint32_t tickNow = 0; // phase 3: the snapshot of a tick before (water_surface.vs `previous`, recAt)
    uint32_t word(uint32_t t, int i) const { return t < (uint32_t)cap ? w[(size_t)t * kTileWords + i] : 0u; }
    // The first word of tile t's records of the snapshot read: the previous words of a tile written in tickNow, else the current ones.
    int recAt(uint32_t t) const { return prev && word(t, kTileTick) == tickNow ? 0 : kTileCur; }
    uint32_t rec(uint32_t t, int c) const { return word(t, recAt(t) + 2 * c); }
    Tiles Previous(uint32_t now) const { Tiles p = *this; p.prev = true; p.tickNow = now; return p; }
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
enum : int { kDry = 0, kSimple = 1, kFilm = 2, kOther = 3 }; // water_surface.vs IS_DRY, IS_SIMPLE, IS_FILM, IS_OTHER
struct Col { int is = kDry; float bed = 0.0f, top = 0.0f; Vector2 flow{}; uint32_t kind = 0; uint32_t tile = kNoTile; int col = 0; float lift = 0.0f; };

inline bool Simple(uint32_t r) { return ((r >> 27) & 3u) == 1u; }
inline bool FilmRecord(uint32_t r) { return r != 0u && ((r >> 27) & 3u) == 0u && ((r >> 30) & 1u) == 0u; }

Col ColOf(const Tiles& T, uint32_t t, int c, float lift, float cellSize, int is = kSimple) {
    const uint32_t r = T.rec(t, c);
    float bed = (float)((r >> 12) & 0xFFFu);
    if ((r >> 29) & 1u) {
        const uint32_t td = T.step(t, 4);
        const uint32_t rd = td != kNoTile ? T.rec(td, c) : 0u;
        bed = rd != 0u ? (float)((rd >> 12) & 0xFFFu) - kBrickUnits : -kBrickUnits;
    }
    const uint32_t f = T.word(t, T.recAt(t) + 2 * c + 1);
    const float m = cellSize / 255.0f;
    Col o;
    o.is = is; o.bed = (bed + lift) * m; o.top = ((float)(r & 0xFFFu) + lift) * m;
    o.flow = { (float)(int16_t)(f & 0xFFFFu) * 0.01f, (float)(int16_t)(f >> 16) * 0.01f };
    o.kind = (r >> 24) & 7u; o.tile = t; o.col = c; o.lift = lift;
    return o;
}

Col ColumnAt(const Tiles& T, uint32_t base, int x, int y, float cellSize) {
    const int dx = x < 0 ? -1 : (x > 15 ? 1 : 0), dy = y < 0 ? -1 : (y > 15 ? 1 : 0);
    const int c = (x - 16 * dx) + 16 * (y - 16 * dy);
    const uint32_t t0 = T.lateral(base, dx, dy);
    const uint32_t r = t0 != kNoTile ? T.rec(t0, c) : 0u;
    const uint32_t cls = (r >> 27) & 3u;
    if (cls == 1u) return ColOf(T, t0, c, 0.0f, cellSize);
    Col none;
    none.is = kOther;
    if (cls != 0u) return none;
    const uint32_t tu = T.tileAt(base, dx, dy, 1);
    const uint32_t ru = tu != kNoTile ? T.rec(tu, c) : 0u;
    if (Simple(ru)) return ColOf(T, tu, c, kBrickUnits, cellSize);
    uint32_t td = kNoTile, rd = 0u;
    if (((r >> 30) & 1u) == 0u) {
        td = T.tileAt(base, dx, dy, -1);
        rd = td != kNoTile ? T.rec(td, c) : 0u;
        if (Simple(rd)) return ColOf(T, td, c, -kBrickUnits, cellSize);
    }
    if (FilmRecord(r)) return ColOf(T, t0, c, 0.0f, cellSize, kFilm);
    if (FilmRecord(ru)) return ColOf(T, tu, c, kBrickUnits, cellSize, kFilm);
    if (FilmRecord(rd)) return ColOf(T, td, c, -kBrickUnits, cellSize, kFilm);
    none.is = (r | ru | rd) != 0u ? kOther : kDry;
    return none;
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

struct Around { float top, deep; Vector2 slope, flow; Col cols[4]; float drop; }; // drop: the sheet rule's share of "a real drop" (0..1)
Around AroundCorner(const Tiles& T, uint32_t tile, int cx, int cy, const Col& own, float cellSize) {
    Around A{};
    float grounds[4] = {}, surfaces[4] = {}, heights[4] = { -1e9f, -1e9f, -1e9f, -1e9f }, joined[4] = {};
    bool wet[4] = {};
    Vector2 flows[4] = {};
    for (int n = 0; n < 4; ++n) {
        const Col c = ColumnAt(T, tile, cx - (n & 1), cy - (n >> 1), cellSize);
        A.cols[n] = c;
        if (c.is != kSimple || c.kind != own.kind) { if (c.is == kSimple) A.cols[n].is = kOther; continue; }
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

// The sheet rule (#3531): water_surface.vs sheetCorner line for line (the rule is described there). The corner does not
// depend on which of its columns asks, only on that column's kind.
constexpr float kDropFrom = 1.0f, kDropFull = 2.0f;    // water_surface.vs DROP_FROM, DROP_FULL (cells, GUESS)
constexpr float kTaperFrom = 0.25f, kTaperFull = 0.5f; // TAPER_FROM, TAPER_FULL (cells of depth, GUESS)
Around SheetCorner(const Tiles& T, uint32_t tile, int cx, int cy, const Col& own, float cellSize) {
    Around A{};
    float count = 0.0f, sumTop = 0.0f, sumDeep = 0.0f, lip = -1e9f;
    Vector2 sumFlow{};
    for (int n = 0; n < 4; ++n) {
        Col c = ColumnAt(T, tile, cx - (n & 1), cy - (n >> 1), cellSize);
        if (c.is != kDry && c.is != kOther && c.kind != own.kind) c.is = kOther;
        A.cols[n] = c;
        if (c.is != kSimple) continue;
        count += 1.0f; sumTop += c.top; sumDeep += c.top - c.bed; sumFlow.x += c.flow.x; sumFlow.y += c.flow.y;
        lip = std::max(lip, c.top);
    }
    float drop = 0.0f;
    for (int n = 1; n < 4; ++n)
        for (int m = 0; m < n; ++m) {
            if (A.cols[n].is != kSimple || A.cols[m].is != kSimple) continue;
            const float under = A.cols[n].top >= A.cols[m].top ? A.cols[n].bed - A.cols[m].top : A.cols[m].bed - A.cols[n].top;
            drop = std::max(drop, Smoothstep(kDropFrom * cellSize, kDropFull * cellSize, under));
        }
    if (count < 0.5f) { A.top = -1e9f; return A; } // only in the previous snapshot: no water round the corner then
    const float level = Mix(sumTop / count, lip, drop);
    const float meanDeep = sumDeep / count;
    const float ground = level - meanDeep;
    const float taper = 1.0f - Smoothstep(kTaperFrom * cellSize, kTaperFull * cellSize, meanDeep);
    float heights[4] = { level, level, level, level }, weights[4] = {};
    float sumH = level * count, sumW = count;
    for (int n = 0; n < 4; ++n) {
        if (A.cols[n].is == kFilm) {
            heights[n] = A.cols[n].top;
            weights[n] = 1.0f - Smoothstep(kDropFrom * cellSize, kDropFull * cellSize, fabsf(A.cols[n].top - level));
            sumDeep += (A.cols[n].top - A.cols[n].bed) * weights[n];
        } else if (A.cols[n].is == kDry) {
            heights[n] = ground;
            weights[n] = taper;
        } else continue;
        sumH += heights[n] * weights[n];
        sumW += weights[n];
    }
    A.top = sumH / sumW;
    float hs[4];
    for (int n = 0; n < 4; ++n) hs[n] = A.cols[n].is == kSimple ? A.cols[n].top : Mix(A.top, heights[n], weights[n]);
    A.slope = { (hs[0] + hs[2] - hs[1] - hs[3]) * 0.5f, (hs[0] + hs[1] - hs[2] - hs[3]) * 0.5f };
    A.deep = sumDeep / sumW;
    A.flow = { sumFlow.x / count, sumFlow.y / count };
    A.drop = drop;
    return A;
}

inline Around CornerOf(const Tiles& T, uint32_t tile, int cx, int cy, const Col& own, float cellSize, bool joinRule) {
    return joinRule ? AroundCorner(T, tile, cx, cy, own, cellSize) : SheetCorner(T, tile, cx, cy, own, cellSize);
}

// Phase 3 (#3452): the corner as the shader blends it, the same corner in the snapshot of a tick before mixed in by
// (1 - alpha). Where the previous snapshot has no water round the corner (or, with the join rule, the column was not simple
// then) the current corner stands alone. `col`: the column (x + 16 y) whose corner it is.
inline Around BlendedCorner(const Tiles& T, uint32_t tile, int col, int cx, int cy, const Col& own, float cellSize, bool joinRule, uint32_t tickNow, float alpha) {
    Around a = CornerOf(T, tile, cx, cy, own, cellSize, joinRule);
    if (alpha >= 1.0f) return a;
    const Tiles P = T.Previous(tickNow);
    Around p{};
    p.top = -1e9f;
    if (!joinRule) p = SheetCorner(P, tile, cx, cy, own, cellSize);
    else if (Simple(P.rec(tile, col))) p = AroundCorner(P, tile, cx, cy, ColOf(P, tile, col, 0.0f, cellSize), cellSize);
    if (p.top <= -1e8f) return a;
    a.top = Mix(p.top, a.top, alpha); a.deep = Mix(p.deep, a.deep, alpha);
    a.slope = { Mix(p.slope.x, a.slope.x, alpha), Mix(p.slope.y, a.slope.y, alpha) };
    a.flow = { Mix(p.flow.x, a.flow.x, alpha), Mix(p.flow.y, a.flow.y, alpha) };
    return a;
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

const char* kProbeFs = "#version 330\nout vec4 finalColor;\nvoid main() { finalColor = vec4(0.0); }\n";

// The feedback program of RunProbe: the real vertex shader, linked to capture what it gives the fragment shader.
unsigned gProbeProgram = 0;
bool MakeProbeProgram() {
    if (gProbeProgram) return true;
    char* vs = LoadFileText("resources/water_surface.vs");
    if (!vs) return false;
    const unsigned v = rlCompileShader(vs, RL_VERTEX_SHADER), f = rlCompileShader(kProbeFs, RL_FRAGMENT_SHADER);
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

// --check-shaders: the probe program, built exactly as MakeProbeProgram builds it.
std::vector<ShaderCheck_Unit> WaterHF_EmbeddedShaders() {
    char* vs = LoadFileText("resources/water_surface.vs");
    if (!vs) return {};
    const std::string vsSrc = vs;
    UnloadFileText(vs);
    return { { "water_surface probe", vsSrc, kProbeFs, false, true } };
}

bool WaterHF::JoinRuleOn() { static const bool on = EnvFlag("RAYLIBGAME_WATER_HF_JOIN"); return on; }

WaterHF::Corner WaterHF::CornerAt(const uint32_t* tiles, int capacity, int tile, int col, int kx, int ky, float cellSize, bool joinRule, uint32_t tickNow, float alpha) {
    Corner out;
    const Tiles T{ tiles, capacity };
    if (tile < 0 || tile >= capacity || !Simple(T.rec((uint32_t)tile, col))) return out;
    const Col own = ColOf(T, (uint32_t)tile, col, 0.0f, cellSize);
    const Around a = BlendedCorner(T, (uint32_t)tile, col, (col & 15) + kx, (col >> 4) + ky, own, cellSize, joinRule, tickNow, alpha);
    out.drawn = true; out.top = a.top; out.deep = a.deep; out.slope = a.slope; out.flow = a.flow;
    return out;
}

WaterHF::Totals WaterHF::GetTotals() { Totals t = G.totals; t.rangeMetres = (int)kRange; return t; }

// The body's tiles in range and in view, nearest first. They are placed from an anchor (the first tile's low corner), whose
// render-space position the body works out in doubles; a tile's offset from it (a site reaches 256 m) is a float.
static std::vector<std::pair<float, int>> gOrder; // (distance squared to the tile's centre, index in the draw list)
static DVec3 gAnchor{};
static Matrix gModel{};

float WaterHF::HandOverRange() { return kRange; }

static std::atomic<int> gTileLimit{ -1 };
static WaterHF::HandOverCounts gHandOverCounts;
void WaterHF::SetTileLimit(int n) { gTileLimit.store(n, std::memory_order_relaxed); }
WaterHF::HandOverCounts WaterHF::GetHandOverCounts() { return gHandOverCounts; }
void WaterHF::NoteHandOver(int held, int tiles) { ++gHandOverCounts.frames; gHandOverCounts.held += held; gHandOverCounts.tiles += tiles; }

int WaterHF::Prepare(const Planetoid& body, const RenderContext& ctx) {
    gOrder.clear();
    if (!ctx.waterSurfaceShader || !ctx.waterSurfaceShader->id) return 0;
    const Fluid::SurfaceTiles st = Fluid::GetSurfaceTiles();
    if (!st.buffer || !st.tiles || st.tiles->empty()) return 0;
    if (G.maxTexels < 0) { G.maxTexels = 0; glGetIntegerv(GL_MAX_TEXTURE_BUFFER_SIZE, &G.maxTexels); }
    if ((long long)st.capacity * kTileWords > (long long)G.maxTexels) return 0; // BindTiles logs it when a draw asks
    const std::vector<Fluid::SurfaceTile>& tiles = *st.tiles;
    const float half = 8.0f * WaterField::CellSize();
    bool have = false;
    for (int i = 0; i < (int)tiles.size(); ++i) {
        const Fluid::SurfaceTile& t = tiles[i];
        if (t.body != body.id) continue;
        if (!have) { have = true; gAnchor = t.origin; gModel = body.localModel(gAnchor, ctx.renderOrigin); }
        const Vector3 off = (t.origin - gAnchor).toFloat();
        const Vector3 centre = Vector3Transform(Vector3Add(off, Vector3Scale(Vector3Add(Vector3Add(t.e, t.n), t.u), half)), gModel);
        const float r = half * 1.7320508f * body.scale;
        const float d2 = Vector3DistanceSqr(centre, ctx.cameraPos);
        if (d2 > (kRange + r) * (kRange + r)) continue;
        if (frustumCullingEnabled && ctx.frustum && !ctx.frustum->sphereVisible(centre, r)) continue;
        gOrder.push_back({ d2, i });
    }
    std::sort(gOrder.begin(), gOrder.end());
    const int limit = gTileLimit.load(std::memory_order_relaxed);
    if (limit >= 0 && (int)gOrder.size() > limit) gOrder.resize(limit);
    return (int)gOrder.size();
}

float WaterHF::TileDist2(int i) { return gOrder[i].first; }

void WaterHF::Draw(const Planetoid& body, const RenderContext& ctx, const float sunOccluder[4]) {
    const int n = Prepare(body, ctx);
    if (n > 0) DrawTiles(body, ctx, sunOccluder, 0, n);
}

void WaterHF::DrawTiles(const Planetoid& body, const RenderContext& ctx, const float sunOccluder[4], int first, int last) {
    (void)body;
    last = std::min(last, (int)gOrder.size());
    if (first >= last || !ctx.waterSurfaceShader || !ctx.waterSurfaceShader->id) return;
    const Fluid::SurfaceTiles st = Fluid::GetSurfaceTiles();
    if (!st.buffer || !st.tiles || st.tiles->empty()) return;
    const std::vector<Fluid::SurfaceTile>& tiles = *st.tiles;
    const float cs = WaterField::CellSize();
    const DVec3 anchor = gAnchor;
    const Matrix model = gModel;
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
    const int joinRule = JoinRuleOn() ? 1 : 0;
    rlSetUniform(rlGetLocationUniform(sh.id, "joinRule"), &joinRule, RL_SHADER_UNIFORM_INT, 1);
    const Fluid::SurfaceBlendState blend = Fluid::SurfaceBlend(); // phase 3: alpha is 1 without the switch
    const int blendOn = Fluid::SurfaceBlendOn() ? 1 : 0, blendTick = (int)blend.tick;
    rlSetUniform(rlGetLocationUniform(sh.id, "blendOn"), &blendOn, RL_SHADER_UNIFORM_INT, 1);
    rlSetUniform(rlGetLocationUniform(sh.id, "tickNow"), &blendTick, RL_SHADER_UNIFORM_INT, 1);
    rlSetUniform(rlGetLocationUniform(sh.id, "blendAlpha"), &blend.alpha, RL_SHADER_UNIFORM_FLOAT, 1);
    const float noClip[3] = { 1e9f, 1e9f, 1e9f }; // water.fs's overlap clip is the chunks': none here
    rlSetUniform(rlGetLocationUniform(sh.id, "chunkClipMax"), noClip, RL_SHADER_UNIFORM_VEC3, 1);
    rlSetUniform(rlGetLocationUniform(sh.id, "sunOccluder"), sunOccluder, RL_SHADER_UNIFORM_VEC4, 1);
    if (ctx.bindSunLighting) ctx.bindSunLighting(sh); // shadows on the water, as the chunks' (leaves unit 0 active)
    Fluid::BindKindUniforms(sh);
    const int locTile = rlGetLocationUniform(sh.id, "tile"), locOrigin = rlGetLocationUniform(sh.id, "tileOrigin"), locTex = rlGetLocationUniform(sh.id, "chunkTexOrigin");
    const int locShut = rlGetLocationUniform(sh.id, "tileShut"); // (#4881)
    const int locE = rlGetLocationUniform(sh.id, "siteE"), locN = rlGetLocationUniform(sh.id, "siteN"), locU = rlGetLocationUniform(sh.id, "siteU");
    const double period = 1.0 / std::max(ctx.texScale, 1e-6f);
    const auto wrap = [period](double v) { return (float)(fmod(fmod(v, period) + period, period)); };
    rlEnableVertexArray(G.vao);
    for (int k = first; k < last; ++k) {
        const Fluid::SurfaceTile& t = tiles[gOrder[k].second];
        const Vector3 off = (t.origin - anchor).toFloat();
        const Vector3 tex = { wrap(t.origin.x), wrap(t.origin.y), wrap(t.origin.z) };
        rlSetUniform(locTile, &t.tile, RL_SHADER_UNIFORM_INT, 1);
        rlSetUniform(locOrigin, &off, RL_SHADER_UNIFORM_VEC3, 1);
        const Vector3 mid = Vector3Add(off, Vector3Scale(Vector3Add(t.e, t.n), 8.0f * cs)); // (#4881) one probe a tile
        const float shut = Scene_SunShutAt(Vector3Transform(mid, model)) > 0.0f ? 1.0f : 0.0f;
        rlSetUniform(locShut, &shut, RL_SHADER_UNIFORM_FLOAT, 1);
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
    if (ctx.drawCalls) *ctx.drawCalls += last - first;
    if (first == 0) ++G.totals.frames;
    G.totals.tiles += last - first;
    G.totals.vertices += (long long)(last - first) * kTileVertices;
}

WaterHF::Probe WaterHF::RunProbe(const Planetoid& body, Vector3 centre, float radius, float alpha, bool keepTops) {
    Probe P;
    const uint32_t tickNow = Fluid::SurfaceBlend().tick;
    const bool blended = alpha < 1.0f;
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
    const bool joinRule = JoinRuleOn();
    glUniform1i(glGetUniformLocation(gProbeProgram, "joinRule"), joinRule ? 1 : 0);
    glUniform1i(glGetUniformLocation(gProbeProgram, "blendOn"), blended ? 1 : 0);
    glUniform1i(glGetUniformLocation(gProbeProgram, "tickNow"), (int)tickNow);
    glUniform1f(glGetUniformLocation(gProbeProgram, "blendAlpha"), alpha);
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
    P.tick = tickNow;
    if (keepTops) P.tops.assign((size_t)st.capacity * 1024, std::nanf(""));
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
                    const Around a = BlendedCorner(T, (uint32_t)t.tile, col, x + kx, y + ky, own, cs, joinRule, tickNow, alpha);
                    ++P.vertices;
                    P.maxTwinDiff = std::max(P.maxTwinDiff, fabsf(g[2] - a.top));
                    const Vector3 nrm = Vector3Normalize({ -a.slope.x, -a.slope.y, cs });
                    P.maxTwinSlopeDiff = std::max({ P.maxTwinSlopeDiff, fabsf(g[3] - nrm.x), fabsf(g[4] - nrm.y), fabsf(g[5] - nrm.z) });
                    if (keepTops) P.tops[(size_t)t.tile * 1024 + (size_t)col * 4 + ky * 2 + kx] = g[2];
                    if (blended) continue; // the shape checks below are of the current snapshot
                    float lo = 1e9f, hi = -1e9f, loAll = 1e9f, hiAll = -1e9f, deepest = 0.0f;
                    int simples = 0, known = 0; // known: simple or a film (a bed and a surface are in the record)
                    bool dry = false;
                    for (const Col& c : a.cols) {
                        if (c.is == kSimple) { ++simples; lo = std::min(lo, c.top); hi = std::max(hi, c.top); deepest = std::max(deepest, c.top - c.bed); }
                        if (c.is == kSimple || c.is == kFilm) { ++known; loAll = std::min(loAll, c.top); hiAll = std::max(hiAll, c.top); }
                        if (c.is == kDry) dry = true;
                    }
                    // The join rule: four joined columns meet on a plane (mean + half the two slopes), which passes the
                    // highest of them by up to a quarter of their range where three stand high and one low. The sheet rule
                    // stays between the surfaces round the corner, films included, and goes down by at most the depth at a
                    // dry column.
                    const float past = (joinRule ? 0.25f * (hi - lo) : 0.0f) + 0.001f;
                    const float least = joinRule ? lo : (dry ? loAll - deepest : loAll), most = joinRule ? hi : hiAll;
                    if (g[2] < least - past || g[2] > most + past) ++P.outOfRange;
                    // A thin sheet on a slope, away from its edges (the column's far corner only, so each corner once):
                    // where the drawn corner is on the body, for the caller to hold against the terrain.
                    bool dropHere = false; // a real drop between two of them (either rule: the sheet rule's measure): a lip, not a slope
                    for (int n = 1; n < 4; ++n)
                        for (int m = 0; m < n; ++m) {
                            const Col& p = a.cols[n], & q = a.cols[m];
                            if (p.is == kSimple && q.is == kSimple && (p.top >= q.top ? p.bed - q.top : q.bed - p.top) > kDropFrom * cs) dropHere = true;
                        }
                    if (kx == 1 && ky == 1 && known == 4 && simples >= 2 && !dropHere && deepest < kSheetDeep && hiAll - loAll >= kSheetRise) {
                        const DVec3 at = t.origin + DVec3(Vector3Add(Vector3Add(Vector3Scale(t.e, (float)(x + 1) * cs), Vector3Scale(t.n, (float)(y + 1) * cs)), Vector3Scale(t.u, g[2])));
                        P.sheetCorners.push_back(at.toFloat());
                    }
                    if (inRegion) {
                        const float h = g[2] - rz;
                        P.regionMin = std::min(P.regionMin, h); P.regionMax = std::max(P.regionMax, h);
                        regionSum += h; ++regionCorners;
                        P.regionMaxTilt = std::max(P.regionMaxTilt, acosf(std::clamp(g[5], -1.0f, 1.0f)) * RAD2DEG);
                    }
                }
            if (blended) continue;
            // Its +x and +y neighbours, where simple and of its kind: the two corners they share.
            for (int side = 0; side < 2; ++side) {
                const Col nb = ColumnAt(T, (uint32_t)t.tile, x + (side == 0 ? 1 : 0), y + (side == 1 ? 1 : 0), cs);
                if (nb.is != kSimple || nb.kind != own.kind || nb.tile >= (uint32_t)st.capacity || slotOf[nb.tile] < 0) continue;
                const bool joined = EdgeOf(own.bed, own.top, nb.bed, nb.top, cs).joined >= 1.0f;
                float step = 0.0f;
                for (int k = 0; k < 2; ++k) {
                    // The shared corners: this column's (1, k) and the neighbour's (0, k) for +x; (k, 1) and (k, 0) for +y.
                    const float mine = (side == 0 ? drawn((int)i, col, 1, k) : drawn((int)i, col, k, 1))[2];
                    const float theirs = (side == 0 ? drawn(slotOf[nb.tile], nb.col, 0, k) : drawn(slotOf[nb.tile], nb.col, k, 0))[2] + nb.lift * cs / 255.0f;
                    step = std::max(step, fabsf(mine - theirs));
                }
                if (joined) { ++P.joinedPairs; if (nb.tile != (uint32_t)t.tile) ++P.joinedBorderPairs; P.maxJoinedStep = std::max(P.maxJoinedStep, step); }
                else { ++P.openPairs; if (nb.tile != (uint32_t)t.tile) ++P.openBorderPairs; P.maxOpenStep = std::max(P.maxOpenStep, step); }
                // A real drop by the sheet rule's measure: the lower surface over kDropFrom cells under the higher bed.
                const float under = own.top >= nb.top ? own.bed - nb.top : nb.bed - own.top;
                if (under > kDropFrom * cs) { ++P.dropPairs; P.maxDropStep = std::max(P.maxDropStep, step); P.maxDrop = std::max(P.maxDrop, fabsf(own.top - nb.top)); }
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
bool gJoin = false; // the rule the helpers below ask for: the sheet rule, or (in a JoinRule scope) phase 2's join rule
struct JoinRule { JoinRule() { gJoin = true; } ~JoinRule() { gJoin = false; } };
WaterHF::Corner At(const std::vector<uint32_t>& w, int tile, int x, int y, int kx, int ky) {
    return WaterHF::CornerAt(w.data(), (int)(w.size() / kTileWords), tile, x + 16 * y, kx, ky, kCs, gJoin);
}
float Top(const std::vector<uint32_t>& w, int tile, int x, int y, int kx, int ky) {
    const WaterHF::Corner c = At(w, tile, x, y, kx, ky);
    EXPECT_TRUE(c.drawn);
    return c.top;
}
}

// Both rules: a pool is level, to its banks.
TEST(WaterHeightSurface, ALevelPoolIsLevelAtEveryCornerAlsoAtItsBanks) {
    auto w = DryTiles(1);
    for (int y = 4; y < 12; ++y) for (int x = 4; x < 12; ++x) Set(w, 0, x, y, Rec(1000, 500));
    for (int rule = 0; rule < 2; ++rule)
        for (int y = 4; y < 12; ++y)
            for (int x = 4; x < 12; ++x)
                for (int k = 0; k < 4; ++k) {
                    const WaterHF::Corner c = WaterHF::CornerAt(w.data(), 1, 0, x + 16 * y, k & 1, k >> 1, kCs, rule == 1);
                    ASSERT_TRUE(c.drawn);
                    EXPECT_FLOAT_EQ(c.top, 1000 * kUnit);
                    EXPECT_FLOAT_EQ(c.deep, 500 * kUnit);
                    EXPECT_FLOAT_EQ(c.slope.x, 0.0f);
                    EXPECT_FLOAT_EQ(c.slope.y, 0.0f);
                }
    EXPECT_FALSE(WaterHF::CornerAt(w.data(), 1, 0, 0, 0, 0, kCs).drawn); // a dry column draws nothing
}

// ---- The sheet rule (#3531) ----

TEST(WaterHeightSurface, AThinSheetOnASlopeIsOneSurfaceThatFollowsItsBed) {
    // 30 units (3 cm) of water on a bed that falls 150 units (15 cm) a column along +x: no lower surface reaches the
    // higher bed, so the join rule draws every column as a level square at its own height. The sheet rule gives every
    // corner one height for the columns round it: the mean bed plus the depth.
    auto w = DryTiles(1);
    for (int y = 0; y < 16; ++y) for (int x = 0; x < 16; ++x) Set(w, 0, x, y, Rec(3030 - 150 * x, 3000 - 150 * x));
    for (int y = 1; y < 15; ++y)
        for (int x = 1; x < 15; ++x) {
            const float a = Top(w, 0, x, y, 1, 1);
            EXPECT_NEAR(a, Top(w, 0, x + 1, y, 0, 1), 1e-6f);
            EXPECT_NEAR(a, Top(w, 0, x, y + 1, 1, 0), 1e-6f);
            EXPECT_NEAR(a, Top(w, 0, x + 1, y + 1, 0, 0), 1e-6f);
            EXPECT_NEAR(a, (3000 - 150 * x - 75 + 30) * kUnit, 1e-5f); // the bed between the two columns + the depth
            const WaterHF::Corner c = At(w, 0, x, y, 1, 1);
            EXPECT_NEAR(c.slope.x, -150 * kUnit, 1e-5f);
            EXPECT_NEAR(c.deep, 30 * kUnit, 1e-5f);
        }
    const JoinRule old;
    EXPECT_NEAR(Top(w, 0, 5, 5, 1, 1) - Top(w, 0, 6, 5, 0, 1), 150 * kUnit, 1e-5f); // the terrace this rule removes
}

TEST(WaterHeightSurface, ARealDropStaysLevelToItsLipAndTheLowerColumnClosesIt) {
    // A ledge (bed 2800, surface 3000) beside a pool whose surface (1000) is seven cells under the ledge's bed.
    auto w = DryTiles(1);
    for (int y = 0; y < 16; ++y) for (int x = 0; x < 16; ++x) Set(w, 0, x, y, x < 8 ? Rec(3000, 2800) : Rec(1000, 800));
    EXPECT_FLOAT_EQ(Top(w, 0, 7, 5, 0, 0), 3000 * kUnit); // the ledge, level ...
    EXPECT_FLOAT_EQ(Top(w, 0, 7, 5, 1, 0), 3000 * kUnit); // ... to its lip
    EXPECT_FLOAT_EQ(Top(w, 0, 8, 5, 0, 0), 3000 * kUnit); // the pool's first column starts at the lip: no gap
    EXPECT_FLOAT_EQ(Top(w, 0, 8, 5, 1, 0), 1000 * kUnit); // and is down at the pool's level a cell on: the ramp
    EXPECT_FLOAT_EQ(Top(w, 0, 9, 5, 0, 0), 1000 * kUnit);
    // Between a slope and a drop (the lower surface 1.5 cells under the higher bed): one height for both sides, between
    // the mean and the lip.
    for (int y = 0; y < 16; ++y) for (int x = 8; x < 16; ++x) Set(w, 0, x, y, Rec(2800 - 382, 800));
    const float lipSide = Top(w, 0, 7, 5, 1, 0);
    EXPECT_FLOAT_EQ(lipSide, Top(w, 0, 8, 5, 0, 0));
    EXPECT_GT(lipSide, (3000 + 2418) / 2 * kUnit + 0.01f);
    EXPECT_LT(lipSide, 3000 * kUnit - 0.01f);
    // The lower surface within a cell of the higher bed (a slope): the mean.
    for (int y = 0; y < 16; ++y) for (int x = 8; x < 16; ++x) Set(w, 0, x, y, Rec(2600, 800));
    EXPECT_FLOAT_EQ(Top(w, 0, 7, 5, 1, 0), 2800 * kUnit);
    EXPECT_FLOAT_EQ(Top(w, 0, 8, 5, 0, 0), 2800 * kUnit);
}

TEST(WaterHeightSurface, AShallowEdgeMeetsTheGroundAtADryColumnAndRunsOntoAFilm) {
    // One column 40 units (4 cm) deep with dry columns all round: at each corner it is one of four, the other three give
    // its bed (depth nothing), so the corner stands a quarter of the depth over the bed.
    auto w = DryTiles(1);
    Set(w, 0, 5, 5, Rec(1040, 1000));
    for (int k = 0; k < 4; ++k) EXPECT_NEAR(Top(w, 0, 5, 5, k & 1, k >> 1), 1010 * kUnit, 1e-6f);
    EXPECT_NEAR(At(w, 0, 5, 5, 0, 0).deep, 10 * kUnit, 1e-6f);
    // A film beside it (class none with a run: 5 units on a bed 100 units higher) counts with its own surface.
    Set(w, 0, 6, 5, Rec(1105, 1100, 0u));
    EXPECT_NEAR(Top(w, 0, 5, 5, 1, 0), (1040 + 1105 + 2 * 1000) / 4.0f * kUnit, 1e-6f);
    EXPECT_NEAR(Top(w, 0, 5, 5, 0, 0), 1010 * kUnit, 1e-6f); // the far corner does not see it
    EXPECT_FALSE(At(w, 0, 6, 5, 0, 0).drawn);                // and the film itself is not drawn
    // Deep water at a bank stays level (500 units, half a metre: the bank is a wall, not a beach).
    Set(w, 0, 5, 5, Rec(1500, 1000));
    Set(w, 0, 6, 5, 0u);
    for (int k = 0; k < 4; ++k) EXPECT_FLOAT_EQ(Top(w, 0, 5, 5, k & 1, k >> 1), 1500 * kUnit);
    // Water the marched mesh draws (complex, generated) and another fluid give the corner nothing.
    Set(w, 0, 5, 5, Rec(1040, 1000));
    Set(w, 0, 6, 5, Rec(1500, 900, 2u));
    Set(w, 0, 4, 5, Rec(1500, 900, 3u));
    Set(w, 0, 5, 6, Rec(1500, 900, 1u, 1u));
    EXPECT_NEAR(Top(w, 0, 5, 5, 1, 0), (1040 + 2 * 1000) / 3.0f * kUnit, 1e-6f); // (6, 5) complex: nothing; (5, 4) and (6, 4) dry
    EXPECT_NEAR(Top(w, 0, 5, 5, 0, 1), (1040 + 1000) / 2.0f * kUnit, 1e-6f);     // (4, 5) generated and (5, 6) oil: nothing; (4, 6) dry
}

TEST(WaterHeightSurface, TheSheetRuleSharesCornersAcrossABrickBorderAndABrickLayer) {
    auto w = DryTiles(3);
    Link(w, 0, 1, 1); Link(w, 1, 5, 2); // tile 1 is tile 0's +x neighbour, tile 2 lies over tile 1
    for (int y = 0; y < 16; ++y) { Set(w, 0, 15, y, Rec(1000 + 3 * y, 400)); Set(w, 1, 0, y, Rec(1010 + 2 * y, 380)); }
    for (int y = 0; y < 16; ++y)
        for (int k = 0; k < 2; ++k) EXPECT_NEAR(Top(w, 0, 15, y, 1, k), Top(w, 1, 0, y, 0, k), 1e-6f) << "row " << y;
    // A sheet that climbs into the brick layer above: tile 0's edge column near its roof, the next column in tile 2.
    auto v = DryTiles(3);
    Link(v, 0, 1, 1); Link(v, 1, 5, 2);
    for (int y = 0; y < 16; ++y) { Set(v, 0, 15, y, Rec(4070, 4040)); Set(v, 2, 0, y, Rec(120, 90)); }
    for (int y = 1; y < 15; ++y) {
        EXPECT_NEAR(Top(v, 0, 15, y, 1, 0), Top(v, 2, 0, y, 0, 0) + 16 * kCs, 1e-5f) << "row " << y;
        EXPECT_NEAR(Top(v, 0, 15, y, 1, 0), (4070 + 4200) / 2 * kUnit, 1e-5f);
    }
}

// ---- Phase 2's join rule (RAYLIBGAME_WATER_HF_JOIN=1; ported from miplands) ----

TEST(WaterHeightSurface, ColumnsOfOneBodyShareTheirCornersOnASlope) {
    // A stream falling 20 units (2 cm) a column along +x, 100 units deep: each corner is one height for the columns
    // round it, and the surface keeps the slope.
    const JoinRule old;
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
            EXPECT_NEAR(At(w, 0, x, y, 1, 1).slope.x, -20 * kUnit, 1e-6f);
        }
}

TEST(WaterHeightSurface, CornersMatchAcrossABrickBorderThroughTheNeighbourWords) {
    const JoinRule old;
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
    const JoinRule old;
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
    const JoinRule old;
    auto w = DryTiles(1);
    Set(w, 0, 5, 5, Rec(1000, 900));
    Set(w, 0, 6, 5, Rec(1500, 900, 2u));      // complex: the marched mesh's
    Set(w, 0, 4, 5, Rec(1500, 900, 3u));      // generated
    Set(w, 0, 5, 6, Rec(1500, 900, 1u, 1u));  // another fluid
    Set(w, 0, 5, 4, Rec(1500, 900, 0u));      // a film under FilmMinFill
    for (int k = 0; k < 4; ++k) EXPECT_FLOAT_EQ(Top(w, 0, 5, 5, k & 1, k >> 1), 1000 * kUnit);
    EXPECT_FALSE(At(w, 0, 6, 5, 0, 0).drawn);
}

TEST(WaterHeightSurface, AStreamChangingBrickLayerJoinsTheColumnInTheTileOverOrUnder) {
    // Tile 0 with tile 1 beside it (+x); tile 2 lies over tile 1. The stream's column at tile 0's edge fills its top row;
    // beside it the brick at that layer is dry there and the water is in the brick above (surface 100 units over its floor).
    const JoinRule old;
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
    EXPECT_FLOAT_EQ(At(w, 2, 1, 3, 1, 1).deep, (100 + 4080 - 3000) * kUnit);
}
#endif
