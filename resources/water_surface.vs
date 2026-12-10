#version 330

// The height surface of near simulated water (#3451, phase 2 of #3449; RAYLIBGAME_WATER_HF=1 with RAYLIBGAME_WATER_HF_DRAW=1,
// both off by default). One draw per tile (a fluid brick's 16 x 16 columns, fluid.cpp TileStore): a quad per column of class
// simple, its four corner heights resolved here from the up-to-four columns round each corner, so columns of one body of
// water meet without steps, also across brick borders (through the tile's neighbour words). Columns that are not simple
// collapse to nothing: the marched mesh (water.vs) draws them. The outputs are water.vs's, so the fragment shader is
// water.fs unchanged. The tiles are read through a buffer texture: GL 4.3 promises no storage buffers in the vertex stage.
// C++ twin of the corner rule: WaterHF::CornerAt (src/engine/waterhf.cpp); keep the two in step (scenario
// water/height-surface compares every drawn vertex with it).
//
// The corner rule (aroundCorner, edgeOf, riseOf below) is ported from miplands, https://github.com/reczkok/miplands
// (src/water/fluid/draw.ts and src/water/edges.ts at c99b854), on our column records instead of its window columns:
//
//   MIT License
//
//   Copyright (c) 2026 Konrad Reczko
//
//   Permission is hereby granted, free of charge, to any person obtaining a copy
//   of this software and associated documentation files (the "Software"), to deal
//   in the Software without restriction, including without limitation the rights
//   to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
//   copies of the Software, and to permit persons to whom the Software is
//   furnished to do so, subject to the following conditions:
//
//   The above copyright notice and this permission notice shall be included in all
//   copies or substantial portions of the Software.
//
//   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
//   IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
//   FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
//   AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
//   LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
//   OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
//   SOFTWARE.

in vec3 vertexPosition;      // x, y: which corner of its column (0 or 1 along the brick's +x, +y); z: the column (x + 16 y)

uniform mat4 mvp;            // of the body's localModel at the draw's anchor (a point near the tiles, placed in doubles)
uniform mat4 matModel;
uniform vec3 chunkTexOrigin; // the brick's low corner wrapped to the texture repeat (as water.vs: the ripples line up with the chunks')
uniform usamplerBuffer tiles; // the tile buffer, one uint a texel (fluid.cpp: kTileWords a tile)
uniform int tile;            // this draw's tile
uniform vec3 tileOrigin;     // the brick's low corner from the anchor, body-local (m)
uniform vec3 siteE;          // the brick's +x, +y, +z in body-local space (unit; the fluid site's east, north, up)
uniform vec3 siteN;
uniform vec3 siteU;
uniform float cellSize;      // m (WaterField::CellSize())

out vec3 fragPosition;
out vec3 fragNormal;
out vec3 fragTexPos;
out vec3 fragChunkPos;
out float fragDepth;
flat out int fragKind;
out vec4 fragFlow;
out vec3 fragFlowW;
out float fragGen;

const int TILE_WORDS = 1032, TILE_CUR = 512, TILE_NBR = 1025; // fluid.cpp kTileWords, kTileCur, kTileNbr
const uint NO_TILE = 0xFFFFFFFFu;
const uint COL_SIMPLE = 1u;       // fluidkernel.h kColSimple
const float BRICK_UNITS = 4080.0; // 16 rows of 255 fill units: a brick's height
// The lower surface is raised through this last share of a cell under the higher column's bed, so a drop opens and closes
// without a jump (miplands HAND_OVER: a quarter cell, 6 cm at our 0.25 m; GUESS for our scale).
const float HAND_OVER = 0.25;

uint word(uint t, int i) { return texelFetch(tiles, int(t) * TILE_WORDS + i).r; }
uint stepTile(uint t, int face) { return t == NO_TILE ? NO_TILE : word(t, TILE_NBR + face); } // faces: -x +x -y +y -z +z
// The tile dx, dy bricks beside tile t (each -1, 0 or 1). A diagonal goes through either side tile.
uint lateral(uint t, int dx, int dy) {
    int fx = dx < 0 ? 0 : 1, fy = dy < 0 ? 2 : 3;
    if (dx == 0) return dy == 0 ? t : stepTile(t, fy);
    if (dy == 0) return stepTile(t, fx);
    uint a = stepTile(stepTile(t, fx), fy);
    return a != NO_TILE ? a : stepTile(stepTile(t, fy), fx);
}
// ... and dz bricks over (1) or under (-1) that: through the side tile, else through the tile over or under this one.
uint tileAt(uint t, int dx, int dy, int dz) {
    if (dz == 0) return lateral(t, dx, dy);
    int fz = dz < 0 ? 4 : 5;
    uint a = stepTile(lateral(t, dx, dy), fz);
    return a != NO_TILE ? a : lateral(stepTile(t, fz), dx, dy);
}

// A column as the corner rule takes it: bed and surface in metres above this draw's brick floor, the mean current (m/s
// along the brick's +x, +y), its kind; ok: it is of class simple.
struct Col { bool ok; float bed; float top; vec2 flow; uint kind; };

Col colOf(uint t, int c, float lift) {
    uint r = word(t, TILE_CUR + 2 * c);
    float bed = float((r >> 12) & 0xFFFu);
    if (((r >> 29) & 1u) != 0u) {
        // The run goes on into the brick below: its bed is that tile's, or (no tile there: a brick takes one only with a
        // simple column of its own) taken as a whole brick down, so every lower surface beside it reaches it.
        uint td = stepTile(t, 4);
        uint rd = td != NO_TILE ? word(td, TILE_CUR + 2 * c) : 0u;
        bed = rd != 0u ? float((rd >> 12) & 0xFFFu) - BRICK_UNITS : -BRICK_UNITS;
    }
    uint f = word(t, TILE_CUR + 2 * c + 1);
    vec2 cm = vec2(float(int(f << 16) >> 16), float(int(f) >> 16)); // int16 east, north: cm/s
    float m = cellSize / 255.0;
    return Col(true, (bed + lift) * m, (float(r & 0xFFFu) + lift) * m, cm * 0.01, (r >> 24) & 7u);
}

// The simple column at brick-local (x, y) of this draw's tile, x and y in -1..16: in the tile beside when outside 0..15;
// and where that tile holds no surface there (dry, a film, or the run's surface is in the brick above), in the tile over
// it, then (unless the run goes up) the one under it: a stream on a slope changes brick layer.
Col columnAt(int x, int y) {
    int dx = x < 0 ? -1 : (x > 15 ? 1 : 0), dy = y < 0 ? -1 : (y > 15 ? 1 : 0);
    int c = (x - 16 * dx) + 16 * (y - 16 * dy);
    uint base = uint(tile);
    uint t0 = lateral(base, dx, dy);
    uint r = t0 != NO_TILE ? word(t0, TILE_CUR + 2 * c) : 0u;
    uint cls = (r >> 27) & 3u;
    if (cls == COL_SIMPLE) return colOf(t0, c, 0.0);
    if (cls == 0u) {
        uint tu = tileAt(base, dx, dy, 1);
        if (tu != NO_TILE && ((word(tu, TILE_CUR + 2 * c) >> 27) & 3u) == COL_SIMPLE) return colOf(tu, c, BRICK_UNITS);
        if (((r >> 30) & 1u) == 0u) {
            uint td = tileAt(base, dx, dy, -1);
            if (td != NO_TILE && ((word(td, TILE_CUR + 2 * c) >> 27) & 3u) == COL_SIMPLE) return colOf(td, c, -BRICK_UNITS);
        }
    }
    return Col(false, 0.0, 0.0, vec2(0.0), 0u);
}

// miplands edgeOf: how two wet columns (bed, surface) meet. They join when the lower surface reaches the higher bed;
// else the step is open (falling water), joined fading from 1 to 0 over the last HAND_OVER of a cell. Returns
// (foot, joined): foot = where the lower surface is drawn against the higher one.
vec2 edgeOf(vec2 a, vec2 b) {
    vec2 high = a.y >= b.y ? a : b, low = a.y >= b.y ? b : a;
    float under = high.x - low.y;
    if (under <= 0.0) return vec2(high.y, 1.0);
    float joined = 1.0 - smoothstep(0.0, HAND_OVER * cellSize, under);
    return vec2(mix(low.y, high.y, joined), joined);
}
// miplands riseOf: the height and joining weight a column gives the corner of column `own`.
vec2 riseOf(vec2 column, vec2 own) {
    if (column.y <= own.y) return vec2(column.y, 1.0);
    return edgeOf(column, own);
}

// miplands aroundCorner: the corner (cx, cy) of this tile's lattice (0..16) as the column `own` meets it. Columns round
// the corner, n = 0..3: (cx - (n & 1), cy - (n >> 1)). Only simple columns of own's kind count as water; any other
// column is a bank (no water known there: miplands also knows a dry column's ground, we do not).
// Out: the corner's height, the slope of the water round it (rise per cell along +x, +y), mean depth and current.
void aroundCorner(int cx, int cy, Col own, out float top, out vec2 slope, out float deep, out vec2 flow) {
    vec2 ownBS = vec2(own.bed, own.top);
    vec4 grounds = vec4(0.0), surfaces = vec4(0.0), heights = vec4(-1e9), joined = vec4(0.0);
    bvec4 wet = bvec4(false);
    vec2 flows[4];
    for (int n = 0; n < 4; ++n) {
        flows[n] = vec2(0.0);
        Col c = columnAt(cx - (n & 1), cy - (n >> 1));
        if (!c.ok || c.kind != own.kind) continue;
        wet[n] = true;
        grounds[n] = c.bed; surfaces[n] = c.top; flows[n] = c.flow;
        vec2 rise = riseOf(vec2(c.bed, c.top), ownBS);
        heights[n] = rise.x; joined[n] = rise.y;
    }
    // A higher column joins through a column between them too: three rounds carry a height round the four.
    for (int link = 0; link < 3; ++link)
        for (int n = 0; n < 4; ++n)
            for (int m = 0; m < 4; ++m) {
                if (!wet[n] || !wet[m] || joined[m] <= 0.0 || joined[n] >= 1.0 || surfaces[n] <= surfaces[m]) continue;
                float j = joined[m] * edgeOf(vec2(grounds[n], surfaces[n]), vec2(grounds[m], surfaces[m])).y;
                heights[n] = max(heights[n], mix(heights[m], surfaces[n], j));
                joined[n] = max(joined[n], j);
            }
    // Depth and current: the mean over the connected water only (the pool under an open fall flows on its own).
    top = -1e9;
    float shares = 0.0;
    vec3 sums = vec3(0.0);
    for (int n = 0; n < 4; ++n) {
        if (joined[n] <= 0.0) continue;
        top = max(top, heights[n]);
        float share = joined[n];
        if (surfaces[n] < own.top) share *= edgeOf(ownBS, vec2(grounds[n], surfaces[n])).y;
        sums += vec3(surfaces[n] - grounds[n], flows[n]) * share;
        shares += share;
    }
    // Four columns of one body: a plane through their tops, so a slope stays a slope.
    float body = all(wet) ? 1.0 : 0.0;
    for (int side = 0; side < 4 && body > 0.0; ++side) {
        int n = side < 2 ? side * 2 : side - 2, m = n + (side < 2 ? 1 : 2); // pairs across x: (0, 1), (2, 3); across y: (0, 2), (1, 3)
        body = min(body, edgeOf(vec2(grounds[n], surfaces[n]), vec2(grounds[m], surfaces[m])).y);
    }
    vec4 hs = vec4(0.0); // the heights the slope is taken from: a column not joined counts as the corner itself (level)
    for (int n = 0; n < 4; ++n) hs[n] = joined[n] > 0.0 ? heights[n] : top;
    if (body > 0.0) {
        vec2 s = vec2(surfaces.x + surfaces.z - surfaces.y - surfaces.w, surfaces.x + surfaces.y - surfaces.z - surfaces.w) * 0.5;
        float plane = (surfaces.x + surfaces.y + surfaces.z + surfaces.w) * 0.25 + (abs(s.x) + abs(s.y)) * 0.5;
        top = mix(top, plane, body);
        hs = mix(hs, surfaces, body);
    }
    // An open drop at the corner: the surface stays at the lip (the higher column's level).
    float lip = -1e9, open = 0.0;
    for (int n = 0; n < 4; ++n) {
        if (!wet[n]) continue;
        for (int k = 1; k < 3; ++k) {
            int m = n ^ k;
            if (!wet[m] || surfaces[m] >= surfaces[n]) continue;
            float j = edgeOf(vec2(grounds[n], surfaces[n]), vec2(grounds[m], surfaces[m])).y;
            if (j >= 1.0) continue;
            lip = max(lip, surfaces[n]);
            open = max(open, 1.0 - j);
        }
    }
    if (open > 0.0) top = mix(top, min(top, lip), open);
    slope = vec2(hs.x + hs.z - hs.y - hs.w, hs.x + hs.y - hs.z - hs.w) * 0.5;
    float mean = 1.0 / max(shares, 1e-4);
    deep = sums.x * mean;
    flow = sums.yz * mean;
}

void main()
{
    int col = int(vertexPosition.z + 0.5);
    int x = col & 15, y = col >> 4;
    uint r = word(uint(tile), TILE_CUR + 2 * col);
    fragGen = 0.0;
    if (((r >> 27) & 3u) != COL_SIMPLE) {
        // Not a height-surface column: its six vertices fall on one point outside the view.
        fragPosition = vec3(0.0); fragNormal = vec3(0.0, 1.0, 0.0); fragTexPos = vec3(0.0); fragChunkPos = vec3(0.0);
        fragDepth = 0.0; fragKind = 0; fragFlow = vec4(0.0); fragFlowW = vec3(0.0);
        gl_Position = vec4(2.0, 2.0, 2.0, 1.0);
        return;
    }
    Col own = colOf(uint(tile), col, 0.0);
    int cx = x + int(vertexPosition.x + 0.5), cy = y + int(vertexPosition.y + 0.5);
    float top, deep;
    vec2 slope, flow;
    aroundCorner(cx, cy, own, top, slope, deep, flow);

    vec3 local = siteE * (float(cx) * cellSize) + siteN * (float(cy) * cellSize) + siteU * top; // from the brick's low corner
    vec3 pos = tileOrigin + local;
    vec3 normal = normalize(siteU * cellSize - siteE * slope.x - siteN * slope.y);
    fragPosition = vec3(matModel * vec4(pos, 1.0));
    fragNormal = normalize(mat3(matModel) * normal);
    fragTexPos = local + chunkTexOrigin;
    fragChunkPos = local;
    fragDepth = max(0.3, deep); // the marched mesh's floor (MeshChunkWater): thin water is not drawn clearer than 0.3 m
    fragKind = int(own.kind);
    float speed = length(flow);
    vec3 dir = speed > 0.01 ? (siteE * flow.x + siteN * flow.y) / speed : vec3(0.0);
    fragFlow = vec4(dir, speed > 0.01 ? speed : 0.0);
    fragFlowW = mat3(matModel) * dir;
    gl_Position = mvp * vec4(pos, 1.0);
}
