#version 330

// The height surface of near simulated water (#3451, phase 2 of #3449; RAYLIBGAME_WATER_HF=1 with RAYLIBGAME_WATER_HF_DRAW=1,
// both off by default). One draw per tile (a fluid brick's 16 x 16 columns, fluid.cpp TileStore): a quad per column of class
// simple, its four corner heights resolved here from the four columns round each corner (sheetCorner, #3531), so adjacent
// columns meet without steps, also across brick borders (through the tile's neighbour words). Columns that are not simple
// collapse to nothing: the marched mesh (water.vs) draws them. The outputs are water.vs's, so the fragment shader is
// water.fs unchanged. The tiles are read through a buffer texture: GL 4.3 promises no storage buffers in the vertex stage.
// C++ twin of the corner rule: WaterHF::CornerAt (src/engine/waterhf.cpp); keep the two in step (scenario
// water/height-surface compares every drawn vertex with it).
//
// Phase 2's corner rule (aroundCorner, edgeOf, riseOf below; drawn with joinRule 1) is ported from miplands, https://github.com/reczkok/miplands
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
uniform int joinRule;        // 1: phase 2's corner rule (aroundCorner; RAYLIBGAME_WATER_HF_JOIN=1, the A/B of #3531); 0: sheetCorner

out vec3 fragPosition;
out vec3 fragNormal;
out vec3 fragTexPos;
out vec3 fragChunkPos;
out float fragDepth;
flat out int fragKind;
out vec4 fragFlow;
out vec3 fragFlowW;
out float fragGen;
uniform float tileShut;      // (#4881) Minimal: this tile is under ground or a roof
out float fragShut;
out float fragHF;            // water.fs's: 0 here (the grid is what the marched mesh's flagged triangles give way to)
out float fragS0;            // water.fs's: 0 here

const int TILE_WORDS = 1032, TILE_CUR = 512, TILE_NBR = 1025; // fluid.cpp kTileWords, kTileCur, kTileNbr
const uint NO_TILE = 0xFFFFFFFFu;
const uint COL_SIMPLE = 1u;       // fluidkernel.h kColSimple
const float BRICK_UNITS = 4080.0; // 16 rows of 255 fill units: a brick's height
// The lower surface is raised through this last share of a cell under the higher column's bed, so a drop opens and closes
// without a jump (miplands HAND_OVER: a quarter cell, 6 cm at our 0.25 m; GUESS for our scale).
const float HAND_OVER = 0.25;

uint word(uint t, int i) { return texelFetch(tiles, int(t) * TILE_WORDS + i).r; }
// Phase 3 (#3452, RAYLIBGAME_WATER_HF_BLEND=1): the surface is drawn as the mix of two snapshots of the records, the world
// as the tiles last wrote it (snapshot 1, the current words) and as it was a tick before (snapshot 0): the previous words
// of a tile written in this tick, the current ones of a tile not written (nothing changed there since). A corner is worked
// out in each and the two heights mixed by blendAlpha, so every column round a corner still sees one height.
const int TILE_TICK = 1024;
uniform int blendOn;      // 0: the current snapshot only
uniform int tickNow;      // the tick whose writes snapshot 0 holds the previous words of (Fluid::SurfaceBlend)
uniform float blendAlpha; // 0: snapshot 0, 1: snapshot 1
bool previous = false;    // the snapshot being read
// The first word of tile t's records of the snapshot being read.
int recAt(uint t) { return (previous && word(t, TILE_TICK) == uint(tickNow)) ? 0 : TILE_CUR; }
uint rec(uint t, int c) { return word(t, recAt(t) + 2 * c); }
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
// along the brick's +x, +y), its kind; is: what stands there.
const int IS_DRY = 0;    // no water in any tile looked at (or no tile: a brick takes one only with a simple column)
const int IS_SIMPLE = 1; // a height-surface column
const int IS_FILM = 2;   // a film too thin to draw (class none with a run): its bed and surface are known, nothing is drawn for it
const int IS_OTHER = 3;  // water the marched mesh draws (complex, generated), or a run whose surface no tile here holds
struct Col { int is; float bed; float top; vec2 flow; uint kind; };

Col colOf(uint t, int c, float lift, int is) {
    uint r = rec(t, c);
    float bed = float((r >> 12) & 0xFFFu);
    if (((r >> 29) & 1u) != 0u) {
        // The run goes on into the brick below: its bed is that tile's, or (no tile there: a brick takes one only with a
        // simple column of its own) taken as a whole brick down, so every lower surface beside it reaches it.
        uint td = stepTile(t, 4);
        uint rd = td != NO_TILE ? rec(td, c) : 0u;
        bed = rd != 0u ? float((rd >> 12) & 0xFFFu) - BRICK_UNITS : -BRICK_UNITS;
    }
    uint f = word(t, recAt(t) + 2 * c + 1);
    vec2 cm = vec2(float(int(f << 16) >> 16), float(int(f) >> 16)); // int16 east, north: cm/s
    float m = cellSize / 255.0;
    return Col(is, (bed + lift) * m, (float(r & 0xFFFu) + lift) * m, cm * 0.01, (r >> 24) & 7u);
}

// A record of class none that still holds a run whose surface is in its own brick: a film under the drawing threshold.
bool filmRecord(uint r) { return r != 0u && ((r >> 27) & 3u) == 0u && ((r >> 30) & 1u) == 0u; }

// The column at brick-local (x, y) of this draw's tile, x and y in -1..16: in the tile beside when outside 0..15; and
// where that tile holds no simple column there (dry, a film, or the run's surface is in the brick above), in the tile
// over it, then (unless the run goes up) the one under it: a stream on a slope changes brick layer. A simple column
// first; else a film in the same three tiles; else other water, or dry.
Col columnAt(int x, int y) {
    int dx = x < 0 ? -1 : (x > 15 ? 1 : 0), dy = y < 0 ? -1 : (y > 15 ? 1 : 0);
    int c = (x - 16 * dx) + 16 * (y - 16 * dy);
    uint base = uint(tile);
    uint t0 = lateral(base, dx, dy);
    uint r = t0 != NO_TILE ? rec(t0, c) : 0u;
    uint cls = (r >> 27) & 3u;
    if (cls == COL_SIMPLE) return colOf(t0, c, 0.0, IS_SIMPLE);
    if (cls != 0u) return Col(IS_OTHER, 0.0, 0.0, vec2(0.0), 0u);
    uint tu = tileAt(base, dx, dy, 1), td = NO_TILE;
    uint ru = tu != NO_TILE ? rec(tu, c) : 0u, rd = 0u;
    if (((ru >> 27) & 3u) == COL_SIMPLE) return colOf(tu, c, BRICK_UNITS, IS_SIMPLE);
    if (((r >> 30) & 1u) == 0u) {
        td = tileAt(base, dx, dy, -1);
        rd = td != NO_TILE ? rec(td, c) : 0u;
        if (((rd >> 27) & 3u) == COL_SIMPLE) return colOf(td, c, -BRICK_UNITS, IS_SIMPLE);
    }
    if (filmRecord(r)) return colOf(t0, c, 0.0, IS_FILM);
    if (filmRecord(ru)) return colOf(tu, c, BRICK_UNITS, IS_FILM);
    if (filmRecord(rd)) return colOf(td, c, -BRICK_UNITS, IS_FILM);
    return Col((r | ru | rd) != 0u ? IS_OTHER : IS_DRY, 0.0, 0.0, vec2(0.0), 0u);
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
        if (c.is != IS_SIMPLE || c.kind != own.kind) continue;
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

// The sheet rule (#3531; ours, not miplands'): the corner (cx, cy) as EVERY column round it sees it, so adjacent quads
// never part. The join rule above fits a world of voxel columns, where a lower surface under a higher bed is a fall; our
// bed is a continuous terrain sampled per column, and on a slope, a shore or a pour it steps from column to column by
// more than the water is deep. So:
//   - the corner is the mean of the simple surfaces round it: on a slope that is the mean bed plus the mean depth (the
//     sheet follows the ground), on a pool the level;
//   - a real drop (the lower surface DROP_FROM..DROP_FULL cells under the higher bed: steeper than a slope holds a
//     sheet) takes the corner to the lip, the highest surface, for both sides: the upper water stays level to its edge
//     and the lower column's quad is the ramp that closes the drop, one cell wide;
//   - a film beside the sheet (too thin to be drawn itself) counts with its own surface, so the sheet runs down onto it;
//   - at a dry column a shallow sheet's depth goes to nothing (the bed is taken to run on level: a dry column's ground is
//     not in the record), so it meets the ground instead of ending in a step; deep water at a bank stays level.
const float DROP_FROM = 1.0, DROP_FULL = 2.0;    // cells (GUESS): a 45 degree bed is still a slope, twice that a drop
const float TAPER_FROM = 0.25, TAPER_FULL = 0.5; // cells of depth (GUESS): under 6 cm the edge tapers fully, over 12 cm not at all
void sheetCorner(int cx, int cy, Col own, out float top, out vec2 slope, out float deep, out vec2 flow) {
    Col cols[4];
    float count = 0.0, sumTop = 0.0, sumDeep = 0.0, lip = -1e9;
    vec2 sumFlow = vec2(0.0);
    for (int n = 0; n < 4; ++n) {
        Col c = columnAt(cx - (n & 1), cy - (n >> 1));
        if (c.is != IS_DRY && c.is != IS_OTHER && c.kind != own.kind) c.is = IS_OTHER; // another fluid: its own surface
        cols[n] = c;
        if (c.is != IS_SIMPLE) continue;
        count += 1.0; sumTop += c.top; sumDeep += c.top - c.bed; sumFlow += c.flow;
        lip = max(lip, c.top);
    }
    float drop = 0.0;
    for (int n = 1; n < 4; ++n)
        for (int m = 0; m < n; ++m) {
            if (cols[n].is != IS_SIMPLE || cols[m].is != IS_SIMPLE) continue;
            float under = cols[n].top >= cols[m].top ? cols[n].bed - cols[m].top : cols[m].bed - cols[n].top;
            drop = max(drop, smoothstep(DROP_FROM * cellSize, DROP_FULL * cellSize, under));
        }
    if (count < 0.5) { top = -1e9; slope = vec2(0.0); deep = 0.0; flow = vec2(0.0); return; } // only in the previous snapshot: no water round the corner then
    float level = mix(sumTop / count, lip, drop); // count >= 1 in the current snapshot: own is one of the four
    float meanDeep = sumDeep / count;
    float ground = level - meanDeep;
    float taper = 1.0 - smoothstep(TAPER_FROM * cellSize, TAPER_FULL * cellSize, meanDeep);
    // What each column that is not simple gives the corner: a height and a weight.
    vec4 heights = vec4(level), weights = vec4(0.0);
    float sumH = level * count, sumW = count;
    for (int n = 0; n < 4; ++n) {
        if (cols[n].is == IS_FILM) {
            heights[n] = cols[n].top;
            weights[n] = 1.0 - smoothstep(DROP_FROM * cellSize, DROP_FULL * cellSize, abs(cols[n].top - level));
            sumDeep += (cols[n].top - cols[n].bed) * weights[n];
        } else if (cols[n].is == IS_DRY) {
            heights[n] = ground;
            weights[n] = taper;
        } else continue;
        sumH += heights[n] * weights[n];
        sumW += weights[n];
    }
    top = sumH / sumW;
    vec4 hs; // the heights the slope is taken from: a column that gives nothing counts as the corner itself (level)
    for (int n = 0; n < 4; ++n) hs[n] = cols[n].is == IS_SIMPLE ? cols[n].top : mix(top, heights[n], weights[n]);
    slope = vec2(hs.x + hs.z - hs.y - hs.w, hs.x + hs.y - hs.z - hs.w) * 0.5;
    deep = sumDeep / sumW;
    flow = sumFlow / count;
}

void main()
{
    fragShut = tileShut;
    int col = int(vertexPosition.z + 0.5);
    int x = col & 15, y = col >> 4;
    uint r = rec(uint(tile), col); // the current snapshot: what is drawn is what the tiles last held
    fragGen = 0.0;
    fragHF = 0.0;
    fragS0 = 0.0;
    if (((r >> 27) & 3u) != COL_SIMPLE) {
        // Not a height-surface column: its six vertices fall on one point outside the view.
        fragPosition = vec3(0.0); fragNormal = vec3(0.0, 1.0, 0.0); fragTexPos = vec3(0.0); fragChunkPos = vec3(0.0);
        fragDepth = 0.0; fragKind = 0; fragFlow = vec4(0.0); fragFlowW = vec3(0.0);
        gl_Position = vec4(2.0, 2.0, 2.0, 1.0);
        return;
    }
    Col own = colOf(uint(tile), col, 0.0, IS_SIMPLE);
    int cx = x + int(vertexPosition.x + 0.5), cy = y + int(vertexPosition.y + 0.5);
    float top, deep;
    vec2 slope, flow;
    if (joinRule != 0) aroundCorner(cx, cy, own, top, slope, deep, flow);
    else sheetCorner(cx, cy, own, top, slope, deep, flow);
    if (blendOn != 0 && blendAlpha < 1.0) {
        // The same corner a tick earlier, mixed in: where no water was round it then, the corner is drawn as it is now.
        previous = true;
        float topP = -1e9, deepP = 0.0;
        vec2 slopeP = vec2(0.0), flowP = vec2(0.0);
        if (joinRule != 0) {
            uint rp = rec(uint(tile), col); // aroundCorner compares with the column's own bed and surface: its previous ones
            if (((rp >> 27) & 3u) == COL_SIMPLE) aroundCorner(cx, cy, colOf(uint(tile), col, 0.0, IS_SIMPLE), topP, slopeP, deepP, flowP);
        } else sheetCorner(cx, cy, own, topP, slopeP, deepP, flowP);
        previous = false;
        if (topP > -1e8) {
            top = mix(topP, top, blendAlpha); slope = mix(slopeP, slope, blendAlpha);
            deep = mix(deepP, deep, blendAlpha); flow = mix(flowP, flow, blendAlpha);
        }
    }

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
