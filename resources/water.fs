#version 330

// Sea surface: translucent deep blue, reflecting the sky at grazing angles (Fresnel), small ripples,
// a sun glint, the planet's own shadow at night, and the same distance fog as the terrain.
in vec3 fragPosition;
in vec3 fragNormal;
in vec3 fragTexPos;
in vec3 fragChunkPos;
in float fragDepth;            // depth to the sea floor (m); generated water: signed, negative where the floor is above (#423)
flat in int fragKind;          // fluid kind (fluids.txt; 0 water)
in vec4 fragFlow;              // the current (#361): xyz direction (body-aligned), w speed m/s (0: still water)
in vec3 fragFlowW;             // its direction in world (render) space, as fragNormal
in float fragGen;              // (#1164) 1: undisturbed generated water (sea, lake): its shores foam
in float fragShut;         // (#4881) 1: under ground or a roof
in float fragHF;               // (#3453) 1: the top surface of a column the height surface draws (a vertex flag, water.vs)
in float fragS0;               // (#6340) 1: S0's surface
uniform int hfMode;            // (#3453) 0: all of it; 1: not the flagged surface (the grid draws it, first claim wins); 2: only that (the pass for pixels nothing claimed)

uniform vec3 viewPos;
uniform vec3 sunDir;           // towards the sun
uniform vec3 skyColor;         // linear horizon sky colour (dark at night)
uniform vec3 chunkClipMax;     // chunk-local overlap clip (as for terrain)
uniform vec4 sunOccluder;      // planet: centre + radius blocking the sun (w = 0: none)
uniform vec3 fogColor;         // linear
uniform float fogDensity;
uniform float time;
uniform vec4 fluidColors[8];   // per kind (Fluid::BindKindUniforms): sRGB colour, opacity (a > 0: not water)
uniform float fluidGlows[8];   // per kind: emissive strength (lava)
uniform int fluidDebug;         // #695: 1 = water coloured by its speed, stripes running along the current

#include "shadow.glsl"
#include "skyphys_haze.glsl" // #142: the physical haze colour (off by default)

out vec4 finalColor;

// (#5756) The S0 spot draws its own water (s0surface.cpp): the old surface over its box is left out. s0Hide is
// 0 (the default) unless s0world::DrawOn draws it, and for S0's own draw.
uniform int s0Hide;
uniform vec3 s0Anchor;           // render space: the point of the floor's sphere straight up the box's frame
uniform vec3 s0East, s0North, s0Up; // render space to body metres along the box's axes
uniform vec4 s0Frame;            // x: planet radius in columns, y: the floor's radius (m), zw: columns east, north
uniform float s0Top;             // the box's height (m)
uniform vec2 s0Origin;           // the box's column (0, 0) corner, columns east and north of s0Anchor
uniform sampler2D s0Floor;       // a texel per column: old water lower than this (m over the box's floor) stays, 1e9 past the box
// p in the box's columns (c) and its height over the floor's sphere (h); false: the far side of the planet.
bool s0Column(vec3 p, out vec2 c, out float h) {
    vec3 d = p - s0Anchor;
    h = dot(d, s0Up);
    vec2 q = vec2(dot(d, s0East), dot(d, s0North));
    float a = s0Frame.y + h;
    if (a <= 0.0) return false; // the far side of the planet
    c = q / a * s0Frame.x - s0Origin; // the box's columns, as s0surface::Local backwards
    // (#5985) A box off the middle of its frame: h falls away from the height over the sphere (8 m at 1 km). The spot's,
    // centred, keeps the plane's height (under 7 cm off at its corners).
    if (s0Origin != -0.5 * s0Frame.zw) h += dot(q, q) / (length(vec3(q, a)) + a);
    return true;
}
bool s0Covered(vec3 p) {
    vec2 c;
    float h;
    if (!s0Column(p, c, h) || h > s0Top + 1.0) return false;
    if (any(lessThan(c, vec2(0.0))) || any(greaterThanEqual(c, s0Frame.zw))) return false;
    return h >= texelFetch(s0Floor, ivec2(c), 0).r;
}

// (#6196) The old water's flow is a gentle taper (1 m/s mid-channel at most), S0's is its solver's (2 m/s and more on the
// same river): the ripples stopped at a straight line on the box's edge. So near the edge the current takes the speed S0
// has there, fading back over kEdgeOut metres outside; inside, it takes it too, where the solver slows towards the edge:
// from kEdgeInStart metres in, in full from kEdgeInFull. s0Edge: a texel per column along each side; rows 0..3 (west, east,
// south, north) the speed, rows 4..7 its weight, feathering out along the side past the columns that have water (a river
// crossing at an angle is beside them further out). Near a corner the two sides blend over kCorner metres.
// Only the speed, and only for drawing: the direction stays the water's own. A column is a metre.
uniform int s0Blend;
uniform sampler2D s0Edge;
const float kEdgeOut = 50.0, kEdgeInFull = 10.0, kEdgeInStart = 16.0, kCorner = 8.0;
vec2 s0Side(int side, vec2 c) { // x: speed, y: weight
    float n = side < 2 ? s0Frame.w : s0Frame.z;
    float along = clamp((side < 2 ? c.y : c.x) - 0.5, 0.0, n - 1.0);
    int i = int(along), j = int(min(along + 1.0, n - 1.0));
    vec2 a = vec2(texelFetch(s0Edge, ivec2(i, side), 0).r, texelFetch(s0Edge, ivec2(i, side + 4), 0).r);
    vec2 b = vec2(texelFetch(s0Edge, ivec2(j, side), 0).r, texelFetch(s0Edge, ivec2(j, side + 4), 0).r);
    return mix(a, b, fract(along));
}
float s0EdgeSpeed(vec3 p, float speed) {
    vec2 c;
    float h;
    if (!s0Column(p, c, h) || h > s0Top + 1.0) return speed;
    vec4 beyond = vec4(-c.x, c.x - s0Frame.z, -c.y, c.y - s0Frame.w); // metres past each side, negative inside
    float bx = max(beyond.x, beyond.y), by = max(beyond.z, beyond.w), d = max(bx, by);
    float weight = d > 0.0 ? 1.0 - smoothstep(0.0, kEdgeOut, length(max(vec2(bx, by), vec2(0.0))))
                           : smoothstep(-kEdgeInStart, -kEdgeInFull, d);
    if (weight <= 0.0) return speed;
    // A cave's water under the box's ground keeps its own (a column with no floor, 1e9, and the outside cannot be told).
    if (d < 0.0) {
        float low = texelFetch(s0Floor, ivec2(c), 0).r;
        if (low < 1e8 && h < low) return speed;
    }
    vec2 x = s0Side(c.x < 0.5 * s0Frame.z ? 0 : 1, c), y = s0Side(c.y < 0.5 * s0Frame.w ? 2 : 3, c);
    return mix(mix(speed, x.x, weight * x.y), mix(speed, y.x, weight * y.y), smoothstep(-kCorner, kCorner, by - bx));
}

// (#4176) Where S0's window stands in for the old water (s0world::Cover): plain water over those columns is not drawn.
// s0Win is 0 (the default) unless something draws the window and it is live.
uniform int s0Win;
uniform vec3 s0WinCentre;                    // render space: the body's centre
uniform vec3 s0WinUp, s0WinEast, s0WinNorth; // the region's tangent frame, render space
uniform vec4 s0WinFrame;                     // x: planet radius (m), y: floor radius (m), z: layers (m)
uniform vec4 s0WinRect;                      // x0, y0, x1, y1: metres east and north of the region's anchor
bool s0WinCovers(vec3 p) {
    vec3 d = p - s0WinCentre;
    float along = dot(d, s0WinUp);
    if (along <= 0.0) return false;
    float h = length(d) - s0WinFrame.y;
    if (h < 0.0 || h >= s0WinFrame.z) return false;
    vec2 c = vec2(dot(d, s0WinEast), dot(d, s0WinNorth)) / along * s0WinFrame.x;
    return all(greaterThanEqual(c, s0WinRect.xy)) && all(lessThan(c, s0WinRect.zw));
}

// (#6036, "look C", the user's pick of 2026-12-24) No sky wash on deeper water, the bed refracted and absorbed per channel,
// ripples that last farther, stronger small waves. No foam of its own: the foam is today's. On all water (#6036); false: on S0's surface
// only, the old water as before (foam v6 there is its own rule). This is the one switch.
const bool kLookOldWater = true;
bool lookC; // this fragment has it (set in main; water only, not oil or lava)

// Value noise on a 0.5 m lattice that repeats every 20 m (40 cells), like the ripples: fragTexPos wraps per chunk.
float latticeHash(ivec3 c)
{
    c = ((c % 40) + 40) % 40;
    uint h = uint(c.x) * 73856093u ^ uint(c.y) * 19349663u ^ uint(c.z) * 83492791u;
    h = (h ^ (h >> 13u)) * 1274126177u;
    return float((h ^ (h >> 16u)) & 0xFFFFu) / 65535.0;
}
float valueNoise(vec3 p)
{
    p *= 2.0;
    ivec3 i = ivec3(floor(p));
    vec3 f = fract(p);
    f = f * f * (3.0 - 2.0 * f);
    float x00 = mix(latticeHash(i), latticeHash(i + ivec3(1, 0, 0)), f.x), x10 = mix(latticeHash(i + ivec3(0, 1, 0)), latticeHash(i + ivec3(1, 1, 0)), f.x);
    float x01 = mix(latticeHash(i + ivec3(0, 0, 1)), latticeHash(i + ivec3(1, 0, 1)), f.x), x11 = mix(latticeHash(i + ivec3(0, 1, 1)), latticeHash(i + ivec3(1, 1, 1)), f.x);
    return mix(mix(x00, x10, f.y), mix(x01, x11, f.y), f.z);
}
// Streaks along the current: the noise averaged over a 1 m line along it (long along the flow, narrow across), plus
// one finer sample for detail. 4 lookups (8 was 0.26 ms more on the water pass with a screen of moving water).
float streaks(vec3 q, vec3 fd)
{
    float s = valueNoise(q - fd * 0.5) + valueNoise(q) + valueNoise(q + fd * 0.5);
    return (s + 0.5 * valueNoise(q * 2.0)) / 3.5;
}

// (#1164 part 3) Screen-space reflections: the opaque scene resolved before the water (colour, reverse-Z depth) and this
// view's matrix (scene.cpp). The reflected ray is marched in growing steps; where it passes just behind the scene's depth
// it takes that colour (faded toward the screen's edges and along the ray), else the physical sky (SkyPhysToward).
uniform int ssrOn;
uniform sampler2D ssrColor;
uniform sampler2D ssrDepth;
uniform vec2 ssrSize;
uniform mat4 ssrViewProj;
vec4 ssrTrace(vec3 origin, vec3 dir) {
    float stepLen = 0.6;
    vec3 pos = origin + dir * 0.3;
    for (int i = 0; i < 28; ++i) {
        pos += dir * stepLen;
        stepLen *= 1.15;
        vec4 clip = ssrViewProj * vec4(pos, 1.0);
        if (clip.w <= 0.05) break;
        vec3 ndc = clip.xyz / clip.w;
        vec2 uv = ndc.xy * 0.5 + 0.5;
        if (any(lessThan(uv, vec2(0.0))) || any(greaterThan(uv, vec2(1.0)))) break;
        float dS = texture(ssrDepth, uv).r;
        if (dS <= 0.0) continue;                                   // nothing drawn there (reverse-Z: far = 0)
        float wS = ndc.z * clip.w / dS;                            // the scene's view distance there (depth = near / w)
        float behind = clip.w - wS;
        if (behind > 0.0 && behind < max(1.0, 2.0 * stepLen)) {
            vec3 c = pow(max(texture(ssrColor, uv).rgb, vec3(0.0)), vec3(2.2)); // display-encoded -> linear
            vec2 e = min(uv, 1.0 - uv);
            return vec4(c, smoothstep(0.0, 0.08, min(e.x, e.y)) * (1.0 - float(i) / 28.0));
        }
    }
    return vec4(0.0);
}

// (#3446) How much water lies along the view ray behind this fragment: the opaque scene's depth (the copy above) minus the
// water's own, both as view distance along the camera's forward axis (reverse-Z: depth = near / w), scaled to the ray's length.
// -1: unknown (no copy); 1e4: nothing drawn behind (sky). The copy may be multisampled-resolved or at another size than the
// window: only the uv from ssrViewProj is used, never the window's pixel coordinates.
uniform int thickOn;           // 1: opacity and tint follow the thickness; 0: the old shading (RAYLIBGAME_WATER_THICKNESS=0)
uniform int filmDrape; // 1: the edge fade widens to the thickness one pixel spans (RAYLIBGAME_WATER_FILM_DRAPE=1, #3420)
uniform int causticsOn; // (#411) 1: animated Voronoi caustics on the bed through clear shallow water; 0: none (RAYLIBGAME_WATER_CAUSTICS=1 opts in; default off)
float rayThickness(float dist) {
    if (ssrOn == 0) return -1.0;
    vec4 clip = ssrViewProj * vec4(fragPosition, 1.0);
    if (clip.w <= 0.05) return -1.0;
    vec3 ndc = clip.xyz / clip.w;
    vec2 uv = ndc.xy * 0.5 + 0.5;
    if (any(lessThan(uv, vec2(0.0))) || any(greaterThan(uv, vec2(1.0)))) return -1.0;
    float dS = texture(ssrDepth, uv).r;
    if (dS <= 0.0) return 1e4;
    float wS = ndc.z * clip.w / dS;
    return max(wS - clip.w, 0.0) * dist / clip.w;
}
const float kFilmThin = 0.06;      // GUESS (#3446) m: under this the water is a film: smooth normal, no carried pattern, no flow foam
// (#3446, user 2026-12-10: visibility floor) Thin water must still show. Only the last centimetre fades to nothing at the edge;
// every wet pixel keeps a floor of opacity, a floor of sky reflection and darkens the ground under it.
const float kEdgeFade = 0.012;     // GUESS m: opacity reaches its full share at this thickness (the film's soft edge)
const float kWetAlpha = 0.6;       // GUESS: least opacity of a wet pixel seen from above (the tint over the bed darkens it)
const float kWetFresnel = 0.12;    // GUESS: least share of the sky reflection on a wet pixel (a still surface from above is 2%)

// (#1164) Small waves: value noise on a 2D plane of the body-aligned position, periodic with the 20 m wrap (so chunks meet
// without a seam), two octaves drifting at different speeds and directions. A height in metres.
uint iHash(uvec2 c) {
    uint h = c.x * 73856093u ^ c.y * 19349663u;
    h = (h ^ (h >> 13u)) * 1274126177u;
    return h ^ (h >> 16u);
}
float wHash(vec2 c) {
    if (lookC) return float(iHash(uvec2(ivec2(c))) & 0xFFFFu) / 65535.0; // (#6038)
    return fract(sin(dot(c, vec2(127.1, 311.7))) * 43758.5453);
}
float wNoise(vec2 uv, float per) {
    vec2 i = floor(uv), f = fract(uv);
    f = f * f * (3.0 - 2.0 * f);
    vec2 i0 = mod(i, per), i1 = mod(i + 1.0, per);
    return mix(mix(wHash(i0), wHash(vec2(i1.x, i0.y)), f.x), mix(wHash(vec2(i0.x, i1.y)), wHash(i1), f.x), f.y);
}
float waveHeight(vec3 p, vec3 nb, float t, float amp, float fineFade, float swell) {
    vec3 an = abs(nb);
    vec2 uv = an.x > an.y && an.x > an.z ? p.yz : (an.y > an.z ? p.zx : p.xy);
    // 1.25 m and 0.5 m features (16 and 40 cells across the 20 m wrap), ~2.5 cm and ~1 cm high (look C: below).
    float a = wNoise(uv * 0.8 + vec2(t * 0.35, t * 0.21), 16.0);
    float b = wNoise(uv * 2.0 + vec2(-t * 0.6, t * 0.45) + 17.0, 40.0);
    if (!lookC) return 0.025 * a + 0.01 * b;
    // (#6036; all amounts GUESS) higher, plus 0.22 m wind ripples; amp: by the kind of water
    float c = wNoise(uv * 4.5 + vec2(t * 1.1, t * 0.8) + 5.0, 90.0);
    // ~3 m swell (7 cells across the wrap) for the mid-distance, where the finer waves shrink to a few pixels
    float d = wNoise(uv * 0.35 + vec2(t * 0.17, -t * 0.12) + 3.0, 7.0);
    return (0.04 * a + 0.018 * b + 0.007 * c * fineFade + 0.1 * d * swell) * amp;
}
// (#6036, #3446) Thin water must still show: every wet pixel darkens the ground (kWetBed) and mixes in a share of the
// water's own colour (kWetScatter; both GUESS). The same from a film to deep water, so no rim, and depth only adds to it.
const float kWetBed = 0.85, kWetScatter = 0.2;
// (#6036) What lies under the surface: the opaque copy, looked up where the ripples bend the view ray, absorbed over the
// water it passes; what is absorbed turns into the water's own dark body. false: no copy (then the plain blending).
bool waterUnder(vec3 v, vec3 n, vec3 nFlat, float tintDepth, vec3 scatter, float turbid, out vec3 under) {
    if (ssrOn == 0) return false;
    vec4 clip = ssrViewProj * vec4(fragPosition, 1.0);
    if (clip.w <= 0.05) return false;
    vec2 uv = clip.xy / clip.w * 0.5 + 0.5;
    float ray = rayThickness(length(viewPos - fragPosition));
    if (ray < 0.0) return false;
    float len = clamp(ray, 0.0, 2.5);
    vec3 bend = refract(-v, n, 0.752) - refract(-v, nFlat, 0.752); // a flat surface stays undistorted
    vec4 c2 = ssrViewProj * vec4(fragPosition - v * len + bend * (len + 0.3 * smoothstep(0.0, 0.3, len)) * 1.5, 1.0); // 1.5, 0.3 m: GUESS, more than true; at 4 and 0.6 m a cobbled bed smeared into swirls at eye height
    if (c2.w > 0.05) {
        vec2 uv2 = c2.xy / c2.w * 0.5 + 0.5;
        float d2 = texture(ssrDepth, uv2).r;
        // (only what lies behind the surface: never a rock standing in front of it)
        if (all(greaterThan(uv2, vec2(0.0))) && all(lessThan(uv2, vec2(1.0))) && (d2 <= 0.0 || (c2.z / c2.w) * c2.w / d2 > clip.w)) uv = uv2;
    }
    vec3 bed = pow(max(texture(ssrColor, uv).rgb, vec3(0.0)), vec3(2.2));
    // (#6036) the bed must stay visible in shallow water (user): the slant adds at most 1.2 m (GUESS; it was 3.6 m, and
    // with 2 m of turbidity the dam pool's bed was gone at eye height)
    float path = tintDepth + 0.15 * min(ray, 8.0) + turbid;
    vec3 T = exp(-path * vec3(0.8, 0.33, 0.25));
    under = mix(bed * T * kWetBed + scatter * (1.0 - T), scatter, kWetScatter);
    return true;
}

// (#6036) 0: today's foam (from speed alone). 2, on S0's surface only (fragS0): foam from the power the water loses
// (discharge x head loss), as thin crisp strands on at most half of steep water, and where a fall lands (s0Foam).
uniform int foamRule;
uniform int lookRule; // (#6036) 1: look C; 0: today's water (the Low/Min presets)
uniform sampler2D s0Foam;      // fallfoam::Field: a texel per column of S0's box, 1 where a fall lands, carried and fading
uniform sampler2D s0Fall;      // fallfoam::Field::fallBytes: r at a tall fall's lip, g fresh landing foam, b landing's share
uniform vec2 s0FoamShift;      // columns from the drawn box to the foam field's
const float kFoamEdge = 8.0;   // metres (GUESS, on pictures)
// Thin strands along the flow: 11 noise samples 0.14 m apart along it (they overlap: ~1.4 m long, 0.17 m across).
float strandNoise(vec3 q, vec3 fd) {
    float s = 0.0;
    for (int i = -5; i <= 5; ++i) s += valueNoise((q + fd * (0.14 * float(i))) * 3.0);
    return s / 11.0;
}
uniform int farCalm;           // (#3448) 1: wide glint for sub-pixel ripples, calmer far reflections (RAYLIBGAME_WATER_FAR_HIGHLIGHT=0: off)

// (#411) Caustics: animated Voronoi cell borders on the bed through clear shallow water. Every amount is a
// GUESS (#411): the reviewer's A/B capture (RAYLIBGAME_WATER_CAUSTICS=0 vs 1) tunes them.
const float kCausticCell = 1.5;     // GUESS m: one Voronoi cell on the bed
const float kCausticDepth = 3.0;    // GUESS m: tintDepth over which the caustics fade out
const float kCausticWidth = 0.18;   // GUESS, cell units: the bright line's width around a cell border (F2-F1)
const float kCausticStrength = 0.9; // GUESS: added linear light at full clarity, no fade, no film

// F2-F1 of a 3x3 animated Voronoi at p (cell units): 0 on the cell borders, growing inside the cells.
float causticEdge(vec2 p, float t) {
    vec2 ip = floor(p);
    vec2 fp = p - ip;
    float f1 = 8.0, f2 = 8.0;
    for (int j = -1; j <= 1; j++)
        for (int i = -1; i <= 1; i++) {
            vec2 g = vec2(float(i), float(j));
            vec2 cell = ip + g;
            vec2 o;
            if (lookC) { uint h = iHash(uvec2(ivec2(cell))); o = vec2(float(h & 0xFFFFu), float(h >> 16u)) / 65535.0; }
            else o = fract(sin(vec2(dot(cell, vec2(127.1, 311.7)), dot(cell, vec2(269.5, 183.3))) * 43758.5453));
            o = 0.5 + 0.35 * sin(t * vec2(0.6, 0.83) + 6.2831853 * o);
            vec2 r = g + o - fp;
            float d = dot(r, r);
            if (d < f1) { f2 = f1; f1 = d; } else if (d < f2) { f2 = d; }
        }
    return sqrt(f2) - sqrt(f1);
}

// Linear light to add for the bed's caustics, or vec3(0.0) when a gate hides them. v: the fragment-to-camera
// direction; dist: length(viewPos - fragPosition) in m; tintDepth, clarity, film as in main().
vec3 bedCaustics(vec3 v, float dist, bool below, float tintDepth, float clarity, float film) {
    if (causticsOn == 0 || fragKind != 0 || below || clarity <= 0.0 || film >= 1.0) return vec3(0.0);
    float ray = rayThickness(dist);
    if (ray < 0.0 || sunOccluder.w <= 0.0) return vec3(0.0);
    float fade = clamp(1.0 - tintDepth / kCausticDepth, 0.0, 1.0);
    if (fade <= 0.0) return vec3(0.0);
    vec3 bed = fragPosition - v * ray;
    vec3 up = normalize(bed - sunOccluder.xyz);
    // Tangent frame from the axis up is least aligned with; the flip seam is accepted for #411.
    vec3 a = abs(up);
    vec3 ref = a.x <= a.y && a.x <= a.z ? vec3(1.0, 0.0, 0.0) : (a.y <= a.z ? vec3(0.0, 1.0, 0.0) : vec3(0.0, 0.0, 1.0));
    vec3 t1 = normalize(cross(up, ref));
    vec2 p = vec2(dot(bed, t1), dot(bed, cross(up, t1))) / kCausticCell;
    float line = 1.0 - smoothstep(0.0, kCausticWidth, causticEdge(p, time));
    return vec3(0.85, 1.0, 0.95) * (line * line) * clarity * fade * (1.0 - film) * kCausticStrength;
}

void main()
{
    if (any(greaterThan(fragChunkPos, chunkClipMax))) discard;
    if (hfMode == 1 && fragHF > 0.99) discard; // all three vertices flagged (interpolated 1): a triangle across the seam stays
    if (hfMode == 2 && fragHF < 0.99) discard;
    if (s0Hide != 0 && fragKind == 0 && s0Covered(fragPosition)) discard; // water only: not oil, lava
    if (s0Win != 0 && fragKind == 0 && s0WinCovers(fragPosition)) discard; // (#4176) S0's there
    lookC = fragKind == 0 && lookRule != 0 && (kLookOldWater || fragS0 > 0.5); // (#6036)
    // (#6427) A cellar's water (s0surface.cpp Pack): closed in by rock, which gets no sky or sun light there, so neither
    // does the water. What shows is the lit bed through it and the lit walls it mirrors (SSR).
    float open = fragS0 > 0.5 && fragShut > 0.5 ? 0.0 : 1.0;
    vec3 n = normalize(fragNormal);
    vec3 n0 = n; // (#3448) the surface's own tilt, before the ripples
    // Ripples: a few sine waves on the wrapped body-local position. Their wavelengths divide the
    // 20 m wrap period, so neighbouring chunks line up.
    const float k = 6.2831853 / 20.0;
    vec3 p = fragTexPos;
    float dist = length(viewPos - fragPosition);
    float rippleFade = 1.0 / (1.0 + dist / 60.0); // ripples finer than a pixel far away only alias
    vec3 v = normalize(viewPos - fragPosition);
    bool below = dot(normalize(fragNormal), v) < 0.0;
    // (#3446) The water's thickness: the depth the vertices carry (signed for generated water), and along the view ray behind
    // this pixel from the depth copy. thin: opacity share (0 at no water); film: 1 where it is a film; tintDepth: the depth the
    // colour is graded by (the smaller of the two, so a bed that rises under the surface shows through).
    float thin = 1.0, film = 0.0, wet = 0.0, tintDepth = max(fragDepth, 0.0);
    if (thickOn != 0 && fragKind == 0 && !below) {
        float ray = rayThickness(dist);
        float vd = max(fragDepth, 0.0);
        float thick = ray >= 0.0 ? ray : vd;
        float edgeFade = kEdgeFade;
        if (filmDrape != 0) edgeFade = max(kEdgeFade, max(abs(dFdx(thick)), abs(dFdy(thick)))); // (#3420) widen the fade to the thickness a pixel spans: the cell-quantised edge aliases into teeth otherwise (#635, #1091)
        thin = smoothstep(0.0, edgeFade, thick);
        wet = 1.0;
        tintDepth = ray >= 0.0 ? min(vd, ray) : vd;
        film = 1.0 - smoothstep(0.5 * kFilmThin, kFilmThin, tintDepth);
    }
    // Rivers carry the ripples downstream (#361): two copies of the pattern advected along the current, each
    // restarting every 4 s half a period apart and cross-faded, so a speed that varies across the channel never
    // shears the pattern. Plus crests across the current running downstream, stronger where it is fast.
    vec3 fdir = fragFlow.xyz;
    float gate = smoothstep(0.6, 0.95, length(fdir)); // foam only, never displacement
    float patSpeed = fragFlow.w * (1.0 - film); // ungated pattern speed (foam speed below is gated)
    // Edge blend on the pattern speed too, faded in on the ungated speed: a hard > 0.01 step would jump the
    // blend where the gate closes. Still water (patSpeed 0) stays still.
    if (s0Blend != 0 && fragKind == 0)
        patSpeed = mix(patSpeed, s0EdgeSpeed(fragPosition, patSpeed), smoothstep(0.01, 0.05, patSpeed));
    float foamSpeed = fragFlow.w * gate * (1.0 - film);
    if (s0Blend != 0 && fragKind == 0 && foamSpeed > 0.01) foamSpeed = s0EdgeSpeed(fragPosition, foamSpeed);
    float flowOn = gate * smoothstep(0.01, 0.05, patSpeed); // gate: bump, streak, crest and streak brightness only
    vec3 fd = length(fdir) > 1e-4 ? normalize(fdir) : vec3(0.0);
    float vspeed = min(2.2, 0.3 + 0.8 * sqrt(patSpeed));
    const float T = 4.0;
    float ph0 = fract(time / T), ph1 = fract(time / T + 0.5);
    vec3 p0 = p - fd * vspeed * ph0 * T, p1 = p - fd * vspeed * ph1 * T;
    vec3 b0 = vec3(sin(p0.x * k * 7.0 + time * 1.3) + sin(p0.z * k * 5.0 - time * 1.1), 0.0,
                   sin(p0.z * k * 9.0 + time * 0.9) + sin(p0.y * k * 6.0 + time * 1.7));
    vec3 b1 = vec3(sin(p1.x * k * 7.0 + time * 1.3) + sin(p1.z * k * 5.0 - time * 1.1), 0.0,
                   sin(p1.z * k * 9.0 + time * 0.9) + sin(p1.y * k * 6.0 + time * 1.7));
    vec3 still = vec3(sin(p.x * k * 7.0 + time * 1.3) + sin(p.z * k * 5.0 - time * 1.1), 0.0,
                      sin(p.z * k * 9.0 + time * 0.9) + sin(p.y * k * 6.0 + time * 1.7));
    float w1 = abs(ph0 * 2.0 - 1.0);           // 1 when b0 restarts (ph0 wraps): b1 alone then, mid-cycle
    vec3 bump = mix(still, mix(b0, b1, w1), flowOn) * 0.025;
    // Moving water (#677): streaks long along the current, carried downstream at its speed (the same two cross-faded
    // copies, restarting every 2 s), tilting the normal across and along the flow and, where it runs fast, foam. The
    // strength rises on a log scale (0.05 m/s already shows) so a slow drain reads as moving, not as still water. The
    // tilt is in world space (fragFlowW): the body-aligned direction added to a world normal tilted it the wrong way
    // on a turned body. Projected into the surface, so steps and falls show it too (the mesher points their current
    // down the surface).
    float flowAmt = clamp(log2(1.0 + patSpeed / 0.05) / log2(41.0), 0.0, 1.0) * smoothstep(0.01, 0.05, patSpeed);
    float foam = 0.0, streak = 0.0;
    bool v6 = foamRule == 2 && fragS0 > 0.5; // old water keeps the foam from speed alone, as it was
    vec3 fallAt = vec3(0.0); // fetched once below, and reused by both blocks that need it
    float speedFoam = 0.0;   // the foam from speed alone, which v6 fades into at the box's edge
    if (v6 && fragKind == 0) {
        vec3 d = fragPosition - s0Anchor;
        float hh = dot(d, s0Up);
        vec2 q = vec2(dot(d, s0East), dot(d, s0North));
        fallAt = texture(s0Fall, (q / max(s0Frame.y + hh, 1.0) * s0Frame.x - s0Origin + s0FoamShift) / 256.0).rgb;
    }
    if (foamSpeed > 0.01) {
        vec3 fw = fragFlowW - n * dot(fragFlowW, n);
        fw = dot(fw, fw) > 1e-6 ? normalize(fw) : vec3(0.0);
        vec3 side = cross(n, fw);
        const float TF = 2.0;
        float q0 = fract(time / TF), q1 = fract(time / TF + 0.5);
        float s0 = streaks(p - fd * vspeed * q0 * TF, fd), s1 = streaks(p - fd * vspeed * q1 * TF + vec3(7.31, 3.17, 5.53), fd);
        streak = mix(s0, s1, abs(q0 * 2.0 - 1.0)) - 0.5;       // ~ +-0.25
        // Crests across the current, 1.6 m apart, running downstream: the same two cross-faded copies as the streaks (#3420).
        // One phase of time * vspeed * 4 grew without bound, so tiny speed differences between a triangle's vertices became
        // many crests over time (a resting film drew a stripe mosaic); each copy now restarts every TF, so the phase
        // difference stays under vspeed * TF * 4 rad however long the water has been drawn.
        float c0 = dot(p, fd) * 4.0 - vspeed * q0 * TF * 4.0, c1 = dot(p, fd) * 4.0 - vspeed * q1 * TF * 4.0 + 2.1;
        // (#6638) steepness once, for the crest blend below and the v6 block: 23 to 37 degrees is a falling face.
        vec3 up = sunOccluder.w > 0.0 ? normalize(fragPosition - sunOccluder.xyz) : vec3(0.0, 1.0, 0.0);
        float ny = fragS0 > 0.5 ? max(dot(n0, up), 0.2) : 1.0;
        float face = fragS0 > 0.5 ? smoothstep(0.08, 0.2, 1.0 - ny) : 0.0;
        float crest;
        if (fragS0 > 0.5) {
            // Fixed-direction crests: the phase no longer turns with fd, so a turning current cannot squeeze
            // crests into a line. The current's angle picks two neighbouring directions, cross-faded.
            vec3 d = fragPosition - s0Anchor;
            vec2 cl = vec2(dot(d, s0East), dot(d, s0North));
            vec2 fen = vec2(dot(fragFlowW, s0East), dot(fragFlowW, s0North));
            float ang = atan(fen.y, fen.x); if (ang < 0.0) ang += 6.2831853;
            float sect = ang / 0.7853982; // 45 degrees per sector
            int i = int(floor(sect)); if (i > 7) i = 7;
            float fr = sect - float(i);
            float wa = 1.0 - fr, wb = fr;
            float wn = sqrt(wa * wa + wb * wb); wa /= wn; wb /= wn;
            crest = 0.0;
            for (int j = 0; j < 2; ++j) {
                int di = j == 0 ? i : (i + 1) % 8;
                vec2 dir = vec2(cos(float(di) * 0.7853982), sin(float(di) * 0.7853982));
                float ph = dot(cl, dir) * 4.0 + float(di) * 2.4;
                float ci = mix(cos(ph - vspeed * q0 * TF * 4.0), cos(ph - vspeed * q1 * TF * 4.0 + 2.1), abs(q0 * 2.0 - 1.0));
                crest += (j == 0 ? wa : wb) * ci;
            }
            // (#6638) on a steep face the horizontal phase barely changes down the drop, so blend back to the
            // dot(p, fd) crests that run down the face; under 23 degrees face is 0 and this changes nothing.
            crest = mix(crest, mix(cos(c0), cos(c1), abs(q0 * 2.0 - 1.0)), face);
        } else {
            crest = mix(cos(c0), cos(c1), abs(q0 * 2.0 - 1.0));
        }
        bump += (side * streak * 0.5 + fw * (crest * 0.25 + streak * 0.3)) * (0.03 + 0.07 * flowAmt) * flowOn;
        // (#6036) The power lost per metre of width: discharge (speed x depth) x head loss a metre, the bed friction's
        // (Manning, n 0.035) or, on a surface that falls along the flow, that fall. Thresholds in m^2/s, tuned on pictures.
        float air = 0.0, steepness = 0.0, flatAir = 0.0;
        if (v6) {
            vec3 along = fragFlowW - up * dot(fragFlowW, up);
            along = dot(along, along) > 1e-6 ? normalize(along) : vec3(0.0);
            float fall = max(dot(n0 - up * dot(n0, up), along), 0.0) / ny;
            float h = clamp(fragDepth, 0.1, 4.0);
            float friction = 0.035 * 0.035 * foamSpeed * foamSpeed / pow(h, 1.3333);
            steepness = smoothstep(0.0005, 0.006, 1.0 - ny); // about 2 to 6 degrees
            air = smoothstep(0.03, 0.45, foamSpeed * h * max(friction, fall * steepness));
            flatAir = smoothstep(0.06, 0.8, foamSpeed * h * fall * steepness); // strands: only where much height is lost
        }
        // (#6036) what the field carries here: from falls' landings and from where the water lost height upstream
        float land = 0.0;
        if (v6 && fragKind == 0) {
            vec3 d = fragPosition - s0Anchor;
            float hh = dot(d, s0Up);
            vec2 q = vec2(dot(d, s0East), dot(d, s0North));
            float a = max(s0Frame.y + hh, 1.0);
            vec2 fuv = (q / a * s0Frame.x - s0Origin + s0FoamShift) / 256.0;
            land = texture(s0Foam, fuv).r;
        }
        // Whitewater: from ~1 m/s on the streaks' high parts, at most 60% (falls, >= 3 m/s from the mesher).
        foam = smoothstep(0.04, 0.25, streak + 0.1 * clamp((foamSpeed - 1.0) / 2.0, 0.0, 1.0)) * clamp((foamSpeed - 1.0) / 3.0, 0.0, 0.6);
        speedFoam = foam;
        if (v6) {
            // The noise is most of the pass's cost, so only what can show is sampled (the same picture): cover is at most
            // 1.8 * most (vary in [0,1]); up to a cover of 0.02 there are no strands (thin), far off
            // only the mean is drawn, and on a falling face only the soft white.
            float soft = clamp(length(fwidth(p)) * 0.5, 0.004, 0.2), far = smoothstep(0.06, 0.16, soft);
            float most = max(0.2 * flatAir, 0.26 * min(land / 0.35, 1.0)) * (1.0 - film);
            most *= 1.0 - smoothstep(0.02, 0.15, fallAt.b); // a tall fall's foam is drawn below, short-lived
            bool none = face == 0.0 && (1.8 * most < 0.002 || (1.8 * most <= 0.02 && far == 0.0));
            foam = 0.0;
            if (!none && face < 1.0) {
                vec3 t0 = p - fd * vspeed * q0 * TF, t1 = p - fd * vspeed * q1 * TF + vec3(3.7, 1.9, 8.3);
                float mx = abs(q0 * 2.0 - 1.0);
                // most at the drop, thinner downstream as the carried field fades; widths and lengths vary with a slow noise
                float vary = mix(valueNoise(t0 * 0.9), valueNoise(t1 * 0.9), mx);
                float cover = most * clamp((vary - 0.15) * 2.6, 0.0, 1.8);
                if (cover >= 0.002) {
                    // a sparse cover leaves only the noise's peaks, hard white ovals like plates: sparse strands fade out at
                    // every speed, and on slow water (under ~2 m/s) the edge stays soft at any cover
                    float thin = 1.0 - smoothstep(0.02, 0.14, cover);
                    float strand = 0.0;
                    if (thin < 1.0 && far < 1.0) {
                        // the cross-fade narrows the noise's spread: widened back, so the cover does not pulse
                        float sn = 0.501 + (mix(strandNoise(t0, fd), strandNoise(t1, fd), mx) - 0.501) / sqrt(mx * mx + (1.0 - mx) * (1.0 - mx));
                        float edge = 0.501 + 0.04 * log((1.0 - cover) / max(cover, 1e-4)); // the noise's quantile
                        float wide = max(soft, 0.07 * max(1.0 - smoothstep(2.0, 2.8, foamSpeed), thin));
                        strand = smoothstep(edge - wide, edge + wide, sn) * (1.0 - thin);
                    }
                    foam = mix(strand, cover, far) * 0.85; // far: the mean
                }
            }
            if (!none) {
                // a falling face takes the soft white of the energy rule instead: strands there read as a net
                // the lip has lost no height yet: no strands, and soft white only where it already hangs steeply
                float lip = smoothstep(0.0, 0.45, fallAt.r);
                foam = mix(foam * (1.0 - lip), smoothstep(0.04, 0.25, streak + 0.1 * air) * 0.6 * air * (1.0 - lip * (1.0 - smoothstep(0.6, 1.0, face))), face);
            }
        }
    }
    bump *= rippleFade * (1.0 - film);
    n = normalize(n + bump - n * dot(bump, n));
    // (#1164) Surface detail: the waves' height turned into a tilt by its screen-space gradient (the surface gradient: no
    // body-to-world matrix needed), out to ~80 m (look C: ~160 m); none on a 20 m wrap seam (fragTexPos jumps there) or for other fluids.
    vec3 dpx = dFdx(p), dpy = dFdy(p);
    float waveFade = fragKind == 0 && max(dot(dpx, dpx), dot(dpy, dpy)) < 1.0 ? (1.0 - (lookC ? smoothstep(70.0, 160.0, dist) : smoothstep(40.0, 80.0, dist))) * (1.0 - film) : 0.0;
    if (waveFade > 0.0) {
        vec3 nb = normalize(cross(dpx, dpy));
        float amp = (fragGen > 0.5 ? 1.25 : 0.75) + 0.8 * flowAmt; // (#6036) open water / pond / flowing
        float fineFade = 1.0 - smoothstep(10.0, 30.0, dist);
        float swell = smoothstep(6.0, 25.0, dist);
        float h1 = waveHeight(p, nb, time, 1.0, fineFade, swell);
        float ampEff = lookC ? amp : 1.0;
        vec3 dwx = dFdx(fragPosition), dwy = dFdy(fragPosition);
        vec3 r1 = cross(dwy, n), r2 = cross(n, dwx);
        float det = dot(dwx, r1);
        // amp/waveFade stay outside the derivative: unit-amplitude wave derivatives, scaled after differentiating.
        if (abs(det) > 1e-10) n = normalize(n - sign(det) * (ampEff * waveFade * (dFdx(h1) * r1 + dFdy(h1) * r2)) / abs(det));
    }

    float nv = abs(dot(n, v));                                    // also seen from below
    float fresnel = 0.02 + 0.98 * pow(1.0 - nv, 5.0);

    float sunVis = 1.0;
    if (sunOccluder.w > 0.0) {
        vec3 oc = fragPosition - sunOccluder.xyz;
        float b = dot(oc, sunDir), c = dot(oc, oc) - sunOccluder.w * sunOccluder.w;
        // Soft-edged: a penumbra 4% of the body's radius, widening behind it (a hard edge looked cut out).
        if (b < 0.0) sunVis *= smoothstep(sunOccluder.w - max(sunOccluder.w * 0.04, -b * 0.03), sunOccluder.w + max(sunOccluder.w * 0.04, -b * 0.03), sqrt(max(c + sunOccluder.w * sunOccluder.w - b * b, 0.0)));
    }
    sunVis *= open * sunShadowSimple(fragPosition, 1) * sunGate(1.0 - fragShut, 0.0, 1.0); // terrain, trees and builds shade the surface; (#4881) Minimal
    float light = sunVis * max(dot(n, sunDir), 0.0);
    // (#1164) Deeper, richer water (it read as a pale blue see-through liquid): a dark blue-green body that light enters
    // from above (the sky's share always, the sun's where it shines), clear green-teal only in the first metre or two, and
    // the physical sky reflected along the actual reflected ray (the LUT the haze uses), not the flat horizon colour.
    float body = (0.25 + 0.75 * light) * open;
    vec3 deep = vec3(0.004, 0.026, 0.05) * body;
    vec3 shallow = vec3(0.02, 0.12, 0.11) * body;
    // (#1164 part 2) Absorbed per channel over the depth (red first, then green): shallows teal-green, a metre or two
    // blue-green, deeper water the dark body; the clarity (how much the bed shows, the alpha) follows the light left.
    vec3 Tr = exp(-tintDepth * vec3(0.7, 0.28, 0.2));
    float clarity = dot(Tr, vec3(0.2, 0.5, 0.3));
    // (#3448) Far, the ripples are finer than a pixel (more so at grazing angles, where a pixel spans metres of water), so a
    // reflection along each one's own normal only shimmers: the reflection (sky and SSR) takes the calmer normal from 15 m,
    // all of it from 60 m (look C: from 60 m, all of it from 220 m) (GUESS). The tilt of the surface itself (the mesh normal n0) stays.
    // RAYLIBGAME_WATER_FAR_HIGHLIGHT=0: the rippled normal everywhere and the fixed glint, as before (A/B).
    vec3 nRefl = farCalm != 0 ? normalize(mix(n, n0, lookC ? smoothstep(60.0, 220.0, dist) : smoothstep(15.0, 60.0, dist))) : n;
    vec3 rdir = reflect(-v, nRefl);
    vec3 refl = SkyPhysToward(rdir, skyColor) * open;
    if (ssrOn != 0 && fragKind == 0 && dot(normalize(fragNormal), v) > 0.0 && dist < 400.0) { // (#1164 part 3) from above, water only
        vec4 hit = ssrTrace(fragPosition, rdir);
        refl = mix(refl, hit.rgb, hit.a);
    }
    vec3 color = mix(mix(deep, shallow, Tr), refl, max(fresnel, kWetFresnel * wet)); // (#3446) wet: the reflection never falls under its floor
    // (#411) Caustics on the bed through clear shallow water: additive linear light, before the foam.
    color += bedCaustics(v, dist, below, tintDepth, clarity, film) * open;
    vec3 h = normalize(sunDir + v);
    // (#3448) The sun's glint is a lobe of exponent 800 (normals spread ~1/sqrt(800) = 2 degrees). Normals that change by
    // more than that across one pixel (ripples smaller than it) add their spread: the exponents combine as 1/s' = 1/s + variance,
    // and the peak falls with (s' + 2) / (s + 2), so far or grazing water gets a wide dim highlight instead of sparkle. Near
    // water, whose normal hardly changes across a pixel, keeps the exponent 800.
    float glintExp = 800.0, glintPeak = 1.0;
    if (farCalm != 0) {
        vec3 dnx = dFdx(n), dny = dFdy(n);
        float spread = min(0.5 * (dot(dnx, dnx) + dot(dny, dny)), 0.3);
        glintExp = 1.0 / (1.0 / 800.0 + spread);
        glintPeak = (glintExp + 2.0) / 802.0;
    }
    // (#6340) S0's water fades in with its drawn depth, glint and opacity: nothing at 3 mm, all of it from 1 cm
    // (s0surface::kShownFullM; a 1 cm film shows, #3446). The vertices' depth, not the thickness along the ray.
    float s0Fade = fragS0 > 0.5 ? smoothstep(0.003, 0.01, fragDepth) : 1.0;
    float glint = pow(max(dot(n, h), 0.0), glintExp) * 1.2 * glintPeak * sunVis * s0Fade;
    color += vec3(1.0, 0.95, 0.85) * glint;
    // Translucent: see into the shallows looking down, mostly sky reflection at grazing angles
    // (Fresnel). Seen from below, the surface is a bright, mostly opaque ceiling. The scene's stencil
    // blends one water layer per pixel, so overlapping LOD copies don't double up.
    float alpha = below ? 0.8 : clamp(max(mix(1.0, 0.5, clarity), fresnel) + glint, 0.0, 1.0); // (#1164: 0.3 -> 0.5: less see-through)
    alpha = max(alpha, kWetAlpha * wet) * thin; // (#3446) a floor on any wet pixel (the water darkens the ground under it), none at a film's very edge
    // (#6036) The surface is composed here over the refracted bed, films too: the sky's share is the true Fresnel, with no
    // floor (the flow pattern is in the normal and the streaks' shading). The floors above (#3446) made a film change the view
    // more than a 40 cm pool, a hazy rim. Without the depth copy (waterUnder false) or thickOn 0 they stay.
    if (lookC && !below && thickOn != 0) {
        vec3 under;
        if (waterUnder(v, n, n0, tintDepth, mix(deep, shallow, Tr), 0.5 * flowAmt, under)) {
            vec3 c = mix(under, refl, fresnel);
            c += bedCaustics(v, dist, below, tintDepth, clarity, film) * open + vec3(1.0, 0.95, 0.85) * glint;
            color = c;
            alpha = thin;
        }
    }
    // The current's streaks also shade the water itself (lighter and darker bands), so they show under an overcast sky
    // where the reflection is flat; foam is lit, pale and mostly opaque.
    color *= 1.0 + streak * 0.8 * flowAmt * flowOn; // flowOn fades the streak's brightness with the gate too
    // (#1164 part 2) Shore foam on the sea and lakes (generated water: dug pools and streams have none): a lacy band where
    // the water is under ~0.4 m deep, surging in and out, out to ~90 m. (#423) The depth is signed (negative under the
    // sand), so the band's edge is where the interpolated depth crosses 0.03 m inside each triangle: a straight line along
    // the real shore. Clamped at 0 it covered whole triangles past the shore, and the foam ran in their 0.5-1 m stairs.
    if (fragGen > 0.5 && fragKind == 0) {
        float shore = 1.0 - smoothstep(0.03, 0.4, fragDepth);
        // (#4847) In the plane of the face's dominant axis (as waveHeight): p.xz alone streaked on the x and z cube faces.
        vec3 an = abs(cross(dpx, dpy));
        vec2 uv = an.x > an.y && an.x > an.z ? p.yz : (an.y > an.z ? p.xz : p.xy);
        float lace = wNoise(uv * 1.7 + vec2(time * 0.25, -time * 0.18), 34.0);
        float surge = 0.5 + 0.5 * sin(time * 0.9 + fragDepth * 14.0);
        foam = max(foam, shore * smoothstep(0.55, 0.8, lace * 0.7 + surge * 0.45) * 0.75 * (1.0 - smoothstep(40.0, 90.0, dist)));
    }
    if (v6 && fragKind == 0) { // where a tall fall lands: a soft broken line, gone in a few metres
        vec3 f = fallAt; // fetched once above with the same UV
        float flat_ = smoothstep(0.6, 0.85, dot(n0, s0Up)); // the pool, not the falling face
        float land = smoothstep(0.1, 0.7, f.g) * flat_ * (1.0 - smoothstep(0.0, 0.45, f.r));
        if (land > 0.01) {
            vec3 fd = foamSpeed > 0.01 ? normalize(fdir) : vec3(0.0);
            vec3 go = fd * min(vspeed, 1.5) * 0.8; // moving with the water; short, so a turning current stretches little
            float q0 = fract(time / 0.8), q1 = fract(time / 0.8 + 0.5), mx = abs(q0 * 2.0 - 1.0);
            vec3 a0 = p - go * q0, a1 = p - go * q1 + vec3(3.7, 1.9, 8.3);
            float s0 = 0.0, s1 = 0.0; // the dam's strand width (3 a metre), about half as long
            for (int i = -2; i <= 2; ++i) {
                s0 += valueNoise((a0 + fd * (0.14 * float(i))) * 3.0);
                s1 += valueNoise((a1 + fd * (0.14 * float(i))) * 3.0);
            }
            float n = mix(s0 * 0.2 * 0.75 + valueNoise(a0 * 4.0) * 0.25, s1 * 0.2 * 0.75 + valueNoise(a1 * 4.0) * 0.25, mx);
            n = 0.5 + (n - 0.5) * 1.7 / sqrt(mx * mx + (1.0 - mx) * (1.0 - mx)); // the average narrows the spread
            float edge = mix(0.70, 0.48, land);
            float soft = max(fwidth(n), 0.14);
            foam = max(foam, smoothstep(edge - soft, edge + soft, n) * smoothstep(0.0, 0.25, land) * 0.7);
        }
    }
    // (#6036) past the box the old water has the foam from speed alone: fade into it over the last metres, or a line shows.
    // The outer ring of columns is the old water's (s0world::Cover).
    vec2 boxAt;
    float boxH;
    if (v6 && s0Column(fragPosition, boxAt, boxH)) {
        float inside = min(min(boxAt.x, boxAt.y), min(s0Frame.z - boxAt.x, s0Frame.w - boxAt.y));
        foam = mix(speedFoam, foam, smoothstep(1.0, 1.0 + kFoamEdge, inside));
    }
    color = mix(color, vec3(0.7, 0.78, 0.8) * (0.3 + 0.7 * max(light, 0.3 * sunVis)) * open + skyColor * 0.1 * open, foam);
    alpha = mix(alpha, 0.9, foam) * s0Fade;
    vec4 fluidColor = fluidColors[clamp(fragKind, 0, 7)];
    float fluidGlow = fluidGlows[clamp(fragKind, 0, 7)];
    if (fluidColor.a > 0.0) {
        // Another fluid kind (fluid.cpp, fluids.txt): its own colour and opacity, a sky reflection at grazing
        // angles, a faint rainbow sheen on dark ones (oil), a hard sun glint, and its glow (lava).
        vec3 base = pow(fluidColor.rgb, vec3(2.2));
        float dark = 1.0 - clamp(dot(base, vec3(0.333)) * 5.0, 0.0, 1.0);
        vec3 sheen = 0.5 + 0.5 * cos(6.2831853 * (vec3(0.0, 0.33, 0.67) + dot(fragTexPos, vec3(0.13, 0.07, 0.11)) + nv * 2.0));
        color = base * (0.3 + 0.7 * light) + skyColor * fresnel * 0.3 + sheen * 0.012 * light * dark
              + vec3(1.0, 0.95, 0.85) * glint * 1.5 + base * fluidGlow * 3.0;
        alpha = max(fluidColor.a, fresnel);
    }

    if (fluidDebug != 0) {
        // The debug view (#695): opaque, coloured by speed on a log scale (still deep blue, 0.5 m/s green, 2 m/s yellow,
        // >= 5 m/s red) so slow flow shows too; bands across the current, 2 a metre, drifting downstream at its speed.
        float v = fragFlow.w;
        float t = clamp(log2(1.0 + v / 0.05) / log2(101.0), 0.0, 1.0);
        vec3 ramp = t < 0.5 ? mix(vec3(0.02, 0.05, 0.45), vec3(0.05, 0.75, 0.15), t * 2.0)
                            : mix(vec3(0.95, 0.85, 0.05), vec3(0.95, 0.05, 0.02), t * 2.0 - 1.0);
        if (t >= 0.5 && t < 0.75) ramp = mix(vec3(0.05, 0.75, 0.15), vec3(0.95, 0.85, 0.05), (t - 0.5) * 4.0);
        if (v > 0.01) {
            vec3 fd = normalize(fragFlow.xyz);
            float band = fract(dot(fragChunkPos, fd) * 2.0 - time * v * 2.0);
            ramp *= band < 0.5 ? 1.0 : 0.6;
        }
        float lit = 0.55 + 0.45 * max(dot(normalize(fragNormal), sunDir), 0.0);
        finalColor = vec4(pow(ramp * lit, vec3(1.0 / 2.2)), 1.0);
        return;
    }
    float fog = 1.0 - exp(-fogDensity * dist);
    color = mix(color, SkyPhysFog(fragPosition, viewPos, fogColor), clamp(fog, 0.0, 1.0));
    finalColor = vec4(pow(max(color, vec3(0.0)), vec3(1.0 / 2.2)), alpha);
}
