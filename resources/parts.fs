#version 330

// Parts: sRGB vertex colour with a procedural surface pattern (the id in the vertex alpha, set by
// plots.cpp PartPatternOf), drawn in plot-local metres so it stays fixed to the 0.5 m build grid:
// cut stone, brick, planks, metal panels with rivets, glass, tiles, polished stone and marble, logs,
// gems, machine casings with vents, conveyor belts, cables, farmland, rocket hull plating. Then sun
// light with shadows (shadow.glsl) and the planet's night side, the headlamp, sky ambient, a
// per-pattern specular, and the terrain's haze. Pattern detail fades out once a pixel covers more
// than a few cm (no shimmer far away).
in vec3 fragPosition;
in vec3 fragNormal;
in vec4 fragColor;
in vec3 fragLocal;
in vec3 fragLocalNormal;
in float fragSky;         // 1 open .. 0 buried (parts.vs; #216: parts underground took full sky light)
in float fragSun;         // (#922) the sun's share: buried cells only (parts.vs)
in float fragShut;        // (#4881) 1: no direct sun in Minimal (parts.vs)

uniform vec3 viewPos;
uniform vec3 sunDir;
uniform vec3 ambient;
uniform vec4 sunOccluder;
uniform vec3 fogColor;
uniform float fogDensity;
uniform vec4 fogShell;
// (#2581) 1 while the translucent queue draws a section's glass (plots.cpp): premultiplied alpha out, back faces lit
// from their own side. 2: a mana field's shell (translucent ground, world.cpp SubmitTranslucentGround). 0 for the opaque pass.
uniform int translucent;
uniform int farSolid; // (#3564) 1: solid vertex colour rgb, no pattern (far sections past 200 m); GL default 0
// A mana field's drift (#4843), lattice cells mod 289 per fbm octave (src/engine/manadrift.h): the inner and the outer fbm.
uniform vec3 driftInner;
uniform vec3 driftOuter;
uniform float fieldFade = 1.0; // (#2775) 1 for a standing mana field, falling to 0 while an expired one dissolves
// (#2672 batch H) The pixel tiles of the art models (#2550) for the shapes: 4 x 2 slots of 64 px, one tile a metre as on
// the models (resources/textures/parts_tiles.png, Z:\art-sources\tiles\atlas_build.py; plots.cpp binds it). Anything
// else in texture0 (raylib's 1 x 1 default: the file missing, or another draw with this shader) keeps every pattern
// procedural.
uniform sampler2D texture0;
bool partTiles() { return textureSize(texture0, 0) == ivec2(256, 128); }

#include "shadow.glsl"
#include "skyphys_haze.glsl" // #142: the physical haze colour (off by default)
#include "hemisphere.glsl"

out vec4 finalColor;

// (#6038) An integer hash, the same on every GPU. Callers pass whole numbers. manadrift.cpp's H21 is the CPU copy.
float h21(vec2 p)
{
    uvec2 c = uvec2(ivec2(mod(p + 0.5, 289.0)));
    uint h = c.x * 73856093u ^ c.y * 19349663u;
    h = (h ^ (h >> 13u)) * 1274126177u;
    return float((h ^ (h >> 16u)) >> 8u) / 16777216.0;
}
float vn(vec2 p)
{
    vec2 i = floor(p), f = fract(p);
    f = f * f * (3.0 - 2.0 * f);
    return mix(mix(h21(i), h21(i + vec2(1.0, 0.0)), f.x), mix(h21(i + vec2(0.0, 1.0)), h21(i + vec2(1.0, 1.0)), f.x), f.y);
}
float fbm(vec2 p) { return 0.5 * vn(p) + 0.3 * vn(p * 2.13 + 7.1) + 0.2 * vn(p * 4.37 + 3.3); }
// fbm scrolled along +y by s cells per octave; vn repeats every 289 cells, so an s wrapped at 289 does not jump (#4843).
float fbmDrift(vec2 p, vec3 s) { return 0.5 * vn(p - vec2(0.0, s.x)) + 0.3 * vn(p * 2.13 + 7.1 - vec2(0.0, s.y)) + 0.2 * vn(p * 4.37 + 3.3 - vec2(0.0, s.z)); }
// 0 inside a groove of half-width w (m) at distance d from its centre line, 1 outside; aa = m per pixel.
float groove(float d, float w, float aa) { return smoothstep(w, w + aa, d); }
// Distance to the nearest edge of a running-bond block pattern (rows of height rh, blocks of length bl,
// odd rows shifted half a block); cell = the block's id.
float bond(vec2 uv, float bl, float rh, out vec2 cell)
{
    float row = floor(uv.y / rh);
    float u = uv.x + mod(row, 2.0) * bl * 0.5;
    cell = vec2(floor(u / bl), row);
    float fx = fract(u / bl) * bl, fy = fract(uv.y / rh) * rh;
    return min(min(fx, bl - fx), min(fy, rh - fy));
}
float gridEdge(vec2 uv, float period) { vec2 g = abs(fract(uv / period + 0.5) - 0.5) * period; return min(g.x, g.y); }
float rivets(vec2 uv, float period, float inset, float r)
{
    vec2 q = abs(fract(uv / period) - 0.5) * period;   // from the panel centre
    vec2 c = vec2(period * 0.5 - inset) - q;           // to the rivet at the nearest corner
    return 1.0 - smoothstep(r * 0.6, r, length(c));
}

// (#2672 batch H) The atlas slot of a pattern (atlas_build.py SLOTS), -1 for the procedural ones: cut stone, metal
// plate, planks, brick, a log's bark (its sides; the ends keep their rings).
int tileSlot(int pat, vec3 ln)
{
    if (pat == 1) return 0;
    if (pat == 2) return 1;
    if (pat == 6) return 2;
    if (pat == 8) return 3;
    if (pat == 11 && abs(ln.y) < 0.5) return 4;
    return -1;
}
// The slot's tile at uv (metres), in the part's own colour: the tile over its mean (one texel of mip 6, 4 x 2 in all)
// times base, so oak and birch planks share the oak tile. Gradients from the unwrapped uv keep fract()'s seams off the
// mip choice; at most mip 4 (4 x 4 texels a tile), so a far wall doesn't average in its atlas neighbours.
vec3 tile(int slot, vec3 base, vec2 uv)
{
    const vec2 kSlot = vec2(0.25, 0.5);
    vec2 o = vec2(float(slot % 4), float(slot / 4)) * kSlot;
    vec2 dx = dFdx(uv) * kSlot, dy = dFdy(uv) * kSlot;
    float texels = 64.0 * max(length(dFdx(uv)), length(dFdy(uv)));
    if (texels > 16.0) { float k = 16.0 / texels; dx *= k; dy *= k; }
    vec3 c = pow(textureGrad(texture0, o + fract(uv) * kSlot, dx, dy).rgb, vec3(2.2));
    vec3 mean = pow(textureLod(texture0, o + 0.5 * kSlot, 6.0).rgb, vec3(2.2));
    return base * c / max(mean, vec3(0.02));
}

// Pattern -> albedo (linear), specular strength, emission.
vec3 surface(int pat, vec3 base, vec2 uv, vec3 ln, float aa, out float spec, out float emit)
{
    spec = 0.08; emit = 0.0;
    vec2 cell;
    if (partTiles()) {
        int slot = tileSlot(pat, ln);
        if (slot >= 0) { spec = pat == 2 ? 0.55 : 0.08; return tile(slot, base, uv); }
    }
    if (pat == 1) {           // cut stone: 0.5 x 0.25 m blocks
        float e = bond(uv, 0.5, 0.25, cell);
        vec3 a = base * (0.84 + 0.3 * h21(cell)) * (0.88 + 0.24 * fbm(uv * 9.0));
        return mix(base * 0.5, a * (e < 0.03 ? 1.08 : 1.0), groove(e, 0.008, aa));
    }
    if (pat == 2) {           // metal plate: 0.5 m panels, seams, rivets, brushed
        float e = gridEdge(uv, 0.5);
        vec3 a = base * (0.9 + 0.12 * fbm(vec2(uv.x * 3.0, uv.y * 90.0)));
        a = mix(a * 0.45, a, groove(e, 0.004, aa));
        a = mix(a, base * 1.25, rivets(uv, 0.5, 0.035, 0.012));
        spec = 0.55;
        return a;
    }
    if (pat == 3) {           // glass: a thin frame per cell, streaks of reflection
        float e = gridEdge(uv, 0.5);
        float s = fract((uv.x + uv.y) * 0.9);
        float streak = smoothstep(0.05, 0.0, abs(s - 0.35)) * 0.3 + smoothstep(0.02, 0.0, abs(s - 0.45)) * 0.2;
        spec = 0.9;
        return mix(base * 0.45, base * 1.05 + vec3(streak), groove(e, 0.018, aa));
    }
    if (pat == 4 || pat == 12) {   // packed dirt, clay
        float k = pat == 4 ? 0.5 : 0.18;
        return base * (1.0 - k * 0.5 + k * fbm(uv * 14.0)) * (1.0 + (pat == 4 ? 0.2 : 0.05) * (h21(floor(uv * 60.0)) - 0.5));
    }
    if (pat == 5) {           // heat shield tiles: 0.25 m, dark gaps
        float e = gridEdge(uv, 0.25);
        cell = floor(uv / 0.25);
        spec = 0.25;
        return mix(vec3(0.01), base * (0.8 + 0.35 * h21(cell)), groove(e, 0.006, aa));
    }
    if (pat == 6) {           // planks: 12.5 cm boards along u, ends staggered
        float row = floor(uv.y / 0.125);
        float u = uv.x + h21(vec2(row, 3.0));
        float fx = fract(u), fy = fract(uv.y / 0.125) * 0.125;
        float e = min(min(fx, 1.0 - fx), min(fy, 0.125 - fy));
        float grain = fbm(vec2(u * 2.5, uv.y * 70.0 + row * 13.0));
        vec3 a = base * (0.86 + 0.24 * h21(vec2(row, floor(u)))) * (0.8 + 0.4 * grain);
        float nail = 1.0 - smoothstep(0.004, 0.007, length(vec2(min(fx, 1.0 - fx) - 0.04, fy - 0.0625)));
        a = mix(a, vec3(0.08), nail * 0.8);
        return mix(base * 0.35, a, groove(e, 0.003, aa));
    }
    if (pat == 7) {           // granite, basalt, sandstone: speckled slabs, 1 m seams, sandstone layers
        float e = gridEdge(uv, 1.0);
        vec3 a = base * (0.78 + 0.35 * h21(floor(uv * 90.0))) * (0.9 + 0.2 * fbm(uv * 4.0));
        a *= 1.0 + 0.08 * sin(uv.y * 28.0 + fbm(uv * 2.0) * 5.0);
        spec = 0.3;
        return mix(base * 0.55, a, groove(e, 0.003, aa));
    }
    if (pat == 16) {          // marble, limestone: soft veins, 1 m slabs
        float e = gridEdge(uv, 1.0);
        float v = abs(sin((uv.x * 0.8 + uv.y) * 3.5 + fbm(uv * 2.5) * 7.0));
        vec3 a = base * (0.95 + 0.08 * fbm(uv * 6.0));
        a = mix(a * 0.62, a, smoothstep(0.0, 0.12, v));
        spec = 0.5;
        return mix(base * 0.6, a, groove(e, 0.002, aa));
    }
    if (pat == 8) {           // brick: 25 x 8.3 cm, light mortar
        float e = bond(uv, 0.25, 0.5 / 6.0, cell);
        vec3 a = base * (0.8 + 0.35 * h21(cell)) * (0.9 + 0.2 * fbm(uv * 25.0));
        return mix(vec3(0.42, 0.4, 0.37), a, groove(e, 0.006, aa));
    }
    if (pat == 9) return base * (0.95 + 0.08 * fbm(uv * 5.0));   // plaster
    if (pat == 10) {          // polished gem blocks: faceted 0.25 m tiles, sparkles
        float e = gridEdge(uv, 0.25);
        vec2 f = fract(uv / 0.25);
        float facet = (f.x + f.y < 1.0 ? 1.12 : 0.88) * (f.x > f.y ? 1.04 : 0.96);
        vec3 a = base * facet;
        a += vec3(step(0.985, h21(floor(uv * 80.0)))) * 0.6;
        spec = 1.0;
        return mix(base * 0.5, a, groove(e, 0.004, aa));
    }
    if (pat == 11) {          // logs: bark on the sides, growth rings on the ends
        if (abs(ln.y) < 0.5) {
            float b = fbm(vec2(uv.x * 16.0, uv.y * 1.6));
            return base * (0.55 + 0.75 * b) * (1.0 - 0.35 * smoothstep(0.32, 0.25, b));
        }
        float r = length(fract(uv / 0.5) - 0.5) * 0.5;
        vec3 wood = mix(base * 1.8, vec3(0.62, 0.45, 0.27), 0.6);
        return r > 0.235 ? base : wood * (0.85 + 0.15 * sin(r * 160.0 + fbm(uv * 8.0) * 3.0));
    }
    if (pat == 13) {          // ice: pale streaks
        spec = 0.9;
        return base * 1.05 + vec3(0.12) * smoothstep(0.08, 0.0, abs(fract(uv.x * 1.3 + fbm(uv * 3.0)) - 0.5));
    }
    if (pat == 14) {          // coal: dark, glinting
        spec = 0.4;
        return base * (0.7 + 0.6 * fbm(uv * 10.0)) + vec3(step(0.97, h21(floor(uv * 70.0)))) * 0.2;
    }
    if (pat == 15) { emit = 1.0; return base; }   // lamp
    if (pat == 25) return base;                   // (#2581) a mana field: its look is main()'s translucent mode 2
    if (pat == 20 || pat == 24) {   // machine casing / rocket hull: panels, bevels, rivets, vents
        float period = pat == 24 ? 1.0 : 0.5;
        float e = gridEdge(uv, period);
        vec3 a = base * (0.92 + 0.1 * fbm(uv * 6.0));
        a *= e < 0.02 ? 1.1 : 1.0;                             // bevelled panel edges catch the light
        a = mix(a * 0.4, a, groove(e, 0.004, aa));
        a = mix(a, base * 1.3, rivets(uv, period, 0.03, 0.01));
        if (pat == 20 && abs(ln.y) < 0.5) {
            // A louvred vent across the middle of each 1 m of height, on the sides.
            float fy = fract(fragLocal.y), fx = fract(uv.x);
            if (fy > 0.58 && fy < 0.8 && fx > 0.15 && fx < 0.85)
                a = mix(a * 0.3, a, groove(abs(fract(uv.y / 0.035) - 0.5) * 0.035, 0.007, aa));
        }
        spec = pat == 24 ? 0.45 : 0.3;
        return a;
    }
    if (pat == 21) {          // conveyor belt: ridges across the run
        return mix(base * 0.5, base * (0.95 + 0.1 * fbm(uv * 20.0)), groove(abs(fract(uv.x / 0.06) - 0.5) * 0.06, 0.008, aa));
    }
    if (pat == 22) { spec = 0.5; return base * (0.85 + 0.2 * sin((uv.x + uv.y) * 90.0)); }   // twisted copper
    if (pat == 23) {          // farmland: furrows every 25 cm
        float f = abs(fract(uv.y / 0.25) - 0.5) * 2.0;
        return base * (0.65 + 0.45 * f) * (0.85 + 0.3 * fbm(uv * 20.0));
    }
    // Concrete (0, and anything unknown): mottled, faint 1 m formwork lines, a few pits.
    float e = gridEdge(uv, 1.0);
    vec3 a = base * (0.9 + 0.18 * fbm(uv * 6.0));
    a *= 1.0 - 0.18 * step(0.975, h21(floor(uv * 40.0)));
    return mix(a * 0.8, a, groove(e, 0.003, aa));
}

void main()
{
    vec3 base = pow(fragColor.rgb, vec3(2.2));
    int pat = int(fragColor.a * 255.0 + 0.5);
    vec3 ln = normalize(fragLocalNormal);
    vec3 an = abs(ln);
    vec2 uv = (an.x > an.y && an.x > an.z) ? fragLocal.zy : (an.y > an.z ? fragLocal.xz : fragLocal.xy);
    if (pat == 17) { // (#1105) a ladder: on its upright faces two rails along the 0.5 m cell's sides and a rung every 25 cm, the
                     // wall showing between them; the wood is the planks'
        if (an.y < 0.5) {
            float fx = fract(uv.x / 0.5), fy = fract(uv.y / 0.25);
            if (fx > 0.12 && fx < 0.88 && (fy < 0.42 || fy > 0.58)) discard;
        }
        pat = 6;
    }
    float aa = max(max(fwidth(uv.x), fwidth(uv.y)), 1e-5);
    float spec, emit;
    vec3 albedo;
    if (farSolid != 0) {
        // (#3564) Far sections: the solid vertex colour, no pattern, no tile lookup. surface()'s defaults for an
        // untextured part (line 100): spec 0.08, emit 0.
        albedo = base;
        spec = 0.08;
        emit = 0.0;
    } else {
        albedo = surface(pat, base, uv, ln, aa, spec, emit);
        // Detail fades past ~1 cm per pixel; a tile's mips already average it, so it holds to ~10 cm (#2672 batch H).
        bool tiled = partTiles() && tileSlot(pat, ln) >= 0;
        albedo = mix(albedo, base, tiled ? clamp((aa - 0.1) / 0.2, 0.0, 1.0) : clamp((aa - 0.01) / 0.03, 0.0, 1.0));
    }

    vec3 n = normalize(fragNormal);
    if (translucent != 0 && !gl_FrontFacing) n = -n; // the far side of a pane or field, seen through its near side
    float sunVis = 1.0;
    if (sunOccluder.w > 0.0) {
        vec3 oc = fragPosition - sunOccluder.xyz;
        float b = dot(oc, sunDir), c = dot(oc, oc) - sunOccluder.w * sunOccluder.w;
        // Soft-edged: a penumbra 4% of the body's radius, widening behind it (a hard edge looked cut out).
        if (b < 0.0) sunVis *= smoothstep(sunOccluder.w - max(sunOccluder.w * 0.04, -b * 0.03), sunOccluder.w + max(sunOccluder.w * 0.04, -b * 0.03), sqrt(max(c + sunOccluder.w * sunOccluder.w - b * b, 0.0)));
    }
    float ndl = max(dot(n, sunDir), 0.0);
    float sun = sunVis * ndl * (ndl > 0.0 ? sunShadowNormal(fragPosition, n, sunDir, 4) : 0.0) * fragSun * sunGate(1.0 - fragShut, 0.0, 1.0); // Minimal: none under a block or deep under ground (not fragSky: it holds corner occlusion)
    vec3 v = normalize(viewPos - fragPosition);
    float specular = pow(max(dot(n, normalize(sunDir + v)), 0.0), mix(16.0, 96.0, spec)) * spec * 0.6 * sun;
    vec3 color = albedo * ((hemiOn() ? hemiAmbient(ambient, n) * 1.4 : ambient * (1.4 + 0.3 * n.y)) * fragSky + vec3(1.0, 0.96, 0.88) * sunTint() * sun + lampLight(fragPosition, n)) + vec3(specular)
               + albedo * emit * 1.2;
    float dist = length(viewPos - fragPosition), fogDist = dist;
    float fieldAlpha = 0.0;
    if (translucent == 2) {
        // (#2581) A mana field: clear face-on, bright at grazing angles (its outline reads against anything), lit faintly and
        // glowing in its tint (above 1: it blooms), with soft bands drifting up through it. The pattern runs in node-local
        // metres with periods that divide a node, so it has no seams. Fades out 100-150 m off (fields last seconds; the
        // mesher stops at 2 m strides).
        vec3 tint = base;
        float fres = pow(1.0 - clamp(abs(dot(n, v)), 0.0, 1.0), 3.0);
        vec3 q = fragLocal;
        float band = fbmDrift(vec2(q.x + q.z, q.y) * 1.5 + 2.0 * fbmDrift(vec2(q.z - q.x, q.y) * 0.5, driftInner), driftOuter);
        float swirl = smoothstep(0.5, 0.72, band);
        color = color * 0.35 + tint * (0.5 + 2.2 * fres + 1.1 * swirl);
        fieldAlpha = clamp(0.1 + 0.6 * fres + 0.22 * swirl, 0.0, 0.85) * (1.0 - smoothstep(100.0, 150.0, dist));
        // (#2775) Where it meets the ground (fragSun 0 at the rim's vertices, 1 a triangle up: object.cpp) it fades out: the
        // rim's normals bend into grazing angles there and the fresnel made jagged bright fins.
        float rim = smoothstep(0.0, 0.85, fragSun);
        fieldAlpha *= rim;
        color *= mix(0.4, 1.0, rim);
        if (fieldFade < 1.0) {
            // (#2775) Expiring: it dissolves along its own bands (the thin parts first), a bright edge running ahead of the
            // holes, and dims as it goes.
            float cut = 1.0 - fieldFade;
            float keep = smoothstep(cut - 0.06, cut + 0.06, band);
            color += tint * 2.0 * (1.0 - keep) * smoothstep(cut - 0.2, cut, band);
            fieldAlpha = max(fieldAlpha * keep, 0.6 * (1.0 - keep) * smoothstep(cut - 0.2, cut, band)) * (0.4 + 0.6 * fieldFade);
        }
    }
    if (fogShell.w > 0.0) {
        vec3 rd = (fragPosition - viewPos) / max(dist, 1e-3);
        vec3 oc = viewPos - fogShell.xyz;
        float b = dot(oc, rd), cc = dot(oc, oc) - fogShell.w * fogShell.w, disc = b * b - cc;
        float t0 = disc > 0.0 ? -b - sqrt(disc) : 0.0, t1 = disc > 0.0 ? -b + sqrt(disc) : 0.0;
        fogDist = max(0.0, min(t1, fogDist) - max(t0, 0.0));
    }
    color = mix(color, SkyPhysFog(fragPosition, viewPos, fogColor), clamp(1.0 - exp(-fogDensity * fogDist), 0.0, 1.0));
    if (translucent == 2) { finalColor = vec4(pow(max(color, vec3(0.0)), vec3(1.0 / 2.2)) * fieldAlpha, fieldAlpha); return; }
    if (translucent == 1) {
        // Glass: the pane lets most light through, more of it reflects at grazing angles (Schlick-like), the 0.5 m frame
        // and the reflection streaks are opaque-ish. Premultiplied: the blend is ONE, ONE_MINUS_SRC_ALPHA (translucent.cpp).
        float frame = 1.0 - groove(gridEdge(uv, 0.5), 0.018, aa);
        float s = fract((uv.x + uv.y) * 0.9);
        float streak = smoothstep(0.05, 0.0, abs(s - 0.35)) * 0.3 + smoothstep(0.02, 0.0, abs(s - 0.45)) * 0.2;
        float fres = pow(1.0 - clamp(abs(dot(n, v)), 0.0, 1.0), 4.0);
        float a = clamp(0.18 + 0.6 * fres + streak + frame, 0.0, 1.0);
        finalColor = vec4(pow(max(color, vec3(0.0)), vec3(1.0 / 2.2)) * a, a);
        return;
    }
    finalColor = vec4(pow(max(color, vec3(0.0)), vec3(1.0 / 2.2)), 1.0);
}
