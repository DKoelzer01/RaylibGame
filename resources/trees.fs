#version 330

// Tree shading: bark brown, leaves coloured by latitude (dry olive near the equator, lush green in
// the temperate band, dark blue-green toward the tundra) with per-block and per-tree variation,
// sunlight wrapped a little through the leaves, the planet's night side, sky ambient, haze and a
// dithered fade at the draw distance.
in vec3 fragPosition;
in vec3 fragNormal;
in float fragLeaf;
in float fragShade;
in float fragStone;
in float fragHash;
in float fragLatitude;
in vec3 fragClimate;   // temperature (C), moisture, 1 if known (Plan 5 B biomes)
in float fragHeight;
in float fragFar;      // #745: 0 near .. 1 far (always 0 with RAYLIBGAME_FAR_FOREST off)
in float fragAo;       // (#933 layer 2) baked AO: scales the ambient only
in float fragCard;

uniform vec3 viewPos;
uniform float treeVariationOff; // #1979 (trees.vs)
uniform vec3 sunDir;
uniform vec3 ambient;
uniform vec4 sunOccluder;
uniform vec3 fogColor;
uniform float fogDensity;
uniform vec4 fogShell;
uniform float fadeEnd;
uniform float alphaToCoverage; // 1: the fade is written as alpha (GL_SAMPLE_ALPHA_TO_COVERAGE on)
uniform vec3 barkTint;   // per species (trees.h WoodSpeciesInfo); 1 for bushes and stones
uniform vec3 leafTint;
// #1995: low-poly textures, blocky like the meshes. foliageKind: 0-4 a bark texture (trees.h BarkTexture: furrows,
// birch, plates, rings, smooth; per species in trees.txt), 5 a bush, 6 stones (none). foliageTexOff: 1 = plain (RAYLIBGAME_FOLIAGE_TEX=0, A/B).
uniform float foliageKind;
uniform float foliageTexOff;
in vec3 fragLocal;
in vec3 fragLocalN;
// (#6038) An integer hash, the same on every GPU. Callers pass whole numbers, negative ones too.
float foliageHash(vec3 p)
{
    uvec3 c = uvec3(ivec3(floor(p)));
    uint h = c.x * 73856093u ^ c.y * 19349663u ^ c.z * 83492791u;
    h = (h ^ (h >> 13u)) * 1274126177u;
    return float((h ^ (h >> 16u)) >> 8u) / 16777216.0;
}
vec3 barkTexture(vec3 bark)
{
    // On each prism face: its horizontal axis (u) and height (y), in mesh metres.
    vec3 n = normalize(fragLocalN);
    vec3 side = cross(vec3(0.0, 1.0, 0.0), n);
    side = dot(side, side) > 1e-4 ? normalize(side) : vec3(1.0, 0.0, 0.0); // the top and bottom caps
    float u = dot(fragLocal, side), y = fragLocal.y;
    int k = int(foliageKind + 0.5);
    if (k == 1) { // birch: white with dark horizontal dashes
        float row = floor(y * 5.0);
        float cell = floor(u * 3.0 + foliageHash(vec3(row, 0.0, 1.0)) * 3.0);
        return mix(bark, bark * 0.22, step(0.7, foliageHash(vec3(row, cell, 2.0))));
    }
    if (k == 2) { // conifers: staggered blocky plates
        float col = floor(u * 4.0);
        vec2 c = vec2(col, floor(y * 2.5 + col * 0.5));
        return bark * (0.78 + 0.38 * foliageHash(vec3(c, 3.0)));
    }
    if (k == 3) { // palms: leaf-scar rings every ~30 cm
        float ring = fract(y * 3.3);
        return bark * (ring < 0.2 ? 0.62 : 0.92 + 0.16 * foliageHash(vec3(floor(y * 3.3), 0.0, 6.0)));
    }
    if (k == 4) { // smooth (kapok, baobab, snags): faint broad streaks and blotches
        float col = floor(u * 2.0);
        return bark * (0.88 + 0.2 * foliageHash(vec3(col, floor(y * 0.7 + col * 0.3), 7.0)));
    }
    // oak, maple and bush stems: vertical furrows, broken along their length
    float col = floor(u * 7.0);
    float seg = floor(y * 1.6 + foliageHash(vec3(col, 0.0, 4.0)) * 2.0);
    float f = foliageHash(vec3(col, seg, 5.0));
    return bark * (f < 0.35 ? 0.6 : 0.9 + 0.25 * f);
}
vec3 leafTexture(vec3 c) { return c * (0.8 + 0.34 * foliageHash(floor(fragLocal * 5.0))); } // bushes: leafy pixel blocks (20 cm)

// Sun shadows (two cascades, hardware PCF) and the headlamp.
#include "shadow.glsl"
#include "skyphys_haze.glsl" // #142: the physical haze colour (off by default)
#include "hemisphere.glsl"
#include "biometint.glsl"
flat in float fragBiome; // (#2032) the biome variant id
out vec4 finalColor;
// Foliage colour by climate (Plan 5 B): temperate green, straw-olive where warm and dry, deep in the
// jungle, dark blue-green in the cold, olive in swamps. Without a climate: by latitude as before.
vec3 climateFoliage(vec3 temperate, vec3 dry, vec3 cold, vec3 lush, vec3 swampC, float lat)
{
    if (fragClimate.z < 0.5)
        return lat < 0.35 ? mix(dry, temperate, smoothstep(0.15, 0.35, lat)) : mix(temperate, cold, smoothstep(0.45, 0.7, lat));
    float t = fragClimate.x, m = fragClimate.y;
    // Temperate land has its own gentle gradient, as the ground (#254): cooler blue-green, warmer yellower, wetter deeper.
    vec3 c = temperate * mix(vec3(0.9, 1.0, 1.02), vec3(1.1, 1.05, 0.86), smoothstep(8.0, 17.0, t));
    c *= mix(vec3(1.08, 1.04, 0.9), vec3(0.88, 1.0, 0.9), smoothstep(0.3, 0.68, m));
    c = mix(c, dry, smoothstep(0.66, 0.5, m) * smoothstep(16.0, 20.0, t));
    c = mix(c, lush, smoothstep(18.0, 23.0, t) * smoothstep(0.56, 0.7, m));
    c = mix(c, swampC, smoothstep(0.68, 0.8, m) * smoothstep(10.0, 18.0, t));
    c = mix(c, cold, smoothstep(9.0, 3.0, t));
    return c;
}

void main()
{
    float dist = length(viewPos - fragPosition);
    float fade = clamp((fadeEnd - dist) / (fadeEnd * 0.25), 0.0, 1.0);
    fade = fade * fade * (3.0 - 2.0 * fade);
    if (alphaToCoverage > 0.5) {
        if (fade <= 0.0) discard; // the rest: alpha as sample coverage (#141, #252), smooth, no sorting
    } else {
        vec2 cell = floor(gl_FragCoord.xy);
        if (fract(52.9829189 * fract(dot(cell, vec2(0.06711056, 0.00583715)))) > fade) discard; // (#4860) no sin of large arguments
    }
    // The hole pattern is fixed at 12.5 cm in mesh space. Once a pixel covers several cells, point-sampling
    // one cell per pixel correlates the pattern (moire): whole cards sample hole cells and vanish, others
    // stay solid. Coarsen the grid in powers of two until a cell covers the pixel footprint, keeping the
    // 18% hole share at every scale. Footprint first: fwidth is undefined in non-uniform control flow.
    float cardCell = 0.125;
    float cardFw = max(fwidth(fragLocal.x), max(fwidth(fragLocal.y), fwidth(fragLocal.z)));
    while (cardCell < cardFw) cardCell *= 2.0;
    // Near-card vertices encode card uv in the vertex colours (g = v, a = u, 0.02..0.98); classification is by
    // fragCard (b byte: 128 near, 96 legacy), so legacy ProtoMid cards keep the plain hole test below.
    bool cardNear = fragCard > 1.5;
    if (cardNear) {
        vec2 uv = vec2(fragAo, fragShade);
        float edge = min(min(uv.x, 1.0 - uv.x), min(uv.y, 1.0 - uv.y));
        float seg = foliageHash(floor(vec3(uv * vec2(6.0, 6.0), 7.0)));
        if (edge < 0.06 + 0.12 * seg) discard; // scalloped, hash-varying edge band, no straight card edge
    }
    if (fragCard > 0.5 && foliageHash(floor(fragLocal / cardCell) + vec3(11.0)) < 0.18) discard;
    // For cardNear both colour bytes now carry uv, not shade / AO.
    float shadeVal = cardNear ? 0.5 : fragShade;
    float aoVal = cardNear ? 1.0 : fragAo;

    vec3 n = normalize(fragNormal);
    float lat = fragLatitude;
    vec3 dry = vec3(0.22, 0.27, 0.07), temperate = vec3(0.09, 0.27, 0.05), cold = vec3(0.05, 0.17, 0.08);
    vec3 leafC = climateFoliage(temperate, dry, cold, vec3(0.05, 0.24, 0.04), vec3(0.12, 0.18, 0.05), lat);
    if (fragClimate.z > 0.5) leafC = biomeClimate(leafC, temperate) * biomeLeaf(fragBiome); // #2032: the biome's own tint
    leafC *= 0.75 + 0.5 * shadeVal * (0.8 + 0.4 * fragHash);
    if (treeVariationOff < 0.5) leafC *= mix(vec3(1.08, 1.0, 0.86), vec3(0.9, 1.0, 1.07), fract(fragHash * 173.3 + 0.41)); // #1979: yellower .. bluer crowns per tree
    leafC = min(leafC * leafTint, vec3(0.9));
    leafC *= mix(vec3(1.0), vec3(0.64, 0.73, 0.86), fragFar); // #745: far crowns deeper and a touch cooler, as the canopy tint
    vec3 bark = min(vec3(0.20, 0.13, 0.08) * barkTint, vec3(0.85)) * (0.8 + 0.4 * fragShade);
    if (foliageTexOff < 0.5 && foliageKind < 5.5) {
        bark = barkTexture(bark);
        if (foliageKind > 4.5) leafC = leafTexture(leafC);
    }
    vec3 albedo = mix(bark, leafC, fragLeaf);
    albedo = mix(albedo, vec3(0.36, 0.35, 0.33) * (0.7 + 0.6 * fragShade), fragStone); // loose stones

    float sunVis = 1.0;
    if (sunOccluder.w > 0.0) {
        vec3 oc = fragPosition - sunOccluder.xyz;
        float b = dot(oc, sunDir), c = dot(oc, oc) - sunOccluder.w * sunOccluder.w;
        // Soft-edged: a penumbra 4% of the body's radius, widening behind it (a hard edge looked cut out).
        if (b < 0.0) sunVis *= smoothstep(sunOccluder.w - max(sunOccluder.w * 0.04, -b * 0.03), sunOccluder.w + max(sunOccluder.w * 0.04, -b * 0.03), sqrt(max(c + sunOccluder.w * sunOccluder.w - b * b, 0.0)));
    }
    float ndl = dot(n, sunDir);
    float wrap = mix(0.0, 0.3, fragLeaf);
    // Normal-offset + slope-biased lookup (#188: the fixed-bias one striped the steep canopy faces at low sun). Leaves
    // are lit from both sides, so their normal faces the sun for the lookup.
    vec3 ns = (fragLeaf > 0.5 && ndl < 0.0) ? -n : n;
    float direct = sunVis * sunShadowNormal(fragPosition, ns, sunDir, 4) * clamp((ndl + wrap) / (1.0 + wrap), 0.0, 1.0);
    float sky = hemiOn() ? 1.0 : 0.7 + 0.3 * n.y; // a little more sky from above (world y: wrong on a sphere; #130 hemisphere instead)
    albedo *= mix(1.0, aoVal, 0.35); // (#933) the inner canopy and the trunk's foot read in direct light too (stylized, as the terrain's AO)
    vec3 color = albedo * (hemiAmbient(ambient, n) * 1.6 * sky * aoVal + vec3(1.0, 0.96, 0.88) * sunTint() * direct + lampLight(fragPosition, n));

    float fogDist = dist;
    if (fogShell.w > 0.0) {
        vec3 rd = (fragPosition - viewPos) / max(dist, 1e-3);
        vec3 oc = viewPos - fogShell.xyz;
        float b = dot(oc, rd), c = dot(oc, oc) - fogShell.w * fogShell.w, disc = b * b - c;
        float t0 = disc > 0.0 ? -b - sqrt(disc) : 0.0, t1 = disc > 0.0 ? -b + sqrt(disc) : 0.0;
        fogDist = max(0.0, min(t1, fogDist) - max(t0, 0.0));
    }
    color = mix(color, SkyPhysFog(fragPosition, viewPos, fogColor), clamp(1.0 - exp(-fogDensity * fogDist), 0.0, 1.0));
    finalColor = vec4(pow(max(color, vec3(0.0)), vec3(1.0 / 2.2)), alphaToCoverage > 0.5 ? fade : 1.0);
}
