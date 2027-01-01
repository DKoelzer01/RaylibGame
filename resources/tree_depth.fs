#version 330
// Trees and bushes in the shadow pass (trees.vs + this). A caster fades out with the same distance fade as trees.fs
// (#541: bushes dithered nearly invisible at 225-300 m still cast full shadows, dark spots on the mid-range ground with
// no bush over them). The fade is dithered over the shadow map's texels; the lookup's PCF averages it into a lighter
// shadow.
in vec3 fragPosition;
uniform vec3 viewPos;   // the main camera (render space), not the light's
uniform float fadeEnd;  // the draw distance of this variant (0: no fade)
in float fragCard;
in float fragAo;
in float fragShade;
in vec3 fragLocal;
// (#6038) An integer hash, the same on every GPU. As trees.fs.
float foliageHash(vec3 p)
{
    uvec3 c = uvec3(ivec3(floor(p)));
    uint h = c.x * 73856093u ^ c.y * 19349663u ^ c.z * 83492791u;
    h = (h ^ (h >> 13u)) * 1274126177u;
    return float((h ^ (h >> 16u)) >> 8u) / 16777216.0;
}
void main()
{
    if (fadeEnd > 0.0) {
        float dist = length(viewPos - fragPosition);
        float fade = clamp((fadeEnd - dist) / (fadeEnd * 0.25), 0.0, 1.0);
        fade = fade * fade * (3.0 - 2.0 * fade);
        vec2 cell = floor(gl_FragCoord.xy);
        if (fract(52.9829189 * fract(dot(cell, vec2(0.06711056, 0.00583715)))) > fade) discard; // (#4860) as trees.fs
    }
    // Leaf-card holes, as trees.fs: the grid coarsens in powers of two until a cell covers the pixel
    // footprint, keeping the 18% hole share at every scale. Footprint first: fwidth is undefined in
    // non-uniform control flow.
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
}
