#version 330

// (#4884) RAYLIBGAME_SKY_HALF: the half-resolution atmosphere dome (premultiplied by its alpha) upsampled over the stars.
in vec3 fragPosition;          // view direction (cube vertex, from skybox.vs)

uniform sampler2D texture0;    // the half-resolution dome
uniform vec4 viewRect;         // xy: the viewport's origin, zw: 1 / its size
uniform vec2 halfSize;         // the half-resolution target's size in texels
uniform vec3 rimDir;           // towards the planet centre (same convention as sunDir)
uniform vec2 rimPR;            // x: planet radius, y: camera distance; x = 0: no rim gate
uniform vec3 sunDir;           // towards the sun

out vec4 finalColor;

vec4 brighterOf(vec4 a, vec4 b)
{
    return max(a.r, max(a.g, a.b)) + 0.06 < max(b.r, max(b.g, b.b)) ? b : a;
}

void main()
{
    // The sun disc's pixels are shaded at full resolution by atmosphere.fs (the same threshold there).
    if (dot(normalize(fragPosition), sunDir) >= 0.99984) discard;
    vec2 uv = (gl_FragCoord.xy - viewRect.xy) * viewRect.zw;
    vec4 c = texture(texture0, uv);
    // (#4884) A texel centred just inside the silhouette has no limb glow, so a plain bilinear
    // sample darkens the first full pixel outside the rim. Let a one-texel neighbour win only
    // within 0.02 radii of the silhouette (closest pass p vs radius): cloud edges and the
    // limb-glow gradient further out stay on plain bilinear, as smooth sky already does.
    float d = dot(normalize(fragPosition), rimDir);
    float p = rimPR.y * sqrt(max(1.0 - d * d, 0.0));
    if (rimPR.x > 0.0 && d > 0.0 && abs(p - rimPR.x) < 0.02 * rimPR.x) {
        vec2 step = 1.0 / halfSize;
        c = brighterOf(c, texture(texture0, uv + vec2(step.x, 0.0)));
        c = brighterOf(c, texture(texture0, uv - vec2(step.x, 0.0)));
        c = brighterOf(c, texture(texture0, uv + vec2(0.0, step.y)));
        c = brighterOf(c, texture(texture0, uv - vec2(0.0, step.y)));
    }
    finalColor = c;
}
