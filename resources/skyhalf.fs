#version 330

// (#4884) RAYLIBGAME_SKY_HALF: the half-resolution atmosphere dome (premultiplied by its alpha) upsampled over the stars.
in vec3 fragPosition;          // view direction (cube vertex, from skybox.vs)

uniform sampler2D texture0;    // the half-resolution dome
uniform vec4 viewRect;         // xy: the viewport's origin, zw: 1 / its size
uniform vec2 halfSize;         // the half-resolution target's size in texels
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
    // sample darkens the first full pixel outside the rim. Only at a sharp bright edge (the limb)
    // let a one-texel neighbour win; smooth sky differs by far less than 0.06 and is untouched.
    vec2 step = 1.0 / halfSize;
    c = brighterOf(c, texture(texture0, uv + vec2(step.x, 0.0)));
    c = brighterOf(c, texture(texture0, uv - vec2(step.x, 0.0)));
    c = brighterOf(c, texture(texture0, uv + vec2(0.0, step.y)));
    c = brighterOf(c, texture(texture0, uv - vec2(0.0, step.y)));
    finalColor = c;
}
