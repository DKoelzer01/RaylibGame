#version 330
// TAA resolve (#3430, #1924 B2). Runs after the composite (tonemapped, display-encoded 0..1 colour at the render size) and
// before the window or the upscale pass. Design: Z:\claude-media\notes\lighting\2026-12-09-render-scale-and-taa-design-1924.md 3.3-3.4.
//   1. The current frame is un-jittered: the 3x3 render pixels around this one are weighted by how far their content lies from
//      this pixel's centre once the sub-pixel jitter (jitter, render pixels, +y up, the image is shifted by it) is taken off.
//   2. The previous frame is found camera-only: the nearest depth of the 3x3 (reverse-Z: the largest) is sent through `reproj`
//      (this frame's un-jittered clip -> the previous frame's, taa.h) and the history is read there with a 5-tap Catmull-Rom.
//      (#4829) The history is rejected where even the farthest of last frame's 3x3 depths there is over 2% nearer than the
//      point should be: something stood in front of it (disocclusion).
//   3. The history is clipped toward the neighbourhood mean in YCoCg to mean +- clipK x standard deviation (variance clipping), which
//      drops what no longer matches (disocclusion, things that move: there are no per-object motion vectors).
//   4. result = mix(clipped history, current, curWeight). No history (reset, off screen, behind the camera): the current frame.
uniform sampler2D cur;       // the composite, render size, jittered
uniform sampler2D hist;      // the previous resolve, output size (#4268 B4), linear filter
uniform sampler2D depthTex;  // this frame's resolved depth (reverse-Z: near / w, 0 at infinity)
uniform sampler2D prevDepth; // (#4829) last frame's depthTex, drawn with prevJitter
uniform vec2 prevJitter;     // render pixels
uniform int depthReject;     // (#4829) 0: no depth test (RAYLIBGAME_TAA_DEPTH=0)
uniform mat4 reproj;         // column-major (rlgl order)
uniform vec2 jitter;         // render pixels
uniform float curWeight;     // weight of the current frame with a valid history (Taa::kCurrentWeight)
uniform float clipK;         // width of the clip box in standard deviations
uniform int histValid;       // 0: the history texture holds nothing usable for this frame
uniform int debugView;       // RAYLIBGAME_TAA_DEBUG=1: red where the history was clipped, magenta where it was rejected
uniform vec2 outSize; // (#4268 B4) the resolve's viewport (output size): gl_FragCoord is in output pixels, the scene in render pixels
in vec2 uv;
out vec4 color;

vec3 toYCoCg(vec3 c) { return vec3(0.25 * c.r + 0.5 * c.g + 0.25 * c.b, 0.5 * c.r - 0.5 * c.b, -0.25 * c.r + 0.5 * c.g - 0.25 * c.b); }
vec3 fromYCoCg(vec3 c) { return vec3(c.x + c.y - c.z, c.x + c.z, c.x - c.y - c.z); }

// (#4829) Taa::MotionFactor, the same expressions.
float motionFactor(mat4 m) {
    float turn = acos(clamp((m[0][0] + m[1][1] + m[2][2] + m[3][3] - 2.0) * 0.5, -1.0, 1.0));
    float u = length(vec3(m[2][0], m[2][1], m[2][3]));
    float s = clamp((u - 0.1) / 0.95, 0.0, 1.0);
    float a = clamp((turn - 0.008726646) / 0.078539816, 0.0, 1.0);
    return 1.0 + 1.5 * (1.0 - max(s, a));
}

// (#4829) Taa::Disoccluded, the same expression. One-sided: only a history surface NEARER than expected rejects.
bool disoccluded(float expected, float farthest) { return farthest * 0.98 > expected; }

// Catmull-Rom through 5 bilinear taps (the corners' weights are dropped), as the upscale pass does.
vec3 sampleCatmullRom(sampler2D tex, vec2 st) {
    vec2 sz = vec2(textureSize(tex, 0));
    vec2 pos = st * sz;
    vec2 c = floor(pos - 0.5) + 0.5;
    vec2 f = pos - c;
    vec2 w0 = f * (-0.5 + f * (1.0 - 0.5 * f));
    vec2 w1 = 1.0 + f * f * (-2.5 + 1.5 * f);
    vec2 w2 = f * (0.5 + f * (2.0 - 1.5 * f));
    vec2 w3 = f * f * (-0.5 + 0.5 * f);
    vec2 w12 = w1 + w2;
    vec2 t0 = (c - 1.0) / sz, t3 = (c + 2.0) / sz, t12 = (c + w2 / w12) / sz;
    vec3 r = texture(tex, vec2(t12.x, t0.y)).rgb * (w12.x * w0.y)
           + texture(tex, vec2(t0.x, t12.y)).rgb * (w0.x * w12.y)
           + texture(tex, t12).rgb * (w12.x * w12.y)
           + texture(tex, vec2(t3.x, t12.y)).rgb * (w3.x * w12.y)
           + texture(tex, vec2(t12.x, t3.y)).rgb * (w12.x * w3.y);
    float wsum = w12.x * w0.y + w0.x * w12.y + w12.x * w12.y + w3.x * w12.y + w12.x * w3.y;
    return max(r / wsum, 0.0);
}

void main() {
    ivec2 sz = textureSize(cur, 0);
    vec2 rc = gl_FragCoord.xy * vec2(sz) / outSize; // (#4268 B4) output pixel -> render pixel; at 100 % outSize == sz, ratio exactly 1
    ivec2 p = ivec2(rc);
    vec3 sum = vec3(0.0), m1 = vec3(0.0), m2 = vec3(0.0);
    float wsum = 0.0, dNear = 0.0;
    for (int y = -1; y <= 1; ++y)
        for (int x = -1; x <= 1; ++x) {
            ivec2 q = clamp(p + ivec2(x, y), ivec2(0), sz - 1);
            vec3 c = texelFetch(cur, q, 0).rgb;
            vec2 d = vec2(x, y) + (vec2(p) + 0.5 - rc) - jitter; // Taa::SampleWeight; (#4268 B4) + the output pixel's offset from the render texel's centre (0 at 100 %)
            float w = exp(-2.29 * dot(d, d));
            sum += c * w; wsum += w;
            vec3 yc = toYCoCg(c);
            m1 += yc; m2 += yc * yc;
            dNear = max(dNear, texelFetch(depthTex, q, 0).r); // reverse-Z: the nearest surface of the 3x3 has the largest value
        }
    vec3 curC = sum / wsum;
    vec3 mean = m1 / 9.0;
    vec3 sigma = sqrt(max(m2 / 9.0 - mean * mean, 0.0));

    bool usable = histValid != 0;
    vec3 histC = curC;
    if (usable) {
        vec2 ndc = rc / vec2(sz) * 2.0 - 1.0; // (#4268 B4) rc, not p + 0.5: the output pixel's exact centre (sub-pixel below 100 %)
        vec4 pc = reproj * vec4(ndc, dNear, 1.0);        // Taa::ReprojectNdc
        vec2 puv = pc.xy / pc.w * 0.5 + 0.5;
        usable = pc.w > 1e-12 && all(greaterThanEqual(puv, vec2(0.0))) && all(lessThanEqual(puv, vec2(1.0)));
        if (usable && depthReject != 0) { // (#4829) pc.z / pc.w: the depth this point had last frame
            ivec2 h = ivec2(floor(puv * vec2(sz) + prevJitter));
            float farthest = 1.0;
            for (int y = -1; y <= 1; ++y)
                for (int x = -1; x <= 1; ++x)
                    farthest = min(farthest, texelFetch(prevDepth, clamp(h + ivec2(x, y), ivec2(0), sz - 1), 0).r);
            usable = !disoccluded(pc.z / pc.w, farthest);
        }
        if (usable) histC = sampleCatmullRom(hist, puv);
        if (any(isnan(histC)) || any(isinf(histC))) { usable = false; histC = curC; }
    }

    vec3 outC = curC;
    float clipped = 0.0;
    if (usable) {
        vec3 hy = toYCoCg(histC);
        vec3 e = (clipK * motionFactor(reproj)) * sigma + 1e-4; // relaxed up to 2.5x when still
        vec3 v = hy - mean;
        float m = max(abs(v.x / e.x), max(abs(v.y / e.y), abs(v.z / e.z)));
        vec3 hc = m > 1.0 ? mean + v / m : hy;           // clip toward the mean, not clamp per channel: keeps the hue
        clipped = length(hy - hc);
        outC = mix(fromYCoCg(hc), curC, curWeight);
    }
    outC = max(outC, 0.0);
    if (debugView != 0) outC = usable ? outC + vec3(clipped * 6.0, 0.0, 0.0) : mix(outC, vec3(1.0, 0.0, 1.0), 0.6);
    color = vec4(outC, 1.0);
}
