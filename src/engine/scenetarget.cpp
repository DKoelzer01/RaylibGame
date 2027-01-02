#include "scenetarget.h"
#include "gpumem.h"
#include "gputimer.h" // (#4879) marks inside the post stack (no GL calls unless the timer is enabled)
#include "profiler.h" // (#4854) uniform-location lookup counter
#include "startphases.h"
#include "glcaps.h"
#include "utils/logger.h"
#include "envflag.h"
#include "taa.h"
#include "scene.h" // HotShader (the TAA resolve shader reloads from resources/post)
#include "shadercheck.h"
#include <raymath.h> // MatrixToFloatV

#include "external/glad.h"
#include <rlgl.h>
#include "world.h" // GameFrameTime (auto-exposure adapts on the simulation clock: recordings stay reproducible)
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

extern "C" void* glfwGetProcAddress(const char* name); // raylib links GLFW

namespace {
    typedef void (GLAD_API_PTR* PfnClipControl)(GLenum origin, GLenum depth);
    constexpr GLenum kLowerLeft = 0x8CA1, kNegOneToOne = 0x935E, kZeroToOne = 0x935F;

    struct State {
        bool tried = false, ok = false;
        PfnClipControl clipControl = nullptr;
        GLuint fbo = 0, color = 0, depth = 0;     // the scene (multisampled when the window is)
        GLuint resolveFbo = 0, resolveTex = 0;    // single-sample copy, drawn to the window by a fullscreen pass
        // Contact shadows (#137): the scene's depth resolved to a texture; the composite marches it toward the sun.
        GLuint depthFbo = 0, depthTex = 0;
        bool contact = true;                      // RAYLIBGAME_CONTACT_SHADOWS=0: off
        float proj[3] = { 1.0f, 1.0f, 0.1f };     // the projection's m0, m5 and near plane (SceneTarget_ApplyProjection)
        float sunView[3] = { 0.0f, 1.0f, 0.0f };  // toward the sun, view space
        float contactStrength = 0.0f;             // 0: none this frame (night, overcast, no shadows)
        bool ssao = true;                         // #933 layer 3: RAYLIBGAME_SSAO=0 off
        bool wantSsao = true, wantContact = true, wantBloom = true; // (#5604) the settings; the env switches win
        float ssaoStrength = 1.0f, ssaoRadius = 1.0f; // RAYLIBGAME_SSAO_STRENGTH, RAYLIBGAME_SSAO_RADIUS (m)
        float groundStrength = 0.75f; // #137: the SSAO pass's grounding term, RAYLIBGAME_GROUNDING_STRENGTH (0: off)
        // Hi-Z (#134): a min-depth pyramid (reverse-Z: min = farthest) of the resolved depth, built at the end of each frame
        // for the next frame's terrain occlusion cull, with the view-projection that depth was drawn with.
        bool hiz = true;                          // RAYLIBGAME_HIZ=0: off
        GLuint hizTex = 0, hizProg = 0;
        int hizLevels = 0;
        Matrix hizPendingVP{}, hizVP{};           // this frame's (set as it starts) / the pyramid's frame's
        bool hizPending = false, hizValid = false;
        long long frame = 0, hizFrame = -1;    // frames ended; the frame the pyramid was built in
        GLuint prog = 0, vao = 0;
        int w = 0, h = 0, samples = 0;
        // HDR (#131): an RGBA16F scene, so values over 1 survive to the composite, which tonemaps them (and auto-exposure
        // measures the scene, kCsExposure). RAYLIBGAME_HDR=0: the old RGBA8 target, copied as it is.
        bool hdr = true, autoExposure = true;
        int tonemap = 0;                       // tonemap: 0 knee (today's look up to the knee, highlights roll off), 1 Khronos PBR Neutral, 2 AgX approx, 4 ACES, 5 clip (#3712; 3 free)
        float knee = 0.8f, key = 0.35f, eMin = 0.35f, eMax = 1.0f, tau = 1.5f;
        float brightnessEV = getenv("RAYLIBGAME_BRIGHTNESS") ? std::clamp((float)atof(getenv("RAYLIBGAME_BRIGHTNESS")), -1.0f, 1.0f) : 0.0f; // (#1166) Settings > Brightness (stops); RAYLIBGAME_BRIGHTNESS for captures
        GLuint expProg = 0, expBuf = 0;         // the exposure (and the measured luminance) in a 2-float SSBO
        GLint locTonemap = -1, locKnee = -1, locDt = -1, locKey = -1, locEMin = -1, locEMax = -1, locTau = -1;
        GLuint gradeTex = 0; bool gradeOn = false; GLint locGradeLut = -1, locGradeOn = -1; // (#3712) grading LUT on GL_TEXTURE3, off (unset) by default
        GLint locDither = -1, locUpDither = -1;  // (#4849) ditherOn in the composite and in the upscale pass
        // Bloom (#140): a dual-filter (Kawase) chain on the linear scene, kBloomLevels from half size, mixed into the
        // composite before exposure and tonemapping (energy-conserving: lerp toward the blur by bloomStrength, no threshold).
        bool bloom = true;
        float bloomStrength = 0.04f;
        static constexpr int kBloomLevels = 6;
        GLuint bloomTex[kBloomLevels] = {}, bloomFbo[kBloomLevels] = {};
        int bloomW[kBloomLevels] = {}, bloomH[kBloomLevels] = {};
        GLuint downProg = 0, upProg = 0;
        // (#1610) Anti-aliasing: the scene's sample count (Settings; -1: the window's, as before) and FXAA (the composite
        // into an LDR texture, then FXAA to the window). samplesDirty: re-create the target at the next Begin.
        int aaSamples = -1;
        bool fxaa = false, samplesDirty = false, aaForced = false;
        GLuint ldrFbo = 0, ldrTex = 0, fxaaProg = 0;
        int ldrW = 0, ldrH = 0;
        bool coverage = false; // (#2581) SceneTarget_ClearCoverage ran this frame: the composite reads alpha as coverage
        // (#3383) Render scale: the scene is w x h = round(out x scale); the last pass draws it to the outW x outH window.
        float scale = 1.0f;
        bool scaleForced = false;
        int outW = 0, outH = 0;
        GLuint upProgRs = 0; // the upscale pass (Catmull-Rom / bilinear); the FXAA pass upscales when FXAA is on
        // (#3410, #1924 B1) TAA groundwork. RAYLIBGAME_TAA_JITTER=1 jitters the scene's projection by a Halton offset (render
        // pixels) and keeps the previous camera in the ground body's frame; nothing resolves it yet (B2), and with the
        // switch off none of this runs. The index counts frames ended since the last reset (not the clock: reproducible).
        int taaIndex = 0, taaJitterIndex = -1;    // the frame index; the index the last jitter was drawn with (-1: none yet)
        float taaJitter[2] = { 0.0f, 0.0f };      // this frame's offset, render pixels
        bool taaJittered = false;                 // ApplyProjection jittered this frame (until End): the plain matrix below is live
        Matrix plainProj{};                       // the projection before the jitter
        bool taaResetPending = true;              // the next frame has no usable history (start, re-create, cut, explicit reset)
        bool taaHistoryValid = false;             // this frame's reprojection matches a previous frame
        Taa::Stored taaPrev;                      // last frame's camera, body-local
        Matrix taaReproj{};                       // this frame's clip -> previous frame's clip (valid when taaHistoryValid)
        // (#3430, #1924 B2) The resolve: Anti-aliasing mode TAA. Two history textures at the output size (#4268 B4) (the last resolve and the
        // one being written); the resolve pass (resources/post/taa.fs) runs after the composite and its result is what the window
        // (or the upscale pass) shows. Nothing here is created or touched with the mode off.
        bool taaMode = false;                     // --aa taa / Settings: jitter, resolve, no MSAA
        GLuint taaTex[2] = {}, taaFbo[2] = {};    // R11F_G11F_B10F, linear filter
        int taaRead = 0;                          // which one holds the last resolve
        bool taaHistTexValid = false;             // taaTex[taaRead] has been written since the target was created
        bool taaResolved = false;                 // the last frame ran the resolve
        int taaHistW = 0, taaHistH = 0; // (#4268 B4)
        GLuint taaDepthTex = 0;                   // (#4829) the last resolve's depth, render size (made with the history)
        float taaDepthJitter[2] = { 0.0f, 0.0f }; // the jitter it was drawn with
    } S;
    HotShader taaShader{ "resources/post/taa.vs", "resources/post/taa.fs" }; // hot-reloaded like the world shaders
    constexpr GLuint kExposureBinding = 5; // SSBO binding, left bound after the frame (#3043; no other user today)

    // A fullscreen triangle sampling the resolved scene. Drawing (not blitting) to the window works whatever
    // its format and sample count: a multisampled blit needs identical formats and sample counts on both
    // sides, which only some drivers' default framebuffers happen to match (PR #156 review).
    const char* kVs = "#version 330\nout vec2 uv;\nvoid main() { vec2 p = vec2((gl_VertexID << 1) & 2, gl_VertexID & 2); uv = p; gl_Position = vec4(p * 2.0 - 1.0, 0.0, 1.0); }\n";
    const char* kFs = "#version 330\nin vec2 uv;\nuniform sampler2D scene;\nout vec4 color;\nvoid main() { color = texture(scene, uv); }\n";
    // (#1610) FXAA (Lottes' compact form): on the tonemapped, display-encoded image. Low-contrast pixels pass unchanged;
    // edges blend along the direction the luma gradient gives, up to 8 pixels.
    const char* kFsFxaa = R"(#version 330
in vec2 uv;
uniform sampler2D src;
uniform vec2 rcpFrame;
out vec4 color;
float luma(vec3 c) { return dot(c, vec3(0.299, 0.587, 0.114)); }
void main() {
    vec3 m = texture(src, uv).rgb;
    vec3 nw = texture(src, uv + vec2(-1.0, -1.0) * rcpFrame).rgb, ne = texture(src, uv + vec2(1.0, -1.0) * rcpFrame).rgb;
    vec3 sw = texture(src, uv + vec2(-1.0, 1.0) * rcpFrame).rgb, se = texture(src, uv + vec2(1.0, 1.0) * rcpFrame).rgb;
    float lM = luma(m), lNW = luma(nw), lNE = luma(ne), lSW = luma(sw), lSE = luma(se);
    float lMin = min(lM, min(min(lNW, lNE), min(lSW, lSE))), lMax = max(lM, max(max(lNW, lNE), max(lSW, lSE)));
    if (lMax - lMin < max(0.0312, lMax * 0.125)) { color = vec4(m, 1.0); return; }
    vec2 dir = vec2(-((lNW + lNE) - (lSW + lSE)), (lNW + lSW) - (lNE + lSE));
    float reduce = max((lNW + lNE + lSW + lSE) * (0.25 / 8.0), 1.0 / 128.0);
    float rcpMin = 1.0 / (min(abs(dir.x), abs(dir.y)) + reduce);
    dir = clamp(dir * rcpMin, vec2(-8.0), vec2(8.0)) * rcpFrame;
    vec3 a = 0.5 * (texture(src, uv + dir * (1.0 / 3.0 - 0.5)).rgb + texture(src, uv + dir * (2.0 / 3.0 - 0.5)).rgb);
    vec3 b = a * 0.5 + 0.25 * (texture(src, uv - dir * 0.5).rgb + texture(src, uv + dir * 0.5).rgb);
    float lB = luma(b);
    color = vec4(lB < lMin || lB > lMax ? a : b, 1.0);
}
)";
    // (#3383) Upscale from the render-scale target (the tonemapped, display-encoded image, linear filtering): Catmull-Rom
    // through 5 bilinear taps (the corners' weights are dropped), or one bilinear tap (bicubic = 0).
    const char* kFsUpscale = R"(#version 330
in vec2 uv;
uniform sampler2D src;
uniform int bicubic;
uniform int ditherOn; // (#4849) 1: src has more than 8 bits (the TAA history), so this write dithers
out vec4 color;
vec3 dither() { // (#4849) static interleaved gradient noise, +/-0.5 of an 8-bit step
    return vec3(ditherOn == 1 ? (fract(52.9829189 * fract(dot(gl_FragCoord.xy, vec2(0.06711056, 0.00583715)))) - 0.5) / 255.0 : 0.0);
}
void main() {
    if (bicubic == 0) { color = vec4(texture(src, uv).rgb + dither(), 1.0); return; }
    vec2 sz = vec2(textureSize(src, 0));
    vec2 pos = uv * sz;
    vec2 c = floor(pos - 0.5) + 0.5;
    vec2 f = pos - c;
    vec2 w0 = f * (-0.5 + f * (1.0 - 0.5 * f));
    vec2 w1 = 1.0 + f * f * (-2.5 + 1.5 * f);
    vec2 w2 = f * (0.5 + f * (2.0 - 1.5 * f));
    vec2 w3 = f * f * (-0.5 + 0.5 * f);
    vec2 w12 = w1 + w2;
    vec2 t0 = (c - 1.0) / sz, t3 = (c + 2.0) / sz, t12 = (c + w2 / w12) / sz;
    vec3 r = texture(src, vec2(t12.x, t0.y)).rgb * (w12.x * w0.y)
           + texture(src, vec2(t0.x, t12.y)).rgb * (w0.x * w12.y)
           + texture(src, t12).rgb * (w12.x * w12.y)
           + texture(src, vec2(t3.x, t12.y)).rgb * (w3.x * w12.y)
           + texture(src, vec2(t12.x, t3.y)).rgb * (w12.x * w3.y);
    float wsum = w12.x * w0.y + w0.x * w12.y + w12.x * w12.y + w3.x * w12.y + w12.x * w3.y;
    color = vec4(max(r / wsum, 0.0) + dither(), 1.0);
}
)";
    // HDR composite (#131). The world shaders still write display-encoded colour (pow 1/2.2, and the atmosphere, sky,
    // particles and raylib's default shader write display colour as they always did), now unclamped in RGBA16F. So: decode,
    // expose, tonemap, encode. Blending and MSAA stay where they were (display space), so nothing else changes.
    // Hi-Z pyramid (#134): level 0 from the resolved depth, each next level the min (= farthest, reverse-Z) of the 2x2 (3 wide
    // at an odd edge) under it, so a texel never claims an occluder nearer than all the depth it covers.
    const char* kCsHiZ = R"(#version 430
layout(local_size_x = 8, local_size_y = 8) in;
uniform int fromDepth;
uniform sampler2D depthSrc;
layout(r32f, binding = 0) uniform readonly image2D src;
layout(r32f, binding = 1) uniform writeonly image2D dst;
uniform ivec2 srcSize;
uniform ivec2 dstSize;
void main() {
    ivec2 p = ivec2(gl_GlobalInvocationID.xy);
    if (p.x >= dstSize.x || p.y >= dstSize.y) return;
    if (fromDepth == 1) { imageStore(dst, p, vec4(texelFetch(depthSrc, p, 0).r)); return; }
    int ex = ((srcSize.x & 1) == 1 && p.x == dstSize.x - 1) ? 3 : 2;
    int ey = ((srcSize.y & 1) == 1 && p.y == dstSize.y - 1) ? 3 : 2;
    float m = 1e30;
    for (int y = 0; y < ey; ++y)
        for (int x = 0; x < ex; ++x) m = min(m, imageLoad(src, min(p * 2 + ivec2(x, y), srcSize - 1)).r);
    imageStore(dst, p, vec4(m));
}
)";
    const char* kFsHdr = R"(#version 430
in vec2 uv;
uniform sampler2D scene;
uniform int tonemap;
uniform float knee;
uniform sampler2D gradeLut; // (#3712) 1024x32 grading LUT, GL_TEXTURE3
uniform int gradeOn;        // (#3712) 1: apply gradeLut after the tonemap
uniform float brightnessEV; // (#1166) Settings > Brightness: an exposure offset in stops (0: as tuned)
uniform int nanDebug; // RAYLIBGAME_NAN_CHECK=1: non-finite pixels in magenta (#402)
uniform int coverageOn; // (#2581) 1: the scene's alpha is the translucent coverage (SceneTarget_ClearCoverage this frame)
uniform sampler2D bloomTex; // #140: the blur chain's top level (linear), 0 strength = none
uniform float bloomStrength;
uniform float bloomLevels;
uniform int ditherOn; // (#4849) 0 when TAA follows: the upscale pass dithers then
layout(std430, binding = 5) readonly buffer Exposure { float exposure; float lum; float bad; };
out vec4 color;
vec3 kneeCurve(vec3 x) { // identity up to the knee, then an exponential shoulder towards 1 (slope 1 at the knee)
    vec3 over = max(x - knee, 0.0);
    return min(x, vec3(knee)) + (1.0 - knee) * (1.0 - exp(-over / (1.0 - knee)));
}
vec3 aces(vec3 x) { // Narkowicz's fit, with its usual 0.6 pre-scale
    x *= 0.6;
    return clamp((x * (2.51 * x + 0.03)) / (x * (2.43 * x + 0.59) + 0.14), 0.0, 1.0);
}
vec3 khronosNeutral(vec3 color) { // Khronos PBR Neutral (#3712): analytic, no LUT; output stays in 0..1
    const float startCompression = 0.8 - 0.04;
    const float desaturation = 0.04;
    float x = min(color.r, min(color.g, color.b));
    float offset = x < 0.08 ? x - 6.25 * x * x : 0.04;
    color -= offset;
    float peak = max(color.r, max(color.g, color.b));
    if (peak < startCompression) return color;
    const float d = 1. - startCompression;
    float newPeak = 1. - d * d / (peak + d - startCompression);
    color *= newPeak / peak;
    float g = 1. - 1. / (desaturation * (peak - newPeak) + 1.);
    return mix(color, vec3(newPeak), g);
}
vec3 agxApprox(vec3 x) { // (#3712) compact analytic AgX-style approximation, NOT the full AgX LUT pipeline:
    // log2 encode + a smoothstep S-curve over the EV range [-8, +4] (linear 0.0039..16.0); output display-referred 0..1
    const float kLo = -8.0; // EV: linear 0.0039 maps to 0 (blacks)
    const float kHi = 4.0;  // EV: linear 16.0 maps to 1 (white point)
    vec3 n = clamp((log2(max(x, vec3(1e-6))) - kLo) / (kHi - kLo), 0.0, 1.0);
    return pow(n * n * (3.0 - 2.0 * n), vec3(2.2)); // smoothstep, then to linear: the composite applies the display gamma after
}
// Contact shadows (#137): a short march toward the sun through the resolved depth catches what the shadow maps' texels
// miss up close (stones on the ground, grass bases, part edges, feet). View-space positions from reverse-Z depth
// (d = near / -z); sun-facing pixels within 30 m only; darkens the lit colour by contactStrength (0: off).
uniform sampler2D depthTex;
uniform float contactStrength;
uniform vec3 sunView;   // toward the sun, view space
uniform vec3 projP;     // m0, m5, near
vec3 viewAt(vec2 uv, float d) { float z = -projP.z / max(d, 1e-9); vec2 ndc = uv * 2.0 - 1.0; return vec3(ndc.x * -z / projP.x, ndc.y * -z / projP.y, z); }
float contactShadow() {
    vec2 size = vec2(textureSize(depthTex, 0));
    vec2 uv = gl_FragCoord.xy / size;
    float d0 = texelFetch(depthTex, ivec2(gl_FragCoord.xy), 0).r;
    vec3 p = viewAt(uv, max(d0, 1e-6));
    vec3 dn = cross(dFdx(p), dFdy(p));                          // before any branch: derivatives need uniform flow
    if (d0 <= 0.0) return 1.0;                                  // sky
    float dist = -p.z;
    if (dist > 30.0 || dot(dn, dn) < 1e-20) return 1.0;
    vec3 n = normalize(dn);
    if (dot(n, -p) < 0.0) n = -n;                               // toward the camera
    float facing = dot(n, sunView);
    if (facing <= 0.03) return 1.0;                             // turned away: the sun term is dark already
    float len = mix(0.3, 0.9, clamp(dist / 20.0, 0.0, 1.0));
    float jitter = fract(52.9829189 * fract(dot(gl_FragCoord.xy, vec2(0.06711056, 0.00583715))));
    vec3 start = p + n * (0.01 + 0.002 * dist);
    float occ = 0.0;
    for (int i = 1; i <= 12; ++i) {
        vec3 q = start + sunView * ((float(i) - jitter) / 12.0 * len);
        if (q.z >= -projP.z) break;                             // behind the near plane
        vec2 s = vec2(q.x * projP.x, q.y * projP.y) / -q.z * 0.5 + 0.5;
        if (any(lessThan(s, vec2(0.0))) || any(greaterThan(s, vec2(1.0)))) break;
        float zs = -projP.z / max(texture(depthTex, s).r, 1e-9);
        float diff = zs - q.z;                                  // > 0: the scene there is in front of the ray point
        if (diff > 0.003 + 0.0015 * dist && diff < 0.12 + 0.01 * dist) { occ = 1.0; break; }
    }
    occ *= 1.0 - smoothstep(20.0, 30.0, dist);
    return 1.0 - occ * contactStrength * smoothstep(0.03, 0.25, facing);
}
// Screen-space AO (#933 layer 3), near pass only: a horizon search through the resolved depth (4 directions x 3 steps over
// ssaoRadius metres, turned per pixel by interleaved gradient noise) for the contact detail the baked AO can't know
// (animals, items, players, digs, parts on terrain). Within 25 m, faded out by 35 m. The forward renderer keeps no
// separate ambient buffer, so sun-facing pixels take it at 40% (mostly the ambient share shows it).
uniform float ssaoStrength; // 0: off (RAYLIBGAME_SSAO=0)
uniform float ssaoRadius;   // m (RAYLIBGAME_SSAO_RADIUS)
uniform int ssaoDebug;      // RAYLIBGAME_SSAO_DEBUG=1: the AO term alone, grey; 2: the grounding term alone (#137)
uniform float groundStrength; // #137 (RAYLIBGAME_GROUNDING_STRENGTH; 0: off)
float groundTerm = 1.0;     // ssao()'s grounding factor, kept for the debug view
float ssao() {
    vec2 size = vec2(textureSize(depthTex, 0));
    vec2 uv = gl_FragCoord.xy / size;
    float d0 = texelFetch(depthTex, ivec2(gl_FragCoord.xy), 0).r;
    vec3 p = viewAt(uv, max(d0, 1e-6));
    vec3 dn = cross(dFdx(p), dFdy(p));                          // before any branch: derivatives need uniform flow
    if (d0 <= 0.0) return 1.0;                                  // sky
    float dist = -p.z;
    if (dist > 35.0 || dot(dn, dn) < 1e-20) return 1.0;
    vec3 n = normalize(dn);
    if (dot(n, -p) < 0.0) n = -n;
    float rPx = ssaoRadius * projP.x / dist * 0.5 * size.x;     // the radius on screen (pixels)
    if (rPx < 3.0) return 1.0;
    rPx = min(rPx, 80.0);
    float jitter = fract(52.9829189 * fract(dot(gl_FragCoord.xy, vec2(0.06711056, 0.00583715))));
    float occ = 0.0;
    for (int k = 0; k < 4; ++k) {
        float a = (float(k) + jitter) * 1.5707963;
        vec2 dir = vec2(cos(a), sin(a));
        float horizon = 0.0;                                    // per direction: the highest occluder (HBAO), not a sum
        for (int i = 1; i <= 3; ++i) {
            vec2 s = (gl_FragCoord.xy + dir * rPx * (float(i) - 0.5 * jitter) / 3.0) / size;
            if (any(lessThan(s, vec2(0.0))) || any(greaterThan(s, vec2(1.0)))) break;
            float ds = texture(depthTex, s).r;
            if (ds <= 0.0) continue;
            vec3 v = viewAt(s, ds) - p;
            float l = length(v);
            if (l < 1e-4) continue;
            float fall = 1.0 - clamp(l / ssaoRadius, 0.0, 1.0);   // nothing beyond the radius (no halos behind objects)
            horizon = max(horizon, max(dot(n, v / l) - 0.1, 0.0) * fall);
        }
        occ += horizon;
    }
    occ = clamp(occ / 4.0 * 1.6, 0.0, 1.0);
    occ *= 1.0 - smoothstep(25.0, 35.0, dist);
    float sunFacing = smoothstep(0.05, 0.3, dot(n, sunView)) * (contactStrength > 0.0 ? 1.0 : 0.0);
    // Grounding (#137): the dark line where something sits on the ground, whatever the sun angle. The wide search
    // above is cut to 40% on sunlit pixels, which is exactly where those contacts are; this one looks only 0.25 m
    // around (4 directions x 3 steps) and applies in full. Only one or two directions face a wall at its base, so the
    // sum is scaled up rather than averaged. No per-pixel jitter: with no blur pass it speckles grass, and at 0.25 m
    // fixed taps show no banding. Within 10 m, faded out by 15 m.
    float gPx = 0.25 * projP.x / dist * 0.5 * size.x;
    float g = 0.0;
    if (groundStrength > 0.0 && gPx >= 2.0 && dist < 15.0) {
        gPx = min(gPx, 40.0);
        for (int k = 0; k < 4; ++k) {
            float a = (float(k) + 0.5) * 1.5707963;             // the diagonals
            vec2 dir = vec2(cos(a), sin(a));
            float horizon = 0.0;
            for (int i = 1; i <= 3; ++i) {
                vec2 s = (gl_FragCoord.xy + dir * gPx * float(i) / 3.0) / size;
                if (any(lessThan(s, vec2(0.0))) || any(greaterThan(s, vec2(1.0)))) break;
                float ds = texture(depthTex, s).r;
                if (ds <= 0.0) continue;
                vec3 v = viewAt(s, ds) - p;
                float l = length(v);
                if (l < 1e-4) continue;
                float r = clamp(l / 0.25, 0.0, 1.0);
                horizon = max(horizon, max(dot(n, v / l) - 0.1, 0.0) * (1.0 - r * r)); // 0.1: gentle slopes stay unshaded
            }
            g += horizon;
        }
        g = clamp(g / 4.0 * 3.0, 0.0, 1.0) * (1.0 - smoothstep(10.0, 15.0, dist));
    }
    groundTerm = 1.0 - g * ssaoStrength * groundStrength;
    return (1.0 - occ * ssaoStrength * mix(1.0, 0.4, sunFacing)) * groundTerm;
}
void main() {
    vec4 sc = texelFetch(scene, ivec2(gl_FragCoord.xy), 0);
    vec3 c = sc.rgb;
    if (any(isnan(c)) || any(isinf(c))) { if (nanDebug == 1) { color = vec4(1.0, 0.0, 1.0, 1.0); return; } c = vec3(0.0); } // ~0.1% of pixels are NaN / Inf (#402); RGBA8 stored them as 0
    vec3 lin = pow(max(c, vec3(0.0)), vec3(2.2));
    // (#2581 PR 2) Translucent coverage: glass and fields write no depth, so the AO below is the surface's behind them;
    // it fades where they cover the pixel.
    float cover = coverageOn == 1 && !isnan(sc.a) ? clamp(sc.a, 0.0, 1.0) : 0.0;
    if (contactStrength > 0.0) lin *= mix(contactShadow(), 1.0, cover);
    if (ssaoDebug == 1) { color = vec4(vec3(ssaoStrength > 0.0 ? mix(ssao(), 1.0, cover) : 1.0), 1.0); return; }
    if (ssaoDebug == 2) { if (ssaoStrength > 0.0) ssao(); color = vec4(vec3(groundTerm), 1.0); return; }
    if (ssaoStrength > 0.0) lin *= mix(ssao(), 1.0, cover); // #933
    if (bloomStrength > 0.0) lin = mix(lin, texture(bloomTex, gl_FragCoord.xy / vec2(textureSize(scene, 0))).rgb / bloomLevels, bloomStrength); // #140
    lin = lin * (exposure > 0.0 ? exposure : 1.0) * exp2(brightnessEV); // (#1166) the player's brightness
    vec3 t = tonemap == 1 ? khronosNeutral(lin) : tonemap == 2 ? agxApprox(lin) : tonemap == 4 ? aces(lin) : tonemap == 5 ? min(lin, vec3(1.0)) : kneeCurve(lin); // (#3712) 0 knee, 1 Khronos neutral, 2 AgX approx, 4 ACES, 5 clip
    color = vec4(pow(t, vec3(1.0 / 2.2)), 1.0);
    if (gradeOn == 1) { vec3 gc = clamp(color.rgb, 0.0, 1.0); float fb = gc.b * 31.0; int b0 = int(floor(fb)); int b1 = min(b0 + 1, 31); float u = (float(b0) * 32.0 + gc.r * 31.0 + 0.5) / 1024.0; float v = (gc.g * 31.0 + 0.5) / 32.0; color.rgb = mix(texture(gradeLut, vec2(u, v)).rgb, texture(gradeLut, vec2((float(b1) * 32.0 + gc.r * 31.0 + 0.5) / 1024.0, v)).rgb, fb - float(b0)); } // (#3712) trilinear: LINEAR inside a blue slice, mixed across adjacent slices
    // (#4849) Static (no time term: captures repeat) interleaved gradient noise, +/-0.5 of an 8-bit step, against banding.
    if (ditherOn == 1) color.rgb += (fract(52.9829189 * fract(dot(gl_FragCoord.xy, vec2(0.06711056, 0.00583715)))) - 0.5) / 255.0;
}
)";
    // Bloom blur passes (#140): the dual filter's downsample (centre x4 + four diagonal taps; the first level also decodes
    // the display-encoded scene to linear and drops NaN/Inf) and upsample (a tent of 8 taps), added level by level.
    const char* kFsDown = R"(#version 330
in vec2 uv;
uniform sampler2D src;
uniform vec2 texel;
uniform int decode;
out vec4 color;
vec3 fetch(vec2 p) {
    vec3 c = texture(src, p).rgb;
    if (any(isnan(c)) || any(isinf(c))) c = vec3(0.0);
    c = max(c, vec3(0.0));
    if (decode == 0) return c;
    c = pow(c, vec3(2.2));
    // Fireflies (#452): a few sub-pixel sun glints on water thousands of times brighter than the scene bloomed into
    // big white discs. Cap a pixel's luminance before it spreads.
    float l = dot(c, vec3(0.2126, 0.7152, 0.0722));
    return l > 16.0 ? c * (16.0 / l) : c;
}
// The first level also weights taps by 1 / (1 + luminance) (Karis average): a lone bright pixel can't dominate.
vec3 tap(vec2 p, float w, inout float wsum) {
    vec3 c = fetch(p);
    float k = decode == 1 ? w / (1.0 + dot(c, vec3(0.2126, 0.7152, 0.0722))) : w;
    wsum += k;
    return c * k;
}
void main() {
    vec2 h = texel * 0.5;
    float wsum = 0.0;
    vec3 s = tap(uv, 4.0, wsum) + tap(uv - h, 1.0, wsum) + tap(uv + h, 1.0, wsum) + tap(uv + vec2(h.x, -h.y), 1.0, wsum) + tap(uv - vec2(h.x, -h.y), 1.0, wsum);
    color = vec4(s / max(wsum, 1e-4), 1.0);
}
)";
    const char* kFsUp = R"(#version 330
in vec2 uv;
uniform sampler2D src;
uniform vec2 texel;
out vec4 color;
void main() {
    vec2 h = texel * 0.5;
    vec3 s = texture(src, uv + vec2(-2.0 * h.x, 0.0)).rgb + texture(src, uv + vec2(2.0 * h.x, 0.0)).rgb
           + texture(src, uv + vec2(0.0, -2.0 * h.y)).rgb + texture(src, uv + vec2(0.0, 2.0 * h.y)).rgb
           + 2.0 * (texture(src, uv + h).rgb + texture(src, uv - h).rgb + texture(src, uv + vec2(h.x, -h.y)).rgb + texture(src, uv + vec2(-h.x, h.y)).rgb);
    color = vec4(s / 12.0, 1.0);
}
)";
    // Auto-exposure (#131): the log-average luminance of a 64 x 36 grid of scene samples (one workgroup) -> a target
    // exposure key / L, clamped to [eMin, eMax] (eMax 1: it never brightens, so nights stay as dark as tuned, #369),
    // approached with time constant tau. Not a mip chain: a few NaN / Inf pixels (written as 0 by the old RGBA8 target)
    // poisoned the whole average; here non-finite samples are skipped (and counted).
    const char* kCsExposure = R"(#version 430
layout(local_size_x = 256) in;
uniform sampler2D scene;
uniform float dt, key, eMin, eMax, tau;
layout(std430, binding = 5) buffer Exposure { float exposure; float lum; float bad; };
shared float sumLog[256];
shared float count[256];
shared float badCount[256];
void main() {
    const int GX = 64, GY = 36;
    ivec2 size = textureSize(scene, 0);
    float s = 0.0, n = 0.0, b = 0.0;
    for (int i = int(gl_LocalInvocationIndex); i < GX * GY; i += 256) {
        ivec2 q = ivec2((vec2(i % GX, i / GX) + 0.5) / vec2(GX, GY) * vec2(size));
        vec3 c = texelFetch(scene, q, 0).rgb;
        if (any(isnan(c)) || any(isinf(c))) { b += 1.0; continue; }
        vec3 lin = pow(max(c, vec3(0.0)), vec3(2.2));
        s += log(max(dot(lin, vec3(0.2126, 0.7152, 0.0722)), 1e-4));
        n += 1.0;
    }
    sumLog[gl_LocalInvocationIndex] = s;
    count[gl_LocalInvocationIndex] = n;
    badCount[gl_LocalInvocationIndex] = b;
    barrier();
    for (uint k = 128u; k > 0u; k >>= 1) {
        if (gl_LocalInvocationIndex < k) {
            sumLog[gl_LocalInvocationIndex] += sumLog[gl_LocalInvocationIndex + k];
            count[gl_LocalInvocationIndex] += count[gl_LocalInvocationIndex + k];
            badCount[gl_LocalInvocationIndex] += badCount[gl_LocalInvocationIndex + k];
        }
        barrier();
    }
    if (gl_LocalInvocationIndex == 0u) {
        float badN = badCount[0], goodN = count[0];
        float L = goodN > 0.0 ? exp(sumLog[0] / goodN) : key;
        float target = clamp(key / L, eMin, eMax);
        exposure = exposure <= 0.0 ? target : mix(target, exposure, exp(-dt / tau));
        lum = L;
        bad = badN;
    }
}
)";

    void Release() {
        if (S.fbo) glDeleteFramebuffers(1, &S.fbo);
        if (S.resolveFbo) glDeleteFramebuffers(1, &S.resolveFbo);
        GLuint rb[] = { S.color, S.depth };
        if (S.color || S.depth) glDeleteRenderbuffers(2, rb);
        if (S.resolveTex) glDeleteTextures(1, &S.resolveTex);
        if (S.depthFbo) glDeleteFramebuffers(1, &S.depthFbo);
        if (S.depthTex) glDeleteTextures(1, &S.depthTex);
        if (S.hizTex) glDeleteTextures(1, &S.hizTex);
        if (S.ldrFbo) glDeleteFramebuffers(1, &S.ldrFbo); // (#1610)
        if (S.ldrTex) glDeleteTextures(1, &S.ldrTex);
        S.ldrFbo = S.ldrTex = 0; S.ldrW = S.ldrH = 0;
        for (int i = 0; i < 2; ++i) { // (#3430) the TAA history
            if (S.taaFbo[i]) glDeleteFramebuffers(1, &S.taaFbo[i]);
            if (S.taaTex[i]) glDeleteTextures(1, &S.taaTex[i]);
            S.taaFbo[i] = S.taaTex[i] = 0;
        }
        if (S.taaDepthTex) glDeleteTextures(1, &S.taaDepthTex);
        S.taaDepthTex = 0;
        S.taaHistTexValid = false; S.taaRead = 0;
        S.fbo = S.color =S.depth = S.resolveFbo = S.resolveTex = S.depthFbo = S.depthTex = S.hizTex = 0; S.hizValid = false;
        S.w = S.h = 0;
        for (int i = 0; i < State::kBloomLevels; ++i) {
            if (S.bloomFbo[i]) glDeleteFramebuffers(1, &S.bloomFbo[i]);
            if (S.bloomTex[i]) glDeleteTextures(1, &S.bloomTex[i]);
            S.bloomFbo[i] = S.bloomTex[i] = 0;
        }
    }

    // (#1610) The LDR texture FXAA reads (RGBA8, linear filtering), at the target's size; made when first needed.
    bool EnsureLdr() {
        if (S.ldrFbo && S.ldrW == S.w && S.ldrH == S.h) return true;
        if (S.ldrFbo) glDeleteFramebuffers(1, &S.ldrFbo);
        if (S.ldrTex) glDeleteTextures(1, &S.ldrTex);
        glGenTextures(1, &S.ldrTex);
        glBindTexture(GL_TEXTURE_2D, S.ldrTex);
        GpuMemTag gm_("scene target"); // VRAM accounting (#302)
        glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA8, S.w, S.h, 0, GL_RGBA, GL_UNSIGNED_BYTE, nullptr);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
        glBindTexture(GL_TEXTURE_2D, 0);
        glGenFramebuffers(1, &S.ldrFbo);
        glBindFramebuffer(GL_FRAMEBUFFER, S.ldrFbo);
        glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, S.ldrTex, 0);
        const bool ok = glCheckFramebufferStatus(GL_FRAMEBUFFER) == GL_FRAMEBUFFER_COMPLETE;
        glBindFramebuffer(GL_FRAMEBUFFER, 0);
        if (!ok) { glDeleteFramebuffers(1, &S.ldrFbo); glDeleteTextures(1, &S.ldrTex); S.ldrFbo = S.ldrTex = 0; S.fxaa = false; LOG_WARN("SceneTarget", "FXAA target incomplete: FXAA off\n"); return false; }
        S.ldrW = S.w; S.ldrH = S.h;
        return true;
    }

    // (#3430) The two TAA history textures at the output size (#4268 B4) (made with the target, released with it: no allocation in a still
    // frame). R11F_G11F_B10F: float, no alpha, 4 bytes a pixel; an RGBA8 history would band as it accumulates.
    bool EnsureTaaHistory() {
        int hw = 0, hh = 0;
        TaaHistorySize(S.w, S.h, S.outW, S.outH, hw, hh); // (#4268 B4)
        if (S.taaFbo[0] && S.taaFbo[1] && S.taaHistW == hw && S.taaHistH == hh) return true;
        for (int i = 0; i < 2; ++i) { // (#4268 B4) a size change re-creates
            if (S.taaFbo[i]) glDeleteFramebuffers(1, &S.taaFbo[i]);
            if (S.taaTex[i]) glDeleteTextures(1, &S.taaTex[i]);
            S.taaFbo[i] = S.taaTex[i] = 0;
        }
        for (int i = 0; i < 2; ++i) {
            glGenTextures(1, &S.taaTex[i]);
            glBindTexture(GL_TEXTURE_2D, S.taaTex[i]);
            GpuMemTag gm_("scene target"); // VRAM accounting (#302)
            glTexImage2D(GL_TEXTURE_2D, 0, GL_R11F_G11F_B10F, hw, hh, 0, GL_RGB, GL_FLOAT, nullptr);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
            glBindTexture(GL_TEXTURE_2D, 0);
            glGenFramebuffers(1, &S.taaFbo[i]);
            glBindFramebuffer(GL_FRAMEBUFFER, S.taaFbo[i]);
            glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, S.taaTex[i], 0);
        }
        const bool ok = glCheckFramebufferStatus(GL_FRAMEBUFFER) == GL_FRAMEBUFFER_COMPLETE; // (the second one; the formats are the same)
        glBindFramebuffer(GL_FRAMEBUFFER, 0);
        S.taaHistTexValid = false; S.taaRead = 0; S.taaHistW = hw; S.taaHistH = hh;
        if (ok) { // (#4829) last frame's depth: depthTex's format, at the render size (it changes only with the target)
            if (S.taaDepthTex) glDeleteTextures(1, &S.taaDepthTex);
            glGenTextures(1, &S.taaDepthTex);
            glBindTexture(GL_TEXTURE_2D, S.taaDepthTex);
            GpuMemTag gm_("scene target");
            glTexImage2D(GL_TEXTURE_2D, 0, GL_DEPTH32F_STENCIL8, S.w, S.h, 0, GL_DEPTH_STENCIL, GL_FLOAT_32_UNSIGNED_INT_24_8_REV, nullptr);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_COMPARE_MODE, GL_NONE);
            glBindTexture(GL_TEXTURE_2D, 0);
        }
        if (!ok) {
            for (int i = 0; i < 2; ++i) { glDeleteFramebuffers(1, &S.taaFbo[i]); glDeleteTextures(1, &S.taaTex[i]); S.taaFbo[i] = S.taaTex[i] = 0; }
            LOG_WARN("SceneTarget", "TAA history target incomplete: no TAA\n");
            return false;
        }
        return true;
    }

    // The bloom levels (#140): half, quarter, ... size, RGBA16F, linear filtering.
    void CreateBloom(int w, int h) {
        for (int i = 0; i < State::kBloomLevels; ++i) {
            w = std::max(1, w / 2); h = std::max(1, h / 2);
            S.bloomW[i] = w; S.bloomH[i] = h;
            glGenTextures(1, &S.bloomTex[i]);
            glBindTexture(GL_TEXTURE_2D, S.bloomTex[i]);
            GpuMemTag gm196_("bloom"); // VRAM accounting (#302)
            glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA16F, w, h, 0, GL_RGBA, GL_HALF_FLOAT, nullptr);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
            glGenFramebuffers(1, &S.bloomFbo[i]);
            glBindFramebuffer(GL_FRAMEBUFFER, S.bloomFbo[i]);
            glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, S.bloomTex[i], 0);
        }
        glBindTexture(GL_TEXTURE_2D, 0);
        glBindFramebuffer(GL_FRAMEBUFFER, 0);
    }

    // The bloom chain (#140): down from the resolved scene (decoded to linear) through the levels, then back up adding
    // each smaller level into the next larger one; level 0 ends as the sum (the composite divides by the count).
    void RunBloom() {
        auto pass = [&](GLuint prog, GLuint src, int srcW, int srcH, int dst, bool decode) {
            glBindFramebuffer(GL_FRAMEBUFFER, S.bloomFbo[dst]);
            glViewport(0, 0, S.bloomW[dst], S.bloomH[dst]);
            glUseProgram(prog);
            glActiveTexture(GL_TEXTURE0);
            glBindTexture(GL_TEXTURE_2D, src);
            glUniform1i(glGetUniformLocation(prog, "src"), 0);
            glUniform2f(glGetUniformLocation(prog, "texel"), 1.0f / srcW, 1.0f / srcH);
            const GLint dl = glGetUniformLocation(prog, "decode");
            if (dl >= 0) glUniform1i(dl, decode ? 1 : 0);
            glDrawArrays(GL_TRIANGLES, 0, 3);
        };
        glBindVertexArray(S.vao);
        glDisable(GL_DEPTH_TEST);
        glDisable(GL_CULL_FACE);
        glDisable(GL_BLEND);
        pass(S.downProg, S.resolveTex, S.w, S.h, 0, true); // (#3041) sampled with filtering: resolveTex is linear since Create
        for (int i = 1; i < State::kBloomLevels; ++i) pass(S.downProg, S.bloomTex[i - 1], S.bloomW[i - 1], S.bloomH[i - 1], i, false);
        glEnable(GL_BLEND);
        glBlendFunc(GL_ONE, GL_ONE);
        for (int i = State::kBloomLevels - 1; i > 0; --i) pass(S.upProg, S.bloomTex[i], S.bloomW[i], S.bloomH[i], i - 1, false);
        glDisable(GL_BLEND);
        glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA); // rlgl's default
        glBindFramebuffer(GL_FRAMEBUFFER, 0);
        glBindVertexArray(0);
    }

    // RAYLIBGAME_TAA_JITTER: unset -1 (follows the TAA mode), 1 (jitter and history bookkeeping without a resolve, B1's switch),
    // 0 (in TAA mode: the jitter is held at zero offset, for A/B and still pictures; the resolve runs).
    int JitterEnv() {
        static const int v = [] { const char* e = getenv("RAYLIBGAME_TAA_JITTER"); return e && e[0] ? (EnvFlag("RAYLIBGAME_TAA_JITTER") ? 1 : 0) : -1; }();
        return v;
    }
    // The TAA bookkeeping runs: the frame index, the jitter and the previous camera (#3410: RAYLIBGAME_TAA_JITTER=1; #3430: the mode).
    bool TaaOn() { return S.taaMode || JitterEnv() == 1; }

    bool Create(int w, int h) {
        Release();
        S.taaResetPending = true; S.taaIndex = 0; // (#3410) a new target (resize, scale or AA change): no history carries over
        glGenFramebuffers(1, &S.fbo);
        glGenRenderbuffers(1, &S.color);
        glGenRenderbuffers(1, &S.depth);
        glBindRenderbuffer(GL_RENDERBUFFER, S.color);
        const GLenum colorFormat = S.hdr ? GL_RGBA16F : GL_RGBA8;
        GpuMemTag gm249_("scene target"); // VRAM accounting (#302)
        if (S.samples > 1) glRenderbufferStorageMultisample(GL_RENDERBUFFER, S.samples, colorFormat, w, h);
        else glRenderbufferStorage(GL_RENDERBUFFER, colorFormat, w, h);
        glBindRenderbuffer(GL_RENDERBUFFER, S.depth);
        if (S.samples > 1) glRenderbufferStorageMultisample(GL_RENDERBUFFER, S.samples, GL_DEPTH32F_STENCIL8, w, h);
        else glRenderbufferStorage(GL_RENDERBUFFER, GL_DEPTH32F_STENCIL8, w, h);
        glBindRenderbuffer(GL_RENDERBUFFER, 0);
        glBindFramebuffer(GL_FRAMEBUFFER, S.fbo);
        glFramebufferRenderbuffer(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_RENDERBUFFER, S.color);
        glFramebufferRenderbuffer(GL_FRAMEBUFFER, GL_DEPTH_STENCIL_ATTACHMENT, GL_RENDERBUFFER, S.depth);
        GLenum status = glCheckFramebufferStatus(GL_FRAMEBUFFER);
        // The resolve target: the same format, single-sampled (a valid multisample resolve on any driver). HDR: with a
        // mip chain, whose top level is the scene's average for auto-exposure.
        glGenTextures(1, &S.resolveTex);
        glBindTexture(GL_TEXTURE_2D, S.resolveTex);
        GpuMemTag gm263_("scene target"); // VRAM accounting (#302)
        if (S.hdr) glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA16F, w, h, 0, GL_RGBA, GL_HALF_FLOAT, nullptr);
        else glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA8, w, h, 0, GL_RGBA, GL_UNSIGNED_BYTE, nullptr);
        // Linear min/mag (#3041): the bloom down pass and the water SSR sample resolveTex with texture(); the composite
        // and the exposure pass fetch texels, so filtering changes nothing for them. RunBloom no longer sets this per frame.
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
        glBindTexture(GL_TEXTURE_2D, 0);
        glGenFramebuffers(1, &S.resolveFbo);
        glBindFramebuffer(GL_FRAMEBUFFER, S.resolveFbo);
        glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, S.resolveTex, 0);
        if (status == GL_FRAMEBUFFER_COMPLETE) status = glCheckFramebufferStatus(GL_FRAMEBUFFER);
        glBindFramebuffer(GL_FRAMEBUFFER, 0);
        if ((S.hdr && (S.contact || S.ssao) || S.hiz) && status == GL_FRAMEBUFFER_COMPLETE) { // (#134: Hi-Z reads it too) // #137: the resolved depth (same format: a valid blit)
            glGenTextures(1, &S.depthTex);
            glBindTexture(GL_TEXTURE_2D, S.depthTex);
            GpuMemTag gmDepth_("scene target"); // VRAM accounting (#302)
            glTexImage2D(GL_TEXTURE_2D, 0, GL_DEPTH32F_STENCIL8, w, h, 0, GL_DEPTH_STENCIL, GL_FLOAT_32_UNSIGNED_INT_24_8_REV, nullptr);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_COMPARE_MODE, GL_NONE);
            glBindTexture(GL_TEXTURE_2D, 0);
            glGenFramebuffers(1, &S.depthFbo);
            glBindFramebuffer(GL_FRAMEBUFFER, S.depthFbo);
            glFramebufferTexture2D(GL_FRAMEBUFFER, GL_DEPTH_STENCIL_ATTACHMENT, GL_TEXTURE_2D, S.depthTex, 0);
            glDrawBuffer(GL_NONE); glReadBuffer(GL_NONE);
            if (glCheckFramebufferStatus(GL_FRAMEBUFFER) != GL_FRAMEBUFFER_COMPLETE) {
                LOG_WARN("SceneTarget", "depth resolve target incomplete: no contact shadows\n");
                glDeleteFramebuffers(1, &S.depthFbo); glDeleteTextures(1, &S.depthTex); S.depthFbo = S.depthTex = 0;
            }
            glBindFramebuffer(GL_FRAMEBUFFER, 0);
        }
        if (status != GL_FRAMEBUFFER_COMPLETE) {
            LOG_WARN("SceneTarget", "framebuffer incomplete (0x%x): reverse-Z off\n", status);
            Release();
            return false;
        }
        S.w = w; S.h = h;
        if (S.hiz && S.depthTex && S.hizProg) { // #134: the Hi-Z pyramid, R32F with a full mip chain (nearest)
            S.hizLevels = 1;
            for (int m = std::max(w, h); m > 1; m >>= 1) ++S.hizLevels;
            glGenTextures(1, &S.hizTex);
            glBindTexture(GL_TEXTURE_2D, S.hizTex);
            GpuMemTag gmHiz_("scene target"); // VRAM accounting (#302)
            glTexStorage2D(GL_TEXTURE_2D, S.hizLevels, GL_R32F, w, h);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST_MIPMAP_NEAREST);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
            glBindTexture(GL_TEXTURE_2D, 0);
        }
        S.hizValid = false;
        if (S.hdr && S.bloom && S.downProg && S.upProg) CreateBloom(w, h); // #140
        LOG_INFO("SceneTarget", "%dx%d, %d samples, float depth, reverse-Z, %s\n", w, h, S.samples,
                    !S.hdr ? "RGBA8 (RAYLIBGAME_HDR=0)" : S.tonemap == 1 ? "HDR, neutral" : S.tonemap == 2 ? "HDR, agx" : S.tonemap == 4 ? "HDR, ACES" : S.tonemap == 5 ? "HDR, clip" : "HDR, knee tonemap");
        return true;
    }

    // glClipControl is core in 4.5 or ARB_clip_control: a non-null proc address alone does not prove the
    // context exposes it.
    bool ClipControlSupported() { return GL_Caps().clipControl; } // 4.5 or ARB_clip_control (glcaps, #286)

    // (#3383) RAYLIBGAME_RENDER_SCALE wins over the setting; "50" and "0.5" both mean half (a value over 1 is a percent).
    float RequestedScale() {
        static const float env = [] {
            const char* v = getenv("RAYLIBGAME_RENDER_SCALE");
            if (!v || !v[0]) return 0.0f;
            const float f = (float)atof(v);
            return f > 1.0f ? f / 100.0f : f;
        }();
        return std::clamp(env > 0.0f ? env : S.scale, 0.25f, 1.0f);
    }
    float EffectiveScale() { return S.upProgRs ? RequestedScale() : 1.0f; } // the upscale shader failed: no scaling
    // The scene's size for an output of ow x oh. 1: the output's own size, untouched.
    void ScaledSize(int ow, int oh, int& w, int& h) {
        const float sc = EffectiveScale();
        w = sc >= 1.0f ? ow : std::max(1, (int)lroundf(ow * sc));
        h = sc >= 1.0f ? oh : std::max(1, (int)lroundf(oh * sc));
    }

    // (#3712) Colour-grading LUT: a 32x32x32 strip as a 1024x32 RGBA8 PNG; red along x inside a tile, green along y, blue by tile.
    constexpr int kGradeLutSide = 32;
    constexpr int kGradeLutWidth = kGradeLutSide * kGradeLutSide; // 1024
    constexpr int kGradeLutHeight = kGradeLutSide; // 32
    bool GradeLutSizeOk(int w, int h) { return w == kGradeLutWidth && h == kGradeLutHeight; }
    // Fills px with the identity strip: kGradeLutWidth*kGradeLutHeight*4 bytes, RGBA, alpha 255; index i maps to (i*255+15)/31.
    void MakeGradeLutIdentity(std::vector<unsigned char>& px) {
        px.assign((size_t)kGradeLutWidth * kGradeLutHeight * 4, 0);
        for (int b = 0; b < kGradeLutSide; ++b)
            for (int g = 0; g < kGradeLutSide; ++g)
                for (int r = 0; r < kGradeLutSide; ++r) {
                    unsigned char* p = &px[((size_t)g * kGradeLutWidth + b * kGradeLutSide + r) * 4];
                    p[0] = (unsigned char)((r * 255 + 15) / 31);
                    p[1] = (unsigned char)((g * 255 + 15) / 31);
                    p[2] = (unsigned char)((b * 255 + 15) / 31);
                    p[3] = 255;
                }
    }

    // (#3712) Writes the identity grading strip (1024x32 RGBA8 PNG) so a grading tool can start from it.
    bool WriteGradeLutIdentity(const char* path) {
        std::vector<unsigned char> px;
        MakeGradeLutIdentity(px);
        Image img{ px.data(), kGradeLutWidth, kGradeLutHeight, 1, PIXELFORMAT_UNCOMPRESSED_R8G8B8A8 };
        return ExportImage(img, path);
    }
    // (#3712) Converts a loaded grading strip to RGBA8 for the GL_RGBA/GL_UNSIGNED_BYTE upload below; LoadImage keeps
    // the PNG's channel count (3-channel RGB, grayscale), so without this the upload reads past the buffer. GL-free.
    void PrepareGradeLutForUpload(Image& img) {
        ImageFormat(&img, PIXELFORMAT_UNCOMPRESSED_R8G8B8A8);
    }
    // (#3712) Loads a 1024x32 grading strip into gradeTex (main thread only); a missing or wrong-size file warns once and is ignored.
    void LoadGradeLut(const char* path) {
        Image img = LoadImage(path);
        if (!img.data || !GradeLutSizeOk(img.width, img.height)) {
            LOG_WARN("SceneTarget", "grading LUT %s: missing or not 1024x32, ignored\n", path);
            if (img.data) UnloadImage(img);
            return;
        }
        PrepareGradeLutForUpload(img);
        glGenTextures(1, &S.gradeTex);
        glBindTexture(GL_TEXTURE_2D, S.gradeTex);
        GpuMemTag gmGrade_("grading LUT"); // VRAM accounting (#302)
        glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA8, img.width, img.height, 0, GL_RGBA, GL_UNSIGNED_BYTE, img.data);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
        glBindTexture(GL_TEXTURE_2D, 0);
        UnloadImage(img);
        S.gradeOn = true;
    }

    // (#3712) RAYLIBGAME_TONEMAP text to the shader's mode numbers; unknown text (including "knee", nullptr) gives 0.
    int TonemapModeFromName(const char* name) {
        if (!name) return 0;
        if (!strcmp(name, "neutral")) return 1;
        if (!strcmp(name, "agx")) return 2;
        if (!strcmp(name, "aces")) return 4;
        if (!strcmp(name, "clip")) return 5;
        return 0;
    }

    // Compile and link one raster program, its time counted in the world-start phase line (#2433).
    unsigned LinkRaster(const char* vsSrc, const char* fsSrc) {
        const StartPhases::Timed timed("shaders-raster-cold", "raster compiles");
        const unsigned v = rlCompileShader(vsSrc, RL_VERTEX_SHADER), f = rlCompileShader(fsSrc, RL_FRAGMENT_SHADER);
        const unsigned p = (v && f) ? rlLoadShaderProgram(v, f) : 0;
        glDeleteShader(v); glDeleteShader(f); // (#3043) raylib leaves them; each goes with its program
        return p;
    }

    unsigned LinkCompute(const char* src) {
        const unsigned cs = rlCompileShader(src, RL_COMPUTE_SHADER);
        const unsigned p = cs ? rlLoadComputeShaderProgram(cs) : 0;
        glDeleteShader(cs); // (#3043)
        return p;
    }

    void LinkBloom() {
        if (!S.bloom || S.downProg) return;
        S.downProg = LinkRaster(kVs, kFsDown);
        S.upProg = LinkRaster(kVs, kFsUp);
        if (!S.downProg || !S.upProg) { LOG_WARN("SceneTarget", "bloom shaders failed: no bloom\n"); S.bloom = false; }
    }

    bool Init() {
        if (S.tried) return S.ok;
        const double t0 = GetTime(); // (#2720) first-draw init timing, printed once on the success path
        S.tried = true;
        if (const char* gradeId = getenv("RAYLIBGAME_GRADE_LUT_IDENTITY")) { // (#3712) write the identity strip at startup
            if (!WriteGradeLutIdentity(gradeId)) LOG_WARN("SceneTarget", "could not write identity grading LUT %s\n", gradeId);
        }
        const char* env = getenv("RAYLIBGAME_REVZ");
        if (env && env[0] == '0') { LOG_INFO("SceneTarget", "off (RAYLIBGAME_REVZ=0)\n"); return false; }
        if (rlGetVersion() != RL_OPENGL_43 || !ClipControlSupported()) { LOG_INFO("SceneTarget", "no clip control: reverse-Z off\n"); return false; }
        S.clipControl = (PfnClipControl)glfwGetProcAddress("glClipControl");
        if (!S.clipControl) S.clipControl = (PfnClipControl)glfwGetProcAddress("glClipControlARB");
        if (!S.clipControl) { LOG_INFO("SceneTarget", "no glClipControl: reverse-Z off\n"); return false; }
        // HDR switches (#131): RAYLIBGAME_HDR=0 (RGBA8, no tonemap), RAYLIBGAME_TONEMAP=knee|neutral|agx|aces|clip,
        // RAYLIBGAME_AUTO_EXPOSURE=0, RAYLIBGAME_EXPOSURE_KEY / _MIN / _MAX, RAYLIBGAME_TONEMAP_KNEE.
        auto envF = [](const char* n, float d) { const char* v = getenv(n); return v && v[0] ? (float)atof(v) : d; };
        S.hdr = EnvFlagOr("RAYLIBGAME_HDR", true); // #3042: "0", "false" or "off" also turn it off
        S.hiz = EnvFlagOr("RAYLIBGAME_HIZ", true); // #134; #3042: "0", "false" or "off" also turn it off
        S.contact = EnvFlagOr("RAYLIBGAME_CONTACT_SHADOWS", S.wantContact); // #137; #3042: "0", "false" or "off" also turn it off
        S.ssao = EnvFlagOr("RAYLIBGAME_SSAO", S.wantSsao); // #933; #3042: "0", "false" or "off" also turn it off
        S.ssaoStrength = envF("RAYLIBGAME_SSAO_STRENGTH", S.ssaoStrength); S.ssaoRadius = envF("RAYLIBGAME_SSAO_RADIUS", S.ssaoRadius);
        S.groundStrength = std::clamp(envF("RAYLIBGAME_GROUNDING_STRENGTH", S.groundStrength), 0.0f, 1.0f); // #137
        if (const char* t = getenv("RAYLIBGAME_TONEMAP")) S.tonemap = TonemapModeFromName(t);
        S.autoExposure = EnvFlagOr("RAYLIBGAME_AUTO_EXPOSURE", true); // #3042: "0", "false" or "off" also turn it off
        S.key = envF("RAYLIBGAME_EXPOSURE_KEY", S.key);
        S.eMin = envF("RAYLIBGAME_EXPOSURE_MIN", S.eMin);
        S.eMax = envF("RAYLIBGAME_EXPOSURE_MAX", S.eMax);
        S.knee = std::clamp(envF("RAYLIBGAME_TONEMAP_KNEE", S.knee), 0.1f, 0.99f);
        if (S.hdr) {
            S.prog = LinkRaster(kVs, kFsHdr);
            S.expProg = LinkCompute(kCsExposure);
            if (!S.prog || !S.expProg) {
                LOG_WARN("SceneTarget", "HDR shaders failed: RGBA8 target\n");
                if (S.prog) rlUnloadShaderProgram(S.prog);
                if (S.expProg) rlUnloadShaderProgram(S.expProg);
                S.prog = S.expProg = 0;
                S.hdr = false;
            } else {
                S.locTonemap = glGetUniformLocation(S.prog, "tonemap");
                S.locKnee = glGetUniformLocation(S.prog, "knee");
                S.locGradeLut = glGetUniformLocation(S.prog, "gradeLut"); // (#3712)
                S.locGradeOn = glGetUniformLocation(S.prog, "gradeOn"); // (#3712)
                if (const char* gradeLut = getenv("RAYLIBGAME_GRADE_LUT")) LoadGradeLut(gradeLut); // (#3712)
                S.locDither = glGetUniformLocation(S.prog, "ditherOn"); // (#4849)
                S.locDt = glGetUniformLocation(S.expProg, "dt");
                S.locKey = glGetUniformLocation(S.expProg, "key");
                S.locEMin = glGetUniformLocation(S.expProg, "eMin");
                S.locEMax = glGetUniformLocation(S.expProg, "eMax");
                S.locTau = glGetUniformLocation(S.expProg, "tau");
                // Bloom (#140): RAYLIBGAME_BLOOM=0 off, RAYLIBGAME_BLOOM_STRENGTH (0.04).
                S.bloom = EnvFlagOr("RAYLIBGAME_BLOOM", S.wantBloom); // #3042: "0", "false" or "off" also turn it off
                S.bloomStrength = std::clamp(envF("RAYLIBGAME_BLOOM_STRENGTH", S.bloomStrength), 0.0f, 1.0f);
                LinkBloom();
                const float init[3] = { S.autoExposure ? 0.0f : 1.0f, 0.0f, 0.0f }; // 0: the first frame takes its target at once
                glGenBuffers(1, &S.expBuf);
                glBindBuffer(GL_SHADER_STORAGE_BUFFER, S.expBuf);
                GpuMemTag gm342_("exposure"); // VRAM accounting (#302)
                glBufferData(GL_SHADER_STORAGE_BUFFER, sizeof init, init, GL_DYNAMIC_COPY);
                glBindBuffer(GL_SHADER_STORAGE_BUFFER, 0);
            }
        }
        if (!S.hdr) {
            S.prog = LinkRaster(kVs, kFs);
        }
        if (!S.prog) { LOG_WARN("SceneTarget", "resolve shader failed: reverse-Z off\n"); return false; }
        S.fxaaProg = LinkRaster(kVs, kFsFxaa); // (#1610)
        S.upProgRs = LinkRaster(kVs, kFsUpscale); // (#3383)
        if (S.upProgRs) S.locUpDither = glGetUniformLocation(S.upProgRs, "ditherOn"); // (#4849)
        glGenVertexArrays(1, &S.vao);
        GLint samples = 0;
        glBindFramebuffer(GL_FRAMEBUFFER, 0);
        glGetIntegerv(GL_SAMPLES, &samples);
        S.samples = samples;
        if (S.aaSamples >= 0) S.samples = S.aaSamples; // (#1610) the Anti-aliasing setting, set before the target existed
        if (const char* e = getenv("RAYLIBGAME_MSAA_SAMPLES")) S.samples = atoi(e); // (#1610) A/B: the scene target's samples, apart from the window's
        { GLint maxS = 0; glGetIntegerv(GL_MAX_SAMPLES, &maxS); S.samples = std::clamp(S.samples, 0, std::max(1, (int)maxS)); }
    if (S.taaMode) S.samples = 0; // (#3430) TAA: one sample per pixel
        if (S.hiz) { // #134
            S.hizProg = LinkCompute(kCsHiZ);
            if (!S.hizProg) { LOG_WARN("SceneTarget", "Hi-Z shader failed: no occlusion culling\n"); S.hiz = false; }
        }
        S.outW = GetRenderWidth(); S.outH = GetRenderHeight();
        int sw, sh; ScaledSize(S.outW, S.outH, sw, sh);
        S.ok = Create(sw, sh);
        LOG_INFO("SceneTarget", "first-draw init: compile and targets in %.1f ms\n", (GetTime() - t0) * 1000.0);
        return S.ok;
    }
}

// --check-shaders: the embedded shaders above, as the compile/link calls made them.
std::vector<ShaderCheck_Unit> SceneTarget_EmbeddedShaders() {
    return {
        { "scenetarget:copy", kVs, kFs },
        { "scenetarget:fxaa", kVs, kFsFxaa },
        { "scenetarget:upscale", kVs, kFsUpscale },
        { "scenetarget:hdr", kVs, kFsHdr },
        { "scenetarget:down", kVs, kFsDown },
        { "scenetarget:up", kVs, kFsUp },
        { "scenetarget:hiz", "", kCsHiZ, true },
        { "scenetarget:exposure", "", kCsExposure, true },
    };
}

void TaaJitterToOutputPixels(float jx, float jy, int renderW, int renderH, int outW, int outH, float& ox, float& oy) {
    ox = outW > 0 && renderW > 0 ? jx * (float)outW / (float)renderW : jx;
    oy = outH > 0 && renderH > 0 ? jy * (float)outH / (float)renderH : jy;
}
void TaaHistorySize(int renderW, int renderH, int outW, int outH, int& w, int& h) {
    w = outW > 0 ? outW : renderW;
    h = outH > 0 ? outH : renderH;
}

bool SceneTarget_Available() { return Init(); }

bool SceneTarget_Begin(Color clear) {
    if (!Init()) return false;
    rlDrawRenderBatchActive();
    const int ow = GetRenderWidth(), oh = GetRenderHeight(); // the window; the scene is drawn at the render scale of it (#3383)
    int w, h;
    ScaledSize(ow, oh, w, h);
    if ((w != S.w || h != S.h || S.samplesDirty) && ow > 0 && oh > 0 && !Create(w, h)) { S.ok = false; return false; }
    S.samplesDirty = false;
    if (ow > 0 && oh > 0) { S.outW = ow; S.outH = oh; }
    // Scaled: the composite goes into the LDR texture first. Without it, drop the scale rather than draw a corner.
    if ((S.w != S.outW || S.h != S.outH) && !EnsureLdr()) {
        LOG_WARN("SceneTarget", "render scale: no LDR target, back to 100%%\n");
        if (S.upProgRs) { rlUnloadShaderProgram(S.upProgRs); S.upProgRs = 0; } // EffectiveScale() is 1 without it
        if (!Create(S.outW, S.outH)) { S.ok = false; return false; }
    }
    glBindFramebuffer(GL_FRAMEBUFFER, S.fbo);
    glViewport(0, 0, S.w, S.h); // the window's viewport at 100 %; the scaled size otherwise (nothing else may reset it mid-scene)
    S.clipControl(kLowerLeft, kZeroToOne);
    glDepthFunc(GL_GREATER);
    glDepthMask(GL_TRUE);
    glClearDepth(0.0);
    glClearStencil(0);
    glClearColor(clear.r / 255.0f, clear.g / 255.0f, clear.b / 255.0f, clear.a / 255.0f);
    glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT | GL_STENCIL_BUFFER_BIT);
    return true;
}

void SceneTarget_ApplyProjection() {
    // From the standard projection BeginMode3D set: m0 = f / aspect, m5 = f, near = m14 / (m10 - 1).
    const Matrix p = rlGetMatrixProjection();
    const float n = p.m14 / (p.m10 - 1.0f);
    S.proj[0] = p.m0; S.proj[1] = p.m5; S.proj[2] = n; // for the contact shadows' depth reconstruction (#137)
    Matrix r = { 0 };
    r.m0 = p.m0;
    r.m5 = p.m5;
    r.m8 = p.m8; r.m9 = p.m9; // off-centre terms (none in practice)
    r.m14 = n;                // z' = n, w' = -z: depth n / -z, 1 at the near plane, 0 at infinity
    r.m11 = -1.0f;
    S.plainProj = r; S.taaJittered = false;
    if (TaaOn()) { // (#3410) the sub-pixel shift, in pixels of the scene target (the render size, whatever the window's)
        Taa::Jitter(S.taaIndex, Taa::PhaseCount(S.w, S.h, S.outW, S.outH), S.taaJitter[0], S.taaJitter[1]);
        if (JitterEnv() == 0) S.taaJitter[0] = S.taaJitter[1] = 0.0f; // (#3430) held: the mode without its shake
        S.taaJitterIndex = S.taaIndex;
        Taa::ApplyJitter(r, S.taaJitter[0], S.taaJitter[1], S.w, S.h);
        S.taaJittered = true;
    }
    rlSetMatrixProjection(r);
}

// (#3410) What the culling, Hi-Z and any other geometric reader of the camera's projection use: the matrix without the jitter.
Matrix SceneTarget_PlainProjection() { return S.taaJittered ? S.plainProj : rlGetMatrixProjection(); }
bool SceneTarget_TaaJitterOn() { return TaaOn(); }
int SceneTarget_TaaJitter(float& jx, float& jy) { jx = S.taaJitter[0]; jy = S.taaJitter[1]; return S.taaJitterIndex; }
int SceneTarget_TaaFrameIndex() { return S.taaIndex; }
void SceneTarget_ResetHistory() { // (#4223) a camera cut: teleport, respawn, load, warp, recorder start
    S.taaResetPending = true; S.taaIndex = 0;
    S.hizValid = false; // (#4842) last frame's pyramid belongs to the old camera: this frame's cull sees
                        // SceneTarget_HiZFrame() == -1 and falls back to frustum-only; SceneTarget_End rebuilds
                        // it from this frame's depth, so exactly one frame is unoccluded-culled.
}
bool SceneTarget_TaaHistoryValid() { return S.taaHistoryValid; }
bool SceneTarget_TaaResetPending() { return S.taaResetPending; }
Matrix SceneTarget_TaaReprojection() { return S.taaReproj; }
const Taa::Stored& SceneTarget_TaaPrevious() { return S.taaPrev; }
bool SceneTarget_TaaMode() { return S.taaMode; }
bool SceneTarget_TaaResolved() { return S.taaResolved; }
bool SceneTarget_ReadTaaOutput(std::vector<float>& rgb, int& w, int& h) {
    if (!S.taaTex[S.taaRead] || !S.taaHistTexValid || S.taaHistW <= 0 || S.taaHistH <= 0) return false;
    w = S.taaHistW; h = S.taaHistH;
    rgb.resize((size_t)w * (size_t)h * 3);
    GLint prev = 0;
    glGetIntegerv(GL_TEXTURE_BINDING_2D, &prev);
    glBindTexture(GL_TEXTURE_2D, S.taaTex[S.taaRead]);
    glGetTexImage(GL_TEXTURE_2D, 0, GL_RGB, GL_FLOAT, rgb.data());
    glBindTexture(GL_TEXTURE_2D, (GLuint)prev);
    return true;
}

void SceneTarget_TaaFrame(const Taa::Pose& cur, const Taa::Pose* prevInNow, const Taa::Stored& storeNow, double dt) {
    const bool usable = prevInNow && S.taaPrev.valid && !S.taaResetPending && !Taa::IsCut(*prevInNow, cur, dt);
    if (usable) S.taaReproj = Taa::Reprojection(*prevInNow, cur);
    S.taaHistoryValid = usable;
    S.taaResetPending = false;
    S.taaPrev = storeNow;
}

void SceneTarget_SetContact(Vector3 sunView, float strength) {
    const float l = sqrtf(sunView.x * sunView.x + sunView.y * sunView.y + sunView.z * sunView.z);
    if (l > 1e-6f) { S.sunView[0] = sunView.x / l; S.sunView[1] = sunView.y / l; S.sunView[2] = sunView.z / l; }
    S.contactStrength = std::clamp(strength, 0.0f, 1.0f);
}

void SceneTarget_SetHiZView(Matrix viewProj) { S.hizPendingVP = viewProj; S.hizPending = true; }

long long SceneTarget_Frame() { return S.frame; }
long long SceneTarget_HiZFrame() { return S.hizValid ? S.hizFrame : -1; }

bool SceneTarget_HiZ(unsigned& tex, int& w, int& h, int& levels, Matrix& viewProj) {
    if (!S.hiz || !S.hizValid || !S.hizTex) return false;
    tex = S.hizTex; w = S.w; h = S.h; levels = S.hizLevels; viewProj = S.hizVP;
    return true;
}

// (#1164 part 3) The opaque scene so far, resolved for the water's screen-space reflections: the colour (display-encoded,
// as the world shaders write it) and the depth (reverse-Z), into the single-sample textures the end of the frame fills
// anyway. Drawing then goes on into the scene target. False when there is no depth resolve target.
bool SceneTarget_ResolveOpaque(unsigned& colorTex, unsigned& depthTex, int& w, int& h) {
    if (!S.fbo || !S.resolveFbo || !S.depthFbo || !S.resolveTex || !S.depthTex) return false;
    rlDrawRenderBatchActive();
    glBindFramebuffer(GL_READ_FRAMEBUFFER, S.fbo);
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, S.resolveFbo);
    glBlitFramebuffer(0, 0, S.w, S.h, 0, 0, S.w, S.h, GL_COLOR_BUFFER_BIT, GL_NEAREST);
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, S.depthFbo);
    glBlitFramebuffer(0, 0, S.w, S.h, 0, 0, S.w, S.h, GL_DEPTH_BUFFER_BIT, GL_NEAREST);
    glBindFramebuffer(GL_FRAMEBUFFER, S.fbo);
    colorTex = S.resolveTex; depthTex = S.depthTex; w = S.w; h = S.h;
    return true;
}

bool SceneTarget_ReadHdr(std::vector<float>& rgba, int& w, int& h) {
    if (!S.fbo || !S.hdr || !S.resolveTex || S.frame <= 0) return false;
    w = S.w; h = S.h;
    if (w <= 0 || h <= 0) return false;
    rgba.resize((size_t)w * (size_t)h * 4);
    GLint prev = 0;
    glGetIntegerv(GL_TEXTURE_BINDING_2D, &prev);
    glBindTexture(GL_TEXTURE_2D, S.resolveTex);
    glGetTexImage(GL_TEXTURE_2D, 0, GL_RGBA, GL_FLOAT, rgba.data());
    glBindTexture(GL_TEXTURE_2D, (GLuint)prev);
    return true;
}

void SceneTarget_ClearCoverage() {
    static const bool off = !EnvFlagOr("RAYLIBGAME_TRANSLUCENT_COVERAGE", true); // A/B
    if (off || !S.fbo || !S.hdr || S.coverage) return; // once a frame: a second clear would drop what was written since
    rlDrawRenderBatchActive();
    glColorMask(GL_FALSE, GL_FALSE, GL_FALSE, GL_TRUE);
    glClearColor(0.0f, 0.0f, 0.0f, 0.0f);
    glClear(GL_COLOR_BUFFER_BIT);
    glColorMask(GL_TRUE, GL_TRUE, GL_TRUE, GL_TRUE);
    S.coverage = true;
}

void SceneTarget_HoldCoverage(bool hold) {
    if (!S.coverage) return;
    rlDrawRenderBatchActive(); // what is batched is drawn under the mask it was submitted under
    glColorMask(GL_TRUE, GL_TRUE, GL_TRUE, hold ? GL_FALSE : GL_TRUE);
}

// (#4854) per-frame glGetUniformLocation count in the uniform setup: Hi-Z 4, composite base 1,
// HDR 13, TAA 13. Mirrors the blocks below; update together.
static int SceneTarget_PostLocLookups(bool hizOn, bool hdr, bool taaRun) {
    return (hizOn ? 4 : 0) + 1 + (hdr ? 13 : 0) + (taaRun ? 13 : 0);
}

void SceneTarget_End() {
    if (!S.fbo) return;
    rlDrawRenderBatchActive();
    // Resolve (or copy) into the single-sample texture: same RGBA8 format and size, valid everywhere.
    glBindFramebuffer(GL_READ_FRAMEBUFFER, S.fbo);
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, S.resolveFbo);
    glBlitFramebuffer(0, 0, S.w, S.h, 0, 0, S.w, S.h, GL_COLOR_BUFFER_BIT, GL_NEAREST);
    GpuTimer_Mark("post:resolve-colour"); // (#4879) the depth resolve is timed apart, as "post:resolve"
    const bool contactOn = S.depthFbo && S.contact && S.contactStrength > 0.0f; // (#1859 L7: RAYLIBGAME_CONTACT_SHADOWS=0 turns them off)
    const bool hizOn = S.depthFbo && S.hizTex && S.hizPending;
    const bool ssaoOn = S.depthFbo && S.ssao && S.hdr && S.ssaoStrength > 0.0f; // #933
    // (#3430) The TAA resolve needs its shader, the depth texture, the upscale pass (it draws the result to the window) and the
    // history targets; anything missing and the mode shows the plain frame (jitter on, nothing accumulated).
    bool taaRun = S.taaMode && S.depthFbo && S.upProgRs;
    if (taaRun) { taaShader.reloadIfChanged(); taaRun = taaShader.shader.id != 0 && EnsureTaaHistory(); }
    if (contactOn || hizOn || ssaoOn || taaRun) { // #137 / #134 / #933: the depth too (a multisampled depth resolves to one of its samples)
        glBindFramebuffer(GL_DRAW_FRAMEBUFFER, S.depthFbo);
        glBlitFramebuffer(0, 0, S.w, S.h, 0, 0, S.w, S.h, GL_DEPTH_BUFFER_BIT, GL_NEAREST);
    }
    glBindFramebuffer(GL_FRAMEBUFFER, 0);
    GpuTimer_Mark("post:resolve"); // (#4879) depth resolve (no depth wanted: near zero)
    if (hizOn) { // #134: the pyramid for next frame's terrain cull, and the view-projection this depth was drawn with
        glUseProgram(S.hizProg);
        GLint locFrom, locSrc, locDst;
        {
            PROFILE_SCOPE("post:hiz uniforms"); // (#4854)
            locFrom = glGetUniformLocation(S.hizProg, "fromDepth"); locSrc = glGetUniformLocation(S.hizProg, "srcSize"); locDst = glGetUniformLocation(S.hizProg, "dstSize");
            glActiveTexture(GL_TEXTURE0);
            glBindTexture(GL_TEXTURE_2D, S.depthTex);
            glUniform1i(glGetUniformLocation(S.hizProg, "depthSrc"), 0);
        }
        int w = S.w, h = S.h;
        for (int l = 0; l < S.hizLevels; ++l) {
            const int dw = l == 0 ? w : std::max(1, w >> 1), dh = l == 0 ? h : std::max(1, h >> 1);
            glUniform1i(locFrom, l == 0 ? 1 : 0);
            glUniform2i(locSrc, w, h);
            glUniform2i(locDst, dw, dh);
            if (l > 0) glBindImageTexture(0, S.hizTex, l - 1, GL_FALSE, 0, GL_READ_ONLY, GL_R32F);
            glBindImageTexture(1, S.hizTex, l, GL_FALSE, 0, GL_WRITE_ONLY, GL_R32F);
            glDispatchCompute((GLuint)((dw + 7) / 8), (GLuint)((dh + 7) / 8), 1);
            glMemoryBarrier(GL_SHADER_IMAGE_ACCESS_BARRIER_BIT);
            if (l > 0) { w = dw; h = dh; }
        }
        glMemoryBarrier(GL_TEXTURE_FETCH_BARRIER_BIT);
        glBindTexture(GL_TEXTURE_2D, 0);
        glUseProgram(0);
        S.hizVP = S.hizPendingVP; S.hizFrame = S.frame;
        S.hizValid = true;
    }
    GpuTimer_Mark("post:hizbuild");
    S.hizPending = false;
    ++S.frame;
    if (TaaOn()) { ++S.taaIndex; S.taaJittered = false; } // (#3410) the next frame's phase
    if (S.hdr) {
        glBindBufferBase(GL_SHADER_STORAGE_BUFFER, kExposureBinding, S.expBuf);
        if (S.autoExposure) {
            // Auto-exposure: one workgroup measures the resolved scene and updates the exposure.
            glActiveTexture(GL_TEXTURE0);
            glBindTexture(GL_TEXTURE_2D, S.resolveTex);
            glUseProgram(S.expProg);
            glUniform1i(glGetUniformLocation(S.expProg, "scene"), 0);
            glUniform1f(S.locDt, std::clamp(GameFrameTime(), 0.0f, 0.25f));
            glUniform1f(S.locKey, S.key);
            glUniform1f(S.locEMin, S.eMin);
            glUniform1f(S.locEMax, S.eMax);
            glUniform1f(S.locTau, S.tau);
            glDispatchCompute(1, 1, 1);
            glMemoryBarrier(GL_SHADER_STORAGE_BARRIER_BIT);
            glBindTexture(GL_TEXTURE_2D, 0);
            // RAYLIBGAME_EXPOSURE_LOG=1: the exposure and the scene luminance every ~2 s (reads the buffer back: a stall).
            static const bool logExp = getenv("RAYLIBGAME_EXPOSURE_LOG") && getenv("RAYLIBGAME_EXPOSURE_LOG")[0] == '1';
            static int frame = 0;
            if (logExp && ++frame % 120 == 0) {
                float v[3] = { 0, 0, 0 };
                glMemoryBarrier(GL_BUFFER_UPDATE_BARRIER_BIT);
                glBindBuffer(GL_SHADER_STORAGE_BUFFER, S.expBuf);
                glGetBufferSubData(GL_SHADER_STORAGE_BUFFER, 0, sizeof v, v);
                glBindBuffer(GL_SHADER_STORAGE_BUFFER, 0);
                printf("exposure: %.3f (scene log-average luminance %.4f; %.0f of 2304 samples NaN/Inf)\n", v[0], v[1], v[2]);
            }
        }
        GpuTimer_Mark("post:exposure");
        if (S.bloom && S.bloomTex[0]) { RunBloom(); GpuTimer_Mark("post:bloom"); } // #140 (sets its own viewports; the composite below sets the window's)
    }
    S.clipControl(kLowerLeft, kNegOneToOne);
    glDepthFunc(GL_LEQUAL);
    glClearDepth(1.0);
    // (#1610) FXAA: the composite goes into the LDR texture, and FXAA from there to the window.
    // (#3383) Render scale: a scene smaller than the window goes through the LDR texture too, then an upscale pass.
    const bool scaled = S.w != S.outW || S.h != S.outH;
    const bool fxaaOn = ((S.fxaa && S.fxaaProg) || scaled || taaRun) && EnsureLdr();
    taaRun = taaRun && fxaaOn;
    S.taaResolved = taaRun;
    if (fxaaOn) glBindFramebuffer(GL_FRAMEBUFFER, S.ldrFbo);
    // Draw it to the window (the LDR texture, at the scene's size, when FXAA or the upscale follows).
    glViewport(0, 0, S.w, S.h);
    glDisable(GL_DEPTH_TEST);
    glDisable(GL_BLEND);
    glDisable(GL_CULL_FACE);
    {
        PROFILE_SCOPE("post:composite uniforms"); // (#4854)
        glUseProgram(S.prog);
        glActiveTexture(GL_TEXTURE0);
        glBindTexture(GL_TEXTURE_2D, S.resolveTex);
        glUniform1i(glGetUniformLocation(S.prog, "scene"), 0);
        if (S.hdr) {
            static const int nanCheck = getenv("RAYLIBGAME_NAN_CHECK") && getenv("RAYLIBGAME_NAN_CHECK")[0] == '1';
            glUniform1i(S.locTonemap, S.tonemap); glUniform1f(S.locKnee, S.knee);
            // (#4849) One dither per path: here, or in the upscale pass after TAA. The LDR texture is 8-bit, so dithering
            // only after FXAA or a plain upscale could not undo its banding.
            glUniform1i(S.locDither, taaRun ? 0 : 1);
            if (S.upProgRs) glProgramUniform1i(S.upProgRs, S.locUpDither, taaRun ? 1 : 0);
            glUniform1f(glGetUniformLocation(S.prog, "brightnessEV"), S.brightnessEV); // (#1166)
            glUniform1i(glGetUniformLocation(S.prog, "nanDebug"), nanCheck);
            glUniform1i(glGetUniformLocation(S.prog, "coverageOn"), S.coverage ? 1 : 0); // (#2581)
            S.coverage = false; // (set again by next frame's translucent pass)
            const bool bloomOn = S.bloom && S.bloomTex[0];
            glActiveTexture(GL_TEXTURE1);
            glBindTexture(GL_TEXTURE_2D, bloomOn ? S.bloomTex[0] : 0);
            glActiveTexture(GL_TEXTURE0);
            glUniform1i(glGetUniformLocation(S.prog, "bloomTex"), 1);
            glUniform1f(glGetUniformLocation(S.prog, "bloomStrength"), bloomOn ? S.bloomStrength : 0.0f);
            glUniform1f(glGetUniformLocation(S.prog, "bloomLevels"), (float)State::kBloomLevels);
            // Contact shadows (#137).
            glActiveTexture(GL_TEXTURE2);
            glBindTexture(GL_TEXTURE_2D, contactOn || ssaoOn ? S.depthTex : 0);
            glActiveTexture(GL_TEXTURE0);
            glUniform1i(glGetUniformLocation(S.prog, "depthTex"), 2);
            glUniform1f(glGetUniformLocation(S.prog, "contactStrength"), contactOn ? S.contactStrength : 0.0f);
            glUniform3fv(glGetUniformLocation(S.prog, "sunView"), 1, S.sunView);
            glUniform3fv(glGetUniformLocation(S.prog, "projP"), 1, S.proj);
            glUniform1f(glGetUniformLocation(S.prog, "ssaoStrength"), ssaoOn ? S.ssaoStrength : 0.0f); // #933
            glUniform1f(glGetUniformLocation(S.prog, "ssaoRadius"), S.ssaoRadius);
            glUniform1f(glGetUniformLocation(S.prog, "groundStrength"), S.groundStrength); // #137
            static const int ssaoDbg = getenv("RAYLIBGAME_SSAO_DEBUG") ? atoi(getenv("RAYLIBGAME_SSAO_DEBUG")) : 0;
            glUniform1i(glGetUniformLocation(S.prog, "ssaoDebug"), ssaoDbg);
            glActiveTexture(GL_TEXTURE3);
            glBindTexture(GL_TEXTURE_2D, S.gradeOn ? S.gradeTex : 0);
            glActiveTexture(GL_TEXTURE0);
            glUniform1i(S.locGradeLut, 3);
            glUniform1i(S.locGradeOn, S.gradeOn ? 1 : 0);
        }
    }
    glBindVertexArray(S.vao);
    glDrawArrays(GL_TRIANGLES, 0, 3);
    GpuTimer_Mark("post:composite"); // contact shadows, SSAO, grounding and the tonemap
    GLuint finalTex = S.ldrTex;
    if (taaRun) { // (#3430) the resolve: the composite (ldrTex) and the history into the other history texture, which is then what is shown
        static const bool debugView = EnvFlag("RAYLIBGAME_TAA_DEBUG");
        static const float clipK = [] { const char* e = getenv("RAYLIBGAME_TAA_CLIP"); return e && e[0] ? std::clamp((float)atof(e), 0.25f, 4.0f) : 1.25f; }(); // GUESS 1.25 (variance clipping)
        static const bool depthReject = EnvFlagOr("RAYLIBGAME_TAA_DEPTH", true); // (#4829) "0": no disocclusion test (A/B)
        const int dst = 1 - S.taaRead;
        const unsigned prog = taaShader.shader.id;
        const bool useHistory = S.taaHistoryValid && S.taaHistTexValid;
        glBindFramebuffer(GL_FRAMEBUFFER, S.taaFbo[dst]);
        glViewport(0, 0, S.taaHistW, S.taaHistH); // (#4268 B4)
        glUseProgram(prog);
        glActiveTexture(GL_TEXTURE0); glBindTexture(GL_TEXTURE_2D, S.ldrTex);
        glActiveTexture(GL_TEXTURE1); glBindTexture(GL_TEXTURE_2D, S.taaTex[S.taaRead]);
        glActiveTexture(GL_TEXTURE2); glBindTexture(GL_TEXTURE_2D, S.depthTex);
        glActiveTexture(GL_TEXTURE3); glBindTexture(GL_TEXTURE_2D, S.taaDepthTex);
        glActiveTexture(GL_TEXTURE0);
        {
            PROFILE_SCOPE("post:taa uniforms"); // (#4854)
            glUniform1i(glGetUniformLocation(prog, "prevDepth"), 3);
            glUniform2f(glGetUniformLocation(prog, "prevJitter"), S.taaDepthJitter[0], S.taaDepthJitter[1]);
            glUniform1i(glGetUniformLocation(prog, "depthReject"), depthReject ? 1 : 0);
            glUniform1i(glGetUniformLocation(prog, "cur"), 0);
            glUniform1i(glGetUniformLocation(prog, "hist"), 1);
            glUniform1i(glGetUniformLocation(prog, "depthTex"), 2);
            const float16 rp = MatrixToFloatV(S.taaReproj); // column-major: m[c * 4 + r]
            glUniformMatrix4fv(glGetUniformLocation(prog, "reproj"), 1, GL_FALSE, rp.v);
            glUniform2f(glGetUniformLocation(prog, "jitter"), S.taaJitter[0], S.taaJitter[1]);
            glUniform2f(glGetUniformLocation(prog, "outSize"), (float)S.taaHistW, (float)S.taaHistH); // (#4268 B4)
            glUniform1f(glGetUniformLocation(prog, "curWeight"), Taa::kCurrentWeight);
            glUniform1f(glGetUniformLocation(prog, "clipK"), clipK);
            glUniform1i(glGetUniformLocation(prog, "histValid"), useHistory ? 1 : 0);
            glUniform1i(glGetUniformLocation(prog, "debugView"), debugView ? 1 : 0);
        }
        glDrawArrays(GL_TRIANGLES, 0, 3);
        if (depthReject) { // (#4829) keep this frame's depth for the next resolve
            glBindFramebuffer(GL_READ_FRAMEBUFFER, S.depthFbo);
            glActiveTexture(GL_TEXTURE3);
            glCopyTexSubImage2D(GL_TEXTURE_2D, 0, 0, 0, 0, 0, S.w, S.h);
            S.taaDepthJitter[0] = S.taaJitter[0]; S.taaDepthJitter[1] = S.taaJitter[1];
        }
        glActiveTexture(GL_TEXTURE3); glBindTexture(GL_TEXTURE_2D, 0);
        glActiveTexture(GL_TEXTURE2); glBindTexture(GL_TEXTURE_2D, 0);
        glActiveTexture(GL_TEXTURE1); glBindTexture(GL_TEXTURE_2D, 0);
        glActiveTexture(GL_TEXTURE0);
        S.taaRead = dst; S.taaHistTexValid = true;
        finalTex = S.taaTex[dst];
        GpuTimer_Mark("post:taa");
    }
    const bool taaAligned = taaRun && S.taaHistW == S.outW && S.taaHistH == S.outH; // (#4268 B4)
    if (fxaaOn) {
        glBindFramebuffer(GL_FRAMEBUFFER, 0);
        glViewport(0, 0, S.outW, S.outH); // the window (the same as the scene's size at 100 %)
        glActiveTexture(GL_TEXTURE0);
        glBindTexture(GL_TEXTURE_2D, finalTex);
        if (S.fxaa && S.fxaaProg) { // FXAA samples with a linear filter: it upscales in the same pass (rcpFrame: the scene's texel)
            glUseProgram(S.fxaaProg);
            glUniform1i(glGetUniformLocation(S.fxaaProg, "src"), 0);
            glUniform2f(glGetUniformLocation(S.fxaaProg, "rcpFrame"), 1.0f / S.w, 1.0f / S.h);
        } else {
            static const bool bilinear = getenv("RAYLIBGAME_UPSCALE") && !strcmp(getenv("RAYLIBGAME_UPSCALE"), "bilinear");
            glUseProgram(S.upProgRs);
            glUniform1i(glGetUniformLocation(S.upProgRs, "src"), 0);
            glUniform1i(glGetUniformLocation(S.upProgRs, "bicubic"), bilinear || !scaled || taaAligned ? 0 : 1); // (#3430: TAA at 100 %: the texels line up, one tap)
        }
        glDrawArrays(GL_TRIANGLES, 0, 3);
        GpuTimer_Mark("post:upscale"); // (#4879) FXAA or the upscale to the window
    }
    glBindVertexArray(0);
    glBindTexture(GL_TEXTURE_2D, 0);
    glUseProgram(0);
    // Back to rlgl's defaults (blend on, depth test as raylib leaves it after EndMode3D: off).
    glEnable(GL_BLEND);
    glEnable(GL_CULL_FACE);
    Profiler_Counter("loc lookups: post", SceneTarget_PostLocLookups(hizOn, S.hdr, taaRun)); // (#4854)
}

void SceneTarget_Unload() {
    if (S.ok) Release();
    if (S.fxaaProg) rlUnloadShaderProgram(S.fxaaProg); // (#1610)
    if (S.upProgRs) rlUnloadShaderProgram(S.upProgRs); // (#3383)
    taaShader.unload(); // (#3430)
    if (S.prog) rlUnloadShaderProgram(S.prog);
    if (S.downProg) rlUnloadShaderProgram(S.downProg);
    if (S.upProg) rlUnloadShaderProgram(S.upProg);
    if (S.expProg) rlUnloadShaderProgram(S.expProg);
    if (S.hizProg) rlUnloadShaderProgram(S.hizProg);
    if (S.gradeTex) glDeleteTextures(1, &S.gradeTex); // (#3712)
    if (S.expBuf) glDeleteBuffers(1, &S.expBuf);
    if (S.vao) glDeleteVertexArrays(1, &S.vao);
    S = State{};
}

// #131: the tonemap chosen in Settings (#3712: 0 knee, 1 Khronos neutral, 2 AgX approx, 4 ACES, 5 clip). RAYLIBGAME_TONEMAP,
// when set, wins (benches and A/B runs stay as they were); otherwise the choice applies at once.
void SceneTarget_SetTonemap(int curve) {
    if (getenv("RAYLIBGAME_TONEMAP")) return;
    S.tonemap = std::clamp(curve, 0, 5);
}
int SceneTarget_Tonemap() { return S.tonemap; }
// (#1166) Settings > Brightness: an exposure offset in stops, after auto-exposure and before the tonemap (-1..+1).
void SceneTarget_SetBrightness(float ev) { if (getenv("RAYLIBGAME_BRIGHTNESS")) return; S.brightnessEV = std::clamp(ev, -1.0f, 1.0f); } // the env wins (captures)

// (#5604) Settings > SSAO, contact shadows, bloom. A change re-creates the target (the depth copy, the bloom chain).
void SceneTarget_SetPostEffects(bool ssao, bool contact, bool bloom) {
    S.wantSsao = ssao; S.wantContact = contact; S.wantBloom = bloom;
    ssao = EnvFlagOr("RAYLIBGAME_SSAO", S.wantSsao);
    contact = EnvFlagOr("RAYLIBGAME_CONTACT_SHADOWS", S.wantContact);
    bloom = EnvFlagOr("RAYLIBGAME_BLOOM", S.wantBloom);
    if (ssao == S.ssao && contact == S.contact && bloom == S.bloom) return;
    S.ssao = ssao; S.contact = contact; S.bloom = bloom;
    if (S.tried && S.hdr) { LinkBloom(); S.samplesDirty = true; }
}
void SceneTarget_PostEffects(bool& ssao, bool& contact, bool& bloom) {
    ssao = S.tried ? S.ssao : EnvFlagOr("RAYLIBGAME_SSAO", S.wantSsao);
    contact = S.tried ? S.contact : EnvFlagOr("RAYLIBGAME_CONTACT_SHADOWS", S.wantContact);
    bloom = S.tried ? S.bloom : EnvFlagOr("RAYLIBGAME_BLOOM", S.wantBloom);
}

// (#1610) Settings > Anti-aliasing: the scene's MSAA samples (0/1: none) and FXAA after the tonemap. A changed sample
// count re-creates the target at the next frame. RAYLIBGAME_MSAA_SAMPLES and --aa (SceneTarget_ForceAntiAliasing) win.
void SceneTarget_SetAntiAliasing(int samples, bool fxaa, bool taa) {
    if (S.aaForced) return;
    if (taa) { samples = 0; fxaa = false; } // (#3430) TAA replaces MSAA and FXAA, it does not stack on them
    if (taa != S.taaMode) { S.taaMode = taa; if (S.tried) S.samplesDirty = true; } // re-create: the history is made or dropped, and starts over
    S.fxaa = fxaa;
    S.aaSamples = std::max(0, samples);
    if (getenv("RAYLIBGAME_MSAA_SAMPLES") && !taa) return; // (the A/B env wins, except in TAA mode: one sample)
    if (!S.tried) return; // Init picks it up
    GLint maxS = 0; glGetIntegerv(GL_MAX_SAMPLES, &maxS);
    const int want = std::clamp(S.aaSamples, 0, std::max(1, (int)maxS));
    if ((want > 1 ? want : 0) != (S.samples > 1 ? S.samples : 0)) { S.samples = want; S.samplesDirty = true; }
}
void SceneTarget_ForceAntiAliasing(int samples, bool fxaa, bool taa) { S.aaForced = false; SceneTarget_SetAntiAliasing(samples, fxaa, taa); S.aaForced = true; }
int SceneTarget_Samples() { return S.samples > 1 ? S.samples : 0; }
bool SceneTarget_Fxaa() { return S.fxaa; }
// (#5170) Also before the target exists (the first draw makes it): then what Init will take. Needs the GL context.
void SceneTarget_InEffect(int& samples, bool& fxaa, bool& taa, float& scale, int& tonemap) {
    samples = S.samples;
    if (!S.tried) {
        GLint window = 0; glGetIntegerv(GL_SAMPLES, &window);
        samples = S.aaSamples >= 0 ? S.aaSamples : window;
        if (const char* e = getenv("RAYLIBGAME_MSAA_SAMPLES")) samples = atoi(e);
        GLint maxS = 0; glGetIntegerv(GL_MAX_SAMPLES, &maxS);
        samples = std::clamp(samples, 0, std::max(1, (int)maxS));
    }
    if (samples <= 1 || S.taaMode) samples = 0;
    fxaa = S.fxaa; taa = S.taaMode;
    scale = S.tried ? EffectiveScale() : RequestedScale();
    const char* t = S.tried ? nullptr : getenv("RAYLIBGAME_TONEMAP"); // Init reads it
    tonemap = t ? TonemapModeFromName(t) : S.tonemap;
}

// (#3383) Render scale. The target follows at the next Begin (its size no longer matches). --render-scale makes later Set
// calls no-ops (benches, captures); RAYLIBGAME_RENDER_SCALE wins over both (EffectiveScale).
void SceneTarget_SetRenderScale(float scale) {
    if (S.scaleForced) return;
    S.scale = std::clamp(scale, 0.25f, 1.0f);
}
void SceneTarget_ForceRenderScale(float scale) { S.scaleForced = false; SceneTarget_SetRenderScale(scale); S.scaleForced = true; }
float SceneTarget_RenderScale() { return EffectiveScale(); }
void SceneTarget_RenderSize(int& w, int& h) { w = S.w; h = S.h; }
void SceneTarget_OutputSize(int& w, int& h) { w = S.outW; h = S.outH; }

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"

TEST(SceneTargetGradeLut, IdentityStripCornersAndMiddle) {
    std::vector<unsigned char> px;
    MakeGradeLutIdentity(px);
    EXPECT_EQ(px.size(), (size_t)1024 * 32 * 4);
    auto at = [&](int b, int g, int r) { return &px[((size_t)g * 1024 + b * 32 + r) * 4]; };
    EXPECT_EQ(at(0, 0, 0)[0], 0); EXPECT_EQ(at(0, 0, 0)[1], 0); EXPECT_EQ(at(0, 0, 0)[2], 0); EXPECT_EQ(at(0, 0, 0)[3], 255);
    EXPECT_EQ(at(31, 31, 31)[0], 255); EXPECT_EQ(at(31, 31, 31)[1], 255); EXPECT_EQ(at(31, 31, 31)[2], 255);
    EXPECT_EQ(at(0, 0, 31)[0], 255); EXPECT_EQ(at(0, 0, 31)[1], 0); EXPECT_EQ(at(0, 0, 31)[2], 0);
    EXPECT_EQ(at(0, 31, 0)[1], 255); EXPECT_EQ(at(31, 0, 0)[2], 255);
    EXPECT_EQ(at(15, 15, 15)[0], (15 * 255 + 15) / 31);
    EXPECT_EQ(at(15, 15, 15)[1], (15 * 255 + 15) / 31);
    EXPECT_EQ(at(15, 15, 15)[2], (15 * 255 + 15) / 31);
}
TEST(SceneTargetGradeLut, SizeCheckAcceptsOnly1024By32) {
    EXPECT_TRUE(GradeLutSizeOk(1024, 32));
    EXPECT_FALSE(GradeLutSizeOk(1024, 31));
    EXPECT_FALSE(GradeLutSizeOk(32, 32));
    EXPECT_FALSE(GradeLutSizeOk(0, 0));
}
TEST(SceneTargetGradeLut, RgbImagePreparesToRgba8) {
    // Heap buffer, not a std::vector: ImageFormat frees the source buffer and allocates a new one, so the
    // Image must own its data (as LoadImage's does) or UnloadImage would double-free the vector's storage.
    unsigned char* rgb = (unsigned char*)malloc((size_t)1024 * 32 * 3);
    for (int p = 0; p < 1024 * 32; ++p) {
        rgb[p * 3] = (unsigned char)(p % 256);
        rgb[p * 3 + 1] = (unsigned char)((p >> 3) % 256);
        rgb[p * 3 + 2] = (unsigned char)((p >> 6) % 256);
    }
    Image img{ rgb, 1024, 32, 1, PIXELFORMAT_UNCOMPRESSED_R8G8B8 };
    PrepareGradeLutForUpload(img);
    EXPECT_EQ(img.format, PIXELFORMAT_UNCOMPRESSED_R8G8B8A8);
    const unsigned char* px = (const unsigned char*)img.data;
    EXPECT_EQ(px[0], 0); EXPECT_EQ(px[1], 0); EXPECT_EQ(px[2], 0); EXPECT_EQ(px[3], 255);
    const unsigned char* last = px + ((size_t)1024 * 32 - 1) * 4;
    EXPECT_EQ(last[0], (unsigned char)((1024 * 32 - 1) % 256));
    EXPECT_EQ(last[1], (unsigned char)(((1024 * 32 - 1) >> 3) % 256));
    EXPECT_EQ(last[2], (unsigned char)(((1024 * 32 - 1) >> 6) % 256));
    EXPECT_EQ(last[3], 255);
    UnloadImage(img);
}

// (#3712) RAYLIBGAME_TONEMAP text to the shader's mode numbers (TonemapModeFromName, anon namespace above).
TEST(SceneTargetTonemap, NamesMapToShaderModes) {
    EXPECT_EQ(TonemapModeFromName("knee"), 0);
    EXPECT_EQ(TonemapModeFromName("neutral"), 1);
    EXPECT_EQ(TonemapModeFromName("agx"), 2);
    EXPECT_EQ(TonemapModeFromName("aces"), 4);
    EXPECT_EQ(TonemapModeFromName("clip"), 5);
    EXPECT_EQ(TonemapModeFromName(nullptr), 0);
    EXPECT_EQ(TonemapModeFromName(""), 0);
    EXPECT_EQ(TonemapModeFromName("Knee"), 0); // case-sensitive, as the other RAYLIBGAME_TONEMAP names
    EXPECT_EQ(TonemapModeFromName("tony"), 0); // mode 3 skipped (no LUT-free Tony McMapface): unknown falls back to knee
}

// (#3712) The Settings choice clamps to the shader's mode range 0..5 (0..2 before the renumbering).
TEST(SceneTargetTonemap, SetTonemapClampsToTheShaderModeRange) {
    SceneTarget_SetTonemap(-3);
    EXPECT_EQ(SceneTarget_Tonemap(), 0);
    SceneTarget_SetTonemap(9);
    EXPECT_EQ(SceneTarget_Tonemap(), 5);
    SceneTarget_SetTonemap(2);
    EXPECT_EQ(SceneTarget_Tonemap(), 2);
}

TEST(SceneTargetTaaReset, PendingUntilAFrameConsumesIt) {
    SceneTarget_ResetHistory();
    EXPECT_TRUE(SceneTarget_TaaResetPending());
    const Taa::Pose cur{};
    SceneTarget_TaaFrame(cur, nullptr, Taa::Stored{}, 1.0 / 60.0);
    EXPECT_FALSE(SceneTarget_TaaResetPending());
    EXPECT_FALSE(SceneTarget_TaaHistoryValid());
}
TEST(SceneTargetTaaB4, JitterToOutputScalesEachAxisByTheSizeRatio) {
    float ox = 0.0f, oy = 0.0f;
    TaaJitterToOutputPixels(0.25f, -0.5f, 640, 480, 1280, 960, ox, oy);
    EXPECT_FLOAT_EQ(ox, 0.5f);
    EXPECT_FLOAT_EQ(oy, -1.0f);
}
TEST(SceneTargetTaaB4, JitterToOutputPassesThroughWhenASizeIsUnknown) {
    float ox = 0.0f, oy = 0.0f;
    TaaJitterToOutputPixels(0.25f, -0.5f, 0, 0, 1280, 960, ox, oy);
    EXPECT_FLOAT_EQ(ox, 0.25f);
    EXPECT_FLOAT_EQ(oy, -0.5f);
    TaaJitterToOutputPixels(0.25f, -0.5f, 640, 480, 1280, 0, ox, oy);
    EXPECT_FLOAT_EQ(ox, 0.5f);
    EXPECT_FLOAT_EQ(oy, -0.5f);
}
TEST(SceneTargetTaaB4, HistorySizeIsTheOutputSizeOrTheRenderSize) {
    int w = 0, h = 0;
    TaaHistorySize(640, 480, 1280, 960, w, h);
    EXPECT_EQ(w, 1280);
    EXPECT_EQ(h, 960);
    TaaHistorySize(640, 480, 800, 0, w, h);
    EXPECT_EQ(w, 800);
    EXPECT_EQ(h, 480);
}

// (#4842) A camera cut invalidates last frame's Hi-Z pyramid: this frame's cull sees no pyramid
// (frustum-only); SceneTarget_End rebuilds it for the next frame.
TEST(SceneTargetHiZCut, ResetHistoryInvalidatesThePyramidForOneFrame) {
    const bool v0 = S.hizValid, p0 = S.taaResetPending; const long long f0 = S.hizFrame; // other tests share S
    S.hizValid = true; S.hizFrame = 7;
    EXPECT_EQ(SceneTarget_HiZFrame(), 7);
    SceneTarget_ResetHistory();
    EXPECT_EQ(SceneTarget_HiZFrame(), -1);
    S.hizValid = v0; S.hizFrame = f0; S.taaResetPending = p0; // restore
}

// (#4854) The post lookup count mirrors SceneTarget_End's blocks.
TEST(SceneTargetLocLookups, MirrorsThePostSetupBlocks) {
    EXPECT_EQ(SceneTarget_PostLocLookups(false, false, false), 1); // composite base
    EXPECT_EQ(SceneTarget_PostLocLookups(true, false, false), 5);  // + Hi-Z (4)
    EXPECT_EQ(SceneTarget_PostLocLookups(false, true, false), 14); // + HDR (13)
    EXPECT_EQ(SceneTarget_PostLocLookups(false, false, true), 14); // + TAA (13)
    EXPECT_EQ(SceneTarget_PostLocLookups(true, true, true), 31);   // all on (#4854)
}
#endif
