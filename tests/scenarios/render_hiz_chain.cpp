// render/hiz-chain (#4892): the multi-level Hi-Z reduction (RAYLIBGAME_HIZ_CHAIN=1) builds the same pyramid as the
// per-level one, bit for bit. Both reduce the same depth texture, outside a frame, and every level is read back and
// compared. Sizes: odd edges, sides of 1, and every side from 1 to 70 (the extra row or column of an odd edge falls in the
// next workgroup at some of them), then window sizes. Two inputs: noise, and a ramp falling towards the far corner, where
// each texel's min is its last covered pixel. Needs compute: a null-GL runner skips.
#include "scenario.h"
#include "scenetarget.h"
#include "gpucompute.h"
#include "external/glad.h"
#include <algorithm>
#include <cstring>
#include <utility>
#include <vector>

namespace {
GLuint Pyramid(int w, int h, int levels) {
    GLuint t = 0;
    glGenTextures(1, &t);
    glBindTexture(GL_TEXTURE_2D, t);
    glTexStorage2D(GL_TEXTURE_2D, levels, GL_R32F, w, h);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST_MIPMAP_NEAREST);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
    return t;
}

std::vector<float> ReadLevel(GLuint tex, int level, int w, int h) {
    std::vector<float> v((size_t)w * h, -1.0f);
    glBindTexture(GL_TEXTURE_2D, tex);
    glGetTexImage(GL_TEXTURE_2D, level, GL_RED, GL_FLOAT, v.data());
    return v;
}

// The first level at which the two pyramids of this input differ, -1: none, -2: no shader.
int Compare(int w, int h, bool ramp) {
    int levels = 1;
    for (int m = std::max(w, h); m > 1; m >>= 1) ++levels;
    std::vector<float> depth((size_t)w * h);
    unsigned rng = (unsigned)(w * 7919 + h);
    for (size_t i = 0; i < depth.size(); ++i) {
        rng = rng * 1664525u + 1013904223u;
        depth[i] = ramp ? 1.0f - (float)i / (float)depth.size() : (float)(rng >> 8) / 16777216.0f;
    }
    GLuint src = Pyramid(w, h, 1);
    glPixelStorei(GL_UNPACK_ALIGNMENT, 4);
    glTexSubImage2D(GL_TEXTURE_2D, 0, 0, 0, w, h, GL_RED, GL_FLOAT, depth.data());
    GLuint a = Pyramid(w, h, levels), b = Pyramid(w, h, levels);
    int bad = -1;
    if (!SceneTarget_HiZBuildInto(false, src, a, w, h, levels) || !SceneTarget_HiZBuildInto(true, src, b, w, h, levels)) bad = -2;
    glMemoryBarrier(GL_TEXTURE_UPDATE_BARRIER_BIT);
    for (int l = 0; l < levels && bad == -1; ++l) {
        const int lw = std::max(1, w >> l), lh = std::max(1, h >> l);
        const std::vector<float> va = ReadLevel(a, l, lw, lh), vb = ReadLevel(b, l, lw, lh);
        if (std::memcmp(va.data(), vb.data(), va.size() * sizeof(float)) != 0) bad = l;
    }
    glBindTexture(GL_TEXTURE_2D, 0);
    const GLuint all[3] = { src, a, b };
    glDeleteTextures(3, all);
    return bad;
}
} // namespace

SCENARIO("render/hiz-chain") {
    s.tags = { "render", "world" };
    s.world = ScenarioWorld::Sandbox;
    s.seed = 42;
    s.needsRender = true;
    s.timeout = 180.0;

    s.step("both reductions give the same pyramid", 60.0, [](ScenarioCtx& c) {
        if (c.T < 1.0) return false;
        if (!Compute_Available() || !SceneTarget_Available()) { // (the harness has no SKIP verdict)
            c.check("SKIP: no compute or no scene target (null GL): the pyramids are not compared here", true);
            return true;
        }
        std::vector<std::pair<int, int>> sizes;
        for (int n = 1; n <= 70; ++n) { sizes.push_back({ n, n }); sizes.push_back({ n, 71 - n }); }
        for (const auto& s : { std::pair<int, int>{ 1, 257 }, { 257, 1 }, { 129, 65 }, { 255, 257 }, { 961, 541 },
                               { 960, 540 }, { 1366, 768 }, { 1919, 1079 }, { 1920, 1080 } })
            sizes.push_back(s);
        GLint prev = 0;
        glGetIntegerv(GL_TEXTURE_BINDING_2D, &prev);
        int compared = 0, differ = 0, noShader = 0;
        for (const auto& [w, h] : sizes)
            for (bool ramp : { false, true }) {
                const int l = Compare(w, h, ramp);
                if (l == -2) { ++noShader; continue; }
                ++compared;
                if (l >= 0 && ++differ <= 5) c.note(TextFormat("hiz-chain: %dx%d %s differs at level %d", w, h, ramp ? "ramp" : "noise", l));
            }
        glBindTexture(GL_TEXTURE_2D, (GLuint)prev);
        c.check("both Hi-Z shaders are available", noShader == 0 && compared > 0);
        c.eq("pyramids that differ from the per-level chain's", differ, 0);
        c.note(TextFormat("hiz-chain: %d pyramids compared", compared));
        return true;
    });
}
