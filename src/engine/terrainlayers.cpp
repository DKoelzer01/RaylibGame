#include "terrainlayers.h"
#include "gpumem.h"
#include "glcaps.h"
#include "utils/logger.h"

#include <rlgl.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <vector>

// The GL entry points we need, from the glad loader inside raylib (initialised by InitWindow).
extern "C" {
    typedef void (*PfnGenTextures)(int, unsigned int*);
    typedef void (*PfnDeleteTextures)(int, const unsigned int*);
    typedef void (*PfnBindTexture)(unsigned int, unsigned int);
    typedef void (*PfnTexParameteri)(unsigned int, unsigned int, int);
    typedef void (*PfnTexParameterf)(unsigned int, unsigned int, float);
    typedef void (*PfnTexImage3D)(unsigned int, int, int, int, int, int, int, unsigned int, unsigned int, const void*);
    typedef void (*PfnTexSubImage3D)(unsigned int, int, int, int, int, int, int, int, unsigned int, unsigned int, const void*);
    typedef void (*PfnGenerateMipmap)(unsigned int);
    typedef void (*PfnActiveTexture)(unsigned int);
    extern PfnGenTextures glad_glGenTextures;
    extern PfnDeleteTextures glad_glDeleteTextures;
    extern PfnBindTexture glad_glBindTexture;
    extern PfnTexParameteri glad_glTexParameteri;
    extern PfnTexParameterf glad_glTexParameterf;
    extern PfnTexImage3D glad_glTexImage3D;
    extern PfnTexSubImage3D glad_glTexSubImage3D;
    extern PfnGenerateMipmap glad_glGenerateMipmap;
    extern PfnActiveTexture glad_glActiveTexture;
}

namespace {
    constexpr unsigned int GL_TEXTURE_2D_ARRAY_ = 0x8C1A, GL_RGBA8_ = 0x8058, GL_SRGB8_ALPHA8_ = 0x8C43, GL_RGBA_ = 0x1908, GL_UNSIGNED_BYTE_ = 0x1401;
    constexpr unsigned int GL_TEXTURE_MIN_FILTER_ = 0x2801, GL_TEXTURE_MAG_FILTER_ = 0x2800, GL_LINEAR_ = 0x2601, GL_LINEAR_MIPMAP_LINEAR_ = 0x2703;
    constexpr unsigned int GL_TEXTURE_WRAP_S_ = 0x2802, GL_TEXTURE_WRAP_T_ = 0x2803, GL_REPEAT_ = 0x2901, GL_TEXTURE_MAX_ANISOTROPY_ = 0x84FE;
    constexpr unsigned int GL_TEXTURE0_ = 0x84C0;

    // --- Seamless procedural patterns (lattice noise with an integer period, so the image tiles) ---
    uint32_t Hash(int x, int y, uint32_t seed) {
        uint32_t h = (uint32_t)x * 374761393u + (uint32_t)y * 668265263u + seed * 2246822519u;
        h = (h ^ (h >> 13)) * 1274126177u;
        return h ^ (h >> 16);
    }
    float Rand01(int x, int y, uint32_t seed) { return (Hash(x, y, seed) & 0xFFFFFF) / 16777215.0f; }
    float Fade(float t) { return t * t * (3.0f - 2.0f * t); }

    // Value noise in [0,1] at (u,v) in [0,1), `cells` lattice cells across, wrapping.
    float ValueNoise(float u, float v, int cells, uint32_t seed) {
        const float x = u * cells, y = v * cells;
        const int x0 = (int)floorf(x), y0 = (int)floorf(y);
        const float fx = Fade(x - x0), fy = Fade(y - y0);
        auto at = [&](int i, int j) { return Rand01(((i % cells) + cells) % cells, ((j % cells) + cells) % cells, seed); };
        const float a = at(x0, y0), b = at(x0 + 1, y0), c = at(x0, y0 + 1), d = at(x0 + 1, y0 + 1);
        return (a * (1 - fx) + b * fx) * (1 - fy) + (c * (1 - fx) + d * fx) * fy;
    }
    // The same, stretched: cu cells across and cv down, each wrapping (#1859 L1-L4: ValueNoise(u * 0.5, v, n) to stretch
    // left a seam where the tile's right edge met its left).
    float ValueNoise2(float u, float v, int cu, int cv, uint32_t seed) {
        const float x = u * cu, y = v * cv;
        const int x0 = (int)floorf(x), y0 = (int)floorf(y);
        const float fx = Fade(x - x0), fy = Fade(y - y0);
        auto at = [&](int i, int j) { return Rand01(((i % cu) + cu) % cu, ((j % cv) + cv) % cv, seed); };
        const float a = at(x0, y0), b = at(x0 + 1, y0), c = at(x0, y0 + 1), d = at(x0 + 1, y0 + 1);
        return (a * (1 - fx) + b * fx) * (1 - fy) + (c * (1 - fx) + d * fx) * fy;
    }
    float Fbm(float u, float v, int cells, int octaves, uint32_t seed) {
        float sum = 0.0f, amp = 0.5f, norm = 0.0f;
        for (int o = 0; o < octaves; ++o) { sum += amp * ValueNoise(u, v, cells << o, seed + o * 101u); norm += amp; amp *= 0.5f; }
        return sum / norm;
    }
    // Worley (cell) noise: distance to the nearest and second-nearest feature point, and the nearest
    // cell's id, wrapping with `cells` cells across.
    void Worley(float u, float v, int cells, uint32_t seed, float& f1, float& f2, uint32_t& id) {
        const float x = u * cells, y = v * cells;
        const int cx = (int)floorf(x), cy = (int)floorf(y);
        f1 = f2 = 1e9f; id = 0;
        for (int j = -1; j <= 1; ++j)
            for (int i = -1; i <= 1; ++i) {
                const int gx = cx + i, gy = cy + j;
                const int wx = ((gx % cells) + cells) % cells, wy = ((gy % cells) + cells) % cells;
                const float px = gx + Rand01(wx, wy, seed), py = gy + Rand01(wx, wy, seed + 7u);
                const float d = sqrtf((px - x) * (px - x) + (py - y) * (py - y));
                if (d < f1) { f2 = f1; f1 = d; id = Hash(wx, wy, seed + 13u); } else if (d < f2) f2 = d;
            }
    }
    Color Mix(Color a, Color b, float t) {
        t = std::clamp(t, 0.0f, 1.0f);
        return { (unsigned char)(a.r + (b.r - a.r) * t), (unsigned char)(a.g + (b.g - a.g) * t), (unsigned char)(a.b + (b.b - a.b) * t), 255 };
    }
    Color Scale(Color c, float s) {
        return { (unsigned char)std::clamp(c.r * s, 0.0f, 255.0f), (unsigned char)std::clamp(c.g * s, 0.0f, 255.0f), (unsigned char)std::clamp(c.b * s, 0.0f, 255.0f), 255 };
    }
}

const char* TerrainLayerName(int layer) {
    static const char* names[LayerCount] = { "dirt", "sand", "gravel", "grass", "snow", "ice", "stone", "clay", "granite", "basalt", "sandstone", "limestone", "marble", "pebbles", "silt", "mud" };
    return layer >= 0 && layer < LayerCount ? names[layer] : "?";
}

Image GenerateTerrainLayerImage(int layer, int size) {
    Image img = GenImageColor(size, size, BLACK);
    Color* px = (Color*)img.data;
    for (int y = 0; y < size; ++y)
        for (int x = 0; x < size; ++x) {
            const float u = (x + 0.5f) / size, v = (y + 0.5f) / size;
            Color c = BLACK;
            switch (layer) {
                case LayerDirt: { // brown soil: lumpy tone, dark clods, small stones and light grains
                    const float n = Fbm(u, v, 8, 5, 11u);
                    c = Mix({ 74, 52, 34, 255 }, { 128, 94, 62, 255 }, n * 1.4f - 0.2f);
                    if (ValueNoise(u, v, 96, 12u) > 0.82f) c = Scale(c, 0.7f);
                    if (Rand01(x, y, 13u) > 0.985f) c = Scale(c, 1.35f);
                    float f1, f2; uint32_t id;
                    Worley(u, v, 36, 14u, f1, f2, id);
                    if ((id % 9u) == 0 && f1 < 0.3f) { // a pebble in every ninth cell, shaded round, a dark rim
                        const Color stone = Mix({ 96, 90, 84, 255 }, { 150, 142, 130, 255 }, (id >> 8 & 0xFF) / 255.0f);
                        c = Mix(Scale(stone, 1.12f - f1 * 1.2f), Scale(c, 0.6f), std::clamp((f1 - 0.22f) * 12.0f, 0.0f, 1.0f));
                    }
                    break;
                }
                case LayerSand: { // pale tan: fine grain and soft wind ripples
                    const float ripple = 0.5f + 0.5f * sinf((v + 0.08f * Fbm(u, v, 4, 3, 21u)) * 6.2831853f * 14.0f);
                    c = Mix({ 196, 170, 122, 255 }, { 226, 206, 160, 255 }, 0.55f * Fbm(u, v, 16, 3, 22u) + 0.25f * ripple);
                    c = Scale(c, 0.92f + 0.16f * Rand01(x, y, 23u));
                    break;
                }
                case LayerGravel: { // small rounded pebbles of varied tone, shaded, with soil between them
                    float f1, f2; uint32_t id;
                    Worley(u, v, 56, 31u, f1, f2, id);
                    const float tone = 0.8f + 0.4f * ((id & 0xFF) / 255.0f);
                    const float edge = std::clamp((f2 - f1) * 7.0f, 0.0f, 1.0f);
                    Color pebble = Scale(Mix({ 98, 94, 88, 255 }, { 158, 152, 142, 255 }, (id >> 8 & 0xFF) / 255.0f), tone);
                    pebble = Scale(pebble, 1.15f - 0.55f * f1); // rounded: lighter in the middle
                    c = Mix({ 62, 54, 46, 255 }, pebble, edge);
                    c = Scale(c, 0.92f + 0.16f * ValueNoise(u, v, 128, 32u));
                    break;
                }
                case LayerGrass: { // green turf: patchy tone, streaky blades, dry flecks
                    const float patch = Fbm(u, v, 6, 4, 41u);
                    const float blades = ValueNoise(u * 1.0f, v, 160, 42u) * 0.6f + ValueNoise(u, v, 48, 43u) * 0.4f;
                    c = Mix({ 46, 86, 30, 255 }, { 96, 140, 52, 255 }, patch * 0.9f + blades * 0.35f - 0.15f);
                    if (Rand01(x, y, 44u) > 0.992f) c = { 170, 160, 80, 255 };
                    break;
                }
                case LayerSnow: { // near-white, faint blue shading, rare sparkles
                    const float n = Fbm(u, v, 8, 4, 51u);
                    c = Mix({ 214, 222, 236, 255 }, { 248, 250, 255, 255 }, n);
                    if (Rand01(x, y, 52u) > 0.995f) c = { 255, 255, 255, 255 };
                    break;
                }
                case LayerIce: { // pale blue, smooth depth variation, thin white cracks
                    float f1, f2; uint32_t id;
                    Worley(u, v, 10, 61u, f1, f2, id);
                    const float crack = 1.0f - std::clamp((f2 - f1) * 18.0f, 0.0f, 1.0f);
                    c = Mix({ 120, 170, 210, 255 }, { 180, 215, 240, 255 }, Fbm(u, v, 4, 4, 62u));
                    c = Mix(c, { 235, 245, 255, 255 }, crack * 0.8f);
                    break;
                }
                case LayerStone: { // grey rock: broad mottling, fine grain, thin cracks, lichen
                    // No bands: the tile is 20 m (texScale 0.05) and its v axis is height on a wall, so fixed stripes made
                    // level 2.2 m sheets with dark seams on every underground wall (#2517). Real bedding is the strata's job.
                    const float mottle = Fbm(u, v, 3, 3, 73u); // 3-7 m patches of lighter and darker rock, no direction
                    const float grain = Fbm(u, v, 24, 4, 72u);
                    c = Mix({ 92, 91, 95, 255 }, { 158, 154, 148, 255 }, 0.5f * grain + 0.45f * mottle);
                    float f1, f2; uint32_t id;
                    Worley(u, v, 5, 71u, f1, f2, id);
                    const float crack = 1.0f - std::clamp((f2 - f1) * 70.0f, 0.0f, 1.0f);
                    c = Mix(c, { 52, 51, 55, 255 }, crack * 0.8f);
                    const float lichen = Fbm(u, v, 10, 3, 74u);
                    if (lichen > 0.68f) c = Mix(c, { 118, 128, 86, 255 }, std::min(1.0f, (lichen - 0.68f) * 6.0f) * 0.45f);
                    break;
                }
                case LayerClay: { // clay (#206): smooth warm terracotta, faint smears, a fine network of drying cracks
                    const float tone = Fbm(u, v, 4, 4, 81u);
                    const float smear = ValueNoise2(u, v, 12, 24, 82u); // (smears twice as long across: 12 cells by 24)
                    c = Mix({ 150, 92, 64, 255 }, { 196, 134, 98, 255 }, 0.65f * tone + 0.25f * smear);
                    float f1, f2; uint32_t id;
                    Worley(u, v, 34, 83u, f1, f2, id); // ~0.6 m plates, faint (#609: 1.4 m plates with dark cracks read as paving)
                    c = Scale(c, 0.97f + 0.06f * ((id & 0xFF) / 255.0f)); // each crack plate a touch lighter or darker
                    const float crack = 1.0f - std::clamp((f2 - f1) * 40.0f, 0.0f, 1.0f);
                    c = Mix(c, { 112, 68, 48, 255 }, crack * 0.4f);
                    c = Scale(c, 0.97f + 0.06f * Rand01(x, y, 84u));
                    break;
                }
                case LayerPebbles: { // river stones (#595): big, smooth, rounded, mixed warm and grey, packed in sand
                    float f1, f2; uint32_t id;
                    Worley(u, v, 44, 91u, f1, f2, id); // ~0.45 m stones (18 per tile read as 1 m paving slabs, #609)
                    const float edge = std::clamp((f2 - f1) * 5.0f, 0.0f, 1.0f);
                    const float hue = (id >> 8 & 0xFF) / 255.0f;
                    Color stone = hue < 0.4f ? Mix({ 112, 108, 102, 255 }, { 168, 164, 156, 255 }, hue * 2.5f)      // grey
                                             : hue < 0.75f ? Mix({ 136, 116, 92, 255 }, { 182, 160, 128, 255 }, (hue - 0.4f) * 2.9f) // warm
                                                           : Mix({ 84, 86, 90, 255 }, { 120, 122, 126, 255 }, (hue - 0.75f) * 4.0f); // dark
                    stone = Scale(stone, 1.2f - 0.6f * f1 * f1 * 2.0f); // smooth domes: a soft highlight in the middle
                    c = Mix({ 150, 132, 100, 255 }, stone, edge);         // coarse sand between them
                    c = Scale(c, 0.95f + 0.1f * Rand01(x, y, 92u));
                    break;
                }
                case LayerSilt: { // floodplain silt (#595): fine pale grey-brown, faint flow streaks, a scatter of dark flecks
                    const float tone = Fbm(u, v, 6, 4, 101u);
                    const float streak = ValueNoise2(u, v, 10, 40, 102u); // (streaks four times as long across: 10 cells by 40)
                    c = Mix({ 138, 122, 96, 255 }, { 176, 160, 130, 255 }, 0.6f * tone + 0.3f * streak);
                    if (Rand01(x, y, 103u) > 0.988f) c = Scale(c, 0.62f);
                    // Damp darker patches and a fine grain; no crack plates (#609: 2 m polygons read as a paved road).
                    const float damp = Fbm(u, v, 5, 3, 104u);
                    if (damp > 0.55f) c = Mix(c, { 104, 92, 72, 255 }, std::min(1.0f, (damp - 0.55f) * 4.0f) * 0.55f);
                    c = Scale(c, 0.95f + 0.1f * ValueNoise(u, v, 96, 105u));
                    break;
                }
                case LayerMud: { // wet mud (#595): dark brown, glossy puddled patches, footprint-like pits
                    const float tone = Fbm(u, v, 5, 4, 111u);
                    c = Mix({ 54, 40, 28, 255 }, { 98, 74, 50, 255 }, tone * 1.2f - 0.1f);
                    const float wet = Fbm(u, v, 3, 3, 112u);
                    if (wet > 0.55f) c = Mix(c, { 42, 36, 30, 255 }, std::min(1.0f, (wet - 0.55f) * 5.0f) * 0.7f); // standing wet patches
                    if (ValueNoise(u, v, 64, 113u) > 0.8f) c = Scale(c, 0.78f);
                    c = Scale(c, 0.96f + 0.08f * Rand01(x, y, 114u));
                    break;
                }
                // Rock strata (#587): the colours and grain of the building blocks (parts.fs polished stone and marble),
                // as natural rock: no slab seams, joints and bedding instead.
                case LayerGranite: { // pink-grey, coarse mineral speckle (dark mica, pale feldspar), a few joints
                    c = Mix({ 150, 128, 122, 255 }, { 186, 164, 156, 255 }, Fbm(u, v, 6, 3, 91u));
                    const float g = Rand01(x / 2, y / 2, 92u);
                    if (g > 0.86f) c = Scale(c, 0.55f); else if (g < 0.10f) c = Mix(c, { 226, 206, 198, 255 }, 0.7f);
                    float f1, f2; uint32_t id;
                    Worley(u, v, 4, 93u, f1, f2, id);
                    c = Mix(c, Scale(c, 0.5f), (1.0f - std::clamp((f2 - f1) * 60.0f, 0.0f, 1.0f)) * 0.7f);
                    break;
                }
                case LayerBasalt: { // dark grey, fine grain, columnar cracks
                    c = Mix({ 46, 46, 52, 255 }, { 78, 78, 86, 255 }, 0.6f * Fbm(u, v, 12, 3, 101u) + 0.2f * Rand01(x, y, 102u));
                    float f1, f2; uint32_t id;
                    Worley(u, v, 9, 103u, f1, f2, id);
                    c = Scale(c, 0.92f + 0.16f * ((id & 0xFF) / 255.0f));
                    c = Mix(c, { 22, 22, 26, 255 }, (1.0f - std::clamp((f2 - f1) * 45.0f, 0.0f, 1.0f)) * 0.8f);
                    break;
                }
                case LayerSandstone: { // warm tan, faint patchy laminae, sandy grain
                    // Fine laminae (~0.6 m, 32 per 20 m tile) that fade in and out: the old 11 strong beds per tile read as
                    // level 1.8 m sheets on every wall (#2517).
                    const float bed = 0.5f + 0.5f * sinf((v * 32.0f + 1.5f * Fbm(u, v, 3, 3, 111u)) * 6.2831853f);
                    const float show = std::clamp(Fbm(u, v, 4, 2, 114u) * 2.5f - 0.9f, 0.0f, 1.0f); // where the laminae show
                    c = Mix({ 186, 152, 102, 255 }, { 228, 198, 148, 255 }, 0.15f + 0.2f * bed * show + 0.4f * Fbm(u, v, 8, 3, 112u) + 0.15f * Fbm(u, v, 3, 3, 115u));
                    c = Scale(c, 0.93f + 0.14f * Rand01(x, y, 113u));
                    break;
                }
                case LayerLimestone: { // pale cream-grey, soft mottling, small pits and fossil specks
                    c = Mix({ 186, 182, 166, 255 }, { 222, 218, 204, 255 }, Fbm(u, v, 6, 4, 121u));
                    if (ValueNoise(u, v, 64, 122u) > 0.8f) c = Scale(c, 0.78f);
                    if (Rand01(x, y, 123u) > 0.993f) c = Scale(c, 0.6f);
                    break;
                }
                case LayerMarble: { // near-white, soft grey veins
                    const float vein = fabsf(sinf((u * 0.5f + v) * 6.2831853f * 2.0f + Fbm(u, v, 4, 4, 131u) * 7.0f)); // (whole cycles across, #1859: 0.8 left a seam)
                    c = Mix({ 226, 224, 220, 255 }, { 246, 245, 242, 255 }, Fbm(u, v, 6, 3, 132u));
                    c = Mix(Scale(c, 0.68f), c, std::clamp(vein / 0.12f, 0.0f, 1.0f));
                    break;
                }
                default: c = MAGENTA;
            }
            px[y * size + x] = c;
        }
    return img;
}


// --- Detail maps (Plan 5 D: stylized PBR) ---
// Each layer's height is its albedo brightness, softened (a 3x3 blur drops the per-pixel speckle) and
// signed per layer (ice cracks are grooves although they are bright). From it: a tangent-space normal
// (RG), roughness (B: per layer, rougher in the hollows) and ambient occlusion (A: hollows below their
// surroundings darken).
namespace {
    struct LayerSurface { float bump, rough, roughVar, aoStrength, invert; };
    const LayerSurface kSurface[LayerCount] = {
        //        bump  rough  var   ao    invert
        /*dirt*/ { 5.0f, 0.92f, 0.06f, 2.5f, 0.0f },
        /*sand*/ { 3.0f, 0.86f, 0.06f, 1.5f, 0.0f },
        /*grav*/ { 7.0f, 0.78f, 0.15f, 3.5f, 0.0f },
        /*gras*/ { 4.0f, 0.88f, 0.08f, 2.0f, 0.0f },
        /*snow*/ { 2.0f, 0.62f, 0.10f, 1.0f, 0.0f },
        /*ice */ { 2.5f, 0.10f, 0.12f, 0.8f, 1.0f },
        /*ston*/ { 6.0f, 0.68f, 0.20f, 3.0f, 0.0f },
        /*clay*/ { 4.0f, 0.55f, 0.12f, 2.0f, 0.0f }, // smooth and a little sheeny; the dark cracks are grooves
        /*gran*/ { 5.0f, 0.62f, 0.15f, 2.5f, 0.0f }, // rock strata (#587)
        /*basa*/ { 6.0f, 0.70f, 0.12f, 3.0f, 0.0f },
        /*sand*/ { 5.0f, 0.80f, 0.10f, 2.5f, 0.0f },
        /*lime*/ { 4.5f, 0.72f, 0.12f, 2.5f, 0.0f },
        /*marb*/ { 3.0f, 0.40f, 0.10f, 1.5f, 0.0f },
        /*pebb*/ { 8.0f, 0.60f, 0.15f, 3.5f, 0.0f }, // river stones: big smooth domes (#595)
        /*silt*/ { 2.5f, 0.88f, 0.06f, 1.5f, 0.0f },
        /*mud */ { 3.0f, 0.40f, 0.25f, 1.5f, 0.0f }, // wet: smooth, sheeny in its puddled patches
    };

    // Periodic box blur (separable), radius r.
    std::vector<float> BoxBlur(const std::vector<float>& h, int size, int r) {
        std::vector<float> tmp(h.size()), out(h.size());
        const float inv = 1.0f / (2 * r + 1);
        for (int y = 0; y < size; ++y)
            for (int x = 0; x < size; ++x) {
                float s = 0.0f;
                for (int k = -r; k <= r; ++k) s += h[y * size + ((x + k + size) % size)];
                tmp[y * size + x] = s * inv;
            }
        for (int y = 0; y < size; ++y)
            for (int x = 0; x < size; ++x) {
                float s = 0.0f;
                for (int k = -r; k <= r; ++k) s += tmp[((y + k + size) % size) * size + x];
                out[y * size + x] = s * inv;
            }
        return out;
    }
}

Image GenerateTerrainLayerDetail(int layer, const Image& albedo) {
    const int size = albedo.width;
    const LayerSurface& S = kSurface[std::clamp(layer, 0, LayerCount - 1)];
    const Color* px = (const Color*)albedo.data;
    std::vector<float> h(size * size);
    for (int i = 0; i < size * size; ++i) {
        const float l = (0.299f * px[i].r + 0.587f * px[i].g + 0.114f * px[i].b) / 255.0f;
        h[i] = S.invert > 0.5f ? 1.0f - l : l;
    }
    h = BoxBlur(h, size, 1);
    const std::vector<float> wide = BoxBlur(h, size, 6);
    // Normalise the height to its own range so the bump strength means the same for every layer.
    float lo = 1e9f, hi = -1e9f;
    for (float v : h) { lo = std::min(lo, v); hi = std::max(hi, v); }
    const float span = std::max(hi - lo, 1e-3f);
    Image img = GenImageColor(size, size, BLACK);
    Color* out = (Color*)img.data;
    auto H = [&](int x, int y) { return (h[((y + size) % size) * size + ((x + size) % size)] - lo) / span; };
    for (int y = 0; y < size; ++y)
        for (int x = 0; x < size; ++x) {
            // Slope per texel times the bump; the texture covers ~1 texel per 1/size of a tile.
            const float dx = (H(x + 1, y) - H(x - 1, y)) * 0.5f * S.bump;
            const float dy = (H(x, y + 1) - H(x, y - 1)) * 0.5f * S.bump;
            const float inv = 1.0f / sqrtf(dx * dx + dy * dy + 1.0f);
            const float nx = -dx * inv, ny = -dy * inv;
            const float hv = H(x, y);
            const float hollow = std::max(0.0f, (wide[y * size + x] - lo) / span - hv); // below the neighbourhood
            const float rough = std::clamp(S.rough + S.roughVar * (0.5f - hv) * 2.0f, 0.05f, 1.0f);
            const float ao = std::clamp(1.0f - hollow * S.aoStrength, 0.35f, 1.0f);
            out[y * size + x] = { (unsigned char)std::lround((nx * 0.5f + 0.5f) * 255.0f), (unsigned char)std::lround((ny * 0.5f + 0.5f) * 255.0f),
                                  (unsigned char)std::lround(rough * 255.0f), (unsigned char)std::lround(ao * 255.0f) };
        }
    return img;
}

// RAYLIBGAME_TERRAIN_ANISO (#4889, for A/B runs): anisotropy of the terrain layer arrays only. A whole number is rounded
// down to 8, 4, 2 or 1; unset, not a number or below 1 keeps the default 8.
static int ParseTerrainAniso(const char* v) {
    if (!v) return 8;
    char* end = nullptr;
    const long n = std::strtol(v, &end, 10);
    if (end == v || *end != '\0' || n < 1) return 8;
    return n >= 8 ? 8 : n >= 4 ? 4 : n >= 2 ? 2 : 1;
}

TextureArray LoadTerrainLayers(int size) {
    TextureArray t;
    if (!glad_glTexImage3D || !glad_glGenTextures) { LOG_WARN("Terrain", "texture arrays unavailable\n"); return t; }
    t.size = size;
    t.layers = LayerCount;
    static const int anisoSetting = ParseTerrainAniso(std::getenv("RAYLIBGAME_TERRAIN_ANISO")); // read once
    const float aniso = std::min((float)anisoSetting, GL_Caps().maxAnisotropy);
    glad_glGenTextures(1, &t.id);
    glad_glBindTexture(GL_TEXTURE_2D_ARRAY_, t.id);
    GpuMemTag gm254_("terrain textures"); // VRAM accounting (#302)
    // (#4841) sRGB: the sampler decodes before filtering, and the mips average light, not stored bytes. Alpha stays linear.
    glad_glTexImage3D(GL_TEXTURE_2D_ARRAY_, 0, (int)GL_SRGB8_ALPHA8_, size, size, LayerCount, 0, GL_RGBA_, GL_UNSIGNED_BYTE_, nullptr);
    std::vector<Image> albedos;
    for (int layer = 0; layer < LayerCount; ++layer) {
        const char* path = TextFormat("assets/textures/terrain/%s.png", TerrainLayerName(layer));
        Image img = FileExists(path) ? LoadImage(path) : GenerateTerrainLayerImage(layer, size);
        ImageFormat(&img, PIXELFORMAT_UNCOMPRESSED_R8G8B8A8);
        if (img.width != size || img.height != size) ImageResize(&img, size, size);
        // (#4841) mud, basalt and gravel: store each texel so the sRGB decode gives what pow(2.2) gave, so near ground keeps
        // its brightness. A copy: the detail maps below still come from the unchanged art.
        Image up = ImageCopy(img);
        if (layer == LayerMud || layer == LayerBasalt || layer == LayerGravel) {
            unsigned char* p = (unsigned char*)up.data;
            for (int i = 0; i < size * size * 4; ++i) {
                if (i % 4 == 3) continue; // alpha is linear
                const float lin = powf(p[i] / 255.0f, 2.2f);
                const float enc = lin <= 0.0031308f ? lin * 12.92f : 1.055f * powf(lin, 1.0f / 2.4f) - 0.055f;
                p[i] = (unsigned char)(enc * 255.0f + 0.5f);
            }
        }
        glad_glTexSubImage3D(GL_TEXTURE_2D_ARRAY_, 0, 0, 0, layer, size, size, 1, GL_RGBA_, GL_UNSIGNED_BYTE_, up.data);
        UnloadImage(up);
        albedos.push_back(img);
    }
    glad_glGenerateMipmap(GL_TEXTURE_2D_ARRAY_);
    glad_glTexParameteri(GL_TEXTURE_2D_ARRAY_, GL_TEXTURE_MIN_FILTER_, (int)GL_LINEAR_MIPMAP_LINEAR_);
    glad_glTexParameteri(GL_TEXTURE_2D_ARRAY_, GL_TEXTURE_MAG_FILTER_, (int)GL_LINEAR_);
    glad_glTexParameteri(GL_TEXTURE_2D_ARRAY_, GL_TEXTURE_WRAP_S_, (int)GL_REPEAT_);
    glad_glTexParameteri(GL_TEXTURE_2D_ARRAY_, GL_TEXTURE_WRAP_T_, (int)GL_REPEAT_);
    if (glad_glTexParameterf && GL_Caps().anisotropic) glad_glTexParameterf(GL_TEXTURE_2D_ARRAY_, GL_TEXTURE_MAX_ANISOTROPY_, aniso); // only where supported (#286)
    // Detail array: normal XY, roughness, AO per layer (assets/textures/terrain/<name>_detail.png overrides).
    const double t0 = GetTime();
    glad_glGenTextures(1, &t.detailId);
    glad_glBindTexture(GL_TEXTURE_2D_ARRAY_, t.detailId);
    GpuMemTag gm274_("terrain textures"); // VRAM accounting (#302)
    glad_glTexImage3D(GL_TEXTURE_2D_ARRAY_, 0, (int)GL_RGBA8_, size, size, LayerCount, 0, GL_RGBA_, GL_UNSIGNED_BYTE_, nullptr);
    for (int layer = 0; layer < LayerCount; ++layer) {
        const char* path = TextFormat("assets/textures/terrain/%s_detail.png", TerrainLayerName(layer));
        Image d = FileExists(path) ? LoadImage(path) : GenerateTerrainLayerDetail(layer, albedos[layer]);
        ImageFormat(&d, PIXELFORMAT_UNCOMPRESSED_R8G8B8A8);
        if (d.width != size || d.height != size) ImageResize(&d, size, size);
        glad_glTexSubImage3D(GL_TEXTURE_2D_ARRAY_, 0, 0, 0, layer, size, size, 1, GL_RGBA_, GL_UNSIGNED_BYTE_, d.data);
        UnloadImage(d);
        UnloadImage(albedos[layer]);
    }
    glad_glGenerateMipmap(GL_TEXTURE_2D_ARRAY_);
    glad_glTexParameteri(GL_TEXTURE_2D_ARRAY_, GL_TEXTURE_MIN_FILTER_, (int)GL_LINEAR_MIPMAP_LINEAR_);
    glad_glTexParameteri(GL_TEXTURE_2D_ARRAY_, GL_TEXTURE_MAG_FILTER_, (int)GL_LINEAR_);
    glad_glTexParameteri(GL_TEXTURE_2D_ARRAY_, GL_TEXTURE_WRAP_S_, (int)GL_REPEAT_);
    glad_glTexParameteri(GL_TEXTURE_2D_ARRAY_, GL_TEXTURE_WRAP_T_, (int)GL_REPEAT_);
    if (glad_glTexParameterf && GL_Caps().anisotropic) glad_glTexParameterf(GL_TEXTURE_2D_ARRAY_, GL_TEXTURE_MAX_ANISOTROPY_, aniso); // only where supported (#286)
    glad_glBindTexture(GL_TEXTURE_2D_ARRAY_, 0);
    LOG_INFO("Terrain", "%d terrain layers (%dx%d) in texture array %u, detail maps %u, aniso setting %d (%.0f ms)\n", LayerCount, size, size, t.id, t.detailId,
                anisoSetting, (GetTime() - t0) * 1000.0);
    return t;
}

void UnloadTextureArray(TextureArray& t) {
    if (t.id && glad_glDeleteTextures) glad_glDeleteTextures(1, &t.id);
    if (t.detailId && glad_glDeleteTextures) glad_glDeleteTextures(1, &t.detailId);
    t = TextureArray{};
}

void BindTextureArray(int unit, const TextureArray& t) {
    glad_glActiveTexture(GL_TEXTURE0_ + unit);
    glad_glBindTexture(GL_TEXTURE_2D_ARRAY_, t.id);
    if (t.detailId) {
        glad_glActiveTexture(GL_TEXTURE0_ + kTerrainDetailUnit);
        glad_glBindTexture(GL_TEXTURE_2D_ARRAY_, t.detailId);
    }
}

void UnbindTextureArray(int unit) {
    glad_glActiveTexture(GL_TEXTURE0_ + unit);
    glad_glBindTexture(GL_TEXTURE_2D_ARRAY_, 0);
    glad_glActiveTexture(GL_TEXTURE0_ + kTerrainDetailUnit);
    glad_glBindTexture(GL_TEXTURE_2D_ARRAY_, 0);
}
#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#1859 L1-L4): every terrain layer tiles without a seam ----
#include <gtest/gtest.h>
#include <utility>

// Mean colour step (|dR|+|dG|+|dB|) between line a and line b (columns, or rows), each pixel first averaged with its 15
// neighbours along the line (wrapping): the per-pixel grain averages out, a seam across the line stays whole.
static double LayerLineStep(const Image& img, int a, int b, bool columns) {
    const Color* px = (const Color*)img.data;
    const int n = img.width, k = 7;
    auto at = [&](int line, int i) { i = (i + n) % n; return columns ? px[i * n + line] : px[line * n + i]; };
    double sum = 0.0;
    for (int i = 0; i < n; ++i) {
        int d[3] = { 0, 0, 0 };
        for (int j = i - k; j <= i + k; ++j) {
            const Color p = at(a, j), q = at(b, j);
            d[0] += p.r - q.r; d[1] += p.g - q.g; d[2] += p.b - q.b;
        }
        sum += (abs(d[0]) + abs(d[1]) + abs(d[2])) / (2.0 * k + 1.0);
    }
    return sum / n;
}

TEST(TerrainLayers, EveryLayerTilesWithoutASeam) {
    constexpr int kSize = 256;
    for (int layer = 0; layer < LayerCount; ++layer) {
        Image img = GenerateTerrainLayerImage(layer, kSize);
        for (bool columns : { true, false }) {
            // The step across the wrap (last line to the first) against the typical (median) step between neighbouring
            // lines inside the tile.
            std::vector<double> inner;
            for (int i = 0; i + 1 < kSize; ++i) inner.push_back(LayerLineStep(img, i, i + 1, columns));
            std::nth_element(inner.begin(), inner.begin() + inner.size() / 2, inner.end());
            const double median = inner[inner.size() / 2], wrap = LayerLineStep(img, kSize - 1, 0, columns);
            EXPECT_LE(wrap, 2.0 * median + 1.0) << TerrainLayerName(layer) << (columns ? ": left/right" : ": top/bottom") << " edge, wrap step " << wrap << ", median inside " << median;
        }
        UnloadImage(img);
    }
}

// #2517: stone covers most underground walls, where the tile's v axis is height. Bands along u (rows lighter or darker
// as a whole) read as level sheets of rock, so the spread of the row means must stay close to that of the column means.
TEST(TerrainLayers, StoneHasNoLevelBands) {
    constexpr int kSize = 256;
    Image img = GenerateTerrainLayerImage(LayerStone, kSize);
    const Color* px = (const Color*)img.data;
    auto spread = [&](bool rows) {
        std::vector<double> mean(kSize, 0.0);
        for (int y = 0; y < kSize; ++y)
            for (int x = 0; x < kSize; ++x) {
                const Color p = px[y * kSize + x];
                mean[rows ? y : x] += (p.r + p.g + p.b) / (3.0 * kSize);
            }
        double m = 0.0, v = 0.0;
        for (double a : mean) m += a / kSize;
        for (double a : mean) v += (a - m) * (a - m) / kSize;
        return sqrt(v);
    };
    const double rows = spread(true), cols = spread(false);
    EXPECT_LE(rows, 1.5 * cols + 1.0) << "stone row-mean spread " << rows << " vs column-mean spread " << cols;
    UnloadImage(img);
}

// #4841: the colour array is sRGB, so its far mips average decoded light, where pow() after filtering decoded the average of
// the stored bytes. A layer with much contrast reads brighter at distance that way; this bounds by how much.
TEST(TerrainLayers, LinearMipMeanStaysNearTheGammaMean) {
    constexpr int kSize = 512;
    auto decode = [](int b) { const double v = b / 255.0; return v <= 0.04045 ? v / 12.92 : pow((v + 0.055) / 1.055, 2.4); };
    for (int layer = 0; layer < LayerCount; ++layer) {
        Image img = GenerateTerrainLayerImage(layer, kSize);
        const Color* px = (const Color*)img.data;
        double lin[3] = {}, byte[3] = {};
        for (int i = 0; i < kSize * kSize; ++i) {
            const int c[3] = { px[i].r, px[i].g, px[i].b };
            for (int k = 0; k < 3; ++k) { lin[k] += decode(c[k]); byte[k] += c[k]; }
        }
        double now = 0.0, before = 0.0;
        const double w[3] = { 0.2126, 0.7152, 0.0722 };
        for (int k = 0; k < 3; ++k) {
            now += w[k] * lin[k] / (kSize * kSize);
            before += w[k] * pow(byte[k] / (255.0 * kSize * kSize), 2.2);
        }
        printf("%-9s far mip luminance %.4f, was %.4f (x%.3f); linear rgb %.3f %.3f %.3f\n", TerrainLayerName(layer), now, before, now / before,
               lin[0] / (kSize * kSize), lin[1] / (kSize * kSize), lin[2] / (kSize * kSize));
        EXPECT_GT(now / before, 0.9) << TerrainLayerName(layer);
        EXPECT_LT(now / before, 1.35) << TerrainLayerName(layer);
        UnloadImage(img);
    }
}

TEST(TerrainLayers, AnisoSettingParsesAndClamps) {
    for (const char* v : { (const char*)nullptr, "", "x", "2x", "0", "-4" }) EXPECT_EQ(ParseTerrainAniso(v), 8) << (v ? v : "(unset)");
    const std::pair<const char*, int> cases[] = { { "1", 1 }, { "2", 2 }, { "3", 2 }, { "4", 4 }, { "7", 4 }, { "8", 8 }, { "16", 8 } };
    for (const auto& [v, want] : cases) EXPECT_EQ(ParseTerrainAniso(v), want) << v;
}
#endif
