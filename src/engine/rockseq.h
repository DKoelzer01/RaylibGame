#ifndef ROCKSEQ_H
#define ROCKSEQ_H

// Rock sequences per region (#3678, slices 1-4): layered sedimentary country built from one 80 m cycle of five fixed
// slots. A region is only five thicknesses, so regions blend sideways without a seam. Behind gStrataSeq
// (RAYLIBGAME_ROCKSEQ=1), off by default; the erosion bake never reads it (its columns are plain StrataColumns).
// No dependencies and no libm (only floor/sqrt), so offline tools include this same file and every machine gets the
// same bits. Every value is a GUESS. Page: claude-media/notes/terrain/2026-12-22-rock-sequences.md.
#include <algorithm>
#include <cmath>
#include <cstdint>

namespace rockseq {
constexpr float CYCLE = 80.0f;
enum Kind : uint8_t { SHALE, SILT, SAND, LIMEST };
enum Region { COASTAL, REDBED, DEEP, CARBONATE, REGIONS };
constexpr int SLOTS = 5; // bottom to top
constexpr Kind SLOT[SLOTS] = { SHALE, SILT, SAND, SHALE, LIMEST };
constexpr float TABLE[REGIONS][SLOTS] = { // m (scaled to CYCLE, so deep water's 79 is fine)
    { 27, 16, 16, 9, 12 }, { 9, 15, 40, 8, 8 }, { 40, 13, 9, 9, 8 }, { 7, 4, 4, 5, 60 } };
constexpr float HARD[4] = { 0.15f, 0.10f, 0.65f, 0.55f };
// Weakly cemented caps (board 7773): that share of the sandstone and limestone members and interbeds, drawn per cycle, is
// only WEAK_HARD (under the 0.5 a fall's cap needs). The share is the one knob for the falls spacing.
constexpr float WEAK_SHARE = 0.5f, WEAK_HARD = 0.35f;
constexpr float INTERBED[REGIONS] = { 0.3f, 0.3f, 0.3f, 0.3f }; // interbed probability per region
constexpr float LENS_BUDGET = 20.0f;    // m of one cycle that may pinch out, so the others swell by about a third at most
constexpr float LENS_WAVE = 2000.0f;    // m: a lens thins out over 300 m or more

struct Column {
    float x = 0, y = 0, z = 0;          // the surface point (m): lateral changes are read here
    float w[REGIONS] = { 1, 0, 0, 0 };  // region weights
    float caprock = 0.0f;               // 0..1 aridity: resistant members thicken inside the cycle
    float weakShare = WEAK_SHARE;       // (tools and tests only set it)
    uint32_t seed = 0;
};

inline float Uni(uint64_t k) {
    k += 0x9E3779B97F4A7C15ull; k = (k ^ (k >> 30)) * 0xBF58476D1CE4E5B9ull; k = (k ^ (k >> 27)) * 0x94D049BB133111EBull;
    return (float)((k ^ (k >> 31)) >> 40) / 16777216.0f;
}
inline uint64_t Mix(uint64_t a, uint64_t b) { return (a ^ (b + 0x9E3779B97F4A7C15ull + (a << 6) + (a >> 2))) * 0xD1B54A32D192ED03ull; }
inline float Smooth01(float t) { t = std::clamp(t, 0.0f, 1.0f); return t * t * (3.0f - 2.0f * t); }
inline float Noise(float x, float y, float z, float wave, uint64_t salt) { // value noise 0..1
    x /= wave; y /= wave; z /= wave;
    const float fx = std::floor(x), fy = std::floor(y), fz = std::floor(z);
    const int ix = (int)fx, iy = (int)fy, iz = (int)fz;
    const float tx = Smooth01(x - fx), ty = Smooth01(y - fy), tz = Smooth01(z - fz);
    auto r = [&](int a, int b, int c) { return Uni(Mix(Mix(Mix(salt, (uint32_t)(ix + a)), (uint32_t)(iy + b)), (uint32_t)(iz + c))); };
    auto l = [](float a, float b, float t) { return a + (b - a) * t; };
    return l(l(l(r(0,0,0), r(1,0,0), tx), l(r(0,1,0), r(1,1,0), tx), ty), l(l(r(0,0,1), r(1,0,1), tx), l(r(0,1,1), r(1,1,1), tx), ty), tz);
}

// Region weights from one smooth ~20 km basin field plus the continent value (< 0 ocean). Not from climate.
inline void Weights(float x, float y, float z, float continent, uint32_t seed, float w[REGIONS]) {
    const float b = Noise(x, y, z, 20000.0f, seed ^ 0xBA51Au);
    const float inland = std::clamp(continent / 0.3f, 0.0f, 1.0f);
    const float centre[REGIONS] = { 0.40f, 0.62f, 0.22f, 0.80f };
    const float land[REGIONS] = { 1.2f - 0.6f * inland, 0.5f + inland, 1.3f - inland, 1.0f };
    float sum = 0;
    for (int r = 0; r < REGIONS; ++r) { // (a rational bell, no exp)
        const float d = (b - centre[r]) / 0.12f, q = 1.0f + 0.25f * d * d;
        w[r] = land[r] / (q * q * q * q) + 1e-6f; sum += w[r];
    }
    for (int r = 0; r < REGIONS; ++r) w[r] /= sum;
}

// The member (one slot of one cycle) at height h (m, the column's warp and tilt already added).
struct Member {
    int cycle, slot;
    float base, thick;  // m: its foot above the cycle's foot, its thickness here
    float pos;          // h above the cycle's foot
    float nominal;      // m: its thickness before the lateral changes
};

inline Member MemberAt(const Column& c, float h) {
    const int cyc = (int)std::floor(h / CYCLE);
    const float pos = h - cyc * CYCLE;
    float nom[SLOTS], th[SLOTS], sum = 0;
    for (int s = 0; s < SLOTS; ++s) {
        const uint64_t k = Mix(Mix((uint64_t)c.seed << 32, (uint32_t)cyc), s);
        float t = 0; for (int r = 0; r < REGIONS; ++r) t += c.w[r] * TABLE[r][s];
        const float u = Uni(k ^ 1);
        t *= 0.45f + 2.2f * u * u * u; // skewed per cycle: most thinner than the table, now and then twice it
        if (Uni(k ^ 7) < 0.10f) t *= Smooth01((t - 24.0f) / 12.0f); // thin members sometimes drop (continuously across regions)
        if (HARD[SLOT[s]] >= 0.5f) t *= 1.0f + 0.6f * c.caprock;
        nom[s] = t; sum += t;
    }
    const float norm = CYCLE / std::max(sum, 1e-3f);
    float used = 0; sum = 0;
    for (int s = 0; s < SLOTS; ++s) {
        const uint64_t k = Mix(Mix((uint64_t)c.seed << 32, (uint32_t)cyc), s);
        nom[s] *= norm;
        float lat = 0.85f + 0.3f * Noise(c.x, c.y, c.z, 1500.0f, k ^ 0x11); // uneven thickness
        if (Uni(k ^ 9) < 0.34f && nom[s] > 0.01f) { // a lens, as far as the cycle's budget goes
            const float strength = std::clamp((LENS_BUDGET - used) / nom[s], 0.0f, 1.0f);
            used += nom[s] * strength;
            lat *= 1.0f - strength * (1.0f - Smooth01((Noise(c.x, c.y, c.z, LENS_WAVE, k ^ 0x22) - 0.35f) / 0.35f));
        }
        th[s] = nom[s] * lat; sum += th[s];
    }
    const float scale = CYCLE / std::max(sum, 1e-3f);
    float base = 0; int s = 0;
    for (; s < SLOTS - 1; ++s) { th[s] *= scale; if (pos < base + th[s]) break; base += th[s]; }
    if (s == SLOTS - 1) th[s] = CYCLE - base;
    return { cyc, s, base, th[s], pos, nom[s] };
}

// A hard rock's hardness under the weak-cap draw of its member or sub-bed `key`; soft rock is returned as is.
inline float Cemented(const Column& c, uint64_t key, float hard) {
    if (hard < 0.5f) return hard;
    const float t = std::clamp((c.weakShare * 1.1f - Uni(Mix(key, 0xCE3))) / 0.1f, 0.0f, 1.0f);
    return hard * (1.0f - t) + WEAK_HARD * t;
}
inline uint64_t MemberKey(const Column& c, const Member& m) { return Mix(Mix((uint64_t)c.seed << 32 | 0x5EB, (uint32_t)m.cycle), m.slot); }
// The whole member's hardness (interbeds apart): what ledges stand on.
inline float MemberHard(const Column& c, const Member& m) { return Cemented(c, MemberKey(c, m), HARD[SLOT[m.slot]]); }

struct Rock { Kind kind; float hard; bool interbed; };

// The rock at h: the member's, or an opposite-hardness interbed in one of its ~8 m sub-beds. probability >= 0 replaces
// the regions' interbed probability (offline tools).
inline Rock At(const Column& c, float h, float probability = -1.0f) {
    const Member m = MemberAt(c, h);
    Rock a{ SLOT[m.slot], HARD[SLOT[m.slot]], false };
    float p = 0; for (int r = 0; r < REGIONS; ++r) p += c.w[r] * INTERBED[r];
    if (probability >= 0.0f) p = probability;
    // Sub-beds are measured in nominal metres, so they thin with their member.
    const float u = std::clamp((m.pos - m.base) / std::max(0.01f, m.thick), 0.0f, 1.0f) * std::max(0.5f, m.nominal);
    const uint64_t mk = MemberKey(c, m);
    float top = 0, len = 0; uint64_t sk = mk;
    for (int i = 1; i < 64; ++i) {
        sk = Mix(mk, i);
        const float q = Uni(sk ^ 2);
        len = 4.0f + 28.0f * q * q * q; // median 7.5 m, mean 11 m
        top += len;
        if (top > u) break;
    }
    // An interbed thins to nothing where the chance field drops past its draw (a pinch-out, not a vertical cut).
    const float chance = p * 2.0f * Noise(c.x, c.y, c.z, 3500.0f, mk ^ 0xC3);
    const float full = std::clamp((chance + 0.025f - Uni(sk ^ 3)) / 0.05f, 0.0f, 1.0f);
    if (std::fabs((top - u) / len - 0.5f) < 0.5f * full) {
        a.interbed = true; a.kind = a.hard >= 0.5f ? SHALE : SAND; a.hard = HARD[a.kind];
    }
    a.hard = Cemented(c, a.interbed ? sk : mk, a.hard);
    return a;
}

// Fine beds 0.5-3 m, mostly thin, lenses 200-600 m long: some show a sibling rock. Faces, materials and digging only;
// rivers and the bake never read them.
inline Kind Fine(const Column& c, float h, Kind kind) {
    const int block = (int)std::floor(h / 12.0f);
    float top = block * 12.0f; uint64_t k = 0;
    for (int i = 0; i < 24; ++i) {
        k = Mix(Mix((uint64_t)c.seed << 32 | 0xF1E, (uint32_t)block), i);
        const float u = Uni(k);
        top += 0.5f + 2.5f * u * u;
        if (top > h) break;
    }
    if (Uni(k ^ 6) >= 0.4f) return kind;
    if (Noise(c.x, c.y, c.z, 200.0f + 400.0f * Uni(k ^ 5), k ^ 0x33) < 0.5f) return kind;
    switch (kind) {
        case SHALE: return SILT;
        case SILT: return SHALE;
        case SAND: return SILT;
        default: return SAND;
    }
}
}

#endif
