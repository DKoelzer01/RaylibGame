#include "strata.h"
#include "detmath.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>

namespace {
    uint32_t Hash(int32_t x, int32_t y, int32_t z, uint32_t seed) {
        uint32_t h = (uint32_t)x * 73856093u ^ (uint32_t)y * 19349663u ^ (uint32_t)z * 83492791u ^ seed * 2654435761u;
        h ^= h >> 16; h *= 0x7feb352du; h ^= h >> 15; h *= 0x846ca68bu; h ^= h >> 16;
        return h;
    }
    float Rand01(int32_t x, int32_t y, int32_t z, uint32_t seed) { return (Hash(x, y, z, seed) & 0xFFFFFFu) / 16777216.0f; }
    // Smooth 3D value noise in [0, 1] (cell size 1).
    float ValueNoise(Vector3 p, uint32_t seed) {
        const float fx = floorf(p.x), fy = floorf(p.y), fz = floorf(p.z);
        const int32_t ix = (int32_t)fx, iy = (int32_t)fy, iz = (int32_t)fz;
        float tx = p.x - fx, ty = p.y - fy, tz = p.z - fz;
        tx = tx * tx * (3.0f - 2.0f * tx); ty = ty * ty * (3.0f - 2.0f * ty); tz = tz * tz * (3.0f - 2.0f * tz);
        auto r = [&](int dx, int dy, int dz) { return Rand01(ix + dx, iy + dy, iz + dz, seed); };
        const float x00 = r(0, 0, 0) + (r(1, 0, 0) - r(0, 0, 0)) * tx, x10 = r(0, 1, 0) + (r(1, 1, 0) - r(0, 1, 0)) * tx;
        const float x01 = r(0, 0, 1) + (r(1, 0, 1) - r(0, 0, 1)) * tx, x11 = r(0, 1, 1) + (r(1, 1, 1) - r(0, 1, 1)) * tx;
        const float y0 = x00 + (x10 - x00) * ty, y1 = x01 + (x11 - x01) * ty;
        return y0 + (y1 - y0) * tz;
    }
    Vector3 Scaled(Vector3 s, float inv) { return { s.x * inv, s.y * inv, s.z * inv }; }
}

namespace {
    float FaultField(Vector3 s, unsigned int seed, float& region);
    float FaultStep(Vector3 s, float f, float region, unsigned int seed);
}

StrataColumn Strata_Column(Vector3 s, float continent, unsigned int seed) {
    StrataColumn c;
    // Provinces: basalt on the sea floor and in rare volcanic regions (~9 km), granite cores in the inland ranges (~15 km
    // regions where the continent value is high), layered sediments everywhere else.
    const float volcanic = ValueNoise(Scaled(s, 1.0f / 9000.0f), seed ^ 0xB5A17u);
    const float granite = ValueNoise(Scaled(s, 1.0f / 15000.0f), seed ^ 0x6A41Eu);
    if (continent < -0.02f || volcanic > 0.80f) c.province = 2;
    else if (continent > 0.30f && granite > 0.42f) c.province = 1;
    // Broad layers (40-150 m thick by region), a share of them resistant; warped over ~2.5 km and tilted over ~8 km by
    // up to ~150 m, so cliff bands wander and dip rather than following the contours.
    c.thick = 40.0f + 110.0f * ValueNoise(Scaled(s, 1.0f / 20000.0f), seed ^ 0x7A1C3u);
    c.hardShare = (uint8_t)(255.0f * (0.35f + 0.25f * ValueNoise(Scaled(s, 1.0f / 12000.0f), seed ^ 0x5AE2u)));
    c.offset = 300.0f * (ValueNoise(Scaled(s, 1.0f / 8000.0f), seed ^ 0x711Fu) - 0.5f)
             + 70.0f * (ValueNoise(Scaled(s, 1.0f / 2500.0f), seed ^ 0x3A9Bu) - 0.5f);
    // Cuestas and hogbacks (#591): in rare fold regions (~20 km) the layers dip 5-40% along a regional axis, so each
    // resistant layer crops out as a ridge along the strike (thick / dip apart: ~200-1600 m) that the bake carves
    // out of the soft beds: gentle dips give cuestas (a scarp and a long back slope), steep ones hogbacks. Basalt
    // flows and granite cores don't fold here.
    if (c.province == 0) {
        const float w = Strata_FoldWeight(s, seed);
        if (w > 0.0f) {
            const float dip = 0.05f + 0.35f * ValueNoise(Scaled(s, 1.0f / 30000.0f), seed ^ 0xF01D1u);
            const float a = 6.2831853f * ValueNoise(Scaled(s, 1.0f / 40000.0f), seed ^ 0xF01D2u);
            // Folds (anticlines and synclines ~16 km apart) across an axis in a fixed frame (on a ~20 km region the
            // sphere is near enough flat): limbs dip up to `dip`. A periodic offset keeps the fade-in at the region's
            // edge gentle (a planar tilt would sweep through layers metres apart there).
            const Vector3 axis = { det::Cosf(a), 0.5f * det::Sinf(a), det::Sinf(a) };
            const float lambda = 2500.0f;
            c.offset += w * dip * lambda * det::Sinf((s.x * axis.x + s.y * axis.y + s.z * axis.z) / lambda);
        }
    }
    // Fault scarps (#590): hard rock on the raised side near the line, so the escarpment stands while the bake wears it.
    float region = 0.0f;
    const float f = FaultField(s, seed, region);
    if (region > 0.0f && f > -0.006f && f < 0.05f && c.province == 0)
        c.hardShare = (uint8_t)std::max<float>(c.hardShare, 255.0f * (0.6f + 0.25f * region));
    if (gStrataBeds) {
        // #2064: the raised block carries its beds up with it, so they step across the fault by its throw (before, the
        // land stepped and the layers ran on level through the scarp).
        if (region > 0.0f) c.offset -= FaultStep(s, f, region, seed);
        c.pinch = ValueNoise(Scaled(s, 1.0f / 3500.0f), seed ^ 0xB3D5u);
    }
    return c;
}

StrataBed Strata_BedAt(const StrataColumn& c, float h, unsigned int seed) {
    // Basalt flows with softer ash beds between them (flows ~0.6 of a layer).
    const bool basalt = c.province == 2;
    const float thick = (basalt ? 0.6f : 1.0f) * c.thick;
    const float share = basalt ? std::max(c.hardShare / 255.0f, 0.65f) : c.hardShare / 255.0f;
    const float t = (h + c.offset) / thick;
    if (!gStrataBeds) { // #587's even layers
        const int32_t i = (int32_t)floorf(t);
        return { i, t - floorf(t), thick, Rand01(i, 0, basalt ? 11 : 0, seed) < share };
    }
    // #2064: sets of four nominal layers. In each the beds' shares are skewed (0.2 + 2.4 r^3: most beds thin, now and then
    // one three or four times the mean), every bed a quarter likely lenticular (it thins to nothing where the column's
    // lateral value is under its threshold: a pinch-out, which shifts the beds above it down), resistant beds thickened by
    // the caprock weight; the set keeps its total, so the beds can be walked in one pass. Equal layers read as built
    // terraces (#543). One hash per bed: this runs per bake cell and step.
    constexpr int kSet = 4;
    const int32_t j = (int32_t)floorf(t / kSet);
    const float u = t - (float)j * kSet;
    float w[kSet], sum = 0.0f;
    bool hard[kSet];
    for (int k = 0; k < kSet; ++k) {
        const uint32_t hb = Hash(j, k, basalt ? 0x2064B : 0x2064, seed);
        const float r = (hb & 0x3FFu) / 1024.0f, hr = ((hb >> 10) & 0x3FFu) / 1024.0f;
        const float lens = ((hb >> 20) & 0x3Fu) / 64.0f, th = ((hb >> 26) & 0x3Fu) / 64.0f;
        hard[k] = hr < share;
        float wk = 0.2f + 2.4f * r * r * r;
        if (lens < 0.25f) wk *= std::clamp((c.pinch - th) / 0.15f + 0.5f, 0.0f, 1.0f);
        if (hard[k]) wk *= 1.0f + 3.0f * c.caprock; // (GUESS)
        w[k] = wk; sum += wk;
    }
    const float scale = kSet / std::max(sum, 1e-3f);
    float acc = 0.0f;
    for (int k = 0; k < kSet; ++k) {
        const float wk = w[k] * scale;
        if (u < acc + wk || k == kSet - 1)
            return { j * kSet + k, std::clamp((u - acc) / std::max(wk, 1e-4f), 0.0f, 1.0f), wk * thick, hard[k] };
        acc += wk;
    }
    return { j * kSet, 0.0f, thick, false }; // (unreached)
}

RockType Strata_RockAt(const StrataColumn& c, float h, unsigned int seed) {
    if (c.province == 1) return RockType::Granite;
    if (c.province == 3) return RockType::Limestone; // karst: massive limestone (#592)
    const StrataBed b = Strata_BedAt(c, h, seed);
    if (c.province == 2) return b.hard ? RockType::Basalt : RockType::Soft;
    if (!b.hard) return RockType::Soft;
    const float kind = Rand01(b.index, 0, 1, seed);
    // Marble: a rare thin band at the foot of a resistant layer.
    if (kind < 0.08f) return b.frac < 0.35f ? RockType::Marble : RockType::Limestone;
    return kind < 0.55f ? RockType::Sandstone : RockType::Limestone;
}

namespace {
    RockType SeqRock(const RockColumn& c, rockseq::Kind k) {
        switch (k) {
            case rockseq::SHALE: return RockType::Shale;
            case rockseq::SILT: return RockType::Soft;
            case rockseq::SAND: return RockType::Sandstone;
            default: return c.baked ? RockType::Marble : RockType::Limestone;
        }
    }
    template <class Column>
    RockType RockAtDepthOf(const Column& c, Vector3 p, float h, float depth, float hScale, unsigned int seed);
}

StrataBed Strata_BedAt(const RockColumn& c, float h, unsigned int seed) {
    if (!c.seq) return Strata_BedAt(static_cast<const StrataColumn&>(c), h, seed);
    const rockseq::Member m = rockseq::MemberAt(c.q, h + c.offset);
    return { m.cycle * rockseq::SLOTS + m.slot, std::clamp((m.pos - m.base) / std::max(m.thick, 1e-4f), 0.0f, 1.0f), m.thick,
             rockseq::MemberHard(c.q, m) >= 0.5f };
}

float Strata_HardnessAt(const RockColumn& c, float h, unsigned int seed) {
    if (!c.seq) return Strata_Hardness(Strata_RockAt(c, h, seed));
    const float k = rockseq::At(c.q, h + c.offset).hard + (c.baked ? 0.2f : 0.0f) - 0.15f * c.shatter;
    return std::clamp(k, 0.05f, 1.0f);
}

float Strata_LedgeAt(const RockColumn& c, float h) {
    const float hard = rockseq::MemberHard(c.q, rockseq::MemberAt(c.q, h + c.offset));
    return hard >= 0.5f ? 1.0f : hard >= 0.25f ? 0.5f : 0.0f; // (soft rock is 0.15 at most, a weak cap 0.35)
}

RockType Strata_RockAt(const RockColumn& c, float h, unsigned int seed) {
    if (!c.seq) return Strata_RockAt(static_cast<const StrataColumn&>(c), h, seed);
    return SeqRock(c, rockseq::At(c.q, h + c.offset).kind);
}

std::string Strata_JoinRefusal(const std::string& worldgen, bool on) {
    const bool server = ("\n" + worldgen).find(std::string("\n") + kRockSeqJoinLine) != std::string::npos;
    if (server == on) return std::string();
    return server ? "the server has rock sequences on: start the game with RAYLIBGAME_ROCKSEQ=1"
                  : "the server has rock sequences off: start the game without RAYLIBGAME_ROCKSEQ";
}

RockType Strata_FineRock(const RockColumn& c, float h, RockType r) {
    if (!c.seq) return r;
    rockseq::Kind k;
    switch (r) {
        case RockType::Shale: k = rockseq::SHALE; break;
        case RockType::Soft: k = rockseq::SILT; break;
        case RockType::Sandstone: k = rockseq::SAND; break;
        case RockType::Limestone: case RockType::Marble: k = rockseq::LIMEST; break;
        default: return r; // basement
    }
    const rockseq::Kind f = rockseq::Fine(c.q, h + c.offset, k);
    return f == k ? r : SeqRock(c, f);
}

RockType Strata_RockAtDepth(const StrataColumn& c, Vector3 p, float h, float depth, float hScale, unsigned int seed) {
    return RockAtDepthOf(c, p, h, depth, hScale, seed);
}
RockType Strata_RockAtDepth(const RockColumn& c, Vector3 p, float h, float depth, float hScale, unsigned int seed) {
    return RockAtDepthOf(c, p, h, depth, hScale, seed);
}

namespace {
template <class Column>
RockType RockAtDepthOf(const Column& c, Vector3 p, float h, float depth, float hScale, unsigned int seed) {
    if (!gStrataDeep || depth < 15.0f) return Strata_RockAt(c, h, seed);
    const float w = std::clamp((depth - 15.0f) / 25.0f, 0.0f, 1.0f); // the 3D field fades in from 15 to 40 m under the ground
    auto n = [&](float scale, uint32_t salt) { return ValueNoise(Scaled(p, 1.0f / scale), seed ^ salt) - 0.5f; }; // -0.5..0.5
    // The crystalline basement under the sediment pile (200-500 m thick by region, its floor rough by +-20 m), and under a
    // granite core's skin: granite, plain rock (gneiss) and rare marble in 3D blobs (~80 m, ragged at ~25 m), cut by
    // basalt dykes - thin near-vertical sheets (~3-4 m) where a ~150 m field crosses zero. (GUESS values)
    const float sedBase = 200.0f + 300.0f * ValueNoise(Scaled(p, 1.0f / 4000.0f), seed ^ 0x2517Au) + 40.0f * n(60.0f, 0x2517Bu);
    if ((c.province != 2 && depth > sedBase) || (c.province == 1 && depth > 40.0f)) {
        // The dyke: within 1.75 m of the field's zero surface, by |n| / |grad n| (a plain |n| threshold widened into blobs
        // tens of metres across where the noise is flat; there, no dyke). The gradient by 1 m differences, only near zero.
        const float n0 = n(150.0f, 0x2517Cu);
        if (fabsf(n0) < 0.05f) {
            auto at = [&](float dx, float dy, float dz) { return ValueNoise(Scaled(Vector3{ p.x + dx, p.y + dy, p.z + dz }, 1.0f / 150.0f), seed ^ 0x2517Cu) - 0.5f; };
            const float gx = at(1.0f, 0.0f, 0.0f) - n0, gy = at(0.0f, 1.0f, 0.0f) - n0, gz = at(0.0f, 0.0f, 1.0f) - n0;
            const float g = std::sqrt(gx * gx + gy * gy + gz * gz);
            if (g > 1e-6f && fabsf(n0) < 1.75f * g) return RockType::Basalt;
        }
        const float b = n(80.0f, 0x2517Du) + 0.3f * n(25.0f, 0x2517Eu) + (c.province == 1 ? 0.25f : 0.0f);
        return b > 0.08f ? RockType::Granite : b < -0.28f ? RockType::Marble : RockType::Soft;
    }
    if (c.province == 1 || c.province == 3) return Strata_RockAt(c, h, seed); // a granite skin, massive karst limestone
    // Sediments and basalt flows keep their beds (layers are right there) but warped in 3D, +-12 m over ~60 m and +-4 m over
    // ~15 m, so a bed waves along a passage instead of lying as a flat sheet; resistant lenses (sandstone) in the soft beds.
    const float warp = w * (24.0f * n(60.0f, 0x2517Fu) + 8.0f * n(15.0f, 0x25180u));
    const RockType r = Strata_RockAt(c, h + warp / std::max(hScale, 1e-3f), seed);
    if (r == RockType::Soft && c.province == 0 && n(30.0f, 0x25181u) > 0.32f + 0.2f * (1.0f - w)) return RockType::Sandstone;
    return r;
}
}

namespace {
    // Fault field (#590): the region weight (0 outside the rare fault regions) and the signed value whose zero crossing
    // is the fault line (> 0 on the raised side). ~25 km cells give lines tens of km long; a ~6 km warp curves them.
    float FaultField(Vector3 s, unsigned int seed, float& region) {
        const float r = ValueNoise(Scaled(s, 1.0f / 40000.0f), seed ^ 0xFA170u);
        region = r < 0.6f ? 0.0f : std::min(1.0f, (r - 0.6f) / 0.08f);
        if (region <= 0.0f) return 0.0f;
        return ValueNoise(Scaled(s, 1.0f / 25000.0f), seed ^ 0xFA171u) - 0.5f
             + 0.04f * (ValueNoise(Scaled(s, 1.0f / 6000.0f), seed ^ 0xFA172u) - 0.5f);
    }
}

float Strata_FaultValue(Vector3 s, unsigned int seed, float* region) {
    float r = 0.0f;
    const float f = FaultField(s, seed, r);
    if (region) *region = r;
    return f;
}

float Strata_FaultUplift(Vector3 s, unsigned int seed) {
    float region = 0.0f;
    const float f = FaultField(s, seed, region);
    if (region <= 0.0f) return 0.0f;
    return FaultStep(s, f, region, seed);
}

namespace {
float FaultStep(Vector3 s, float f, float region, unsigned int seed) {
    // A step ~150 m wide (the field changes ~4e-5 per metre): three cells of the bake's 50 m grid, which wears it; steep
    // enough (~0.8-2) that the cliff profile (#588) gives the hard raised side a face.
    float t = std::clamp((f + 0.003f) / 0.006f, 0.0f, 1.0f);
    t = t * t * (3.0f - 2.0f * t);
    const float offset = 50.0f + 250.0f * ValueNoise(Scaled(s, 1.0f / 30000.0f), seed ^ 0xFA173u);
    return region * offset * t;
}
}

float Strata_Hardness(RockType r) {
    switch (r) {
        case RockType::Granite: return 1.0f;
        case RockType::Basalt: return 0.9f;
        case RockType::Marble: return 0.85f;
        case RockType::Sandstone: return 0.65f;
        case RockType::Limestone: return 0.55f;
        case RockType::Shale: return 0.15f;
        default: return 0.1f;
    }
}

float Strata_Erodibility(RockType r) { return 1.6f - 1.45f * Strata_Hardness(r); }

namespace {
    float ReachUni(uint64_t key) { // 0..1
        key += 0x9E3779B97F4A7C15ull;
        key = (key ^ (key >> 30)) * 0xBF58476D1CE4E5B9ull;
        key = (key ^ (key >> 27)) * 0x94D049BB133111EBull;
        return (float)((key ^ (key >> 31)) >> 40) / 16777216.0f;
    }
    float ReachNoise(Vector3 p, float wave, uint64_t salt) { // value noise 0..1 with a 64-bit salt (one field per bed)
        const float x = p.x / wave, y = p.y / wave, z = p.z / wave;
        const int ix = (int)floorf(x), iy = (int)floorf(y), iz = (int)floorf(z);
        auto sm = [](float t) { return t * t * (3 - 2 * t); };
        const float tx = sm(x - ix), ty = sm(y - iy), tz = sm(z - iz);
        auto r = [&](int a, int b, int c) { return ReachUni(salt ^ ((uint64_t)(uint32_t)(ix + a) * 73856093ull) ^ ((uint64_t)(uint32_t)(iy + b) * 19349663ull << 20) ^ ((uint64_t)(uint32_t)(iz + c) * 83492791ull << 40)); };
        auto l = [](float a, float b, float t) { return a + (b - a) * t; };
        return l(l(l(r(0,0,0), r(1,0,0), tx), l(r(0,1,0), r(1,1,0), tx), ty), l(l(r(0,0,1), r(1,0,1), tx), l(r(0,1,1), r(1,1,1), tx), ty), tz);
    }
    float ReachGauss(uint64_t a, uint64_t b) { return sqrtf(-2.0f * det::Logf(std::max(1e-6f, ReachUni(a)))) * det::Cosf(6.2831853f * ReachUni(b)); }

    // A granite core's hardness: 1, or 0.2-0.45 in a fracture zone (two joint sets per 20 km region, ~1.2 km apart,
    // 40-160 m wide).
    float ReachGranite(Vector3 s, unsigned int seed) {
        const float cell = 20000.0f;
        const int cx = (int)floorf(s.x / cell), cy = (int)floorf(s.y / cell), cz = (int)floorf(s.z / cell);
        const uint64_t rk = ((uint64_t)seed << 32) ^ ((uint64_t)(uint32_t)cx * 1000003ull) ^ ((uint64_t)(uint32_t)cy * 999983ull << 16) ^ ((uint64_t)(uint32_t)cz * 777767ull << 40) ^ 0xF4AC7;
        const Vector3 up = Vector3Normalize({ (cx + 0.5f) * cell, (cy + 0.5f) * cell, (cz + 0.5f) * cell });
        const Vector3 ref = fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 };
        const Vector3 e = Vector3Normalize(Vector3CrossProduct(ref, up)), n = Vector3CrossProduct(up, e);
        const float az1 = 3.14159265f * ReachUni(rk), az2 = az1 + (60.0f + 30.0f * ReachUni(rk ^ 1)) * 3.14159265f / 180.0f;
        float hardness = 1.0f;
        for (int set = 0; set < 2; ++set) {
            const float az = set ? az2 : az1;
            const Vector3 nj = Vector3Add(Vector3Scale(e, det::Cosf(az)), Vector3Scale(n, det::Sinf(az)));
            const float t = Vector3DotProduct(s, nj);
            const int i = (int)floorf(t / 1200.0f);
            for (int j = i - 1; j <= i + 1; ++j) {
                const uint64_t zk = rk ^ ((uint64_t)(uint32_t)j * 0x9E3779B1ull) ^ ((uint64_t)(set + 1) << 56);
                if (ReachUni(zk) >= 0.7f) continue;
                const float centre = (j + 0.2f + 0.6f * ReachUni(zk ^ 1)) * 1200.0f;
                const float width = std::clamp(80.0f * det::Expf(0.4f * ReachGauss(zk ^ 2, zk ^ 3)), 40.0f, 160.0f);
                if (fabsf(t - centre) < 0.5f * width) hardness = std::min(hardness, 0.2f + 0.25f * ReachUni(zk ^ 4));
            }
        }
        return hardness;
    }
}

float Strata_ReachHardness(const StrataColumn& c, Vector3 s, float h, float hScale, bool canyon, unsigned int seed) {
    constexpr float kInterbeds = 0.32f, kMedian = 8.0f; // the share of sub-beds that are interbeds (set for the user's spacing A); m
    if (c.province == 1) return ReachGranite(s, seed);
    const float base = Strata_Hardness(Strata_RockAt(c, h, seed));
    const StrataBed bd = Strata_BedAt(c, h, seed);
    const uint64_t bk = ((uint64_t)seed << 32) ^ ((uint64_t)c.province << 56) ^ ((uint64_t)(uint32_t)bd.index * 1000003ull);
    const float bed = std::clamp(base + 0.4f * ReachUni(bk) - 0.2f + 0.3f * ReachNoise(s, 3500.0f, bk ^ 0xA1) - 0.15f, 0.0f, 1.0f);
    if (canyon) return bed;
    // The sub-bed: walked up from the bed's base, thicknesses log-normal about the median.
    const float pos = bd.frac * bd.thick * hScale, median = c.province == 2 ? kMedian * 1.25f : kMedian;
    const float thickMul = det::Expf(ReachNoise(s, 3500.0f, bk ^ 0xB2) - 0.5f);
    float top = 0.0f;
    uint64_t sk = bk;
    for (int i = 1; i < 400; ++i) {
        sk = bk ^ ((uint64_t)i * 0xD1B54A32D192ED03ull);
        top += std::clamp(median * det::Expf(0.8f * ReachGauss(sk ^ 1, sk ^ 2)), 1.0f, 30.0f) * thickMul;
        if (top > pos) break;
    }
    const float scale = c.province == 2 ? 0.2f / 0.3f : c.province == 3 ? 0.5f : 1.0f;
    if (ReachUni(sk ^ 3) < kInterbeds * scale * 2.0f * ReachNoise(s, 3500.0f, bk ^ 0xC3))
        return c.province == 2 || c.province == 3 ? 0.2f : base >= 0.5f ? 0.1f : 0.65f;
    return std::clamp(bed + 0.2f * ReachUni(sk ^ 4) - 0.1f, 0.0f, 1.0f);
}

const char* Strata_Item(RockType r) {
    switch (r) {
        case RockType::Granite: return "granite";
        case RockType::Basalt: return "basalt";
        case RockType::Sandstone: return "sandstone";
        case RockType::Limestone: return "limestone";
        case RockType::Marble: return "marble";
        default: return "stone";
    }
}

float Strata_FoldWeight(Vector3 s, unsigned int seed) {
    if (!gStrataFolds) return 0.0f;
    const float fold = ValueNoise(Scaled(s, 1.0f / 20000.0f), seed ^ 0xF01D0u);
    return fold > 0.62f ? std::min(1.0f, (fold - 0.62f) / 0.06f) : 0.0f;
}

float Strata_OutcropBump(const StrataColumn& c, float h, unsigned int seed) {
    if (c.province != 0) return 0.0f;
    const StrataBed b = Strata_BedAt(c, h, seed);
    return b.hard ? det::Sinf(3.14159265f * b.frac) : 0.0f;
}

float Strata_KarstWeight(Vector3 s, unsigned int seed) {
    const float k = ValueNoise(Scaled(s, 1.0f / 10000.0f), seed ^ 0x4A257u);
    return k > 0.66f ? std::min(1.0f, (k - 0.66f) / 0.05f) : 0.0f;
}

float Strata_KarstRelief(Vector3 s, unsigned int seed) {
    // Jittered 3D Voronoi on a 300 m grid (the surface slices it into a 2D pattern): the nearest feature's cell decides.
    const float cell = 300.0f;
    const float gx = s.x / cell, gy = s.y / cell, gz = s.z / cell;
    const int32_t ix = (int32_t)floorf(gx), iy = (int32_t)floorf(gy), iz = (int32_t)floorf(gz);
    float best = 1e9f; int32_t bx = 0, by = 0, bz = 0;
    for (int dz = -1; dz <= 1; ++dz)
        for (int dy = -1; dy <= 1; ++dy)
            for (int dx = -1; dx <= 1; ++dx) {
                const int32_t cx = ix + dx, cy = iy + dy, cz = iz + dz;
                const float fx = cx + 0.15f + 0.7f * Rand01(cx, cy, cz, seed ^ 0x4A258u) - gx;
                const float fy = cy + 0.15f + 0.7f * Rand01(cx, cy, cz, seed ^ 0x4A259u) - gy;
                const float fz = cz + 0.15f + 0.7f * Rand01(cx, cy, cz, seed ^ 0x4A25Au) - gz;
                const float d2 = fx * fx + fy * fy + fz * fz;
                if (d2 < best) { best = d2; bx = cx; by = cy; bz = cz; }
            }
    const float dist = sqrtf(best) * cell;
    const float kind = Rand01(bx, by, bz, seed ^ 0x4A25Bu);
    const float size = Rand01(bx, by, bz, seed ^ 0x4A25Cu);
    auto smooth = [](float e0, float e1, float x) { float t = std::clamp((x - e0) / (e1 - e0), 0.0f, 1.0f); return t * t * (3.0f - 2.0f * t); };
    if (kind < 0.55f) { // a tower: 60-200 m tall, 50-140 m in radius, steep sides
        const float r0 = 50.0f + 90.0f * size;
        return (60.0f + 140.0f * Rand01(bx, by, bz, seed ^ 0x4A25Du)) * (1.0f - smooth(0.6f * r0, r0, dist));
    }
    if (kind > 0.85f) { // a doline: a 15-40 m bowl, 40-90 m in radius
        const float r0 = 40.0f + 50.0f * size;
        return -(15.0f + 25.0f * size) * (1.0f - smooth(0.0f, r0, dist));
    }
    return 0.0f;
}

void Strata_KarstDolines(Vector3 lo, Vector3 hi, float R, unsigned int seed, std::vector<KarstDoline>& out) {
    // The doline features of Strata_KarstRelief (the same grid, jitter and kinds) whose surface centre (the feature
    // projected onto the sphere of radius R) lies in [lo, hi] and where the bowl really dips (a nearer tower can own the
    // spot instead): for the karst caves' sinks (#1052).
    const float cell = 300.0f;
    const int32_t x0 = (int32_t)floorf((lo.x - cell) / cell), x1 = (int32_t)floorf((hi.x + cell) / cell);
    const int32_t y0 = (int32_t)floorf((lo.y - cell) / cell), y1 = (int32_t)floorf((hi.y + cell) / cell);
    const int32_t z0 = (int32_t)floorf((lo.z - cell) / cell), z1 = (int32_t)floorf((hi.z + cell) / cell);
    for (int32_t cz = z0; cz <= z1; ++cz)
        for (int32_t cy = y0; cy <= y1; ++cy)
            for (int32_t cx = x0; cx <= x1; ++cx) {
                if (Rand01(cx, cy, cz, seed ^ 0x4A25Bu) <= 0.85f) continue;   // not a doline
                const Vector3 F = { (cx + 0.15f + 0.7f * Rand01(cx, cy, cz, seed ^ 0x4A258u)) * cell,
                                    (cy + 0.15f + 0.7f * Rand01(cx, cy, cz, seed ^ 0x4A259u)) * cell,
                                    (cz + 0.15f + 0.7f * Rand01(cx, cy, cz, seed ^ 0x4A25Au)) * cell };
                const float fl = sqrtf(F.x * F.x + F.y * F.y + F.z * F.z);
                if (fl < 1.0f) continue;
                const Vector3 dir = { F.x / fl, F.y / fl, F.z / fl };
                const Vector3 onR = { dir.x * R, dir.y * R, dir.z * R };
                if (onR.x < lo.x || onR.y < lo.y || onR.z < lo.z || onR.x >= hi.x || onR.y >= hi.y || onR.z >= hi.z) continue;
                const float depth = -Strata_KarstRelief(onR, seed);
                if (depth < 4.0f) continue;                                    // off the sphere's slice, or a tower's ground
                const float size = Rand01(cx, cy, cz, seed ^ 0x4A25Cu);
                const float r0 = 40.0f + 50.0f * size, off = fl - R;
                out.push_back({ dir, sqrtf(std::max(0.0f, r0 * r0 - off * off)), depth, (uint32_t)Hash(cx, cy, cz, seed ^ 0x4A25Eu) });
            }
}

float Strata_Volcano(Vector3 s, float planetRadius, unsigned int seed, float* weight) {
    // A jittered 20 km grid; 2% of cells hold a volcano at their feature point (projected onto the sphere): ~10 on a
    // 47 km planet.
    const float cell = 20000.0f;
    const float gx = s.x / cell, gy = s.y / cell, gz = s.z / cell;
    const int32_t ix = (int32_t)floorf(gx), iy = (int32_t)floorf(gy), iz = (int32_t)floorf(gz);
    const float len = sqrtf(s.x * s.x + s.y * s.y + s.z * s.z);
    float best = 0.0f, bestW = 0.0f;
    for (int dz = -1; dz <= 1; ++dz)
        for (int dy = -1; dy <= 1; ++dy)
            for (int dx = -1; dx <= 1; ++dx) {
                const int32_t cx = ix + dx, cy = iy + dy, cz = iz + dz;
                if (Rand01(cx, cy, cz, seed ^ 0x7015Au) >= 0.02f) continue;
                Vector3 f = { (cx + Rand01(cx, cy, cz, seed ^ 0x7015Bu)) * cell, (cy + Rand01(cx, cy, cz, seed ^ 0x7015Cu)) * cell,
                              (cz + Rand01(cx, cy, cz, seed ^ 0x7015Du)) * cell };
                const float fl = sqrtf(f.x * f.x + f.y * f.y + f.z * f.z);
                if (fl < 1.0f) continue;
                f = Scaled(f, planetRadius / fl);
                const Vector3 sp = Scaled(s, planetRadius / std::max(len, 1.0f));
                const float dist = sqrtf((sp.x - f.x) * (sp.x - f.x) + (sp.y - f.y) * (sp.y - f.y) + (sp.z - f.z) * (sp.z - f.z));
                const float H = 1000.0f + 2000.0f * Rand01(cx, cy, cz, seed ^ 0x7015Eu);
                const float R = 4.0f * H;
                if (dist >= R) continue;
                const float q = dist / R;
                // Concave cone; the summit opens into a crater (small) or a caldera (a quarter of them, wide).
                const float qc = Rand01(cx, cy, cz, seed ^ 0x7015Fu) < 0.25f ? 0.16f : 0.07f;
                const float cone = H * (1.0f - q) * (1.0f - q);
                float h = cone;
                if (q < qc) {
                    const float rim = H * (1.0f - qc) * (1.0f - qc);
                    const float depth = (qc > 0.1f ? 0.25f : 0.12f) * H * (1.0f - (q / qc) * (q / qc));
                    h = rim - depth;
                }
                if (h > best) { best = h; bestW = 1.0f - q; }
            }
    if (weight) *weight = bestW;
    return best;
}

namespace {
    // Double value noise on the unit sphere for the rock province field (#3678): the file's existing integer cell
    // hashes (Hash/Rand01 above) with double interpolation - bit-identical every run, no transcendentals.
    double DNoise(Vector3 dir, double invCell, uint32_t seed) {
        const double px = dir.x * invCell, py = dir.y * invCell, pz = dir.z * invCell;
        const int32_t ix = (int32_t)floor(px), iy = (int32_t)floor(py), iz = (int32_t)floor(pz);
        double tx = px - ix, ty = py - iy, tz = pz - iz;
        tx = tx * tx * (3.0 - 2.0 * tx); ty = ty * ty * (3.0 - 2.0 * ty); tz = tz * tz * (3.0 - 2.0 * tz);
        auto r = [&](int dx, int dy, int dz) { return (double)Rand01(ix + dx, iy + dy, iz + dz, seed); };
        const double x00 = r(0, 0, 0) + (r(1, 0, 0) - r(0, 0, 0)) * tx, x10 = r(0, 1, 0) + (r(1, 1, 0) - r(0, 1, 0)) * tx;
        const double x01 = r(0, 0, 1) + (r(1, 0, 1) - r(0, 0, 1)) * tx, x11 = r(0, 1, 1) + (r(1, 1, 1) - r(0, 1, 1)) * tx;
        const double y0 = x00 + (x10 - x00) * ty, y1 = x01 + (x11 - x01) * ty;
        return y0 + (y1 - y0) * tz;
    }
}

uint8_t Strata_RockProvince(Vector3 dir, unsigned int seed, float depth) {
    // Slice 1 (#3678): `depth` (m under the surface) is pinned for the wiring slices, not read here, so the field
    // stays a pure function of direction. The same provinces, salts and thresholds as Strata_Column /
    // Strata_KarstWeight, as angular cells on the unit sphere so the field needs no body radius (0.15 rad ~ 9 km at
    // a 60 km radius: volcanic/basalt; 0.25 rad ~ 15 km: granite cores; 1/6 rad ~ 10 km: karst). The continent gate
    // is left to the wiring slices: this field is generated before the bake and has no continent to read.
    (void)depth;
    if (DNoise(dir, 1.0 / 0.15, seed ^ 0xB5A17u) > 0.80) return 2;
    if (DNoise(dir, 1.0 / 0.25, seed ^ 0x6A41Eu) > 0.42) return 1;
    if (DNoise(dir, 6.0, seed ^ 0x4A257u) > 0.66) return 3;
    return 0;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"

// #2064: the beds tile the column without gaps, their thicknesses are skewed (not #543's even treads), lenticular beds
// pinch out with the lateral value, the caprock weight thickens the resistant beds, and the even layers come back with
// RAYLIBGAME_STRATA_BEDS=0.
TEST(Strata, BedsSkewedLenticularAndTiled) {
    StrataColumn c; c.thick = 80.0f; c.hardShare = 115;
    struct Stats { int beds = 0; double sum = 0, sum2 = 0, maxT = 0, hard = 0, soft = 0; int nHard = 0, nSoft = 0; std::vector<float> t; };
    auto walk = [&](const StrataColumn& col) {
        Stats s;
        int32_t last = INT32_MIN; float lastFrac = 1.0f;
        for (float h = -4000.0f; h < 4000.0f; h += 0.25f) {
            const StrataBed b = Strata_BedAt(col, h, 42u);
            EXPECT_GE(b.frac, 0.0f); EXPECT_LE(b.frac, 1.0f);
            if (b.index == last) { EXPECT_GE(b.frac, lastFrac - 1e-4f) << "a bed's height runs backwards"; lastFrac = b.frac; continue; }
            if (last != INT32_MIN) { EXPECT_GT(b.index, last); EXPECT_LT(b.frac * b.thick, 0.3f) << "a gap under bed " << b.index; }
            last = b.index; lastFrac = b.frac;
            ++s.beds; s.sum += b.thick; s.sum2 += (double)b.thick * b.thick; s.maxT = std::max<double>(s.maxT, b.thick); s.t.push_back(b.thick);
            if (b.hard) { s.hard += b.thick; ++s.nHard; } else { s.soft += b.thick; ++s.nSoft; }
        }
        return s;
    };
    const Stats a = walk(c);
    ASSERT_GT(a.beds, 50);
    const double mean = a.sum / a.beds, cv = std::sqrt(std::max(0.0, a.sum2 / a.beds - mean * mean)) / mean;
    EXPECT_GT(cv, 0.5) << "the beds are too even (#543's terraces)";
    EXPECT_GT(a.maxT / mean, 2.5) << "no thick bed";

    StrataColumn p0 = c, p1 = c; p0.pinch = 0.0f; p1.pinch = 1.0f;
    int pinched = 0;
    for (float h = -4000.0f; h < 4000.0f; h += 40.0f) pinched += Strata_BedAt(p0, h, 42u).index != Strata_BedAt(p1, h, 42u).index;
    EXPECT_GT(pinched, 10) << "no bed pinches out across the lateral value";

    StrataColumn cap = c; cap.caprock = 1.0f;
    const Stats k = walk(cap);
    EXPECT_GT((k.hard / k.nHard) / (k.soft / k.nSoft), 1.8 * (a.hard / a.nHard) / (a.soft / a.nSoft)) << "the caprock weight didn't thicken the resistant beds";

    gStrataBeds = false;
    const Stats e = walk(c);
    gStrataBeds = true;
    EXPECT_NEAR(e.maxT, 80.0, 1e-3); EXPECT_NEAR(e.sum / e.beds, 80.0, 1e-3);
}

// #2517: underground rock from a 3D field. Within 15 m of the ground it is the stratum's (the surface keeps its look); at
// 100 m level lines through sediments cross rock changes (flat sheets by height never change along one); at 700 m,
// under the sediment pile, it is crystalline basement (granite, plain rock, marble) with a few percent of basalt dykes and
// no sandstone or limestone; RAYLIBGAME_STRATA_DEEP=0 gives the stratum's rock at every depth.
TEST(Strata, UndergroundRockIsA3DField) {
    StrataColumn c; c.province = 0; c.thick = 80.0f; c.hardShare = 115;
    int same = 0, n = 0, linesWithChanges = 0, lines = 0, flatChanges = 0;
    int deep[(int)RockType::Count] = {}, deepN = 0;
    for (int i = 0; i < 40; ++i) {
        const Vector3 o = { 1000.0f * i, 60000.0f, 700.0f * i };
        // The surface: the stratum's rock.
        for (float depth : { 0.0f, 5.0f, 14.9f }) {
            const float h = -depth;
            same += Strata_RockAtDepth(c, Vector3{ o.x, o.y + h, o.z }, h, depth, 1.0f, 42u) == Strata_RockAt(c, h, 42u);
            ++n;
        }
        // A level line 100 m down, 400 m long: changes along it (with the field off, flat sheets, a level line never has any).
        for (bool on : { true, false }) {
            gStrataDeep = on;
            int changes = 0; RockType last = RockType::Count;
            for (float x = 0.0f; x < 400.0f; x += 2.0f) {
                const RockType r = Strata_RockAtDepth(c, Vector3{ o.x + x, o.y - 100.0f, o.z }, -100.0f, 100.0f, 1.0f, 42u);
                changes += last != RockType::Count && r != last; last = r;
            }
            if (on) { linesWithChanges += changes > 0; ++lines; } else flatChanges += changes;
        }
        gStrataDeep = true;
        // The basement.
        for (float x = 0.0f; x < 400.0f; x += 4.0f) {
            ++deep[(int)Strata_RockAtDepth(c, Vector3{ o.x + x, o.y - 700.0f, o.z + 0.5f * x }, -700.0f, 700.0f, 1.0f, 42u)];
            ++deepN;
        }
    }
    EXPECT_EQ(same, n) << "the rock near the surface moved";
    // Sediments keep their beds (80 m thick here) warped +-16 m, so a level line crosses a bed boundary only near one: about
    // 40% of lines (16 of 40 on seed 42); flat sheets give none.
    EXPECT_EQ(flatChanges, 0);
    EXPECT_GT(linesWithChanges, lines / 4) << "the rock 100 m down still lies in flat sheets";
    EXPECT_EQ(deep[(int)RockType::Sandstone] + deep[(int)RockType::Limestone], 0) << "sediments in the basement at 700 m";
    EXPECT_GT(deep[(int)RockType::Granite], deepN / 5);
    EXPECT_GT(deep[(int)RockType::Soft], deepN / 10);
    const float dykes = (float)deep[(int)RockType::Basalt] / deepN;
    EXPECT_GT(dykes, 0.003f); EXPECT_LT(dykes, 0.10f);
    // Dykes are thin sheets: basalt runs along lines through the basement, 0.5 m steps (crossing at any angle, so a run is
    // the sheet's thickness or more).
    std::vector<float> runs;
    for (int i = 0; i < 400; ++i) {
        const Vector3 o = { 997.0f * i, 59300.0f + 13.0f * (i % 7), 613.0f * i };
        const float dy = 0.3f * ((i % 5) - 2), dz = 0.5f * ((i % 3) - 1), dl = std::sqrt(1.0f + dy * dy + dz * dz);
        float run = 0.0f;
        for (float t = 0.0f; t < 600.0f; t += 0.5f) {
            const Vector3 p = { o.x + t / dl, o.y + t * dy / dl, o.z + t * dz / dl };
            if (Strata_RockAtDepth(c, p, -700.0f, 700.0f, 1.0f, 42u) == RockType::Basalt) run += 0.5f;
            else if (run > 0.0f) { runs.push_back(run); run = 0.0f; }
        }
    }
    ASSERT_GT(runs.size(), 10u);
    std::sort(runs.begin(), runs.end());
    const float median = runs[runs.size() / 2], p90 = runs[runs.size() * 9 / 10];
    printf("dyke runs: %zu, median %.1f m, p90 %.1f m, max %.1f m\n", runs.size(), median, p90, runs.back());
    // Seed 42: median 5 m, p90 11 m (lines cross the 3.5 m sheets at angles; a grazing one runs far along). A plain |n|
    // threshold gave 9 m and 22 m (max 105 m: blobs).
    EXPECT_LT(median, 7.0f) << "dykes are blobs, not sheets";
    EXPECT_LT(p90, 16.0f) << "dykes are blobs, not sheets";
    gStrataDeep = false;
    EXPECT_EQ(Strata_RockAtDepth(c, Vector3{ 0.0f, 59300.0f, 0.0f }, -700.0f, 700.0f, 1.0f, 42u), Strata_RockAt(c, -700.0f, 42u));
    gStrataDeep = true;
}

// #2064: across a fault the beds step by its throw: the raised side's offset is lowered by the uplift.
// (#3678 step 1) The river rock: in range, the same on every call, thin sub-beds inside a bed, none in a canyon column.
TEST(Strata, ReachRockHasSubBedsExceptInCanyons) {
    StrataColumn c;
    const Vector3 s = { 1200.0f, 59000.0f, -3400.0f };
    int steps = 0, canyonSteps = 0;
    float prev = -1.0f, prevCanyon = -1.0f;
    for (float h = 0.0f; h < 800.0f; h += 0.5f) {
        const float v = Strata_ReachHardness(c, s, h, 1.0f, false, 42u), w = Strata_ReachHardness(c, s, h, 1.0f, true, 42u);
        ASSERT_GE(v, 0.0f);
        ASSERT_LE(v, 1.0f);
        ASSERT_EQ(v, Strata_ReachHardness(c, s, h, 1.0f, false, 42u));
        steps += v != prev; canyonSteps += w != prevCanyon;
        prev = v; prevCanyon = w;
    }
    EXPECT_GT(steps, 2 * canyonSteps);
    c.province = 1; // a granite core: firm, or a fracture zone
    int firm = 0, zone = 0;
    for (float x = 0.0f; x < 12000.0f; x += 20.0f) {
        const float v = Strata_ReachHardness(c, Vector3{ x, 59000.0f, 0.3f * x }, 0.0f, 1.0f, false, 42u);
        firm += v == 1.0f; zone += v < 0.5f;
    }
    EXPECT_GT(firm, zone);
    EXPECT_GT(zone, 0);
}

TEST(Strata, BedsStepAcrossAFault) {
    int found = 0;
    for (int i = 0; i < 20000 && found < 20; ++i) {
        const float y = 1.0f - 2.0f * (i + 0.5f) / 20000.0f, r = std::sqrt(std::max(0.0f, 1.0f - y * y)), a = 2.39996323f * i;
        const Vector3 s = { 60000.0f * r * std::cos(a), 60000.0f * y, 60000.0f * r * std::sin(a) };
        const float up = Strata_FaultUplift(s, 42u);
        if (up < 20.0f) continue;
        gStrataBeds = false;
        const StrataColumn even = Strata_Column(s, 0.1f, 42u);
        gStrataBeds = true;
        const StrataColumn beds = Strata_Column(s, 0.1f, 42u);
        EXPECT_NEAR(even.offset - beds.offset, up, 1e-3f);
        ++found;
    }
    EXPECT_GT(found, 0) << "no fault on the test sphere";
}

// #3678 slice 1: the shared rock province field is pure and spans the planet: the same input gives the same province,
// every id is in the table's range (StrataColumn::province's 0..3), and a sample of directions over the planet gives
// more than one province (they are regions, not one everywhere).
TEST(Strata, RockProvinceField) {
    int seen[4] = {}, distinct = 0;
    for (int i = 0; i < 4000; ++i) {
        // A Fibonacci sphere of unit directions (the field takes the direction; any radius gives the same province).
        const float y = 1.0f - 2.0f * (i + 0.5f) / 4000.0f, r = std::sqrt(std::max(0.0f, 1.0f - y * y));
        const float a = 2.39996323f * i;
        const Vector3 dir = { r * std::cos(a), y, r * std::sin(a) };
        const uint8_t p = Strata_RockProvince(dir, 42u);
        EXPECT_LE(p, 3) << "province id outside the table's range (StrataColumn::province)";
        if (p <= 3 && !seen[p]) { seen[p] = 1; ++distinct; }
        // Pure: the same input gives the same id, however the depth argument is filled in.
        EXPECT_EQ(p, Strata_RockProvince(dir, 42u, 0.0f));
        EXPECT_EQ(p, Strata_RockProvince(dir, 42u, 250.0f));
    }
    EXPECT_GT(distinct, 1) << "one province everywhere: the field is not a province field";
}
// #3678: with the switch off (seq false) a RockColumn is the plain column; the bake's columns are plain.
TEST(RockSeq, OffIsThePlainColumn) {
    StrataColumn c; c.thick = 80.0f; c.hardShare = 115; c.offset = 13.0f;
    RockColumn r; static_cast<StrataColumn&>(r) = c;
    for (float h = -900.0f; h < 900.0f; h += 0.7f) {
        const StrataBed a = Strata_BedAt(c, h, 42u), b = Strata_BedAt(r, h, 42u);
        ASSERT_EQ(a.index, b.index); ASSERT_EQ(a.frac, b.frac); ASSERT_EQ(a.thick, b.thick); ASSERT_EQ(a.hard, b.hard);
        ASSERT_EQ(Strata_RockAt(c, h, 42u), Strata_RockAt(r, h, 42u));
        ASSERT_EQ(Strata_RockAtDepth(c, { h, 60000.0f, 0.0f }, h, 30.0f, 1.0f, 42u), Strata_RockAtDepth(r, { h, 60000.0f, 0.0f }, h, 30.0f, 1.0f, 42u));
        ASSERT_EQ(Strata_FineRock(r, h, Strata_RockAt(r, h, 42u)), Strata_RockAt(r, h, 42u));
        ASSERT_EQ(Strata_HardnessAt(r, h, 42u), Strata_Hardness(Strata_RockAt(c, h, 42u)));
    }
}

// Weak caps (board 7773): about the share asked for of the sandstone and limestone members is weakly cemented, the rest
// keeps its hardness, and share 0 changes nothing.
TEST(RockSeq, WeakCapShare) {
    rockseq::Column c; c.seed = 42;
    int hard = 0, weak = 0, strong = 0;
    for (int cyc = 0; cyc < 2000; ++cyc) {
        float top = 0.0f;
        for (int n = 0; n < rockseq::SLOTS && top < rockseq::CYCLE - 0.01f; ++n) {
            const rockseq::Member m = rockseq::MemberAt(c, cyc * rockseq::CYCLE + top + 0.005f);
            top = m.base + m.thick;
            const float base = rockseq::HARD[rockseq::SLOT[m.slot]], k = rockseq::MemberHard(c, m);
            rockseq::Column none = c; none.weakShare = 0.0f;
            ASSERT_EQ(rockseq::MemberHard(none, m), base);
            if (base < 0.5f) { ASSERT_EQ(k, base); continue; }
            ++hard; weak += k < 0.5f; strong += k >= 0.5f;
        }
    }
    ASSERT_GT(hard, 1000);
    EXPECT_NEAR((float)weak / hard, rockseq::WEAK_SHARE, 0.05f);
    EXPECT_GT(strong, 0);
}

// Members tile each 80 m cycle, keep running along a cliff (lenses thin out over hundreds of metres, no seam between
// regions) and none swells far past its nominal thickness.
TEST(RockSeq, MembersTileAndThinGently) {
    float steepest = 0.0f, swell = 0.0f;
    for (int reg = 0; reg < rockseq::REGIONS; ++reg) {
        rockseq::Column c; c.seed = 42; c.w[0] = 0.0f; c.w[reg] = 1.0f;
        for (int cyc = -3; cyc < 6; ++cyc) {
            float last[rockseq::SLOTS] = {};
            for (float x = 0.0f; x < 6000.0f; x += 10.0f) {
                c.x = x;
                float top = 0.0f;
                for (int n = 0; n < rockseq::SLOTS && top < rockseq::CYCLE - 0.01f; ++n) {
                    const rockseq::Member m = rockseq::MemberAt(c, cyc * rockseq::CYCLE + top + 0.005f);
                    ASSERT_NEAR(m.base, top, 0.01f);
                    if (x > 0.0f) steepest = std::max(steepest, std::fabs(m.thick - last[m.slot]));
                    last[m.slot] = m.thick;
                    if (m.nominal > 5.0f) swell = std::max(swell, m.thick / m.nominal);
                    top = m.base + m.thick;
                }
                EXPECT_NEAR(top, rockseq::CYCLE, 0.05f);
            }
        }
    }
    printf("rockseq: most change in 10 m %.2f m, most swelling x%.2f\n", steepest, swell);
    EXPECT_LT(steepest, 1.5f);
    EXPECT_LT(swell, 2.0f);
    // A blend of two regions lies between them: no seam.
    rockseq::Column a; a.seed = 42;
    for (float w = 0.0f; w < 1.0f; w += 0.01f) {
        rockseq::Column p = a, q = a;
        p.w[0] = 1.0f - w; p.w[2] = w; q.w[0] = 0.99f - w; q.w[2] = w + 0.01f;
        for (float h = 1.0f; h < 800.0f; h += 80.0f) {
            const rockseq::Member m = rockseq::MemberAt(p, h), n = rockseq::MemberAt(q, h);
            if (m.slot == n.slot) EXPECT_LT(std::fabs(m.thick - n.thick), 4.0f);
        }
    }
}

// Every region has contacts a fall can sit on (hard >= 0.5 over softer by >= 0.3, cap >= 2 m), and shale, sandstone,
// limestone and fine beds.
TEST(RockSeq, ContactsAndRocksInEveryRegion) {
    for (int reg = 0; reg < rockseq::REGIONS; ++reg) {
        rockseq::Column c; c.seed = 42; c.w[0] = 0.0f; c.w[reg] = 1.0f;
        int contacts = 0, seen[4] = {}, fine = 0; float metres = 0.0f;
        for (int q = 0; q < 200; ++q) {
            c.x = 97.0f * q; c.z = 131.0f * (q % 37);
            float run = 0.0f, prev = 1.0f;
            for (float h = 800.0f; h >= 0.0f; h -= 0.25f) {
                const rockseq::Rock r = rockseq::At(c, h);
                if (run >= 2.0f && r.hard <= prev - 0.3f) ++contacts;
                run = r.hard >= 0.5f ? run + 0.25f : 0.0f; prev = r.hard;
                ++seen[r.kind]; fine += rockseq::Fine(c, h, r.kind) != r.kind;
            }
            metres += 800.0f;
        }
        const float K = 100.0f * contacts / metres;
        printf("rockseq: region %d K %.2f per 100 m\n", reg, K);
        EXPECT_GT(K, 1.0f); EXPECT_LT(K, 5.0f);
        for (int k = 0; k < 4; ++k) EXPECT_GT(seen[k], 0) << "region " << reg << " lacks rock " << k;
        EXPECT_GT(fine, 0);
    }
}

TEST(RockSeq, JoinRefusedWhenTheSwitchesDiffer) {
    const std::string off = "ocean 0\nmountains 1\n", on = off + kRockSeqJoinLine;
    EXPECT_TRUE(Strata_JoinRefusal(off, false).empty());
    EXPECT_TRUE(Strata_JoinRefusal(on, true).empty());
    EXPECT_FALSE(Strata_JoinRefusal(on, false).empty());
    EXPECT_FALSE(Strata_JoinRefusal(off, true).empty());
    EXPECT_TRUE(Strata_JoinRefusal(kRockSeqJoinLine, true).empty());
}

TEST(RockSeq, ShatterRampsWithoutAStep) {
    EXPECT_EQ(Strata_Shatter(0.0f), 0.0f);
    EXPECT_EQ(Strata_Shatter(1.0f), 1.0f);
    for (float f = 0.0f; f < 1.0f; f += 0.001f) {
        const float d = Strata_Shatter(f + 0.001f) - Strata_Shatter(f);
        ASSERT_GE(d, 0.0f);
        ASSERT_LT(d, 0.01f);
    }
}
#endif
