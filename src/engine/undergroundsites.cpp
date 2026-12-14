#include "undergroundsites.h"
#include "depthtable.h"
#include "voxel.h"

#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>

namespace {
constexpr float kCell = kUndergroundSiteCell;
constexpr uint32_t kSalt = 0x51735eedu;
constexpr float kMinDepth = 30.0f;      // m of rock over the room box's top
constexpr float kMinPassage = 2.0f;     // m: the anchor passage's radius, at least
constexpr float kClear = 3.0f;          // m of rock between the room box and any cave's nominal wall
constexpr int kTries = 12;              // passages tried per cell
// m round the cell whose caves are checked against the room box. caveSpansNear returns a span whose own bounds (its
// radius included) reach the query box, so this only has to cover kClear; the rest is slack (it was 8 m).
constexpr float kCaveReach = 16.0f;

uint32_t Hash(int x, int y, int z, uint32_t seed) {
    uint32_t h = (uint32_t)x * 73856093u ^ (uint32_t)y * 19349663u ^ (uint32_t)z * 83492791u ^ seed * 2654435761u;
    h ^= h >> 16; h *= 0x7feb352du; h ^= h >> 15; h *= 0x846ca68bu; h ^= h >> 16;
    return h;
}
float Unit(uint32_t& h) { h = h * 1664525u + 1013904223u; return (h >> 8) * (1.0f / 16777216.0f); }

// The least distance from the segment a-b to the site's box. The distance to a box is convex along a line, so a ternary
// search finds the least (to a few mm; sampling every 2 m undercut the margin by up to a metre).
float SegmentToBox(const UndergroundSite& s, Vector3 a, Vector3 b) {
    float lo = 0.0f, hi = 1.0f;
    for (int i = 0; i < 28; ++i) {
        const float m1 = lo + (hi - lo) / 3.0f, m2 = hi - (hi - lo) / 3.0f;
        if (UndergroundSites_BoxDistance(s, Vector3Lerp(a, b, m1)) <= UndergroundSites_BoxDistance(s, Vector3Lerp(a, b, m2))) hi = m2;
        else lo = m1;
    }
    return UndergroundSites_BoxDistance(s, Vector3Lerp(a, b, 0.5f * (lo + hi)));
}

// (#3772) A shallow Native-era site is a ruin: the loot cache rolls its place and kind from the site's own seed.
void RollShallowRuin(UndergroundSite& s, int cx, int cy, int cz) {
    if (s.era != UndergroundEra::Native || kDepth.bandAt(s.depth) != DepthBand::Shallow) return;
    s.ruin = true;
    uint32_t r = Hash(cx, cy, cz, s.seed ^ 0x9e3779b9u);
    s.cacheLocal = { (Unit(r) * 2.0f - 1.0f) * (kUndergroundSiteHalfLong - 2.0f),
                     (Unit(r) * 2.0f - 1.0f) * (kUndergroundSiteHalfSide - 2.0f),
                     -(kUndergroundSiteHalfUp - 1.0f) };
    s.cacheKind = Unit(r) < 0.7f ? 0 : 1;
}
}

float UndergroundSites_Chance(float depth, float toMantle) {
    if (depth < kDepth.shallow + kMinDepth || toMantle < kDepth.mantleClearance + 2.0f * kUndergroundSiteHalfUp) return 0.0f;
    switch (kDepth.bandAt(depth)) {
        case DepthBand::Shallow: return 0.12f;
        case DepthBand::Middle: return 0.08f;
        case DepthBand::Deep: return 0.05f;
        default: return 0.0f;
    }
}

void UndergroundSites_Corners(const UndergroundSite& s, Vector3 out[8]) {
    for (int i = 0; i < 8; ++i) {
        const float a = (i & 1) ? 1.0f : -1.0f, b = (i & 2) ? 1.0f : -1.0f, c = (i & 4) ? 1.0f : -1.0f;
        out[i] = Vector3Add(s.centre, Vector3Add(Vector3Scale(s.dir, a * kUndergroundSiteHalfLong),
                                                 Vector3Add(Vector3Scale(s.side, b * kUndergroundSiteHalfSide), Vector3Scale(s.up, c * kUndergroundSiteHalfUp))));
    }
}

float UndergroundSites_BoxDistance(const UndergroundSite& s, Vector3 p) {
    const Vector3 q = Vector3Subtract(p, s.centre);
    const float dx = std::max(fabsf(Vector3DotProduct(q, s.dir)) - kUndergroundSiteHalfLong, 0.0f);
    const float dy = std::max(fabsf(Vector3DotProduct(q, s.side)) - kUndergroundSiteHalfSide, 0.0f);
    const float dz = std::max(fabsf(Vector3DotProduct(q, s.up)) - kUndergroundSiteHalfUp, 0.0f);
    return sqrtf(dx * dx + dy * dy + dz * dz);
}

UndergroundSite UndergroundSites_Of(const PlanetField& pf, int cx, int cy, int cz) {
    UndergroundSite none;
    none.cx = cx; none.cy = cy; none.cz = cz;
    if (pf.moon) return none;
    const Vector3 lo = { cx * kCell, cy * kCell, cz * kCell }, hi = Vector3AddValue(lo, kCell);
    const Vector3 mid = Vector3AddValue(lo, 0.5f * kCell);
    const float midLen = Vector3Length(mid);
    if (midLen < 1.0f) return none;
    const float mantle = pf.mantleRadiusValue();
    uint32_t h = Hash(cx, cy, cz, pf.oreSeed ^ kSalt);
    const float cellDepth = pf.radius + pf.elevation(Vector3Scale(mid, 1.0f / midLen)) - midLen;
    if (Unit(h) >= UndergroundSites_Chance(cellDepth, midLen - mantle)) return none;

    // The cell's passages, and every cave near enough to matter to a box inside the cell.
    std::vector<PlanetField::CaveSpan> spans;
    pf.caveSpansNear(Vector3SubtractValue(lo, kCaveReach), Vector3AddValue(hi, kCaveReach), spans);
    std::vector<int> cand;
    for (int i = 0; i < (int)spans.size(); ++i) {
        const PlanetField::CaveSpan& sp = spans[i];
        const Vector3 m = Vector3Scale(Vector3Add(sp.a, sp.b), 0.5f);
        if (sp.kind != 0 || std::min(sp.ra, sp.rb) < kMinPassage) continue;
        if (m.x < lo.x || m.y < lo.y || m.z < lo.z || m.x >= hi.x || m.y >= hi.y || m.z >= hi.z) continue;
        cand.push_back(i);
    }
    if (cand.empty()) return none;
    const int start = (int)(Unit(h) * cand.size()) % (int)cand.size();
    const float firstSign = Unit(h) < 0.5f ? 1.0f : -1.0f;
    const float eraRoll = Unit(h);
    for (int t = 0; t < kTries && t < (int)cand.size(); ++t) {
        const PlanetField::CaveSpan& sp = spans[cand[(start + t) % cand.size()]];
        const Vector3 m = Vector3Scale(Vector3Add(sp.a, sp.b), 0.5f);
        const Vector3 up = Vector3Normalize(m), ax = Vector3Normalize(Vector3Subtract(sp.b, sp.a));
        if (fabsf(Vector3DotProduct(ax, up)) > 0.8f) continue; // a steep passage: no level wall to leave by
        const Vector3 level = Vector3Normalize(Vector3CrossProduct(up, ax));
        const float r = std::max(sp.ra, sp.rb);
        for (int k = 0; k < 2; ++k) {
            UndergroundSite s = none;
            s.dir = Vector3Scale(level, k == 0 ? firstSign : -firstSign);
            s.up = up;
            s.side = Vector3CrossProduct(s.up, s.dir);
            s.anchor = m; s.anchorRadius = r;
            s.centre = Vector3Add(m, Vector3Scale(s.dir, r + kUndergroundSiteEntry + kUndergroundSiteHalfLong));
            // Inside its cell (so no two sites can meet), under enough rock, over the mantle.
            Vector3 corner[8];
            UndergroundSites_Corners(s, corner);
            bool ok = true;
            for (const Vector3& c : corner) {
                const float cl = Vector3Length(c);
                ok = ok && c.x >= lo.x && c.y >= lo.y && c.z >= lo.z && c.x < hi.x && c.y < hi.y && c.z < hi.z;
                ok = ok && cl - mantle > kDepth.mantleClearance;
                ok = ok && pf.radius + pf.elevation(Vector3Scale(c, 1.0f / cl)) - cl > kMinDepth;
            }
            if (!ok) continue;
            // Clear of every cave of the graph (the anchor passage too: the entrance corridor is longer than the margin).
            for (const PlanetField::CaveSpan& o : spans)
                if (SegmentToBox(s, o.a, o.b) < std::max(o.ra, o.rb) + kClear) { ok = false; break; }
            if (!ok) continue;
            // In solid ground as the density has it (noise caverns, geodes, wall noise): the corners, the face middles, the centre.
            ok = pf.baseDensity(s.centre) >= ISO_LEVEL && pf.baseDensity(m) < ISO_LEVEL;
            for (const Vector3& c : corner) ok = ok && pf.baseDensity(c) >= ISO_LEVEL;
            for (int f = 0; f < 6 && ok; ++f) {
                const Vector3 axis = f < 2 ? s.dir : f < 4 ? s.side : s.up;
                const float half = f < 2 ? kUndergroundSiteHalfLong : f < 4 ? kUndergroundSiteHalfSide : kUndergroundSiteHalfUp;
                ok = pf.baseDensity(Vector3Add(s.centre, Vector3Scale(axis, (f & 1) ? half : -half))) >= ISO_LEVEL;
            }
            if (!ok) continue;
            const float cl = Vector3Length(s.centre);
            s.depth = pf.radius + pf.elevation(Vector3Scale(s.centre, 1.0f / cl)) - cl;
            s.region = Underground_RegionAt(pf, s.centre);
            // The native civilisation is the older and the deeper one: 3 sites in 10 in the shallow band, 6 in 10 in the deep.
            s.era = eraRoll < (kDepth.bandAt(s.depth) == DepthBand::Deep ? 0.6f : kDepth.bandAt(s.depth) == DepthBand::Middle ? 0.45f : 0.3f)
                        ? UndergroundEra::Native : UndergroundEra::Colony;
            s.seed = Hash(cx, cy, cz, h);
            RollShallowRuin(s, cx, cy, cz);
            s.exists = true;
            return s;
        }
    }
    return none;
}

void UndergroundSites_Near(const PlanetField& pf, Vector3 p, float radius, std::vector<UndergroundSite>& out) {
    out.clear();
    const int x0 = (int)floorf((p.x - radius) / kCell), x1 = (int)floorf((p.x + radius) / kCell);
    const int y0 = (int)floorf((p.y - radius) / kCell), y1 = (int)floorf((p.y + radius) / kCell);
    const int z0 = (int)floorf((p.z - radius) / kCell), z1 = (int)floorf((p.z + radius) / kCell);
    for (int x = x0; x <= x1; ++x)
        for (int y = y0; y <= y1; ++y)
            for (int z = z0; z <= z1; ++z) {
                const UndergroundSite s = UndergroundSites_Of(pf, x, y, z);
                if (s.exists && Vector3Distance(s.centre, p) <= radius) out.push_back(s);
            }
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"

TEST(UndergroundSites, ChanceByBand) {
    EXPECT_EQ(UndergroundSites_Chance(10.0f, 800.0f), 0.0f) << "above the caves";
    EXPECT_EQ(UndergroundSites_Chance(40.0f, 800.0f), 0.0f) << "too little rock over a room";
    EXPECT_FLOAT_EQ(UndergroundSites_Chance(100.0f, 800.0f), 0.12f);
    EXPECT_FLOAT_EQ(UndergroundSites_Chance(300.0f, 600.0f), 0.08f);
    EXPECT_FLOAT_EQ(UndergroundSites_Chance(600.0f, 300.0f), 0.05f);
    EXPECT_EQ(UndergroundSites_Chance(880.0f, 20.0f), 0.0f) << "at the mantle";
}

TEST(UndergroundSites, BoxDistance) {
    UndergroundSite s;
    s.dir = { 1, 0, 0 }; s.side = { 0, 0, 1 }; s.up = { 0, 1, 0 }; s.centre = { 100, 200, 300 };
    EXPECT_FLOAT_EQ(UndergroundSites_BoxDistance(s, s.centre), 0.0f);
    EXPECT_FLOAT_EQ(UndergroundSites_BoxDistance(s, { 100 + kUndergroundSiteHalfLong + 3.0f, 200, 300 }), 3.0f);
    EXPECT_FLOAT_EQ(UndergroundSites_BoxDistance(s, { 100, 200 - kUndergroundSiteHalfUp - 4.0f, 300 + kUndergroundSiteHalfSide + 3.0f }), 5.0f);
    Vector3 c[8];
    UndergroundSites_Corners(s, c);
    for (const Vector3& p : c) EXPECT_NEAR(UndergroundSites_BoxDistance(s, p), 0.0f, 1e-3f);
}

// Sites under a patch of the planet: a pure function of the seed, each joined to an open passage by a level entrance,
// its room box in solid rock, inside its cell and clear of every cave.
TEST(UndergroundSites, SitesJoinAPassageAndStayInSolidRock) {
    PlanetField f(42u, 32000.0f, false);
    const Vector3 dir = Vector3Normalize({ 0.3f, 0.8f, 0.52f });
    const Vector3 p = Vector3Scale(dir, f.radius + f.elevation(dir) - 250.0f);
    std::vector<UndergroundSite> sites, again;
    UndergroundSites_Near(f, p, 1400.0f, sites);
    UndergroundSites_Near(f, p, 1400.0f, again);
    ASSERT_GE(sites.size(), 3u) << "sites within 1.4 km";
    ASSERT_EQ(sites.size(), again.size());
    std::vector<PlanetField::CaveSpan> spans;
    for (size_t i = 0; i < sites.size(); ++i) {
        const UndergroundSite& s = sites[i];
        EXPECT_EQ(Vector3Distance(s.centre, again[i].centre), 0.0f) << "the same seed, the same sites";
        EXPECT_EQ(s.seed, again[i].seed);
        EXPECT_NEAR(Vector3DotProduct(s.dir, s.up), 0.0f, 1e-3f) << "a level entrance";
        EXPECT_LT(f.baseDensity(s.anchor), ISO_LEVEL) << "the anchor is in the open passage";
        EXPECT_GT(s.depth, 30.0f);
        Vector3 c[8];
        UndergroundSites_Corners(s, c);
        const Vector3 lo = { s.cx * kCell, s.cy * kCell, s.cz * kCell };
        for (const Vector3& q : c) {
            EXPECT_GE(f.baseDensity(q), ISO_LEVEL) << "a corner in the open";
            EXPECT_TRUE(q.x >= lo.x && q.y >= lo.y && q.z >= lo.z && q.x < lo.x + kCell && q.y < lo.y + kCell && q.z < lo.z + kCell) << "outside its cell";
        }
        // Clear of the cave graph, and the entrance is short: from the passage's wall to the box.
        f.caveSpansNear(Vector3SubtractValue(s.centre, 60.0f), Vector3AddValue(s.centre, 60.0f), spans);
        for (const auto& sp : spans) EXPECT_GE(SegmentToBox(s, sp.a, sp.b), std::max(sp.ra, sp.rb) + kClear - 0.01f) << "a cave within the margin";
        EXPECT_NEAR(UndergroundSites_BoxDistance(s, s.anchor), s.anchorRadius + kUndergroundSiteEntry, 0.01f);
        for (size_t j = 0; j < i; ++j) EXPECT_TRUE(sites[j].cx != s.cx || sites[j].cy != s.cy || sites[j].cz != s.cz) << "one site a cell";
    }
}

// The census of a 3 km cube under the ground (printed for the record): sites stand in every band and both eras, and a
// fifth or less of the cells that could hold one do (the chance, less the cells whose passages leave no room).
TEST(UndergroundSites, CensusByBandAndEra) {
    PlanetField f(42u, 32000.0f, false);
    const Vector3 dir = Vector3Normalize({ 0.3f, 0.8f, 0.52f });
    const Vector3 p = Vector3Scale(dir, f.radius + f.elevation(dir) - 450.0f);
    const int x0 = (int)floorf(p.x / kCell), y0 = (int)floorf(p.y / kCell), z0 = (int)floorf(p.z / kCell);
    int cells[3] = {}, sites[3] = {}, native = 0, total = 0;
    for (int x = x0 - 6; x < x0 + 6; ++x)
        for (int y = y0 - 6; y < y0 + 6; ++y)
            for (int z = z0 - 6; z < z0 + 6; ++z) {
                const Vector3 mid = { (x + 0.5f) * kCell, (y + 0.5f) * kCell, (z + 0.5f) * kCell };
                const float len = Vector3Length(mid), depth = f.radius + f.elevation(Vector3Scale(mid, 1.0f / len)) - len;
                if (UndergroundSites_Chance(depth, len - f.mantleRadiusValue()) <= 0.0f) continue;
                ++cells[(int)kDepth.bandAt(depth) - (int)DepthBand::Shallow];
                const UndergroundSite s = UndergroundSites_Of(f, x, y, z);
                if (!s.exists) continue;
                ++sites[std::clamp((int)kDepth.bandAt(s.depth) - (int)DepthBand::Shallow, 0, 2)];
                native += s.era == UndergroundEra::Native;
                ++total;
            }
    printf("[  census  ] cells that could hold a site (shallow, middle, deep): %d %d %d; sites: %d %d %d; native %d of %d\n",
           cells[0], cells[1], cells[2], sites[0], sites[1], sites[2], native, total);
    for (int b = 0; b < 3; ++b) {
        EXPECT_GT(sites[b], 0) << "band " << b;
        EXPECT_LE(5 * sites[b], cells[b] + 5) << "band " << b;
    }
    EXPECT_GT(native, 0);
    EXPECT_LT(native, total);
}

// (#3772) The ruin flag and its loot marker follow the era, the band and the site's own seed, nothing else.
TEST(UndergroundSites, ShallowRuinsRollFromTheSiteSeed) {
    UndergroundSite s;
    s.era = UndergroundEra::Native;
    s.depth = 140.0f;
    s.cx = 3; s.cy = -5; s.cz = 7;
    s.seed = 12345u;
    s.dir = { 1, 0, 0 }; s.side = { 0, 0, 1 }; s.up = { 0, 1, 0 };
    RollShallowRuin(s, 3, -5, 7);
    EXPECT_TRUE(s.ruin);
    EXPECT_TRUE(s.cacheKind == 0 || s.cacheKind == 1);
    EXPECT_LE(fabsf(s.cacheLocal.x), kUndergroundSiteHalfLong - 2.0f + 1e-3f);
    EXPECT_LE(fabsf(s.cacheLocal.y), kUndergroundSiteHalfSide - 2.0f + 1e-3f);
    EXPECT_FLOAT_EQ(s.cacheLocal.z, -(kUndergroundSiteHalfUp - 1.0f));
    // The same fields roll the same marker again: the roll reads the site, never a stream it advances.
    UndergroundSite again = s;
    again.ruin = false; again.cacheLocal = {}; again.cacheKind = -1;
    RollShallowRuin(again, 3, -5, 7);
    EXPECT_TRUE(again.ruin);
    EXPECT_EQ(again.cacheKind, s.cacheKind);
    EXPECT_FLOAT_EQ(again.cacheLocal.x, s.cacheLocal.x);
    EXPECT_FLOAT_EQ(again.cacheLocal.y, s.cacheLocal.y);
    EXPECT_FLOAT_EQ(again.cacheLocal.z, s.cacheLocal.z);
    // Only the shallow Native era is a ruin: the marker of the others is left alone.
    UndergroundSite colony = s;
    colony.era = UndergroundEra::Colony;
    colony.ruin = false; colony.cacheLocal = {}; colony.cacheKind = -1;
    RollShallowRuin(colony, 3, -5, 7);
    EXPECT_FALSE(colony.ruin);
    EXPECT_EQ(colony.cacheKind, -1);
    EXPECT_FLOAT_EQ(colony.cacheLocal.x, 0.0f);
    UndergroundSite deep = s;
    deep.depth = 300.0f;
    deep.ruin = false; deep.cacheLocal = {}; deep.cacheKind = -1;
    RollShallowRuin(deep, 3, -5, 7);
    EXPECT_FALSE(deep.ruin);
    EXPECT_EQ(deep.cacheKind, -1);
    EXPECT_FLOAT_EQ(deep.cacheLocal.x, 0.0f);
}

// (#3772) Over the placed sites: the ruin flag is exactly the Native era in the shallow band, and the marker stays
// inside the room box.
TEST(UndergroundSites, ShallowRuinsInPlacedSitesFollowTheEraAndBand) {
    PlanetField f(42u, 32000.0f, false);
    const Vector3 dir = Vector3Normalize({ 0.3f, 0.8f, 0.52f });
    const Vector3 p = Vector3Scale(dir, f.radius + f.elevation(dir) - 140.0f);
    const int x0 = (int)floorf(p.x / kCell), y0 = (int)floorf(p.y / kCell), z0 = (int)floorf(p.z / kCell);
    for (int x = x0 - 6; x < x0 + 6; ++x)
        for (int y = y0 - 6; y < y0 + 6; ++y)
            for (int z = z0 - 6; z < z0 + 6; ++z) {
                const UndergroundSite s = UndergroundSites_Of(f, x, y, z);
                if (!s.exists) continue;
                EXPECT_EQ(s.ruin, s.era == UndergroundEra::Native && kDepth.bandAt(s.depth) == DepthBand::Shallow);
                if (!s.ruin) continue;
                EXPECT_TRUE(s.cacheKind == 0 || s.cacheKind == 1);
                EXPECT_LE(fabsf(s.cacheLocal.x), kUndergroundSiteHalfLong - 2.0f + 1e-3f);
                EXPECT_LE(fabsf(s.cacheLocal.y), kUndergroundSiteHalfSide - 2.0f + 1e-3f);
                EXPECT_FLOAT_EQ(s.cacheLocal.z, -(kUndergroundSiteHalfUp - 1.0f));
            }
}
#endif
