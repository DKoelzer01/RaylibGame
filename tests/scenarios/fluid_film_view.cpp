// fluid/film-view-axis, fluid/film-view-diag (#3420): thin water films on a gentle real-planet slope, held in front of the camera so a
// capture can show how a film draws (the hexagonal-grid look, rough edges near disturbed water). Not a physics test: the only checks
// are that a film is in view (thin cells, fill 1-63) when each view starts, so a capture cannot silently show dry ground, and that
// the camera is never inside terrain (expectNoClip).
// The two sites differ in where on the planet the slope is: "axis" tries the six body axis directions (+-x, +-y, +-z: the chunk lattice,
// which is body-aligned, is nearly level with the ground there) and "diag" the eight (+-1, +-1, +-1) directions (the lattice is oblique
// to the local horizontal). The first candidate with a gentle slope (4-12 degrees over 8 m) within 120 m wins; the choice is noted.
// Views, seconds after the pour starts (the pour ends at 2 s; the first view is cued, so --record-on-cue starts there):
//   30-38 near, low angle (4 m beside the film, 1.5 m up) | 38-46 near, from above (4 m up) | 46-54 far 30 m (12 m up) |
//   54-62 far 45 m (18 m up) | 62-78 near, low angle, with the film disturbed at 62 s (0.1 m^3 poured into its upper part) |
//   78-88 far 45 m. Each view start notes which bricks hold water and whether each is moving (draws films) or asleep.
// Evaporation is off (RAYLIBGAME_FLUID_NOEVAP=1) so the films stand through the whole window; run with RAYLIBGAME_FILM_HOLD=0 for the
// per-brick `moving` flag's hold to be 1 step instead of 5 s (fluid.cpp FilmHoldSteps).
#include "scenario.h"
#include "fluid.h"
#include "player.h"
#include "world.h"
#include "waterfield.h"
#include "voxel.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <string>
#include <vector>

namespace {
struct State {
    Vector3 site{}, top{}, down{}, up{}, side{}, mid{};
    bool haveMid = false;
    float grade = 0.0f;
    bool found = false, cued = false, disturbed = false;
    double nextPour = 0.0;
    int view = -1;
    int siteIndex = 0;
    long long builds0 = -1;
    double t0 = 0.0;
} S;

Vector3 Ortho(Vector3 me) { return Vector3Normalize(Vector3CrossProduct(me, fabsf(me.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 })); }

// A gentle open slope within 120 m of `site`: falling 4-12 degrees (grade 0.07-0.21) each 2 m over 8 m, dry, above the sea. Nearest wins.
bool FindSlope(ScenarioCtx& c, Vector3 site) {
    const float R = c.field->radius;
    const Vector3 me = Vector3Normalize(site);
    const Vector3 e = Ortho(me), n = Vector3CrossProduct(me, e);
    auto dirAt = [&](float x, float y) { return Vector3Normalize(Vector3Add(me, Vector3Add(Vector3Scale(e, x / R), Vector3Scale(n, y / R)))); };
    float bestD = 1e9f;
    for (float x = -120.0f; x <= 120.0f; x += 6.0f)
        for (float y = -120.0f; y <= 120.0f; y += 6.0f) {
            const float dist = sqrtf(x * x + y * y);
            if (dist >= bestD) continue;
            for (int a = 0; a < 8; ++a) {
                const float ang = a * PI / 4.0f, dx = cosf(ang), dy = sinf(ang);
                const float h0 = c.field->elevation(dirAt(x, y));
                if (h0 < 2.0f) break;
                bool ok = true;
                float prev = h0;
                for (int k = 1; k <= 4 && ok; ++k) {
                    const float h = c.field->elevation(dirAt(x + dx * 2.0f * k, y + dy * 2.0f * k));
                    const float g = (prev - h) / 2.0f;
                    ok = g > 0.07f && g < 0.21f;
                    prev = h;
                }
                if (!ok) continue;
                S.top = Vector3Scale(dirAt(x, y), R + h0);
                const Vector3 low = Vector3Scale(dirAt(x + dx * 8.0f, y + dy * 8.0f), R + prev);
                S.up = dirAt(x, y);
                S.down = Vector3Normalize(Vector3Subtract(Vector3Subtract(low, S.top), Vector3Scale(S.up, Vector3DotProduct(Vector3Subtract(low, S.top), S.up))));
                S.side = Vector3CrossProduct(S.up, S.down);
                S.grade = (h0 - prev) / 8.0f;
                bestD = dist;
                break;
            }
        }
    return bestD < 1e8f;
}

// An eye point `clear` metres over the ground, never under it: the elevation under the eye is the analytic planet height.
Vector3 Eye(ScenarioCtx& c, Vector3 p, float clear) {
    const Vector3 d = Vector3Normalize(p);
    const float minR = c.field->radius + c.field->elevation(d) + clear;
    return Vector3Length(p) < minR ? Vector3Scale(d, minR) : p;
}

// Wet cells around the film (the published cells, 0.25 m apart): thin = fill 1-63 (under the 6 cm sheet rule), deep = 64+.
void Count(ScenarioCtx& c, int& thin, int& deep) {
    thin = deep = 0;
    const WaterField::SnapshotPtr snap = WaterField::Current();
    if (!snap) return;
    const Vector3 mid = S.haveMid ? S.mid : Vector3Add(S.top, Vector3Scale(S.down, 4.0f));
    const float hz = 1.0f + 10.0f * S.grade;
    Vector3 sum{};
    for (float u = -10.0f; u <= 10.0f; u += 0.25f)
        for (float v = -8.0f; v <= 8.0f; v += 0.25f)
            for (float w = -hz; w <= hz; w += 0.25f) {
                const Vector3 p = Vector3Add(mid, Vector3Add(Vector3Scale(S.down, u), Vector3Add(Vector3Scale(S.side, v), Vector3Scale(S.up, w))));
                const int f = WaterField::CellFill(*snap, c.body->id, p, 0);
                if (f <= 0) continue;
                (f < 64 ? thin : deep)++;
                sum = Vector3Add(sum, p);
            }
    if (!S.haveMid && thin + deep > 0) { // the camera aims at where the water lies, not where it was poured
        S.mid = Vector3Scale(sum, 1.0f / (float)(thin + deep));
        S.haveMid = true;
    }
}

struct View { const char* name; double from; };
constexpr View kViews[] = { { "near low", 30.0 }, { "near above", 38.0 }, { "far 30 m", 46.0 }, { "far 45 m", 54.0 }, { "near low, disturbed", 62.0 }, { "far 45 m, after the disturbance", 78.0 } };
constexpr int kViewCount = (int)(sizeof kViews / sizeof kViews[0]);
constexpr int kDisturbView = 4;
constexpr double kEnd = 88.0;

void Place(ScenarioCtx& c, int view) {
    const Vector3 mid = S.haveMid ? S.mid : Vector3Add(S.top, Vector3Scale(S.down, 4.0f));
    Vector3 eye;
    switch (view) {
    case 0: case 4: eye = Eye(c, Vector3Add(mid, Vector3Add(Vector3Scale(S.side, 4.0f), Vector3Scale(S.up, 1.5f))), 1.5f); break;
    case 1: eye = Eye(c, Vector3Add(mid, Vector3Add(Vector3Scale(S.side, 1.0f), Vector3Scale(S.up, 4.0f))), 3.0f); break;
    case 2: eye = Eye(c, Vector3Add(mid, Vector3Add(Vector3Scale(S.side, 30.0f), Vector3Scale(S.up, 12.0f))), 6.0f); break;
    default: eye = Eye(c, Vector3Add(mid, Vector3Add(Vector3Scale(S.side, 45.0f), Vector3Scale(S.up, 18.0f))), 6.0f); break;
    }
    c.camera(eye, mid, S.up);
}

// The state of the bricks holding the film: for each brick with water, its place along the slope (u, metres down from the film's centre)
// and across it (v), the wet and thin cells (fill 1-63) it holds, and whether it is `moving` (awake or easing: it draws films) or asleep.
void NoteBricks(ScenarioCtx& c, const char* view) {
    const WaterField::SnapshotPtr snap = WaterField::Current();
    if (!snap) return;
    std::string out;
    int shown = 0, wetBricks = 0, movingBricks = 0, thinAsleep = 0;
    for (const WaterField::Site& site : snap->sites) {
        if (site.body != c.body->id) continue;
        for (const auto& kv : *site.bricks) {
            const WaterField::Brick& b = *kv.second;
            int wet = 0, thin = 0;
            for (int i = 0; i < WaterField::kBrick3; ++i) {
                if (b.fill[i] == 0) continue;
                ++wet;
                if (b.fill[i] < 64) ++thin;
            }
            if (wet == 0) continue;
            ++wetBricks;
            if (b.moving) ++movingBricks; else thinAsleep += thin;
            const int64_t k = kv.first;
            Vector3 lo, hi;
            site.brickBounds((int)((k >> 22) & 0x7FF) - 1024, (int)((k >> 11) & 0x7FF) - 1024, (int)(k & 0x7FF) - 1024, lo, hi);
            const Vector3 d = Vector3Subtract(Vector3Scale(Vector3Add(lo, hi), 0.5f), S.haveMid ? S.mid : S.top);
            if (shown++ < 14)
                out += TextFormat(" (u%+.0f v%+.0f: %d wet, %d thin, %s)", Vector3DotProduct(d, S.down), Vector3DotProduct(d, S.side), wet, thin, b.moving ? "MOVING" : "asleep");
        }
    }
    c.note(TextFormat("bricks at view '%s': %d with water, %d moving, %d thin cells in sleeping bricks;%s", view, wetBricks, movingBricks, thinAsleep, out.c_str()));
}

// A line of cells across the film (along `side` through its centroid, 0.25 m apart, v -8..+8): per cell the fill in units and its brick's
// state, so a bare strip reads as dry ('.'), under FilmMinFill (digits + '<'), or wet and drawn by the rule (digits); 'a' awake, 's' asleep.
// And the share of the film's cells (the Count box) at 1-4 units against 5-63.
void NoteLine(ScenarioCtx& c, const char* view) {
    const WaterField::SnapshotPtr snap = WaterField::Current();
    if (!snap || !S.haveMid) return;
    const float hz = 1.0f + 10.0f * S.grade;
    const int minFill = WaterField::FilmMinFill();
    std::string line;
    int under = 0, over = 0, deep = 0;
    for (float v = -8.0f; v <= 8.0f; v += 0.25f) {
        int f = 0; bool moving = false;
        for (float w = -hz; w <= hz && f == 0; w += 0.125f) {
            const Vector3 p = Vector3Add(S.mid, Vector3Add(Vector3Scale(S.side, v), Vector3Scale(S.up, w)));
            const int fill = WaterField::CellFill(*snap, c.body->id, p, 0);
            if (fill <= 0) continue;
            f = fill;
            for (const WaterField::Site& site : snap->sites) {
                if (site.body != c.body->id) continue;
                float fx, fy, fz;
                site.frame(p, fx, fy, fz);
                if (const WaterField::Brick* b = site.brick(WaterField::FloorDiv((int)floorf(fx), 16), WaterField::FloorDiv((int)floorf(fy), 16), WaterField::FloorDiv((int)floorf(fz), 16))) { moving = b->moving; break; }
            }
        }
        line += f == 0 ? "." : TextFormat("%d%s%c", f, f < minFill ? "<" : "", moving ? 'a' : 's');
        line += ' ';
    }
    const float hz2 = hz;
    for (float u = -10.0f; u <= 10.0f; u += 0.25f)
        for (float v = -8.0f; v <= 8.0f; v += 0.25f)
            for (float w = -hz2; w <= hz2; w += 0.25f) {
                const Vector3 p = Vector3Add(S.mid, Vector3Add(Vector3Scale(S.down, u), Vector3Add(Vector3Scale(S.side, v), Vector3Scale(S.up, w))));
                const int f = WaterField::CellFill(*snap, c.body->id, p, 0);
                if (f <= 0) continue;
                if (f >= 64) ++deep; else if (f < minFill) ++under; else ++over;
            }
    c.note(TextFormat("film line at view '%s' (v -8..+8 m across the slope; fill units, '<' = under %d, a awake / s asleep): %s", view, minFill, line.c_str()));
    c.note(TextFormat("film cells at view '%s': %d at 1-%d units, %d at %d-63, %d deeper (share under 0.5 cm: %.0f%%)", view, under, minFill - 1, over, minFill, deep,
                      under + over ? 100.0f * under / (under + over) : 0.0f));
}

// The one film rule (#3420), checked on the water mesh's own density (ChunkSampler::density, what marching cubes cuts) at every view start,
// for awake and sleeping bricks alike. A film cell is a wet open cell resting on ground (ground share in it, or solid below, nothing wet
// above) with fill FilmMinFill()..63. It must read as inside the water 2-5 cm under its top (the film is drawn at least 5 cm over its ground
// share); an isolated cell under FilmMinFill() (no 4-neighbour at or over it) must not. Aggregated over the run and checked at its end.
struct FilmTally { int qual = 0, qualIn = 0, qualSleep = 0, qualSleepIn = 0, thin = 0, thinIn = 0; };
FilmTally gFilm;

void CheckFilmRule(ScenarioCtx& c) {
    const WaterField::SnapshotPtr snap = WaterField::Current();
    if (!snap) return;
    const int minFill = WaterField::FilmMinFill();
    const float cs = WaterField::CellSize();
    for (const WaterField::Site& site : snap->sites) {
        if (site.body != c.body->id) continue;
        for (const auto& kv : *site.bricks) {
            const WaterField::Brick& b = *kv.second;
            bool any = false;
            for (int i = 0; i < WaterField::kBrick3 && !any; ++i) any = b.fill[i] > 0 && b.fill[i] < 64;
            if (!any) continue;
            const int bi = (int)((kv.first >> 22) & 0x7FF) - 1024, bj = (int)((kv.first >> 11) & 0x7FF) - 1024, bk = (int)(kv.first & 0x7FF) - 1024;
            Vector3 lo, hi;
            site.brickBounds(bi, bj, bk, lo, hi);
            WaterField::ChunkSampler sampler(snap.get(), c.body->id, lo, hi);
            for (int z = 0; z < WaterField::kBrick; ++z)
                for (int y = 0; y < WaterField::kBrick; ++y)
                    for (int x = 0; x < WaterField::kBrick; ++x) {
                        const int i = WaterField::CellIdx(x, y, z);
                        const int f = b.fill[i];
                        if (f <= 0 || f >= 64 || (b.flags[i] & WaterField::kSolid) || WaterField::CellKind(b.flags[i]) != 0) continue;
                        const int ci = bi * 16 + x, cj = bj * 16 + y, ck = bk * 16 + z;
                        uint8_t fl = 0, fi = 0, sh = 0;
                        auto at = [&](int a, int bb, int cc, uint8_t& fillOut) { return site.cell(a, bb, cc, fillOut, fl) && !(fl & WaterField::kSolid); };
                        uint8_t fb = 0, flb = 0;
                        const bool solidBelow = site.cell(ci, cj, ck - 1, fb, flb) && (flb & WaterField::kSolid);
                        site.cell(ci, cj, ck, fi, fl, sh);
                        if (sh == 0 && !solidBelow) continue;                                 // not resting on ground
                        uint8_t fa = 0;
                        if (at(ci, cj, ck + 1, fa) && fa > 0) continue;                       // water above: not a film
                        bool isolated = true;
                        static const int side[4][2] = { { 1, 0 }, { -1, 0 }, { 0, 1 }, { 0, -1 } };
                        for (const auto& d : side) { uint8_t fo = 0; if (at(ci + d[0], cj + d[1], ck, fo) && fo >= minFill) isolated = false; }
                        const bool qualifies = f >= minFill;
                        if (!qualifies && !isolated) continue;
                        const float h = ((float)ck + ((float)sh + (float)f * 0.5f) / 255.0f) * cs;
                        const Vector3 p = Vector3Add(site.origin, Vector3Add(Vector3Add(Vector3Scale(site.e, ((float)ci + 0.5f) * cs), Vector3Scale(site.n, ((float)cj + 0.5f) * cs)), Vector3Scale(site.u, h)));
                        float wd = 0.0f;
                        const bool inWater = sampler.density(p, 0, wd) && wd > ISO_LEVEL;
                        if (qualifies) { ++gFilm.qual; gFilm.qualIn += inWater; if (!b.moving) { ++gFilm.qualSleep; gFilm.qualSleepIn += inWater; } }
                        else { ++gFilm.thin; gFilm.thinIn += inWater; }
                    }
        }
    }
}

void ReportFilmRule(ScenarioCtx& c) {
    c.note(TextFormat("film rule (water density): %d film cells over %d units (0.5 cm), %d read as water; in sleeping bricks %d of them, %d read as water; %d isolated cells under it, %d read as water",
                      gFilm.qual, WaterField::FilmMinFill(), gFilm.qualIn, gFilm.qualSleep, gFilm.qualSleepIn, gFilm.thin, gFilm.thinIn));
    c.metric("film cells drawn (share)", gFilm.qual ? (float)gFilm.qualIn / gFilm.qual : 0.0f, "", false);
    c.gt("film cells over 0.5 cm were sampled", gFilm.qual, 50);
    c.gt("some of them were in sleeping bricks (else this checks nothing about asleep)", gFilm.qualSleep, 0);
    c.gt("film cells over 0.5 cm are water, awake or asleep (share)", gFilm.qual ? (float)gFilm.qualIn / gFilm.qual : 0.0f, 0.9f);
    c.gt("... in sleeping bricks (share)", gFilm.qualSleep ? (float)gFilm.qualSleepIn / gFilm.qualSleep : 0.0f, 0.9f);
    c.check("isolated cells under 0.5 cm are not water (at most 10%)", gFilm.thin == 0 || gFilm.thinIn * 10 <= gFilm.thin);
}

// The draped film (#3420), checked on the meshed triangles (WaterTriangleProbe: every triangle the water builds put in a box round the film
// from the disturbance on, so all the rebuilds of that stretch) against the drawn terrain under each vertex: a film follows the ground
// at its depth (<= 6.3 cm: a film is under 64 units) and does not end in a lip. Gap = the vertex's height over the ground (m). Run with
// RAYLIBGAME_FILM_DRAPE=0 for the numbers before (the stepped bed: gaps of -3..+17 cm and lips at every edge).
bool gProbing = false;

void StartDrapeProbe(ScenarioCtx& c) {
    const float r = 14.0f; // m: the film's reach (10 m down the slope, 8 across) with a margin
    const Vector3 lo = Vector3SubtractValue(S.mid, r), hi = Vector3AddValue(S.mid, r);
    WaterTriangleProbe_Set(c.body->id, lo, hi);
    gProbing = true;
}

void ReportDrape(ScenarioCtx& c) {
    if (!gProbing) return;
    std::vector<Vector3> tris;
    WaterTriangleProbe_Take(tris);
    std::vector<float> gaps;
    int steep = 0, count = 0;
    // The ground under a vertex is the drawn terrain (a ray down the radial; the field's elevation sits tens of cm under it), for every
    // Nth triangle's vertices: ~1500 rays in all.
    const size_t every = std::max<size_t>(1, tris.size() / 3 / 500);
    for (size_t i = 0; i + 2 < tris.size(); i += 3) {
        const bool sample = (i / 3) % every == 0;
        float h[3] = {};
        if (sample)
            for (int e = 0; e < 3; ++e) {
                const Vector3 p = tris[i + e], up = Vector3Normalize(p);
                const Ray ray{ c.body->toWorld(Vector3Add(p, Vector3Scale(up, 1.0f))), Vector3Negate(c.body->dirToWorld(up)) };
                TerrainHit hit;
                if (!RaycastTerrain(c.world, ray, 3.0f, hit) || hit.planetoid != c.body) { h[e] = 99.0f; continue; } // no ground within 2 m under it: not a film vertex
                h[e] = Vector3Length(p) - Vector3Length(hit.local);
                gaps.push_back(h[e]);
            }
        ++count;
        // A lip: a face tilted over 45 degrees off the radial (the ground here is 4-12 degrees).
        const Vector3 n = Vector3Normalize(Vector3CrossProduct(Vector3Subtract(tris[i + 1], tris[i]), Vector3Subtract(tris[i + 2], tris[i])));
        if (fabsf(Vector3DotProduct(n, Vector3Normalize(tris[i]))) < 0.707f) ++steep;
    }
    std::sort(gaps.begin(), gaps.end());
    auto pct = [&](float q) { return gaps.empty() ? 0.0f : gaps[std::min(gaps.size() - 1, (size_t)(q * (float)gaps.size()))]; };
    c.note(TextFormat("film over the ground (WaterTriangleProbe, %d triangles, %d on the film): vertex gap p2 %.1f, p50 %.1f, p98 %.1f cm (min %.1f, max %.1f); %d tilted over 45 degrees (%.1f%%)",
                      (int)(tris.size() / 3), count, pct(0.02f) * 100.0f, pct(0.5f) * 100.0f, pct(0.98f) * 100.0f, gaps.empty() ? 0.0f : gaps.front() * 100.0f, gaps.empty() ? 0.0f : gaps.back() * 100.0f,
                      steep, count ? 100.0f * steep / count : 0.0f));
    c.metric("film vertex gap p50 (cm)", pct(0.5f) * 100.0f, "cm", false);
    c.metric("film triangles tilted over 45 degrees (share)", count ? (float)steep / count : 0.0f, "", false);
    c.gt("film triangles were probed", count, 200.0);
    const char* drape = getenv("RAYLIBGAME_FILM_DRAPE");
    if (drape && drape[0] == '0') return; // the old drawing, for the numbers only
    // (Before: p50 8-9 cm, p98 12.5 cm, 10-14% tilted; after: p50 1.6 cm, p98 3 cm, 0.3-0.4%. A vertex a cm or two under the drawn terrain is one the
    // shore cut trims, so the low bound is loose.)
    c.check("the film's vertices follow the ground: 2nd to 98th percentile of the gap within -2 .. +7.5 cm", pct(0.02f) > -0.02f && pct(0.98f) < 0.075f);
    c.check("no lips: under 3% of the film's triangles tilted over 45 degrees", count > 0 && steep * 33 < count);
}

void Build(ScenarioDef& s, bool axis) {
    s.tags = { "fluid", "water" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 300.0;
    s.expectNoClip = true;
    s.args = { "--grass-dist", "1" }; // the savanna's grass hides a film: it fades out beyond 1 m of the eye
    s.env = { { "RAYLIBGAME_FLUID_NOEVAP", "1" } };
    s.step("find a gentle slope at the site", 60.0, [axis](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle() || !c.field) return false;
        S = State{};
        static const float kDirs[14][3] = { { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 }, { 0, 0, 1 }, { 0, 0, -1 },
                                            { 1, 1, 1 }, { -1, 1, 1 }, { 1, -1, 1 }, { 1, 1, -1 }, { -1, -1, 1 }, { -1, 1, -1 }, { 1, -1, -1 }, { -1, -1, -1 } };
        const int from = axis ? 0 : 6, to = axis ? 6 : 14;
        for (int i = from; i < to; ++i) {
            const Vector3 d = Vector3Normalize({ kDirs[i][0], kDirs[i][1], kDirs[i][2] });
            if (!FindSlope(c, d)) { c.note(TextFormat("site %d (%g %g %g): no gentle slope within 120 m", i, kDirs[i][0], kDirs[i][1], kDirs[i][2])); continue; }
            S.found = true;
            S.siteIndex = i;
            S.site = d;
            c.note(TextFormat("site %d (%g %g %g): slope grade %.2f (%.0f degrees), top at (%.0f %.0f %.0f), up (%.3f %.3f %.3f)", i, kDirs[i][0], kDirs[i][1], kDirs[i][2],
                              S.grade, atanf(S.grade) * RAD2DEG, S.top.x, S.top.y, S.top.z, S.up.x, S.up.y, S.up.z));
            break;
        }
        c.check("a gentle slope found at the site", S.found);
        if (!S.found) c.fail("no site with a gentle slope");
        return true;
    });
    s.step("fly there and let the terrain build", 90.0, [](ScenarioCtx& c) {
        c.waitingFor("the terrain at the site");
        Place(c, 0);
        return c.t > 3.0 && WorldIdle();
    });
    s.step("pour, wait, and look at the film from five views", 200.0, [](ScenarioCtx& c) {
        if (c.t < 0.1) { S.nextPour = 0.0; gFilm = FilmTally{}; S.builds0 = -1; }
        int view = 0;
        while (view + 1 < kViewCount && c.t >= kViews[view + 1].from) ++view;
        Place(c, view);
        if (c.t >= S.nextPour - 1e-6 && c.t < 2.0) { // (1e-6: nextPour lands on a frame; see fluid/displaced, #3427) 1 m^3 at the slope's top, 0.05 m^3 each 0.1 s
            S.nextPour = c.t + 0.1;
            Fluid::Pour(*c.body, Vector3Add(S.top, Vector3Scale(S.up, 0.3f)), 0.05f);
        }
        if (!S.haveMid && c.t >= kViews[0].from - 4.0) { int a, b; Count(c, a, b); } // the film's centre, before the first view
        if (!S.cued && c.t >= kViews[0].from) { S.cued = true; c.cue(); }
        if (view != S.view && c.t >= kViews[0].from) {
            S.view = view;
            int thin = 0, deep = 0;
            Count(c, thin, deep);
            c.note(TextFormat("view '%s' at %.0f s: %d thin cells (fill 1-63), %d deeper", kViews[view].name, c.t, thin, deep));
            c.metric(TextFormat("thin cells at view %d", view), thin, "cells", false);
            c.gt(TextFormat("a film is in view: '%s' (thin cells)", kViews[view].name), thin, 8.0);
            NoteBricks(c, kViews[view].name);
            CheckFilmRule(c);
            if (view == kDisturbView) StartDrapeProbe(c);
            if (view == 0 || view == 1 || view == kDisturbView) NoteLine(c, kViews[view].name);
        }
        if (S.builds0 < 0 && c.t >= kViews[0].from) { S.builds0 = GetWorldStats().waterBuilds; S.t0 = c.t; } // water-only chunk redraws from the first view on (#3420)
        // Disturb the edge: 0.1 m^3 into the film's upper part at the start of the disturbed view.
        if (c.t >= kViews[kDisturbView].from && !S.disturbed) {
            S.disturbed = true;
            for (int i = 0; i < 5; ++i) Fluid::Pour(*c.body, Vector3Add(Vector3Add(S.top, Vector3Scale(S.down, 2.0f)), Vector3Scale(S.up, 0.3f)), 0.02f);
        }
        if (c.t < kEnd) return false;
        ReportFilmRule(c);
        ReportDrape(c);
        const long long builds = GetWorldStats().waterBuilds - S.builds0;
        c.note(TextFormat("water chunk redraws over the %.0f s of views: %lld (%.2f a second)", c.t - S.t0, builds, (double)builds / std::max(1.0, c.t - S.t0)));
        c.metric("water chunk redraws a second", (double)builds / std::max(1.0, c.t - S.t0), "1/s", false);
        return true;
    });
}
}

SCENARIO("fluid/film-view-axis") { Build(s, true); }
SCENARIO("fluid/film-view-diag") { Build(s, false); }
