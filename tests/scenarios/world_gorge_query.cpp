// SCRATCH (board #6453, not for staging): world/gorge-query ranks seed 42's fall gorges by cross-sections of elevation();
// world/gorge-shot looks at the fall nearest GORGE_AT="lat,lon" from the reference video's angle.
#include "scenario.h"
#include "rivers.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

namespace {
struct Side { bool wall = false, open = false; float rimX = 0, h = 0, ang = 0, maxAng = 0; };
struct Sec { Side s[2]; };
struct Gorge { RiverNetwork::Fall f; float width = 0, hL = 0, hR = 0, hMin = 0, ang = 0, maxAng = 0, irr = 0, sinu = 0, score = 0; int walls = 0, opens = 0; };

float Med(std::vector<float> v) { if (v.empty()) return 0.0f; std::sort(v.begin(), v.end()); return v[v.size() / 2]; }

// A cross-section at d (unit direction), across `side` (unit tangent): from the lowest ground within 10 m, out 1 m at a time.
// The toe is the first ground 1 m over the water; the rim the first point from there that rises under 3 m in the next 15 m.
Sec Section(const PlanetField& f, Vector3 d, Vector3 side, float wl) {
    const float R = f.radius;
    auto at = [&](float x) { return f.elevation(Vector3Normalize(d + side * (x / R)), 0.0f); };
    float c = 0, low = 1e30f;
    for (float x = -10; x <= 10; x += 1) { const float h = at(x); if (h < low) { low = h; c = x; } }
    Sec out;
    for (int k = 0; k < 2; ++k) {
        const float sg = k ? 1.0f : -1.0f;
        float g[640];
        int n = 0;
        auto G = [&](int i) { while (n <= i) { g[n] = at(c + sg * n); ++n; } return g[i]; };
        int toe = -1;
        for (int i = 0; i <= 80 && toe < 0; ++i) if (G(i) > wl + 1.0f) toe = i;
        if (toe < 0) { out.s[k].open = true; continue; }
        int rim = -1;
        for (int i = toe + 1; i <= 600 && rim < 0; ++i) if (G(i + 15) - G(i) < 3.0f) rim = i;
        if (rim < 0) { rim = 600; out.s[k].open = true; }
        for (int i = rim, end = rim + 6; i <= end; ++i) if (G(i) > G(rim) + 0.5f) rim = i; // the top of that last step
        Side& s = out.s[k];
        s.rimX = sg * rim + c;
        s.h = G(rim) - wl;
        s.wall = s.h > 3.0f;
        s.ang = atanf((G(rim) - G(toe)) / std::max(1.0f, (float)(rim - toe))) * RAD2DEG;
        for (int i = toe; i + 2 <= rim; ++i) s.maxAng = std::max(s.maxAng, (float)(atanf((G(i + 2) - G(i)) / 2.0f) * RAD2DEG));
    }
    return out;
}

// Stations every 4 m for 80 m below the lip; width, height and angle are medians of the first six (4..24 m: "at the fall"),
// the rim's irregularity (rms off a 20 m moving mean) and sinuosity (rim line length / straight) use all of them.
Gorge Measure(const PlanetField& field, const RiverNetwork& net, const RiverNetwork::Fall& f, bool print, int stations = 20) {
    const float R = field.radius;
    const Vector3 side = Vector3Normalize(Vector3CrossProduct(f.lip, f.down));
    Gorge g; g.f = f;
    std::vector<float> w, h[2], a, ma, rim[2];
    for (int i = 1; i <= stations; ++i) {
        const float s = 4.0f * i;
        const Vector3 d = Vector3Normalize(f.lip + f.down * (s / R));
        const RiverNetwork::Hit hit = net.nearest(d, 30.0f);
        const float wl = hit.found ? std::min(hit.level, f.top - f.drop) : f.top - f.drop;
        const Sec sec = Section(field, d, side, wl);
        for (int k = 0; k < 2; ++k) rim[k].push_back(fabsf(sec.s[k].rimX));
        if (print) printf("gorge:   s=%2.0f wl=%.1f L rim %.0f h %.1f ang %.0f max %.0f%s | R rim %.0f h %.1f ang %.0f max %.0f%s\n", s, wl,
                          sec.s[0].rimX, sec.s[0].h, sec.s[0].ang, sec.s[0].maxAng, sec.s[0].open ? " open" : "", sec.s[1].rimX, sec.s[1].h, sec.s[1].ang, sec.s[1].maxAng, sec.s[1].open ? " open" : "");
        if (i > 6) continue;
        if (sec.s[0].wall && sec.s[1].wall) { ++g.walls; w.push_back(fabsf(sec.s[1].rimX - sec.s[0].rimX)); }
        for (int k = 0; k < 2; ++k) {
            h[k].push_back(sec.s[k].wall ? sec.s[k].h : 0.0f);
            g.opens += sec.s[k].open;
            if (sec.s[k].wall) { a.push_back(sec.s[k].ang); ma.push_back(sec.s[k].maxAng); }
        }
    }
    float sq = 0, len = 0, chord = 0; int n = 0;
    for (int k = 0; k < 2; ++k)
        for (int i = 0; i < (int)rim[k].size(); ++i) {
            float m = 0; int c = 0;
            for (int j = std::max(0, i - 2); j <= std::min((int)rim[k].size() - 1, i + 2); ++j) { m += rim[k][j]; ++c; }
            const float r = rim[k][i] - m / c; sq += r * r; ++n;
            if (i) { len += hypotf(4.0f, rim[k][i] - rim[k][i - 1]); chord += 4.0f; }
        }
    g.width = Med(w); g.hL = Med(h[0]); g.hR = Med(h[1]); g.hMin = std::min(g.hL, g.hR);
    g.ang = Med(a); g.maxAng = Med(ma);
    g.irr = sqrtf(sq / std::max(1, n)); g.sinu = len / std::max(1.0f, chord);
    g.score = g.hMin * g.ang / 90.0f;
    return g;
}

void Print(const char* tag, int i, const Gorge& g) {
    const Vector3 l = g.f.lip;
    printf("gorge: %s %d lat %.5f lon %.5f score %.2f width %.0f river %.1f ratio %.1f hL %.1f hR %.1f ang %.0f max %.0f irr %.1f sinu %.2f drop %.1f top %.1f pool %.1f walled %d/6 open %d/12\n",
           tag, i, asinf(l.y) * RAD2DEG, atan2f(l.z, l.x) * RAD2DEG, g.score, g.width, 2 * g.f.halfWidth, g.width / std::max(0.1f, 2 * g.f.halfWidth),
           g.hL, g.hR, g.ang, g.maxAng, g.irr, g.sinu, g.f.drop, g.f.top, g.f.poolRadius, g.walls, g.opens);
}
}

SCENARIO("world/gorge-query") {
    s.tags = { "scratch" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 1500.0;
    s.record = false;
    s.step("an idle world", 600.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); return c.T > 1.0 && WorldIdle(); });
    s.step("rank", 1500.0, [](ScenarioCtx& c) {
        const RiverNetwork* net = c.field->rivers();
        if (!c.check("a river network", net != nullptr)) return true;
        const float R = c.field->radius;
        const std::vector<RiverNetwork::Fall> falls = net->waterfalls();
        std::vector<Gorge> all;
        for (size_t fi = 0; fi < falls.size(); fi += 3) { // every 3rd: all 6954 do not fit the 900 s command limit
            const auto& f = falls[fi];
            if (f.drop < 3.0f || f.halfWidth < 1.5f || f.top - f.drop < 1.0f) continue;
            float lv, lo;
            if (net->lakeAt(Vector3Normalize(f.lip + f.down * (20.0f / R)), lv, lo) && lo <= 0.0f) continue;
            all.push_back(Measure(*c.field, *net, f, false, 6));
            if (all.size() % 50 == 0) { printf("gorge: progress %zu of %zu falls\n", all.size(), falls.size()); fflush(stdout); }
        }
        printf("gorge: radius %.0f, %zu falls, %zu measured (drop >= 3 m, width >= 3 m, above sea, no lake below)\n", R, falls.size(), all.size());
        std::sort(all.begin(), all.end(), [](const Gorge& a, const Gorge& b) { return a.score > b.score; });
        auto far = [&](const std::vector<Gorge>& kept, const Gorge& g) {
            for (const Gorge& k : kept) if (Vector3Distance(k.f.lip, g.f.lip) * R < 500.0f) return false;
            return true;
        };
        std::vector<Gorge> best, worst;
        for (const Gorge& g : all) { if (best.size() == 3) break; if (g.walls >= 4 && far(best, g)) best.push_back(g); }
        // The worst: a big fall (8 m or more) that should have a gorge and has the least of one.
        for (auto it = all.rbegin(); it != all.rend() && worst.size() < 3; ++it) if (it->f.drop >= 8.0f && far(worst, *it)) worst.push_back(*it);
        for (size_t i = 0; i < best.size(); ++i) { Print("BEST", (int)i + 1, Measure(*c.field, *net, best[i].f, true)); fflush(stdout); }
        for (size_t i = 0; i < worst.size(); ++i) { Print("WORST", (int)i + 1, Measure(*c.field, *net, worst[i].f, true)); fflush(stdout); }
        std::vector<float> allIrr, allSinu;
        for (size_t i = 0; i < all.size(); i += std::max<size_t>(1, all.size() / 60)) { const Gorge g = Measure(*c.field, *net, all[i].f, false); allIrr.push_back(g.irr); allSinu.push_back(g.sinu); }
        printf("gorge: MEDIAN irr %.1f sinu %.2f (%zu falls, all 20 stations)\n", Med(allIrr), Med(allSinu), allIrr.size());
        std::vector<float> s, w, h, a, rt;
        int walled = 0, big = 0;
        for (const Gorge& g : all) {
            s.push_back(g.score); h.push_back(g.hMin); a.push_back(g.ang); big += g.f.drop >= 8.0f;
            if (g.walls >= 4) { ++walled; w.push_back(g.width); rt.push_back(g.width / (2 * g.f.halfWidth)); }
        }
        printf("gorge: MEDIAN score %.2f lowerwall %.1f ang %.0f; walled both sides %d/%zu, their width %.0f ratio %.1f; falls >= 8 m: %d\n",
               Med(s), Med(h), Med(a), walled, all.size(), Med(w), Med(rt), big);
        // Gorges without a fall: one section in the middle of up to ~3000 links, for comparison.
        std::vector<RiverNetwork::Link> links;
        net->forEachLink([&](const RiverNetwork::Link& l) { if (!l.inLake && l.wb >= 3.0f && l.lb > 1.0f) links.push_back(l); });
        const size_t step = std::max<size_t>(1, links.size() / 600);
        struct LS { float score, h, ang, w, rw; Vector3 m; };
        std::vector<LS> ls;
        for (size_t i = 0; i < links.size(); i += step) {
            const auto& l = links[i];
            const Vector3 m = Vector3Normalize(l.a + l.b), side = Vector3Normalize(Vector3CrossProduct(m, l.b - l.a));
            const Sec sec = Section(*c.field, m, side, 0.5f * (l.la + l.lb));
            if (!sec.s[0].wall || !sec.s[1].wall) continue;
            const float hm = std::min(sec.s[0].h, sec.s[1].h), ang = 0.5f * (sec.s[0].ang + sec.s[1].ang);
            ls.push_back({ hm * ang / 90.0f, hm, ang, fabsf(sec.s[1].rimX - sec.s[0].rimX), l.wb, m });
        }
        std::sort(ls.begin(), ls.end(), [](const LS& a, const LS& b) { return a.score > b.score; });
        printf("gorge: %zu links, every %zu sampled, %zu with walls both sides\n", links.size(), step, ls.size());
        for (size_t i = 0; i < std::min<size_t>(5, ls.size()); ++i)
            printf("gorge: LINK %zu lat %.5f lon %.5f score %.2f lowerwall %.1f ang %.0f width %.0f river %.1f\n", i + 1,
                   asinf(ls[i].m.y) * RAD2DEG, atan2f(ls[i].m.z, ls[i].m.x) * RAD2DEG, ls[i].score, ls[i].h, ls[i].ang, ls[i].w, ls[i].rw);
        return true;
    });
}

// The reference video's view: above the rim, downstream and to one side of the lip, looking back up at the fall.
namespace { Vector3 gEye, gTarget, gUp; double gCued = -1.0; }

SCENARIO("world/gorge-shot") {
    s.tags = { "scratch" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_WEATHER_FORCE", "0" } };
    s.timeout = 900.0;
    s.record = false;
    s.step("settle", 300.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); return c.T > 1.0 && WorldIdle(); });
    s.step("pick", 60.0, [](ScenarioCtx& c) {
        const RiverNetwork* net = c.field->rivers();
        const char* at = getenv("GORGE_AT");
        float lat = 0, lon = 0;
        if (!c.check("a river network and GORGE_AT", net && at && sscanf(at, "%f,%f", &lat, &lon) == 2)) return true;
        const float R = c.field->radius;
        const Vector3 want = { cosf(lat * DEG2RAD) * cosf(lon * DEG2RAD), sinf(lat * DEG2RAD), cosf(lat * DEG2RAD) * sinf(lon * DEG2RAD) };
        RiverNetwork::Fall f;
        float best = 1e30f;
        for (const auto& x : net->waterfalls()) if (Vector3Distance(x.lip, want) < best) { best = Vector3Distance(x.lip, want); f = x; }
        const Gorge g = Measure(*c.field, *net, f, false);
        Print("SHOT", 0, g);
        const float wl = f.top - f.drop, H = std::max({ g.hL, g.hR, f.drop, 10.0f });
        const float back = std::clamp(2.0f * H, 70.0f, 500.0f);
        const Vector3 side = Vector3Normalize(Vector3CrossProduct(f.lip, f.down));
        const Vector3 e = Vector3Normalize(f.lip + f.down * (back / R) + side * (0.35f * back / R));
        const float eh = std::max(wl + H + 0.35f * back, c.field->elevation(e, 0.0f) + 8.0f);
        gEye = e * (R + eh);
        gTarget = Vector3Normalize(f.lip + f.down * (8.0f / R)) * (R + wl + 0.5f * H);
        gUp = e;
        return true;
    });
    s.step("look", 300.0, [](ScenarioCtx& c) {
        c.camera(gEye, gTarget, gUp);
        c.waitingFor("the terrain built (an idle world)");
        if (gCued < 0.0) {
            if (c.t < 5.0 || !WorldIdle()) return false;
            c.cue();
            gCued = c.t;
            c.grab("view");
        }
        return c.t > gCued + 3.0;
    });
}

// SCRATCH (#2530): world/retreat-query. With the switch on: the bake's retreat cells, and 20 falls with a retreat at their lip,
// written to /tmp/retreat-falls.txt. Both runs (on first, then off) measure cross-sections at those same places.
#include "erosion.h"
namespace {
const std::vector<std::vector<float>> kSites = {
    { 0.968597889f, -0.213474676f, 0.127462208f, -0.0587135516f, -0.69451493f, -0.717078567f, 179.802734f, 38.6000061f, 10.5103207f },
    { -0.233680949f, -0.951021731f, 0.202363089f, 0.971937954f, -0.234324694f, 0.0207025055f, 295.202759f, 40.9000244f, 10.8153114f },
    { 0.976048291f, 0.216705278f, -0.0192003325f, 0.215107456f, -0.974400401f, -0.0653654709f, 702.525818f, 54.6356201f, 7.63143349f },
    { -0.673670471f, 0.320093572f, -0.666114211f, -0.654664338f, -0.676646054f, 0.336993486f, 234.414429f, 16.7190247f, 13.2875004f },
    { -0.982936919f, -0.108491912f, -0.148541242f, 0.0300292727f, 0.700755954f, -0.712768793f, 750.383301f, 49.6618652f, 6.95155573f },
    { -0.873100638f, 0.360006392f, 0.328771204f, 0.295535862f, -0.145701006f, 0.944155514f, 903.045471f, 39.3082275f, 7.8479147f },
    { 0.809051991f, 0.395130903f, -0.435093671f, 0.38993457f, 0.193470195f, 0.900288999f, 487.255341f, 23.8519592f, 6.29730892f },
    { 0.987506866f, 0.0735472813f, -0.139359102f, 0.0400919951f, 0.738483846f, 0.673078179f, 36.0996895f, 24.7016754f, 10.3854752f },
    { 0.792144597f, 0.570164204f, 0.217760816f, 0.201153159f, -0.580687463f, 0.788884997f, 210.321732f, 25.866394f, 6.69510365f },
    { -0.657809198f, -0.744993508f, 0.110777617f, 0.380199283f, -0.455464989f, -0.80498451f, 617.088623f, 22.6032104f, 12.5398388f },
    { -0.0534827821f, -0.730270267f, 0.681061685f, -0.77533555f, 0.460190684f, 0.432526678f, 45.8176956f, 11.9207077f, 7.16308355f },
    { 0.290274709f, -0.71543175f, 0.635529697f, 0.66867739f, 0.626554072f, 0.400375396f, 194.355347f, 13.6999969f, 5.79314041f },
    { -0.496439129f, 0.760411739f, -0.418714821f, -0.496155381f, -0.644196749f, -0.582099915f, 700.956299f, 12.9911499f, 13.7750006f },
    { 0.184934244f, 0.706053495f, 0.683584392f, -0.125942633f, -0.672865152f, 0.72896558f, 313.010498f, 28.4091187f, 8.39023685f },
    { 0.641861558f, 0.743201315f, -0.188853174f, 0.0962602124f, 0.166236609f, 0.981376231f, 642.155334f, 27.2000122f, 7.05421543f },
    { 0.521987677f, -0.361051679f, -0.77276808f, 0.499362707f, -0.605152965f, 0.620021582f, 33.1421051f, 14.6927929f, 6.4000001f },
    { 0.51410228f, 0.059637785f, -0.855652988f, -0.80201143f, -0.320346534f, -0.504138708f, 728.962891f, 40.6708984f, 14.4488554f },
    { -0.314943939f, 0.464960963f, -0.827418625f, 0.901208937f, -0.127328381f, -0.414258301f, 158.255341f, 36.0684204f, 6.5554595f },
    { -0.179037601f, -0.644968569f, 0.742940724f, 0.762586057f, 0.38620922f, 0.518946052f, 152.755341f, 17.6322479f, 6.34847832f },
    { 0.512122035f, 0.0331805944f, 0.85827148f, 0.547199905f, 0.757532716f, -0.355972558f, 296.442535f, 42.0280304f, 13.4345474f },
};
struct Wall { bool found = false; float x = 0, height = 0, angle = 0; };
// From the river line outward: the first 6 m rise within 6 m (a face of 45 degrees or more), its height (the run steeper than
// 45 degrees) and its steepest 2 m.
Wall FindWall(const PlanetField& f, Vector3 d, Vector3 side, float sg) {
    const float R = f.radius;
    static float g[460];
    for (int i = 0; i < 460; ++i) g[i] = f.elevation(Vector3Normalize(d + side * (sg * i / R)), 0.0f);
    Wall w;
    for (int i = 0; i + 6 < 400 && !w.found; ++i)
        if (g[i + 6] - g[i] >= 6.0f) {
            w.found = true;
            int a = i;
            while (a < i + 6 && g[a + 1] - g[a] < 1.0f) ++a;
            int b = a;
            while (b + 2 < 459 && g[b + 2] - g[b] >= 2.0f) ++b;
            w.x = (float)a; w.height = g[b + 1] - g[a];
            for (int k = a; k + 2 <= b + 1; ++k) w.angle = std::max(w.angle, (float)(atanf((g[k + 2] - g[k]) / 2.0f) * RAD2DEG));
        }
    return w;
}
}

SCENARIO("world/retreat-query") {
    s.tags = { "scratch" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 800.0;
    s.record = false;
    s.step("an idle world", 600.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); return c.T > 1.0 && WorldIdle(); });
    s.step("measure", 600.0, [](ScenarioCtx& c) {
        const RiverNetwork* net = c.field->rivers();
        const PlanetErosion* ero = c.field->erosion();
        if (!c.check("a river network and a bake", net && ero)) return true;
        const float R = c.field->radius;
        const bool on = CliffRetreatOn();
        const auto falls = net->waterfalls();
        printf("retreat: switch %d, %zu falls, bake %.3f s\n", (int)on, falls.size(), ero->retreatSeconds);
        if (on) {
            std::vector<float> cut, dist;
            for (const auto& q : ero->retreatCells()) if (q.dist > 0) { const float h = ero->flowHeight(q.cell) - q.floor * 0.1f; if (h > 0.5f) { cut.push_back(h); dist.push_back(q.dist); } }
            std::sort(cut.begin(), cut.end()); std::sort(dist.begin(), dist.end());
            auto pc = [](const std::vector<float>& v, float p) { return v.empty() ? 0.0f : v[(size_t)(p * (v.size() - 1))]; };
            const float cell = ero->fineCell();
            printf("retreat: %zu records, %zu cells lowered (%.2f km2), cut m p50 %.1f p90 %.1f max %.1f, distance behind line m p50 %.0f p90 %.0f max %.0f\n",
                   ero->retreatCells().size(), cut.size(), cut.size() * cell * cell * 1e-6f, pc(cut, 0.5f), pc(cut, 0.9f), pc(cut, 1.0f), pc(dist, 0.5f), pc(dist, 0.9f), pc(dist, 1.0f));
        }
        if (!on) {
            std::vector<RiverNetwork::Fall> pick, big;
            const float ref[3][2] = { { -12.32605f, 7.49674f }, { -71.99355f, 139.10808f }, { 12.51559f, -1.12695f } }; // world/gorge-rank2's three
            for (const auto& r : ref) {
                const Vector3 want{ cosf(r[0] * DEG2RAD) * cosf(r[1] * DEG2RAD), sinf(r[0] * DEG2RAD), cosf(r[0] * DEG2RAD) * sinf(r[1] * DEG2RAD) };
                const RiverNetwork::Fall* best = nullptr;
                for (const auto& f : falls) if (!best || Vector3Distance(f.lip, want) < Vector3Distance(best->lip, want)) best = &f;
                if (best) pick.push_back(*best);
            }
            for (const auto& f : falls) if (f.drop >= 8.0f && f.drop <= 60.0f && f.halfWidth >= 1.5f && f.halfWidth <= 15.0f) big.push_back(f);
            for (int i = 0; i < 17 && !big.empty(); ++i) pick.push_back(big[i * big.size() / 17]);
            for (const auto& f : pick) printf("retreat: FALL { %.9gf, %.9gf, %.9gf, %.9gf, %.9gf, %.9gf, %.9gf, %.9gf, %.9gf },\n", f.lip.x, f.lip.y, f.lip.z, f.down.x, f.down.y, f.down.z, f.top, f.drop, f.halfWidth);
            printf("retreat: %zu falls of 8-60 m on rivers 3-30 m wide\n", big.size());
        }
        if (FILE* o = fopen("/tmp/retreat-falls.txt", "w")) {
            for (const auto& k : kSites) fprintf(o, "%.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g\n", k[0], k[1], k[2], k[3], k[4], k[5], k[6], k[7], k[8]);
            fclose(o);
        }
        FILE* in = fopen("/tmp/retreat-falls.txt", "r");
        if (!c.check("the fall list", in != nullptr)) return true;
        std::vector<float> width, ratio, height, angle;
        int sections = 0, walled = 0, site = 0;
        float l[9];
        while (fscanf(in, "%f %f %f %f %f %f %f %f %f", &l[0], &l[1], &l[2], &l[3], &l[4], &l[5], &l[6], &l[7], &l[8]) == 9) {
            const Vector3 lip{ l[0], l[1], l[2] }, down{ l[3], l[4], l[5] }, side = Vector3Normalize(Vector3CrossProduct(lip, down));
            std::vector<float> w, hh, aa;
            int nl = 0, nr = 0;
            for (int i = 1; i <= 6; ++i) {
                const Vector3 d = Vector3Normalize(lip + down * (8.0f * i / R));
                const Wall a = FindWall(*c.field, d, side, -1.0f), b = FindWall(*c.field, d, side, 1.0f);
                for (const Wall& q : { a, b }) { ++sections; if (q.found) { ++walled; hh.push_back(q.height); aa.push_back(q.angle); height.push_back(q.height); angle.push_back(q.angle); } }
                nl += a.found; nr += b.found;
                if (a.found && b.found) w.push_back(a.x + b.x);
            }
            const float mw = Med(w);
            printf("retreat: site %d lat %.5f lon %.5f river %.1f drop %.1f: width %.0f (%zu of 6) face %.1f m %.0f deg sides L%d R%d\n", site++,
                   asinf(lip.y) * RAD2DEG, atan2f(lip.z, lip.x) * RAD2DEG, 2 * l[8], l[7], mw, w.size(), Med(hh), Med(aa), nl, nr);
            if (!w.empty()) { width.push_back(mw); ratio.push_back(mw / (2 * l[8])); }
        }
        fclose(in);
        printf("retreat: SUMMARY switch %d: wall sides %d/%d; both-walled sites %zu/%d, median width %.0f m, width/river %.1f; face height %.1f m, angle %.0f deg\n",
               (int)on, walled, sections, width.size(), site, Med(width), Med(ratio), Med(height), Med(angle));
        return true;
    });
}
