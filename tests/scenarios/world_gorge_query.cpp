// SCRATCH (board #6453, not for staging): world/gorge-query ranks seed 42's fall gorges by cross-sections of elevation();
// world/gorge-shot looks at the fall nearest GORGE_AT="lat,lon" from the reference video's angle.
#include "scenario.h"
#include "rivers.h"
#include "erosion.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <atomic>
#include <thread>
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
        const bool was = gGorgeWalls;
        gGorgeWalls = false; // the camera comes from the ground with the switch off: the same view in both captures (world idle here)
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
        gGorgeWalls = was;
        printf("gorge: CAMERA eye %.1f %.1f %.1f target %.1f %.1f %.1f walls %d\n", gEye.x, gEye.y, gEye.z, gTarget.x, gTarget.y, gTarget.z, (int)was);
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

// Second ranking (board #6561): falls with walls of 25..60 m on both sides, by closeness to the reference (width/river 3..5,
// wall angle 80..90, rim 3..8 m, wall ~40 m). The top three are then measured with the gorge walls off and on, and their
// 1 m mesh lattice (elevation at footprint 1, bilinear) is compared with the point ground collision reads (footprint 0).
namespace {
float Outside(float v, float lo, float hi) { return std::max({ 0.0f, lo - v, v - hi }); }
float Closeness(const Gorge& g) { // 0 = in the reference's ranges; each term 1 at a clear miss
    const float r = g.width / (2 * g.f.halfWidth);
    return Outside(r, 3, 5) / 2 + Outside(g.ang, 80, 90) / 20 + Outside(g.irr, 3, 8) / 3 + fabsf(0.5f * (g.hL + g.hR) - 40) / 15;
}

// Across the gorge 8.5, 16.5 and 24.5 m below the lip: how far the drawn (lattice) ground lies from the collision ground.
void MeshVsPoint(const PlanetField& f, const RiverNetwork::Fall& fall, int id, int on) {
    const Vector3 side = Vector3Normalize(Vector3CrossProduct(fall.lip, fall.down));
    auto dirAt = [&](float s, float x) { return Vector3Normalize(fall.lip + fall.down * (s / f.radius) + side * (x / f.radius)); };
    float most = 0, mostH = 0; int over = 0, overH = 0, n = 0;
    for (float s : { 8.5f, 16.5f, 24.5f }) {
        std::vector<float> node[2];
        for (int j = 0; j < 2; ++j)
            for (int x = -66; x <= 66; ++x) node[j].push_back(f.elevation(dirAt(floorf(s) + j, (float)x), 1.0f));
        auto mesh = [&](float x) {
            const int i = (int)floorf(x) + 66;
            const float a = x - floorf(x), b = s - floorf(s);
            return (node[0][i] * (1 - a) + node[0][i + 1] * a) * (1 - b) + (node[1][i] * (1 - a) + node[1][i + 1] * a) * b;
        };
        for (float x = -60; x <= 60; x += 0.25f, ++n) {
            const float h = f.elevation(dirAt(s, x), 0.0f), m = mesh(x), dz = fabsf(m - h);
            most = std::max(most, dz); over += dz > 0.5f;
            float off = dz > 0.05f ? 5.0f : 0.0f; // horizontal: the nearest place within 5 m where the mesh is at this height
            for (float t = 0.05f; off >= 5.0f && t < 5.0f; t += 0.05f)
                if ((mesh(x - t) - h) * (m - h) <= 0.0f || (mesh(x + t) - h) * (m - h) <= 0.0f) off = t;
            mostH = std::max(mostH, off); overH += off > 0.5f;
        }
    }
    printf("gorge: MESH %d walls %d: of %d samples %d over 0.5 m vertical (most %.1f m), %d over 0.5 m horizontal (most %.2f m, 5 = none near)\n",
           id, on, n, over, most, overH, mostH);
}
}

SCENARIO("world/gorge-rank2") {
    s.tags = { "scratch" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 860.0;
    s.record = false;
    s.step("an idle world", 600.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); return c.T > 1.0 && WorldIdle(); });
    s.step("rank and measure", 860.0, [](ScenarioCtx& c) {
        const RiverNetwork* net = c.field->rivers();
        if (!c.check("a river network", net != nullptr)) return true;
        const bool was = gGorgeWalls;
        gGorgeWalls = false;
        const float R = c.field->radius;
        const std::vector<RiverNetwork::Fall> falls = net->waterfalls();
        std::vector<Gorge> got(falls.size());
        std::vector<char> in(falls.size(), 0);
        std::atomic<size_t> next{ 0 };
        std::atomic<int> measured{ 0 };
        std::vector<std::thread> pool;
        for (int t = 0; t < 6; ++t)
            pool.emplace_back([&] {
                for (size_t i; (i = next++) < falls.size();) {
                    const auto& f = falls[i];
                    if (f.drop < 3.0f || f.halfWidth < 1.5f || f.top - f.drop < 1.0f) continue;
                    float lv, lo;
                    if (net->lakeAt(Vector3Normalize(f.lip + f.down * (20.0f / R)), lv, lo) && lo <= 0.0f) continue;
                    const Gorge g = Measure(*c.field, *net, f, false, 6);
                    ++measured;
                    if (g.walls < 4 || g.opens > 0 || g.hL < 25 || g.hL > 60 || g.hR < 25 || g.hR > 60) continue;
                    got[i] = Measure(*c.field, *net, f, false, 20); // (the rim's irregularity needs the longer run)
                    in[i] = 1;
                }
            });
        for (auto& t : pool) t.join();
        std::vector<Gorge> all;
        for (size_t i = 0; i < falls.size(); ++i) if (in[i]) all.push_back(got[i]);
        std::sort(all.begin(), all.end(), [](const Gorge& a, const Gorge& b) { return Closeness(a) < Closeness(b); });
        printf("gorge: %zu falls, %d measured, %zu with both walls 25..60 m and both rims found\n", falls.size(), measured.load(), all.size());
        std::vector<Gorge> pick;
        for (size_t i = 0; i < all.size(); ++i) {
            if (i < 10) { printf("gorge: CLOSE %.2f ", Closeness(all[i])); Print("RANK", (int)i + 1, all[i]); }
            bool far = true;
            for (const Gorge& k : pick) far = far && Vector3Distance(k.f.lip, all[i].f.lip) * R >= 500.0f;
            if (far && pick.size() < 3) pick.push_back(all[i]);
        }
        for (size_t i = 0; i < pick.size(); ++i)
            for (int on = 0; on < 2; ++on) {
                gGorgeWalls = on == 1;
                printf("gorge: CLOSE %.2f ", Closeness(pick[i]));
                Print(on ? "PICK-ON" : "PICK-OFF", (int)i + 1, Measure(*c.field, *net, pick[i].f, on == 1, 6));
                MeshVsPoint(*c.field, pick[i].f, (int)i + 1, on);
                fflush(stdout);
            }
        // #6671: the pool's water off against on, the outlet side included; the walls with all 20 stations.
        const float deg = DEG2RAD;
        for (size_t i = 0; i < pick.size(); ++i) {
            const RiverNetwork::Fall& f = pick[i].f;
            const float lb = f.top - f.drop, r = f.poolRadius;
            const Vector3 side = Vector3Normalize(Vector3CrossProduct(f.lip, f.down));
            auto at = [&](float s, float x, int on) {
                gGorgeWalls = on == 1;
                return c.field->elevation(Vector3Normalize(f.lip + f.down * (s / R) + side * (x / R)), 0.0f);
            };
            float pool = 0, line = 0;
            for (float rr = 0; rr < r - 0.5f; rr += 0.5f)
                for (int a = 0; a < 360; a += 5) {
                    const float s = 0.6f * r + rr * cosf(a * deg), x = rr * sinf(a * deg);
                    if (s > 0.5f) pool = std::max(pool, fabsf(at(s, x, 1) - at(s, x, 0)));
                }
            for (float s = 1; s < 80; s += 1)
                for (float x = -f.halfWidth; x <= f.halfWidth; x += 1) line = std::max(line, fabsf(at(s, x, 1) - at(s, x, 0)));
            printf("gorge: WATER %zu level %.2f/%.2f pool r %.1f bed %.2f/%.2f outlet %.2f/%.2f, most change in pool %.3f m, along the outlet channel 80 m %.3f m\n", i + 1,
                   lb, lb, r, at(0.6f * r, 0, 0), at(0.6f * r, 0, 1), at(1.6f * r, 0, 0), at(1.6f * r, 0, 1), pool, line);
            for (int on = 0; on < 2; ++on) {
                gGorgeWalls = on == 1;
                const Gorge g20 = Measure(*c.field, *net, f, false);
                printf("gorge: FULL ");
                Print(on ? "ON20" : "OFF20", (int)i + 1, g20);
            }
            // The real channels near the lip (a straight line leaves a bending river): the pool walls alone, then the whole switch.
            for (int whole = 0; whole < 2; ++whole) {
                float most = 0; Vector3 where = f.lip; int n = 0;
                net->forEachLink([&](const RiverNetwork::Link& l) {
                    const Vector3 mid = Vector3Normalize(Vector3Lerp(l.a, l.b, 0.5f));
                    if (l.inLake || Vector3Distance(mid, f.lip) * R > 100.0f) return;
                    for (int k = 0; k <= 16; ++k) {
                        const float u = k / 16.0f;
                        const Vector3 m = Vector3Lerp(l.a, l.b, u);
                        const Vector3 across = Vector3Normalize(Vector3CrossProduct(m, Vector3Subtract(l.b, l.a)));
                        const float half = 0.5f * (l.wa + (l.wb - l.wa) * u);
                        for (float x : { -1.0f, -0.5f, 0.0f, 0.5f, 1.0f }) {
                            const Vector3 d = Vector3Normalize(Vector3Add(m, Vector3Scale(across, x * half)));
                            float h[2];
                            for (int on = 0; on < 2; ++on) {
                                gGorgeWalls = whole ? on == 1 : true;
                                gGorgePool = whole ? true : on == 1;
                                h[on] = c.field->elevation(d, 0.0f);
                            }
                            ++n;
                            if (fabsf(h[1] - h[0]) > most) { most = fabsf(h[1] - h[0]); where = d; }
                        }
                    }
                });
                gGorgePool = true;
                printf("gorge: WATER %zu links within 100 m, %s: %d points, most change %.3f m at %.0f m from the lip\n", i + 1,
                       whole ? "whole switch" : "pool walls alone", n, most, Vector3Distance(where, f.lip) * R);
            }
            fflush(stdout);
        }
        if (!getenv("GORGE_ALL")) { gGorgeWalls = was; return true; }
        // Every fall's pool edge: rim..rim + 20 m past the lip, every 10 degrees and 1 m; off against on.
        {
            std::vector<float> most(falls.size(), 0.0f), mostPool(falls.size(), 0.0f);
            for (int pass = 0; pass < 2; ++pass) { // 0: pool walls alone; 1: everything behind the switch
                std::vector<float>& out = pass ? most : mostPool;
                gGorgeWalls = true;
                std::vector<float> off; // (the switch is global: all "off" samples first, then all "on")
                std::vector<size_t> first(falls.size() + 1, 0);
                std::vector<Vector3> dirs;
                for (size_t i = 0; i < falls.size(); ++i) {
                    const auto& f = falls[i];
                    first[i] = dirs.size();
                    const float r = f.poolRadius;
                    if (r <= 0.0f) continue;
                    const Vector3 side = Vector3Normalize(Vector3CrossProduct(f.lip, f.down));
                    for (int a = 0; a < 360; a += 10)
                        for (float rr = r; rr <= r + 20.0f; rr += 1.0f) {
                            const float s = 0.6f * r + rr * cosf(a * deg), x = rr * sinf(a * deg);
                            if (s > 0.0f) dirs.push_back(Vector3Normalize(f.lip + f.down * (s / R) + side * (x / R)));
                        }
                }
                first[falls.size()] = dirs.size();
                std::vector<float> h[2];
                for (int on = 0; on < 2; ++on) {
                    if (pass) gGorgeWalls = on == 1; else gGorgePool = on == 1;
                    h[on].resize(dirs.size());
                    std::atomic<size_t> at{ 0 };
                    std::vector<std::thread> ts;
                    for (int t = 0; t < 6; ++t)
                        ts.emplace_back([&] { for (size_t k; (k = at++) < dirs.size();) h[on][k] = c.field->elevation(dirs[k], 0.0f); });
                    for (auto& t : ts) t.join();
                }
                for (size_t i = 0; i < falls.size(); ++i)
                    for (size_t k = first[i]; k < first[i + 1]; ++k) out[i] = std::max(out[i], fabsf(h[1][k] - h[0][k]));
                gGorgePool = true;
                size_t n = 0; float m = 0; size_t mi = 0;
                for (size_t i = 0; i < falls.size(); ++i) { n += out[i] > 1.0f; if (out[i] > m) { m = out[i]; mi = i; } }
                const Vector3 l = falls[mi].lip;
                printf("gorge: COUNT %s: %zu of %zu falls change by more than 1 m; largest %.1f m at lat %.5f lon %.5f (drop %.1f); %zu samples\n",
                       pass ? "whole switch" : "pool walls alone (valley step on in both)", n, falls.size(), m, asinf(l.y) * RAD2DEG, atan2f(l.z, l.x) * RAD2DEG, falls[mi].drop, dirs.size());
                fflush(stdout);
            }
        }
        // Water against ground on every link's centreline (#6671: rivers.cpp cutGround still cuts the smooth valley).
        {
            std::vector<std::pair<Vector3, float>> pts;
            net->forEachLink([&](const RiverNetwork::Link& l) {
                if (l.inLake) return;
                for (float u : { 0.25f, 0.5f, 0.75f }) {
                    const Vector3 m = Vector3Normalize(Vector3Lerp(l.a, l.b, u));
                    const RiverNetwork::Hit h = net->nearest(m, 30.0f);
                    if (h.found) pts.push_back({ m, h.level });
                }
            });
            std::vector<float> g[2];
            for (int on = 0; on < 2; ++on) {
                gGorgeWalls = on == 1;
                g[on].resize(pts.size());
                std::atomic<size_t> at{ 0 };
                std::vector<std::thread> ts;
                for (int t = 0; t < 6; ++t)
                    ts.emplace_back([&] { for (size_t k; (k = at++) < pts.size();) g[on][k] = c.field->elevation(pts[k].first, 0.0f); });
                for (auto& t : ts) t.join();
            }
            size_t fl[2] = {}, bur[2] = {}, moved = 0; float most = 0;
            for (size_t k = 0; k < pts.size(); ++k) {
                for (int on = 0; on < 2; ++on) { fl[on] += g[on][k] < pts[k].second - 2.0f; bur[on] += g[on][k] > pts[k].second + 0.5f; }
                moved += fabsf(g[1][k] - g[0][k]) > 0.5f;
                most = std::max(most, fabsf(g[1][k] - g[0][k]));
            }
            printf("gorge: CENTRE %zu points: bed over 2 m under the water off %zu on %zu; ground over 0.5 m above the water off %zu on %zu; moved over 0.5 m %zu (most %.1f m)\n",
                   pts.size(), fl[0], fl[1], bur[0], bur[1], moved, most);
        }
        gGorgeWalls = was;
        return true;
    });
}

// #2527 gates (board #6765). GORGE_PART=count: every fall's pool edge, by drop. GORGE_PART=refs: the 130.8 m point, the three
// reference gorges and the centrelines' water. GORGE_PART=apron: carve()'s plunge-pool apron alone, switch off.
// Switch: 0 = gorge walls on without the pool walls (the pool walls' "0"), 1 = with them, 3 = switch off.
namespace {
void GateMode(int m) { gGorgeWalls = m != 3; gGorgePool = m != 0; }
void Sample(const PlanetField& f, const std::vector<Vector3>& dirs, std::vector<float>& out) {
    out.resize(dirs.size());
    std::atomic<size_t> at{ 0 };
    std::vector<std::thread> ts;
    for (int t = 0; t < 6; ++t) ts.emplace_back([&] { for (size_t k; (k = at++) < dirs.size();) out[k] = f.elevation(dirs[k], 0.0f); });
    for (auto& t : ts) t.join();
}
}

SCENARIO("world/gorge-gates") {
    s.tags = { "scratch" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 890.0;
    s.record = false;
    s.step("an idle world", 600.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); return c.T > 1.0 && WorldIdle(); });
    s.step("gates", 890.0, [](ScenarioCtx& c) {
        const RiverNetwork* net = c.field->rivers();
        if (!c.check("a river network", net != nullptr)) return true;
        const float R = c.field->radius, deg = DEG2RAD;
        const bool wasW = gGorgeWalls;
        const std::vector<RiverNetwork::Fall> falls = net->waterfalls();
        const char* part = getenv("GORGE_PART");
        auto ll = [](Vector3 l, float& lat, float& lon) { lat = asinf(l.y) * RAD2DEG; lon = atan2f(l.z, l.x) * RAD2DEG; };
        auto nearest = [&](float lat, float lon) {
            const Vector3 want = { cosf(lat * DEG2RAD) * cosf(lon * DEG2RAD), sinf(lat * DEG2RAD), cosf(lat * DEG2RAD) * sinf(lon * DEG2RAD) };
            size_t best = 0;
            for (size_t i = 1; i < falls.size(); ++i) if (Vector3Distance(falls[i].lip, want) < Vector3Distance(falls[best].lip, want)) best = i;
            return best;
        };
        auto disc = [&](const RiverNetwork::Fall& f, std::vector<Vector3>& dirs, std::vector<Vector2>* sx) {
            const float r = f.poolRadius;
            if (r <= 0.0f) return;
            const Vector3 side = Vector3Normalize(Vector3CrossProduct(f.lip, f.down));
            for (int a = 0; a < 360; a += 10)
                for (float rr = r; rr <= r + 20.0f; rr += 1.0f) {
                    const float s = 0.6f * r + rr * cosf(a * deg), x = rr * sinf(a * deg);
                    if (s <= 0.0f) continue;
                    dirs.push_back(Vector3Normalize(f.lip + f.down * (s / R) + side * (x / R)));
                    if (sx) sx->push_back({ s, x });
                }
        };
        if (part && std::string(part) == "count") {
            std::vector<Vector3> dirs;
            std::vector<size_t> first(falls.size() + 1, 0);
            for (size_t i = 0; i < falls.size(); ++i) { first[i] = dirs.size(); disc(falls[i], dirs, nullptr); }
            first[falls.size()] = dirs.size();
            // Samples within reach of another fall of 12 m or more: a neighbour's wall may stand there.
            std::vector<char> near(dirs.size(), 0);
            std::vector<size_t> big;
            for (size_t j = 0; j < falls.size(); ++j) if (falls[j].drop > 12.0f && falls[j].poolRadius > 0.0f) big.push_back(j);
            for (size_t i = 0; i < falls.size(); ++i) {
                if (first[i] == first[i + 1]) continue;
                std::vector<std::pair<Vector3, float>> nb;
                for (size_t j : big) {
                    const float r = falls[j].poolRadius;
                    if (j == i || Vector3Distance(falls[j].lip, falls[i].lip) * R > 150.0f) continue;
                    nb.push_back({ Vector3Normalize(falls[j].lip + falls[j].down * (0.6f * r / R)), r + 20.0f });
                }
                for (size_t k = first[i]; k < first[i + 1]; ++k)
                    for (auto& n : nb) if (Vector3Distance(dirs[k], n.first) * R < n.second) { near[k] = 1; break; }
            }
            std::vector<float> a, b, d;
            GateMode(0); Sample(*c.field, dirs, a);
            auto table = [&](const char* what, const std::vector<float>& on, const std::vector<float>& off) {
                const char* bin[] = { "<12", "12-20", "20-40", ">=40" };
                int n[4] = {}, over1[4] = {}, overDrop[4] = {}, own1[4] = {}, ownDrop[4] = {}; float most[4] = {};
                int all1 = 0, allDrop = 0; float m = 0; size_t mi = 0;
                for (size_t i = 0; i < falls.size(); ++i) {
                    const float dr = falls[i].drop;
                    const int q = dr < 12 ? 0 : dr < 20 ? 1 : dr < 40 ? 2 : 3;
                    float v = 0, own = 0;
                    for (size_t k = first[i]; k < first[i + 1]; ++k) {
                        const float e = fabsf(on[k] - off[k]);
                        v = std::max(v, e); if (!near[k]) own = std::max(own, e);
                    }
                    ++n[q]; over1[q] += v > 1.0f; overDrop[q] += v > dr + 0.01f; own1[q] += own > 1.0f; ownDrop[q] += own > dr + 0.01f;
                    most[q] = std::max(most[q], v); all1 += v > 1.0f; allDrop += v > dr + 0.01f;
                    if (v > m) { m = v; mi = i; }
                }
                float lat, lon; ll(falls[mi].lip, lat, lon);
                printf("gorge: COUNT %s: %d of %zu falls over 1 m, %d over their drop, largest %.1f m at %.5f,%.5f (drop %.1f)\n", what, all1, falls.size(), allDrop, m, lat, lon, falls[mi].drop);
                for (int q = 0; q < 4; ++q)
                    printf("gorge: TABLE %s drop %s: falls %d, over 1 m %d, over drop %d, most %.1f m; away from other falls >= 12 m: over 1 m %d, over drop %d\n", what, bin[q], n[q], over1[q], overDrop[q], most[q], own1[q], ownDrop[q]);
                fflush(stdout);
            };
            GateMode(1); Sample(*c.field, dirs, b); table("pool-walls", b, a);
            GateMode(3); Sample(*c.field, dirs, d); table("whole-switch", b, d);
        } else if (part && std::string(part) == "apron") {
            // The apron reaches rim..rim + 15 m past the lip: the ground without it against with it, gorge walls off.
            std::vector<Vector3> dirs;
            std::vector<size_t> first(falls.size() + 1, 0);
            for (size_t i = 0; i < falls.size(); ++i) { first[i] = dirs.size(); disc(falls[i], dirs, nullptr); }
            first[falls.size()] = dirs.size();
            std::vector<float> with, without;
            GateMode(3); Sample(*c.field, dirs, with);
            gGorgeApron = false; Sample(*c.field, dirs, without); gGorgeApron = true;
            const char* bin[] = { "<12", "12-20", "20-40", ">=40" };
            int n[4] = {}, over[4] = {}, all = 0; float most = 0; size_t mi = 0;
            for (size_t i = 0; i < falls.size(); ++i) {
                const float dr = falls[i].drop;
                const int q = dr < 12 ? 0 : dr < 20 ? 1 : dr < 40 ? 2 : 3;
                float v = 0;
                for (size_t k = first[i]; k < first[i + 1]; ++k) v = std::max(v, without[k] - with[k]);
                ++n[q]; over[q] += v > dr + 0.01f; all += v > dr + 0.01f;
                if (v > most) { most = v; mi = i; }
            }
            float lat, lon; ll(falls[mi].lip, lat, lon);
            printf("gorge: APRON %d of %zu falls get an apron cut over their drop; largest cut %.1f m at %.5f,%.5f (drop %.1f)\n", all, falls.size(), most, lat, lon, falls[mi].drop);
            for (int q = 0; q < 4; ++q) printf("gorge: APRON drop %s: falls %d, cut over drop %d\n", bin[q], n[q], over[q]);
            fflush(stdout);
        } else {
            { // the 130.8 m point
                const RiverNetwork::Fall& f = falls[nearest(16.78922f, -161.34866f)];
                std::vector<Vector3> dirs; std::vector<Vector2> sx;
                disc(f, dirs, &sx);
                std::vector<float> a, b;
                GateMode(0); Sample(*c.field, dirs, a);
                GateMode(1); Sample(*c.field, dirs, b);
                size_t k = 0;
                for (size_t i = 1; i < dirs.size(); ++i) if (fabsf(b[i] - a[i]) > fabsf(b[k] - a[k])) k = i;
                printf("gorge: WORST drop %.1f top %.1f pool r %.1f; s %.1f x %.1f: walls off %.2f, pool walls %.2f", f.drop, f.top, f.poolRadius, sx[k].x, sx[k].y, a[k], b[k]);
                GateMode(3); const float off = c.field->elevation(dirs[k], 0.0f);
                printf(", switch off %.2f\n", off);
                GateMode(1); gGorgeTrace = true; c.field->elevation(dirs[k], 0.0f); gGorgeTrace = false;
                const Vector3 side = Vector3Normalize(Vector3CrossProduct(f.lip, f.down));
                const float r = f.poolRadius, ux = sx[k].x - 0.6f * r, uy = sx[k].y, ul = std::max(0.01f, hypotf(ux, uy));
                for (float rr : { r + 1, r + 5, r + 10, r + 14, r + 15.5f, r + 18, r + 30, r + 60 }) {
                    const float s = 0.6f * r + rr * ux / ul, x = rr * uy / ul;
                    const Vector3 d = Vector3Normalize(f.lip + f.down * (s / R) + side * (x / R));
                    float h[2]; int i = 0;
                    for (int m : { 3, 1 }) { GateMode(m); h[i++] = c.field->elevation(d, 0.0f) - (f.top - f.drop); }
                    printf("gorge: RADIAL rim%+.1f: over lower water, switch off %.1f pool walls %.1f\n", rr - r, h[0], h[1]);
                }
                fflush(stdout);
            }
            const float at[3][2] = { { -12.32605f, 7.49674f }, { -71.99355f, 139.10808f }, { 12.51559f, -1.12695f } };
            const char* name[] = { "off", "on" };
            for (int i = 0; i < 3; ++i) {
                const RiverNetwork::Fall& f = falls[nearest(at[i][0], at[i][1])];
                const int modes[] = { 3, 1 };
                for (int v = 0; v < 2; ++v) {
                    GateMode(modes[v]);
                    const Gorge g6 = Measure(*c.field, *net, f, false, 6), g20 = Measure(*c.field, *net, f, false, 20);
                    printf("gorge: REF%d %s: width %.0f ratio %.2f hL %.1f hR %.1f ang %.0f max %.0f irr20 %.1f drop %.1f\n", i + 1, name[v],
                           g6.width, g6.width / (2 * g6.f.halfWidth), g6.hL, g6.hR, g6.ang, g6.maxAng, g20.irr, f.drop);
                }
                const float r = f.poolRadius, lb = f.top - f.drop;
                const Vector3 side = Vector3Normalize(Vector3CrossProduct(f.lip, f.down));
                std::vector<Vector3> pool;
                for (float rr = 0; rr < r - 0.5f; rr += 0.5f)
                    for (int a = 0; a < 360; a += 5) {
                        const float s = 0.6f * r + rr * cosf(a * deg), x = rr * sinf(a * deg);
                        if (s > 0.5f) pool.push_back(Vector3Normalize(f.lip + f.down * (s / R) + side * (x / R)));
                    }
                std::vector<float> a, b;
                GateMode(3); Sample(*c.field, pool, a);
                GateMode(1); Sample(*c.field, pool, b);
                float most = 0; for (size_t k = 0; k < a.size(); ++k) most = std::max(most, fabsf(b[k] - a[k]));
                printf("gorge: REF%d water level %.2f, pool: most change %.3f m\n", i + 1, lb, most);
                fflush(stdout);
            }
            std::vector<Vector3> pts; std::vector<float> lv;
            net->forEachLink([&](const RiverNetwork::Link& l) {
                if (l.inLake) return;
                for (float u : { 0.25f, 0.5f, 0.75f }) {
                    const Vector3 m = Vector3Normalize(Vector3Lerp(l.a, l.b, u));
                    const RiverNetwork::Hit h = net->nearest(m, 30.0f);
                    if (h.found) { pts.push_back(m); lv.push_back(h.level); }
                }
            });
            std::vector<float> g[2];
            GateMode(3); Sample(*c.field, pts, g[0]);
            GateMode(1); Sample(*c.field, pts, g[1]);
            size_t fl[2] = {}, bur[2] = {}, moved = 0; float most = 0;
            for (size_t k = 0; k < pts.size(); ++k) {
                for (int on = 0; on < 2; ++on) { fl[on] += g[on][k] < lv[k] - 2.0f; bur[on] += g[on][k] > lv[k] + 0.5f; }
                moved += fabsf(g[1][k] - g[0][k]) > 0.5f;
                most = std::max(most, fabsf(g[1][k] - g[0][k]));
            }
            printf("gorge: CENTRE %zu points: bed over 2 m under water off %zu on %zu; ground over 0.5 m above water off %zu on %zu; moved over 0.5 m %zu (most %.1f m)\n",
                   pts.size(), fl[0], fl[1], bur[0], bur[1], moved, most);
        }
        gGorgePool = true; gGorgeWalls = wasW;
        return true;
    });
}
