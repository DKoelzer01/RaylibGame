// world/gorge-walls (#2527, #2516 step 3): the measuring tool for the valley walls. Cross-sections of every waterfall and
// river link (>= 3 m wide, out of lakes) within 1.5 km of the two picture sites of seed 42 (falls valley 22360, mountain
// basin 85636), and of the fall nearest each of the design's two gorges: rim width, width/river, wall heights, face angles
// (also by the rock at the face), ledges, talus share, rim irregularity, and a hash of the centre lines' ground and water.
// Then the cost per ground column there (elevation(), rockColumn(), and the not yet hooked wall profile), one thread.
// The ground sample is timed with RAYLIBGAME_VALLEY_ROCK's switch off and on in turn (#2527), and cross-sections of the
// river links are walked at 0.1 m for the largest step in the ground, off and on. The cross-section tables follow the
// switch the game was started with.
// Reported only: timings are meaningful on a quiet -O3 build. Chunk build time: `--bench 1` ("world ready").
#include "scenario.h"
#include "rivers.h"
#include "voxel.h"
#include "strata.h"
#include "wallprofile.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>

namespace {
constexpr int kRocks = (int)RockType::Count;
constexpr float kSiteRadius = 1500.0f; // m
struct Site { const char* name; float lat, lon; bool all; }; // all: everything within kSiteRadius, else the nearest fall
constexpr Site kSites[] = {
    { "falls-22360", -29.3912964f, 170.3363800f, true }, { "mountain-85636", 14.6025000f, 28.1767998f, true },
    { "ref1", -12.32605f, 7.49674f, false }, { "ref3", 12.51559f, -1.12695f, false },
};
struct Faces { std::vector<float> a[kRocks]; }; // face angles of each 1 m step (>= 20 degrees), by rock
struct Side { bool wall = false, open = false; float rimX = 0, h = 0, ang = 0, talus = 0; int ledges = 0; };

float Pct(std::vector<float> v, float q) { if (v.empty()) return 0.0f; std::sort(v.begin(), v.end()); return v[std::min(v.size() - 1, (size_t)(q * v.size()))]; }
float Mean(const std::vector<float>& v) { double s = 0; for (float a : v) s += a; return v.empty() ? 0.0f : (float)(s / v.size()); }
Vector3 Dir(float latDeg, float lonDeg) {
    const float la = latDeg * DEG2RAD, lo = lonDeg * DEG2RAD;
    return { cosf(la) * cosf(lo), sinf(la), cosf(la) * sinf(lo) };
}

// A cross-section at d, across `side`: from the lowest ground within 10 m, out 1 m at a time. The toe is the first ground 1 m
// over the water; the rim the first point from there that rises under 3 m in the next 15 m (world/gorge-query's rule).
void Section(const PlanetField& f, Vector3 d, Vector3 side, float wl, Faces& faces, Side (&out)[2]) {
    const float R = f.radius, scl = f.strataHeightScale();
    auto dirAt = [&](float x) { return Vector3Normalize(Vector3Add(d, Vector3Scale(side, x / R))); };
    auto at = [&](float x) { return f.elevation(dirAt(x), 0.0f); };
    float c = 0, low = 1e30f;
    for (float x = -10; x <= 10; x += 1) { const float h = at(x); if (h < low) { low = h; c = x; } }
    for (int k = 0; k < 2; ++k) {
        const float sg = k ? 1.0f : -1.0f;
        std::vector<float> g;
        auto G = [&](int i) { while ((int)g.size() <= i) g.push_back(at(c + sg * (float)g.size())); return g[i]; };
        Side& s = out[k];
        int toe = -1;
        for (int i = 0; i <= 80 && toe < 0; ++i) if (G(i) > wl + 1.0f) toe = i;
        if (toe < 0) { s.open = true; continue; }
        int rim = -1;
        for (int i = toe + 1; i <= 600 && rim < 0; ++i) if (G(i + 15) - G(i) < 3.0f) rim = i;
        if (rim < 0) { rim = 600; s.open = true; }
        for (int i = rim, end = rim + 6; i <= end; ++i) if (G(i) > G(rim) + 0.5f) rim = i;
        s.rimX = sg * rim + c;
        s.h = G(rim) - wl;
        s.wall = s.h > 3.0f;
        if (!s.wall) continue;
        s.ang = atanf((G(rim) - G(toe)) / std::max(1.0f, (float)(rim - toe))) * RAD2DEG;
        const StrataColumn col = f.strataColumn(dirAt(c + sg * toe));
        float climbed = 0, talus = 0;
        int flat = 0;
        for (int i = toe; i < rim; ++i) {
            const float rise = G(i + 1) - G(i), a = atanf(rise) * RAD2DEG;
            if (a >= 20.0f) faces.a[(int)Strata_RockAt(col, 0.5f * (G(i) + G(i + 1)) / scl, f.terrainSeed())].push_back(a);
            if (rise > 0) { climbed += rise; if (a >= 30.0f && a <= 40.0f) talus += rise; }
            // A ledge: 2 m or more under 10 degrees, 3 m or more up the wall with 3 m or more still above.
            if (fabsf(a) < 10.0f && G(i) - G(toe) >= 3.0f && G(rim) - G(i) >= 3.0f) { if (++flat == 2) ++s.ledges; } else flat = 0;
        }
        s.talus = climbed > 0 ? talus / climbed : 0;
    }
}

// One subject's sections, gathered: widths and width/river where both walls stand, heights and wall angles per side.
struct Tally {
    std::vector<float> width, ratio, height, angle, talus, ledges, irr;
    Faces faces;
    int sections = 0, walled = 0, opens = 0;
    void add(const Side (&s)[2], float river) {
        ++sections;
        if (s[0].wall && s[1].wall) { ++walled; const float w = fabsf(s[1].rimX - s[0].rimX); width.push_back(w); ratio.push_back(w / std::max(0.1f, river)); }
        for (const Side& e : s) {
            opens += e.open;
            if (!e.wall) continue;
            height.push_back(e.h); angle.push_back(e.ang); talus.push_back(e.talus); ledges.push_back((float)e.ledges);
        }
    }
    void print(const char* name, const char* what, uint32_t seed) const {
        std::vector<float> all;
        for (const auto& v : faces.a) all.insert(all.end(), v.begin(), v.end());
        printf("GSITE,%s,%s,seed %u,sections %d,walled %d,open sides %d,width %.1f,width/river %.2f,wall height %.1f,wall angle %.1f,face mean %.1f,face p90 %.1f,talus %.3f,ledges %.2f,rim irregularity %.2f (%d falls)\n",
               name, what, seed, sections, walled, opens, Pct(width, 0.5f), Pct(ratio, 0.5f), Pct(height, 0.5f), Pct(angle, 0.5f), Mean(all), Pct(all, 0.9f), Mean(talus), Mean(ledges), Pct(irr, 0.5f), (int)irr.size());
        for (int r = 0; r < kRocks; ++r)
            if (!faces.a[r].empty())
                printf("GROCK,%s,%s,%s,samples %zu,mean %.1f,p90 %.1f\n", name, what, Strata_Item((RockType)r), faces.a[r].size(), Mean(faces.a[r]), Pct(faces.a[r], 0.9f));
    }
};

// A fall's stations every 4 m below the lip: the first six into the tally, all 20 for the rim's irregularity (rms off a
// 20 m running mean).
void Fall(const PlanetField& f, const RiverNetwork::Fall& fl, Tally& t) {
    const RiverNetwork& net = *f.rivers();
    const Vector3 side = Vector3Normalize(Vector3CrossProduct(fl.lip, fl.down));
    std::vector<float> rim[2];
    for (int i = 1; i <= 20; ++i) {
        const Vector3 d = Vector3Normalize(Vector3Add(fl.lip, Vector3Scale(fl.down, 4.0f * i / f.radius)));
        const RiverNetwork::Hit hit = net.nearest(d, 30.0f);
        const float wl = hit.found ? std::min(hit.level, fl.top - fl.drop) : fl.top - fl.drop;
        Side s[2];
        Faces scratch;
        Section(f, d, side, wl, i <= 6 ? t.faces : scratch, s);
        for (int k = 0; k < 2; ++k) rim[k].push_back(fabsf(s[k].rimX));
        if (i <= 6) t.add(s, 2 * fl.halfWidth);
    }
    float sq = 0; int n = 0;
    for (int k = 0; k < 2; ++k)
        for (int i = 0; i < (int)rim[k].size(); ++i) {
            float m = 0; int c = 0;
            for (int j = std::max(0, i - 2); j <= std::min((int)rim[k].size() - 1, i + 2); ++j) { m += rim[k][j]; ++c; }
            const float r = rim[k][i] - m / c; sq += r * r; ++n;
        }
    t.irr.push_back(sqrtf(sq / std::max(1, n)));
}

void Walls(const PlanetField& f, const Site& site) {
    const RiverNetwork& net = *f.rivers();
    const Vector3 want = Dir(site.lat, site.lon);
    auto near = [&](Vector3 d) { return Vector3Distance(Vector3Normalize(d), want) * f.radius < kSiteRadius; };
    const std::vector<RiverNetwork::Fall> falls = net.waterfalls();
    Tally atFalls, atLinks;
    if (!site.all) {
        const RiverNetwork::Fall* best = nullptr;
        for (const auto& x : falls) if (!best || Vector3Distance(Vector3Normalize(x.lip), want) < Vector3Distance(Vector3Normalize(best->lip), want)) best = &x;
        if (!best) return;
        printf("GNEAR,%s,fall %.0f m off the site,drop %.1f,river %.1f\n", site.name, Vector3Distance(Vector3Normalize(best->lip), want) * f.radius, best->drop, 2 * best->halfWidth);
        Fall(f, *best, atFalls);
        atFalls.print(site.name, "fall", f.terrainSeed());
        return;
    }
    for (const auto& x : falls) if (near(x.lip)) Fall(f, x, atFalls);
    net.forEachLink([&](const RiverNetwork::Link& l) {
        if (l.inLake || l.wb < 3.0f || l.lb <= 1.0f) return;
        const Vector3 m = Vector3Normalize(Vector3Add(l.a, l.b));
        if (!near(m)) return;
        Side s[2];
        Section(f, m, Vector3Normalize(Vector3CrossProduct(m, Vector3Subtract(l.b, l.a))), 0.5f * (l.la + l.lb), atLinks.faces, s);
        atLinks.add(s, l.wb);
    });
    atFalls.print(site.name, "falls", f.terrainSeed());
    atLinks.print(site.name, "reaches", f.terrainSeed());
}

// The ground walked at 0.1 m across every third river link near the site, out 120 m each way, off and on: the largest step
// between neighbours, those over 1 m, and the largest where the two lie in different 16 m column cells. A steep face and a
// step look alike at 0.1 m, so each one over 1 m is halved down to 1 cm: a jump is one that still stands over 0.5 m there
// (an 87 degree face rises 0.19 m), and it is counted again where the switched-off ground jumps at the same place.
void Steps(const PlanetField& f, const Site& site) {
    const RiverNetwork& net = *f.rivers();
    const Vector3 want = Dir(site.lat, site.lon);
    std::vector<std::pair<Vector3, Vector3>> lines; // centre, side
    int k = 0;
    net.forEachLink([&](const RiverNetwork::Link& l) {
        if (l.inLake || l.lb <= 1.0f) return;
        const Vector3 m = Vector3Normalize(Vector3Add(l.a, l.b));
        if (Vector3Distance(m, want) * f.radius >= kSiteRadius || k++ % 3) return;
        lines.push_back({ m, Vector3Normalize(Vector3CrossProduct(m, Vector3Subtract(l.b, l.a))) });
    });
    const bool was = gValleyRock;
    for (int on = 0; on < 2; ++on) {
        gValleyRock = on != 0;
        float most = 0.0f, mostAt = 0.0f, mostCell = 0.0f, deepest = 0.0f;
        long over = 0, overCell = 0, n = 0, jumps = 0, jumpsOff = 0;
        float mostJump = 0.0f, mostNewJump = 0.0f;
        for (const auto& [m, side] : lines) {
            float last = 0.0f;
            Vector3 lastCell{};
            for (int i = -1200; i <= 1200; ++i) {
                const float x = 0.1f * (float)i;
                const Vector3 d = Vector3Normalize(Vector3Add(m, Vector3Scale(side, x / f.radius)));
                const Vector3 cell = { floorf(d.x * f.radius / 16.0f), floorf(d.y * f.radius / 16.0f), floorf(d.z * f.radius / 16.0f) };
                const float h = f.elevation(d, 1.0f);
                if (i % 10 == 0) deepest = std::max(deepest, f.elevationBase(d, 1.0f) - h);
                if (i > -1200) {
                    const float step = fabsf(h - last);
                    ++n;
                    over += step > 1.0f;
                    if (step > 1.0f) {
                        const auto at = [&](float q) { return f.elevation(Vector3Normalize(Vector3Add(m, Vector3Scale(side, q / f.radius))), 1.0f); };
                        float a = x - 0.1f, b = x, ha = last, hb = h;
                        while (b - a > 0.01f) {
                            const float mid = 0.5f * (a + b), hm = at(mid);
                            if (fabsf(hm - ha) > fabsf(hb - hm)) { b = mid; hb = hm; } else { a = mid; ha = hm; }
                        }
                        const float jump = fabsf(hb - ha);
                        if (jump > 0.5f) {
                            ++jumps; mostJump = std::max(mostJump, jump);
                            gValleyRock = false;
                            const bool alsoOff = fabsf(at(b) - at(a)) > 0.5f;
                            gValleyRock = on != 0;
                            if (alsoOff) ++jumpsOff; else mostNewJump = std::max(mostNewJump, jump);
                        }
                    }
                    if (step > most) { most = step; mostAt = x; }
                    if (cell.x != lastCell.x || cell.y != lastCell.y || cell.z != lastCell.z) { mostCell = std::max(mostCell, step); overCell += step > 1.0f; }
                }
                last = h; lastCell = cell;
            }
        }
        printf("GSTEP,%s,%s,lines %zu,samples %ld,largest step per 0.1 m %.2f (at %.0f m),over 1 m %ld,largest across a column cell %.2f,over 1 m across a cell %ld\n",
               site.name, on ? "on" : "off", lines.size(), n, most, mostAt, over, mostCell, overCell);
        printf("GJUMP,%s,%s,jumps %ld,largest %.2f,also jumping switched off %ld,largest not in the off ground %.2f\n", site.name, on ? "on" : "off", jumps, mostJump, jumpsOff, mostNewJump);
    }
    gValleyRock = was;
}

// ns per column over a 600 m square at the site, on a 2 m grid: elevation() at the finest chunk footprint (1 m), split by
// the distance to a river; rockColumn(); and the wall profile's beds + build + joints + one height, which the hooked step
// would add to a valley column at most (no cache). Best of 3 passes after a warming one.
void Cost(ScenarioCtx& c, const PlanetField& f, const Site& site) {
    const RiverNetwork& net = *f.rivers();
    const Vector3 home = Dir(site.lat, site.lon);
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(home, { 0, 1, 0 })), t2 = Vector3CrossProduct(t1, home);
    std::vector<Vector3> all, pts[2], beside;
    for (float a = -300.0f; a <= 300.0f; a += 2.0f)
        for (float b = -300.0f; b <= 300.0f; b += 2.0f) {
            const Vector3 d = Vector3Normalize(Vector3Add(home, Vector3Add(Vector3Scale(t1, a / f.radius), Vector3Scale(t2, b / f.radius))));
            all.push_back(d);
            pts[net.nearest(d, 175.0f).found ? 0 : 1].push_back(d);
            if (net.nearest(d, 40.0f).found) beside.push_back(d);
        }
    double sum = 0.0; // (keeps the calls from being dropped)
    auto time = [&](const std::string& name, const std::vector<Vector3>& p, auto&& call) {
        if (p.empty()) return;
        double best = 1e30;
        for (int pass = 0; pass < 4; ++pass) {
            const double t0 = GetTime(); // wall-clock: a metric (the cost per column)
            for (const Vector3& d : p) sum += call(d);
            if (pass) best = std::min(best, GetTime() - t0); // wall-clock: a metric
        }
        const double ns = best * 1e9 / (double)p.size();
        c.metric(std::string(site.name) + " " + name, ns, "ns");
        c.note(TextFormat("%s: %s: %.0f ns per column (%d columns)", site.name, name.c_str(), ns, (int)p.size()));
    };
    // The switch off and on in turn, pass by pass, so that the machine's load falls on both alike. Best of 8 after a warming one.
    const bool was = gValleyRock;
    const std::pair<const char*, const std::vector<Vector3>*> sets[] = {
        { "within 175 m of a river", &pts[0] }, { "within 40 m of a river", &beside }, { "away from rivers", &pts[1] } };
    for (const auto& [name, p] : sets) {
        if (p->empty()) continue;
        double best[2] = { 1e30, 1e30 };
        for (int pass = 0; pass < 9; ++pass)
            for (int on = 0; on < 2; ++on) {
                gValleyRock = on != 0;
                const double t0 = GetTime(); // wall-clock: a metric
                for (const Vector3& d : *p) sum += f.elevation(d, 1.0f);
                if (pass) best[on] = std::min(best[on], GetTime() - t0); // wall-clock: a metric
            }
        const double off = best[0] * 1e9 / (double)p->size(), on = best[1] * 1e9 / (double)p->size();
        c.metric(std::string(site.name) + " ground sample " + name + " off", off, "ns");
        c.metric(std::string(site.name) + " ground sample " + name + " on", on, "ns");
        printf("GCOST,%s,ground sample %s,off %.0f ns,on %.0f ns,%+.1f%%,%d columns\n", site.name, name, off, on, 100.0 * (on / off - 1.0), (int)p->size());
    }
    // What the switch changes there.
    long differ = 0;
    float lower = 0.0f, higher = 0.0f;
    for (const Vector3& d : pts[0]) {
        gValleyRock = false;
        const float a = f.elevation(d, 1.0f);
        gValleyRock = true;
        const float b = f.elevation(d, 1.0f);
        differ += fabsf(a - b) > 0.1f;
        lower = std::max(lower, a - b);
        higher = std::max(higher, b - a);
    }
    gValleyRock = was;
    printf("GDIFF,%s,columns within 175 m of a river %d,changed over 0.1 m %ld,most lowered %.1f m,most raised %.1f m\n", site.name, (int)pts[0].size(), differ, lower, higher);
    time("rock column", all, [&](Vector3 d) { return (double)f.rockColumn(d).offset; });
    std::vector<RockColumn> cols;
    for (const Vector3& d : all) cols.push_back(f.rockColumn(d));
    const float scale = f.strataHeightScale(), floorY = f.elevation(home, 1.0f);
    size_t i = 0;
    long bedsUsed = 0, built = 0;
    time("wall profile (beds, build, joints, one height)", all, [&](Vector3 d) {
        WallBed beds[64];
        const int n = Wall_Beds(cols[i++ % cols.size()], floorY, floorY + 45.0f, scale, f.terrainSeed(), beds, 64);
        bedsUsed += n; ++built;
        const WallProfile p = Wall_Build(beds, n, floorY, 45.0f, 1.0f);
        const float off = Wall_JointOffset(Vector3Scale(d, f.radius), 45.0f, f.terrainSeed());
        return (double)Wall_HeightAt(p, 25.0f - off);
    });
    c.note(TextFormat("%s: %.1f beds per 45 m wall (sum %.0f)", site.name, built ? (double)bedsUsed / (double)built : 0.0, sum));
}
} // namespace

SCENARIO("world/gorge-walls") {
    s.tags = { "local" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 800.0;
    s.record = false;
    s.step("an idle world", 300.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); return c.T > 1.0 && WorldIdle(); });
    s.step("walls", 600.0, [](ScenarioCtx& c) {
        if (!c.check("a river network", c.field && c.field->rivers())) return true;
        for (const Site& site : kSites) { Walls(*c.field, site); fflush(stdout); }
        // Centre lines' ground and water: unchanged by a walls-only change.
        uint64_t hg = 1469598103934665603ull, hw = hg;
        long pts = 0;
        c.field->rivers()->forEachCentrePoint(10.0f, [&](Vector3 d, float, float) {
            if (++pts % 4) return;
            hg = (hg ^ (uint64_t)(int64_t)lroundf(c.field->elevation(d, 0.0f) * 100.0f)) * 1099511628211ull;
            hw = (hw ^ (uint64_t)(int64_t)lroundf(c.field->waterElevation(d, 0.0f) * 100.0f)) * 1099511628211ull;
        });
        printf("GSAFE,centre points %ld (every 4th hashed),ground %016llx,water %016llx\n", pts, (unsigned long long)hg, (unsigned long long)hw);
        return true;
    });
    s.step("cost per column", 120.0, [](ScenarioCtx& c) {
        if (!c.field || !c.field->rivers()) return true;
        Cost(c, *c.field, kSites[0]);
        Cost(c, *c.field, kSites[1]);
        fflush(stdout);
        return true;
    });
    s.step("steps in the ground", 300.0, [](ScenarioCtx& c) {
        if (!c.field || !c.field->rivers()) return true;
        Steps(*c.field, kSites[0]);
        Steps(*c.field, kSites[1]);
        fflush(stdout);
        return true;
    });
}
