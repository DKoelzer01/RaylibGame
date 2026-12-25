// world/gorge-find, world/gorge-water, visual/gorge-pics (#2527): the water check and the before/after pictures of the valley
// walls by rock (RAYLIBGAME_VALLEY_ROCK) at three sites of seed 42. Hand runs; nothing here changes the game.
#include "scenario.h"
#include "rivers.h"
#include "voxel.h"
#include "strata.h"
#include "wallprofile.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace {
struct Site { const char* name; float lat, lon; };
constexpr Site kSites[] = { { "falls-22360", -29.3912964f, 170.3363800f }, { "mountain-85636", 14.6025000f, 28.1767998f } };
Vector3 Dir(float latDeg, float lonDeg) {
    const float la = latDeg * DEG2RAD, lo = lonDeg * DEG2RAD;
    return { cosf(la) * cosf(lo), sinf(la), cosf(la) * sinf(lo) };
}
void LatLon(Vector3 d, float& lat, float& lon) { lat = asinf(d.y) * RAD2DEG; lon = atan2f(d.z, d.x) * RAD2DEG; }
Vector3 Off(const PlanetField& f, Vector3 d, Vector3 side, float x) { return Vector3Normalize(Vector3Add(d, Vector3Scale(side, x / f.radius))); }
float Ground(const PlanetField& f, Vector3 d, bool on, float fp = 1.0f) {
    const bool was = gValleyRock;
    gValleyRock = on;
    const float h = f.elevation(d, fp);
    gValleyRock = was;
    return h;
}
bool NearestPiece(const RiverNetwork& net, Vector3 d, RiverNetwork::Near& out) {
    bool found = false;
    net.forEachPieceNear(d, 175.0f, [&](const RiverNetwork::Near& n) { if (!found || n.dist < out.dist) out = n; found = true; });
    return found;
}
void PrintBeds(const PlanetField& f, const char* tag, Vector3 d, float floorY, float topY) {
    const RockColumn c = f.rockColumn(d);
    WallBed beds[64];
    const int n = Wall_Beds(c, floorY, topY, f.strataHeightScale(), f.terrainSeed(), beds, 64);
    printf("%s,floor %.1f,beds (top above floor:rock/hardness)", tag, floorY);
    float below = floorY;
    for (int i = 0; i < n; ++i) { printf(" %.1f-%.1f:%s/%.2f", below - floorY, beds[i].top - floorY, Strata_Item(beds[i].rock), beds[i].hardness); below = beds[i].top; }
    printf("\n");
}

// A cross-section table: ground off and on every `step` m out both ways, with the channel's numbers and the beds at both walls.
void Report(const PlanetField& f, const char* name, Vector3 d, Vector3 side) {
    const RiverNetwork& net = *f.rivers();
    RiverNetwork::Near n{};
    if (!NearestPiece(net, d, n)) { printf("GP,%s,no river within 175 m\n", name); return; }
    const WallValley v = Wall_Valley(n.level + 0.6f, n.shape.rim, n.shape.depth, n.shape.floorShare, n.halfWidth, RiverNetwork::kBankReach);
    float lat, lon;
    LatLon(d, lat, lon);
    printf("GPSITE,%s,lat %.7f,lon %.7f,side %.6f %.6f %.6f,line %.1f m off,level %.2f,half %.1f,floorEdge %.1f,rim %.1f,shape depth %.1f,cap depth %.1f,reach %.1f\n",
           name, lat, lon, side.x, side.y, side.z, n.dist, n.level, n.halfWidth, v.floorEdge, n.shape.rim, n.shape.depth, v.depth, v.reach);
    for (float x = -200; x <= 200; x += 5) {
        const Vector3 p = Off(f, d, side, x);
        printf("GPX,%s,%.0f,off %.1f,on %.1f,water %.1f\n", name, x, Ground(f, p, false) - n.level, Ground(f, p, true) - n.level, f.waterElevation(p) - n.level);
    }
    for (int s = -1; s <= 1; s += 2) PrintBeds(f, TextFormat("GPBEDS,%s,side %+d", name, s), Off(f, d, side, s * (v.floorEdge + 15.0f)), n.level + 0.6f, n.level + 90.0f);
}

void SiteSide(const PlanetField& f, Vector3 want, Vector3& d, Vector3& side) {
    const RiverNetwork& net = *f.rivers();
    float best = 1e30f;
    net.forEachLink([&](const RiverNetwork::Link& l) {
        if (l.inLake || l.wb < 3.0f) return;
        const Vector3 m = Vector3Normalize(Vector3Add(l.a, l.b));
        const float q = Vector3Distance(m, want);
        if (q < best) { best = q; d = m; side = Vector3Normalize(Vector3CrossProduct(m, Vector3Subtract(l.b, l.a))); }
    });
}

// The third site: a river link whose walls stand in a soft bed low down with a hard bed over it, both thick enough to show.
void FindMixed(const PlanetField& f) {
    const RiverNetwork& net = *f.rivers();
    struct Cand { float score; Vector3 d, side; int sign; std::string text; };
    std::vector<Cand> out;
    int k = 0;
    net.forEachLink([&](const RiverNetwork::Link& l) {
        if (l.inLake || l.wb < 5.0f || l.wb > 30.0f || l.lb <= 2.0f || k++ % 3) return;
        const Vector3 m = Vector3Normalize(Vector3Add(l.a, l.b));
        const Vector3 side = Vector3Normalize(Vector3CrossProduct(m, Vector3Subtract(l.b, l.a)));
        const float floorY = 0.5f * (l.la + l.lb) + 0.6f;
        for (int s = -1; s <= 1; s += 2) {
            WallBed beds[64];
            const int nb = Wall_Beds(f.rockColumn(Off(f, m, side, s * 45.0f)), floorY, floorY + 60.0f, f.strataHeightScale(), f.terrainSeed(), beds, 64);
            float base = floorY;
            for (int i = 0; i + 1 < nb; ++i) {
                const float softT = beds[i].top - base;
                base = beds[i].top;
                float hardTop = beds[i + 1].top, hardness = beds[i + 1].hardness;
                const float hardT = hardTop - beds[i].top, rise = beds[i].top - floorY;
                if (beds[i].hardness > 0.35f || hardness < 0.65f || softT < 7.0f || hardT < 8.0f || rise < 7.0f || rise > 25.0f) continue;
                // the ground must stand over the hard bed on that side, both uncut and cut
                const float off70 = Ground(f, Off(f, m, side, s * 70.0f), false), on70 = Ground(f, Off(f, m, side, s * 70.0f), true);
                const float off100 = Ground(f, Off(f, m, side, s * 100.0f), false);
                if (off100 < beds[i].top + 8.0f) continue;
                const float lowered = off70 - on70;
                const float score = (hardness - beds[i].hardness) * std::min(softT, 15.0f) * std::min(hardT, 20.0f) + std::min(lowered, 25.0f) * 4.0f;
                float lat, lon;
                LatLon(m, lat, lon);
                out.push_back({ score, m, side, s, TextFormat("lat %.7f,lon %.7f,side %+d,width %.1f,soft %s %.1f m up to %.1f,hard %s %.1f m,ground at 100 m %.1f,lowered at 70 m %.1f",
                                lat, lon, s, l.wb, Strata_Item(beds[i].rock), softT, rise, Strata_Item(beds[i + 1].rock), hardT, off100 - floorY, lowered) });
                break;
            }
        }
    });
    std::sort(out.begin(), out.end(), [](const Cand& a, const Cand& b) { return a.score > b.score; });
    printf("GPFIND,%zu candidates\n", out.size());
    for (size_t i = 0; i < out.size() && i < 12; ++i) printf("GPCAND,%zu,score %.0f,%s\n", i, out[i].score, out[i].text.c_str());
}

// Where the largest step per 0.1 m and the largest across a 16 m column cell lie (world/gorge-walls' walk, with places).
void StepPlaces(const PlanetField& f, const Site& site) {
    const RiverNetwork& net = *f.rivers();
    const Vector3 want = Dir(site.lat, site.lon);
    std::vector<std::pair<Vector3, Vector3>> lines;
    int k = 0;
    net.forEachLink([&](const RiverNetwork::Link& l) {
        if (l.inLake || l.lb <= 1.0f) return;
        const Vector3 m = Vector3Normalize(Vector3Add(l.a, l.b));
        if (Vector3Distance(m, want) * f.radius >= 1500.0f || k++ % 3) return;
        lines.push_back({ m, Vector3Normalize(Vector3CrossProduct(m, Vector3Subtract(l.b, l.a))) });
    });
    for (int on = 0; on < 2; ++on) {
        float most = 0, mostCell = 0, x1 = 0, x2 = 0;
        size_t l1 = 0, l2 = 0;
        for (size_t li = 0; li < lines.size(); ++li) {
            const auto& [m, side] = lines[li];
            float last = 0;
            Vector3 lastCell{};
            for (int i = -1200; i <= 1200; ++i) {
                const float x = 0.1f * (float)i;
                const Vector3 d = Off(f, m, side, x);
                const Vector3 cell = { floorf(d.x * f.radius / 16.0f), floorf(d.y * f.radius / 16.0f), floorf(d.z * f.radius / 16.0f) };
                const float h = Ground(f, d, on != 0);
                if (i > -1200) {
                    const float step = fabsf(h - last);
                    if (step > most) { most = step; x1 = x; l1 = li; }
                    if ((cell.x != lastCell.x || cell.y != lastCell.y || cell.z != lastCell.z) && step > mostCell) { mostCell = step; x2 = x; l2 = li; }
                }
                last = h; lastCell = cell;
            }
        }
        const struct { const char* what; float step, x; size_t li; } rows[] = { { "largest", most, x1, l1 }, { "cellstep", mostCell, x2, l2 } };
        for (const auto& r : rows) {
            const auto& [m, side] = lines[r.li];
            float lat, lon;
            const Vector3 p = Off(f, m, side, r.x);
            LatLon(p, lat, lon);
            printf("GPSTEP,%s,%s,%s,%.2f m per 0.1 m,at x %.1f,point lat %.7f lon %.7f,line centre %.8f %.8f %.8f,side %.6f %.6f %.6f\n",
                   site.name, on ? "on" : "off", r.what, r.step, r.x, lat, lon, m.x, m.y, m.z, side.x, side.y, side.z);
            for (float x = r.x - 6.0f; x <= r.x + 6.0f; x += 1.0f)
                printf("GPSTEPX,%s,%s,%s,%.1f,off %.2f,on %.2f\n", site.name, on ? "on" : "off", r.what, x, Ground(f, Off(f, m, side, x), false), Ground(f, Off(f, m, side, x), true));
        }
    }
}
} // namespace

SCENARIO("world/gorge-find") {
    s.tags = { "local" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 800.0;
    s.record = false;
    s.step("an idle world", 300.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); return c.T > 1.0 && WorldIdle(); });
    s.step("find", 600.0, [](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        for (const Site& site : kSites) {
            Vector3 d{}, side{};
            SiteSide(f, Dir(site.lat, site.lon), d, side);
            Report(f, site.name, d, side);
        }
        FindMixed(f);
        for (const Site& site : kSites) StepPlaces(f, site);
        fflush(stdout);
        return true;
    });
}
