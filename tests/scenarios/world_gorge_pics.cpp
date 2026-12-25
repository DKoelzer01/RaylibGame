// world/gorge-find, world/gorge-water, visual/gorge-pics (#2527): the water check and the before/after pictures of the valley
// walls by rock (RAYLIBGAME_VALLEY_ROCK) at three sites of seed 42. Hand runs; nothing here changes the game.
#include "scenario.h"
#include "rivers.h"
#include "voxel.h"
#include "strata.h"
#include "wallprofile.h"
#include "world.h"
#include "erosion.h"
#include "fluid.h"
#include "s0world.h"
#include "worldtypes.h"
#include <memory>
#include <queue>
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace {
struct Site { const char* name; float lat, lon; };
constexpr Site kSites[] = { { "falls-22360", -29.3912964f, 170.3363800f }, { "mountain-85636", 14.6025000f, 28.1767998f },
                           { "mixed", -30.7962074f, 169.8497772f } };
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
        for (int i = 0; i < 2; ++i) {
            const Site& site = kSites[i];
            Vector3 d{}, side{};
            SiteSide(f, Dir(site.lat, site.lon), d, side);
            Report(f, site.name, d, side);
        }
        FindMixed(f);
        for (int i = 0; i < 2; ++i) StepPlaces(f, kSites[i]);
        fflush(stdout);
        return true;
    });
}

namespace {
// The link nearest the site: its midpoint, the side across it and the way down it.
struct Frame3 { Vector3 d{}, side{}, t{}; };
Frame3 At(const PlanetField& f, const Site& site) {
    Frame3 fr;
    const Vector3 want = Dir(site.lat, site.lon);
    float best = 1e30f;
    f.rivers()->forEachLink([&](const RiverNetwork::Link& l) {
        if (l.inLake || l.wb < 3.0f) return;
        const Vector3 m = Vector3Normalize(Vector3Add(l.a, l.b));
        const float q = Vector3Distance(m, want);
        if (q < best) { best = q; fr.d = m; fr.t = Vector3Normalize(Vector3Subtract(l.b, l.a)); fr.side = Vector3Normalize(Vector3CrossProduct(m, Vector3Subtract(l.b, l.a))); }
    });
    return fr;
}

// ---- The water check ----
// The field's water along every centre line within 250 m, and the ground within 250 m newly under a river's level.
void StaticWater(ScenarioCtx& c, const PlanetField& f, const Site& site) {
    const RiverNetwork& net = *f.rivers();
    const Frame3 fr = At(f, site);
    for (int on = 0; on < 2; ++on) {
        int n = 0, dry = 0, run = 0, longest = 0;
        float minD = 1e30f, sumD = 0;
        net.forEachCentrePoint(2.0f, [&](Vector3 d, float, float) {
            if (Vector3Distance(d, fr.d) * f.radius > 250.0f) return;
            float lv, lo;
            if (net.lakeAt(d, lv, lo) && lo < RiverNetwork::kLakeMargin) return;
            const float depth = f.waterElevation(d) - Ground(f, d, on != 0);
            ++n; sumD += depth; minD = std::min(minD, depth);
            if (depth <= 0.05f) { ++dry; longest = std::max(longest, ++run); } else run = 0;
        });
        RiverNetwork::Near here{};
        NearestPiece(net, fr.d, here);
        printf("GPW,%s,static,%s,level at site %.2f,water at centre %.2f,centre points %d,dry %d,longest dry run %d (x2 m),min depth %.2f,mean depth %.2f\n",
               site.name, on ? "on" : "off", here.level, f.waterElevation(fr.d), n, dry, longest, minD, n ? sumD / n : 0.0f);
    }
    // ground under the nearest river's level, outside its channel: off, on, and new with the switch
    const Vector3 side = fr.side, t = Vector3CrossProduct(side, fr.d);
    long pts = 0, offLow = 0, onLow = 0, newLow = 0;
    float worst = 0;
    for (float a = -250; a <= 250; a += 2)
        for (float b = -250; b <= 250; b += 2) {
            const Vector3 d = Vector3Normalize(Vector3Add(fr.d, Vector3Add(Vector3Scale(side, a / f.radius), Vector3Scale(t, b / f.radius))));
            const RiverNetwork::Hit h = net.nearest(d, 175.0f);
            if (!h.found || h.dist <= h.halfWidth * 1.05f) continue;
            float lv, lo;
            if (net.lakeAt(d, lv, lo) && lo < 2.0f * RiverNetwork::kLakeMargin) continue;
            const float off = Ground(f, d, false), on = Ground(f, d, true);
            ++pts;
            offLow += off < h.level - 0.05f;
            onLow += on < h.level - 0.05f;
            if (on < h.level - 0.05f && off >= h.level - 0.05f) { ++newLow; worst = std::max(worst, h.level - on); }
        }
    printf("GPW,%s,static banks,columns %ld (2 m grid),ground under the nearest river's level off %ld,on %ld,newly under with the switch %ld,worst %.2f m\n",
           site.name, pts, offLow, onLow, newLow, worst);
}

struct WaterState { bool set = false; double t0 = 0; uint64_t tick0 = 0; };
WaterState gW;

// S0: the window round the site, 30 s of its own ticks after it is in.
void S0Numbers(ScenarioCtx& c, const Site& site, bool on) {
    const PlanetField& f = *c.field;
    const RiverNetwork& net = *f.rivers();
    s0world::Wait();
    const s0world::World* w = s0world::Active();
    const s0world::View v = w->view();
    const s0sites::Site* s = w->site();
    if (!c.check("a site", s != nullptr)) return;
    long chan = 0, chanDry = 0, out = 0, outWet = 0;
    double chanSum = 0, outM3 = 0, allM3 = 0, relSum = 0;
    long deep = 0, onCut = 0, over = 0, floorWet = 0, byDist[4] = {};
    double maxD = 0;
    for (int j = s->originY(); j < s->originY() + s->config().window; ++j)
        for (int i = s->originX(); i < s->originX() + s->config().window; ++i) {
            if (!s->loaded(i, j)) continue;
            const double depth = std::max<int64_t>(0, s->waterUm(i, j)) * 1e-6;
            const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(v.anchor.up, v.anchor.radius),
                Vector3Add(Vector3Scale(v.anchor.east, i - v.regionNx / 2 + 0.5f), Vector3Scale(v.anchor.north, j - v.regionNy / 2 + 0.5f))));
            allM3 += depth;
            const RiverNetwork::Hit h = net.nearest(d, 175.0f);
            float lv, lo;
            const bool lake = net.lakeAt(d, lv, lo) && lo < RiverNetwork::kLakeMargin;
            // (the window's outer 16 columns may be walled or draining: left out of both tallies)
            const int ex = i - s->originX(), ey = j - s->originY(), W = s->config().window;
            if (ex < 16 || ey < 16 || ex >= W - 16 || ey >= W - 16 || lake) continue;
            if (h.found && h.dist <= h.halfWidth * 0.6f) {
                ++chan; chanSum += depth;
                if (depth <= 0.05) ++chanDry; else relSum += Ground(f, d, on) + depth - h.level;
            } else if (f.waterElevation(d) == PlanetField::kNoWater && (!h.found || h.dist > h.halfWidth * 1.5f + 3.0f)) {
                ++out;
                if (depth > 0.05) {
                    ++outWet; outM3 += depth;
                    deep += depth > 0.3; maxD = std::max(maxD, depth);
                    const float off = Ground(f, d, false), now = Ground(f, d, on);
                    onCut += Ground(f, d, true) < off - 0.5f;
                    if (h.found) { over += now + depth > h.level + 0.3f; floorWet += fabsf(now - (h.level + 0.6f)) < 0.3f; }
                    ++byDist[!h.found ? 3 : h.dist < 40.0f ? 0 : h.dist < 80.0f ? 1 : 2];
                }
            }
        }
    printf("GPW,%s,S0 only,%s,channel columns %ld,dry %ld,mean depth %.2f,mean surface minus river level %.2f,columns away from water %ld,wet %ld (%.1f m3),window water %.0f m3,mass error %lld um,ticks %llu\n",
           site.name, on ? "on" : "off", chan, chanDry, chan ? chanSum / chan : 0.0, chan > chanDry ? relSum / (chan - chanDry) : 0.0, out, outWet, outM3, allM3,
           (long long)s->massErrorUm(), (unsigned long long)v.now->tick);
    printf("GPWAWAY,%s,%s,wet %ld,over 0.3 m deep %ld,deepest %.2f,on ground the switch cuts %ld,surface over river level+0.3 %ld,on a valley floor height %ld,by distance to the line <40 %ld <80 %ld <175 %ld none %ld\n",
           site.name, on ? "on" : "off", outWet, deep, maxD, onCut, over, floorWet, byDist[0], byDist[1], byDist[2], byDist[3]);
}

// Today's water: WaterAt down the centre line within 90 m, and what the fluid sim holds moving after 30 s there.
void OldNumbers(ScenarioCtx& c, const Site& site, bool on) {
    const PlanetField& f = *c.field;
    const RiverNetwork& net = *f.rivers();
    const Frame3 fr = At(f, site);
    int n = 0, dry = 0;
    net.forEachCentrePoint(4.0f, [&](Vector3 d, float level, float) {
        if (Vector3Distance(d, fr.d) * f.radius > 90.0f) return;
        ++n;
        dry += Fluid::WaterAt(*c.body, Vector3Scale(d, f.radius + level - 0.4f), 0.5f) <= 0.0f;
    });
    const Fluid::Stats st = Fluid::GetStats();
    printf("GPW,%s,today's water,%s,centre points %d,dry %d,sim volume moving %.2f m3\n", site.name, on ? "on" : "off", n, dry, (double)st.volume);
}

void SiteCamera(ScenarioCtx& c, const Site& site) {
    const Frame3 fr = At(*c.field, site);
    const float g = c.field->radius + std::max(Ground(*c.field, fr.d, false), Ground(*c.field, fr.d, true));
    c.camera(Vector3Scale(fr.d, g + 6.0f), Vector3Scale(Vector3Normalize(Vector3Add(fr.d, Vector3Scale(fr.t, 40.0f / c.field->radius))), g), fr.d);
}

void Water(ScenarioDef& s, int which) {
    s.tags = { "local" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 3000.0;
    s.record = false;
    const int w = which;
    s.step("an idle world", 300.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); return c.T > 1.0 && WorldIdle(); });
    s.step("the field", 600.0, [w](ScenarioCtx& c) {
        Report(*c.field, kSites[w].name, At(*c.field, kSites[w]).d, At(*c.field, kSites[w]).side);
        StaticWater(c, *c.field, kSites[w]);
        fflush(stdout);
        return true;
    });
    const char* pass = std::getenv("RAYLIBGAME_GORGE_PASS");
    for (int on = 0; on < 2; ++on) {
        if (pass && pass[0] && std::string(pass) != (on ? "on" : "off")) continue;
        const std::string tag = on ? "on" : "off";
        s.step(tag + ": switch", 30.0, [on, w](ScenarioCtx& c) {
            gValleyRock = on != 0;
            gW = WaterState{};
            SiteCamera(c, kSites[w]);
            if (s0world::Only()) {
                c.check("S0 only is on and owns the planet", s0world::Owns(*c.body));
                s0world::SetMaker(s0world::PlanetMaker()); // a window built anew from the ground of this switch
            } else Fluid::Reset();
            return true;
        });
        s.step(tag + ": 30 s of water at the site", 1500.0, [on, w](ScenarioCtx& c) {
            SiteCamera(c, kSites[w]);
            if (s0world::Only()) {
                c.waitingForWall("S0's window at the site, then 1200 ticks");
                const s0world::World* wd = s0world::Active();
                if (!wd || !wd->view().now) return false;
                if (!gW.set) { gW.set = true; gW.tick0 = wd->view().now->tick; printf("GPW,%s,S0 window ready,%s,after %.0f s wall\n", kSites[w].name, on ? "on" : "off", c.wall); }
                if (wd->view().now->tick < gW.tick0 + 1200) return false;
                S0Numbers(c, kSites[w], on != 0);
            } else {
                if (!WorldIdle()) return false;
                if (!gW.set) { gW.set = true; gW.t0 = c.t; }
                if (c.t < gW.t0 + 30.0) return false;
                OldNumbers(c, kSites[w], on != 0);
                c.check("the run reached its numbers", true);
            }
            fflush(stdout);
            return true;
        });
    }
}

// ---- The pictures ----
struct View1 { std::string name; Vector3 eye{}, target{}, up{}; };
std::vector<View1> gViews;

float MaxGround(const PlanetField& f, Vector3 d) { return std::max(Ground(f, d, false), Ground(f, d, true)); }
// The eye height (m) from which the line to the target clears the ground of both switches by 2 m over its first 80 %.
float Clear(const PlanetField& f, Vector3 eye, Vector3 tgt, float tgtH, float minH) {
    float h = minH;
    for (float a = 0.0f; a <= 0.8f; a += 0.01f) {
        const Vector3 d = Vector3Normalize(Vector3Lerp(eye, tgt, a));
        h = std::max(h, (MaxGround(f, d) + 2.0f - tgtH * a) / (1.0f - a));
    }
    return h;
}
void Add(const PlanetField& f, const std::string& name, Vector3 eye, float eyeH, Vector3 tgt, float tgtH) {
    float la, lo, lb, lp;
    LatLon(eye, la, lo); LatLon(tgt, lb, lp);
    printf("GPCAM,%s,eye %.7f %.7f %.1f m,target %.7f %.7f %.1f m,%.0f m away,eye over ground off %.1f on %.1f\n", name.c_str(), la, lo, eyeH, lb, lp, tgtH,
           Vector3Distance(eye, tgt) * f.radius, eyeH - Ground(f, eye, false), eyeH - Ground(f, eye, true));
    gViews.push_back({ name, Vector3Scale(eye, f.radius + eyeH), Vector3Scale(tgt, f.radius + tgtH), eye });
}

void SiteViews(const PlanetField& f, const Site& site) {
    const RiverNetwork& net = *f.rivers();
    const Frame3 fr = At(f, site);
    RiverNetwork::Near n{};
    NearestPiece(net, fr.d, n);
    const WallValley v = Wall_Valley(n.level + 0.6f, n.shape.rim, n.shape.depth, n.shape.floorShare, n.halfWidth, RiverNetwork::kBankReach);
    const float L = n.level;
    // the river bed: eye and target on the centre line, 30 m up and 60 m down from the site
    Vector3 eye = fr.d, tgt = fr.d;
    float be = 1e30f, bt = 1e30f, le = L, lt = L;
    const Vector3 we = Off(f, fr.d, fr.t, -30.0f), wt = Off(f, fr.d, fr.t, 60.0f);
    net.forEachCentrePoint(2.0f, [&](Vector3 d, float level, float) {
        const float a = Vector3Distance(d, we), b = Vector3Distance(d, wt);
        if (a < be) { be = a; eye = d; le = level; }
        if (b < bt) { bt = b; tgt = d; lt = level; }
    });
    Add(f, "bed", eye, std::max(le, MaxGround(f, eye)) + 1.8f, tgt, lt + 10.0f);
    // the rim: on the side whose rock wall stands higher, 65 m past the floor, looking across and down stream
    const float x = v.floorEdge + 65.0f;
    const float sg = Ground(f, Off(f, fr.d, fr.side, x), true) > Ground(f, Off(f, fr.d, fr.side, -x), true) ? 1.0f : -1.0f;
    const Vector3 rim = Off(f, fr.d, fr.side, sg * x);
    const Vector3 across = Vector3Normalize(Vector3Add(Off(f, fr.d, fr.side, -sg * v.floorEdge), Vector3Scale(fr.t, 45.0f / f.radius)));
    Add(f, "rim", rim, Clear(f, rim, across, L + 8.0f, MaxGround(f, rim) + 3.0f), across, L + 8.0f);
    // 200 m off: of four quarters, the one that needs the lowest eye
    Vector3 far{};
    float fh = 1e30f;
    for (int k = 0; k < 4; ++k) {
        const Vector3 q = Vector3Normalize(Vector3Add(Vector3Scale(fr.t, k & 1 ? 0.87f : -0.87f), Vector3Scale(fr.side, k & 2 ? 0.5f : -0.5f)));
        const Vector3 p = Off(f, fr.d, q, 200.0f);
        const float h = Clear(f, p, fr.d, L + 10.0f, std::max(L + 45.0f, MaxGround(f, p) + 10.0f));
        if (h < fh) { fh = h; far = p; }
    }
    Add(f, "far200", far, fh, fr.d, L + 10.0f);
    // the cap's edge: from just past the reach, looking back in at the ground where the profile stops
    const Vector3 e = Off(f, fr.d, fr.side, sg * (v.reach + 30.0f));
    const Vector3 et = Vector3Normalize(Vector3Add(Off(f, fr.d, fr.side, sg * (v.reach - 40.0f)), Vector3Scale(fr.t, 30.0f / f.radius)));
    const float eth = MaxGround(f, et);
    Add(f, "capedge", e, Clear(f, e, et, eth, MaxGround(f, e) + 30.0f), et, eth);
    float worst[2] = {}, worstBend[2] = {};
    for (int on = 0; on < 2; ++on)
        for (float q = v.reach - 30.0f; q <= v.reach + 15.0f; q += 1.0f) {
            const float a = Ground(f, Off(f, fr.d, fr.side, sg * (q - 1)), on != 0), b = Ground(f, Off(f, fr.d, fr.side, sg * q), on != 0), cc = Ground(f, Off(f, fr.d, fr.side, sg * (q + 1)), on != 0);
            worst[on] = std::max(worst[on], fabsf(cc - b));
            worstBend[on] = std::max(worstBend[on], fabsf(cc - 2 * b + a));
        }
    printf("GPCAP,%s,reach %.1f m from the line,cap depth %.1f m,floor edge %.1f,ground within reach -30..+15: steepest per 1 m off %.2f on %.2f,sharpest bend off %.2f on %.2f\n",
           site.name, v.reach, v.depth, v.floorEdge, worst[0], worst[1], worstBend[0], worstBend[1]);
}

// A step in the ground at x along (centre, side): seen from its low side.
void StepView(const PlanetField& f, const char* name, Vector3 centre, Vector3 side, float x, bool on) {
    centre = Vector3Normalize(centre);
    const float a = Ground(f, Off(f, centre, side, x - 1.0f), on), b = Ground(f, Off(f, centre, side, x + 1.0f), on);
    const float low = a < b ? -1.0f : 1.0f;
    const Vector3 p = Off(f, centre, side, x), t = Vector3Normalize(Vector3CrossProduct(side, centre));
    const Vector3 eye = Vector3Normalize(Vector3Add(Off(f, centre, side, x + low * 55.0f), Vector3Scale(t, 25.0f / f.radius)));
    const float th = 0.5f * (a + b);
    Add(f, name, eye, Clear(f, eye, p, th, MaxGround(f, eye) + 8.0f), p, th);
    printf("GPSTEPVIEW,%s,%s switch,ground each side of the step %.1f and %.1f m\n", name, on ? "on" : "off", a, b);
}

void Shots(ScenarioDef& s) {
    for (int k = 0; k < 8; ++k)
        s.step("view " + std::to_string(k), 600.0, [k](ScenarioCtx& c) {
            if (k >= (int)gViews.size()) return true;
            const View1& v = gViews[k];
            c.camera(v.eye, v.target, v.up);
            c.waitingForWall("the view built, trees and all");
            if (c.wall < 25.0 || !WorldIdle()) return false;
            c.shot(v.name, 100.0);
            return true;
        });
}

void PicsSetup(ScenarioDef& s, float lat, float lon) {
    s.tags = { "local" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 2400.0;
    s.record = false;
    s.needsRender = true;
    // mid-morning over the site (body-local, fixed): 45 degrees or so up, from one side
    const Vector3 up = Dir(lat, lon), east = Vector3Normalize(Vector3CrossProduct(up, { 0, 1, 0 })), north = Vector3CrossProduct(east, up);
    const Vector3 sun = Vector3Normalize(Vector3Add(Vector3Scale(up, 0.7f), Vector3Add(Vector3Scale(east, 0.55f), Vector3Scale(north, -0.45f))));
    s.args = { "--no-hud", "--sun", TextFormat("%.5f", sun.x), TextFormat("%.5f", sun.y), TextFormat("%.5f", sun.z) };
    s.step("an idle world", 300.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); return c.T > 1.0 && WorldIdle(); });
}

void Pics(ScenarioDef& s, int which) {
    const int w = which;
    PicsSetup(s, kSites[which].lat, kSites[which].lon);
    s.step("cameras", 300.0, [w](ScenarioCtx& c) {
        gViews.clear();
        const PlanetField& f = *c.field;
        SiteViews(f, kSites[w]);
        if (w == 1) {
            StepView(f, "step-largest-off", { 0.85634410f, 0.25128707f, 0.45114255f }, { 0.114709f, -0.944357f, 0.308272f }, -37.3f, false);
            StepView(f, "step-largest-on", { 0.85220432f, 0.24681377f, 0.46133569f }, { 0.462516f, -0.767583f, -0.443729f }, 90.6f, true);
            StepView(f, "step-crosscell", { 0.86010027f, 0.25354880f, 0.44265157f }, { 0.317833f, -0.945077f, -0.076234f }, -37.1f, true);
        }
        printf("GPSWITCH,valley rock %d,cliff field %d\n", (int)gValleyRock, (int)gCliffField);
        fflush(stdout);
        return true;
    });
    Shots(s);
}

// (#5304) A place that frames a cliff: of the land cells within 6 km of the start where the bake's cliff field is strong,
// the one with the most strong field round it on ground steep enough to read; looked at from 130 m down the slope.
void CliffViews(const PlanetField& f, unsigned seed) {
    const PlanetErosion* e = f.testErosion();
    const Vector3 home = f.findSpawnDir(seed);
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(home, { 0, 1, 0 })), t2 = Vector3CrossProduct(t1, home);
    auto at = [&](Vector3 c, float a, float b) { return Vector3Normalize(Vector3Add(c, Vector3Add(Vector3Scale(t1, a / f.radius), Vector3Scale(t2, b / f.radius)))); };
    const bool was = gCliffField;
    gCliffField = false;
    Vector3 best = home, down{};
    float score = -1;
    for (float a = -6000; a <= 6000; a += 100)
        for (float b = -6000; b <= 6000; b += 100) {
            const Vector3 d = at(home, a, b);
            if (e->bandAt(d).strength < 128) continue;
            const float h = f.elevation(d, 1.0f);
            if (h < 20.0f) continue;
            const float gx = (f.elevation(at(d, 40, 0), 1.0f) - f.elevation(at(d, -40, 0), 1.0f)) / 80.0f;
            const float gy = (f.elevation(at(d, 0, 40), 1.0f) - f.elevation(at(d, 0, -40), 1.0f)) / 80.0f;
            const float slope = sqrtf(gx * gx + gy * gy);
            if (slope < 0.45f || slope > 1.1f) continue;
            float near = 0;
            for (int i = -3; i <= 3; ++i)
                for (int j = -3; j <= 3; ++j) near += e->bandAt(at(d, 25.0f * i, 25.0f * j)).strength / 255.0f;
            if (near > score) { score = near; best = d; down = Vector3Normalize(Vector3Add(Vector3Scale(t1, -gx), Vector3Scale(t2, -gy))); }
        }
    float la, lo;
    LatLon(best, la, lo);
    const float h = f.elevation(best, 1.0f);
    printf("GPCLIFF,lat %.7f,lon %.7f,ground %.1f,field round it %.1f of 49,rock %s\n", la, lo, h, score, Strata_Item(f.rockTypeAt(Vector3Scale(best, f.radius + h - 1.0f))));
    for (const auto& [nm, dist] : { std::pair<const char*, float>{ "cliff", 130.0f }, { "cliff-near", 60.0f } }) {
        const Vector3 eye = Off(f, best, down, dist);
        Add(f, nm, eye, Clear(f, eye, best, h, f.elevation(eye, 1.0f) + 12.0f), best, h);
    }
    gCliffField = was;
}
} // namespace

SCENARIO("world/gorge-water-falls") { Water(s, 0); }
SCENARIO("world/gorge-water-mountain") { Water(s, 1); }
SCENARIO("world/gorge-water-mixed") { Water(s, 2); }
SCENARIO("visual/gorge-pics-falls") { Pics(s, 0); }
SCENARIO("visual/gorge-pics-mountain") { Pics(s, 1); }
SCENARIO("visual/gorge-pics-mixed") { Pics(s, 2); }
SCENARIO("visual/gorge-pics-cliff") {
    PicsSetup(s, -29.4f, 170.3f);
    s.args = { "--no-hud", "--day" };
    s.step("cameras", 600.0, [](ScenarioCtx& c) {
        gViews.clear();
        CliffViews(*c.field, c.body->seed);
        printf("GPSWITCH,valley rock %d,cliff field %d\n", (int)gValleyRock, (int)gCliffField);
        fflush(stdout);
        return true;
    });
    Shots(s);
}

// The banks: water spread on a 1 m grid from every wet column into dry neighbours whose ground lies under its level. A dry
// column reached only with the switch on is a way out through the new wall.
namespace {
void Spill(const PlanetField& f, const Site& site) {
    const Frame3 fr = At(f, site);
    const Vector3 t = Vector3CrossProduct(fr.side, fr.d);
    constexpr int N = 601, H = N / 2;
    auto dirAt = [&](int i, int j) { return Vector3Normalize(Vector3Add(fr.d, Vector3Add(Vector3Scale(fr.side, (i - H) / f.radius), Vector3Scale(t, (j - H) / f.radius)))); };
    std::vector<float> water(N * N), g[2], reach[2];
    for (int j = 0; j < N; ++j)
        for (int i = 0; i < N; ++i) water[j * N + i] = f.waterElevation(dirAt(i, j));
    for (int on = 0; on < 2; ++on) {
        g[on].resize(N * N);
        reach[on].assign(N * N, -1e9f);
        for (int j = 0; j < N; ++j)
            for (int i = 0; i < N; ++i) g[on][j * N + i] = Ground(f, dirAt(i, j), on != 0);
        std::priority_queue<std::pair<float, int>> q;
        for (int k = 0; k < N * N; ++k)
            if (water[k] > g[on][k] + 0.05f) q.push({ water[k], k });
        while (!q.empty()) {
            const auto [level, k] = q.top();
            q.pop();
            const int i = k % N, j = k / N;
            const int nb[4][2] = { { i + 1, j }, { i - 1, j }, { i, j + 1 }, { i, j - 1 } };
            for (const auto& p : nb) {
                if (p[0] < 0 || p[1] < 0 || p[0] >= N || p[1] >= N) continue;
                const int m = p[1] * N + p[0];
                if (water[m] > g[on][m] + 0.05f || reach[on][m] >= level || g[on][m] >= level - 0.05f) continue;
                reach[on][m] = level;
                q.push({ level, m });
            }
        }
    }
    long off = 0, on = 0, fresh = 0;
    float worst = 0;
    int wk = -1;
    for (int k = 0; k < N * N; ++k) {
        off += reach[0][k] > -1e8f;
        on += reach[1][k] > -1e8f;
        if (reach[1][k] > -1e8f && reach[0][k] < -1e8f) {
            ++fresh;
            if (reach[1][k] - g[1][k] > worst) { worst = reach[1][k] - g[1][k]; wk = k; }
        }
    }
    printf("GPW,%s,spill (601 x 601 m at 1 m),dry columns under a connected water level off %ld,on %ld,only with the switch on %ld,deepest %.2f m\n", site.name, off, on, fresh, worst);
    if (wk >= 0) {
        float la, lo;
        const Vector3 d = dirAt(wk % N, wk / N);
        LatLon(d, la, lo);
        const RiverNetwork::Hit h = f.rivers()->nearest(d, 175.0f);
        printf("GPWORST,%s,at side %d m,along %d m,lat %.7f lon %.7f,ground off %.2f on %.2f,level reaching it %.2f,nearest river %.1f m level %.2f half %.1f\n",
               site.name, wk % N - H, wk / N - H, la, lo, g[0][wk], g[1][wk], reach[1][wk], h.dist, h.level, h.halfWidth);
    }
}
} // namespace

SCENARIO("world/gorge-leak") {
    s.tags = { "local" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 800.0;
    s.record = false;
    s.step("spill", 600.0, [](ScenarioCtx& c) {
        for (const Site& site : kSites) { Spill(*c.field, site); fflush(stdout); }
        c.check("ran", true);
        return true;
    });
}
