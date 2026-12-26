// diag (#6398), never for merge. diag/lake-sites: the lakes the open-water pass lowered or dropped most (with the rim the
// water got out over) and the sites to picture. diag/lake-shot: pictures of the sites in env LAKE_SITES.
#include "scenario.h"
#include "player.h"
#include "voxel.h"
#include "rivers.h"
#include "erosion.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <queue>
#include <string>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace {
struct Old { int id; std::vector<int> cells; float level = 0, bed = 1e30f, bakeBed = 1e30f; Vector3 deep{}; float after = 0; bool dropped = false; };
std::atomic<bool> gDone{ false };
std::thread gTh;
bool gStarted = false;

void Ring(const PlanetField& f, const char* tag, Vector3 c, float r, float level) {
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(c, fabsf(c.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    const Vector3 t2 = Vector3CrossProduct(t1, c);
    printf("SITE ring %s centre %.2f level %.2f:", tag, f.elevation(c), level);
    for (float k : { 1.0f, 1.5f, 2.5f }) {
        float lo = 1e30f, hi = -1e30f; int below = 0;
        for (int i = 0; i < 32; ++i) {
            const float a = 2 * PI * i / 32;
            const float g = f.elevation(Vector3Normalize(Vector3Add(c, Vector3Scale(Vector3Add(Vector3Scale(t1, cosf(a)), Vector3Scale(t2, sinf(a))), k * r / f.radius))));
            lo = std::min(lo, g); hi = std::max(hi, g); if (g < level) ++below;
        }
        printf("  %.1fr(%.0f m) %.2f..%.2f under-level %d/32", k, k * r, lo, hi, below);
    }
    printf("\n");
}

// The priority flood from the old lake's deepest point on the OLD network's ground: the highest ground met before the water
// is 500 m of dry path away, or in lower water (the rim it gets out over).
void Sill(const PlanetField& f, const RiverNetwork& old, const Old& L) {
    const float R = f.radius, step = 4.0f;
    const Vector3 c = L.deep;
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(c, fabsf(c.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    const Vector3 t2 = Vector3CrossProduct(t1, c);
    auto dirAt = [&](int i, int j) { return Vector3Normalize(Vector3Add(c, Vector3Scale(Vector3Add(Vector3Scale(t1, i * step), Vector3Scale(t2, j * step)), 1.0f / R))); };
    struct C { float g; int i, j, dry; bool operator<(const C& o) const { return g > o.g; } };
    std::priority_queue<C> q; std::unordered_set<uint64_t> seen;
    auto key = [](int i, int j) { return ((uint64_t)(uint32_t)i << 32) | (uint32_t)j; };
    q.push({ f.diagElevationOn(&old, c), 0, 0, 0 }); seen.insert(key(0, 0));
    const PlanetErosion* ero = f.diagErosion();
    float S = -1e30f, si = 0, sj = 0; const char* why = "none"; float other = 0; int oi = 0, oj = 0;
    while (!q.empty() && seen.size() < 4000000) {
        const C x = q.top(); q.pop();
        if (x.g > S) { S = x.g; si = x.i; sj = x.j; }
        if (S >= L.level) { why = "rim at or over the level"; break; }
        const Vector3 d = dirAt(x.i, x.j);
        float lv, lo; int lid = -1;
        const auto it = old.lakeCellMap().find(ero->flowCellOf(d));
        const bool mine = it != old.lakeCellMap().end() && it->second == L.id;
        if (!mine) {
            if (old.lakeAt(d, lv, lo, lid) && lo < RiverNetwork::kLakeMargin && lid != L.id && x.g < lv) { other = lv; why = "other lake"; oi = x.i; oj = x.j; if (lv < L.level) break; continue; }
            const RiverNetwork::Hit rh = old.nearest(d, 60.0f);
            if (rh.found && rh.dist < rh.halfWidth * 1.05f && x.g < rh.level) { if (rh.level < L.level) { other = rh.level; why = "river"; oi = x.i; oj = x.j; break; } continue; }
        }
        if ((x.g <= 0 && S > 0) || x.dry >= 125) { why = x.g <= 0 ? "sea" : "500 m of dry ground"; oi = x.i; oj = x.j; break; }
        const int ni[4] = { x.i + 1, x.i - 1, x.i, x.i }, nj[4] = { x.j, x.j, x.j + 1, x.j - 1 };
        for (int n = 0; n < 4; ++n)
            if (seen.insert(key(ni[n], nj[n])).second) {
                const float g = f.diagElevationOn(&old, dirAt(ni[n], nj[n]));
                if (g < L.level) q.push({ g, ni[n], nj[n], mine ? 0 : x.dry + 1 });
            }
    }
    const Vector3 sd = dirAt((int)si, (int)sj), od = dirAt(oi, oj);
    const RiverNetwork::Hit rh = old.nearest(sd, 1000.0f);
    printf("PROBE sill %.2f (%.0f m under the level) %.0f m from the deepest point, cells flooded %zu; out: %s %.2f at %.0f m\n", S, L.level - S, hypotf(si, sj) * step, seen.size(), why, other, hypotf((float)oi, (float)oj) * step);
    printf("PROBE at sill: elevation %.2f elevationBase %.2f bake height %.2f riverBakeGround %.2f; nearest river found %d dist %.0f halfWidth %.0f level %.2f\n",
           f.diagElevationOn(&old, sd), f.elevationBase(sd), ero->heightAt(sd, 0.0f), f.riverBakeGround(sd), (int)rh.found, rh.dist, rh.halfWidth, rh.level);
    // The line from the deepest point over the sill and on to where the water got out.
    for (int leg = 0; leg < 2; ++leg) {
        const Vector3 a = leg ? sd : c, b = leg ? od : sd;
        const float len = Vector3Distance(a, b) * R;
        const int n = std::max(1, std::min(16, (int)(len / 16.0f)));
        for (int k = 0; k <= n; ++k) {
            const Vector3 d = Vector3Normalize(Vector3Lerp(a, b, (float)k / n));
            float lv, lo; int lid = -1; const bool near = old.lakeAt(d, lv, lo, lid);
            const RiverNetwork::Hit h = old.nearest(d, 1000.0f);
            const auto it = old.lakeCellMap().find(ero->flowCellOf(d));
            printf("PROBE line %d s %.0f ground %.1f base %.1f bake %.1f mine %d lake %d %.1f river %.0f/%.0f lv %.1f\n", leg, len * k / n, f.diagElevationOn(&old, d), f.elevationBase(d), ero->heightAt(d, 0.0f),
                   (int)(it != old.lakeCellMap().end() && it->second == L.id), near ? lid : -1, near ? lv : 0.0f, h.found ? h.dist : -1.0f, h.found ? h.halfWidth : 0.0f, h.found ? h.level : 0.0f);
        }
    }
}

void Work(const PlanetField* f, Vector3 spawn) {
    const RiverNetwork* now = f->rivers();
    setenv("RAYLIBGAME_OPEN_WATER", "0", 1);
    const std::unique_ptr<RiverNetwork> old = f->diagBuildRivers();
    unsetenv("RAYLIBGAME_OPEN_WATER");
    const PlanetErosion* ero = f->diagErosion();
    const float R = f->radius;
    std::vector<Old> L(old->lakeCount());
    for (int i = 0; i < old->lakeCount(); ++i) { L[i].id = i; L[i].level = old->lakeInfo(i).level; }
    for (const auto& c : old->lakeCellMap()) L[c.second].cells.push_back(c.first);
    for (Old& o : L) {
        std::sort(o.cells.begin(), o.cells.end());
        o.after = -1e30f;
        for (int g : o.cells) {
            const Vector3 d = ero->flowDir(g);
            const float e = f->diagElevationOn(old.get(), d);
            if (e < o.bed) { o.bed = e; o.deep = d; }
            o.bakeBed = std::min(o.bakeBed, ero->heightAt(d, 0.0f));
            const auto it = now->lakeCellMap().find(g);
            if (it != now->lakeCellMap().end()) o.after = std::max(o.after, now->lakeInfo(it->second).level);
        }
        o.dropped = o.after < -1e29f;
    }
    std::vector<int> order(L.size());
    for (size_t i = 0; i < L.size(); ++i) order[i] = (int)i;
    auto fall = [&](const Old& o) { return o.level - (o.dropped ? o.bed : o.after); };
    std::sort(order.begin(), order.end(), [&](int a, int b) { return fall(L[a]) > fall(L[b]); });
    auto line = [&](const char* tag, const Old& o) {
        const RiverNetwork::LakeInfo& li = old->lakeInfo(o.id);
        printf("%s lake %d dir %.7f %.7f %.7f level %.2f after %.2f dropped %d bed(game) %.2f bed(bake) %.2f li.depth %.2f r %.0f cells %d/%d dist %.0f\n", tag, o.id, o.deep.x, o.deep.y, o.deep.z,
               o.level, o.after, (int)o.dropped, o.bed, o.bakeBed, li.depth, li.r, (int)o.cells.size(), li.cells, acosf(std::clamp(Vector3DotProduct(spawn, o.deep), -1.0f, 1.0f)) * R);
    };
    int nDrop = 0;
    for (const Old& o : L) if (o.dropped) ++nDrop;
    printf("SITE old lakes %zu, dropped %d\n", L.size(), nDrop);
    for (int k = 0; k < 6 && k < (int)order.size(); ++k) line("TOP", L[order[k]]);
    { int shown = 0; for (size_t k = 0; k < order.size() && shown < 4; ++k) { const Old& o = L[order[k]]; if (o.dropped && o.level < 1400 && o.cells.size() >= 3) { ++shown; line("DROPLOW", o); } } }
    for (int k = 0; k < 2 && k < (int)order.size(); ++k) {
        const Old& o = L[order[k]];
        line("PROBE", o);
        Sill(*f, *old, o);
        float emin = 1e30f, emax = -1e30f, bmin = 1e30f, bmax = -1e30f; int under = 0;
        for (int g : o.cells) { const Vector3 d = ero->flowDir(g); const float e = f->diagElevationOn(old.get(), d), b = ero->heightAt(d, 0.0f); emin = std::min(emin, e); emax = std::max(emax, e); bmin = std::min(bmin, b); bmax = std::max(bmax, b); if (e < o.level) ++under; }
        printf("PROBE cells %zu: game ground %.1f..%.1f (%d under the level), bake ground %.1f..%.1f\n", o.cells.size(), emin, emax, under, bmin, bmax);
    }
    // Dropped lakes to picture: of those with >= 12 cells, spread over the size order.
    std::vector<int> dr;
    for (const Old& o : L) if (o.dropped && o.cells.size() >= 2) dr.push_back(o.id);
    std::sort(dr.begin(), dr.end(), [&](int a, int b) { return L[a].cells.size() != L[b].cells.size() ? L[a].cells.size() > L[b].cells.size() : a < b; });
    for (size_t k = 0; k < 6 && !dr.empty(); ++k) {
        const Old& o = L[dr[std::min(dr.size() - 1, k * dr.size() / 6)]];
        line("DROP", o);
        printf("DROPNOW lake %d ground now %.2f water kind %d\n", o.id, f->elevation(o.deep), f->waterSourceAt(o.deep).kind);
        const float r = std::max(20.0f, sqrtf((float)o.cells.size() / PI) * 2.0f * 4.0f);
        Ring(*f, "drop", o.deep, std::min(r, old->lakeInfo(o.id).r), o.level);
    }
    // New ponds: kept now, in a region a lake held before.
    struct P { Vector3 dir; float level, r, under; int bake; };
    std::vector<P> np; std::unordered_set<uint64_t> seen;
    for (size_t i = 0; i < ero->ponds().size(); ++i) {
        const PlanetField::WaterSource ws = f->waterSourceAt(ero->ponds()[i].dir);
        if (ws.kind != 3 || !seen.insert(ws.pond).second) continue;
        float lv, lo;
        if (!(old->lakeAt(ws.pondDir, lv, lo) && lo < RiverNetwork::kLakeMargin)) continue;
        np.push_back({ ws.pondDir, ws.level, ws.pondR, ws.level - f->elevation(ws.pondDir), (int)i });
    }
    printf("SITE new ponds (in an old lake's region) %zu\n", np.size());
    { int deep5 = 0, deep20 = 0;
      for (const P& p : np) {
          if (p.under > 20) ++deep20;
          if (p.under <= 5) continue;
          ++deep5;
          float cap = 0; const bool has = now->pondCap(p.bake, cap);
          float lv = 0, lo = 0; const bool wasLake = old->lakeAt(p.dir, lv, lo);
          printf("HANG pond %d dir %.7f %.7f %.7f level %.2f r %.0f over the ground %.1f m, ground now %.2f base %.2f bake %.2f, cap %d %.2f, old lake level %.2f\n",
                 p.bake, p.dir.x, p.dir.y, p.dir.z, p.level, p.r, p.under, f->elevation(p.dir), f->elevationBase(p.dir), ero->heightAt(p.dir, 0.0f), (int)has, cap, wasLake ? lv : 0.0f);
      }
      printf("HANG new ponds with water over 5 m above the ground at the centre: %d of %zu (over 20 m: %d)\n", deep5, np.size(), deep20);
      // and the lakes kept by the pass, for scale
      int lk = 0, lkAll = 0;
      for (int i = 0; i < now->lakeCount(); ++i) { const auto& li = now->lakeInfo(i); if (li.level < 1450) continue; ++lkAll; if (li.level - f->elevation(li.dir) > 20) ++lk; }
      printf("HANG lakes left above 1450 m: %d, with over 20 m of water at their centre %d\n", lkAll, lk);
    }
    std::sort(np.begin(), np.end(), [](const P& a, const P& b) { return a.r > b.r; });
    for (size_t k = 0; k < 6 && !np.empty(); ++k) {
        const P& p = np[std::min(np.size() - 1, k * np.size() / 6)];
        printf("POND dir %.7f %.7f %.7f level %.2f r %.0f water at centre %.2f\n", p.dir.x, p.dir.y, p.dir.z, p.level, p.r, p.under);
        Ring(*f, "pond", p.dir, p.r, p.level);
    }
    // All new ponds: does the ground round them stand over the water (a hollow) or not (a slope)?
    int hollow = 0, open = 0;
    for (const P& p : np) {
        const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(p.dir, fabsf(p.dir.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        const Vector3 t2 = Vector3CrossProduct(t1, p.dir);
        int below = 0;
        for (int i = 0; i < 64; ++i) {
            const float a = 2 * PI * i / 64;
            const float g = f->elevation(Vector3Normalize(Vector3Add(p.dir, Vector3Scale(Vector3Add(Vector3Scale(t1, cosf(a)), Vector3Scale(t2, sinf(a))), 1.5f * p.r / R))));
            if (g < p.level - 0.1f) ++below;
        }
        if (below == 0) ++hollow; else { ++open; printf("POND rim open: dir %.7f %.7f %.7f level %.2f r %.0f under at 1.5r %d/64\n", p.dir.x, p.dir.y, p.dir.z, p.level, p.r, below); }
    }
    printf("SITE new ponds: ground at 1.5 r all over the water %d, some of it under %d\n", hollow, open);
    const float knee = f->maxElevationValue() - 265.0f;
    for (int pass = 0; pass < 2; ++pass) {
        const RiverNetwork* n = pass ? now : old.get();
        int kept = 0, high = 0, o5 = 0, o20 = 0, o5high = 0;
        for (int i : f->diagPondIds()) {
            Vector3 d; float lv;
            if (!f->diagPond(n, i, d, lv)) continue;
            const float over = lv - f->elevationBase(d);
            const bool h = ero->ponds()[i].level > knee;
            ++kept; high += h; o5 += over > 5; o20 += over > 20; o5high += over > 5 && h;
        }
        int lakes = n->lakeCount(), lhigh = 0, l20 = 0, l5 = 0;
        for (int i = 0; i < lakes; ++i) {
            const auto& li = n->lakeInfo(i);
            lhigh += li.level > knee;
            const float over = li.level - f->elevationBase(li.dir);
            l5 += over > 5; l20 += over > 20;
        }
        printf("SITE census pass %d knee %.0f: ponds %d (bake level over knee %d), over 5 m %d (of them high %d), over 20 m %d; lakes %d (level over knee %d), over 5 m at centre %d, over 20 m %d\n",
               pass, knee, kept, high, o5, o5high, o20, lakes, lhigh, l5, l20);
    }
    int bp = 0; for (const auto& p : ero->ponds()) bp += p.level > knee;
    printf("SITE bake ponds %zu, over knee %d\n", ero->ponds().size(), bp);
    fflush(stdout);
}

struct Site { char name[32]; Vector3 dir; float r, level, ground; };
std::vector<Site> gSites;
int gI = 0, gView = 0, gCalm = 0;
float gFrom = -1;
} // namespace

SCENARIO("diag/lake-sites") {
    s.tags = { "diag" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.timeout = 850.0;
    s.step("list", 800.0, [](ScenarioCtx& c) {
        c.waitingForWall("the lake list");
        if (!gStarted) {
            if (c.T < 1.0 || !WorldIdle()) return false;
            gStarted = true;
            const Vector3 spawn = Vector3Normalize(c.body->toLocalD(player.position).toFloat());
            const PlanetField* f = c.field;
            gTh = std::thread([f, spawn] { Work(f, spawn); gDone = true; });
        }
        if (!gDone) return false;
        gTh.join();
        return true;
    });
}

// LAKE_SITES="name x y z r level ground;..." ; each site from the air (two views), at the same eyes in any run.
SCENARIO("diag/lake-shot") {
    s.tags = { "diag" };
    s.world = ScenarioWorld::Planet;
    s.args = {}; // --sun from the command line (--day would override it)
    s.timeout = 880.0;
    s.loading = [] { gCalm = 0; };
    s.step("shots", 860.0, [](ScenarioCtx& c) {
        c.waitingForWall("the sites");
        if (gSites.empty()) {
            if (c.T < 1.0 || !WorldIdle()) return false;
            std::string all = getenv("LAKE_SITES") ? getenv("LAKE_SITES") : "";
            for (size_t a = 0; a < all.size();) {
                size_t b = all.find(';', a); if (b == std::string::npos) b = all.size();
                Site t{};
                if (sscanf(all.substr(a, b - a).c_str(), "%31s %f %f %f %f %f %f", t.name, &t.dir.x, &t.dir.y, &t.dir.z, &t.r, &t.level, &t.ground) == 7) { t.dir = Vector3Normalize(t.dir); gSites.push_back(t); }
                a = b + 1;
            }
            if (gSites.empty()) { c.fail("no LAKE_SITES"); return true; }
        }
        if (gI >= (int)gSites.size()) return true;
        const Site& t = gSites[gI];
        const float R = c.field->radius;
        const Vector3 side = Vector3Normalize(Vector3CrossProduct(t.dir, fabsf(t.dir.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        const float dist = std::clamp(2.0f * t.r, 70.0f, 320.0f);
        const float top = std::max(t.level, t.ground);
        const Vector3 at = Vector3Scale(t.dir, R + t.ground);
        // view 0: oblique; view 1: steeply from above
        const Vector3 eye = Vector3Add(Vector3Scale(t.dir, R + top + dist * (gView ? 1.5f : 0.55f)), Vector3Scale(side, dist * (gView ? 0.25f : 1.0f)));
        if (gFrom < 0) {
            player.placeAt(c.world, *c.body, c.body->toWorld(Vector3Scale(t.dir, R + top + 8.0f)));
            player.flyMode = true;
            gFrom = c.t;
        }
        c.camera(eye, at, t.dir);
        if (!WorldIdle()) gCalm = 0; else ++gCalm;
        if (c.t - gFrom < 4.0f || gCalm < 90) return false; // 90 idle frames after any loading screen
        c.shot(TextFormat("%s-v%d", t.name, gView), 100.0);
        printf("SHOT %s v%d: ground now %.2f\n", t.name, gView, c.field->elevation(t.dir));
        if (++gView == 2) { gView = 0; ++gI; }
        gFrom = -1;
        gCalm = 0;
        return false;
    });
}

// The river network's build alone, open-water pass off and on, alternated 3 times.
SCENARIO("diag/lake-time") {
    s.tags = { "diag" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.timeout = 850.0;
    s.step("build", 800.0, [](ScenarioCtx& c) {
        c.waitingForWall("the builds");
        if (!gStarted) {
            if (c.T < 1.0 || !WorldIdle()) return false;
            gStarted = true;
            const PlanetField* f = c.field;
            gTh = std::thread([f] {
                for (int rep = 1; rep <= 3; ++rep)
                    for (int ow = 0; ow < 2; ++ow) {
                        if (ow) unsetenv("RAYLIBGAME_OPEN_WATER"); else setenv("RAYLIBGAME_OPEN_WATER", "0", 1);
                        double load[1] = { 0 }; getloadavg(load, 1);
                        const auto t0 = std::chrono::steady_clock::now();
                        const std::unique_ptr<RiverNetwork> n = f->diagBuildRivers();
                        printf("BUILDT rep %d openwater %d s %.2f load %.1f\n", rep, ow, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(), load[0]);
                        fflush(stdout);
                    }
                gDone = true;
            });
        }
        if (!gDone) return false;
        gTh.join();
        return true;
    });
}
