// world/surface-consistency (#2522, step 0 of #2516's surface model plan): measures how the rivers, falls, confluences and
// lakes sit on the ground, so every later step has numbers to beat. No terrain change and no budgets beyond "something was
// measured": the values are the baseline. Field queries only (no chunks).
//  - Falls (#641 review step 0): cross-sections at +3, +10, +30 and +80 m past each lip, sampled every 1 m out to 80 m from
//    the centre line: the floor width (ground within 1.5 m of the water below the fall), the walls' mean slope, how straight
//    they are ("V-ness": the share of wall samples within 0.5 m of the straight line from the floor's edge to where the wall
//    reaches 80% of the drop) and the pool depth (the river's level at the section minus its lowest ground). The lip line:
//    across the valley, the share of the valley floor (ground 2 m upstream within 2 m of the top) where the ground drops by
//    more than half the fall within 2 m either side of the lip (a cliff line straight across, the box notch's real fault).
//  - Confluences: links ending at the same node; the spread of their downstream levels there (a step a tributary falls).
//  - Lakes: on a 10 m grid over each lake near the start, ground above the level inside the basin's cells (a dry floor) and
//    ground under the level by more than 0.5 m within 30 m past the water region's edge (a drowned shore: the water ends on
//    a straight edge there).
//  - A hash of every link's levels (0.01 m), for host/client and baked/unbaked comparisons (#2523).
//  - Perched river points by cause (#2522): ground low before the water, another link's lower valley, or unexplained.
//  - Ponds (#2522): what becomes of the bake's ponds, by reject reason (PlanetField::pondCensus).
//  - Cliffs (#2522): the share of bake-steep cells on resistant rock whose ground really has a face (a rise of 4 m or more within 2 m along the bake's gradient).
#include "scenario.h"
#include "rivers.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <string>
#include <tuple>
#include <vector>

namespace {
constexpr float kReach = 6000.0f;  // m from the start
constexpr float kHalfSpan = 80.0f; // m either side of a fall's centre line

struct Section { float floorW = 0.0f, slope = 0.0f, vness = 0.0f, pool = 0.0f; bool ok = false; };

// One cross-section: ground every 1 m from -kHalfSpan to +kHalfSpan; w = the water below the fall, drop the fall's height.
Section Measure(const std::vector<float>& g, float w, float drop) {
    Section s;
    const int c = (int)g.size() / 2;
    if (g[c] > w + 1.5f) return s; // the centre isn't on the floor: no section
    int lo = c, hi = c;
    while (lo > 0 && g[lo - 1] <= w + 1.5f) --lo;
    while (hi + 1 < (int)g.size() && g[hi + 1] <= w + 1.5f) ++hi;
    s.floorW = (float)(hi - lo + 1);
    s.pool = w - *std::min_element(g.begin() + lo, g.begin() + hi + 1);
    const float top = w + 0.8f * drop;
    int wallN = 0, straight = 0;
    float slopeSum = 0.0f;
    int walls = 0;
    for (int dir : { -1, 1 }) {
        const int e = dir < 0 ? lo : hi; // the floor's edge
        int t = e;
        while (t + dir >= 0 && t + dir < (int)g.size() && g[t] < top) t += dir;
        if (g[t] < top || t == e) continue; // the wall never reaches 80% of the drop within the span
        const float run = (float)std::abs(t - e), rise = g[t] - g[e];
        slopeSum += rise / run;
        ++walls;
        for (int i = e + dir; i != t; i += dir) {
            const float line = g[e] + rise * (float)std::abs(i - e) / run;
            ++wallN;
            if (fabsf(g[i] - line) <= 0.5f) ++straight;
        }
    }
    s.slope = walls ? slopeSum / walls : 0.0f;
    s.vness = wallN ? (float)straight / wallN : 0.0f;
    s.ok = true;
    return s;
}

float Median(std::vector<float> v) {
    if (v.empty()) return 0.0f;
    std::nth_element(v.begin(), v.begin() + v.size() / 2, v.end());
    return v[v.size() / 2];
}
} // namespace

SCENARIO("world/surface-consistency") {
    s.tags = { "world", "water", "terrain" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 300.0;
    s.record = false;
    s.step("an idle world", 120.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        return c.T > 1.0 && WorldIdle();
    });
    s.step("falls, confluences and lakes near the start", 150.0, [](ScenarioCtx& c) {
        const RiverNetwork* net = c.field->rivers();
        if (!c.check("a river network", net != nullptr)) return true;
        const Vector3 home = c.spawnDirLocal();
        const float R = c.field->radius, cosReach = cosf(kReach / R);
        auto ground = [&](Vector3 d) { return c.field->elevation(d, 0.0f); };
        auto at = [&](Vector3 base, Vector3 along, float a, Vector3 side, float b) {
            return Vector3Normalize(Vector3Add(base, Vector3Add(Vector3Scale(along, a / R), Vector3Scale(side, b / R))));
        };

        // Falls.
        const float kAt[4] = { 3.0f, 10.0f, 30.0f, 80.0f };
        std::vector<float> floorW[4], slope[4], vness[4], pool[4], lipShare, floorCv, slopeCv, poolDepth;
        int pools = 0;
        long poolSamples = 0, poolDry = 0;
        int falls = 0;
        bool printed = false;
        for (const RiverNetwork::Fall& f : net->waterfalls()) {
            if (Vector3DotProduct(f.lip, home) < cosReach) continue;
            ++falls;
            const Vector3 side = Vector3Normalize(Vector3CrossProduct(f.lip, f.down));
            const float w = f.top - f.drop;
            std::string text;
            for (int k = 0; k < 4; ++k) {
                std::vector<float> g;
                for (float o = -kHalfSpan; o <= kHalfSpan; o += 1.0f) g.push_back(ground(at(f.lip, f.down, kAt[k], side, o)));
                // The water here: the river keeps falling past the pool, so each section is read against its own level.
                const RiverNetwork::Hit h = net->nearest(at(f.lip, f.down, kAt[k], side, 0.0f), 60.0f);
                const Section sc = Measure(g, h.found ? std::min(w, h.level) : w, f.drop);
                if (sc.ok) {
                    floorW[k].push_back(sc.floorW);
                    slope[k].push_back(sc.slope);
                    vness[k].push_back(sc.vness);
                    pool[k].push_back(sc.pool);
                }
                if (!printed && f.drop >= 10.0f) {
                    text += TextFormat("  +%.0f m:", kAt[k]);
                    for (int i = 0; i < (int)g.size(); i += 8) text += TextFormat(" %.1f", g[i] - w);
                    text += "\n";
                }
            }
            if (!printed && f.drop >= 10.0f) {
                printed = true;
                c.note(TextFormat("a %.1f m fall (lat %.4f lon %.4f, half width %.1f m): ground over the water below it, -80..+80 m every 8 m:\n%s",
                                  f.drop, asinf(f.lip.y) * RAD2DEG, atan2f(f.lip.z, f.lip.x) * RAD2DEG, f.halfWidth, text.c_str()));
            }
            int inValley = 0, cliff = 0;
            for (float o = -kHalfSpan; o <= kHalfSpan; o += 1.0f) {
                const float up = ground(at(f.lip, f.down, -2.0f, side, o));
                if (up > f.top + 2.0f) continue; // a valley side, not the floor the river crosses
                ++inValley;
                if (up - ground(at(f.lip, f.down, 2.0f, side, o)) > 0.5f * f.drop) ++cliff;
            }
            if (inValley) lipShare.push_back((float)cliff / inValley);
            // #641 ("the rock decides", user 2026-11-29): below a fall the floor and walls change along the river, not one
            // fixed cross-section. Sections every 5 m from +5 to +60 m: the spread (coefficient of variation) of the floor
            // width and of the wall slope down this fall's reach.
            std::vector<float> fw, ws;
            for (float a = 5.0f; a <= 60.0f; a += 5.0f) {
                std::vector<float> g;
                for (float o = -kHalfSpan; o <= kHalfSpan; o += 1.0f) g.push_back(ground(at(f.lip, f.down, a, side, o)));
                const RiverNetwork::Hit h = net->nearest(at(f.lip, f.down, a, side, 0.0f), 60.0f);
                const Section sc = Measure(g, h.found ? std::min(w, h.level) : w, f.drop);
                if (!sc.ok) continue;
                fw.push_back(sc.floorW);
                if (sc.slope > 0.0f) ws.push_back(sc.slope);
            }
            auto cv = [](const std::vector<float>& v) {
                if (v.size() < 4) return -1.0f;
                float m = 0.0f, q = 0.0f;
                for (float x : v) m += x;
                m /= (float)v.size();
                for (float x : v) q += (x - m) * (x - m);
                return m > 0.0f ? sqrtf(q / (float)v.size()) / m : -1.0f;
            };
            if (const float k = cv(fw); k >= 0.0f) floorCv.push_back(k);
            if (const float k = cv(ws); k >= 0.0f) slopeCv.push_back(k);
            // #641 plunge pools: inside 0.9 x the rim past the lip, every 2 m, the river's water must cover the ground (dry
            // ground beside a ribbon of water is the fault Water warned of), and the deepest point is the pool's depth.
            if (f.poolRadius > 0.0f) {
                ++pools;
                float deepest = 0.0f;
                const float cAlong = 0.6f * f.poolRadius;
                for (float x = -f.poolRadius; x <= f.poolRadius; x += 2.0f)
                    for (float y = -f.poolRadius; y <= f.poolRadius; y += 2.0f) {
                        if (x * x + y * y > 0.81f * f.poolRadius * f.poolRadius || cAlong + x < 1.0f) continue;
                        const Vector3 q = at(f.lip, f.down, cAlong + x, side, y);
                        const RiverNetwork::Hit h = net->nearest(q, 60.0f);
                        const float gq = ground(q);
                        ++poolSamples;
                        if (!h.found || h.dist >= h.halfWidth || gq > h.level) ++poolDry;
                        else deepest = std::max(deepest, h.level - gq);
                    }
                poolDepth.push_back(deepest);
            }
        }
        c.note(TextFormat("%d falls within %.0f m", falls, kReach));
        c.metric("falls measured", falls, "falls");
        for (int k = 0; k < 4; ++k) {
            const int d = (int)kAt[k];
            c.note(TextFormat("+%d m past the lip: %d sections; median floor %.1f m, wall slope %.2f m/m, V-ness %.2f, pool %.1f m",
                              d, (int)floorW[k].size(), Median(floorW[k]), Median(slope[k]), Median(vness[k]), Median(pool[k])));
            c.metric(TextFormat("fall floor width at +%d m (median)", d), Median(floorW[k]), "m");
            c.metric(TextFormat("fall wall slope at +%d m (median)", d), Median(slope[k]), "m/m");
            c.metric(TextFormat("fall wall V-ness at +%d m (median)", d), Median(vness[k]), "");
            c.metric(TextFormat("fall pool depth at +%d m (median)", d), Median(pool[k]), "m");
        }
        c.metric("valley floor cut as a straight cliff at the lip (median share)", Median(lipShare), "");
        c.note(TextFormat("+5..+60 m below the lips: %d falls with floor and %d with wall spreads; median CV floor %.2f, wall slope %.2f",
                          (int)floorCv.size(), (int)slopeCv.size(), Median(floorCv), Median(slopeCv)));
        c.metric("fall floor width spread along the river (median CV, +5..+60 m)", Median(floorCv), "");
        c.metric("fall wall slope spread along the river (median CV, +5..+60 m)", Median(slopeCv), "");
        c.note(TextFormat("plunge pools: %d, %ld samples inside, %ld dry or uncovered; median deepest %.1f m", pools, poolSamples, poolDry, Median(poolDepth)));
        c.metric("plunge pools near the start", pools, "pools");
        c.metric("plunge pool samples dry or uncovered", poolSamples ? 100.0 * poolDry / poolSamples : 0.0, "%");
        c.metric("plunge pool depth (median)", Median(poolDepth), "m");
        // With pools on (RAYLIBGAME_FALL_POOL), the water covers their floor: under 5% dry (GUESS: the rim's last 10% and
        // ground the gorge walls hold up between the samples).
        if (pools > 0) c.check("plunge pools hold water", poolSamples > 0 && poolDry * 20 < poolSamples);

        // Confluences: links meeting at a node (their downstream ends within 1 m), and a hash of every link's levels.
        std::map<std::tuple<long, long, long>, std::vector<float>> ends;
        uint64_t hash = 1469598103934665603ull;
        int links = 0;
        net->forEachLink([&](const RiverNetwork::Link& l) {
            ++links;
            for (float v : { l.la, l.lb }) { hash ^= (uint64_t)(int64_t)lroundf(v * 100.0f); hash *= 1099511628211ull; }
            if (l.inLake || Vector3DotProduct(Vector3Normalize(l.b), home) < cosReach) return;
            ends[{ lroundf(l.b.x / 5.0f), lroundf(l.b.y / 5.0f), lroundf(l.b.z / 5.0f) }].push_back(l.lb); // 5 m: one node
        });
        int confluences = 0, stepped = 0;
        float worstStep = 0.0f;
        for (const auto& [k, lv] : ends) {
            if (lv.size() < 2) continue;
            ++confluences;
            const float step = *std::max_element(lv.begin(), lv.end()) - *std::min_element(lv.begin(), lv.end());
            if (step > 0.5f) ++stepped;
            worstStep = std::max(worstStep, step);
        }
        c.note(TextFormat("%d links, level hash %016llx; %d confluences near the start, %d with a level step over 0.5 m, worst %.1f m",
                          links, (unsigned long long)hash, confluences, stepped, worstStep));
        c.metric("confluences with a level step over 0.5 m", stepped, "confluences");
        c.metric("worst confluence level step", worstStep, "m");
        c.metric("confluences near the start", confluences, "confluences");

        // Lakes near the start: dry floor and drowned shore on a 10 m grid.
        long lakeSamples = 0, dryFloor = 0, drowned = 0;
        int lakesSeen = 0;
        long lakeCellSum = 0; // #2526 A/B: cells summed over the lakes below
        float levelSum = 0.0f, levelMax = 0.0f; // the same lakes' water levels (m)
        std::vector<int> seen;
        for (float a = -kReach; a <= kReach; a += 200.0f) {
            for (float b = -kReach; b <= kReach; b += 200.0f) {
                const Vector3 e1 = Vector3Normalize(Vector3CrossProduct(home, fabsf(home.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
                const Vector3 d = at(home, e1, a, Vector3CrossProduct(home, e1), b);
                float lv, out; int id;
                if (!net->lakeAt(d, lv, out, id) || std::find(seen.begin(), seen.end(), id) != seen.end()) continue;
                seen.push_back(id);
                ++lakesSeen;
                const RiverNetwork::LakeInfo& L = net->lakeInfo(id);
                lakeCellSum += L.cells;
                levelSum += L.level;
                levelMax = std::max(levelMax, L.level);
                const Vector3 u = Vector3Normalize(Vector3CrossProduct(L.dir, fabsf(L.dir.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
                const Vector3 v = Vector3CrossProduct(L.dir, u);
                const float span = L.r + RiverNetwork::kLakeMargin;
                for (float x = -span; x <= span; x += 10.0f)
                    for (float y = -span; y <= span; y += 10.0f) {
                        const Vector3 q = at(L.dir, u, x, v, y);
                        float ql, qo; int qid;
                        const bool near = net->lakeAt(q, ql, qo, qid) && qid == id;
                        const float gq = ground(q);
                        ++lakeSamples;
                        if (near && qo <= 0.0f && gq > L.level + 0.5f) ++dryFloor;
                        // Just past the water region's edge (lakeAt reports out to 2 x the margin): ground under the level
                        // there ends the water on a straight edge; farther out it is another valley or below the outlet.
                        if (near && qo >= RiverNetwork::kLakeMargin && qo < RiverNetwork::kLakeMargin + 30.0f && gq < L.level - 0.5f) ++drowned;
                    }
            }
        }
        c.note(TextFormat("%d lakes within %.0f m: %ld samples, %ld dry floor (ground over the level inside its cells), %ld drowned shore (ground under the level, no water)",
                          lakesSeen, kReach, lakeSamples, dryFloor, drowned));
        c.metric("lake dry-floor samples", (double)dryFloor, "samples");
        c.metric("lake drowned-shore samples", (double)drowned, "samples");
        // #2526 A/B (RAYLIBGAME_LAKE_SPILL): the spill rule lowers levels (rim vs highest fill) but not the cell set,
        // so the cell sum must be equal across sides and the mean/max levels lower with the rule on.
        c.metric("lakes within 6 km of the start", (double)lakesSeen, "lakes");
        c.metric("lake cells within 6 km of the start", (double)lakeCellSum, "cells");
        c.metric("mean lake level within 6 km of the start", lakesSeen ? (double)(levelSum / lakesSeen) : 0.0, "m");
        c.metric("max lake level within 6 km of the start", (double)levelMax, "m");
        // Perched river points by cause (#2522, for step 3 #2524): water/river-on-ground's walk (every 10 m of centre line, the
        // bed over 3 m above the ground), each point filed under the first cause that holds: the ground before any water
        // shaping (relief faded as by a river) already lies that far under the bed (the level was set too high); another
        // link's valley or channel floor reaches there from lower water; else unexplained. Also how many lie within 40 m of
        // a fall's lip.
        long riverPts = 0, perched = 0, perchedBase = 0, perchedOther = 0, perchedNearFall = 0;
        long perchedDownCap = 0, perchedDownSide = 0, perchedUp = 0, perchedRiverCap = 0, perchedRiverSide = 0;
        std::vector<Vector3> lips;
        for (const RiverNetwork::Fall& f : net->waterfalls())
            if (Vector3DotProduct(f.lip, home) >= cosReach) lips.push_back(f.lip);
        net->forEachCentrePoint(10.0f, [&](Vector3 d, float level, float depth) {
            if (Vector3DotProduct(d, home) < cosReach) return;
            float lv, lo;
            if (net->lakeAt(d, lv, lo) && lo < RiverNetwork::kLakeMargin) return; // a lake's water
            ++riverPts;
            const float bed = level - depth;
            if (bed - ground(d) <= 3.0f) return;
            ++perched;
            for (const Vector3& lip : lips)
                if (Vector3Distance(d, lip) * R < 40.0f) { ++perchedNearFall; break; }
            if (bed - c.field->riverBankHeight(d) > 3.0f) { ++perchedBase; return; }
            // The lowest valley floor reaching here, and whose it is (#2524): the point's own link is the nearest one it
            // lies along; a link down its own river (64 links at most), up it, or another river's; reaching round its end
            // (a cap) or from its side.
            struct Near { int piece; float dist, level, t; };
            std::vector<Near> near;
            net->forEachPieceNearId(d, 175.0f, [&](int i, float dist, float plv, float t) { near.push_back({ i, dist, plv, t }); });
            int own = -1, low = -1;
            for (int i = 0; i < (int)near.size(); ++i) {
                if (near[i].t > 0.0f && near[i].t < 1.0f && (own < 0 || near[i].dist < near[own].dist)) own = i;
                if (near[i].level < bed - 3.0f && (low < 0 || near[i].level < near[low].level)) low = i;
            }
            if (low < 0 || own < 0) return;
            ++perchedOther;
            auto drainsTo = [&](int from, int to) {
                for (int k = net->downstreamPiece(from), j = 0; k >= 0 && j < 64; k = net->downstreamPiece(k), ++j)
                    if (k == to) return true;
                return false;
            };
            const bool cap = near[low].t <= 0.0f || near[low].t >= 1.0f;
            if (drainsTo(near[own].piece, near[low].piece)) ++(cap ? perchedDownCap : perchedDownSide);
            else if (drainsTo(near[low].piece, near[own].piece)) ++perchedUp;
            else ++(cap ? perchedRiverCap : perchedRiverSide);
        });
        c.note(TextFormat("perched points under a lower valley, by the lowest link reaching them: %ld a link down the same river round its start, %ld one from its side; %ld a link upstream; %ld another river round an end, %ld from its side",
                          perchedDownCap, perchedDownSide, perchedUp, perchedRiverCap, perchedRiverSide));
        c.metric("perched under a link down the same river, round its start", (double)perchedDownCap, "points");
        c.metric("perched under a link down the same river, from its side", (double)perchedDownSide, "points");
        c.metric("perched under a link upstream", (double)perchedUp, "points");
        c.metric("perched under another river, round an end", (double)perchedRiverCap, "points");
        c.metric("perched under another river, from its side", (double)perchedRiverSide, "points");
        c.note(TextFormat("perched river points: %ld of %ld (bed over 3 m above the ground): %ld on ground already that low before the water, %ld under another link's lower valley, %ld unexplained; %ld within 40 m of a fall's lip",
                          perched, riverPts, perchedBase, perchedOther, perched - perchedBase - perchedOther, perchedNearFall));
        c.metric("perched river points: ground low before the water", (double)perchedBase, "points");
        c.metric("perched river points: under another link's lower valley", (double)perchedOther, "points");
        c.metric("perched river points: unexplained", (double)(perched - perchedBase - perchedOther), "points");
        c.metric("perched river points within 40 m of a fall's lip", (double)perchedNearFall, "points");
        // Open river edges (#2524): the river's water is drawn to 1.05 half widths from its line; where the ground just
        // past that (1 m) lies under the level, the water ends in the air as a wall. Each side of every centre point; also
        // the ground 6 m past the edge (the valley floor: how far over the water it stands, and how rough it is).
        long edges = 0, openEdges = 0, openDeep = 0, openBase = 0, openDown = 0, openOther = 0, edgeWet = 0, openStep = 0, openShallow = 0;
        double floorSum = 0.0, floorSq = 0.0;
        net->forEachCentrePoint(10.0f, [&](Vector3 d, float, float) {
            if (Vector3DotProduct(d, home) < cosReach) return;
            float lv, lo;
            if (net->lakeAt(d, lv, lo) && lo < RiverNetwork::kLakeMargin) return;
            const RiverNetwork::Hit rh = net->nearest(d, 20.0f);
            if (!rh.found || rh.dist > 1.0f) return;
            const Vector3 side = Vector3Normalize(Vector3CrossProduct(d, rh.down));
            for (float sgn : { -1.0f, 1.0f }) {
                const float edge = 1.05f * rh.halfWidth;
                const Vector3 e = Vector3Normalize(Vector3Add(d, Vector3Scale(side, sgn * (edge + 1.0f) / R)));
                const float under = rh.level - ground(e);
                ++edges;
                // Water of another link (a bend's inside, a joint, a confluence) at that point: at the level or over it the
                // edge is not open (water meets water); lower, the water steps down there (counted on its own).
                const RiverNetwork::Hit eh = net->nearest(e, 20.0f);
                const bool wet = eh.found && eh.dist < 1.05f * eh.halfWidth;
                if (under > 0.2f && wet) { ++(eh.level > rh.level - 0.2f ? edgeWet : openStep); }
                else if (under > 0.2f) {
                    ++openEdges;
                    if (under <= 3.0f) ++openShallow; // the gaps a low bank closes (RiverNetwork::freeboard); deeper: the level's fault
                    // Why: the ground before any water shaping is already that low; else a lower link's valley or channel
                    // reaches there (the lowest one: down the same river, or not); else unexplained.
                    int low = -1; float lowLv = rh.level - 0.2f;
                    net->forEachPieceNearId(e, 175.0f, [&](int i, float, float plv, float) { if (plv < lowLv) { lowLv = plv; low = i; } });
                    bool down = false;
                    for (int k = net->downstreamPiece(rh.piece), j = 0; k >= 0 && j < 64 && !down; k = net->downstreamPiece(k), ++j) down = k == low;
                    if (rh.level - c.field->riverBankHeight(e) > 0.2f) ++openBase;
                    else if (low >= 0) ++(down ? openDown : openOther);
                }
                if (under > 1.0f && !wet) ++openDeep;
                const float over = ground(Vector3Normalize(Vector3Add(d, Vector3Scale(side, sgn * (edge + 6.0f) / R)))) - rh.level;
                floorSum += over; floorSq += (double)over * over;
            }
        });
        const double floorMean = edges ? floorSum / edges : 0.0;
        c.note(TextFormat("river edges: %ld sides, %ld open (ground 1 m past the water over 0.2 m under the level), %ld over 1 m under; the ground 6 m past the edge stands %.2f m over the level on average (spread %.2f m)",
                          edges, openEdges, openDeep, floorMean, edges ? sqrt(std::max(0.0, floorSq / edges - floorMean * floorMean)) : 0.0));
        c.metric("open river edges (ground past the water over 0.2 m under the level)", (double)openEdges, "sides");
        c.metric("open river edges over 1 m under the level", (double)openDeep, "sides");
        c.metric("open river edges at most 3 m under the level", (double)openShallow, "sides");
        // Near seed 42's start: 4.9% of the sides without the bank (RAYLIBGAME_RIVER_FREEBOARD=0), 0.71% with it (what is left
        // lay deeper before the bank, which fades out from 3 to 5 m). GUESS: 2%.
        c.check("under 2% of river sides open with the ground at most 3 m under the level", edges > 0 && openShallow * 50 < edges);
        c.note(TextFormat("open river edges by cause: %ld on ground that low before the water, %ld under a link down the same river, %ld under another link, %ld unexplained",
                          openBase, openDown, openOther, openEdges - openBase - openDown - openOther));
        c.metric("open river edges: ground low before the water", (double)openBase, "sides");
        c.metric("open river edges: under a link down the same river", (double)openDown, "sides");
        c.metric("open river edges: under another link", (double)openOther, "sides");
        c.note(TextFormat("river edges in another link's water: %ld at the level or over it (not open), %ld in lower water (a step in the water)", edgeWet, openStep));
        c.metric("river edges where the water steps down into a lower link's", (double)openStep, "sides");
        c.metric("river sides sampled", (double)edges, "sides", false);

        const PlanetField::PondCensus pc = c.field->pondCensus(home, kReach);
        c.note(TextFormat("ponds: %d in the bake, %d kept (%d within %.0f m); rejected: %d shadowed (same 260 m cell), %d in a lake's water, %d on a lake's bank, %d by a river, %d level too low, %d bowl depth; %d hollows show water; shore: %d dry inside, %d open bank, %d samples",
                          pc.bake, pc.kept, pc.within, kReach, pc.shadowed, pc.inLake, pc.lakeBank, pc.river, pc.low, pc.depth, pc.wet, pc.dryInside, pc.openBank, pc.shoreSamples));
        c.metric("bake ponds", pc.bake, "ponds");
        c.metric("ponds kept", pc.kept, "ponds", false);
        c.metric("pond rejects: shadowed", pc.shadowed, "ponds");
        c.metric("pond rejects: in a lake's water", pc.inLake, "ponds");
        c.metric("pond rejects: on a lake's bank", pc.lakeBank, "ponds");
        c.metric("pond rejects: by a river", pc.river, "ponds");
        c.metric("pond rejects: level too low", pc.low, "ponds");
        c.metric("pond rejects: bowl depth", pc.depth, "ponds");
        c.metric("pond shore: dry inside", pc.dryInside, "samples");
        c.metric("pond shore: open bank", pc.openBank, "samples");
        c.metric("pond bank over the bake ground, most", pc.maxBank, "m");
        c.metric("pond shore samples", pc.shoreSamples, "samples", false);
        c.metric("pond rejects (share of the bake's ponds)", pc.bake ? 100.0f * (pc.bake - pc.kept) / pc.bake : 0.0f, "%");

        long cells = 0, steep = 0, steepHard = 0, faced = 0;
        std::vector<float> rises;
        float gs[61];
        const Vector3 e1 = Vector3Normalize(Vector3CrossProduct(home, fabsf(home.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        const Vector3 e2 = Vector3CrossProduct(home, e1);
        for (float a = -kReach; a <= kReach; a += 100.0f) {
            for (float b = -kReach; b <= kReach; b += 100.0f) {
                const Vector3 d = at(home, e1, a, e2, b);
                const Vector3 g = c.field->uphillAt(d);
                const float gl = Vector3Length(g);
                ++cells;
                if (gl < 0.6f) continue;
                const float h = c.field->elevation(d, 0.0f);
                if (h < 2.0f) continue;
                ++steep;
                if (c.field->rockTypeAt(Vector3Scale(d, R + h)) == RockType::Soft) continue;
                ++steepHard;
                const Vector3 u = Vector3Normalize(Vector3Subtract(g, d * Vector3DotProduct(g, d)));
                for (int o = -30; o <= 30; o += 1) {
                    gs[o + 30] = c.field->elevation(Vector3Normalize(Vector3Add(d, Vector3Scale(u, (float)o / R))), 0.0f);
                }
                float maxRise = -1.0f;
                for (int i = 0; i <= 58; ++i) {
                    const float rise = gs[i + 2] - gs[i];
                    if (rise > maxRise) maxRise = rise;
                }
                rises.push_back(maxRise);
                if (maxRise >= 4.0f) ++faced;
            }
        }
        c.note(TextFormat("cliffs: %ld cells of 100 m within %.0f m, %ld bake-steep (gradient >= 0.6), %ld of those on resistant rock, %ld with a face (4 m rise in 2 m); median steepest 2 m rise %.1f m",
                          cells, kReach, steep, steepHard, faced, Median(rises)));
        c.metric("bake-steep cells on resistant rock", steepHard, "cells", false);
        c.metric("bake-steep resistant cells with a face (share)", steepHard ? 100.0f * faced / steepHard : 0.0f, "%", false);
        c.metric("steepest 2 m rise on bake-steep resistant cells (median)", Median(rises), "m", false);
        c.check("falls measured near the start", falls > 0);
        c.check("links in the network", links > 0);
        return true;
    });
}
