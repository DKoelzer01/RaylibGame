// world/surface-views (#2522, step 0 of #2516's surface model plan): the fixed capture set every surface step is judged on:
// three falls, two confluences, two steep joints, two gullied streams, a lake shore, three ponds, a cliff and a valley wall
// near the start (seed 42), each from a
// fixed camera rule. No checks beyond "the sites exist"; the pictures are for a person (run with
// RAYLIBGAME_SLIDE_SHOTS=<folder> for one PNG a view). Full tier only on the runner (slow without a GPU).
#include "scenario.h"
#include "rivers.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <map>
#include <string>
#include <tuple>
#include <vector>

namespace {
constexpr float kReach = 6000.0f;
struct View { std::string name; Vector3 eye, target, up; };
struct State { std::vector<View> views; } S;
}

SCENARIO("world/surface-views") {
    s.tags = { "world", "water", "terrain" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_WEATHER_FORCE", "0" } }; // clear: rain and fog hid the subjects
    s.timeout = 900.0;

    s.step("settle", 120.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); return c.T > 1.0 && WorldIdle(); });
    s.step("pick the sites", 60.0, [](ScenarioCtx& c) {
        const double R = c.field->radius;
        const Vector3 home = c.spawnDirLocal();
        const float cosReach = cosf(kReach / R);
        const RiverNetwork* net = c.field->rivers();
        if (!c.check("a river network", net != nullptr)) return true;
        S.views.clear(); // (a second run in one process starts over)

        auto ground = [&](Vector3 d) { return c.field->elevation(d, 0.0f); };
        auto at = [&](Vector3 base, Vector3 along, double a, Vector3 side, double b) {
            return Vector3Normalize(base + along * (a / R) + side * (b / R));
        };
        auto P = [&](Vector3 d, double h) { return Vector3Scale(d, R + h); };
        auto add = [&](const std::string& name, Vector3 eyeDir, double eyeH, Vector3 tgtDir, double tgtH) {
            eyeH = std::max(eyeH, (double)(ground(eyeDir) + 3.0f)); // never inside the ground, #1428
            S.views.push_back({ name, P(eyeDir, eyeH), P(tgtDir, tgtH), eyeDir });
        };

        // FALLS
        const std::vector<RiverNetwork::Fall> allFalls = net->waterfalls(); // (kept: falls points into it)
        std::vector<const RiverNetwork::Fall*> falls;
        for (const auto& f : allFalls) {
            if (Vector3DotProduct(f.lip, home) >= cosReach) {
                falls.push_back(&f);
            }
        }
        std::stable_sort(falls.begin(), falls.end(), [](const RiverNetwork::Fall* a, const RiverNetwork::Fall* b) {
            return a->drop > b->drop;
        });

        for (int i = 0; i < 3 && (size_t)i < falls.size(); ++i) {
            const auto& f = *falls[i];
            const Vector3 side = Vector3Normalize(Vector3CrossProduct(f.lip, f.down));
            const double dist = std::clamp(4.0f * f.drop, 40.0f, 90.0f);
            const Vector3 eyeDir = at(f.lip, f.down, dist, side, 0);
            const double eyeH = (f.top - f.drop) + 0.3f * dist + 2.0f;
            const Vector3 tgtDir = f.lip;
            const double tgtH = f.top - 0.5f * f.drop;
            add("fall-" + std::to_string(i), eyeDir, eyeH, tgtDir, tgtH);
            const double lat = asinf(f.lip.y) * RAD2DEG;
            const double lon = atan2f(f.lip.z, f.lip.x) * RAD2DEG;
            c.note("fall-" + std::to_string(i) + ": drop " + std::to_string(f.drop) + " m, half width " + std::to_string(f.halfWidth) + " m, pool radius " + std::to_string(f.poolRadius) + " m, lat " + std::to_string(lat) + " lon " + std::to_string(lon));
        }

        // PONDS
        std::vector<Vector3> ponds = c.field->bakePondsByDistance(home);
        int kept = 0;
        for (const auto& d : ponds) {
            if (ground(d) < c.field->waterElevation(d, 0.0f) - 0.1f) {
                const Vector3 sd = Vector3Normalize(Vector3CrossProduct(d, fabsf(d.y) < 0.9f ? Vector3{0,1,0} : Vector3{1,0,0}));
                const Vector3 eyeDir = at(d, sd, 60.0f, sd, 0.0f);
                const double eyeH = ground(d) + 70.0f;
                const Vector3 tgtDir = d;
                const double tgtH = ground(d);
                add("pond-" + std::to_string(kept), eyeDir, eyeH, tgtDir, tgtH);
                ++kept;
                if (kept == 3) break;
            }
        }

        // CONFLUENCES: the two widest nodes where links meet (their downstream ends within 5 m), from above and downstream.
        struct Node { float w = 0.0f; int n = 0; RiverNetwork::Link l{}; };
        std::map<std::tuple<long, long, long>, Node> ends;
        RiverNetwork::Link widest{}; // the link (4 m wide or more) under the highest valley side 60 m out: the valley wall
        float widestW = 0.0f, wallRise = 0.0f, wallSide = 1.0f;
        net->forEachLink([&](const RiverNetwork::Link& l) {
            if (l.inLake || Vector3DotProduct(Vector3Normalize(l.b), home) < cosReach) return;
            Node& nd = ends[{ lroundf(l.b.x / 5.0f), lroundf(l.b.y / 5.0f), lroundf(l.b.z / 5.0f) }];
            nd.w += l.wb; ++nd.n; nd.l = l;
            if (l.wb >= 4.0f) {
                const Vector3 m = Vector3Normalize(Vector3Add(l.a, l.b)), sd = Vector3Normalize(Vector3CrossProduct(m, Vector3Subtract(l.b, l.a)));
                for (float sgn : { -1.0f, 1.0f }) {
                    const float rise = ground(at(m, sd, 60.0 * sgn, sd, 0.0)) - 0.5f * (l.la + l.lb);
                    if (rise > wallRise && rise <= 45.0f) { wallRise = rise; wallSide = sgn; widestW = l.wb; widest = l; } // (higher sides fill the frame with one slope)
                }
            }
        });
        std::vector<Node> joins;
        for (const auto& [key, nd] : ends) if (nd.n >= 2) joins.push_back(nd);
        std::stable_sort(joins.begin(), joins.end(), [](const Node& a, const Node& b) { return a.w > b.w; });
        for (int i = 0; i < 2 && (size_t)i < joins.size(); ++i) {
            const RiverNetwork::Link& l = joins[i].l;
            const Vector3 d = Vector3Normalize(l.b), dn = Vector3Normalize(Vector3Subtract(l.b, l.a));
            const Vector3 sd = Vector3Normalize(Vector3CrossProduct(d, dn));
            add("confluence-" + std::to_string(i), at(d, dn, 50.0, sd, 20.0), l.lb + 35.0, d, l.lb);
        }

        // STEEP JOINTS (#2524): where a link ends far steeper than the next link down its river starts (the two biggest
        // differences in fall per metre), from 40 m beside the joint, 15 m upstream of it and 20 m up. The gentler link's
        // valley went on round its start there, under the steep one's water.
        struct Joint { float diff; RiverNetwork::Link l; };
        std::vector<RiverNetwork::Link> links;
        std::map<std::tuple<long, long, long>, float> startSlope; // a link's start -> its fall per metre
        auto keyOf = [](Vector3 p) { return std::tuple<long, long, long>{ lroundf(p.x / 5.0f), lroundf(p.y / 5.0f), lroundf(p.z / 5.0f) }; };
        auto slopeOf = [](const RiverNetwork::Link& l) { return (l.la - l.lb) / std::max(1.0f, Vector3Distance(l.a, l.b)); };
        net->forEachLink([&](const RiverNetwork::Link& l) {
            if (l.inLake || Vector3DotProduct(Vector3Normalize(l.b), home) < cosReach) return;
            links.push_back(l);
            startSlope[keyOf(l.a)] = slopeOf(l);
        });
        std::vector<Joint> joints;
        for (const RiverNetwork::Link& l : links) {
            const auto next = startSlope.find(keyOf(l.b));
            const bool byFall = std::any_of(allFalls.begin(), allFalls.end(), [&](const RiverNetwork::Fall& f) { return Vector3Distance(Vector3Scale(f.lip, (float)R), l.b) < 80.0f; });
            if (next != startSlope.end() && !byFall) joints.push_back({ slopeOf(l) - next->second, l }); // (rapids: the falls have their own views)
        }
        std::stable_sort(joints.begin(), joints.end(), [](const Joint& a, const Joint& b) { return a.diff > b.diff; });
        for (int i = 0; i < 2 && (size_t)i < joints.size(); ++i) {
            const RiverNetwork::Link& l = joints[i].l;
            const Vector3 d = Vector3Normalize(l.b), dn = Vector3Normalize(Vector3Subtract(l.b, l.a));
            const Vector3 sd = Vector3Normalize(Vector3CrossProduct(d, dn));
            add("steep-joint-" + std::to_string(i), at(d, dn, -15.0, sd, 40.0), l.lb + 20.0, d, l.lb);
        }

        // STEEP RAPIDS (#2525): the two links that drop the most without a fall (4 m or more, a river 2 m wide or more),
        // from 45 m below the link's end, 25 m beside it and 18 m up, looking at its middle. With the long profile a steep
        // link on a soft bed is a sloped ribbon of water, not a fall: this is where that shows.
        {
            std::vector<RiverNetwork::Link> rapids;
            for (const RiverNetwork::Link& l : links) {
                const Vector3 mid = Vector3Scale(Vector3Add(l.a, l.b), 0.5f);
                const bool byFall = std::any_of(allFalls.begin(), allFalls.end(), [&](const RiverNetwork::Fall& f) { return Vector3Distance(Vector3Scale(f.lip, (float)R), mid) < 80.0f; });
                if (!byFall && l.wb >= 2.0f && l.la - l.lb >= 4.0f) rapids.push_back(l);
            }
            std::stable_sort(rapids.begin(), rapids.end(), [](const RiverNetwork::Link& a, const RiverNetwork::Link& b) { return a.la - a.lb > b.la - b.lb; });
            for (int i = 0; i < 2 && (size_t)i < rapids.size(); ++i) {
                const RiverNetwork::Link& l = rapids[i];
                const Vector3 d = Vector3Normalize(l.b), m = Vector3Normalize(Vector3Add(l.a, l.b)), dn = Vector3Normalize(Vector3Subtract(l.b, l.a));
                const Vector3 sd = Vector3Normalize(Vector3CrossProduct(d, dn));
                add("steep-rapid-" + std::to_string(i), at(d, dn, 45.0, sd, 25.0), l.lb + 18.0, m, 0.5 * (l.la + l.lb));
                c.note(TextFormat("steep-rapid-%d: %.1f m down over %.0f m, %.1f m wide, lat %.4f lon %.4f", i, l.la - l.lb, Vector3Distance(l.a, l.b), l.wb, asinf(m.y) * RAD2DEG, atan2f(m.z, m.x) * RAD2DEG));
            }
        }

        // GULLY STREAMS (#2524): the two small streams (under 3 m) with the most slope-drawn detail (gullies, cliff faces)
        // 30-70 m beside them, 300 m or more apart, from 70 m down the stream and 25 m up. The detail is read off the ground
        // without rivers (elevationBase less riverBankHeight), so the same streams are picked whatever the rivers do to it.
        {
            struct Gully { float score; RiverNetwork::Link l; };
            std::vector<Gully> gullies;
            for (const RiverNetwork::Link& l : links) {
                if (l.wb >= 3.0f || l.lb < 5.0f) continue;
                const Vector3 m = Vector3Normalize(Vector3Add(l.a, l.b)), sd = Vector3Normalize(Vector3CrossProduct(m, Vector3Subtract(l.b, l.a)));
                float sum = 0.0f;
                for (float o : { -70.0f, -50.0f, -30.0f, 30.0f, 50.0f, 70.0f }) {
                    const Vector3 d = at(m, sd, o, sd, 0.0);
                    sum += fabsf(c.field->elevationBase(d, 2.0f) - c.field->riverBankHeight(d));
                }
                gullies.push_back({ sum / 6.0f, l });
            }
            std::stable_sort(gullies.begin(), gullies.end(), [](const Gully& a, const Gully& b) { return a.score > b.score; });
            std::vector<Vector3> taken;
            for (const Gully& g : gullies) {
                const RiverNetwork::Link& l = g.l;
                if (std::any_of(taken.begin(), taken.end(), [&](Vector3 p) { return Vector3Distance(p, l.b) < 300.0f; })) continue;
                const Vector3 m = Vector3Normalize(Vector3Add(l.a, l.b)), dn = Vector3Normalize(Vector3Subtract(l.b, l.a));
                const Vector3 sd = Vector3Normalize(Vector3CrossProduct(m, dn));
                const float lv = 0.5f * (l.la + l.lb);
                add("gully-stream-" + std::to_string(taken.size()), at(m, dn, 70.0, sd, 0.0), lv + 25.0, m, lv);
                c.note(TextFormat("gully-stream-%d: %.1f m of detail (mean, 30-70 m beside) by a %.1f m stream, lat %.4f lon %.4f", (int)taken.size(), g.score, l.wb, asinf(m.y) * RAD2DEG, atan2f(m.z, m.x) * RAD2DEG));
                taken.push_back(l.b);
                if (taken.size() == 2) break;
            }
        }

        // LOW BANK (#2524): the river side where the ground before any water shaping lies furthest under the level 1 m past
        // the water's edge (at most 3 m: deeper ones are other faults), from 25 m out on the other side and 8 m up.
        {
            float worst = 0.2f, lowLevel = 0.0f;
            Vector3 lowAt{}, lowSide{};
            net->forEachCentrePoint(10.0f, [&](Vector3 d, float, float) {
                if (Vector3DotProduct(d, home) < cosReach) return;
                float lv, lo;
                if (net->lakeAt(d, lv, lo) && lo < RiverNetwork::kLakeMargin) return;
                const RiverNetwork::Hit rh = net->nearest(d, 20.0f);
                if (!rh.found || rh.dist > 1.0f) return;
                const Vector3 sd = Vector3Normalize(Vector3CrossProduct(d, rh.down));
                for (float sgn : { -1.0f, 1.0f }) {
                    const float under = rh.level - c.field->riverBankHeight(at(d, sd, sgn * (1.05 * rh.halfWidth + 1.0), sd, 0.0));
                    if (under > worst && under <= 3.0f) { worst = under; lowAt = d; lowSide = Vector3Scale(sd, sgn); lowLevel = rh.level; }
                }
            });
            if (worst > 0.2f) add("low-bank", at(lowAt, lowSide, -25.0, lowSide, 0.0), lowLevel + 8.0, at(lowAt, lowSide, 4.0, lowSide, 0.0), lowLevel);
        }

        // LAKE SHORE: the lake nearest the start, from 40 m outside its shore and 25 m up (over the trees), looking 30 m in.
        const Vector3 e1 = Vector3Normalize(Vector3CrossProduct(home, fabsf(home.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        const Vector3 e2 = Vector3CrossProduct(home, e1);
        int lakeId = -1;
        for (float a = -kReach; a <= kReach; a += 200.0f)
            for (float b = -kReach; b <= kReach; b += 200.0f) {
                float lv, out; int id;
                if (!net->lakeAt(at(home, e1, a, e2, b), lv, out, id)) continue;
                if (lakeId < 0 || Vector3DotProduct(net->lakeInfo(id).dir, home) > Vector3DotProduct(net->lakeInfo(lakeId).dir, home)) lakeId = id;
            }
        if (lakeId >= 0) {
            const RiverNetwork::LakeInfo& L = net->lakeInfo(lakeId);
            const Vector3 u = Vector3Normalize(Vector3CrossProduct(L.dir, fabsf(L.dir.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
            float x = 0.0f;
            for (; x < L.r + 60.0f; x += 5.0f) {
                float lv, out; int id;
                if (!(net->lakeAt(at(L.dir, u, x, u, 0.0), lv, out, id) && id == lakeId && out <= 0.0f)) break;
            }
            add("lake-shore", at(L.dir, u, x + 40.0, u, 0.0), L.level + 25.0, at(L.dir, u, x - 30.0, u, 0.0), L.level);
        }

        // CLIFF: the bake-steep cell on resistant rock (100 m grid, as world/surface-consistency) with the steepest 2 m rise,
        // from 60 m downhill.
        bool cliff = false;
        {
            float best = 0.0f, bestH = 0.0f;
            Vector3 bestD{}, bestU{};
            for (float a = -kReach; a <= kReach; a += 100.0f)
                for (float b = -kReach; b <= kReach; b += 100.0f) {
                    const Vector3 d = at(home, e1, a, e2, b);
                    const Vector3 g = c.field->uphillAt(d);
                    if (Vector3Length(g) < 0.6f || net->nearest(d, 200.0f).found) continue; // (away from rivers: a fall's headwall is not the subject)
                    const float h = ground(d);
                    if (h < 2.0f || c.field->rockTypeAt(Vector3Scale(d, (float)R + h)) == RockType::Soft) continue;
                    const Vector3 u = Vector3Normalize(Vector3Subtract(g, Vector3Scale(d, Vector3DotProduct(g, d))));
                    float prev2 = ground(at(d, u, -30.0, u, 0.0)), prev1 = ground(at(d, u, -29.0, u, 0.0)), rise = 0.0f;
                    for (int o = -28; o <= 30; ++o) {
                        const float cur = ground(at(d, u, (double)o, u, 0.0));
                        rise = std::max(rise, cur - prev2);
                        prev2 = prev1; prev1 = cur;
                    }
                    if (rise > best) { best = rise; bestD = d; bestU = u; bestH = h; cliff = true; }
                }
            if (cliff) {
                const Vector3 across = Vector3Normalize(Vector3CrossProduct(bestD, bestU)); // side-on, from below: the face in profile
                const Vector3 eye = at(bestD, bestU, -50.0, across, 70.0);
                add("cliff", eye, ground(eye) + 20.0, bestD, bestH);
                c.note(TextFormat("cliff: a %.1f m rise within 2 m, lat %.4f lon %.4f", best, asinf(bestD.y) * RAD2DEG, atan2f(bestD.z, bestD.x) * RAD2DEG));
            }
        }

        // VALLEY WALL: the highest valley side 60 m from a river, at most 45 m high, seen from 45 m out on the other bank.
        if (widestW > 0.0f) {
            const Vector3 m = Vector3Normalize(Vector3Add(widest.a, widest.b)), dn = Vector3Normalize(Vector3Subtract(widest.b, widest.a));
            const Vector3 sd = Vector3Normalize(Vector3CrossProduct(m, dn));
            const Vector3 wall = at(m, sd, 60.0 * wallSide, sd, 0.0), eye = at(m, sd, -45.0 * wallSide, sd, 0.0);
            add("valley-wall", eye, 0.5 * (widest.la + widest.lb) + 15.0, wall, 0.5 * (widest.la + widest.lb) + 0.5 * wallRise);
            c.note(TextFormat("valley-wall: %.1f m over the water 60 m from a %.1f m wide river", wallRise, widestW));
        }
        c.check("two confluences near the start", joins.size() >= 2);
        c.check("a cliff near the start", cliff);
        c.metric("views picked", (double)S.views.size(), "views", false);
        c.check("three falls near the start", (int)std::count_if(S.views.begin(), S.views.end(), [](const View& v) { return v.name.find("fall-") == 0; }) == 3);
        return true;
    });
    for (int k = 0; k < 18; ++k) {
        s.step("look " + std::to_string(k), 60.0, [k](ScenarioCtx& c) {
            if ((size_t)k >= S.views.size()) return true;
            const View& v = S.views[k];
            c.camera(v.eye, v.target, v.up);
            if (c.t < 0.05) c.cue();
            c.waitingFor("the terrain at " + v.name + " built (an idle world)");
            if (c.t < 3.0 || !WorldIdle()) return false;
            c.grab(v.name);
            return true;
        });
    }
    s.step("done", 1.0, [](ScenarioCtx& c) { c.keepCapture("the surface model's fixed views (#2522): for a person to judge"); return true; });
}
