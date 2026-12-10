// caves/connector-view (#2070 step 4): the connectors between the cave bands near the start: how many lead into the middle
// and the deep band within 1.5 km, how many are spiral ramps, and their depths. Then looks from inside the nearest spiral
// ramp and the nearest plain descending passage into the middle band (at a quarter, half and three quarters of the way
// down, along the passage, lit by a light at the eye), kept for a person to judge.
#include "scenario.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

namespace {
struct State { std::vector<PlanetField::CaveLinkPath> pick; } S;
}

SCENARIO("caves/connector-view") {
    s.tags = { "caves" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_CAMERA_LIGHT", "1" } };
    s.timeout = 300.0;

    s.step("settle", 60.0, [](ScenarioCtx& c) { c.waitingFor("2 s of play and an idle world"); return c.T >= 2.0 && WorldIdle(); });
    s.step("the connectors", 5.0, [](ScenarioCtx& c) {
        const Vector3 home = c.field->findSpawnDir(c.body->seed);
        std::vector<PlanetField::CaveLinkPath> links;
        c.field->caveLinksNear(home, 1500.0f, links);
        int n[3] = {}, spirals = 0;
        const PlanetField::CaveLinkPath* best[2] = { nullptr, nullptr }; // the nearest spiral and plain one into the middle band
        float bestD[2] = { 1e30f, 1e30f };
        for (const auto& l : links) {
            ++n[l.band]; spirals += l.spiral;
            const float d = c.field->radius * Vector3Length(Vector3Subtract(Vector3Normalize(l.pts.front()), home));
            const int k = l.spiral ? 0 : 1;
            if (l.band == 1 && d < bestD[k]) { bestD[k] = d; best[k] = &l; }
        }
        auto depth = [&](Vector3 p) { return c.field->radius + c.field->elevation(Vector3Normalize(p)) - Vector3Length(p); };
        c.metric("connectors into the middle band within 1.5 km", (float)n[1]);
        c.metric("connectors into the deep band within 1.5 km", (float)n[2]);
        c.metric("spiral ramps (share)", links.empty() ? 0.0f : (float)spirals / (float)links.size());
        for (int k = 0; k < 2; ++k)
            if (best[k]) {
                const std::string what = k ? "plain connector" : "spiral ramp";
                c.metric(what + ": top depth (m)", depth(best[k]->pts.front()), "m");
                c.metric(what + ": bottom depth (m)", depth(best[k]->pts.back()), "m");
                c.metric(what + ": distance from the start (m)", bestD[k], "m");
                S.pick.push_back(*best[k]);
            }
        // Open all the way: the terrain along each connector's axis every 1 m (generated ground; solid >= ISO_LEVEL). A run
        // of 2 m or more of solid on the axis blocks the way.
        int samples = 0, solid = 0, blocked = 0;
        for (const auto& l : links) {
            int run = 0, worstRun = 0;
            for (size_t i = 0; i + 1 < l.pts.size(); ++i) {
                const float len = Vector3Distance(l.pts[i], l.pts[i + 1]);
                for (float t = 0.0f; t < len; t += 1.0f) {
                    const bool rock = c.field->baseDensity(Vector3Lerp(l.pts[i], l.pts[i + 1], t / len)) >= ISO_LEVEL;
                    ++samples; solid += rock;
                    run = rock ? run + 1 : 0;
                    worstRun = std::max(worstRun, run);
                    if (run == 2) {
                        const Vector3 q = Vector3Lerp(l.pts[i], l.pts[i + 1], t / len);
                        printf("scenario: blocked connector (band %d, %s, %zu points) at segment %zu of %zu, %.1f m deep, %.0f m from the start\n", l.band,
                               l.spiral ? "spiral" : "plain", l.pts.size(), i, l.pts.size() - 1, depth(q),
                               c.field->radius * Vector3Length(Vector3Subtract(Vector3Normalize(q), home)));
                        // What stands there: the solids and rooms whose capsule holds the point (kind as cavekinds.h).
                        std::vector<PlanetField::CaveSpan> near;
                        c.field->caveSpansNear(Vector3SubtractValue(q, 160.0f), Vector3AddValue(q, 160.0f), near);
                        for (const auto& sp : near) {
                            if (sp.kind < 2) continue;
                            const Vector3 ab = Vector3Subtract(sp.b, sp.a);
                            const float u = std::clamp(Vector3DotProduct(Vector3Subtract(q, sp.a), ab) / std::max(1e-6f, Vector3LengthSqr(ab)), 0.0f, 1.0f);
                            const float d = Vector3Distance(q, Vector3Add(sp.a, Vector3Scale(ab, u))), r = sp.ra + (sp.rb - sp.ra) * u;
                            if (d < r + 2.0f) printf("scenario:   in a kind-%d span (radius %.1f m, %.1f m from its axis)\n", sp.kind, r, d);
                        }
                    }
                }
            }
            blocked += worstRun >= 2;
        }
        c.metric("connector axis samples in rock (share)", samples ? (float)solid / (float)samples : 0.0f);
        c.metric("connectors blocked (2 m+ of rock on the axis)", (float)blocked);
        c.check("connectors into both deeper bands within 1.5 km", n[1] > 0 && n[2] > 0);
        c.check("no connector blocked by rock on its axis", blocked == 0);
        return true;
    });
    for (int k = 0; k < 6; ++k) {
        s.step("look " + std::to_string(k), 40.0, [k](ScenarioCtx& c) {
            const size_t li = (size_t)(k / 3);
            if (li >= S.pick.size()) return true;
            const auto& pts = S.pick[li].pts;
            const size_t i = std::min(pts.size() - 2, (size_t)((pts.size() - 1) * (k % 3 + 1) / 4));
            const Vector3 up = Vector3Normalize(pts[i]);
            const Vector3 eye = Vector3Add(pts[i], Vector3Scale(up, 0.5f)); // (the axis; the floor is 0.75 r under it)
            c.camera(eye, Vector3Add(pts[i + 1], Vector3Scale(up, 0.5f)), up);
            if (c.t < 0.05) c.cue();
            c.waitingFor("the passage's terrain built (an idle world)");
            if (c.t < 3.0 || !WorldIdle()) return false;
            const std::string name = std::string(S.pick[li].spiral ? "spiral" : "plain") + "-" + std::to_string(k % 3);
            // How far the view runs open (generated ground) before rock: a few m means a wall in the face.
            const Vector3 look = Vector3Normalize(Vector3Subtract(Vector3Add(pts[i + 1], Vector3Scale(up, 0.5f)), eye));
            float open = 0.0f;
            while (open < 60.0f && c.field->baseDensity(Vector3Add(eye, Vector3Scale(look, open))) < ISO_LEVEL) open += 0.5f;
            c.metric(name + ": open ahead (m)", open, "m", false);
            c.grab(name);
            return true;
        });
    }
    s.step("done", 1.0, [](ScenarioCtx& c) { c.keepCapture("inside the connectors between cave bands (#2070 step 4): for a person to judge"); return true; });
}
