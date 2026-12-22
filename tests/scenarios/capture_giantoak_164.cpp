// Capture only (PR #5351, #164), not for merging: pictures of a naturally built Giant oak site (seed 42). The player is set
// down near the site so the world placement builds it, then six fixed views (near, ~40 m, ~150 m, from two sides), one
// recorded frame each: run with --record NAME --record-on-cue --record-every 30 --frames 6.
#include "scenario.h"
#include "player.h"
#include "plots.h"
#include "structures.h"
#include "world.h"
#include <raymath.h>
#include <string>
#include <vector>

namespace {
constexpr long kHold = 30; // sim frames per view (= --record-every)
constexpr int kViews = 6;
std::vector<SiteInfo> cand;
size_t at = 0;
double setAt = -1.0, readyAt = -1.0;
long cueFrame = -1;

void View(ScenarioCtx& c, int i) {
    const Vector3 p = cand[at].at, up = Vector3Normalize(p);
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(up, Vector3{ 0, 1, 0 }));
    const Vector3 t2 = Vector3CrossProduct(t1, up);
    const Vector3 side = i < 3 ? t1 : t2;
    const float out[3] = { 24.0f, 40.0f, 150.0f }, high[3] = { 8.0f, 14.0f, 40.0f }, look[3] = { 9.0f, 10.0f, 8.0f };
    const int k = i % 3;
    const Vector3 d = Vector3Normalize(Vector3Add(p, Vector3Scale(side, out[k])));
    const float ground = fmaxf(Vector3Length(p), c.field->radius + c.field->elevation(d)); // (never under a rise)
    c.camera(Vector3Scale(d, ground + high[k]), Vector3Add(p, Vector3Scale(up, look[k])), up);
}
}

SCENARIO("capture/giantoak") {
    s.tags = { "capture" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.timeout = 600.0;
    s.record = false; // (the capture job's own --record)
    s.needsRender = true;
    s.step("list the sites", 60.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play");
        if (c.T < 1.0 || !player.nearest) return false;
        std::vector<SiteInfo> all;
        Structures_SitesNear(*c.body, c.body->toLocalD(player.position).toFloat(), 6000.0f, all);
        for (const SiteInfo& si : all) {
            if (si.set != "Giant oak") continue;
            cand.push_back(si);
            c.note(TextFormat("candidate %.0f m, at %.2f %.2f %.2f", si.distance, si.at.x, si.at.y, si.at.z));
        }
        if (cand.empty()) c.fail("no Giant oak within 6 km");
        return true;
    });
    s.step("walk up to a site and let it build", 400.0, [](ScenarioCtx& c) {
        if (at >= cand.size()) { c.fail("no candidate built"); return true; }
        if (setAt < 0.0) {
            const Vector3 p = Vector3Normalize(cand[at].at);
            const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(p, Vector3{ 0, 1, 0 }));
            const Vector3 d = Vector3Normalize(Vector3Add(p, Vector3Scale(t1, 60.0f / c.field->radius)));
            player.flyMode = false;
            player.placeAt(c.world, *c.body, c.body->toWorld(Vector3Scale(d, c.field->radius + c.field->elevation(d) + 1.0f)));
            setAt = c.T;
            return false;
        }
        c.waitingFor(TextFormat("site %d built (%d jobs pending)", (int)at, Structures_JobsPending()));
        const bool built = c.body->plots && c.body->plots->plotFor(cand[at].at, 25.0f, false);
        static double nextDiag = 0.0;
        if (c.T >= nextDiag) {
            nextDiag = c.T + 3.0;
            const Vector3 me = c.body->toLocalD(player.position).toFloat();
            size_t parts = 0; std::string near;
            if (c.body->plots) for (auto& pl : c.body->plots->plots) {
                parts += pl->parts.size();
                near += TextFormat(" plot%u:%d parts@%.0fm", pl->id, (int)pl->parts.size(), Vector3Distance(pl->toBody({ 0, 0, 0 }), cand[at].at));
            }
            printf("diag: T=%.1f dist=%.1f alt=%.1f fly=%d near=%d built=%d sites=%d jobs=%d parts=%d skip='%s'%s\n", c.T, Vector3Distance(me, cand[at].at),
                   Vector3Length(me) - Vector3Length(cand[at].at), (int)player.flyMode, player.nearest == c.body, (int)built, Structures_SitesBuilt(), Structures_JobsPending(), (int)parts, Structures_LastSkip(), near.c_str());
            fflush(stdout);
        }
        if (!built) {
            if (c.T - setAt > 20.0 && WorldIdle()) { c.note(TextFormat("candidate %d not built: %s", (int)at, Structures_LastSkip())); ++at; setAt = -1.0; }
            return false;
        }
        if (Structures_JobsPending() > 0) return false;
        c.note(TextFormat("using candidate %d at %.2f %.2f %.2f", (int)at, cand[at].at.x, cand[at].at.y, cand[at].at.z));
        return true;
    });
    s.step("six views, one recorded frame each", 200.0, [](ScenarioCtx& c) {
        if (cueFrame < 0) {
            View(c, 0);
            if (readyAt < 0.0 || !WorldIdle()) { readyAt = c.T; c.waitingFor("the view to settle"); return false; }
            if (c.T - readyAt < 3.0) return false;
            cueFrame = c.frame;
            c.cue();
            return false;
        }
        const long n = c.frame - cueFrame;
        const int i = (int)((n + kHold / 2) / kHold); // view i around recorded frame i (rendered i * kHold)
        if (i >= kViews) {
            if (n < kViews * kHold) return false;
            c.check("six views taken", true);
            return true;
        }
        View(c, i);
        return false;
    });
}
