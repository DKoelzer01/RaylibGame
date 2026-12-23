// Capture only (PR #5903, #5829), not for merging: before/after pictures of a naturally built camp site (seed 42), scenario taken from capture/yards-3732. The player
// is set down near the site so the world placement builds it, then five fixed views (above and four sides), one recorded
// frame each: run with --record NAME --record-on-cue --record-every 30 --frames 8.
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
std::vector<SiteInfo> cand;
size_t at = 0;
double setAt = -1.0, readyAt = -1.0, busyAt = 0.0;
long cueFrame = -1;

void View(ScenarioCtx& c, int i) {
    const Vector3 p = cand[at].at, up = Vector3Normalize(p);
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(up, Vector3{ 0, 1, 0 }));
    const Vector3 t2 = Vector3CrossProduct(t1, up);
    const Vector3 side[5] = { t1, t1, t2, Vector3Negate(t1), Vector3Negate(t2) };
    const float out = i == 0 ? 6.0f : 19.0f, high = i == 0 ? 30.0f : 11.0f;
    c.camera(Vector3Add(p, Vector3Add(Vector3Scale(side[i], out), Vector3Scale(up, high))), Vector3Add(p, Vector3Scale(up, 1.0f)), up);
}

void Build(ScenarioDef& s, const char* set, std::vector<Biome> biomes) {
    s.tags = { "capture" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.timeout = 600.0;
    s.record = false; // (the capture job's own --record)
    s.needsRender = true;
    s.step("list the sites", 60.0, [set, biomes](ScenarioCtx& c) {
        c.waitingFor("1 s of play");
        if (c.T < 1.0 || !player.nearest) return false;
        std::vector<SiteInfo> all;
        Structures_SitesNear(*c.body, c.body->toLocalD(player.position).toFloat(), 6000.0f, all);
        for (const SiteInfo& si : all) {
            if (si.set != set) continue;
            const Vector3 d = Vector3Normalize(si.at);
            const Biome b = c.field->biomeAt(d, c.field->elevation(d));
            bool ok = biomes.empty();
            for (Biome w : biomes) ok = ok || w == b;
            if (ok) { cand.push_back(si); c.note(TextFormat("candidate %s biome %d, %.0f m, at %.1f %.1f %.1f%s", set, (int)b, si.distance, si.at.x, si.at.y, si.at.z, si.dungeon ? ", dungeon" : "")); }
        }
        if (cand.empty()) c.fail("no matching site within 6 km");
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
            setAt = busyAt = c.T;
            return false;
        }
        c.waitingFor(TextFormat("site %d built (%d jobs pending)", (int)at, Structures_JobsPending()));
        const bool built = c.body->plots && c.body->plots->plotFor(cand[at].at, 25.0f, false);
        if (!built) {
            // Idle for 30 s on end: the loading screen's time counts in T and the site check runs only every second.
            if (!WorldIdle()) busyAt = c.T;
            if (c.T - busyAt > 30.0) { c.note(TextFormat("candidate %d not built: %s", (int)at, Structures_LastSkip())); ++at; setAt = -1.0; }
            return false;
        }
        if (Structures_JobsPending() > 0) return false;
        c.note(TextFormat("using candidate %d", (int)at));
        return true;
    });
    s.step("five views, one recorded frame each", 200.0, [](ScenarioCtx& c) {
        if (cueFrame < 0) {
            View(c, 0);
            if (readyAt < 0.0 || !WorldIdle()) { readyAt = c.T; c.waitingFor("the view to settle"); return false; }
            if (c.T - readyAt < 2.0) return false;
            cueFrame = c.frame;
            c.cue();
            return false;
        }
        const long n = c.frame - cueFrame;
        const int i = (int)((n + kHold / 2) / kHold); // view i around recorded frame i (rendered i * kHold)
        if (i >= 5) {
            if (n < 5 * kHold) return false;
            c.check("five views taken", true);
            return true;
        }
        View(c, i);
        return false;
    });
}
}

SCENARIO("capture/yard-camp") { Build(s, "Planned camp", {}); }
SCENARIO("capture/yard-forest") { Build(s, "Planned ruin", { Biome::Forest, Biome::Meadow }); }
SCENARIO("capture/yard-desert") { Build(s, "Planned ruin", { Biome::Desert }); }
