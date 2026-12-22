// terrain/lod-pit-return (#3679, chunk 2): the rule "coming back to a pit you dug shows the pit you dug". A 20 m pit is
// carved, four points over it are sampled (its top and three points on its rim) together with the body's edit revision
// (World_EditRevision), the player flies 2 km away and then back. What is drawn over those points must never go stale: no
// node holding a point may be older than the revision of the dig (its edit not folded in), and once back none may be
// missing (no hole), and the finest level drawn over each point must be the one it had before the trip.
//
// "Up" is the direction from the body's centre (the sandbox player stands some 60 km from it; body-local +y is not up), as a
// fluid site takes it (SiteFor). The scene is laid out in that frame.
#include "scenario.h"
#include "fluid.h"
#include "player.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <cmath>
#include <cstdlib>
#include <vector>

namespace {
struct State {
    Vector3 feet{}, up{ 0, 1, 0 }, out{ 0, 0, 1 }, side{ 1, 0, 0 }; // up: from the body's centre; out, side: along the ground
    // A point `along` m out from the player on the ground and `depth` m under it.
    Vector3 at(float along, float depth, float aside = 0.0f) const {
        return Vector3Add(Vector3Add(feet, Vector3Scale(out, along)), Vector3Add(Vector3Scale(side, aside), Vector3Scale(up, -depth)));
    }
    Vector3 pts[4]{};                     // the pit's top and three points on its rim
    int finest[4] = { 99, 99, 99, 99 };   // the finest level drawn over each: what the return has to match
    uint64_t rev = 0;                     // the body's edit revision after the dig: a node older than it is stale
    bool moved = false, back = false;
    int climbed = 0;                      // frames of the climb
    long long sliced0 = 0;                // WorldStats::lodSliced when it began
} S;
}

SCENARIO("terrain/lod-pit-return") {
    s.tags = { "world" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 240.0;
    s.step("dig pit", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        S = State{};
        S.feet = c.body->toLocalD(player.position).toFloat();
        S.up = Vector3Normalize(S.feet);
        S.out = Vector3Normalize(Vector3CrossProduct(S.up, fabsf(S.up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        S.side = Vector3CrossProduct(S.up, S.out);
        TerrainEdit pit{ S.at(30.0f, 10.0f), 10.0f, -1.0f, true };
        ApplyTerrainEdits(*c.body, &pit, 1, EditCause::Test);
        S.rev = World_EditRevision(*c.body);
        const Vector3 p[4] = { S.at(30.0f, 0.0f), S.at(20.0f, 0.0f), S.at(40.0f, 0.0f), S.at(30.0f, 0.0f, 10.0f) }; // pit top, 3 rim
        for (int i = 0; i < 4; ++i) S.pts[i] = p[i];
        c.camera(S.at(10.0f, -8.0f, -6.0f), S.at(30.0f, 0.5f), S.up);
        c.cue();
        return true;
    });
    s.step("pit built", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("the pit built (an idle world)");
        if (c.t < 1.0 || !WorldIdle()) return false;
        for (int i = 0; i < 4; ++i) {
            const DrawnOver d = World_DrawnOver(*c.body, S.pts[i], S.rev);
            S.finest[i] = d.finestLevel;
            c.gt(TextFormat("nodes drawn over pit point %d", i), (double)d.nodes, 0.0);
            c.eq(TextFormat("stale nodes over pit point %d", i), (double)d.stale, 0.0);
            c.metric(TextFormat("nodes drawn over pit point %d", i), (double)d.nodes, "nodes", false);
            c.metric(TextFormat("stale nodes over pit point %d", i), (double)d.stale, "nodes", false);
        }
        return true;
    });
    s.step("2 km away", 60.0, [](ScenarioCtx& c) {
        c.waitingFor("the ground 2 km out, then the world idle");
        if (!S.moved) {
            const Vector3 q = S.at(2000.0f, 0.0f);
            float far = 0.0f; bool none = true;
            for (; far <= 300.0f; far += 0.25f)
                if (c.body->densityAt(q + Vector3Scale(S.up, -far)) >= ISO_LEVEL) { none = false; break; } // the ground, down from q
            if (none) { c.fail("no ground 2 km out"); return false; }
            const Vector3 farPoint = q + Vector3Scale(S.up, 0.3f);
            player.placeAt(c.world, *c.body, c.body->toWorld(farPoint));
            player.flyMode = true;
            const Vector3 upFar = Vector3Normalize(farPoint); // (up: from the body's centre)
            c.camera(farPoint + Vector3Scale(upFar, 12.0f), S.at(30.0f, 0.5f), upFar);
            S.moved = true;
        }
        if (c.t < 3.0 || !WorldIdle()) return false;
        double stale = 0.0, nodes = 0.0;
        for (int i = 0; i < 4; ++i) {
            const DrawnOver d = World_DrawnOver(*c.body, S.pts[i], S.rev);
            c.note(TextFormat("pit point %d: %d nodes, %d stale, finest level %d", i, d.nodes, d.stale, d.finestLevel));
            nodes += d.nodes; stale += d.stale;
        }
        c.eq("stale nodes over the pit from 2 km", stale, 0.0);
        c.metric("nodes over the pit from 2 km", nodes, "nodes", false);
        return true;
    });
    s.step("back at the pit", 120.0, [](ScenarioCtx& c) {
        c.waitingFor("the pit's nodes rebuilt (an idle world)");
        if (!S.back) {
            const Vector3 home = Vector3Add(S.at(10.0f, 0.0f), Vector3Scale(S.up, 0.3f));
            player.placeAt(c.world, *c.body, c.body->toWorld(home));
            player.flyMode = true;
            c.camera(S.at(10.0f, -8.0f, -6.0f), S.at(30.0f, 0.5f), S.up);
            S.back = true;
        }
        if (c.t < 1.0 || !WorldIdle()) return false;
        for (int i = 0; i < 4; ++i) {
            const DrawnOver d = World_DrawnOver(*c.body, S.pts[i], S.rev);
            c.gt(TextFormat("nodes drawn over pit point %d", i), (double)d.nodes, 0.0);
            c.eq(TextFormat("holes: not-ready nodes over pit point %d", i), (double)d.notReady, 0.0);
            c.eq(TextFormat("stale nodes over pit point %d", i), (double)d.stale, 0.0);
            c.eq(TextFormat("finest level over pit point %d", i), (double)d.finestLevel, (double)S.finest[i]);
            c.metric(TextFormat("nodes drawn over pit point %d", i), (double)d.nodes, "nodes", false);
            c.metric(TextFormat("not-ready nodes over pit point %d", i), (double)d.notReady, "nodes", false);
        }
        return true;
    });
    // (#5302) With RAYLIBGAME_LOD_SLICE=1 only: climb at 5 m a frame (over 15 m/s from 3 FPS up, under the 50 m that
    // counts as a jump) until the selection has run in parts, so a run with the switch on shows the sliced path ran.
    s.step("sliced in flight", 60.0, [](ScenarioCtx& c) {
        const char* e = getenv("RAYLIBGAME_LOD_SLICE");
        if (!e || e[0] != '1') return true;
        c.waitingFor("LOD selection parts on their own frames");
        if (S.climbed == 0) S.sliced0 = GetWorldStats().lodSliced;
        const long long n = GetWorldStats().lodSliced - S.sliced0;
        if (n < 9 && S.climbed < 600) {
            ++S.climbed;
            c.camera(S.at(10.0f, -8.0f - 5.0f * S.climbed, -6.0f), S.at(30.0f, 0.5f), S.out);
            return false;
        }
        c.gt("sliced LOD selection parts in flight", (double)n, 0.0);
        return true;
    });
}
