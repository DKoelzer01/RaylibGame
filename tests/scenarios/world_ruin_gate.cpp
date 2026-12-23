// world/ruin-gate (#3861, placement only): the one ancient ruin gate on Terra (seed 42). The same seed gives the same
// place; it is dry, far from the start, clear of the rift ends and every other site; repair and travel do nothing at it.
// Then the player stands near it (the site builds and is found), and it is pictured near and from a distance.
#include "scenario.h"
#include "claims.h"
#include "explosives.h"
#include "navigation.h"
#include "inventory.h"
#include "player.h"
#include "plots.h"
#include "survival.h"
#include "structures.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <string>

namespace {
struct State { bool any = false; RuinGateInfo g; } S;

Vector3 Above(const ScenarioCtx& c, Vector3 local, float height) {
    const Vector3 d = Vector3Normalize(local);
    return Vector3Scale(d, c.field->radius + c.field->elevation(d) + height);
}
// The frame's face, as built (false: its plot is not there).
bool Face(const ScenarioCtx& c, Vector3& normal, Vector3& across) {
    Plot* p = c.body->plots ? c.body->plots->plotFor(S.g.at, 20.0f, false) : nullptr;
    if (!p) return false;
    normal = (S.g.quarters & 1) ? p->east : p->north;
    across = (S.g.quarters & 1) ? p->north : p->east;
    return true;
}
}

SCENARIO("world/ruin-gate") {
    s.tags = { "world", "structures" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.timeout = 400.0;

    s.step("placed from the seed: dry, remote, alone", 200.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play");
        if (c.T < 1.0) return false; // (queries from the seed: no need for a built world)
        S.any = Structures_TestRuinGate(*c.body, false, S.g);
        if (!c.check("Terra has an ancient gate", S.any)) { c.fail("no gate"); return true; }
        RuinGateInfo again;
        const bool any = Structures_TestRuinGate(*c.body, true, again);
        c.check("the same seed gives the same place", any && Vector3Distance(again.at, S.g.at) < 0.01f && again.quarters == S.g.quarters);
        c.note(TextFormat("%s: %s, %.0f m up, %.1f km from the start, %.1f km from the nearer rift end", S.g.name.c_str(), S.g.biome.c_str(), c.field->elevation(S.g.dir), S.g.fromStart / 1000.0f, S.g.fromRiftEnd / 1000.0f));
        c.check("its name says it is dormant", S.g.name.find("Dormant") != std::string::npos, S.g.name);
        c.eq("wet samples over its footprint", S.g.wet, 0);
        c.gt("metres from the start", S.g.fromStart, 4999.0);
        c.gt("metres from the nearer rift end", S.g.fromRiftEnd, 299.0);
        std::vector<SiteInfo> sites;
        Structures_SitesNear(*c.body, S.g.at, 300.0f, sites);
        c.check("no other site within 300 m", sites.size() == 1 && sites[0].kind == "gate", std::to_string(sites.size()) + " sites");
        c.check("not inside a plot", !c.body->plots || !c.body->plots->plotFor(S.g.at, 40.0f, false));
        Vector3 at{}; std::string set;
        c.check("the site query finds it", Structures_NearestSite(*c.body, S.g.at, 100.0f, at, set) && set == S.g.name, set);
        Inventory inv;
        std::string missing;
        c.check("repair does nothing at it", Structures_InteractRift(c.world, *c.body, S.g.start, S.g.at, 30.0f, inv, missing) == RiftRepairResult::NotNear);
        RiftTravel travel;
        c.check("travel does nothing at it", Structures_TravelRift(*c.body, S.g.start, S.g.at, 30.0f, inv, travel) == RiftTravelResult::NotNear);
        return true;
    });
    // Fly there first and let the ground stream, then drop to foot: sites build round a player on foot only, and a
    // teleport (placeAt) 6 km out ran a loading screen into its timeout on a loaded machine.
    s.step("flown to 30 m from it", 120.0, [](ScenarioCtx& c) {
        if (!S.any) return true;
        const Vector3 side = Vector3Normalize(Vector3CrossProduct(Vector3Normalize(S.g.at), { 0, 1, 0 }));
        c.camera(Above(c, Vector3Add(S.g.at, Vector3Scale(side, 30.0f)), 1.8f), S.g.at, Vector3Normalize(S.g.at));
        c.waitingFor("the ground there built (an idle world)");
        return c.t > 2.0 && WorldIdle();
    });
    s.step("on foot: built and found", 150.0, [](ScenarioCtx& c) {
        if (!S.any) return true;
        player.flyMode = false;
        // Put down there on the first frame: only switching flight off left the player drifting up and away from the gate.
        static bool put = false;
        if (!put) {
            put = true;
            const Vector3 side = Vector3Normalize(Vector3CrossProduct(Vector3Normalize(S.g.at), { 0, 1, 0 }));
            player.placeAt(c.world, *c.body, c.body->toWorld(Above(c, Vector3Add(S.g.at, Vector3Scale(side, 30.0f)), 1.0f)));
        }
        RuinGateInfo g;
        Structures_TestRuinGate(*c.body, false, g);
        const Vector3 me = c.body->toLocalD(player.position).toFloat();
        const bool plot = c.body->plots && c.body->plots->plotFor(S.g.at, 40.0f, false);
        c.waitingFor(TextFormat("the gate built %d, found %d, jobs %d; %.0f m from it, fly %d, grounded %d, health %.0f, alt %.1f, last skip '%s', plot within 40 m %d, claimed %d", g.built ? 1 : 0, g.found ? 1 : 0, Structures_JobsPending(),
                                Vector3Distance(me, S.g.at), player.flyMode ? 1 : 0, player.grounded ? 1 : 0, survival.health,
                                Vector3Length(me) - c.field->radius - c.field->elevation(Vector3Normalize(me)),
                                Structures_LastSkip(), plot ? 1 : 0, Claims_At(c.body->name, S.g.at) ? 1 : 0));
        if (!g.built || !g.found || Structures_JobsPending() > 0 || !WorldIdle()) return false;
        Vector3 n{}, a{};
        c.check("the gate stands on its plot", Face(c, n, a));
        return true;
    });
    // Views: in front, three-quarter, from 40 m and from 150 m.
    static const struct { const char* name; float out, side, height, aim; } kViews[] = {
        { "near-front", 9.0f, 0.0f, 3.0f, 3.0f }, { "near-angle", 8.0f, 7.0f, 4.0f, 2.5f },
        { "mid-40m", 38.0f, 12.0f, 9.0f, 3.0f }, { "far-150m", 145.0f, 40.0f, 28.0f, 3.0f },
    };
    for (int k = 0; k < 4; ++k) {
        s.step(std::string("look ") + kViews[k].name, 90.0, [k](ScenarioCtx& c) {
            Vector3 n{}, across{};
            if (!S.any || !Face(c, n, across)) return true;
            const auto& v = kViews[k];
            const Vector3 up = Vector3Normalize(S.g.at);
            const Vector3 eye = Above(c, Vector3Add(S.g.at, Vector3Add(Vector3Scale(n, v.out), Vector3Scale(across, v.side))), v.height);
            c.camera(eye, Vector3Add(S.g.at, Vector3Scale(up, v.aim)), up);
            c.waitingFor("the view's terrain built (an idle world)");
            if (c.t < 3.0 || !WorldIdle()) return false;
            static bool cued = false;
            if (!cued) { c.cue(); cued = true; }
            c.grab(v.name);
            return c.t > 6.0; // (a few recorded seconds of each view)
        });
    }
    s.step("done", 1.0, [](ScenarioCtx& c) { c.keepCapture("the ancient ruin gate near and from a distance (#3861): for the user to judge"); return true; });
}

// world/ruin-gate-moved (#3861): a crater on the seed's place and a claim over it. Claimed: nothing is built and the map
// has a marker. Claim gone: the gate is built beside the crater and the marker goes. One still of the two together.
namespace {
struct Moved { bool any = false, put = false; Vector3 home{}; int marks = 0; } M;
}

SCENARIO("world/ruin-gate-moved") {
    s.tags = { "world", "structures" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.timeout = 400.0;

    s.step("a crater and a claim on its place", 200.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play");
        if (c.T < 1.0) return false;
        RuinGateInfo g;
        M.any = Structures_TestRuinGate(*c.body, false, g);
        if (!c.check("Terra has an ancient gate", M.any)) { c.fail("no gate"); return true; }
        M.home = g.at;
        Claims_Reset();
        M.marks = Nav_WaypointCount();
        ApplyTerrainEdit(*c.body, Explosives_CraterEdit(M.home, 6.0f), EditCause::Crater);
        std::string why;
        c.check("the place is claimed", Claims_Make(1, 1, c.body->name, M.home, 30.0f, 1, why) != 0, why); // (no rule here reads a claim's age)
        return true;
    });
    s.step("flown to 30 m from it", 120.0, [](ScenarioCtx& c) {
        if (!M.any) return true;
        const Vector3 side = Vector3Normalize(Vector3CrossProduct(Vector3Normalize(M.home), { 0, 1, 0 }));
        c.camera(Above(c, Vector3Add(M.home, Vector3Scale(side, 30.0f)), 1.8f), M.home, Vector3Normalize(M.home));
        c.waitingFor("the ground there built (an idle world)");
        return c.t > 2.0 && WorldIdle();
    });
    s.step("claimed: marked on the map, not built", 150.0, [](ScenarioCtx& c) {
        if (!M.any) return true;
        player.flyMode = false;
        if (!M.put) {
            M.put = true;
            const Vector3 side = Vector3Normalize(Vector3CrossProduct(Vector3Normalize(M.home), { 0, 1, 0 }));
            player.placeAt(c.world, *c.body, c.body->toWorld(Above(c, Vector3Add(M.home, Vector3Scale(side, 30.0f)), 1.0f)));
        }
        RuinGateInfo g;
        Structures_TestRuinGate(*c.body, false, g);
        c.waitingFor(TextFormat("the marker: held %d, built %d, last skip '%s'", g.held ? 1 : 0, g.built ? 1 : 0, Structures_LastSkip()));
        if (!g.held) return false;
        c.check("the claim holds it: not built", !g.built);
        c.eq("markers added", Nav_WaypointCount() - M.marks, 1);
        Claims_Reset();
        return true;
    });
    s.step("claim gone: built beside the crater", 150.0, [](ScenarioCtx& c) {
        if (!M.any) return true;
        RuinGateInfo g;
        Structures_TestRuinGate(*c.body, false, g);
        c.waitingFor(TextFormat("the gate built %d, found %d, jobs %d, last skip '%s'", g.built ? 1 : 0, g.found ? 1 : 0, Structures_JobsPending(), Structures_LastSkip()));
        if (!g.built || Structures_JobsPending() > 0 || !WorldIdle()) return false;
        const float off = Vector3Distance(g.at, M.home);
        c.note(TextFormat("moved %.0f m from the seed's place", off));
        c.gt("metres moved off the crater", off, 20.0);
        c.lt("metres moved", off, 250.0);
        c.check("the marker is gone", !g.held && Nav_WaypointCount() - M.marks == (g.found ? 1 : 0));
        c.check("the gate stands on its plot", c.body->plots && c.body->plots->plotFor(g.at, 20.0f, false));
        return true;
    });
    s.step("still: the gate beside the crater", 90.0, [](ScenarioCtx& c) {
        if (!M.any) return true;
        RuinGateInfo g;
        Structures_TestRuinGate(*c.body, false, g);
        const Vector3 up = Vector3Normalize(M.home), apart = Vector3Subtract(g.at, M.home);
        const Vector3 mid = Vector3Add(M.home, Vector3Scale(apart, 0.5f)), across = Vector3Normalize(Vector3CrossProduct(up, apart));
        const float sep = Vector3Length(apart);
        c.camera(Above(c, Vector3Add(mid, Vector3Scale(across, 0.7f * sep + 15.0f)), 0.5f * sep + 15.0f), Above(c, mid, 0.0f), up);
        c.waitingFor("the view's terrain built (an idle world)");
        if (c.t < 3.0 || !WorldIdle()) return false;
        c.grab("gate-beside-crater");
        return true;
    });
}
