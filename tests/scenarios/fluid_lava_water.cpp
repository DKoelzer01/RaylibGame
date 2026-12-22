// fluid/lava-water (#1469): lava that touches water cools to rock (Fluid.cpp CrustLava: a basalt fill where a lava cell has
// water beside it). 0.3 m^3 of lava and 0.6 m^3 of water poured 1.2 m apart on the sandbox's flat ground: the water spreads
// into the lava within seconds. After 12 s some lava has turned to ground (the lava left in the fluid is clearly less than
// the 0.3 poured, where lava alone keeps all of it: fluid/lava-spread), and the water is not eaten (most of its volume stays).
// The variant without water is the control: the lava keeps its whole volume.
#include "scenario.h"
#include "fluid.h"
#include "world.h"
#include <raymath.h>
#include <cmath>

namespace {
struct State { Vector3 home{}, ax{}, ay{}, spot{}, wet{}; int lava = -1; } S;

void Build(ScenarioDef& s, bool withWater) {
    s.tags = { "fluid" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 90.0;
    s.env = { { "RAYLIBGAME_SPAWN_SCORE", "0" } }; // #1938: pinned to the old start; the scored start (#1883) moves the ground the lava and water are poured on
    s.step("settle", 30.0, [](ScenarioCtx& c) { c.waitingFor("2 s of play and an idle world"); return c.T >= 2.0 && WorldIdle(); });
    s.step("pour lava, and water beside it", 2.0, [withWater](ScenarioCtx& c) {
        S = State{};
        S.home = c.field->findSpawnDir(c.body->seed);
        S.ax = Vector3Normalize(Vector3CrossProduct(S.home, { 0, 1, 0 })); S.ay = Vector3CrossProduct(S.ax, S.home);
        const float ground = c.field->elevation(S.home);
        S.spot = Vector3Scale(S.home, c.field->radius + ground + 0.3f);
        S.wet = Vector3Add(S.spot, Vector3Scale(S.ax, 1.2f));
        S.lava = Fluid::KindByName("lava");
        if (S.lava < 0) { c.fail("no lava fluid"); return true; }
        Fluid::Pour(*c.body, S.spot, 0.3f, S.lava);
        if (withWater) Fluid::Pour(*c.body, S.wet, 0.6f, 0);
        c.camera(Vector3Add(S.spot, Vector3Add(Vector3Scale(S.home, 3.0f), Vector3Scale(S.ay, -4.0f))), S.spot, S.home);
        return true;
    });
    s.step("let them meet", 30.0, [withWater](ScenarioCtx& c) {
        c.camera(Vector3Add(S.spot, Vector3Add(Vector3Scale(S.home, 3.0f), Vector3Scale(S.ay, -4.0f))), S.spot, S.home);
        c.waitingFor("12 s of lava meeting water");
        if (c.t < 12.0) return false;
        const float lava = Fluid::FluidAt(*c.body, S.spot, 30.0f, S.lava);
        const float water = Fluid::FluidAt(*c.body, S.spot, 30.0f, 0);
        c.note(TextFormat("after 12 s: lava %.3f of 0.3 m^3, water %.3f of 0.6 m^3", lava, water));
        c.metric("lava left", lava, "m^3", false);
        const Fluid::Stats st = Fluid::GetStats();
        const Fluid::Ledger lg = Fluid::GetLedger();
        c.note(TextFormat("fluid held %.3f m^3 in %d bricks (%d awake); lava within 300 m %.3f; ledger poured %.3f dried %.3f", st.volume, st.bricks,
                          st.activeBricks, Fluid::FluidAt(*c.body, S.spot, 300.0f, S.lava), lg.poured, lg.dried));
        if (withWater) {
            c.lt("some lava cooled to rock (lava left, m^3)", lava, 0.24);
            c.gt("the water is not eaten (m^3)", water, 0.4);
        } else {
            c.near("lava alone keeps its volume (m^3)", lava, 0.3, 0.02);
        }
        return true;
    });
}
}

SCENARIO("fluid/lava-water") { Build(s, true); }
SCENARIO("fluid/lava-water-control") { Build(s, false); }
