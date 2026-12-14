// #3245 the 3 v 1 arena: every group fight runs to the end, the thrower throws, and the same cfg repeats
// (mirrors the GymFidelity unit test at src/space/spar.cpp:1946).
#include "scenario.h"
#include "animals.h"
#include "creatures.h"
#include "spar.h"
#include "world.h"

SCENARIO("combat/gym-group-arena") {
    s.tags = { "combat" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 300.0;
    s.step("settle", 30.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); if (c.T < 1.0 || !WorldIdle()) return false; return true; });
    s.step("3 v 1 runs to the end and repeats", 120.0, [](ScenarioCtx& c) {
        c.waitingFor("two runs of 30 group fights");
        const CreatureSpec* base = Creature_Spec("cave_scavenger");
        if (!c.check("the cave_scavenger spec exists", base != nullptr)) { c.fail("no cave_scavenger"); return true; }
        float h = 0.0f, w = 0.0f, r = 0.0f;
        if (!c.check("the species row has stats", Animals_SpeciesStats("cave_scavenger", h, w, r))) { c.fail("no species stats"); return true; }
        GymConfig cfg;
        cfg.creature = "cave_scavenger"; cfg.fights = 30; cfg.seed = 5; cfg.botLevel = 0.5f;
        cfg.group = 3; cfg.creatureHealth = h; cfg.walk = w; cfg.run = r;
        const std::vector<GymFight> a = Gym_RunAll(cfg);
        if (!c.eq("30 fights ran", (double)a.size(), 30.0)) { c.fail("wrong fight count"); return true; }
        int timeouts = 0, stones = 0;
        for (const GymFight& f : a) { if (f.winner == 0) ++timeouts; stones += f.stones; }
        c.eq("no fight times out", (double)timeouts, 0.0);
        c.gt("the thrower throws", (double)stones, 0.0);
        const std::vector<GymFight> b = Gym_RunAll(cfg);
        bool same = b.size() == a.size();
        for (size_t i = 0; same && i < a.size(); ++i) same = a[i].steps == b[i].steps && a[i].stoneHits == b[i].stoneHits;
        c.check("a second run repeats the first (steps, stoneHits)", same);
        return true;
    });
}
