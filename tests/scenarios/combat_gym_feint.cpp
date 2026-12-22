// #3245 feint bait: a feint that breaks off baits the bot that already answered it, but not every one
// (mirrors the GymFidelity unit test at src/space/spar.cpp:1918).
#include "scenario.h"
#include "animals.h"
#include "creatures.h"
#include "spar.h"
#include "world.h"

SCENARIO("combat/gym-feint-bait") {
    s.tags = { "combat" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 300.0;
    s.step("settle", 30.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); if (c.T < 1.0 || !WorldIdle()) return false; return true; });
    s.step("feints bait a block or dodge", 120.0, [](ScenarioCtx& c) {
        c.waitingFor("60 gym fights");
        const CreatureSpec* base = Creature_Spec("cave_scavenger");
        if (!c.check("the cave_scavenger spec exists", base != nullptr)) { c.fail("no cave_scavenger"); return true; }
        float h = 0.0f, w = 0.0f, r = 0.0f;
        if (!c.check("the species row has stats", Animals_SpeciesStats("cave_scavenger", h, w, r))) { c.fail("no species stats"); return true; }
        GymConfig cfg;
        cfg.creature = "cave_scavenger"; cfg.fights = 60; cfg.seed = 11; cfg.botLevel = 1.0f;
        cfg.group = 1; cfg.creatureHealth = h; cfg.walk = w; cfg.run = r;
        int feints = 0, baited = 0;
        for (const GymFight& f : Gym_RunAll(cfg)) { feints += f.feints; baited += f.feintsBaited; }
        c.gt("the creature feints", (double)feints, 0.0);
        c.gt("at least one feint baits the bot", (double)baited, 0.0);
        c.lt("not every feint baits", (double)baited, (double)feints);
        return true;
    });
}
