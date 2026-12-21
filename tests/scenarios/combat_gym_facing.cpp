// #3245 facing/arcs: the facing bot punishes circling more than the old snap-turn bot.
#include "scenario.h"
#include "animals.h"
#include "creatures.h"
#include "spar.h"
#include "world.h"

SCENARIO("combat/gym-facing") {
    s.tags = { "combat" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 300.0;
    s.step("settle", 30.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); if (c.T < 1.0 || !WorldIdle()) return false; return true; });
    s.step("facing bot punishes circling", 120.0, [](ScenarioCtx& c) {
        c.waitingFor("320 fights");
        const CreatureSpec* base = Creature_Spec("cave_scavenger");
        if (!c.check("the cave_scavenger spec exists", base != nullptr)) { c.fail("no cave_scavenger"); return true; }
        CreatureSpec circler = *base, plain = *base;
        circler.mvCircle = 3.0f; circler.mvBack = circler.mvHeavy = circler.mvFeint = 0.0f;
        plain.mvCircle = plain.mvBack = plain.mvHeavy = 0.0f; plain.mvFeint = 0.5f;
        auto rate = [&](const CreatureSpec& sp, bool legacy) {
            float h = 0.0f, w = 0.0f, r = 0.0f; Animals_SpeciesStats("cave_scavenger", h, w, r);
            GymConfig cfg; cfg.creature = "cave_scavenger"; cfg.fights = 1; cfg.seed = 3; cfg.botLevel = 1.0f;
            cfg.group = 1; cfg.creatureHealth = h; cfg.walk = w; cfg.run = r; cfg.legacy = legacy;
            int sh = 0, st = 0;
            for (int i = 0; i < 80; ++i) {
                const GymFight f = Gym_RunFight(sp, cfg, 1000u + (uint32_t)i);
                sh += f.strikes[0]; for (int k = 0; k < 4; ++k) st += f.strikes[k];
            }
            return st ? (float)sh / (float)st : 0.0f; // share landing whole
        };
        const float newCirc = rate(circler, false), newFlat = rate(plain, false), oldCirc = rate(circler, true), oldFlat = rate(plain, true);
        c.gt("circling gains more vs the facing bot", (newCirc - newFlat) - (oldCirc - oldFlat), 0.03);
        return true;
    });
}
