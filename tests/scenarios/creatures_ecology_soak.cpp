// creatures/ecology-soak (#3692): stand the player in a biome patch and soak natural spawns; report-only metrics
// plus two asserts. ONE scenario per CI job: five 180-sim-second soaks in ONE run overran the 600 s wall limit, and
// the 180-s soak alone did too (fix1 job 20261211-210023418-b09c: killed at wall 600 s with the soak step at
// t=168 of 180 sim s; the sandbox ran ~2.8 wall s per sim s on average, ~4.3 near the soak end).
#include "scenario.h"
#include "animals.h"
#include "player.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <algorithm>
#include <string>

namespace {
// GUESS: 30 sim seconds so ONE scenario fits well under 400 s wall in the code_worker test (its whole command runs
// under timeout 600 s, tools/llm-bench/bin/testcmd.sh). Measured in the sandbox (fix1 job above, -O1): settle+find
// took ~56 sim s and the soak step's wall/sim ratio grew from ~1.6 to ~4.3 as the population rose, world work
// holding nearly every sim second. 30 sim s of soak + ~56 sim s of settle/find ~ 90-110 sim s total -> ~200-350 s
// wall at those ratios. The nightly/runner can raise it after measuring.
constexpr double kSoakSimS = 30.0; // sim seconds the player stands in the biome patch

struct SoakState { bool found = false; double pop10 = 0, pop20 = 0, popEnd = 0, maxPop = 0; int popMark = 0; };
SoakState Soak;

static bool SpeciesIn(Biome b) {
    // animals.txt biomes column: woolback Meadow/Forest/Taiga; plains_runner Savanna/Meadow/Badlands/Desert;
    // thornback Badlands/Desert/Savanna/Taiga — every one of these five holds a species.
    return b == Biome::Meadow || b == Biome::Forest || b == Biome::Savanna || b == Biome::Desert || b == Biome::Taiga;
}

void Build(ScenarioDef& s, Biome b) {
    s.tags = { "creatures" };
    s.world = ScenarioWorld::Planet;
    // GUESS: sim seconds for the whole scenario (#1054: sim time, wall backstop 4x, RAYLIBGAME_SCENARIO_WALL_X):
    // the step deadlines' worst case settle 120 + find 60 + soak (kSoakSimS + 20) = 230, plus margin. Keep it
    // consistent with kSoakSimS: raise both together.
    s.timeout = 250.0;
    s.record = false;

    s.step("settle", 120.0, [](ScenarioCtx& c) { c.waitingFor("idle world"); return c.T >= 2.0 && WorldIdle(); });

    s.step("find the biome and stand there", 60.0, [b](ScenarioCtx& c) {
        const Vector3 dir = c.field->nearestBiomeDir(c.field->findSpawnDir(c.body->seed), b);
        if (c.field->biomeAt(dir, c.field->elevation(dir)) != b) {
            Soak.found = false;
            c.note(std::string("no patch of ") + BiomeName(b) + " found (skipped)");
            return true;
        }
        Soak.found = true;
        Animals_Reset();                // start from no animals: the soak counts natural spawns only
        Animals_SetNaturalSpawns(true);
        player.flyMode = false;         // no natural herds under a flying player (animals.cpp)
        player.spawnOn(c.world, *c.body, c.body->dirToWorld(dir));
        return true;
    });

    s.step("soak", kSoakSimS + 20.0, [b](ScenarioCtx& c) {
        if (!Soak.found) return true;   // no patch of this biome: noted and skipped above, no checks here
        int n = 0;
        for (int i = 0; i < Animals_Count(); ++i) if (Animals_Body(i) == c.body->name) ++n;
        const double count = (double)n;
        Soak.maxPop = std::max(Soak.maxPop, count);
        // Records for the shorter 30-sim-second soak (fix1 recorded at 30/90/180 s, which never fit the wall limit):
        if (Soak.popMark == 0 && c.t >= 10.0) { Soak.pop10 = count; Soak.popMark = 1; }      // GUESS: first record 10 s in
        else if (Soak.popMark == 1 && c.t >= 20.0) { Soak.pop20 = count; Soak.popMark = 2; } // GUESS: second record 20 s in
        else if (Soak.popMark == 2 && c.t >= kSoakSimS) { Soak.popEnd = count; Soak.popMark = 3; }
        if (c.t < kSoakSimS) return false;
        c.metric("population at 10 s", Soak.pop10, "", false);
        c.metric("population at 20 s", Soak.pop20, "", false);
        c.metric("population at soak end", Soak.popEnd, "", false);
        c.metric("max population", Soak.maxPop, "", false);
        if (SpeciesIn(b)) c.gt("population at soak end", Soak.popEnd, 0.5); // GUESS: herds of 2+ animals must still be there
        else c.note("no species lives here");
        c.lt("max population", Soak.maxPop, 200.0); // GUESS blow-up bound: one biome patch must not hold 200 animals
        return true;
    });
}
}

SCENARIO("creatures/ecology-soak-meadow") { Build(s, Biome::Meadow); }
SCENARIO("creatures/ecology-soak-forest") { Build(s, Biome::Forest); }
SCENARIO("creatures/ecology-soak-savanna") { Build(s, Biome::Savanna); }
SCENARIO("creatures/ecology-soak-desert") { Build(s, Biome::Desert); }
SCENARIO("creatures/ecology-soak-taiga") { Build(s, Biome::Taiga); }
