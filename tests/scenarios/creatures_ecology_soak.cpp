// creatures/ecology-soak (#3692): soak natural herds around a player standing in one biome; two asserts, one scenario per job.
#include "scenario.h"
#include "animals.h"
#include "player.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <algorithm>
#include <map>
#include <string>

namespace {
// GUESS: 30 sim s keeps ONE scenario under the 400 s wall cap; the runner can raise it.
constexpr double kSoakSimS = 30.0;
// (#3692) animals.cpp:1756 spawns herds only while the player is < 400 m above the field radius, so pick
// patches below 250 m: a mountain meadow would soak nothing.
constexpr float kMaxSpawnElevM = 250.0f;

struct SoakState { bool found = false; double pop10 = 0, pop20 = 0, popEnd = 0, maxPop = 0; int popMark = 0; };
SoakState Soak;

static bool SpeciesIn(Biome b) {
    // animals.txt biomes: woolback Meadow/Forest/Taiga; plains_runner Savanna/Meadow/Badlands/Desert;
    // thornback Badlands/Desert/Savanna/Taiga.
    return b == Biome::Meadow || b == Biome::Forest || b == Biome::Savanna || b == Biome::Desert || b == Biome::Taiga;
}

// (#3692) per-species counts at a mark: a runner failure then says what stood there.
static void NoteSpecies(ScenarioCtx& c, const char* when) {
    std::map<std::string, int> per;
    for (int i = 0; i < Animals_Count(); ++i) ++per[Animals_SpeciesOf(i).second];
    std::string s = std::string("at ") + when + ": " + std::to_string(Animals_Count()) + " animals";
    for (const auto& kv : per) s += "; " + kv.first + "=" + std::to_string(kv.second);
    c.note(s);
}

void Build(ScenarioDef& s, Biome b) {
    s.tags = { "creatures" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 250.0; // wall s for the whole scenario
    s.record = false;

    s.step("settle", 120.0, [](ScenarioCtx& c) { c.waitingFor("idle world"); return c.T >= 2.0 && WorldIdle(); });

    s.step("find the biome and stand there", 60.0, [b](ScenarioCtx& c) {
        const Vector3 dir = c.field->nearestDeepDir(c.field->findSpawnDir(c.body->seed),
            [&c, b](Vector3 d, float e) { return e < kMaxSpawnElevM && c.field->biomeAt(d, e) == b; });
        if (c.field->biomeAt(dir, c.field->elevation(dir)) != b) {
            Soak.found = false;
            c.note(std::string("no patch of ") + BiomeName(b) + " under 250 m (skipped)");
            return true;
        }
        Soak.found = true;
        c.note(std::string("standing in ") + BiomeName(b) + " at " + std::to_string(c.field->elevation(dir)) + " m elevation");
        player.flyMode = false; // no natural herds under a flying player (animals.cpp:1746)
        player.spawnOn(c.world, *c.body, c.body->dirToWorld(dir));
        return true;
    });

    // (#3692) SpawnHerds spends each 128 m tile BEFORE Ground() runs (animals.cpp:624 before :642), and
    // Ground() fails while terrain around a fresh spawnOn is still streaming; resetting only after the world
    // is idle at the new spot means no tile is spent before the first spawn check can place a herd.
    // Animals_Reset clears animals AND spawnedTiles (animals.cpp:968).
    s.step("settle at the new spot", 120.0, [](ScenarioCtx& c) {
        if (!Soak.found) return true;
        c.waitingFor("idle world at the new spot");
        if (c.t >= 2.0 && WorldIdle()) {
            Animals_Reset(); // no animals, no spent tiles: the soak counts natural spawns only
            Animals_SetNaturalSpawns(true);
            return true;
        }
        return false;
    });

    s.step("soak", kSoakSimS + 20.0, [b](ScenarioCtx& c) {
        if (!Soak.found) return true;
        int n = 0;
        for (int i = 0; i < Animals_Count(); ++i) if (Animals_Body(i) == c.body->name) ++n;
        const double count = (double)n;
        Soak.maxPop = std::max(Soak.maxPop, count);
        if (Soak.popMark == 0 && c.t >= 10.0) { Soak.pop10 = count; Soak.popMark = 1; NoteSpecies(c, "10 s"); }      // GUESS: first record 10 s in
        else if (Soak.popMark == 1 && c.t >= 20.0) { Soak.pop20 = count; Soak.popMark = 2; NoteSpecies(c, "20 s"); } // GUESS: second record 20 s in
        else if (Soak.popMark == 2 && c.t >= kSoakSimS) { Soak.popEnd = count; Soak.popMark = 3; NoteSpecies(c, "soak end"); }
        if (c.t < kSoakSimS) return false;
        c.metric("population at 10 s", Soak.pop10, "", false);
        c.metric("population at 20 s", Soak.pop20, "", false);
        c.metric("population at soak end", Soak.popEnd, "", false);
        c.metric("max population", Soak.maxPop, "", false);
        if (SpeciesIn(b)) c.gt("population at soak end", Soak.popEnd, 0.5); // GUESS: herds of 2+ animals must still be there
        else c.note("no species lives here");
        c.lt("max population", Soak.maxPop, 200.0); // GUESS blow-up bound
        return true;
    });
}
}

SCENARIO("creatures/ecology-soak-meadow") { Build(s, Biome::Meadow); }
SCENARIO("creatures/ecology-soak-forest") { Build(s, Biome::Forest); }
SCENARIO("creatures/ecology-soak-savanna") { Build(s, Biome::Savanna); }
SCENARIO("creatures/ecology-soak-desert") { Build(s, Biome::Desert); }
SCENARIO("creatures/ecology-soak-taiga") { Build(s, Biome::Taiga); }
