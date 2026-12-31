// creatures/ecology-soak (#3692): soak natural herds around a player standing in one biome; two asserts, one scenario per job.
#include "scenario.h"
#include "animals.h"
#include "player.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <algorithm>
#include <map>
#include <raymath.h>
#include <set>
#include <string>

namespace {
// GUESS: 30 sim s keeps ONE scenario under the 400 s wall cap; the runner can raise it.
constexpr double kSoakSimS = 30.0;
// (#3692) animals.cpp:1756 spawns herds only while the player is < 400 m above the field radius, so pick
// patches below 250 m: a mountain meadow would soak nothing.
constexpr float kMaxSpawnElevM = 250.0f;
// (#3692) SpawnHerds rolls each 256 m tile once, no time salt (animals.cpp:624-626), so an idle player can miss the
// whole ring. An empty 10 s mark relocates kRelocateM (> the 128 m scan step, animals.cpp:619-620) to a fresh
// same-biome spot; kMaxAttempts attempts.
constexpr int kMaxAttempts = 3;
constexpr float kRelocateM = 200.0f;
constexpr float kStuckS = 2.0f; // GUESS: animals.cpp turns harder past 2 s without progress
constexpr float kMeetM = 80.0f; // GUESS: "met a player" = came this close (the player stands still here)

struct SoakState {
    bool found = false;
    double pop10 = 0, pop20 = 0, popEnd = 0, maxPop = 0;
    int popMark = 0;
    int attempt = 1;           // (#3692) tries at a spot; relocate while < kMaxAttempts
    bool relocating = false;   // (#3692) spawnOn done at the fresh spot, reset not yet run
    double attemptStart = 0.0; // (#3692) c.t when this attempt began counting
    Vector3 curDir{ 0, 1, 0 }; // (#3692) standing spot; relocation measures from it
    std::set<uint64_t> seen, stuck, met; // (#3692) net ids this attempt: all, ever stuck, ever near the player
};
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
    Soak = SoakState{};
    s.timeout = 400.0; // wall s for the whole scenario (#3692: 3 attempts)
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
        Soak.curDir = dir; // (#3692) relocation measures from here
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

    // (#3692) SpawnHerds rolls each 256 m tile once with no time salt (animals.cpp:624-626, kTileSize :577): an idle
    // player can miss the whole ring. An empty 10 s mark relocates kRelocateM to a fresh same-biome spot, waits the
    // streaming out, resets the animals (Animals_Reset clears the spent tiles, animals.cpp:968) and re-soaks.
    s.step("soak", kSoakSimS * 3.0 + 120.0, [b](ScenarioCtx& c) {
        if (!Soak.found) return true;
        if (Soak.relocating) { // (#3692) wait out the streaming, then restart this attempt
            c.waitingFor("idle world at the fresh spot");
            if (c.t >= Soak.attemptStart + 2.0 && WorldIdle()) {
                Animals_Reset();
                Animals_SetNaturalSpawns(true);
                Soak.attemptStart = c.t; // the new attempt's soak clock
                Soak.seen.clear(); Soak.stuck.clear(); Soak.met.clear();
                Soak.popMark = 0; Soak.pop10 = 0; Soak.pop20 = 0; // maxPop keeps the old maximum
                Soak.relocating = false;
            }
            return false;
        }
        int n = 0;
        const Vector3 me = c.body->toLocalOf(player.position, c.world.renderOrigin);
        for (int i = 0; i < Animals_Count(); ++i) {
            if (Animals_Body(i) != c.body->name) continue;
            ++n;
            const uint64_t id = Animals_NetId(i);
            Soak.seen.insert(id);
            if (Animals_StuckTime(i) > kStuckS) Soak.stuck.insert(id);
            if (Vector3Distance(Animals_Position(i), me) < kMeetM) Soak.met.insert(id);
        }
        const double count = (double)n;
        Soak.maxPop = std::max(Soak.maxPop, count);
        if (Soak.popMark == 0 && c.t - Soak.attemptStart >= 10.0) {
            Soak.pop10 = count; Soak.popMark = 1; NoteSpecies(c, "10 s"); // GUESS: first record 10 s in
            if (count == 0 && Soak.attempt < kMaxAttempts) { // (#3692) the ring missed: relocate and retry
                const Vector3 prev = Soak.curDir;
                const float R = c.field->radius;
                const Vector3 d = c.field->nearestDeepDir(prev, [&](Vector3 q, float e) {
                    return e < kMaxSpawnElevM && c.field->biomeAt(q, e) == b &&
                        Vector3Distance(Vector3Scale(q, R), Vector3Scale(prev, R)) >= kRelocateM;
                });
                if (Vector3Distance(Vector3Scale(d, R), Vector3Scale(prev, R)) < kRelocateM) {
                    c.fail(std::string("no fresh ") + BiomeName(b) + " spot >= 200 m from the last one");
                    return true;
                }
                ++Soak.attempt;
                c.note(std::string("relocated: attempt ") + std::to_string(Soak.attempt) + " of " + std::to_string(kMaxAttempts) + "; " +
                    std::to_string(c.field->elevation(d)) + " m elevation");
                player.flyMode = false; // no natural herds under a flying player (animals.cpp:1746)
                player.spawnOn(c.world, *c.body, c.body->dirToWorld(d));
                Soak.curDir = d;
                Soak.attemptStart = c.t;
                Soak.relocating = true;
                return false;
            }
        } else if (Soak.popMark == 1 && c.t - Soak.attemptStart >= 20.0) { Soak.pop20 = count; Soak.popMark = 2; NoteSpecies(c, "20 s"); } // GUESS: second record 20 s in
        else if (Soak.popMark == 2 && c.t - Soak.attemptStart >= kSoakSimS) { Soak.popEnd = count; Soak.popMark = 3; NoteSpecies(c, "soak end"); }
        if (c.t - Soak.attemptStart < kSoakSimS) return false;
        c.metric("population at 10 s", Soak.pop10, "", false);
        c.metric("population at 20 s", Soak.pop20, "", false);
        c.metric("population at soak end", Soak.popEnd, "", false);
        c.metric("max population", Soak.maxPop, "", false);
        // (#3692) reported only: no agreed bounds yet.
        c.metric("population drift 10 s to end", Soak.popEnd - Soak.pop10, "", false);
        c.metric("stuck creatures", (double)Soak.stuck.size());
        c.metric("creatures that never met the player", (double)(Soak.seen.size() - Soak.met.size()));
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
