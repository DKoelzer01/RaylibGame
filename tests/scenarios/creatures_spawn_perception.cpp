// creatures/no-spawn-in-perception (#3692, decisions.md "Herds spawn away from players"): no herd animal appears within
// 80 m of the player. The player first notes where a herd spawned, then stands on that spot and lets its tile be decided
// again (Animals_Reset): without the distance rule that herd would appear around them.
#include "scenario.h"
#include "animals.h"
#include "player.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <algorithm>
#include <raymath.h>
#include <set>
#include <string>

namespace {
constexpr float kPerceptionM = 80.0f;    // GUESS (#3692), animals.cpp kHerdSpawnMinPlayerDistM
constexpr float kMaxSpawnElevM = 250.0f; // herds spawn only while the player is < 400 m above the field radius
constexpr double kWatchS = 5.0;          // sim s: several 1 s herd spawn checks

struct PerceptionState {
    Vector3 herd{};            // body-local: where an animal of the first pass stood
    std::set<uint64_t> seen;   // net ids already measured
    float nearest = 1e9f;      // closest first sighting to the player
};
PerceptionState P;

void StandAt(ScenarioCtx& c, Vector3 dirLocal) {
    player.flyMode = false; // no natural herds under a flying player
    player.spawnOn(c.world, *c.body, c.body->dirToWorld(dirLocal));
}
}

SCENARIO("creatures/no-spawn-in-perception") {
    s.tags = { "creatures" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 400.0;
    s.record = false;
    P = PerceptionState{};

    s.step("settle", 120.0, [](ScenarioCtx& c) { c.waitingFor("idle world"); return c.T >= 2.0 && WorldIdle(); });

    s.step("stand in a meadow", 60.0, [](ScenarioCtx& c) {
        const Vector3 dir = c.field->nearestDeepDir(c.field->findSpawnDir(c.body->seed),
            [&c](Vector3 d, float e) { return e < kMaxSpawnElevM && c.field->biomeAt(d, e) == Biome::Meadow; });
        StandAt(c, dir);
        return true;
    });

    s.step("settle in the meadow", 120.0, [](ScenarioCtx& c) {
        c.waitingFor("idle world at the meadow");
        if (c.t < 2.0 || !WorldIdle()) return false;
        Animals_Reset();
        Animals_SetNaturalSpawns(true);
        return true;
    });

    s.step("note where a herd spawned", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("a natural herd");
        if (Animals_Count() == 0) return false;
        P.herd = Animals_Position(0);
        c.note("herd animal of the first pass at " + std::to_string(Vector3Distance(P.herd, c.body->toLocalOf(player.position, c.world.renderOrigin))) + " m");
        Animals_SetNaturalSpawns(false);
        StandAt(c, Vector3Normalize(P.herd));
        return true;
    });

    s.step("settle on the herd spot", 120.0, [](ScenarioCtx& c) {
        c.waitingFor("idle world at the herd spot");
        if (c.t < 2.0 || !WorldIdle()) return false;
        const float off = Vector3Distance(P.herd, c.body->toLocalOf(player.position, c.world.renderOrigin));
        c.lt("player stands on the herd spot (m)", off, 10.0); // GUESS; else the test proves nothing
        Animals_Reset();
        Animals_SetNaturalSpawns(true);
        return true;
    });

    s.step("watch the spawns", kWatchS + 60.0, [](ScenarioCtx& c) {
        const Vector3 me = c.body->toLocalOf(player.position, c.world.renderOrigin);
        for (int i = 0; i < Animals_Count(); ++i) // first sighting only: walking closer later is not a spawn
            if (Animals_Body(i) == c.body->name && P.seen.insert(Animals_NetId(i)).second)
                P.nearest = std::min(P.nearest, Vector3Distance(Animals_Position(i), me));
        if (c.t < kWatchS) return false;
        c.metric("animals spawned around the player", (double)P.seen.size(), "", false);
        c.gt("animals spawned (the check is not vacuous)", (double)P.seen.size(), 0.5);
        c.gt("nearest spawn distance (m)", P.nearest, kPerceptionM - 0.5); // 0.5 m: one frame of walking
        return true;
    });
}
