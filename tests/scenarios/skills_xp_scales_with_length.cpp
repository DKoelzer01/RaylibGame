// skills/xp-scales-with-length (#4284): the world length preset scales the XP the world pays and a research node's unit
// cost, measured through the game's own code: an excavation stroke (Skills_Event on a fresh SkillState) and the shipped
// table's wire_drawing node (tier 3, units 20) finished unit by unit at each preset.
#include "scenario.h"
#include "research.h"
#include "skills.h"

SCENARIO("skills/xp-scales-with-length") {
    s.tags = { "skills" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 60.0;
    s.record = false; // (numbers only: nothing to watch)
    s.step("the length preset scales XP and research cost", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("the player standing in the world");
        if (c.T < 1.0) return false;
        // 1. The world's XP rate times the preset's factor, on the XP a single stroke pays.
        worldXpRate = 2.0f;
        const WorldLength lengths[] = { WorldLength::Short, WorldLength::Normal, WorldLength::Long };
        const float factors[] = { 0.6f, 1.0f, 1.5f };
        for (int k = 0; k < 3; ++k) {
            World_SetLength(lengths[k]);
            SkillState s;
            Skills_Event(s, "rock_stroke", 1.0, worldXpRate);
            c.near(TextFormat("%s: excavation XP = 2 x factor", lengths[k] == WorldLength::Short ? "short" : lengths[k] == WorldLength::Long ? "long" : "normal"),
                   s.xp["excavation"], 2.0 * factors[k], 1e-6);
        }
        // 2. The research table, then the same preset on a node's unit cost.
        c.waitingFor("the research table");
        if (!Research_Find("wire_drawing")) return false;
        const int needs[] = { 12, 20, 30 }; // (Short 0.6 x 20, Normal, Long 1.5 x 20 units)
        for (int k = 0; k < 3; ++k) {
            World_SetLength(lengths[k]);
            const int need = needs[k];
            ResearchState rs; rs.queue = { "wire_drawing" };
            Research_AddUnits(rs, 3, need - 1);
            c.eq(TextFormat("%s: wire_drawing units one short of the preset's cost", lengths[k] == WorldLength::Short ? "short" : lengths[k] == WorldLength::Long ? "long" : "normal"), rs.progress.at("wire_drawing"), need - 1);
            c.eq("... and it is not done yet", (double)rs.done.count("wire_drawing"), 0.0);
            Research_AddUnits(rs, 3, 1);
            c.eq("... the last unit finishes it", (double)rs.done.count("wire_drawing"), 1.0);
        }
        // 3. The globals back the way the game left them.
        worldXpRate = 1.0f;
        World_SetLength(WorldLength::Normal);
        return true;
    });
}
