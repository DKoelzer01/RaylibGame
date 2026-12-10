// magic/tome-gate (#1348): with RAYLIBGAME_MAGIC on, a machine and a recipe a tome page lists (tome.txt "unlocks machine:<item>
// recipe:<output>") are locked until the team has written the page: the build tool's gate, the recipe's tome lock and its
// reason text, and the factory's locked outputs. Creative mode and an ordinary item stay free.
#include "scenario.h"
#include "inventory.h"
#include "recipebook.h"
#include "researchgate.h"
#include "researchtab.h"
#include "terraintool.h"
#include "tome.h"
#include <string>

SCENARIO("magic/tome-gate") {
    s.tags = { "magic", "alchemy", "machines", "factory" }; // "factory": the runner's scenario part that carries the magic ones
    s.world = ScenarioWorld::Sandbox;
    s.env = { { "RAYLIBGAME_MAGIC", "1" } };
    s.timeout = 30.0;
    s.step("the siphon and the mana jar recipe need the siphon page", 10.0, [](ScenarioCtx& c) {
        if (c.T < 1.0) return false;
        terrainTool.creative = false;
        TomeState& tome = Tome_Team(ResearchTab_Team());
        c.check("the siphon page is not written yet", !tome.Has("siphon"));
        c.check("the siphon is blocked without its page", ResearchGate_TomeBlocksPart(PartType::ManaSiphon));
        c.check("the mana jar recipe is blocked without it", ResearchGate_TomeBlocksRecipe("mana_jar"));
        c.check("the siphon's own item is blocked too", ResearchGate_TomeBlocksRecipe("mana_siphon"));
        c.check("a stone pickaxe is free", !ResearchGate_TomeBlocksRecipe("stone_pickaxe"));
        const Recipe* jar = nullptr;
        for (const Recipe& r : itemDB.recipes()) if (r.output == "mana_jar") jar = &r;
        if (c.check("the mana jar has a recipe", jar != nullptr))
            c.check("the recipe book keeps it locked", !RecipeBook_Unlocked(*jar));
        terrainTool.creative = true;
        c.check("creative opens it", !ResearchGate_TomeBlocksPart(PartType::ManaSiphon) && !ResearchGate_TomeBlocksRecipe("mana_jar"));
        terrainTool.creative = false;
        tome.Grant("siphon");
        c.check("with the page the siphon is free", !ResearchGate_TomeBlocksPart(PartType::ManaSiphon));
        c.check("and the mana jar recipe", !ResearchGate_TomeBlocksRecipe("mana_jar") && !ResearchGate_TomeBlocksRecipe("mana_siphon"));
        c.check("the distillery still needs its own page", ResearchGate_TomeBlocksPart(PartType::Distillery));
        return true;
    });
}
