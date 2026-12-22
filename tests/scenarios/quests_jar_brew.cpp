// magic/quest-jar-brew (#3771): with the Arcane line done up to the research table, a mana siphon filling a jar finishes a7
// and a cauldron brewing a draught finishes a8; a team's book counts both from TeamQuests_Made (a server's claimed machines).
#include "scenario.h"
#include "buildtool.h"
#include "factory.h"
#include "magic.h"
#include "magicmachines.h"
#include "manafield.h"
#include "plots.h"
#include "questtree.h"
#include "survival.h"
#include "teamquests.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>
#include <memory>
#include <string>
#include <vector>

namespace {
Plot* plot = nullptr;
int siphon = -1, cauldron = -1;
std::string jar;
int Count(const std::vector<std::pair<std::string, int>>& slots, const std::string& item) { int n = 0; for (const auto& [id, k] : slots) if (id == item) n += k; return n; }
}

SCENARIO("magic/quest-jar-brew") {
    s.tags = { "quests", "magic", "machines", "factory" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_MAGIC", "1" } };
    s.timeout = 240.0;
    s.step("the Arcane line done up to the research table", 15.0, [](ScenarioCtx& c) {
        if (c.T < 1.0) return false;
        for (const char* e : { "arcane_find", "arcane_read", "arcane_sight", "arcane_node", "arcane_table" }) QuestBook_Count(e);
        QuestBook_Count("arcane_study", 3.0);
        QuestBook_Count("arcane_kinds", 3.0);
        QuestBook_Update();
        c.check("a6 done", QuestTree_IsDone("a6"));
        c.check("a7 not done before a jar", !QuestTree_IsDone("a7"));
        const int team = 9001; // (a book of its own: no such team in the world)
        TeamQuests_Made(team, "jar_fire", 1.0);
        TeamQuests_Made(team, "potion_cleansing", 1.0);
        const std::string book = TeamQuests_Text(team);
        c.check("a team's book counts the jar and the draught", book.find("arcane_jar") != std::string::npos && book.find("arcane_brew") != std::string::npos);
        return true;
    });
    s.step("the siphon fills a jar; a7 counts", 90.0, [](ScenarioCtx& c) {
        if (siphon < 0) {
            const ManaField* f = Magic_Field(c.world);
            if (!c.check("the mana field (RAYLIBGAME_MAGIC)", f != nullptr)) return true;
            std::vector<ManaNode> nodes;
            const Vector3 start = c.spawnDirLocal();
            f->nodesNear(start, 3000.0f, nodes);
            if (!c.check("a node within 3 km of the start", !nodes.empty())) return true;
            const ManaNode* best = &nodes[0];
            for (const ManaNode& n : nodes) if (Vector3DotProduct(n.dir, start) > Vector3DotProduct(best->dir, start)) best = &n;
            const Vector3 ground = Vector3Scale(best->dir, c.field->radius + c.field->elevation(best->dir) + 0.05f);
            jar = MagicMachines_SiphonJar(*f, ground);
            c.check("the node has a jar", jar != "jar_none", jar);
            terrainTool.creative = true;
            if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
            plot = c.body->plots->plotFor(ground, 0.0f, true);
            if (!c.check("siphon placed", BuildTool_Place(*c.body, *plot, { PartType::ManaSiphon, { 0, 0, 0 }, 0 }, false))) return true;
            siphon = plot->partAt({ 0, 0, 0 });
            Factory::Sync(c.world);
            Factory::WaitTicks(3);
            Factory::SetSpeed(20);
            Factory::Insert(c.body->id, plot->id, siphon, "mana_jar", 4);
        }
        MagicMachines_Update(c.world, c.T);
        Factory::Sync(c.world);
        const int filled = Count(Factory::View(c.body->id, plot->id, siphon).outSlots, jar);
        c.waitingFor(TextFormat("%s: %d", jar.c_str(), filled));
        if (filled < 1) return false;
        c.check("arcane_jar counted", QuestBook_CountOf("arcane_jar") >= 1.0);
        return true;
    });
    s.step("the cauldron brews a draught; a7 and a8 done", 90.0, [](ScenarioCtx& c) {
        if (!c.check("a siphon stood", plot != nullptr)) return true;
        if (cauldron < 0) {
            if (!c.check("cauldron placed", BuildTool_Place(*c.body, *plot, { PartType::Cauldron, { 4, 0, 0 }, 0 }, false))) return true;
            cauldron = plot->partAt({ 4, 0, 0 });
            Factory::Sync(c.world);
            Factory::WaitTicks(3);
            Factory::Insert(c.body->id, plot->id, cauldron, "water", 2);
            Factory::Insert(c.body->id, plot->id, cauldron, "phial", 4);
            Factory::InsertFuel(c.body->id, plot->id, cauldron, "coal", 4);
            Factory::SetSpeed(20);
            for (const char* essence : { "essence_life", "essence_order" }) { // cleansing: life 2 + order 2, as from phials
                Factory::FluidMove m; m.hasTo = true; m.to = std::make_tuple(c.body->id, plot->id, cauldron); m.toWhich = 0; m.item = essence; m.count = 4; m.cap = 16;
                c.check("essence poured into the cauldron", Factory::MoveFluids({ m })[0] == 4, essence);
            }
        }
        Factory::Sync(c.world);
        const MachineView v = Factory::View(c.body->id, plot->id, cauldron);
        c.waitingFor(TextFormat("cauldron: %s -> %s", v.input.c_str(), v.output.c_str()));
        if (Count(v.outSlots, "potion_cleansing") < 1) return false;
        c.check("arcane_brew counted", QuestBook_CountOf("arcane_brew") >= 1.0);
        QuestBook_Update();
        c.check("a7 done", QuestTree_IsDone("a7"));
        c.check("a8 done", QuestTree_IsDone("a8"));
        Factory::SetSpeed(1);
        return true;
    });
}
