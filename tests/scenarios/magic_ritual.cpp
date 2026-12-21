// magic/ritual (#1259 step 5): with RAYLIBGAME_MAGIC on, in the sandbox: a transmutation circle is placed on the ground
// through the build tool at the spawn, the team's tome page unlocks the rite, the shipped table loads, the reagents the
// player carries are enough to stand at the circle, and starting purification there adds the 2 burden toll and cures 50
// (burden 60 -> 12), spends the aether essence and counts the quest once.
#include "scenario.h"
#include "buildtool.h"
#include "inventory.h"
#include "magicsight.h"
#include "playersession.h"
#include "plots.h"
#include "ritual.h"
#include "tome.h"
#include "playerrecord.h"
#include "survival.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>
#include <cmath>
#include <fstream>
#include <iterator>
#include <string>

SCENARIO("magic/ritual") {
    s.tags = { "magic", "ritual", "build", "factory" }; // "factory": the runner's scenario part that carries the magic ones
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_MAGIC", "1" } };
    s.timeout = 60.0;
    s.step("circle at spawn, reagents, page", 15.0, [](ScenarioCtx& c) {
        if (c.T < 1.0) return false;
        const Vector3 up = c.spawnDirLocal();
        const Vector3 ground = Vector3Scale(up, c.field->radius + c.field->elevation(up) + 0.05f);
        terrainTool.creative = true;
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        Plot* plot = c.body->plots->plotFor(ground, 0.0f, true);
        c.check("the circle is placed", BuildTool_Place(*c.body, *plot, { PartType::TransmutationCircle, { 0, 0, 0 }, 0 }, false));
        int team = Teams_Of(PlayerId_Local());
        if (!team) team = Teams_CreateSolo(PlayerId_Local(), "Player");
        Tome_Load();
        Tome_Team(team).Grant("circle_rituals");
        c.check("purification is unlocked", Ritual_Unlocked("purification"));
        std::ifstream in("resources/data/rituals.txt");
        std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
        std::string err;
        c.check("the shipped table loads", Ritual_LoadText(text, err), err);
        LocalSession().inventory.add("essence_aether", 8);
        LocalSession().inventory.add("essence_life", 8);
        LocalSession().inventory.add("essence_rot", 1);
        c.check("the player stands at the circle", Ritual_NearSite(*c.body->plots, c.body->toLocalD(player.position)) == "circle"); // GUESS: the spawn ground is within kRitualRange of the circle placed there
        return true;
    });
    s.step("cures and counts", 5.0, [](ScenarioCtx& c) {
        MagicPlayerState& m = LocalSession().magic;
        m.burden = 60.0f;
        const double q0 = QuestBook_CountOf("arcane_ritual");
        std::string why;
        c.check("purification starts", Ritual_StartLocal(c.world, "purification", "circle", 0.5f, why), why);
        c.check("burden 60 + 2 toll - 50 cure = 12", fabsf(m.burden - 12.0f) < 0.01f, TextFormat("%.1f", m.burden));
        c.check("the aether essence is spent", LocalSession().inventory.count("essence_aether") == 0);
        c.check("arcane_ritual counted once", QuestBook_CountOf("arcane_ritual") == q0 + 1.0);
        return true;
    });
}
