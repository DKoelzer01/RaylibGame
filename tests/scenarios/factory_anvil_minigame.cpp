// factory/anvil-minigame (#1613 slice 3): the forging minigame at the anvil, through the calls the play layer makes (the keys and
// the HUD grid are not driven here: the sandbox has no display) in the sandbox:
//   session:  an iron ingot put on with a hammer head picked starts a forge session (Factory::ForgeSession) on the head's pattern;
//   strokes:  ForgePlay_Update with RMB pressed plays the player's stroke (BuildTool_StrokeAnvil -> Factory::ForgeStroke) and pays
//             Smithing XP (forge_stroke);
//   by hand:  the solver's strokes played one by one as the player's leave the head unfinished until ForgeFinish; the head then
//             comes out Fine (110 and over) under the bronze anvil's cap 118, and the player's skill cap applies (105 at level 1).
#include "scenario.h"
#include "buildtool.h"
#include "factory.h"
#include "forgeplay.h"
#include "inventory.h"
#include "itemdata.h"
#include "playersession.h"
#include "plots.h"
#include "skills.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>
#include <string>

namespace {
Plot* plot = nullptr;
uint64_t bodyId = 0;
int anvil = -1;
int stage = 0;
double at = 0.0;
size_t next = 0;
std::vector<ForgeMove> plan;
double xp0 = 0.0;
}

SCENARIO("factory/anvil-minigame") {
    s.tags = { "factory" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 200.0;
    s.step("an anvil with an iron ingot and a head's pattern picked", 10.0, [](ScenarioCtx& c) {
        if (c.T < 1.0) return false;
        terrainTool.creative = true; // no hammer to craft: the gate and the wear are the unit tests' and buildtool's
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 p = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 2.0f)));
        const Vector3 ground = Vector3Scale(p, c.field->radius + c.field->elevation(p) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        bodyId = c.body->id;
        if (!c.check("placed", BuildTool_Place(*c.body, *plot, { PartType::Anvil, { 0, 0, 0 }, 0, 0 }, false))) return true;
        anvil = plot->partAt({ 0, 0, 0 });
        inventory.add("iron_ingot", 1);
        c.camera(plot->toBody({ 0.5f, 1.4f, -1.1f }), plot->toBody({ 0.5f, 0.6f, 0.5f }), plot->up);
        Factory::Sync(c.world);
        Factory::View(bodyId, plot->id, anvil);
        Factory::SetPick(bodyId, plot->id, anvil, "iron_hammer_head");
        Factory::SetSmithingSkillCap(Skills_SmithingCap(Skills_Level(LocalSession().skills, "smithing")));
        return true;
    });
    s.step("the ingot on: a session on the head's pattern", 10.0, [](ScenarioCtx& c) {
        Factory::Sync(c.world);
        Factory::View(bodyId, plot->id, anvil);
        if (stage == 0) {
            if (c.t < 0.5) return false;
            c.check("the ingot is put on", BuildTool_AnvilRmb(bodyId, plot->id, anvil, "iron_ingot") == AnvilRmb::Put);
            stage = 1; return false;
        }
        Factory::ForgeSessionView v;
        if (!Factory::ForgeSession(bodyId, plot->id, anvil, v)) return false;
        c.check("the head's pattern", v.pattern && v.pattern->id == "hammer_head", v.pattern ? v.pattern->id : "none");
        c.eq("the bronze anvil's cap", v.anvilCap, 118);
        c.eq("no stroke yet", v.state.strokes, 0);
        plan = Forge_Solve(*v.pattern, v.metalTier);
        c.note("the solver's plan is " + std::to_string(plan.size()) + " strokes");
        xp0 = LocalSession().skills.xp["smithing"];
        stage = 0;
        return true;
    });
    s.step("RMB plays the player's stroke and pays Smithing XP", 10.0, [](ScenarioCtx& c) {
        Factory::Sync(c.world);
        Factory::View(bodyId, plot->id, anvil);
        if (stage == 0) {
            c.check("a session is the player's to play", ForgePlay_Update(bodyId, plot->id, anvil, true, true, true));
            stage = 1; at = c.t; return false;
        }
        if (c.t < at + 0.5) return false;
        c.check("Smithing XP was paid", LocalSession().skills.xp["smithing"] > xp0, std::to_string(LocalSession().skills.xp["smithing"]));
        stage = 0;
        return true;
    });
    s.step("the head is not done until the player says so, then comes out Fine", 120.0, [](ScenarioCtx& c) {
        Factory::Sync(c.world);
        Factory::View(bodyId, plot->id, anvil);
        if (stage == 0) { // the solver's strokes, one a tenth of a second, played as the player's
            if (c.t > at + 0.1 && next < plan.size()) {
                bool played = false;
                BuildTool_StrokeAnvil(bodyId, plot->id, anvil, plan[next], &played);
                if (played) ++next;
                at = c.t;
            }
            if (next < plan.size()) return false;
            if (c.t < at + 1.0) return false;
            c.check("every stroke has been played but the piece is not finished", Factory::Workpiece(bodyId, plot->id, anvil) != "iron_hammer_head");
            Factory::ForgeSessionView v;
            c.check("the session is still there", Factory::ForgeSession(bodyId, plot->id, anvil, v));
            c.check("the grid has been worked", v.state.strokes > 0, std::to_string(v.state.strokes));
            c.check("finished", Factory::ForgeFinish(bodyId, plot->id, anvil));
            stage = 1; at = c.t; return false;
        }
        if (stage == 1) {
            if (Factory::Workpiece(bodyId, plot->id, anvil) != "iron_hammer_head") { if (c.t > at + 15.0) c.check("the head came out", false); return false; }
            c.keepCapture("the forged head on the anvil (#1613)");
            c.check("taken off", BuildTool_AnvilRmb(bodyId, plot->id, anvil, "") == AnvilRmb::Took);
            stage = 2; at = c.t; return false;
        }
        if (c.t < at + 0.5) return false;
        int q = -1;
        for (const InvSlot& sl : inventory.grid()) if (!sl.empty() && sl.id == "iron_hammer_head" && sl.hasData()) q = ItemData::GetInt(sl.data, "q", 100);
        c.check("the head carries a forged quality", q >= 0);
        c.check("Fine, not Common (110 and over)", q >= 110 || Factory::SmithingSkillCap() < 110, std::to_string(q));
        c.check("under the bronze anvil's cap", q <= 118, std::to_string(q));
        c.check("and the player's skill cap (105 at Smithing 1)", q <= Factory::SmithingSkillCap(), std::to_string(q));
        return true;
    });
}
