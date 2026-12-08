// playtest/act-mine (#3098, AI playtesters #3086): the playtester's mine verb on the seed-42 planet, one PtAct_Step a frame
// (plan row 7): bare-handed mine any_stone -> need_tool; with a stone pickaxe held, mine any_stone 8 and mine clay 4, the
// result text labelled "oracle" with a distance; then goto spot (mine's last find).
#include "scenario.h"
#include "inventory.h"
#include "playersession.h"
#include "plots.h"
#include "ptaction.h"
#include "scene.h"
#include "world.h"
#include <raymath.h>
#include <string>

namespace {
// Run one action to its end, one PtAct_Step a frame (false while it is still going).
bool Drive(const PtAction& a, PtResult& r, Scene& s) {
    static bool begun = false;
    if (!begun) { begun = true; r = PtResult{}; PtAct_Begin(a); }
    if (!PtAct_Step(s, r)) return false;
    begun = false;
    return true;
}
PtResult r;
int stage = 0;
// Run the action of this stage; note its result; false while it runs.
bool RunAct(ScenarioCtx& c, const PtAction& a) {
    if (!Drive(a, r, c.world)) return false;
    c.note(a.verb + " " + a.a + " " + a.b + ": ok=" + std::to_string(r.ok) + " code=" + r.code + " text=" + r.text +
           " gained=" + std::to_string(r.gained) + " game s=" + std::to_string(r.gameSeconds));
    return true;
}
} // namespace

SCENARIO("playtest/act-mine") {
    s.tags = { "playtest", "local" };
    s.world = ScenarioWorld::Planet;
    s.seed = 42;
    s.timeout = 600.0;
    s.step("home set where the spawn settles", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("the player to stand still for 3 s");
        // The spawn is lifted ~38 m once in the first seconds (#3133): take home after 3 s without moving.
        static DVec3 last{}; static double stillSince = 0;
        const DVec3 now = c.body->toLocalD(LocalSession().player.position);
        if ((now - last).length() > 0.05) { last = now; stillSince = c.T; }
        if (c.T < 1.0 || c.T - stillSince < 3.0) return false;
        Planetoid* b = c.body;
        if (!b->plots) b->plots = std::make_unique<PlotSet>();
        const Vector3 home = b->toLocalOf(LocalSession().player.position, c.world.renderOrigin);
        const Vector3 up = Vector3Normalize(home);
        const Vector3 side = Vector3Normalize(Vector3CrossProduct(up, { 0, 1, 0 }));
        Plot* plot = b->plots->plotFor(Vector3Add(home, Vector3Scale(side, 3.0f)), 0.0f, true);
        c.check("home plot made", plot != nullptr);
        if (plot) PtAct_SetHome(b, (int)plot->id, now);
        return true;
    });
    s.step("bare-handed mine any_stone: need_tool", 60.0, [](ScenarioCtx& c) {
        c.waitingFor("the mine result");
        if (!RunAct(c, { "mine", "any_stone", "", 1 })) return false;
        c.check("bare-handed mine any_stone 1: need_tool", r.code == "need_tool");
        stage = 1;
        return true;
    });
    s.step("stone pickaxe: mine any_stone 8", 240.0, [](ScenarioCtx& c) {
        c.waitingFor("stone");
        // A stone pickaxe is a composed tool_pickaxe with a stone head (#1449): craft it from its parts, as a player does.
        if (stage == 1) { inventory.add("stone_pick_head", 1); inventory.add("oak_planks", 2); inventory.add("fibre", 2); stage = 2; }
        if (stage == 2) { if (!RunAct(c, { "craft", "stone_pickaxe", "", 1 })) return false; c.check("craft stone_pickaxe gained 1", r.ok && r.gained == 1); stage = 3; }
        if (stage == 3) { if (!RunAct(c, { "equip", "stone_pickaxe", "", 1 })) return false; c.check("equip stone_pickaxe ok", r.ok); stage = 4; }
        if (!RunAct(c, { "mine", "any_stone", "", 8 })) return false;
        c.check("mine any_stone 8 ok", r.ok);
        c.check("mine any_stone gained >= 8", r.gained >= 8);
        c.check("mine spent game time", r.gameSeconds > 0);
        stage = 5;
        return true;
    });
    s.step("mine clay 4, by oracle", 240.0, [](ScenarioCtx& c) {
        c.waitingFor("clay");
        if (!RunAct(c, { "mine", "clay", "", 4 })) return false;
        c.check("mine clay 4 ok", r.ok);
        c.check("mine clay gained >= 4", r.gained >= 4);
        c.check("the result says oracle", r.text.find("oracle") != std::string::npos);
        c.check("the result gives a distance in m", r.text.find(" m") != std::string::npos);
        stage = 5;
        return true;
    });
    s.step("goto spot clay", 120.0, [](ScenarioCtx& c) {
        if (!RunAct(c, { "goto", "spot", "clay", 1 })) return false;
        c.check("goto spot ok", r.ok);
        return true;
    });
}
