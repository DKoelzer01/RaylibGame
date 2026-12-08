// playtest/act-machine (#3097, AI playtesters #3086): the playtester's machine verbs through PtAct_Begin/Step, one frame at
// a time as the run loop drives them (plan row 5): place a campfire at home, insert a crucible mould and a log as fuel,
// light it, wait for the firing, take the fired crucible; then the failure codes (no_machine, not_carried).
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
DVec3 homeSet{}; // DBG
// Run the action of this stage; note its result; false while it runs.
bool RunAct(ScenarioCtx& c, const PtAction& a) {
    c.note("DBG T=" + std::to_string(c.T) + " from home " + std::to_string((c.body->toLocalD(LocalSession().player.position) - homeSet).length()));
    if (!Drive(a, r, c.world)) return false;
    c.note(a.verb + " " + a.a + " " + a.b + ": ok=" + std::to_string(r.ok) + " code=" + r.code + " text=" + r.text +
           " gained=" + std::to_string(r.gained) + " game s=" + std::to_string(r.gameSeconds));
    return true;
}
} // namespace

SCENARIO("playtest/act-machine") {
    s.tags = { "playtest", "local" };
    s.world = ScenarioWorld::Planet; s.seed = 42;
    s.env = { { "RAYLIBGAME_FACTORY_LOCKSTEP", "1" } };
    s.timeout = 120.0;
    s.step("home plot and a campfire placed", 15.0, [](ScenarioCtx& c) {
        c.waitingFor("the place to finish");
        // Home where the player has come to rest: the sandbox moves the spawn ~38 m in its first seconds.
        static DVec3 last{}; static double stillSince = 0;
        static bool given = false; if (!given) { given = true; inventory.add("campfire", 1); inventory.add("crucible_mold", 1); inventory.add("oak_log", 2); }
        const DVec3 now = c.body->toLocalD(LocalSession().player.position);
        if ((now - last).length() > 0.05) { last = now; stillSince = c.T; }
        if (stage == 0 && (c.T < 1.0 || c.T - stillSince < 0.5)) return false;
        if (stage == 0) {
            Planetoid* b = c.body;
            if (!b->plots) b->plots = std::make_unique<PlotSet>();
            const Vector3 home = b->toLocalOf(LocalSession().player.position, c.world.renderOrigin);
            // The workshop plot 3 m beside the player (as progression_test.cpp:910-914), not under the player's feet: a
            // machine placed in the player's own cell pushed the player ~38 m out.
            const Vector3 up = Vector3Normalize(home);
            const Vector3 side = Vector3Normalize(Vector3CrossProduct(up, { 0, 1, 0 }));
            Plot* plot = b->plots->plotFor(Vector3Add(home, Vector3Scale(side, 3.0f)), 0.0f, true);
            c.check("home plot made", plot != nullptr);
            if (!plot) return true;
            homeSet = b->toLocalD(LocalSession().player.position);
            PtAct_SetHome(b, (int)plot->id, homeSet);
            stage = 1; static double t0 = 0; (void)t0;
        }
        { static double tPlot = -1; if (tPlot < 0) tPlot = c.T; { const DVec3 d = c.body->toLocalD(LocalSession().player.position) - homeSet; const double rad = c.body->toLocalD(LocalSession().player.position).length() - homeSet.length(); c.note("DBG pre T=" + std::to_string(c.T) + " from home " + std::to_string(d.length()) + " radial " + std::to_string(rad) + " grounded " + std::to_string(LocalSession().player.grounded)); } if (c.T - tPlot < 0.5) return false; }
        if (!RunAct(c, { "place", "campfire", "", 1 })) return false;
        c.check("place campfire ok", r.ok);
        c.check("the run's machine table names it", !PtAct_Machines().empty() && PtAct_Machines()[0].first == "campfire");
        return true;
    });
    s.step("insert the mould and a log as fuel, light it", 15.0, [](ScenarioCtx& c) {
        if (stage == 1) { if (!RunAct(c, { "insert", "campfire", "crucible_mold", 1 })) return false; c.check("insert crucible_mold ok", r.ok); stage = 2; }
        if (stage == 2) { if (!RunAct(c, { "insert", "campfire", "any_log fuel", 1 })) return false; c.check("insert any_log as fuel ok", r.ok); stage = 3; }
        if (stage == 3) { if (!RunAct(c, { "use", "campfire", "light", 1 })) return false; c.check("use campfire light (or already lit)", r.ok || r.code == "nothing_to_do"); stage = 4; }
        return true;
    });
    s.step("wait for the firing and take the crucible", 60.0, [](ScenarioCtx& c) {
        if (stage == 4) { if (!RunAct(c, { "wait", "campfire", "", 300 })) return false; c.check("wait ok", r.ok); stage = 5; }
        if (stage == 5) { if (!RunAct(c, { "take", "campfire", "", 1 })) return false; stage = 6; }
        c.check("take gained items", r.ok && r.gained >= 1);
        c.check("a fired crucible is carried", inventory.count("fired_crucible") >= 1);
        return true;
    });
    s.step("failure codes", 5.0, [](ScenarioCtx& c) {
        if (stage == 6) { if (!RunAct(c, { "insert", "kiln", "stone", 1 })) return false; c.check("insert into a kiln we lack: no_machine", r.code == "no_machine"); stage = 7; }
        if (stage == 7) { if (!RunAct(c, { "place", "kiln", "", 1 })) return false; c.check("place a kiln not carried: not_carried", r.code == "not_carried"); }
        return true;
    });
}
