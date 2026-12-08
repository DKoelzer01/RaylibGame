// playtest/act-gather (#3098, AI playtesters #3086): the playtester's goto and gather verbs on the seed-42 planet, one
// PtAct_Step a frame as the run loop drives them (plan row 6): goto tree, gather tree 2; goto stone, gather stone 4;
// goto bush, gather bush 2; each with game time spent; then gather from far away -> not_near.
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
// goto <what>, then gather <what> n: checks both, true when done.
bool GotoGather(ScenarioCtx& c, int first, const char* what, int n) {
    const std::string w = what;
    if (stage == first) { if (!RunAct(c, { "goto", w, "", 1 })) return false; c.check("goto " + w + " ok", r.ok); stage = first + 1; }
    if (stage == first + 1) {
        if (!RunAct(c, { "gather", w, "", n })) return false;
        c.check("gather " + w + " " + std::to_string(n) + " ok", r.ok);
        c.check("gather " + w + " gained >= " + std::to_string(n), r.gained >= n);
        c.check("gather " + w + " spent game time", r.gameSeconds > 0);
        stage = first + 2;
    }
    return true;
}
} // namespace

SCENARIO("playtest/act-gather") {
    s.tags = { "playtest", "local" };
    s.world = ScenarioWorld::Planet;
    s.seed = 42;
    s.timeout = 400.0;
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
    s.step("goto tree, gather tree 2", 120.0, [](ScenarioCtx& c) { c.waitingFor("logs");
        return GotoGather(c, 0, "tree", 2); });
    s.step("goto stone, gather stone 4", 120.0, [](ScenarioCtx& c) { c.waitingFor("stone"); return GotoGather(c, 2, "stone", 4); });
    s.step("goto bush, gather bush 2", 120.0, [](ScenarioCtx& c) { c.waitingFor("fibre"); return GotoGather(c, 4, "bush", 2); });
    s.step("gather from far away: not_near", 10.0, [](ScenarioCtx& c) {
        // 50 m straight up from home is far from every plant.
        if (stage == 6) {
            DVec3 h = c.body->toLocalD(LocalSession().player.position);
            h = h * ((h.length() + 50.0) / h.length());
            LocalSession().player.placeAt(c.world, *c.body, (c.body->toWorldD(h) - c.world.renderOrigin).toFloat());
            stage = 7;
            return false;
        }
        if (!RunAct(c, { "gather", "tree", "", 1 })) return false;
        c.check("gather tree from 50 m: not_near", r.code == "not_near");
        return true;
    });
}
