// civ/hamlet: three settlers arrive at a founded base with three bedroom rooms and the game's own tick marks the
// Hamlet keystone (three settlers housed). Nothing is called by hand: only the arrival timer is made due, as
// civ/arrival-live does; the milestones update runs from the game tick.
#include "scenario.h"
#include "plots.h"
#include "researchgate.h"
#include "settlerarrival.h"
#include "settlerbody.h"
#include "world.h"
#include <raymath.h>

namespace {

// A closed 7 x 7 x 7 shell with an open gate and a bed: the bedroom role (settlements' housed rule).
void Bedroom(Plot& p, int ox, int oz) {
    for (int z = 0; z < 7; ++z)
        for (int y = 0; y < 7; ++y)
            for (int x = 0; x < 7; ++x)
                if ((x == 0 || y == 0 || z == 0 || x == 6 || y == 6 || z == 6) && !(x == 0 && y >= 2 && y <= 3 && z >= 2 && z <= 3))
                    p.place(Part{ PartType::Cube, { ox + x, y, oz + z }, 0, 0 });
    p.place(Part{ PartType::Gate, { ox, 2, oz + 2 }, 0, 0 });
    p.place(Part{ PartType::Bed, { ox + 1, 1, oz + 1 }, 0, 0 });
}
int Joined() {
    int n = 0;
    for (const Settler& s : Settlers()) n += s.waiting ? 0 : 1;
    return n;
}
bool HamletDone() {
    const TierMilestone* m = ResearchGate_Milestone(1);
    if (!m) return false;
    for (int i = 0; i < (int)m->lines.size(); ++i)
        for (const MilestoneOption& o : m->lines[i].options)
            if (o.kind == "settlers-housed" && o.count == 3)
                return ResearchGate_Team().milestoneDone.count({ 1, i }) != 0;
    return false;
}
}

SCENARIO("civ/hamlet") {
    s.tags = { "world", "civ" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 120.0;
    s.step("a founded base with three bedroom rooms", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle() || Settlers().empty()) return false;
        const Vector3 d = c.spawnDirLocal();
        const Vector3 ground = Vector3Scale(d, c.field->radius + c.field->elevation(d) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        Plot* plot = c.body->plots->plotFor(ground, 0.0f, true);
        PlotSet::MarkFounded(*plot); // the player's base
        // Beds count once per bedroom room (ScanPlot in civmilestones.cpp), so three separate rooms, not three beds in one.
        Bedroom(*plot, 0, 0);
        Bedroom(*plot, 16, 0);
        Bedroom(*plot, 32, 0);
        c.check("no settler has joined yet", Joined() == 0);
        c.check("the Hamlet keystone is not marked yet", !HamletDone());
        return true;
    });
    s.step("three arrivals come through the tick", 30.0, [](ScenarioCtx& c) {
        static int want = 1;
        if (Joined() < want) {
            Settlers_Arrival().nextTime = WorldTime(); // make an arrival due; the tick does the rest
            return false;
        }
        if (want < 3) {
            ++want;
            return false;
        }
        c.check("three settlers have joined", Joined() == 3);
        return true;
    });
    s.step("the Hamlet keystone is marked", 15.0, [](ScenarioCtx& c) {
        c.waitingFor("the milestones update from the game tick");
        if (!HamletDone()) return false; // the update runs from the game tick, throttled 3 s
        c.check("the Hamlet keystone is marked", HamletDone());
        c.check("three settlers have joined", Joined() == 3);
        return true;
    });
}
