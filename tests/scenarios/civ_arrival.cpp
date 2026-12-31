// civ/arrival (#3778 part 2): the arrival rules on a sandbox world. One survivor per world, ~150 m from the spawn on dry
// land and at the same point for the same seed; free beds draw no one; a storyteller arrival and a recruit each add one
// settler, one record and rations; unfed, unhoused settlers leave both lists. The live path is civ/arrival-live.
#include "scenario.h"
#include "plots.h"
#include "settlements.h"
#include "settlerarrival.h"
#include "settlerbody.h"
#include "settlersched.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <cmath>
#include <vector>

namespace {
void Fresh() { SettlerSched_Reset(); Settlements_Reset(); Arrival_Reset(); }
}

SCENARIO("civ/arrival") {
    s.tags = { "world", "civ" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 120.0;
    s.step("one survivor near the spawn, on dry land, the same for the same seed", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        Fresh();
        Arrival_HostTick(c.world, 0.1f);
        if (!c.check("one waiting survivor", Settlers().size() == 1 && Settlers()[0].waiting)) return true;
        const DVec3 first = Settlers()[0].pos;
        const Vector3 d = Vector3Normalize(first.toFloat());
        c.gt("survivor ground above the sea (m)", c.field->elevation(d), 0.99);
        const float angle = acosf(Clamp(Vector3DotProduct(d, c.field->findSpawnDir(c.body->seed)), -1.0f, 1.0f));
        c.between("survivor distance from the spawn (m)", angle * c.field->radius, 100.0, 200.0);
        Arrival_HostTick(c.world, 0.1f);
        c.eq("still one survivor", (double)Settlers().size(), 1);
        Fresh();
        Arrival_HostTick(c.world, 0.1f);
        c.check("the same point again", Settlers().size() == 1 && Settlers()[0].pos.x == first.x && Settlers()[0].pos.y == first.y && Settlers()[0].pos.z == first.z);
        return true;
    });
    s.step("a free bed draws no one; a storyteller arrival and a recruit join; the unfed and unhoused leave", 30.0, [](ScenarioCtx& c) {
        if (Settlers().size() != 1) return true;
        const uint64_t survivor = Settlers()[0].netId;
        const uint64_t body = c.body->netId;
        const Vector3 d = Vector3Normalize(c.spawnDirLocal());
        const Vector3 ground = Vector3Scale(d, c.field->radius + c.field->elevation(d) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        Plot* plot = c.body->plots->plotFor(ground, 0.0f, true);
        PlotSet::MarkFounded(*plot); // the player's base
        plot->place(Part{ PartType::Bed, { 0, 0, 0 }, 0, 0 }); // a bed in the open: no room, so nobody is housed
        for (int i = 0; i < 10; ++i) Arrival_HostTick(c.world, 1.0f);
        c.eq("a free bed and no due timer add nobody", (double)Settlers().size(), 1);
        c.eq("first arrival 30 minutes after the base (s)", Settlers_Arrival().nextTime - WorldTime(), kArrivalFirstSeconds, 1.0);

        Settlers_Arrival().nextTime = WorldTime(); // the storyteller's event is due
        Arrival_HostTick(c.world, 0.1f);
        if (!c.check("the event adds one settler", Settlers().size() == 2 && !Settlers()[1].waiting)) return true;
        const uint64_t arrived = Settlers()[1].netId;
        c.eq("and one record", Settlements_Mood(body, arrived) > 0.0, 1);
        c.eq("with rations", Settlements_Food(body), kArrivalRations);

        c.check("the survivor is recruited", Arrival_Recruit(c.world, survivor));
        c.check("and stops waiting", !Settlers()[0].waiting);
        c.check("and has a record", Settlements_Mood(body, survivor) > 0.0);
        c.eq("rations after the recruit", Settlements_Food(body), 2 * kArrivalRations);

        Settlements_AddFood(c.world, body, -Settlements_Food(body));
        Settlers_Arrival().nextTime = 1e18; // no more arrivals
        int ticks = 0;
        for (; ticks < 2000 && !Settlers().empty(); ++ticks) Arrival_HostTick(c.world, 60.0f);
        c.eq("settlers left after starving unhoused", (double)Settlers().size(), 0);
        c.check("their records are gone", Settlements_Mood(body, arrived) == 0.0 && Settlements_Mood(body, survivor) == 0.0);
        c.gt("they stayed a while first (ticks of 60 s)", ticks, 20);
        Fresh();
        return true;
    });
}
