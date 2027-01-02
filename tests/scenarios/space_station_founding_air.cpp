#include "scenario.h"
#include "inventory.h"
#include "player.h"
#include "playerinput.h"
#include "plots.h"
#include "rocket.h"
#include "station.h"
#include "suit.h"
#include "survival.h"
#include "world.h"
#include "worldtypes.h"
#include <cmath>
#include <memory>
namespace {
double Mu(const Planetoid& b) { const double R = b.gravityRadius > 0.0f ? b.gravityRadius : b.radius * b.scale; return b.surfaceGravity * R * R; }
SurvivalState Stand(ScenarioCtx& c, Planetoid& st, Plot& plot, Vector3 feet, int steps) {
    SurvivalState s = survival; Player p = player;
    const DVec3 fw = st.toWorldD(DVec3(plot.toBody({ feet.x, feet.y, feet.z })));
    const DVec3 hw = st.toWorldD(DVec3(plot.toBody({ feet.x, feet.y + 1.0f, feet.z })));
    p.position = fw; p.up = Vector3Normalize((hw - fw).toFloat()); p.nearest = &st;
    s.oxygen = 100.0f; s.health = 100.0f; s.dead = false; s.invulnerable = false;
    for (int i = 0; i < steps; ++i) Survival_StepFor(c.world, 0.1f, PlayerInput::None(), s, p, inventory, Suit_Stats(), true);
    return s;
}
Planetoid* Found(ScenarioCtx& c, Plot** out) {
    Planetoid& t = *c.body; const double R = t.radius * t.scale, r = R + 45000.0;
    Planetoid* st = Station_Create(c.world, t, t.worldPos + DVec3(0, 1, 0) * r, (DVec3(t.linearVelocity) + DVec3(1, 0, 0) * sqrt(Mu(t) / r)).toFloat(), { 0, 0, 0, 1 }, 8.0f);
    if (!st) return nullptr;
    if (!st->plots) st->plots = std::make_unique<PlotSet>();
    Plot* plot = st->plots->plotFor({ 0.0f, 2.0f, 0.0f }, 0.0f, true);
    if (!plot) return nullptr;
    for (int z = 0; z < 9; ++z) for (int y = 0; y < 9; ++y) for (int x = 0; x < 9; ++x)
        if (x == 0 || y == 0 || z == 0 || x == 8 || y == 8 || z == 8) plot->place(Part{ PartType::Cube, { x, y, z }, 0, 0 });
    if (plot->place(Part{ PartType::StationCore, { 1, 1, 1 }, 0, 0 }) < 0) return nullptr;
    // Vent then patch before the first air scan, so the room starts empty (a first scan would otherwise start at 1 atm).
    const int wall = plot->partAt({ 4, 0, 4 });
    const Part hole = plot->parts[wall];
    plot->remove(wall);
    (void)Station_Pressurised(*st, st->toWorldD(DVec3(plot->toBody({ 2.25f, 0.55f, 2.25f }))));
    plot->place(hole);
    *out = plot; return st;
}
}
SCENARIO("space/station-founding-air") {
    s.tags = { "space", "world" }; s.world = ScenarioWorld::Planet; s.timeout = 120.0;
    s.step("an idle world", 90.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); return c.T > 1.0 && WorldIdle(); });
    const Vector3 feet = { 2.25f, 0.55f, 2.25f };
    auto b = std::make_shared<std::pair<Planetoid*, Plot*>>();
    s.step("a new station starts empty, then canisters fill it", 20.0, [b, feet](ScenarioCtx& c) {
        Plot* plot = nullptr; Planetoid* st = Found(c, &plot);
        if (!st) { c.fail("no founding station"); return true; }
        *b = { st, plot };
        c.check("the reserve starts empty", Station_AirReserve(*st) == 0.0f && Station_NoAir(*st));
        c.check("an empty reserve breathes nothing", !Stand(c, *st, *plot, feet, 1).breathable);
        inventory.add("oxygen_canister", 5);
        c.check("canisters load into the reserve", Rocket_LoadStationAir(*st, *plot, 5) > 0);
        c.check("the reserve is filled and the warning clears", Station_AirReserve(*st) > 0.0f && !Station_NoAir(*st));
        return true;
    });
    s.step("the core refills the sealed room", 30.0, [b, feet](ScenarioCtx& c) {
        if (!b->second) return true;
        c.waitingFor("the core to refill the room");
        return Stand(c, *b->first, *b->second, feet, 1).breathable;
    });
    s.step("without canisters, a 70 s trip in vacuum hurts: suit air lasts but vacuum damage starts after 60 s", 20.0, [feet](ScenarioCtx& c) {
        Plot* plot = nullptr; Planetoid* st = Found(c, &plot);
        if (!st) { c.fail("no second station"); return true; }
        c.check("the second station also starts empty", Station_AirReserve(*st) == 0.0f);
        SurvivalState s = Stand(c, *st, *plot, feet, 700);
        c.check("suit oxygen drains but lasts 70 s", s.oxygen < 100.0f && s.oxygen > 0.0f);
        c.check("vacuum damage after 60 s", s.health < 100.0f);
        return true;
    });
}
