// civ/arrival-live (#3778 part 3): arrival through the running game, with no rule called by hand. The game's tick places
// the survivor and runs the storyteller timer; beside the survivor the frame's prompt appears, and a scripted E goes
// through the game's key handling: the survivor joins and the game window stays closed. The pictures are not checked
// (the settlers' drawing needs a capture).
#include "scenario.h"
#include "gameui.h"
#include "player.h"
#include "playerinput.h"
#include "plots.h"
#include "settlements.h"
#include "settlerarrival.h"
#include "settlerbody.h"
#include "world.h"
#include <raymath.h>

namespace {
constexpr uint64_t kE = 1ull << (int)Act::Use;
uint64_t survivor = 0;

// The survivor 2 m from the player's feet, and the player's view on their chest (or turned away).
void Face(ScenarioCtx& c, bool away) {
    Settler* s = nullptr;
    for (Settler& o : Settlers()) if (o.netId == survivor) s = &o;
    if (!s) return;
    const Vector3 feet = c.body->toLocalD(player.position).toFloat();
    const Vector3 up = Vector3Normalize(feet);
    const Vector3 side = Vector3Normalize(Vector3CrossProduct(up, { 1, 0, 0 }));
    s->pos = DVec3(Vector3Add(feet, Vector3Scale(side, 2.0f)));
    const Vector3 eye = Vector3Add(feet, Vector3Scale(up, player.eyeHeight));
    const Vector3 chest = Vector3Add(s->pos.toFloat(), Vector3Scale(up, 1.1f));
    const Vector3 to = c.body->dirToWorld(Vector3Normalize(Vector3Subtract(chest, eye)));
    player.forward = away ? Vector3Negate(to) : to;
}
}

SCENARIO("civ/arrival-live") {
    s.tags = { "world", "civ" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 120.0;
    s.step("the game's tick places one waiting survivor", 10.0, [](ScenarioCtx& c) {
        c.waitingFor("a survivor and an idle world");
        if (c.T < 1.0 || !WorldIdle() || Settlers().empty()) return false;
        c.check("one waiting survivor", Settlers().size() == 1 && Settlers()[0].waiting);
        survivor = Settlers()[0].netId;
        const Vector3 d = c.spawnDirLocal();
        const Vector3 side = Vector3Normalize(Vector3CrossProduct(d, { 1, 0, 0 }));
        const Vector3 at = Vector3Normalize(Vector3Add(d, Vector3Scale(side, 20.0f / c.field->radius))); // 20 m off the spawn
        const Vector3 ground = Vector3Scale(at, c.field->radius + c.field->elevation(at) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        Plot* plot = c.body->plots->plotFor(ground, 0.0f, true);
        PlotSet::MarkFounded(*plot); // the player's base
        plot->place(Part{ PartType::Bed, { 0, 0, 0 }, 0, 0 });
        return true;
    });
    s.step("the tick starts the timer, and a due arrival comes", 10.0, [](ScenarioCtx& c) {
        static bool due = false;
        if (!due) {
            if (Settlers_Arrival().nextTime < 0.0) return false;
            c.eq("first arrival 30 minutes after the base (s)", Settlers_Arrival().nextTime - WorldTime(), kArrivalFirstSeconds, 2.0);
            Settlers_Arrival().nextTime = WorldTime();
            due = true;
            return false;
        }
        if (Settlers().size() < 2) return false;
        due = false;
        c.check("one settler arrived", Settlers().size() == 2 && !Settlers()[1].waiting);
        c.eq("with rations", Settlements_Food(c.body->netId), kArrivalRations);
        player.flyMode = false;
        const Vector3 d = c.spawnDirLocal();
        player.placeAt(c.world, *c.body, c.body->toWorld(Vector3Scale(d, c.field->radius + c.field->elevation(d) + 0.5f)));
        gScenarioInput = true; // the scripted E is used: scenarios are benches, which take no input otherwise
        return true;
    });
    s.step("looking away from the survivor: no prompt", 10.0, [](ScenarioCtx& c) {
        Face(c, true);
        c.waitingFor("the player grounded");
        if (c.t < 1.0 || !player.grounded) return false;
        c.check("no prompt looking away", Arrival_Prompt().empty(), Arrival_Prompt());
        return true;
    });
    s.step("looking at them from 2 m: the prompt, then E", 10.0, [](ScenarioCtx& c) {
        Face(c, false);
        if (c.t < 1.0) return false;
        c.check("the prompt asks to join", Arrival_Prompt().find("ask to join") != std::string::npos, Arrival_Prompt());
        c.eq("settlement food before", Settlements_Food(c.body->netId), kArrivalRations);
        gFakePressed |= kE;
        return true;
    });
    s.step("the survivor has joined", 5.0, [](ScenarioCtx& c) {
        if (c.t < 0.5) return false;
        const Settler* s = nullptr;
        for (const Settler& o : Settlers()) if (o.netId == survivor) s = &o;
        c.check("no longer waiting", s && !s->waiting);
        c.check("has a record", Settlements_Mood(c.body->netId, survivor) > 0.0);
        c.eq("rations after the recruit", Settlements_Food(c.body->netId), 2 * kArrivalRations);
        c.check("the prompt is gone", Arrival_Prompt().empty(), Arrival_Prompt());
        c.check("E did not open the game window", !GameUI_InventoryOpen());
        gScenarioInput = false;
        return true;
    });
}
