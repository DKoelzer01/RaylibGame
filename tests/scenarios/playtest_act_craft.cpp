// playtest/act-craft (#3097, AI playtesters #3086): the playtester's instant and crafting verbs through PtAct_Begin/Step,
// one frame at a time as the run loop drives them: craft (oak planks from a carried log, taking game time), equip (a tool
// not carried fails), eat (berries raise food), read quests / read recipe, note, and an unknown verb.
#include "scenario.h"
#include "inventory.h"
#include "ptaction.h"
#include "scene.h"
#include "survival.h"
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
} // namespace

SCENARIO("playtest/act-craft") {
    s.tags = { "playtest", "local" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 40.0;
    static PtResult r;
    static int planksBefore = 0;
    s.step("craft oak_planks (1 craft, 4 planks) from a carried log", 15.0, [](ScenarioCtx& c) {
        c.waitingFor("the craft to finish");
        if (c.T < 1.0) return false;
        if (planksBefore == 0) { inventory.add("oak_log", 2); planksBefore = inventory.count("oak_planks") + 1; }
        if (!Drive({ "craft", "oak_planks", "", 1 }, r, c.world)) return false;
        c.note("craft: ok=" + std::to_string(r.ok) + " code=" + r.code + " text=" + r.text + " game s=" + std::to_string(r.gameSeconds));
        c.check("craft ok", r.ok);
        c.check("4 planks gained", r.gained == 4 && inventory.count("oak_planks") + 1 - planksBefore == 4);
        c.check("crafting took game time", r.gameSeconds > 0.5);
        return true;
    });
    s.step("instant verbs", 10.0, [](ScenarioCtx& c) {
        PtResult q;
        while (!Drive({ "equip", "bronze_pickaxe", "", 1 }, q, c.world)) {}
        c.check("equip of a tool not carried: not_carried", !q.ok && q.code == "not_carried");
        inventory.add("berries", 2);
        survival.food = 40.0f;
        while (!Drive({ "eat", "berries", "", 1 }, q, c.world)) {}
        c.note("eat: code=" + q.code + " food=" + std::to_string(survival.food));
        c.check("eat berries ok and food rose", q.ok && survival.food > 40.0f);
        while (!Drive({ "read", "quests", "", 1 }, q, c.world)) {}
        c.note("read quests: " + q.text);
        c.check("read quests lists tier 0", q.ok && q.text.rfind("Tier 0/", 0) == 0 && q.text.find("[ ] ") != std::string::npos);
        while (!Drive({ "read", "recipe", "oak_planks", 1 }, q, c.world)) {}
        c.note("read recipe: code=" + q.code + " text=" + q.text);
        c.check("read recipe oak_planks", q.ok && q.text == "oak_planks = oak_log x1");
        while (!Drive({ "note", "logs saw into planks", "", 1 }, q, c.world)) {}
        c.check("note ok", q.ok && PtAct_Handbook().back() == "logs saw into planks");
        while (!Drive({ "dance", "", "", 1 }, q, c.world)) {}
        c.check("unknown verb: unknown", !q.ok && q.code == "unknown");
        return true;
    });
}
