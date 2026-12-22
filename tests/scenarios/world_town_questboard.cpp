// world/town-questboard (#3818): the board itself is pure logic, so what this checks is the part around it in a running
// world. 1 the offers of one deterministic call: the same board twice over, the escort deferred (no escortable body here),
// the copper fetch offerable. 2 a player accepts that fetch, works it up to its count and completes it: paid exactly once,
// and the state left Completed with the full progress. 3 the state survives the world's save and load: the world file's
// extras hold it (token "townquest"), and a reset before the load proves the value came back from the file.
#include "scenario.h"
#include "townquests.h"
#include "world.h"
#include <string>

namespace {
// One player uuid, and the copper fetch offer the three steps work on (re-derived: the call below never changes).
const char* const kUuid = "11111111-2222-4333-8444-555555555555";
TownQuest FetchCopperOffer() {
    const auto offers = TownQuests_Offers("test town", 2, "forest", 42, false); // tier 2, no escortable body
    for (const auto& o : offers) if (o.quest.id == "test_town_fetch_copper") return o.quest;
    return {};
}
}

SCENARIO("world/town-questboard") {
    s.tags = { "world" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 120.0;
    s.step("the board offers", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.t < 1.0 || !WorldIdle()) return false;
        const auto offers = TownQuests_Offers("test town", 2, "forest", 42, false);
        if (offers.empty()) { c.fail("the board offered nothing"); return false; }
        const auto again = TownQuests_Offers("test town", 2, "forest", 42, false);
        c.eq("the same board twice over", (double)again.size(), (double)offers.size());
        bool same = true;
        for (size_t i = 0; i < offers.size(); ++i) {
            if (i >= again.size()) { same = false; break; }
            if (offers[i].quest.id != again[i].quest.id || offers[i].deferred != again[i].deferred ||
                offers[i].deferReason != again[i].deferReason) { same = false; break; }
        }
        c.check("every offer is the same at its index", same);
        int deferred = 0;
        for (const auto& o : offers) if (o.deferred) { deferred++; c.check("the deferred offer says why", o.deferReason == "escort: no escortable body", o.deferReason); }
        c.eq("deferred offers", (double)deferred, 1.0);
        bool fetch = false;
        for (const auto& o : offers) if (o.quest.id == "test_town_fetch_copper") { fetch = !o.deferred && o.quest.kind == "fetch"; }
        c.check("the copper fetch offer is up", fetch);
        c.note(TextFormat("%d offers on the board", (int)offers.size()));
        return true;
    });
    s.step("a player accepts and completes a fetch", 30.0, [](ScenarioCtx& c) {
        const TownQuest& q = FetchCopperOffer();
        c.check("the fetch offer exists", !q.id.empty());
        c.check("accepting", TownQuests_Accept(kUuid, q));
        TownQuests_ProgressAdd(kUuid, q, q.count);
        int paid = 0;
        bool ok = false;
        c.check("completing", TownQuests_Complete(kUuid, q, [&](const TownQuest& p) {
            ++paid;
            ok = p.id == q.id && p.item == q.item && p.itemCount == q.itemCount && p.copper == q.copper;
        }));
        c.eq("paid once", (double)paid, 1.0);
        c.check("paid for this quest, with its reward", ok);
        c.check("left Completed", TownQuests_State(kUuid, q.id) == TownQuestState::Completed);
        c.eq("progress kept at the count", (double)TownQuests_Progress(kUuid, q.id), (double)q.count);
        return true;
    });
    s.step("state survives a save round trip", 60.0, [](ScenarioCtx& c) {
        // The step runs every frame: the world file is written once, and the reset and the load once after it (otherwise the
        // load would read the file back over state that was reset again).
        static bool saved = false, loaded = false;
        c.waitingFor("an idle world");
        if (c.t < 1.0 || !WorldIdle()) return false;
        const TownQuest& q = FetchCopperOffer();
        if (!saved) {
            saved = true;
            if (!c.check("the save", SaveWorld(c.world))) return true;
        }
        if (!loaded) {
            TownQuests_Reset(); // what the load reads back has to come from the file, not from this session
            if (TownQuests_State(kUuid, q.id) != TownQuestState::None) { c.fail("reset cleared nothing"); return true; }
            loaded = true;
            if (!c.check("the load", LoadWorldSave(c.world), LastLoadError())) return true;
        }
        if (!c.check("back Completed", TownQuests_State(kUuid, q.id) == TownQuestState::Completed)) return true;
        c.eq("back at its progress", (double)TownQuests_Progress(kUuid, q.id), (double)q.count);
        return true;
    });
}
