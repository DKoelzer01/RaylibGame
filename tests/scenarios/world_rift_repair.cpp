// world/rift-repair (#3859): a natural rift end on Terra (seed 42) is built fallen - the posts' stumps only. E at it
// without the pieces changes nothing; with the relic pieces and the frame's blocks, E rebuilds the whole arch on the
// same plot and takes exactly the cost (the standing stumps are not charged).
#include "scenario.h"
#include "inventory.h"
#include "player.h"
#include "playerinput.h"
#include "plots.h"
#include "structures.h"
#include "world.h"
#include <raymath.h>

namespace {
constexpr uint64_t kE = 1ull << (int)Act::Use;
constexpr int kStumps = 4, kWhole = 13; // rift_arch.st
struct State { bool any = false; Vector3 at{}, start{}; } S;

// Standing parts on the arch's plot (-1: no plot there); the plots at the site, in `plots`.
int Parts(const ScenarioCtx& c, int& plots) {
    int n = -1;
    plots = 0;
    if (c.body->plots)
        for (const auto& p : c.body->plots->plots) {
            if (Vector3Distance(p->origin.toFloat(), S.at) > 8.0f) continue;
            ++plots;
            if (n < 0) n = 0;
            for (const Part& part : p->parts) n += part.type != PartType::Count;
        }
    return n;
}
Vector3 Beside(const ScenarioCtx& c, float metres, float height) {
    const Vector3 side = Vector3Normalize(Vector3CrossProduct(Vector3Normalize(S.at), { 0, 1, 0 }));
    const Vector3 d = Vector3Normalize(Vector3Add(S.at, Vector3Scale(side, metres)));
    return Vector3Scale(d, c.field->radius + c.field->elevation(d) + height);
}
}

SCENARIO("world/rift-repair") {
    s.tags = { "world", "structures" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.timeout = 500.0;

    s.step("flown to the first rift end", 300.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and the ground at the rift built");
        if (c.T < 1.0) return false;
        static bool flown = false;
        if (!flown) {
            flown = true;
            S.any = Structures_TestRiftEnd(*c.body, 0, S.at, S.start);
            if (!c.check("Terra has a rift end", S.any)) { c.fail("no rift end"); return true; }
        }
        c.camera(Beside(c, 8.0f, 2.0f), S.at, Vector3Normalize(S.at));
        return c.t > 2.0 && WorldIdle();
    });
    s.step("on foot by it: the arch is fallen", 120.0, [](ScenarioCtx& c) {
        if (!S.any) return true;
        static bool put = false;
        if (!put) {
            put = true;
            player.flyMode = false;
            player.placeAt(c.world, *c.body, c.body->toWorld(Beside(c, 6.0f, 1.0f)));
            gScenarioInput = true;
        }
        int plots = 0;
        const int n = Parts(c, plots);
        c.waitingFor(TextFormat("the rift built (%d parts, %d jobs, grounded %d, skip '%s')", n, Structures_JobsPending(), player.grounded ? 1 : 0, Structures_LastSkip()));
        if (n < kStumps || Structures_JobsPending() > 0 || !player.grounded || !WorldIdle()) return false;
        c.eq("parts of the fallen arch", n, kStumps);
        for (const char* item : { "ancient_relic", "relic_shard", "relic_dust", "quartz_block", "amethyst_block" })
            inventory.remove(item, inventory.count(item));
        return true;
    });
    s.step("E without the pieces: still fallen", 10.0, [](ScenarioCtx& c) {
        if (!S.any) return true;
        if (c.t < 0.3) { gFakeHeld |= kE; return false; }
        gFakeHeld &= ~kE;
        if (c.t < 1.0) return false;
        int plots = 0;
        c.eq("parts after E with nothing", Parts(c, plots), kStumps);
        inventory.add("ancient_relic", 1);
        inventory.add("relic_shard", 1);
        inventory.add("relic_dust", 2);
        inventory.add("quartz_block", 20);
        inventory.add("amethyst_block", 5);
        return true;
    });
    s.step("E with the pieces and blocks: the arch is rebuilt", 10.0, [](ScenarioCtx& c) {
        if (!S.any) return true;
        if (c.t < 0.3) { gFakeHeld |= kE; return false; }
        gFakeHeld &= ~kE;
        if (c.t < 1.0) return false;
        int plots = 0;
        c.eq("parts of the repaired arch", Parts(c, plots), kWhole);
        c.eq("plots at the rift", plots, 1);
        c.eq("relic pieces left", inventory.count("ancient_relic") + inventory.count("relic_shard") + inventory.count("relic_dust"), 0);
        c.eq("quartz blocks left (7 of 20 used: the stumps are not charged)", inventory.count("quartz_block"), 13);
        c.eq("amethyst blocks left (2 of 5 used)", inventory.count("amethyst_block"), 3);
        return true;
    });
}
