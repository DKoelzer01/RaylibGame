// world/rift-repair (#3859): a natural rift end on Terra (seed 42) is built fallen - the posts' stumps only. E at it
// places and takes nothing. The player then places the 9 pieces: the keystone too early is not placed or charged, a
// stump does not break, and the keystone placed last repairs the end and takes the relics.
#include "scenario.h"
#include "buildtool.h"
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
int Blocks() { return inventory.count("quartz_block") + inventory.count("amethyst_block"); }
int Relics() { return inventory.count("ancient_relic") + inventory.count("relic_shard") + inventory.count("relic_dust"); }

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
    s.step("E at the fallen arch: nothing happens", 10.0, [](ScenarioCtx& c) {
        if (!S.any) return true;
        inventory.add("ancient_relic", 1);
        inventory.add("relic_shard", 1);
        inventory.add("relic_dust", 2);
        if (c.t < 0.3) { gFakeHeld |= kE; return false; }
        gFakeHeld &= ~kE;
        if (c.t < 1.0) return false;
        int plots = 0;
        c.eq("parts after E on the fallen arch", Parts(c, plots), kStumps);
        for (const char* item : { "ancient_relic", "relic_shard", "relic_dust" }) inventory.remove(item, inventory.count(item));
        inventory.add("ancient_relic", 1);
        inventory.add("relic_shard", 1);
        inventory.add("relic_dust", 2);
        inventory.add("quartz_block", 7);
        inventory.add("amethyst_block", 2);
        return true;
    });
    s.step("the player fills the arch, the keystone last", 10.0, [](ScenarioCtx& c) {
        if (!S.any) return true;
        RiftArch arch;
        if (!c.check("the arch is there", Structures_RiftArch(*c.body, S.start, 0, arch) && arch.plot)) return true;
        Plot* plot = c.body->plots->byId(arch.plot);
        const Part* key = nullptr;
        for (const RiftPiece& rp : arch.pieces) if (rp.keystone) key = &rp.part;
        if (!c.check("it has a keystone", key)) return true;
        for (int i = 0; i < (int)plot->parts.size(); ++i) c.check("a stump does not break", Structures_RiftStump(*c.body, *plot, i));
        c.check("the keystone first is not placed", !BuildTool_Place(*c.body, *plot, *key, true));
        c.eq("and not charged", Blocks(), 9);
        for (const RiftPiece& rp : arch.pieces)
            if (!rp.keystone && rp.state == RiftCell::Missing) c.check("a piece goes in", BuildTool_Place(*c.body, *plot, rp.part, true));
        c.eq("relics still held", Relics(), 4);
        c.check("the keystone goes in last", BuildTool_Place(*c.body, *plot, *key, true));
        int plots = 0;
        c.eq("parts of the repaired arch", Parts(c, plots), kWhole);
        c.eq("plots at the rift", plots, 1);
        c.check("the end is repaired", Structures_RiftEndRepaired(c.body->name, 0));
        c.eq("relic pieces left", Relics(), 0);
        c.eq("blocks left", Blocks(), 0);
        return true;
    });
}
