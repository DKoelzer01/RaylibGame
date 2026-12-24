// world/rift-gate-view (#3859): the picture of a rift end on Terra (seed 42), for before/after captures. One fixed camera,
// a little off the arch's face: 5 s of the end as the world built it, then (if fallen) the repair and 7 s of the result.
// Capture: --scenario world/rift-gate-view --scenario-no-record with the recorder's own flags; the recording starts on cue.
#include "scenario.h"
#include "inventory.h"
#include "player.h"
#include "plots.h"
#include "structures.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>

namespace {
struct State { bool any = false; Vector3 at{}, start{}, eye{}, look{}, up{}; int built = 0; } S;

const Plot* Arch(const ScenarioCtx& c) {
    if (c.body->plots)
        for (const auto& p : c.body->plots->plots)
            if (p->partCount() > 0 && Vector3Distance(p->origin.toFloat(), S.at) < 8.0f) return &*p;
    return nullptr;
}
// The camera from the arch's own cells: the longer horizontal side is the arch's width, the eye looks across the other.
void Frame(const Plot& plot) {
    Int3 lo{ 1 << 20, 0, 1 << 20 }, hi{ -(1 << 20), 0, -(1 << 20) };
    for (const Part& p : plot.parts) {
        if (p.type == PartType::Count) continue;
        lo.x = std::min(lo.x, p.origin.x); hi.x = std::max(hi.x, p.origin.x);
        lo.z = std::min(lo.z, p.origin.z); hi.z = std::max(hi.z, p.origin.z);
    }
    const float x = (lo.x + hi.x + 1) * 0.5f * kCellSize, z = (lo.z + hi.z + 1) * 0.5f * kCellSize;
    const bool alongX = hi.x - lo.x >= hi.z - lo.z;
    const float front = 4.5f, aside = 1.8f;
    S.eye = plot.toBody({ x + (alongX ? aside : front), 2.0f, z + (alongX ? front : aside) });
    S.look = plot.toBody({ x, 1.2f, z });
    S.up = plot.up;
}
// The scenario's camera without c.camera: that flies the player along, and the world builds sites only round a player on foot.
void Cam(ScenarioCtx& c) {
    c.world.camera.position = c.body->toWorld(S.eye);
    c.world.camera.target = c.body->toWorld(S.look);
    c.world.camera.up = c.body->dirToWorld(S.up);
}
}

SCENARIO("world/rift-gate-view") {
    s.tags = { "visual", "structures" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day", "--record-on-cue" };
    s.timeout = 500.0;
    s.needsRender = true;

    s.step("flown to the first rift end", 300.0, [](ScenarioCtx& c) {
        c.waitingFor("the arch at the rift built");
        if (c.T < 1.0) return false;
        static bool flown = false;
        if (!flown) {
            flown = true;
            S.any = Structures_TestRiftEnd(*c.body, 0, S.at, S.start);
            if (!c.check("Terra has a rift end", S.any)) { c.fail("no rift end"); return true; }
            gScenarioCamera = true;
        }
        // Flown there until the ground is up, then set down 20 m beside the end (as world/rift-repair): that builds the arch.
        static bool put = false;
        const Plot* plot = Arch(c);
        if (plot) Frame(*plot);
        else {
            const Vector3 up = Vector3Normalize(S.at);
            const Vector3 side = Vector3Normalize(Vector3CrossProduct(up, { 0, 1, 0 }));
            S.eye = Vector3Add(S.at, Vector3Add(Vector3Scale(side, 8.0f), Vector3Scale(up, 3.0f)));
            S.look = S.at;
            S.up = up;
        }
        if (!put) {
            c.camera(S.eye, S.look, S.up);
            if (c.t > 3.0 && WorldIdle()) {
                put = true;
                const Vector3 side = Vector3Normalize(Vector3CrossProduct(Vector3Normalize(S.at), { 0, 1, 0 }));
                const Vector3 d = Vector3Normalize(Vector3Add(S.at, Vector3Scale(side, 20.0f)));
                c.note(TextFormat("rift end %.0f m over the planet radius", Vector3Length(S.at) - c.field->radius));
                player.flyMode = false;
                player.placeAt(c.world, *c.body, c.body->toWorld(Vector3Scale(d, c.field->radius + c.field->elevation(d) + 1.0f)));
            }
            return false;
        }
        Cam(c);
        return plot && c.t > 3.0 && Structures_JobsPending() == 0 && WorldIdle();
    });
    s.step("the end as the world built it", 20.0, [](ScenarioCtx& c) {
        Cam(c);
        static bool cued = false;
        if (!cued) {
            cued = true;
            const Plot* plot = Arch(c);
            S.built = plot ? plot->partCount() : 0;
            c.note(TextFormat("parts as built: %d", S.built));
            c.cue();
        }
        return c.t >= 5.0;
    });
    s.step("repaired, if it was fallen", 60.0, [](ScenarioCtx& c) {
        Cam(c);
        static bool asked = false;
        if (!asked) {
            asked = true;
            if (S.built <= 4) { // the posts' stumps: the whole arch (13) has nothing to repair
                for (const char* item : { "ancient_relic", "relic_shard", "relic_dust" })
                    inventory.add(item, 64);
                Structures_TestFillRift(*c.body, S.start, 0);
                c.check("repaired", Structures_RepairRift(*c.body, *c.field, S.start, 0, inventory) == RiftRepairResult::Repaired);
            }
        }
        if (c.t < 7.0 || Structures_JobsPending() > 0) return false;
        const Plot* plot = Arch(c);
        c.eq("parts of the arch at the end", plot ? plot->partCount() : 0, 13);
        gScenarioCamera = false;
        return true;
    });
}
