// farm/ditch-water and farm/ditch-water-s0: a crop beside a water-filled ditch grows twice as fast as the same crop once
// the ditch is emptied, on today's water and with S0 only (RAYLIBGAME_WATER_S0_ONLY=1). Water is not required to grow: a
// dry field grows at 1x in daylight (farming.cpp, Farm_WaterRate), so "cut off" means back to 1x, not stopped.
// The ditch is dug and filled by the test: no natural river is involved.
#include "scenario.h"
#include "factorywater.h"
#include "farming.h"
#include "fluid.h"
#include "inventory.h"
#include "s0world.h"
#include "terraintool.h"
#include "tools.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <string>

namespace {

struct State {
    Vector3 field{}, ditch{}; // body-local
    float growth0 = 0, wetGain = 0;
    double mark = -1;         // c.t when the water reached the wanted state
} S;

float Growth(ScenarioCtx& c) {
    std::string crop;
    float g = -1.0f;
    return Farm_Crop(*c.body, S.field, crop, g) ? g : -1.0f;
}

void Look(ScenarioCtx& c) {
    const Vector3 up = Vector3Normalize(S.field);
    const Vector3 side = Vector3Normalize(Vector3CrossProduct(up, { 0.0f, 0.0f, 1.0f }));
    c.camera(Vector3Add(S.field, Vector3Add(Vector3Scale(up, 5.0f), Vector3Scale(side, -5.0f))), S.field, up);
}

// The growth over 30 s, starting 3 s after the field reads `wet` (farming asks for water every 2 s). False until done.
bool Measure(ScenarioCtx& c, bool wet, float& gain) {
    if (S.mark < 0) {
        if (Fluid::StandingWaterNear(*c.body, S.field, 4.0f) != wet) return false;
        S.mark = c.t;
        S.growth0 = -1.0f;
    }
    if (c.t < S.mark + 3.0) return false;
    if (S.growth0 < 0) {
        S.growth0 = Growth(c);
        S.mark = c.t - 3.0;
    }
    if (c.t < S.mark + 33.0) return false;
    gain = Growth(c) - S.growth0;
    S.mark = -1;
    return true;
}

void Steps(ScenarioDef& s, bool s0) {
    s.tags = { "farm", "water", "world" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.timeout = 500.0;
    // both switches set either way; clear weather (rain speeds crops by half again)
    s.env = { { "RAYLIBGAME_WATER_S0_ONLY", s0 ? "1" : "0" }, { "RAYLIBGAME_WATER_S0", s0 ? "1" : "0" },
              { "RAYLIBGAME_WEATHER_FORCE", "0" } };
    s.step("a tilled and sown field beside a dug ditch", 120.0, [s0](ScenarioCtx& c) {
        if (c.T < 1.0 || !WorldIdle()) return false;
        S = State{};
        Farm_Reset();
        const Vector3 d = Vector3Normalize(c.spawnDirLocal());
        const float elev = c.field->elevation(d);
        const Vector3 side = Vector3Normalize(Vector3CrossProduct(d, { 0.0f, 0.0f, 1.0f }));
        S.field = Vector3Scale(d, c.field->radius + elev - 0.1f);
        const Vector3 dd = Vector3Normalize(Vector3Add(S.field, Vector3Scale(side, 2.5f)));
        S.ditch = Vector3Scale(dd, c.field->radius + c.field->elevation(dd) - 0.2f);
        // the once-per-field shore bonus (2x near the sea or generated water) would hide the ditch
        c.check("no sea or generated water by the field", elev >= 3.0f && !c.field->inlandWaterNear(d, 4.0f), std::to_string(elev));
        c.check("S0 only owns the planet's water exactly when switched on", s0world::Owns(*c.body) == s0);
        TerrainEdit dig{ S.ditch, 1.4f, -1.0f, true };
        ApplyTerrainEdits(*c.body, &dig, 1, EditCause::Test);
        c.check("tilled", Farm_Till(c.world, *c.body, S.field));
        inventory.add("grain_seeds", 1);
        std::string why;
        c.check("sown", Farm_SowFor(inventory, *c.body, S.field, "grain_seeds", &why), why);
        Look(c);
        return true;
    });
    s.step("water in the ditch", 200.0, [s0](ScenarioCtx& c) {
        Look(c);
        if (c.t < 3.0 || !WorldIdle()) return false;
        if (s0) {
            const s0world::World* w = s0world::Active();
            if (!w || !w->view().now || w->view().now->tick < 40) return false;
            const int64_t put = factorywater::Pour(*c.body, S.ditch, 3 * factorywater::kUmPerM3, 71);
            c.note("S0 pour accepted (um): " + std::to_string(put));
            return put > 0;
        }
        return Fluid::Pour(*c.body, S.ditch, 3.0f) > 0.0f;
    });
    s.step("30 s beside the water", 120.0, [](ScenarioCtx& c) {
        Look(c);
        c.waitingFor("water within 4 m of the field");
        if (!Measure(c, true, S.wetGain)) return false;
        c.gt("the watered crop grows", S.wetGain, 0.0);
        return true;
    });
    s.step("the ditch emptied: 30 s without water", 200.0, [s0](ScenarioCtx& c) {
        Look(c);
        // S0: a take removes water now and collects it at the next call; uncollected water is poured back after 10 s. So ask
        // on every frame, through the measurement too.
        if (s0) factorywater::Take(*c.body, S.ditch, 2.5f, 10 * factorywater::kUmPerM3, 72);
        if (S.mark < 0 && Fluid::StandingWaterNear(*c.body, S.field, 4.0f)) {
            if (!s0) Fluid::Take(*c.body, S.ditch, 10.0f, 2.5f);
            c.waitingFor("the ditch to drain");
            return false;
        }
        float dry = 0;
        if (!Measure(c, false, dry)) return false;
        c.check("still dry at the end of the window", !Fluid::StandingWaterNear(*c.body, S.field, 4.0f));
        c.gt("a dry crop still grows in daylight", dry, 0.0);
        c.between("watered growth over dry growth", S.wetGain / dry, 1.8, 2.2);
        return true;
    });
}

} // namespace

SCENARIO("farm/ditch-water") { Steps(s, false); }

SCENARIO("farm/ditch-water-s0") { Steps(s, true); }
