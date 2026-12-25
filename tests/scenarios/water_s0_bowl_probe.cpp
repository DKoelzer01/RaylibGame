#include "scenario.h"
#include "player.h"
#include "s0_water_helper.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <cmath>

namespace {
struct State {
    Vector3 feet{}, up{ 0, 1, 0 }, out{ 0, 0, 1 };
    bool poured = false;
    float arrived = 0.0f;
    Vector3 at(float along, float depth) const {
        return Vector3Add(Vector3Add(feet, Vector3Scale(out, along)), Vector3Scale(up, -depth));
    }
} S;
constexpr float kBowlAt = 12.0f, kBowlR = 4.0f, kBowlUnder = 2.8f;
}

SCENARIO("water/s0-bowl-probe") {
    s.tags = { "fluid", "water" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.timeout = 180.0;
    s.env = { { "RAYLIBGAME_WATER_S0_ONLY", "1" } };

    s.step("carve a bowl", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        S = State{};
        S.feet = c.body->toLocalD(player.position).toFloat();
        S.up = Vector3Normalize(S.feet);
        S.out = Vector3Normalize(Vector3CrossProduct(S.up, fabsf(S.up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        TerrainEdit cut{ S.at(kBowlAt, -kBowlUnder), kBowlR, -1.0f, true };
        ApplyTerrainEdits(*c.body, &cut, 1, EditCause::Test);
        return true;
    });
    s.step("pour 3 m^3 into the bowl", 40.0, [](ScenarioCtx& c) {
        // The S0 window follows the camera: stand it over the bowl so the window covers it.
        c.camera(S.at(kBowlAt, -1.2f), S.at(kBowlAt, 0.3f), S.up);
        // Let the carve reach the window's columns (farm/ditch-water-s0 waits for the same idle + ticks).
        if (c.t < 3.0 || !WorldIdle()) { c.waitingFor("the bowl built (an idle world)"); return false; }
        if (const s0world::World* w = s0world::Active(); !w || !w->view().now || w->view().now->tick < 40) {
            c.waitingFor("the S0 window settled"); return false;
        }
        const Vector3 probe = S.at(kBowlAt, 0.8f);
        if (!s0water::WindowReady(*c.body) || !s0water::Answered(*c.body, probe)) {
            c.waitingFor("the S0 window at the bowl centre");
            if (c.clock > 30.0) { c.fail("nothing answers at the bowl centre"); return true; }
            return false;
        }
        if (s0water::WetState(*c.body, probe) != s0water::WetAnswer::Dry) {
            c.fail("bowl centre is not dry before the pour"); return true;
        }
        S.arrived = s0water::Pour(*c.body, probe, 3.0f);
        S.poured = true;
        c.note(TextFormat("pour arrived (m^3): %.4f", S.arrived));
        if (S.arrived < 0.0f) { c.fail(TextFormat("pour refused: %.4f m^3 arrived", S.arrived)); return true; }
        return true;
    });
    s.step("read the bowl", 30.0, [](ScenarioCtx& c) {
        c.camera(S.at(kBowlAt, -1.2f), S.at(kBowlAt, 0.3f), S.up);
        const Vector3 probe = S.at(kBowlAt, 0.8f);
        const s0water::WetAnswer wet = s0water::WetState(*c.body, probe);
        const Vector3 side = Vector3Normalize(Vector3CrossProduct(S.up, S.out));
        const float vol = s0water::VolumeInBox(*c.body, S.at(kBowlAt, 0.5f), S.out, side, S.up, 1.0f, 1.0f, 1.0f);
        c.note(TextFormat("read: arrived %.4f m^3, wet state %s, volume %.4f m^3", S.arrived,
                          wet == s0water::WetAnswer::Wet ? "wet" : wet == s0water::WetAnswer::Dry ? "dry" : "unanswered", vol));
        if (wet == s0water::WetAnswer::Unanswered) { c.fail("nothing answers at the bowl centre after the pour"); return true; }
        if (wet != s0water::WetAnswer::Wet) return false; // still settling: poll until the step times out
        c.check("bowl centre is wet", wet == s0water::WetAnswer::Wet);
        c.gt("volume at the bowl centre", vol, 0.0f);
        return true;
    });
}
