// space/orbit-bench (#1132): headless twin of --test-orbit, which crashed at once (#1461). Guard for Plan 11 frames (#667).
#include "scenario.h"
#include "player.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <cmath>
#include <string>

namespace {
struct OrbitState { bool placed = false; double t0 = 0.0; float minD = 1e9f, maxD = 0.0f; bool grounded = false; };
OrbitState st;

static void Build(ScenarioDef& s) {
    s.tags = { "space", "physics", "frames" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--bodies", "resources/data/bodies_asteroids.txt" };
    s.legacyFlag = "--test-orbit 10";
    s.timeout = 240.0; s.record = false; s.needsPlanetField = false; s.realTime = true;
    s.step("an idle world", 120.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        return c.T > 1.0 && WorldIdle();
    });
    s.step("orbit for 10 s", 60.0, [](ScenarioCtx& c) {
        Planetoid& b = *c.body;
        const float R = b.radius * b.scale;
        if (!st.placed) {
            st = OrbitState{};
            const float d = 1.35f * R;
            const float g = Vector3Length(BodyGravityAt(b, Vector3Add(b.position, { 0.0f, d, 0.0f })));
            player.flyMode = false; player.grounded = false;
            player.position = c.world.renderOrigin + Vector3Add(b.position, { 0.0f, d, 0.0f });
            player.velocity = { sqrtf(g * d), 0.0f, 0.0f };
            st.placed = true; st.t0 = c.T;
            c.note(TextFormat("orbit start: R %.1f, %.1f m from centre at %.2f m/s (period %.0f s)",
                              R, d, sqrtf(g * d), 2.0f * PI * d / sqrtf(g * d)));
            return false;
        }
        const Vector3 feet = (player.position - c.world.renderOrigin).toFloat();
        const float d = Vector3Distance(feet, b.position);
        st.minD = std::min(st.minD, d); st.maxD = std::max(st.maxD, d);
        if (player.grounded) st.grounded = true;
        c.waitingFor("10 s of orbit");
        if (c.T - st.t0 < 10.0 && !st.grounded) return false;
        c.note(TextFormat("orbit after %.1f s: %.1f..%.1f m from centre, %s", c.T - st.t0, st.minD, st.maxD,
                          st.grounded ? "CRASHED into the surface" : (st.maxD > 3.0f * R ? "ESCAPED" : "stable")));
        c.check("never grounded", !st.grounded, "grounded = CRASHED into the surface");
        c.gt("stays off the surface", st.minD, 1.05f * R);
        c.lt("orbit spread", st.maxD - st.minD, 0.25f * 1.35f * R);
        c.lt("stays bound", st.maxD, 3.0f * R);
        return true;
    });
}
}

SCENARIO("space/orbit-bench") { Build(s); }
