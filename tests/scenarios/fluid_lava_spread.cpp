// fluid/lava-spread (#1469): lava is a slow, viscous fluid kind (fluids.txt: viscosity 50 against water's 5). 0.3 m^3 poured
// on the sandbox's flat ground; after 6 s the share of it still within 1.5 m of the spot is read (the fluid's own bricks,
// Fluid::VolumeIn): lava stays in a heap where the same volume of water has spread out into a film. The water variant is
// the reference the lava's share is compared with. The default (GPU) path; -cpu runs the CPU kernel.
#include "scenario.h"
#include "fluid.h"
#include "world.h"
#include <raymath.h>
#include <cmath>
#include <string>

namespace {
struct State { Vector3 home{}, ax{}, ay{}, spot{}; int kind = -1; } S;

void Build(ScenarioDef& s, const char* kindName) {
    s.tags = { "fluid" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 90.0;
    s.step("settle", 30.0, [](ScenarioCtx& c) { c.waitingFor("2 s of play and an idle world"); return c.T >= 2.0 && WorldIdle(); });
    s.step("pour 0.3 m^3 on flat ground", 2.0, [kindName](ScenarioCtx& c) {
        S = State{};
        S.home = c.field->findSpawnDir(c.body->seed);
        S.ax = Vector3Normalize(Vector3CrossProduct(S.home, { 0, 1, 0 })); S.ay = Vector3CrossProduct(S.ax, S.home);
        S.spot = Vector3Scale(S.home, c.field->radius + c.field->elevation(S.home) + 0.3f);
        S.kind = std::string(kindName) == "water" ? 0 : Fluid::KindByName(kindName);
        if (S.kind < 0) { c.fail(std::string("no ") + kindName + " fluid"); return true; }
        Fluid::Pour(*c.body, S.spot, 0.3f, S.kind);
        c.camera(Vector3Add(S.spot, Vector3Add(Vector3Scale(S.home, 3.0f), Vector3Scale(S.ay, -4.0f))), S.spot, S.home);
        return true;
    });
    s.step("let it spread", 20.0, [kindName](ScenarioCtx& c) {
        c.camera(Vector3Add(S.spot, Vector3Add(Vector3Scale(S.home, 3.0f), Vector3Scale(S.ay, -4.0f))), S.spot, S.home);
        c.waitingFor("6 s of spreading");
        if (c.t < 6.0) return false;
        const Vector3 up = Vector3Normalize(S.spot);
        const double near = Fluid::VolumeIn(*c.body, S.spot, S.ax, S.ay, up, { 1.5f, 1.5f, 1.0f });
        const double all = Fluid::VolumeIn(*c.body, S.spot, S.ax, S.ay, up, { 30.0f, 30.0f, 3.0f });
        const double share = all > 0.0 ? near / all : 0.0;
        c.note(TextFormat("%s: %.3f of %.3f m^3 within 1.5 m (share %.2f; %s)", kindName, near, all, share, Fluid::GpuMode() ? "GPU" : "CPU"));
        c.metric("share within 1.5 m after 6 s", share, "", false);
        c.near("no fluid lost or made (m^3)", all, 0.3, 0.02);
        // Seed 42 on the sandbox: lava 0.96, water 0.69 (GPU and CPU alike): the limits sit between them.
        if (std::string(kindName) == "lava") c.gt("lava stays in a heap: share within 1.5 m", share, 0.85);
        else c.lt("water spreads out: share within 1.5 m (the reference)", share, 0.8);
        return true;
    });
}
}

SCENARIO("fluid/lava-spread") { Build(s, "lava"); }
SCENARIO("fluid/lava-spread-cpu") { s.env = { { "FLUID_CPU", "1" } }; Build(s, "lava"); }
SCENARIO("fluid/lava-spread-water") { Build(s, "water"); } // the reference: the same pour of water
