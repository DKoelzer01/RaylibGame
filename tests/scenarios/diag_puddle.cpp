#include "scenario.h"
#include "fluid.h"
#include "player.h"
#include "world.h"
#include <raymath.h>
#include <cmath>
namespace {
struct St { Vector3 at{}; long long tick0 = -1; double v0 = 0; int k = 0; Fluid::Ledger l0{}; } P;
}
SCENARIO("diag/puddle") {
    s.tags = { "diag" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 1500.0;
    s.step("pour 1 m3", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        P = St{};
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        P.at = Vector3Add(feet, { 0, 0.5f, 6.0f });
        P.v0 = Fluid::GetStats().volume;
        P.l0 = Fluid::GetLedger();
        Fluid::Pour(*c.body, P.at, 1.0f);
        Fluid::SetSpeed(4);
        c.camera(Vector3Add(P.at, { 0, 5.0f, -4.0f }), P.at, { 0, 1, 0 });
        return true;
    });
    s.step("20 min", 1400.0, [](ScenarioCtx& c) {
        const double marks[5] = { 10, 60, 300, 600, 1200 };
        if (P.tick0 < 0) {
            c.waitingFor("the pour");
            if (Fluid::GetLedger().poured - P.l0.poured < 0.9) return false;
            P.tick0 = Fluid::GetStats().ticks;
        }
        const double t = (double)(Fluid::GetStats().ticks - P.tick0) * 0.025;
        if (t >= marks[P.k]) {
            const Fluid::Ledger l = Fluid::GetLedger();
            c.note(TextFormat("PUD old t=%.0f held=%.4f m3 near20=%.4f poured=%.4f ledgerDried=%.4f asleep=%d",
                              t, Fluid::GetStats().volume - P.v0, Fluid::WaterAt(*c.body, P.at, 20.0f),
                              l.poured - P.l0.poured, l.dried - P.l0.dried, (int)Fluid::Asleep()));
            ++P.k;
        }
        c.waitingFor(TextFormat("fluid time %.0f of 1200", t));
        return P.k >= 5;
    });
}
