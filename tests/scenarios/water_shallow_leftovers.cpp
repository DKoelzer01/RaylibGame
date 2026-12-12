// water/shallow-leftovers: 0.1 m^3 poured on flat sandbox ground; the shallow leftovers must not persist.
// Asserts within 300 s of fluid time: no film left (CellFill>=3), at most 2 speck cells (CellFill 1-2), under 1 L held.
// (#3895) the wait stops when the leftover volume stays under 0.0005 m^3 for 5 s, or at 300 s.
#include "scenario.h"
#include "fluid.h"
#include "waterfield.h"
#include "player.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>

namespace {
struct State {
    Vector3 at{};
    double gy = 0;
    long long tick0 = -1;
    Fluid::Ledger l0{};
    double v0 = 0, nextSample = 2.0, filmZeroAt = -1, lowSince = -1;
    int films = -1, specks = -1, samples = 0, maxFilms = 0;
} S;
}

SCENARIO("water/shallow-leftovers") {
    s.tags = { "fluid", "water" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_SOAK", "1" } }; // (#3681) thin spills soak into dry soil; opt-in
    s.timeout = 800.0; // 300 s of fluid time x runner wall/fluid up to 1.5 x 1.5 margin, plus setup

    s.step("pour 0.1 m^3 on flat ground", 30.0, [](ScenarioCtx& c) {
        if (c.T < 1.0 || !WorldIdle()) return false;
        S = State{};
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        S.at = Vector3Add(feet, Vector3Add(Vector3Scale({ 0, 0, 1 }, 6.0f), Vector3Scale({ 0, 1, 0 }, 0.5f)));
        S.gy = feet.y;
        S.v0 = Fluid::GetStats().volume;
        S.l0 = Fluid::GetLedger();
        S.tick0 = -1;
        Fluid::Pour(*c.body, S.at, 0.1f);
        return true;
    });

    s.step("wait for the leftovers to go (300 s of fluid time)", 700.0, [](ScenarioCtx& c) {
        if (S.tick0 < 0) {
            c.waitingFor("the pour in the simulation");
            if (Fluid::GetLedger().poured - S.l0.poured < 0.09) return false;
            S.tick0 = Fluid::GetStats().ticks;
        }
        const double t = (double)(Fluid::GetStats().ticks - S.tick0) * 0.025;
        // (#3681) A sleeping brick still dries: the dry pass runs every 2 s on sleeping bricks (#454), so sleep is not final.
        if (t >= S.nextSample) {
            S.nextSample += 5.0;
            ++S.samples;
            S.films = 0;
            S.specks = 0;
            // 21x21 grid, 0.25 m apart, x,z -2.5..2.5 around S.at, y=S.gy+0.1
            for (int ix = -10; ix <= 10; ++ix) {
                for (int iz = -10; iz <= 10; ++iz) {
                    const Vector3 p = { S.at.x + ix * 0.25f, S.gy + 0.1f, S.at.z + iz * 0.25f };
                    const int f = WaterField::CellFill(*WaterField::Current(), c.body->id, p, 0);
                    if (f >= 3) ++S.films;
                    else if (f >= 1) ++S.specks;
                }
            }
            // (#3895) local up is ~61 deg off world y: the plane at y=gy+0.1 crosses the wet layer in a thin strip.
            // Also scan a box around S.at (+-2 m x/z, +-1.25 m y, 0.25 m steps); a shared cell counts twice.
            for (int ix = -8; ix <= 8; ++ix) {
                for (int iy = -5; iy <= 5; ++iy) {
                    for (int iz = -8; iz <= 8; ++iz) {
                        const Vector3 p = { S.at.x + ix * 0.25f, S.at.y + iy * 0.25f, S.at.z + iz * 0.25f };
                        const int f = WaterField::CellFill(*WaterField::Current(), c.body->id, p, 0);
                        if (f >= 3) ++S.films;
                        else if (f >= 1) ++S.specks;
                    }
                }
            }
            S.maxFilms = std::max(S.maxFilms, S.films);
            if (S.films == 0 && S.filmZeroAt < 0) S.filmZeroAt = t;
        }
        // (#3895) stop on the water, not films==0 + 10 s: the dry pass removes one unit per 2 s, so ~0.016 m^3
        // was still held at films==0. Volume only falls; the 5 s hold is a margin.
        const double left = Fluid::GetStats().volume - S.v0;
        if (left < 0.0005) {
            if (S.lowSince < 0) S.lowSince = t;
            else if (t - S.lowSince >= 5.0) return true;
        } else {
            S.lowSince = -1;
        }
        if (t >= 300.0) return true;
        c.waitingFor(TextFormat("fluid time %.0f s, left %.4f m^3, films %d, specks %d", t, left, S.films, S.specks));
        return false;
    });

    s.step("report", 5.0, [](ScenarioCtx& c) {
        c.gt("leftovers were present (max films)", S.maxFilms, 0);
        c.eq("no films left (cells)", S.films, 0);
        c.lt("specks left (cells)", S.specks, 3);
        c.lt("water left (m^3)", Fluid::GetStats().volume - S.v0, 0.001);
        c.gt("water poured (m^3)", Fluid::GetLedger().poured - S.l0.poured, 0.09);
        c.metric("films gone after (s of fluid time)", S.filmZeroAt >= 0 ? S.filmZeroAt : 300.0, "s", true);
        c.metric("asleep at the end", Fluid::Asleep() ? 1.0 : 0.0, "", true);
        return true;
    });
}
