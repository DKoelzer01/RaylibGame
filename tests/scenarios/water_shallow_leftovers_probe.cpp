// water/shallow-leftovers-probe (#3895, investigation only, never merged): a diagnostic copy of the shallow
// leftovers scenario with per-sample grid and 3D scan probes.
#include "scenario.h"
#include "fluid.h"
#include "waterfield.h"
#include "player.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cstdio>

namespace {
struct PState {
    Vector3 at{};
    double gy = 0;
    long long tick0 = -1;
    Fluid::Ledger l0{};
    double v0 = 0, nextSample = 2.0, filmZeroAt = -1;
    int films = -1, specks = -1, samples = 0, maxFilms = 0;
    int scanCells = 0, scanUnits = 0, scanFilms = 0;
    double minX = 0, maxX = 0, minY = 0, maxY = 0, minZ = 0, maxZ = 0;
} P;
}

SCENARIO("water/shallow-leftovers-probe") {
    s.tags = { "fluid", "water" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 1200.0;

    s.step("pour 0.1 m^3 on flat ground", 30.0, [](ScenarioCtx& c) {
        if (c.T < 1.0 || !WorldIdle()) return false;
        P = PState{};
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        P.at = Vector3Add(feet, Vector3Add(Vector3Scale({ 0, 0, 1 }, 6.0f), Vector3Scale({ 0, 1, 0 }, 0.5f)));
        P.gy = feet.y;
        P.v0 = Fluid::GetStats().volume;
        P.l0 = Fluid::GetLedger();
        P.tick0 = -1;
        Fluid::Pour(*c.body, P.at, 0.1f);
        return true;
    });

    s.step("probe", 1000.0, [](ScenarioCtx& c) {
        if (P.tick0 < 0) {
            c.waitingFor("the pour in the simulation");
            if (Fluid::GetLedger().poured - P.l0.poured < 0.09) return false;
            P.tick0 = Fluid::GetStats().ticks;
        }
        const double t = (double)(Fluid::GetStats().ticks - P.tick0) * 0.025;
        if (t >= P.nextSample) {
            P.nextSample += 5.0;
            ++P.samples;
            P.films = 0;
            P.specks = 0;
            for (int ix = -10; ix <= 10; ++ix) {
                for (int iz = -10; iz <= 10; ++iz) {
                    const Vector3 p = { P.at.x + ix * 0.25f, P.gy + 0.1f, P.at.z + iz * 0.25f };
                    const int f = WaterField::CellFill(*WaterField::Current(), c.body->id, p, 0);
                    if (f >= 3) ++P.films;
                    else if (f >= 1) ++P.specks;
                }
            }
            P.maxFilms = std::max(P.maxFilms, P.films);
            if (P.films == 0 && P.filmZeroAt < 0) P.filmZeroAt = t;

            P.scanCells = 0;
            P.scanUnits = 0;
            P.scanFilms = 0;
            P.minX = P.maxX = P.minY = P.maxY = P.minZ = P.maxZ = 0;
            for (int ix = -8; ix <= 8; ++ix) {
                for (int iz = -8; iz <= 8; ++iz) {
                    for (int iy = -4; iy <= 4; ++iy) {
                        const float x = P.at.x + ix * 0.25f;
                        const float y = P.gy + iy * 0.25f;
                        const float z = P.at.z + iz * 0.25f;
                        const Vector3 p = { x, y, z };
                        const int f = WaterField::CellFill(*WaterField::Current(), c.body->id, p, 0);
                        if (f >= 1) {
                            ++P.scanCells;
                            P.scanUnits += f;
                            if (f >= 3) ++P.scanFilms;
                            if (P.scanCells == 1) {
                                P.minX = P.maxX = x;
                                P.minY = P.maxY = y;
                                P.minZ = P.maxZ = z;
                            } else {
                                P.minX = std::min(P.minX, x); P.maxX = std::max(P.maxX, x);
                                P.minY = std::min(P.minY, y); P.maxY = std::max(P.maxY, y);
                                P.minZ = std::min(P.minZ, z); P.maxZ = std::max(P.maxZ, z);
                            }
                        }
                    }
                }
            }
            const double since0 = P.filmZeroAt < 0 ? -1 : t - P.filmZeroAt;
            printf("[probe] t=%.1f since0=%.1f films=%d specks=%d volLeft=%.10f scanCells=%d scanUnits=%d scanFilms=%d x=[%.2f,%.2f] y=[%.2f,%.2f] z=[%.2f,%.2f] at=(%.2f,%.2f,%.2f) gy=%.3f\n",
                t, since0, P.films, P.specks, Fluid::GetStats().volume - P.v0, P.scanCells, P.scanUnits, P.scanFilms,
                P.minX, P.maxX, P.minY, P.maxY, P.minZ, P.maxZ, P.at.x, P.at.y, P.at.z, P.gy);
            fflush(stdout);
        }
        if (P.filmZeroAt >= 0 && t - P.filmZeroAt >= 70.0) return true;
        if (t >= 300.0) return true;
        c.waitingFor(TextFormat("fluid time %.0f s, films %d, specks %d", t, P.films, P.specks));
        return false;
    });

    s.step("report", 5.0, [](ScenarioCtx& c) {
        printf("[probe] end volLeft=%.10f filmZeroAt=%.1f\n", Fluid::GetStats().volume - P.v0, P.filmZeroAt);
        fflush(stdout);
        return true;
    });
}
