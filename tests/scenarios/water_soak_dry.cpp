// water/soak-dry (#3681): soil soaks, rock does not. Two patches on the sandbox ground: a soil one (painted Gravel, the
// soft ground RAYLIBGAME_SOAK samples in fluid.cpp SoaksAt) and a rock one, 5 m apart, each poured with 0.025 m^3 of water
// and read again after 5 s and after 60 s of fluid time. Water held over a patch is the fill of an 8x8 grid of points over
// it (a 2 m patch, step 0.25 m), as litres. With RAYLIBGAME_SOAK on a film resting on soft soil thins every dry pass, while
// the rock's film thins only on the slow pass (#1944). Measured #3681 (sandbox, FLUID_CPU=1): at 5 s both patches hold their whole 25 L;
// at 61 s the soil holds 11.3 L (45%) and the rock 17.8 L (71%); the soil loses about twice what the rock does, not the guessed 10x.
// No parts and no plot cubes here: a part suppresses the soil bit (fluid.cpp:568).
#include "scenario.h"
#include "fluid.h"
#include "player.h"
#include "voxel.h"
#include "world.h"
#include "waterfield.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

namespace {
struct State {
    Vector3 soil{}, rock{}, e{}, up{}, n{};
    bool poured = false;
    float queuedSoil = 0, queuedRock = 0; // m^3 each pour queued (Fluid::Pour)
    long long tick0 = -1; // fluid ticks when the pour was queued (ticks run at 40 Hz: kTickSeconds = 0.025 s)
    bool built = false; double builtAt = 0.0; // the patches were built at scenario time builtAt s: the build runs once, not every tick
} S;

// A point `dx` east, `dy` up and `dz` north of `base` (body-local).
Vector3 At(Vector3 base, float dx, float dy, float dz) {
    return Vector3Add(base, Vector3Add(Vector3Scale(S.e, dx), Vector3Add(Vector3Scale(S.up, dy), Vector3Scale(S.n, dz))));
}

// Litres of water over the patch centred at `at`: the simulation's own bricks (Fluid::VolumeIn), not the drawn snapshot.
double Litres(ScenarioCtx& c, const WaterField::Snapshot& snap, Vector3 at) {
    (void)snap; // the simulation's own bricks are read instead
    return Fluid::VolumeIn(*c.body, At(at, 0.0f, 0.8f, 0.0f), S.e, S.up, S.n, Vector3{ 1.25f, 0.6f, 1.25f }) * 1000.0;
}

// Litres of water over the patch centred at `at` in the drawn snapshot: an 8x8 grid at -0.875..+0.875 m step 0.25 (a 2 m
// patch), each point's cell fill (0-255 of a cell) as volume; points outside a simulated cell (-1) count as dry.
double LitresSnap(ScenarioCtx& c, const WaterField::Snapshot& snap, Vector3 at) {
    double litres = 0.0;
    const float cellVol = WaterField::CellVolume();
    for (float dx = -0.875f; dx <= 0.875f; dx += 0.25f)
        for (float dz = -0.875f; dz <= 0.875f; dz += 0.25f) {
            const int f = WaterField::CellFill(snap, c.body->id, At(at, dx, 0.65f, dz), 0);
            if (f < 0) continue;
            litres += f / 255.0 * cellVol * 1000.0;
        }
    return litres;
}

// Fluid seconds since the pour.
double FluidTime() { return (double)(Fluid::GetStats().ticks - S.tick0) * 0.025; }
}

SCENARIO("water/soak-dry") {
    s.tags = { "fluid", "water" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_SOAK", "1" }, { "RAYLIBGAME_SPAWN_SCORE", "0" } }; // #1938: pinned to the old start; the scored start (#1883) moves the ground the patches are built on
    s.timeout = 360.0;
    s.step("build the caps and pens", 90.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!S.built) {
            S = State{};
            // The patches stand at the player's own spot: the surface under that spot (the field's elevation there sits 38.6 m
            // under the player, so it is found by a ray from 2 m above the player).
            const Vector3 pl = c.body->toLocalD(player.position).toFloat();
            const Vector3 upv = Vector3Normalize(pl);
            const Ray ray{ c.body->toWorld(Vector3Add(pl, Vector3Scale(upv, 2.0f))), Vector3Negate(c.body->dirToWorld(upv)) };
            TerrainHit hit;
            const bool got = RaycastTerrain(c.world, ray, 100.0f, hit) && hit.planetoid == c.body;
            c.check("ground under the player", got);
            if (!got) return true;
            const Vector3 feet = hit.local;
            S.up = Vector3Normalize(feet);
            S.e = Vector3Normalize(Vector3CrossProduct(S.up, fabsf(S.up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
            S.n = Vector3CrossProduct(S.up, S.e);
            S.soil = At(feet, 0, 0, 4); S.rock = At(feet, 0, 0, 9);
            S.poured = false; S.tick0 = -1;
            c.note(TextFormat("player height above surface: %.2f m", Vector3Length(pl) - Vector3Length(feet)));
            // Per patch P, with the body-local frame e (east), up, n (north): the cap of ground painted on it, then the pen cut
            // out of that cap, so what the patch holds stands on the painted ground and inside its own walls.
            const struct { Vector3 P; int paint; } patch[] = { { S.soil, 5 }, { S.rock, 0 } }; // paint 5: Gravel, a soft soil; 0: Rock
            for (const auto& P : patch) {
                const Vector3 e = S.e, up = S.up, n = S.n;
                // A box edit's radius is the bounding reach (the half extents' length): it sets the dirty-chunk and fluid bounds.
                TerrainEdit fill{ At(P.P, 0, 0.25f, 0), 2.7f, -1.0f, false, false, true, P.paint, false, false, true, Vector3{ 1.75f, 0.75f, 1.75f }, e, up, n };
                TerrainEdit cut{ At(P.P, 0, 0.975f, 0), 1.5f, -1.0f, true, false, false, -1, false, false, true, Vector3{ 1.0f, 0.375f, 1.0f }, e, up, n };
                ApplyTerrainEdits(*c.body, &fill, 1, EditCause::Test);
                ApplyTerrainEdits(*c.body, &cut, 1, EditCause::Test);
            }
            S.built = true; S.builtAt = c.t;
            return false;
        }
        c.waitingFor("the patches built (an idle world)");
        return c.t > S.builtAt + 2.0 && WorldIdle();
    });
    s.step("pour, measure at 5 s", 150.0, [](ScenarioCtx& c) {
        c.waitingFor("5 s of fluid time after the pour");
        if (c.t < 1.0 || !WorldIdle()) return false;
        if (!S.poured) {
            S.poured = true;
            S.queuedSoil = Fluid::Pour(*c.body, At(S.soil, 0, 0.8f, 0), 0.025f);
            S.queuedRock = Fluid::Pour(*c.body, At(S.rock, 0, 0.8f, 0), 0.025f);
            S.tick0 = Fluid::GetStats().ticks;
        }
        const double ft = FluidTime();
        if (ft < 5.0) return false;
        const WaterField::SnapshotPtr snap = WaterField::Current();
        c.check("a water snapshot", snap != nullptr);
        if (!snap) return true;
        const double soilL = Litres(c, *snap, S.soil), rockL = Litres(c, *snap, S.rock), pourL = 25.0;
        c.metric("water over the soil patch at 5 s (L of the 25 L pour)", soilL, "L");
        c.metric("water over the rock patch at 5 s (L of the 25 L pour)", rockL, "L");
        c.note(TextFormat("pour queued soil %.4f m3, rock %.4f m3; cell size %.3f m; capacity over soil %.3f m3, rock %.3f m3; soil cell: %s | cells at -0.3 0.3 0.65 0.9 m: %s / %s / %s / %s", S.queuedSoil, S.queuedRock, WaterField::CellSize(), Fluid::CapacityIn(*c.body, At(S.soil,0,0.8f,0), S.e, S.up, S.n, Vector3{1.25f,0.6f,1.25f}), Fluid::CapacityIn(*c.body, At(S.rock,0,0.8f,0), S.e, S.up, S.n, Vector3{1.25f,0.6f,1.25f}), Fluid::DebugCell(*c.body, At(S.soil,0,0.65f,0)).c_str(), Fluid::DebugCell(*c.body, At(S.soil,0,-0.3f,0)).c_str(), Fluid::DebugCell(*c.body, At(S.soil,0,0.3f,0)).c_str(), Fluid::DebugCell(*c.body, At(S.soil,0,0.65f,0)).c_str(), Fluid::DebugCell(*c.body, At(S.soil,0,0.9f,0)).c_str()));
        c.metric("soil patch via the drawn snapshot at 5 s (L)", LitresSnap(c, *snap, S.soil), "L");
        c.gt("soil holds water at 5 s (measured 100%)", soilL, 0.25 * pourL);
        c.gt("rock holds water at 5 s (measured 100%)", rockL, 0.25 * pourL);
        return true;
    });
    s.step("final measure at 60 s", 250.0, [](ScenarioCtx& c) {
        c.waitingFor("60 s of fluid time after the pour");
        if (S.tick0 < 0) return false;
        const double ft = FluidTime();
        if (ft < 60.0) return false; // (the fluid ticks run at 40 Hz whether its bricks sleep or not)
        const WaterField::SnapshotPtr snap = WaterField::Current();
        c.check("a water snapshot", snap != nullptr);
        if (!snap) return true;
        const double soilL = Litres(c, *snap, S.soil), rockL = Litres(c, *snap, S.rock), pourL = 25.0;
        c.note(TextFormat("after %.0f s of fluid time: soil %.3f L of the %.0f L pour, rock %.3f L", ft, soilL, pourL, rockL));
        c.metric("water over the soil patch at 60 s (L of the 25 L pour)", soilL, "L");
        c.metric("water over the rock patch at 60 s (L of the 25 L pour)", rockL, "L");
        c.lt("soil holds at most 65% of its pour (measured 45%)", soilL, 0.65 * pourL);
        c.gt("rock holds at least 50% of its pour (measured 71%)", rockL, 0.50 * pourL);
        c.check("soil holds less than 80% of rock (measured 64%)", soilL < 0.8 * rockL);
        return true;
    });
}
