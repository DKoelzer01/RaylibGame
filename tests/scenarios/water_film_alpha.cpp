// water/film-alpha (#3446): a ~1 cm film of water must show (a visibility floor: opacity, sky reflection, wet ground; only its very
// edge fades), and a 40 cm pool shows more. In the sandbox, a bowl (as in
// fluid/pond-shore, ~0.4 m of water at rest) and, 6 m beside it on the ground, a poured puddle that spreads to a film of a few
// millimetres to ~3 cm. From straight above the camera sees both. The same view is read before any water (the dry ground) and after the
// water has settled; the screen pixels over film cells (fill 1-32 units, under about 3 cm) and over the pool's middle (fill 64+) are compared
// with the dry view: the mean absolute colour change. Old shading (RAYLIBGAME_WATER_THICKNESS=0: every simulated vertex at least 0.3 m deep,
// alpha at least 50%) painted the film nearly as strongly as the pool. A first version of the thickness shading faded opacity to 0 with
// the thickness and left the film at ~4.7/255 (invisible from above, the user's ruling of 2026-12-10); now the film must change the
// picture by at least 8/255 and a third of the pool's change. The body-local "up" is the radial direction here (the sandbox is a body of its own, its spawn far from the +y axis).
#include "scenario.h"
#include "fluid.h"
#include "player.h"
#include "voxel.h"
#include "world.h"
#include "waterfield.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>

namespace {
struct State {
    Vector3 bowl{}, puddle{}, mid{}, up{}, e{}, n{};
    Image dry{};
    bool haveDry = false, poured = false;
} S;

// A point `dx` east, `dy` up and `dz` north of `base` (body-local).
Vector3 At(Vector3 base, float dx, float dy, float dz) {
    return Vector3Add(base, Vector3Add(Vector3Scale(S.e, dx), Vector3Add(Vector3Scale(S.up, dy), Vector3Scale(S.n, dz))));
}

void Look(ScenarioCtx& c) { c.camera(At(S.mid, 0.0f, 7.0f, 0.0f), S.mid, S.n); } // straight down, north up the screen

// Mean |wet - dry| over a (2 half + 1)^2 pixel patch at the screen position of body-local `at`, 0..255 per channel.
double Change(ScenarioCtx& c, const Image& wet, Vector3 at, int half) {
    const Vector2 s = GetWorldToScreen(c.body->toWorld(at), c.world.camera);
    const Color* w = (const Color*)wet.data;
    const Color* d = (const Color*)S.dry.data;
    double sum = 0.0; int n = 0;
    for (int y = (int)s.y - half; y <= (int)s.y + half; ++y)
        for (int x = (int)s.x - half; x <= (int)s.x + half; ++x) {
            if (x < 0 || y < 0 || x >= wet.width || y >= wet.height) continue;
            const Color a = w[y * wet.width + x], b = d[y * wet.width + x];
            sum += (abs((int)a.r - (int)b.r) + abs((int)a.g - (int)b.g) + abs((int)a.b - (int)b.b)) / 3.0;
            ++n;
        }
    return n ? sum / n : 0.0;
}
}

SCENARIO("water/film-alpha") {
    s.tags = { "fluid", "water", "visual" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_FLUID_NOEVAP", "1" } };
    s.needsRender = true; // reads the screen
    s.timeout = 150.0;
    s.step("carve a bowl, mark the puddle site", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        S = State{};
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        S.up = Vector3Normalize(feet);
        S.e = Vector3Normalize(Vector3CrossProduct(S.up, fabsf(S.up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        S.n = Vector3CrossProduct(S.up, S.e);
        S.bowl = At(feet, -3.0f, 0.0f, 8.0f);
        S.puddle = At(feet, 3.0f, 0.0f, 8.0f);
        S.mid = At(feet, 0.0f, 0.0f, 8.0f);
        TerrainEdit cut{ At(S.bowl, 0.0f, 2.4f, 0.0f), 3.0f, -1.0f, true }; // a bowl 0.6 m deep
        ApplyTerrainEdits(*c.body, &cut, 1, EditCause::Test);
        return true;
    });
    s.step("read the dry view", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("the bowl built (an idle world)");
        Look(c);
        if (c.t < 2.0 || !WorldIdle()) return false;
        S.dry = LoadImageFromScreen();
        ImageFormat(&S.dry, PIXELFORMAT_UNCOMPRESSED_R8G8B8A8);
        S.haveDry = true;
        return true;
    });
    s.step("pour a pool and a puddle, let them settle", 60.0, [](ScenarioCtx& c) {
        Look(c);
        if (c.t < 0.5) return false;
        if (!S.poured) {
            S.poured = true;
            Fluid::Pour(*c.body, At(S.bowl, 0.0f, -0.3f, 0.0f), 1.5f);
            Fluid::Pour(*c.body, At(S.puddle, 0.0f, 0.3f, 0.0f), 0.06f);
        }
        return c.t > 25.0;
    });
    s.step("compare the film and the pool with the dry view", 20.0, [](ScenarioCtx& c) {
        Look(c);
        if (c.t < 0.5) return false;
        const WaterField::SnapshotPtr snap = WaterField::Current();
        c.check("a water snapshot", snap != nullptr);
        if (!snap || !S.haveDry) return true;
        Image wet = LoadImageFromScreen();
        ImageFormat(&wet, PIXELFORMAT_UNCOMPRESSED_R8G8B8A8);
        if (wet.width != S.dry.width || wet.height != S.dry.height) { c.fail("the window changed size between the views"); UnloadImage(wet); return true; }
        // Film: ground points around the puddle whose cell holds 1-32 fill units (first wet cell within -0.25..0.3 m of the ground).
        double filmSum = 0.0; int films = 0;
        for (float dx = -3.0f; dx <= 3.0f; dx += 0.1f)
            for (float dz = -3.0f; dz <= 3.0f; dz += 0.1f) {
                int fill = 0;
                for (float w = -0.25f; w <= 0.3f && fill <= 0; w += 0.125f)
                    fill = WaterField::CellFill(*snap, c.body->id, At(S.puddle, dx, w, dz), 0);
                if (fill < 1 || fill > 32) continue;
                filmSum += Change(c, wet, At(S.puddle, dx, 0.0f, dz), 2);
                ++films;
            }
        // Pool: the bowl's middle, within 0.8 m, 0.45 m under the ground (the bowl is 0.6 m deep: a deep cell where it holds water).
        double poolSum = 0.0; int pools = 0;
        for (float dx = -0.8f; dx <= 0.8f; dx += 0.2f)
            for (float dz = -0.8f; dz <= 0.8f; dz += 0.2f) {
                if (WaterField::CellFill(*snap, c.body->id, At(S.bowl, dx, -0.45f, dz), 0) < 64) continue; // 64+: deeper than a film
                poolSum += Change(c, wet, At(S.bowl, dx, -0.2f, dz), 2);
                ++pools;
            }
        UnloadImage(wet);
        UnloadImage(S.dry);
        S.haveDry = false;
        const double film = films ? filmSum / films : 0.0, pool = pools ? poolSum / pools : 0.0;
        c.note(TextFormat("film: %d samples, mean change %.1f /255; pool: %d samples, mean change %.1f /255; ratio %.2f", films, film, pools, pool, pool > 0.0 ? film / pool : 0.0));
        c.metric("film change vs dry view", film, "/255", false);
        c.metric("pool change vs dry view", pool, "/255", false);
        c.gt("film samples (cells of 1-32 units on the puddle)", films, 30.0);
        c.gt("pool samples (deep cells in the bowl)", pools, 8.0);
        c.gt("the pool is visible against the dry view (/255)", pool, 12.0);
        c.gt("a ~1 cm film shows against the dry view (/255; the visibility floor, user 2026-12-10)", film, 8.0);
        c.check("a film changes the picture at least a third as much as a 40 cm pool does", film > 0.33 * pool);
        return true;
    });
}
