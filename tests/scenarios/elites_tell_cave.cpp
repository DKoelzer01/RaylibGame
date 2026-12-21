// elites/tell-cave (#3355, PR C): the eight elite tells in the dark of a cavern. A row of nine thornbacks on a floor 12 m
// from the nearest large cavern (kind 4) centre, lit by a light at the eye; the first eight are elite id 1..8 and the
// ninth stays plain. Held at rest and in profile so a person can judge the names, colours and auras in a cave capture.
#include "scenario.h"
#include "animals.h"
#include "elites.h"
#include "voxel.h"
#include "player.h"
#include "world.h"
#include <raymath.h>
#include <vector>

namespace {
constexpr int kCount = 9;
struct State { bool found = false; Vector3 at{}, up{}, e1{}, e2{}, eye{}; Vector3 spot[kCount]{}; uint64_t net[kCount]{}; } S;

// (#2502) Pillars and boulders stand in the cavern: the planned eye can be inside one. The nearest spot with 2 m of open
// space around it (rings out to 12 m at four heights); the planned eye if there is none (the no-clip check then says so).
Vector3 FreeEye(const DensityField& f, Vector3 want, Vector3 up, Vector3 e1, Vector3 e2) {
    auto open = [&](Vector3 p) { return f.density(p, nullptr) < ISO_LEVEL; };
    auto clear = [&](Vector3 p) {
        if (!open(p)) return false;
        for (int a = -1; a <= 1; ++a)
            for (int b = -1; b <= 1; ++b)
                for (int u = -1; u <= 1; ++u) {
                    if (a == 0 && b == 0 && u == 0) continue;
                    const int n = (a != 0) + (b != 0) + (u != 0);
                    if (n == 2) continue; // the 6 axes and the 8 corners: 14 directions
                    const Vector3 d = Vector3Normalize(Vector3Add(Vector3Add(Vector3Scale(e1, (float)a), Vector3Scale(e2, (float)b)), Vector3Scale(up, (float)u)));
                    if (!open(Vector3Add(p, Vector3Scale(d, 2.0f)))) return false;
                }
        return true;
    };
    if (clear(want)) return want;
    const float heights[4] = { 0.0f, 1.5f, -1.0f, 3.0f };
    for (int r = 1; r <= 12; ++r)
        for (float h : heights)
            for (int i = 0; i < 16; ++i) {
                const float ang = 6.2831853f * (float)i / 16.0f;
                const Vector3 side = Vector3Add(Vector3Scale(e1, cosf(ang)), Vector3Scale(e2, sinf(ang)));
                const Vector3 p = Vector3Add(Vector3Add(want, Vector3Scale(up, h)), Vector3Scale(side, (float)r));
                if (clear(p)) return p;
            }
    return want;
}

// The first solid point along -up within 40 m; the spot is the previous open point plus 0.1 m up.
bool FindFloor(const PlanetField& f, Vector3 p, Vector3 down, Vector3 up, Vector3& spot) {
    Vector3 last = p;
    for (float d = 0.25f; d <= 40.0f + 0.0001f; d += 0.25f) {
        p = Vector3Add(last, Vector3Scale(down, 0.25f));
        if (f.density(p, nullptr) >= ISO_LEVEL) {
            spot = Vector3Add(last, Vector3Scale(up, 0.1f));
            return true;
        }
        last = p;
    }
    return false;
}
}

SCENARIO("elites/tell-cave") {
    s.tags = { "elites", "caves", "visual" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_CAMERA_LIGHT", "1" } };
    s.timeout = 200.0;
    s.needsRender = true;

    s.step("settle", 60.0, [](ScenarioCtx& c) {
        c.waitingFor("2 s of play and an idle world");
        return c.T >= 2.0 && WorldIdle();
    });
    s.step("the nearest cavern", 1.0, [](ScenarioCtx& c) {
        const Vector3 home = c.field->findSpawnDir(c.body->seed);
        std::vector<Vector3> at; std::vector<float> radii;
        c.field->caveMouthsList(home, 3000.0f, 4, at, &radii);
        float best = 1e30f;
        for (size_t i = 0; i < at.size(); ++i) {
            const float d = Vector3Distance(Vector3Scale(Vector3Normalize(at[i]), c.field->radius), Vector3Scale(home, c.field->radius));
            if (d < best) { best = d; S.at = at[i]; S.found = true; }
        }
        if (!c.check("a cavern within 3 km of the start", S.found)) { c.fail("no cavern"); return true; }
        S.up = Vector3Normalize(S.at);
        S.e1 = Vector3Normalize(Vector3CrossProduct(S.up, fabsf(S.up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        S.e2 = Vector3CrossProduct(S.up, S.e1);
        return true;
    });
    s.step("built", 90.0, [](ScenarioCtx& c) {
        if (!S.found) return true;
        S.eye = FreeEye(*c.field, Vector3Add(S.at, Vector3Scale(S.up, 3.0f)), S.up, S.e1, S.e2);
        c.camera(S.eye, Vector3Add(S.eye, Vector3Scale(S.e1, 20.0f)), S.up);
        c.waitingFor("the cavern's terrain built (an idle world)");
        return c.t > 2.0 && WorldIdle();
    });
    s.step("nine thornbacks", 10.0, [](ScenarioCtx& c) {
        if (!S.found) return true;
        static bool spawned = false;
        if (!spawned) {
            spawned = true;
            c.cue();
            Animals_SetNaturalSpawns(false);
            Animals_SetThreats(false);
            const Vector3 down = Vector3Scale(S.up, -1.0f);
            for (int k = 0; k < kCount; ++k) {
                // the row 9 m off along e1 from the eye, 3.5 m apart; the march down starts a little above the eye (open air)
                const Vector3 p = Vector3Add(Vector3Add(S.eye, Vector3Scale(S.e1, 9.0f)), Vector3Scale(S.e2, 3.5f * (float)(k - 4)));
                if (c.field->density(p, nullptr) >= ISO_LEVEL || !FindFloor(*c.field, p, down, S.up, S.spot[k])) { c.fail(TextFormat("no open floor for animal %d", k)); return true; }
                // Animals_Spawn places on the planet's surface (not in a cave): spawn at the player's feet, then hold each at its
                // cave spot with Animals_TestPin below.
                const Vector3 feet = c.body->toLocalD(player.position).toFloat();
                const int before = Animals_Count();
                Animals_Spawn(c.world, *c.body, "thornback", feet, 1, false, 3.0f);
                if (Animals_Count() <= before) { c.fail("no thornback spawned"); return true; }
                S.net[k] = Animals_NetId(Animals_Count() - 1);
                Animals_TestMakeElite(Animals_Count() - 1, k < 8 ? k + 1 : 0); // (the ninth is plain: a natural spawn may have rolled one)
            }
        }
        // the eye at the cavern's centre, the row 12 m off along e1, seen broadside
        const Vector3 rowMid = Vector3Add(S.spot[kCount / 2], Vector3Scale(S.up, 0.8f));
        c.camera(S.eye, rowMid, S.up);
        c.waitingFor("3 s for the tells to draw");
        for (int k = 0; k < kCount; ++k) {
            const int i = Animals_FindNet(S.net[k]);
            if (i < 0) { c.fail("thornback is gone"); return true; }
            Animals_TestPin(i, S.spot[k], S.e2);
        }
        if (c.t <= 3.0) return false;
        for (int k = 0; k < kCount; ++k)
            c.eq("elite id", static_cast<double>(Animals_EliteOf(Animals_FindNet(S.net[k]))), k < 8 ? k + 1 : 0);
        c.shot("elite_tell_cave", 100.0);
        return true;
    });
}
