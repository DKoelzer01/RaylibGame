// suit/gem-eye-crystal-cave (#2276): the ore scanner with the Gem Eye perk reads a crystal cave's lining. The player
// hovers 8 m inside the wall of the crystal cave nearest the start (the one caves/crystal-view looks at), an ore scanner
// fitted. Without the perk the scan does not name the cave; with one rank (32 m) it reads quartz or amethyst, marked a
// crystal cave, at the wall's distance.
#include "inventory.h"
#include "player.h"
#include "playersession.h"
#include "scenario.h"
#include "suit.h"
#include "underground.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <cmath>
#include <string>
#include <vector>

namespace {
struct State { bool found = false; Vector3 at{}, wall{}, up{}; float wallDist = 0.0f; } S;
bool NamesTheCave() { return LocalSession().suit.scanKind.find("(crystal cave)") != std::string::npos; }
}

SCENARIO("suit/gem-eye-crystal-cave") {
    s.tags = { "caves", "gems", "suit" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 240.0;

    s.step("settle", 60.0, [](ScenarioCtx& c) { c.waitingFor("2 s of play and an idle world"); return c.T >= 2.0 && WorldIdle(); });
    s.step("into the nearest crystal cave, an ore scanner fitted, no perk", 1.0, [](ScenarioCtx& c) {
        const Vector3 home = c.field->findSpawnDir(c.body->seed);
        std::vector<Vector3> chambers;
        c.field->caveMouthsList(home, 6000.0f, 3, chambers); // kind 3: chamber centres
        const Vector3 hc = Vector3Scale(home, c.field->radius);
        float best = 1e30f;
        Vector3 centre{};
        for (const Vector3& ch : chambers) {
            if (Underground_RegionAt(*c.field, ch) != UndergroundRegion::Crystal) continue;
            const float d = Vector3Distance(ch, hc);
            if (d < best) { best = d; centre = ch; S.found = true; }
        }
        if (!c.check("a crystal cave within 6 km of the start", S.found)) { c.fail("no crystal cave"); return true; }
        S.up = Vector3Normalize(centre);
        const Vector3 e1 = Vector3Normalize(Vector3CrossProduct(S.up, fabsf(S.up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        // The wall level with the centre, and a hollow spot ~8 m inside it (further in if a crystal stands there).
        int kind = -1;
        if (!c.check("the field finds the cave's wall from inside it", c.field->crystalCaveNear(Vector3Add(centre, Vector3Scale(e1, 5.0f)), 100.0f, S.wall, kind))) { S.found = false; return true; }
        const Vector3 in = Vector3Normalize(Vector3Subtract(centre, S.wall));
        bool hollow = false;
        for (float d = 8.0f; d <= 14.0f && !hollow; d += 1.0f) {
            S.at = Vector3Add(S.wall, Vector3Scale(in, d));
            hollow = c.field->baseDensityLod(S.at, 0.25f) < ISO_LEVEL;
        }
        if (!c.check("a hollow spot 8-14 m inside the wall", hollow)) { S.found = false; return true; }
        S.wallDist = Vector3Distance(S.at, S.wall);
        c.metric("distance to the cave's nominal wall (m)", S.wallDist, "m");
        if (inventory.count("ore_scanner") == 0) inventory.add("ore_scanner", 1);
        c.check("an ore scanner fitted", Suit_Fit("ore_scanner"));
        LocalSession().skills.ranks.erase("gem_eye");
        player.flyMode = true;
        player.placeAt(c.world, *c.body, c.body->toWorld(S.at));
        return true;
    });
    s.step("without Gem Eye the scan does not name the cave", 30.0, [](ScenarioCtx& c) {
        if (!S.found) return true;
        c.camera(S.at, S.wall, S.up);
        if (c.t < 2.5) return false; // (the scanner looks once a second)
        c.check("no crystal cave in the scan", !NamesTheCave(), LocalSession().suit.scanKind);
        LocalSession().skills.ranks["gem_eye"] = 1;
        return true;
    });
    s.step("with Gem Eye it reads the lining", 30.0, [](ScenarioCtx& c) {
        if (!S.found) return true;
        c.camera(S.at, S.wall, S.up);
        if (c.t < 2.5) return false;
        const SuitState& suit = LocalSession().suit;
        c.check("the scan names the crystal cave", NamesTheCave(), suit.scanKind);
        c.check("as quartz or amethyst", suit.scanKind.rfind("quartz", 0) == 0 || suit.scanKind.rfind("amethyst", 0) == 0, suit.scanKind);
        c.check("at the wall's distance (within 1 m)", fabsf(suit.scanDist - S.wallDist) < 1.0f, TextFormat("%.1f vs %.1f m", suit.scanDist, S.wallDist));
        c.metric("scan distance (m)", suit.scanDist, "m");
        return true;
    });
}
