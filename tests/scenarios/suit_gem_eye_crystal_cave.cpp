// suit/gem-eye-crystal-cave (#2276): the ore scanner with the Gem Eye perk reads a crystal cave's lining. The scan looks
// from a spot 8 m inside the wall of the crystal cave nearest the start (the one caves/crystal-view looks at; the player
// is not moved there: Suit_ScanAt). Without the perk the scan does not name the cave; with one rank (32 m) it reads
// quartz or amethyst, marked a crystal cave, at the wall's distance.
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
bool NamesTheCave() { return LocalSession().suit.scanKind.find("(crystal cave)") != std::string::npos; }
}

SCENARIO("suit/gem-eye-crystal-cave") {
    s.tags = { "caves", "gems", "suit" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 120.0;

    s.step("settle", 60.0, [](ScenarioCtx& c) { c.waitingFor("2 s of play and an idle world"); return c.T >= 2.0 && WorldIdle(); });
    s.step("the scan from inside the nearest crystal cave, without and with Gem Eye", 1.0, [](ScenarioCtx& c) {
        const Vector3 home = c.field->findSpawnDir(c.body->seed);
        std::vector<Vector3> chambers;
        c.field->caveMouthsList(home, 6000.0f, 3, chambers); // kind 3: chamber centres
        const Vector3 hc = Vector3Scale(home, c.field->radius);
        float best = 1e30f;
        Vector3 centre{};
        bool found = false;
        for (const Vector3& ch : chambers) {
            if (Underground_RegionAt(*c.field, ch) != UndergroundRegion::Crystal) continue;
            const float d = Vector3Distance(ch, hc);
            if (d < best) { best = d; centre = ch; found = true; }
        }
        if (!c.check("a crystal cave within 6 km of the start", found)) { c.fail("no crystal cave"); return true; }
        const Vector3 up = Vector3Normalize(centre);
        const Vector3 e1 = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        // The wall level with the centre, and a hollow spot ~8 m inside it (further in if a crystal stands there).
        Vector3 wall{}, at{};
        int kind = -1;
        if (!c.check("the field finds the cave's wall from inside it", c.field->crystalCaveNear(Vector3Add(centre, Vector3Scale(e1, 5.0f)), 100.0f, wall, kind))) return true;
        const Vector3 in = Vector3Normalize(Vector3Subtract(centre, wall));
        bool hollow = false;
        for (float d = 8.0f; d <= 14.0f && !hollow; d += 1.0f) {
            at = Vector3Add(wall, Vector3Scale(in, d));
            hollow = c.field->baseDensityLod(at, 0.25f) < ISO_LEVEL;
        }
        if (!c.check("a hollow spot 8-14 m inside the wall", hollow)) return true;
        const float wallDist = Vector3Distance(at, wall);
        c.metric("distance to the cave's nominal wall (m)", wallDist, "m");
        SuitState& suit = LocalSession().suit;
        auto& ranks = LocalSession().skills.ranks;
        const auto had = ranks.find("gem_eye");
        const int before = had == ranks.end() ? 0 : had->second;

        ranks.erase("gem_eye");
        Suit_ScanAt(*c.field, at);
        c.check("without Gem Eye: no crystal cave in the scan", !NamesTheCave(), suit.scanKind);

        ranks["gem_eye"] = 1;
        Suit_ScanAt(*c.field, at);
        c.check("with Gem Eye: the scan names the crystal cave", NamesTheCave(), suit.scanKind);
        c.check("as quartz or amethyst", suit.scanKind.rfind("quartz", 0) == 0 || suit.scanKind.rfind("amethyst", 0) == 0, suit.scanKind);
        c.check("at the wall's distance (within 1 m)", fabsf(suit.scanDist - wallDist) < 1.0f, TextFormat("%.1f vs %.1f m", suit.scanDist, wallDist));
        c.metric("scan distance (m)", suit.scanDist, "m");

        // 40 m outside the wall's reach of one rank (32 m): nothing of the cave.
        Suit_ScanAt(*c.field, Vector3Add(wall, Vector3Scale(in, -40.0f)));
        c.check("40 m behind the wall, one rank: out of reach", !NamesTheCave(), suit.scanKind);

        if (before > 0) ranks["gem_eye"] = before; else ranks.erase("gem_eye");
        return true;
    });
}
