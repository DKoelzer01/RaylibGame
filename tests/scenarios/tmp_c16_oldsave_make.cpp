// TMP (#2317), never merged: a save with real poured water in a dug pit and a partly drained pond, kept in /cache.
#include "scenario.h"
#include "fluid.h"
#include "s0world.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <filesystem>

namespace {
const char* const kDir = "/cache/c16-oldsave/make";
struct St { Vector3 pond{}, pit{}, mid{}, out{}; float r = 0, level = 0; bool poured = false; } S;
double In(ScenarioCtx& c, Vector3 at, float h) { return Fluid::VolumeIn(*c.body, at, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 }, { h, h, h }); }
}

SCENARIO("tmp/c16-oldsave-make") {
    s.tags = { "tmp" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 900.0;
    s.record = false;
    s.step("dig", 120.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (!WorldIdle()) return false;
        const PlanetField* pf = c.field;
        const Vector3 home = pf->findSpawnDir(c.body->seed);
        Vector3 dir{};
        float r = 0, level = 0;
        for (const Vector3& bd : pf->bakePondsByDistance(home)) {
            const PlanetField::WaterSource ws = pf->waterSourceAt(bd);
            if (ws.kind != 3) continue;
            dir = ws.pondDir; level = ws.level; r = ws.pondR;
            break;
        }
        if (r <= 0) { c.fail("no pond"); return true; }
        const Vector3 out = Vector3Normalize(Vector3CrossProduct(dir, { 0, 1, 0 }));
        const Vector3 side = Vector3Normalize(Vector3CrossProduct(dir, out));
        const auto along = [&](Vector3 axis, float m) { return Vector3Normalize(Vector3Add(dir, Vector3Scale(axis, m / pf->radius))); };
        const auto at = [&](Vector3 d, float h) { return Vector3Scale(d, pf->radius + h); };
        const float bed = pf->elevation(dir);
        c.note(TextFormat("pond radius %.1f m, depth %.2f m", r, level - bed));
        std::vector<TerrainEdit> cut;
        // a ditch from inside the pond to a small hole outside: the pond drains partly
        for (float sv = r * 0.6f; sv <= r + 8.0f; sv += 0.8f)
            for (float h = level - 1.0f; h <= level + 3.0f; h += 1.0f) cut.push_back({ at(along(out, sv), h), 1.4f, -1.0f, true });
        cut.push_back({ at(along(out, r + 10.0f), level - 2.5f), 3.5f, -1.0f, true });
        // the dry pit for the poured water
        Vector3 pitDir{};
        for (float m = r + 45.0f; m < r + 300.0f; m += 10.0f) {
            const Vector3 d = along(side, m);
            if (pf->waterSourceAt(d).kind == 0 && !pf->inlandWaterNear(d, 15.0f) && pf->elevation(d) > 2.0f) { pitDir = d; break; }
        }
        if (Vector3Length(pitDir) < 0.5f) { c.fail("no dry spot"); return true; }
        const float ground = pf->elevation(pitDir);
        cut.push_back({ at(pitDir, ground - 1.0f), 3.5f, -1.0f, true });
        ApplyTerrainEdits(*c.body, cut.data(), cut.size(), EditCause::Test);
        S.pond = at(dir, level);
        S.mid = at(along(out, r + 10.0f), level - 2.5f);
        S.pit = at(pitDir, ground - 2.0f);
        S.r = r;
        c.camera(at(pitDir, ground + 20.0f), at(pitDir, ground - 2.0f), side);
        return true;
    });
    s.step("pour and settle", 400.0, [](ScenarioCtx& c) {
        if (!S.poured) {
            if (c.t < 3.0 || !WorldIdle()) return false;
            c.check("poured", Fluid::Pour(*c.body, S.pit, 12.0f) > 0.0f);
            S.poured = true;
        }
        c.waitingFor("the water asleep");
        return (c.t > 40.0 && Fluid::Asleep()) || c.t > 240.0;
    });
    s.step("save", 60.0, [](ScenarioCtx& c) {
        const double pit = In(c, S.pit, 8.0f), pond = In(c, S.pond, S.r + 15.0f), all = Fluid::GetStats().volume;
        c.note(TextFormat("BEFORE SAVE pit %.3f m3, pond %.3f m3, all %.3f m3, asleep %d, WorldSetting %d Only %d", pit, pond, all, (int)Fluid::Asleep(), (int)s0world::WorldSetting(), (int)s0world::Only()));
        c.check("water in the pit", pit > 5.0);
        c.check("water at the pond", pond > 5.0);
        c.check("env override absent", !getenv("RAYLIBGAME_WATER_S0") && !getenv("RAYLIBGAME_WATER_S0_ONLY"));
        std::filesystem::remove_all("/cache/c16-oldsave");
        std::filesystem::create_directories(kDir);
        SetWorldSavePath((std::string(kDir) + "/world.sav").c_str());
        c.check("saved", SaveWorld(c.world));
        if (FILE* f = fopen("/cache/c16-oldsave/meta.txt", "w")) {
            fprintf(f, "%.9g %.9g %.9g %.9g %.9g %.9g %.9g %.6f %.6f %.6f\n", S.pit.x, S.pit.y, S.pit.z, S.pond.x, S.pond.y, S.pond.z, S.r, pit, pond, all);
            fclose(f);
        }
        int lines = 0;
        if (FILE* f = fopen((std::string(kDir) + "/world.sav").c_str(), "r")) {
            char l[256];
            while (fgets(l, sizeof l, f)) lines += strncmp(l, "water_s0", 8) == 0;
            fclose(f);
        } else lines = -1;
        c.eq("water_s0 lines in the save", lines, 0);
        return true;
    });
}
