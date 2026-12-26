// TMP (#2317), never merged: loads the save tmp/c16-oldsave-make wrote on staging, through the menu's Load.
#include "scenario.h"
#include "fluid.h"
#include "menus.h"
#include "s0world.h"
#include "world.h"
#include <cstdio>
#include <cstdlib>
#include <raymath.h>
#include <filesystem>
#include <string>

extern int gameState;

namespace {
struct St { Vector3 pit{}, pond{}; float r = 0; double wpit = 0, wpond = 0, wall = 0; int phase = 0; long at = 0; double next = 0; } S;
double In(ScenarioCtx& c, Vector3 at, float h) { return Fluid::VolumeIn(*c.body, at, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 }, { h, h, h }); }

// as a player does it: Save & Quit to the main menu, then Load on the Load page
void Load(ScenarioDef& s, const std::string& run, bool lineAdded) {
    s.step(run + ": quit to the menu and load", 300.0, [run, lineAdded](ScenarioCtx& c) {
        namespace fs = std::filesystem;
        const std::string to = "/cache/c16-oldsave/stg-" + run;
        if (S.phase == 0) {
            if (!c.body || c.t < 1.0 || !WorldIdle()) return false;
            c.note(TextFormat("%s: before the menu, the world in play: WorldSetting %d", run.c_str(), (int)s0world::WorldSetting()));
            fs::remove_all(to);
            fs::copy("/cache/c16-oldsave/make", to, fs::copy_options::recursive);
            if (lineAdded) { // control: the same water in a save that says S0
                std::string text;
                if (FILE* f = fopen((to + "/world.sav").c_str(), "rb")) { char b[65536]; size_t n; while ((n = fread(b, 1, sizeof b, f))) text.append(b, n); fclose(f); }
                const size_t at = text.find("\nextras\n");
                if (!c.check("extras line found", at != std::string::npos)) return true;
                text.insert(at + 8, "water_s0 1\n");
                if (FILE* f = fopen((to + "/world.sav").c_str(), "wb")) { fwrite(text.data(), 1, text.size(), f); fclose(f); }
            }
            gMenuRequest = MenuResult{}; gMenuRequest.action = MenuAction::SaveAndQuit;
            S.phase = 1;
            return false;
        }
        if (S.phase == 1) {
            if (gameState != 0 || c.body) return false;
            c.note(TextFormat("%s: at the main menu, WorldSetting %d", run.c_str(), (int)s0world::WorldSetting()));
            gMenuRequest = MenuResult{}; gMenuRequest.action = MenuAction::LoadGame; gMenuRequest.path = to + "/world.sav";
            S.phase = 2;
            return false;
        }
        if (!c.body) return false;
        S.phase = 0;
        S.next = 0;
        return true;
    });
    s.step(run + ": measure", 400.0, [run, lineAdded](ScenarioCtx& c) {
        c.camera(Vector3Scale(S.pit, 1.0f + 22.0f / Vector3Length(S.pit)), S.pit, Vector3Normalize(Vector3CrossProduct(S.pit, { 0, 1, 0 })));
        c.waitingFor("the water asleep");
        if (c.t >= S.next) {
            S.next += 2.0;
            c.note(TextFormat("%s t %.1f: pit box 8 m %.3f, 16 m %.3f, pond box %.3f, all %.3f, asleep %d", run.c_str(), c.t, In(c, S.pit, 8.0f), In(c, S.pit, 16.0f), In(c, S.pond, S.r + 15.0f), Fluid::GetStats().volume, (int)Fluid::Asleep()));
        }
        if (!((c.t > 8.0 && Fluid::Asleep()) || c.t > 20.0 || (c.wall > 120.0 && c.t > 1.0))) return false;
        const double pit = In(c, S.pit, 8.0f), pond = In(c, S.pond, S.r + 15.0f), all = Fluid::GetStats().volume;
        c.note(TextFormat("%s AFTER LOAD pit %.3f m3 (saved %.3f), pond %.3f m3 (saved %.3f), all %.3f m3 (saved %.3f); WorldSetting %d Enabled %d Only %d Owns %d",
                          run.c_str(), pit, S.wpit, pond, S.wpond, all, S.wall, (int)s0world::WorldSetting(), (int)s0world::Enabled(), (int)s0world::Only(), (int)s0world::Owns(*c.body)));
        c.check("env override absent", !getenv("RAYLIBGAME_WATER_S0") && !getenv("RAYLIBGAME_WATER_S0_ONLY"));
        if (!lineAdded) {
            c.near(run + ": pit water (m^3)", pit, S.wpit, 0.05 * S.wpit);
            c.near(run + ": pond water (m^3)", pond, S.wpond, 0.05 * S.wpond);
        } else c.lt(run + ": control drops the old water (pit m^3)", pit, 0.5 * S.wpit);
        return true;
    });
}
}

SCENARIO("tmp/c16-oldsave-load") {
    s.tags = { "tmp" };
    s.world = ScenarioWorld::Planet;
    s.needsWorld = false;
    s.timeout = 900.0;
    s.record = false;
    s.step("meta", 30.0, [](ScenarioCtx& c) {
        S = St{};
        FILE* f = fopen("/cache/c16-oldsave/meta.txt", "r");
        if (!f) { c.fail("no meta: run the make scenario first"); return true; }
        const int n = fscanf(f, "%f %f %f %f %f %f %f %lf %lf %lf", &S.pit.x, &S.pit.y, &S.pit.z, &S.pond.x, &S.pond.y, &S.pond.z, &S.r, &S.wpit, &S.wpond, &S.wall);
        fclose(f);
        c.eq("meta fields", n, 10);
        return true;
    });
    Load(s, "old", false);
    Load(s, "control", true);
}
