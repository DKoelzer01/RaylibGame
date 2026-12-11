// perf/teardown-baseline (#3336): why: leaving a world must free what it allocated (#973 terrain arena kept behind the menu, #902 crash reloading a save); load, back to the menu, load, back: the live GPU bytes per tag after the second return must equal those after the first.
#include "scenario.h"
#include "gpumem.h"
#include "menus.h"
#include "world.h"
#include <cstddef>
#include <map>
#include <string>
#include <vector>

namespace {
struct State {
    bool skip = false;
    long f0 = 0;
    std::string save;
    std::map<std::string, size_t> tags1;
    GpuMemStats st1;
    std::vector<std::string> other1;
};
State S;

void Request(MenuAction a, const std::string& path = "") {
    gMenuRequest = MenuResult{};
    gMenuRequest.action = a;
    gMenuRequest.path = path;
}
}

SCENARIO("perf/teardown-baseline") {
    s.tags = { "world", "perf" };
    s.world = ScenarioWorld::Sandbox;
    s.lod = 1.5;
    s.realTime = true;
    s.needsWorld = false;
    s.record = false;
    s.timeout = 240.0;
    s.env = { { "RAYLIBGAME_GPUMEM", "1" } };

    s.step("load and settle", 90.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (!c.body || !c.field || c.T < 2.0 || !WorldIdle()) return false;
        S.skip = !(GpuMem_Active() && GpuMem_Stats().allocCalls > 0);
        if (S.skip) {
            c.note("SKIP: no GL allocation was counted (null GL, or GpuMem not installed)");
            return true;
        }
        c.check("the world saves", SaveWorld(c.world));
        S.save = WorldSavePath();
        S.f0 = c.frame;
        Request(MenuAction::SaveAndQuit);
        return true;
    });

    s.step("first return to the menu", 60.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        c.waitingFor("the world to unload");
        if (c.body || c.frame - S.f0 < 10) return false;
        S.tags1 = GpuMem_BytesByTag();
        S.st1 = GpuMem_Stats();
        S.other1 = GpuMem_ListTag("other");
        c.metric("live GPU bytes after the 1st return", (double)S.st1.liveBytes, "B");
        c.metric("live GL objects after the 1st return", (double)S.st1.liveObjects(), "");
        Request(MenuAction::LoadGame, S.save);
        return true;
    });

    s.step("load again", 90.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        c.waitingFor("an idle world");
        if (!c.body || !c.field || c.t < 2.0 || !WorldIdle()) return false; // c.t: 2 s into this step, the reloaded world (c.T is long past)
        S.f0 = c.frame;
        Request(MenuAction::SaveAndQuit);
        return true;
    });

    s.step("second return and compare", 60.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        c.waitingFor("the world to unload");
        if (c.body || c.frame - S.f0 < 10) return false;
        const std::map<std::string, size_t> tags2 = GpuMem_BytesByTag();
        const GpuMemStats st2 = GpuMem_Stats();
        const std::string diff = GpuMem_DiffTags(S.tags1, tags2);
        if (!diff.empty()) { // name the objects behind an 'other' difference (#3439: the minimap texture outlived the world)
            for (const std::string& l : S.other1) c.note("1st other: " + l);
            for (const std::string& l : GpuMem_ListTag("other")) c.note("2nd other: " + l);
        }
        c.check("live GPU bytes per tag after the 2nd return equal the 1st", diff.empty(), diff);
        c.eq("live GPU bytes", (double)st2.liveBytes, (double)S.st1.liveBytes);
        c.eq("live GL objects", (double)st2.liveObjects(), (double)S.st1.liveObjects());
        c.metric("live GPU bytes after the 2nd return", (double)st2.liveBytes, "B");
        c.metric("live GL objects after the 2nd return", (double)st2.liveObjects(), "");
        return true;
    });
}
