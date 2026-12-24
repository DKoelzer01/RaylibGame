// perf/steady-frame (#3336): why: a warmed-up frame standing still must create no GL objects (a per-frame allocation is a hitch; leaks reach playtest, #2368 #902 #973).
#include "scenario.h"
#include "gpumem.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cstddef>
#include <map>
#include <string>

// Measured on staging; a non-zero value gets a GUESS mark.
constexpr size_t kStillWindowAllocLimit = 0;

namespace {
struct State {
    bool skip = false;
    Vector3 eye{}, at{}, up{}, ax{};
    long f0 = -1;
    GpuMemStats a0;
    std::map<std::string, size_t> calls0;
};
State S;

bool Window(ScenarioCtx& c, const char* label, long frames) {
    if (S.f0 < 0) {
        S.f0 = c.frame;
        S.a0 = GpuMem_Stats();
        S.calls0 = GpuMem_CallsByTag();
    }
    if (c.frame - S.f0 < frames) return false;
    const GpuMemStats d = GpuMem_Stats();
    c.eq(std::string(label) + ": GL allocation calls", (double)(d.allocCalls - S.a0.allocCalls), (double)kStillWindowAllocLimit);
    c.metric(std::string(label) + ": buffer calls", (double)(d.bufferCalls - S.a0.bufferCalls), "");
    c.metric(std::string(label) + ": texture calls", (double)(d.textureCalls - S.a0.textureCalls), "");
    c.metric(std::string(label) + ": renderbuffer calls", (double)(d.renderbufferCalls - S.a0.renderbufferCalls), "");
    c.metric(std::string(label) + ": live objects delta", (double)(d.liveObjects() - S.a0.liveObjects()), "");
    for (const auto& kv : GpuMem_CallsByTag()) {
        const auto it = S.calls0.find(kv.first);
        const size_t base = it == S.calls0.end() ? 0 : it->second;
        if (kv.second > base)
            c.metric(std::string(label) + ": calls by tag " + kv.first, (double)(kv.second - base), "", false);
    }
    S.f0 = -1;
    return true;
}
}

SCENARIO("perf/steady-frame") {
    s.tags = { "world", "perf" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_GPUMEM", "1" } };
    s.timeout = 120.0;
    s.record = false;

    s.step("settle", 60.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 2.0 || !WorldIdle()) return false;
        S.up = c.spawnDirLocal();
        S.ax = Vector3Normalize(Vector3CrossProduct(S.up, { 0, 1, 0 }));
        const float r = c.field->radius + std::max(0.0f, c.field->elevation(S.up));
        S.eye = Vector3Scale(S.up, r + 2.0f);
        S.at = Vector3Add(Vector3Scale(S.up, r + 1.5f), Vector3Scale(S.ax, 50.0f));
        c.camera(S.eye, S.at, S.up);
        S.skip = !(GpuMem_Active() && GpuMem_Stats().allocCalls > 0);
        if (S.skip) c.note("SKIP: no GL allocation was counted (null GL, or GpuMem not installed)");
        return true;
    });

    s.step("warm-up", 30.0, [](ScenarioCtx& c) {
        // The world idle means chunk meshes, LOD and tree tiles are built. 5 s of frames let the lazily created GL objects
        // (shadow, light grid and HDR targets, particle and UI buffers, atlas pages) and growing arenas finish.
        c.waitingFor("warm-up to finish");
        c.camera(S.eye, S.at, S.up);
        return c.t > 5.0 && WorldIdle();
    });

    s.step("still window 1", 30.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        c.waitingFor("still window 1");
        c.camera(S.eye, S.at, S.up);
        return Window(c, "still window 1", 300);
    });

    s.step("move, edit, time skip", 30.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        c.waitingFor("move, edit and time skip to finish");
        c.camera(S.eye, S.at, S.up);
        if (c.t < 0.02) {
            S.eye = Vector3Add(S.eye, Vector3Scale(S.ax, 30.0f));
            S.at = Vector3Add(S.at, Vector3Scale(S.ax, 30.0f));
            TerrainEdit cut{ Vector3Add(S.eye, Vector3Scale(S.up, -3.0f)), 1.5f, -1.0f, true };
            ApplyTerrainEdits(*c.body, &cut, 1, EditCause::Test);
            gTimeSkipSeconds = BodyHourSeconds(c.world);
        }
        if (c.t > 3.0 && WorldIdle()) {
            const GpuMemStats d = GpuMem_Stats();
            c.metric("move, edit, time skip: GL allocation calls", (double)(d.allocCalls - S.a0.allocCalls), "", false);
            return true;
        }
        return false;
    });

    s.step("re-settle", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("re-settle to finish");
        c.camera(S.eye, S.at, S.up);
        return c.t > 5.0 && WorldIdle();
    });

    s.step("still window 2", 30.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        c.waitingFor("still window 2");
        c.camera(S.eye, S.at, S.up);
        return Window(c, "still window 2", 300);
    });
}
