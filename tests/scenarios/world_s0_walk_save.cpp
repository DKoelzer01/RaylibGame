// world/s0-walk-save: a real new world with S0 on, a walk that moves the S0 window, then a save and load, with S0
// still on and running. The unit test SaveTest.NewWorldS0StaysS0ThroughSaveAndLoad covers the setting alone; this
// covers the window that went with it.
#include "scenario.h"
#include "s0save.h"
#include "s0world.h"
#include "world.h"
#include <raymath.h>
#include <fstream>
#include <string>

namespace {

struct State {
    int originX = 0, originY = 0;
    bool saved = false;
} S;

// body-local, x m east of spawn and z m over the ground there
Vector3 Ground(ScenarioCtx& c, float x, float z) {
    const Vector3 dir = c.spawnDirLocal();
    Vector3 east = Vector3CrossProduct(dir, { 0.0f, 0.0f, 1.0f });
    east = Vector3Length(east) < 1e-6f ? Vector3{ 1.0f, 0.0f, 0.0f } : Vector3Normalize(east);
    const Vector3 d = Vector3Normalize(Vector3Add(dir, Vector3Scale(east, x / c.field->radius)));
    return Vector3Scale(d, c.field->radius + c.field->elevation(d) + z);
}

void AtSpawn(ScenarioCtx& c) { c.camera(Ground(c, 0.0f, 1.7f), Ground(c, 10.0f, 0.0f), c.spawnDirLocal()); }
void East80(ScenarioCtx& c) { c.camera(Ground(c, 80.0f, 1.7f), Ground(c, 90.0f, 0.0f), c.spawnDirLocal()); }

// (#6244) the world file's last line, and whether the sidecar beside it was written
uint64_t WorldSerial() {
    std::ifstream in(WorldSavePath());
    std::string word;
    uint64_t serial = 0;
    while (in >> word)
        if (word == "s0serial") in >> serial;
    return serial;
}

bool WindowReady(int tick) {
    const s0world::World* w = s0world::Active();
    return w && w->view().now && w->view().now->tick >= tick;
}

} // namespace

SCENARIO("world/s0-walk-save") {
    s.tags = { "world", "water" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.timeout = 540.0;
    s.step("turn S0 on by setting", 60.0, [](ScenarioCtx& c) {
        S = State{};
        if (!WorldIdle() || c.t < 1.0) return false;
        s0world::StartWorldSetting(false, true); // new-world path, main.cpp:15318; kNewWorldS0 stays false
        if (!c.check("world setting on", s0world::WorldSetting())) return true;
        return c.check("S0 enabled", s0world::Enabled());
    });
    s.step("first window", 300.0, [](ScenarioCtx& c) {
        AtSpawn(c);
        c.waitingForWall("the first S0 window");
        if (!WindowReady(40)) return false;
        S.originX = s0world::Active()->view().originX;
        S.originY = s0world::Active()->view().originY;
        return true;
    });
    s.step("walk east and the window moves", 300.0, [](ScenarioCtx& c) {
        East80(c);
        c.waitingForWall("the window to move east");
        const s0world::World* w = s0world::Active();
        if (!w || !w->view().now || w->view().now->tick < 40) return false;
        if (w->view().originX == S.originX && w->view().originY == S.originY) return false;
        return c.check("window origin moved", true, std::to_string(w->view().originX) + "," + std::to_string(w->view().originY));
    });
    s.step("save and load", 60.0, [](ScenarioCtx& c) {
        if (S.saved || c.t < 1.0) return S.saved;
        S.saved = true;
        if (!c.check("save", SaveWorld(c.world))) return true;
        if (!c.check("world file has the S0 serial", WorldSerial() != 0)) return true;
        if (!c.check("S0 water beside it", FileExists(s0save::PathFor(WorldSavePath()).c_str()))) return true;
        c.metric("S0 sidecar (a real window)", GetFileLength(s0save::PathFor(WorldSavePath()).c_str()) / 1024.0, "KB");
        if (!c.check("world setting on after save", s0world::WorldSetting())) return true;
        if (!c.check("load", LoadWorldSave(c.world), LastLoadError())) return true;
        if (!c.check("world setting on after load", s0world::WorldSetting())) return true;
        return c.check("S0 enabled after load", s0world::Enabled());
    });
    s.step("window running after load", 300.0, [](ScenarioCtx& c) {
        East80(c);
        c.waitingForWall("the S0 window after load");
        if (!WindowReady(40)) return false;
        if (!c.check("world setting on", s0world::WorldSetting())) return true;
        return c.check("S0 enabled", s0world::Enabled());
    });
    s.step("restore", 10.0, [](ScenarioCtx& c) {
        s0world::Reset();
        s0world::SetWorldSetting(false);
        return c.check("world setting off", !s0world::WorldSetting());
    });
}
