// build/hut-room (#3775): a hut built part by part (floor, walls, a roof, a gate, a bed) reads as one bedroom, and in
// build mode its outline is drawn.
#include "scenario.h"
#include "buildtool.h"
#include "plots.h"
#include "player.h"
#include "settlementrooms.h"
#include "world.h"
#include <raymath.h>

namespace {
uint32_t plotId = 0;
}

SCENARIO("build/hut-room") {
    s.tags = { "world", "build", "civ" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 60.0;
    s.needsRender = true; // the overlay is drawn
    s.step("a hut with a gate and a bed is one bedroom", 10.0, [](ScenarioCtx& c) {
        if (c.T < 0.5) return false;
        const Vector3 dir = c.spawnDirLocal();
        const float ground = c.field->radius + c.field->elevation(dir);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        Plot* plot = c.body->plots->plotFor(Vector3Scale(dir, ground + 0.5f), 0.0f, true);
        plotId = plot->id;
        constexpr int W = 7, H = 5; // cells: inside 5 x 3 x 5
        for (int z = 0; z < W; ++z)
            for (int y = 0; y < H; ++y)
                for (int x = 0; x < W; ++x) {
                    const bool shell = x == 0 || y == 0 || z == 0 || x == W - 1 || y == H - 1 || z == W - 1;
                    const bool doorway = x == 0 && (y == 1 || y == 2) && (z == 2 || z == 3);
                    if (shell && !doorway) plot->place({ PartType::Cube, { x, y, z }, 0 });
                }
        c.check("no door yet: no room", Settlement_FindRooms(*plot).empty());
        c.check("the gate is placed", plot->place({ PartType::Gate, { 0, 1, 2 }, 0 }) >= 0);
        c.check("the bed is placed", plot->place({ PartType::Bed, { 1, 1, 1 }, 0 }) >= 0);
        const std::vector<SettlementRoom> rooms = Settlement_FindRooms(*plot);
        c.eq("rooms in the hut", (double)rooms.size(), 1);
        if (rooms.size() != 1) return true;
        c.eq("cells inside", rooms[0].cells, 5 * 3 * 5 - 8); // (the bed fills 2 x 4 cells of the 75)
        c.eq("its role is bedroom", rooms[0].role, kRoleBedroom);
        return true;
    });
    s.step("in build mode the room is outlined", 20.0, [](ScenarioCtx& c) {
        Plot* plot = c.body->plots ? c.body->plots->byId(plotId) : nullptr;
        if (!plot) { c.check("the hut's plot", false); return true; }
        const Vector3 at = plot->toBody({ 1.75f, 0.5f, 1.75f });
        const Vector3 up = Vector3Normalize(at), side = Vector3Normalize(Vector3CrossProduct(up, { 0.0f, 0.0f, 1.0f }));
        if (c.t < 0.05) { // on foot beside the hut: the game turns build mode off while flying
            const Vector3 feet = Vector3Add(Vector3Add(at, Vector3Scale(up, 3.0f)), Vector3Scale(side, 7.0f));
            player.flyMode = false;
            player.position = c.world.renderOrigin + DVec3(c.body->toWorld(feet));
            player.velocity = c.body->surfaceVelocity(c.body->toWorld(feet));
            player.nearest = c.body;
        }
        player.applyToCamera(c.world);
        player.forward = Vector3Normalize(Vector3Subtract(c.body->toWorld(at), c.world.camera.position));
        player.applyToCamera(c.world);
        buildTool.active = true;
        if (c.t < 2.0) return false;
        c.eq("rooms outlined", Settlement_RoomOutlinesDrawn(), 1);
        c.grab("outline");
        buildTool.active = false;
        return true;
    });
}
