// fluid/lava-bucket (#1469): a bucket scooped from lava is a lava bucket (the filled-bucket state), and pouring it pours lava.
// A 2.2 m ball is carved into the sandbox's flat ground, 3 m^3 of lava poured into it and left to pool. An empty bucket in
// hand, aimed at the pit's floor: TerrainTool_Bucket turns it into one "lava_bucket" (no empty bucket left, the held tool
// follows) and the lava in the pit falls by about 1 m^3. Then aimed at the ground beside the pit, the same call pours it:
// the bucket is empty again and 1 m^3 of lava is on the ground (no water appears). (#5567) The pour is the player's RMB
// (TerrainTool_Update), and a second lava bucket is poured from the off hand with the off-hand key.
#include "scenario.h"
#include "fluid.h"
#include "player.h"
#include "playerinput.h"
#include "playersession.h"
#include "terraintool.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <cmath>

namespace {
struct State { Vector3 centre{}, spot{}, up{ 0, 1, 0 }, ax{ 1, 0, 0 }, ay{ 0, 0, 1 }; int lava = -1; float pit0 = 0.0f, side0 = 0.0f; } S;
Vector3 At(Vector3 p, float a, float u, float b) { return Vector3Add(p, Vector3Add(Vector3Scale(S.ax, a), Vector3Add(Vector3Scale(S.up, u), Vector3Scale(S.ay, b)))); } // p + a along the ground, u up, b along the ground (the sandbox is on a planet: up is not +y)
}

SCENARIO("fluid/lava-bucket") {
    s.tags = { "fluid", "lava" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 150.0;
    s.step("carve a pit and fill it with lava", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        S = State{};
        S.lava = Fluid::KindByName("lava");
        if (S.lava < 0) { c.fail("no lava fluid"); return true; }
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        S.up = Vector3Normalize(feet); S.ax = Vector3Normalize(Vector3CrossProduct(S.up, { 0, 1, 0 })); S.ay = Vector3CrossProduct(S.ax, S.up);
        S.centre = At(feet, 0.0f, 0.0f, 6.0f);
        TerrainEdit cut{ At(S.centre, 0.0f, -1.6f, 0.0f), 2.2f, -1.0f, true };
        ApplyTerrainEdits(*c.body, &cut, 1, EditCause::Test);
        c.cue();
        return true;
    });
    s.step("pour lava into the pit and let it pool", 40.0, [](ScenarioCtx& c) {
        c.camera(At(S.centre, 0.0f, 5.0f, -4.0f), S.centre, S.up);
        c.waitingFor("the pit built, 8 s of lava");
        if (c.t < 1.0 || !WorldIdle()) return false;
        static bool poured = false;
        if (c.t < 1.5) poured = false;
        if (!poured) { Fluid::Pour(*c.body, At(S.centre, 0.0f, -1.5f, 0.0f), 3.0f, S.lava); poured = true; }
        return c.t > 9.0;
    });
    s.step("scoop it with a bucket", 20.0, [](ScenarioCtx& c) {
        const Vector3 eye = At(S.centre, 0.0f, 1.2f, -1.4f), floor = At(S.centre, 0.0f, -2.2f, 0.0f);
        c.camera(eye, floor, S.up);
        c.waitingFor("the aim on the pit floor");
        Planetoid* hb = nullptr; Vector3 hl{}, hn{};
        if (c.t < 0.5 || !TerrainTool_LastHit(hb, hl, hn)) return false;
        auto& inv = LocalSession().inventory;
        S.pit0 = Fluid::FluidAt(*c.body, At(S.centre, 0.0f, -2.2f, 0.0f), 2.5f, S.lava);
        inv.add("bucket", 1);
        terrainTool.heldTool = "bucket";
        TerrainTool_Bucket(c.world);
        c.note(TextFormat("lava in the pit %.2f m^3 before the scoop, %.2f m^3 within 12 m, eye %.2f %.2f %.2f", S.pit0, Fluid::FluidAt(*c.body, S.centre, 12.0f, S.lava), eye.x, eye.y, eye.z));
        c.gt("there was lava to scoop (m^3)", S.pit0, 1.5);
        c.check("one lava_bucket in the inventory", inv.count("lava_bucket") == 1);
        c.check("the empty bucket was used up", inv.count("bucket") == 0);
        c.check("the held tool follows to the lava bucket", terrainTool.heldTool == "lava_bucket");
        return true;
    });
    s.step("pour it beside the pit", 30.0, [](ScenarioCtx& c) {
        S.spot = At(S.centre, 9.0f, 0.0f, 0.0f);
        const Vector3 eye = At(S.spot, 0.0f, 3.0f, -2.0f);
        c.camera(eye, S.spot, S.up);
        c.waitingFor("the aim on the ground beside the pit");
        Planetoid* hb = nullptr; Vector3 hl{}, hn{};
        if (c.t < 0.5 || !TerrainTool_LastHit(hb, hl, hn)) return false;
        auto& inv = LocalSession().inventory;
        S.side0 = Fluid::FluidAt(*c.body, hl, 3.0f, S.lava);
        const float water0 = Fluid::FluidAt(*c.body, hl, 3.0f, 0);
        terrainTool.holdingItem = false;
        PlayerInput in; in.press(Act::Secondary); // (#5567) the player's RMB, not the direct call
        TerrainTool_Update(c.world, in, true);
        c.check("the bucket is empty again", inv.count("bucket") == 1 && inv.count("lava_bucket") == 0);
        c.check("the held tool is the empty bucket", terrainTool.heldTool == "bucket");
        c.lt("no water in the poured spot yet (m^3)", water0, 0.01);
        return true;
    });
    s.step("the lava lands, no water", 20.0, [](ScenarioCtx& c) {
        c.camera(At(S.spot, 0.0f, 3.0f, -2.0f), S.spot, S.up);
        c.waitingFor("3 s of lava");
        if (c.t < 3.0) return false;
        const float side = Fluid::FluidAt(*c.body, S.spot, 4.0f, S.lava), water = Fluid::FluidAt(*c.body, S.spot, 4.0f, 0);
        c.note(TextFormat("lava beside the pit %.2f -> %.2f m^3, water %.3f m^3", S.side0, side, water));
        c.gt("the poured bucket added about 1 m^3 of lava (m^3)", side - S.side0, 0.7);
        c.lt("no water appeared (m^3)", water, 0.01);
        return true;
    });
    s.step("the off-hand key with a lava bucket in the off hand", 20.0, [](ScenarioCtx& c) {
        c.camera(At(S.spot, 0.0f, 3.0f, -2.0f), S.spot, S.up);
        c.waitingFor("the key taken by the frame");
        auto& g = LocalSession().inventory.grid();
        static bool filled = false;
        if (c.t < 0.5) { filled = false; return false; }
        if (!filled) {
            g[Inventory::kOffHand] = InvSlot{ "lava_bucket", 100 };
            terrainTool.heldTool.clear();
            gScenarioInput = true; // (#1216) a bench run takes gameplay keys only while set
            filled = true;
        }
        // (#2369) pressed until the frame's key handling has used it, never again after (a second press would scoop)
        if (g[Inventory::kOffHand].id == "lava_bucket") gFakePressed |= 1ull << (int)Act::OffHandUse;
        if (c.t < 1.5) return false;
        gScenarioInput = false;
        c.check("the off hand holds the empty bucket after the key", g[Inventory::kOffHand].id == "bucket");
        return true;
    });
}
