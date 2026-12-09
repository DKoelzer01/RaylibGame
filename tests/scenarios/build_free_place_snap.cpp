// build/free-place-snap (#3289 P8): the build tool's free-object mode, played through the game's own input path with
// scripted keys (gFakeHeld: never real input). A plot by the spawn with three stone pieces: a 1 m block (the crate's), a
// 1 x 2 m wall (the lantern's) and a 1 m block with a 2 m wall against it (the refused crate's). Survival costs (creative
// off), the items given. The player stands on the ground in front of each and looks at the point aimed at (the build tool
// aims from the player's eye, as in play).
//  1. A crate aimed at the block's top: snapped across the face (x, z on the 0.125 m grid), its centre half its height above
//     the face, upright, the anchor the aimed cell. R turns it 15 degrees, Shift+R 1 degree, Shift+V back; RMB places it:
//     one oak plank spent. Shot: free_ghost_valid (the green ghost, turned 15 degrees).
//  2. N (surface align): a lantern on the wall's north face, its up along the face normal, snapped across the face.
//  3. A crate on the third block's top at the wall's foot: its box would enter the wall, the ghost is red and RMB places
//     nothing, spends nothing. Shot: free_ghost_refused.
//  4. Held LMB on the placed crate (the build tool's break): it goes, the plank comes back. Shots: free_placed (before),
//     free_picked_up (after).
#include "scenario.h"
#include "buildtool.h"
#include "freecatalog.h"
#include "freegeom.h"
#include "freetool.h"
#include "inventory.h"
#include "player.h"
#include "playerinput.h"
#include "plots.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>
#include <cmath>

namespace {
Plot* plot = nullptr;
int crate = -1, lantern = -1;
int planks0 = 0, plates0 = 0;
uint32_t crateId = 0, lanternId = 0;
size_t placedBefore = 0;
int phase = 0, sub = 0; // the running step's script position (reset by each step's first frame)

Vector3 P(float x, float y, float z) { return plot->toBody({ x, y, z }); } // plot metres -> body-local
uint64_t B(Act a) { return 1ull << (int)a; }

// Stand on the ground at plot (x, z) (place: put there, else stay) and look at plot point `at` from the eye.
void Stand(ScenarioCtx& c, float x, float z, Vector3 at, bool place) {
    if (place) {
        player.flyMode = false;
        player.placeAt(c.world, *c.body, c.body->toWorld(P(x, 0.4f, z)));
        player.velocity = c.body->surfaceVelocity(c.body->toWorld(P(x, 0.4f, z)));
    }
    player.nearest = c.body;
    player.applyToCamera(c.world);
    player.forward = Vector3Normalize(Vector3Subtract(c.body->toWorld(P(at.x, at.y, at.z)), c.world.camera.position));
    player.applyToCamera(c.world);
}
// The free kind picked (Ctrl+wheel past the shapes is a raw key read: set here as the wheel would).
void Pick(int kind) { buildTool.active = true; buildTool.part = (int)PartType::Cube; buildTool.freeKind = kind; }
// A key tapped through the game's input: down for 3 frames, up for 3. True when done.
bool Tap(uint64_t bits, uint64_t alsoHeld = 0) {
    ++sub;
    if (sub == 1) gFakeHeld |= bits | alsoHeld;
    if (sub == 4) gFakeHeld &= ~(bits | alsoHeld);
    if (sub < 7) return false;
    sub = 0;
    return true;
}
const FreeObj* Find(uint32_t id) {
    for (const FreeObj& f : plot->freeObjs) if (f.id == id) return &f;
    return nullptr;
}
float UpAxis(const FreeObj& o, int axis) { // the object's up (its local +y) in plot axes
    float q[4];
    FreeRot_Decode(o.rot, q);
    const Vector3 u = Vector3RotateByQuaternion({ 0, 1, 0 }, Quaternion{ q[0], q[1], q[2], q[3] });
    return axis == 0 ? u.x : axis == 1 ? u.y : u.z;
}
std::string Cell(Int3 a) { return TextFormat("(%d, %d, %d)", a.x, a.y, a.z); }
}

SCENARIO("build/free-place-snap") {
    s.tags = { "world", "build", "free-objects" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 150.0;
    s.needsRender = true;
    s.step("a plot with a block, a wall and a block by a wall", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 p = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 2.0f)));
        const Vector3 ground = Vector3Scale(p, c.field->radius + c.field->elevation(p) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        const uint8_t stone = (uint8_t)std::max(0, BuildMaterialForItem("stone_brick"));
        // 1 m blocks (2 x 2 x 2 cells), all z 0..1 m: the crate's at x 0..1 m; the wall at x 3..4 m, 2 m high; the refused
        // crate's block at x 6..7 m with a 2 m wall at x 7..8 m against it.
        const Int3 at[] = { { 0, 0, 0 }, { 6, 0, 0 }, { 6, 2, 0 }, { 12, 0, 0 }, { 14, 0, 0 }, { 14, 2, 0 } };
        int placed = 0;
        for (const Int3& o : at) placed += plot->place(Part{ PartType::Block, o, 0, stone }) >= 0;
        c.eq("six stone blocks", placed, 6);
        crate = FreeCatalog_Find("crate");
        lantern = FreeCatalog_Find("lantern");
        c.check("crate and lantern kinds", crate >= 0 && lantern >= 0);
        terrainTool.creative = false;
        inventory.add("oak_planks", 3);
        inventory.add("iron_plate", 1);
        planks0 = inventory.count("oak_planks");
        plates0 = inventory.count("iron_plate");
        buildTool.freeYaw = 0; buildTool.freeSnap = true; buildTool.freeAlign = false;
        gScenarioInput = true; // the game's own update reads the scripted keys (gFakeHeld)
        phase = 0; sub = 0;
        return crate >= 0 && lantern >= 0;
    });
    s.step("crate: snapped on the block's top, turned, placed", 15.0, [](ScenarioCtx& c) {
        const Vector3 at{ 0.625f, 1.0f, 0.625f }; // a grid point inside cell (1, 1, 1): a few cm of sway keeps the snap
        Stand(c, 0.625f, 2.4f, at, phase == 0);
        Pick(crate);
        const FreeToolAim& a = FreeTool_Aim();
        switch (phase) {
        case 0: phase = 1; return false;
        case 1: // settle on the ground
            c.waitingFor("1 s standing");
            if (c.t < 1.0) return false;
            c.check("crate aim valid and allowed", a.valid && a.ok, a.why);
            c.check("aimed at the block's plot", a.plot == plot);
            // Aimed at (0.625, 1.0, 0.625) m: x, z = 80 units; up 1.0 m + half of 0.6 m = 1.3 m = 166.4 -> 166.
            c.eq("x on the 0.125 m grid (0.625 m)", a.obj.pos[0], 80);
            c.eq("z on the 0.125 m grid (0.625 m)", a.obj.pos[2], 80);
            c.eq("y: the top face plus half the crate (1.3 m)", a.obj.pos[1], 166);
            c.eq("upright, no turn: rot x", a.obj.rot[0], 0); c.eq("rot y", a.obj.rot[1], 0); c.eq("rot z", a.obj.rot[2], 0);
            c.check("anchor: the aimed cell (1, 1, 1)", a.obj.anchor == Int3{ 1, 1, 1 }, Cell(a.obj.anchor));
            phase = 2; return false;
        case 2: if (!Tap(B(Act::Rotate))) return false; c.eq("R turns 15 degrees", buildTool.freeYaw, 15); phase = 3; return false;
        case 3: if (!Tap(B(Act::Rotate), B(Act::Sprint))) return false; c.eq("Shift+R turns 1 degree more", buildTool.freeYaw, 16); phase = 4; return false;
        case 4: if (!Tap(B(Act::Flip), B(Act::Sprint))) return false; c.eq("Shift+V turns 1 degree back", buildTool.freeYaw, 15); phase = 5; return false;
        case 5:
            c.eq("turned 15 degrees: rot y = sin(7.5 deg) * 32767", a.obj.rot[1], (double)lroundf(sinf(7.5f * DEG2RAD) * 32767.0f));
            c.eq("about up only: rot x", a.obj.rot[0], 0); c.eq("rot z", a.obj.rot[2], 0);
            c.eq("a yaw keeps the height (166)", a.obj.pos[1], 166);
            c.eq("and the snapped x, z (80, 80)", a.obj.pos[0] * 1000 + a.obj.pos[2], 80 * 1000 + 80);
            c.shot("free_ghost_valid", 100.0);
            placedBefore = plot->freeObjs.size();
            phase = 6; return false;
        case 6: {
            if (!Tap(B(Act::Secondary))) return false;
            c.eq("RMB placed one", (double)plot->freeObjs.size(), (double)placedBefore + 1);
            phase = 0;
            if (plot->freeObjs.empty()) return true;
            const FreeObj& o = plot->freeObjs.back();
            crateId = o.id;
            c.eq("placed: x 80", o.pos[0], 80); c.eq("placed: y 166", o.pos[1], 166); c.eq("placed: z 80", o.pos[2], 80);
            c.eq("placed: kind crate", o.kind, crate);
            c.check("placed: anchor (1, 1, 1)", o.anchor == Int3{ 1, 1, 1 }, Cell(o.anchor));
            c.eq("one oak plank spent", inventory.count("oak_planks"), planks0 - 1);
            return true;
        }
        }
        return false;
    });
    s.step("lantern: on the wall's north face, surface aligned", 15.0, [](ScenarioCtx& c) {
        const Vector3 at{ 3.625f, 1.625f, 1.0f }; // a grid point inside cell (7, 3, 1)
        Stand(c, 3.6f, 2.8f, at, phase == 0);
        Pick(lantern);
        const FreeToolAim& a = FreeTool_Aim();
        switch (phase) {
        case 0: phase = 1; return false;
        case 1: if (c.t < 1.0) return false; phase = 2; return false;
        case 2: if (!Tap(B(Act::BlueprintCycle))) return false; c.check("N turns surface align on", buildTool.freeAlign); phase = 3; return false;
        case 3: if (!Tap(B(Act::Flip))) return false; c.eq("V turns back 15 degrees", buildTool.freeYaw, 0); phase = 4; return false;
        case 4: {
            c.check("lantern aim valid and allowed", a.valid && a.ok, a.why);
            // Aimed at (3.625, 1.625, 1.0) m on the +z face: x, y snapped to 3.625 m (464), 1.625 m (208); z = 1.0 m + the lantern's
            // half height 0.2 m (its up is +z now) = 1.2 m = 153.6 -> 154.
            c.eq("x on the grid (3.625 m)", a.obj.pos[0], 464);
            c.eq("y on the grid (1.625 m)", a.obj.pos[1], 208);
            c.eq("z: the face plus half its height (1.2 m)", a.obj.pos[2], 154);
            c.near("its up along the face normal: z", UpAxis(a.obj, 2), 1.0, 1e-3);
            c.near("up: x", UpAxis(a.obj, 0), 0.0, 1e-3);
            c.near("up: y", UpAxis(a.obj, 1), 0.0, 1e-3);
            c.check("anchor: the wall cell (7, 3, 1)", a.obj.anchor == Int3{ 7, 3, 1 }, Cell(a.obj.anchor));
            phase = 5; return false;
        }
        case 5:
            if (!Tap(B(Act::Secondary))) return false;
            for (const FreeObj& f : plot->freeObjs) if ((int)f.kind == lantern) lanternId = f.id;
            c.check("RMB placed the lantern", lanternId != 0);
            c.eq("one iron plate spent", inventory.count("iron_plate"), plates0 - 1);
            phase = 6; return false;
        case 6:
            if (!Tap(B(Act::BlueprintCycle))) return false; // upright again
            c.check("N turns it off again", !buildTool.freeAlign);
            phase = 0;
            return true;
        }
        return false;
    });
    s.step("a crate into the wall: refused, red", 15.0, [](ScenarioCtx& c) {
        const Vector3 at{ 6.875f, 1.0f, 0.625f };
        Stand(c, 6.5f, 2.6f, at, phase == 0);
        Pick(crate);
        const FreeToolAim& a = FreeTool_Aim();
        static size_t before = 0;
        static int planks = 0;
        switch (phase) {
        case 0: buildTool.freeYaw = 0; phase = 1; return false;
        case 1:
            if (c.t < 1.0) return false;
            c.check("aimed at the block by the wall", a.valid && a.plot == plot && a.obj.anchor.x == 13, "anchor " + Cell(a.obj.anchor));
            c.check("refused: it would go into the wall", a.valid && !a.ok, a.why);
            c.note("refusal: " + a.why);
            c.shot("free_ghost_refused", 100.0);
            before = plot->freeObjs.size();
            planks = inventory.count("oak_planks");
            phase = 2; return false;
        case 2:
            if (!Tap(B(Act::Secondary))) return false;
            c.eq("RMB placed nothing", (double)plot->freeObjs.size(), (double)before);
            c.eq("and spent nothing", inventory.count("oak_planks"), planks);
            phase = 0;
            return true;
        }
        return false;
    });
    s.step("the placed objects", 8.0, [](ScenarioCtx& c) {
        Stand(c, 5.4f, 3.8f, { 2.0f, 1.2f, 0.5f }, phase == 0); // oblique: the lantern stands out of the wall
        phase = 1;
        buildTool.active = false;
        c.waitingFor("1 s for the meshes");
        if (c.t < 1.0) return false;
        c.check("crate and lantern on the plot", Find(crateId) && Find(lanternId));
        c.shot("free_placed", 100.0);
        phase = 0;
        return true;
    });
    s.step("hold LMB on the crate: picked up, refunded", 10.0, [](ScenarioCtx& c) {
        Stand(c, 0.625f, 2.6f, { 0.625f, 1.3f, 0.625f }, phase == 0);
        Pick(crate);
        if (phase == 0) { phase = 1; return false; }
        if (c.t < 1.0) return false; // settled
        gFakeHeld |= B(Act::Primary); // LMB held: the game's build-tool update counts the hold
        if (Find(crateId) && c.t < 4.0) return false;
        gFakeHeld &= ~B(Act::Primary);
        c.check("the crate is gone", !Find(crateId), TextFormat("after %.2f s", c.t));
        c.check("the lantern stays", Find(lanternId) != nullptr);
        c.eq("its plank came back", inventory.count("oak_planks"), planks0);
        phase = 0;
        return true;
    });
    s.step("after the pickup", 5.0, [](ScenarioCtx& c) {
        Stand(c, 5.4f, 3.8f, { 2.0f, 1.2f, 0.5f }, phase == 0); // oblique: the lantern stands out of the wall
        phase = 1;
        buildTool.active = false;
        if (c.t < 0.5) return false;
        c.shot("free_picked_up", 100.0);
        gFakeHeld = 0;
        gScenarioInput = false;
        phase = 0;
        return true;
    });
}
