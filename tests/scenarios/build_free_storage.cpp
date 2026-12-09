// build/free-storage (#3289 P11b): a free storage object (a crate, 8 cells) opened and used through the chest screen, in
// single player. A plot by the spawn with a 1 m stone block; a crate added on its top with Plot::addFree. The player stands
// on the ground in front of it and looks at it; keys are scripted through the game's input (gFakeHeld: never real input).
//  1. RMB (outside build mode) opens the chest screen over the crate's cells.
//  2. The inventory's stone picked up onto the cursor and clicked onto storage slot 0: 20 stone in cell 0, none left in the
//     inventory. Shift-click on the planks' inventory cell: 6 oak planks into the first free cell (1). Shot: free_storage_open.
//  3. Closing the game window (the inventory key's action) closes the screen; RMB opens it again: the cells are as they were. The plot set saved and loaded
//     (a temporary file): the loaded crate holds the same cells.
//  4. A click on cell 0 takes the 20 stone onto the cursor, a click on an empty inventory cell puts them down; Shift-click
//     on cell 1 moves the planks back. The inventory holds 20 stone and 6 planks again, the crate nothing.
#include "scenario.h"
#include "buildtool.h"
#include "freecatalog.h"
#include "freegeom.h"
#include "freestore.h"
#include "gameui.h"
#include "inventory.h"
#include "player.h"
#include "playerinput.h"
#include "plots.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>
#include <cmath>
#include <cstdio>

namespace {
Plot* plot = nullptr;
uint32_t crateId = 0;
int phase = 0, sub = 0;

Vector3 P(float x, float y, float z) { return plot->toBody({ x, y, z }); }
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
// A key tapped through the game's input: down for 3 frames, up for 3. True when done.
bool Tap(uint64_t bits) {
    ++sub;
    if (sub == 1) gFakeHeld |= bits;
    if (sub == 4) gFakeHeld &= ~bits;
    if (sub < 7) return false;
    sub = 0;
    return true;
}
InvSlot Cell(int i) { return FreeStore_Cell(*plot, crateId, i); }
int InvCell(const char* id) { for (int k = 0; k < Inventory::kSlots; ++k) if (inventory.grid()[k].id == id) return k; return -1; }
int EmptyCell() { for (int k = 0; k < Inventory::kSlots; ++k) if (inventory.grid()[k].empty()) return k; return -1; }
std::string Show(const InvSlot& s) { return s.empty() ? std::string("empty") : TextFormat("%s %lld centi", s.id.c_str(), (long long)s.centi); }
const Vector3 kCrate{ 0.5f, 1.3f, 0.5f }; // the crate's box centre on the block's top (crate 0.6 m high)
}

SCENARIO("build/free-storage") {
    s.tags = { "world", "build", "free-objects" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 120.0;
    s.needsRender = true;
    s.step("a plot with a block and a crate on it", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 p = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 2.0f)));
        const Vector3 ground = Vector3Scale(p, c.field->radius + c.field->elevation(p) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        const uint8_t stone = (uint8_t)std::max(0, BuildMaterialForItem("stone_brick"));
        c.check("a 1 m stone block", plot->place(Part{ PartType::Block, { 0, 0, 0 }, 0, stone }) >= 0);
        const int crate = FreeCatalog_Find("crate");
        c.check("crate kind", crate >= 0);
        if (crate < 0) return true;
        c.eq("a crate has 8 cells", FreeCatalog_Get(crate)->slots, 8);
        FreeObj o;
        o.kind = (uint16_t)crate;
        o.pos[0] = (int32_t)lroundf(kCrate.x * 128.0f);
        o.pos[1] = (int32_t)lroundf(kCrate.y * 128.0f);
        o.pos[2] = (int32_t)lroundf(kCrate.z * 128.0f);
        const float q[4] = { 0.0f, 0.0f, 0.0f, 1.0f };
        FreeRot_Encode(q, o.rot);
        o.anchor = Int3{ 1, 1, 1 };
        crateId = plot->addFree(o);
        c.check("the crate added", crateId != 0);
        c.eq("FreeStore_Slots: 8", FreeStore_Slots(*plot, crateId), 8);
        terrainTool.creative = false;
        buildTool.active = false;
        inventory.clear();
        ++inventory.muted; inventory.add("stone", 20); inventory.add("oak_planks", 6); --inventory.muted;
        gScenarioInput = true; // the game's own update reads the scripted keys (gFakeHeld)
        phase = 0; sub = 0;
        return true;
    });
    s.step("RMB on the crate opens the chest screen over its cells", 10.0, [](ScenarioCtx& c) {
        Stand(c, 0.5f, 2.6f, kCrate, phase == 0);
        buildTool.active = false;
        if (phase == 0) { phase = 1; return false; }
        c.waitingFor("1 s standing");
        if (phase == 1) { if (c.t < 1.0) return false; phase = 2; }
        if (!Tap(B(Act::Secondary))) return false;
        c.check("the chest screen is open", GameUI_ContainerOpen());
        c.eq("over the crate", (double)GameUI_OpenFreeStoreId(), (double)crateId);
        phase = 0;
        return true;
    });
    s.step("put: stone by cursor onto slot 0, planks by Shift-click", 10.0, [](ScenarioCtx& c) {
        Stand(c, 0.5f, 2.6f, kCrate, false);
        if (phase == 0) {
            const int sc = InvCell("stone");
            c.check("stone in the inventory", sc >= 0);
            if (sc < 0) return true;
            const InvSlot held = GameUI_TestContainerClick(-1, sc, false);
            c.check("the stone picked up onto the cursor", held.id == "stone" && held.centi == 2000, Show(held));
            const InvSlot after = GameUI_TestContainerClick(0, -1, false);
            c.check("clicked onto slot 0: the cursor is empty", after.empty(), Show(after));
            c.check("cell 0 holds 20 stone", Cell(0).id == "stone" && Cell(0).centi == 2000, Show(Cell(0)));
            c.eq("no stone left in the inventory", inventory.count("stone"), 0);
            const int pc = InvCell("oak_planks");
            c.check("planks in the inventory", pc >= 0);
            if (pc >= 0) GameUI_TestContainerClick(-1, pc, true);
            c.check("Shift-click: 6 planks into cell 1", Cell(1).id == "oak_planks" && Cell(1).centi == 600, Show(Cell(1)));
            c.eq("no planks left in the inventory", inventory.count("oak_planks"), 0);
            c.check("the other cells empty", Cell(2).empty() && Cell(7).empty());
            phase = 1;
            return false;
        }
        c.waitingFor("0.5 s for the screen to draw the cells");
        if (c.t < 0.5) return false;
        c.shot("free_storage_open", 100.0);
        phase = 0;
        return true;
    });
    s.step("close, reopen: the cells kept; saved and loaded", 10.0, [](ScenarioCtx& c) {
        Stand(c, 0.5f, 2.6f, kCrate, false);
        if (phase == 0) {
            // (the inventory key's action: PlayerInput_BindingPressed reads the real keys, not the scripted holds)
            GameUI_ToggleInventory();
            c.check("closing the game window closes the screen", !GameUI_InventoryOpen() && !GameUI_ContainerOpen());
            phase = 1;
            return false;
        }
        if (!Tap(B(Act::Secondary))) return false;
        c.check("RMB opens it again", GameUI_ContainerOpen() && GameUI_OpenFreeStoreId() == crateId);
        c.check("cell 0 still 20 stone", Cell(0).id == "stone" && Cell(0).centi == 2000, Show(Cell(0)));
        c.check("cell 1 still 6 planks", Cell(1).id == "oak_planks" && Cell(1).centi == 600, Show(Cell(1)));
        // The plot set through its save format and back (what a save and a joiner's snapshot carry).
        const char* path = "build/scenario-free-storage.plots"; // (tmpfile() needs the drive root on Windows)
        FILE* f = fopen(path, "w+b");
        c.check("a scratch file", f != nullptr, path);
        if (f) {
            c.body->plots->save(f);
            rewind(f);
            PlotSet loaded;
            c.check("the plot set loads back", loaded.load(f));
            fclose(f);
            remove(path);
            const Plot* lp = loaded.byId(plot->id);
            c.check("the plot is there", lp != nullptr);
            if (lp) {
                c.check("the loaded crate's cell 0: 20 stone", FreeStore_Cell(*lp, crateId, 0).id == "stone" && FreeStore_Cell(*lp, crateId, 0).centi == 2000, Show(FreeStore_Cell(*lp, crateId, 0)));
                c.check("cell 1: 6 planks", FreeStore_Cell(*lp, crateId, 1).id == "oak_planks" && FreeStore_Cell(*lp, crateId, 1).centi == 600, Show(FreeStore_Cell(*lp, crateId, 1)));
            }
        }
        phase = 0;
        return true;
    });
    s.step("take: slot 0 onto the cursor and down, planks by Shift-click", 5.0, [](ScenarioCtx& c) {
        Stand(c, 0.5f, 2.6f, kCrate, false);
        const InvSlot held = GameUI_TestContainerClick(0, -1, false);
        c.check("cell 0's stone onto the cursor", held.id == "stone" && held.centi == 2000, Show(held));
        c.check("cell 0 empty", Cell(0).empty(), Show(Cell(0)));
        const int e = EmptyCell();
        c.check("an empty inventory cell", e >= 0);
        if (e >= 0) { const InvSlot after = GameUI_TestContainerClick(-1, e, false); c.check("put down: the cursor is empty", after.empty(), Show(after)); }
        GameUI_TestContainerClick(1, -1, true);
        c.check("Shift-click: cell 1 empty", Cell(1).empty(), Show(Cell(1)));
        c.eq("20 stone back in the inventory", inventory.count("stone"), 20);
        c.eq("6 planks back in the inventory", inventory.count("oak_planks"), 6);
        bool none = true;
        for (int i = 0; i < 8; ++i) none = none && Cell(i).empty();
        c.check("the crate holds nothing", none);
        if (GameUI_InventoryOpen()) GameUI_ToggleInventory();
        gFakeHeld = 0;
        gScenarioInput = false;
        return true;
    });
}
