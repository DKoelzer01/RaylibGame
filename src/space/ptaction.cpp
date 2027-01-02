#include "ptaction.h"
#include "craftplan.h"
#include "recipebook.h"
#include "terraintool.h"
#include "tools.h"
#include "inventory.h"
#include "voxel.h"
#include "survival.h"
#include "terraintool.h"
#include "player.h"
#include "plots.h"
#include "buildtool.h"
#include "researchgate.h"
#include "dvec3.h"
#include "factory.h"
#include "world.h"
#include "scenario.h"
#include "playerinput.h"
#include "machineact.h"
#include "trees.h"
#include "composed.h"
#include "assemblywin.h"
#include "helpmanual.h"
#include <sstream>
#include <cstring>
#include <algorithm>
#include <string>
#include <vector>
#include <map>

// Craft state that PtAct_Begin resets but is set further down (craft section): composed tool class and head material.
static std::string gCraftCls, gCraftHeadMat;
static bool gJoinedAssemble = false; // the assemble was sent to the server (#5589): no local trial, gain is the only verdict
// Seconds the action has taken so far, frame dt only: goto, gather and mine never set out.gameSeconds.
static double gActSeconds = 0.0;
static bool gActFirst = true;

namespace {

static std::vector<std::string> handbook;

// Craft action state (PtAct_Begin/Step)
PtAction gAct;
bool gStarted = false, gDone = false;
double gWaitLeft = 0, gElapsed = 0;
int gBefore = 0; // count of the crafted item when the craft started (n counts crafts, not items)

Planetoid* gBody = nullptr;
int gPlotId = -1;
DVec3 gHome;
std::vector<std::pair<std::string, int>> gMachines; // name -> part index in the plot
int gPlaceFrames = 0; // > 0: waiting the 3 frames after a place (#372)
double gInsWait = 0; // > 0: counting down 10 factory ticks (0.5 game s at 20 Hz) after an insert
std::string gInsItem, gInsText;
int gInsBefore = 0, gInsN = 0;
double gTakeWait = 0;
int gTakeBefore = 0;
bool gUseStarted = false, gWaitStarted = false;
std::string gUseAction, gUseItem, gUseCode;
int gUsePart = -1;
double gUseWait = 0, gUseElapsed = 0;
uint8_t gUseFire = 0;
double gWaitTotal = 0, gWaitElapsed = 0;
int gWaitPart = -1;
bool gWaitSawWorking = false;
std::vector<std::pair<std::string, int>> gWaitOut;

double gMetres = 0.0;                                  // charged metres
DVec3 gTravelTarget; double gTravelDist = 0.0; int gGotoPhase = 0; // 0 not started, 1 travelling
DVec3 gSpotLocal; std::string gSpotItem; bool gSpotValid = false;
std::vector<std::string> gGatherDrops; std::vector<int> gGatherBefore; int gGatherNeed = 0;
double gGatherNoGain = 0.0; std::string gGatherTool; uint64_t gGatherPlantId = 0; int gGatherPhase = 0;
Vector3 gGatherAt{0,0,0}; Vector3 gGatherNext{0,0,0}; double gGatherLost = 0.0, gGatherTravel = 0.0, gGatherNextDist = 0.0; int gGatherLast = 0;
float gGatherAimUp = 1.0f, gGatherNextAimUp = 1.0f;

// Mine action state (PtAct_Begin/Step)
int gMinePhase = 0; // 0 not started, 1 travelling, 2 digging
Vector3 gMineP{ 0, 0, 0 }, gMineS{ 0, 0, 0 }; // dig point, surface point (body-local)
double gMineDepth = 0, gMineDist = 0, gMineTimer = 0, gMineElapsed = 0;
int gMineNeed = 0;
std::vector<std::string> gMineDrops; std::vector<int> gMineBefore; std::string gMineTool;

// Shaft time on top of the walk: 2 s per metre of depth (GUESS, delegate-pinned).
static double PtAct_ShaftSeconds(double travelSec, double depth) { return travelSec + depth * 2.0; }
// What a dig of `item` can give, one per stroke (the any_stone list, inventory.cpp:233).
static std::vector<std::string> PtAct_MineDrops(const std::string& item) {
    if (item == "any_stone") return { "stone", "granite", "basalt", "sandstone", "limestone", "marble" };
    return { item };
}

static std::vector<std::string> PtAct_GatherDrops(bool tree, bool stone, const std::string& treeLog) {
    if (tree) return { treeLog, "rubber" };
    if (stone) return { "stone" };
    return { "fibre", "cactus" };
}

// Tangent offset on the sphere, exact copy of progression_test.cpp:91-95 Offset():
// up = normalised home direction, radius = field->radius, east/north in metres.
static Vector3 PtAct_Offset(Vector3 up, float radius, float east, float north) {
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(up, Vector3{ 0, 1, 0 }));
    const Vector3 t2 = Vector3CrossProduct(t1, up);
    return Vector3Normalize(Vector3Add(up, Vector3Add(Vector3Scale(t1, east / radius), Vector3Scale(t2, north / radius))));
}
// Ring sample count, progression_test.cpp:207 (DigClay): 1 at r < 1 m, else 64.
static int PtAct_RingSamples(float r) { return r < 1.0f ? 1 : 64; }
// The water surface along d as a radius from the body's centre: sea level where the ground lies below the sea,
// else the inland water's surface (waterElevation is a height above sea level, so radius + it), or kNoWater where
// there is none. Moons and sandboxes have no sea level, so only inland water.
static float PtAct_WaterLevel(const PlanetField& field, const Vector3& d) {
    const float sea = field.seaLevelRadius();
    if (sea > 0.0f && field.elevation(d) < 0.0f) return sea;
    const float w = field.waterElevation(d);
    return w <= PlanetField::kNoWater ? PlanetField::kNoWater : field.radius + w;
}
// goto's unknown-target text: the targets it can travel to, as one sentence.
static std::string PtAct_GotoUnknown(const std::string& item) {
    return "goto cannot travel to " + item + ": valid targets are tree, bush, stone, home, machine, spot, water, clay";
}
// (#3219) "stone" means two things: goto stone walks to a loose stone to pick up (LMB), while
// mine stone <n> digs rock. The goto texts say which one they meant.
static std::string PtAct_GotoStoneNote(const std::string& a) {
    if (a != "stone") return "";
    return " (loose stone to pick up with LMB; dig rock with mine stone <n>)";
}
// These items are searched with the shallow DigClay rings (a surface skin), not the 10-90 m FindOre grid.
static bool PtAct_ShallowSearch(const std::string& item) { return item == "clay" || item == "dirt"; }
// Item name -> VoxelMaterial enum values (voxel.h:79-81: Rock=0 Regolith=1 Ice=2 Ore=3 Sand=4
// Gravel=5 Grass=6 Snow=7 Clay=8 Granite=9 Basalt=10 Sandstone=11 Limestone=12 Marble=13).
// Ore kinds pinned from progression_test.cpp:236; any_stone list from inventory.cpp:233.
static std::vector<int> PtAct_MineMaterials(const std::string& item) {
    if (item == "stone") return { 0, 25 }; // plain rock and shale
    if (item == "dirt") return { 1, 6 }; // Regolith + Grass: grassland topsoil is a grass skin
    if (item == "sand") return { 4 };
    if (item == "gravel") return { 5 };
    if (item == "clay") return { 8 };
    if (item == "granite") return { 9 };
    if (item == "basalt") return { 10 };
    if (item == "sandstone") return { 11 };
    if (item == "limestone") return { 12 };
    if (item == "marble") return { 13 };
    if (item == "any_stone") return { 0, 9, 10, 11, 12, 13, 25 };
    if (item == "coal" || item == "iron_ore" || item == "copper_ore" || item == "tin_ore"
        || item == "bauxite_ore" || item == "ilmenite_ore") return { 3 };
    return {};
}

} // namespace

double PtAct_Metres() { return gMetres; }
void PtAct_SetSpot(const DVec3& local, const std::string& item) { gSpotLocal = local; gSpotItem = item; gSpotValid = true; }
bool PtAct_GetSpot(DVec3& local, std::string& item) { if (!gSpotValid) return false; local = gSpotLocal; item = gSpotItem; return true; }

static double PtAct_TravelSeconds(double metres, double walkSpeed) { return walkSpeed > 0.0 ? metres / walkSpeed : 1.0e9; }
static DVec3 PtAct_StandPoint(const DVec3& from, const DVec3& to) { // 2 m short of `to`, on the line from->to
    const DVec3 d = from - to; const double len = d.length();
    return len <= 2.0 ? to : to + d * (2.0 / len);
}

static bool PtAct_GatherLost(double& lostSeconds, bool aiming, float chopProgress, double dt, double limit) {
    if (aiming || chopProgress > 0.0f) { lostSeconds = 0.0; return false; }
    lostSeconds += dt;
    return lostSeconds >= limit;
}

// (#3098) Adds each item of `add` not already in `drops`, with its current count in `before` (parallel arrays), so a
// gather that moves from a birch to a maple counts maple_log too.
static void PtAct_MergeDrops(std::vector<std::string>& drops, std::vector<int>& before, const std::vector<std::string>& add, const std::vector<int>& addCounts) {
    for (size_t i = 0; i < add.size(); ++i) {
        if (std::find(drops.begin(), drops.end(), add[i]) != drops.end()) continue;
        drops.push_back(add[i]); before.push_back(addCounts[i]);
    }
}

// (#3098) Height above the base to aim a gather at: a tree's trunk low down, a bush or stone at half its height (the
// point terraintool.cpp's chip particles use), so the camera ray picks small plants too.
static float PtAct_AimHeight(bool tree, float height) { return tree ? std::min(1.2f, height * 0.3f) : height * 0.5f; }

bool PtAct_OutChanged(const std::vector<std::pair<std::string, int>>& before, const std::vector<std::pair<std::string, int>>& now) { return before != now; }

// (#3099) True when some item's count in now exceeds its count in before (an item absent from before counts 0).
bool PtAct_OutGained(const std::vector<std::pair<std::string, int>>& before, const std::vector<std::pair<std::string, int>>& now) {
    for (const auto& item : now) {
        int beforeCount = 0;
        for (const auto& b : before) if (b.first == item.first) beforeCount += b.second;
        if (item.second > beforeCount) return true;
    }
    return false;
}

bool PtAct_WaitStop(bool& sawWorking, bool workingNow) {
    if (workingNow) { sawWorking = true; return false; }
    return sawWorking;
}

const std::vector<std::string>& PtAct_Handbook() {
    return handbook;
}

void PtAct_SetHome(Planetoid* body, int plot, const DVec3& homeLocal) { gBody = body; gPlotId = plot; gHome = homeLocal; gMachines.clear(); }
const std::vector<std::pair<std::string, int>>& PtAct_Machines() { return gMachines; }
Int3 PtAct_LayoutCell(int k) { return Int3{ (k % 4) * 3, 0, (k / 4) * 3 }; } // cells 3 apart, 4 per row
std::string PtAct_MachineName(const std::string& type, int k) { return k <= 0 ? type : type + std::to_string(k + 1); }
static DVec3 PtAct_MachinePos(int part) { // body-local metres of a placed part's cell centre
    Plot* plot = gBody->plots->byId((uint32_t)gPlotId);
    const Part& p = plot->parts[part];
    const Vector3 c{ (p.origin.x + 0.5f) * kCellSize, (p.origin.y + 0.5f) * kCellSize, (p.origin.z + 0.5f) * kCellSize };
    return DVec3(plot->toBody(c));
}
static int PtAct_FindMachine(const std::string& name) { for (size_t i = 0; i < gMachines.size(); ++i) if (gMachines[i].first == name) return gMachines[i].second; return -1; }

std::string PtAct_PickPile(const std::vector<std::pair<int, std::string>>& piles, const std::string& want) {
    const std::string* best = nullptr; int bestN = -1;
    for (const auto& p : piles)
        if (ItemMatches(want, p.second) && (p.first > bestN || (p.first == bestN && (best == nullptr || p.second > *best)))) { bestN = p.first; best = &p.second; }
    return best ? *best : "";
}

bool PtAct_Handbook_Append(const std::string& line) {
    if (handbook.size() >= 40) {
        return false;
    }
    handbook.push_back(line);
    return true;
}

bool PtAct_ComposedLookup(const std::string& task, std::string& cls, std::string& head) {
    // "<material>_<tool or weapon>" (stone_pickaxe, iron_sword) as its class and head part.
    const size_t u = task.find('_');
    if (u == std::string::npos) return false;
    const std::string material = task.substr(0, u), type = task.substr(u + 1);
    const PartMaterial* m = Composed_Material(material);
    if (!m || m->tier < 1) return false;
    for (const char* prefix : { "tool_", "weapon_" }) {
        std::string part;
        int heads = 0, handles = 0, bindings = 0;
        if (!AssemblyWin_SlotDef(prefix + type, part, heads, handles, bindings)) continue;
        cls = prefix + type;
        head = material + "_" + part;
        return true;
    }
    return false;
}

std::string PtAct_MissingText(const CraftPlan& plan) {
    std::string result;
    for (const auto& [id, n] : plan.missing) {
        if (!result.empty()) result += ", ";
        result += id + " x" + std::to_string(n);
    }
    return result;
}

int PtAct_FindCell(const std::vector<InvSlot>& grid, const std::string& id) {
    for (int i = 0; i < (int)grid.size(); ++i) {
        if (grid[i].id == id) return i;
    }
    return -1;
}

static std::string PtAct_ShapeText(const Recipe& r) { // (#5530) what the assembly window takes for one
    std::string text = r.output + " (assembled on the Crafting screen) from";
    for (size_t i = 0; i < r.inputs.size(); ++i)
        text += (i ? ", " : " ") + r.inputs[i].first + " x" + std::to_string(r.inputs[i].second);
    return text;
}

std::string PtAct_RecipeText(const Recipe& r) {
    std::string result = r.output + " = ";
    for (size_t i = 0; i < r.inputs.size(); ++i) {
        if (i > 0) result += ", ";
        result += r.inputs[i].first + " x" + std::to_string(r.inputs[i].second);
    }
    return result;
}

std::string PtAct_RecipeNameFor(const std::string& name) {
    // (#3219) The recipe output "read recipe <name>" looks for: the name itself when a recipe makes it; an old
    // per-material tool id ("stone_pickaxe", no recipe outputs it) as the composed class it becomes
    // ("tool_pickaxe"); anything else unchanged.
    const auto& recipes = itemDB.recipes();
    for (const auto& r : recipes) if (r.output == name) return name;
    std::string cls, head;
    if (PtAct_ComposedLookup(name, cls, head)) return cls;
    return name;
}

std::string PtAct_HeadMaterial(const std::string& headPart) {
    const size_t u = headPart.find('_');
    return u == std::string::npos ? headPart : headPart.substr(0, u);
}

// Inventory::count skips composed cells (the head lives in cell.data), so a crafted composed
// tool would always report x0; count those cells by id instead.
static int PtAct_ItemCount(const std::vector<InvSlot>& grid, const std::string& id) {
    if (Composed_Is(id)) return PtAct_CountCells(grid, id, "");
    return inventory.count(id);
}

int PtAct_CountCells(const std::vector<InvSlot>& grid, const std::string& id, const std::string& headMaterial) {
    int n = 0;
    for (const InvSlot& cell : grid) {
        if (cell.empty() || cell.id != id) continue;
        if (!headMaterial.empty() && Composed_HeadOf(id, cell.data) != headMaterial) continue;
        ++n;
    }
    return n;
}

void PtAct_Begin(const PtAction& act) {
    gAct = act;
    gStarted = gDone = false;
    gWaitLeft = gElapsed = 0;
    gPlaceFrames = 0;
    gInsWait = 0; gTakeWait = 0;
    gUseStarted = false; gUseWait = 0; gUseElapsed = 0; gWaitStarted = false; gWaitSawWorking = false; gWaitTotal = 0; gWaitElapsed = 0; gWaitPart = -1; gWaitOut.clear();
    gMetres = 0.0; gGotoPhase = 0;
    gGatherDrops.clear(); gGatherBefore.clear(); gGatherNeed = 0; gGatherNoGain = 0.0; gGatherPhase = 0;
    gGatherAt = { 0, 0, 0 }; gGatherNext = { 0, 0, 0 }; gGatherLost = 0.0; gGatherTravel = 0.0; gGatherNextDist = 0.0; gGatherLast = 0; gGatherAimUp = 1.0f; gGatherNextAimUp = 1.0f;
    gMinePhase = 0; gMineDepth = gMineDist = gMineTimer = gMineElapsed = 0; gMineNeed = 0;
    gMineDrops.clear(); gMineBefore.clear(); gMineTool.clear();
    gCraftCls.clear(); gCraftHeadMat.clear(); gJoinedAssemble = false;
    gActSeconds = 0.0; gActFirst = true;
}

static bool PtAct_StepInner(Scene& world, PtResult& out);

bool PtAct_Step(Scene& world, PtResult& out) {
    // The first frame of an action counts no time, so instant verbs (read, note) stay at 0.
    if (!gActFirst) gActSeconds += GameFrameTime();
    gActFirst = false;
    const bool done = PtAct_StepInner(world, out);
    if (done && out.gameSeconds <= 0.0) out.gameSeconds = gActSeconds;
    return done;
}

static bool PtAct_StepInner(Scene& world, PtResult& out) {
    // If already done, return true immediately
    if (gDone) return true;

    // First call: start the craft
    if (!gStarted && gAct.verb == "craft") {
        gStarted = true;
        std::string cls, head;
        bool composed = PtAct_ComposedLookup(gAct.a, cls, head);
        std::string part;
        int heads = 0, handles = 0, bindings = 0;
        if (!composed && AssemblyWin_SlotDef(gAct.a, part, heads, handles, bindings)) { // a class id: the head held, else stone
            const std::string held = AssemblyWin_HeldHead(gAct.a, inventory);
            cls = gAct.a; head = (held.empty() ? "stone" : held) + "_" + part; composed = true;
        }
        // Composed tasks (stone_pickaxe) craft class items one cell at a time (count() never counts them).
        gBefore = composed ? PtAct_CountCells(inventory.grid(), cls, PtAct_HeadMaterial(head)) : PtAct_ItemCount(inventory.grid(), gAct.a);

        // Find the recipe index for the craft. A composed task has no recipe line (#5530): the assembly window makes it,
        // so its shape is planned as one more recipe past the table's end and assembled here instead of crafted.
        std::vector<Recipe> recipes = itemDB.recipes();
        const int table = (int)recipes.size();
        int idx = -1;

        if (composed) {
            if (itemDB.find(head)) {
                recipes.push_back(AssemblyWin_ShapeRecipe(cls, PtAct_HeadMaterial(head)));
                idx = table;
                gCraftCls = cls; gCraftHeadMat = PtAct_HeadMaterial(head);
            }
        } else {
            for (int i = 0; i < table; ++i) {
                if (recipes[i].output == gAct.a) {
                    idx = i;
                    break;
                }
            }
        }

        // If still no match, fail with unknown_item
        if (idx < 0) {
            out.ok = false;
            out.code = "unknown_item";
            gDone = true;
            return true;
        }

        const auto& r = recipes[idx];

        // Check if recipe is locked
        if (!RecipeBook_LockReason(r).empty()) {
            out.ok = false;
            out.code = "locked";
            out.text = RecipeBook_LockReason(r);
            gDone = true;
            return true;
        }

        // Check if recipe is known
        if (composed ? !AssemblyWin_Known(cls) : !RecipeBook_Known(r)) {
            out.ok = false;
            out.code = "not_known";
            gDone = true;
            return true;
        }

        // Build carried map from inventory
        std::map<std::string, int> carried;
        auto invAll = inventory.all();
        for (const auto& [id, count] : invAll) {
            carried[id] = count;
        }
        if (composed) carried[head] = inventory.held(head); // (a forged head carries data: count() skips it)

        // Build machineMade set from Factory::RecipeList()
        std::set<std::string> machineMade;
        auto recipeList = Factory::RecipeList();
        for (const auto& info : recipeList) {
            for (const auto& [id, count] : info.out) {
                machineMade.insert(id);
            }
        }

        // Build the craft plan
        auto knownLambda = [&](int k) { return k == idx || RecipeBook_Known(recipes[k]); };
        CraftPlan plan = CraftPlan_Make(recipes, knownLambda, carried, idx, gAct.n, machineMade);

        // Check if plan is ok
        if (!plan.ok) {
            out.ok = false;
            out.code = "missing";
            out.text = PtAct_MissingText(plan);
            gDone = true;
            return true;
        }

        // Check if any steps are machine-only
        if (!plan.machineOnly.empty()) {
            out.ok = false;
            out.code = "machine_only";
            std::string ids;
            for (const auto& id : plan.machineOnly) {
                if (!ids.empty()) ids += ", ";
                ids += id;
            }
            out.text = ids;
            gDone = true;
            return true;
        }

        // Try to craft each step
        for (const auto& step : plan.steps) {
            if (step.recipe >= table) continue; // the assembly itself, below
            if (!Crafting_Request(step.recipe, step.times)) {
                out.ok = false;
                out.code = "inventory_full";
                gDone = true;
                return true;
            }
        }

        if (composed && gAssembleRequest) { // (#5589) joined: the parts above are only requested, not here yet, so no local trial
            gJoinedAssemble = true;
            bool binds = false;
            for (const auto& in : recipes[idx].inputs) binds = binds || in.first == "fibre_binding";
            for (int k = 0; k < gAct.n; ++k) gAssembleRequest(cls, { head, "wood_handle", binds ? "fibre_binding" : "" });
        } else if (composed) {
            for (int k = 0; k < gAct.n; ++k) {
                AssemblyWin w;
                w.cls = cls;
                w.slots.head = head; w.slots.handle = "wood_handle";
                if (inventory.count("fibre_binding") > 0) w.slots.binding = "fibre_binding";
                InvSlot made;
                AssemblyWhy why = AssemblyWhy::Ok;
                if (!AssemblyWin_Assemble(w, inventory, made, &why)) {
                    out.ok = false;
                    out.code = why == AssemblyWhy::NoRoom ? "inventory_full" : "missing";
                    out.text = AssemblyWin_WhyText(why);
                    gDone = true;
                    return true;
                }
            }
        }

        // Success: set wait time based on sum of step.times
        double total = 0;
        for (const auto& step : plan.steps) {
            total += step.times;
        }
        gWaitLeft = 2.0 * total;
        return false;
    }

    // equip and eat: act.a = item, resolved now, no wait (gameSeconds stays 0).
    if (gAct.verb == "equip" || gAct.verb == "eat") {
        gDone = true;
        if (gAct.verb == "equip") {
            // A composed task (stone_pickaxe) equips its class (tool_pickaxe); the first carried cell of that id wins.
            std::string want = gAct.a;
            std::string cls, head;
            if (PtAct_ComposedLookup(gAct.a, cls, head)) {
                // A bronze pickaxe is not a stone pickaxe: the copy's head material must match.
                const std::string wantHead = PtAct_HeadMaterial(head);
                int cell = -1;
                const auto& grid = inventory.grid();
                for (size_t i = 0; i < grid.size(); ++i)
                    if (grid[i].id == cls && Composed_HeadOf(cls, grid[i].data) == wantHead) { cell = (int)i; break; }
                if (cell < 0) {
                    out.code = "not_carried";
                } else {
                    inventory.preferred = cell;
                    terrainTool.heldTool = cls;
                    out.ok = true;
                    out.text = "equipped " + cls;
                }
                gScenarioInput = false;
                gFakeHeld = 0;
                return true;
            }

            int cell = PtAct_FindCell(inventory.grid(), want);
            if (cell < 0) {
                out.code = "not_carried";
            } else {
                inventory.preferred = cell;
                terrainTool.heldTool = want;
                out.ok = true;
                out.text = "equipped " + want;
            }
        } else {
            if (inventory.held(gAct.a) <= 0) {
                out.code = "not_carried";
            } else if (!Survival_IsFood(gAct.a)) {
                out.code = "not_food";
            } else {
                float before = survival.food;
                if (!Survival_UseItem(gAct.a) || survival.food <= before) {
                    out.code = "not_food";
                    out.text = "food did not rise";
                } else {
                    out.ok = true;
                    out.text = "ate " + gAct.a;
                }
            }
        }
        gScenarioInput = false;
        gFakeHeld = 0;
        return true;
    }

    // read: act.a = first word, act.b = rest (ptparse guarantees non-empty a)
    if (gAct.verb == "read") {
        gDone = true;
        std::string a = gAct.a;
        if (a == "quests") {
            int tier = QuestBook_Tier();
            std::string lines;
            if (!lines.empty()) lines += "\n";
            lines += "Tier " + std::to_string(tier) + "/" + std::to_string(QuestBook_TierCount()) + ": " + QuestBook_TierName(tier);
            lines += "\n" + std::string(QuestBook_TierText(tier));
            for (int i = 0; i < QuestBook_TaskCount(tier); ++i) {
                lines += "\n";
                lines += (QuestBook_TaskDone(tier, i) ? "[x] " : "[ ] ");
                lines += QuestBook_TaskText(tier, i);
            }
            out.ok = true;
            out.text = lines;
        } else if (a == "recipe") {
            const std::string want = PtAct_RecipeNameFor(gAct.b);
            const auto& recipes = itemDB.recipes();
            int idx = -1;
            std::string part;
            int heads = 0, handles = 0, bindings = 0;
            if (AssemblyWin_SlotDef(want, part, heads, handles, bindings)) { // (#5530) a shape: no recipe line
                std::string cls, head;
                if (!PtAct_ComposedLookup(gAct.b, cls, head)) head = "stone_" + part;
                if (!AssemblyWin_Known(want)) out.code = "not_known";
                else {
                    out.ok = true;
                    const std::string text = PtAct_ShapeText(AssemblyWin_ShapeRecipe(want, PtAct_HeadMaterial(head)));
                    out.text = want == gAct.b ? text : gAct.b + " is the old name of " + want + ": " + text;
                }
            } else for (int i = 0; i < (int)recipes.size(); ++i) {
                if (recipes[i].output == want) {
                    idx = i;
                    break;
                }
            }
            if (!part.empty()) {
                // answered above
            } else if (idx < 0) {
                out.code = "unknown";
                // Point at the whole list instead of dead-ending on one missing output.
                out.text = "no recipe makes " + gAct.b + "; try read recipes";
            } else {
                const auto& r = recipes[idx];
                if (!RecipeBook_Known(r)) {
                    out.code = "not_known";
                } else {
                    out.ok = true;
                    out.text = want == gAct.b ? PtAct_RecipeText(r) : gAct.b + " is the old name of " + want + ": " + PtAct_RecipeText(r);
                }
            }
        } else if (a == "recipes") {
            // Every known, unlocked recipe in itemDB order; an output already listed is skipped.
            const auto& recipes = itemDB.recipes();
            std::vector<std::string> lines;
            std::set<std::string> listed;
            for (const auto& r : recipes) {
                if (!RecipeBook_Known(r)) continue;
                if (!RecipeBook_LockReason(r).empty()) continue;
                if (!listed.insert(r.output).second) continue;
                lines.push_back(PtAct_RecipeText(r));
            }
            for (const std::string& cls : AssemblyWin_Classes()) // (#5530) the shapes, stone head shown; beside a titanium line too
                if (AssemblyWin_Known(cls)) lines.push_back(PtAct_ShapeText(AssemblyWin_ShapeRecipe(cls, "stone")));
            int shown = 0;
            std::string text;
            for (const auto& line : lines) {
                if (shown == 40) break;
                if (shown > 0) text += "\n";
                text += line;
                ++shown;
            }
            if ((int)lines.size() > shown) text += "\n... +" + std::to_string((int)lines.size() - shown) + " more";
            out.ok = true;
            out.text = shown > 0 ? text : "none known";
        } else if (a == "help") {
            // The guide titles, so the reader can pick one instead of guessing.
            std::vector<std::string> titles = HelpManual_TopicTitles();
            std::string list;
            for (size_t i = 0; i < titles.size(); ++i) { if (i) list += ", "; list += titles[i]; }
            out.ok = true;
            out.text = "guides: " + list;
        } else {
            // A guide title (the second word joins the query: "read how to craft") or an item id.
            std::string q = a;
            if (!gAct.b.empty()) q += " " + gAct.b;
            std::string title, text;
            std::string found;
            if (HelpManual_TopicText(q, title, text)) {
                found = title + ": " + text;
            } else if (!HelpManual_ItemText(a).empty()) {
                found = HelpManual_ItemText(a);
            }
            if (!found.empty()) {
                out.ok = true;
                // The reader gets at most 1500 characters of a page, so one long guide cannot crowd out the world.
                out.text = found.size() > 1500 ? found.substr(0, 1500) + " ... (cut)" : found;
            } else {
                out.code = "unknown";
                // Name the forms this verb takes instead of dead-ending.
                out.text = "read knows: help, a guide title, an item id, recipes, recipe <item>, quests";
            }
        }
        out.ok = out.ok && out.code.empty();
        gScenarioInput = false;
        gFakeHeld = 0;
        return true;
    }

    // note: append to handbook
    if (gAct.verb == "note") {
        gDone = true;
        if (!PtAct_Handbook_Append(gAct.a)) {
            out.code = "handbook_full";
        } else {
            out.ok = true;
            out.text = "noted";
        }
        gScenarioInput = false;
        gFakeHeld = 0;
        return true;
    }

    // place verb
    if (gPlaceFrames > 0) { --gPlaceFrames; if (gPlaceFrames <= 0) { gDone = true; gScenarioInput = false; gFakeHeld = 0; out.ok = true; out.text = "placed " + gAct.a; return true; } return false; }
    if (gAct.verb == "place") {
        if (!gBody || !gBody->plots) { gDone = true; gScenarioInput = false; gFakeHeld = 0; out.code = "no_home"; out.text = "no home plot"; return true; }
        // The machine part the item places (as helpmanual.cpp's MachineOfItem): save names are CamelCase, items are not.
        PartType t = PartType::Count;
        for (int k = 0; k < (int)PartType::Count; ++k) { const char* c = PartCostItem((PartType)k); if (PartMachineName((PartType)k) && c && gAct.a == c) { t = (PartType)k; break; } }
        if (t == PartType::Count) { gDone = true; gScenarioInput = false; gFakeHeld = 0; out.code = "unknown_item"; out.text = "not a machine: " + gAct.a; return true; }
        const DVec3 pl = gBody->toLocalD(player.position); if ((pl - gHome).length() > 20.0) { gDone = true; gScenarioInput = false; gFakeHeld = 0; out.code = "too_far"; out.text = "more than 20 m from home"; return true; }
        const std::string item = PartCostItem(t); if (inventory.held(item) < PartCostCount(t)) { gDone = true; gScenarioInput = false; gFakeHeld = 0; out.code = "not_carried"; out.text = "not carrying " + std::to_string(PartCostCount(t)) + " " + item; return true; }
        Plot* plot = gBody->plots->byId((uint32_t)gPlotId); if (!plot) { gDone = true; gScenarioInput = false; gFakeHeld = 0; out.code = "no_home"; out.text = "no home plot"; return true; }
        if ((ResearchGate_On() && !terrainTool.creative && !ResearchGate_PartAllowed(ResearchGate_Team(), t)) || ResearchGate_TomeBlocksPart(t)) { gDone = true; gScenarioInput = false; gFakeHeld = 0; out.code = "locked"; out.text = "the part is locked"; return true; }
        const Int3 cell = PtAct_LayoutCell((int)gMachines.size()); if (!plot->canPlace(Part{ t, cell, 0 })) { gDone = true; gScenarioInput = false; gFakeHeld = 0; out.code = "no_room"; out.text = "no free cell"; return true; }
        if (!BuildTool_Place(*gBody, *plot, Part{ t, cell, 0 }, true)) { gDone = true; gScenarioInput = false; gFakeHeld = 0; out.code = "no_room"; out.text = "no free cell"; return true; }
        int same = 0; for (const auto& m : gMachines) if (m.first.rfind(gAct.a, 0) == 0) ++same; gMachines.push_back({ PtAct_MachineName(gAct.a, same), (int)plot->parts.size() - 1 }); gPlaceFrames = 3; return false;
    }

    // insert verb: act.a = machine name, act.b = item (with "fuel" suffix)
    if (gAct.verb == "insert") {
        if (gInsWait > 0) {
            gInsWait -= GameFrameTime();
            if (gInsWait > 0) return false;
            if (inventory.count(gInsItem) > gInsBefore) {
                gDone = true; gScenarioInput = false; gFakeHeld = 0;
                out.code = "refused"; out.text = "the machine gave the items back";
                return true;
            } else {
                gDone = true; gScenarioInput = false; gFakeHeld = 0;
                out.ok = true; out.gained = gInsN; out.text = gInsText;
                return true;
            }
        }
        
        const int part = PtAct_FindMachine(gAct.a);
        if (part < 0) {
            gDone = true; gScenarioInput = false; gFakeHeld = 0;
            out.code = "no_machine"; out.text = "no machine named " + gAct.a;
            return true;
        }
        
        const DVec3 pl = gBody->toLocalD(player.position);
        if ((pl - PtAct_MachinePos(part)).length() > 5.0) {
            gDone = true; gScenarioInput = false; gFakeHeld = 0;
            out.code = "too_far"; out.text = "more than 5 m from " + gAct.a;
            return true;
        }
        
        std::istringstream ss(gAct.b);
        std::vector<std::string> toks;
        std::string tok;
        while (ss >> tok) toks.push_back(tok);
        
        bool fuel = false;
        if (!toks.empty() && toks.back() == "fuel") {
            fuel = true;
            toks.pop_back();
        }
        
        std::string item;
        for (size_t i = 0; i < toks.size(); ++i) {
            if (i > 0) item += " ";
            item += toks[i];
        }
        
        if (item.empty()) {
            gDone = true; gScenarioInput = false; gFakeHeld = 0;
            out.code = "not_carried"; out.text = "no item named";
            return true;
        }
        
        if (IsWildcardItem(item)) {
            std::vector<std::pair<int, std::string>> piles;
            for (const auto& kv : inventory.all())
                if (kv.second > 0 && ItemMatches(item, kv.first))
                    piles.push_back({ kv.second, kv.first });
            item = PtAct_PickPile(piles, item);
            if (item.empty()) {
                gDone = true; gScenarioInput = false; gFakeHeld = 0;
                out.code = "not_carried"; out.text = "carrying nothing that matches";
                return true;
            }
        }
        
        if (inventory.count(item) < gAct.n) {
            gDone = true; gScenarioInput = false; gFakeHeld = 0;
            out.code = "not_carried"; out.text = "need " + std::to_string(gAct.n) + " " + item;
            return true;
        }
        
        if (!inventory.remove(item, gAct.n)) {
            gDone = true; gScenarioInput = false; gFakeHeld = 0;
            out.code = "not_carried"; out.text = "need " + std::to_string(gAct.n) + " " + item;
            return true;
        }
        
        gInsBefore = inventory.count(item);
        gInsN = gAct.n;
        gInsItem = item;
        gInsText = "inserted " + std::to_string(gAct.n) + " " + item + " into " + gAct.a;
        MachineAct_Insert(gBody->id, (uint32_t)gPlotId, part, item, gAct.n, fuel);
        gInsWait = 0.5;
        return false;
    }
    
    // take verb: act.a = machine name
    if (gAct.verb == "take") {
        if (gTakeWait > 0) {
            gTakeWait -= GameFrameTime();
            if (gTakeWait > 0) return false;
            int now = 0;
            for (const auto& kv : inventory.all()) now += kv.second;
            const int delta = now - gTakeBefore;
            gDone = true; gScenarioInput = false; gFakeHeld = 0;
            if (delta <= 0) {
                out.code = "empty"; out.text = "the machine gave nothing";
            } else {
                out.ok = true; out.gained = delta; out.text = "took " + std::to_string(delta) + " items";
            }
            return true;
        }
        
        const int part = PtAct_FindMachine(gAct.a);
        if (part < 0) {
            gDone = true; gScenarioInput = false; gFakeHeld = 0;
            out.code = "no_machine"; out.text = "no machine named " + gAct.a;
            return true;
        }
        
        const DVec3 pl = gBody->toLocalD(player.position);
        if ((pl - PtAct_MachinePos(part)).length() > 5.0) {
            gDone = true; gScenarioInput = false; gFakeHeld = 0;
            out.code = "too_far"; out.text = "more than 5 m from " + gAct.a;
            return true;
        }
        
        gTakeBefore = 0;
        for (const auto& kv : inventory.all()) gTakeBefore += kv.second;
        MachineAct_Extract(gBody->id, (uint32_t)gPlotId, part);
        gTakeWait = 0.5;
        return false;
    }
    
    // use verb: act.a = machine name, act.b = action tokens
    if (gAct.verb == "use") {
        if (!gUseStarted) {
            gUseStarted = true;
            std::istringstream ss(gAct.b);
            std::vector<std::string> toks;
            std::string tok;
            while (ss >> tok) toks.push_back(tok);
            gUseAction = toks.empty() ? "" : toks[0];
            gUseItem.clear();
            for (size_t i = 1; i < toks.size(); ++i) {
                if (i > 1) gUseItem += " ";
                gUseItem += toks[i];
            }
            gUsePart = PtAct_FindMachine(gAct.a);
            if (gUsePart < 0) { gDone = true; gScenarioInput = false; gFakeHeld = 0; out.code = "no_machine"; out.text = "no machine named " + gAct.a; return true; }
            const DVec3 pl = gBody->toLocalD(player.position);
            if ((pl - PtAct_MachinePos(gUsePart)).length() > 5.0) { gDone = true; gScenarioInput = false; gFakeHeld = 0; out.code = "too_far"; out.text = "more than 5 m from " + gAct.a; return true; }
            gUseWait = 0; gUseElapsed = 0; gUseCode = "";
            if (gUseAction == "strike") return false;
            if (gUseAction == "light" || gUseAction == "out") {
                const MachineView v = Factory::View(gBody->id, (uint32_t)gPlotId, gUsePart);
                if (!v.canLight) { gDone = true; gScenarioInput = false; gFakeHeld = 0; out.code = "nothing_to_do"; out.text = "the machine cannot be lit or doused"; return true; }
                gUseFire = v.fire;
                MachineAct_SetFire(gBody->id, (uint32_t)gPlotId, gUsePart, gUseAction == "light");
                gUseWait = 0.5;
                return false;
            }
            if (gUseAction == "pick") {
                if (gUseItem.empty()) { gDone = true; gScenarioInput = false; gFakeHeld = 0; out.code = "nothing_to_do"; out.text = "nothing to pick"; return true; }
                MachineAct_SetPick(gBody->id, (uint32_t)gPlotId, gUsePart, gUseItem);
                gUseWait = 0.5;
                return false;
            }
            gDone = true; gScenarioInput = false; gFakeHeld = 0; out.code = "nothing_to_do"; out.text = "unknown use action " + gUseAction; return true;
        }
        // Later frames
        if (gUseAction == "strike") {
            gUseElapsed += GameFrameTime();
            if (gUseWait > 0) { gUseWait -= GameFrameTime(); return false; }
            const AnvilStrike r = BuildTool_StrikeAnvil(gBody->id, (uint32_t)gPlotId, gUsePart);
            if (r == AnvilStrike::Ok) { gDone = true; gScenarioInput = false; gFakeHeld = 0; out.ok = true; out.text = "struck the anvil"; return true; }
            gUseCode = (r == AnvilStrike::NoHammer) ? "no_hammer" : "too_weak";
            if (gUseElapsed >= 60.0) { gDone = true; gScenarioInput = false; gFakeHeld = 0; out.code = gUseCode; out.text = "the anvil refused for 60 s"; return true; }
            gUseWait = 0.25;
            return false;
        }
        // light/out/pick later frames
        gUseWait -= GameFrameTime();
        if (gUseWait > 0) return false;
        const MachineView v = Factory::View(gBody->id, (uint32_t)gPlotId, gUsePart);
        if (gUseAction == "pick") {
            if (v.pick == gUseItem) { gDone = true; gScenarioInput = false; gFakeHeld = 0; out.ok = true; out.text = "picked " + gUseItem; return true; }
            gDone = true; gScenarioInput = false; gFakeHeld = 0; out.code = "nothing_to_do"; out.text = "the machine did not take the pick"; return true;
        }
        // light or out
        if (v.fire != gUseFire) { gDone = true; gScenarioInput = false; gFakeHeld = 0; out.ok = true; out.text = gUseAction == "light" ? "lit the fire" : "doused the fire"; return true; }
        gDone = true; gScenarioInput = false; gFakeHeld = 0; out.code = "nothing_to_do"; out.text = "the fire did not change"; return true;
    }

    // wait verb: act.a = optional machine name, act.n = seconds to wait
    if (gAct.verb == "wait") {
        if (!gWaitStarted) {
            gWaitStarted = true; gWaitSawWorking = false; gWaitTotal = (double)gAct.n; gWaitElapsed = 0; gWaitPart = -1; gWaitOut.clear();
            if (!gAct.a.empty()) { gWaitPart = PtAct_FindMachine(gAct.a); if (gWaitPart >= 0) gWaitOut = Factory::View(gBody->id, (uint32_t)gPlotId, gWaitPart).outSlots; }
            return false;
        }
        gWaitElapsed += GameFrameTime();
        if (gWaitPart >= 0) {
            const MachineView v = Factory::View(gBody->id, (uint32_t)gPlotId, gWaitPart);
            if (PtAct_OutGained(gWaitOut, v.outSlots)) { out.gameSeconds = gWaitElapsed; gDone = true; gScenarioInput = false; gFakeHeld = 0; out.ok = true; out.text = "the output of " + gAct.a + " gained items"; return true; }
            if (PtAct_WaitStop(gWaitSawWorking, v.status == MachineStatus::Working)) { out.gameSeconds = gWaitElapsed; gDone = true; gScenarioInput = false; gFakeHeld = 0; out.ok = true; out.text = gAct.a + " stopped working"; return true; }
        }
        if (gWaitElapsed >= gWaitTotal) { out.gameSeconds = gWaitElapsed; gDone = true; gScenarioInput = false; gFakeHeld = 0; out.ok = true; out.text = "waited " + std::to_string(gAct.n) + " s"; return true; }
        return false;
    }

    if (gAct.verb == "goto") {
        if (!gBody) { gDone = true; out.code = "none_near"; out.text = "no home body set"; return true; }
        const DVec3 pl = gBody->toLocalD(player.position);
        if (gGotoPhase == 0) { // first frame: resolve the target
            DVec3 target;
            if (gAct.a == "tree" || gAct.a == "bush" || gAct.a == "stone") {
                const bool tree = gAct.a == "tree", stone = gAct.a == "stone";
                Plant p;
                // (#4182) a sandbox world has no TreeSystem: answer as if no plant is near.
                if (!gBody->trees || !gBody->trees->nearestPlant(pl.toFloat(), 400.0f, tree, p, stone)) { gDone = true; gScenarioInput = false; gFakeHeld = 0; out.code = "none_near"; out.text = "no " + gAct.a + " within 400 m"; return true; }
                target = DVec3(p.base);
            } else if (gAct.a == "home") {
                if (!gBody) { gDone = true; gScenarioInput = false; gFakeHeld = 0; out.code = "none_near"; out.text = "no home"; return true; }
                target = gHome;
            } else if (gAct.a == "machine") {
                const int idx = PtAct_FindMachine(gAct.b);
                if (idx < 0) { gDone = true; gScenarioInput = false; gFakeHeld = 0; out.code = "unknown_target"; out.text = "no machine named " + gAct.b; return true; }
                target = PtAct_MachinePos(idx);
            } else if (gAct.a == "spot") {
                std::string item;
                if (!PtAct_GetSpot(target, item)) { gDone = true; gScenarioInput = false; gFakeHeld = 0; out.code = "none_near"; out.text = "mine has found no spot yet"; return true; }
            } else if (gAct.a == "water" || gAct.a == "clay") {
                const auto* field = dynamic_cast<const PlanetField*>(gBody->field.get());
                if (!field) { gDone = true; gScenarioInput = false; gFakeHeld = 0; out.code = "none_near"; out.text = "no " + gAct.a + " within 600 m"; return true; }
                // The same rings as the mine's shallow search: r 0..600 m by 4 m, 64 samples a ring,
                // centred on the player's standing direction.
                const Vector3 up = Vector3Normalize(pl.toFloat());
                const float radius = field->radius; // sea level, body-local metres
                const auto surf = [&](const Vector3& d) {
                    return Vector3Scale(d, radius + field->elevation(d)); // the surface point along d, metres from the centre
                };
                Vector3 hit{ 0, 0, 0 };
                bool found = false;
                for (int r = 0; r < 600 && !found; r += 4) {
                    for (int a = 0; a < PtAct_RingSamples((float)r) && !found; ++a) {
                        const float ang = a * 2.0f * (float)PI / 64.0f; // 64 steps a ring, as DigClay
                        const Vector3 d = PtAct_Offset(up, radius, cosf(ang) * (float)r, sinf(ang) * (float)r);
                        const Vector3 s = surf(d);
                        if (gAct.a == "water") {
                            const float w = PtAct_WaterLevel(*field, d);
                            if (w <= PlanetField::kNoWater) continue; // no water here
                            hit = Vector3Scale(d, w); found = true;
                        } else {
                            for (double depth : { 0.8, 1.5, 2.2 }) { // metres below the surface: clay is a thin skin
                                const Vector3 p = Vector3Subtract(s, Vector3Scale(d, (float)depth));
                                if (field->material(p, field->baseDensity(p)) != VoxelMaterial::Clay) continue;
                                hit = p; found = true; break;
                            }
                        }
                    }
                }
                if (!found) { gDone = true; gScenarioInput = false; gFakeHeld = 0; out.code = "none_near"; out.text = "no " + gAct.a + " within 600 m"; return true; }
                target = DVec3(hit);
            } else {
                gDone = true; gScenarioInput = false; gFakeHeld = 0; out.code = "unknown_target"; out.text = PtAct_GotoUnknown(gAct.a); return true;
            }
            const double dist = (target - pl).length();
            if (dist <= 3.0) { gDone = true; gScenarioInput = false; gFakeHeld = 0; out.ok = true; out.text = "already within 3 m of " + gAct.a + PtAct_GotoStoneNote(gAct.a); return true; }
            gTravelTarget = target; gTravelDist = dist;
            gWaitLeft = PtAct_TravelSeconds(dist, player.walkSpeed);
            gGotoPhase = 1;
            return false;
        }
        // travelling: the walk is charged, not simulated
        if (survival.dead) { gDone = true; gScenarioInput = false; gFakeHeld = 0; out.code = "died"; out.text = "died on the way"; return true; }
        gWaitLeft -= GameFrameTime();
        if (gWaitLeft <= 0.0) {
            const DVec3 stand = PtAct_StandPoint(pl, gTravelTarget);
            player.placeAt(world, *gBody, (gBody->toWorldD(stand) - world.renderOrigin).toFloat());
            const Vector3 atF = gTravelTarget.toFloat();
            const Vector3 plF = pl.toFloat();
            const Vector3 eye = Vector3Add(plF, Vector3Scale(Vector3Normalize(plF), 1.6f));
            player.forward = gBody->dirToWorld(Vector3Normalize(Vector3Subtract(atF, eye)));
            gMetres += gTravelDist;
            gGotoPhase = 0;
            gDone = true; gScenarioInput = false; gFakeHeld = 0;
            out.ok = true; out.text = "goto " + gAct.a + ": travel charged " + std::to_string(gTravelDist) + " m" + PtAct_GotoStoneNote(gAct.a);
            return true;
        }
        return false;
    }

    if (gAct.verb == "gather") {
        const DVec3 pl = gBody->toLocalD(DVec3{ player.position });
        if (gGatherPhase == 0) {
            const std::string a = gAct.a;
            if (a != "tree" && a != "stone" && a != "bush") {
                gDone = true; gScenarioInput = false; gFakeHeld = 0; out.code = "unknown_target"; return true;
            }
            const bool tree = a == "tree";
            const bool stone = a == "stone";
            Plant p;
            if (!gBody->trees || !gBody->trees->nearestPlant(pl.toFloat(), 4.0f, tree, p, stone)) {
                gDone = true; gScenarioInput = false; gFakeHeld = 0; out.code = "not_near"; out.text = "nothing to gather within 4 m; goto first"; return true;
            }
            if ((DVec3(p.base) - pl).length() > 4.0) {
                gDone = true; gScenarioInput = false; gFakeHeld = 0; out.code = "not_near"; out.text = "nearest plant " + std::to_string((DVec3(p.base) - pl).length()) + " m away; goto first"; return true;
            }
            const std::string treeLog = tree ? WoodSpeciesInfo(SpeciesOfVariant(p.variant)).log : std::string();
            gGatherDrops = PtAct_GatherDrops(tree, stone, treeLog); gGatherBefore.clear(); for (const auto& d : gGatherDrops) gGatherBefore.push_back(inventory.count(d)); gGatherNeed = gAct.n; gGatherNoGain = 0.0; gGatherTool = terrainTool.heldTool; gGatherPlantId = p.id; gGatherAt = p.base; gGatherAimUp = PtAct_AimHeight(p.tree(), p.height); gGatherLost = 0.0; gGatherLast = 0; gGatherPhase = 1;
            gScenarioInput = true; gFakeHeld |= 1ull << (int)Act::Primary;
            return false;
        }
        if (gGatherPhase == 1) {
            gPrimaryLatch.latched = false; // (#895) a fell or a break latches LMB until a release: the playtester re-presses at once
            int gained = 0; for (size_t i = 0; i < gGatherDrops.size(); ++i) gained += inventory.count(gGatherDrops[i]) - gGatherBefore[i];
            if (gained > gGatherLast) { gGatherLast = gained; gGatherNoGain = 0.0; } else gGatherNoGain += GameFrameTime();
            if (gained >= gGatherNeed) {
                gDone = true; gScenarioInput = false; gFakeHeld = 0; out.ok = true; out.gained = gained; out.text = "gathered " + std::to_string(gained) + " of " + gGatherDrops[0]; return true;
            }
            if (terrainTool.heldTool != gGatherTool) {
                gDone = true; gScenarioInput = false; gFakeHeld = 0; out.code = "tool_broke"; return true;
            }
            if (gGatherNoGain > 120.0) {
                gDone = true; gScenarioInput = false; gFakeHeld = 0; out.code = "timeout"; out.text = "no gain for 120 game s"; return true;
            }
            // Keep aiming at the stored target (at the plant's aim height) while it is there, not wherever nearestPlant happens to land.
            const Vector3 upAt = Vector3Normalize(gGatherAt);
            const Vector3 at = Vector3Add(gGatherAt, Vector3Scale(upAt, gGatherAimUp));
            const Vector3 plF = pl.toFloat();
            const Vector3 eye = Vector3Add(plF, Vector3Scale(Vector3Normalize(plF), 1.6f));
            player.forward = gBody->dirToWorld(Vector3Normalize(Vector3Subtract(at, eye)));
            uint64_t aimId = 0;
            const bool aiming = TerrainTool_AimingPlant(&aimId);
            if (PtAct_GatherLost(gGatherLost, aiming, TerrainTool_ChopProgress(), GameFrameTime(), 1.5)) {
                // 1.5 s with nothing aimed and nothing being cut: the target is down or unreachable, so look for another.
                // (#3099) Looks as far as goto's first ring (400 m): the next tree can be well past 30 m, and the walk there is charged.
                const std::string a = gAct.a;
                const bool tree = a == "tree";
                const bool stone = a == "stone";
                Plant p;
                if (!gBody->trees || !gBody->trees->nearestPlant(pl.toFloat(), 400.0f, tree, p, stone)) {
                    gDone = true; gScenarioInput = false; gFakeHeld = 0; out.code = "not_near"; out.text = "the plant is gone and none within 400 m"; return true;
                }
                const double d = (DVec3(p.base) - pl).length();
                { // the new target may be another species: count its drops too
                    const std::string newLog = tree ? WoodSpeciesInfo(SpeciesOfVariant(p.variant)).log : std::string();
                    const std::vector<std::string> add = PtAct_GatherDrops(tree, stone, newLog);
                    std::vector<int> counts; for (const auto& it : add) counts.push_back(inventory.count(it));
                    PtAct_MergeDrops(gGatherDrops, gGatherBefore, add, counts);
                }
                if (d <= 3.0) {
                    gGatherAt = p.base; gGatherAimUp = PtAct_AimHeight(p.tree(), p.height); gGatherLost = 0.0;
                } else {
                    gGatherNext = p.base; gGatherNextAimUp = PtAct_AimHeight(p.tree(), p.height); gGatherNextDist = d; gGatherTravel = PtAct_TravelSeconds(d, player.walkSpeed);
                    gFakeHeld &= ~(1ull << (int)Act::Primary); gGatherPhase = 2;
                }
            }
            return false;
        }
        if (gGatherPhase == 2) {
            // Charged travel to the next plant, holding the walk toward it the way goto does.
            gGatherTravel -= GameFrameTime();
            if (gGatherTravel > 0.0) return false;
            const DVec3 stand = PtAct_StandPoint(pl, DVec3(gGatherNext));
            player.placeAt(world, *gBody, (gBody->toWorldD(stand) - world.renderOrigin).toFloat());
            gMetres += gGatherNextDist; gGatherAt = gGatherNext; gGatherAimUp = gGatherNextAimUp; gGatherLost = 0.0; gFakeHeld |= 1ull << (int)Act::Primary;
            gGatherPhase = 1;
            return false;
        }
    }
    if (gAct.verb == "mine") {
        // The body's density field: only the planet fields have the sea-level radius and elevation the
        // oracle search needs (an asteroid's field is a PlanetoidField, so it is not searched).
        const auto* field = dynamic_cast<const PlanetField*>(gBody->field.get());
        if (!field) { gDone = true; gScenarioInput = false; gFakeHeld = 0; out.code = "none_found"; out.text = "no " + gAct.a + " within 600 m"; return true; }
        const DVec3 pl = gBody->toLocalD(DVec3{ player.position });
        const std::vector<int> mats = PtAct_MineMaterials(gAct.a);
        if (gMinePhase == 0) { // first frame: check the material, the tool, then find the dig point
            if (mats.empty()) {
                gDone = true; gScenarioInput = false; gFakeHeld = 0; out.code = "none_found"; out.text = "no such material: " + gAct.a; return true;
            }
            const ToolSpec tool = ToolOf(terrainTool.heldTool);
            bool can = false;
            for (int m : mats) can = can || DigRuleFor(tool, (VoxelMaterial)m, nullptr).can; // item may be null, so a pure material rule decides
            if (!can) { gDone = true; gScenarioInput = false; gFakeHeld = 0; out.code = "need_tool"; out.text = gAct.a + " needs a tool that can dig it"; return true; }
            // ORACLE search (the patterns of progression_test.cpp:204-252) centred on the player:
            // sample the surface above the ground underfoot and look straight down from it.
            const Vector3 up = Vector3Normalize(pl.toFloat()); // the direction the player stands in
            const float radius = field->radius;                // sea level, body-local metres
            const auto surf = [&](const Vector3& d) {
                return Vector3Scale(d, radius + field->elevation(d)); // the surface point along d, metres from the centre
            };
            Vector3 dig{ 0, 0, 0 }, surfP{ 0, 0, 0 };
            double digDepth = 0.0;
            bool found = false;
            const bool shallow = PtAct_ShallowSearch(gAct.a);
            const bool ore = mats.size() == 1 && mats[0] == (int)VoxelMaterial::Ore;
            if (shallow) {
                // DigClay rings: r 0..600 m by 4 m, 64 samples a ring, clay and dirt (grass/topsoil) are thin skins near the surface
                for (int r = 0; r < 600 && !found; r += 4) {
                    for (int a = 0; a < PtAct_RingSamples((float)r) && !found; ++a) {
                        const float ang = a * 2.0f * (float)PI / 64.0f; // 64 steps a ring, as DigClay
                        const Vector3 d = PtAct_Offset(up, radius, cosf(ang) * (float)r, sinf(ang) * (float)r);
                        const Vector3 s = surf(d);
                        for (double depth : { 0.8, 1.5, 2.2 }) { // metres below the surface: clay is a thin skin
                            const Vector3 p = Vector3Subtract(s, Vector3Scale(d, (float)depth));
                            const float base = field->baseDensity(p);
                            if (base < ISO_LEVEL) continue;      // open air: nothing to dig
                            const VoxelMaterial m = field->material(p, base);
                            bool wanted = false;
                            for (int want : mats) wanted = wanted || m == (VoxelMaterial)want;
                            if (!wanted) continue;
                            dig = p; surfP = s; digDepth = depth; found = true; break;
                        }
                    }
                }
            } else {
                // FindOre grid: e/n -160..160 m by 4 m around the player, 10..90 m down by 4 m
                for (int e = -160; e <= 160 && !found; e += 4) {
                    for (int n = -160; n <= 160 && !found; n += 4) {
                        const Vector3 d = PtAct_Offset(up, radius, (float)e, (float)n);
                        const Vector3 s = surf(d);
                        for (double depth = 10.0; depth <= 90.0 && !found; depth += 4.0) {
                            const Vector3 p = Vector3Subtract(s, Vector3Scale(d, (float)depth));
                            const float base = field->baseDensity(p);
                            if (base < ISO_LEVEL) continue; // open air: nothing to dig
                            const VoxelMaterial m = field->material(p, base);
                            bool wanted = false;
                            for (int want : mats) wanted = wanted || m == (VoxelMaterial)want;
                            if (!wanted) continue;
                            if (ore && strcmp(OreKindOf(*gBody, p), gAct.a.c_str()) != 0) continue; // one ore, not the whole family
                            dig = p; surfP = s; digDepth = depth; found = true;
                        }
                    }
                }
            }
            if (!found) {
                gDone = true; gScenarioInput = false; gFakeHeld = 0; out.code = "none_found"; out.text = "no " + gAct.a + " within 600 m"; return true;
            }
            gMineP = dig; gMineS = surfP; gMineDepth = digDepth;
            gMineDist = (DVec3(surfP) - pl).length(); // metres from the player to where the shaft starts
            gMineNeed = gAct.n;
            PtAct_SetSpot(DVec3(surfP), gAct.a); // goto spot uses this point
            gMineTimer = PtAct_ShaftSeconds(PtAct_TravelSeconds(gMineDist, player.walkSpeed), gMineDepth);
            gMinePhase = 1;
            return false;
        }
        if (gMinePhase == 1) { // travelling: the walk and the shaft are charged, not simulated
            gMineTimer -= GameFrameTime();
            if (gMineTimer <= 0.0) {
                player.placeAt(world, *gBody, (gBody->toWorldD(DVec3(gMineS)) - world.renderOrigin).toFloat());
                const Vector3 at = gMineP;                        // the dig point, body-local metres
                const Vector3 plF = gBody->toLocalD(DVec3{ player.position }).toFloat(); // the player, body-local metres
                const Vector3 eye = Vector3Add(plF, Vector3Scale(Vector3Normalize(plF), 1.6f)); // eye height above the feet
                player.forward = gBody->dirToWorld(Vector3Normalize(Vector3Subtract(at, eye)));
                gMetres += gMineDist;
                gMinePhase = 2; gMineTimer = 0.0; gMineElapsed = 0.0; gMineTool = terrainTool.heldTool;
                gMineDrops = PtAct_MineDrops(gAct.a);
                gMineBefore.clear(); for (const auto& d : gMineDrops) gMineBefore.push_back(inventory.count(d));
                return false;
            }
            return false;
        }
        // digging: strokes land at TerrainTool_StrokeRate(), until n items or the cap
        gMineElapsed += GameFrameTime();
        gMineTimer += GameFrameTime();
        const double interval = 1.0 / TerrainTool_StrokeRate();
        while (gMineTimer >= interval) { gMineTimer -= interval; TerrainTool_DigAt(*gBody, gMineP); }
        if (terrainTool.heldTool != gMineTool) { gDone = true; gScenarioInput = false; gFakeHeld = 0; out.code = "tool_broke"; return true; }
        int gained = 0; for (size_t i = 0; i < gMineDrops.size(); ++i) gained += inventory.count(gMineDrops[i]) - gMineBefore[i];
        if (gained >= gMineNeed) {
            gDone = true; gScenarioInput = false; gFakeHeld = 0; out.ok = true; out.gained = gained;
            out.text = "mine " + gAct.a + ": oracle found it " + std::to_string(gMineDist) + " m away, depth "
                + std::to_string(gMineDepth) + " m; travel charged; gained " + std::to_string(gained);
            return true;
        }
        if (gMineElapsed > 300.0) { gDone = true; gScenarioInput = false; gFakeHeld = 0; out.code = "timeout"; out.text = "300 game s of digging"; return true; }
        return false;
    }
    if (gAct.verb != "craft") { out.code = "unknown"; gDone = true; return true; } // verbs of later chunks

    // Later frames: count down the wait time
    float dt = GameFrameTime();
    gElapsed += dt;
    gWaitLeft -= dt;
    out.gameSeconds = gElapsed;

    if (gWaitLeft <= 0) {
        // Craft complete
        gDone = true;
        // Composed: one cell per unit, counted by class and head material.
        out.gained = !gCraftCls.empty() ? PtAct_CountCells(inventory.grid(), gCraftCls, gCraftHeadMat) - gBefore
                                        : PtAct_ItemCount(inventory.grid(), gAct.a) - gBefore;
        if (gJoinedAssemble && out.gained <= 0) { // joined: the server refused a part craft or the assemble; nothing arrived
            out.ok = false;
            out.code = "server_refused";
        } else {
            out.ok = true;
        }
        out.text = "crafted " + gAct.a + " x" + std::to_string(out.gained);
        gScenarioInput = false;
        gFakeHeld = 0;
        return true;
    }

    return false;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "unit_helpers.h"

TEST(PtAct, MineSecondsAndDrops) {
    EXPECT_DOUBLE_EQ(PtAct_ShaftSeconds(4.0, 3.0), 10.0);
    EXPECT_DOUBLE_EQ(PtAct_ShaftSeconds(0.0, 0.0), 0.0);
    EXPECT_EQ(PtAct_MineDrops("any_stone"), (std::vector<std::string>{ "stone", "granite", "basalt", "sandstone", "limestone", "marble" }));
    EXPECT_EQ(PtAct_MineDrops("clay"), (std::vector<std::string>{ "clay" }));
}

TEST(PtAct, ComposedTable) {
    std::string cls, head;
    EXPECT_TRUE(PtAct_ComposedLookup("stone_pickaxe", cls, head));
    EXPECT_EQ(cls, "tool_pickaxe");
    EXPECT_EQ(head, "stone_pick_head");
    
    EXPECT_TRUE(PtAct_ComposedLookup("bronze_pickaxe", cls, head));
    EXPECT_EQ(cls, "tool_pickaxe");
    EXPECT_EQ(head, "bronze_pick_head");
    
    EXPECT_TRUE(PtAct_ComposedLookup("iron_sword", cls, head));
    EXPECT_EQ(cls, "weapon_sword");
    EXPECT_EQ(head, "iron_blade");

    EXPECT_FALSE(PtAct_ComposedLookup("dirt", cls, head));
    EXPECT_FALSE(PtAct_ComposedLookup("oak_log", cls, head));
}

TEST(PtAct, ReadRecipeAliasNamesComposedTool) {
    EXPECT_EQ(PtAct_RecipeNameFor("stone_pickaxe"), "tool_pickaxe");
    EXPECT_EQ(PtAct_RecipeNameFor("dirt"), "dirt");
}

TEST(PtAct, HandbookCap) {
    handbook.clear();
    for (int i = 0; i < 40; ++i) {
        EXPECT_TRUE(PtAct_Handbook_Append("line " + std::to_string(i)));
    }
    EXPECT_FALSE(PtAct_Handbook_Append("one too many"));
    EXPECT_EQ(handbook.size(), 40u);
}

TEST(PtAct, MissingText) {
    CraftPlan p;
    p.missing["any_stone"] = 2;
    p.missing["clay"] = 8;
    EXPECT_EQ(PtAct_MissingText(p), "any_stone x2, clay x8");

    CraftPlan empty;
    EXPECT_EQ(PtAct_MissingText(empty), "");
}

TEST(PtAct, FindCell) {
    std::vector<InvSlot> g(3);
    g[0].id = "any_log";
    g[2].id = "berries";
    EXPECT_EQ(PtAct_FindCell(g, "berries"), 2);
    EXPECT_EQ(PtAct_FindCell(g, "any_log"), 0);
    EXPECT_EQ(PtAct_FindCell(g, "tool_pickaxe"), -1);
}

TEST(PtAct, RecipeText) {
    Recipe r;
    r.output = "tool_pickaxe";
    r.inputs = { { "stone_pick_head", 1 }, { "any_planks", 2 } };
    EXPECT_EQ(PtAct_RecipeText(r), "tool_pickaxe = stone_pick_head x1, any_planks x2");
}

TEST(PtAct, LayoutAndName) {
    EXPECT_EQ(PtAct_LayoutCell(0).x, 0); EXPECT_EQ(PtAct_LayoutCell(0).z, 0);
    EXPECT_EQ(PtAct_LayoutCell(1).x, 3); EXPECT_EQ(PtAct_LayoutCell(4).z, 3);
    EXPECT_EQ(PtAct_LayoutCell(5).x, 3); EXPECT_EQ(PtAct_LayoutCell(5).z, 3);
    EXPECT_EQ(PtAct_MachineName("campfire", 0), "campfire");
    EXPECT_EQ(PtAct_MachineName("campfire", 1), "campfire2");
    EXPECT_EQ(PtAct_MachineName("kiln", 11), "kiln12");
}

TEST(PtAct, WildcardPile) {
    const std::vector<std::pair<int, std::string>> piles{ { 3, "oak_log" }, { 5, "birch_log" }, { 9, "stone" } };
    EXPECT_EQ(PtAct_PickPile(piles, "any_log"), "birch_log");
    EXPECT_EQ(PtAct_PickPile(piles, "any_stone"), "stone");
    EXPECT_EQ(PtAct_PickPile(piles, "any_planks"), "");
}

TEST(PtAct, OutChanged) {
    EXPECT_TRUE(PtAct_OutChanged({}, { { "fired_crucible", 1 } }));
    EXPECT_FALSE(PtAct_OutChanged({ { "a", 1 } }, { { "a", 1 } }));
    EXPECT_TRUE(PtAct_OutChanged({ { "a", 1 } }, { { "a", 2 } }));
    EXPECT_TRUE(PtAct_OutChanged({ { "a", 1 }, { "b", 1 } }, { { "a", 1 } }));
}

TEST(PtAct, OutGained) {
    EXPECT_TRUE(PtAct_OutGained({}, { { "fired_crucible", 1 } }));
    EXPECT_FALSE(PtAct_OutGained({ { "a", 2 } }, { { "a", 1 } }));
    EXPECT_FALSE(PtAct_OutGained({ { "a", 1 } }, {}));
    EXPECT_FALSE(PtAct_OutGained({ { "a", 1 } }, { { "a", 1 } }));
    EXPECT_TRUE(PtAct_OutGained({ { "a", 1 } }, { { "a", 2 } }));
}

TEST(PtAct, WaitStop) {
    bool saw = false;
    EXPECT_FALSE(PtAct_WaitStop(saw, false)); // not started yet: keep waiting
    EXPECT_FALSE(PtAct_WaitStop(saw, true));
    EXPECT_TRUE(saw);
    EXPECT_FALSE(PtAct_WaitStop(saw, true));
    EXPECT_TRUE(PtAct_WaitStop(saw, false)); // it stopped
}

TEST(PtAct, TravelAndStand) {
    EXPECT_DOUBLE_EQ(PtAct_TravelSeconds(12.0, 6.0), 2.0);
    EXPECT_DOUBLE_EQ(PtAct_TravelSeconds(0.0, 6.0), 0.0);
    const DVec3 s = PtAct_StandPoint(DVec3(0, 0, 0), DVec3(10, 0, 0));
    EXPECT_NEAR(s.x, 8.0, 1e-9);
    EXPECT_NEAR((s - DVec3(10, 0, 0)).length(), 2.0, 1e-9);
    const DVec3 t = PtAct_StandPoint(DVec3(9, 0, 0), DVec3(10, 0, 0));
    EXPECT_NEAR(t.x, 10.0, 1e-9); // within 2 m: stand at the target
}

TEST(PtAct, GatherDrops) {
    EXPECT_EQ(PtAct_GatherDrops(true, false, "oak_log"), (std::vector<std::string>{ "oak_log", "rubber" }));
    EXPECT_EQ(PtAct_GatherDrops(false, true, ""), (std::vector<std::string>{ "stone" }));
    EXPECT_EQ(PtAct_GatherDrops(false, false, ""), (std::vector<std::string>{ "fibre", "cactus" }));
}

TEST(PtAct, MineSearchHelpers) {
    EXPECT_EQ(PtAct_RingSamples(0.0f), 1);
    EXPECT_EQ(PtAct_RingSamples(4.0f), 64);
    const Vector3 up{ 0, 0, 1 };
    const Vector3 o = PtAct_Offset(up, 100.0f, 0.0f, 0.0f);
    EXPECT_NEAR(o.x, 0.0f, 1e-4);
    EXPECT_NEAR(o.z, 1.0f, 1e-4);
    EXPECT_NEAR(PtAct_Offset(up, 100.0f, 4.0f, 0.0f).y, 0.0f, 1e-4); // tangent stays horizontal
    EXPECT_EQ(PtAct_MineMaterials("any_stone"), (std::vector<int>{ 0, 9, 10, 11, 12, 13, 25 }));
    EXPECT_EQ(PtAct_MineMaterials("stone"), (std::vector<int>{ 0, 25 })); // (shale digs to stone, #3678)
    EXPECT_EQ(PtAct_MineMaterials("clay"), (std::vector<int>{ 8 }));
    EXPECT_EQ(PtAct_MineMaterials("coal"), (std::vector<int>{ 3 }));
    EXPECT_EQ(PtAct_MineMaterials("dirt"), (std::vector<int>{ 1, 6 }));
    EXPECT_TRUE(PtAct_MineMaterials("nonsense").empty());
}

TEST(PtAct, DirtShallowSearch) {
    EXPECT_TRUE(PtAct_ShallowSearch("dirt")); // topsoil is a surface skin: searched shallow
    EXPECT_TRUE(PtAct_ShallowSearch("clay"));
    EXPECT_FALSE(PtAct_ShallowSearch("stone"));
    EXPECT_FALSE(PtAct_ShallowSearch("sand"));
}

TEST(PtAct, GatherLost) {
    double t = 0;
    EXPECT_FALSE(PtAct_GatherLost(t, true, 0.0f, 0.5, 1.5));
    EXPECT_EQ(t, 0.0); // aiming: the target is still there
    EXPECT_FALSE(PtAct_GatherLost(t, false, 0.3f, 0.5, 1.5));
    EXPECT_EQ(t, 0.0); // being cut: not lost
    EXPECT_FALSE(PtAct_GatherLost(t, false, 0.0f, 1.0, 1.5));
    EXPECT_TRUE(PtAct_GatherLost(t, false, 0.0f, 0.5, 1.5));
    EXPECT_FALSE(PtAct_GatherLost(t, true, 0.0f, 0.1, 1.5));
    EXPECT_EQ(t, 0.0); // aiming again clears the lost time
}

TEST(PtAct, MergeDrops) {
    std::vector<std::string> d{ "birch_log", "rubber" }; std::vector<int> b{ 0, 0 };
    PtAct_MergeDrops(d, b, { "maple_log", "rubber" }, { 5, 9 });
    EXPECT_EQ(d, (std::vector<std::string>{ "birch_log", "rubber", "maple_log" }));
    EXPECT_EQ(b, (std::vector<int>{ 0, 0, 5 }));
    PtAct_MergeDrops(d, b, { "maple_log" }, { 7 });
    EXPECT_EQ(d.size(), 3u);
}

TEST(PtAct, AimHeight) {
    EXPECT_FLOAT_EQ(PtAct_AimHeight(true, 2.0f), 0.6f);
    EXPECT_FLOAT_EQ(PtAct_AimHeight(true, 10.0f), 1.2f);
    EXPECT_FLOAT_EQ(PtAct_AimHeight(false, 0.4f), 0.2f);
}

TEST(PtAct, HeadMaterial) {
    EXPECT_EQ(PtAct_HeadMaterial("stone_pick_head"), "stone");
    EXPECT_EQ(PtAct_HeadMaterial("bronze_pick_head"), "bronze");
    EXPECT_EQ(PtAct_HeadMaterial("flint"), "flint");
}

TEST(PtAct, CountCells) {
    std::vector<InvSlot> g(3);
    g[0].id = "oak_log"; g[0].centi = 300;
    g[1].id = "tool_pickaxe"; g[1].centi = 100; g[1].data = "";
    EXPECT_EQ(PtAct_CountCells(g, "tool_pickaxe", ""), 1);
    EXPECT_EQ(PtAct_CountCells(g, "oak_log", ""), 1);
    EXPECT_EQ(PtAct_CountCells(g, "stick", ""), 0);
}

TEST(PtAct, CraftedComposedCount) {
    // two composed tool_pickaxe cells: class id in cell.id, head data in cell.data
    std::vector<InvSlot> g(3);
    g[0].id = "tool_pickaxe"; g[0].centi = 100; g[0].data = "stone_pick_head";
    g[1].id = "tool_pickaxe"; g[1].centi = 100; g[1].data = "bronze_pick_head";
    EXPECT_EQ(PtAct_ItemCount(g, "tool_pickaxe"), 2);
}

TEST(PtAct, GotoUnknownTarget) {
    EXPECT_EQ(PtAct_GotoUnknown("lava"),
              "goto cannot travel to lava: valid targets are tree, bush, stone, home, machine, spot, water, clay");
}

TEST(PtAct, GotoStoneNoteDisambiguates) {
    EXPECT_NE(PtAct_GotoStoneNote("stone").find("loose stone"), std::string::npos);
    EXPECT_NE(PtAct_GotoStoneNote("stone").find("mine stone"), std::string::npos);
    EXPECT_EQ(PtAct_GotoStoneNote("tree"), "");
    EXPECT_EQ(PtAct_GotoStoneNote("clay"), "");
}

TEST(PtAct, GotoWaterLevelMoon) {
    // moon: waterElevation returns kNoWater
    PlanetField f(42u, 32000.0f, true);
    EXPECT_FLOAT_EQ(PtAct_WaterLevel(f, Vector3Normalize(Vector3{ 1.0f, 0.0f, 0.0f })), PlanetField::kNoWater);
}

TEST(PtAct, GotoAndGatherWithNoTrees) {
    Planetoid body("unit", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 42u, 60000.0f); // trees stays null
    ASSERT_TRUE(body.trees == nullptr);
    PtAct_SetHome(&body, -1, DVec3{ 0, 0, 0 });
    Scene& s = UnitTest::FieldOnlyScene();
    for (const char* target : { "tree", "bush", "stone" }) {
        PtAction act; std::string err;
        ASSERT_TRUE(PtParse_Action(std::string("goto ") + target, act, err));
        PtAct_Begin(act);
        PtResult out;
        ASSERT_TRUE(PtAct_Step(s, out));
        EXPECT_FALSE(out.ok);
        EXPECT_EQ(out.code, "none_near");
        EXPECT_EQ(out.text, std::string("no ") + target + " within 400 m");
    }
    for (const char* target : { "tree", "bush", "stone" }) {
        PtAction act; std::string err;
        ASSERT_TRUE(PtParse_Action(std::string("gather ") + target + " 3", act, err));
        PtAct_Begin(act);
        PtResult out;
        ASSERT_TRUE(PtAct_Step(s, out));
        EXPECT_FALSE(out.ok);
        EXPECT_EQ(out.code, "not_near");
        EXPECT_EQ(out.text, "nothing to gather within 4 m; goto first");
    }
    PtAct_SetHome(nullptr, -1, DVec3{ 0, 0, 0 }); // leave no dangling gBody
}

TEST(PtAct, AJoinedCraftAsksTheServerForThePartsThenTheTool) { // (#5589, #5624) a shape has no recipe line
    UnitTest::EnsureItemDB(); Composed_Load();
    const Inventory inv0 = inventory;
    const bool creative0 = terrainTool.creative;
    const auto craft0 = gCraftRequest;
    const auto assemble0 = gAssembleRequest;
    terrainTool.creative = false;
    inventory = Inventory{};
    inventory.add("stone_pick_head", 1); inventory.add("oak_planks", 2); inventory.add("fibre", 2);
    std::vector<std::string> asked;
    gCraftRequest = [&](int, const std::string& output, int, bool, bool) { asked.push_back(output); };
    gAssembleRequest = [&](const std::string& cls, const AssemblySlots& a) { asked.push_back(cls + " " + a.head + " " + a.handle + " " + a.binding); };
    PtAct_Begin({ "craft", "stone_pickaxe", "", 1 });
    PtResult out;
    EXPECT_FALSE(PtAct_Step(UnitTest::FieldOnlyScene(), out)) << out.code << " " << out.text; // sent: now it waits
    EXPECT_EQ(asked, (std::vector<std::string>{ "wood_handle", "fibre_binding", "tool_pickaxe stone_pick_head wood_handle fibre_binding" }));
    EXPECT_EQ(inventory.count("oak_planks"), 2) << "nothing is made here";
    gCraftRequest = craft0; gAssembleRequest = assemble0; inventory = inv0; terrainTool.creative = creative0;
}

TEST(PtAct, JoinedAssembleRefusedGainsNothing) { // (#6732) joined: a refused assemble gains nothing, so it is not ok
    UnitTest::EnsureItemDB(); Composed_Load();
    const Inventory inv0 = inventory;
    const bool creative0 = terrainTool.creative;
    const auto craft0 = gCraftRequest;
    const auto assemble0 = gAssembleRequest;
    const float fixed0 = gFixedFrameTime;
    terrainTool.creative = false;
    inventory = Inventory{};
    inventory.add("stone_pick_head", 1); inventory.add("oak_planks", 2); inventory.add("fibre", 2);
    gCraftRequest = [&](int, const std::string&, int, bool, bool) {}; // record only: the server never delivers
    gAssembleRequest = [&](const std::string&, const AssemblySlots&) {};
    PtAct_Begin({ "craft", "stone_pickaxe", "", 1 });
    PtResult out;
    EXPECT_FALSE(PtAct_Step(UnitTest::FieldOnlyScene(), out)) << out.code << " " << out.text;
    gFixedFrameTime = 1.0f;
    bool done = false;
    for (int i = 0; i < 200 && !done; ++i) done = PtAct_Step(UnitTest::FieldOnlyScene(), out);
    gFixedFrameTime = fixed0;
    EXPECT_TRUE(done);
    EXPECT_FALSE(out.ok);
    EXPECT_EQ(out.code, "server_refused");
    EXPECT_EQ(out.gained, 0);
    EXPECT_EQ(PtAct_CountCells(inventory.grid(), "tool_pickaxe", "stone"), 0);
    gCraftRequest = craft0; gAssembleRequest = assemble0; inventory = inv0; terrainTool.creative = creative0;
}

#endif
