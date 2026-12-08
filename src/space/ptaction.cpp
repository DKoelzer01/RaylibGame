#include "ptaction.h"
#include "craftplan.h"
#include "recipebook.h"
#include "inventory.h"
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
#include <sstream>
#include <string>
#include <vector>
#include <map>

namespace {

struct ComposedRow {
    const char* task;
    const char* cls;
    const char* head;
};

static const ComposedRow composedTable[] = {
    {"stone_pickaxe", "tool_pickaxe", "stone_pick_head"},
    {"bronze_pickaxe", "tool_pickaxe", "bronze_pick_head"}
};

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

} // namespace

bool PtAct_OutChanged(const std::vector<std::pair<std::string, int>>& before, const std::vector<std::pair<std::string, int>>& now) { return before != now; }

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
    for (const auto& row : composedTable) {
        if (task == row.task) {
            cls = row.cls;
            head = row.head;
            return true;
        }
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

std::string PtAct_RecipeText(const Recipe& r) {
    std::string result = r.output + " = ";
    for (size_t i = 0; i < r.inputs.size(); ++i) {
        if (i > 0) result += ", ";
        result += r.inputs[i].first + " x" + std::to_string(r.inputs[i].second);
    }
    return result;
}

void PtAct_Begin(const PtAction& act) {
    gAct = act;
    gStarted = gDone = false;
    gWaitLeft = gElapsed = 0;
    gPlaceFrames = 0;
    gInsWait = 0; gTakeWait = 0;
    gUseStarted = false; gUseWait = 0; gUseElapsed = 0; gWaitStarted = false; gWaitSawWorking = false; gWaitTotal = 0; gWaitElapsed = 0; gWaitPart = -1; gWaitOut.clear();
}

bool PtAct_Step(Scene& s, PtResult& out) {
    // If already done, return true immediately
    if (gDone) return true;

    // First call: start the craft
    if (!gStarted && gAct.verb == "craft") {
        gStarted = true;
        gBefore = inventory.count(gAct.a);

        // Find the recipe index for the craft
        const auto& recipes = itemDB.recipes();
        int idx = -1;

        // First try exact match on act.a
        for (int i = 0; i < (int)recipes.size(); ++i) {
            if (recipes[i].output == gAct.a) {
                idx = i;
                break;
            }
        }

        // If no match, try composed lookup
        if (idx < 0) {
            std::string cls, head;
            if (PtAct_ComposedLookup(gAct.a, cls, head)) {
                for (int i = 0; i < (int)recipes.size(); ++i) {
                    if (recipes[i].output == cls) {
                        idx = i;
                        break;
                    }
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
        if (!RecipeBook_Known(r)) {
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

        // Build machineMade set from Factory::RecipeList()
        std::set<std::string> machineMade;
        auto recipeList = Factory::RecipeList();
        for (const auto& info : recipeList) {
            for (const auto& [id, count] : info.out) {
                machineMade.insert(id);
            }
        }

        // Build the craft plan
        auto knownLambda = [&](int k) { return RecipeBook_Known(recipes[k]); };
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
            if (!Crafting_Request(step.recipe, step.times)) {
                out.ok = false;
                out.code = "inventory_full";
                gDone = true;
                return true;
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
            if (PtAct_ComposedLookup(gAct.a, cls, head)) want = cls;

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
            const auto& recipes = itemDB.recipes();
            int idx = -1;
            for (int i = 0; i < (int)recipes.size(); ++i) {
                if (recipes[i].output == gAct.b) {
                    idx = i;
                    break;
                }
            }
            if (idx < 0) {
                out.code = "unknown";
            } else {
                const auto& r = recipes[idx];
                if (!RecipeBook_Known(r)) {
                    out.code = "not_known";
                } else {
                    out.ok = true;
                    out.text = PtAct_RecipeText(r);
                }
            }
        } else {
            out.code = "unknown";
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
            if (PtAct_OutChanged(gWaitOut, v.outSlots)) { out.gameSeconds = gWaitElapsed; gDone = true; gScenarioInput = false; gFakeHeld = 0; out.ok = true; out.text = "the output of " + gAct.a + " changed"; return true; }
            if (PtAct_WaitStop(gWaitSawWorking, v.status == MachineStatus::Working)) { out.gameSeconds = gWaitElapsed; gDone = true; gScenarioInput = false; gFakeHeld = 0; out.ok = true; out.text = gAct.a + " stopped working"; return true; }
        }
        if (gWaitElapsed >= gWaitTotal) { out.gameSeconds = gWaitElapsed; gDone = true; gScenarioInput = false; gFakeHeld = 0; out.ok = true; out.text = "waited " + std::to_string(gAct.n) + " s"; return true; }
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
        out.ok = true;
        out.gained = inventory.count(gAct.a) - gBefore;
        out.text = "crafted " + gAct.a + " x" + std::to_string(out.gained);
        gScenarioInput = false;
        gFakeHeld = 0;
        return true;
    }

    return false;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(PtAct, ComposedTable) {
    std::string cls, head;
    EXPECT_TRUE(PtAct_ComposedLookup("stone_pickaxe", cls, head));
    EXPECT_EQ(cls, "tool_pickaxe");
    EXPECT_EQ(head, "stone_pick_head");
    
    EXPECT_TRUE(PtAct_ComposedLookup("bronze_pickaxe", cls, head));
    EXPECT_EQ(cls, "tool_pickaxe");
    EXPECT_EQ(head, "bronze_pick_head");
    
    EXPECT_FALSE(PtAct_ComposedLookup("dirt", cls, head));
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

TEST(PtAct, WaitStop) {
    bool saw = false;
    EXPECT_FALSE(PtAct_WaitStop(saw, false)); // not started yet: keep waiting
    EXPECT_FALSE(PtAct_WaitStop(saw, true));
    EXPECT_TRUE(saw);
    EXPECT_FALSE(PtAct_WaitStop(saw, true));
    EXPECT_TRUE(PtAct_WaitStop(saw, false)); // it stopped
}

#endif
