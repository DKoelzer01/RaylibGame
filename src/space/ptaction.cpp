#include "ptaction.h"
#include "craftplan.h"
#include "recipebook.h"
#include "inventory.h"
#include "survival.h"
#include "terraintool.h"
#include "factory.h"
#include "world.h"
#include "scenario.h"
#include "playerinput.h"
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

} // namespace

const std::vector<std::string>& PtAct_Handbook() {
    return handbook;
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

#endif
