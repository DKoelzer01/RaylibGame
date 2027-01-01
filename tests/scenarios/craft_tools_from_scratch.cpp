// craft/tools-from-scratch (#1723): a new survival player, holding only gathered materials (and, for the metal tools, the
// head made at the anvil), knaps every stone head and makes all ten stone tools and weapons, then a bronze pickaxe, an
// iron axe, a steel pickaxe and a steel sword. No handle or binding is given. Each tool goes the Crafting screen's way: the shape's cell (drawn once one of its head parts has been had; no recipe line) opens the
// assembly window, whose part buttons craft a missing part and put it in its slot, then Assemble.
#include "scenario.h"
#include "assemblywin.h"
#include "composed.h"
#include "gameui.h"
#include "helpmanual.h"
#include "ptaction.h"
#include "inventory.h"
#include "recipebook.h"
#include "terraintool.h"
#include <string>

namespace {
int RecipeFor(const std::string& out) {
    const auto& recipes = itemDB.recipes();
    for (int i = 0; i < (int)recipes.size(); ++i)
        if (recipes[i].output == out) return i;
    return -1;
}
bool Hand(ScenarioCtx& c, const std::string& out, int times = 1) { // the recipe page's "Craft 1"
    const int r = RecipeFor(out);
    return c.check("hand-crafts " + out, r >= 0 && RecipeBook_Known(itemDB.recipes()[r]) && Crafting_Request(r, times));
}
// One part button of the assembly window: greyed unless held or craftable; crafts it if none is held, then fills the slot.
bool Press(ScenarioCtx& c, AssemblyWin& w, AssemblyPartSlot slot, const std::string& part) {
    for (const AssemblyPartOption& o : AssemblyWin_Options(w.cls, slot, inventory)) {
        if (o.id != part) continue;
        if (!c.check("the button for " + part + " is usable", o.held > 0 || o.craftable)) return false;
        if (o.held == 0 && !c.check("sub-crafts " + part, AssemblyWin_SubCraft(part))) return false;
        return c.check(part + " goes into its slot", AssemblyWin_FillFromPart(w, slot, part, inventory));
    }
    return c.check("the window lists " + part, false);
}
// The player's handles and bindings: what the class still lacks comes from the recipe list first (a slot's button only
// fills while one is held, and Assemble needs the slot's full count).
bool HaftParts(ScenarioCtx& c, const std::string& part, int need) {
    while (inventory.count(part) > 0 && inventory.count(part) < need)
        if (!Hand(c, part)) return false;
    return true;
}
void Make(ScenarioCtx& c, const std::string& cls, const std::string& material, const std::string& head, bool binding) {
    if (!c.check("the Crafting screen shows a cell for " + cls, AssemblyWin_Known(cls))) return;
    std::string headPart;
    int heads = 0, handles = 0, bindings = 0;
    if (!c.check(cls + " has assembly slots", AssemblyWin_SlotDef(cls, headPart, heads, handles, bindings))) return;
    AssemblyWin w;
    w.cls = cls;
    if (!Press(c, w, AssemblyPartSlot::Head, head)) return;
    if (!HaftParts(c, "wood_handle", handles) || !Press(c, w, AssemblyPartSlot::Handle, "wood_handle")) return;
    if (binding && bindings > 0 &&
        (!HaftParts(c, "fibre_binding", bindings) || !Press(c, w, AssemblyPartSlot::Binding, "fibre_binding"))) return;
    InvSlot out;
    AssemblyWhy why = AssemblyWhy::NoRoom;
    const bool made = AssemblyWin_Assemble(w, inventory, out, &why);
    c.check(cls + " assembles", made, AssemblyWin_WhyText(why));
    c.check("a " + material + " " + cls + " is carried", inventory.findInstance(cls, Composed_MakeData(material)) >= 0);
}
}

SCENARIO("craft/tools-from-scratch") {
    s.tags = { "craft", "ui" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 60.0;
    s.step("new player, gathered materials only", 15.0, [](ScenarioCtx& c) {
        if (c.T < 0.5) return false;
        terrainTool.creative = false;
        inventory.clear();
        GameUI_ShowScreen(GameScreen::Crafting);
        inventory.add("stone", 40);
        inventory.add("oak_log", 8);
        inventory.add("fibre", 20);
        Hand(c, "oak_planks", 8);
        // Every stone head is knapped by hand. Six blades: one for the knife, two for the sword, three for the greatsword.
        for (const char* head : { "stone_pick_head", "stone_shovel_head", "stone_axe_head", "stone_hoe_head",
                                  "stone_hammer_head", "stone_spearhead", "stone_mace_head" })
            Hand(c, head);
        Hand(c, "stone_blade", 6);
        return true;
    });
    s.step("every stone tool and weapon", 10.0, [](ScenarioCtx& c) {
        if (c.t < 0.5) return false;
        Make(c, "tool_pickaxe", "stone", "stone_pick_head", true);
        Make(c, "tool_shovel", "stone", "stone_shovel_head", true);
        Make(c, "tool_axe", "stone", "stone_axe_head", true);
        Make(c, "tool_hoe", "stone", "stone_hoe_head", true);
        Make(c, "tool_hammer", "stone", "stone_hammer_head", true); // the anvil's first hammer
        Make(c, "weapon_knife", "stone", "stone_blade", false);
        Make(c, "weapon_sword", "stone", "stone_blade", false);
        Make(c, "weapon_greatsword", "stone", "stone_blade", false);
        Make(c, "weapon_spear", "stone", "stone_spearhead", false);
        Make(c, "weapon_mace", "stone", "stone_mace_head", false);
        return true;
    });
    s.step("bronze, iron and steel tools from their anvil heads", 10.0, [](ScenarioCtx& c) {
        if (c.t < 0.5) return false;
        inventory.add("bronze_pick_head", 1); // cast and finished at the kiln and anvil
        inventory.add("iron_axe_head", 1);    // forged at the anvil, as are the steel ones
        inventory.add("steel_pick_head", 1);
        inventory.add("steel_blade", 2);
        Make(c, "tool_pickaxe", "bronze", "bronze_pick_head", false);
        Make(c, "tool_axe", "iron", "iron_axe_head", false);
        Make(c, "tool_pickaxe", "steel", "steel_pick_head", false);
        Make(c, "weapon_sword", "steel", "steel_blade", false);
        GameUI_ToggleInventory();
        return true;
    });
    s.step("the playtest bot, the recipe text and the guide find a shape", 20.0, [](ScenarioCtx& c) {
        static bool begun = false;
        if (c.t < 0.5) { begun = false; return false; }
        if (!begun) {
            inventory.clear();
            inventory.add("stone", 8); inventory.add("oak_planks", 4); inventory.add("fibre", 4);
            inventory.noteObtained("stone_axe_head", 1.0); // knapped before: the axe's cell is shown
            PtAct_Begin({ "craft", "stone_axe", "", 1 }); // head, handles and binding planned, then assembled
            begun = true;
        }
        PtResult res;
        if (!PtAct_Step(c.world, res)) return false;
        c.check("the bot crafts a stone axe", res.ok && res.gained == 1, res.code + " " + res.text);
        c.check("the guide names the axe under its head", HelpManual_ItemText("stone_axe_head").find("Assembled into: tool_axe") != std::string::npos);
        c.check("the guide says how the axe is made", HelpManual_ItemText("tool_axe").find("Assembled on the Crafting screen") != std::string::npos);
        return true;
    });
}
