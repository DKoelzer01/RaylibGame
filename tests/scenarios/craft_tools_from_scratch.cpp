// craft/tools-from-scratch (#1723): a new survival player, holding only gathered materials (and, for the metal tools, the
// head made at the anvil), makes a stone pickaxe, axe and sword, then a bronze pickaxe and an iron axe. No handle or binding
// is given. Each tool goes the Crafting screen's way: the shape's cell (drawn when one of its recipes is known) opens the
// assembly window, whose part buttons craft a missing part and put it in its slot, then Assemble.
#include "scenario.h"
#include "assemblywin.h"
#include "composed.h"
#include "gameui.h"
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
bool CellShown(const std::string& cls) {
    for (const Recipe& r : itemDB.recipes())
        if (r.output == cls && RecipeBook_Known(r)) return true;
    return false;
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
void Make(ScenarioCtx& c, const std::string& cls, const std::string& material, const std::string& head, bool binding) {
    if (!c.check("the Crafting screen shows a cell for " + cls, CellShown(cls))) return;
    AssemblyWin w;
    w.cls = cls;
    if (!Press(c, w, AssemblyPartSlot::Head, head)) return;
    if (!Press(c, w, AssemblyPartSlot::Handle, "wood_handle")) return;
    if (binding && !Press(c, w, AssemblyPartSlot::Binding, "fibre_binding")) return;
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
        inventory.add("stone", 12);
        inventory.add("oak_log", 3);
        inventory.add("fibre", 8);
        Hand(c, "oak_planks", 3);
        Hand(c, "stone_pick_head");
        Hand(c, "stone_axe_head");
        Hand(c, "stone_blade"); // one blade: the sword takes two, the second comes out of the next stone
        Hand(c, "stone_blade");
        return true;
    });
    s.step("stone pickaxe, axe and sword", 10.0, [](ScenarioCtx& c) {
        if (c.t < 0.5) return false;
        Make(c, "tool_pickaxe", "stone", "stone_pick_head", true);
        Make(c, "tool_axe", "stone", "stone_axe_head", true);
        Make(c, "weapon_sword", "stone", "stone_blade", false);
        return true;
    });
    s.step("a bronze pickaxe and an iron axe", 10.0, [](ScenarioCtx& c) {
        if (c.t < 0.5) return false;
        inventory.add("bronze_pick_head", 1); // cast and finished at the kiln and anvil
        inventory.add("iron_axe_head", 1);    // forged at the anvil
        // A slot's button only fills while one is held, so a second handle comes from the recipe list.
        Hand(c, "wood_handle", 2);
        Make(c, "tool_pickaxe", "bronze", "bronze_pick_head", false);
        Make(c, "tool_axe", "iron", "iron_axe_head", false);
        GameUI_ToggleInventory();
        return true;
    });
}
