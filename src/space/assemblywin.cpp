#include "assemblywin.h"
#include "imgui.h"
#include "inventory.h"
#include "recipebook.h"
#include "terraintool.h"
#include <algorithm>
#include <cfloat>
#include <cctype>
#include <cstdlib>
#include <fstream>
#include <string>
#include <unordered_map>
#include <vector>

namespace {

std::string Trim(const std::string& s) {
    size_t a = 0, b = s.size();
    while (a < b && isspace((unsigned char)s[a])) ++a;
    while (b > a && isspace((unsigned char)s[b - 1])) --b;
    return s.substr(a, b - a);
}

struct WinSlotDef {
    std::string headPart;
    int headCount = 0, handleCount = 0, bindingCount = 0;
};

std::unordered_map<std::string, WinSlotDef> gSlots;
std::vector<std::string> gClassOrder;
bool gSlotsLoaded = false;

void WinSlots() {
    if (gSlotsLoaded) return;
    gSlotsLoaded = true;
    std::ifstream f("resources/data/assembly_slots.txt");
    if (!f) return;
    std::string line;
    while (std::getline(f, line)) {
        size_t hash = line.find('#');
        if (hash != std::string::npos) line = line.substr(0, hash);
        std::vector<std::string> p;
        std::string cur;
        for (char ch : line) {
            if (ch == '|') {
                p.push_back(Trim(cur));
                cur.clear();
            } else {
                cur += ch;
            }
        }
        p.push_back(Trim(cur));
        if (p.size() < 5) continue;
        if (!gSlots.count(p[0])) gClassOrder.push_back(p[0]);
        gSlots[p[0]] = WinSlotDef{ p[1], atoi(p[2].c_str()), atoi(p[3].c_str()), atoi(p[4].c_str()) };
    }
}

const WinSlotDef* SlotDefOf(const std::string& cls) {
    WinSlots();
    auto it = gSlots.find(cls);
    return it == gSlots.end() ? nullptr : &it->second;
}

bool IsPartId(const std::string& id, const std::string& part) {
    if (id.size() <= part.size() + 1) return false;
    if (id.compare(id.size() - part.size(), part.size(), part) != 0) return false;
    if (id[id.size() - part.size() - 1] != '_') return false;
    const std::string prefix = id.substr(0, id.size() - part.size() - 1);
    if (prefix.empty()) return false;
    return Composed_Material(prefix) != nullptr;
}

int FindCell(Inventory& inv, const std::string& id) {
    for (int k = 0; k < Inventory::kSlots; ++k) {
        if (!inv.grid()[k].empty() && inv.grid()[k].id == id) return k;
    }
    return -1;
}

} // namespace

bool AssemblyWin_SlotDef(const std::string& cls, std::string& headPart, int& headCount, int& handleCount, int& bindingCount) {
    const WinSlotDef* def = SlotDefOf(cls);
    if (!def) return false;
    headPart = def->headPart;
    headCount = def->headCount;
    handleCount = def->handleCount;
    bindingCount = def->bindingCount;
    return true;
}

const std::vector<std::string>& AssemblyWin_Classes() {
    WinSlots();
    return gClassOrder;
}

bool AssemblyWin_Known(const std::string& cls) {
    const WinSlotDef* def = SlotDefOf(cls);
    if (!def || !itemDB.find(cls)) return false;
    if (terrainTool.creative) return true;
    bool had = false;
    for (const std::string& m : Composed_MaterialIds()) {
        const std::string id = m + "_" + def->headPart;
        had = had || (itemDB.find(id) && (RecipeBook_Discovered(id) || inventory.held(id) > 0));
    }
    Recipe probe;
    probe.output = cls;
    return had && RecipeBook_Unlocked(probe);
}

Recipe AssemblyWin_ShapeRecipe(const std::string& cls, const std::string& material) {
    Recipe r;
    r.output = cls;
    if (const WinSlotDef* def = SlotDefOf(cls)) {
        r.inputs.push_back({ material + "_" + def->headPart, def->headCount });
        r.inputs.push_back({ "wood_handle", def->handleCount });
        if (def->bindingCount > 0) r.inputs.push_back({ "fibre_binding", def->bindingCount });
    }
    return r;
}

bool AssemblyWin_Takes(const std::string& cls, const std::string& itemId) {
    const WinSlotDef* def = SlotDefOf(cls);
    if (!def) return false;
    return Composed_IsHeadPartOf(cls, itemId) || (def->handleCount > 0 && IsPartId(itemId, "handle"))
        || (def->bindingCount > 0 && IsPartId(itemId, "binding"));
}

std::string AssemblyWin_HeldHead(const std::string& cls, const Inventory& inv) {
    const WinSlotDef* def = SlotDefOf(cls);
    if (!def) return "";
    for (const std::string& m : Composed_MaterialIds())
        if (inv.held(m + "_" + def->headPart) >= def->headCount) return m;
    return "";
}

bool AssemblyWin_CanMake(const std::string& cls, const Inventory& inv) {
    const WinSlotDef* def = SlotDefOf(cls);
    if (!def || AssemblyWin_HeldHead(cls, inv).empty()) return false;
    const int need = def->handleCount - inv.held("wood_handle");
    if (need <= 0) return true;
    const int r = AssemblyWin_PartRecipe("wood_handle");
    if (r < 0) return false;
    Recipe batches = itemDB.recipes()[r];
    const int n = (need + batches.outputCount - 1) / batches.outputCount; // a spear's 3 handles are two crafts of 2
    for (auto& in : batches.inputs) in.second *= n;
    batches.outputCount *= n;
    return inv.canCraft(batches);
}

std::vector<AssemblyPartOption> AssemblyWin_Options(const std::string& cls, AssemblyPartSlot slot, Inventory& inv) {
    std::vector<AssemblyPartOption> options;
    const WinSlotDef* def = SlotDefOf(cls);
    if (!def) return options;
    
    std::vector<std::string> materialIds = Composed_MaterialIds();
    
    std::string partSuffix;
    if (slot == AssemblyPartSlot::Head) {
        partSuffix = def->headPart;
    } else if (slot == AssemblyPartSlot::Handle) {
        partSuffix = "handle";
    } else if (slot == AssemblyPartSlot::Binding) {
        if (def->bindingCount <= 0) return options;
        partSuffix = "binding";
    }
    
    for (const std::string& m : materialIds) {
        std::string id = m + "_" + partSuffix;
        if (itemDB.find(id) == nullptr) continue;
        
        AssemblyPartOption opt;
        opt.id = id;
        opt.held = inv.held(id);
        
        const auto& recipes = itemDB.recipes();
        const Recipe* recipe = nullptr;
        for (const auto& r : recipes) {
            if (r.output == id) {
                recipe = &r;
                break;
            }
        }
        
        if (opt.held > 0) {
            opt.missing.clear();
        } else {
            if (!recipe) {
                opt.missing.push_back("no recipe");
            } else {
                for (const auto& input : recipe->inputs) {
                    const std::string& want = input.first;
                    int n = input.second;
                    int64_t have = 0;
                    for (int k = 0; k < Inventory::kSlots; ++k) {
                        const InvSlot& cell = inv.grid()[k];
                        if (!cell.empty() && !cell.hasData() && ItemMatches(want, cell.id)) {
                            have += cell.centi;
                        }
                    }
                    if (have < static_cast<int64_t>(n) * 100) {
                        int more = static_cast<int>((static_cast<int64_t>(n) * 100 - have + 99) / 100);
                        opt.missing.push_back(std::to_string(more) + " more " + want);
                    }
                }
            }
        }
        
        opt.craftable = recipe && inv.canCraft(*recipe);
        
        options.push_back(opt);
    }
    
    return options;
}

bool AssemblyWin_FillFromPart(AssemblyWin& w, AssemblyPartSlot slot, const std::string& partId, Inventory& inv) {
    if (slot == AssemblyPartSlot::Head) {
        if (!Composed_IsHeadPartOf(w.cls, partId)) return false;
    } else if (slot == AssemblyPartSlot::Handle) {
        if (!IsPartId(partId, "handle")) return false;
    } else if (slot == AssemblyPartSlot::Binding) {
        const WinSlotDef* def = SlotDefOf(w.cls);
        if (!def || def->bindingCount <= 0) return false;
        if (!IsPartId(partId, "binding")) return false;
    }
    
    if (FindCell(inv, partId) < 0) return false;
    
    if (slot == AssemblyPartSlot::Head) {
        w.slots.head = partId;
    } else if (slot == AssemblyPartSlot::Handle) {
        w.slots.handle = partId;
    } else if (slot == AssemblyPartSlot::Binding) {
        w.slots.binding = partId;
    }
    
    return true;
}

int AssemblyWin_PartRecipe(const std::string& partId) {
    const auto& recipes = itemDB.recipes();
    for (int i = 0; i < static_cast<int>(recipes.size()); ++i) {
        if (recipes[i].output == partId) return i;
    }
    return -1;
}

bool AssemblyWin_SubCraft(const std::string& partId) {
    int i = AssemblyWin_PartRecipe(partId);
    return i >= 0 && Crafting_Request(i, 1);
}

bool AssemblyWin_Assemble(AssemblyWin& w, Inventory& inv, InvSlot& out, AssemblyWhy* why) {
    // (#5530) The slots outlive a change of class (another cell, "same again"), and a class without a binding slot
    // shows no row to clear one with: drop it here.
    const WinSlotDef* def = SlotDefOf(w.cls);
    if (def && def->bindingCount <= 0) w.slots.binding.clear();
    if (gAssembleRequest) { // (#5589) a trial on a copy says why not at once; the server decides
        PackTable scratch;
        Inventory trial = inv.trial(scratch); trial.journal = false; trial.onAdded = nullptr;
        if (!Composed_Assemble(w.cls, w.slots, trial, out, why)) return false;
        gAssembleRequest(w.cls, w.slots);
    } else if (!Composed_Assemble(w.cls, w.slots, inv, out, why)) return false;
    w.last = w.slots;
    w.hasLast = true;
    return true;
}

bool AssemblyWin_SameAgain(AssemblyWin& w) {
    if (!w.hasLast) return false;
    w.slots = w.last;
    return true;
}

std::string AssemblyWin_WhyText(AssemblyWhy why) {
    switch (why) {
        case AssemblyWhy::Ok:        return "Assembled";
        case AssemblyWhy::NoHead:    return "No head part in the slot";
        case AssemblyWhy::WrongPart: return "Wrong part for this class";
        case AssemblyWhy::NotEnough: return "Not enough parts held";
        case AssemblyWhy::NoRoom:    return "No room for the finished tool";
    }
    return "";
}

static std::string note;

void AssemblyWin_Draw(AssemblyWin& w) {
    const ImGuiWindowFlags flags = ImGuiWindowFlags_NoCollapse | ImGuiWindowFlags_NoSavedSettings | ImGuiWindowFlags_AlwaysAutoResize;
    if (!ImGui::Begin("Assemble", nullptr, flags)) {
        ImGui::End();
        return;
    }

    std::string headPart;
    int headCount = 0, handleCount = 0, bindingCount = 0;
    if (w.cls.empty() || !AssemblyWin_SlotDef(w.cls, headPart, headCount, handleCount, bindingCount)) {
        ImGui::TextUnformatted(w.cls.empty() ? "No class chosen" : "Unknown class");
        ImGui::End();
        return;
    }

    AssemblyPartSlot kind[3] = { AssemblyPartSlot::Head, AssemblyPartSlot::Handle, AssemblyPartSlot::Binding };
    const char* name[3] = { "Head", "Handle", "Binding" };
    int counts[3] = { headCount, handleCount, bindingCount };

    // (#5530) The part rows scroll in their own child, as tall as they are up to what the screen leaves beside the title
    // bar and the footer (Same again, Assemble, the note), so Assemble is on screen at any interface size.
    const ImGuiStyle& st = ImGui::GetStyle();
    const float footer = 2.0f * ImGui::GetFrameHeightWithSpacing() + ImGui::GetTextLineHeightWithSpacing();
    const float chrome = ImGui::GetFrameHeight() + 2.0f * st.WindowPadding.y + st.ItemSpacing.y;
    const float room = std::max(3.0f * ImGui::GetFrameHeightWithSpacing(), ImGui::GetIO().DisplaySize.y - 16.0f - chrome - footer);
    ImGui::SetNextWindowSizeConstraints(ImVec2(0.0f, 0.0f), ImVec2(FLT_MAX, room));
    ImGui::BeginChild("parts", ImVec2(0.0f, 0.0f), ImGuiChildFlags_AutoResizeX | ImGuiChildFlags_AutoResizeY);
    for (int s = 0; s < 3; ++s) {
        if (kind[s] == AssemblyPartSlot::Binding && bindingCount <= 0) continue;

        std::string cur = (s == 0) ? w.slots.head : (s == 1) ? w.slots.handle : w.slots.binding;
        ImGui::Text("%s x%d: %s", name[s], counts[s], cur.empty() ? "(empty)" : cur.c_str());

        auto options = AssemblyWin_Options(w.cls, kind[s], inventory);
        for (const auto& o : options) {
            std::string label = o.held > 0 ? o.id + " (" + std::to_string(o.held) + ")" : o.id;
            bool usable = o.held > 0 || o.craftable;
            if (!usable) ImGui::BeginDisabled();
            if (ImGui::Button(label.c_str())) {
                if (o.held < counts[s] && o.craftable) { // short: craft one more (a spear's third handle)
                    if (!AssemblyWin_SubCraft(o.id)) note = "Crafting failed";
                    else AssemblyWin_FillFromPart(w, kind[s], o.id, inventory);
                } else {
                    AssemblyWin_FillFromPart(w, kind[s], o.id, inventory);
                }
            }
            if (!usable) ImGui::EndDisabled();
            if (!usable && !o.missing.empty() && ImGui::IsItemHovered()) {
                std::string tip;
                for (size_t i = 0; i < o.missing.size(); ++i) {
                    if (i > 0) tip += "\n";
                    tip += o.missing[i];
                }
                ImGui::SetTooltip("%s", tip.c_str());
            }
        }
    }

    ImGui::EndChild();

    if (!w.hasLast) ImGui::BeginDisabled();
    if (ImGui::Button("Same again")) AssemblyWin_SameAgain(w);
    if (!w.hasLast) ImGui::EndDisabled();

    if (ImGui::Button("Assemble")) {
        InvSlot out;
        AssemblyWhy why = AssemblyWhy::Ok;
        if (AssemblyWin_Assemble(w, inventory, out, &why)) note.clear();
        else note = AssemblyWin_WhyText(why);
    }

    if (!note.empty()) ImGui::TextUnformatted(note.c_str());
    ImGui::End();
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"
#include "itemdata.h"

TEST(AssemblyWin, OptionsGreyWithWhatIsMissing) { // greyed options list what is missing; held beats craftable
    UnitTest::EnsureItemDB(); Composed_Load();
    Inventory inv;
    inv.add("stone", 2); // a stone pick head needs 4 any_stone
    auto find = [&](const std::vector<AssemblyPartOption>& v, const std::string& id) {
        for (const auto& o : v) if (o.id == id) return o;
        return AssemblyPartOption{};
    };
    auto o = find(AssemblyWin_Options("tool_pickaxe", AssemblyPartSlot::Head, inv), "stone_pick_head");
    EXPECT_EQ(o.held, 0);
    EXPECT_FALSE(o.craftable);
    ASSERT_EQ(o.missing.size(), 1u);
    EXPECT_EQ(o.missing[0], "2 more any_stone");
    inv.add("stone", 2);
    o = find(AssemblyWin_Options("tool_pickaxe", AssemblyPartSlot::Head, inv), "stone_pick_head");
    EXPECT_TRUE(o.craftable);
    EXPECT_TRUE(o.missing.empty());
    inv.add("stone_pick_head", 1);
    o = find(AssemblyWin_Options("tool_pickaxe", AssemblyPartSlot::Head, inv), "stone_pick_head");
    EXPECT_EQ(o.held, 1);
    EXPECT_TRUE(o.missing.empty());
}

TEST(AssemblyWin, FillFromPartValidatesTheSlot) { // only the class's held part fills a slot
    UnitTest::EnsureItemDB(); Composed_Load();
    Inventory inv;
    inv.add("bronze_pick_head", 1); inv.add("oak_planks", 2); inv.add("wood_handle", 1); inv.add("leather_binding", 1);
    AssemblyWin w; w.cls = "tool_pickaxe";
    EXPECT_TRUE(AssemblyWin_FillFromPart(w, AssemblyPartSlot::Head, "bronze_pick_head", inv));
    EXPECT_EQ(w.slots.head, "bronze_pick_head");
    EXPECT_FALSE(AssemblyWin_FillFromPart(w, AssemblyPartSlot::Head, "oak_planks", inv)); // not a pick head
    EXPECT_EQ(w.slots.head, "bronze_pick_head"); // a rejected fill changes nothing
    EXPECT_TRUE(AssemblyWin_FillFromPart(w, AssemblyPartSlot::Handle, "wood_handle", inv));
    EXPECT_TRUE(AssemblyWin_FillFromPart(w, AssemblyPartSlot::Binding, "leather_binding", inv));
    EXPECT_FALSE(AssemblyWin_FillFromPart(w, AssemblyPartSlot::Binding, "wood_handle", inv));
    EXPECT_FALSE(AssemblyWin_FillFromPart(w, AssemblyPartSlot::Head, "steel_blade", inv)); // not held
    w.cls = "weapon_sword";
    EXPECT_FALSE(AssemblyWin_FillFromPart(w, AssemblyPartSlot::Binding, "leather_binding", inv)); // no binding slot
}

TEST(AssemblyWin, AssembleThroughTheWindow) { // the window assembles through Composed_Assemble and remembers the slots
    UnitTest::EnsureItemDB(); Composed_Load();
    Inventory inv;
    inv.add("bronze_pick_head", 1); inv.add("wood_handle", 2); inv.add("leather_binding", 2);
    AssemblyWin w; w.cls = "tool_pickaxe";
    ASSERT_TRUE(AssemblyWin_FillFromPart(w, AssemblyPartSlot::Head, "bronze_pick_head", inv));
    ASSERT_TRUE(AssemblyWin_FillFromPart(w, AssemblyPartSlot::Handle, "wood_handle", inv));
    ASSERT_TRUE(AssemblyWin_FillFromPart(w, AssemblyPartSlot::Binding, "leather_binding", inv));
    InvSlot out; AssemblyWhy why = AssemblyWhy::NoRoom;
    EXPECT_TRUE(AssemblyWin_Assemble(w, inv, out, &why));
    EXPECT_EQ(why, AssemblyWhy::Ok);
    EXPECT_EQ(out.id, "tool_pickaxe");
    EXPECT_TRUE(w.hasLast);
    EXPECT_EQ(w.last.head, "bronze_pick_head"); // same again restores all three slots (next test)
    EXPECT_FALSE(AssemblyWin_Assemble(w, inv, out, &why)); // the parts were consumed
    EXPECT_EQ(why, AssemblyWhy::NotEnough);
}

TEST(AssemblyWin, JoinedAssembleAsksTheServer) { // (#5589) the local inventory is untouched; a missing part asks nothing
    UnitTest::EnsureItemDB(); Composed_Load();
    Inventory inv;
    inv.add("bronze_pick_head", 1); inv.add("wood_handle", 2); inv.add("leather_binding", 2);
    AssemblyWin w; w.cls = "tool_pickaxe";
    w.slots = AssemblySlots{ "bronze_pick_head", "wood_handle", "leather_binding" };
    int asked = 0;
    auto saved = gAssembleRequest;
    gAssembleRequest = [&](const std::string& cls, const AssemblySlots& s) { ++asked; EXPECT_EQ(cls, "tool_pickaxe"); EXPECT_EQ(s.head, "bronze_pick_head"); };
    InvSlot out; AssemblyWhy why = AssemblyWhy::Ok;
    EXPECT_TRUE(AssemblyWin_Assemble(w, inv, out, &why));
    EXPECT_EQ(asked, 1);
    EXPECT_EQ(inv.count("bronze_pick_head"), 1);
    EXPECT_EQ(inv.countInstances("tool_pickaxe"), 0);
    inv.remove("wood_handle", 2);
    EXPECT_FALSE(AssemblyWin_Assemble(w, inv, out, &why));
    EXPECT_EQ(why, AssemblyWhy::NotEnough);
    EXPECT_EQ(asked, 1);
    inv.add("steel_blade", 2); inv.add("wood_handle", 2);
    w.cls = "weapon_sword"; // (#5530) the request carries no binding left over from another class
    w.slots = AssemblySlots{ "steel_blade", "wood_handle", "leather_binding" };
    gAssembleRequest = [&](const std::string&, const AssemblySlots& s) { ++asked; EXPECT_EQ(s.binding, ""); };
    EXPECT_TRUE(AssemblyWin_Assemble(w, inv, out, &why)) << AssemblyWin_WhyText(why);
    EXPECT_EQ(asked, 2);
    gAssembleRequest = saved;
}

TEST(AssemblyWin, ForgedHeadQualityAndSameAgain) { // a forged head's q carries through; same again restores the slots
    UnitTest::EnsureItemDB(); Composed_Load();
    Inventory inv;
    inv.addInstance("steel_blade", ItemData::SetInt(std::string(), "q", 120)); // forged head, taken first
    inv.add("steel_blade", 1); // a plain head counts 100
    inv.add("wood_handle", 1);
    AssemblyWin w; w.cls = "weapon_sword";
    ASSERT_TRUE(AssemblyWin_FillFromPart(w, AssemblyPartSlot::Head, "steel_blade", inv));
    ASSERT_TRUE(AssemblyWin_FillFromPart(w, AssemblyPartSlot::Handle, "wood_handle", inv));
    InvSlot out; AssemblyWhy why = AssemblyWhy::Ok;
    ASSERT_TRUE(AssemblyWin_Assemble(w, inv, out, &why)); // 2 blades, 1 handle, no binding slot
    EXPECT_EQ(ItemData::GetInt(out.data, "q", 0), 110); // (120 + 100) / 2
    w.slots = AssemblySlots{}; // cleared: "same again" restores the last assembly
    EXPECT_TRUE(AssemblyWin_SameAgain(w));
    EXPECT_EQ(w.slots.head, "steel_blade");
    EXPECT_EQ(w.slots.handle, "wood_handle");
    EXPECT_EQ(w.slots.binding, "");
    AssemblyWin fresh;
    EXPECT_FALSE(AssemblyWin_SameAgain(fresh));
}

TEST(AssemblyWin, AShapeIsShownOnceOneOfItsHeadsIsHad) { // (#5530) the cell has no recipe line to hang on
    UnitTest::EnsureItemDB(); Composed_Load();
    const Inventory saved = inventory;
    const bool creative = terrainTool.creative;
    terrainTool.creative = false;
    inventory = Inventory{};
    EXPECT_EQ(AssemblyWin_Classes().size(), 10u);
    for (const std::string& cls : AssemblyWin_Classes()) EXPECT_FALSE(AssemblyWin_Known(cls)) << cls;
    inventory.noteObtained("stone_blade", 1.0); // had once, not held now
    EXPECT_TRUE(AssemblyWin_Known("weapon_sword"));
    EXPECT_FALSE(AssemblyWin_Known("tool_pickaxe"));
    EXPECT_FALSE(AssemblyWin_CanMake("weapon_sword", inventory));
    inventory.add("stone_blade", 2); inventory.add("oak_planks", 2);
    EXPECT_TRUE(AssemblyWin_CanMake("weapon_sword", inventory)) << "one click crafts the handle";
    EXPECT_TRUE(AssemblyWin_Takes("weapon_sword", "wood_handle"));
    EXPECT_FALSE(AssemblyWin_Takes("weapon_sword", "fibre_binding")) << "no binding slot";
    inventory = saved; terrainTool.creative = creative;
}

TEST(AssemblyWin, ASpearNeedsPlanksForTwoHandleCrafts) { // (#5530) 3 handles, a craft makes 2
    UnitTest::EnsureItemDB(); Composed_Load();
    Inventory inv;
    inv.add("stone_spearhead", 1); inv.add("oak_planks", 2);
    EXPECT_FALSE(AssemblyWin_CanMake("weapon_spear", inv)) << "one craft is 2 of the 3 handles";
    inv.add("oak_planks", 2);
    EXPECT_TRUE(AssemblyWin_CanMake("weapon_spear", inv));
    inv.removeAmount("oak_planks", 2); inv.add("wood_handle", 1);
    EXPECT_TRUE(AssemblyWin_CanMake("weapon_spear", inv)) << "1 held, one craft covers the other 2";
}

TEST(AssemblyWin, SwordAfterPickaxeDropsTheHiddenBinding) { // (#5530) one window: the pickaxe's binding must not block a class without one
    UnitTest::EnsureItemDB(); Composed_Load();
    Inventory inv;
    inv.add("stone_pick_head", 2); inv.add("steel_blade", 4); inv.add("wood_handle", 6); inv.add("fibre_binding", 6);
    AssemblyWin w;
    InvSlot out; AssemblyWhy why = AssemblyWhy::Ok;
    auto fill = [&](AssemblyPartSlot s, const char* id) { return AssemblyWin_FillFromPart(w, s, id, inv); };
    auto pickaxe = [&] {
        w.cls = "tool_pickaxe";
        ASSERT_TRUE(fill(AssemblyPartSlot::Head, "stone_pick_head"));
        ASSERT_TRUE(fill(AssemblyPartSlot::Handle, "wood_handle"));
        ASSERT_TRUE(fill(AssemblyPartSlot::Binding, "fibre_binding"));
        ASSERT_TRUE(AssemblyWin_Assemble(w, inv, out, &why));
    };
    pickaxe();
    w.cls = "weapon_sword"; // directly: another cell changes only the class
    ASSERT_TRUE(fill(AssemblyPartSlot::Head, "steel_blade"));
    ASSERT_TRUE(fill(AssemblyPartSlot::Handle, "wood_handle"));
    EXPECT_TRUE(AssemblyWin_Assemble(w, inv, out, &why)) << AssemblyWin_WhyText(why);
    EXPECT_EQ(inv.count("fibre_binding"), 4) << "the sword takes no binding";
    pickaxe();
    w.cls = "weapon_sword"; // through Same again: it brings the pickaxe's binding back
    ASSERT_TRUE(AssemblyWin_SameAgain(w));
    ASSERT_TRUE(fill(AssemblyPartSlot::Head, "steel_blade"));
    EXPECT_TRUE(AssemblyWin_Assemble(w, inv, out, &why)) << AssemblyWin_WhyText(why);
    EXPECT_EQ(inv.count("fibre_binding"), 2);
}

#endif
