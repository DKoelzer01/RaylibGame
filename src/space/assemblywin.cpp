#include "assemblywin.h"
#include "inventory.h"
#include "recipebook.h"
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
#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"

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

#endif
