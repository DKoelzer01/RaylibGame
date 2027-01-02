#include "composed.h"
#include "forge.h"
#include "itemdata.h"
#include "inventory.h"
#include "utils/logger.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <unordered_map>
#include <vector>

namespace {
std::unordered_map<std::string, ComposedClass> gClasses;
std::unordered_map<std::string, PartMaterial> gMaterials;
std::unordered_map<std::string, GemDef> gGems;
bool gLoaded = false;

std::string Trim(const std::string& s) {
    size_t a = 0, b = s.size();
    while (a < b && isspace((unsigned char)s[a])) ++a;
    while (b > a && isspace((unsigned char)s[b - 1])) --b;
    return s.substr(a, b - a);
}
std::vector<std::string> Split(const std::string& s, char c) {
    std::vector<std::string> out; std::string cur;
    for (char ch : s) { if (ch == c) { out.push_back(Trim(cur)); cur.clear(); } else cur += ch; }
    out.push_back(Trim(cur));
    return out;
}
void EnsureLoaded() { if (!gLoaded) Composed_Load(); }

ToolType ToolTypeOf(const std::string& t) {
    if (t == "pickaxe") return ToolType::Pickaxe;
    if (t == "shovel") return ToolType::Shovel;
    if (t == "axe") return ToolType::Axe;
    if (t == "hoe") return ToolType::Hoe;
    return ToolType::Hands;
}
// The usual handle and binding for a head (what an old tool converts to): a wooden handle; fibre lashing up to iron,
// leather for bronze, an iron binding for steel and better.
std::string DefaultBinding(const std::string& head) {
    const PartMaterial* m = Composed_Material(head);
    if (head == "bronze") return "leather";
    if (m && m->tier >= 3) return "iron";
    return "fibre";
}
}

bool Composed_Load(const char* classesPath, const char* materialsPath, const char* gemsPath) {
    gLoaded = true;
    gClasses.clear(); gMaterials.clear(); gGems.clear();
    bool ok = true;
    {
        std::ifstream f(classesPath);
        if (!f) { LOG_ERROR("Composed", "%s: not found\n", classesPath); ok = false; }
        std::string line;
        while (std::getline(f, line)) {
            line = Trim(line);
            if (line.empty() || line[0] == '#') continue;
            const auto p = Split(line, '|');
            if (p.size() < 6) continue;
            gClasses[p[0]] = ComposedClass{ p[0], p[1], p[2], p[3], p[4], p[5] };
        }
    }
    {
        std::ifstream f(materialsPath);
        if (!f) { LOG_ERROR("Composed", "%s: not found\n", materialsPath); ok = false; }
        std::string line;
        while (std::getline(f, line)) {
            line = Trim(line);
            if (line.empty() || line[0] == '#') continue;
            const auto p = Split(line, '|');
            if (p.size() < 9) continue;
            PartMaterial m;
            m.id = p[0]; m.name = p[1];
            const auto rgb = Split(p[2], ',');
            if (rgb.size() == 3) { m.r = (unsigned char)atoi(rgb[0].c_str()); m.g = (unsigned char)atoi(rgb[1].c_str()); m.b = (unsigned char)atoi(rgb[2].c_str()); }
            m.tier = atoi(p[3].c_str());
            m.hardness = (float)atof(p[4].c_str()); m.toughness = (float)atof(p[5].c_str()); m.density = (float)atof(p[6].c_str());
            m.sockets = atoi(p[7].c_str()); m.factor = (float)atof(p[8].c_str());
            gMaterials[m.id] = m;
        }
    }
    {
        std::ifstream f(gemsPath);
        if (!f) { LOG_ERROR("Composed", "%s: not found\n", gemsPath); ok = false; }
        std::string line;
        while (std::getline(f, line)) {
            line = Trim(line);
            if (line.empty() || line[0] == '#') continue;
            const auto p = Split(line, '|');
            if (p.size() < 7) continue;
            GemDef d;
            d.id = p[0]; d.label = p[1]; d.status = p[2];
            d.durability = (float)atof(p[3].c_str()); d.damage = (float)atof(p[4].c_str()); d.poise = (float)atof(p[5].c_str());
            d.mineTier = atoi(p[6].c_str());
            gGems[d.id] = d;
        }
    }
    return ok && !gClasses.empty() && !gMaterials.empty() && !gGems.empty();
}

bool Composed_Is(const std::string& id) { EnsureLoaded(); return gClasses.count(id) > 0; }
const ComposedClass* Composed_Class(const std::string& id) { EnsureLoaded(); auto it = gClasses.find(id); return it == gClasses.end() ? nullptr : &it->second; }
const PartMaterial* Composed_Material(const std::string& id) { EnsureLoaded(); auto it = gMaterials.find(id); return it == gMaterials.end() ? nullptr : &it->second; }
std::vector<std::string> Composed_MaterialIds() {
    EnsureLoaded();
    std::vector<std::string> ids;
    for (const auto& kv : gMaterials) ids.push_back(kv.first);
    std::sort(ids.begin(), ids.end());
    return ids;
}
std::string Composed_HeadOf(const std::string& id, const std::string& data) {
    if (data.empty() || !Composed_Is(id)) return std::string();
    return ItemData::Get(data, "h");
}

std::string Composed_MakeData(const std::string& head, const std::string& handle, const std::string& binding, int qualityPct) {
    std::string d;
    d = ItemData::Set(d, "h", head);
    d = ItemData::Set(d, "g", handle.empty() ? std::string("wood") : handle);
    d = ItemData::Set(d, "b", binding.empty() ? DefaultBinding(head) : binding);
    if (qualityPct != 100) d = ItemData::SetInt(d, "q", qualityPct);
    return d;
}

int Composed_HammerTier(const std::string& id, const std::string& data) {
    if (id != "tool_hammer") return 0;
    const ComposedStats s = Composed_Stats(id, data);
    if (!s.valid || s.wear >= s.durability) return 0;
    return s.headTier;
}

std::string Composed_AddWear(const std::string& id, const std::string& data, int strokes, bool* broken) {
    if (broken) *broken = false;
    const ComposedStats s = Composed_Stats(id, data);
    if (!s.valid) return {};
    const int w = s.wear + std::max(0, strokes);
    if (broken) *broken = w >= s.durability;
    return ItemData::SetInt(data, "w", w);
}

AnvilStrike Composed_AnvilStrike(const std::string& heldId, const std::string& heldData, int metalTier) {
    const int t = Composed_HammerTier(heldId, heldData);
    if (t <= 0) return AnvilStrike::NoHammer;
    return t >= metalTier ? AnvilStrike::Ok : AnvilStrike::TooWeak;
}

const GemDef* Composed_Gem(const std::string& id) { EnsureLoaded(); auto it = gGems.find(id); return it == gGems.end() ? nullptr : &it->second; }
bool Composed_IsGem(const std::string& id) { return Composed_Gem(id) != nullptr; }

std::string Composed_SetGem(const std::string& cls, const std::string& data, const std::string& gem) {
    if (!Composed_IsGem(gem)) return {};
    const ComposedStats s = Composed_Stats(cls, data);
    if (!s.valid || (int)s.gems.size() >= s.sockets) return {};
    std::string j;
    for (const std::string& g : s.gems) j += (j.empty() ? "" : ",") + g; // (the gems it really holds: drops any junk in j=)
    j += (j.empty() ? "" : ",") + gem;
    return ItemData::Set(data, "j", j);
}

std::string Composed_GemText(const std::string& id) { // (#1219, combat doc: GUESS effects) the labels come from gems.txt (#2232)
    const GemDef* d = Composed_Gem(id);
    return d ? d->label : id;
}

namespace {
std::string HeadPartName(const ComposedClass& c) {
    std::string p = c.headPart;
    for (char& ch : p) if (ch == ' ') ch = '_';
    return p;
}
std::string MaterialOf(const std::string& id, const std::string& part) { // "<material>_<part>" with a known material
    if (id.size() <= part.size() + 1 || id.compare(id.size() - part.size(), part.size(), part) != 0 || id[id.size() - part.size() - 1] != '_') return {};
    const std::string m = id.substr(0, id.size() - part.size() - 1);
    return Composed_Material(m) ? m : std::string();
}
struct AssemblySlotDef { std::string headPart; int headCount = 0, handleCount = 0, bindingCount = 0; };
std::unordered_map<std::string, AssemblySlotDef> gSlots;
bool gSlotsLoaded = false;
void EnsureSlotsLoaded() { // (#1723) assembly_slots.txt: class | head part | head | handle | binding counts
    if (gSlotsLoaded) return;
    gSlotsLoaded = true;
    std::ifstream f("resources/data/assembly_slots.txt");
    if (!f) { LOG_ERROR("Composed", "assembly_slots.txt: not found\n"); return; }
    std::string line;
    while (std::getline(f, line)) {
        line = Trim(line); if (line.empty() || line[0] == '#') continue;
        const auto p = Split(line, '|'); if (p.size() < 5) continue;
        gSlots[p[0]] = AssemblySlotDef{ p[1], atoi(p[2].c_str()), atoi(p[3].c_str()), atoi(p[4].c_str()) };
    }
}
} // namespace

bool Composed_SlotCounts(const std::string& cls, int& head, int& handle, int& binding) {
    EnsureSlotsLoaded();
    const auto it = gSlots.find(cls);
    if (it == gSlots.end()) return false;
    head = it->second.headCount; handle = it->second.handleCount; binding = it->second.bindingCount;
    return true;
}

bool Composed_IsHeadPartOf(const std::string& cls, const std::string& itemId) {
    const ComposedClass* c = Composed_Class(cls);
    return c && !MaterialOf(itemId, HeadPartName(*c)).empty();
}

int Composed_PartQuality(const std::string& partData) {
    return std::clamp(ItemData::GetInt(partData, "q", 100), kComposedQualityMin, kComposedQualityMax);
}

std::string Composed_FromParts(const std::string& cls, const std::vector<std::string>& ingredients, int qualityPct) {
    const ComposedClass* c = Composed_Class(cls);
    if (!c) return {};
    if (c->role == "armour") { // (#1220) a piece of armour: its plate, lining and fittings, in the same three record slots
        std::string plate, lining, fittings;
        for (const std::string& id : ingredients) {
            std::string m;
            if (plate.empty() && !(m = MaterialOf(id, "plate")).empty()) plate = m;
            else if (lining.empty() && !(m = MaterialOf(id, "lining")).empty()) lining = m;
            else if (fittings.empty() && !(m = MaterialOf(id, "fittings")).empty()) fittings = m;
        }
        if (plate.empty()) return {}; // no plate: the recipe is wrong, the piece stays plain
        if (lining.empty()) lining = "fibre"; // the usual lining
        if (fittings.empty()) fittings = plate; // fittings of the plate's own metal
        return Composed_MakeData(plate, lining, fittings, qualityPct);
    }
    const std::string headPart = HeadPartName(*c);
    std::string head, handle, binding;
    auto materialOf = MaterialOf;
    for (const std::string& id : ingredients) {
        std::string m;
        if (head.empty() && !(m = materialOf(id, headPart)).empty()) head = m;
        else if (handle.empty() && !(m = materialOf(id, "handle")).empty()) handle = m;
        else if (binding.empty() && !(m = materialOf(id, "binding")).empty()) binding = m;
    }
    if (head.empty()) return {};
    return Composed_MakeData(head, handle, binding, qualityPct);
}

bool Composed_Assemble(const std::string& cls, const AssemblySlots& slots, Inventory& inv, InvSlot& out, AssemblyWhy* why) {
    auto fail = [&](AssemblyWhy w) { if (why) *why = w; return false; };
    const ComposedClass* c = Composed_Class(cls); // EnsureLoaded runs inside
    EnsureSlotsLoaded();
    const auto it = gSlots.find(cls);
    if (!c || it == gSlots.end() || c->role == "armour") return fail(AssemblyWhy::WrongPart);
    const AssemblySlotDef& d = it->second;
    if (!slots.mods.empty()) return fail(AssemblyWhy::WrongPart); // mods stay hidden until mods exist
    if (slots.head.empty()) return fail(AssemblyWhy::NoHead);
    const std::string head = MaterialOf(slots.head, HeadPartName(*c));
    if (head.empty()) return fail(AssemblyWhy::WrongPart);
    if (slots.handle.empty()) return fail(AssemblyWhy::NotEnough); // every class needs a handle
    const std::string handle = MaterialOf(slots.handle, "handle");
    if (handle.empty()) return fail(AssemblyWhy::WrongPart);
    std::string binding;
    if (!slots.binding.empty()) {
        if (d.bindingCount <= 0) return fail(AssemblyWhy::WrongPart); // no binding slot for this class
        binding = MaterialOf(slots.binding, "binding");
        if (binding.empty()) return fail(AssemblyWhy::WrongPart);
    }
    PackTable scratch;
    Inventory after = inv.trial(scratch); // availability and room first, on a copy (#1449)
    const int q = after.takeHeadParts(slots.head, d.headCount); // (#1613) forged heads first, plain count 100
    if (q < 0 || !after.removeAmount(slots.handle, d.handleCount) ||
        (!binding.empty() && !after.removeAmount(slots.binding, d.bindingCount))) return fail(AssemblyWhy::NotEnough);
    int empty = 0; for (int k = 0; k < Inventory::kGrid; ++k) empty += after.grid()[k].empty() ? 1 : 0;
    if (empty < 1) return fail(AssemblyWhy::NoRoom); // the copy needs a cell, as canCraft requires
    const int quality = inv.takeHeadParts(slots.head, d.headCount);
    inv.removeAmount(slots.handle, d.handleCount);
    if (!binding.empty()) inv.removeAmount(slots.binding, d.bindingCount);
    const int cell = inv.addInstance(cls, Composed_MakeData(head, handle, binding, std::max(quality, kComposedQualityMin)));
    if (cell < 0) return fail(AssemblyWhy::NoRoom); // unreachable after the room check
    out = inv.grid()[cell];
    if (why) *why = AssemblyWhy::Ok;
    return true;
}

ComposedStats Composed_Stats(const std::string& id, const std::string& data) {
    ComposedStats s;
    const ComposedClass* c = Composed_Class(id);
    if (!c) return s;
    s.cls = id;
    s.head = ItemData::Get(data, "h");
    s.handle = ItemData::Get(data, "g");
    s.binding = ItemData::Get(data, "b");
    const PartMaterial* head = Composed_Material(s.head);
    if (!head) return s;
    const PartMaterial* handle = Composed_Material(s.handle.empty() ? std::string("wood") : s.handle);
    const PartMaterial* binding = Composed_Material(s.binding.empty() ? DefaultBinding(s.head) : s.binding);
    s.valid = true;
    s.qualityPct = std::clamp(ItemData::GetInt(data, "q", 100), kComposedQualityMin, kComposedQualityMax);
    s.quality = s.qualityPct / 100.0f;
    s.wear = std::max(0, ItemData::GetInt(data, "w", 0));
    const float hf = handle ? handle->factor : 1.0f, bf = binding ? binding->factor : 1.0f;
    s.tool.type = ToolTypeOf(c->toolType);
    s.tool.tier = s.tool.type == ToolType::Hands ? 0 : std::clamp(head->tier, 1, 4);
    s.durability = (int)std::lround(25.0f * head->toughness * hf * bf * s.quality);
    s.damage = (3.0f + 3.0f * head->hardness) * s.quality;
    s.headTier = head->tier;
    // Dig speed against the tier's reference hardness (the tier's own number): flint bites a little faster than stone.
    s.digSpeed = head->tier > 0 ? std::clamp(head->hardness / (float)head->tier, 0.5f, 1.5f) : 1.0f;
    s.weight = 0.4f * head->density + 0.3f * (handle ? handle->density : 0.7f) + 0.05f * (binding ? binding->density : 0.3f);
    // k (#3354) is the sockets added at the bench; it raises the total, it does not add to them.
    s.sockets = std::max(std::max(head->sockets, binding ? binding->sockets : 0), ItemData::GetInt(data, "k", 0));
    { // (#1219, #2232) gems set in its sockets: "j=ruby,sapphire", no more than it has sockets; what a set gem does is
      // the row of the same gem in resources/data/gems.txt (durability x, damage x, mine tier added to a tool's)
        const std::string j = ItemData::Get(data, "j");
        size_t a = 0;
        while (a < j.size() && (int)s.gems.size() < s.sockets) {
            size_t b = j.find(',', a); if (b == std::string::npos) b = j.size();
            const std::string g = j.substr(a, b - a);
            if (Composed_IsGem(g)) s.gems.push_back(g);
            a = b + 1;
        }
        for (const std::string& g : s.gems) { // (#2232) the gem's gems.txt row: durability, damage, mining tier
            const GemDef* d = Composed_Gem(g); // the row of this gem in gems.txt
            if (!d) continue;
            if (d->durability != 1.0f) s.durability = (int)std::lround(s.durability * d->durability);
            if (d->damage != 1.0f) s.damage *= d->damage;
            if (d->mineTier != 0 && s.tool.type != ToolType::Hands) s.tool.tier = std::clamp(s.tool.tier + d->mineTier, 1, 4);
        }
    }
    s.mods = Gear_ModsOf(id, data);
    s.durability = (int)std::lround(s.durability * (1.0f + s.mods.get("durability")));
    if (s.wear < s.durability) s.damage *= 1.0f + s.mods.get("dmg_pct"); else s.mods = GearMods{}; // worn out: the affixes switch off, the record keeps them
    std::string noun = c->noun;
    std::string mat = head->name;
    s.name = mat + " " + noun;
    return s;
}

bool Composed_FromLegacy(const std::string& oldId, std::string& cls, std::string& data) {
    EnsureLoaded();
    const size_t u = oldId.find('_');
    if (u == std::string::npos) return false;
    const std::string mat = oldId.substr(0, u), type = oldId.substr(u + 1);
    const std::string c = "tool_" + type;
    if (!gClasses.count(c) || !gMaterials.count(mat)) return false;
    if (gMaterials[mat].tier < 1) return false; // wood_..., fibre_...: not a head
    cls = c;
    data = Composed_MakeData(mat);
    return true;
}

std::string Composed_LegacyId(const std::string& cls, const std::string& data) {
    if (cls.rfind("tool_", 0) != 0 || !Composed_Is(cls)) return {};
    const std::string head = ItemData::Get(data, "h");
    // The old tools' materials: stone, bronze (pickaxe and axe only), iron, steel, titanium
    static const char* kOld[] = { "stone", "bronze", "iron", "steel", "titanium" };
    if (std::find(std::begin(kOld), std::end(kOld), head) == std::end(kOld)) return {};
    const std::string type = cls.substr(5);
    if (head == "bronze" && type != "pickaxe" && type != "axe") return {};
    return head + "_" + type;
}

int Composed_ConvertInventory(Inventory& inv, std::map<std::string, int>* wearUsed) {
    int n = 0;
    auto& cells = inv.grid();
    for (int i = 0; i < Inventory::kCells; ++i) {
        InvSlot& s = cells[i];
        if (s.empty() || s.hasData()) continue;
        std::string cls, data;
        if (!Composed_FromLegacy(s.id, cls, data) || !itemDB.find(cls)) continue;
        if (wearUsed) {
            auto it = wearUsed->find(s.id);
            if (it != wearUsed->end()) { if (it->second > 0) data = ItemData::SetInt(data, "w", it->second); wearUsed->erase(it); }
        }
        const std::string old = s.id; // (#3551) the legacy id the copies come from
        // (#3551) a corrupted record's count can be near 2^63 (an old per-material tool with a
        // damaged count): make at most Inventory::kCells copies - the grid cannot hold more - and
        // stop when a copy no longer fits. Decoding only; no save-format change.
        const int64_t copies = std::min<int64_t>(std::max<int64_t>(s.centi - 100, 0) / 100, Inventory::kCells);
        s.id = cls; s.data = data; s.centi = 100;
        ++n;
        for (int64_t k = 0; k < copies; ++k) {
            ++inv.muted; const int cell = inv.addInstance(cls, Composed_MakeData(ItemData::Get(data, "h"))); --inv.muted;
            if (cell < 0) break; // the grid is full; any more would not fit
            ++n;
        }
        (void)old;
    }
    return n;
}

std::string Composed_DisplayName(const std::string& id, const std::string& data) {
    if (!Composed_Is(id) || data.empty()) return std::string();
    const ComposedStats s = Composed_Stats(id, data);
    return s.valid ? s.name : std::string();
}

std::string Composed_PartsText(const std::string& id, const std::string& data) {
    if (!Composed_Is(id) || data.empty()) return std::string();
    const ComposedStats s = Composed_Stats(id, data);
    if (!s.valid) return std::string();
    auto nameOf = [](const std::string& m) { const PartMaterial* p = Composed_Material(m); return p ? p->name : m; };
    std::string t = "Head: " + nameOf(s.head) + "   Handle: " + nameOf(s.handle.empty() ? "wood" : s.handle) +
                    "   Binding: " + nameOf(s.binding.empty() ? std::string("fibre") : s.binding);
    char buf[160];
    if (s.tool.type != ToolType::Hands) { snprintf(buf, sizeof buf, "\nTier %d (%s)", s.tool.tier, ToolTierName(s.tool.tier)); t += buf; }
    snprintf(buf, sizeof buf, "\nDurability %d / %d", std::max(0, s.durability - s.wear), s.durability); t += buf;
    // (#1613) the grade always (a machine-made item reads Common), the percentage when it isn't 100.
    // (#3351) a copy above Common reads its quality, not the grade: "Rare ... Common" would contradict its rarity.
    if (Gear_RarityOf(data) > 0) snprintf(buf, sizeof buf, "   quality %d%%", s.qualityPct);
    else if (s.qualityPct != 100) snprintf(buf, sizeof buf, "   %s %+d%%", Forge_Grade(s.qualityPct), s.qualityPct - 100);
    else snprintf(buf, sizeof buf, "   %s", Forge_Grade(s.qualityPct));
    t += buf;
    if (s.sockets > 0) {
        snprintf(buf, sizeof buf, "   Sockets %d/%d", (int)s.gems.size(), s.sockets); t += buf; // (#1219) set / free
        if (!s.gems.empty()) {
            t += "\nGems:";
            for (const std::string& g : s.gems) t += " " + Composed_GemText(g);
        }
    }
    return t;
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#1449): composed items' stats from their parts ----
#include "unit_helpers.h"

TEST(Composed, DefaultPartsReproduceTodaysTools) {
    ASSERT_TRUE(Composed_Load());
    // Every old tool converts to its class with the default parts, and keeps its type, tier and durability.
    for (const char* t : { "pickaxe", "shovel", "axe", "hoe" })
        for (const char* m : { "stone", "bronze", "iron", "steel", "titanium" }) {
            const std::string old = std::string(m) + "_" + t;
            std::string cls, data;
            ASSERT_TRUE(Composed_FromLegacy(old, cls, data)) << old;
            EXPECT_EQ(cls, std::string("tool_") + t);
            const ComposedStats s = Composed_Stats(cls, data);
            ASSERT_TRUE(s.valid) << old;
            const ToolSpec was = ToolOf(old);
            EXPECT_EQ((int)s.tool.type, (int)was.type) << old;
            EXPECT_EQ(s.tool.tier, was.tier) << old;
            EXPECT_EQ(s.durability, ToolDurability(was)) << old << ": the same strokes as before";
            EXPECT_FLOAT_EQ(s.digSpeed, 1.0f) << old;
        }
}

TEST(Composed, StatsFollowTheParts) {
    ASSERT_TRUE(Composed_Load());
    const ComposedStats stone = Composed_Stats("tool_pickaxe", Composed_MakeData("stone"));
    const ComposedStats flint = Composed_Stats("tool_pickaxe", Composed_MakeData("flint"));
    EXPECT_EQ(stone.name, "Stone pickaxe");
    EXPECT_EQ(flint.tool.tier, 1);
    EXPECT_GT(flint.digSpeed, stone.digSpeed) << "flint bites faster";
    EXPECT_LT(flint.durability, stone.durability) << "but wears sooner";
    // A tougher binding and handle last longer; quality moves it a few percent either way.
    const ComposedStats plain = Composed_Stats("tool_axe", Composed_MakeData("bronze", "wood", "leather"));
    const ComposedStats bound = Composed_Stats("tool_axe", Composed_MakeData("bronze", "bronze", "bronze"));
    EXPECT_GT(bound.durability, plain.durability);
    const ComposedStats good = Composed_Stats("tool_axe", Composed_MakeData("bronze", {}, {}, 110));
    EXPECT_NEAR(good.durability, plain.durability * 1.1f, 1.0f);
    EXPECT_NEAR(good.damage, plain.damage * 1.1f, 1e-3f);
    EXPECT_EQ(Composed_Stats("tool_axe", Composed_MakeData("bronze", {}, {}, 300)).quality, 1.3f) << "clamped to 130 %";
    EXPECT_EQ(Composed_Stats("tool_axe", Composed_MakeData("bronze", {}, {}, 10)).qualityPct, 75) << "clamped to 75 %";
    // (#1613) the full range reaches the stats: a Masterwork 128 % lasts 128/80 as long as a Crude 80 %
    const ComposedStats crude = Composed_Stats("tool_axe", Composed_MakeData("bronze", {}, {}, 80));
    const ComposedStats master = Composed_Stats("tool_axe", Composed_MakeData("bronze", {}, {}, 128));
    EXPECT_NEAR(master.durability, crude.durability * 128.0f / 80.0f, 2.0f);
    EXPECT_NEAR(master.damage, crude.damage * 1.6f, 1e-3f);
    EXPECT_NE(Composed_PartsText("tool_axe", Composed_MakeData("bronze", {}, {}, 80)).find("Crude -20%"), std::string::npos);
    EXPECT_NE(Composed_PartsText("tool_axe", Composed_MakeData("bronze", {}, {}, 128)).find("Masterwork +28%"), std::string::npos);
    EXPECT_NE(Composed_PartsText("tool_axe", Composed_MakeData("bronze")).find("Common"), std::string::npos);
    // Sockets: bronze one, steel two; weapons have no tool type.
    EXPECT_EQ(plain.sockets, 1);
    const ComposedStats sword = Composed_Stats("weapon_sword", Composed_MakeData("steel"));
    EXPECT_EQ(sword.sockets, 2);
    EXPECT_EQ((int)sword.tool.type, (int)ToolType::Hands);
    EXPECT_EQ(sword.name, "Steel sword");
    EXPECT_GT(sword.damage, Composed_Stats("weapon_sword", Composed_MakeData("bronze")).damage);
    // Wear is read from the record.
    EXPECT_EQ(Composed_Stats("tool_pickaxe", ItemData::SetInt(Composed_MakeData("iron"), "w", 37)).wear, 37);
}

// (#1613) The smith's hammer: its tier is its head's; every stroke wears it; worn out, it forges nothing.
TEST(Composed, HammerTierAndWear) {
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Composed_Is("tool_hammer"));
    const ComposedStats stone = Composed_Stats("tool_hammer", Composed_MakeData("stone"));
    ASSERT_TRUE(stone.valid);
    EXPECT_EQ(stone.tool.type, ToolType::Hands) << "a hammer digs nothing";
    EXPECT_EQ(stone.headTier, 1);
    EXPECT_EQ(Composed_HammerTier("tool_hammer", Composed_MakeData("stone")), 1);
    EXPECT_EQ(Composed_HammerTier("tool_hammer", Composed_MakeData("bronze")), 2);
    EXPECT_EQ(Composed_HammerTier("tool_hammer", Composed_MakeData("steel")), 3);
    EXPECT_EQ(Composed_HammerTier("weapon_mace", Composed_MakeData("steel")), 0) << "a mace is no smith's hammer";
    EXPECT_EQ(Composed_HammerTier("tool_hammer", ""), 0);
    EXPECT_EQ(Composed_FromParts("tool_hammer", { "bronze_hammer_head", "oak_planks" }), Composed_MakeData("bronze"));

    bool broken = true;
    std::string d = Composed_AddWear("tool_hammer", Composed_MakeData("stone"), 10, &broken);
    EXPECT_FALSE(broken);
    EXPECT_EQ(Composed_Stats("tool_hammer", d).wear, 10);
    d = Composed_AddWear("tool_hammer", d, 5);
    EXPECT_EQ(Composed_Stats("tool_hammer", d).wear, 15);
    d = Composed_AddWear("tool_hammer", d, stone.durability, &broken);
    EXPECT_TRUE(broken) << "used up";
    EXPECT_EQ(Composed_HammerTier("tool_hammer", d), 0) << "a worn-out hammer forges nothing";
    EXPECT_EQ(Composed_AddWear("tool_hammer", "", 1, &broken), "");
    EXPECT_FALSE(broken);

    // striking an anvil: a hammer of the metal's tier or better (bronze is tier 1 to forge, iron 2, steel 3)
    EXPECT_EQ(Composed_AnvilStrike("tool_hammer", Composed_MakeData("stone"), 1), AnvilStrike::Ok);
    EXPECT_EQ(Composed_AnvilStrike("tool_hammer", Composed_MakeData("stone"), 2), AnvilStrike::TooWeak);
    EXPECT_EQ(Composed_AnvilStrike("tool_hammer", Composed_MakeData("bronze"), 2), AnvilStrike::Ok);
    EXPECT_EQ(Composed_AnvilStrike("tool_hammer", Composed_MakeData("bronze"), 3), AnvilStrike::TooWeak);
    EXPECT_EQ(Composed_AnvilStrike("tool_hammer", Composed_MakeData("steel"), 3), AnvilStrike::Ok);
    EXPECT_EQ(Composed_AnvilStrike("tool_hammer", Composed_MakeData("stone"), 0), AnvilStrike::Ok) << "a repair: any hammer";
    EXPECT_EQ(Composed_AnvilStrike("tool_pickaxe", Composed_MakeData("steel"), 1), AnvilStrike::NoHammer);
    EXPECT_EQ(Composed_AnvilStrike("", "", 0), AnvilStrike::NoHammer);
    EXPECT_EQ(Composed_AnvilStrike("tool_hammer", d, 1), AnvilStrike::NoHammer) << "worn out";
}

// (#1449 part 2) Old tools in an inventory become composed ones, their wear moved into the first copy of each.
TEST(Composed, ConvertInventoryMovesOldToolsAndTheirWear) {
    UnitTest::EnsureItemDB();
    ASSERT_TRUE(Composed_Load());
    Inventory inv;
    inv.add("stone_pickaxe", 1);
    inv.add("iron_axe", 1);
    inv.add("stone", 4);
    std::map<std::string, int> wear = { { "stone_pickaxe", 37 }, { "bronze_axe", 5 } };
    EXPECT_EQ(Composed_ConvertInventory(inv, &wear), 2);
    EXPECT_EQ(inv.count("stone_pickaxe"), 0);
    EXPECT_EQ(inv.countInstances("tool_pickaxe"), 1);
    EXPECT_EQ(inv.countInstances("tool_axe"), 1);
    EXPECT_EQ(inv.count("stone"), 4) << "everything else stays";
    const int p = inv.findInstance("tool_pickaxe", ItemData::SetInt(Composed_MakeData("stone"), "w", 37));
    EXPECT_GE(p, 0) << "the old pickaxe's 37 strokes are in its record";
    EXPECT_EQ(wear.count("stone_pickaxe"), 0u) << "its per-id wear went";
    EXPECT_EQ(wear.count("bronze_axe"), 1u) << "wear for a tool not held stays (nothing to move it into)";
    // The converted copies are tools with their old tier and durability.
    EXPECT_EQ(ToolOf("tool_axe", Composed_MakeData("iron")).tier, 2);
    EXPECT_EQ(ToolDurabilityOf("tool_axe", Composed_MakeData("iron")), 400);
    EXPECT_EQ(ToolDurabilityOf("stone_axe", ""), 150) << "old ids still answer as before";
    EXPECT_EQ(Composed_ConvertInventory(inv, &wear), 0) << "converting again does nothing";
}

// (#3551) A fuzzed save can carry a count far beyond what the grid holds: the copies are capped, not looped.
// The 61st cell is the off hand (Inventory::kOffHand), which a tool copy never goes into, so the cap leaves 60.
TEST(Composed, ConvertInventoryCapsACorruptedCount) {
    UnitTest::EnsureItemDB();
    ASSERT_TRUE(Composed_Load());
    Inventory inv;
    inv.grid()[4] = { "stone_pickaxe", 4294967295LL };
    inv.grid()[5] = { "iron_axe", (int64_t)9e18 };
    const int n = Composed_ConvertInventory(inv, nullptr);
    EXPECT_LE(n, Inventory::kCells + 2);
    EXPECT_EQ(inv.count("stone_pickaxe") + inv.count("iron_axe"), 0);
    EXPECT_EQ(inv.countInstances("tool_pickaxe") + inv.countInstances("tool_axe"), Inventory::kCells - 1);
}

TEST(Composed, AssemblyFromPartItems) {
    ASSERT_TRUE(Composed_Load());
    const std::string d = Composed_FromParts("tool_pickaxe", { "bronze_pick_head", "oak_planks", "wood_handle", "leather_binding" });
    EXPECT_EQ(ItemData::Get(d, "h"), "bronze");
    EXPECT_EQ(ItemData::Get(d, "g"), "wood");
    EXPECT_EQ(ItemData::Get(d, "b"), "leather");
    EXPECT_EQ(Composed_FromParts("tool_pickaxe", { "steel_pick_head" }), Composed_MakeData("steel")) << "missing parts: the head's defaults";
    EXPECT_EQ(ItemData::Get(Composed_FromParts("weapon_sword", { "steel_blade", "bone_handle" }), "g"), "bone");
    EXPECT_EQ(ItemData::Get(Composed_FromParts("weapon_spear", { "flint_spearhead" }), "h"), "flint");
    EXPECT_EQ(Composed_FromParts("tool_pickaxe", { "bronze_blade", "wood_handle" }), "") << "a sword's blade is no pick head";
    EXPECT_EQ(Composed_FromParts("tool_pickaxe", { "unobtainium_pick_head" }), "") << "an unknown material";
    EXPECT_EQ(Composed_FromParts("stone", { "bronze_pick_head" }), "") << "not a class";
    EXPECT_EQ(ItemData::GetInt(Composed_FromParts("tool_axe", { "iron_axe_head" }, 106), "q", 100), 106) << "the anvil's quality";
}

// (#1220) Armour from part items: the first plate, lining and fittings; no plate, no piece.
TEST(Composed, ArmourAssemblyFromPartItems) {
    ASSERT_TRUE(Composed_Load());
    EXPECT_EQ(Composed_FromParts("armour_chest", { "iron_plate", "fibre_lining", "steel_fittings" }), Composed_MakeData("iron", "fibre", "steel"));
    EXPECT_EQ(Composed_FromParts("armour_chest", { "bronze_plate" }), Composed_MakeData("bronze", "fibre", "bronze")) << "a missing lining and fittings: their defaults";
    EXPECT_EQ(Composed_FromParts("armour_chest", { "leather_plate", "leather_lining", "leather_fittings" }, 120), Composed_MakeData("leather", "leather", "leather", 120));
    EXPECT_EQ(Composed_FromParts("armour_chest", { "fibre_lining" }), "") << "no plate";
    EXPECT_EQ(Composed_FromParts("armour_chest", { "bronze_blade" }), "") << "a sword's blade is no plate";
    const ComposedStats s = Composed_Stats("armour_head", Composed_MakeData("bronze", "fibre", "bronze"));
    ASSERT_TRUE(s.valid);
    EXPECT_EQ(s.name, "Bronze helm");
}

TEST(Composed, NamesAndPartsForTheUi) {
    ASSERT_TRUE(Composed_Load());
    const std::string d = ItemData::SetInt(Composed_MakeData("bronze", {}, {}, 105), "w", 40);
    EXPECT_EQ(Composed_DisplayName("tool_pickaxe", d), "Bronze pickaxe");
    EXPECT_EQ(Composed_DisplayName("tool_pickaxe", ""), "") << "no record: the item table's name";
    EXPECT_EQ(Composed_DisplayName("stone", "h=bronze"), "") << "not a class";
    // (#1449) the icon's head: from the copy's record, only for a class
    EXPECT_EQ(Composed_HeadOf("tool_pickaxe", d), "bronze");
    EXPECT_EQ(Composed_HeadOf("tool_pickaxe", ""), "");
    EXPECT_EQ(Composed_HeadOf("stone", "h=bronze"), "");
    const std::vector<std::string> mats = Composed_MaterialIds();
    EXPECT_TRUE(std::is_sorted(mats.begin(), mats.end()));
    EXPECT_NE(std::find(mats.begin(), mats.end(), "steel"), mats.end());
    const std::string t =Composed_PartsText("tool_pickaxe", d);
    EXPECT_NE(t.find("Head: Bronze"), std::string::npos) << t;
    EXPECT_NE(t.find("Binding: Leather"), std::string::npos) << t;
    EXPECT_NE(t.find("Tier 2"), std::string::npos) << t;
    EXPECT_NE(t.find("Durability 380 / 420"), std::string::npos) << t; // 400 x 1.05 quality, 40 used
    EXPECT_NE(t.find("Common +5%"), std::string::npos) << t;
    EXPECT_NE(t.find("Sockets 0/1"), std::string::npos) << t; // (#1219: set / sockets)
}

TEST(Composed, UnknownsAreNotValid) {
    ASSERT_TRUE(Composed_Load());
    EXPECT_FALSE(Composed_Stats("stone", "h=stone").valid) << "not a class";
    EXPECT_FALSE(Composed_Stats("tool_pickaxe", "h=cheese").valid) << "not a material";
    EXPECT_FALSE(Composed_Stats("tool_pickaxe", "").valid) << "no head";
    std::string c, d;
    EXPECT_FALSE(Composed_FromLegacy("stone", c, d));
    EXPECT_FALSE(Composed_FromLegacy("wood_pickaxe", c, d)) << "wood isn't a head material";
    EXPECT_FALSE(Composed_FromLegacy("stone_spoon", c, d));
    EXPECT_TRUE(Composed_Is("tool_pickaxe"));
    EXPECT_FALSE(Composed_Is("stone_pickaxe"));
}

// (#3351) A Common copy is untouched: no affixes, the same stats and text as before.
TEST(Composed, CommonIsUnchanged) {
    ASSERT_TRUE(Composed_Load());
    const std::string sword = Composed_MakeData("bronze");
    const ComposedStats s = Composed_Stats("weapon_sword", sword);
    ASSERT_TRUE(s.valid);
    EXPECT_NEAR(s.damage, 9.0f, 1e-3f);
    EXPECT_EQ(s.durability, 400);
    EXPECT_TRUE(s.mods.v.empty());
    const std::string t = Composed_PartsText("weapon_sword", sword);
    EXPECT_NE(t.find("Common"), std::string::npos) << t;
    EXPECT_EQ(t.find("quality"), std::string::npos) << t;
}

// (#3351) The affixes enter the stats: durability x (1 + mods), damage x (1 + mods); worn out, they switch off.
TEST(Composed, AffixesChangeWeaponStats) {
    ASSERT_TRUE(Composed_Load());
    const std::string sword = Composed_MakeData("bronze");
    std::string d = ItemData::Set(ItemData::Set(sword, "r", "2"), "a", "dmg_pct:111,durability:183");
    const ComposedStats s = Composed_Stats("weapon_sword", d);
    ASSERT_TRUE(s.valid);
    EXPECT_EQ(s.durability, 473) << "400 x 1.183";
    EXPECT_NEAR(s.damage, 9.999f, 0.001f);
    EXPECT_NEAR(s.mods.get("dmg_pct"), 0.111f, 1e-4f);
    EXPECT_NEAR(Composed_Stats("weapon_sword", ItemData::SetInt(d, "w", 472)).damage, 9.999f, 0.001f);
    const ComposedStats worn = Composed_Stats("weapon_sword", ItemData::SetInt(d, "w", 473));
    EXPECT_NEAR(worn.damage, 9.0f, 0.001f) << "worn out: the affixes switch off";
    EXPECT_TRUE(worn.mods.v.empty()) << "but the record keeps them";
    EXPECT_EQ(Gear_AffixesOf(ItemData::SetInt(d, "w", 473)).size(), 2u);
    const ComposedStats capped = Composed_Stats("weapon_sword", ItemData::Set(ItemData::Set(sword, "r", "2"), "a", "dmg_pct:9000"));
    EXPECT_NEAR(capped.damage, 12.96f, 0.001f) << "clamped to 0.44";
    const ComposedStats armour = Composed_Stats("armour_chest", ItemData::Set(ItemData::Set(Composed_MakeData("bronze", "fibre", "bronze"), "r", "2"), "a", "dmg_pct:100"));
    EXPECT_EQ(armour.mods.get("dmg_pct"), 0.0f) << "a weapon affix does not fit armour";
}

// (#3351) Above Common the parts text reads the quality, not the grade.
TEST(Composed, PartsTextShowsQualityOnRarityCopies) {
    ASSERT_TRUE(Composed_Load());
    const std::string sword = Composed_MakeData("bronze");
    const std::string t = Composed_PartsText("weapon_sword", ItemData::Set(sword, "r", "2"));
    EXPECT_NE(t.find("quality 100%"), std::string::npos) << t;
    EXPECT_EQ(t.find("Common"), std::string::npos) << t;
    EXPECT_NE(Composed_PartsText("weapon_sword", ItemData::Set(ItemData::Set(sword, "r", "2"), "q", "110")).find("quality 110%"), std::string::npos);
}

// (#2232) The gem table (resources/data/gems.txt): the eight gems a socket takes, each with a label of its own.
TEST(Composed, GemsComeFromTheDataTable) {
    ASSERT_TRUE(Composed_Load());
    const char* gems[8] = { "quartz", "amethyst", "ruby", "sapphire", "emerald", "peridot", "obsidian", "diamond" };
    for (const char* g : gems) {
        EXPECT_TRUE(Composed_IsGem(g)) << g << " is in the table";
        EXPECT_NE(Composed_GemText(g), g) << g << " has a label";
    }
    EXPECT_FALSE(Composed_IsGem("stone")) << "a part material is no gem";
    EXPECT_FALSE(Composed_IsGem("topaz")) << "not in the table";
    EXPECT_EQ(Composed_GemText("topaz"), "topaz");
    EXPECT_EQ(ItemData::Get(Composed_SetGem("weapon_sword", Composed_MakeData("steel"), "ruby"), "j"), "ruby") << "a table gem sockets";
}

// (#2232) The stat columns of gems.txt applied to a copy: emerald x1.25 durability (#1219), diamond x1.5 durability
// and +1 mining tier on a tool, obsidian x0.85 durability x1.15 damage. A steel sword has two sockets; a bronze pick
// head is tier 2 with one socket; a steel pick head is tier 3 with two.
TEST(Composed, GemRowsMoveTheCopyStats) {
    ASSERT_TRUE(Composed_Load());
    const std::string steel = Composed_MakeData("steel");
    const ComposedStats plain = Composed_Stats("weapon_sword", steel);
    ASSERT_EQ(plain.sockets, 2);
    EXPECT_EQ(Composed_Stats("weapon_sword", ItemData::Set(steel, "j", "emerald")).durability, (int)std::lround(plain.durability * 1.25f));
    EXPECT_EQ(Composed_Stats("weapon_sword", ItemData::Set(steel, "j", "diamond")).durability, (int)std::lround(plain.durability * 1.5f));
    EXPECT_EQ(Composed_Stats("weapon_sword", ItemData::Set(steel, "j", "diamond")).tool.tier, 0) << "a weapon has no mining tier";
    EXPECT_EQ(Composed_Stats("tool_pickaxe", ItemData::Set(Composed_MakeData("bronze"), "j", "diamond")).tool.tier, 3) << "bronze tier 2 + 1";
    EXPECT_EQ(Composed_Stats("tool_pickaxe", Composed_MakeData("bronze")).tool.tier, 2);
    EXPECT_EQ(Composed_Stats("tool_pickaxe", ItemData::Set(Composed_MakeData("steel"), "j", "diamond")).tool.tier, 4) << "clamped to titanium";
    const ComposedStats obs = Composed_Stats("weapon_sword", ItemData::Set(steel, "j", "obsidian"));
    EXPECT_EQ(obs.durability, (int)std::lround(plain.durability * 0.85f));
    EXPECT_NEAR(obs.damage, plain.damage * 1.15f, 1e-3f);
}

TEST(Composed, AssembleFromSlots) { // (#1723) plain parts: the copy's record is what the slots say
    UnitTest::EnsureItemDB();
    Composed_Load();
    Inventory inv;
    inv.add("bronze_pick_head", 1); inv.add("wood_handle", 2); inv.add("leather_binding", 2);
    AssemblySlots s; s.head = "bronze_pick_head"; s.handle = "wood_handle"; s.binding = "leather_binding";
    InvSlot out; AssemblyWhy why = AssemblyWhy::NoRoom;
    EXPECT_TRUE(Composed_Assemble("tool_pickaxe", s, inv, out, &why)); // 1 head, 2 handle, 2 binding
    EXPECT_EQ(why, AssemblyWhy::Ok);
    EXPECT_EQ(out.id, "tool_pickaxe");
    EXPECT_EQ(ItemData::Get(out.data, "h"), std::string("bronze"));
    EXPECT_EQ(ItemData::Get(out.data, "g"), std::string("wood"));
    EXPECT_EQ(ItemData::Get(out.data, "b"), std::string("leather"));
    EXPECT_EQ(ItemData::GetInt(out.data, "q", 0), 0); // plain heads: quality 100 is not stored
    EXPECT_EQ(inv.count("bronze_pick_head"), 0);
    EXPECT_EQ(inv.count("wood_handle"), 0);
    EXPECT_EQ(inv.count("leather_binding"), 0);
    EXPECT_EQ(inv.countInstances("tool_pickaxe"), 1);
}

TEST(Composed, StoneHammerAssemblesAndForgesBronze) { // (#5374) the ladder's first anvil step: a stone hammer hafted from stone_hammer_head must keep head "stone" and pass the bronze gate
    UnitTest::EnsureItemDB();
    Composed_Load();
    Inventory inv;
    inv.add("stone_hammer_head", 1); inv.add("wood_handle", 1);
    AssemblySlots s; s.head = "stone_hammer_head"; s.handle = "wood_handle"; // binding empty: the class default
    InvSlot out; AssemblyWhy why = AssemblyWhy::NoRoom;
    ASSERT_TRUE(Composed_Assemble("tool_hammer", s, inv, out, &why));
    EXPECT_EQ(why, AssemblyWhy::Ok);
    EXPECT_EQ(Composed_HeadOf("tool_hammer", out.data), std::string("stone"));
    EXPECT_EQ(Composed_HammerTier("tool_hammer", out.data), 1);
    EXPECT_EQ(Forge_JobTier("rough_bronze_pick_head"), 1);
    EXPECT_EQ(Forge_JobTier("bronze_pick_head"), 1);
    EXPECT_EQ(Composed_AnvilStrike("tool_hammer", out.data, Forge_JobTier("rough_bronze_pick_head")), AnvilStrike::Ok);
    EXPECT_EQ(Composed_AnvilStrike("tool_hammer", out.data, Forge_JobTier("bronze_pick_head")), AnvilStrike::Ok);
}

TEST(Composed, AssembleHammerFromMetalHeads) { // (#1723) every metal head assembles a hammer
    UnitTest::EnsureItemDB();
    Composed_Load();
    struct Case { const char* head; const char* material; };
    const Case cases[] = {
        {"bronze_hammer_head", "bronze"},
        {"iron_hammer_head", "iron"},
        {"steel_hammer_head", "steel"},
    };
    for (const Case& c : cases) {
        Inventory inv;
        inv.add(c.head, 1); inv.add("wood_handle", 1); inv.add("leather_binding", 2);
        AssemblySlots s; s.head = c.head; s.handle = "wood_handle"; s.binding = "leather_binding";
        InvSlot out; AssemblyWhy why = AssemblyWhy::NoRoom;
        ASSERT_TRUE(Composed_Assemble("tool_hammer", s, inv, out, &why)) << c.head; // row: 1 head, 1 handle, 2 bindings
        EXPECT_EQ(why, AssemblyWhy::Ok) << c.head;
        EXPECT_EQ(out.id, "tool_hammer") << c.head;
        EXPECT_EQ(ItemData::Get(out.data, "h"), std::string(c.material)) << c.head;
        EXPECT_EQ(ItemData::Get(out.data, "g"), std::string("wood")) << c.head;
        EXPECT_EQ(ItemData::Get(out.data, "b"), std::string("leather")) << c.head; // the held binding, not the class default
        EXPECT_EQ(ItemData::GetInt(out.data, "q", 0), 0) << c.head; // plain head: quality 100 not stored
        EXPECT_EQ(inv.count(c.head), 0) << c.head;
        EXPECT_EQ(inv.count("wood_handle"), 0) << c.head;
        EXPECT_EQ(inv.count("leather_binding"), 0) << c.head;
        EXPECT_EQ(inv.countInstances("tool_hammer"), 1) << c.head;
    }
}

TEST(Composed, AssembleCarriesForgedHeadQuality) { // (#1613) the forged head's q carries into the copy
    UnitTest::EnsureItemDB();
    Composed_Load();
    Inventory inv;
    inv.addInstance("steel_blade", ItemData::SetInt(std::string(), "q", 120)); // forged, taken first
    inv.add("steel_blade", 1); // a plain head counts 100
    inv.add("wood_handle", 1);
    AssemblySlots s; s.head = "steel_blade"; s.handle = "wood_handle";
    InvSlot out; AssemblyWhy why = AssemblyWhy::NoRoom;
    EXPECT_TRUE(Composed_Assemble("weapon_sword", s, inv, out, &why)); // 2 blades, 1 handle, no binding slot
    EXPECT_EQ(why, AssemblyWhy::Ok);
    EXPECT_EQ(ItemData::Get(out.data, "h"), std::string("steel"));
    EXPECT_EQ(ItemData::GetInt(out.data, "q", 0), 110); // (120 + 100) / 2
    EXPECT_EQ(ItemData::Get(out.data, "b"), std::string("iron")); // steel's default binding (tier >= 3)
    EXPECT_EQ(inv.count("steel_blade"), 0);
    EXPECT_EQ(inv.countInstances("steel_blade"), 0);
    EXPECT_EQ(inv.countInstances("weapon_sword"), 1);
}

TEST(Composed, AssembleReasonsForMissingParts) { // (#1723) why says what is missing; inv unchanged on failure
    UnitTest::EnsureItemDB();
    Composed_Load();
    Inventory inv;
    inv.add("stone_pick_head", 1);
    AssemblySlots s; InvSlot out; AssemblyWhy why = AssemblyWhy::Ok;
    EXPECT_FALSE(Composed_Assemble("tool_pickaxe", s, inv, out, &why)); // the head slot is empty
    EXPECT_EQ(why, AssemblyWhy::NoHead);
    s.head = "oak_planks"; // not a pick head
    EXPECT_FALSE(Composed_Assemble("tool_pickaxe", s, inv, out, &why));
    EXPECT_EQ(why, AssemblyWhy::WrongPart);
    s.head = "mystery_pick_head"; // unknown material
    EXPECT_FALSE(Composed_Assemble("tool_pickaxe", s, inv, out, &why));
    EXPECT_EQ(why, AssemblyWhy::WrongPart);
    s.head = "stone_pick_head"; // right head, but no handle parts held
    EXPECT_FALSE(Composed_Assemble("tool_pickaxe", s, inv, out, &why));
    EXPECT_EQ(why, AssemblyWhy::NotEnough);
    EXPECT_EQ(inv.count("stone_pick_head"), 1); // nothing was consumed
    EXPECT_EQ(inv.countInstances("tool_pickaxe"), 0);
    // NoRoom: the grid is full; the parts sit in the hotbar (cells kGrid..kSlots-1)
    for (int k = 0; k < Inventory::kGrid; ++k) { inv.grid()[k].id = "stone"; inv.grid()[k].centi = 100; }
    inv.grid()[Inventory::kGrid].id = "stone_pick_head"; inv.grid()[Inventory::kGrid].centi = 100;
    inv.grid()[Inventory::kGrid + 1].id = "wood_handle"; inv.grid()[Inventory::kGrid + 1].centi = 200;
    s.handle = "wood_handle";
    EXPECT_FALSE(Composed_Assemble("tool_pickaxe", s, inv, out, &why));
    EXPECT_EQ(why, AssemblyWhy::NoRoom);
    EXPECT_EQ(inv.count("stone_pick_head"), 1); // still untouched
}
#endif
