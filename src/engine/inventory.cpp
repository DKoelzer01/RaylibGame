#include "inventory.h"
#include "itemdata.h"
#include "terrainmaterial.h"
#include "composed.h"
#include "forms.h"
#include "utils/logger.h"
#include "world.h"
#include "voxel.h"
#include "plots.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>
#include <fstream>
#include <map>
#include <set>
#include <sstream>

ItemDB itemDB;
int (*gFoodShelfDays)(const std::string&) = nullptr; // (#3802)
double (*gSpoilRateScale)() = nullptr; // (#3802) see inventory.h
// (inventory: the local PlayerSession's, src/space/playersession.cpp, #313)

namespace {
// A placeable part's item stacks as a block (256). Not shapes, the lever, or the parts only the world places (#812): a
// meteorite and dungeon traps name the material they break into (nickel-iron ore, stone), which must stay a resource.
bool PartItemIsBlock(PartType t) {
    // (#3244 E1) Arch, Column, WindowFrame, Decor and DecorTall are material-costed build pieces outside IsShape
    // (they draw as their material, plots.cpp PartItem): their default cost item stone_brick must stay a Resource (#3727).
    return !IsShape(t)
        && t != PartType::Arch && t != PartType::Column && t != PartType::WindowFrame && t != PartType::Decor && t != PartType::DecorTall
        && t != PartType::Meteorite && t != PartType::PressurePlate && t != PartType::GasVent && t != PartType::Lever && t != PartType::RuinCache;
}
} // namespace

const char* RetiredItem(const std::string& id) { return id == "concrete" ? "stone" : ""; }

static std::string Trim(const std::string& s) {
    const size_t a = s.find_first_not_of(" \t\r\n");
    if (a == std::string::npos) return "";
    const size_t b = s.find_last_not_of(" \t\r\n");
    return s.substr(a, b - a + 1);
}

static std::vector<std::string> Split(const std::string& s, char sep) {
    std::vector<std::string> out;
    std::stringstream ss(s);
    std::string part;
    while (std::getline(ss, part, sep)) out.push_back(Trim(part));
    return out;
}

bool ItemDB::loadExtra(const char* itemsPath) {
    std::ifstream file(itemsPath);
    if (!file) { LOG_ERROR("Items", "Cannot open %s\n", itemsPath); return false; }
    std::stringstream text;
    text << file.rdbuf();
    return loadExtraText(text.str());
}

bool ItemDB::loadExtraText(const std::string& text) {
    std::istringstream items(text);
    std::string line;
    std::vector<std::string> recipeLines; // (#1252) "out n = in n, ..." lines: parsed once every item of the file is known
    while (std::getline(items, line)) {
        line = Trim(line);
        if (line.empty() || line[0] == '#') continue;
        if (line.find('|') == std::string::npos && line.find('=') != std::string::npos) { recipeLines.push_back(line); continue; }
        const auto f = Split(line, '|');
        if (f.size() < 5 || byId.count(f[0])) continue;
        ItemDef d;
        d.id = f[0];
        d.name = f[1];
        d.kind = f[2] == "tool" || f[2] == "1" ? ItemKind::Tool : f[2] == "block" ? ItemKind::Block : ItemKind::Resource;
        const auto rgb = Split(f[3], ',');
        if (rgb.size() == 3) d.color = { (unsigned char)atoi(rgb[0].c_str()), (unsigned char)atoi(rgb[1].c_str()), (unsigned char)atoi(rgb[2].c_str()), 255 };
        d.description = f[4];
        byId[d.id] = itemList.size();
        itemList.push_back(d);
    }
    for (const std::string& rl : recipeLines) {
        const size_t eq = rl.find('=');
        Recipe r;
        std::istringstream out(rl.substr(0, eq));
        out >> r.output >> r.outputCount;
        for (const std::string& in : Split(rl.substr(eq + 1), ',')) {
            std::istringstream is(in);
            std::string id; int n = 0;
            if (is >> id >> n && n > 0) r.inputs.push_back({ id, n });
        }
        bool valid = find(r.output) != nullptr && !r.inputs.empty();
        for (auto& in : r.inputs) valid = valid && find(in.first) != nullptr;
        if (valid) recipeList.push_back(r);
        else { LOG_WARN("Items", "recipes: unknown item in '%s'\n", rl.c_str()); rejectedList.push_back(rl); }
    }
    // Placeable parts named here are blocks, as load() makes them (#1858 M16: the same parts skipped, or stone and nickel-iron
    // ore from the world-only parts became blocks stacking to 256).
    for (int t = 0; t < (int)PartType::Count; ++t)
        if (const char* item = PartCostItem((PartType)t); item && PartItemIsBlock((PartType)t))
            if (auto it = byId.find(item); it != byId.end() && itemList[it->second].kind == ItemKind::Resource) itemList[it->second].kind = ItemKind::Block;
    return true;
}

bool ItemDB::load(const char* itemsPath, const char* recipesPath) {
    itemList.clear();
    byId.clear();
    recipeList.clear();
    rejectedList.clear();

    std::ifstream items(itemsPath);
    if (!items) { LOG_ERROR("Items", "Cannot open %s\n", itemsPath); return false; }
    std::string line;
    while (std::getline(items, line)) {
        line = Trim(line);
        if (line.empty() || line[0] == '#') continue;
        const auto f = Split(line, '|');
        if (f.size() < 5) { LOG_WARN("Items", "items: bad line '%s'\n", line.c_str()); continue; }
        ItemDef d;
        d.id = f[0];
        d.name = f[1];
        // Kind: "tool", "block" or "resource"; a legacy stack-limit number of 1 means a tool.
        d.kind = f[2] == "tool" || f[2] == "1" ? ItemKind::Tool : f[2] == "block" ? ItemKind::Block : ItemKind::Resource;
        const auto rgb = Split(f[3], ',');
        if (rgb.size() == 3) d.color = { (unsigned char)atoi(rgb[0].c_str()), (unsigned char)atoi(rgb[1].c_str()), (unsigned char)atoi(rgb[2].c_str()), 255 };
        d.description = f[4];
        byId[d.id] = itemList.size();
        itemList.push_back(d);
    }

    // Material families (materials.txt next to items.txt): one line adds a material's ore, dust,
    // ingot, plate... items; ids are material_form, and items.txt entries win.
    {
        std::string dir = itemsPath;
        const size_t slash = dir.find_last_of("/\\");
        dir = slash == std::string::npos ? std::string() : dir.substr(0, slash + 1);
        std::ifstream mats(dir + "materials.txt");
        while (std::getline(mats, line)) {
            line = Trim(line);
            if (line.empty() || line[0] == '#') continue;
            const auto f = Split(line, '|');
            if (f.size() < 4) continue;
            const auto rgb = Split(f[2], ',');
            Color c = GRAY;
            if (rgb.size() == 3) c = { (unsigned char)atoi(rgb[0].c_str()), (unsigned char)atoi(rgb[1].c_str()), (unsigned char)atoi(rgb[2].c_str()), 255 };
            std::istringstream forms(f[3]);
            std::string form;
            while (forms >> form) {
                ItemDef d;
                d.id = f[0] + "_" + form;
                if (byId.count(d.id)) continue;
                // "Iron ore", "Crushed iron ore", "Purified iron ore", "Iron dust", "Iron ingot"...
                std::string lower = f[1];
                if (!lower.empty()) lower[0] = (char)tolower(lower[0]);
                d.name = form == "crushed" ? "Crushed " + lower + " ore" : form == "purified" ? "Purified " + lower + " ore" : f[1] + " " + form;
                d.color = form == "ore" ? Color{ (unsigned char)(c.r * 0.7f), (unsigned char)(c.g * 0.6f), (unsigned char)(c.b * 0.5f), 255 } : c;
                d.description = form == "ore" ? "Ore from deep veins." : form == "dust" ? "Crushed; smelts quickly." : form == "crushed" ? "Ore crushed in a macerator: wash it (ore washer) for more." : form == "purified" ? "Washed ore: a centrifuge splits off its byproduct." : "";
                byId[d.id] = itemList.size();
                itemList.push_back(d);
            }
        }
    }

    std::ifstream recipes(recipesPath);
    if (!recipes) { LOG_ERROR("Items", "Cannot open %s\n", recipesPath); return false; }
    int lineNo = 0;
    while (std::getline(recipes, line)) {
        ++lineNo;
        line = Trim(line);
        if (line.empty() || line[0] == '#') continue;
        const size_t eq = line.find('=');
        if (eq == std::string::npos) { LOG_WARN("Items", "%s:%d: recipe line without '=' dropped: '%s'\n", recipesPath, lineNo, line.c_str()); rejectedList.push_back(line); continue; }
        Recipe r;
        std::istringstream out(line.substr(0, eq));
        out >> r.output >> r.outputCount >> r.variant; // (#1614) "lv_motor 1 blueprint_lv_motor = ...": a cheaper variant, known with its blueprint
        for (const std::string& in : Split(line.substr(eq + 1), ',')) {
            std::istringstream is(in);
            std::string id;
            int n = 0;
            if (is >> id >> n && n > 0) r.inputs.push_back({ id, n });
        }
        bool valid = find(r.output) != nullptr && !r.inputs.empty();
        for (auto& in : r.inputs) valid = valid && find(in.first) != nullptr;
        if (valid) recipeList.push_back(r);
        else { LOG_WARN("Items", "%s:%d: recipe dropped, unknown item in '%s'\n", recipesPath, lineNo, line.c_str()); rejectedList.push_back(line); }
    }
    // (#1614) The form table's hand recipes (forms.txt): every metal's plates, rods, wire, gears, screws and springs by hand,
    // where recipes.txt has no recipe for that output
    {
        std::set<std::string> made;
        for (const Recipe& r : recipeList) made.insert(r.output);
        for (const FormRecipe& f : Forms_All()) {
            if (!f.machine.empty() || made.count(f.output) || !find(f.output)) continue;
            Recipe r;
            r.output = f.output; r.outputCount = f.outCount; r.inputs = f.inputs; r.formShape = true;
            bool valid = true;
            for (auto& in : r.inputs) valid = valid && find(in.first) != nullptr;
            if (valid) { recipeList.push_back(r); made.insert(r.output); }
            else LOG_WARN("Items", "forms.txt:%d: hand form recipe for '%s' dropped: unknown input item\n", f.line, f.output.c_str());
        }
    }
    // Placeable parts (machines, conveyors, cables, rocket parts) are blocks: stacks of 256. Not the parts only the world
    // places (#812): a meteorite and dungeon traps name the material they break into (nickel-iron ore, stone), which must
    // stay a resource (stone as a block stacked to 256 and lost nothing on death).
    for (int t = 0; t < (int)PartType::Count; ++t)
        if (!PartItemIsBlock((PartType)t)) continue; else
        if (const char* item = PartCostItem((PartType)t)) {
            auto it = byId.find(item);
            if (it != byId.end() && itemList[it->second].kind == ItemKind::Resource) itemList[it->second].kind = ItemKind::Block;
        }
    LOG_INFO("Items", "%zu items, %zu recipes\n", itemList.size(), recipeList.size());
    return true;
}

const ItemDef* ItemDB::find(const std::string& id) const {
    auto it = byId.find(id);
    return it == byId.end() ? nullptr : &itemList[it->second];
}

const char* OreKindAt(Vector3 local, unsigned int seed) {
    // Deposits about 48 m across hold one kind of ore: iron 30%, copper 25%, tin 17%, coal 13%,
    // bauxite (aluminium) 10%, ilmenite (titanium) 5%.
    const int x = (int)floorf(local.x / 48.0f), y = (int)floorf(local.y / 48.0f), z = (int)floorf(local.z / 48.0f);
    uint32_t h = (uint32_t)x * 73856093u ^ (uint32_t)y * 19349663u ^ (uint32_t)z * 83492791u ^ seed * 2654435761u;
    h ^= h >> 16; h *= 0x7feb352du; h ^= h >> 15; h *= 0x846ca68bu; h ^= h >> 16;
    const unsigned r = h % 100;
    return r < 30 ? "iron_ore" : r < 55 ? "copper_ore" : r < 72 ? "tin_ore" : r < 85 ? "coal" : r < 95 ? "bauxite_ore" : "ilmenite_ore";
}

const char* ItemForMaterial(VoxelMaterial m, bool soil) {
    const TerrainMaterialDef& d = TerrainMaterial_Get(m); // (#2785) terrain_materials.txt `dig item`
    return (soil ? d.soilItem : d.item).c_str();
}

ItemKind KindOf(const std::string& id) {
    const ItemDef* d = itemDB.find(id);
    return d ? d->kind : ItemKind::Resource;
}

// Recipe wildcards: "any_planks" takes planks of any wood, "any_log" any log, "any_stone" stone or any rock (#587).
bool ItemMatches(const std::string& want, const std::string& have) {
    if (want == have) return true;
    auto ends = [&](const char* suf) { const size_t n = strlen(suf); return have.size() > n && have.compare(have.size() - n, n, suf) == 0; };
    if (want == "any_planks") return ends("_planks");
    if (want == "any_log") return ends("_log");
    if (want == "any_stone") return have == "stone" || have == "granite" || have == "basalt" || have == "sandstone" || have == "limestone" || have == "marble"; // #587: any rock
    return false;
}

int StackLimit(const std::string& id) {
    switch (KindOf(id)) {
        case ItemKind::Tool: return 1;
        case ItemKind::Block: return 256;
        default: return 8192;
    }
}

static int64_t ToCenti(double amount) { return (int64_t)llround(amount * 100.0); }

// (#3695) A focus wait is only the `t`/`p` stamp: data with no other key is still a plain copy.
static bool PlainWaitOnly(const InvSlot& s) {
    if (!s.hasData()) return true;
    size_t pos = 0;
    while (pos < s.data.size()) {
        const size_t end = s.data.find(';', pos);
        const std::string item = s.data.substr(pos, end == std::string::npos ? std::string::npos : end - pos);
        const size_t eq = item.find('=');
        if (eq == std::string::npos || eq == 0 || eq + 1 >= item.size()) return false;
        const std::string key = item.substr(0, eq);
        if (key != "t" && key != "p") return false;
        if (end == std::string::npos) break;
        pos = end + 1;
    }
    return true;
}

int64_t Inventory::room(const std::string& id) const {
    const int64_t cap = (int64_t)StackLimit(id) * 100;
    int64_t r = 0;
    for (int i = 0; i < kSlots; ++i) { // the grid and the hotbar: nothing is put into the off hand but by hand (#165)
        const InvSlot& s = slots[i];
        if (s.empty()) r += cap;
        else if (s.id == id && !s.hasData()) r += std::max<int64_t>(0, cap - s.centi); // (#1446) never on top of an item with data
    }
    return r;
}

void Inventory::addFractional(const std::string& id, float amount) {
    if (amount <= 0.0f) return;
    // Hundredths go in; less than that waits until enough has been dug.
    float& p = partial[id];
    p += amount;
    const double hundredths = floor(p * 100.0);
    if (hundredths >= 1.0) { p -= (float)(hundredths / 100.0); addAmount(id, hundredths / 100.0); }
}

double PickupFilter::allowed(const std::string& id, double held, double amount) const {
    const auto it = keepUpTo.find(id);
    if (it == keepUpTo.end()) return amount;
    return std::clamp((double)it->second - held, 0.0, std::max(0.0, amount));
}

double Inventory::pickUpFractional(const std::string& id, float amount) {
    if (amount <= 0.0f) return 0.0;
    if (!pickup.keepUpTo.count(id)) { addFractional(id, amount); return amount; }
    const auto it = partial.find(id); // the remainder still waiting counts toward N
    const double room = pickup.allowed(id, carried(id) + (it == partial.end() ? 0.0f : it->second), amount);
    if (room <= 0.0) return 0.0;
    addFractional(id, room < amount ? (float)(room + 1e-6) : amount); // (the nudge: N is reached despite float remainders)
    return room;
}

ItemGlow Item_GlowOf(const std::string& id, float heat) {
    // Constant glows (radioactive materials, #580): resources/data/item_glow.txt "id | r,g,b | strength", read once.
    static std::unordered_map<std::string, ItemGlow> table;
    static bool loaded = false;
    if (!loaded) {
        loaded = true;
        std::ifstream f("resources/data/item_glow.txt");
        std::string line;
        while (std::getline(f, line)) {
            line = Trim(line);
            if (line.empty() || line[0] == '#') continue;
            const auto parts = Split(line, '|');
            if (parts.size() < 3) continue;
            const auto rgb = Split(parts[1], ',');
            if (rgb.size() != 3) continue;
            table[parts[0]] = { Color{ (unsigned char)atoi(rgb[0].c_str()), (unsigned char)atoi(rgb[1].c_str()), (unsigned char)atoi(rgb[2].c_str()), 255 },
                                std::clamp((float)atof(parts[2].c_str()), 0.0f, 1.0f) };
        }
    }
    ItemGlow g;
    if (auto it = table.find(id); it != table.end()) g = it->second;
    if (heat > 0.0f) { // incandescence: dull red when nearly cool, orange, then yellow-white fresh out of the furnace
        const float h = std::clamp(heat, 0.0f, 1.0f);
        auto lerp = [](Color a, Color b, float t) { return Color{ (unsigned char)(a.r + (b.r - a.r) * t), (unsigned char)(a.g + (b.g - a.g) * t), (unsigned char)(a.b + (b.b - a.b) * t), 255 }; };
        const Color c = h < 0.5f ? lerp({ 150, 20, 5, 255 }, { 255, 110, 25, 255 }, h * 2.0f) : lerp({ 255, 110, 25, 255 }, { 255, 225, 150, 255 }, (h - 0.5f) * 2.0f);
        const float s = std::sqrt(h); // stays visible well into the cooling
        if (s > g.strength) g = { c, s };
    }
    return g;
}

// The heat of `a` hundredths at heat ha joined by `b` at hb (#580).
static float MixHeat(int64_t a, float ha, int64_t b, float hb) {
    return a + b > 0 ? (float)(((double)a * ha + (double)b * hb) / (double)(a + b)) : 0.0f;
}

int64_t MixFresh(int64_t a, int64_t fa, int64_t b, int64_t fb) { // (#3802)
    if (fa < 0) return fb;
    if (fb < 0) return fa;
    return a + b > 0 ? (int64_t)(((double)a * fa + (double)b * fb) / (double)(a + b)) : -1; }

void Inventory::cool(float dt) {
    if (dt <= 0.0f) return;
    for (InvSlot& s : slots) if (s.heat > 0.0f) s.heat = std::max(0.0f, s.heat - dt / kCoolSeconds);
}

bool SpoilStack(InvSlot& s, int64_t dtTicks) { // (#3802)
    const double rate = gSpoilRateScale ? gSpoilRateScale() : 1.0; // (#3802) ward hook
    if (rate <= 0.0 || s.empty() || s.freshLeft < 0) return false;
    if (rate < 1.0) dtTicks = (int64_t)(dtTicks * rate);
    if ((s.freshLeft -= dtTicks) > 0) return false;
    s.id = "rot"; s.freshLeft = -1; s.heat = 0.0f;
    return true;
}

void Inventory::spoil(int64_t dtTicks) { // (#3802)
    for (InvSlot& s : slots) SpoilStack(s, dtTicks);
    if (!packs) return; // open packs age like the grid; closed packs do not
    uint32_t open[kActivePacks];
    const double rate = gSpoilRateScale ? gSpoilRateScale() : 1.0; // (#3802) ward hook, as SpoilStack
    if (rate <= 0.0) return;
    if (rate < 1.0) dtTicks = (int64_t)(dtTicks * rate);
    for (int k = 0; k < openPacks(open); ++k)
        for (PackCell& cell : packs->packs.at(open[k]).cells)
            if (!cell.id.empty() && cell.freshLeft >= 0 && (cell.freshLeft -= dtTicks) <= 0) { cell.id = "rot"; cell.freshLeft = -1; }
}

void Inventory::ageMirror(int64_t dtTicks) { // (#3906)
    for (InvSlot& s : slots) if (s.freshLeft > 0) s.freshLeft = std::max<int64_t>(1, s.freshLeft - dtTicks);
    if (!packs) return; // open packs mirror the grid, floored at 1 and never rotting
    uint32_t open[kActivePacks];
    for (int k = 0; k < openPacks(open); ++k)
        for (PackCell& cell : packs->packs.at(open[k]).cells)
            if (cell.freshLeft > 0) cell.freshLeft = std::max<int64_t>(1, cell.freshLeft - dtTicks);
}

int64_t Inventory::freshOf(const std::string& id) const { // (#3906)
    int64_t centi = 0, fresh = -1;
    for (const InvSlot& s : slots) if (!s.empty() && !s.hasData() && s.id == id && s.freshLeft >= 0) { fresh = MixFresh(centi, fresh, s.centi, s.freshLeft); centi += s.centi; }
    return fresh;
}

int64_t Inventory::freshOfAmount(const std::string& id, double amount) const { // (#6748) removeAmount's take order, no mutation
    const int64_t want = ToCenti(amount);
    if (want <= 0) return -1;
    int64_t left = want, centi = 0, fresh = -1;
    auto takeFrom = [&](const InvSlot& s) {
        if (left <= 0 || s.empty() || s.hasData() || !ItemMatches(id, s.id)) return;
        const int64_t take = std::min(left, s.centi);
        if (s.freshLeft >= 0) { fresh = MixFresh(centi, fresh, take, s.freshLeft); centi += take; }
        left -= take;
    };
    if (preferred >= 0 && preferred < kSlots) takeFrom(slots[preferred]);
    for (int i = kGrid - 1; i >= 0 && left > 0; --i) if (i != preferred) takeFrom(slots[i]);
    for (int i = kSlots - 1; i >= kGrid && left > 0; --i) if (i != preferred) takeFrom(slots[i]);
    if (packs && left > 0) {
        uint32_t open[kActivePacks];
        const int count = openPacks(open);
        for (int k = 0; k < count && left > 0; ++k) {
            std::vector<PackCell>& cells = packs->packs.at(open[k]).cells;
            for (int i = (int)cells.size() - 1; i >= 0 && left > 0; --i) {
                const PackCell& cell = cells[i];
                if (cell.id.empty() || !ItemMatches(id, cell.id)) continue;
                const int64_t take = std::min(left, cell.centi);
                if (cell.freshLeft >= 0) { fresh = MixFresh(centi, fresh, take, cell.freshLeft); centi += take; }
                left -= take;
            }
        }
    }
    takeFrom(slots[kOffHand]);
    return left > 0 ? -1 : fresh; // (not fully held: removeAmount would take nothing)
}

void Inventory::setFresh(const std::string& id, int64_t ticks) { // (#3906)
    for (InvSlot& s : slots) if (!s.empty() && !s.hasData() && s.id == id) s.freshLeft = ticks;
}

double Inventory::addAmount(const std::string& id, double amount, float heat, bool credit, int64_t freshIn) {
    if (amount <= 0.0 || id.empty()) return 0.0;
    // (#3551) a corrupted record's count can arrive as ~2^63 / 100 (the slot-line read): count * 100
    // must not overflow int64. Nothing legitimate is this large (the grid holds kCells stacks at most).
    constexpr double kMaxCount = 1e15;
    if (amount > kMaxCount) amount = kMaxCount;
    if (IsWildcardItem(id)) return amount; // a recipe tag (any_planks), never an item you hold (#269)
    heat = std::clamp(heat, 0.0f, 1.0f);
    const int64_t fdays = gFoodShelfDays ? gFoodShelfDays(id) : 0;
    const int64_t fresh = freshIn >= 0 ? freshIn : (fdays > 0 ? fdays * Inventory::kTicksPerDay : -1);
    // Tools and blocks come in whole units.
    int64_t left = KindOf(id) == ItemKind::Resource ? ToCenti(amount) : (int64_t)floor(amount + 1e-6) * 100;
    const int64_t cap = (int64_t)StackLimit(id) * 100;
    for (int i = 0; i < kSlots; ++i) { // top up stacks of it first (not the off hand's, #165)
        InvSlot& s = slots[i];
        if (left <= 0) break;
        if (s.empty() || s.id != id || !PlainWaitOnly(s)) continue; // (#1446, #3695) plain stacks only (a t/p wait is plain)
        const int64_t put = std::min(left, cap - s.centi);
        if (put > 0) { s.freshLeft = MixFresh(s.centi, s.freshLeft, put, fresh); s.heat = MixHeat(s.centi, s.heat, put, heat); s.centi += put; left -= put; }
    }
    // Then empty cells: tools first take an empty hotbar cell (they go to hand, as the old hotbar bound new tools), the
    // rest fill the main grid and only then the hotbar (#209).
    auto fill = [&](int from, int to) {
        for (int i = from; i < to && left > 0; ++i) {
            InvSlot& s = slots[i];
            if (!s.empty()) continue;
            const int64_t put = std::min(left, cap);
            s.id = id; s.centi = put; s.heat = heat; s.data.clear(); s.freshLeft = fresh; left -= put;
        }
    };
    const bool tool = KindOf(id) == ItemKind::Tool;
    if (tool) fill(kGrid, kSlots);
    fill(0, kGrid);
    if (!tool) fill(kGrid, kSlots);
    if (packs && left > 0 && !tool) {
        // The grid is full: spill into open packs, first in cell order, plain stacks only (never data, no pack inside a pack).
        uint32_t open[kActivePacks];
        const int64_t packCap = (int64_t)std::min(kPackCellUnits, StackLimit(id)) * 100; // centi per pack cell
        for (int k = 0; k < openPacks(open) && left > 0; ++k)
            for (const bool empties : { false, true }) { // top up existing stacks first, then empty cells
                if (left <= 0) break;
                for (PackCell& c : packs->packs.at(open[k]).cells) {
                    if (left <= 0) break;
                    if (empties ? !c.id.empty() : c.id != id) continue;
                    if (empties) c = { id, 0, -1 };
                    const int64_t put = std::min(left, packCap - c.centi);
                    if (put <= 0) continue;
                    c.freshLeft = MixFresh(c.centi, c.freshLeft, put, fresh);
                    c.centi += put; left -= put;
                }
            }
    }
    if (left > 0) overflowed = true;
    const double added = (KindOf(id) == ItemKind::Resource ? ToCenti(amount) : (int64_t)floor(amount + 1e-6) * 100) / 100.0 - left / 100.0;
    if (credit) obtained[id] += added;
    if (onAdded && muted <= 0 && added > 0.0) onAdded(id, added); // the pickup feed (#208)
    return left / 100.0;
}

void Inventory::noteObtained(const std::string& id, double amount, const std::string& data) {
    if (id.empty() || IsWildcardItem(id)) return;
    if (data.empty()) { if (amount > 0.0) obtained[id] += amount; return; }
    obtained[id] += 1.0; // as addInstance: one, and the old tool id a composed tool also counts as
    const std::string legacy = Composed_LegacyId(id, data);
    if (!legacy.empty()) obtained[legacy] += 1.0;
}

int Inventory::openPacks(uint32_t (&out)[kActivePacks]) const {
    if (!packs) return 0;
    int n = 0, backpacks = 0, pouches = 0;
    for (const InvSlot& s : slots) {
        if (n == kActivePacks) break;
        if (s.empty() || !s.hasData()) continue;
        const uint32_t num = Pack_Number(s.data);
        const auto it = num ? packs->packs.find(num) : packs->packs.end();
        if (it == packs->packs.end() || std::find(out, out + n, num) != out + n) continue; // a copied record is the same pack
        int& used = it->second.tier > 0 ? backpacks : pouches;
        if (used >= (it->second.tier > 0 ? kActiveBackpacks : kActivePouches)) continue;
        ++used; out[n++] = num;
    }
    return n;
}

Pack* Inventory::openPack(uint32_t n) const {
    uint32_t open[kActivePacks];
    const int count = openPacks(open);
    return std::find(open, open + count, n) == open + count ? nullptr : &packs->packs.at(n);
}

int64_t Inventory::packCenti(const std::string& id) const {
    uint32_t open[kActivePacks];
    int64_t c = 0;
    for (int k = openPacks(open) - 1; k >= 0; --k)
        for (const PackCell& cell : packs->packs.at(open[k]).cells) if (!cell.id.empty() && ItemMatches(id, cell.id)) c += cell.centi;
    return c;
}

bool Inventory::packPut(uint32_t n, int cell, double amount) {
    Pack* p = openPack(n);
    if (!p || cell < 0 || cell >= kCells) return false;
    InvSlot& s = slots[cell];
    if (s.empty() || s.hasData() || KindOf(s.id) == ItemKind::Tool) return false;
    const int64_t want = ToCenti(amount);
    if (want <= 0 || want > s.centi || (KindOf(s.id) != ItemKind::Resource && want % 100 != 0)) return false;
    const int64_t cap = (int64_t)std::min(kPackCellUnits, StackLimit(s.id)) * 100;
    int64_t space = 0;
    for (const PackCell& c : p->cells) space += c.id.empty() ? cap : c.id == s.id ? std::max<int64_t>(0, cap - c.centi) : 0;
    if (space < want) return false;
    int64_t left = want;
    for (const bool empties : { false, true }) // the item's own cells first, then empty ones
        for (PackCell& c : p->cells) {
            if (left <= 0) break;
            if (empties ? !c.id.empty() : c.id != s.id) continue;
            if (empties) c = { s.id, 0, -1 };
            const int64_t put = std::min(left, cap - c.centi);
            if (put <= 0) continue;
            c.freshLeft = MixFresh(c.centi, c.freshLeft, put, s.freshLeft);
            c.centi += put; left -= put;
        }
    s.centi -= want;
    if (s.centi <= 0) s = InvSlot{};
    return true;
}

bool Inventory::packTake(uint32_t n, int packCell, double amount) {
    Pack* p = openPack(n);
    if (!p || packCell < 0 || packCell >= (int)p->cells.size()) return false;
    PackCell& c = p->cells[packCell];
    const int64_t want = ToCenti(amount);
    if (c.id.empty() || want <= 0 || want > c.centi || (KindOf(c.id) != ItemKind::Resource && want % 100 != 0)) return false;
    if (room(c.id) < want) return false;
    ++muted; // not a pickup, and not obtained again
    // The room() guard above already keeps the take out of the packs: no need to detach them here.
    addAmount(c.id, want / 100.0, 0.0f, false, c.freshLeft);
    --muted;
    c.centi -= want;
    if (c.centi <= 0) c = PackCell{};
    return true;
}

Inventory Inventory::trial(PackTable& scratch) const {
    Inventory t = *this;
    t.journal = false;
    if (packs) {
        uint32_t open[kActivePacks];
        for (int k = openPacks(open) - 1; k >= 0; --k) scratch.packs[open[k]] = packs->packs.at(open[k]);
        t.packs = &scratch;
    }
    return t;
}

bool Inventory::removeAmount(const std::string& id, double amount) {
    const int64_t want = ToCenti(amount);
    if (want <= 0) return true;
    int64_t have = 0;
    for (const InvSlot& s : slots) if (!s.empty() && PlainWaitOnly(s) && ItemMatches(id, s.id)) have += s.centi;
    if (packs) have += packCenti(id);
    if (have < want) return false;
    int64_t left = want;
    auto takeFrom = [&](int i) {
        InvSlot& s = slots[i];
        if (left <= 0 || s.empty() || !PlainWaitOnly(s) || !ItemMatches(id, s.id)) return; // (#1446, #3695) never an item with real data
        const int64_t take = std::min(left, s.centi);
        s.centi -= take; left -= take;
        if (s.centi <= 0) s = InvSlot{};
    };
    // The preferred cell first (the hotbar cell in hand: its tool wears, its blocks run out), then the main grid from
    // its last stacks (so the first stay put), then the other hotbar cells, the open packs (#5638), the off hand last (#165).
    if (preferred >= 0 && preferred < kSlots) takeFrom(preferred);
    for (int i = kGrid - 1; i >= 0 && left > 0; --i) takeFrom(i);
    for (int i = kSlots - 1; i >= kGrid && left > 0; --i) takeFrom(i);
    if (packs && left > 0) {
        uint32_t open[kActivePacks];
        const int count = openPacks(open);
        for (int k = 0; k < count && left > 0; ++k) {
            std::vector<PackCell>& cells = packs->packs.at(open[k]).cells;
            for (int i = (int)cells.size() - 1; i >= 0 && left > 0; --i) {
                PackCell& cell = cells[i];
                if (cell.id.empty() || !ItemMatches(id, cell.id)) continue;
                const int64_t take = std::min(left, cell.centi);
                cell.centi -= take; left -= take;
                if (cell.centi <= 0) cell = PackCell{};
            }
        }
    }
    takeFrom(kOffHand);
    return true;
}

double Inventory::amount(const std::string& id) const {
    int64_t c = 0;
    for (const InvSlot& s : slots) if (!s.empty() && PlainWaitOnly(s) && ItemMatches(id, s.id)) c += s.centi;
    if (packs) c += packCenti(id);
    return c / 100.0;
}

int Inventory::count(const std::string& id) const {
    int64_t c = 0;
    for (const InvSlot& s : slots) if (!s.empty() && PlainWaitOnly(s) && ItemMatches(id, s.id)) c += s.centi;
    if (packs) c += packCenti(id);
    return (int)(c / 100);
}

int Inventory::countInstances(const std::string& id) const {
    int n = 0;
    for (const InvSlot& s : slots) if (!s.empty() && s.hasData() && ItemMatches(id, s.id)) ++n;
    return n;
}

int Inventory::addInstance(const std::string& id, const std::string& data, float heat, bool credit) {
    if (id.empty() || IsWildcardItem(id)) return -1;
    if (data.empty()) { const bool fit = addAmount(id, 1, heat, credit) <= 0.0; return fit ? 0 : -1; }
    auto findFree = [&](int from, int to) { for (int i = from; i < to; ++i) if (slots[i].empty()) return i; return -1; };
    const bool tool = KindOf(id) == ItemKind::Tool;
    int cell = tool ? findFree(kGrid, kSlots) : -1;
    if (cell < 0) cell = findFree(0, kGrid);
    if (cell < 0 && !tool) cell = findFree(kGrid, kSlots);
    if (cell < 0) { overflowed = true; return -1; }
    InvSlot& s = slots[cell];
    s.id = id; s.centi = 100; s.heat = std::clamp(heat, 0.0f, 1.0f); s.data = data;
    if (journal) instanceLog.push_back({ id, +1, data, {} });
    if (credit) obtained[id] += 1.0;
    // (#1449 T1) a composed tool also counts as the old tool its head makes it (tasks say "get stone_pickaxe 1"); the
    // pickup line and a team's book (onAdded) get that name: "Stone pickaxe"
    const std::string legacy = Composed_LegacyId(id, data);
    if (credit && !legacy.empty()) obtained[legacy] += 1.0;
    if (onAdded && muted <= 0) onAdded(legacy.empty() ? id : legacy, 1.0);
    return cell;
}

InvSlot Inventory::takeInstance(int cell) {
    if (cell < 0 || cell >= kCells || slots[cell].empty()) return InvSlot{};
    InvSlot out = slots[cell];
    slots[cell] = InvSlot{};
    if (journal && out.hasData()) instanceLog.push_back({ out.id, -1, out.data, {} });
    return out;
}

bool Inventory::setInstanceData(int cell, const std::string& newData) {
    if (cell < 0 || cell >= kCells || slots[cell].empty() || !slots[cell].hasData() || newData.empty()) return false;
    InvSlot& s = slots[cell];
    if (s.data == newData) return true;
    if (journal) instanceLog.push_back({ s.id, 0, s.data, newData });
    s.data = newData;
    return true;
}

bool Inventory::stampInstanceData(int cell, const std::string& newData) {
    if (cell < 0 || cell >= kCells || slots[cell].empty() || newData.empty()) return false;
    InvSlot& s = slots[cell];
    if (!s.hasData() && s.centi != 100) return false; // a plain stack is several copies: no single one to stamp
    if (s.data == newData) return true;
    if (journal) instanceLog.push_back({ s.id, 0, s.data, newData }); // old data "" for a plain copy: the mirror stamps the first plain cell (see netclient ApplyInventoryDelta)
    s.data = newData;
    return true;
}

int Inventory::findInstance(const std::string& id, const std::string& data) const {
    for (int i = 0; i < kCells; ++i) if (!slots[i].empty() && slots[i].id == id && slots[i].data == data) return i;
    return -1;
}

std::unordered_map<std::string, int> Inventory::all() const {
    std::unordered_map<std::string, int64_t> c;
    for (const InvSlot& s : slots) if (!s.empty() && PlainWaitOnly(s)) c[s.id] += s.centi; // (#1446, #3695) plain items
    std::unordered_map<std::string, int> out;
    for (auto& kv : c) if (kv.second >= 100) out[kv.first] = (int)(kv.second / 100);
    return out;
}

int Inventory::takeHeadParts(const std::string& id, int n) {
    if (n <= 0) return 100;
    std::vector<int> forged; // cells holding a forged head: best quality first, then the lowest cell
    for (int i = 0; i < kCells; ++i)
        if (!slots[i].empty() && slots[i].hasData() && slots[i].id == id) forged.push_back(i);
    std::stable_sort(forged.begin(), forged.end(), [&](int a, int b) {
        return Composed_PartQuality(slots[a].data) > Composed_PartQuality(slots[b].data);
    });
    const int fromForged = std::min(n, (int)forged.size());
    if (fromForged + count(id) < n) return -1;
    int sum = 100 * (n - fromForged); // plain heads count as 100 %
    for (int k = 0; k < fromForged; ++k) sum += Composed_PartQuality(slots[forged[k]].data);
    for (int k = 0; k < fromForged; ++k) takeInstance(forged[k]);
    if (n > fromForged) removeAmount(id, n - fromForged);
    return sum / n;
}

bool Inventory::canCraft(const Recipe& r) const {
    const bool composed = Composed_Is(r.output);
    for (auto& in : r.inputs) {
        const bool head = composed && Composed_IsHeadPartOf(r.output, in.first); // (#1613) a forged head counts too
        if ((head ? held(in.first) : count(in.first)) < in.second) return false;
    }
    // The output must fit (after the inputs are taken out), or crafting would destroy ingredients.
    PackTable scratch;
    Inventory after = trial(scratch);
    for (auto& in : r.inputs) {
        if (composed && Composed_IsHeadPartOf(r.output, in.first)) after.takeHeadParts(in.first, in.second);
        else after.removeAmount(in.first, in.second);
    }
    if (composed) { // (#1449) one empty cell a copy
        int empty = 0; for (int k = 0; k < kGrid; ++k) empty += after.slots[k].empty() ? 1 : 0;
        return empty >= std::max(1, r.outputCount);
    }
    return after.room(r.output) >= (int64_t)r.outputCount * 100;
}

bool Inventory::craft(const Recipe& r) {
    if (!canCraft(r)) return false;
    const bool composed = Composed_Is(r.output);
    int quality = 100;
    for (auto& in : r.inputs) {
        if (composed && Composed_IsHeadPartOf(r.output, in.first)) quality = takeHeadParts(in.first, in.second); // (#1613)
        else removeAmount(in.first, in.second);
    }
    if (composed) { // (#1449) the assembly hook: the parts consumed become the copy's record
        std::vector<std::string> parts;
        for (auto& in : r.inputs) parts.push_back(in.first);
        const std::string data = Composed_FromParts(r.output, parts, std::max(quality, kComposedQualityMin));
        if (!data.empty()) { for (int k = 0; k < std::max(1, r.outputCount); ++k) addInstance(r.output, data); return true; }
    }
    addAmount(r.output, r.outputCount);
    return true;
}

void Inventory::swapSlots(int a, int b) {
    if (a == b || a < 0 || b < 0 || a >= kCells || b >= kCells) return;
    InvSlot& from = slots[a];
    InvSlot& to = slots[b];
    if (!from.empty() && !to.empty() && from.id == to.id && !from.hasData() && !to.hasData()) { // (#1446) items with data swap
        const int64_t cap = (int64_t)StackLimit(from.id) * 100;
        const int64_t put = std::min(from.centi, cap - to.centi);
        to.heat = MixHeat(to.centi, to.heat, put, from.heat); // #580
        to.freshLeft = MixFresh(to.centi, to.freshLeft, put, from.freshLeft); // (#3802)
        to.centi += put; from.centi -= put;
        if (from.centi <= 0) from = InvSlot{};
        return;
    }
    std::swap(from, to);
}

void Inventory::sort() {
    std::unordered_map<std::string, int64_t> total;
    std::unordered_map<std::string, double> heatSum; // #580: each item keeps its average heat
    std::unordered_map<std::string, int64_t> freshCenti; // (#3802) tracked hundredths per item
    std::unordered_map<std::string, double> freshSum;    // (#3802) amount x ticks left, per item
    std::vector<InvSlot> own;                          // (#1446) items with data: each keeps its cell's contents, first in id order
    for (int k = 0; k < kGrid; ++k) {
        if (slots[k].empty()) continue;
        if (slots[k].hasData()) { own.push_back(slots[k]); continue; }
        total[slots[k].id] += slots[k].centi; heatSum[slots[k].id] += (double)slots[k].centi * slots[k].heat; // the hotbar stays as it is
        if (slots[k].freshLeft >= 0) { freshCenti[slots[k].id] += slots[k].centi; freshSum[slots[k].id] += (double)slots[k].centi * slots[k].freshLeft; } // (#3802)
    }
    std::stable_sort(own.begin(), own.end(), [](const InvSlot& x, const InvSlot& y) { return x.id < y.id; });
    std::vector<std::pair<std::string, int64_t>> items(total.begin(), total.end());
    std::sort(items.begin(), items.end(), [](const auto& x, const auto& y) {
        const ItemKind kx = KindOf(x.first), ky = KindOf(y.first);
        if (kx != ky) return (int)kx > (int)ky; // tools, then blocks, then resources
        const ItemDef* dx = itemDB.find(x.first);
        const ItemDef* dy = itemDB.find(y.first);
        return (dx ? dx->name : x.first) < (dy ? dy->name : y.first);
    });
    for (int k = 0; k < kGrid; ++k) slots[k] = InvSlot{};
    size_t i = 0;
    for (const InvSlot& o : own) if (i < (size_t)kGrid) slots[i++] = o;
    for (auto& it : items) {
        const int64_t cap = (int64_t)StackLimit(it.first) * 100;
        for (int64_t left = it.second; left > 0 && i < (size_t)kGrid; ++i) {
            const int64_t put = std::min(left, cap);
            slots[i].id = it.first; slots[i].centi = put; slots[i].heat = it.second > 0 ? (float)(heatSum[it.first] / (double)it.second) : 0.0f; left -= put;
            slots[i].freshLeft = freshCenti[it.first] > 0 ? (int64_t)(freshSum[it.first] / (double)freshCenti[it.first]) : -1; // (#3802)
        }
    }
}

bool HasSoil(const Planetoid& p) {
    const auto* f = dynamic_cast<const PlanetField*>(p.field.get());
    return f && !f->moon;
}

// #1279: OreKindAt's 48 m deposit hash, but the body's ores= profile weights pick the id. Pure (no Planetoid).
const char* WeightedOreAt(Vector3 local, unsigned int seed, const std::vector<BodyOreWeight>& profile) {
    const int x = (int)floorf(local.x / 48.0f), y = (int)floorf(local.y / 48.0f), z = (int)floorf(local.z / 48.0f);
    uint32_t h = (uint32_t)x * 73856093u ^ (uint32_t)y * 19349663u ^ (uint32_t)z * 83492791u ^ seed * 2654435761u;
    h ^= h >> 16; h *= 0x7feb352du; h ^= h >> 15; h *= 0x846ca68bu; h ^= h >> 16;
    const unsigned r = h % 100;
    unsigned acc = 0;
    for (const BodyOreWeight& o : profile) { acc += (unsigned)o.weight; if (r < acc) return o.id.c_str(); }
    return profile.back().id.c_str(); // weights sum to 100: unreachable
}

const char* OreKindAtBody(Vector3 local, unsigned int seed, const std::string& bodyName) {
    if (const std::vector<BodyOreWeight>* prof = BodyOreProfile(bodyName); prof && !prof->empty())
        return WeightedOreAt(local, seed, *prof); // #1279
    return OreKindAt(local, seed);
}

const char* PlanetField::oreItem(Vector3 p) const {
    const float d = Vector3Length(p);
    if (d > 1.0f) {
        const float depth = radius + elevation(Vector3Scale(p, 1.0f / d)) - d;
        const int k = oreKind(p, depth);
        if (k >= 0) return OreKindName(k);
    }
    return "iron_ore"; // (ore material where oreKind finds none: only at a different detail level)
}

const char* PlanetoidField::oreItem(Vector3 p) const {
    return metalRich ? nullptr : OreKindAtBody(p, oreSeed, bodyName);
}

const char* OreKindOf(const Planetoid& body, Vector3 local) {
    if (const auto* pf = dynamic_cast<const PlanetField*>(body.field.get())) return pf->oreItem(local);
    if (body.ringRock >= 0) {
        // Ring rocks (M24): metal-rich - nickel-iron most, then iron, platinum, a little iridium and copper
        // (deposits ~48 m across, as on asteroids).
        const int x = (int)floorf(local.x / 48.0f), y = (int)floorf(local.y / 48.0f), z = (int)floorf(local.z / 48.0f);
        uint32_t h = (uint32_t)x * 73856093u ^ (uint32_t)y * 19349663u ^ (uint32_t)z * 83492791u ^ (body.seed + 17u) * 2654435761u;
        h ^= h >> 16; h *= 0x7feb352du; h ^= h >> 15; h *= 0x846ca68bu; h ^= h >> 16;
        const unsigned r = h % 100;
        return r < 45 ? "nickel_iron_ore" : r < 65 ? "iron_ore" : r < 80 ? "platinum_ore" : r < 86 ? "iridium_ore" : "copper_ore";
    }
    return OreKindAtBody(local, body.seed, body.name);
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#869): stacking, merging, heat ----
#include "unit_helpers.h"

namespace {
struct InventoryTest : ::testing::Test {
    void SetUp() override { UnitTest::EnsureItemDB(); }
    static std::string FirstOfKind(ItemKind k) {
        for (const ItemDef& d : itemDB.items()) if (d.kind == k && !IsWildcardItem(d.id)) return d.id;
        return {};
    }
};
}

TEST_F(InventoryTest, KindsStackToTheirLimits) {
    EXPECT_EQ(KindOf("stone_pickaxe"), ItemKind::Tool);
    EXPECT_EQ(StackLimit("stone_pickaxe"), 1);
    EXPECT_EQ(KindOf("stone"), ItemKind::Resource) << "#812: stone is a resource, not a block";
    EXPECT_EQ(StackLimit("stone"), 8192);
    const std::string block = FirstOfKind(ItemKind::Block);
    ASSERT_FALSE(block.empty());
    EXPECT_EQ(StackLimit(block), 256);
}

TEST_F(InventoryTest, ResourcesKeepHundredths) {
    Inventory inv;
    EXPECT_EQ(inv.addAmount("iron_ore", 1.234), 0.0);
    EXPECT_DOUBLE_EQ(inv.amount("iron_ore"), 1.23);
    EXPECT_EQ(inv.count("iron_ore"), 1);
    inv.addFractional("iron_ore", 0.004f); // under a hundredth: waits
    EXPECT_DOUBLE_EQ(inv.amount("iron_ore"), 1.23);
    inv.addFractional("iron_ore", 0.007f); // now 0.011: one hundredth goes in
    EXPECT_DOUBLE_EQ(inv.amount("iron_ore"), 1.24);
}

TEST_F(InventoryTest, StacksFillUpBeforeNewCells) {
    Inventory inv;
    inv.add("stone", 8000);
    inv.add("stone", 500); // 192 tops up the first stack, 308 starts the second
    EXPECT_EQ(inv.grid()[0].centi, 8192 * 100);
    EXPECT_EQ(inv.grid()[1].centi, 308 * 100);
    EXPECT_EQ(inv.count("stone"), 8500);
}

TEST_F(InventoryTest, ToolsGoToTheHotbarAndNeverStack) {
    Inventory inv;
    inv.add("stone_pickaxe", 2);
    EXPECT_EQ(inv.grid()[Inventory::kGrid].id, "stone_pickaxe");
    EXPECT_EQ(inv.grid()[Inventory::kGrid + 1].id, "stone_pickaxe");
    EXPECT_EQ(inv.grid()[Inventory::kGrid].centi, 100);
    inv.add("stone", 5); // resources fill the main grid first
    EXPECT_EQ(inv.grid()[0].id, "stone");
}

TEST_F(InventoryTest, PickupFilterCollectsByDefaultLeavesAndKeepsUpToN) { // (#5637)
    PickupFilter f;
    EXPECT_DOUBLE_EQ(f.allowed("stone", 500.0, 3.0), 3.0);
    f.leave("stone");
    EXPECT_DOUBLE_EQ(f.allowed("stone", 0.0, 3.0), 0.0);
    f.keep("stone", 10);
    EXPECT_DOUBLE_EQ(f.allowed("stone", 8.0, 3.0), 2.0);
    EXPECT_DOUBLE_EQ(f.allowed("stone", 12.0, 3.0), 0.0);
    EXPECT_DOUBLE_EQ(f.allowed("iron_ore", 12.0, 3.0), 3.0);
    f.collect("stone");
    EXPECT_DOUBLE_EQ(f.allowed("stone", 12.0, 3.0), 3.0);
}

TEST_F(InventoryTest, PickupFilterLeftMaterialIsNotCreatedAndOresStillArrive) { // (#5637) 100 m3 at 2 items a m3
    Inventory inv;
    inv.pickup.leave("stone");
    for (int i = 0; i < 400; ++i) { inv.pickUpFractional("stone", 0.5f); inv.pickUpFractional("iron_ore", 0.25f); }
    EXPECT_DOUBLE_EQ(inv.amount("stone"), 0.0);
    EXPECT_EQ(inv.obtainedTotal("stone"), 0.0);
    EXPECT_NEAR(inv.amount("iron_ore"), 100.0, 0.02);
    inv.pickup.collect("stone");
    inv.pickUpFractional("stone", 0.004f);
    EXPECT_DOUBLE_EQ(inv.amount("stone"), 0.0); // nothing that was left is still waiting in the remainder
}

TEST_F(InventoryTest, PickupFilterKeepsUpToNThroughFractionalStrokes) { // (#5637)
    Inventory inv;
    inv.pickup.keep("stone", 200);
    for (int i = 0; i < 700; ++i) inv.pickUpFractional("stone", 0.337f);
    EXPECT_DOUBLE_EQ(inv.amount("stone"), 200.0);
    inv.pickUp("stone", 5);
    EXPECT_DOUBLE_EQ(inv.amount("stone"), 200.0);
    ASSERT_TRUE(inv.remove("stone", 3)); // used some: digging tops it up again
    for (int i = 0; i < 100; ++i) inv.pickUpFractional("stone", 0.337f);
    EXPECT_DOUBLE_EQ(inv.amount("stone"), 200.0);
}

TEST_F(InventoryTest, PickupFilterCountsTheStackOnTheCursor) { // (#5637)
    Inventory inv;
    inv.pickup.keep("stone", 20);
    inv.pickUp("stone", 8);
    const InvSlot hand{ "stone", 1000 };
    inv.onHand = &hand;
    inv.pickUp("stone", 30);
    EXPECT_DOUBLE_EQ(inv.amount("stone"), 10.0); // 10 held + 10 in the grid
    for (int i = 0; i < 100; ++i) inv.pickUpFractional("stone", 0.4f);
    EXPECT_DOUBLE_EQ(inv.amount("stone"), 10.0);
    inv.pickUp("iron_ore", 5);
    EXPECT_DOUBLE_EQ(inv.amount("iron_ore"), 5.0);
}

TEST_F(InventoryTest, OverflowReturnsWhatDidNotFit) {
    Inventory inv;
    const double left = inv.addAmount("stone", 8192.0 * Inventory::kSlots + 7.0);
    EXPECT_DOUBLE_EQ(left, 7.0);
    EXPECT_TRUE(inv.overflowed);
    EXPECT_TRUE(inv.offHand().empty()) << "nothing goes into the off hand but by hand (#165)";
    EXPECT_DOUBLE_EQ(inv.obtained["stone"], 8192.0 * Inventory::kSlots);
}

TEST_F(InventoryTest, ACorruptedHugeCountIsClampedNotOverflowed) {
    Inventory inv;
    const double left = inv.addAmount("stone_pickaxe", 9.23e16);
    EXPECT_GT(left, 0.0) << "the remainder stays positive, not wrapped negative";
    EXPECT_EQ(inv.count("stone_pickaxe"), Inventory::kSlots) << "every cell holds its one tool";
}

TEST_F(InventoryTest, WildcardsAreTagsNotItems) {
    Inventory inv;
    EXPECT_DOUBLE_EQ(inv.addAmount("any_planks", 3), 3.0);
    EXPECT_TRUE(inv.all().empty());
    inv.add("oak_planks", 4);
    EXPECT_EQ(inv.count("any_planks"), 4);
    EXPECT_TRUE(ItemMatches("any_stone", "granite"));
    EXPECT_FALSE(ItemMatches("any_stone", "dirt"));
    EXPECT_TRUE(inv.remove("any_planks", 3));
    EXPECT_EQ(inv.count("oak_planks"), 1);
}

TEST_F(InventoryTest, RemoveTakesThePreferredCellFirstThenTheLastStacks) {
    Inventory inv;
    inv.grid()[0] = { "stone", 1000 };
    inv.grid()[5] = { "stone", 1000 };
    inv.grid()[Inventory::kGrid + 2] = { "stone", 1000 };
    inv.preferred = Inventory::kGrid + 2;
    ASSERT_TRUE(inv.removeAmount("stone", 15));
    EXPECT_TRUE(inv.grid()[Inventory::kGrid + 2].empty());
    EXPECT_EQ(inv.grid()[5].centi, 500);
    EXPECT_EQ(inv.grid()[0].centi, 1000);
    EXPECT_FALSE(inv.removeAmount("stone", 16)) << "not enough: nothing is taken";
    EXPECT_EQ(inv.count("stone"), 15);
}

TEST(Inventory, FreshOfAmountMatchesTheCellsRemoveAmountTakes) {
    Inventory inv;
    inv.grid()[0] = { "berries", 500 };
    inv.grid()[0].freshLeft = 5000;
    inv.grid()[Inventory::kGrid - 1] = { "berries", 500 };
    inv.grid()[Inventory::kGrid - 1].freshLeft = 100;
    EXPECT_EQ(inv.freshOfAmount("berries", 3.0), 100) << "only the last grid stack is taken, not the all-stacks average";
    EXPECT_EQ(inv.freshOfAmount("berries", 0.0), -1);
    ASSERT_TRUE(inv.removeAmount("berries", 3.0));
    EXPECT_EQ(inv.grid()[Inventory::kGrid - 1].centi, 200);
    EXPECT_EQ(inv.grid()[0].centi, 500);
    EXPECT_EQ(inv.freshOfAmount("berries", 2.0), 100) << "the rest of the last stack still ages at 100";
}

TEST(Inventory, FreshOfAmountCountsPreferredCellOnce) {
    Inventory inv;
    inv.grid()[0] = { "berries", 500 };
    inv.grid()[0].freshLeft = 5000;
    inv.grid()[5] = { "berries", 100 };
    inv.grid()[5].freshLeft = 100;
    inv.preferred = 5;
    EXPECT_NEAR(inv.freshOfAmount("berries", 3.0), 3367, 1) << "100 centi at 100 from preferred, then 200 at 5000 from grid 0";
}

TEST_F(InventoryTest, FreshOfAmountTakesOpenPackCellsLastFirst) {
    PackTable table;
    Inventory inv;
    inv.packs = &table;
    const uint32_t n = table.create(0);
    inv.grid()[Inventory::kGrid] = { "pouch", 100 };
    inv.grid()[Inventory::kGrid].data = "pk=" + std::to_string(n);
    Pack& pack = table.packs.at(n);
    pack.cells[0] = { "berries", 500, 5000 };
    pack.cells[1] = { "berries", 500, 100 };
    EXPECT_EQ(inv.freshOfAmount("berries", 3.0), 100) << "removeAmount takes the pack's last cell first";
    EXPECT_NEAR(inv.freshOfAmount("berries", 6.0), 916, 1) << "500 centi at 100 plus 100 centi at 5000: (500*100+100*5000)/600";
    ASSERT_TRUE(inv.removeAmount("berries", 3.0));
    EXPECT_EQ(pack.cells[1].centi, 200);
    EXPECT_EQ(pack.cells[0].centi, 500);
}

TEST_F(InventoryTest, SwapMergesSameItemsUpToTheLimit) {
    Inventory inv;
    inv.grid()[0] = { "stone", 8000 * 100 };
    inv.grid()[1] = { "stone", 500 * 100 };
    inv.swapSlots(1, 0);
    EXPECT_EQ(inv.grid()[0].centi, 8192 * 100);
    EXPECT_EQ(inv.grid()[1].centi, 308 * 100);
    inv.grid()[2] = { "dirt", 100 };
    inv.swapSlots(2, 1); // different items swap
    EXPECT_EQ(inv.grid()[1].id, "dirt");
    EXPECT_EQ(inv.grid()[2].id, "stone");
}

TEST_F(InventoryTest, HeatAveragesByAmountAndCools) {
    Inventory inv;
    inv.addAmount("iron_ingot", 1, 1.0f);
    inv.addAmount("iron_ingot", 3, 0.0f);
    EXPECT_NEAR(inv.grid()[0].heat, 0.25f, 1e-6f);
    inv.grid()[1] = { "iron_ingot", 400, 1.0f };
    inv.swapSlots(1, 0);
    EXPECT_NEAR(inv.grid()[0].heat, (4 * 0.25f + 4 * 1.0f) / 8.0f, 1e-6f);
    inv.cool(Inventory::kCoolSeconds * 0.25f);
    EXPECT_NEAR(inv.grid()[0].heat, 0.625f - 0.25f, 1e-5f);
    inv.cool(Inventory::kCoolSeconds);
    EXPECT_EQ(inv.grid()[0].heat, 0.0f);
}

TEST_F(InventoryTest, SortMergesTheGridAndKeepsAverageHeat) {
    Inventory inv;
    inv.grid()[3] = { "stone", 300, 0.0f };
    inv.grid()[7] = { "stone", 100, 1.0f };
    inv.grid()[9] = { "stone_pickaxe", 100 };
    inv.grid()[Inventory::kGrid] = { "dirt", 100 }; // the hotbar stays as it is
    inv.sort();
    EXPECT_EQ(inv.grid()[0].id, "stone_pickaxe") << "tools first";
    EXPECT_EQ(inv.grid()[1].id, "stone");
    EXPECT_EQ(inv.grid()[1].centi, 400);
    EXPECT_NEAR(inv.grid()[1].heat, 0.25f, 1e-6f);
    EXPECT_TRUE(inv.grid()[2].empty());
    EXPECT_EQ(inv.grid()[Inventory::kGrid].id, "dirt");
}

// (#1219, #1723) Weapons through the assembly slots: hafting a head makes one composed copy whose record names the head's
// material. A sword takes 2 blades and 1 handle and has no binding slot.
TEST_F(InventoryTest, HaftingAHeadMakesAComposedWeapon) {
    ASSERT_TRUE(Composed_Load());
    Inventory inv;
    inv.add("bronze_blade", 2);
    inv.add("wood_handle", 1);
    AssemblySlots s;
    s.head = "bronze_blade";
    s.handle = "wood_handle";
    InvSlot out;
    AssemblyWhy why = AssemblyWhy::NoRoom;
    EXPECT_TRUE(Composed_Assemble("weapon_sword", s, inv, out, &why));
    EXPECT_EQ(why, AssemblyWhy::Ok);
    EXPECT_EQ(inv.countInstances("weapon_sword"), 1);
    EXPECT_EQ(inv.count("weapon_sword"), 0) << "no plain sword";
    EXPECT_EQ(inv.count("bronze_blade"), 0) << "the blades went into it";
    const int cell = inv.findInstance("weapon_sword", Composed_MakeData("bronze"));
    EXPECT_GE(cell, 0) << "a bronze head, the default handle and binding";

    // (#1613) Forged blades carry their quality into the sword (2 blades: the average): the best go first, then plain ones.
    Inventory forged;
    forged.add("wood_handle", 1);
    forged.add("bronze_blade", 3);
    forged.addInstance("bronze_blade", "q=112");
    forged.addInstance("bronze_blade", "q=127");
    forged.addInstance("bronze_blade", "q=90");
    EXPECT_EQ(forged.held("bronze_blade"), 6);
    ASSERT_TRUE(Composed_Assemble("weapon_sword", s, forged, out, &why));
    EXPECT_GE(forged.findInstance("weapon_sword", Composed_MakeData("bronze", {}, {}, 119)), 0) << "127 and 112 went first: 119";
    EXPECT_EQ(forged.countInstances("bronze_blade"), 1);
    EXPECT_EQ(forged.count("bronze_blade"), 3) << "the plain blades stay";
    forged.add("wood_handle", 1);
    ASSERT_TRUE(Composed_Assemble("weapon_sword", s, forged, out, &why));
    EXPECT_GE(forged.findInstance("weapon_sword", Composed_MakeData("bronze", {}, {}, 95)), 0) << "90 and a plain 100: 95";
    forged.add("wood_handle", 1);
    ASSERT_TRUE(Composed_Assemble("weapon_sword", s, forged, out, &why));
    EXPECT_GE(forged.findInstance("weapon_sword", Composed_MakeData("bronze")), 0) << "plain blades: 100 %";
    EXPECT_FALSE(Composed_Assemble("weapon_sword", s, forged, out, &why)) << "no blades left";
    EXPECT_EQ(why, AssemblyWhy::NotEnough);

    // only forged blades (no plain ones): they still count
    Inventory only;
    only.add("wood_handle", 1);
    only.addInstance("bronze_blade", "q=80");
    EXPECT_FALSE(Composed_Assemble("weapon_sword", s, only, out, &why)) << "one blade is not two";
    EXPECT_EQ(why, AssemblyWhy::NotEnough);
    only.addInstance("bronze_blade", "q=84");
    ASSERT_TRUE(Composed_Assemble("weapon_sword", s, only, out, &why));
    EXPECT_GE(only.findInstance("weapon_sword", Composed_MakeData("bronze", {}, {}, 82)), 0) << "Crude blades make a Crude sword";
    EXPECT_EQ(only.held("bronze_blade"), 0);
}

// (#1449 T1, #1723) Tools through the assembly slots: no recipe output is an old per-material tool any more, and a copy
// assembled from slots counts as the old tool its head makes it for tasks ("get stone_pickaxe 1", "get bronze_pickaxe 1").
TEST_F(InventoryTest, HaftingAHeadMakesAComposedToolThatCountsAsTheOldOne) {
    ASSERT_TRUE(Composed_Load());
    for (const Recipe& r : itemDB.recipes()) {
        std::string cls, data;
        EXPECT_FALSE(Composed_FromLegacy(r.output, cls, data)) << r.output << ": an old tool id is never made";
    }
    Inventory inv;
    std::string added;
    inv.onAdded = [&](const std::string& id, double) { added = id; };
    inv.add("stone_pick_head", 1);
    inv.add("wood_handle", 2);
    inv.add("fibre_binding", 2);
    AssemblySlots s;
    s.head = "stone_pick_head";
    s.handle = "wood_handle";
    s.binding = "fibre_binding";
    InvSlot out;
    AssemblyWhy why = AssemblyWhy::NoRoom;
    ASSERT_TRUE(Composed_Assemble("tool_pickaxe", s, inv, out, &why));
    EXPECT_EQ(inv.countInstances("tool_pickaxe"), 1);
    EXPECT_GE(inv.findInstance("tool_pickaxe", Composed_MakeData("stone")), 0);
    EXPECT_DOUBLE_EQ(inv.obtainedTotal("stone_pickaxe"), 1.0) << "the tier-0 task counts it";
    EXPECT_DOUBLE_EQ(inv.obtainedTotal("tool_pickaxe"), 1.0);
    EXPECT_EQ(added, "stone_pickaxe") << "the pickup line and a team's book get the old name";
    EXPECT_EQ(Composed_LegacyId("tool_axe", Composed_MakeData("bronze")), "bronze_axe");
    EXPECT_EQ(Composed_LegacyId("tool_hoe", Composed_MakeData("bronze")), "") << "there was no bronze hoe";
    EXPECT_EQ(Composed_LegacyId("tool_pickaxe", Composed_MakeData("flint")), "");
    EXPECT_EQ(Composed_LegacyId("weapon_sword", Composed_MakeData("steel")), "");
}

// (#1723) The per-material composed tool and weapon recipes are gone from recipes.txt: the only tool_ outputs left are the
// 4 titanium lines (until a rod-haft path exists), and the only weapon_ outputs are the plain sling and bow.
TEST_F(InventoryTest, NoPerMaterialComposedRecipeLinesRemain) {
    UnitTest::EnsureItemDB();
    int titaniumTools = 0;
    for (const Recipe& r : itemDB.recipes()) {
        if (r.output.rfind("tool_", 0) == 0) {
            ASSERT_FALSE(r.inputs.empty()) << r.output;
            EXPECT_EQ(r.inputs[0].first.rfind("titanium_", 0), 0u) << r.output << " from " << r.inputs[0].first;
            ++titaniumTools;
        } else if (r.output.rfind("weapon_", 0) == 0) {
            EXPECT_TRUE(r.output == "weapon_sling" || r.output == "weapon_bow") << r.output << " is a plain item or gone";
        }
    }
    EXPECT_EQ(titaniumTools, 4);
}

TEST_F(InventoryTest, NoteObtainedCreditsLikeAddAmountAndACreditedStackDoesNotDoubleOnReturn) { // (#1728)
    Inventory a, b;
    a.addAmount("stone", 3.0);
    b.noteObtained("stone", 3.0);
    EXPECT_DOUBLE_EQ(b.obtainedTotal("stone"), a.obtainedTotal("stone")) << "noteObtained credits as addAmount does";
    EXPECT_EQ(b.count("stone"), 0) << "and puts nothing in a cell";
    bool fed = false;
    b.onAdded = [&](const std::string&, double) { fed = true; };
    b.noteObtained("stone", 2.0);
    EXPECT_FALSE(fed) << "not a pickup";
    EXPECT_DOUBLE_EQ(b.obtainedTotal("stone"), 5.0);
    b.noteObtained("stone", 0.0); b.noteObtained("", 4.0);
    EXPECT_DOUBLE_EQ(b.obtainedTotal("stone"), 5.0) << "nothing for a zero amount or no item";
    b.addAmount("stone", 5.0, 0.0f, false); // the credited cursor stack coming back in
    EXPECT_DOUBLE_EQ(b.obtainedTotal("stone"), 5.0) << "credit=false: not counted twice";
    EXPECT_EQ(b.count("stone"), 5);
    b.addAmount("stone", 1.0);
    EXPECT_DOUBLE_EQ(b.obtainedTotal("stone"), 6.0) << "the default still credits";
}

TEST_F(InventoryTest, CraftNeedsRoomForTheOutput) {
    const Recipe* planks = nullptr;
    for (const Recipe& r : itemDB.recipes()) if (r.output == "oak_planks" && r.inputs.size() == 1 && ItemMatches(r.inputs[0].first, "oak_log")) planks = &r;
    ASSERT_NE(planks, nullptr) << "a recipe oak_log -> oak_planks";
    Inventory inv;
    inv.add("oak_log", planks->inputs[0].second);
    ASSERT_TRUE(inv.craft(*planks));
    EXPECT_EQ(inv.count("oak_planks"), planks->outputCount);
    EXPECT_EQ(inv.count("oak_log"), 0);
    // Every cell full of tools but one holding the logs: the logs' cell frees up, so the planks fit.
    Inventory full;
    for (int i = 0; i < Inventory::kSlots; ++i) full.grid()[i] = { "stone_pickaxe", 100 };
    full.grid()[0] = { "oak_log", (int64_t)planks->inputs[0].second * 100 };
    EXPECT_TRUE(full.canCraft(*planks));
    // With twice the logs the cell stays taken: no room, and nothing is used up.
    full.grid()[0].centi *= 2;
    EXPECT_FALSE(full.canCraft(*planks));
    EXPECT_FALSE(full.craft(*planks));
    EXPECT_EQ(full.count("oak_log"), planks->inputs[0].second * 2);
}

TEST_F(InventoryTest, SavedCellsMoveUpFromNineWideSaves) {
    EXPECT_EQ(Inventory::SavedCell(3, 9), 3);
    EXPECT_EQ(Inventory::SavedCell(Inventory::kOldGrid, 9), Inventory::kGrid);
    EXPECT_EQ(Inventory::SavedCell(Inventory::kOldGrid, Inventory::kCols), Inventory::kOldGrid);
}

TEST_F(InventoryTest, LunacreteIsGoneAndOldStacksBecomeStone) {
    EXPECT_EQ(itemDB.find("concrete"), nullptr) << "#1090: no lunacrete on the planet";
    EXPECT_STREQ(RetiredItem("concrete"), "stone");
    EXPECT_STREQ(RetiredItem("stone"), "") << "a current item keeps its id";
    for (const Recipe& r : itemDB.recipes())
        for (const auto& in : r.inputs) EXPECT_NE(in.first, "concrete") << r.output;
}

// (#1250) magic_items.txt adds its items after the table; items.txt's own stay as they were.
// (#1858 M16) Loading extra text keeps the world-only parts' items resources, as load() does: stone (a pressure plate's
// material) and nickel-iron ore (a meteorite's) must not become blocks stacking to 256.
TEST(ItemDBExtra, ExtraTextKeepsWorldPartItemsResources) {
    ItemDB db;
    ASSERT_TRUE(db.load("resources/data/items.txt", "resources/data/recipes.txt"));
    std::vector<std::pair<std::string, ItemKind>> before;
    for (int t = 0; t < (int)PartType::Count; ++t)
        if (const char* item = PartCostItem((PartType)t)) if (const ItemDef* it = db.find(item)) before.push_back({ item, it->kind });
    ASSERT_TRUE(db.loadExtraText(""));
    for (const auto& b : before) EXPECT_EQ(db.find(b.first)->kind, b.second) << b.first << " changed kind on an extra load";
    if (const char* meteor = PartCostItem(PartType::Meteorite)) EXPECT_EQ(db.find(meteor)->kind, ItemKind::Resource) << meteor;
}

TEST(ItemDBExtra, MagicItemsAddWithoutReplacing) {
    ItemDB db;
    ASSERT_TRUE(db.load("resources/data/items.txt", "resources/data/recipes.txt"));
    const size_t before = db.items().size();
    EXPECT_EQ(db.find("first_sight_page"), nullptr) << "not in the base game";
    ASSERT_TRUE(db.loadExtra("resources/data/magic_items.txt"));
    ASSERT_NE(db.find("first_sight_page"), nullptr);
    ASSERT_NE(db.find("resonant_crystal"), nullptr);
    const size_t withMagic = db.items().size();
    EXPECT_GT(withMagic, before + 2);
    // (#1252) the magic machines are placeable blocks, jars are resources, and their recipes load with them
    ASSERT_NE(db.find("mana_siphon"), nullptr);
    EXPECT_EQ(db.find("mana_siphon")->kind, ItemKind::Block);
    EXPECT_EQ(db.find("research_table")->kind, ItemKind::Block);
    EXPECT_EQ(db.find("jar_storm")->kind, ItemKind::Resource);
    int magicRecipes = 0;
    for (const Recipe& r : db.recipes()) magicRecipes += r.output == "mana_siphon" || r.output == "mana_dynamo" || r.output == "research_table" || r.output == "mana_jar";
    EXPECT_EQ(magicRecipes, 4) << "every magic recipe's items are known";
    const std::string stoneName = db.find("stone")->name;
    EXPECT_TRUE(db.loadExtra("resources/data/items.txt")) << "loading known ids again";
    EXPECT_EQ(db.items().size(), withMagic) << "known ids are kept, not added twice";
    EXPECT_EQ(db.find("stone")->name, stoneName);
    EXPECT_FALSE(db.loadExtra("resources/data/no_such_file.txt"));
}

// (#3794) The glyph crusher's first job works, so a player can craft one from raw materials only
// (no tech parts, no power); the mover has no job yet and stays uncraftable.
TEST(ItemDBExtra, GlyphCrusherCraftableMoverHidden) {
    ItemDB db;
    ASSERT_TRUE(db.load("resources/data/items.txt", "resources/data/recipes.txt"));
    ASSERT_TRUE(db.loadExtra("resources/data/magic_items.txt"));
    ASSERT_NE(db.find("glyph_crusher"), nullptr);
    EXPECT_EQ(db.find("glyph_crusher")->kind, ItemKind::Block);
    int crusherRecipes = 0, moverRecipes = 0;
    for (const Recipe& r : db.recipes()) {
        if (r.output == "glyph_crusher") {
            ++crusherRecipes;
            EXPECT_EQ(r.inputs.size(), 2u);
            EXPECT_EQ(r.inputs[0].first, "stone"); EXPECT_EQ(r.inputs[0].second, 4);
            EXPECT_EQ(r.inputs[1].first, "quartz"); EXPECT_EQ(r.inputs[1].second, 2);
        }
        if (r.output == "glyph_mover") ++moverRecipes;
    }
    EXPECT_EQ(crusherRecipes, 1) << "one crafting line for the crusher";
    EXPECT_EQ(moverRecipes, 0) << "mover recipe stays hidden until it does a job";
}

// (#3727) ValleyRoof is a build piece costed in the build material, not a placeable block item: its cost item
// (stone_brick, PartCostItem's default) must stay a Resource, or the half-item chisel refund in net/micro-place
// truncates to zero.
TEST(ItemDBPartCost, BuildMaterialStaysResource) {
    ItemDB db;
    ASSERT_TRUE(db.load("resources/data/items.txt", "resources/data/recipes.txt"));
    const char* item = PartCostItem(PartType::ValleyRoof);
    ASSERT_STREQ(item, "stone_brick") << "ValleyRoof is costed in build material 0";
    ASSERT_NE(db.find(item), nullptr);
    EXPECT_EQ(db.find(item)->kind, ItemKind::Resource) << "a build piece's cost item must not become a Block";
}

// (#3244 E1) The five material-costed decoration pieces are not placeable block items: their default cost item
// (stone_brick) must stay a Resource, like ValleyRoof (#3727), or the chisel refund truncates to zero.
TEST(ItemDBPartCost, DecorPiecesStayResource) {
    ItemDB db;
    ASSERT_TRUE(db.load("resources/data/items.txt", "resources/data/recipes.txt"));
    const PartType types[] = { PartType::Arch, PartType::Column, PartType::WindowFrame, PartType::Decor, PartType::DecorTall };
    for (const PartType t : types) {
        const char* item = PartCostItem(t);
        ASSERT_STREQ(item, "stone_brick") << "the default cost item of a material-costed piece";
        ASSERT_NE(db.find(item), nullptr);
        EXPECT_EQ(db.find(item)->kind, ItemKind::Resource) << "stone_brick must stay a Resource (#3727)";
    }
}

TEST(ItemDBPartCost, StoragePartsHaveOwnBlockItems) {
    ItemDB db;
    ASSERT_TRUE(db.load("resources/data/items.txt", "resources/data/recipes.txt"));
    const std::pair<PartType, const char*> rows[] = {
        { PartType::StorageController, "storage_controller" }, { PartType::StorageDrive, "storage_drive" },
        { PartType::StorageInterface, "storage_interface" }, { PartType::StorageTerminal, "storage_terminal" } };
    for (const auto& r : rows) {
        ASSERT_STREQ(PartCostItem(r.first), r.second) << "each storage part costs its own item (#3815)";
        ASSERT_NE(db.find(r.second), nullptr) << r.second;
        EXPECT_EQ(db.find(r.second)->kind, ItemKind::Block) << r.second << " is a placeable block";
    }
}

TEST(ItemDBData, RecipeLineWithoutEqualsIsRejected) {
    { std::ofstream f("recipe_no_equals_items.txt"); f << "stone | Stone | resource | 1,2,3 | rock\n"; }
    { std::ofstream f("recipe_no_equals_recipes.txt"); f << "stone 1 = stone 1\nbroken_line_without_equals\n"; }
    ItemDB db;
    ASSERT_TRUE(db.load("recipe_no_equals_items.txt", "recipe_no_equals_recipes.txt"));
    ASSERT_EQ(db.recipes().size(), 1u) << "the good recipe still loads";
    ASSERT_EQ(db.rejected().size(), 1u) << "the no-'=' line is reported, not silently dropped";
    EXPECT_EQ(db.rejected()[0], "broken_line_without_equals");
}

TEST(ItemDBData, ShippedRecipeLinesHaveEquals) {
    std::ifstream f("resources/data/recipes.txt");
    ASSERT_TRUE(f.is_open());
    std::string line;
    while (std::getline(f, line)) {
        line = Trim(line);
        if (line.empty() || line[0] == '#') continue;
        EXPECT_NE(line.find('='), std::string::npos) << "dropped recipe line: " << line;
    }
    ItemDB db;
    ASSERT_TRUE(db.load("resources/data/items.txt", "resources/data/recipes.txt"));
    EXPECT_TRUE(db.rejected().empty()) << "shipped recipes.txt drops nothing";
}

TEST(ItemDBData, NoItemIdIsDefinedTwice) { // (#5354) two `piston` lines: the later one silently replaced the first
    std::set<std::string> ids;
    for (const char* path : { "resources/data/items.txt", "resources/data/magic_items.txt" }) {
        std::ifstream file(path);
        ASSERT_TRUE(file) << path;
        std::string line;
        while (std::getline(file, line)) {
            line = Trim(line);
            if (line.empty() || line[0] == '#' || line.find('|') == std::string::npos) continue;
            const std::string id = Split(line, '|')[0];
            EXPECT_TRUE(ids.insert(id).second) << id << " defined again in " << path;
        }
    }
}

TEST(ItemDBData, EveryRecipeItemResolves) {
    ItemDB db;
    ASSERT_TRUE(db.load("resources/data/items.txt", "resources/data/recipes.txt"));
    std::ifstream of("resources/data/recipes.txt");
    ASSERT_TRUE(of.is_open());
    std::string line;
    while (std::getline(of, line)) {
        line = Trim(line);
        if (line.empty() || line[0] == '#' || line.find('=') == std::string::npos) continue;
        std::istringstream out(line);
        std::string outStr;
        out >> outStr;
        std::string id;
        out >> id;
        std::vector<std::string> pieces = Split(line.substr(outStr.size()), '=');
        std::istringstream in(pieces[1]);
        std::string piece;
        while (std::getline(in, piece, ',')) {
            piece = Trim(piece);
            std::istringstream is(piece);
            is >> id;
            EXPECT_NE(db.find(id), nullptr) << "(#2386) unknown item '" << id << "' in recipe line: " << line;
        }
        EXPECT_NE(db.find(id), nullptr) << "(#2386) unknown item '" << id << "' in recipe line: " << line;
    }
}

TEST(ItemDBData, TubeItemAndRecipeLoad) {
    ItemDB db;
    ASSERT_TRUE(db.load("resources/data/items.txt", "resources/data/recipes.txt"));
    ASSERT_NE(db.find("tube"), nullptr) << "the tube item loads";
    EXPECT_EQ(db.find("tube")->name, "Tube");
    const Recipe* r = nullptr;
    for (const Recipe& rc : db.recipes()) if (rc.output == "tube") r = &rc;
    ASSERT_NE(r, nullptr) << "the tube recipe loads";
    EXPECT_EQ(r->outputCount, 2);
    ASSERT_EQ(r->inputs.size(), 2u);
    int steel = 0, glass = 0;
    for (const auto& in : r->inputs) { if (in.first == "steel_plate") steel = in.second; if (in.first == "glass") glass = in.second; }
    EXPECT_EQ(steel, 2);
    EXPECT_EQ(glass, 1);
}

TEST(ItemDBData, GateRelicItemsResolveAndAppearInLoot) {
    ItemDB db;
    ASSERT_TRUE(db.load("resources/data/items.txt", "resources/data/recipes.txt"));
    ASSERT_NE(db.find("relic_shard"), nullptr) << "(#3859) relic_shard loads";
    ASSERT_NE(db.find("relic_dust"), nullptr) << "(#3859) relic_dust loads";
    EXPECT_EQ(db.find("relic_shard")->kind, ItemKind::Resource);
    std::ifstream loot("resources/data/loot.txt");
    ASSERT_TRUE(loot.is_open());
    std::string line;
    bool shard = false, dust = false;
    while (std::getline(loot, line)) {
        if (line.empty() || line[0] == '#') continue;
        shard |= line.find("relic_shard") != std::string::npos;
        dust |= line.find("relic_dust") != std::string::npos;
    }
    EXPECT_TRUE(shard) << "(#3859) relic_shard is in a loot table";
    EXPECT_TRUE(dust) << "(#3859) relic_dust is in a loot table";
}

TEST(ItemDBData, ClayTextNamesMouldIds) {
    ItemDB db;
    ASSERT_TRUE(db.load("resources/data/items.txt", "resources/data/recipes.txt"));
    ASSERT_NE(db.find("clay"), nullptr) << "the clay item loads";
    const std::string desc = db.find("clay")->description;
    EXPECT_NE(desc.find("crucible_mold"), std::string::npos) << "clay description mentions crucible_mold: " << desc;
    EXPECT_NE(desc.find("clay_mould"), std::string::npos) << "clay description mentions clay_mould: " << desc;

    std::ifstream help("resources/data/help.txt");
    ASSERT_TRUE(help.is_open()) << "help.txt loads";
    std::string line;
    bool found = false;
    while (std::getline(help, line)) {
        if (line.find("Your first tools are stone") == 0) {
            found = true;
            EXPECT_NE(line.find("stone_pick_head"), std::string::npos) << "help mentions stone_pick_head: " << line;
            EXPECT_NE(line.find("tool_pickaxe"), std::string::npos) << "help mentions tool_pickaxe: " << line;
            EXPECT_NE(line.find("tool_axe"), std::string::npos) << "help mentions tool_axe: " << line;
            EXPECT_NE(line.find("tool_hoe"), std::string::npos) << "help mentions tool_hoe: " << line;
        }
    }
    EXPECT_TRUE(found) << "found the 'Your first tools are stone' line in help.txt";
}

// (#1446) Items with their own data: one per cell, never merged, never taken to pay for anything.
TEST_F(InventoryTest, ItemsWithDataStaySeparateAndAreNeverSpent) {
    Inventory inv;
    const int a = inv.addInstance("stone_pickaxe", "h=flint;w=3");
    const int b = inv.addInstance("stone_pickaxe", "h=granite;w=0");
    ASSERT_GE(a, 0); ASSERT_GE(b, 0);
    EXPECT_NE(a, b) << "each in its own cell";
    EXPECT_EQ(inv.grid()[a].data, "h=flint;w=3");
    EXPECT_EQ(inv.grid()[a].centi, 100) << "exactly one unit";
    EXPECT_EQ(inv.countInstances("stone_pickaxe"), 2);
    // A plain one stacks on neither (pickaxes stack 1 anyway: use a resource for the merge rules).
    EXPECT_EQ(inv.count("stone_pickaxe"), 0) << "plain counts ignore items with data";
    EXPECT_FALSE(inv.remove("stone_pickaxe", 1)) << "a recipe can't take one";
    EXPECT_EQ(inv.countInstances("stone_pickaxe"), 2);

    // Resources: a stack with data keeps its unit, plain stone fills other cells.
    const int s = inv.addInstance("stone", "mark=1");
    inv.add("stone", 5);
    EXPECT_EQ(inv.grid()[s].centi, 100) << "nothing was added on top of it";
    EXPECT_EQ(inv.count("stone"), 5);
    ASSERT_TRUE(inv.remove("stone", 5));
    EXPECT_EQ(inv.grid()[s].data, "mark=1") << "paying 5 stone left it alone";
    // Two cells of the same id with data swap instead of merging.
    const int s2 = inv.addInstance("stone", "mark=2");
    inv.swapSlots(s, s2);
    EXPECT_EQ(inv.grid()[s].data, "mark=2");
    EXPECT_EQ(inv.grid()[s2].data, "mark=1");
    // Sorting keeps each one whole.
    inv.sort();
    EXPECT_EQ(inv.countInstances("stone"), 2);
    // Taking one hands back its record.
    int cell = -1;
    for (int i = 0; i < Inventory::kCells; ++i) if (inv.grid()[i].data == "mark=2") cell = i;
    ASSERT_GE(cell, 0);
    const InvSlot taken = inv.takeInstance(cell);
    EXPECT_EQ(taken.data, "mark=2");
    EXPECT_TRUE(inv.grid()[cell].empty());
    EXPECT_EQ(inv.countInstances("stone"), 1);
}

// (#1446 step 2) A server's journal of items with data: what the client is told, in order.
TEST_F(InventoryTest, InstanceJournalLogsEveryChange) {
    Inventory inv;
    inv.journal = true;
    const int a = inv.addInstance("stone_pickaxe", "h=flint;w=0");
    ASSERT_GE(a, 0);
    EXPECT_TRUE(inv.setInstanceData(a, "h=flint;w=1"));
    EXPECT_TRUE(inv.setInstanceData(a, "h=flint;w=1")) << "unchanged: no entry";
    inv.add("stone", 3); // plain: never in the journal
    const int b = inv.addInstance("stone", "mark=1");
    inv.takeInstance(a);
    inv.clear();
    ASSERT_EQ(inv.instanceLog.size(), 5u);
    EXPECT_EQ(inv.instanceLog[0].sign, +1); EXPECT_EQ(inv.instanceLog[0].data, "h=flint;w=0");
    EXPECT_EQ(inv.instanceLog[1].sign, 0); EXPECT_EQ(inv.instanceLog[1].data, "h=flint;w=0"); EXPECT_EQ(inv.instanceLog[1].newData, "h=flint;w=1");
    EXPECT_EQ(inv.instanceLog[2].sign, +1); EXPECT_EQ(inv.instanceLog[2].id, "stone");
    EXPECT_EQ(inv.instanceLog[3].sign, -1); EXPECT_EQ(inv.instanceLog[3].data, "h=flint;w=1");
    EXPECT_EQ(inv.instanceLog[4].sign, -1); EXPECT_EQ(inv.instanceLog[4].data, "mark=1") << "clear() logs what it removes";
    (void)b;
    Inventory quiet;
    quiet.addInstance("stone", "x=1");
    EXPECT_TRUE(quiet.instanceLog.empty()) << "no journal unless asked (single player, clients)";
}

TEST_F(InventoryTest, StampInstanceDataGivesAPlainCopyAJournaledRecord) {
    Inventory inv;
    inv.journal = true;
    const int a = inv.addInstance("stone", ""); // a plain single unit (addInstance with "" goes through addAmount: one unit)
    ASSERT_GE(a, 0);
    EXPECT_TRUE(inv.grid()[a].empty() == false);
    EXPECT_FALSE(inv.grid()[a].hasData());
    EXPECT_TRUE(inv.stampInstanceData(a, "t=123"));
    EXPECT_EQ(inv.grid()[a].data, "t=123");
    ASSERT_EQ(inv.instanceLog.size(), 1u);
    EXPECT_EQ(inv.instanceLog[0].sign, 0);
    EXPECT_EQ(inv.instanceLog[0].id, "stone");
    EXPECT_EQ(inv.instanceLog[0].data, "");
    EXPECT_EQ(inv.instanceLog[0].newData, "t=123");
    EXPECT_TRUE(inv.stampInstanceData(a, "t=123")) << "unchanged: no second entry";
    EXPECT_EQ(inv.instanceLog.size(), 1u);
    EXPECT_TRUE(inv.stampInstanceData(a, "t=456")) << "a stamped copy then behaves like setInstanceData";
    EXPECT_EQ(inv.instanceLog.size(), 2u);
    EXPECT_EQ(inv.instanceLog[1].data, "t=123");
    EXPECT_EQ(inv.instanceLog[1].newData, "t=456");
    inv.add("stone", 3);
    // (#3695, board 19287) a t/p wait is not identity: the 3 plain units top up the stamped
    // single unit in place (no separate plain cell), and the stack keeps its wait.
    EXPECT_EQ(inv.grid()[a].centi, 400);
    EXPECT_EQ(inv.grid()[a].data, "t=456");
    EXPECT_EQ(inv.count("stone"), 4);
    EXPECT_EQ(inv.instanceLog.size(), 2u) << "topping up a wait-only stack is plain: no journal entry";
    // A multi-unit plain stack still has no single copy to stamp (checked on a fresh inventory).
    Inventory plain;
    plain.add("stone", 3);
    const int stack = plain.findInstance("stone", "");
    ASSERT_GE(stack, 0);
    EXPECT_EQ(plain.grid()[stack].centi, 300);
    EXPECT_FALSE(plain.stampInstanceData(stack, "t=9")) << "a multi-unit plain stack has no single copy to stamp";
    EXPECT_FALSE(inv.stampInstanceData(-1, "t=1"));
    EXPECT_FALSE(inv.stampInstanceData(a, ""));
}

TEST_F(InventoryTest, StampedPlainWandPassesPlainChecks) {
    Inventory inv;
    ASSERT_EQ(inv.addAmount("wand", 1), 0.0);
    const int a = inv.findInstance("wand", "");
    ASSERT_GE(a, 0);
    ASSERT_TRUE(inv.stampInstanceData(a, "t=999;p=7"));
    EXPECT_EQ(inv.count("wand"), 1);
    EXPECT_DOUBLE_EQ(inv.amount("wand"), 1.0);
    EXPECT_EQ(inv.addAmount("wand", 1), 0.0) << "a fresh wand tops up the waiting copy";
    EXPECT_EQ(inv.count("wand"), 2);
    EXPECT_DOUBLE_EQ(inv.amount("wand"), 2.0);
    EXPECT_EQ(inv.all()["wand"], 2);
    ASSERT_GE(inv.addInstance("wand", "h=flint"), 0);
    EXPECT_EQ(inv.count("wand"), 2) << "a real record is still not plain";
    EXPECT_TRUE(inv.removeAmount("wand", 2));
    EXPECT_EQ(inv.count("wand"), 0);
}

TEST_F(InventoryTest, AddInstanceFailsWhenNoCellIsFree) {
    Inventory inv;
    for (int i = 0; i < Inventory::kSlots; ++i) ASSERT_GE(inv.addInstance("stone", "n=" + std::to_string(i)), 0);
    inv.overflowed = false;
    EXPECT_EQ(inv.addInstance("stone", "n=extra"), -1);
    EXPECT_TRUE(inv.overflowed);
    EXPECT_TRUE(inv.grid()[Inventory::kOffHand].empty()) << "never into the off hand";
}

// (#3802) Food stacks carry the days left on the shelf; when they run out the stack turns to rot.
TEST_F(InventoryTest, FoodStacksAgeAndTurnToRot) {
    int (*saved)(const std::string&) = gFoodShelfDays;
    gFoodShelfDays = [](const std::string& id) { return id == "berries" ? 2 : 0; };
    Inventory inv;
    inv.addAmount("berries", 2);
    EXPECT_EQ(inv.grid()[0].centi, 200);
    EXPECT_EQ(inv.grid()[0].freshLeft, 2 * Inventory::kTicksPerDay);
    inv.grid()[1] = { "berries", 400 };
    inv.grid()[1].freshLeft = Inventory::kTicksPerDay;
    inv.swapSlots(1, 0);
    EXPECT_EQ(inv.grid()[0].centi, 600) << "(2 * 2 days + 1 day) / 3 = 5/3 days";
    EXPECT_EQ(inv.grid()[0].freshLeft, 96000);
    inv.grid()[2] = { "berries", 200 }; // untracked: no shelf days of its own
    inv.swapSlots(2, 0);
    EXPECT_EQ(inv.grid()[0].centi, 800);
    EXPECT_EQ(inv.grid()[0].freshLeft, 96000) << "an untracked stack keeps what it joined";
    inv.addAmount("stone", 5);
    EXPECT_EQ(inv.grid()[1].id, "stone");
    EXPECT_EQ(inv.grid()[1].freshLeft, -1);
    inv.spoil(Inventory::kTicksPerDay);
    EXPECT_EQ(inv.grid()[0].freshLeft, 24000);
    inv.spoil(24000);
    EXPECT_EQ(inv.grid()[0].id, "rot");
    EXPECT_EQ(inv.grid()[0].freshLeft, -1);
    EXPECT_FLOAT_EQ(inv.grid()[0].heat, 0.0f);
    EXPECT_EQ(inv.grid()[0].centi, 800);
    gFoodShelfDays = saved;
}

TEST_F(InventoryTest, AddAmountCarriesTheFreshnessItIsGiven) {
    int (*saved)(const std::string&) = gFoodShelfDays;
    gFoodShelfDays = [](const std::string& id) { return id == "berries" ? 2 : 0; };
    Inventory inv;
    inv.addAmount("berries", 2, 0.0f, true, 5000); // (#3802) explicit ticks: carried as-is
    EXPECT_EQ(inv.grid()[0].centi, 200);
    EXPECT_EQ(inv.grid()[0].freshLeft, 5000) << "not the full 2 days: it came from a chest that aged it";
    inv.addAmount("berries", 2); // default: computed as before, merged by amount
    EXPECT_EQ(inv.grid()[0].freshLeft, 74500) << "(200 * 5000 + 200 * 144000) / 400";
    inv.addAmount("stone", 5);
    EXPECT_EQ(inv.grid()[1].freshLeft, -1) << "non-food default: untracked as before";
    gFoodShelfDays = saved;
}

namespace {
uint32_t HoldPack(Inventory& inv, PackTable& table, int tier, int cell) {
    const uint32_t n = table.create(tier);
    inv.packs = &table;
    inv.grid()[cell] = InvSlot{ "pouch", 100 };
    inv.grid()[cell].data = ItemData::SetInt("", "pk", (int)n);
    return n;
}
void FillGridWithDirt(Inventory& inv, std::initializer_list<int> except) {
    for (int i = 0; i < Inventory::kSlots; ++i)
        if (std::find(except.begin(), except.end(), i) == except.end()) inv.grid()[i] = InvSlot{ "dirt", 100 };
}
}

TEST_F(InventoryTest, PickupsSortIntoOpenPacksFirstInCellOrder) {
    Inventory inv; PackTable table;
    HoldPack(inv, table, 0, 0);
    const uint32_t backpack = HoldPack(inv, table, 1, Inventory::kGrid);
    (void)backpack;
    FillGridWithDirt(inv, { 0, Inventory::kGrid });
    for (int i = 0; i < 39; ++i) table.packs[table.packs.begin()->first].cells[i] = { "stone", 10000, -1 };
    EXPECT_EQ(inv.addAmount("stone", 150), 0.0);
    EXPECT_EQ(inv.count("stone"), 39 * 100 + 150); // the 39 pre-filled cells plus the 150 picked up
    EXPECT_EQ(table.packs.begin()->second.cells[39].centi, 10000);
    EXPECT_EQ(table.packs.rbegin()->second.cells[0].centi, 5000);
}

TEST_F(InventoryTest, PickupOverflowAfterPacksFull) {
    Inventory inv; PackTable table;
    const uint32_t n = HoldPack(inv, table, 0, 0);
    FillGridWithDirt(inv, { 0 });
    for (PackCell& c : table.packs[n].cells) c = { "stone", kPackCellUnits * 100, -1 };
    EXPECT_EQ(inv.addAmount("stone", 5), 5.0);
    EXPECT_TRUE(inv.overflowed);
}

TEST_F(InventoryTest, BulkPickupWithThreePacksStaysFast) {
    Inventory inv; PackTable table;
    HoldPack(inv, table, 3, 0);
    HoldPack(inv, table, 0, 1);
    HoldPack(inv, table, 0, 2);
    FillGridWithDirt(inv, { 0, 1, 2 });
    const auto start = std::chrono::steady_clock::now();
    for (int i = 0; i < 500; ++i) EXPECT_EQ(inv.addAmount("stone", 20), 0.0);
    const auto elapsed = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::steady_clock::now() - start).count();
    EXPECT_EQ(inv.count("stone"), 10000);
    EXPECT_LT(elapsed, 2000);
}

TEST_F(InventoryTest, PackTakeStaysInGrid) {
    Inventory inv; PackTable table;
    const uint32_t first = HoldPack(inv, table, 0, 0);
    const uint32_t second = HoldPack(inv, table, 0, 1);
    table.packs[first].cells[0] = { "stone", 6000, -1 };
    FillGridWithDirt(inv, { 0, 1 }); // no empty grid slot: room() for stone is 0, so the take must refuse
    EXPECT_FALSE(inv.packTake(first, 0, 60));
    EXPECT_EQ(table.packs[first].cells[0].id, "stone");
    EXPECT_EQ(table.packs[first].cells[0].centi, 6000);
    for (const PackCell& c : table.packs[second].cells) EXPECT_TRUE(c.id.empty());
}

namespace {
uint32_t HoldAgePack(Inventory& inv, PackTable& table, int tier, int cell) {
    const uint32_t n = table.create(tier);
    inv.packs = &table;
    inv.grid()[cell] = InvSlot{ "pouch", 100 };
    inv.grid()[cell].data = ItemData::SetInt("", "pk", (int)n);
    return n;
}
}

TEST_F(InventoryTest, PackFoodSpoilsLikeGridFood) {
    Inventory inv; PackTable table;
    const uint32_t n = HoldAgePack(inv, table, 0, 0);
    table.packs[n].cells[0] = { "berries", 200, 100 };
    inv.spoil(150);
    EXPECT_EQ(table.packs[n].cells[0].id, "rot");
    EXPECT_EQ(table.packs[n].cells[0].freshLeft, -1);
    EXPECT_EQ(table.packs[n].cells[0].centi, 200);
    table.packs[n].cells[0] = { "berries", 200, 100 };
    inv.spoil(50);
    EXPECT_EQ(table.packs[n].cells[0].freshLeft, 50);
    EXPECT_EQ(table.packs[n].cells[0].id, "berries");
}

TEST_F(InventoryTest, PackFoodAgeMirrorNeverRots) {
    Inventory inv; PackTable table;
    const uint32_t n = HoldAgePack(inv, table, 0, 0);
    table.packs[n].cells[0] = { "berries", 200, 30 };
    inv.ageMirror(100);
    EXPECT_EQ(table.packs[n].cells[0].freshLeft, 1);
    EXPECT_EQ(table.packs[n].cells[0].id, "berries");
}

// (#3665) The tier-9 machine hull is IV (8192 V): the id, the name and every recipe say iv_hull.
TEST(ItemDBData, IvHullReplacesEvHull) {
    ItemDB db;
    ASSERT_TRUE(db.load("resources/data/items.txt", "resources/data/recipes.txt"));
    ASSERT_NE(db.find("iv_hull"), nullptr) << "(#3665) the IV machine hull loads";
    EXPECT_EQ(db.find("iv_hull")->name, "IV machine hull");
    EXPECT_EQ(db.find("ev_hull"), nullptr) << "(#3665) the EV hull id is gone";
    for (const Recipe& r : db.recipes()) {
        EXPECT_NE(r.output, "ev_hull") << "(#3665) no recipe outputs ev_hull";
        for (const auto& in : r.inputs) EXPECT_NE(in.first, "ev_hull") << "(#3665) no recipe inputs ev_hull";
    }
    const ItemDef* fr = db.find("fusion_reactor");
    ASSERT_NE(fr, nullptr) << "(#3665) the fusion reactor loads";
    EXPECT_NE(fr->description.find("8192"), std::string::npos) << "(#3665) the fusion reactor is an IV (8192 V) generator";
}

// (#1279) The belt asteroids' ores= profiles and WeightedOreAt's hash: the cinder line of bodies.txt (20/40/15/10/15).
namespace {
std::vector<BodyOreWeight> BeltOreProfile() {
    return { { "ice", 20 }, { "nickel_iron_ore", 40 }, { "platinum_ore", 15 }, { "iridium_ore", 10 }, { "cobalt_ore", 15 } };
}
}

// (#1279) Same 48 m cell and same seed, twice in a row: the pick is one id (the hash is deterministic), always a profile id.
TEST(BeltOres, WeightedOreIsDeterministicPerCell) {
    const std::vector<BodyOreWeight> prof = BeltOreProfile();
    std::set<std::string> allowed;
    for (const BodyOreWeight& o : prof) allowed.insert(o.id);
    for (int x = 0; x < 10; ++x) {
        for (int y = 0; y < 5; ++y) {
            const Vector3 cell = { (x + 0.5f) * 48.0f, (y + 0.5f) * 48.0f, 24.0f }; // one deposit, 48 m across
            const std::string first = WeightedOreAt(cell, 7u, prof);
            const std::string again = WeightedOreAt(cell, 7u, prof);
            EXPECT_EQ(first, again) << "cell " << x << "," << y << " repeats";
            EXPECT_TRUE(allowed.count(first) != 0) << "cell " << x << "," << y << " picked " << first;
        }
    }
}

// (#1279) Over 10,000 cells the picks match the profile: every ore's share is within 4 percentage points of its weight.
TEST(BeltOres, WeightedOreSharesMatchWeights) {
    const std::vector<BodyOreWeight> prof = BeltOreProfile();
    std::map<std::string, int> hits;
    for (int x = 0; x < 216; ++x) {
        for (int y = 0; y < 47; ++y) {
            const Vector3 cell = { (x + 0.5f) * 48.0f, (y + 0.5f) * 48.0f, 24.0f };
            hits[WeightedOreAt(cell, 7u, prof)]++;
        }
    }
    for (const BodyOreWeight& o : prof) {
        const int count = hits[o.id];
        EXPECT_GE(count, 1) << o.id << " never comes up";
        EXPECT_LE(std::abs(count - o.weight * 100), 400) << o.id << " " << count << " of 10,000 cells, weight " << o.weight;
    }
}

// (#1279) Every belt asteroid in bodies.txt carries all five ores and weights summing to 100, as WeightedOreAt assumes.
TEST(BeltOres, BodiesFileBeltAsteroidsSumTo100) {
    SystemDef sys;
    ASSERT_TRUE(LoadSystemDef("resources/data/bodies.txt", sys));
    std::set<std::string> wanted = { "ice", "nickel_iron_ore", "platinum_ore", "iridium_ore", "cobalt_ore" };
    int withOres = 0;
    for (const BodyDef& b : sys.bodies) {
        if (b.ores.empty()) continue;
        ++withOres;
        int sum = 0;
        std::set<std::string> ids;
        for (const BodyOreWeight& o : b.ores) { sum += o.weight; ids.insert(o.id); }
        EXPECT_EQ(sum, 100) << b.name << " weights sum to 100";
        EXPECT_EQ(ids, wanted) << b.name << " carries the five belt ores";
    }
    EXPECT_EQ(withOres, 6) << "cinder, hollow, anvil, quarry, reach, haven";
}
#endif
