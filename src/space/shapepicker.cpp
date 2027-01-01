// (#3406 slice 1, shape picker chunk 2) The panel's data model: pure session state over plots.h's shape list.
#include "shapepicker.h"
#include "plots.h" // kShapes, kShapeCount, PartType, PartName
#include "shapeinfo.h" // the hover text: dimensions and cost
#include "imgui.h"
#include "buildtool.h" // extern BuildToolState& buildTool; int part
#include "hotbar.h" // kHotbarSlots
#include "inventory.h"
#include <algorithm>
#include <cstring>
#include <cstdlib>
#include <cctype>
#include <map>

namespace ShapePicker {

namespace {

std::vector<int> favourites;
std::vector<int> recent;
std::map<int, std::string> hotbarShapes;
char search[64] = { 0 };
Cat category = Cat::All;

bool open = false;   // the panel is showing (a quick view while the key is held, or pinned open)
bool pinned = false; // the panel stays open after the key is released
float heldSec = 0.0f; // seconds the ShapePicker key has been held this press (s)
bool wasHeld = false; // the key was held on the previous frame: detects press and release edges
int focus = -1;

int ShapeIndexOfName(const char* name) {
    for (int i = 0; i < kShapeCount; ++i) {
        if (strcmp(PartName(kShapes[i]), name) == 0) return i;
    }
    return -1;
}

bool ContainsCaseInsensitive(const char* name, const char* needle) {
    if (!*needle) return true;
    // Prefix match with word boundary: name starts with needle followed by non-alnum or end.
    // "beam" matches "beam 1 m" (space after), "pane" matches "pane" (end) but not "panel" (n after).
    const char* q = name;
    const char* r = needle;
    while (*q && *r && std::tolower((unsigned char)*q) == std::tolower((unsigned char)*r)) {
        ++q; ++r;
    }
    if (*r) return false; // didn't match entire needle
    // Check word boundary: next char in name must not be alphanumeric
    return (!*q || !std::isalnum((unsigned char)*q));
}

} // namespace

const char* CatName(Cat c) {
    switch (c) {
        case Cat::All: return "All";
        case Cat::Recent: return "Recent";
        case Cat::Favourites: return "Favourites";
        case Cat::Structure: return "Structure";
        case Cat::Walls: return "Walls";
        case Cat::Trim: return "Trim";
        case Cat::Windows: return "Windows";
        case Cat::Posts: return "Posts";
        case Cat::Roofs: return "Roofs";
        case Cat::Count: break;
    }
    return "";
}

// (#3406) A tile's label: the name of the shape at this kShapes index, not of (PartType)index.
const char* TileName(int shapeIndex) { return PartName(kShapes[shapeIndex]); }

std::string HoverText(int shapeIndex, int material) {
    return std::string(TileName(shapeIndex)) + "\nsize (m) " + ShapeInfo::Line(kShapes[shapeIndex], material);
}

Cat CategoryOf(int shapeIndex) {
    switch (shapeIndex) {
        case 0: case 1: return Cat::Structure;
        case 2: case 3: case 18: return Cat::Roofs; // 18: the valley roof (#3727)
        case 4: case 5: case 6: return Cat::Trim;
        case 7: case 8: return Cat::Walls;
        case 9: return Cat::Windows;
        case 10: return Cat::Posts;
        default: return Cat::All;
    }
}

void Reset() {
    favourites.clear();
    recent.clear();
    hotbarShapes.clear();
    search[0] = 0;
    category = Cat::All;
    open = false;
    pinned = false;
    focus = -1;
    heldSec = 0.0f;
    wasHeld = false;
}

bool IsOpen() { return open; }
bool IsPinned() { return pinned; }

void Frame(const PlayerInput& in, bool buildActive, float dt) {
    if (!buildActive) {
        // Build mode went away (menu, dead, loading): the panel cannot stay up.
        open = false;
        pinned = false;
    } else {
        const bool held = in.down(Act::ShapePicker);
        if (held && !wasHeld) {
            // First frame of a new press: start from a clean view of every shape.
            SetSearch("");
            SetCategory(Cat::All);
            focus = -1;
        }
        if (held) {
            open = true; // the quick view while held; stays open when pinned
            heldSec += dt;
        } else if (wasHeld) { // release edge
            if (heldSec < 0.3f) { // quick tap (under 0.3 s): pin it, or unpin what a tap pinned
                if (pinned) {
                    pinned = false;
                    open = false;
                } else {
                    pinned = true;
                }
            } else {
                open = false; // release after a hold closes
                pinned = false;
            }
            heldSec = 0.0f;
        }
        wasHeld = held;
    }
}

void SetCategory(Cat c) { category = c; }
Cat Category() { return category; }

void SetSearch(const char* s) {
    if (strcmp(search, s ? s : "") != 0) {
        std::strncpy(search, s ? s : "", sizeof(search) - 1);
        search[sizeof(search) - 1] = 0;
        focus = -1;
    }
}
const char* Search() { return search; }
std::vector<int> Visible() {
    std::vector<int> indices;
    switch (category) {
        case Cat::All:
            for (int i = 0; i < kShapeCount; ++i) indices.push_back(i);
            break;
        case Cat::Recent:
            indices = recent;
            break;
        case Cat::Favourites:
            indices = favourites;
            break;
        default:
            for (int i = 0; i < kShapeCount; ++i)
                if (CategoryOf(i) == category) indices.push_back(i);
            break;
    }
    // Apply search filter (empty search keeps all)
    if (!search[0]) return indices;
    std::vector<int> shown;
    for (int i : indices)
        if (ContainsCaseInsensitive(PartName(kShapes[i]), search)) shown.push_back(i);
    return shown;
}

bool IsFavourite(int shapeIndex) {
    return std::find(favourites.begin(), favourites.end(), shapeIndex) != favourites.end();
}

bool ToggleFavourite(int shapeIndex) {
    auto it = std::find(favourites.begin(), favourites.end(), shapeIndex);
    if (it != favourites.end()) {
        favourites.erase(it);
        return false;
    }
    favourites.push_back(shapeIndex);
    return true;
}

std::vector<int> Recent() { return recent; }

void NotePicked(int shapeIndex) {
    auto it = std::find(recent.begin(), recent.end(), shapeIndex);
    if (it != recent.end()) recent.erase(it);
    recent.insert(recent.begin(), shapeIndex);
    if (recent.size() > 8) recent.pop_back();
}

std::vector<int> CycleOrder() {
    std::vector<int> fav = favourites;
    std::sort(fav.begin(), fav.end());
    for (int r : recent)
        if (std::find(fav.begin(), fav.end(), r) == fav.end()) fav.push_back(r);
    if (fav.empty())
        for (int i = 0; i < kShapeCount; ++i) fav.push_back(i);
    return fav;
}

int NextInCycle(int currentShape, int dir) {
    const std::vector<int> order = CycleOrder();
    const int n = (int)order.size();
    auto it = std::find(order.begin(), order.end(), currentShape);
    if (it == order.end()) return dir > 0 ? order.front() : order.back();
    const int k = (int)(it - order.begin());
    return order[((k + (dir > 0 ? 1 : n - 1)) % n)];
}

void CycleList(int dir) {
    int cur = -1;
    for (int i = 0; i < kShapeCount; ++i) if ((int)kShapes[i] == buildTool.part) cur = i;
    const int next = NextInCycle(cur, dir);
    buildTool.part = (int)kShapes[next];
    const int sel = Hotbar_Selected();
    if (!HotbarShape(sel).empty()) BindSlot(sel, TileName(next)); // (#3406) a deliberate change on a bound slot rebinds it
}

std::string FavouritesLine() {
    if (favourites.empty()) return "";
    std::vector<int> fav = favourites;
    std::sort(fav.begin(), fav.end());
    std::string s = "favourites";
    for (int i : fav) s += " " + std::to_string(i);
    return s + "\n";
}

bool LoadFavouritesLine(const char* tok, FILE* f) {
    if (strcmp(tok, "favourites") != 0) return false;
    char rest[256] = {};
    favourites.clear();
    if (!fgets(rest, sizeof(rest), f)) return true;
    for (const char* p = rest; *p;) {
        char* end = nullptr;
        const long v = strtol(p, &end, 10);
        if (end == p) break;
        if (v >= 0 && v < kShapeCount && !IsFavourite((int)v)) favourites.push_back((int)v);
        p = end;
    }
    return true;
}

void BindSlot(int slot, const char* partName) {
    if (slot < 0 || slot >= kHotbarSlots || !partName || ShapeIndexOfName(partName) < 0) return;
    hotbarShapes[slot] = partName;
}

const std::string& HotbarShape(int slot) {
    auto it = hotbarShapes.find(slot);
    static const std::string empty;
    return it != hotbarShapes.end() ? it->second : empty;
}

void ApplySlotShape(int slot) {
    int idx = ShapeIndexOfName(HotbarShape(slot).c_str());
    if (idx >= 0) {
        buildTool.part = (int)kShapes[idx];
    }
}

void HotbarShapeSave(FILE* f) {
    for (const auto& kv : hotbarShapes) {
        fprintf(f, "hotbarshape %d %s\n", kv.first, kv.second.c_str());
    }
}

bool LoadHotbarShapeLine(const char* tok, FILE* f) {
    if (strcmp(tok, "hotbarshape") != 0) return false;
    int slot = -1;
    if (fscanf(f, " %d", &slot) != 1) { // malformed: drop the rest of the line so it is not read as tokens
        char junk[256];
        if (fgets(junk, sizeof(junk), f)) {
            while (!strchr(junk, '\n') && fgets(junk, sizeof(junk), f)) {}
        }
        return true;
    }
    // Consume the rest of the line, which holds the part name (may contain spaces).
    char line[128];
    if (!fgets(line, sizeof(line), f)) return true;
    char* name = line;
    while (*name == ' ') ++name;
    size_t len = strlen(name);
    while (len > 0 && (name[len - 1] == '\r' || name[len - 1] == '\n' || name[len - 1] == ' ')) {
        name[--len] = '\0';
    }
    if (slot >= 0 && slot < kHotbarSlots && ShapeIndexOfName(name) >= 0) {
        hotbarShapes[slot] = name;
    }
    return true;
}

int Pick(int shapeIndex) { NotePicked(shapeIndex); return (int)kShapes[shapeIndex]; }

int Focus() {
    int n = (int)Visible().size();
    if (n == 0 || focus < 0) return -1;
    return std::min(focus, n - 1);
}

void MoveFocus(int step) {
    int n = (int)Visible().size();
    if (n == 0) {
        focus = -1;
    } else if (focus < 0) {
        focus = step < 0 ? n - 1 : 0;
    } else {
        focus = ((focus + step) % n + n) % n;
    }
}

int PickFocused() {
    std::vector<int> vis = Visible();
    if (vis.empty()) return -1;
    int f = Focus();
    int picked = Pick(vis[f >= 0 ? f : 0]);
    buildTool.part = picked;
    return picked;
}

void Close() {
    open = false;
    pinned = false;
}

std::vector<CarriedMaterial> CarriedMaterials(const std::unordered_map<std::string, int>& owned) {
    std::vector<CarriedMaterial> out;
    std::map<std::string, bool> seen; // one entry per item: stone_brick is several material indices
    for (int i = 0; i < BuildMaterialCount(); ++i) {
        const BuildMaterial& m = GetBuildMaterial(i);
        if (seen[m.item]) continue;
        seen[m.item] = true;
        auto it = owned.find(m.item);
        if (it == owned.end() || it->second <= 0) continue;
        out.push_back(CarriedMaterial{ m.item, m.name, it->second });
    }
    std::sort(out.begin(), out.end(), [](const CarriedMaterial& a, const CarriedMaterial& b) {
        if (a.count != b.count) return a.count > b.count;
        return a.name < b.name; // deterministic tie-break
    });
    if ((int)out.size() > 5) out.resize(5); // the row holds at most 5
    return out;
}

int MaterialIndexForItem(const char* item, int current) {
    if (!item || !*item) return -1;
    if (current >= 0 && current < BuildMaterialCount() && std::strcmp(GetBuildMaterial(current).item, item) == 0) return current;
    return BuildMaterialForItem(item);
}

void PickMaterial(const char* item) {
    const int idx = MaterialIndexForItem(item, buildTool.material);
    if (idx >= 0) buildTool.material = idx;
}

void Draw() {
    if (!IsOpen()) return;

    ImGui::SetNextWindowPos(ImGui::GetMainViewport()->GetCenter(), ImGuiCond_Appearing, ImVec2(0.5f, 0.5f));
    ImGui::Begin("Shapes", nullptr, ImGuiWindowFlags_AlwaysAutoResize);

    // Chip row
    for (int c = 0; c < (int)Cat::Count; ++c) {
        if (c == (int)Category()) {
            ImGui::PushStyleColor(ImGuiCol_Button, ImVec4(0.25f, 0.5f, 0.25f, 1.0f));
            if (ImGui::SmallButton(CatName((Cat)c))) SetCategory((Cat)c);
            ImGui::PopStyleColor();
        } else {
            if (ImGui::SmallButton(CatName((Cat)c))) SetCategory((Cat)c);
        }
        if (c < (int)Cat::Count - 1) ImGui::SameLine();
    }

    // Search box
    static char buf[64];
    static bool synced = false, wasOpen = false;
    if (IsOpen() && !wasOpen) synced = false;
    wasOpen = IsOpen();
    if (!synced) {
        std::strncpy(buf, Search(), 63);
        buf[63] = 0;
        synced = true;
    }
    ImGui::InputTextWithHint("##shapesearch", "search shapes", buf, sizeof(buf));
    const bool searchActive = ImGui::IsItemActive();
    SetSearch(buf);
    if (ImGui::IsKeyPressed(ImGuiKey_Enter) && !Visible().empty()) {
        if (searchActive) buildTool.part = Pick(Visible().front());
        else PickFocused();
    }
    if (!searchActive) {
        if (ImGui::IsKeyPressed(ImGuiKey_LeftArrow)) MoveFocus(-1);
        if (ImGui::IsKeyPressed(ImGuiKey_RightArrow)) MoveFocus(1);
        if (ImGui::IsKeyPressed(ImGuiKey_UpArrow)) MoveFocus(-6);
        if (ImGui::IsKeyPressed(ImGuiKey_DownArrow)) MoveFocus(6);
    }
    if (ImGui::IsKeyPressed(ImGuiKey_Escape)) Close();

    // Tiles, 6 per row
    auto vis = Visible();
    for (int n = 0, i = 0; n < (int)vis.size(); ++n, ++i) {
        int idx = vis[n];
        const char* label = TileName(idx);
        if ((int)kShapes[idx] == buildTool.part) {
            ImGui::PushStyleColor(ImGuiCol_Button, ImVec4(0.25f, 0.5f, 0.25f, 1.0f));
            if (ImGui::SmallButton(label)) { buildTool.part = Pick(idx); BindSlot(Hotbar_Selected(), TileName(idx)); } // (#3406) picking binds too.
            ImGui::PopStyleColor();
        } else {
            if (n == Focus()) {
                ImGui::PushStyleColor(ImGuiCol_Button, ImVec4(0.2f, 0.35f, 0.6f, 1.0f));
                if (ImGui::SmallButton(label)) { buildTool.part = Pick(idx); BindSlot(Hotbar_Selected(), TileName(idx)); }
                ImGui::PopStyleColor();
            } else {
                if (ImGui::SmallButton(label)) { buildTool.part = Pick(idx); BindSlot(Hotbar_Selected(), TileName(idx)); }
            }
        }
        if (ImGui::IsItemHovered()) ImGui::SetTooltip("%s", HoverText(idx, buildTool.material).c_str()); // (#3406 item 5)
        ImGui::SameLine();
        char lbl[32];
        snprintf(lbl, sizeof(lbl), "%s##fav%d", IsFavourite(idx) ? "star on" : "star", idx);
        if (IsFavourite(idx)) {
            ImGui::PushStyleColor(ImGuiCol_Button, ImVec4(0.6f, 0.5f, 0.1f, 1.0f));
            if (ImGui::SmallButton(lbl)) ToggleFavourite(idx);
            ImGui::PopStyleColor();
        } else {
            if (ImGui::SmallButton(lbl)) ToggleFavourite(idx);
        }
        if (n % 6 != 5) ImGui::SameLine();
    }
    if (vis.size() % 6 != 0) ImGui::NewLine(); // end a partial last row, or the separator below starts beside its last tile

    // (#3406 item 9) the carried build materials: what the player can build with now
    {
        const std::vector<CarriedMaterial> carried = CarriedMaterials(inventory.all());
        if (!carried.empty()) {
            ImGui::Separator();
            ImGui::Text("Carrying:");
            ImGui::SameLine();
            for (size_t i = 0; i < carried.size(); ++i) {
                const bool selected = MaterialIndexForItem(carried[i].item.c_str(), buildTool.material) == buildTool.material;
                const std::string label = carried[i].name + " x" + std::to_string(carried[i].count) + "##mat" + carried[i].item;
                if (selected) ImGui::PushStyleColor(ImGuiCol_Button, ImVec4(0.25f, 0.5f, 0.25f, 1.0f));
                if (ImGui::SmallButton(label.c_str())) PickMaterial(carried[i].item.c_str());
                if (selected) ImGui::PopStyleColor();
                if (i + 1 < carried.size()) ImGui::SameLine();
            }
        }
    }

    ImGui::End();
}

} // namespace ShapePicker

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

using namespace ShapePicker;

TEST(ShapePickerLogic, EveryShapeHasACategory) {
    Reset();
    EXPECT_EQ(CategoryOf(0), Cat::Structure);
    EXPECT_EQ(CategoryOf(1), Cat::Structure);
    EXPECT_EQ(CategoryOf(2), Cat::Roofs);
    EXPECT_EQ(CategoryOf(3), Cat::Roofs);
    EXPECT_EQ(CategoryOf(4), Cat::Trim);
    EXPECT_EQ(CategoryOf(5), Cat::Trim);
    EXPECT_EQ(CategoryOf(6), Cat::Trim);
    EXPECT_EQ(CategoryOf(7), Cat::Walls);
    EXPECT_EQ(CategoryOf(8), Cat::Walls);
    EXPECT_EQ(CategoryOf(9), Cat::Windows);
    EXPECT_EQ(CategoryOf(10), Cat::Posts);
    EXPECT_EQ(CategoryOf(ShapeIndexOfName("valley roof")), Cat::Roofs); // (#3727)
}

TEST(ShapePickerLogic, TileNameIsTheKShapesEntryName) {
    EXPECT_STREQ(TileName(7), "slab");                  // kShapes[7] is PartType::Slab
    EXPECT_STREQ(TileName(7), PartName(PartType::Slab));
    EXPECT_STRNE(TileName(7), PartName((PartType)7));   // the old bug: raw index cast
    EXPECT_STREQ(TileName(0), "cube");
    EXPECT_STREQ(TileName(10), "post");
}

TEST(ShapePickerLogic, HoverTextHasNameDimsAndHeldMaterialCost) {
    EXPECT_EQ(HoverText(0, 0), "cube\nsize (m) 0.5 x 0.5 x 0.5, cost 1 stone_brick");
    EXPECT_EQ(HoverText(7, 6), "slab\nsize (m) 0.5 x 0.5 x 0.5, cost 1 oak_planks"); // 6 = oak planks
}

TEST(ShapePickerLogic, SearchIsACaseInsensitiveWordPrefix) {
    Reset();
    SetSearch("BEAM");
    EXPECT_EQ(Visible(), (std::vector<int>{4, 5, 6}));
    SetSearch("pane");
    EXPECT_EQ(Visible(), (std::vector<int>{9, 14}));
    SetSearch("zzz");
    EXPECT_EQ(Visible(), (std::vector<int>{}));
    SetSearch("");
    EXPECT_EQ((int)Visible().size(), kShapeCount);
}

TEST(ShapePickerLogic, RecentKeepsEightNewestFirstNoDuplicates) {
    Reset();
    for (int i = 0; i <= 9; ++i) NotePicked(i);
    NotePicked(0);
    EXPECT_EQ(Recent(), (std::vector<int>{0, 9, 8, 7, 6, 5, 4, 3}));
}

TEST(ShapePickerLogic, FavouriteTogglesAndShowsInItsCategory) {
    Reset();
    EXPECT_TRUE(ToggleFavourite(3));
    EXPECT_TRUE(IsFavourite(3));
    SetCategory(Cat::Favourites);
    EXPECT_EQ(Visible(), (std::vector<int>{3}));
    EXPECT_FALSE(ToggleFavourite(3));
    EXPECT_EQ(Visible(), (std::vector<int>{}));
}

TEST(ShapePickerCycle, FallsBackToEveryShapeWhenListsEmpty) {
    Reset();
    EXPECT_EQ((int)CycleOrder().size(), kShapeCount);
    EXPECT_EQ(NextInCycle(0, 1), 1);
    EXPECT_EQ(NextInCycle(0, -1), kShapeCount - 1);
    EXPECT_EQ(NextInCycle(kShapeCount - 1, 1), 0);
}

TEST(ShapePickerCycle, CyclesFavouritesThenRecentOnly) {
    Reset();
    ToggleFavourite(7); ToggleFavourite(2);
    NotePicked(5); NotePicked(7); // 7 is both: listed once
    EXPECT_EQ(CycleOrder(), (std::vector<int>{2, 7, 5}));
    EXPECT_EQ(NextInCycle(2, 1), 7);
    EXPECT_EQ(NextInCycle(5, 1), 2);
    EXPECT_EQ(NextInCycle(2, -1), 5);
    EXPECT_EQ(NextInCycle(9, 1), 2);  // not in the list: enter at the ends
    EXPECT_EQ(NextInCycle(9, -1), 5);
}

TEST(ShapePickerCycle, WheelCycleDoesNotNoteRecent) {
    Reset();
    ToggleFavourite(3); ToggleFavourite(7);
    buildTool.part = (int)kShapes[3];
    CycleList(1);
    EXPECT_EQ(buildTool.part, (int)kShapes[7]);
    EXPECT_TRUE(Recent().empty());
}

TEST(ShapePickerSave, FavouritesLineRoundTripsAscending) {
    Reset();
    EXPECT_EQ(FavouritesLine(), "");
    ToggleFavourite(7); ToggleFavourite(2);
    EXPECT_EQ(FavouritesLine(), "favourites 2 7\n");
    const char* path = "shapepicker_fav_test.tmp";
    FILE* w = fopen(path, "wb"); ASSERT_TRUE(w);
    fputs("favourites 2 7\nfavourites_x 1\n", w); fclose(w);
    Reset();
    NotePicked(4);
    FILE* r = fopen(path, "rb"); ASSERT_TRUE(r);
    char tok[64] = {};
    ASSERT_EQ(fscanf(r, "%63s", tok), 1);
    EXPECT_TRUE(LoadFavouritesLine(tok, r));
    EXPECT_TRUE(IsFavourite(2)); EXPECT_TRUE(IsFavourite(7));
    EXPECT_EQ(Recent(), (std::vector<int>{4})) << "Recent is session-only";
    ASSERT_EQ(fscanf(r, "%63s", tok), 1);
    EXPECT_FALSE(LoadFavouritesLine(tok, r)) << "another token is not ours";
    fclose(r); remove(path);
}

TEST(ShapePickerSave, OldFileWithoutTheLineLoadsNone) {
    Reset();
    ToggleFavourite(1);
    EXPECT_FALSE(LoadFavouritesLine("hotbar", stdin));
    EXPECT_TRUE(IsFavourite(1)) << "untouched until a favourites line is read";
    Reset();
    EXPECT_EQ(FavouritesLine(), "");
}

TEST(ShapePickerState, TapPinsLongHoldCloses) {
    Reset();
    PlayerInput in; in.hold(Act::ShapePicker);
    Frame(in, true, 0.05f); Frame(PlayerInput(), true, 0.05f); // quick tap
    EXPECT_TRUE(IsOpen()); EXPECT_TRUE(IsPinned());
    Frame(in, true, 0.05f); Frame(PlayerInput(), true, 0.05f); // second tap unpins
    EXPECT_FALSE(IsOpen()); EXPECT_FALSE(IsPinned());
    PlayerInput in3; in3.hold(Act::ShapePicker);
    Frame(in3, true, 0.5f); Frame(PlayerInput(), true, 0.5f); // hold >= 0.3 s: release closes
    EXPECT_FALSE(IsOpen());
    Frame(in3, true, 0.5f); // still held: the quick view is open
    EXPECT_TRUE(IsOpen());
    Frame(PlayerInput(), false, 0.0f); // build mode off closes it
    EXPECT_FALSE(IsOpen());
}

TEST(ShapePickerPick, PickReturnsThePartTypeAndRecordsRecent) {
    Reset();
    EXPECT_EQ(Pick(7), (int)PartType::Slab);  // kShapes[7] is Slab
    EXPECT_EQ(Pick(2), (int)PartType::Slope); // kShapes[2] is Slope
    std::vector<int> r = Recent();
    ASSERT_EQ(r.size(), 2u);
    EXPECT_EQ(r[0], 2);
    EXPECT_EQ(r[1], 7);
}

TEST(ShapePickerFocus, MoveFocusWrapsAndClamps) {
    Reset();
    EXPECT_EQ(Focus(), -1);
    MoveFocus(1);
    EXPECT_EQ(Focus(), 0);
    MoveFocus(2);
    EXPECT_EQ(Focus(), 2);
    SetSearch("pane");
    MoveFocus(1);
    EXPECT_EQ(Focus(), 0);
    MoveFocus(-1);
    EXPECT_EQ(Focus(), 1);
    SetSearch("zzz");
    EXPECT_EQ(Focus(), -1);
}

TEST(ShapePickerFocus, EnterPicksTheFocusedTile) {
    Reset();
    buildTool.part = (int)PartType::Cube;
    SetSearch("pane");
    MoveFocus(1);
    EXPECT_EQ(PickFocused(), (int)kShapes[9]);
    EXPECT_EQ(buildTool.part, (int)kShapes[9]);
    EXPECT_EQ(Recent().front(), 9);
    Reset();
    EXPECT_EQ(PickFocused(), (int)kShapes[0]);
    SetSearch("zzz");
    EXPECT_EQ(PickFocused(), -1);
}

TEST(ShapePickerFocus, CloseShutsAPinnedPanel) {
    Reset();
    PlayerInput in; in.hold(Act::ShapePicker);
    Frame(in, true, 0.05f); Frame(PlayerInput(), true, 0.05f);
    EXPECT_TRUE(IsPinned());
    Close();
    EXPECT_FALSE(IsOpen());
    EXPECT_FALSE(IsPinned());
}

TEST(ShapePickerHotbarShape, LinesRoundTripAscending) {
    Reset();
    BindSlot(3, "slab");
    BindSlot(0, "beam 1 m");
    BindSlot(10, "slab");
    BindSlot(1, "nonsense");
    EXPECT_EQ(HotbarShape(10), "");
    EXPECT_EQ(HotbarShape(1), "");
    const char* path = "shapepicker_hotbarshape_test.tmp";
    FILE* w = fopen(path, "wb"); ASSERT_TRUE(w);
    HotbarShapeSave(w);
    fclose(w);
    FILE* r1 = fopen(path, "rb"); ASSERT_TRUE(r1);
    char line[256];
    bool seen0 = false, seen3 = false;
    while (fgets(line, sizeof(line), r1)) {
        if (strcmp(line, "hotbarshape 0 beam 1 m\n") == 0) {
            EXPECT_FALSE(seen3) << "0 must come before 3";
            seen0 = true;
        } else if (strcmp(line, "hotbarshape 3 slab\n") == 0) {
            EXPECT_TRUE(seen0) << "3 must come after 0";
            seen3 = true;
        }
    }
    EXPECT_TRUE(seen0);
    EXPECT_TRUE(seen3);
    fclose(r1);
    Reset();
    FILE* r = fopen(path, "rb"); ASSERT_TRUE(r);
    char tok[64] = {};
    int loaded = 0;
    while (fscanf(r, "%63s", tok) == 1) {
        if (LoadHotbarShapeLine(tok, r)) ++loaded;
    }
    EXPECT_EQ(loaded, 2);
    EXPECT_EQ(HotbarShape(0), "beam 1 m");
    EXPECT_EQ(HotbarShape(3), "slab");
    EXPECT_FALSE(LoadHotbarShapeLine("favourites", stdin));
    fclose(r);
    remove(path);
    Reset();
}

TEST(ShapePickerHotbarShape, CyclingOnABoundSlotRebindsIt) {
    Reset();
    const int sel = Hotbar_Selected();
    ToggleFavourite(3); ToggleFavourite(7);
    buildTool.part = (int)kShapes[3];
    CycleList(1);
    EXPECT_EQ(HotbarShape(sel), "") << "an unbound slot stays unbound";
    BindSlot(sel, TileName(3));
    buildTool.part = (int)kShapes[3];
    CycleList(1);
    EXPECT_EQ(HotbarShape(sel), TileName(7)) << "a bound slot follows the cycled shape";
    Reset();
}

TEST(ShapePickerHotbarShape, ApplySetsTheBoundShapeOnly) {
    Reset();
    buildTool.part = (int)kShapes[0];
    BindSlot(2, "post");
    ApplySlotShape(2);
    EXPECT_EQ(buildTool.part, (int)PartType::Post);
    ApplySlotShape(5);
    EXPECT_EQ(buildTool.part, (int)PartType::Post);
    BindSlot(2, "slab");
    ApplySlotShape(2);
    EXPECT_EQ(buildTool.part, (int)PartType::Slab);
    Reset();
}

TEST(ShapePickerMaterials, SortsByCountDescThenNameAsc) {
    std::unordered_map<std::string, int> owned = {{"iron_plate",10},{"glass",7},{"maple_planks",5},{"oak_planks",5}};
    auto result = CarriedMaterials(owned);
    ASSERT_EQ(result.size(), 4u);
    EXPECT_EQ(result[0].item, "iron_plate");
    EXPECT_EQ(result[0].name, "Iron");
    EXPECT_EQ(result[0].count, 10);
    EXPECT_EQ(result[1].item, "glass");
    EXPECT_EQ(result[1].name, "Glass");
    EXPECT_EQ(result[1].count, 7);
    EXPECT_EQ(result[2].item, "maple_planks");
    EXPECT_EQ(result[2].name, "Maple");
    EXPECT_EQ(result[2].count, 5);
    EXPECT_EQ(result[3].item, "oak_planks");
    EXPECT_EQ(result[3].name, "Oak");
    EXPECT_EQ(result[3].count, 5);
}

TEST(ShapePickerMaterials, DedupesSharedItemsAndSkipsZeroOrUnknown) {
    std::unordered_map<std::string, int> owned = {{"stone_brick",4},{"zzz_not_a_material",9},{"glass",0}};
    auto result = CarriedMaterials(owned);
    ASSERT_EQ(result.size(), 1u);
    EXPECT_EQ(result[0].item, "stone_brick");
    EXPECT_EQ(result[0].name, "Stone brick");
    EXPECT_EQ(result[0].count, 4);
    std::unordered_map<std::string, int> empty;
    EXPECT_TRUE(CarriedMaterials(empty).empty());
}

TEST(ShapePickerMaterials, CapsAtFiveEntries) {
    std::unordered_map<std::string, int> owned = {
        {"stone_brick",1},{"iron_plate",1},{"glass",1},
        {"oak_planks",1},{"birch_planks",1},{"maple_planks",1},{"pine_planks",1}
    };
    auto result = CarriedMaterials(owned);
    ASSERT_EQ(result.size(), 5u);
    for (const auto& cm : result) EXPECT_EQ(cm.count, 1);
    EXPECT_EQ(result[0].name, "Birch");
    EXPECT_EQ(result[1].name, "Glass");
    EXPECT_EQ(result[2].name, "Iron");
    EXPECT_EQ(result[3].name, "Maple");
    EXPECT_EQ(result[4].name, "Oak");
}

TEST(ShapePickerMaterials, MaterialIndexForItemKeepsCurrentForSharedItem) {
    EXPECT_EQ(MaterialIndexForItem("stone_brick", 4), 4); // shared item: keep current slot
    EXPECT_EQ(MaterialIndexForItem("brick", 40), 40); // second brick slot kept
    EXPECT_EQ(MaterialIndexForItem("stone_brick", 2), 0); // other item: first stone_brick slot
    EXPECT_EQ(MaterialIndexForItem("brick", 0), 16); // first brick slot
    EXPECT_EQ(MaterialIndexForItem("glass", 99), 3); // out-of-range current
    EXPECT_EQ(MaterialIndexForItem("glass", -1), 3);
    EXPECT_EQ(MaterialIndexForItem("no_such_item", 0), -1);
    EXPECT_EQ(MaterialIndexForItem(nullptr, 0), -1);
}

TEST(ShapePickerMaterials, PickMaterialSetsBuildToolMaterial) {
    buildTool.material = 2; // iron_plate
    PickMaterial("stone_brick");
    EXPECT_EQ(buildTool.material, 0);
    buildTool.material = 4; // a stone_brick slot
    PickMaterial("stone_brick");
    EXPECT_EQ(buildTool.material, 4); // kept
    PickMaterial("no_such_item");
    EXPECT_EQ(buildTool.material, 4); // unknown: unchanged
}
#endif
