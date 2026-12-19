// (#3406 slice 1, shape picker chunk 2) The panel's data model: pure session state over plots.h's shape list.
#include "shapepicker.h"
#include "plots.h" // kShapes, kShapeCount, PartType, PartName
#include "imgui.h"
#include "buildtool.h" // extern BuildToolState& buildTool; int part
#include <algorithm>
#include <cstring>
#include <cctype>

namespace ShapePicker {

namespace {

std::vector<int> favourites;
std::vector<int> recent;
char search[64] = { 0 };
Cat category = Cat::All;

bool open = false;   // the panel is showing (a quick view while the key is held, or pinned open)
bool pinned = false; // the panel stays open after the key is released
float heldSec = 0.0f; // seconds the ShapePicker key has been held this press (s)
bool wasHeld = false; // the key was held on the previous frame: detects press and release edges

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

Cat CategoryOf(int shapeIndex) {
    switch (shapeIndex) {
        case 0: case 1: return Cat::Structure;
        case 2: case 3: return Cat::Roofs;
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
    search[0] = 0;
    category = Cat::All;
    open = false;
    pinned = false;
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
    std::strncpy(search, s ? s : "", sizeof(search) - 1);
    search[sizeof(search) - 1] = 0;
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

int Pick(int shapeIndex) { NotePicked(shapeIndex); return (int)kShapes[shapeIndex]; }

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
    SetSearch(buf);
    if (ImGui::IsKeyPressed(ImGuiKey_Enter) && !Visible().empty())
        buildTool.part = Pick(Visible().front());

    // Tiles, 6 per row
    auto vis = Visible();
    for (int n = 0, i = 0; n < (int)vis.size(); ++n, ++i) {
        int idx = vis[n];
        const char* label = TileName(idx);
        if ((int)kShapes[idx] == buildTool.part) {
            ImGui::PushStyleColor(ImGuiCol_Button, ImVec4(0.25f, 0.5f, 0.25f, 1.0f));
            if (ImGui::SmallButton(label)) buildTool.part = Pick(idx);
            ImGui::PopStyleColor();
        } else {
            if (ImGui::SmallButton(label)) buildTool.part = Pick(idx);
        }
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
}

TEST(ShapePickerLogic, TileNameIsTheKShapesEntryName) {
    EXPECT_STREQ(TileName(7), "slab");                  // kShapes[7] is PartType::Slab
    EXPECT_STREQ(TileName(7), PartName(PartType::Slab));
    EXPECT_STRNE(TileName(7), PartName((PartType)7));   // the old bug: raw index cast
    EXPECT_STREQ(TileName(0), "cube");
    EXPECT_STREQ(TileName(10), "post");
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
#endif
