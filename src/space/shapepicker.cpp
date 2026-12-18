// (#3406 slice 1, shape picker chunk 2) The panel's data model: pure session state over plots.h's shape list.
#include "shapepicker.h"
#include "plots.h" // kShapes, kShapeCount, PartType, PartName
#include <algorithm>
#include <cstring>
#include <cctype>

namespace ShapePicker {

namespace {

std::vector<int> favourites;
std::vector<int> recent;
char search[64] = { 0 };
Cat category = Cat::All;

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

TEST(ShapePickerLogic, SearchIsACaseInsensitiveSubstring) {
    Reset();
    SetSearch("BEAM");
    EXPECT_EQ(Visible(), (std::vector<int>{4, 5, 6}));
    SetSearch("pane");
    EXPECT_EQ(Visible(), (std::vector<int>{9}));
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
#endif
