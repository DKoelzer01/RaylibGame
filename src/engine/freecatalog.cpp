#include "freecatalog.h"

#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>
#include <vector>

static std::vector<FreeKind> gFree;

bool FreeCatalog_Load(const char* path) {
    std::ifstream in(path);
    if (!in.is_open()) return false;

    std::vector<FreeKind> parsed;
    std::string line;
    while (std::getline(in, line)) {
        // Skip blank lines and comments (first non-space char is '#')
        size_t first = line.find_first_not_of(" \t\r");
        if (first == std::string::npos) continue;
        if (line[first] == '#') continue;

        // Split on whitespace
        std::istringstream iss(line);
        std::string name;
        if (!(iss >> name)) continue;

        FreeKind k{};
        k.name = name;

        bool hasItem = false, hasBox = false, hasCollide = false, hasLight = false, hasSlots = false;

        std::string token;
        while (iss >> token) {
            size_t eq = token.find('=');
            if (eq == std::string::npos) return false;
            std::string key = token.substr(0, eq);
            std::string val = token.substr(eq + 1);

            if (key == "item") {
                if (hasItem) return false;
                hasItem = true;
                k.item = val;
            } else if (key == "box") {
                if (hasBox) return false;
                hasBox = true;
                if (std::sscanf(val.c_str(), "%f,%f,%f", &k.box[0], &k.box[1], &k.box[2]) != 3) return false;
            } else if (key == "collide") {
                if (hasCollide) return false;
                hasCollide = true;
                if (val == "box") k.collide = true;
                else if (val == "none") k.collide = false;
                else return false;
            } else if (key == "light") {
                if (hasLight) return false;
                hasLight = true;
                char* end = nullptr;
                k.light = std::strtof(val.c_str(), &end);
                if (end != val.c_str() + val.size()) return false;
            } else if (key == "slots") {
                if (hasSlots) return false;
                hasSlots = true;
                char* end = nullptr;
                long v = std::strtol(val.c_str(), &end, 10);
                if (end != val.c_str() + val.size()) return false;
                k.slots = (int)v;
            } else {
                return false; // unknown key
            }
        }

        if (!hasItem || !hasBox || !hasCollide || !hasLight || !hasSlots) return false;
        parsed.push_back(k);
    }

    gFree.swap(parsed);
    return true;
}

int FreeCatalog_Count() {
    return (int)gFree.size();
}

const FreeKind* FreeCatalog_Get(int kind) {
    if (kind < 0 || kind >= (int)gFree.size()) return nullptr;
    return &gFree[kind];
}

int FreeCatalog_Find(const std::string& name) {
    for (int i = 0; i < (int)gFree.size(); ++i)
        if (gFree[i].name == name) return i;
    return -1;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"

TEST(FreeCatalog, Loads) {
    ASSERT_TRUE(FreeCatalog_Load("resources/data/free_objects.txt"));
    EXPECT_EQ(FreeCatalog_Count(), 6);
    EXPECT_EQ(FreeCatalog_Find("crate"), 0);
    EXPECT_EQ(FreeCatalog_Find("nope"), -1);
    const FreeKind* crate = FreeCatalog_Get(FreeCatalog_Find("crate"));
    ASSERT_NE(crate, nullptr);
    EXPECT_EQ(crate->item, "oak_planks");
    EXPECT_EQ(crate->slots, 8);
    EXPECT_TRUE(crate->collide);
    const FreeKind* lantern = FreeCatalog_Get(FreeCatalog_Find("lantern"));
    ASSERT_NE(lantern, nullptr);
    EXPECT_EQ(lantern->light, 8.0f);
    EXPECT_FALSE(lantern->collide);
    EXPECT_EQ(FreeCatalog_Get(6), nullptr);
}
#endif
