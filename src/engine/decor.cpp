#include "decor.h"

#include "plots.h" // PartType, Part: the placed decor part Decor_PartBreakTable reads

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <sstream>

// (#3244 E3) The decor catalog (resources/data/decor.txt): one "decor <name>" line per decoration,
// parsed like building_styles.txt (structstyle.cpp). Lazy-static: the table is read on first use and
// empty when the file is missing, so the game still runs without the data.
namespace {

const std::vector<DecorEntry>& BuildDecor() {
    static const std::vector<DecorEntry> entries = []() -> std::vector<DecorEntry> {
        std::vector<DecorEntry> list;
        FILE* f = fopen("resources/data/decor.txt", "r");
        if (!f) return list;
        char line[4096];
        while (fgets(line, sizeof line, f)) {
            // Strip trailing \r\n
            line[strcspn(line, "\r\n")] = 0;
            // Skip comments and blank lines
            if (line[0] == '#') continue;
            bool blank = true;
            for (const char* c = line; *c; ++c) { if (*c != ' ' && *c != '\t') { blank = false; break; } }
            if (blank) continue;

            // Tokenize on whitespace; "decor" is the line kind, the name comes second
            std::vector<std::string> tokens;
            std::istringstream iss(line);
            std::string tok;
            while (iss >> tok) tokens.push_back(tok);
            if (tokens.size() < 2 || tokens[0] != "decor") continue;

            DecorEntry e;
            e.name = tokens[1];

            // Parse key=value tokens
            for (size_t i = 2; i < tokens.size(); ++i) {
                const std::string& t = tokens[i];
                size_t eq = t.find('=');
                if (eq == std::string::npos) continue;
                std::string key = t.substr(0, eq);
                std::string val = t.substr(eq + 1);

                if (key == "tall") e.tall = (val == "1");
                else if (key == "item") e.item = val;
                else if (key == "count") e.count = std::atoi(val.c_str());
                else if (key == "model") e.model = (val == "-" ? std::string() : val);
                else if (key == "break") e.breakTable = (val == "-" ? std::string() : val);
                else if (key == "cultures") {
                    // Comma-separated list of culture names
                    std::stringstream cs(val);
                    std::string culture;
                    while (std::getline(cs, culture, ',')) { if (!culture.empty()) e.cultures.push_back(culture); }
                }
                // Unknown keys ignored
            }
            list.push_back(e);
        }
        fclose(f);
        return list;
    }();
    return entries;
}

const std::map<std::string, int>& BuildDecorIndex() {
    static const std::map<std::string, int> index = []() -> std::map<std::string, int> {
        std::map<std::string, int> map;
        const auto& entries = BuildDecor();
        for (size_t i = 0; i < entries.size(); ++i) map[entries[i].name] = (int)i;
        return map;
    }();
    return index;
}

} // namespace

int Decor_Count() {
    return (int)BuildDecor().size();
}

const DecorEntry* Decor_Get(int index) {
    const auto& entries = BuildDecor();
    if (index < 0 || index >= (int)entries.size()) return nullptr;
    return &entries[index];
}

int Decor_Find(const std::string& name) {
    const auto& index = BuildDecorIndex();
    auto it = index.find(name);
    if (it == index.end()) return -1;
    return it->second;
}

std::string Decor_PartBreakTable(const Part& p) {
    if (p.type != PartType::Decor && p.type != PartType::DecorTall) return "";
    const DecorEntry* e = Decor_Get(p.material);
    return e == nullptr ? std::string() : e->breakTable;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "unit_helpers.h"
#include "inventory.h"

// (#3244 E3) The catalog loads, every entry names a real item, and the wreck tables resolve.
TEST(Decor, CatalogItems) {
    UnitTest::EnsureItemDB();
    ASSERT_EQ(Decor_Count(), 24);
    for (int i = 0; i < Decor_Count(); ++i) {
        const DecorEntry* e = Decor_Get(i);
        ASSERT_NE(e, nullptr) << "index " << i;
        EXPECT_NE(itemDB.find(e->item), nullptr) << "decor.txt names an unknown item: " << e->item;
        EXPECT_GE(e->count, 1);
    }
    const int wreck = Decor_Find("boiler_wreck");
    ASSERT_NE(wreck, -1);
    EXPECT_EQ(Decor_Get(wreck)->breakTable, "machine_scrap");
    EXPECT_TRUE(Decor_Get(Decor_Find("statue"))->tall);
    EXPECT_FALSE(Decor_Get(Decor_Find("table"))->tall);
    EXPECT_EQ(Decor_Find("no_such_decor"), -1);
}
#endif // RAYLIBGAME_UNIT_TESTS
