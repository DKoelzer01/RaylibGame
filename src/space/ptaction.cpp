#include "ptaction.h"
#include <string>
#include <vector>

namespace {

struct ComposedRow {
    const char* task;
    const char* cls;
    const char* head;
};

static const ComposedRow composedTable[] = {
    {"stone_pickaxe", "tool_pickaxe", "stone_pick_head"},
    {"bronze_pickaxe", "tool_pickaxe", "bronze_pick_head"}
};

static std::vector<std::string> handbook;

} // namespace

const std::vector<std::string>& PtAct_Handbook() {
    return handbook;
}

bool PtAct_Handbook_Append(const std::string& line) {
    if (handbook.size() >= 40) {
        return false;
    }
    handbook.push_back(line);
    return true;
}

bool PtAct_ComposedLookup(const std::string& task, std::string& cls, std::string& head) {
    for (const auto& row : composedTable) {
        if (task == row.task) {
            cls = row.cls;
            head = row.head;
            return true;
        }
    }
    return false;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(PtAct, ComposedTable) {
    std::string cls, head;
    EXPECT_TRUE(PtAct_ComposedLookup("stone_pickaxe", cls, head));
    EXPECT_EQ(cls, "tool_pickaxe");
    EXPECT_EQ(head, "stone_pick_head");
    
    EXPECT_TRUE(PtAct_ComposedLookup("bronze_pickaxe", cls, head));
    EXPECT_EQ(cls, "tool_pickaxe");
    EXPECT_EQ(head, "bronze_pick_head");
    
    EXPECT_FALSE(PtAct_ComposedLookup("dirt", cls, head));
}

TEST(PtAct, HandbookCap) {
    handbook.clear();
    for (int i = 0; i < 40; ++i) {
        EXPECT_TRUE(PtAct_Handbook_Append("line " + std::to_string(i)));
    }
    EXPECT_FALSE(PtAct_Handbook_Append("one too many"));
    EXPECT_EQ(handbook.size(), 40u);
}

#endif
