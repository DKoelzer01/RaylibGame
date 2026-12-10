#include "structplan.h"
#include "animals.h"

#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

namespace {

// Build the vocabulary once (function-local static in an anonymous-namespace helper).
const SpVocab& BuildVocab() {
    static const SpVocab vocab = []() -> SpVocab {
        SpVocab v;
        // Materials from plots.h
        for (int i = 0; i < BuildMaterialCount(); ++i) {
            v.materials.push_back(GetBuildMaterial(i).item);
        }
        // Loot tables from resources/data/loot.txt
        FILE* f = fopen("resources/data/loot.txt", "r");
        if (f) {
            char line[1024];
            while (fgets(line, sizeof line, f)) {
                line[strcspn(line, "\r\n")] = 0;
                if (line[0] == '#') continue;
                // Skip empty lines
                bool empty = true;
                for (const char* c = line; *c; ++c) { if (*c != ' ') { empty = false; break; } }
                if (empty) continue;
                // Split on '|': first field is the table name (trimmed of spaces)
                const char* bar = strchr(line, '|');
                std::string firstField = bar ? std::string(line, bar - line) : std::string(line);
                // Trim leading spaces
                size_t start = 0;
                while (start < firstField.size() && firstField[start] == ' ') ++start;
                // Trim trailing spaces
                size_t end = firstField.size();
                while (end > start && firstField[end - 1] == ' ') --end;
                std::string name = firstField.substr(start, end - start);
                if (!name.empty()) v.lootTables.push_back(name);
            }
            fclose(f);
        }
        // Species from animals.h
        for (const auto& pair : Animals_SpeciesList()) {
            v.species.push_back(pair.first);
        }
        return v;
    }();
    return vocab;
}

bool InList(const std::vector<std::string>& list, const std::string& s) {
    for (const auto& item : list) if (item == s) return true;
    return false;
}

void SpCheckV2(const StructPlan& p, std::vector<SpIssue>& out);

void SpCheckV2(const StructPlan& p, std::vector<SpIssue>& out) {
    // Building must exist in building_kinds.txt
    const StructKind* k = StructKind_Get(p.building);
    if (!k) {
        out.push_back({ "V2", "building " + p.building + " is not in building_kinds.txt" });
        return;
    }

    // Culture must exist in building_styles.txt
    const BuildingStyle* st = StructStyle_Get(p.culture);
    if (!st) {
        out.push_back({ "V2", "culture " + p.culture + " is not in building_styles.txt" });
        return;
    }

    // Culture must be listed for the building kind
    if (!InList(k->cultures, p.culture)) {
        out.push_back({ "V2", "culture " + p.culture + " is not listed for building " + p.building });
    }

    // Storeys must be within kind's range
    if (p.storeys < k->storeysMin || p.storeys > k->storeysMax) {
        out.push_back({ "V2", "storeys " + std::to_string(p.storeys) + " is outside "
            + std::to_string(k->storeysMin) + ".." + std::to_string(k->storeysMax)
            + " for " + p.building });
    }

    // Size must be enabled
    if (!StructKind_SizeEnabled(p.size)) {
        out.push_back({ "V2", "size " + p.size + " is not enabled" });
    }

    // Form must be a form of the culture's style (skip when list is empty)
    if (!st->forms.empty()) {
        bool found = false;
        for (const auto& f : st->forms) { if (f.first == p.form) { found = true; break; } }
        if (!found) out.push_back({ "V2", "form " + p.form + " is not a form of " + p.culture });
    }

    // Roof must be a roof of the culture's style (skip when list is empty)
    if (!st->roofs.empty()) {
        bool found = false;
        for (const auto& r : st->roofs) { if (r.first == p.roofV2) { found = true; break; } }
        if (!found) out.push_back({ "V2", "roof " + p.roofV2 + " is not a roof of " + p.culture });
    }

    // Each feature must be a feature of the culture's style (skip when list is empty)
    if (!st->features.empty()) {
        for (const auto& feat : p.features) {
            bool found = false;
            for (const auto& f : st->features) { if (f.first == feat) { found = true; break; } }
            if (!found) out.push_back({ "V2", "feature " + feat + " is not a feature of " + p.culture });
        }
    }

    // Room count: 1 to 12
    if (p.rooms.empty() || (int)p.rooms.size() > 12) {
        out.push_back({ "V2", "a v2 plan needs 1 to 12 rooms, got " + std::to_string((int)p.rooms.size()) });
    }

    // Room ids must be "r" + sequential number; floor check
    for (size_t i = 0; i < p.rooms.size(); ++i) {
        const std::string expected = "r" + std::to_string(i + 1);
        if (p.rooms[i].id != expected) {
            out.push_back({ "V2", "room " + p.rooms[i].id + " must be " + expected + ", in order" });
        }
        if (p.rooms[i].floor >= p.storeys) {
            out.push_back({ "V2", "room " + p.rooms[i].id + " is on floor "
                + std::to_string(p.rooms[i].floor) + ", the plan has "
                + std::to_string(p.storeys) + " storeys" });
        }
    }

    // Build set of room ids for reference checks
    std::vector<std::string> roomIds;
    for (const auto& room : p.rooms) roomIds.push_back(room.id);

    auto roomExists = [&](const std::string& id) -> bool {
        return InList(roomIds, id);
    };

    // Link end references: neither "outside" nor a valid room id
    for (const auto& link : p.links) {
        if (link.a != "outside" && !roomExists(link.a)) {
            out.push_back({ "V2", "room " + link.a + " does not exist" });
        }
        if (link.b != "outside" && !roomExists(link.b)) {
            out.push_back({ "V2", "room " + link.b + " does not exist" });
        }
    }

    // Reachability: BFS from "outside" (same model as v1 V1)
    {
        bool hasOutside = false;
        for (const auto& link : p.links) {
            if (link.a == "outside" || link.b == "outside") { hasOutside = true; break; }
        }
        if (hasOutside) {
            std::vector<std::string> reached;
            for (const auto& link : p.links) {
                if (link.a == "outside" && roomExists(link.b)) {
                    if (!InList(reached, link.b)) reached.push_back(link.b);
                }
                if (link.b == "outside" && roomExists(link.a)) {
                    if (!InList(reached, link.a)) reached.push_back(link.a);
                }
            }
            bool changed = true;
            while (changed) {
                changed = false;
                for (const auto& link : p.links) {
                    bool aReached = InList(reached, link.a);
                    bool bReached = InList(reached, link.b);
                    if (aReached && !bReached && roomExists(link.b)) {
                        reached.push_back(link.b);
                        changed = true;
                    } else if (bReached && !aReached && roomExists(link.a)) {
                        reached.push_back(link.a);
                        changed = true;
                    }
                }
            }
            for (const auto& room : p.rooms) {
                if (!InList(reached, room.id)) {
                    out.push_back({ "V2", "connected: room " + room.id + " is not reachable from outside" });
                }
            }
        }
    }
}

} // namespace

const SpVocab& StructPlan_Vocab() {
    return BuildVocab();
}

void StructPlan_CheckPlan(const StructPlan& p, std::vector<SpIssue>& out) {
    if (p.version == 2) { SpCheckV2(p, out); return; }

    const SpVocab& vocab = StructPlan_Vocab();

    // --- V0 ---

    // wallMat and floorMat must be valid build materials
    if (BuildMaterialForItem(p.wallMat.c_str()) < 0) {
        out.push_back({ "V0", "material " + p.wallMat + " is not a build material" });
    }
    if (BuildMaterialForItem(p.floorMat.c_str()) < 0) {
        out.push_back({ "V0", "material " + p.floorMat + " is not a build material" });
    }

    // Each loot table must exist in loot.txt
    for (const auto& loot : p.loots) {
        if (!InList(vocab.lootTables, loot.table)) {
            out.push_back({ "V0", "loot table " + loot.table + " is not in loot.txt" });
        }
    }

    // Each guard species must exist in animals.txt
    for (const auto& guard : p.guards) {
        if (!InList(vocab.species, guard.species)) {
            out.push_back({ "V0", "guard species " + guard.species + " is not in animals.txt" });
        }
    }

    // Duplicate room ids: emit once per repeated id at its second occurrence
    {
        std::vector<std::string> seen;
        for (const auto& room : p.rooms) {
            if (InList(seen, room.id)) {
                out.push_back({ "V0", "duplicate room id " + room.id });
            } else {
                seen.push_back(room.id);
            }
        }
    }

    // Build set of room ids for reference checks
    std::vector<std::string> roomIds;
    for (const auto& room : p.rooms) roomIds.push_back(room.id);

    auto roomExists = [&](const std::string& id) -> bool {
        return InList(roomIds, id);
    };

    // Room references: links a and b (skip "outside"), damages, loots, cacheRoom, hooks
    for (const auto& link : p.links) {
        if (link.a != "outside" && !roomExists(link.a)) {
            out.push_back({ "V0", "room " + link.a + " does not exist" });
        }
        if (link.b != "outside" && !roomExists(link.b)) {
            out.push_back({ "V0", "room " + link.b + " does not exist" });
        }
    }
    for (const auto& dmg : p.damages) {
        if (!roomExists(dmg.room)) {
            out.push_back({ "V0", "room " + dmg.room + " does not exist" });
        }
    }
    for (const auto& loot : p.loots) {
        if (!roomExists(loot.room)) {
            out.push_back({ "V0", "room " + loot.room + " does not exist" });
        }
    }
    if (!p.cacheRoom.empty() && !roomExists(p.cacheRoom)) {
        out.push_back({ "V0", "room " + p.cacheRoom + " does not exist" });
    }
    for (const auto& hook : p.hooks) {
        if (!roomExists(hook.room)) {
            out.push_back({ "V0", "room " + hook.room + " does not exist" });
        }
    }

    // Room floor check: floor >= p.floors
    for (const auto& room : p.rooms) {
        if (room.floor >= p.floors) {
            out.push_back({ "V0", "room " + room.id + " is on floor " + std::to_string(room.floor) + ", plan has " + std::to_string(p.floors) + " floors" });
        }
    }

    // Link self-join: a == b
    for (const auto& link : p.links) {
        if (link.a == link.b) {
            out.push_back({ "V0", "link " + link.a + " " + link.b + " joins a room to itself" });
        }
    }

    // Link floor checks: both ends must be existing rooms (skip "outside" or missing room)
    for (const auto& link : p.links) {
        if (link.a == "outside" || link.b == "outside") continue;
        if (!roomExists(link.a) || !roomExists(link.b)) continue;
        // Find the rooms
        int floorA = -1, floorB = -1;
        for (const auto& room : p.rooms) {
            if (room.id == link.a) floorA = room.floor;
            if (room.id == link.b) floorB = room.floor;
        }
        if (floorA < 0 || floorB < 0) continue;
        if (link.type == SpLinkType::Ladder) {
            if (floorA - floorB != 1 && floorB - floorA != 1) {
                out.push_back({ "V0", "ladder link " + link.a + " " + link.b + " must join adjacent floors" });
            }
        } else {
            if (floorA != floorB) {
                out.push_back({ "V0", "link " + link.a + " " + link.b + " must join rooms on the same floor" });
            }
        }
    }

    // --- V1 (connected) ---
    {
        // Check if any link mentions "outside"
        bool hasOutside = false;
        for (const auto& link : p.links) {
            if (link.a == "outside" || link.b == "outside") { hasOutside = true; break; }
        }
        if (!hasOutside) {
            out.push_back({ "V1", "connected: no link to outside" });
        } else {
            // BFS/flood-fill from "outside" over links
            std::vector<std::string> reached;
            // Seed: the other side of each "outside" link if it's a room
            for (const auto& link : p.links) {
                if (link.a == "outside" && roomExists(link.b)) {
                    if (!InList(reached, link.b)) reached.push_back(link.b);
                }
                if (link.b == "outside" && roomExists(link.a)) {
                    if (!InList(reached, link.a)) reached.push_back(link.a);
                }
            }
            // Spread through links (BFS)
            bool changed = true;
            while (changed) {
                changed = false;
                for (const auto& link : p.links) {
                    bool aReached = InList(reached, link.a);
                    bool bReached = InList(reached, link.b);
                    if (aReached && !bReached && roomExists(link.b)) {
                        reached.push_back(link.b);
                        changed = true;
                    } else if (bReached && !aReached && roomExists(link.a)) {
                        reached.push_back(link.a);
                        changed = true;
                    }
                }
            }
            // Each room not reached, in plan order
            for (const auto& room : p.rooms) {
                if (!InList(reached, room.id)) {
                    out.push_back({ "V1", "connected: room " + room.id + " is not reachable from outside" });
                }
            }
        }
    }

    // --- V1b (area) ---
    for (int k = 0; k < p.floors; ++k) {
        int n = 0;
        for (const auto& room : p.rooms) {
            if (room.floor == k) n += room.w * room.h;
        }
        int m = p.footW * p.footH;
        if (n > m) {
            out.push_back({ "V1b", "area: floor " + std::to_string(k) + " rooms need " + std::to_string(n) + " cells, footprint has " + std::to_string(m) });
        }
    }
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {

// The smallest plan every check starts from: one floor, two rooms, one link to outside, nothing else to complain about.
std::string BasePlan() {
    return "plan 1\n"
           "name Test plan\n"
           "kind ruin\n"
           "biomes Meadow\n"
           "style stone_brick oak_planks\n"
           "footprint 24 20\n"
           "floors 1\n"
           "roof none\n"
           "story test \"a simple test plan used by the checks\"\n"
           "room a 0 8 8 entry\n"
           "room b 0 8 8 hall\n"
           "link outside a door\n"
           "link a b open\n";
}

} // namespace

TEST(StructPlanCheck, Disconnected) {
    // Without the a-b link, room b has no way in from outside.
    const std::string text =
        "plan 1\n"
        "name Test plan\n"
        "kind ruin\n"
        "biomes Meadow\n"
        "style stone_brick oak_planks\n"
        "footprint 24 20\n"
        "floors 1\n"
        "roof none\n"
        "story test \"a simple test plan used by the checks\"\n"
        "room a 0 8 8 entry\n"
        "room b 0 8 8 hall\n"
        "link outside a door\n";
    StructPlan p;
    std::string err;
    ASSERT_TRUE(StructPlan_Parse(text, p, err));
    std::vector<SpIssue> issues;
    StructPlan_CheckPlan(p, issues);
    ASSERT_EQ(issues.size(), 1u);
    EXPECT_EQ(issues[0].validator, "V1");
    EXPECT_EQ(issues[0].message, "connected: room b is not reachable from outside");
}

TEST(StructPlanCheck, UnknownLootTable) {
    const std::string text = BasePlan() + "loot a missing_table\n";
    StructPlan p;
    std::string err;
    ASSERT_TRUE(StructPlan_Parse(text, p, err));
    std::vector<SpIssue> issues;
    StructPlan_CheckPlan(p, issues);
    ASSERT_EQ(issues.size(), 1u);
    EXPECT_EQ(issues[0].validator, "V0");
    EXPECT_EQ(issues[0].message, "loot table missing_table is not in loot.txt");
}

TEST(StructPlanCheck, Area) {
    // Two 8x8 rooms (128 cells) on one floor do not fit an 8x8 footprint (64 cells).
    const std::string text =
        "plan 1\n"
        "name Test plan\n"
        "kind ruin\n"
        "biomes Meadow\n"
        "style stone_brick oak_planks\n"
        "footprint 8 8\n"
        "floors 1\n"
        "roof none\n"
        "story test \"a simple test plan used by the checks\"\n"
        "room a 0 8 8 entry\n"
        "room b 0 8 8 hall\n"
        "link outside a door\n"
        "link a b open\n";
    StructPlan p;
    std::string err;
    ASSERT_TRUE(StructPlan_Parse(text, p, err));
    std::vector<SpIssue> issues;
    StructPlan_CheckPlan(p, issues);
    ASSERT_EQ(issues.size(), 1u);
    EXPECT_EQ(issues[0].validator, "V1b");
    EXPECT_EQ(issues[0].message, "area: floor 0 rooms need 128 cells, footprint has 64");
}

TEST(StructPlanCheck, ExamplePlan) {
    // The parser's own example plan, with the guard species fixed up: animals.txt has no wolf.
    const char* kExample =
        "plan 1\n"
        "name Collapsed granary of the river folk\n"
        "kind ruin\n"
        "biomes Meadow Forest Savanna\n"
        "style stone_brick oak_planks\n"
        "footprint 24 20\n"
        "floors 2\n"
        "roof none\n"
        "story granary \"Built by @culture to hold the valley grain; emptied after @fall.\"\n"
        "room hall 0 12 10 entry\n"
        "room store 0 10 10 storage\n"
        "room side 0 8 10 hearth\n"
        "room loft 1 12 10 sleeping\n"
        "link outside hall door\n"
        "link hall store door\n"
        "link hall side open\n"
        "link hall loft ladder\n"
        "damage store collapsed 0.6 fact=@fall\n"
        "damage loft burnt 0.4\n"
        "decay 0.3\n"
        "bury 0.25\n"
        "loot store ruin_common\n"
        "cache loft small\n"
        "guard thornback 2\n"
        "hook hall journal @founder\n";
    StructPlan p;
    std::string err;
    ASSERT_TRUE(StructPlan_Parse(kExample, p, err));
    std::vector<SpIssue> issues;
    StructPlan_CheckPlan(p, issues);
    EXPECT_TRUE(issues.empty());
}

TEST(StructPlanCheck, V2Refs) {
    // Scan kinds for the first whose culture has a style with at least one form, roof, feature.
    const char* kindNames[] = { "cottage", "hall", "hab", "depot", "temple", "workshop" };
    std::string kind, culture, form, roof, feature;
    int storeys = 1;
    for (const char* kn : kindNames) {
        const StructKind* k = StructKind_Get(kn);
        if (!k) continue;
        for (const auto& c : k->cultures) {
            const BuildingStyle* st = StructStyle_Get(c);
            if (!st) continue;
            kind = kn;
            culture = c;
            storeys = k->storeysMin;
            form = st->forms.empty() ? "" : st->forms[0].first;
            roof = st->roofs.empty() ? "" : st->roofs[0].first;
            feature = st->features.empty() ? "" : st->features[0].first;
            break;
        }
        if (!kind.empty()) break;
    }
    ASSERT_FALSE(kind.empty());

    // Build the base v2 plan text from the data (never hardcoded style names).
    auto buildText = [&](const std::string& extra) -> std::string {
        std::string t = "plan 2\n";
        t += "name Test v2 plan\n";
        t += "building " + kind + "\n";
        t += "culture " + culture + "\n";
        t += "size small\n";
        t += "storeys " + std::to_string(storeys) + "\n";
        if (!form.empty()) t += "form " + form + "\n";
        if (!roof.empty()) t += "roof " + roof + "\n";
        if (!feature.empty()) t += "feature " + feature + "\n";
        t += "room r1 hall L 0\n";
        t += "room r2 shrine M 0\n";
        t += "link outside r1 door\n";
        t += "link r1 r2 open\n";
        t += extra;
        return t;
    };

    // Baseline: 0 issues
    {
        const std::string text = buildText("");
        StructPlan p;
        std::string err;
        ASSERT_TRUE(StructPlan_Parse(text, p, err)) << err;
        std::vector<SpIssue> issues;
        StructPlan_CheckPlan(p, issues);
        EXPECT_EQ(issues.size(), 0u) << "baseline should have 0 issues";
    }

    // Bad roof: replace the roof line with "roof nosuchroof"
    {
        std::string text = buildText("");
        // Replace the roof line (find it and replace)
        size_t pos = text.find("roof ");
        if (pos != std::string::npos) {
            size_t end = text.find('\n', pos);
            text = text.substr(0, pos) + "roof nosuchroof\n" + text.substr(end + 1);
        } else {
            // No roof line existed; add one
            text += "roof nosuchroof\n";
        }
        StructPlan p;
        std::string err;
        ASSERT_TRUE(StructPlan_Parse(text, p, err)) << err;
        std::vector<SpIssue> issues;
        StructPlan_CheckPlan(p, issues);
        ASSERT_EQ(issues.size(), 1u);
        EXPECT_EQ(issues[0].validator, "V2");
    }

    // Room on floor >= storeys: add "room r3 shrine M <storeys>" and "link r1 r3 open"
    {
        const std::string text = buildText(
            "room r3 shrine M " + std::to_string(storeys) + "\n"
            "link r1 r3 open\n"
        );
        StructPlan p;
        std::string err;
        ASSERT_TRUE(StructPlan_Parse(text, p, err)) << err;
        std::vector<SpIssue> issues;
        StructPlan_CheckPlan(p, issues);
        ASSERT_EQ(issues.size(), 1u);
        EXPECT_EQ(issues[0].validator, "V2");
    }

    // Link to nonexistent room: add "link r1 zz open"
    {
        const std::string text = buildText("link r1 zz open\n");
        StructPlan p;
        std::string err;
        ASSERT_TRUE(StructPlan_Parse(text, p, err)) << err;
        std::vector<SpIssue> issues;
        StructPlan_CheckPlan(p, issues);
        ASSERT_EQ(issues.size(), 1u);
        EXPECT_EQ(issues[0].validator, "V2");
    }

    // Unreachable room: add "room r3 shrine M 0" with no link to it
    {
        const std::string text = buildText("room r3 shrine M 0\n");
        StructPlan p;
        std::string err;
        ASSERT_TRUE(StructPlan_Parse(text, p, err)) << err;
        std::vector<SpIssue> issues;
        StructPlan_CheckPlan(p, issues);
        ASSERT_EQ(issues.size(), 1u);
        EXPECT_EQ(issues[0].validator, "V2");
    }
}

#endif // RAYLIBGAME_UNIT_TESTS
