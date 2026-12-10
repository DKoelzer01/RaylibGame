#include "structplan.h"

#include <cstdio>
#include <string>
#include <tuple>
#include <vector>

namespace {

// The one word splitter of this file: every keyword branch takes its words from here, so no branch re-splits the line.
std::vector<std::string> SpWords(const std::string& s) {
    std::vector<std::string> words;
    size_t i = 0;
    while (i < s.size()) {
        while (i < s.size() && s[i] == ' ') ++i; // runs of spaces are one separator
        const size_t start = i;
        while (i < s.size() && s[i] != ' ') ++i;
        if (i > start) words.push_back(s.substr(start, i - start));
    }
    return words;
}

// "story ruin \"the text\"" -> the text between the first and last quote; false when there is no quoted pair.
bool SpQuoted(const std::string& s, std::string& text) {
    const size_t first = s.find('"');
    if (first == std::string::npos) return false;
    const size_t last = s.find('"', first + 1);
    if (last == std::string::npos) return false;
    text = s.substr(first + 1, last - first - 1);
    return true;
}

std::string SpTrim(const std::string& s) {
    const size_t a = s.find_first_not_of(" \t");
    if (a == std::string::npos) return "";
    return s.substr(a, s.find_last_not_of(" \t") - a + 1);
}

// Ints and floats come from std::stoi/std::stof, which throw on a non-number: a bad number is a bad line.
bool SpInt(const std::string& s, int& v) {
    try { v = std::stoi(s); } catch (const std::exception&) { return false; }
    return true;
}

bool SpFloat(const std::string& s, float& v) {
    try { v = std::stof(s); } catch (const std::exception&) { return false; }
    return true;
}

} // namespace

bool StructPlan_Parse(const std::string& text, StructPlan& out, std::string& err) {
    out = StructPlan{};
    err.clear();
    auto fail = [&](int n, const std::string& what) { err = "line " + std::to_string(n) + ": " + what; return false; };

    std::vector<std::string> lines; // physical lines, so n counts every line, blank and comment ones included
    {
        size_t start = 0;
        while (start <= text.size()) {
            const size_t nl = text.find('\n', start);
            std::string line = text.substr(start, nl == std::string::npos ? std::string::npos : nl - start);
            if (!line.empty() && line.back() == '\r') line.pop_back(); // CRLF files
            lines.push_back(line);
            if (nl == std::string::npos) break;
            start = nl + 1;
        }
    }

    bool seen = false;
    for (size_t k = 0; k < lines.size(); ++k) {
        const int n = (int)k + 1;
        const std::vector<std::string> all = SpWords(lines[k]);
        if (all.empty()) continue; // a blank line
        if (all[0] == "#") continue; // a comment
        const std::string& word = all[0];
        const size_t at = lines[k].find(word); // the keyword's own position: the rest is what follows it, spaces kept
        const std::string rest = lines[k].substr(at + word.size());
        const std::vector<std::string> w = SpWords(rest);

        if (word != "plan" && !seen) return fail(n, "expected \"plan 1\""); // nothing counts before the header
        if (word == "plan") {
            if (seen) return fail(n, "unknown keyword " + word); // the header comes first, once
            seen = true;
            const std::string v = SpTrim(rest);
            if (v != "1" && v != "2") return fail(n, "expected \"plan 1\"");
            out.version = (v == "2") ? 2 : 1;
            continue;
        }
        if (out.version == 2) { // plan 2: intent only (no footprint, no cell sizes); every line handled here
            if (word == "name") { out.name = SpTrim(rest); continue; } // the whole rest of the line, spaces included
            if (word == "building" || word == "culture" || word == "size" || word == "form") {
                if (w.size() != 1) return fail(n, "bad " + word);
                if (word == "building") out.building = w[0];
                else if (word == "culture") out.culture = w[0];
                else if (word == "size") out.size = w[0];
                else out.form = w[0];
                continue;
            }
            if (word == "feature") {
                if (w.size() != 1) return fail(n, "bad " + word);
                out.features.push_back(w[0]);
                continue;
            }
            if (word == "storeys") {
                if (w.size() != 1 || !SpInt(w[0], out.storeys)) return fail(n, "bad " + word);
                continue;
            }
            if (word == "roof") {
                if (w.size() != 1) return fail(n, "bad " + word);
                out.roofV2 = w[0];
                continue;
            }
            if (word == "story") {
                std::string story;
                if (w.empty() || !SpQuoted(rest, story)) return fail(n, "bad " + word);
                out.story = story;
                continue;
            }
            if (word == "room") {
                if (w.size() != 4) return fail(n, "bad " + word);
                if (w[2].size() != 1 || (w[2][0] != 'S' && w[2][0] != 'M' && w[2][0] != 'L')) return fail(n, "bad " + word);
                SpRoom room;
                room.id = w[0];
                room.tag = w[1];
                room.sizeClass = w[2][0];
                if (!SpInt(w[3], room.floor)) return fail(n, "bad " + word);
                out.rooms.push_back(room);
                continue;
            }
            if (word == "link") {
                if (w.size() != 3) return fail(n, "bad " + word);
                SpLinkType type;
                if (w[2] == "door") type = SpLinkType::Door;
                else if (w[2] == "open") type = SpLinkType::Open;
                else if (w[2] == "stair") type = SpLinkType::Ladder;
                else return fail(n, "bad " + word);
                SpLink link;
                link.a = w[0]; link.b = w[1]; link.type = type;
                out.links.push_back(link);
                continue;
            }
            if (word == "damage") {
                if (w.size() != 3 && w.size() != 4) return fail(n, "bad " + word);
                SpDamage damage;
                damage.room = w[0]; damage.kind = w[1];
                if (!SpFloat(w[2], damage.f)) return fail(n, "bad " + word);
                if (w.size() == 4) { // the 4th word is the resolved fact, "fact=<text>"
                    if (w[3].rfind("fact=", 0) != 0) return fail(n, "bad " + word);
                    damage.fact = w[3].substr(5);
                }
                out.damages.push_back(damage);
                continue;
            }
            return fail(n, "unknown keyword " + word);
        }
        if (word == "name") { out.name = SpTrim(rest); continue; } // the whole rest of the line, spaces included
        if (word == "kind") { if (w.empty()) return fail(n, "bad " + word); out.kind = w[0]; continue; }
        if (word == "biomes") {
            if (w.empty()) return fail(n, "bad " + word);
            for (const std::string& b : w) out.biomes.push_back(b);
            continue;
        }
        if (word == "style") {
            if (w.size() != 2) return fail(n, "bad " + word);
            out.wallMat = w[0]; out.floorMat = w[1];
            continue;
        }
        if (word == "footprint") {
            if (w.size() != 2 || !SpInt(w[0], out.footW) || !SpInt(w[1], out.footH)) return fail(n, "bad " + word);
            continue;
        }
        if (word == "floors") {
            if (w.size() != 1 || !SpInt(w[0], out.floors)) return fail(n, "bad " + word);
            continue;
        }
        if (word == "roof") {
            if (w.size() != 1 || (w[0] != "none" && w[0] != "flat")) return fail(n, "bad " + word);
            out.roof = w[0];
            continue;
        }
        if (word == "story") {
            std::string story;
            if (w.empty() || !SpQuoted(rest, story)) return fail(n, "bad " + word);
            out.purpose = w[0];
            out.story = story;
            continue;
        }
        if (word == "room") {
            if (w.size() != 5) return fail(n, "bad " + word);
            SpRoom room;
            room.id = w[0];
            if (!SpInt(w[1], room.floor) || !SpInt(w[2], room.w) || !SpInt(w[3], room.h)) return fail(n, "bad " + word);
            room.tag = w[4];
            out.rooms.push_back(room);
            continue;
        }
        if (word == "link") {
            if (w.size() != 3) return fail(n, "bad " + word);
            SpLinkType type;
            if (w[2] == "door") type = SpLinkType::Door;
            else if (w[2] == "open") type = SpLinkType::Open;
            else if (w[2] == "gate") type = SpLinkType::Gate;
            else if (w[2] == "ladder") type = SpLinkType::Ladder;
            else return fail(n, "bad " + word);
            SpLink link;
            link.a = w[0]; link.b = w[1]; link.type = type;
            out.links.push_back(link);
            continue;
        }
        if (word == "damage") {
            if (w.size() != 3 && w.size() != 4) return fail(n, "bad " + word);
            SpDamage damage;
            damage.room = w[0]; damage.kind = w[1];
            if (!SpFloat(w[2], damage.f)) return fail(n, "bad " + word);
            if (w.size() == 4) { // the 4th word is the resolved fact, "fact=<text>"
                if (w[3].rfind("fact=", 0) != 0) return fail(n, "bad " + word);
                damage.fact = w[3].substr(5);
            }
            out.damages.push_back(damage);
            continue;
        }
        if (word == "decay") {
            if (w.size() != 1 || !SpFloat(w[0], out.decay)) return fail(n, "bad " + word);
            continue;
        }
        if (word == "bury") {
            if (w.size() != 1 || !SpFloat(w[0], out.bury)) return fail(n, "bad " + word);
            continue;
        }
        if (word == "loot") {
            if (w.size() != 2) return fail(n, "bad " + word);
            SpLoot loot;
            loot.room = w[0]; loot.table = w[1];
            out.loots.push_back(loot);
            continue;
        }
        if (word == "cache") {
            if (w.size() != 2 || (w[1] != "small" && w[1] != "vault")) return fail(n, "bad " + word);
            out.cacheRoom = w[0]; out.cacheKind = w[1];
            continue;
        }
        if (word == "guard") {
            if (w.size() != 2) return fail(n, "bad " + word);
            SpGuard guard;
            guard.species = w[0];
            if (!SpInt(w[1], guard.count)) return fail(n, "bad " + word);
            out.guards.push_back(guard);
            continue;
        }
        if (word == "hook") {
            if (w.size() != 3) return fail(n, "bad " + word);
            SpHook hook;
            hook.room = w[0]; hook.journal = w[1]; hook.slot = w[2];
            out.hooks.push_back(hook);
            continue;
        }
        return fail(n, "unknown keyword " + word);
    }
    if (!seen) return fail(1, "expected \"plan 1\""); // a plan with no header is not a plan
    return true;
}

namespace {

bool SpRoomEq(const SpRoom& a, const SpRoom& b) {
    return std::tie(a.id, a.floor, a.w, a.h, a.tag, a.sizeClass) == std::tie(b.id, b.floor, b.w, b.h, b.tag, b.sizeClass);
}

bool SpLinkEq(const SpLink& a, const SpLink& b) {
    return std::tie(a.a, a.b, a.type) == std::tie(b.a, b.b, b.type);
}

bool SpDamageEq(const SpDamage& a, const SpDamage& b) {
    return std::tie(a.room, a.kind, a.fact, a.f) == std::tie(b.room, b.kind, b.fact, b.f);
}

bool SpLootEq(const SpLoot& a, const SpLoot& b) {
    return std::tie(a.room, a.table) == std::tie(b.room, b.table);
}

bool SpGuardEq(const SpGuard& a, const SpGuard& b) {
    return std::tie(a.species, a.count) == std::tie(b.species, b.count);
}

bool SpHookEq(const SpHook& a, const SpHook& b) {
    return std::tie(a.room, a.journal, a.slot) == std::tie(b.room, b.journal, b.slot);
}

// Generic vector comparison: same size, then element-wise with the per-element helper.
template <typename T, typename EqFn>
bool SpVecEq(const std::vector<T>& a, const std::vector<T>& b, EqFn eq) {
    if (a.size() != b.size()) return false;
    for (size_t i = 0; i < a.size(); ++i)
        if (!eq(a[i], b[i])) return false;
    return true;
}

} // namespace

bool operator==(const StructPlan& a, const StructPlan& b) {
    if (std::tie(a.version, a.name, a.kind, a.biomes, a.wallMat, a.floorMat,
                 a.footW, a.footH, a.floors, a.roof, a.purpose, a.story,
                 a.decay, a.bury, a.cacheRoom, a.cacheKind,
                 a.building, a.culture, a.size, a.form, a.roofV2, a.storeys, a.features)
        != std::tie(b.version, b.name, b.kind, b.biomes, b.wallMat, b.floorMat,
                    b.footW, b.footH, b.floors, b.roof, b.purpose, b.story,
                    b.decay, b.bury, b.cacheRoom, b.cacheKind,
                    b.building, b.culture, b.size, b.form, b.roofV2, b.storeys, b.features))
        return false;
    if (!SpVecEq(a.rooms, b.rooms, SpRoomEq)) return false;
    if (!SpVecEq(a.links, b.links, SpLinkEq)) return false;
    if (!SpVecEq(a.damages, b.damages, SpDamageEq)) return false;
    if (!SpVecEq(a.loots, b.loots, SpLootEq)) return false;
    if (!SpVecEq(a.guards, b.guards, SpGuardEq)) return false;
    if (!SpVecEq(a.hooks, b.hooks, SpHookEq)) return false;
    return true;
}

std::string StructPlan_Write(const StructPlan& p) {
    std::string out;
    if (p.version == 2) { // plan 2: intent only; the v1 footprint, cell sizes and style line are not written
        out += "plan 2\n";
        out += "name " + p.name + "\n";
        out += "building " + p.building + "\n";
        out += "culture " + p.culture + "\n";
        out += "size " + p.size + "\n";
        out += "storeys " + std::to_string(p.storeys) + "\n";
        out += "form " + p.form + "\n";
        out += "roof " + p.roofV2 + "\n";
        for (const auto& f : p.features) out += "feature " + f + "\n";
        for (const auto& r : p.rooms) {
            out += "room " + r.id + " " + r.tag + " " + std::string(1, r.sizeClass) + " " + std::to_string(r.floor) + "\n";
        }
        for (const auto& l : p.links) {
            const char* typeStr = "door";
            switch (l.type) {
                case SpLinkType::Door:   typeStr = "door"; break;
                case SpLinkType::Open:   typeStr = "open"; break;
                case SpLinkType::Gate:   typeStr = "gate"; break;
                case SpLinkType::Ladder: typeStr = "stair"; break;
            }
            out += "link " + l.a + " " + l.b + " " + typeStr + "\n";
        }
        if (!p.story.empty()) out += "story \"" + p.story + "\"\n";
        for (const auto& d : p.damages) {
            char buf[32];
            snprintf(buf, sizeof(buf), "%g", d.f); // "%g" keeps the value exact, so Write->Parse is lossless
            out += "damage " + d.room + " " + d.kind + " " + buf;
            if (!d.fact.empty()) out += " fact=" + d.fact;
            out += "\n";
        }
        return out;
    }
    out += "plan 1\n";
    out += "name " + p.name + "\n";
    out += "kind " + p.kind + "\n";
    // biomes joined with single spaces
    out += "biomes";
    for (size_t i = 0; i < p.biomes.size(); ++i) {
        out += " " + p.biomes[i];
    }
    out += "\n";
    out += "style " + p.wallMat + " " + p.floorMat + "\n";
    out += "footprint " + std::to_string(p.footW) + " " + std::to_string(p.footH) + "\n";
    out += "floors " + std::to_string(p.floors) + "\n";
    out += "roof " + p.roof + "\n";
    out += "story " + p.purpose + " \"" + p.story + "\"\n";

    for (const auto& r : p.rooms) {
        out += "room " + r.id + " " + std::to_string(r.floor) + " " + std::to_string(r.w) + " " + std::to_string(r.h) + " " + r.tag + "\n";
    }
    for (const auto& l : p.links) {
        const char* typeStr = "door";
        switch (l.type) {
            case SpLinkType::Door:   typeStr = "door"; break;
            case SpLinkType::Open:   typeStr = "open"; break;
            case SpLinkType::Gate:   typeStr = "gate"; break;
            case SpLinkType::Ladder: typeStr = "ladder"; break;
        }
        out += "link " + l.a + " " + l.b + " " + typeStr + "\n";
    }
    for (const auto& d : p.damages) {
        char buf[32];
        snprintf(buf, sizeof(buf), "%g", d.f); // "%g" keeps the value exact, so Write->Parse is lossless
        out += "damage " + d.room + " " + d.kind + " " + buf;
        if (!d.fact.empty()) out += " fact=" + d.fact;
        out += "\n";
    }
    if (p.decay > 0.f) {
        char buf[32];
        snprintf(buf, sizeof(buf), "%g", p.decay);
        out += "decay " + std::string(buf) + "\n";
    }
    if (p.bury > 0.f) {
        char buf[32];
        snprintf(buf, sizeof(buf), "%g", p.bury);
        out += "bury " + std::string(buf) + "\n";
    }
    for (const auto& l : p.loots) {
        out += "loot " + l.room + " " + l.table + "\n";
    }
    if (!p.cacheRoom.empty()) {
        out += "cache " + p.cacheRoom + " " + p.cacheKind + "\n";
    }
    for (const auto& g : p.guards) {
        out += "guard " + g.species + " " + std::to_string(g.count) + "\n";
    }
    for (const auto& h : p.hooks) {
        out += "hook " + h.room + " " + h.journal + " " + h.slot + "\n";
    }
    return out;
}

SpLimits StructPlan_Limits(const std::string&) {
    return SpLimits{};
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {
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
    "guard wolf 2\n"
    "hook hall journal @founder\n";
} // namespace

TEST(StructPlan, RoundTrip) {
    StructPlan p;
    std::string err;
    ASSERT_TRUE(StructPlan_Parse(kExample, p, err));
    EXPECT_EQ(err, "");

    std::string text = StructPlan_Write(p);
    StructPlan p2;
    ASSERT_TRUE(StructPlan_Parse(text, p2, err));
    EXPECT_EQ(p2, p);
}

TEST(StructPlan, ErrorLine) {
    StructPlan p;
    std::string err;
    EXPECT_FALSE(StructPlan_Parse("plan 1\nname Test\nfootprint 24 x\n", p, err));
    EXPECT_EQ(err, "line 3: bad footprint");
}

TEST(StructPlan, UnknownKeyword) {
    StructPlan p;
    std::string err;
    EXPECT_FALSE(StructPlan_Parse("plan 1\ntower 3\n", p, err));
    EXPECT_EQ(err, "line 2: unknown keyword tower");
}

TEST(StructPlan, HeaderRequired) {
    {
        StructPlan p;
        std::string err;
        EXPECT_FALSE(StructPlan_Parse("name X\nplan 1\n", p, err));
        EXPECT_EQ(err, "line 1: expected \"plan 1\"");
    }
    {
        StructPlan p;
        std::string err;
        EXPECT_FALSE(StructPlan_Parse("name X\n", p, err));
        EXPECT_EQ(err, "line 1: expected \"plan 1\"");
    }
}

// Same as kExample but with two-digit floats, which "%.1f" would round away on the way out.
namespace {
const char* kExampleFloats =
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
    "damage store collapsed 0.35 fact=@fall\n"
    "damage loft burnt 0.4\n"
    "decay 0.35\n"
    "bury 0.25\n"
    "loot store ruin_common\n"
    "cache loft small\n"
    "guard wolf 2\n"
    "hook hall journal @founder\n";
} // namespace

TEST(StructPlan, FloatsRoundTrip) {
    StructPlan p;
    std::string err;
    ASSERT_TRUE(StructPlan_Parse(kExampleFloats, p, err));
    EXPECT_EQ(err, "");

    std::string text = StructPlan_Write(p);
    StructPlan p2;
    ASSERT_TRUE(StructPlan_Parse(text, p2, err));
    EXPECT_EQ(p2, p);
}

// Plan 2 (intent only): no footprint, no cell sizes; rooms carry a size class letter.
namespace {
const char* kExampleV2 =
    "plan 2\n"
    "name The Salt Chapel\n"
    "building temple\n"
    "culture medieval\n"
    "size medium\n"
    "storeys 2\n"
    "form rectangle\n"
    "roof gable\n"
    "feature chimney\n"
    "room r1 hall L 0\n"
    "room r2 shrine M 0\n"
    "link outside r1 door\n"
    "link r1 r2 open\n"
    "story \"Abandoned after the flood.\"\n"
    "damage r2 collapsed 0.4\n";
} // namespace

TEST(StructPlan, ParseV2RoundTrip) {
    StructPlan p;
    std::string err;
    ASSERT_TRUE(StructPlan_Parse(kExampleV2, p, err));
    EXPECT_EQ(err, "");
    EXPECT_EQ(p.version, 2);
    ASSERT_EQ(p.rooms.size(), 2u);
    EXPECT_EQ(p.rooms[0].tag, "hall");
    EXPECT_EQ(p.rooms[0].floor, 0);
    EXPECT_EQ(p.rooms[1].tag, "shrine");
    EXPECT_EQ(p.rooms[1].floor, 0);
    ASSERT_EQ(p.links.size(), 2u);
    EXPECT_EQ(p.links[0].type, SpLinkType::Door);
    EXPECT_EQ(p.links[1].type, SpLinkType::Open);

    std::string text = StructPlan_Write(p);
    StructPlan p2;
    ASSERT_TRUE(StructPlan_Parse(text, p2, err));
    EXPECT_EQ(err, "");
    EXPECT_EQ(p2, p);
}

#endif // RAYLIBGAME_UNIT_TESTS
