#include "spelllibrary.h"

#include "menus.h" // Settings_LocalNameOrDefault
#include "spellgraph.h"
#include "spellhost.h"
#include "textsafe.h"

#include <algorithm>
#include <cstring>
#include <map>
#include <sstream>

namespace {
std::map<std::string, SpellLibrary>& Personal() { static std::map<std::string, SpellLibrary> m; return m; }
std::map<int, SpellLibrary>& Team() { static std::map<int, SpellLibrary> m; return m; }
constexpr size_t kProgramMax = 400; // SpellGraph's text limit, as MsgFocusEdit's

// A name or author: 1..24 bytes, no control characters (the text form is split at tabs and lines).
bool NameOk(const std::string& s) {
    if (s.empty() || s.size() > (size_t)kSpellEntryNameMax) return false;
    for (unsigned char c : s) if (c < ' ' || c == 0x7F) return false;
    return true;
}
auto Find(SpellLibrary& lib, const std::string& name) {
    return std::find_if(lib.entries.begin(), lib.entries.end(), [&](const SpellEntry& e) { return e.name == name; });
}
}

std::string SpellLibrary_CleanName(const std::string& name) {
    std::string s = TextSafe_FilterProfanity(TextSafe_Sanitize(name, TextKind::Name));
    const size_t limit = TextSafe_MaxBytes(TextKind::Name);
    if (s.size() > limit) {
        size_t cut = limit;
        while (cut > 0 && ((unsigned char)s[cut] & 0xC0) == 0x80) --cut;
        s.resize(cut);
    }
    return s;
}

// The author is the session name, through the same default/filter as the session itself.
std::string SpellLibrary_AuthorName(const std::string& name) { return Settings_LocalNameOrDefault(name); }

std::string SpellLibrary_Put(SpellLibrary& lib, int cap, const std::string& name, const std::string& program, const std::string& author) {
    const std::string n = SpellLibrary_CleanName(name);
    if (!NameOk(n)) return "a spell needs a name of 1 to " + std::to_string(kSpellEntryNameMax) + " characters";
    if (!NameOk(author)) return "no author";
    if (program.empty() || program.size() > kProgramMax || !SpellHost_EnsureTables()) return "this spell can't be kept";
    SpellGraph graph;
    if (!SpellGraph_Parse(program, graph, nullptr)) return "this spell can't be read";
    const std::string canonical = SpellGraph_Text(graph);
    if (canonical.size() > kProgramMax) return "this spell can't be kept";
    const auto it = Find(lib, n);
    if (it != lib.entries.end()) *it = { n, canonical, author };
    else if ((int)lib.entries.size() < cap) lib.entries.push_back({ n, canonical, author });
    else return "the list is full";
    ++lib.version;
    return "";
}

std::string SpellLibrary_Remove(SpellLibrary& lib, const std::string& name) {
    const auto it = Find(lib, SpellLibrary_CleanName(name));
    if (it == lib.entries.end()) return "no spell of that name";
    lib.entries.erase(it);
    ++lib.version;
    return "";
}

std::string SpellLibrary_Text(const SpellLibrary& lib) {
    if (lib.version == 0 && lib.entries.empty()) return "";
    std::string s = "version " + std::to_string(lib.version) + "\n";
    for (const SpellEntry& e : lib.entries) s += "spell\t" + e.program + "\t" + e.author + "\t" + e.name + "\n";
    return s;
}

void SpellLibrary_SetText(SpellLibrary& lib, const std::string& text) {
    lib = SpellLibrary();
    std::istringstream in(text);
    for (std::string line; std::getline(in, line);) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        unsigned v = 0;
        if (sscanf(line.c_str(), "version %u", &v) == 1) { lib.version = v; continue; }
        if (line.compare(0, 6, "spell\t") != 0) continue;
        const size_t a = line.find('\t', 6), b = a == std::string::npos ? a : line.find('\t', a + 1);
        if (b == std::string::npos) continue;
        SpellEntry e{ line.substr(b + 1), line.substr(6, a - 6), line.substr(a + 1, b - a - 1) };
        // (a team's list is the larger; a kept program is not parsed again: a token table change drops nothing)
        if (NameOk(e.name) && NameOk(e.author) && !e.program.empty() && e.program.size() <= kProgramMax &&
            (int)lib.entries.size() < kSpellbookTeamMax && Find(lib, e.name) == lib.entries.end())
            lib.entries.push_back(e);
    }
}

SpellLibrary& SpellLibrary_Personal(const std::string& uuid) { return Personal()[uuid]; }

void SpellLibrary_ReplacePlayer(const std::string& oldUuid, const std::string& newUuid) {
    if (oldUuid == newUuid) return;
    const auto it = Personal().find(oldUuid); // find, not Personal(): a missing oldUuid must not create an entry
    if (it == Personal().end() || (it->second.entries.empty() && it->second.version == 0)) return; // a never-written entry has nothing to move
    Personal()[newUuid] = it->second; // the whole library, entries and version, overwriting any under newUuid
    Personal().erase(it);
}
SpellLibrary& SpellLibrary_Team(int team) { return Team()[team]; }
std::string SpellLibrary_TeamText(int team) { return SpellLibrary_Text(Team()[team]); }
void SpellLibrary_SetTeamText(int team, const std::string& text) { SpellLibrary_SetText(Team()[team], text); }

void SpellLibrary_MergeTeam(int from, int into) {
    if (from == into) return;
    SpellLibrary& to = Team()[into];
    for (const SpellEntry& e : Team()[from].entries)
        if ((int)to.entries.size() < kSpellbookTeamMax && Find(to, e.name) == to.entries.end()) { to.entries.push_back(e); ++to.version; }
}

void SpellLibrary_Reset() { Personal().clear(); Team().clear(); }

void SpellLibrary_Save(FILE* f) {
    for (const auto& [uuid, lib] : Personal())
        if (const std::string text = SpellLibrary_Text(lib); !text.empty())
            fprintf(f, "spell_library %s\n%sspell_library_end\n", uuid.c_str(), text.c_str());
}

bool SpellLibrary_LoadLine(const char* tok, FILE* f) {
    if (strcmp(tok, "spell_library") != 0) return false;
    char uuid[64] = "";
    if (fscanf(f, " %63s", uuid) != 1) return true;
    std::string text, line;
    bool restOfHeader = true;
    for (int c; (c = fgetc(f)) != EOF;) {
        if (c != '\n') { if (line.size() < 1024) line += (char)c; continue; }
        if (restOfHeader) { restOfHeader = false; line.clear(); continue; }
        if (line.compare(0, 17, "spell_library_end") == 0) break;
        text += line + '\n';
        line.clear();
    }
    SpellLibrary_SetText(Personal()[uuid], text);
    return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "playerrecord.h"
#include "teamstore.h"
#include "unit_helpers.h"

namespace {
struct SpellLibraryTest : ::testing::Test {
    void SetUp() override {
        Teams_Reset();
        ASSERT_TRUE(SpellHost_EnsureTables());
        starter = SpellGraph_Text(SpellGraph_Starter());
    }
    void TearDown() override { Teams_Reset(); }
    std::string starter;
};
}

TEST_F(SpellLibraryTest, LastWriteWinsAndTheCapHolds) {
    SpellLibrary& lib = SpellLibrary_Personal("u");
    EXPECT_EQ(SpellLibrary_Put(lib, 2, "  burn ", starter, "ann"), "");
    EXPECT_EQ(SpellLibrary_Put(lib, 2, "burn", starter, "bob"), "");
    ASSERT_EQ(lib.entries.size(), 1u);
    EXPECT_EQ(lib.entries[0].author, "bob");
    EXPECT_EQ(lib.version, 2u);
    EXPECT_EQ(SpellLibrary_Put(lib, 2, "two", starter, "ann"), "");
    EXPECT_EQ(SpellLibrary_Put(lib, 2, "three", starter, "ann"), "the list is full");
    SpellLibrary& tabbed = SpellLibrary_Personal("u-tab");
    EXPECT_EQ(SpellLibrary_Put(tabbed, 2, "a\tb", starter, "ann"), "");
    ASSERT_EQ(tabbed.entries.size(), 1u);
    EXPECT_EQ(tabbed.entries[0].name, "a b"); // a tab is sanitized to a space
    EXPECT_EQ(SpellLibrary_Put(lib, 2, "two", "nonsense", "ann"), "this spell can't be read");
    EXPECT_EQ(SpellLibrary_Remove(lib, "none"), "no spell of that name");
    EXPECT_EQ(lib.version, 3u) << "a refusal changes nothing";
    EXPECT_EQ(SpellLibrary_Remove(lib, "two"), "");
    EXPECT_EQ(lib.version, 4u);
}

TEST_F(SpellLibraryTest, NamesAreSanitizedBeforeKeeping) {
    SpellLibrary& lib = SpellLibrary_Personal("u");
    ASSERT_EQ(SpellLibrary_Put(lib, 2, "b\xE2\x80\xAE" "urn", starter, "ann"), ""); // U+202E bidi override
    ASSERT_EQ(lib.entries.size(), 1u);
    EXPECT_EQ(lib.entries[0].name, "burn");
    EXPECT_EQ(SpellLibrary_Remove(lib, "b\xE2\x80\x8B" "urn"), ""); // zero-width space
    EXPECT_TRUE(lib.entries.empty());
    ASSERT_EQ(SpellLibrary_Put(lib, 2, "fuck", starter, "ann"), "");
    ASSERT_EQ(lib.entries.size(), 1u);
    EXPECT_EQ(lib.entries[0].name, "****");
    std::string many;
    for (int i = 0; i < 30; ++i) many += "\xC3\xA9";
    ASSERT_EQ(SpellLibrary_Put(lib, 2, many, starter, "ann"), "");
    ASSERT_EQ(lib.entries.size(), 2u);
    const std::string& stored = lib.entries[1].name;
    EXPECT_LE(stored.size(), (size_t)24);
    EXPECT_EQ(stored.size() % 2, 0u); // no partial byte: every stored é is a whole 2-byte sequence
    EXPECT_TRUE(stored.size() >= 2 && (unsigned char)stored[stored.size() - 2] == 0xC3 && (unsigned char)stored.back() == 0xA9);
}

TEST_F(SpellLibraryTest, CleanNameMatchesExistingEntryAndCapsAt24) {
    EXPECT_EQ(SpellLibrary_CleanName("  my   burn "), "my burn");
    EXPECT_EQ(SpellLibrary_CleanName(std::string(30, 'a')), std::string(24, 'a'));
    SpellLibrary& lib = SpellLibrary_Personal("u");
    ASSERT_EQ(SpellLibrary_Put(lib, 2, "my  burn", starter, "ann"), "");
    ASSERT_EQ(lib.entries.size(), 1u);
    ASSERT_EQ(SpellLibrary_Put(lib, 2, "  my burn ", starter, "bob"), ""); // cleaned name matches: replaces, not a second entry
    ASSERT_EQ(lib.entries.size(), 1u);
    EXPECT_EQ(lib.entries[0].author, "bob");
    ASSERT_EQ(SpellLibrary_Put(lib, 2, std::string(30, 'a'), starter, "ann"), "");
    EXPECT_EQ(lib.entries.back().name, std::string(24, 'a'));
}

TEST_F(SpellLibraryTest, AuthorNameDefaultsForBadNames) {
    TextSafe_SetFilter(true);
    TextSafe_LoadWords("bad\n");
    EXPECT_EQ(SpellLibrary_AuthorName("bad"), "player"); // a filtered word becomes the default author
    EXPECT_EQ(SpellLibrary_AuthorName(""), "player"); // an empty name becomes the default author
    EXPECT_EQ(SpellLibrary_AuthorName("alice"), "alice"); // a good name passes through unchanged
    TextSafe_LoadWordsFile("resources/data/profanity.txt"); // restore the real word list
    TextSafe_SetFilter(true);
}

TEST_F(SpellLibraryTest, TextAndSaveRoundTrip) {
    ASSERT_EQ(SpellLibrary_Put(SpellLibrary_Personal("0b5e"), kSpellLibraryMax, "my burn", starter, "Ann Lee"), "");
    ASSERT_EQ(SpellLibrary_Put(SpellLibrary_Team(5), kSpellbookTeamMax, "ours", starter, "bob"), "");
    const std::string mine = SpellLibrary_Text(SpellLibrary_Personal("0b5e")), ours = SpellLibrary_TeamText(5);
    const std::string store = TeamStore_Text(5);
    EXPECT_NE(store.find("section spells\n"), std::string::npos) << store;

    FILE* f = UnitTest::ScratchFile();
    ASSERT_NE(f, nullptr);
    TeamStore_SaveTeam(f, 5);
    SpellLibrary_Save(f);
    fprintf(f, "after 1\n");
    rewind(f);
    Teams_Reset();
    char tok[64];
    ASSERT_EQ(fscanf(f, " %63s", tok), 1);
    ASSERT_TRUE(TeamStore_LoadLine(tok, f));
    ASSERT_EQ(fscanf(f, " %63s", tok), 1);
    ASSERT_TRUE(SpellLibrary_LoadLine(tok, f));
    EXPECT_EQ(SpellLibrary_Text(SpellLibrary_Personal("0b5e")), mine);
    EXPECT_EQ(SpellLibrary_TeamText(5), ours);
    ASSERT_EQ(fscanf(f, " %63s", tok), 1);
    EXPECT_STREQ(tok, "after") << "the block stops at its end line";
    fclose(f);
}

TEST_F(SpellLibraryTest, ReplacePlayerMovesTheLibrary) {
    ASSERT_EQ(SpellLibrary_Put(SpellLibrary_Personal("old-uuid"), kSpellLibraryMax, "burn", starter, "ann"), "");
    SpellLibrary_ReplacePlayer("old-uuid", "new-uuid");
    const SpellLibrary& moved = SpellLibrary_Personal("new-uuid");
    ASSERT_EQ(moved.entries.size(), 1u);
    EXPECT_EQ(moved.entries[0].name, "burn");
    EXPECT_EQ(moved.version, 1u);
    EXPECT_TRUE(SpellLibrary_Personal("old-uuid").entries.empty());
    SpellLibrary_ReplacePlayer("old-uuid", "new-uuid"); // absent old: no crash, library stays
    ASSERT_EQ(SpellLibrary_Personal("new-uuid").entries.size(), 1u);
    SpellLibrary_ReplacePlayer("new-uuid", "new-uuid"); // same: no change
    ASSERT_EQ(SpellLibrary_Personal("new-uuid").entries.size(), 1u);
    EXPECT_EQ(SpellLibrary_Personal("new-uuid").version, 1u);
}

TEST_F(SpellLibraryTest, AJoinersTeamSpellsMoveWithoutReplacing) {
    ASSERT_EQ(SpellLibrary_Put(SpellLibrary_Team(1), kSpellbookTeamMax, "same", starter, "joiner"), "");
    ASSERT_EQ(SpellLibrary_Put(SpellLibrary_Team(1), kSpellbookTeamMax, "new", starter, "joiner"), "");
    ASSERT_EQ(SpellLibrary_Put(SpellLibrary_Team(2), kSpellbookTeamMax, "same", starter, "host"), "");
    SpellLibrary_MergeTeam(1, 2);
    ASSERT_EQ(SpellLibrary_Team(2).entries.size(), 2u);
    EXPECT_EQ(SpellLibrary_Team(2).entries[0].author, "host");
    TeamStore_Forget(1);
    EXPECT_TRUE(SpellLibrary_Team(1).entries.empty());
}
#endif
