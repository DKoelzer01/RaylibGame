#include "focusbooks.h"

#include "spellgraph.h"

#include <array>
#include <cstring>
#include <map>
#include <sstream>

namespace {
struct Book { std::array<std::string, kFocusBookSlots> slot; };
std::map<uint32_t, Book>& Books() { static std::map<uint32_t, Book> b; return b; }
uint32_t& NextId() { static uint32_t n = 1; return n; }
const std::string kEmpty;

bool ProgramOk(const std::string& s) {
    if (s.size() > (size_t)kFocusBookProgramChars) return false;
    for (unsigned char c : s) if (c <= ' ' || c == 0x7F) return false;
    return true;
}

// One line of any length; what is beyond `cap` characters is read and dropped.
bool ReadLine(FILE* f, std::string& out, size_t cap = 4096) {
    out.clear();
    char buf[512];
    bool any = false;
    while (fgets(buf, sizeof(buf), f)) {
        any = true;
        const size_t n = strlen(buf);
        if (out.size() < cap) out.append(buf, std::min(n, cap - out.size()));
        if (n && buf[n - 1] == '\n') break;
    }
    return any;
}
}

uint32_t FocusBooks_New() {
    if ((int)Books().size() >= kFocusBookMax || NextId() == 0xFFFFFFFFu) return 0;
    const uint32_t id = NextId()++;
    Books()[id] = Book();
    return id;
}

bool FocusBooks_Has(uint32_t book) { return Books().count(book) != 0; }

const std::string& FocusBooks_Get(uint32_t book, int slot) {
    const auto it = Books().find(book);
    if (it == Books().end() || slot < 0 || slot >= kFocusBookSlots) return kEmpty;
    return it->second.slot[slot];
}

bool FocusBooks_Set(uint32_t book, int slot, const std::string& canonical) {
    const auto it = Books().find(book);
    if (it == Books().end() || slot < 0 || slot >= kFocusBookSlots || !ProgramOk(canonical)) return false;
    it->second.slot[slot] = canonical;
    return true;
}

bool FocusBooks_Mirror(uint32_t book, int slot, const std::string& canonical) {
    if (book == 0 || slot < 0 || slot >= kFocusBookSlots || !ProgramOk(canonical)) return false;
    if (!Books().count(book) && (int)Books().size() >= kFocusBookMax) return false;
    Books()[book].slot[slot] = canonical;
    if (book >= NextId() && book != 0xFFFFFFFFu) NextId() = book + 1;
    return true;
}

void FocusBooks_Clear() { Books().clear(); NextId() = 1; }
int FocusBooks_Count() { return (int)Books().size(); }

std::string FocusBooks_Text() {
    if (Books().empty() && NextId() == 1) return "";
    std::string s = "focus_books " + std::to_string(NextId()) + "\n";
    for (const auto& [id, b] : Books())
        for (int i = 0; i < kFocusBookSlots; ++i)
            if (!b.slot[i].empty()) s += "fb " + std::to_string(id) + " " + std::to_string(i) + " " + b.slot[i] + "\n";
    return s + "focus_books_end\n";
}

bool FocusBooks_LoadText(const std::string& text) {
    FocusBooks_Clear();
    std::istringstream in(text);
    std::string line;
    bool header = false;
    uint32_t next = 1;
    while (std::getline(in, line)) {
        while (!line.empty() && (line.back() == '\r' || line.back() == ' ')) line.pop_back();
        if (line.empty()) continue;
        if (line == "focus_books_end") break;
        unsigned id = 0, n = 0; int slot = 0; int used = 0;
        if (sscanf(line.c_str(), "focus_books %u%n", &n, &used) >= 1 && !header) { header = true; next = n; continue; }
        if (header && sscanf(line.c_str(), "fb %u %d %n", &id, &slot, &used) >= 2 && used > 0) {
            const std::string program = line.substr((size_t)used);
            if (id == 0 || !FocusBooks_Mirror(id, slot, program)) { FocusBooks_Clear(); return false; }
            continue;
        }
        FocusBooks_Clear();
        return false;   // a line this block does not know: the whole block is distrusted
    }
    if (!header) { FocusBooks_Clear(); return false; }
    if (next > NextId()) NextId() = next;
    return true;
}

void FocusBooks_Save(FILE* f) {
    const std::string t = FocusBooks_Text();
    if (!t.empty()) fputs(t.c_str(), f);
}

bool FocusBooks_LoadLine(const char* tok, FILE* f) {
    if (strcmp(tok, "focus_books") != 0) return false;
    std::string text = "focus_books", line;
    size_t lines = 0;
    while (ReadLine(f, line) && ++lines < (size_t)kFocusBookMax * kFocusBookSlots + 16) {
        text += line;   // the first is the rest of the header line, " <next id>"
        size_t a = 0; while (a < line.size() && (line[a] == ' ' || line[a] == '\t')) ++a;
        if (line.compare(a, 15, "focus_books_end") == 0) break;
    }
    FocusBooks_LoadText(text);
    return true;
}

uint32_t Focus_BookId(const std::string& record) {
    if (record.size() < 3 || record.size() > 9 || record.compare(0, 2, "b=") != 0) return 0;
    uint64_t v = 0;
    for (size_t i = 2; i < record.size(); ++i) {
        const char c = record[i];
        const int d = c >= '0' && c <= '9' ? c - '0' : c >= 'a' && c <= 'z' ? c - 'a' + 10 : -1;
        if (d < 0) return 0;
        v = v * 36 + (uint64_t)d;
        if (v > 0xFFFFFFFFull) return 0;
    }
    return (uint32_t)v;
}

std::string Focus_Record(uint32_t book) {
    if (book == 0) return "";
    std::string digits;
    for (uint32_t v = book; v; v /= 36) digits.insert(digits.begin(), "0123456789abcdefghijklmnopqrstuvwxyz"[v % 36]);
    return "b=" + digits;
}

std::string Focus_Program(const FocusType& f, uint32_t book, int slot) {
    if (book != 0) return FocusBooks_Get(book, slot);
    if (slot == 0 && f.id == "wand") return SpellGraph_Text(SpellGraph_Starter());   // the pre-made spell of a plain wand
    return "";
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "unit_helpers.h"

#include "mana.h"
#include "spelltokens.h"

namespace {
void Fresh() {
    ASSERT_TRUE(Mana_Load());
    ASSERT_TRUE(SpellTokens_Load());
    ASSERT_TRUE(Foci_Load());
    FocusBooks_Clear();
}
const char* kProgram = "g1/rt@1_4,pw@6_4,to@11_4,bu@16_2,oh@16_6,se@21_6,he@26_6/0.0-1,1.0-2,2.0-3,2.1-4,4.0-5,5.0-6";
}

TEST(FocusBooks, NewBooksAreNonZeroAndNeverReused) {
    Fresh();
    const uint32_t a = FocusBooks_New(), b = FocusBooks_New();
    EXPECT_GT(a, 0u);
    EXPECT_EQ(b, a + 1);
    EXPECT_TRUE(FocusBooks_Has(a));
    EXPECT_FALSE(FocusBooks_Has(b + 1));
    EXPECT_EQ(FocusBooks_Count(), 2);
}

TEST(FocusBooks, SetGetAndClearASlot) {
    Fresh();
    const uint32_t b = FocusBooks_New();
    EXPECT_EQ(FocusBooks_Get(b, 0), "");
    EXPECT_TRUE(FocusBooks_Set(b, 0, kProgram));
    EXPECT_TRUE(FocusBooks_Set(b, 5, "g1/rt/"));
    EXPECT_EQ(FocusBooks_Get(b, 0), kProgram);
    EXPECT_EQ(FocusBooks_Get(b, 5), "g1/rt/");
    EXPECT_TRUE(FocusBooks_Set(b, 0, ""));
    EXPECT_EQ(FocusBooks_Get(b, 0), "");
    EXPECT_TRUE(FocusBooks_Has(b)) << "an empty book stays a book";
}

TEST(FocusBooks, SetRefusesWhatCannotBeStored) {
    Fresh();
    const uint32_t b = FocusBooks_New();
    EXPECT_FALSE(FocusBooks_Set(b + 1, 0, kProgram)) << "an unknown book";
    EXPECT_FALSE(FocusBooks_Set(b, -1, kProgram));
    EXPECT_FALSE(FocusBooks_Set(b, kFocusBookSlots, kProgram));
    EXPECT_FALSE(FocusBooks_Set(b, 0, "g1/rt /")) << "white space would break the save line";
    EXPECT_FALSE(FocusBooks_Set(b, 0, "g1/rt\n/"));
    EXPECT_FALSE(FocusBooks_Set(b, 0, std::string(kFocusBookProgramChars + 1, 'a')));
    EXPECT_TRUE(FocusBooks_Set(b, 0, std::string(kFocusBookProgramChars, 'a')));
    EXPECT_EQ(FocusBooks_Get(b + 1, 0), "");
    EXPECT_EQ(FocusBooks_Get(b, 99), "");
}

TEST(FocusBooks, TheRecordIsBaseThirtySixAndShort) {
    EXPECT_EQ(Focus_Record(0), "");
    EXPECT_EQ(Focus_Record(1), "b=1");
    EXPECT_EQ(Focus_Record(35), "b=z");
    EXPECT_EQ(Focus_Record(36), "b=10");
    EXPECT_EQ(Focus_Record(0xFFFFFFFFu), "b=1z141z3");
    EXPECT_LE(Focus_Record(0xFFFFFFFFu).size(), 9u);
    for (uint32_t id : { 1u, 35u, 36u, 1295u, 123456u, 0x7FFFFFFFu, 0xFFFFFFFFu }) EXPECT_EQ(Focus_BookId(Focus_Record(id)), id) << id;
    EXPECT_EQ(Focus_BookId(""), 0u);
    EXPECT_EQ(Focus_BookId("b="), 0u);
    EXPECT_EQ(Focus_BookId("b=0"), 0u) << "0 is a plain copy";
    EXPECT_EQ(Focus_BookId("x=1"), 0u);
    EXPECT_EQ(Focus_BookId("b=A"), 0u) << "lower case only";
    EXPECT_EQ(Focus_BookId("b=zzzzzzz"), 0u) << "past 32 bits";
    EXPECT_EQ(Focus_BookId("b=12345678"), 0u) << "over 7 digits";
    EXPECT_EQ(Focus_BookId("b=1 "), 0u);
}

TEST(FocusBooks, TextRoundTripsWithTheNextId) {
    Fresh();
    const uint32_t a = FocusBooks_New(), b = FocusBooks_New();
    FocusBooks_New();   // an empty one: kept, and the counter moves on
    FocusBooks_Set(a, 0, kProgram);
    FocusBooks_Set(b, 3, std::string(kFocusBookProgramChars, 'q'));
    const std::string text = FocusBooks_Text();
    EXPECT_EQ(text.substr(0, 13), "focus_books 4");
    ASSERT_TRUE(FocusBooks_LoadText(text));
    EXPECT_EQ(FocusBooks_Get(a, 0), kProgram);
    EXPECT_EQ(FocusBooks_Get(b, 3), std::string(kFocusBookProgramChars, 'q'));
    EXPECT_EQ(FocusBooks_New(), 4u) << "the next id is saved: an id is never reused";
    EXPECT_EQ(FocusBooks_Text().empty(), false);
    FocusBooks_Clear();
    EXPECT_EQ(FocusBooks_Text(), "") << "nothing to save when empty";
}

TEST(FocusBooks, ABadBlockLoadsNothing) {
    Fresh();
    FocusBooks_Set(FocusBooks_New(), 0, kProgram);
    EXPECT_FALSE(FocusBooks_LoadText("focus_books 3\nfb 1 9 g1/rt/\nfocus_books_end\n")) << "a slot past the end";
    EXPECT_EQ(FocusBooks_Count(), 0);
    EXPECT_FALSE(FocusBooks_LoadText("fb 1 0 g1/rt/\n")) << "no header";
    EXPECT_FALSE(FocusBooks_LoadText("focus_books 3\nfb 0 0 g1/rt/\n")) << "book 0";
    EXPECT_FALSE(FocusBooks_LoadText("focus_books 3\nwhat is this\n"));
    EXPECT_EQ(FocusBooks_Count(), 0);
}

TEST(FocusBooks, TheFileBlockReadsLongLinesAndLeavesTheNextTokenAlone) {
    Fresh();
    const uint32_t b = FocusBooks_New();
    const std::string longProgram(kFocusBookProgramChars, 'z');
    FocusBooks_Set(b, 2, longProgram);
    FocusBooks_Set(b, 0, kProgram);
    FILE* f = UnitTest::ScratchFile();
    ASSERT_TRUE(f);
    fputs("before 1\n", f);
    FocusBooks_Save(f);
    fputs("after 2\n", f);
    rewind(f);
    FocusBooks_Clear();
    char tok[64];
    int seen = 0;
    bool afterSeen = false;
    while (fscanf(f, " %63s", tok) == 1) {
        if (FocusBooks_LoadLine(tok, f)) { ++seen; continue; }
        if (strcmp(tok, "after") == 0) afterSeen = true;
        char rest[64]; fgets(rest, sizeof(rest), f);
    }
    fclose(f);
    EXPECT_EQ(seen, 1);
    EXPECT_TRUE(afterSeen) << "the block ends at focus_books_end: what follows still loads";
    EXPECT_EQ(FocusBooks_Get(b, 2), longProgram);
    EXPECT_EQ(FocusBooks_Get(b, 0), kProgram);
}

TEST(FocusBooks, AMirrorCreatesTheBookAndKeepsTheCounterAhead) {
    Fresh();
    EXPECT_TRUE(FocusBooks_Mirror(40, 1, "g1/rt/"));
    EXPECT_EQ(FocusBooks_Get(40, 1), "g1/rt/");
    EXPECT_GT(FocusBooks_New(), 40u);
    EXPECT_FALSE(FocusBooks_Mirror(0, 0, "g1/rt/"));
}

TEST(FocusBooks, AFocusCastsFromItsBookAndAPlainWandFromTheStarter) {
    Fresh();
    const FocusType& wand = Foci_Types()[Foci_Find("wand")];
    const FocusType& staff = Foci_Types()[Foci_Find("staff")];
    const std::string starter = SpellGraph_Text(SpellGraph_Starter());
    EXPECT_EQ(Focus_Program(wand, 0, 0), starter);
    EXPECT_EQ(starter, "g1/rt@1_4,to@8_4,bu@15_4/0.0-1,1.0-2");
    EXPECT_EQ(Focus_Program(wand, 0, 1), "") << "only slot 0";
    EXPECT_EQ(Focus_Program(staff, 0, 0), "") << "a plain staff is empty";
    const uint32_t b = FocusBooks_New();
    EXPECT_EQ(Focus_Program(wand, b, 0), "") << "an inscribed copy has what its book holds, nothing else";
    FocusBooks_Set(b, 0, kProgram);
    EXPECT_EQ(Focus_Program(wand, b, 0), kProgram);
}
#endif
