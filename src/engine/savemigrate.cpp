#include "savemigrate.h"
#include "saveversion.h"
#include "plots.h"
#include <cstdio>
#include <iterator>

namespace {
// The world file's steps, in order. A step turns format `from` into `from + 1`; each new version adds a golden save
// (tests/saves/v<N>, made by saves/golden-write). A step may rename tags or drop what no longer means anything
// (ctx.drop("what"): logged and toasted).

// 13 -> 14 (#1881): part types were numbered by the enum's order; 14 names them in a palette line after the camera line.
// A 13 file gets the order it was written in (frozen in plots.cpp), so a type added mid-enum since still maps right.
bool Step13to14(std::vector<std::string>& lines, MigrateContext&) {
    for (size_t i = 0; i < lines.size(); ++i)
        if (lines[i].rfind("camera ", 0) == 0) { lines.insert(lines.begin() + (long)i + 1, PartPalette_V13Line()); return true; }
    return false; // (no header camera line: not a world file this reader knows)
}
// 14 -> 15 (#164): a periodic source's spring line may end " p <period> <on> <phase>". A 14 file has none: nothing to rewrite.
// 15 -> 16 (#3839): a contraption line without the move fields loads as an idle drive: nothing to rewrite.
bool StepNothing(std::vector<std::string>&, MigrateContext&) { return true; }
const SaveMigration kWorldStepTable[] = { { 13, "part types by name (a part_palette line)", Step13to14 },
                                          { 14, "periodic water sources (nothing to rewrite)", StepNothing },
                                          { 15, "moving contraptions (nothing to rewrite)", StepNothing } };
const SaveMigration* const kWorldSteps = kWorldStepTable;
constexpr int kWorldStepCount = (int)std::size(kWorldStepTable);

const SaveMigration* const kPlayerSteps = nullptr;
constexpr int kPlayerStepCount = 0;

bool Run(const SaveMigration* steps, int count, int from, int to, const char* header, std::vector<std::string>& lines, MigrateContext& ctx, std::string& error) {
    ctx.from = from;
    ctx.to = to;
    for (int v = from; v < to; ++v) {
        const SaveMigration* m = nullptr;
        for (int i = 0; i < count; ++i) if (steps[i].from == v) m = &steps[i];
        if (!m) { error = "no migration from version " + std::to_string(v) + " to " + std::to_string(v + 1); return false; }
        if (!m->step(lines, ctx)) { error = std::string("migration from version ") + std::to_string(v) + " failed (" + m->what + ")"; return false; }
        if (!lines.empty()) lines[0] = std::string(header) + " " + std::to_string(v + 1);
    }
    return true;
}

int gLoadingVersion = kSaveVersion;
}

bool Save_VersionSupported(int version, std::string& why) {
    if (version > kSaveVersion) {
        why = "This save was made by a newer build (version " + std::to_string(version) + "; this build reads up to " + std::to_string(kSaveVersion) + ").";
        return false;
    }
    if (version < kOldestSaveVersion) {
        why = "This save is from an older build (version " + std::to_string(version) + "); saves from version " + std::to_string(kOldestSaveVersion) + " on load.";
        return false;
    }
    return true;
}

bool Save_Migrate(int fromVersion, std::vector<std::string>& lines, MigrateContext& ctx, std::string& error) {
    return Run(kWorldSteps, kWorldStepCount, fromVersion, kSaveVersion, "RAYLIBGAME_SAVE", lines, ctx, error);
}

bool PlayerRecord_Migrate(int fromVersion, std::vector<std::string>& lines, MigrateContext& ctx, std::string& error) {
    return Run(kPlayerSteps, kPlayerStepCount, fromVersion, kPlayerRecordVersion, "RAYLIBGAME_PLAYER", lines, ctx, error);
}

std::string Save_UpgradeNote(const MigrateContext& ctx) {
    std::string s = "Save upgraded from version " + std::to_string(ctx.from);
    for (size_t i = 0; i < ctx.dropped.size(); ++i) s += (i ? ", " : "; dropped: ") + ctx.dropped[i];
    return s;
}

bool Save_ReadLines(const std::string& path, std::vector<std::string>& lines) {
    FILE* f = fopen(path.c_str(), "rb");
    if (!f) return false;
    std::string cur;
    char buf[4096];
    size_t n;
    while ((n = fread(buf, 1, sizeof buf, f)) > 0)
        for (size_t i = 0; i < n; ++i) {
            if (buf[i] == '\n') { if (!cur.empty() && cur.back() == '\r') cur.pop_back(); lines.push_back(cur); cur.clear(); }
            else cur += buf[i];
        }
    if (!cur.empty()) { if (cur.back() == '\r') cur.pop_back(); if (!cur.empty()) lines.push_back(cur); }
    fclose(f);
    return true;
}

bool Save_WriteLines(const std::string& path, const std::vector<std::string>& lines) {
    FILE* f = fopen(path.c_str(), "wb");
    if (!f) return false;
    for (const std::string& l : lines) { fwrite(l.data(), 1, l.size(), f); fputc('\n', f); }
    return fclose(f) == 0;
}

int Save_LoadingVersion() { return gLoadingVersion; }
void Save_SetLoadingVersion(int version) { gLoadingVersion = version; }

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests: Save_ReadLines strips \r from every line, including the last ----
#include "unit_helpers.h"
#include <cstdio>
#include <cstring>

static void ReadBack(const char* bytes, bool& ok, std::vector<std::string>& lines) {
    const std::string path = "savemigrate_readlines_test.tmp";
    FILE* f = fopen(path.c_str(), "wb");
    if (!f) { ok = false; return; }
    fwrite(bytes, 1, strlen(bytes), f);
    fclose(f);
    ok = Save_ReadLines(path, lines);
    remove(path.c_str());
}

TEST(SaveReadLines, StripsCarriageReturnsOnEveryLineIncludingTheLast) {
    // Test "a\r\nb\r" -> {"a","b"}
    {
        bool ok; std::vector<std::string> lines;
        ReadBack("a\r\nb\r", ok, lines);
        ASSERT_TRUE(ok);
        EXPECT_EQ(lines, (std::vector<std::string>{"a", "b"}));
    }
    // Test "a\nb\n" -> {"a","b"}
    {
        bool ok; std::vector<std::string> lines;
        ReadBack("a\nb\n", ok, lines);
        ASSERT_TRUE(ok);
        EXPECT_EQ(lines, (std::vector<std::string>{"a", "b"}));
    }
    // Test "x" -> {"x"}
    {
        bool ok; std::vector<std::string> lines;
        ReadBack("x", ok, lines);
        ASSERT_TRUE(ok);
        EXPECT_EQ(lines, (std::vector<std::string>{"x"}));
    }
    // Test "a\r\n\r" -> {"a"} (a final lone CR is dropped)
    {
        bool ok; std::vector<std::string> lines;
        ReadBack("a\r\n\r", ok, lines);
        ASSERT_TRUE(ok);
        EXPECT_EQ(lines, (std::vector<std::string>{"a"}));
    }
    // Test "" -> {}
    {
        bool ok; std::vector<std::string> lines;
        ReadBack("", ok, lines);
        ASSERT_TRUE(ok);
        EXPECT_EQ(lines, (std::vector<std::string>{}));
    }
}

#endif // RAYLIBGAME_UNIT_TESTS
