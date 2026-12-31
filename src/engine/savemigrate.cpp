#include "savemigrate.h"
#include "saveversion.h"
#include "plots.h"
#include "netid.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iterator>
#include <set>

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
// 16 -> 17 (#5422): a player's plot header line ends with its founding number (1 up). A 16 file doesn't say who started a
// plot, so every plot is the player's except those known to be generated: one holding a ruin cache or a meteorite (no
// player can place either), one anchored on a recorded structure site, or one a structure_loot / structure_break line names
// (a colony mine records no site), or one holding only what BuildMineshaft places (a mine whose chest was filled or broken
// has no line left). A claim banner makes any plot the player's. It doesn't say the order either: the numbers follow the
// file's plot order.
bool Step16to17(std::vector<std::string>& lines, MigrateContext&) {
    std::vector<PartType> palette;
    std::vector<Vector3> sites; // structure_site directions from the body's centre
    std::set<std::pair<std::string, unsigned>> records; // (body, plot id) of the structures' loot and props
    std::vector<std::string> bodies; // names by creation index (generateWorld: the body's NetId value)
    int bodyLines = 0;
    for (const std::string& l : lines) {
        float x = 0, y = 0, z = 0;
        char kind[16] = {}, name[128] = {};
        unsigned id = 0;
        if (bodyLines > 0) {
            --bodyLines;
            if (sscanf(l.c_str(), "%15s %127s", kind, name) != 2 || strcmp(kind, "star") == 0) continue;
            if (strcmp(kind, "ring") != 0) bodies.push_back(name);
            else if (l.find(" orbit=") == std::string::npos) { // a loose belt: that many asteroids, no structures
                const size_t at = l.find(" count=");
                if (at != std::string::npos) bodies.resize(std::min<size_t>(bodies.size() + (size_t)std::max(0, atoi(l.c_str() + at + 7)), 100000));
            }
        } else if (sscanf(l.c_str(), "bodies %d", &bodyLines) == 1) continue;
        else if (l.rfind("part_palette ", 0) == 0) PartPalette_Parse(l, palette);
        else if (sscanf(l.c_str(), "structure_site %*s %*u %f %f %f", &x, &y, &z) == 3) sites.push_back({ x, y, z });
        else if (sscanf(l.c_str(), "structure_loot %127s %u", name, &id) == 2 || sscanf(l.c_str(), "structure_break %127s %u", name, &id) == 2)
            records.insert({ name, id });
    }
    std::string body; // whose plots follow; "" for stations, rockets, ring rocks
    uint32_t founded = 0;
    for (size_t i = 0; i < lines.size(); ++i) {
        unsigned id = 0;
        double x = 0, y = 0, z = 0;
        int count = 0, end = 0, index = 0;
        float fuel = 0;
        unsigned long long netid = 0;
        const int got = sscanf(lines[i].c_str(), "planetoid %d netid %llu", &index, &netid);
        if (got >= 1) {
            const uint64_t at = got == 2 ? NetId_Value((NetId)netid) : (uint64_t)index;
            body = at < bodies.size() ? bodies[at] : std::string();
        }
        if (lines[i].rfind("ringrock ", 0) == 0) body.clear();
        if (sscanf(lines[i].c_str(), "plot %u %lf %lf %lf %d %f %n", &id, &x, &y, &z, &count, &fuel, &end) != 6 || end != (int)lines[i].size()) continue;
        bool generated = records.count({ body, id }) > 0, banner = false;
        // The mine's slots: its chest first (empty if broken), then up to 4 torches, of which at least 2 are left.
        bool mine = count >= 3 && count <= 5;
        int torches = 0;
        size_t first = i + 1; // the part lines follow the header, or its "frame" line (#1771: a turned plot, plots12 and up)
        if (first < lines.size() && lines[first].rfind("frame ", 0) == 0) ++first;
        for (int k = 0; k < count && first + k < lines.size(); ++k) {
            const PartType t = PartPalette_MapWith(palette, atoi(lines[first + k].c_str())); // a dead slot is -1: no type
            generated = generated || t == PartType::RuinCache || t == PartType::Meteorite;
            banner = banner || (t < PartType::Count && ClaimBannerTier(t) >= 0);
            mine = mine && (t == PartType::Count || t == (k == 0 ? PartType::Chest : PartType::Torch));
            torches += t == PartType::Torch;
        }
        generated = generated || (mine && torches >= 2);
        const double r = sqrt(x * x + y * y + z * z);
        if (r > 1.0)
            for (const Vector3& s : sites) {
                const double dx = x / r - s.x, dy = y / r - s.y, dz = z / r - s.z;
                generated = generated || sqrt(dx * dx + dy * dy + dz * dz) * r < 1.0; // within 1 m of the site's centre
            }
        if (banner || !generated) lines[i] += " " + std::to_string(++founded);
    }
    return true;
}
// 17 -> 18 (#5638): the pack table's lines. A 17 file has no packs: nothing to rewrite.
const SaveMigration kWorldStepTable[] = { { 13, "part types by name (a part_palette line)", Step13to14 },
                                          { 14, "periodic water sources (nothing to rewrite)", StepNothing },
                                          { 15, "moving contraptions (nothing to rewrite)", StepNothing },
                                          { 16, "which plots a player founded", Step16to17 },
                                          { 17, "pouches and backpacks (nothing to rewrite)", StepNothing } };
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
    const bool read = !ferror(f);
    fclose(f);
    return read;
}

bool Save_WriteLines(const std::string& path, const std::vector<std::string>& lines) {
    FILE* f = fopen(path.c_str(), "wb");
    if (!f) return false;
    bool written = true;
    for (const std::string& l : lines) written = fwrite(l.data(), 1, l.size(), f) == l.size() && fputc('\n', f) != EOF && written;
    written = fflush(f) == 0 && !ferror(f) && written; // a full disk: false, so no caller puts a cut file over a save
    return fclose(f) == 0 && written;
}

int Save_LoadingVersion() { return gLoadingVersion; }
void Save_SetLoadingVersion(int version) { gLoadingVersion = version; }

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests: Save_ReadLines strips \r from every line, including the last ----
#include "unit_helpers.h"
#include <cstdio>
#include <filesystem>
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

TEST(SaveReadLines, AFailedReadOrWriteIsReported) {
    std::vector<std::string> lines;
    EXPECT_FALSE(Save_ReadLines(".", lines)) << "a folder: it may open, but reading it fails";
    if (std::filesystem::exists("/dev/full")) { // Linux: every write fails as on a full disk
        EXPECT_FALSE(Save_WriteLines("/dev/full", { "a" }));
        EXPECT_FALSE(Save_WriteLines("/dev/full", std::vector<std::string>(10000, "a line longer than the buffer holds")));
    }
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

// (#5422) 16 -> 17: every plot is the player's but the generated ones, numbered in file order; a claim banner makes one the
// player's again. A mine has no site record: its cache's loot line names it, per body.
TEST(SaveMigrate16, NumbersThePlayersPlotsAndLeavesGeneratedOnes) {
    const auto num = [](PartType t) { return std::to_string((int)t); };
    const auto planetoid = [](int i) { return "planetoid " + std::to_string(i) + " netid " + std::to_string(NetId_Make(NetKind::Body, (uint64_t)i)) + " rot 0 0 0 strokes 0"; };
    const std::string cube = num(PartType::Cube) + " 0 0 0 0 0", chest = num(PartType::Chest) + " 0 0 0 0 0";
    const std::string torch = num(PartType::Torch) + " 0 0 0 0 0";
    std::vector<std::string> lines = { "RAYLIBGAME_SAVE 16", "bodies 3", "star sol radius=1", "planet terra radius=60000", "moon luna radius=10000",
        PartPalette_Line(), "extras", "structure_site terra 7 0.0000000 1.0000000 0.0000000 ruin An old ruin",
        "structure_loot terra 6 0 mine_cache 11", "structure_break terra 7 0 0 0 0 " + num(PartType::Chest) + " ruin_chest 12", "end_extras",
        planetoid(0), "plots7 7",
        "plot 1 100.0000 0.0000 0.0000 2 0.0", "-1", cube,                                             // a player's
        "plot 2 0.0000 0.0000 100.0000 1 0.0", num(PartType::RuinCache) + " 0 0 0 0 0",                // a ruin's cache
        "plot 3 0.0000 0.0000 -100.0000 1 0.0", num(PartType::Meteorite) + " 0 0 0 0 0",               // a meteorite
        "plot 4 0.0000 60000.0000 0.0000 1 0.0", cube,                                                 // on the structure site
        "plot 5 -100.0000 0.0000 0.0000 2 0.0", "frame 1 0 0 0 0 1", num(PartType::RuinCache) + " 0 0 0 0 0", num(PartType::ClaimBanner) + " 1 0 0 0 0",
        "plot 6 0.0000 -59000.0000 0.0000 1 0.0", chest,                                               // a mine: its loot line
        "plot 7 0.0000 -59000.0000 500.0000 1 0.0", chest,                                             // a broken-open prop's line
        "plot 8 0.0000 -59000.0000 900.0000 5 0.0", chest, torch, torch, torch, torch,                 // a mine, chest filled: no line
        "plot 9 0.0000 -59000.0000 1300.0000 3 0.0", "-1", torch, torch,                               // its chest broken
        "plot 10 0.0000 -59000.0000 1700.0000 4 0.0", chest, torch, torch, cube,                       // something more: a player's
        planetoid(1), "plots7 1",
        "plot 6 100.0000 0.0000 0.0000 1 0.0", chest };                                                // another body's plot 6: a player's
    MigrateContext ctx;
    std::string error;
    ASSERT_TRUE(Save_Migrate(16, lines, ctx, error)) << error;
    std::vector<std::string> heads;
    for (const std::string& l : lines) if (l.rfind("plot ", 0) == 0) heads.push_back(l);
    EXPECT_EQ(heads, (std::vector<std::string>{ "plot 1 100.0000 0.0000 0.0000 2 0.0 1", "plot 2 0.0000 0.0000 100.0000 1 0.0",
        "plot 3 0.0000 0.0000 -100.0000 1 0.0", "plot 4 0.0000 60000.0000 0.0000 1 0.0", "plot 5 -100.0000 0.0000 0.0000 2 0.0 2",
        "plot 6 0.0000 -59000.0000 0.0000 1 0.0", "plot 7 0.0000 -59000.0000 500.0000 1 0.0", "plot 8 0.0000 -59000.0000 900.0000 5 0.0", "plot 9 0.0000 -59000.0000 1300.0000 3 0.0",
        "plot 10 0.0000 -59000.0000 1700.0000 4 0.0 3", "plot 6 100.0000 0.0000 0.0000 1 0.0 4" }));
}

// (#3540) Every step: from each supported version the chain reaches the current one. A version bump with no step fails here.
TEST(SaveMigrate, EverySupportedVersionReachesTheCurrentOne) {
    for (int v = kOldestSaveVersion; v <= kSaveVersion; ++v) {
        std::vector<std::string> lines = { "RAYLIBGAME_SAVE " + std::to_string(v), "camera 1 2 3" };
        MigrateContext ctx;
        std::string error;
        ASSERT_TRUE(Save_Migrate(v, lines, ctx, error)) << "from " << v << ": " << error;
        EXPECT_EQ(lines[0], "RAYLIBGAME_SAVE " + std::to_string(kSaveVersion));
        EXPECT_EQ(ctx.from, v);
        EXPECT_EQ(ctx.to, kSaveVersion);
        EXPECT_TRUE(ctx.dropped.empty());
    }
}

// The golden save of each version (tests/saves/v<N>) migrates, and changes only what its steps say: the header, the palette
// line a 13 file gets after its camera line (14), and a founding number on the end of plot headers (17).
TEST(SaveMigrate, EveryGoldenSaveChangesOnlyWhatItsStepsSay) {
    for (int v = kOldestSaveVersion; v <= kSaveVersion; ++v) {
        SCOPED_TRACE("tests/saves/v" + std::to_string(v));
        std::vector<std::string> before;
        ASSERT_TRUE(Save_ReadLines("tests/saves/v" + std::to_string(v) + "/world.sav", before)) << "no golden save (or not run from the repo root)";
        ASSERT_FALSE(before.empty());
        ASSERT_EQ(before[0], "RAYLIBGAME_SAVE " + std::to_string(v));
        std::vector<std::string> lines = before;
        MigrateContext ctx;
        std::string error;
        ASSERT_TRUE(Save_Migrate(v, lines, ctx, error)) << error;
        if (v == 13) {
            const auto at = std::find(lines.begin(), lines.end(), std::string(PartPalette_V13Line()));
            ASSERT_NE(at, lines.end());
            EXPECT_EQ((at - 1)->rfind("camera ", 0), 0u);
            lines.erase(at);
        }
        ASSERT_EQ(lines.size(), before.size());
        for (size_t i = 1; i < lines.size(); ++i) {
            if (lines[i] == before[i]) continue;
            EXPECT_LT(v, 17) << before[i];
            EXPECT_EQ(before[i].rfind("plot ", 0), 0u) << before[i];
            EXPECT_EQ(lines[i].rfind(before[i] + " ", 0), 0u) << lines[i];
        }
    }
}

TEST(SaveMigrate13, ThePaletteLineGoesAfterTheCameraLine) {
    std::vector<std::string> lines = { "RAYLIBGAME_SAVE 13", "seed 42", "camera 1 2 3", "body 0" };
    MigrateContext ctx;
    std::string error;
    ASSERT_TRUE(Save_Migrate(13, lines, ctx, error)) << error;
    EXPECT_EQ(lines, (std::vector<std::string>{ "RAYLIBGAME_SAVE " + std::to_string(kSaveVersion), "seed 42", "camera 1 2 3",
        PartPalette_V13Line(), "body 0" }));
}

// What cannot load: a 13 file with no camera line, and a version with no step from it.
TEST(SaveMigrate13, NoCameraLineFailsAndSoDoesAVersionBeforeTheOldest) {
    std::vector<std::string> lines = { "RAYLIBGAME_SAVE 13", "seed 42" };
    MigrateContext ctx;
    std::string error;
    EXPECT_FALSE(Save_Migrate(13, lines, ctx, error));
    EXPECT_NE(error.find("migration from version 13 failed"), std::string::npos) << error;
    EXPECT_FALSE(Save_Migrate(kOldestSaveVersion - 1, lines, ctx, error));
    EXPECT_NE(error.find("no migration from version"), std::string::npos) << error;
}

#endif // RAYLIBGAME_UNIT_TESTS
