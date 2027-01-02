#include "cliflags.h"

#include <cstdlib>
#include <cstring>
#include <initializer_list>

namespace {
    // A new flag goes here too (the CliFlags.ListsEveryParsedFlag test reads the parsers' sources).
    const char* const kFlags[] = {
        "--aa", "--ab-a", "--ab-b", "--ab-max-delta", "--ab-metric", "--ab-order", "--ab-runs", "--ab-seed", "--at-save",
        "--autosave-minutes", "--bench", "--bench-biome", "--bench-fluid-cpu", "--bench-fluid-cpu-asleep",
        "--bench-fluid-cpu-canal", "--bench-fluid-cpu-canal-steady", "--bench-fluid-cpu-dam", "--bench-fluid-cpu-lake",
        "--bench-fluid-cpu-river", "--bench-fluid-publish", "--bench-fly", "--bench-fly-alt", "--bench-fly-back",
        "--bench-height", "--bench-inventory-fps", "--bench-pitch", "--bench-pond", "--bench-stand", "--bench-toward",
        "--bench-turn", "--bench-unfocus", "--bench-uphill", "--bench-walk", "--bench-window", "--bodies", "--bots",
        "--cache-verts", "--cam", "--cave-islands", "--cave-mouths", "--cave-stats", "--cave-wet-stats", "--component-costs",
        "--check-shaders", "--count", "--crack-check", "--dam-divert-full", "--day", "--death-drops", "--dig-lod-flush", "--dump-system",
        "--first", "--fixed-dt", "--force-showers", "--fps", "--frames", "--fullscreen", "--gif", "--grass-dist", "--gym",
        "--gym-bot-level", "--gym-creature", "--gym-cunning", "--gym-difficulty", "--gym-eval", "--gym-fights",
        "--gym-force-move", "--gym-grid", "--gym-group", "--gym-kit-on-roster", "--gym-kits", "--gym-knobs", "--gym-legacy",
        "--gym-map", "--gym-map-mode", "--gym-map-out", "--gym-max", "--gym-mind-difficulty", "--gym-no-habits",
        "--gym-no-weaponrules", "--gym-personality", "--gym-pop", "--gym-roster", "--gym-roster-report",
        "--gym-roster-set", "--gym-search", "--gym-search-out", "--gym-set", "--gym-squad", "--gym-squad-tokens",
        "--gym-style-switch", "--gym-trace", "--gym-trace-every", "--gym-worst", "--headlamp", "--headless", "--help",
        "--hillshade-mpp", "--history", "--host", "--host-draw", "--host-edits", "--host-password", "--inventory", "--join",
        "--join-password", "--load", "--lod", "--lod-fast", "--log-level", "--look-down", "--max-players", "--name",
        "--native-window", "--nocull", "--no-eye-smooth", "--no-foliage", "--no-history", "--no-hud", "--no-msaa",
        "--occlusion-estimate", "--occ-view", "--ore-slices", "--ore-stats", "--outcrop-high", "--overlay", "--perf-log",
        "--plan-check", "--plan-key", "--plan-kind", "--plan-model", "--plan-no-grammar", "--plan-out", "--plan-seed",
        "--plan-url", "--play-load", "--play-new", "--port", "--port-free", "--preload", "--preload-spawn", "--probe-films",
        "--probe-water", "--profile-density", "--pvp", "--record", "--record-compare", "--record-continue",
        "--record-every", "--record-hud", "--record-on-cue", "--record-start", "--record-time-dt", "--render-scale",
        "--ride-spin", "--sandbox", "--scenario", "--scenario-ab", "--scenario-keep", "--scenario-list",
        "--scenario-no-record", "--scenario-out", "--scenario-report", "--seed", "--seed-survey", "--server", "--session",
        "--sheet", "--shot-animals", "--shot-anvil", "--shot-avatar", "--shot-biomes", "--shot-campfire",
        "--shot-cave-mouth", "--shot-chest", "--shot-claims", "--shot-clouds", "--shot-dig", "--shot-far-forest",
        "--shot-forest", "--shot-game-window", "--shot-giant", "--shot-glow", "--shot-graves", "--shot-hillshade",
        "--shot-hud", "--shot-icons", "--shot-inventory", "--shot-limb", "--shot-machines", "--shot-mountain",
        "--shot-mp-menu", "--shot-particles", "--shot-preview", "--shot-room", "--shot-settings", "--shot-shadow",
        "--shot-shelter", "--shot-tabs", "--shot-team", "--shot-terrain", "--size", "--soak", "--soak-steps", "--spawn-dir",
        "--spawn-latlon", "--spin-rate", "--spin-test", "--structure-bench", "--structure-plans", "--suit", "--sun",
        "--sun-elev", "--sweep-look", "--system", "--telescope", "--telescope-target", "--test-airjump",
        "--test-animal-path", "--test-animals", "--test-bed", "--test-biomes", "--test-bite", "--test-blueprint",
        "--test-bucket", "--test-bug-report", "--test-build", "--test-caves", "--test-cave-water", "--test-chop",
        "--test-claim-offline", "--test-claims", "--test-combat", "--test-compute", "--test-container-cursor",
        "--test-crafting", "--test-crafting-screen", "--test-crash", "--test-dam", "--test-damage", "--test-dam-break",
        "--test-dam-divert", "--test-database", "--test-decor", "--test-dig", "--test-dig-lod", "--test-dig-shape",
        "--test-doorway", "--test-dungeon", "--test-dungeon-traps", "--test-f2", "--test-facing", "--test-factory",
        "--test-fall", "--test-farm", "--test-fill", "--test-fingerprint", "--test-fishing", "--test-flow",
        "--test-flow-meter", "--test-flow-sea", "--test-flow-shade", "--test-fluid-load", "--test-fluid-settle",
        "--test-fly", "--test-flycam", "--test-flyfollow", "--test-foundation", "--test-gamemode", "--test-gravity",
        "--test-headless", "--test-heat", "--test-hole", "--test-host", "--test-hotbar", "--test-hover", "--test-hunger",
        "--test-contraption", "--test-idle-drift", "--test-interest", "--test-inv-cursor", "--test-inventory", "--test-join",
        "--test-joined-items", "--test-lamps", "--test-leak", "--test-leak-parts", "--test-ledge", "--test-load-hold",
        "--test-machines", "--test-machine-stack", "--test-mantle", "--test-map", "--test-materials", "--test-menus",
        "--test-meteor", "--test-mine", "--test-moon", "--test-mp-bots", "--test-mp-menu", "--test-net",
        "--test-net-abuse", "--test-net-animals", "--test-net-build", "--test-net-claims", "--test-net-dig",
        "--test-net-guard", "--test-netids", "--test-net-interest", "--test-net-machines", "--test-net-move",
        "--test-net-plants", "--test-netproto", "--test-net-quests", "--test-net-sync", "--test-newworld", "--test-oil",
        "--test-orbit", "--test-paint", "--test-park", "--test-part-wall", "--test-pause", "--test-persist",
        "--test-pickups", "--test-placement", "--test-planet-walk", "--test-player-cost", "--test-pond", "--test-posture",
        "--test-precision", "--test-pressure", "--test-progression", "--test-pump", "--test-pump-boiler",
        "--test-pump-hand", "--test-quest-pins", "--test-quests", "--test-recipes", "--test-reload", "--test-ride",
        "--test-ring", "--test-rivers", "--test-rocket", "--test-saveload", "--test-saves", "--test-save-split",
        "--test-server-admin", "--test-shower", "--test-skills", "--test-smallbody", "--test-spring", "--test-stand",
        "--test-station", "--test-structures", "--test-suffocate", "--test-suit", "--test-surface-velocity",
        "--test-team-quests", "--test-teams", "--test-telescope-close", "--test-terrain-gpu", "--test-threats",
        "--test-time", "--test-time-follow", "--test-tools", "--test-tor", "--test-torch", "--test-trapping",
        "--test-trees", "--test-two-players", "--test-vein", "--test-viewmodel", "--test-walk", "--test-wall",
        "--test-water", "--test-water-speed", "--test-weather", "--test-wind", "--threat-seed", "--tier-report",
        "--time-scale", "--to-slide", "--tree-dist", "--ui", "--ui-scale", "--underground-regions", "--video",
        "--view-fall", "--view-fall-dist", "--vram", "--water-stats", "--window",
    };

    bool Known(const char* a) {
        for (const char* f : kFlags)
            if (!strcmp(a, f)) return true;
        return false;
    }
    // Their value is any text, so it may start with "--".
    bool TakesFreeText(const char* a) { return !strcmp(a, "--name") || !strcmp(a, "--join-password") || !strcmp(a, "--host-password"); }
    // --test-* flags that run without --bench (early exits in main, or self-tests that print and return); every
    // other --test-* runs only inside a bench world, so without --bench it sat at the title menu until timeout (#5374).
    bool TestNeedsBench(const char* a) {
        if (strncmp(a, "--test-", 7) != 0) return false;
        for (const char* f : { "--test-netproto", "--test-claims", "--test-surface-velocity", "--test-net-guard",
                               "--test-server-admin", "--test-net-interest", "--test-crash", "--test-machine-stack",
                               "--test-saves", "--test-team-quests", "--test-compute", "--test-heat" })
            if (!strcmp(a, f)) return false;
        return true;
    }
}

const char* CliFlags_FirstUnknown(int argc, const char* const* argv) {
    for (int i = 1; i < argc; ++i) {
        if (strncmp(argv[i], "--", 2) != 0) continue;
        if (!Known(argv[i])) return argv[i];
        if (TakesFreeText(argv[i])) ++i;
    }
    return nullptr;
}

bool CliFlags_WantsHelp(int argc, const char* const* argv) {
    for (int i = 1; i < argc; ++i) {
        if (!strcmp(argv[i], "--help") || !strcmp(argv[i], "-h")) return true;
        if (TakesFreeText(argv[i])) ++i;
    }
    return false;
}

void CliFlags_PrintHelp(FILE* out) {
    fprintf(out, "usage: game [--flag [value...]]...   (no flags: the main menu)\nflags:\n");
    size_t column = 0;
    for (const char* f : kFlags) {
        const size_t n = strlen(f) + 1;
        if (column + n > 100) { fputc('\n', out); column = 0; }
        fprintf(out, " %s", f);
        column += n;
    }
    fputc('\n', out);
}

int CliFlags_Check(int argc, const char* const* argv) {
    if (CliFlags_WantsHelp(argc, argv)) { CliFlags_PrintHelp(stdout); return 0; }
    if (const char* bad = CliFlags_FirstUnknown(argc, argv)) {
        fprintf(stderr, "unknown flag: %s (--help lists the flags)\n", bad);
        return 2;
    }
    const char* need = nullptr;
    double benchSeconds = 0.0;
    for (int i = 1; i < argc; ++i) {
        if (TakesFreeText(argv[i])) { ++i; continue; }
        if (!strcmp(argv[i], "--bench")) benchSeconds = (i + 1 < argc) ? atof(argv[i + 1]) : 10.0; // as main.cpp parses it
        else if (!need && TestNeedsBench(argv[i])) need = argv[i];
    }
    if (need && benchSeconds <= 0.0) {
        fprintf(stderr, "%s needs --bench (e.g. --bench 3 %s)\n", need, need);
        return 2;
    }
    return -1;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <fstream>
#include <iterator>
#include <regex>
#include <string>
#include <vector>

namespace {
    const char* Unknown(std::vector<const char*> a) {
        a.insert(a.begin(), "game");
        return CliFlags_FirstUnknown((int)a.size(), a.data());
    }
    int Check(std::vector<const char*> a) {
        a.insert(a.begin(), "game");
        return CliFlags_Check((int)a.size(), a.data());
    }
}

TEST(CliFlags, KnownFlagsAndTheirValuesPass) {
    EXPECT_EQ(Unknown({}), nullptr);
    EXPECT_EQ(Unknown({ "--scenario", "space/x", "--scenario-no-record" }), nullptr);
    EXPECT_EQ(Unknown({ "--sun-elev", "-30", "+connect_lobby", "123" }), nullptr);
    EXPECT_EQ(Unknown({ "--server", "server.cfg", "--sandbox" }), nullptr);
    EXPECT_EQ(Unknown({ "--join", "host", "--name", "--x", "--join-password", "--y" }), nullptr);
}

TEST(CliFlags, AnUnknownFlagIsNamed) {
    EXPECT_STREQ(Unknown({ "--bench", "1", "--bnech" }), "--bnech");
    EXPECT_STREQ(Unknown({ "--seed=42" }), "--seed=42");
    EXPECT_STREQ(Unknown({ "--test-" }), "--test-");
}

TEST(CliFlags, ExitCodes) {
    EXPECT_EQ(Check({ "--day" }), -1);
    EXPECT_EQ(Check({ "--nope" }), 2);
    EXPECT_EQ(Check({ "--help" }), 0);
    EXPECT_EQ(Check({ "-h" }), 0);
}

TEST(CliFlags, BenchRequiredForWorldTests) {
    EXPECT_EQ(Check({ "--test-progression" }), 2);
    EXPECT_EQ(Check({ "--test-progression", "full" }), 2);
    EXPECT_EQ(Check({ "--test-progression", "--bench", "0" }), 2);
    EXPECT_EQ(Check({ "--test-netproto", "--test-progression" }), 2);
    EXPECT_EQ(Check({ "--test-progression", "--bench", "3" }), -1);
    EXPECT_EQ(Check({ "--bench", "3", "--test-progression" }), -1);
    EXPECT_EQ(Check({ "--test-progression", "--bench" }), -1);
    EXPECT_EQ(Check({ "--test-netproto" }), -1);
    EXPECT_EQ(Check({ "--test-crash", "segv" }), -1);
    EXPECT_EQ(Check({ "--test-machine-stack" }), -1);
    EXPECT_EQ(Check({ "--test-saves" }), -1);
    EXPECT_EQ(Check({ "--test-team-quests" }), -1);
    EXPECT_EQ(Check({ "--test-compute" }), -1);
    EXPECT_EQ(Check({ "--test-heat" }), -1);
}

TEST(CliFlags, ListsEveryParsedFlag) { // run from the repo root
    const std::regex parsed("(==\\s*|!=\\s*|strcmp\\(argv\\[\\w+\\],\\s*)\"(--[A-Za-z0-9-]+)\"");
    for (const char* file : { "main", "scenario", "scenarioab", "scenarioreport", "spar", "gymsearch", "recorder", "structplan_tool" }) {
        std::ifstream in(std::string("src/space/") + file + ".cpp");
        ASSERT_TRUE(in.good()) << file;
        const std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
        int found = 0;
        for (std::sregex_iterator it(text.begin(), text.end(), parsed), end; it != end; ++it, ++found) {
            const std::string flag = (*it)[2].str();
            EXPECT_EQ(Unknown({ flag.c_str() }), nullptr) << file << ".cpp parses " << flag << ", not listed in cliflags.cpp";
        }
        EXPECT_GT(found, 0) << file;
    }
}
#endif
