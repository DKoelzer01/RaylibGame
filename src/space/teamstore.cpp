#include "teamstore.h"

#include "blueprint.h"
#include "caches.h"
#include "navigation.h"
#include "research.h"
#include "spelllibrary.h"
#include "teamquests.h"
#include "tome.h"

#include <cstring>
#include <sstream>

namespace {
// A section: its name (the save keyword is team_<name>) and the module's own text form of one team's state.
struct Section {
    const char* name;
    std::string (*get)(int team);
    void (*load)(int team, const std::string& text);  // the world save's block back (null: the module saves it itself)
    void (*apply)(int team, const std::string& text); // a client: the host's text ("" when the host had none)
};
void ApplyMap(int, const std::string& text) { Nav_MergeTilesText(text); } // added to the local map: the player keeps their own
void ApplyPins(int, const std::string& text) { Nav_SetTeamPins(text); } // the team's pins replace the ones shown
const Section kSections[] = {
    {"research", Research_TeamText, Research_SetTeamText, Research_SetTeamText}, // (#1030) ResearchState::Text lines
    {"map", TeamQuests_TilesText, nullptr, ApplyMap}, // (#338) saved with the team's book (team_tiles); Nav_TilesText lines
    {"blueprints", Blueprint_TeamText, Blueprint_SetTeamText, Blueprint_ApplyTeamText}, // the team library: .bp texts
    {"pins", TeamQuests_PinsText, TeamQuests_SetPinsText, ApplyPins}, // (#1886) the team's shared map pins (MsgMapPin): Nav_PinsText lines
    {"alt_recipes", Caches_TeamAltsText, Caches_SetTeamAltsText, Caches_SetTeamAltsText}, // (#2072) alternate recipes from caches: one id a line
    {"spells", SpellLibrary_TeamText, SpellLibrary_SetTeamText, SpellLibrary_SetTeamText}, // (#2920) the team spellbook
};

int localTeam = 0; // a client's team, in the host's ids

const Section* FindSection(const std::string& name) {
    for (const Section& s : kSections) if (name == s.name) return &s;
    return nullptr;
}
} // namespace

std::string TeamStore_Text(int team) {
    std::string out;
    for (const Section& s : kSections) {
        std::string body = s.get(team);
        if (body.empty()) continue;
        if (body.back() != '\n') body += '\n';
        out += "section "; out += s.name; out += "\n"; out += body; out += "section_end\n";
    }
    return out;
}

bool TeamStore_SetText(int team, const std::string& text) {
    bool seen[sizeof(kSections) / sizeof(kSections[0])] = {};
    bool any = false;
    std::istringstream in(text);
    for (std::string line; std::getline(in, line);) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.compare(0, 8, "section ") != 0) continue;
        any = true;
        const Section* s = FindSection(line.substr(8));
        std::string body;
        for (std::string l; std::getline(in, l);) {
            if (!l.empty() && l.back() == '\r') l.pop_back();
            if (l == "section_end") break;
            body += l; body += '\n';
        }
        if (!s) continue; // a section this build doesn't know
        s->apply(team, body);
        seen[s - kSections] = true;
    }
    if (!any) return false;
    for (const Section& s : kSections) if (!seen[&s - kSections]) s.apply(team, "");
    return true;
}

void TeamStore_ApplyFromHost(int team, const std::string& text) {
    localTeam = team;
    if (!TeamStore_SetText(team, text)) for (const Section& s : kSections) s.apply(team, ""); // (no section: all empty)
}
int TeamStore_LocalTeam() { return localTeam; }
void TeamStore_ResetLocalTeam() { localTeam = 0; }

void TeamStore_Forget(int team) {
    for (const Section& s : kSections) if (s.load) s.load(team, ""); // (the map saves with the team's book: no load)
    Tome_SetTeamText(team, "");
}

void TeamStore_SaveTeam(FILE* f, int team) {
    for (const Section& s : kSections) {
        if (!s.load) continue; // the module saves it itself
        std::string body = s.get(team);
        if (body.empty()) continue;
        if (body.back() != '\n') body += '\n';
        fprintf(f, "team_%s %d\n%steam_%s_end\n", s.name, team, body.c_str(), s.name);
    }
}

bool TeamStore_LoadLine(const char* tok, FILE* f) {
    if (strncmp(tok, "team_", 5) != 0) return false;
    const Section* s = FindSection(tok + 5);
    if (!s || !s->load) return false;
    int id = 0;
    if (fscanf(f, " %d", &id) != 1) return true;
    const std::string end = std::string("team_") + s->name + "_end";
    // Read whole lines (a research "done" line outgrows any fixed buffer) up to the end keyword.
    std::string text, line;
    bool skippedRest = false; // the rest of the header line comes first
    for (int c; (c = fgetc(f)) != EOF;) {
        if (c != '\n') { line += (char)c; continue; }
        if (!skippedRest) { skippedRest = true; line.clear(); continue; }
        if (!line.empty() && line.back() == '\r') line.pop_back();
        const size_t a = line.find_first_not_of(" \t");
        if (a != std::string::npos && line.compare(a, end.size(), end) == 0) break;
        text += line; text += '\n';
        line.clear();
    }
    if (id > 0) s->load(id, text);
    return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#1886): the store's text round trip, team separation and the save block ----
#include <gtest/gtest.h>
#include "unit_helpers.h"

#include "playerrecord.h"

namespace {
struct TeamStoreTest : ::testing::Test {
    void SetUp() override { Teams_Reset(); }
    void TearDown() override { Teams_Reset(); }
};
} // namespace

TEST_F(TeamStoreTest, TextRoundTripsResearch) {
    ResearchState& a = Research_Team(3);
    a.done = {"basic_tools", "smelting"};
    a.queue = {"steam_power"};
    a.progress["steam_power"] = 12;
    const std::string text = TeamStore_Text(3);
    EXPECT_NE(text.find("section research\n"), std::string::npos) << text;
    const std::string want = Research_TeamText(3);

    Teams_Reset();
    ASSERT_TRUE(TeamStore_SetText(3, text));
    EXPECT_EQ(Research_TeamText(3), want) << "a client applying the host's text gets the same research";
    EXPECT_EQ(TeamStore_Text(3), text);
}

TEST_F(TeamStoreTest, TeamsStaySeparate) {
    Research_Team(1).done = {"smelting"};
    Research_Team(2).done = {"basic_tools"};
    const std::string one = TeamStore_Text(1);
    EXPECT_EQ(one.find("basic_tools"), std::string::npos) << "team 2's research isn't in team 1's text";
    ASSERT_TRUE(TeamStore_SetText(2, one));
    EXPECT_TRUE(Research_Team(2).done.count("smelting"));
    EXPECT_FALSE(Research_Team(2).done.count("basic_tools")) << "applying replaces, it doesn't merge";
    EXPECT_TRUE(Research_Team(1).done.count("smelting")) << "team 1 untouched";
}

TEST_F(TeamStoreTest, MissingSectionClearsUnknownIsSkipped) {
    Research_Team(4).done = {"smelting"};
    ASSERT_TRUE(TeamStore_SetText(4, "section future_thing\nwhatever 1\nsection_end\n"));
    EXPECT_EQ(Research_TeamText(4), "") << "the host sent no research: the team has none";
    EXPECT_FALSE(TeamStore_SetText(4, "")) << "no section at all is not a valid text";
    EXPECT_TRUE(TeamStore_Text(4).empty());
}

TEST_F(TeamStoreTest, SaveBlockLoadsBack) {
    ResearchState& a = Research_Team(5);
    a.done = {"smelting", "basic_tools"};
    a.insight = 2.5;
    const std::string want = Research_TeamText(5);
    FILE* f = UnitTest::ScratchFile();
    ASSERT_NE(f, nullptr);
    TeamStore_SaveTeam(f, 5);
    fprintf(f, "after 1\n");
    rewind(f);
    Teams_Reset();
    char tok[64];
    ASSERT_EQ(fscanf(f, " %63s", tok), 1);
    EXPECT_STREQ(tok, "team_research") << "research keeps its #1030 save keyword";
    ASSERT_TRUE(TeamStore_LoadLine(tok, f));
    EXPECT_EQ(Research_TeamText(5), want);
    ASSERT_EQ(fscanf(f, " %63s", tok), 1);
    EXPECT_STREQ(tok, "after") << "the block stops at its end line";
    EXPECT_FALSE(TeamStore_LoadLine("team_member", f)) << "not a store keyword";
    fclose(f);
}

namespace {
const Vector3 kSpotA = { 0.0f, 1.0f, 0.0f };
const Vector3 kSpotB = { 0.0f, 0.0f, 1.0f }; // a quarter of the way round: no tiles in common with A
constexpr float kR = 60000.0f;
struct TeamMapTest : TeamStoreTest {
    void SetUp() override { TeamStoreTest::SetUp(); TeamQuests_Reset(); Nav_Reset(); }
    void TearDown() override { TeamQuests_Reset(); Nav_Reset(); TeamStoreTest::TearDown(); }
};
} // namespace

TEST_F(TeamMapTest, ClientMapGetsTheTeamsTilesAndKeepsItsOwn) {
    const int team = 9101;
    const int tiles = TeamQuests_Explore(team, "terra", kSpotA, kR);
    ASSERT_GT(tiles, 0);
    const std::string text = TeamStore_Text(team);
    EXPECT_NE(text.find("section map\n"), std::string::npos) << text;

    NavTiles mine; // the client explored somewhere else itself
    Nav_RevealTiles(kSpotB, kR, mine["terra"]);
    Nav_MergeTilesText(Nav_TilesText(mine));
    const int own = Nav_ExploredTiles("terra");
    ASSERT_TRUE(TeamStore_SetText(team, text));
    EXPECT_EQ(Nav_ExploredTiles("terra"), own + tiles) << "the team's tiles are added to the client's own";
    ASSERT_TRUE(TeamStore_SetText(team, "section research\nsection_end\n"));
    EXPECT_EQ(Nav_ExploredTiles("terra"), own + tiles) << "a text without a map never clears the local one";
}

TEST_F(TeamMapTest, AMoverCarriesTheGroundTheyExplored) {
    const int oldTeam = 9102, newTeam = 9103;
    const std::string uuid = PlayerId_FromName("mover");
    const int mine = TeamQuests_Explore(oldTeam, "terra", kSpotA, kR, uuid);
    ASSERT_GT(mine, 0);

    FILE* f = UnitTest::ScratchFile(); // the player's tiles survive a world save (a reset forgets the teams' unstored tiles too)
    ASSERT_NE(f, nullptr);
    TeamQuests_SavePlayers(f);
    rewind(f);
    TeamQuests_Reset();
    char tok[64];
    ASSERT_EQ(fscanf(f, " %63s", tok), 1);
    ASSERT_TRUE(TeamQuests_LoadPlayerLine(tok, f));
    EXPECT_EQ(fscanf(f, " %63s", tok), EOF) << "the block read to its end";
    fclose(f);

    TeamQuests_Explore(oldTeam, "terra", kSpotB, kR); // a teammate's ground: stays with the old team
    const int theirs = TeamQuests_Explore(newTeam, "luna", kSpotA, 20000.0f);
    EXPECT_EQ(TeamQuests_CarryPlayer(uuid, newTeam), mine) << "the mover's own tiles join the new team";
    NavTiles got;
    Nav_TilesFromText(TeamQuests_TilesText(newTeam), got);
    EXPECT_EQ((int)got["terra"].size(), mine) << "only the mover's own ground, not the old teammate's";
    EXPECT_EQ((int)got["luna"].size(), theirs) << "what the team had stays";
    EXPECT_GE(TeamQuests_Explored(newTeam), (double)(mine + theirs)) << "\"explored\" rises to the union";
    EXPECT_EQ(TeamQuests_CarryPlayer(uuid, newTeam), 0) << "carrying twice adds nothing";
    EXPECT_EQ(TeamQuests_CarryPlayer(PlayerId_FromName("nobody"), newTeam), 0);
}

TEST(NavTiles, TextRoundTrips) {
    NavTiles a;
    Nav_RevealTiles(kSpotA, kR, a["terra"]);
    Nav_RevealTiles(kSpotB, 20000.0f, a["luna"]);
    NavTiles b;
    Nav_TilesFromText(Nav_TilesText(a), b);
    EXPECT_EQ(a, b);
}

namespace {
const char* kTower = "# Blueprint\nname tower\nparts 2\n0 0 0 0 0 0\n0 0 1 0 0 0\n";
const char* kWall = "name wall\r\nparts 1\r\n0 1 0 0 0 0\r\n"; // CRLF, as a Windows file
} // namespace

TEST_F(TeamStoreTest, BlueprintLibraryRoundTripsAndSaves) {
    const int team = 9201;
    Blueprint_AddToTeam(team, kTower);
    Blueprint_AddToTeam(team, kWall);
    Blueprint_AddToTeam(team, kTower); // the same one twice is kept once
    Blueprint_AddToTeam(team, "name empty\nparts 0\n"); // no parts: not kept
    ASSERT_EQ(Blueprint_TeamCount(team), 2);
    const std::string lib = Blueprint_TeamText(team);
    const std::string text = TeamStore_Text(team);
    EXPECT_NE(text.find("section blueprints\n"), std::string::npos) << text;

    FILE* f = UnitTest::ScratchFile(); // the world save's block
    ASSERT_NE(f, nullptr);
    TeamStore_SaveTeam(f, team);
    rewind(f);
    Teams_Reset();
    EXPECT_EQ(Blueprint_TeamCount(team), 0) << "a reset forgets the libraries";
    char tok[64];
    ASSERT_EQ(fscanf(f, " %63s", tok), 1);
    EXPECT_STREQ(tok, "team_blueprints");
    ASSERT_TRUE(TeamStore_LoadLine(tok, f));
    fclose(f);
    EXPECT_EQ(Blueprint_TeamText(team), lib) << "loaded back as saved";

    Teams_Reset();
    ASSERT_TRUE(TeamStore_SetText(team, text)); // a client gets its team's library
    EXPECT_EQ(Blueprint_LocalTeam(), team) << "a client's N shows the team it was sent";
    EXPECT_EQ(Blueprint_TeamText(team), lib);
    ASSERT_TRUE(TeamStore_SetText(team, "section research\nsection_end\n"));
    EXPECT_EQ(Blueprint_TeamCount(team), 0) << "the host sent no library: the team has none";
}

TEST_F(TeamStoreTest, NListsTheTeamsBlueprintsFirst) {
    const int team = 9202;
    ASSERT_TRUE(TeamStore_SetText(team, "section blueprints\nblueprint\n" + std::string(kTower) + "blueprint_end\nsection_end\n"));
    const std::vector<Blueprint>& list = Blueprint_List();
    ASSERT_FALSE(list.empty());
    EXPECT_EQ(list.front().name, "tower");
    EXPECT_EQ(list.front().team, team);
    EXPECT_EQ(list.front().parts.size(), 2u);
    for (size_t i = 1; i < list.size(); ++i) EXPECT_EQ(list[i].team, 0) << "then files: the player's and the presets";
}

TEST_F(TeamStoreTest, AnEmptiedTeamsStoresAreForgotten) {
    const int team = 9401, other = 9402;
    ResearchState& a = Research_Team(team);
    a.done = {"smelting"};
    a.queue = {"steam_power"};
    Blueprint_AddToTeam(team, kTower);
    Tome_Team(team).pages.insert("far_sight");
    Caches_AddTeamAlt(team, "packed_coke");
    ASSERT_TRUE(TeamQuests_SetPin(team, true, "terra", Vector3{ 0.0f, 1.0f, 0.0f }, "Camp"));
    Research_Team(other).done = {"basic_tools"};
    ASSERT_FALSE(TeamStore_Text(team).empty());
    ASSERT_FALSE(Tome_Team(team).pages.empty());
    ASSERT_FALSE(Caches_TeamAlts(team).empty());
    ASSERT_EQ(TeamQuests_PinCount(team), 1);

    TeamStore_Forget(team);
    EXPECT_TRUE(TeamStore_Text(team).empty());
    EXPECT_EQ(Research_TeamText(team), "");
    EXPECT_EQ(Blueprint_TeamCount(team), 0);
    EXPECT_TRUE(Tome_Team(team).pages.empty());
    EXPECT_TRUE(Caches_TeamAlts(team).empty());
    EXPECT_EQ(TeamQuests_PinCount(team), 0);
    EXPECT_EQ(Research_Team(other).done.count("basic_tools"), 1) << "another team untouched";
}

TEST_F(TeamMapTest, PinsAreTheTeamsAndReachItsMembers) {
    const int a = 9201, b = 9202;
    ASSERT_TRUE(TeamQuests_SetPin(a, true, "terra", kSpotA, "Copper hill"));
    ASSERT_TRUE(TeamQuests_SetPin(a, true, "terra", kSpotB, "Copper hill")) << "a second member's pin of the same name";
    EXPECT_EQ(TeamQuests_PinCount(a), 2);
    EXPECT_EQ(TeamQuests_PinCount(b), 0) << "team b's pins are its own";
    const std::string text = TeamStore_Text(a);
    EXPECT_NE(text.find("section pins\npin terra 0 1 0 Copper_hill\npin terra 0 0 1 Copper_hill_2\n"), std::string::npos) << text;
    EXPECT_EQ(TeamStore_Text(b).find("section pins"), std::string::npos);

    Nav_AddWaypoint("terra", kSpotB, "Home", false); // the client's own waypoint
    ASSERT_TRUE(TeamStore_SetText(a, text));
    EXPECT_EQ(Nav_TeamPinCount(), 2);
    EXPECT_EQ(Nav_WaypointCount(), 3) << "the team's pins beside the player's own";
    ASSERT_TRUE(TeamQuests_SetPin(a, false, "terra", kSpotA, "Copper_hill"));
    ASSERT_TRUE(TeamStore_SetText(a, TeamStore_Text(a)));
    EXPECT_EQ(Nav_TeamPinCount(), 1) << "a removed pin goes from the members' maps";
    TeamStore_ApplyFromHost(a, TeamStore_Text(b)); // (empty: what a client does with a store of nothing)
    EXPECT_EQ(Nav_TeamPinCount(), 0) << "a store without pins clears them";
    EXPECT_EQ(Nav_WaypointCount(), 1) << "...and keeps the player's own";
    TeamStore_ResetLocalTeam();

    EXPECT_FALSE(TeamQuests_SetPin(a, false, "terra", kSpotA, "nothing_here"));
    EXPECT_FALSE(TeamQuests_SetPin(a, true, "terra", Vector3{ 0, 0, 0 }, "zero"));
    EXPECT_FALSE(TeamQuests_SetPin(a, true, "terra two", kSpotA, "x")) << "body names are one word";
    EXPECT_FALSE(TeamQuests_SetPin(0, true, "terra", kSpotA, "x")) << "no team";
}

TEST_F(TeamMapTest, PinsSaveWithTheTeamAndComeWithAJoiner) {
    const int team = 9301;
    ASSERT_TRUE(TeamQuests_SetPin(team, true, "luna", kSpotB, "Crater"));
    FILE* f = UnitTest::ScratchFile();
    ASSERT_NE(f, nullptr);
    TeamStore_SaveTeam(f, team);
    rewind(f);
    TeamQuests_Reset();
    EXPECT_EQ(TeamQuests_PinCount(team), 0);
    char tok[64];
    ASSERT_EQ(fscanf(f, " %63s", tok), 1);
    EXPECT_STREQ(tok, "team_pins");
    ASSERT_TRUE(TeamStore_LoadLine(tok, f));
    fclose(f);
    EXPECT_EQ(TeamQuests_PinsText(team), "pin luna 0 0 1 Crater\n");

    const int solo = 9302;
    ASSERT_TRUE(TeamQuests_SetPin(solo, true, "terra", kSpotA, "Crater"));
    TeamQuests_Merge(solo, team);
    EXPECT_EQ(TeamQuests_PinCount(team), 2) << "a joiner's own pins come along (as their explored map does)";
}
#endif
