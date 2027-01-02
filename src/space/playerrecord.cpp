#include "playerrecord.h"
#include "menus.h"
#include "survival.h"
#include "world.h"
#include "research.h"
#include "spelllibrary.h"
#include "teamstore.h" // (#1886)
#include "teamquests.h" // (#1886)
#include "tome.h" // (#1251)
#include "focusbooks.h" // (#2595)
#include "blueprint.h" // (#1886) the team libraries
#include "textsafe.h"

#include <algorithm>
#include <cctype>
#include <cstring>
#include <filesystem>
#include <random>

namespace {
    std::vector<TeamRecord> teams;
    std::string owner;
    TeamRecord* Find(int id) { for (TeamRecord& t : teams) if (t.id == id) return &t; return nullptr; }
    // Cut to at most maxBytes without splitting a UTF-8 character: if the first dropped byte is a
    // continuation byte (0x80-0xBF), the cut fell inside a character, so back up to its lead byte.
    std::string Utf8Cut(const std::string& s, size_t maxBytes) {
        if (s.size() <= maxBytes) return s;
        size_t n = maxBytes;
        while (n > 0 && ((unsigned char)s[n] & 0xC0) == 0x80) --n;
        return s.substr(0, n);
    }
}

std::string PlayerId_New() {
    std::random_device rd;
    uint8_t b[16];
    for (int i = 0; i < 16; i += 4) { const uint32_t r = rd(); memcpy(b + i, &r, 4); }
    b[6] = (uint8_t)((b[6] & 0x0F) | 0x40); // version 4 (random)
    b[8] = (uint8_t)((b[8] & 0x3F) | 0x80); // the RFC 4122 variant
    char s[37];
    snprintf(s, sizeof(s), "%02x%02x%02x%02x-%02x%02x-%02x%02x-%02x%02x-%02x%02x%02x%02x%02x%02x",
             b[0], b[1], b[2], b[3], b[4], b[5], b[6], b[7], b[8], b[9], b[10], b[11], b[12], b[13], b[14], b[15]);
    return s;
}

bool PlayerId_Valid(const std::string& id) {
    if (id.size() != 36) return false;
    for (size_t i = 0; i < id.size(); ++i) {
        const bool dash = i == 8 || i == 13 || i == 18 || i == 23;
        if (dash ? id[i] != '-' : !isxdigit((unsigned char)id[i])) return false;
    }
    return true;
}

std::string PlayerId_Local() {
    // Settings_Load makes and saves it on the first start; a bench (no settings read) gets one for the run.
    // (#901) RAYLIBGAME_PLAYER_UUID=<uuid>: tests that are the same player in two runs (joined to a host, then single player)
    if (const char* e = getenv("RAYLIBGAME_PLAYER_UUID"); e && PlayerId_Valid(e)) settings.playerUuid = e;
    if (!PlayerId_Valid(settings.playerUuid)) settings.playerUuid = PlayerId_New();
    return settings.playerUuid;
}

std::string PlayerRecord_Dir() {
    std::string s = WorldSavePath();
    return s + ".players"; // beside <save>.regions
}
std::string PlayerRecord_Path(const std::string& uuid) { return PlayerRecord_Dir() + "/" + uuid + ".player"; }

bool Save_WriteAtomic(const std::string& path, const std::function<bool(FILE*)>& write) {
    const std::string tmp = path + ".tmp";
    FILE* f = fopen(tmp.c_str(), "w");
    if (!f) return false;
    bool ok = write(f);
    ok = fflush(f) == 0 && ok;
    ok = fclose(f) == 0 && ok;
    std::error_code ec;
    if (ok) std::filesystem::rename(tmp, path, ec); // replaces the old file (MoveFileEx with replace on Windows)
    if (!ok || ec) { std::filesystem::remove(tmp, ec); return false; }
    return true;
}

void Teams_Reset() { teams.clear(); owner.clear(); Research_Reset(); Tome_Reset(); Blueprint_ResetTeams(); FocusBooks_Clear(); SpellLibrary_Reset(); } // (#1030: research lives with the teams; #1251 the tome too; #1886 the blueprint libraries; #2595 the focus books)
const std::vector<TeamRecord>& Teams_All() { return teams; }
const std::string& Teams_Owner() { return owner; }
void Teams_SetOwner(const std::string& uuid) { owner = uuid; }

int Teams_Of(const std::string& uuid) {
    for (const TeamRecord& t : teams) for (const std::string& m : t.members) if (m == uuid) return t.id;
    return 0;
}

int Teams_Join(const std::string& uuid, const std::string& name, uint32_t colour) {
    if (const int t = Teams_Of(uuid)) return t;
    int id = 1;
    for (const TeamRecord& t : teams) id = std::max(id, t.id + 1);
    TeamRecord t;
    t.id = id; t.colour = colour & 0xFFFFFF; t.name = name.empty() ? "team" : name; t.members.push_back(uuid); t.owner = uuid;
    teams.push_back(t);
    return id;
}

void Teams_ReplaceMember(const std::string& from, const std::string& to) {
    for (TeamRecord& t : teams) for (std::string& m : t.members) if (m == from) m = to;
    if (owner == from) owner = to;
}

bool Teams_LoadLine(const char* tok, FILE* f, const std::string& localId) {
    char word[128] = {};
    if (strcmp(tok, "owner") == 0) { if (fscanf(f, " %127s", word) == 1 && PlayerId_Valid(word)) owner = word; return true; }
    if (strcmp(tok, "team") == 0) { // team <id> <colour hex> <name>
        int id = 0; unsigned colour = 0;
        if (fscanf(f, " %d %x %127s", &id, &colour, word) == 3 && id > 0 && !Find(id)) {
            // The live-rename rule (NameAcceptable, hostserver.cpp): a saved name that no longer passes falls back to the default.
            const std::string name(word);
            const bool acceptable = !name.empty() && name.size() <= 24 && TextSafe_Sanitize(name, TextKind::Name) == name && !TextSafe_HasProfanity(name);
            TeamRecord t; t.id = id; t.colour = colour & 0xFFFFFF; t.name = acceptable ? name : "team";
            teams.push_back(t);
        }
        return true;
    }
    if (strcmp(tok, "team_owner") == 0) { // (#604)
        int id = 0;
        if (fscanf(f, " %d %127s", &id, word) == 2 && PlayerId_Valid(word)) if (TeamRecord* t = Find(id)) t->owner = word;
        return true;
    }
    if (strcmp(tok, "team_member") == 0) {
        int id = 0;
        if (fscanf(f, " %d %127s", &id, word) == 2 && PlayerId_Valid(word))
            if (TeamRecord* t = Find(id)) if (std::find(t->members.begin(), t->members.end(), word) == t->members.end()) t->members.push_back(word);
        return true;
    }
    if (strcmp(tok, "team_quests") == 0) {
        // This game's team (its member, else the owner's team when the local player has none: single player opening a world
        // made on another PC continues as its owner): into the quest book. Any other: kept as text.
        int id = 0;
        fscanf(f, " %d", &id);
        const int mine = localId.empty() ? -1 : (Teams_Of(localId) ? Teams_Of(localId) : Teams_Of(owner));
        char line[512];
        if (!fgets(line, sizeof(line), f)) return true; // the rest of the team_quests line
        TeamRecord* t = Find(id);
        if (id == mine) {
            char q[64] = {};
            while (fscanf(f, " %63s", q) == 1 && strcmp(q, "team_quests_end") != 0)
                if (!QuestBook_LoadLine(q, f) && !fgets(line, sizeof(line), f)) break; // an unknown line: skipped
        } else {
            std::string text;
            while (fgets(line, sizeof(line), f)) {
                const char* s = line; while (*s == ' ' || *s == '\t') ++s;
                if (strncmp(s, "team_quests_end", 15) == 0) break;
                text += line;
            }
            if (t) t->quests = text;
        }
        return true;
    }
    if (FocusBooks_LoadLine(tok, f)) return true; // (#2595) the spell programs of inscribed foci, one block for the world
    if (SpellLibrary_LoadLine(tok, f)) return true; // (#2920) a player's personal spell library
    if (TeamStore_LoadLine(tok, f)) return true; // (#1886) the team's progression sections: team_research (#1030), ...
    if (TeamQuests_LoadPlayerLine(tok, f)) return true; // (#1886) a player's own explored tiles
    if (strcmp(tok, "team_tome") == 0) { // (#1251) the team's tome pages, its own lines up to team_tome_end
        int id = 0;
        fscanf(f, " %d", &id);
        char line[512];
        if (!fgets(line, sizeof(line), f)) return true;
        std::string text;
        while (fgets(line, sizeof(line), f)) {
            const char* s = line; while (*s == ' ' || *s == '\t') ++s;
            if (strncmp(s, "team_tome_end", 13) == 0) break;
            text += line;
        }
        if (id > 0) Tome_SetTeamText(id, text);
        return true;
    }
    return false;
}

void Teams_Save(FILE* f, const std::string& localId, const std::function<void(FILE*)>& writeLocalQuests) {
    if (!owner.empty()) fprintf(f, "owner %s\n", owner.c_str());
    const int mine = localId.empty() ? -1 : Teams_Of(localId);
    for (const TeamRecord& t : teams) {
        std::string name = t.name;
        for (char& c : name) if (isspace((unsigned char)c)) c = '_';
        fprintf(f, "team %d %06x %s\n", t.id, t.colour, name.empty() ? "team" : name.c_str());
        for (const std::string& m : t.members) fprintf(f, "team_member %d %s\n", t.id, m.c_str());
        if (!t.owner.empty()) fprintf(f, "team_owner %d %s\n", t.id, t.owner.c_str()); // (#604)
        if (t.id == mine && writeLocalQuests) { fprintf(f, "team_quests %d\n", t.id); writeLocalQuests(f); fprintf(f, "team_quests_end\n"); }
        else if (!t.quests.empty()) { fprintf(f, "team_quests %d\n%s", t.id, t.quests.c_str()); fprintf(f, "team_quests_end\n"); }
        TeamStore_SaveTeam(f, t.id); // (#1886) research (#1030) and the rest of the team's progression store
        if (const std::string r = Tome_TeamText(t.id); !r.empty()) fprintf(f, "team_tome %d\n%steam_tome_end\n", t.id, r.c_str()); // (#1251)
    }
    TeamQuests_SavePlayers(f); // (#1886) each player's own explored tiles (a server's), carried on a team change
    FocusBooks_Save(f);        // (#2595) the spell programs of inscribed foci; a save without the block has no books
    SpellLibrary_Save(f);      // (#2920) each player's personal spell library
}

std::string PlayerId_FromName(const std::string& name) {
    // Two FNV-1a 64-bit hashes of the name (different seeds), shaped as a version 4 UUID.
    auto fnv = [&](uint64_t h) { for (unsigned char c : name) { h ^= c; h *= 1099511628211ull; } return h; };
    const uint64_t a = fnv(14695981039346656037ull), b = fnv(0x84222325cbf29ce4ull);
    uint8_t x[16];
    for (int i = 0; i < 8; ++i) { x[i] = (uint8_t)(a >> (8 * i)); x[8 + i] = (uint8_t)(b >> (8 * i)); }
    x[6] = (uint8_t)((x[6] & 0x0F) | 0x40); x[8] = (uint8_t)((x[8] & 0x3F) | 0x80);
    char s[37];
    snprintf(s, sizeof(s), "%02x%02x%02x%02x-%02x%02x-%02x%02x-%02x%02x-%02x%02x%02x%02x%02x%02x",
             x[0], x[1], x[2], x[3], x[4], x[5], x[6], x[7], x[8], x[9], x[10], x[11], x[12], x[13], x[14], x[15]);
    return s;
}

void Teams_SetQuests(int id, const std::string& text) { if (TeamRecord* t = Find(id)) t->quests = text; }


// ---- Team membership on a server (#604) ----
TeamRecord* Teams_Find(int id) { return Find(id); }
std::string Teams_OwnerOf(int id) {
    const TeamRecord* t = Find(id);
    if (!t) return {};
    if (!t->owner.empty() && std::find(t->members.begin(), t->members.end(), t->owner) != t->members.end()) return t->owner;
    return t->members.empty() ? std::string() : t->members.front();
}
void Teams_SetName(int id, const std::string& name) { if (TeamRecord* t = Find(id)) t->name = name.empty() ? t->name : Utf8Cut(name, 32); }

int Teams_Move(const std::string& uuid, int id) {
    TeamRecord* to = Find(id);
    if (!to || std::find(to->members.begin(), to->members.end(), uuid) != to->members.end()) return 0;
    int emptied = 0;
    for (TeamRecord& t : teams) {
        auto it = std::find(t.members.begin(), t.members.end(), uuid);
        if (it == t.members.end()) continue;
        t.members.erase(it);
        if (t.owner == uuid) t.owner = t.members.empty() ? std::string() : t.members.front(); // the earliest member left
        if (t.members.empty()) emptied = t.id;
    }
    to = Find(id); // (the vector is unchanged so far, but find it again before the erase below)
    to->members.push_back(uuid);
    if (to->owner.empty()) to->owner = to->members.front();
    if (emptied) teams.erase(std::remove_if(teams.begin(), teams.end(), [&](const TeamRecord& t) { return t.id == emptied; }), teams.end());
    return emptied;
}

int Teams_CreateSolo(const std::string& uuid, const std::string& name) {
    int id = 1;
    for (const TeamRecord& t : teams) id = std::max(id, t.id + 1);
    TeamRecord t;
    t.id = id; t.name = (name.empty() ? std::string("player") : name) + "'s_team"; t.owner = uuid;
    teams.push_back(t);
    Teams_Move(uuid, id); // (out of the old one; the new one is theirs)
    return id;
}
