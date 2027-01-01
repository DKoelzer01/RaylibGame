#include "gamesave.h"
#include "spellhost.h"
#include "laddermigrate.h"
#include "blueprint.h"
#include "fishing.h"
#include "structures.h"
#include "trapping.h"
#include "combat.h"
#include "claims.h"
#include "events.h"
#include "caravan.h"
#include "settlements.h"
#include "settlementfood.h" // (#3780) grain pool and served bodies
#include "settlersched.h" // (#3776) SettlerSched_Reset
#include "settlerarrival.h" // (#3778) Arrival_Reset
#include "settlerbody.h" // (#5270) Settlers_Save / Settlers_LoadLine
#include "gamerng.h"
#include "headless.h"
#include "menus.h"
#include "net.h"
#include "netid.h"
#include "inventory.h"
#include "focusbooks.h"
#include "itemdata.h"
#include "composed.h"
#include "player.h"
#include "playerrecord.h"
#include "teamquests.h"
#include "townquests.h"
#include "trader.h"
#include "trader_purse.h"
#include "trader_rel.h"
#include "world.h"
#include "ship.h"
#include "survival.h"
#include "hotbar.h"
#include "helpmanual.h"
#include "rocket.h"
#include "terraintool.h"
#include "navigation.h"
#include "farming.h"
#include "treeplants.h"
#include "animals.h"
#include "flares.h"
#include "particles.h"
#include "spellfx.h"
#include "ambience.h"
#include "suit.h"
#include "toolwear.h"
#include "playersession.h"
#include "skills.h"
#include "shapepicker.h" // (#3406)
#include "magic.h"      // (#1249) Magic_Enabled
#include "magicsight.h"
#include "potions.h" // (#1254)
#include "recipebook.h"
#include "station.h"
#include "contraption.h"
#include "saveversion.h"
#include "s0world.h"
#include "textsafe.h" // (#3105) a saved name must pass the same check as a joining one
#include "savemigrate.h"

#include <raylib.h>
#include <algorithm>
#include <map>
#include <cstring>
#include <ctime>
#include <filesystem>

// Save format 13 (#346): the world file's extras hold the world (ids, the RNG, farms, animals, structures, graves, events,
// rockets, stations, difficulty, teams with their quest books); the player's own state goes to their record,
// <save>.players/<uuid>.player. Saves from before 13 are refused (#1693); a record has its own number and migration chain.
static int savedCols = 9;          // the loading save's inventory width (inv_cols; a record without the line: 9) (#495)
static bool playerLoaded = false;  // the load found the player's record
static double recordFirstSeen = 0.0, recordPlayTime = 0.0, recordLoadedAt = 0.0;
static std::function<void()> newPlayerHook;
static std::function<void()> serverSpawnHook; // (#2157)
static bool bodyFramed = false;  // the record being read gave a player_body line (its up and velocity are rebuilt)
// Body-frame positions read during a world load (#901): the records are read in the save's extras, before the load puts the
// bodies back in their saved rotation, so the conversion to world space waits for loadDoneHook. Outside a load (a record
// read for a joining player) the bodies are as they are and the conversion at once is right.
struct PendingFrame { Player* p; unsigned long long body; DVec3 local; bool framed = false; FramePos fp{}; }; // framed: a player_frame line (F7a)
static std::vector<PendingFrame> pendingFrames;
static bool inWorldLoad = false;
static bool ladderWorld = false; // (#1272) the save was written on the new tier ladder (its "ladder" line); else it is migrated on load
static bool loadedFrameSet = false; // the local player's frame from the last load, for the loading screen's hold (once)
static unsigned long long loadedFrameBody = 0;
static DVec3 loadedFrameLocal{};
static bool loadedFramePosSet = false; // (F7a) and its frame state, when the record had a player_frame line
static FramePos loadedFramePos{};
bool GameSave_TakeLoadedFrame(unsigned long long& bodyNetId, DVec3& local, FramePos* framePos) {
    if (!loadedFrameSet) return false;
    loadedFrameSet = false; bodyNetId = loadedFrameBody; local = loadedFrameLocal;
    if (framePos) { if (loadedFramePosSet) *framePos = loadedFramePos; else framePos->frame.body = 0; }
    loadedFramePosSet = false;
    return true;
}

namespace {
// (#3465) A name is the rest of its save line; drop the line ending's '\r' and any padding after it.
static void TrimRight(char* s) {
    const size_t n = strlen(s);
    size_t k = n;
    while (k > 0 && (s[k - 1] == '\r' || s[k - 1] == ' ' || s[k - 1] == '\t')) --k;
    s[k] = '\0';
}
// (#3105) A name from a save file gets the joining check (NameAcceptable, hostserver.cpp): 1-24 bytes, no edge spaces or
// control characters, TextSafe_Sanitize unchanged, no filtered word. A failing name becomes "player" (the record still
// loads; records are keyed by uuid, not by name, so no one loses or gains another's record).
static std::string SavedNameChecked(const std::string& n) {
    if (n.empty() || n.size() > 24 || n.front() == ' ' || n.back() == ' ') return "player";
    for (unsigned char ch : n) if (ch < 0x20 || ch == 0x7F) return "player";
    if (TextSafe_Sanitize(n, TextKind::Name) != n || TextSafe_HasProfanity(n)) return "player";
    return n;
}
// This game has a player of its own to save (not a dedicated server, which has none; not a joined client, whose world
// and player are the server's).
bool LocalPlayer() { return !Headless() && gNetRole != NetRole::Client; }

// Whose lines: a player, their inventory and survival; `local` also the game's own (hotbar, help, map pins, suit, tool
// wear, creative), which a server does not hold for a remote player: those lines are kept as text and written back as
// they were (a record made in single player keeps its hotbar when the world is hosted).
struct RecordTarget { Player& p; Inventory& inv; SurvivalState& sv; bool local; std::string& kept; SkillState* skills = nullptr; MagicPlayerState* magic = nullptr; PotionState* potions = nullptr; }; // skills (#920), magic and potions (#2400): a server's remote player's, read and written as lines

void WritePlayerLines(FILE* f, RecordTarget t) {
    fprintf(f, "player %.6f %.6f %.6f %f %f %f %d %f\n", t.p.position.x, t.p.position.y, t.p.position.z,
            t.p.forward.x, t.p.forward.y, t.p.forward.z, t.p.flyMode ? 1 : 0, t.p.jetpackFuel);
    // (#346) also in the body's own frame: a server's world time runs on while the player is away (the planet turns), so
    // the absolute position would be wrong when they come back.
    // (#2256) A server's player is moved only by its client's inputs: one whose client never finished loading has no nearest
    // body and a world position the planet has long turned away from. Its spot comes from the anchor, as its states do.
    DVec3 l{};
    const Planetoid* b = t.local ? t.p.nearest : t.p.bodyLocal(l);
    if (t.local && b) l = b->toLocalD(t.p.position);
    if (b && NetId_Kind(b->netId) == NetKind::Body)
        fprintf(f, "player_body %llu %.6f %.6f %.6f\n", (unsigned long long)b->netId, l.x, l.y, l.z);
    fprintf(f, "player_up %f %f %f\n", t.p.up.x, t.p.up.y, t.p.up.z);
    fprintf(f, "player_vel %f %f %f\n", t.p.velocity.x, t.p.velocity.y, t.p.velocity.z);
    // (Plan 11 F7a, #2074) With RAYLIBGAME_FRAMES=1, the state physics runs on: its frame (F Fixed, C Centred), position and
    // velocity in it, in double. After the lines above, so a load that reads it takes it over them (mid-jump keeps its speed).
    if (Frames_On() && t.p.frame.frame.body != 0 && !t.p.flyMode) {
        const FramePos& fp = t.p.frame;
        fprintf(f, "player_frame %llu %c %.9f %.9f %.9f %.9f %.9f %.9f\n", (unsigned long long)fp.frame.body, fp.frame.kind == FrameKind::Fixed ? 'F' : 'C',
                fp.pos.x, fp.pos.y, fp.pos.z, fp.vel.x, fp.vel.y, fp.vel.z);
    }
    fprintf(f, "inv_cols %d\n", Inventory::kCols); // before the slots: older saves (no line) had 9 columns (#495)
    for (int i = 0; i < Inventory::kCells; ++i) { // with the off hand (#165)
        const InvSlot& s = t.inv.grid()[i];
        if (!s.empty()) fprintf(f, "slot %d %s %lld\n", i, s.id.c_str(), (long long)s.centi);
        if (!s.empty() && s.heat > 0.0f) fprintf(f, "slot_heat %d %.3f\n", i, s.heat); // still hot (#580)
        if (!s.empty() && s.freshLeft != -1) fprintf(f, "slot_fresh %d %lld\n", i, (long long)s.freshLeft); // (#3802)
        if (!s.empty() && s.hasData() && ItemData::Valid(s.data)) fprintf(f, "slot_data %d %s\n", i, s.data.c_str()); // (#1446) its own record
    }
    fputs(MicroLedger_SaveText(t.inv.microCredit).c_str(), f);
    for (const auto& [item, n] : std::map<std::string, int>(t.inv.pickup.keepUpTo.begin(), t.inv.pickup.keepUpTo.end())) // (#5637) both kinds of record
        fprintf(f, "pickup %s %d\n", item.c_str(), n);
    if (t.local) {
        fprintf(f, "creative %d\n", terrainTool.creative ? 1 : 0);
        Hotbar_Save(f);
        HelpManual_Save(f);
        Nav_Save(f);
        Suit_Save(f);
        ToolWear_Save(f);
        QuestBook_SavePins(f); // (#825) the player's pinned quests
        fputs(Skills_SaveText(LocalSession().skills).c_str(), f); // (#883) XP and perks
        fputs(ShapePicker::FavouritesLine().c_str(), f); // (#3406) the build shape picker's favourites
        ShapePicker::HotbarShapeSave(f); // (#3406) the shapes bound to hotbar slots
        if (Magic_Enabled() || LocalSession().magic.sight) fputs(MagicSight_SaveText(LocalSession().magic).c_str(), f); // (#1249)
        if (Magic_Enabled()) fputs(Potion_SaveText(Potion_Local()).c_str(), f); // (#1254) potions running, the cleansing draught's day
    } else {
        fputs(t.kept.c_str(), f);
        if (t.skills) fputs(Skills_SaveText(*t.skills).c_str(), f); // (#920) a server's remote player's XP and perks
        if (t.magic && (Magic_Enabled() || t.magic->sight)) fputs(MagicSight_SaveText(*t.magic).c_str(), f); // (#2400) and sight, pool, studies
        if (t.potions && Magic_Enabled()) fputs(Potion_SaveText(*t.potions).c_str(), f);                      // and potions running
    }
    Armour_Save(f, t.sv.worn); // (#1220, #3345) worn armour: the player's own and a server's remote record's
    fprintf(f, "survival %f %f %f %d\n", t.sv.oxygen, t.sv.power, t.sv.health, t.sv.deaths);
    fprintf(f, "food %f\n", t.sv.food);
    if (t.sv.copper > 0) fprintf(f, "copper %lld\n", (long long)t.sv.copper); // (#5643) missing = 0
    if (t.sv.hasBed) fprintf(f, "bed %s %u %d %d %d\n", t.sv.bedBody.c_str(), t.sv.bedPlot, t.sv.bedCell[0], t.sv.bedCell[1], t.sv.bedCell[2]); // #800: the player's spawn bed
}

// One of the player's lines (a record's): true if it was one.
bool ReadPlayerLine(const char* tok, FILE* f, RecordTarget t) {
    if (strcmp(tok, "copper") == 0) { long long v = 0; if (fscanf(f, " %lld", &v) == 1) t.sv.copper = std::max(0LL, v); return true; } // (#5643)
    if (strcmp(tok, "food") == 0) { float v = 100.0f; if (fscanf(f, " %f", &v) == 1) t.sv.food = std::clamp(v, 0.0f, 100.0f); return true; }
    if (strcmp(tok, "bed") == 0) { // #800: the spawn bed
        char b[64] = {}; unsigned pl = 0; int x = 0, y = 0, z = 0;
        if (fscanf(f, " %63s %u %d %d %d", b, &pl, &x, &y, &z) == 5) { t.sv.hasBed = true; t.sv.bedBody = b; t.sv.bedPlot = pl; t.sv.bedCell[0] = x; t.sv.bedCell[1] = y; t.sv.bedCell[2] = z; }
        return true;
    }
    if (!t.local && t.skills && (strcmp(tok, "skill_xp") == 0 || strcmp(tok, "perk") == 0 || strcmp(tok, "keystone_slot") == 0 || strcmp(tok, "ability_bind") == 0)) { // (#920) a remote player's skills, not kept as text
        char rest[256] = {};
        if (fgets(rest, sizeof(rest), f)) Skills_LoadLine(*t.skills, (std::string(tok) + rest).c_str());
        return true;
    }
    if (!t.local && t.magic && t.potions && strncmp(tok, "magic_", 6) == 0) { // (#2400) a remote player's magic state, not kept as text
        char rest[256] = {};
        if (fgets(rest, sizeof(rest), f)) { const std::string l = std::string(tok) + rest; if (!Potion_LoadLine(*t.potions, l.c_str())) MagicSight_LoadLine(*t.magic, l.c_str()); }
        return true;
    }
    if (Armour_LoadLine(tok, f, t.sv.worn)) return true; // (#1220, #3345) worn armour: the player's own and a server's remote record's
    if (t.local) {
        if (strcmp(tok, "creative") == 0) { int c = 0; if (fscanf(f, " %d", &c) == 1) terrainTool.creative = c != 0; return true; }
        if (Hotbar_LoadLine(tok, f)) return true;
        if (HelpManual_LoadLine(tok, f)) return true;
        if (Nav_LoadLine(tok, f)) return true;
        if (Suit_LoadLine(tok, f)) return true;
        if (ToolWear_LoadLine(tok, f)) return true;
        if (QuestBook_LoadPinLine(tok, f)) return true; // (#825)
        if (ShapePicker::LoadFavouritesLine(tok, f)) return true; // (#3406)
        if (ShapePicker::LoadHotbarShapeLine(tok, f)) return true; // (#3406)
        if (strcmp(tok, "skill_xp") == 0 || strcmp(tok, "perk") == 0 || strcmp(tok, "keystone_slot") == 0 || strcmp(tok, "ability_bind") == 0) { // (#883) the rest of the line is the skill's, perk's or keystone's
            char rest[256] = {};
            if (fgets(rest, sizeof(rest), f)) Skills_LoadLine(LocalSession().skills, (std::string(tok) + rest).c_str());
            return true;
        }
        if (strncmp(tok, "magic_", 6) == 0) { // (#1249) magic sight, the pool, studies
            char rest[256] = {};
            if (fgets(rest, sizeof(rest), f)) { const std::string l = std::string(tok) + rest; if (!Potion_LoadLine(Potion_Local(), l.c_str())) MagicSight_LoadLine(LocalSession().magic, l.c_str()); } // (#1254) potion lines too
            return true;
        }
    }
    if (strcmp(tok, "player") == 0) {
        int fly = 0;
        fscanf(f, " %lf %lf %lf %f %f %f %d %f", &t.p.position.x, &t.p.position.y, &t.p.position.z,
               &t.p.forward.x, &t.p.forward.y, &t.p.forward.z, &fly, &t.p.jetpackFuel);
        t.p.flyMode = fly != 0;
        t.sv.lastJetpackFuel = t.p.jetpackFuel; // a load is not a recharge
        t.p.velocity = { 0, 0, 0 };
        t.p.grounded = false;
        t.p.up = { 0, 0, 0 }; // set by "player_up"; older saves: rebuilt from the body at the next update
        if (t.local) playerLoaded = true;
        return true;
    }
    if (strcmp(tok, "player_body") == 0) { // (#346) the body's frame wins over the absolute position
        unsigned long long id = 0; DVec3 l{};
        if (fscanf(f, " %llu %lf %lf %lf", &id, &l.x, &l.y, &l.z) == 4)
            if (const Planetoid* b = Planetoid::findNet((NetId)id)) {
                t.p.position = b->toWorldD(l); t.p.up = { 0, 0, 0 }; bodyFramed = true;
                if (inWorldLoad) pendingFrames.push_back({ &t.p, id, l }); // again once the body has its saved rotation
            }
        return true;
    }
    if (strcmp(tok, "player_frame") == 0) { // (F7a, #2074) read only on the frame path (else player_body's spot stands)
        unsigned long long id = 0; char kind = 'F'; FramePos fp;
        if (fscanf(f, " %llu %c %lf %lf %lf %lf %lf %lf", &id, &kind, &fp.pos.x, &fp.pos.y, &fp.pos.z, &fp.vel.x, &fp.vel.y, &fp.vel.z) == 8 &&
            Frames_On() && (kind == 'F' || kind == 'C')) {
            fp.frame = FrameRef{ id, kind == 'F' ? FrameKind::Fixed : FrameKind::Centred };
            if (inWorldLoad) pendingFrames.push_back({ &t.p, id, {}, true, fp }); // with the bodies in their saved state
            else t.p.restoreFrame(fp);
        }
        return true;
    }
    if (strcmp(tok, "player_up") == 0) { Vector3 u{}; fscanf(f, " %f %f %f", &u.x, &u.y, &u.z); if (!bodyFramed) t.p.up = u; return true; } // (with player_body: rebuilt from the body)
    if (strcmp(tok, "player_vel") == 0) { fscanf(f, " %f %f %f", &t.p.velocity.x, &t.p.velocity.y, &t.p.velocity.z); if (bodyFramed) t.p.velocity = { 0, 0, 0 }; return true; } // older saves: stays zero
    if (strcmp(tok, "survival") == 0) {
        fscanf(f, " %f %f %f %d", &t.sv.oxygen, &t.sv.power, &t.sv.health, &t.sv.deaths);
        t.sv.dead = false;
        return true;
    }
    if (strcmp(tok, "inv_cols") == 0) { if (fscanf(f, " %d", &savedCols) != 1) savedCols = 9; return true; }
    if (strcmp(tok, "slot") == 0) {
        char id[64] = {};
        int i = 0;
        long long c = 0;
        const bool read = fscanf(f, " %d %63s %lld", &i, id, &c) == 3;
        if (const char* now = RetiredItem(id); *now) snprintf(id, sizeof id, "%s", now); // #1090
        i = Inventory::SavedCell(i, savedCols); // a 9-wide save: its hotbar and off hand move up (#495)
        if (read && i >= 0 && i < Inventory::kCells && c > 0 && itemDB.find(id)) {
            InvSlot& s = t.inv.grid()[i];
            c = std::min<long long>(c, Inventory::kMaxSavedCenti); // (#3552)
            if (s.empty()) { s.id = id; s.centi = c; } else { ++t.inv.muted; t.inv.addAmount(id, c / 100.0); --t.inv.muted; } // no pickup feed for a load
        }
        return true;
    }
    if (strcmp(tok, "slot_data") == 0) { // (#1446) after its slot line: that one item's own record (no spaces, see itemdata.h)
        int i = 0; char data[512] = {};
        const bool read = fscanf(f, " %d %511s", &i, data) == 2;
        if (read) Packs_Host().seen(Pack_Number(data)); // (#5638) even if the slot is dropped
        if (read && i >= 0 && i < Inventory::kCells && !t.inv.grid()[i].empty() && ItemData::Valid(data)) {
            InvSlot& s = t.inv.grid()[i];
            s.data = data;
            if (s.centi > 100) { // a plain stack loaded into this cell (a save from before): one unit keeps the record, the rest goes elsewhere
                const int64_t extra = s.centi - 100;
                s.centi = 100;
                ++t.inv.muted; t.inv.addAmount(s.id, extra / 100.0); --t.inv.muted;
            }
        }
        return true;
    }
    if (strcmp(tok, "pickup") == 0) { // (#5637) "pickup <item> <keep up to; 0 = leave>"
        char id[64] = {}; int n = 0;
        if (fscanf(f, " %63s %d", id, &n) == 2) { if (const char* now = RetiredItem(id); *now) snprintf(id, sizeof id, "%s", now); if (itemDB.find(id)) t.inv.pickup.keep(id, n); }
        return true;
    }
    if (strcmp(tok, "micro_credit") == 0) {
        long long a = 0, b = 0;
        if (fscanf(f, " %lld %lld", &a, &b) == 2) { // "micro_credit <material> <credit>"; an old one-number line is dropped
            char line[64];
            snprintf(line, sizeof line, "micro_credit %lld %lld", a, b);
            MicroLedger_LoadLine(t.inv.microCredit, line);
        }
        return true;
    }
    if (strcmp(tok, "slot_heat") == 0) { // #580: after its slot line
        int i = 0; float h = 0.0f;
        if (fscanf(f, " %d %f", &i, &h) == 2 && i >= 0 && i < Inventory::kCells && !t.inv.grid()[i].empty()) t.inv.grid()[i].heat = std::clamp(h, 0.0f, 1.0f);
        return true;
    }
    if (strcmp(tok, "slot_fresh") == 0) { // (#3802) after its slot line
        int i = 0; long long v = -1;
        if (fscanf(f, " %d %lld", &i, &v) == 2 && i >= 0 && i < Inventory::kCells && !t.inv.grid()[i].empty()) t.inv.grid()[i].freshLeft = v;
        return true;
    }
    if (strcmp(tok, "item") == 0) {
        char id[64] = {};
        int n = 0;
        if (fscanf(f, " %63s %d", id, &n) == 2) { if (const char* now = RetiredItem(id); *now) snprintf(id, sizeof id, "%s", now); ++t.inv.muted; t.inv.add(id, n); --t.inv.muted; }
        return true;
    }
    return false;
}

bool ReadRecordInto(const std::string& path, RecordTarget t, PlayerRecordMeta& m) {
    FILE* f = fopen(path.c_str(), "r");
    if (!f) return false;
    int version = 0;
    if (fscanf(f, " RAYLIBGAME_PLAYER %d", &version) != 1 || version < 1) { fclose(f); return false; }
    if (version > kPlayerRecordVersion) { // (#1693) a newer build's record: not read (the next save keeps it as a .bak)
        fclose(f);
        TraceLog(LOG_ERROR, "save: %s is a player record from a newer build (version %d; this build reads up to %d)", path.c_str(), version, kPlayerRecordVersion);
        return false;
    }
    std::string migrated;
    if (version < kPlayerRecordVersion) { // (#1693) through the record's chain, in memory, into a temporary file read below
        fclose(f);
        std::vector<std::string> lines;
        MigrateContext ctx;
        std::string error;
        migrated = path + ".migrating";
        if (!Save_ReadLines(path, lines) || !PlayerRecord_Migrate(version, lines, ctx, error) || !Save_WriteLines(migrated, lines) || !(f = fopen(migrated.c_str(), "r"))) {
            TraceLog(LOG_ERROR, "save: could not upgrade the player record %s from version %d: %s", path.c_str(), version, error.c_str());
            std::error_code ec;
            std::filesystem::remove(migrated, ec);
            return false;
        }
        int upgraded = 0;
        if (fscanf(f, " RAYLIBGAME_PLAYER %d", &upgraded) != 1) { fclose(f); std::error_code ec; std::filesystem::remove(migrated, ec); return false; }
    }
    savedCols = 9;
    bodyFramed = false;
    t.inv.pickup.clear(); // (#5637) the record's rules are the whole set
    char tok[64] = {};
    while (fscanf(f, " %63s", tok) == 1 && strcmp(tok, "end_record") != 0) {
        char word[128] = {};
        if (strcmp(tok, "uuid") == 0) { if (fscanf(f, " %127s", word) == 1) m.uuid = word; continue; }
        if (strcmp(tok, "name") == 0) { if (fscanf(f, " %127[^\n]", word) == 1) { TrimRight(word); m.name = SavedNameChecked(word); } continue; } // (#3465) the rest of the line: a name may hold spaces
        if (strcmp(tok, "team") == 0) { int tm = 0; fscanf(f, " %d", &tm); continue; } // (the world's team lines are the truth)
        if (strcmp(tok, "first_seen") == 0) { fscanf(f, " %lf", &m.firstSeen); continue; }
        if (strcmp(tok, "last_seen") == 0) { double x = 0; fscanf(f, " %lf", &x); continue; }
        if (strcmp(tok, "play_time") == 0) { fscanf(f, " %lf", &m.playTime); continue; }
        if (ReadPlayerLine(tok, f, t)) continue;
        char rest[512];
        if (!fgets(rest, sizeof(rest), f)) break;
        if (!t.local) t.kept += std::string(tok) + rest; // another game's line (hotbar, pins, ...): kept as it was
    }
    fclose(f);
    // A slot line loads unchecked (Skills_LoadLine): drop the ones that are no longer valid once the whole record is read.
    if (t.local) Skills_ValidateSlots(LocalSession().skills); else if (t.skills) Skills_ValidateSlots(*t.skills);
    // (#1449) old per-material tools become composed ones (a remote player's per-id wear stays in its kept lines: lost here).
    // An item conversion, not a format step: it runs on every read (converting again does nothing), so no version bump.
    Composed_ConvertInventory(t.inv, t.local ? &LocalSession().toolWear.used : nullptr);
    if (!migrated.empty()) { std::error_code ec; std::filesystem::remove(migrated, ec); }
    return true;
}

bool WriteRecordFrom(const std::string& path, RecordTarget t, const PlayerRecordMeta& m, double sessionSeconds) {
    std::error_code ec;
    std::filesystem::create_directories(std::filesystem::path(path).parent_path(), ec);
    const double now = (double)time(nullptr);
    return Save_WriteAtomic(path, [&](FILE* f) {
        fprintf(f, "RAYLIBGAME_PLAYER %d\n", kPlayerRecordVersion);
        fprintf(f, "uuid %s\n", m.uuid.c_str());
        fprintf(f, "name %s\n", m.name.empty() ? "player" : m.name.c_str()); // (shown only; Steam's later)
        fprintf(f, "team %d\n", Teams_Of(m.uuid));
        fprintf(f, "first_seen %.0f\nlast_seen %.0f\n", m.firstSeen > 0.0 ? m.firstSeen : now, now);
        fprintf(f, "play_time %.0f\n", m.playTime + std::max(0.0, sessionSeconds));
        WritePlayerLines(f, t);
        fprintf(f, "end_record\n");
        return true;
    });
}

std::string noKept; // the local player keeps nothing as text
RecordTarget LocalTarget() { return RecordTarget{ player, inventory, survival, true, noKept }; }

bool ReadRecord(const std::string& path) {
    PlayerRecordMeta m;
    if (!ReadRecordInto(path, LocalTarget(), m)) return false;
    recordFirstSeen = m.firstSeen; recordPlayTime = m.playTime;
    return true;
}

// (#1110) The record file this session's player was read from ("" none: a new player, or the world file's own lines).
std::string recordReadFrom;
// A record's play time, from its file (-1: no file or no line).
double RecordPlayTime(const std::string& path) {
    FILE* f = fopen(path.c_str(), "r");
    if (!f) return -1.0;
    double t = -1.0; char tok[64] = {};
    while (fscanf(f, " %63s", tok) == 1) { if (strcmp(tok, "play_time") == 0) { if (fscanf(f, " %lf", &t) != 1) t = -1.0; break; } char rest[512]; if (!fgets(rest, sizeof rest, f)) break; }
    fclose(f);
    return t;
}
// (#1110, data loss) Never replace a player's record silently: a session that didn't read that file (a fresh player while a
// record existed, a legacy save's own lines), or would write less play time than the file holds, first keeps it beside
// itself as <id>.player.<stamp>.bak. Returns the backup's path ("" none made).
std::string KeepRecordBeforeWrite(const std::string& path, double sessionPlayTime) {
    namespace fs = std::filesystem;
    std::error_code ec;
    if (!fs::exists(path, ec)) return std::string();
    const double onDisk = RecordPlayTime(path);
    const bool ours = recordReadFrom == path;
    if (ours && onDisk <= sessionPlayTime + 1.0) return std::string(); // (the record this session is continuing)
    char stamp[32];
    const std::time_t now = std::time(nullptr);
    std::strftime(stamp, sizeof stamp, "%Y%m%d-%H%M%S", std::localtime(&now));
    const std::string bak = path + "." + stamp + ".bak";
    fs::copy_file(path, bak, fs::copy_options::overwrite_existing, ec);
    if (ec) { TraceLog(LOG_WARNING, "save: could not back up the player record %s (%s)", path.c_str(), ec.message().c_str()); return std::string(); }
    printf("save: kept the earlier player record as %s (%s; its play time %.0f s, this session's %.0f s)\n", bak.c_str(),
           ours ? "it holds more play time" : "this session didn't load it", onDisk, sessionPlayTime);
    return bak;
}

bool WriteRecord(const std::string& uuid) {
    PlayerRecordMeta m;
    m.uuid = uuid; m.name = Settings_LocalNameOrDefault(settings.mpName);
    m.firstSeen = recordFirstSeen; m.playTime = recordPlayTime;
    const std::string path = PlayerRecord_Path(uuid);
    const double session = GetTime() - recordLoadedAt;
    KeepRecordBeforeWrite(path, recordPlayTime + session);
    const bool ok = WriteRecordFrom(path, LocalTarget(), m, session);
    if (ok) { recordReadFrom = path; recordPlayTime += session; recordLoadedAt = GetTime(); } // (this file is ours now; its time counted)
    return ok;
}
} // namespace

// A remote player's record on a server (#346 step 2): their player, inventory and survival; the rest kept as text.
bool PlayerRecord_Read(const std::string& path, Player& p, Inventory& inv, SurvivalState& sv, PlayerRecordMeta& meta, SkillState* skills, MagicPlayerState* magic, PotionState* potions) {
    meta.kept.clear();
    return ReadRecordInto(path, RecordTarget{ p, inv, sv, false, meta.kept, skills, magic, potions }, meta);
}
bool PlayerRecord_Write(const std::string& path, Player& p, Inventory& inv, SurvivalState& sv, PlayerRecordMeta& meta, double sessionSeconds, SkillState* skills, MagicPlayerState* magic, PotionState* potions) {
    return WriteRecordFrom(path, RecordTarget{ p, inv, sv, false, meta.kept, skills, magic, potions }, meta, sessionSeconds);
}
std::vector<PlayerRecordMeta> PlayerRecord_List() {
    std::vector<PlayerRecordMeta> out;
    std::error_code ec;
    for (const auto& e : std::filesystem::directory_iterator(PlayerRecord_Dir(), ec)) {
        if (e.path().extension() != ".player") continue;
        FILE* f = fopen(e.path().string().c_str(), "r");
        if (!f) continue;
        PlayerRecordMeta m;
        char tok[64] = {}, word[128] = {};
        int version = 0;
        if (fscanf(f, " RAYLIBGAME_PLAYER %d", &version) == 1)
            while ((m.uuid.empty() || m.name.empty()) && fscanf(f, " %63s", tok) == 1 && strcmp(tok, "end_record") != 0) {
                if (strcmp(tok, "uuid") == 0 && fscanf(f, " %127s", word) == 1) m.uuid = word;
                else if (strcmp(tok, "name") == 0 && fscanf(f, " %127[^\n]", word) == 1) { TrimRight(word); m.name = word; } // (#3465) the rest of the line: a name may hold spaces
                else { char rest[512]; if (!fgets(rest, sizeof(rest), f)) break; }
            }
        fclose(f);
        m.name = SavedNameChecked(m.name); // (#3105) a listed name is shown and matched, so it gets the joining check too
        if (PlayerId_Valid(m.uuid)) out.push_back(m);
    }
    return out;
}

bool GameSave_PlayerLoaded() { return playerLoaded; }
double GameSave_PlayTime() { return recordPlayTime + std::max(0.0, GetTime() - recordLoadedAt); }
void GameSave_SetNewPlayerHook(std::function<void()> hook) { newPlayerHook = std::move(hook); }
void GameSave_SetServerSpawnHook(std::function<void()> hook) { serverSpawnHook = std::move(hook); }

void GameSave_Register() {
    saveExtrasHook = [](FILE* f) {
        NetId_Save(f); // first: loads allocate ids for lines from older saves after it (#317)
        GameRng_Save(f); // the gameplay RNG continues where it was (#316)
        Farm_Save(f);
        TreePlants_Save(f, [](uint64_t bodyId) { Planetoid* b = Planetoid::findNet(bodyId); return b ? b->name : std::string(); }); // (#4325) by body name, like the Farm key
        Animals_Save(f);
        Structures_Save(f); // #164
        Trapping_Save(f);   // #176
        Combat_Save(f);     // graves (#165)
        Packs_Save(Packs_Host(), f); // (#5638) what the pouches and backpacks hold
        Blueprint_SaveGhosts(f); // blueprint parts not built yet (#1018)
        Claims_Save(f);     // land claims (#343)
        fprintf(f, "saved_at %lld\n", (long long)time(nullptr)); // (#3553) decay clocks skip the time until the next load
        Events_Save(f);     // #177
        Caravan_Save(f);   // #3781 caravan visit
        Settlements_Save(f); // (#3189) food stock and settler ids
        SettlementFood_Save(f); // (#3780) served bodies, grain pool, seeds
        Settlers_Save(f);    // (#5270) the settlers and the arrival state
        TownQuests_Save(f);  // #3818 town quest board
        TradeRel_Save(f);    // (#3212) trader relationships
        TradePurse_Save(f);  // (#5643) what each trader can still pay
        Trader_StockSave(f); // (#5643) and what it still carries
        Rocket_Save(f);
        Contraption_SaveBodies(f); // (#3839) lifted bodies: their plots and machine contents
        Station_Save(f);
        fprintf(f, "difficulty %d\n", worldDifficulty);
        fprintf(f, "xp_rate %g\n", worldXpRate); // (#883)
        fprintf(f, "world_length %d\n", (int)worldLengthPreset); // (#4284)
        if (s0world::WorldSetting()) fputs("water_s0 1\n", f); // (#4176) no line: the old water
        fputs("ladder 1\n", f); // (#1272) written on the new tier ladder: never migrated again
        // Teams and their quest books (#346: quests and tiers are a team's); this game's player is in one (a team of one to
        // start with), and the world's owner is whoever saved it first.
        // A server has no player of its own: no team join, no record here.
        const std::string me = LocalPlayer() ? PlayerId_Local() : std::string();
        if (!me.empty()) {
            Teams_Join(me, Settings_LocalNameOrDefault(settings.mpName), settings.mpSuit);
            if (Teams_Owner().empty()) Teams_SetOwner(me);
        }
        Teams_Save(f, me, [](FILE* q) { QuestBook_Save(q); });
        // The player's own record, beside the world (the world file never holds it).
        if (!me.empty() && !WriteRecord(me)) TraceLog(LOG_WARNING, "save: could not write the player record %s", PlayerRecord_Path(me).c_str());
    };
    loadDoneHook = [] { // (#901) body-frame positions back to world space with the bodies in their saved state
        loadedFramePosSet = false;
        for (const PendingFrame& pf : pendingFrames)
            if (pf.framed) { // (F7a) after the player_body entry: the frame state wins
                if (pf.p->restoreFrame(pf.fp) && pf.p == &player) {
                    loadedFrameSet = true; loadedFrameBody = pf.body; loadedFrameLocal = player.nearest->toLocalD(player.position);
                    loadedFramePosSet = true; loadedFramePos = pf.fp;
                }
            } else if (Planetoid* b = Planetoid::findNet((NetId)pf.body)) {
                pf.p->position = b->toWorldD(pf.local);
                pf.p->nearest = b; // (#1881) a save before the next update wrote no player_body line without it
                pf.p->velocity = b->surfaceVelocity(b->toWorld(pf.local.toFloat())); // (#5668) with the ground, not at rest in space

                if (pf.p == &player) { loadedFrameSet = true; loadedFrameBody = pf.body; loadedFrameLocal = pf.local; } // the hold's spot
            }
        pendingFrames.clear();
        if (!LocalPlayer() && serverSpawnHook) serverSpawnHook(); // (#2157) no record placed it: else it stays at body-local zero
        Farm_LoadDone(); // (#1085) an old save's farmland parts become tilled ground, with their crops
        // (#1449) old per-material tools in the player's hands become composed ones, their wear moved into each
        if (const int n = Composed_ConvertInventory(inventory, &LocalSession().toolWear.used)) printf("load: %d old tools became composed tools (#1449)\n", n);
        if (!ladderWorld) LadderMigrate_World(); // (#1272) an old save: tiers, research and the removed 8 V machines, once
        ladderWorld = true;
        if (gNetRole != NetRole::Client) FocusBooks_SweepFiles(FocusBooks_SweepPaths(WorldSavePath(), PlayerRecord_Dir())); // (#2922) books no saved item names
        inWorldLoad = false;
    };
    loadExtrasHook = [](FILE* f) {
        pendingFrames.clear(); inWorldLoad = true; // (#901) a world load: body frames converted again at its end
        inventory.clear();
        inventory.pickup.clear(); // (#5637) never carried into another world; the record brings its own
        terrainTool.creative = false;
        Hotbar_Reset();
        Nav_Reset();
        QuestBook_Reset();
        Farm_Reset();
        TreePlants_Reset(); // (#4325) plant lines bring them back
        Animals_Reset();
        Flares_Clear(); // (#2062) flares are not saved: none survive into the loaded world
        Fishing_Reset(); // (#902) a line cast in the old world held its body
        Particles_Clear();
        SpellFx_Clear(); // (#2703) spell lights held the old world's bodies
        SpellHost_Reset(); // (#2596) decks and spells in flight too
        Ambience_Reset();
        Station_Reset();
        Suit_Reset();
        survival.worn = ArmourWorn{}; // (#1220) the record's armour_worn line puts it back
        ToolWear_Reset();
        ShapePicker::Reset(); // (#3406) the record's favourites line puts them back
        LocalSession().skills = SkillState{}; // (#883)
        LocalSession().magic = MagicPlayerState{}; Potion_Local() = PotionState{}; // (#1249)
        RecipeBook_Reset();
        Combat_Reset(); // graves: the save holds them all (#165)
        Packs_Host() = PackTable{}; // (#5638)
        Blueprint_ResetGhosts(); // (#1018) and the ghosts
        Claims_Reset();
        Teams_Reset();
        QuestBook_ClearPins(); // (#825) the record's pins come back with it
        TeamQuests_Reset(); // (#338) the server's team books load from the teams as they are used
        TownQuests_Reset(); // #3818
        TradeRel_Reset(); // (#3212) a save without traderel lines: everyone neutral
        TradePurse_Reset(); // (#5643) a save without purse lines: full
        Trader_StockReset(); // (#5643) likewise tstock lines
        Caravan_Reset(); // #3781: a save without caravan lines gets a fresh visit timer
        Settlements_Reset(); // (#3189) settlement lines bring them back
        SettlementFood_Reset(); // (#3780) settlefood lines bring it back
        SettlerSched_Reset(); // (#3776) settler lines bring them back (#5270)
        Arrival_Reset(); // (#3778)
        survival.hasBed = false; // #800: the record's bed line sets it
        survival.copper = 0;     // (#5643) likewise the copper line
        savedCols = 9;  // a save without an inv_cols line: the 9-wide grid (#495)
        worldDifficulty = 1; // a save without the line: normal
        worldXpRate = 1.0f; // (#883) likewise: 1x
        worldLengthPreset = WorldLength::Normal; // (#4284) a save without the line: normal
        s0world::SetWorldSetting(false); // (#4176) likewise: the old water
        ladderWorld = false; // (#1272) a save without the line: from before the ladder
        playerLoaded = false;
        bodyFramed = false;
        recordFirstSeen = recordPlayTime = 0.0;
        recordReadFrom.clear(); // (#1110) set below when a record is read
        recordLoadedAt = GetTime();
        const bool local = LocalPlayer();
        const std::string me = local ? PlayerId_Local() : std::string();
        char tok[64] = {};
        long long savedAt = 0; // (#3553; a save without the line: 0)
        while (fscanf(f, " %63s", tok) == 1 && strcmp(tok, "end_extras") != 0) {
            if (NetId_LoadLine(tok, f)) continue;
            if (GameRng_LoadLine(tok, f)) continue;
            if (Teams_LoadLine(tok, f, me)) continue;
            if (QuestBook_LoadLine(tok, f)) continue;
            if (Farm_LoadLine(tok, f)) continue;
            if (TreePlants_LoadLine(tok, f, [](const char* name) { for (Planetoid* b : Planetoid::All()) if (b->name == name) return b->netId; return (uint64_t)0; })) continue; // (#4325) bodies exist before the extras are read
            if (Animals_LoadLine(tok, f)) continue;
            if (Structures_LoadLine(tok, f)) continue;
            if (Trapping_LoadLine(tok, f)) continue;
            if (Combat_LoadLine(tok, f)) continue;
            if (Packs_LoadLine(Packs_Host(), tok, f)) continue; // (#5638)
            if (Blueprint_LoadGhostLine(tok, f)) continue; // (#1018)
            if (Claims_LoadLine(tok, f)) continue;
            if (Events_LoadLine(tok, f)) continue;
            if (Caravan_LoadLine(tok, f)) continue; // #3781
            if (Settlements_LoadLine(f, tok)) continue; // (#3189)
            if (SettlementFood_LoadLine(f, tok)) continue; // (#3780)
            if (Settlers_LoadLine(f, tok)) continue; // (#5270)
            if (TownQuests_LoadLine(tok, f)) continue;
            if (TradeRel_LoadLine(tok, f)) continue; // (#3212)
            if (TradePurse_LoadLine(tok, f)) continue; // (#5643)
            if (Trader_StockLoadLine(tok, f)) continue; // (#5643)
            if (Rocket_LoadLine(tok, f)) continue;
            if (Contraption_LoadBodyLine(tok, f)) continue; // (#3839)
            if (Station_LoadLine(tok, f)) continue;
            if (strcmp(tok, "difficulty") == 0) { int d = 1; if (fscanf(f, " %d", &d) == 1) worldDifficulty = std::clamp(d, 0, kDifficultyMax); continue; } // (#3278) 3 = easy, appended: 0/1/2 keep their numbers
            if (strcmp(tok, "xp_rate") == 0) { float x = 1.0f; if (fscanf(f, " %f", &x) == 1) worldXpRate = std::clamp(x, 0.5f, 5.0f); continue; } // (#883)
            if (strcmp(tok, "world_length") == 0) { int v = 1; if (fscanf(f, " %d", &v) == 1) worldLengthPreset = (WorldLength)std::clamp(v, 0, 2); continue; } // (#4284)
            if (strcmp(tok, "water_s0") == 0) { int v = 0; if (fscanf(f, " %d", &v) == 1) s0world::SetWorldSetting(v != 0); continue; } // (#4176)
            if (strcmp(tok, "saved_at") == 0) { if (fscanf(f, " %lld", &savedAt) != 1) savedAt = 0; continue; } // (#3553)
            if (strcmp(tok, "ladder") == 0) { int v = 0; if (fscanf(f, " %d", &v) == 1) ladderWorld = v > 0; continue; } // (#1272)
            // (#1693) Format 12's player lines and the old ship lines are gone: saves from before 13 are refused.
        }
        // (#5270) a record whose settler is gone would get hungry and eat the stock
        Settlements_DropOrphans([](uint64_t id) { return std::any_of(Settlers().begin(), Settlers().end(), [&](const Settler& s) { return s.netId == id; }); });
        Claims_LoadDone(savedAt); // (#3553) claims and graves: the offline gap does not count
        Combat_LoadDone(savedAt);
        if (!local) return; // a server: it has no player of its own (the records are its clients')

        // The player's record: ours; else (a world made on another PC, opened here) its owner's, which we continue as.
        std::string from = PlayerRecord_Path(me);
        const std::string own = Teams_Owner(); // a copy: Teams_ReplaceMember changes the owner
        if (!FileExists(from.c_str()) && !own.empty() && own != me && FileExists(PlayerRecord_Path(own).c_str())) {
            from = PlayerRecord_Path(own);
            Teams_ReplaceMember(own, me);
            TradeRel_ReplacePlayer(own, me); // (#3212)
        }
        if (FileExists(from.c_str())) { if (ReadRecord(from)) recordReadFrom = from; }
        if (!playerLoaded && newPlayerHook) newPlayerHook(); // nobody's player here for us: start at the world's start
    };
}

// --test-save-split (#346): the world and the player's record, saved and loaded back four ways.
// 1 a save: format 13, the world file without the player's lines, the team (with its quest book) in it, the record beside it;
//   loaded back: the inventory, vitals, position and quests as they were;
// (#1693: the format 12 cases are gone; saves from before 13 are refused, see case 5.)
// 3 a world made on another PC (its owner's record, not ours): we continue as its owner;
// 4 no record at all: a new player at the start with the starting kit, the world's quests kept.
bool GameSave_TestSplit(Scene& world) {
    namespace fs = std::filesystem;
    const std::string save = "saves/split_test.sav";
    const std::string oldPath = WorldSavePath();
    SetWorldSavePath(save.c_str());
    std::error_code ec;
    fs::remove(save, ec); fs::remove_all(PlayerRecord_Dir(), ec);
    auto slurp = [](const std::string& p) { std::string s; if (FILE* f = fopen(p.c_str(), "rb")) { char b[4096]; size_t n; while ((n = fread(b, 1, sizeof(b), f)) > 0) s.append(b, n); fclose(f); } return s; };
    auto spit = [](const std::string& p, const std::string& s) { if (FILE* f = fopen(p.c_str(), "wb")) { fwrite(s.data(), 1, s.size(), f); fclose(f); } };
    auto lines = [](const std::string& s, const char* prefix) { int n = 0; size_t at = 0; const size_t len = strlen(prefix);
        while (at < s.size()) { const size_t e = s.find('\n', at); if (s.compare(at, len, prefix) == 0) ++n; at = e == std::string::npos ? s.size() : e + 1; } return n; };
    const std::string me = PlayerId_Local();
    // The state to keep.
    inventory.clear();
    inventory.add("iron_ingot", 7);
    survival.health = 63.0f; survival.food = 41.0f;
    QuestBook_SetTier(2); QuestBook_Count("test_split", 7.0);
    TradeRel_Reset(); TradeRel_RecordTrade(me, "Otto", "egg", 800, 0); // (#3212) one point, to follow the owner
    const DVec3 pos = player.position;
    auto same = [&](const char* when) {
        const bool ok = inventory.count("iron_ingot") == 7 && fabsf(survival.health - 63.0f) < 0.01f && fabsf(survival.food - 41.0f) < 0.01f &&
                        QuestBook_Tier() == 2 && fabs(QuestBook_CountOf("test_split") - 7.0) < 0.01 && (player.position - pos).length() < 0.01;
        if (!ok) printf("bench: save split: %s: iron %d, health %.1f, food %.1f, tier %d, count %.1f, moved %.3f m\n", when, inventory.count("iron_ingot"),
                        survival.health, survival.food, QuestBook_Tier(), QuestBook_CountOf("test_split"), (player.position - pos).length());
        return ok;
    };
    auto scramble = [&] { inventory.clear(); survival.health = 100.0f; survival.food = 100.0f; QuestBook_Reset(); player.position = player.position + DVec3(5.0, 0.0, 0.0); };
    // 1
    bool ok1 = SaveWorld(world);
    const std::string w = slurp(save), rec = slurp(PlayerRecord_Path(me));
    ok1 = ok1 && w.rfind("RAYLIBGAME_SAVE " + std::to_string(kSaveVersion) + "\n", 0) == 0 && lines(w, "slot ") == 0 && lines(w, "player ") == 0 && lines(w, "survival ") == 0 &&
          lines(w, "team ") == 1 && lines(w, "team_quests ") == 1 && lines(w, "owner ") == 1 && rec.rfind("RAYLIBGAME_PLAYER 1", 0) == 0 &&
          lines(rec, "slot ") >= 1 && lines(rec, "survival ") == 1 && lines(rec, "quest") == 0 && !fs::exists(save + ".tmp");
    scramble();
    ok1 = LoadWorldSave(world) && GameSave_PlayerLoaded() && same("saved and loaded") && ok1;
    // 3: the owner is someone else (their record, their team): we continue as them.
    const std::string them = "0f0f0f0f-1234-4abc-8def-0123456789ab";
    std::string w3 = slurp(save);
    for (size_t at; (at = w3.find(me)) != std::string::npos;) w3.replace(at, me.size(), them);
    spit(save, w3);
    fs::rename(PlayerRecord_Path(me), PlayerRecord_Path(them), ec);
    scramble();
    bool ok3 = LoadWorldSave(world) && GameSave_PlayerLoaded() && same("another PC's world") && Teams_Of(me) != 0 && Teams_Owner() == me &&
               TradeRel_Read(me, "Otto").points == 1;
    // 4: no record anywhere: a new player with the kit at the start; the world's quests stay.
    ok3 = ok3 && SaveWorld(world);
    fs::remove_all(PlayerRecord_Dir(), ec);
    scramble();
    const bool loaded4 = LoadWorldSave(world);
    const bool ok4 = loaded4 && !GameSave_PlayerLoaded() && inventory.count("telescope") == 1 && inventory.count("iron_ingot") == 0 && QuestBook_Tier() == 2;
    // 5 (#1693): a save from a newer build, and one from before kOldestSaveVersion, are refused with a message and nothing is loaded; then the
    // first save and record put back load as they were.
    auto refused = [&](int ver, const char* words) {
        std::string t = w;
        const std::string head = "RAYLIBGAME_SAVE " + std::to_string(kSaveVersion); t.replace(0, head.size(), "RAYLIBGAME_SAVE " + std::to_string(ver));
        spit(save, t);
        scramble();
        const bool no = !LoadWorldSave(world) && LastLoadError().find(words) != std::string::npos && inventory.count("iron_ingot") == 0 && slurp(save) == t;
        if (!no) printf("bench: save split: version %d: not refused as it should be (%s)\n", ver, LastLoadError().c_str());
        return no;
    };
    bool ok5 = refused(kSaveVersion + 1, "newer build") && refused(kOldestSaveVersion - 1, "older build");
    spit(save, w);
    fs::create_directories(PlayerRecord_Dir(), ec);
    spit(PlayerRecord_Path(me), rec);
    scramble();
    ok5 = ok5 && LoadWorldSave(world) && GameSave_PlayerLoaded() && same("put back after the refusals") && LastLoadError().empty();
    // 6 (step 3): bodies by NetId: the first body's place in the list made wrong in the file, its state still comes back.
    Planetoid* body0 = world.objects.empty() ? nullptr : dynamic_cast<Planetoid*>(world.objects[0].get());
    bool ok6 = body0 && SaveWorld(world);
    std::string w6 = slurp(save);
    const size_t p0 = w6.find("planetoid 0 netid ");
    ok6 = ok6 && p0 != std::string::npos;
    Vector3 rot0{};
    if (ok6) { w6.replace(p0, strlen("planetoid 0"), "planetoid 7"); spit(save, w6); rot0 = body0->rotation; body0->rotation = { rot0.x + 33.0f, rot0.y, rot0.z }; }
    ok6 = ok6 && LoadWorldSave(world);
    body0 = world.objects.empty() ? nullptr : dynamic_cast<Planetoid*>(world.objects[0].get());
    ok6 = ok6 && body0 && fabsf(body0->rotation.x - rot0.x) < 0.01f && same("bodies by NetId");
    // 7 (step 3): backups: seven saves keep the newest five, each with the world file and the player records.
    fs::remove_all(BackupDir(), ec);
    bool ok7 = true;
    for (int k = 0; k < 7 && ok7; ++k) ok7 = SaveWorld(world);
    std::vector<fs::path> backups;
    for (const auto& e : fs::directory_iterator(BackupDir(), ec)) if (e.is_directory()) backups.push_back(e.path());
    std::sort(backups.begin(), backups.end());
    const fs::path saveName = fs::path(save).filename();
    ok7 = ok7 && (int)backups.size() == std::min(5, BackupsKept()) && BackupsKept() == 5 && fs::exists(backups.back() / saveName) &&
          fs::exists(backups.back() / (saveName.string() + ".players") / (me + ".player"));
    // 8 (#1110, data loss): a record exists, but this session's player didn't come from it (here: the record was away when the
    // world loaded, so a new player started): saving keeps the old record as a .bak before writing; nothing is silently lost.
    const std::string rec1110 = PlayerRecord_Path(me), aside = rec1110 + ".aside";
    auto baks = [&]() { int n = 0; for (const auto& e : fs::directory_iterator(PlayerRecord_Dir(), ec)) if (e.path().string().find(".bak") != std::string::npos) ++n; return n; };
    bool ok8 = SaveWorld(world) && fs::exists(rec1110);
    const std::string before8 = slurp(rec1110);
    fs::rename(rec1110, aside, ec);
    ok8 = ok8 && !ec && LoadWorldSave(world) && !GameSave_PlayerLoaded(); // (a new player: no record seen)
    fs::rename(aside, rec1110, ec);
    const int baks0 = baks();
    ok8 = ok8 && !ec && SaveWorld(world) && baks() == baks0 + 1;
    for (const auto& e : fs::directory_iterator(PlayerRecord_Dir(), ec))
        if (e.path().string().find(".bak") != std::string::npos) ok8 = ok8 && slurp(e.path().string()) == before8; // (the old record, whole)
    // 9 (#1110): the round trip. A record as a server writes it (PlayerRecord_Write: a menu host's player) opens in single
    // player with its items; single player's save keeps them (no .bak: it continues that record); a server reads them back.
    for (const auto& e : fs::directory_iterator(PlayerRecord_Dir(), ec)) if (e.path().string().find(".bak") != std::string::npos) fs::remove(e.path(), ec);
    bool ok9 = false;
    {
        Player hostP = player; Inventory hostInv; SurvivalState hostSv = survival; PlayerRecordMeta meta;
        hostInv.add("copper_ingot", 5); hostInv.add("telescope", 1);
        meta.uuid = me; meta.name = "host"; meta.playTime = 5000.0;
        ok9 = PlayerRecord_Write(rec1110, hostP, hostInv, hostSv, meta, 0.0, nullptr);
        ok9 = ok9 && LoadWorldSave(world) && GameSave_PlayerLoaded() && inventory.count("copper_ingot") == 5; // MP -> SP
        const int baks9 = baks();
        ok9 = ok9 && SaveWorld(world) && baks() == baks9;                                                          // SP save: no backup needed
        Player p2; Inventory inv2; SurvivalState sv2; PlayerRecordMeta m2;
        ok9 = ok9 && PlayerRecord_Read(rec1110, p2, inv2, sv2, m2, nullptr) && inv2.count("copper_ingot") == 5 && m2.playTime >= 5000.0; // SP -> MP
    }
    const bool all = ok1 && ok3 && ok4 && ok5 && ok6 && ok7 && ok8 && ok9;
    printf("bench: save split (#1110): a record this session didn't load is kept as a .bak before a save %d; a server's record opens in single player "
           "and back, play time kept %d\n", ok8, ok9);
    printf("bench: save split (#346): saved as %d with the record beside it and loaded back %d; a newer or pre-%d save refused, the first put back %d; "
           "another PC's world continued as its owner %d; no record: a new player with the kit, the quests kept %d; "
           "a body found by its NetId %d; seven saves left %d backups (5), "
           "the newest with the world and the record %d -> %s\n",
           kSaveVersion, ok1, kOldestSaveVersion, ok5, ok3, ok4, ok6, (int)backups.size(), ok7, all ? "PASS" : "FAIL");
    fs::remove(save, ec); fs::remove_all(PlayerRecord_Dir(), ec); fs::remove_all(save + ".regions", ec); fs::remove_all(BackupDir(), ec);
    SetWorldSavePath(oldPath.c_str());
    return all;
}

bool GameSave_UsesNewWater(const std::string& save) {
    std::vector<std::string> lines;
    return Save_ReadLines(save, lines) && std::find(lines.begin(), lines.end(), "water_s0 1") != lines.end();
}

std::string GameSave_SetOldWater(const std::string& save) {
    std::vector<std::string> lines;
    if (!Save_ReadLines(save, lines)) return "";
    const auto at = std::remove(lines.begin(), lines.end(), "water_s0 1");
    if (at == lines.end()) return "";
    lines.erase(at, lines.end());
    const std::string backup = BackupSaveAt(save, "pre-oldwater-", true);
    if (backup.empty()) return "";
    const std::string tmp = save + ".tmp";
    std::error_code ec;
    const bool written = Save_WriteLines(tmp, lines);
    if (written) std::filesystem::rename(tmp, save, ec); // replaces the old save in one step
    if (!written || ec) { std::filesystem::remove(tmp, ec); return ""; }
    std::filesystem::remove(save + ".s0", ec); // the new save is safely in place; the stale S0 water must not survive
    return backup;
}

bool GameSave_ReadyToHost(const std::string& save, std::string& backup, std::string& why) {
    backup.clear();
    why.clear();
    if (!GameSave_UsesNewWater(save)) return true;
    backup = GameSave_SetOldWater(save);
    if (!backup.empty()) return true;
    why = "Not hosting: " + save + " could not be backed up and switched to the old water. Nothing was changed.";
    return false;
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#869): the player record and the world file's extras (format 13); the migration chain and refusals (#1693) ----
// The world file's own header and bodies need a Scene (GL); --test-save-split covers those. These cover what the hooks
// read and write, which is where the player and the teams live.
#include <memory>
#include "unit_helpers.h"
#include "fluid.h"

void WorldLoadDoneForTest(); // world.cpp

namespace {
std::string Slurp(const std::string& p) {
    std::string s;
    if (FILE* f = fopen(p.c_str(), "rb")) { char b[4096]; size_t n; while ((n = fread(b, 1, sizeof b, f)) > 0) s.append(b, n); fclose(f); }
    return s;
}
void Spit(const std::string& p, const std::string& s) { if (FILE* f = fopen(p.c_str(), "wb")) { fwrite(s.data(), 1, s.size(), f); fclose(f); } }
int Lines(const std::string& s, const char* prefix) {
    int n = 0; size_t at = 0; const size_t len = strlen(prefix);
    while (at < s.size()) { const size_t e = s.find('\n', at); if (s.compare(at, len, prefix) == 0) ++n; at = e == std::string::npos ? s.size() : e + 1; }
    return n;
}

struct SaveTest : ::testing::Test {
    std::string dir, oldSave;
    void SetUp() override {
        UnitTest::EnsureItemDB();
        dir = UnitTest::ScratchDir();
        oldSave = WorldSavePath();
        SetWorldSavePath((dir + "/world.sav").c_str());
        GameSave_Register();
        Teams_Reset();
    }
    void TearDown() override { SetWorldSavePath(oldSave.c_str()); Teams_Reset(); inventory.clear(); Packs_Host() = PackTable{}; }
    // The extras as the save writes them, read back by the load hook (an "end_extras" line closes them, as in the file).
    std::string WriteExtras() {
        const std::string p = dir + "/extras.txt";
        FILE* f = fopen(p.c_str(), "w");
        saveExtrasHook(f);
        fprintf(f, "end_extras\n");
        fclose(f);
        return Slurp(p);
    }
    void ReadExtras(const std::string& text) {
        const std::string p = dir + "/extras_in.txt";
        Spit(p, text);
        FILE* f = fopen(p.c_str(), "r");
        ASSERT_NE(f, nullptr);
        loadExtrasHook(f);
        fclose(f);
    }
};
}

TEST_F(SaveTest, PacksGoThroughTheExtrasHooks) {
    Packs_Host() = PackTable{};
    const uint32_t n = Packs_Host().create(1);
    Packs_Host().packs[n].cells[59] = { "stone", 1234, -1 };
    const std::string text = WriteExtras();
    EXPECT_EQ(Lines(text, "pack "), 1);
    EXPECT_EQ(Lines(text, "pack_cell "), 1);
    EXPECT_EQ(Lines(text, "pack_next "), 1);
    Packs_Host().create(0); // another world's: the load drops it
    ReadExtras(text);
    ASSERT_EQ(Packs_Host().packs.size(), 1u);
    EXPECT_EQ(Packs_Host().packs[n].cells[59].centi, 1234);
    EXPECT_EQ(Packs_Host().next, n + 1);
}

// The host dies between writing a player's record and the world file: the table on disk has never heard of the pack.
TEST_F(SaveTest, ARecordsPackNumberIsNotHandedOutAgain) {
    Player p; SurvivalState sv; PlayerRecordMeta m; m.uuid = "u";
    Inventory inv;
    inv.grid()[0] = InvSlot{ "telescope", 100 };
    inv.grid()[0].data = ItemData::SetInt("", "pk", 7);
    const std::string path = dir + "/u.player";
    ASSERT_TRUE(PlayerRecord_Write(path, p, inv, sv, m, 0.0, nullptr));
    Packs_Host() = PackTable{};
    Player p2; Inventory back; SurvivalState sv2; PlayerRecordMeta m2;
    ASSERT_TRUE(PlayerRecord_Read(path, p2, back, sv2, m2, nullptr));
    EXPECT_EQ(Packs_Host().create(0), 8u);
}

// A server's record of a remote player: position, inventory (with heat), vitals and the lines it doesn't hold (kept text).
TEST_F(SaveTest, PlayerRecordRoundTrip) {
    Player p; p.position = { 1234.5, 60001.25, -77.125 }; p.forward = { 0, 0, 1 }; p.jetpackFuel = 0.4f;
    Inventory inv; inv.add("iron_ingot", 7); inv.addAmount("iron_ore", 2.5, 0.75f); inv.add("stone_pickaxe", 1);
    SurvivalState sv; sv.health = 63.0f; sv.food = 41.0f; sv.oxygen = 80.0f; sv.deaths = 3;
    sv.hasBed = true; sv.bedBody = "terra"; sv.bedPlot = 4; sv.bedCell[0] = -2; sv.bedCell[1] = 5; sv.bedCell[2] = 9;
    PlayerRecordMeta meta; meta.uuid = PlayerId_FromName("unit"); meta.name = "unit"; meta.firstSeen = 1700000000.0; meta.playTime = 60.0;
    meta.kept = "hotbar 0 45\nmap_pin 1 2 3 home\n";
    const std::string path = PlayerRecord_Path(meta.uuid);
    ASSERT_TRUE(PlayerRecord_Write(path, p, inv, sv, meta, 30.0));
    EXPECT_FALSE(std::filesystem::exists(path + ".tmp"));
    const std::string text = Slurp(path);
    EXPECT_EQ(text.rfind("RAYLIBGAME_PLAYER 1", 0), 0u);

    Player p2; Inventory inv2; SurvivalState sv2; PlayerRecordMeta m2;
    ASSERT_TRUE(PlayerRecord_Read(path, p2, inv2, sv2, m2));
    EXPECT_EQ(m2.uuid, meta.uuid);
    EXPECT_EQ(m2.name, "unit");
    EXPECT_DOUBLE_EQ(m2.playTime, 90.0);
    EXPECT_LT((p2.position - p.position).length(), 1e-5);
    EXPECT_FLOAT_EQ(p2.jetpackFuel, 0.4f);
    EXPECT_EQ(inv2.count("iron_ingot"), 7);
    EXPECT_DOUBLE_EQ(inv2.amount("iron_ore"), 2.5);
    EXPECT_EQ(inv2.countInstances("tool_pickaxe"), 1) << "(#1449) the old stone pickaxe loads as a composed one";
    for (int i = 0; i < Inventory::kCells; ++i) {
        EXPECT_EQ(inv2.grid()[i].id, inv.grid()[i].id == "stone_pickaxe" ? std::string("tool_pickaxe") : inv.grid()[i].id) << "cell " << i; // (#1449)
        EXPECT_NEAR(inv2.grid()[i].heat, inv.grid()[i].heat, 1e-3f) << "cell " << i;
    }
    EXPECT_FLOAT_EQ(sv2.health, 63.0f); EXPECT_FLOAT_EQ(sv2.food, 41.0f); EXPECT_FLOAT_EQ(sv2.oxygen, 80.0f); EXPECT_EQ(sv2.deaths, 3);
    EXPECT_TRUE(sv2.hasBed); EXPECT_EQ(sv2.bedBody, "terra"); EXPECT_EQ(sv2.bedPlot, 4u); EXPECT_EQ(sv2.bedCell[0], -2); EXPECT_EQ(sv2.bedCell[2], 9);
    EXPECT_NE(m2.kept.find("hotbar 0 45"), std::string::npos) << "a line the server doesn't hold is kept: " << m2.kept;
    EXPECT_NE(m2.kept.find("map_pin 1 2 3 home"), std::string::npos) << m2.kept;
}

// (#1446) Items with their own data keep it, one unit each, in their cells, across a save.
TEST_F(SaveTest, PlayerRecordKeepsItemData) {
    Player p; p.forward = { 0, 0, 1 };
    Inventory inv; SurvivalState sv;
    const int a = inv.addInstance("stone_pickaxe", "h=flint;g=oak;w=12");
    const int b = inv.addInstance("iron_ingot", "q=104");
    inv.add("iron_ingot", 3);
    ASSERT_GE(a, 0); ASSERT_GE(b, 0);
    PlayerRecordMeta meta; meta.uuid = PlayerId_FromName("datum"); meta.name = "datum";
    const std::string path = PlayerRecord_Path(meta.uuid);
    ASSERT_TRUE(PlayerRecord_Write(path, p, inv, sv, meta, 0.0));
    EXPECT_NE(Slurp(path).find("slot_data"), std::string::npos);
    Player p2; Inventory inv2; SurvivalState sv2; PlayerRecordMeta m2;
    ASSERT_TRUE(PlayerRecord_Read(path, p2, inv2, sv2, m2));
    EXPECT_EQ(inv2.grid()[a].data, "h=flint;g=oak;w=12");
    EXPECT_EQ(inv2.grid()[b].data, "q=104");
    EXPECT_EQ(inv2.grid()[b].centi, 100) << "one unit with the record";
    EXPECT_EQ(inv2.count("iron_ingot"), 3) << "the plain ingots apart from it";
    EXPECT_EQ(inv2.countInstances("iron_ingot"), 1);
    EXPECT_EQ(m2.kept.find("slot_data"), std::string::npos) << "read, not kept as text: " << m2.kept;
}

// (#3345) A remote player's worn armour in their record: written from their SurvivalState, read back into it, never kept as text too.
TEST_F(SaveTest, PlayerRecordKeepsPickupRules) { // (#5637)
    Player p; p.forward = { 0, 0, 1 };
    Inventory inv; SurvivalState sv;
    inv.pickup.leave("dirt"); inv.pickup.keep("stone", 200);
    PlayerRecordMeta meta; meta.uuid = PlayerId_FromName("picky"); meta.name = "picky";
    const std::string path = PlayerRecord_Path(meta.uuid);
    ASSERT_TRUE(PlayerRecord_Write(path, p, inv, sv, meta, 0.0));
    Player p2; Inventory inv2; SurvivalState sv2; PlayerRecordMeta m2;
    inv2.pickup.leave("iron_ore"); // a rule from before the read does not survive it
    ASSERT_TRUE(PlayerRecord_Read(path, p2, inv2, sv2, m2));
    EXPECT_EQ(inv2.pickup.keepUpTo, inv.pickup.keepUpTo);
    EXPECT_EQ(m2.kept.find("pickup "), std::string::npos) << "read, not kept as text: " << m2.kept;
}

TEST_F(SaveTest, PlayerRecordKeepsArmourWorn) {
    Player p; p.forward = { 0, 0, 1 };
    Inventory inv; SurvivalState sv;
    sv.worn.id[1] = "armour_chest"; sv.worn.data[1] = Armour_DefaultData("bronze", 110);
    PlayerRecordMeta meta; meta.uuid = PlayerId_FromName("armoured"); meta.name = "armoured";
    const std::string path = PlayerRecord_Path(meta.uuid);
    ASSERT_TRUE(PlayerRecord_Write(path, p, inv, sv, meta, 0.0));
    EXPECT_NE(Slurp(path).find("armour_worn"), std::string::npos);
    Player p2; Inventory inv2; SurvivalState sv2; PlayerRecordMeta m2;
    ASSERT_TRUE(PlayerRecord_Read(path, p2, inv2, sv2, m2));
    EXPECT_EQ(sv2.worn.id[1], "armour_chest");
    EXPECT_EQ(sv2.worn.data[1], Armour_DefaultData("bronze", 110));
    for (int i : { 0, 2, 3 }) { EXPECT_TRUE(sv2.worn.id[i].empty()) << "slot " << i; EXPECT_TRUE(sv2.worn.data[i].empty()) << "slot " << i; }
    EXPECT_EQ(m2.kept.find("armour_worn"), std::string::npos) << "read, not kept as text: " << m2.kept;
}

// (#920) A remote player's skills in their record: read into their SkillState, written from it, never kept as text too.
TEST_F(SaveTest, PlayerRecordSkillsRoundTrip) {
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    Player p; p.forward = { 0, 0, 1 };
    Inventory inv; SurvivalState sv;
    PlayerRecordMeta meta; meta.uuid = PlayerId_FromName("skilled"); meta.name = "skilled"; meta.kept = "hotbar 0 45\n";
    SkillState sk; sk.xp["excavation"] = 2478.5; sk.ranks["quick_pick"] = 2; sk.slotted[1] = { "vein_miner" };
    const std::string path = PlayerRecord_Path(meta.uuid);
    ASSERT_TRUE(PlayerRecord_Write(path, p, inv, sv, meta, 0.0, &sk));
    Player p2; Inventory inv2; SurvivalState sv2; PlayerRecordMeta m2; SkillState sk2;
    ASSERT_TRUE(PlayerRecord_Read(path, p2, inv2, sv2, m2, &sk2));
    EXPECT_NEAR(sk2.xp["excavation"], 2478.5, 1e-3);
    EXPECT_EQ(sk2.ranks["quick_pick"], 2);
    EXPECT_EQ(m2.kept.find("skill_xp"), std::string::npos) << "the skills are not kept as text as well: " << m2.kept;
    EXPECT_EQ(m2.kept.find("perk"), std::string::npos) << m2.kept;
    EXPECT_EQ(m2.kept.find("keystone_slot"), std::string::npos) << m2.kept;
    EXPECT_EQ(m2.kept.find("keystone_slot"), std::string::npos) << m2.kept;
    EXPECT_TRUE(sk2.slotted[1].empty()) << "an unknown slot is dropped on load";
    // Written again (the server's autosave) without losing or doubling them.
    ASSERT_TRUE(PlayerRecord_Write(path, p2, inv2, sv2, m2, 0.0, &sk2));
    SkillState sk3; PlayerRecordMeta m3; Player p3; Inventory inv3; SurvivalState sv3;
    ASSERT_TRUE(PlayerRecord_Read(path, p3, inv3, sv3, m3, &sk3));
    EXPECT_NEAR(sk3.xp["excavation"], 2478.5, 1e-3);
    EXPECT_EQ(sk3.ranks["quick_pick"], 2);
}

TEST_F(SaveTest, TeamLinesRoundTrip) {
    const std::string a = PlayerId_FromName("alice"), b = PlayerId_FromName("bob");
    const int t = Teams_Join(a, "alice's team", 0xD04A2F);
    Teams_SetOwner(a);
    Teams_Move(b, t);
    Teams_SetQuests(t, "quest 2\nside_done e0f\n");
    const std::string p = dir + "/teams.txt";
    { FILE* f = fopen(p.c_str(), "w"); Teams_Save(f, "", nullptr); fclose(f); }
    Teams_Reset();
    FILE* f = fopen(p.c_str(), "r");
    char tok[64];
    while (fscanf(f, " %63s", tok) == 1) ASSERT_TRUE(Teams_LoadLine(tok, f, "")) << tok;
    fclose(f);
    ASSERT_EQ(Teams_All().size(), 1u);
    const TeamRecord& r = Teams_All()[0];
    EXPECT_EQ(r.id, t);
    EXPECT_EQ(r.colour, 0xD04A2Fu);
    EXPECT_EQ(r.name, "alice's_team") << "spaces become underscores";
    EXPECT_EQ(r.members, (std::vector<std::string>{ a, b }));
    EXPECT_EQ(Teams_OwnerOf(t), a);
    EXPECT_EQ(Teams_Owner(), a);
    EXPECT_EQ(r.quests, "quest 2\nside_done e0f\n");
}

TEST_F(SaveTest, TeamNameFromSaveIsChecked) {
    const std::string p = dir + "/teamname.txt";
    Spit(p, "team 7 0xD04A2F bad\xE2\x80\x8Bname\n");
    Teams_Reset();
    FILE* f = fopen(p.c_str(), "r");
    ASSERT_NE(f, nullptr);
    char tok[64];
    while (fscanf(f, " %63s", tok) == 1) ASSERT_TRUE(Teams_LoadLine(tok, f, "")) << tok;
    fclose(f);
    ASSERT_EQ(Teams_All().size(), 1u);
    EXPECT_EQ(Teams_All()[0].name, "team");
    Teams_Reset();
    Spit(p, "team 8 0xD04A2F Pioneers\n");
    f = fopen(p.c_str(), "r");
    ASSERT_NE(f, nullptr);
    while (fscanf(f, " %63s", tok) == 1) ASSERT_TRUE(Teams_LoadLine(tok, f, "")) << tok;
    fclose(f);
    ASSERT_EQ(Teams_All().size(), 1u);
    EXPECT_EQ(Teams_All()[0].name, "Pioneers");
}

// (#3552) A slot line with a count near 2^63 is clamped, so sums over the slots cannot overflow; a normal count is kept.
TEST_F(SaveTest, SlotCountAtTheIntLimitIsClamped) {
    const std::string p = dir + "/bigslot.txt";
    Spit(p, "slot 0 iron_ingot 9223372036854775807\nslot 1 iron_ingot 9223372036854775807\nslot 2 iron_ingot 819200\n");
    inventory.clear();
    RecordTarget t = LocalTarget();
    FILE* f = fopen(p.c_str(), "r");
    ASSERT_NE(f, nullptr);
    char tok[64] = {};
    while (fscanf(f, " %63s", tok) == 1) EXPECT_TRUE(ReadPlayerLine(tok, f, t));
    fclose(f);
    EXPECT_EQ(inventory.grid()[0].centi, Inventory::kMaxSavedCenti);
    EXPECT_EQ(inventory.grid()[1].centi, Inventory::kMaxSavedCenti);
    EXPECT_EQ(inventory.grid()[2].centi, 819200);
    inventory.clear();
}

// (#3406) The local record's "hotbarshape <slot> <part name>" line: the name is the rest of the line (it holds spaces), an old
// record without it binds nothing, and the write puts it back.
TEST_F(SaveTest, HotbarShapeLineIsReadAndConsumed) {
    ShapePicker::Reset();
    const std::string p = dir + "/hotbarshape.txt";
    Spit(p, "hotbarshape 3 beam 1 m\nhotbarshape 0 slab\nsentinel_token 1\n");
    RecordTarget t = LocalTarget();
    FILE* f = fopen(p.c_str(), "r");
    ASSERT_NE(f, nullptr);
    char tok[64] = {};
    ASSERT_EQ(fscanf(f, " %63s", tok), 1);
    EXPECT_TRUE(ReadPlayerLine(tok, f, t));
    ASSERT_EQ(fscanf(f, " %63s", tok), 1);
    EXPECT_TRUE(ReadPlayerLine(tok, f, t));
    ASSERT_EQ(fscanf(f, " %63s", tok), 1);
    EXPECT_STREQ(tok, "sentinel_token") << "the name's spaces were consumed with the line";
    fclose(f);
    EXPECT_EQ(ShapePicker::HotbarShape(3), "beam 1 m");
    EXPECT_EQ(ShapePicker::HotbarShape(0), "slab");
    const std::string q = dir + "/hotbarshape_out.txt";
    { FILE* w = fopen(q.c_str(), "wb"); WritePlayerLines(w, t); fclose(w); } // "wb": Slurp reads raw bytes; text mode writes "\r\n" on Windows
    const std::string out = Slurp(q);
    EXPECT_NE(out.find("hotbarshape 0 slab\nhotbarshape 3 beam 1 m\n"), std::string::npos) << "written ascending";
    ShapePicker::Reset();
}

TEST_F(SaveTest, OldRecordWithoutHotbarShapeLineLeavesBindingsEmpty) {
    ShapePicker::BindSlot(4, "slab"); // a binding left from another world
    ReadExtras("end_extras\n");
    EXPECT_EQ(ShapePicker::HotbarShape(4), "") << "a load starts with no bindings";
    ShapePicker::Reset();
}

// Format 13: the world's extras hold the team and no player lines; the player's record beside it brings them back.
TEST_F(SaveTest, Format13PutsThePlayerInItsRecord) {
    inventory.clear(); inventory.add("iron_ingot", 7);
    survival.health = 63.0f; survival.food = 41.0f;
    const std::string w = WriteExtras();
    EXPECT_EQ(Lines(w, "slot "), 0);
    EXPECT_EQ(Lines(w, "player "), 0);
    EXPECT_EQ(Lines(w, "survival "), 0);
    EXPECT_EQ(Lines(w, "team "), 1);
    EXPECT_EQ(Lines(w, "owner "), 1);
    const std::string rec = Slurp(PlayerRecord_Path(PlayerId_Local()));
    EXPECT_GE(Lines(rec, "slot "), 1);
    EXPECT_EQ(Lines(rec, "survival "), 1);

    inventory.clear(); survival.health = 100.0f; survival.food = 100.0f;
    ReadExtras(w);
    EXPECT_TRUE(GameSave_PlayerLoaded());
    EXPECT_EQ(inventory.count("iron_ingot"), 7);
    EXPECT_FLOAT_EQ(survival.health, 63.0f);
    EXPECT_FLOAT_EQ(survival.food, 41.0f);
}

// (#5668) A load leaves the player moving with the ground of a turning body, so the speed against it reads zero before any
// update, walking or flying.
TEST_F(SaveTest, ALoadedPlayerReadsNoSpeedOnATurningBody) {
    Scene& world = UnitTest::FieldOnlyScene();
    Planetoid body("unit", DVec3{ 0.0, 0.0, 0.0 }, Vector3{ 0, 40, 0 }, 1.0f, 42u, 60000.0f);
    body.spin = { 0, 0.1f, 0 }; // ~105 m/s at the surface
    body.netId = NetId_Make(NetKind::Body, 77);
    player.nearest = &body;
    player.flyMode = false;
    player.position = body.toWorldD({ 1200.25, 59950.5, -640.125 });
    const std::string text = WriteExtras();
    ReadExtras(text);
    loadDoneHook();
    EXPECT_LT(Vector3Length(player.groundVelocity(world)), 0.1f);
    player.flyMode = true;
    player.velocity = { 0, 0, 0 }; // as the F toggle leaves it
    EXPECT_EQ(Vector3Length(player.groundVelocity(world)), 0.0f);
    player = Player{};
}

// (#5643) The wallet is in the player's record; a record without the line has none.
TEST_F(SaveTest, CopperIsKeptInTheRecord) {
    survival.copper = 1234;
    const std::string w = WriteExtras();
    EXPECT_EQ(Lines(Slurp(PlayerRecord_Path(PlayerId_Local())), "copper 1234"), 1);
    survival.copper = 5;
    ReadExtras(w);
    EXPECT_EQ(survival.copper, 1234);
    survival.copper = 0;
    const std::string none = WriteExtras();
    survival.copper = 5;
    ReadExtras(none);
    EXPECT_EQ(survival.copper, 0);
}

// (#3278) Every difficulty saves under its own number and loads back unchanged (easy is 3, appended after hard); a save from before
// easy (0, 1, 2 or no line) keeps its difficulty, and an out-of-range number clamps to 0..3.
TEST_F(SaveTest, DifficultyRoundTripsForEveryDifficulty) {
    const int saved = worldDifficulty;
    for (int d = 0; d <= kDifficultyMax; ++d) {
        worldDifficulty = d;
        const std::string w = WriteExtras();
        EXPECT_EQ(Lines(w, ("difficulty " + std::to_string(d)).c_str()), 1) << "difficulty " << d;
        worldDifficulty = (d + 1) % (kDifficultyMax + 1);
        ReadExtras(w);
        EXPECT_EQ(worldDifficulty, d);
    }
    for (int d = 0; d < 3; ++d) { // a pre-easy save
        worldDifficulty = d == 0 ? 3 : 0; // anything but d
        ReadExtras("difficulty " + std::to_string(d) + "\nend_extras\n");
        EXPECT_EQ(worldDifficulty, d) << "an old save's " << d;
    }
    ReadExtras("difficulty 9\nend_extras\n");
    EXPECT_EQ(worldDifficulty, kDifficultyMax);
    ReadExtras("difficulty -4\nend_extras\n");
    EXPECT_EQ(worldDifficulty, 0);
    worldDifficulty = saved;
}

// (#4284) Every world length saves under its own number and loads back unchanged; an out-of-range number clamps to 0..2.
TEST_F(SaveTest, WorldLengthRoundTripsForEveryPreset) {
    const WorldLength saved = World_GetLength();
    for (int v = 0; v <= 2; ++v) {
        World_SetLength((WorldLength)v);
        const std::string w = WriteExtras();
        EXPECT_EQ(Lines(w, ("world_length " + std::to_string(v)).c_str()), 1) << "world_length " << v;
        World_SetLength(WorldLength::Normal);
        ReadExtras(w);
        EXPECT_EQ((int)World_GetLength(), v);
    }
    ReadExtras("world_length 9\nend_extras\n");
    EXPECT_EQ(World_GetLength(), WorldLength::Long);
    ReadExtras("world_length -4\nend_extras\n");
    EXPECT_EQ(World_GetLength(), WorldLength::Short);
    World_SetLength(saved);
}

// (#4176) The S0 water switch is saved only when on; a save without the line (every old one) loads the old water.
TEST_F(SaveTest, WaterS0RoundTripsAndAnOldSaveHasTheOldWater) {
    const bool saved = s0world::WorldSetting();
    s0world::SetWorldSetting(false);
    const std::string off = WriteExtras();
    EXPECT_EQ(Lines(off, "water_s0"), 0) << "off: the save is as before";
    s0world::SetWorldSetting(true);
    const std::string on = WriteExtras();
    EXPECT_EQ(Lines(on, "water_s0 1"), 1);
    ReadExtras(off);
    EXPECT_FALSE(s0world::WorldSetting());
    ReadExtras(on);
    EXPECT_TRUE(s0world::WorldSetting());
    ReadExtras("world_length 1\nend_extras\n"); // an old save, after an S0 world
    EXPECT_FALSE(s0world::WorldSetting());
    s0world::SetWorldSetting(saved);
}

// (#5854) After the default flip an old save (no water_s0 line) stays on the old water, also once saved again.
TEST_F(SaveTest, AnOldSaveStaysOnTheOldWaterAfterSavingAgain) {
    const bool saved = s0world::WorldSetting();
    s0world::SetWorldSetting(true); // the world before it
    ReadExtras("world_length 1\nend_extras\n");
    s0world::StartWorldSetting(true); // loaded: not a new world
    EXPECT_FALSE(s0world::WorldSetting());
    const std::string again = WriteExtras();
    EXPECT_EQ(Lines(again, "water_s0"), 0);
    s0world::SetWorldSetting(true);
    ReadExtras(again);
    EXPECT_FALSE(s0world::WorldSetting());
    s0world::SetWorldSetting(saved);
}

// (#6067) A new world made with S0 on (as if kNewWorldS0 were true) saves
// "water_s0 1" and loads back S0; a load's startup call must not reset it.
TEST_F(SaveTest, NewWorldS0StaysS0ThroughSaveAndLoad) {
    const bool saved = s0world::WorldSetting();
    s0world::SetWorldSetting(false);
    s0world::StartWorldSetting(false, true); // new world, S0 on (main.cpp:15317)
    EXPECT_TRUE(s0world::WorldSetting());
    const std::string text = WriteExtras();
    EXPECT_EQ(Lines(text, "water_s0 1"), 1);
    s0world::SetWorldSetting(false); // load into a world whose setting is off
    ReadExtras(text);
    EXPECT_TRUE(s0world::WorldSetting());
    s0world::StartWorldSetting(true, false); // startup after a load: keep its own
    EXPECT_TRUE(s0world::WorldSetting());
    s0world::StartWorldSetting(true);
    EXPECT_TRUE(s0world::WorldSetting());
    const std::string again = WriteExtras(); // a second save/load cycle keeps it
    EXPECT_EQ(Lines(again, "water_s0 1"), 1);
    s0world::SetWorldSetting(false);
    ReadExtras(again);
    EXPECT_TRUE(s0world::WorldSetting());
    s0world::SetWorldSetting(saved);
}

// (#6067) Switching back: the whole save is backed up, then only the S0 line goes; a backup that fails changes nothing.
TEST_F(SaveTest, SwitchingBackToOldWaterBacksUpTheSaveFirst) {
    namespace fs = std::filesystem;
    const std::string save = dir + "/s0.sav";
    const std::string with = "RAYLIBGAME_SAVE 13\nseed 4\nwater_s0 1\nladder 1\n";
    Spit(save, with);
    fs::create_directories(save + ".players");
    fs::create_directories(save + ".regions");
    Spit(save + ".players/a.player", "me");
    Spit(save + ".regions/b1.rgn", "region");
    Spit(save + ".s0", "water");
    EXPECT_TRUE(GameSave_UsesNewWater(save));
    const std::string backup = GameSave_SetOldWater(save);
    ASSERT_FALSE(backup.empty());
    EXPECT_NE(backup.find("s0.sav.backups"), std::string::npos) << backup;
    EXPECT_NE(backup.find("pre-oldwater-"), std::string::npos) << backup;
    EXPECT_EQ(Slurp(backup + "/s0.sav"), with);
    EXPECT_EQ(Slurp(backup + "/s0.sav.players/a.player"), "me");
    EXPECT_EQ(Slurp(backup + "/s0.sav.regions/b1.rgn"), "region");
    EXPECT_EQ(Slurp(backup + "/s0.sav.s0"), "water");
    EXPECT_EQ(Slurp(save), "RAYLIBGAME_SAVE 13\nseed 4\nladder 1\n");
    EXPECT_FALSE(GameSave_UsesNewWater(save));
    EXPECT_EQ(GameSave_SetOldWater(save), "") << "already old water";

    const std::string stuck = dir + "/stuck.sav";
    Spit(stuck, with);
    Spit(stuck + ".backups", "a file where the backup folder goes");
    EXPECT_EQ(GameSave_SetOldWater(stuck), "");
    EXPECT_EQ(Slurp(stuck), with);
}

// (#6392) A successful switch drops the stale .s0 beside the save (the backup keeps a copy); a failed switch leaves it.
TEST_F(SaveTest, SwitchingToOldWaterRemovesTheStaleS0File) {
    namespace fs = std::filesystem;
    const std::string save = dir + "/s0.sav";
    const std::string with = "RAYLIBGAME_SAVE 13\nseed 4\nwater_s0 1\n";
    Spit(save, with);
    Spit(save + ".s0", "water");
    const std::string backup = GameSave_SetOldWater(save);
    ASSERT_FALSE(backup.empty());
    EXPECT_FALSE(fs::exists(save + ".s0"));
    EXPECT_EQ(Slurp(backup + "/s0.sav.s0"), "water");

    const std::string stuck = dir + "/stuck.sav";
    Spit(stuck, with);
    Spit(stuck + ".s0", "water");
    Spit(stuck + ".backups", "a file where the backup folder goes");
    EXPECT_EQ(GameSave_SetOldWater(stuck), "");
    EXPECT_EQ(Slurp(stuck), with);
    EXPECT_EQ(Slurp(stuck + ".s0"), "water");
}

// (#6067) A part that cannot be read or copied: the switch back changes nothing and leaves no half backup.
TEST_F(SaveTest, ABackupPartThatFailsLeavesNoPartialFolder) {
    namespace fs = std::filesystem;
    const std::string save = dir + "/s0.sav";
    const std::string with = "RAYLIBGAME_SAVE 13\nwater_s0 1\n";
    for (const char* bad : { ".s0", ".regions/b1.rgn" }) { // a link to itself (no stat), a link to nothing (no copy)
        fs::remove_all(save + ".regions");
        fs::remove(save + ".s0");
        Spit(save, with);
        fs::create_directories(save + ".regions");
        std::error_code ec;
        fs::create_symlink(std::string(bad) == ".s0" ? "s0.sav.s0" : "nowhere", save + bad, ec);
        if (ec) GTEST_SKIP() << "no symlinks here: " << ec.message();
        EXPECT_EQ(GameSave_SetOldWater(save), "") << bad;
        EXPECT_EQ(Slurp(save), with) << bad;
        EXPECT_TRUE(!fs::exists(save + ".backups") || fs::is_empty(save + ".backups")) << bad;
    }
}

// (#346, #6067) The rotation never removes the switch's backup, and goes on when the S0 water beside the save won't copy.
TEST_F(SaveTest, RotationKeepsTheOldWaterBackupAndRunsPastAFailedSidecar) {
    namespace fs = std::filesystem;
    const std::string save = WorldSavePath(), root = BackupDir();
    Spit(save, "RAYLIBGAME_SAVE 13\n");
    fs::create_directories(root + "/pre-oldwater-20000101-000000-000");
    for (int i = 0; i < BackupsKept() + 2; ++i) fs::create_directories(root + "/20000101-000000-00" + std::to_string(i));
    auto rotating = [&] {
        int n = 0;
        for (const auto& e : fs::directory_iterator(root)) n += e.path().filename().string().rfind("pre-", 0) != 0;
        return n;
    };
    BackupSave();
    EXPECT_EQ(rotating(), BackupsKept());
    EXPECT_TRUE(fs::exists(root + "/pre-oldwater-20000101-000000-000"));
    std::error_code ec;
    fs::create_symlink("world.sav.s0", save + ".s0", ec);
    if (ec) GTEST_SKIP() << "no symlinks here: " << ec.message();
    fs::create_directories(root + "/20000101-000000-000");
    BackupSave();
    EXPECT_EQ(rotating(), BackupsKept());
    EXPECT_FALSE(fs::exists(root + "/20000101-000000-000"));
    EXPECT_TRUE(fs::exists(root + "/pre-oldwater-20000101-000000-000"));
}

// (#6380) An S0 world is hosted (the server loads it and saves it, its pours in the old water), then played alone: the
// load must not choose the new water, which would drop what was poured while hosted.
TEST_F(SaveTest, AnS0WorldHostedThenPlayedAloneKeepsTheHostedWater) {
    const bool saved = s0world::WorldSetting();
    const std::string save = dir + "/hosted.sav", header = "RAYLIBGAME_SAVE 13\n";
    s0world::SetWorldSetting(true);
    Spit(save, header + WriteExtras());
    std::string backup, why;
    ASSERT_TRUE(GameSave_ReadyToHost(save, backup, why)) << why;
    ReadExtras(Slurp(save).substr(header.size())); // the server's load
    Spit(save, header + WriteExtras());            // its save
    s0world::SetWorldSetting(true);
    ReadExtras(Slurp(save).substr(header.size())); // single player again
    EXPECT_FALSE(s0world::WorldSetting()) << "the new water again: the hosted water is dropped";
    EXPECT_TRUE(std::filesystem::exists(backup + "/hosted.sav")) << backup;
    s0world::SetWorldSetting(saved);
}

// (#6380) The same with water poured for real, on a generated planet, through SaveWorld and LoadWorldSave. S0 takes a
// planet's water only under "S0 only", an environment switch today; the default flip (#6139) makes it follow the world's
// setting, so each load here sets it from the file's line. Control first: hosted without the switch, the water is lost.
TEST_F(SaveTest, WaterPouredWhileHostedIsThereInSinglePlayer) {
    struct Restore {
        const char* const only = getenv("RAYLIBGAME_WATER_S0_ONLY");
        const std::string was = only ? only : "";
        const bool setting = s0world::WorldSetting(), hosting = s0world::gHosting, erosion = gErosionPrototype;
        const NetRole role = gNetRole;
        const decltype(worldGen) gen = worldGen;
        static void Only(const char* v) { // "" removes it
#ifdef _WIN32
            _putenv_s("RAYLIBGAME_WATER_S0_ONLY", v);
#else
            if (*v) setenv("RAYLIBGAME_WATER_S0_ONLY", v, 1);
            else unsetenv("RAYLIBGAME_WATER_S0_ONLY");
#endif
        }
        ~Restore() {
            unloadWorld(UnitTest::FieldOnlyScene());
            Only(was.c_str());
            s0world::SetWorldSetting(setting);
            s0world::gHosting = hosting;
            gNetRole = role;
            gErosionPrototype = erosion;
            worldGen = gen;
            WorldLoadDoneForTest();
        }
    } const restore;
    gErosionPrototype = false; // the bake takes a minute
    Scene& world = UnitTest::FieldOnlyScene();
    constexpr float kPouredM3 = 2.0f;

    for (const bool switched : { false, true }) {
        SCOPED_TRACE(switched ? "switched before hosting" : "control: hosted without the switch");
        const std::string at = dir + (switched ? "/switched" : "/control"), save = at + "/world.sav";
        std::filesystem::remove_all(at);
        std::filesystem::create_directories(at);
        SetWorldSavePath(save.c_str());
        Planetoid* body = nullptr;
        const auto find = [&] {
            body = world.objects.empty() ? nullptr : dynamic_cast<Planetoid*>(world.objects.front().get());
        };
        const auto load = [&] {
            Restore::Only(GameSave_UsesNewWater(save) ? "1" : "");
            ASSERT_TRUE(LoadWorldSave(world)) << LastLoadError();
            find();
            ASSERT_NE(body, nullptr);
        };
        const auto settle = [&] {
            for (int t = 0; t < 1200; ++t) {
                Fluid::Update(world, 0.03f, nullptr);
                Fluid::WaitIdle();
                if (t > 40 && Fluid::Asleep()) break;
            }
        };

        // A single-player S0 world: one planet, a pit dug in dry ground.
        s0world::gHosting = false;
        gNetRole = NetRole::Offline;
        s0world::SetWorldSetting(true);
        BodyDef def;
        std::string error;
        ASSERT_TRUE(ParseBodyDef("planet terra radius=60000 position=0,0,0 day=3600 gravity=5.9", def, error)) << error;
        worldGen.system = {};
        worldGen.system.bodies.push_back(def);
        worldGen.systemLoaded = true;
        worldGen.seed = 42;
        regenerateWorld(world);
        find();
        ASSERT_NE(body, nullptr);
        const auto field = std::dynamic_pointer_cast<const PlanetField>(body->field);
        ASSERT_NE(field, nullptr);
        Vector3 up{};
        float ground = 0.0f;
        for (int i = 0; i < 2000 && ground == 0.0f; ++i) {
            const float y = 1.0f - (i + 0.5f) / 1000.0f, r = sqrtf(1.0f - y * y), a = 2.399963f * i;
            const Vector3 d = { r * cosf(a), y, r * sinf(a) };
            const float h = field->elevation(d);
            if (h > 20.0f && field->waterElevation(d) == PlanetField::kNoWater && !field->inlandWaterNear(d, 80.0f)) {
                up = d;
                ground = field->radius + h;
            }
        }
        ASSERT_GT(ground, 0.0f) << "no dry ground";
        TerrainEdit pit{};
        pit.center = Vector3Scale(up, ground - 1.0f);
        pit.radius = 3.0f;
        pit.carve = true;
        TerrainDeltasBuilder dug(*body->edits);
        dug.apply(pit, *body->field);
        body->edits = dug.finish();
        ASSERT_TRUE(SaveWorld(world));
        ASSERT_TRUE(GameSave_UsesNewWater(save));

        // Hosted, as --host does it: the switch before the load, then the server's load, a pour and its save.
        s0world::gHosting = true;
        if (switched) {
            std::string backup, why;
            ASSERT_TRUE(GameSave_ReadyToHost(save, backup, why)) << why;
            ASSERT_NE(backup, "");
        }
        gNetRole = NetRole::Host;
        load();
        ASSERT_FALSE(HasFatalFailure());
        ASSERT_FALSE(s0world::Owns(*body));
        const Vector3 centre = pit.center;
        const auto water = [&] {
            return Fluid::VolumeIn(*body, centre, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 }, { 60.0f, 60.0f, 60.0f });
        };
        const double dry = water();
        ASSERT_GT(Fluid::Pour(*body, centre, kPouredM3), 0.0f);
        settle();
        const double poured = water() - dry;
        ASSERT_NEAR(poured, kPouredM3, 0.1 * kPouredM3) << "nothing, or not all of it, was poured";
        ASSERT_TRUE(SaveWorld(world));
        EXPECT_EQ(GameSave_UsesNewWater(save), !switched);

        // Single player again.
        s0world::gHosting = false;
        gNetRole = NetRole::Offline;
        load();
        ASSERT_FALSE(HasFatalFailure());
        EXPECT_EQ(s0world::Owns(*body), !switched);
        settle();
        const double found = water() - dry;
        printf("hosted pour (%s): %.3f m3 poured, %.3f m3 in single player\n", switched ? "switched" : "control", poured, found);
        if (switched) {
            EXPECT_NEAR(found, poured, 0.05 * poured) << "the water poured while hosted is gone";
        } else {
            EXPECT_LT(found, 0.05 * poured) << "the loss this guards against does not reproduce";
        }
    }
}

// (#2317) An old save (no water_s0 line) keeps its saved water on the flip build, also when an S0 world was played just before:
// its load must not be read as "S0 only", which drops the old sim's saved water (Fluid::Load). No environment switch set.
TEST_F(SaveTest, AnOldSaveKeepsItsPouredWaterAfterAnS0World) {
    struct Restore {
        const char* const names[2] = { "RAYLIBGAME_WATER_S0", "RAYLIBGAME_WATER_S0_ONLY" };
        std::string was[2];
        const bool setting = s0world::WorldSetting(), erosion = gErosionPrototype;
        const decltype(worldGen) gen = worldGen;
        static void Env(const char* n, const std::string& v) { // "" removes it
#ifdef _WIN32
            _putenv_s(n, v.c_str());
#else
            if (!v.empty()) setenv(n, v.c_str(), 1);
            else unsetenv(n);
#endif
        }
        Restore() {
            for (int i = 0; i < 2; ++i) {
                if (const char* v = getenv(names[i])) was[i] = v;
                Env(names[i], "");
            }
        }
        ~Restore() {
            unloadWorld(UnitTest::FieldOnlyScene());
            for (int i = 0; i < 2; ++i) Env(names[i], was[i]);
            s0world::SetWorldSetting(setting);
            gErosionPrototype = erosion;
            worldGen = gen;
            WorldLoadDoneForTest();
        }
    } const restore;
    gErosionPrototype = false; // the bake takes a minute
    Scene& world = UnitTest::FieldOnlyScene();
    constexpr float kPouredM3 = 2.0f;
    const std::string save = dir + "/world.sav";
    SetWorldSavePath(save.c_str());

    s0world::SetWorldSetting(false); // the world as a build before the flip made it
    BodyDef def;
    std::string error;
    ASSERT_TRUE(ParseBodyDef("planet terra radius=60000 position=0,0,0 day=3600 gravity=5.9", def, error)) << error;
    worldGen.system = {};
    worldGen.system.bodies.push_back(def);
    worldGen.systemLoaded = true;
    worldGen.seed = 42;
    regenerateWorld(world);
    ASSERT_FALSE(world.objects.empty());
    Planetoid* body = dynamic_cast<Planetoid*>(world.objects.front().get());
    ASSERT_NE(body, nullptr);
    const auto field = std::dynamic_pointer_cast<const PlanetField>(body->field);
    ASSERT_NE(field, nullptr);
    Vector3 up{};
    float ground = 0.0f;
    for (int i = 0; i < 2000 && ground == 0.0f; ++i) {
        const float y = 1.0f - (i + 0.5f) / 1000.0f, r = sqrtf(1.0f - y * y), a = 2.399963f * i;
        const Vector3 d = { r * cosf(a), y, r * sinf(a) };
        const float h = field->elevation(d);
        if (h > 20.0f && field->waterElevation(d) == PlanetField::kNoWater && !field->inlandWaterNear(d, 80.0f)) {
            up = d;
            ground = field->radius + h;
        }
    }
    ASSERT_GT(ground, 0.0f) << "no dry ground";
    TerrainEdit pit{};
    pit.center = Vector3Scale(up, ground - 1.0f);
    pit.radius = 3.0f;
    pit.carve = true;
    TerrainDeltasBuilder dug(*body->edits);
    dug.apply(pit, *body->field);
    body->edits = dug.finish();

    const auto settle = [&] {
        for (int t = 0; t < 1200; ++t) {
            Fluid::Update(world, 0.03f, nullptr);
            Fluid::WaitIdle();
            if (t > 40 && Fluid::Asleep()) break;
        }
    };
    const auto water = [&] {
        return Fluid::VolumeIn(*body, pit.center, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 }, { 60.0f, 60.0f, 60.0f });
    };
    const double dry = water();
    ASSERT_GT(Fluid::Pour(*body, pit.center, kPouredM3), 0.0f);
    settle();
    const double poured = water() - dry;
    ASSERT_NEAR(poured, kPouredM3, 0.1 * kPouredM3);
    ASSERT_TRUE(SaveWorld(world));
    EXPECT_FALSE(GameSave_UsesNewWater(save));

    s0world::SetWorldSetting(true); // an S0 world played before this load
    ASSERT_TRUE(LoadWorldSave(world)) << LastLoadError();
    ASSERT_FALSE(world.objects.empty());
    body = dynamic_cast<Planetoid*>(world.objects.front().get());
    ASSERT_NE(body, nullptr);
    EXPECT_FALSE(s0world::WorldSetting());
    EXPECT_FALSE(s0world::Only());
    EXPECT_FALSE(s0world::Owns(*body));
    settle();
    const double found = water() - dry;
    printf("old save: %.3f m3 before the save, %.3f m3 after the load\n", poured, found);
    EXPECT_NEAR(found, poured, 0.05 * poured) << "the old save's water is gone";
}

// (#6380) No backup, no hosting; an old-water world is hosted as before, with no backup.
TEST_F(SaveTest, HostingNeedsTheBackupAndLeavesAnOldWaterWorldAlone) {
    std::string backup, why;
    const std::string stuck = dir + "/stuck.sav", with = "RAYLIBGAME_SAVE 13\nwater_s0 1\n";
    Spit(stuck, with);
    Spit(stuck + ".backups", "a file where the backup folder goes");
    EXPECT_FALSE(GameSave_ReadyToHost(stuck, backup, why));
    EXPECT_NE(why.find("stuck.sav"), std::string::npos) << why;
    EXPECT_EQ(Slurp(stuck), with);

    const std::string old = dir + "/old.sav", text = "RAYLIBGAME_SAVE 13\nseed 4\n";
    Spit(old, text);
    EXPECT_TRUE(GameSave_ReadyToHost(old, backup, why)) << why;
    EXPECT_EQ(backup, "");
    EXPECT_EQ(Slurp(old), text);
    EXPECT_FALSE(std::filesystem::exists(old + ".backups"));
    EXPECT_TRUE(GameSave_ReadyToHost(dir + "/none.sav", backup, why)) << "a new world has no file yet";
}

// (#6380) The Host page asks about an S0 world; Cancel and the question itself leave the save byte-identical.
TEST_F(SaveTest, CancelledHostingLeavesTheSaveAsItWas) {
    const std::string s0 = dir + "/s0.sav", old = dir + "/old.sav", with = "RAYLIBGAME_SAVE 13\nwater_s0 1\n";
    Spit(s0, with);
    Spit(old, "RAYLIBGAME_SAVE 13\n");
    MenuResult want, r;
    want.action = MenuAction::HostGame;
    want.path = s0;
    Menu_HostClicked(want, r);
    EXPECT_TRUE(Menu_HostAsking());
    EXPECT_EQ(r.action, MenuAction::None) << "nothing hosts before the answer";
    Menu_HostAnswer(false, r);
    EXPECT_FALSE(Menu_HostAsking());
    EXPECT_EQ(r.action, MenuAction::None);
    EXPECT_EQ(Slurp(s0), with);
    EXPECT_FALSE(std::filesystem::exists(s0 + ".backups"));

    Menu_HostClicked(want, r);
    Menu_HostAnswer(true, r);
    EXPECT_EQ(r.action, MenuAction::HostGame);
    EXPECT_EQ(r.path, s0);
    EXPECT_EQ(Slurp(s0), with) << "the switch is main.cpp's, as hosting starts";

    for (const std::string& path : { old, std::string() }) { // old water, or a new world: no question
        MenuResult now;
        want.path = path;
        Menu_HostClicked(want, now);
        EXPECT_FALSE(Menu_HostAsking()) << path;
        EXPECT_EQ(now.action, MenuAction::HostGame) << path;
    }
}

// (#6067) The menu rows stay hidden until the go.
TEST(S0Menu, HiddenByDefault) {
    EXPECT_FALSE(s0world::kS0MenuShown);
    if (!getenv("RAYLIBGAME_S0_MENU")) EXPECT_FALSE(s0world::MenuShown());
}

TEST(Survival, DifficultyScalesOnEasy) { // (#3278)
    const int saved = worldDifficulty;
    const float hunger[] = {0.6f, 1.0f, 1.25f, 0.8f};
    const float threat[] = {0.0f, 1.0f, 1.5f, 0.6f};
    for (int d = 0; d <= 3; ++d) {
        worldDifficulty = d;
        EXPECT_FLOAT_EQ(Difficulty_HungerScale(), hunger[d]) << d;
        EXPECT_FLOAT_EQ(Difficulty_ThreatScale(), threat[d]) << d;
    }
    EXPECT_STREQ(Difficulty_Name(0), "Peaceful");
    EXPECT_STREQ(Difficulty_Name(1), "Normal");
    EXPECT_STREQ(Difficulty_Name(2), "Hard");
    EXPECT_STREQ(Difficulty_Name(3), "Easy");
    const int expected[] = {0, 3, 1, 2};
    for (int k = 0; k <= 3; ++k) {
        EXPECT_EQ(Difficulty_MenuOrder(k), expected[k]);
        EXPECT_EQ(Difficulty_MenuSlot(expected[k]), k);
    }
    worldDifficulty = saved;
}

// (#1693) Versions: this build opens 13 only; a newer build's save and one from before 13 are refused, each with its message.
TEST(SaveVersions, OnlyTheSupportedRangeOpens) {
    std::string why;
    EXPECT_TRUE(Save_VersionSupported(kSaveVersion, why));
    EXPECT_FALSE(Save_VersionSupported(kSaveVersion + 1, why));
    EXPECT_NE(why.find("newer build"), std::string::npos) << why;
    EXPECT_NE(why.find(std::to_string(kSaveVersion + 1)), std::string::npos) << why;
    EXPECT_FALSE(Save_VersionSupported(kOldestSaveVersion - 1, why));
    EXPECT_NE(why.find("older build"), std::string::npos) << why;
}

// The chain over text lines: the current version needs no step; one with no step to it fails with a message; the lines come
// back with the version line unchanged.
TEST(SaveVersions, TheChainRunsFromAnOlderVersionToTheCurrentOne) {
    std::vector<std::string> lines = { "RAYLIBGAME_SAVE " + std::to_string(kSaveVersion), "seed 42" };
    const std::vector<std::string> before = lines;
    MigrateContext ctx;
    std::string error;
    EXPECT_TRUE(Save_Migrate(kSaveVersion, lines, ctx, error)) << error;
    EXPECT_EQ(lines, before);
    EXPECT_TRUE(ctx.dropped.empty());
    EXPECT_EQ(Save_UpgradeNote(ctx), "Save upgraded from version " + std::to_string(kSaveVersion));
    ctx.drop("a"); ctx.drop("b");
    EXPECT_EQ(Save_UpgradeNote(ctx), "Save upgraded from version " + std::to_string(kSaveVersion) + "; dropped: a, b");
    if (kSaveVersion == kOldestSaveVersion) {
        MigrateContext c2;
        EXPECT_FALSE(Save_Migrate(kSaveVersion - 1, lines, c2, error)) << "no step from a version before the oldest";
        EXPECT_FALSE(error.empty());
    }
}

// A record from a newer build is not read (its next save keeps it as a .bak, #1110); a current one is.
TEST_F(SaveTest, APlayerRecordFromANewerBuildIsNotRead) {
    const std::string path = dir + "/newer.player";
    Spit(path, "RAYLIBGAME_PLAYER " + std::to_string(kPlayerRecordVersion + 1) + "\nuuid x\nend_record\n");
    Player p; Inventory inv; SurvivalState sv; PlayerRecordMeta m;
    EXPECT_FALSE(PlayerRecord_Read(path, p, inv, sv, m));
    Spit(path, "RAYLIBGAME_PLAYER " + std::to_string(kPlayerRecordVersion) + "\nuuid x\nend_record\n");
    EXPECT_TRUE(PlayerRecord_Read(path, p, inv, sv, m));
}

// ---- Fuzz (#3526): damaged save text is skipped or refused; a read never crashes, hangs or asks for 64 MB at once ----
#include "fuzz_util.h"
namespace {
// One line of every kind the extras hook's readers know (formats as their Save functions write them).
const char* const kFuzzExtras =
    "netid_next 5\ngame_rng 9764936759624929227\n"
    "crop terra 1 2 3 wheat 0.5 1\n"
    "animal sheep terra 10.5 60000.0 -4.25 1.5 20 300 1 0 0\nanimal_id 216172782113783809\nanimal_home 1 2 3\nanimal_elite 1\n"
    "animal_tiles terra 3 281480076984542 281480060207326 281480060207329\n"
    "structure_tiles terra 2 281480076984542 281480060207326\nstructure_site terra 281480076984542 0.5 0.5 0.7 ruin Old Watchtower\n"
    "structure_kinds 2 ruin camp\nstructure_found terra 1 281480076984542\nstructure_break terra 3 0 1 2 3 9 ruin_chest 77\nstructure_loot terra 3 1 ruin_chest 77\n"
    "snare terra 1 2 3 0 0.5\n"
    "grave_counter 2\ngrave terra 1.5 60000.25 -3.5 0 2 iron_ingot 700 stone_pickaxe|h=3 100 Dewey the bold\n"
    "grave_mp 7 1795740722 1795740722 1 b5300345-7edb-4eb6-b5a6-0f82dd3192ee\ndropped terra 1.5 60000.25 -3.5 1 1 coal 300\ndropped_mp 9 1795740722 -\n"
    "ghost terra 1 9 0 0 0 0 0\n"
    "claim 1 1 terra 10 60000 5 24 1795740722 1795740722 3 0\nclaim_ally 1 2\n"
    "events_meteor 0 -1.000 -1.000 0 0\nevents_meteor_next 120.5\n"
    "settlement 288230376151711745 3 1 504403158265495554\nsettler 504403158265495554 0 1.5 60000.25 -3.5 0.5 terra\nsettler_arrival 1800 1\n"
    "rocket flying 0 70000 0 0 0 0 0 0 0 1 0 0 0 0 0 0 0.5 10 30\nplots7 1\nplot 1 0 0 0 2 0.0\n9 0 0 0 0 0\n14 4 0 0 0 0\nwear 1 0.50 0 0.25\nformed 1 0\nbelts 1\nrun 1 belt basic 1 2 0 0 0 16 0 0\n"
    "machines 1\nm 1 0 -1 0 0 0 2 iron_ingot 40 copper_ingot 7 0\nrocket_id 288230376151711745\nrocket_frame 72057594037927936 F 1 2 3 4 5 6\n"
    "station terra 70000 0 0 0 950 0 0 0 0 12\nplots5 1\nplot 1 0 0 0 1 0.0\n9 0 0 0 0 0\nwear 0 0.00\nmachines 0\nstation_id 360287970189639681\n"
    "difficulty 1\nxp_rate 1\nwater_s0 1\nladder 1\nsaved_at 1795740722\n"
    "owner b5300345-7edb-4eb6-b5a6-0f82dd3192ee\nteam 1 000000 player\nteam_member 1 b5300345-7edb-4eb6-b5a6-0f82dd3192ee\nteam_owner 1 b5300345-7edb-4eb6-b5a6-0f82dd3192ee\n"
    "team_quests 1\nquest 0\ntier_time 0 12\nquest_done 0 1\nplaced furnace\nobtained map 1.00\nquest_flags 0 0 0\nquest_count explored 16.00\nside_done first_steps\nteam_tiles terra 2 1f 2f\nteam_quests_end\n"
    "team_tome 1\npages a b c\nteam_tome_end\nteam_research 1\ndone smelting\nqueue alloys\nprogress alloys 3\nteam_research_end\nteam_store 1 2 iron_ingot 500 coal 100\n"
    "player_tiles b5300345-7edb-4eb6-b5a6-0f82dd3192ee\nterra 2 1f 2f\nplayer_tiles_end\n"
    "focus_books 1\n"
    "end_extras\n";
const char* const kFuzzRecord =
    "RAYLIBGAME_PLAYER 1\nuuid b5300345-7edb-4eb6-b5a6-0f82dd3192ee\nname player\nteam 1\nfirst_seen 1795740722\nlast_seen 1795740722\nplay_time 7\n"
    "player -51873.503637 28942.537485 -8828.385034 0.863786 -0.482012 0.146759 1 0.000000\nplayer_body 72057594037927936 -51873.246808 28942.537485 -8829.893970\n"
    "player_frame 72057594037927936 F 1 2 3 4 5 6\nplayer_up -0.863816 0.481943 -0.146811\nplayer_vel -15.386826 0.000000 90.534271\n"
    "inv_cols 10\nslot 50 telescope 100\nslot 51 map 100\nslot 3 iron_ingot 700\nslot_heat 3 0.5\nslot 4 stone_pickaxe 100\nslot_data 4 h=3\nitem coal 5\n"
    "creative 0\nhotbar 0 45\nhotbar 1 iron_ingot\nwiki_discovered 2 furnace kiln\n"
    "nav_explored terra 3 281480076984542 281480060207326 281480060207329\nnav_waypoint terra 0.5 0.5 0.7 home\nnav_start terra -0.863812 0.481943 -0.146836\n"
    "suit basic_suit 2 - -\narmour_worn - iron_chest@h=3 - -\ntool_wear stone_pickaxe 12\nmap_pin 1 2 3 home\n"
    "skill_xp mining 2478.5\nperk mining 1\nkeystone_slot 0 mining\nmagic_sight 0 1 0 0\nmagic_pool 10 20\nmagic_potion speed 30 1\n"
    "survival 100.000000 0.000000 100.000000 0\nfood 99.999382\nbed terra 4 -2 5 9\nend_record\n";
}

TEST_F(SaveTest, FuzzedExtrasNeverBreakTheLoad_3544) {
    Fuzz::RunFile("loadExtrasHook", dir, 2000, 35261, (size_t)64 << 20,
        [&](std::mt19937& rng) { return Fuzz::MutateText(kFuzzExtras, rng); },
        [&](const std::string& path) {
            FILE* f = fopen(path.c_str(), "r");
            if (!f) return;
            struct Close { FILE* f; ~Close() { fclose(f); } } closer{ f };
            loadExtrasHook(f);
        });
    ReadExtras("end_extras\n"); // an empty load: what the hook resets (animals, graves, claims...) is empty again for later tests
    Teams_Reset();
}

// Known: seeds 1 and 2 with RAYLIBGAME_FUZZ_ITERS=20000 reach `slot 4 stone_pickaxe 4294967295`, which takes a minute (#3551).
TEST_F(SaveTest, FuzzedPlayerRecordsNeverBreakTheRead) {
    // ReadRecord (the local player's read) sets process-wide state (the wiki's "discovered only" flag, from `wiki_discovered`):
    // put it back at the end, or a later test in the same process (HelpManual.TextApi) sees the fuzzed value.
    struct RestoreWiki {
        std::string saved;
        RestoreWiki() { FILE* f = tmpfile(); if (!f) return; HelpManual_Save(f); rewind(f); char buf[64] = {}; if (fgets(buf, sizeof buf, f)) saved = buf; fclose(f); }
        ~RestoreWiki() {
            FILE* f = tmpfile(); if (!f) return;
            const char* v = strchr(saved.c_str(), ' '); fprintf(f, "%s", v ? v : " 0"); rewind(f);
            HelpManual_LoadLine("wiki_discovered", f); fclose(f);
        }
    } restoreWiki;
    Fuzz::RunFile("PlayerRecord_Read", dir, 2000, 35262, (size_t)64 << 20,
        [&](std::mt19937& rng) { return Fuzz::MutateText(kFuzzRecord, rng); },
        [&](const std::string& path) {
            { Player p; Inventory inv; SurvivalState sv; PlayerRecordMeta m; SkillState sk; MagicPlayerState mg; PotionState po; PlayerRecord_Read(path, p, inv, sv, m, &sk, &mg, &po); } // a server's read of a client's record
            ReadRecord(path); // this game's own
        });
}

TEST_F(SaveTest, FuzzedWorldFilesNeverBreakTheMigration) {
    const std::string golden = Slurp("tests/saves/v13/world.sav");
    ASSERT_FALSE(golden.empty()) << "run from the repo root";
    Fuzz::RunFile("Save_Migrate", dir, 1500, 35265, (size_t)64 << 20,
        [&](std::mt19937& rng) { return Fuzz::MutateText(golden, rng); },
        [&](const std::string& path) {
            std::vector<std::string> lines; MigrateContext ctx; std::string error;
            if (Save_ReadLines(path, lines)) Save_Migrate(13, lines, ctx, error);
        });
}

// (#3465) A name with interior spaces reads whole: the rest of the name is not taken for save lines (a slot's "coal 99900"
// would load a slot, and "end_record" would end the record).
TEST_F(SaveTest, ANameWithSpacesReadsWholeAndInjectsNothing) {
  const std::string path = dir + "/spaced.player";
  Spit(path, "RAYLIBGAME_PLAYER " + std::to_string(kPlayerRecordVersion) + "\nuuid x\nname a slot 0 coal 99900\nend_record\n");
  Player p; Inventory inv; SurvivalState sv; PlayerRecordMeta m;
  ASSERT_TRUE(PlayerRecord_Read(path, p, inv, sv, m));
  EXPECT_EQ(m.name, "a slot 0 coal 99900");
  EXPECT_TRUE(m.kept.empty());
  for (const InvSlot& s : inv.grid()) EXPECT_TRUE(s.empty()) << "the name must not load a slot line";
}

TEST_F(SaveTest, SavedNameFailingTheJoinCheckBecomesPlayer) {
  TextSafe_SetFilter(true);
  TextSafe_LoadWords("# test\nbad\n");
  auto readName = [&](const std::string& name) -> std::string {
    const std::string path = dir + "/named.player";
    Spit(path, "RAYLIBGAME_PLAYER " + std::to_string(kPlayerRecordVersion) + "\nuuid x\nname " + name + "\nend_record\n");
    Player p; Inventory inv; SurvivalState sv; PlayerRecordMeta m;
    if (!PlayerRecord_Read(path, p, inv, sv, m)) return std::string();
    return m.name;
  };
  EXPECT_EQ(readName("b\xE2\x80\x8B" "ad"), "player"); // zero-width space
  EXPECT_EQ(readName("a\xE2\x80\xAE" "b"), "player"); // bidi override
  EXPECT_EQ(readName("bad"), "player"); // filtered word
  EXPECT_EQ(readName("Alice Smith"), "Alice Smith");
  EXPECT_EQ(readName("Zo\xC3\xA9"), "Zo\xC3\xA9"); // non-Latin unchanged
  EXPECT_EQ(readName("\xD0\x90\xD0\xBD\xD0\xBD\xD0\xB0"), "\xD0\x90\xD0\xBD\xD0\xBD\xD0\xB0"); // Cyrillic unchanged
  PlayerRecordMeta meta; meta.uuid = PlayerId_FromName("listbad"); meta.name = "b\xE2\x80\x8B" "ad";
  Player p; Inventory inv; SurvivalState sv;
  ASSERT_TRUE(PlayerRecord_Write(PlayerRecord_Path(meta.uuid), p, inv, sv, meta, 0.0));
  for (const PlayerRecordMeta& m : PlayerRecord_List()) if (m.uuid == meta.uuid) EXPECT_EQ(m.name, "player");
  TextSafe_SetFilter(true);
}

TEST_F(SaveTest, PlayerRecordKeepsFreshness) {
    Player p; p.forward = { 0, 0, 1 };
    Inventory inv; inv.add("berries", 2); inv.add("stone", 3);
    SurvivalState sv;
    int berryCell = -1, stoneCell = -1;
    for (int i = 0; i < Inventory::kCells; ++i) {
        if (inv.grid()[i].id == "berries") berryCell = i;
        else if (inv.grid()[i].id == "stone") stoneCell = i;
    }
    ASSERT_GE(berryCell, 0); ASSERT_GE(stoneCell, 0);
    inv.grid()[berryCell].freshLeft = 123456;
    PlayerRecordMeta meta; meta.uuid = PlayerId_FromName("fresh"); meta.name = "fresh";
    const std::string path = PlayerRecord_Path(meta.uuid);
    ASSERT_TRUE(PlayerRecord_Write(path, p, inv, sv, meta, 0.0));
    EXPECT_NE(Slurp(path).find("slot_fresh"), std::string::npos);
    Player p2; Inventory inv2; SurvivalState sv2; PlayerRecordMeta m2;
    ASSERT_TRUE(PlayerRecord_Read(path, p2, inv2, sv2, m2));
    EXPECT_EQ(inv2.grid()[berryCell].freshLeft, 123456);
    EXPECT_EQ(inv2.grid()[stoneCell].freshLeft, -1);
    EXPECT_EQ(m2.kept.find("slot_fresh"), std::string::npos);
}

TEST_F(SaveTest, CaravanRoundTrip) {
    Caravan_Reset();
    Caravan_SetVisitForTests(-5.0, 300.0, 9, 5000.0);
    int64_t copper = 100;
    std::map<std::string, int64_t> items;
    ASSERT_TRUE(Caravan_Deal(&copper, &items, "sell", "stone", 3).ok);
    const std::string text = WriteExtras();
    EXPECT_NE(text.find("caravan_visit"), std::string::npos);
    Caravan_Reset();
    EXPECT_FALSE(Caravan_VisitActive());
    ReadExtras(text);
    EXPECT_TRUE(Caravan_VisitActive());
    EXPECT_EQ(Caravan_VisitId(), 9u);
    EXPECT_DOUBLE_EQ(Caravan_VisitEnd(), 300.0);
    EXPECT_EQ(Caravan_StockOf("stone"), 17);
    Caravan_Reset();
}

TEST_F(SaveTest, SettlementRoundTrip) { // (#3189) the hooks carry the settlement lines
    Settlements_Reset();
    Scene& world = UnitTest::FieldOnlyScene();
    SettlerSched_Reset();
    const uint64_t id = Settler_SpawnAt("terra", DVec3{ 0, 1, 0 }, false); // (#5270) a record without its settler is dropped on load
    Settlements_Register(world, 550010, id);
    Settlements_AddFood(world, 550010, 6);
    const std::string text = WriteExtras();
    EXPECT_NE(text.find("settlement 550010 6 1 " + std::to_string(id)), std::string::npos);
    Settlements_Reset();
    SettlerSched_Reset();
    ReadExtras(text);
    EXPECT_EQ(Settlements_Food(550010), 6);
    EXPECT_DOUBLE_EQ(Settlements_Mood(550010, id), 1.0);
    ReadExtras("end_extras\n"); // a save without the line: the old world's settlements are gone
    EXPECT_EQ(Settlements_Food(550010), 0);
    EXPECT_DOUBLE_EQ(Settlements_Mood(550010, id), 0.0);
}

TEST_F(SaveTest, SettlementFoodRoundTrip) { // (#3780)
    SettlementFood_Reset();
    FILE* in = UnitTest::ScratchFile();
    ASSERT_NE(in, nullptr);
    fputs(" 550013 7 12.5 4\n", in);
    rewind(in);
    ASSERT_TRUE(SettlementFood_LoadLine(in, "settlefood"));
    fclose(in);
    const std::string text = WriteExtras();
    EXPECT_NE(text.find("settlefood 550013 7 12.5 4"), std::string::npos);
    SettlementFood_Reset();
    ReadExtras(text);
    EXPECT_EQ(SettlementFood_Grain(550013), 7);
    EXPECT_EQ(SettlementFood_Seeds(550013), 4);
    ReadExtras("end_extras\n"); // a save without the line: the old world's pool is gone
    EXPECT_EQ(SettlementFood_Grain(550013), 0);
}

TEST_F(SaveTest, SettlerRoundTrip) { // (#5270)
    SettlerSched_Reset();
    Settlements_Reset();
    NetId_Reset();
    Scene& world = UnitTest::FieldOnlyScene();
    const uint64_t id = Settler_SpawnAt("New Terra", DVec3{ 60000.125, -2.5, 3.0625 }, true);
    Settlers()[0].heading = 1.25f;
    Settlements_Register(world, 550012, id);
    Settlements_Register(world, 550012, NetId_Make(NetKind::Settler, 999)); // no such settler
    Settlements_AddFood(world, 550012, 3);
    Settlers_Arrival() = { 1800.5, true };
    const std::string text = WriteExtras();
    SettlerSched_Reset();
    Settlements_Reset();
    NetId_Reset();
    EXPECT_FALSE(Settlers_Arrival().survivorPlaced);
    ReadExtras(text);
    ASSERT_EQ(Settlers().size(), 1u);
    const Settler& s = Settlers()[0];
    EXPECT_EQ(s.netId, id);
    EXPECT_EQ(s.body, "New Terra");
    EXPECT_TRUE(s.waiting);
    EXPECT_DOUBLE_EQ(s.pos.x, 60000.125);
    EXPECT_DOUBLE_EQ(s.pos.y, -2.5);
    EXPECT_DOUBLE_EQ(s.pos.z, 3.0625);
    EXPECT_FLOAT_EQ(s.heading, 1.25f);
    EXPECT_DOUBLE_EQ(Settlers_Arrival().nextTime, 1800.5);
    EXPECT_TRUE(Settlers_Arrival().survivorPlaced);
    EXPECT_DOUBLE_EQ(Settlements_Mood(550012, id), 1.0);
    EXPECT_DOUBLE_EQ(Settlements_Mood(550012, NetId_Make(NetKind::Settler, 999)), 0.0); // the orphan is dropped
    EXPECT_EQ(Settlements_Food(550012), 3);
    EXPECT_GT(NetId_Allocate(NetKind::Settler), id);
    // The settler line alone keeps later ids higher.
    NetId_Reset();
    ReadExtras("settler " + std::to_string(id) + " 0 1 2 3 0 terra\nsettler 5 0 1 2 3 0 terra\nsettler broken\nend_extras\n");
    ASSERT_EQ(Settlers().size(), 1u); // a wrong id kind and a short line add nothing
    EXPECT_GT(NetId_Allocate(NetKind::Settler), id);
    ReadExtras("end_extras\n"); // a save without settler lines loads empty
    EXPECT_TRUE(Settlers().empty());
    EXPECT_LT(Settlers_Arrival().nextTime, 0.0);
    Settlements_Reset();
}

TEST(TreePlants, HooksRoundTrip) { // (#4325) the hooks carry the plant lines
    UnitTest::EnsureItemDB();
    const std::string oldPath = WorldSavePath();
    SetWorldSavePath((UnitTest::ScratchDir() + "/plant_world.sav").c_str());
    GameSave_Register();
    Teams_Reset();
    auto body = std::make_unique<Planetoid>("plantunit", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 42u, 60000.0f);
    body->netId = NetId_Make(NetKind::Body, 3);
    TreePlants_Reset();
    gTreePlants.Add(body->netId, { 7, 2, 12.5 });
    const std::string p = UnitTest::ScratchDir() + "/plant_extras.txt";
    { FILE* f = fopen(p.c_str(), "w"); ASSERT_NE(f, nullptr); saveExtrasHook(f); fprintf(f, "end_extras\n"); fclose(f); }
    const std::string text = Slurp(p);
    EXPECT_NE(text.find("plant plantunit 7 2 12.5000"), std::string::npos);
    TreePlants_Reset();
    { FILE* f = fopen(p.c_str(), "r"); ASSERT_NE(f, nullptr); loadExtrasHook(f); fclose(f); }
    const PlantedTree* got = gTreePlants.Find(body->netId, 7);
    ASSERT_NE(got, nullptr);
    EXPECT_EQ(got->variant, 2);
    EXPECT_DOUBLE_EQ(got->plantedAt, 12.5);
    TreePlants_Reset();
    SetWorldSavePath(oldPath.c_str());
    Teams_Reset();
}
#endif
