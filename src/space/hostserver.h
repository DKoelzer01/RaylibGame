#ifndef HOSTSERVER_H
#define HOSTSERVER_H

// Dedicated-server start (#311, second slice): `--host <save> [--port N] [--seed N] [--autosave-minutes N]` loads the
// save, or when the file does not exist starts a new world (from --seed N, else a random seed that is printed) and saves
// it there; an existing save keeps its own seed. It runs headless (--headless: a hidden window for the GL context),
// autosaves every 30 minutes by default (--autosave-minutes, 0 = off; user 2026-11-15) and on shutdown, and listens.
// With ENABLE_GNS it accepts connections over GameNetworkingSockets; without it the world still runs, listening is
// reported as unavailable.
//
// The connection lifecycle (#321) speaks the binary protocol (netproto.h):
//   client -> Hello (protocol, build commit, name, password)
//   host   -> Welcome (session, the world description: seed, bodies, fingerprint; settings; the server tick) + Shower,
//             or Reject (protocol, build, password, full, name already playing, garbled) and closes
//   client -> Ping every second; host -> Pong (round trip, the server tick). Nothing heard for 15 s: Bye(timed out)
//             (#1033: 120 s while a joined client is still loading, before its first input; Host_SilenceLimit).
//   either -> Bye (quit; the server closed). A player who comes back under the same name gets the same session.
// Players (#327): each session has a server-side Player stepped from its client's inputs (one a sim step) and sent to
// everyone as PlayerState at 30 Hz (unreliable); the owner reconciles its prediction, the others interpolate.

#include "dvec3.h"
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <functional>
#include <string>
#include <vector>

class Scene;
class Planetoid;
class Plot;
struct PartEdit;
struct Int3;
struct ConduitRun;
struct TerrainEdit;
struct Part;
struct NetMessage;

constexpr uint16_t kDefaultHostPort = 27015;
constexpr double kDefaultAutosaveMinutes = 30.0;

bool Host_Start(uint16_t port, std::string& status); // gNetRole = Host; false (with why) when not listening
void Host_SetAutosaveMinutes(double minutes);         // 0 = off
void Host_SetPassword(const std::string& password);   // "" none (--host-password)
void Host_SetMaxPlayers(int n);                       // default 8 (--max-players)
// (#2820) --pvp: with it on, a player's spell damage reaches players of other teams (never a teammate, never a player a claim
// protects: spellworld.h SpellWorld_Hostile). Off by default. The Welcome tells clients (settings.pvp).
void Host_SetPvp(bool on);
bool Host_Pvp();
enum class DeathDrops : uint8_t;
void Host_SetDeathDrops(DeathDrops d);                // (#804) --death-drops difficulty|keep|grave (default difficulty)
int Host_GravesMade();
int Host_DropsMade();                                 // (#865) drops made for joined players
int Host_CreativeGives();                             // (#866) creative gives done for joined players
int Host_CreativeRefused();                           // (#866) refused: not creative
int Host_LoadoutsRefused();                           // (#1868) loadouts relayed as bare hands: the item wasn't in the player's inventory
std::string Host_HeldItem(uint32_t session);          // (#1868) the item the server lets a session use ("" bare hands)
// (#2590) A joined player's typed hit on a creature, by any means (swing, shot, spell: #1221, #1222, #2578): through
// Animals_HitNetEvent, and when it falls the kill is credited to that session (its team's count, the drops into its
// inventory and to its client). True if it fell; dealtOut: the damage done.
struct DamageEvent;
// (#3421) A ruin cache's other players: everyone alive within kCacheShareRadius of `at` (body-local) but the opener (0 =
// the host's own player), with their combat level, for Cache_Open; then their copies delivered (a full bag: at their feet).
struct CacheGear;
std::vector<CacheGear> Host_CacheNearby(const Planetoid& body, Vector3 at, uint32_t opener);
void Host_CacheDeliver(const std::vector<CacheGear>& shares);
bool Host_HitCreature(uint32_t session, uint64_t netId, const DamageEvent& e, float* dealtOut = nullptr, uint8_t source = 2); // source: kNetHit* (#3391), 2 a spell
// (#3675) A joined player's spell on a creature: Host_HitCreature, and the Arcane XP goes to their SkillState.
void Host_SpellHitCreature(uint32_t session, uint64_t netId, const DamageEvent& e);
// (#3433) A joined player's shot on creature `creature` (an Animals_ index) by the launcher `launcher` (base damage `shotDamage`):
// the hit, their shot perks and the XP events of the hit.
void Host_RemoteShotHit(uint32_t session, int creature, const DamageEvent& e, const std::string& launcher, float shotDamage);
// (#2596) A joined player as the spell host needs it (spellworld.cpp). The pointers are into the server's copy of the player
// and stay valid until the session list changes. held: Host_HeldItem; heldData: the record of the held copy when one copy of
// that item in the inventory carries a record (an inscribed focus, a composed tool), else "". feet: body-local on `body`.
struct MagicPlayerState;
struct SurvivalState;
class Inventory;
class Player;
struct HostSpellCaster {
    MagicPlayerState* magic = nullptr;
    SurvivalState* survival = nullptr;
    Inventory* inventory = nullptr;
    Player* player = nullptr;
    int team = 0;
    uint32_t conn = 0;
    std::string held, heldData;
    uint64_t body = 0;               // the NetId of the body it stands on (0: none)
    Vector3 feet{};
    double scale = 1.0;              // that body's scale
    Vector3 forwardLocal{ 0, 0, 1 }; // its view direction, body-local (from its last input)
};
bool Host_SpellCaster(uint32_t session, HostSpellCaster& out);   // false: no such player
// (#2596) May this session's spell touch that creature? The checks of a swing (OnAnimalHit) without its cooldown: the creature
// exists, is on the player's body, came within reachM of `fromLocal` (body-local) in the last kHitRewind seconds (x the body's
// scale), and no claim blocks it. atLocal: the creature's place now.
bool Host_SpellTouch(uint32_t session, uint64_t netId, Vector3 fromLocal, float reachM, Vector3& atLocal);
// (#2808) The claim half of that check, for a spell that reaches a place without a touch (a burst): does a claim at `local`
// (body-local on the body of that NetId) keep this session's spell out? False: no such body, no claim there, or theirs to use.
bool Host_SpellClaimBlocks(uint32_t session, uint64_t body, Vector3 local);
// (#2596, spec 6.3) Does a remote holding these action bits block? The Secondary bit, unless the held item is a focus (it casts).
bool Host_BlocksWith(uint64_t heldBits, const std::string& heldItem);
// (#2597, spec 5.1) A spell's effect (its particles, a light) to the joined players on its body within 150 m of it, and to the
// caster (a session id; kSpellLocalCaster and up: the host's own player, who needs no message). Nothing when nobody is joined.
struct MsgSpellFx;
void Host_SpellFx(uint64_t caster, const MsgSpellFx& m);
void Host_CaveGasBlast(uint64_t body, uint32_t pocketId, const Vector3& centre, float radius); // (#3907) a methane blast to the joined players on that body within 150 m
void Host_ChargeFx(uint64_t body, uint8_t kind, const Vector3& centre, float radius, uint16_t fuseTenths); // (#4235) a charge's event to the joined players on that body within 150 m
int Host_CastRequests();     // (#2597 tests) CastRequests that reached the spell host (past NetGuard)
int Host_CastsRefused();     // (#2597 tests) of those, refused at the request (Busy, an empty slot...)
int Host_CastResultsSent();  // (#2597 tests) CastResult messages sent
int Host_SpellFxSent();      // (#2597 tests) SpellFx messages sent
int Host_FiresMade();                                 // (#1222 tests) joined players' throws and shots made
int Host_FiresRefused();                              // (#1222 tests) and refused (reach, cooldown, stamina, no weapon or ammo)
std::string Host_FireRefusal();                       // (#1222 tests) the last refusal's reason
int Host_ConnectionsRefused();                        // (#1868) connections refused at admission (per-address or pending cap)
int Host_SilentDropped();                             // (#1868) connections closed for never saying Hello
// (#5576) A line about the settlement on `body` (arrivals, leavers, food) to the joined players it concerns: the online
// members of the team whose claim holds the settlers' base plot, else every joined player (plots have no owner of their own).
void Host_SettlementSay(const Planetoid& body, const std::string& text); // nothing when not hosting
void Host_Update(Scene& world);                       // per frame: autosave, poll, the handshake, pings, timeouts
void LeyGrid_Scan(Scene& world);                      // solo scan: report ley anchor counts to the factory, change-only
bool Host_SaveOnShutdown(Scene& world);               // before the scene goes away
void Host_Stop();                                     // tells every client the server closed
bool Host_Listening();
void Host_BroadcastTubeFilter(const Planetoid& body, const Plot& plot, int runId, const std::vector<std::string>& filter); // (#1695) a host's own player set it
void Host_BroadcastBelt(const Planetoid& body, const Plot& plot, const ConduitRun& run, bool removed); // (#5877) a host's own player laid or took up a belt or tube
int Host_Joins();                                     // joins accepted so far
int Host_Autosaves();                                 // autosaves written so far
int Host_OnlinePlayers();                             // sessions connected now
int Host_Connections();                               // (#2691) connections, joined or still in the handshake

// (#2691) An empty dedicated server pauses its world: no connection for idleAfter seconds stops the sim steps; the first
// connection (before its Hello, so the Welcome carries the caught-up clock) ends the pause, and the world clock and the
// factory then jump by the paused time (a persistent world keeps real time; far factory plots catch up by rates).
struct ServerIdle {
    double idleAfter = 60.0; // s (GUESS, #2479; server.cfg idle_pause_seconds); 0: never pause
    double emptySince = -1.0, pausedAt = -1.0;
    bool Paused() const { return pausedAt >= 0.0; }
    // Each frame: the connections now and the wall clock (s). Returns the seconds the pause lasted on the frame it ends, else 0.
    double Update(int connections, double now) {
        if (connections > 0) {
            emptySince = -1.0;
            if (!Paused()) return 0.0;
            const double paused = now - pausedAt;
            pausedAt = -1.0;
            return paused > 0.0 ? paused : 0.0;
        }
        if (emptySince < 0.0) emptySince = now;
        if (!Paused() && idleAfter > 0.0 && now - emptySince >= idleAfter) pausedAt = now;
        return 0.0;
    }
};
// (#2734) A dedicated server's frame costs for `status`, the warning when the sim drops time, and the perf line each
// autosave prints. raylib's GetFPS() averaged only between calls (a first call printed 30 / one frame's time: "281 FPS"
// was one 106.8 ms frame), and a server that dropped 10.6% of its sim time for a day logged nothing (#2691).
struct ServerPerf {
    static constexpr double kWindow = 60.0;     // s of frames the percentiles cover
    static constexpr double kWarnAfter = 5.0;   // s of dropping in a row before the warning
    static constexpr double kRunGap = 1.0;      // s without a drop that end a run
    struct Frame { double t; float workMs; int steps; };
    std::deque<Frame> frames;                   // the last kWindow seconds
    double droppedTotal = 0.0;                  // sim s dropped since start (frames over the 0.1 s clamp)
    double runStart = -1.0, runLastDrop = -1.0, runDropped = 0.0; // the current drop run (wall s, sim s)
    bool runWarned = false;
    double lastRunSeconds = 0.0, lastRunDropped = 0.0; // the run a Recovered ended (wall s, sim s)
    enum Event { None, Warn, Recovered };
    // Each unpaused frame: the wall clock (s), the frame's work (ms, before the frame-rate wait), the sim steps it ran
    // and the sim seconds it dropped. Returns Warn once a run of drops has lasted kWarnAfter, Recovered when a warned
    // run ends (no drop for kRunGap s).
    Event Update(double now, float workMs, int steps, double dropped) {
        frames.push_back({ now, workMs, steps });
        while (!frames.empty() && frames.front().t < now - kWindow) frames.pop_front();
        Event e = None;
        if (runStart >= 0.0 && dropped <= 0.0 && now - runLastDrop > kRunGap) {
            if (runWarned) { e = Recovered; lastRunSeconds = runLastDrop - runStart; lastRunDropped = runDropped; }
            runStart = -1.0; runWarned = false;
        }
        if (dropped > 0.0) {
            droppedTotal += dropped;
            if (runStart < 0.0) { runStart = now; runDropped = 0.0; }
            runLastDrop = now; runDropped += dropped;
            if (!runWarned && now - runStart >= kWarnAfter) { runWarned = true; e = Warn; }
        }
        return e;
    }
    float WorkPercentile(double p) const { // ms over the window; 0 with no frames
        if (frames.empty()) return 0.0f;
        std::vector<float> w; w.reserve(frames.size());
        for (const Frame& f : frames) w.push_back(f.workMs);
        const size_t i = std::min(w.size() - 1, (size_t)(p * (double)(w.size() - 1) + 0.5));
        std::nth_element(w.begin(), w.begin() + (std::ptrdiff_t)i, w.end());
        return w[i];
    }
    double StepsPerFrame() const {
        if (frames.empty()) return 0.0;
        long long s = 0; for (const Frame& f : frames) s += f.steps;
        return (double)s / (double)frames.size();
    }
    double FramesPerSecond() const { // frames in the window over the time it spans
        if (frames.size() < 2) return 0.0;
        const double span = frames.back().t - frames.front().t;
        return span > 0.0 ? (double)(frames.size() - 1) / span : 0.0;
    }
};
// Tests (#327): a session's player as the server simulates it (body NetId, body-local feet); false: no such player.
bool Host_PlayerLocal(Scene& world, uint32_t session, uint64_t& body, DVec3& local);
bool Host_TeleportPlayer(Scene& world, uint32_t session, uint64_t body, const DVec3& local, bool hover); // (#1171) an op's /tp
// Tests (#329): terrain edits applied for players so far; a player's inventory as the server keeps it.
int Host_EditsApplied();
double Host_InventoryAmount(uint32_t session, const std::string& item);
// Building (#330): parts placed or removed for players so far (tests); give a player items (the admin "give", tests):
// into the server's copy of their inventory, and the delta to them. False: no such player or item.
int Host_PartsApplied();
void Host_BroadcastTerrainEdit(const Planetoid& body, const TerrainEdit& edit); // (#2789) the server's own edit (a conjured field, a structure's ground), applied here already: to every client
// (#5621) World structures built while hosting. The ground goes to the clients as the server's TerrainEdits, so the host
// first rounds its own edits as the wire carries them (both sides then fold the same numbers). A built part is marked
// kPlotEditGroundSent (netproto.h).
void Host_WireTerrainEdits(std::vector<TerrainEdit>& edits); // not hosting: left as they are
void Host_BroadcastTerrainEdits(const Planetoid& body, const std::vector<TerrainEdit>& edits);
void Host_BroadcastBuiltPart(const Planetoid& body, const Plot& plot, const Part& part, bool newPlot); // newPlot: its NewPlot first
void Host_BroadcastPartEdits(const Planetoid& body, const Plot& plot, const std::vector<PartEdit>& edits); // (#1684) a host's own dungeon edit (vault unlock, lever): sent to every client
void Host_BroadcastMicroCleared(const Planetoid& body, const Plot& plot, const std::vector<Int3>& cells); // (#4326) cells whose microblocks the host took out of this plot
void Host_AnnounceRiftRepaired(const Planetoid& body, int end, const DVec3& at); // (#3859) joined players within 150 m of `at` (body-local) see and hear it
void Host_BroadcastForm(const Planetoid& body, const Plot& plot, int part, bool formed); // (#1429 PR 3) a host's own wrench or break: a controller formed or unformed, sent to every client
bool Host_Give(uint32_t session, const std::string& item, int count);
bool Host_SetCreative(const std::string& name, bool on); // (#823) /gamemode: an online player's game mode (false: not online)
// Tests (#346): how many of an item the server holds for a session (-1: no such player in the world); forget every
// player as a restart would (only with nobody online; their records stay on disk).
int Host_ItemCount(uint32_t session, const std::string& item);
std::string Host_SessionUuid(uint32_t session); // (#1086) the player's id (from their Hello), for roles by identity; "" unknown
double Host_SilenceLimit(bool joined, bool inGame); // (#1033) seconds of silence before a connection counts as gone
bool Host_TestSkillXp(uint32_t session, const std::string& skill, double xp); // (#920 tests)
bool Host_TestRespawn(Scene& world, uint32_t session); // (#5538 tests) a remote player respawns, as after a death
bool Host_TestLook(uint32_t session, Vector3 forwardLocal); // (#2767 tests) a remote player's view direction, body-local (a scenario's client sends no input)
void Host_TestSetPing(int ms);                                                   // (#3685 tests) every remote's ping for the parry hold; -1: measured
bool Host_TestParryPress(uint32_t session);                                      // (#3685 tests) a remote player's parry tap, now
bool Host_TestKill(uint32_t session);                                           // (tests) a remote player dies, as its survival step marks it; false: no such player or dead
bool Host_TestSetFood(uint32_t session, float food);                        // (#920 tests)
float Host_TestLanding(uint32_t session, float impactSpeed);                    // (tests) a remote player's touchdown as the host applies it, from full health: health lost; -1: no such player
float Host_TestFoodDrain(class Scene& world, uint32_t session, float temperature); // (tests) food a remote player loses in 1 s of the host's survival steps, from 50 food at this felt temperature; -1: no such player
bool Host_TestMagic(uint32_t session, float pool, int studiedTimes);           // (#2400 tests) sight, a full pool of that size and a study of "node:storm", sent at once
std::string Host_TestMagicText(uint32_t session);                              // (#2400 tests) the magic text the server would save and send
int Host_MagicStatesSent();                                                    // (#2400 tests) MagicState messages sent
bool Host_TestAspect(uint32_t session, const std::string& aspect, float amount); // (#2592 tests) a player's server-side aspects
float Host_TestRemoteShadeDistance(uint32_t session); // (#6995 tests) shade's m from its remote, -1: none/no remote
int Host_TomePagesSent();                                                      // (#2592 tests) TomePages messages sent
int Host_TomeUnlocks();                                                        // (#2592 tests) TomeUnlock requests applied
int Host_TomeUnlocksRefused();                                                 // (#2592 tests) TomeUnlock requests refused
int Host_FocusEdits();                                                         // (#2595 tests) FocusEdit requests applied
int Host_FocusEditsRefused();                                                  // (#2595 tests) FocusEdit requests refused
int Host_FocusSlotsSent();                                                     // (#2595 tests) FocusSlot messages sent
int Host_SpellLibraryEdits();                                                  // (#2920 tests) SpellLibraryEdit requests applied
int Host_SpellLibraryRefused();                                                // (#2920 tests) and refused
bool Host_TestPerk(uint32_t session, const std::string& perk, int rank);       // (#1043 tests) a perk at a rank, sent at once
bool Host_TestTeamUp(uint32_t a, uint32_t b);                                  // (#920 tests) b joins a's team
int Host_ForgeRefused();                                                       // (#1613 tests)
double Host_TestXpOf(uint32_t session, const std::string& skill);              // (#1613 tests) a remote's XP in a skill; -1: no such player
int Host_TeamXpGiven();                                                        // (#920 tests) team XP shares handed out
int Host_SkillSpends();                                                        // (#920 tests) allowed
int Host_SkillSpendsRefused();                                                 // (#920 tests) refused
int Host_SkillSlots();                                                         // (#3377 tests) allowed
int Host_SkillSlotsRefused();                                                  // (#3377 tests) refused
int Host_GearBenchActs();                                                      // (#3353 tests) bench actions allowed
int Host_GearBenchRefused();                                                   // (#3353 tests) refused
int Host_ArmourOps();        // (#3345 tests) armour ops allowed
int Host_ArmourOpsRefused(); // (#3345 tests) refused
double Host_TestSkillStat(uint32_t session, const std::string& stat);           // (#3377 tests) a stat's multiplier from the remote's skills; -1: no such player
std::string Host_TestSlotted(uint32_t session);                                // (#3377 tests) its "keystone_slot" save lines
bool Host_TestStationBeside(class Scene& world, uint32_t session);             // (#3377 tests) a campfire part at that remote player's feet
bool Host_TestGive(uint32_t session, const std::string& item, int count); // (tests) into a remote player's inventory; count < 0 takes
bool Host_TestGiveInstance(uint32_t session, const std::string& item, const std::string& data); // (#1219 tests) one item with its record (journalled)
bool Host_HasInstance(uint32_t session, const std::string& item, const std::string& data);      // (#1219 tests) that copy is in its inventory
int Host_InstanceCount(uint32_t session, const std::string& item); // (#3352 tests) how many copies with a record of `item` the session's inventory holds (-1: no such session)
double Host_PlayersApart(class Scene& world, uint32_t a, uint32_t b);          // (#865 tests) metres between two remote players
bool Host_TestPutPlayerAt(class Scene& world, uint32_t who, uint32_t at); // (#865 tests) one remote player onto another's spot
bool Host_ForgetPlayers();
// Join sync (#776, tests): syncs finished so far; bytes sent by them.
int Host_SyncsDone();
uint64_t Host_SyncBytesSent();
// The dedicated server's console and admin (#326, #345): who is (or was) here; kick by name (Bye kicked, with the reason as a chat
// line first); a chat line from the server (fromSession 0) or a player, to everyone (toSession 0) or one session; the message of
// the day (in the Welcome); a join check (bans, whitelist: false refuses with NetReject::Banned and why); a handler for
// players' chat (else it goes to everyone); joins, leaves and refusals for the audit log.
struct HostPlayer { uint32_t session = 0; std::string name; bool online = false; std::string address; std::string uuid; }; // (#1868 uuid)
std::vector<HostPlayer> Host_ListPlayers();
bool Host_Kick(const std::string& name, const std::string& reason);
void Host_Say(const std::string& text, uint32_t fromSession = 0, uint32_t toSession = 0);
void Host_SetMotd(const std::string& text);
void Host_SetJoinCheck(std::function<bool(const std::string& name, const std::string& address, const std::string& uuid, std::string& why)> check); // (#1868: uuid)
void Host_SetChatHandler(std::function<void(uint32_t session, const std::string& name, const std::string& text)> handler);
void Host_SetEventHook(std::function<void(const char* what, uint32_t session, const std::string& detail)> hook);
// Tests (#349): messages the server's guard dropped (oversized, unexpected, malformed, over-rate, impossible), connections kicked.
int Host_GuardDropped();
int Host_GuardKicks();
// Tests: client connections opened in the same process; their messages are handed to the client, not to the host.
void Host_SetLocalClient(uint32_t conn);
std::vector<NetMessage> Host_TakeLocalClientMessages(uint32_t conn);

#endif
