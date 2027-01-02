#ifndef NETCLIENT_H
#define NETCLIENT_H

// A client's side of the connection lifecycle (#321): connect by IP, the handshake (Hello -> Welcome or Reject), a ping
// every second (round trip; the server's tick), and the ways it ends: a Reject, a Bye from the server (it closed, a
// kick, a timeout), our own Bye, or nothing heard for 10 s. Several clients can live in one process (tests); a real
// game has one. Only the network code paths use it: single player never creates one.
//
// When a host runs in the same process (Host_Listening: tests), the host's poll receives every message and hands a
// client's to it (Host_TakeLocalClientMessages); otherwise the client polls the transport itself.

#include "netproto.h"
#include "voxel.h" // TerrainEdit
#include "net.h"
#include "playerinput.h"
#include "skills.h"
#include "magicsight.h"
#include "potions.h"
#include "armour.h"
#include <algorithm>
#include <cstdint>
#include <deque>
#include <unordered_map>
#include <future>
#include <map>
#include <set>
#include <string>

class Scene;
#include "player.h"
#include "avatar.h"
#include <vector>
struct AssemblySlots; // composed.h
struct Part; // plots.h (the blueprint queue holds parts; its definition comes with the .cpp)

// Movement (#327): the client predicts its own player from its inputs (the same Player physics as the server) and
// keeps them; each authoritative state of its own player says which input the server applied last. Where the
// prediction then was more than kReconcileError off, the player is put back to the server's state and the inputs since
// replayed. Other players are drawn kInterpDelay behind the newest state, interpolated between the two around it.
constexpr double kReconcileError = 0.05;   // m
constexpr double kBigCorrection = 5.0;     // m: (#797) logged once per connection
constexpr double kInterpDelay = 0.1;       // s
constexpr double kExtrapolate = 0.25;     // s: how far another player is carried on past their newest state
// (#3701) Prediction-off fallback: this many corrections within the window and prediction stops for the hold time; the
// inputs are still sent, and the player follows the host's states, smoothed (all four GUESS).
constexpr int kFallbackCorrections = 8;
constexpr double kFallbackWindow = 2.0;   // s
constexpr double kFallbackHold = 5.0;     // s, then prediction is tried again
constexpr double kFollowTau = 0.1;        // s: the smoothing's time constant
struct NetPredicted { // fx..: the view sent with it; fly..: a creative flyer's state after the step, sent too (#1922)
    uint32_t tick = 0; PlayerInput in; DVec3 local{}; float fx = 0, fy = 0, fz = 1;
    bool fly = false; uint64_t flyBody = 0; DVec3 flyLocal{}; Vector3 flyVel{};
    bool aboard = false; // (#3701) a rider's seat pose after the step (the fly fields carry it)
    uint64_t body = 0;   // (#3701) the body `local` is relative to (its netId)
};

// (#2597, spec 5.2) The client's side of a cast: it predicts nothing. A press starts the wind-up bar and sends a CastRequest;
// the gate holds further requests back while a wind-up is shown and until the wait the server last named has passed, so a held
// key sends one request a cast, not one a frame. Pure (times in seconds from any clock), so a test drives it without a network.
constexpr double kCastGateTimeout = 3.0;      // GUESS: s after the shown wind-up's end with no answer: the gate opens again
constexpr int kCastPredictedWindupMs = 350;   // GUESS: the bar's length until WindupStarted corrects it (a wand's wind-up)
struct CastGate {
    uint32_t seq = 0;                 // the last request sent through the gate (0: none yet)
    bool winding = false;             // a wind-up is shown
    double windStart = 0.0, windEnd = 0.0;
    double readyAt = 0.0;             // no request before this
    int pendingSpentTenths = 0;       // spent by casts the server reported since the last MagicState: the HUD draws the pool less this
};
bool CastGate_MaySend(const CastGate& g, double now);
uint32_t CastGate_Sent(CastGate& g, double now, int predictedWindupMs = kCastPredictedWindupMs); // the request's seq
// A CastResult. Results of another request than the gate's last (a raw send, an old one) change only the pending spend.
void CastGate_Result(CastGate& g, const MsgCastResult& m, double now);
void CastGate_MagicState(CastGate& g);                              // the server's pool arrived: nothing is pending
bool CastGate_Winding(const CastGate& g, double now, float& fraction); // the bar: shown, and its fill 0..1

// (#339) Which pongs feed the client's world clock: those near the best round trip of the last kWindow, so a resent or stalled
// one is skipped (it makes the trip lopsided, NTP-style). (#2708) A link that got slower is followed again within kWindow pongs.
struct NetClockFilter {
    static constexpr int kWindow = 8;
    double rtt[kWindow] = {}; // ms
    int heard = 0;
    bool Use(double ms) {
        rtt[heard++ % kWindow] = ms;
        return ms <= *std::min_element(rtt, rtt + std::min(heard, kWindow)) * 1.25 + 5.0;
    }
};

// (#3699) A resync's hashes of the terrain regions we hold, by (body, region), made on a worker.
struct NetResyncHashes {
    std::map<std::pair<uint64_t, uint64_t>, uint64_t> mine;
    double ms = 0.0; // the worker's time
};

struct NetClient {
    enum class State { Idle, Connecting, AwaitingWelcome, Joined, Rejected, Closed };
    State state = State::Idle;
    uint32_t conn = 0;
    std::string name, password, build;   // build: "" = the game's own (kGameVersion's commit)
    std::string uuid;                    // (#346) the player's id ("" a test client: one made from the name, the same every run)
    uint32_t protocol = kNetProtocol;    // tests: a different one to be refused
    MsgWelcome welcome;                  // when Joined
    MsgShower shower;                    // the latest from the server
    MsgReject reject;                    // when Rejected
    NetBye bye = NetBye::Quit;           // when Closed: why
    double rttMs = -1.0;                 // the last ping's round trip
    uint32_t serverTick = 0;             // from the last pong
    int pongs = 0, clockPongs = 0;       // (#2708) pongs heard; those the clock filter used
    std::deque<MsgChat> chat;            // (#326) chat lines heard, oldest first (the game shows and pops them; at most 64 kept)
    std::deque<MsgVoiceChat> voice;      // (#3134) voice frames heard, oldest first (for playback to pop; at most 64 kept)
    int voiceMsgs = 0;                   // (#3134) voice frames heard
    uint32_t voiceSeq = 0;               // (#3134) the seq of the last voice frame sent
    double clockError = 0.0, worstClockError = 0.0; // #339: the server's world time (pong + half the round trip) minus ours, s
    NetClockFilter clockFilter;
    double started = 0.0, lastHeard = 0.0, lastPing = -1.0;
    uint32_t pingSeq = 0;
    // Movement (#327)
    uint32_t tick = 0;                           // this client's sim steps since joining (the input ticks)
    std::deque<NetPredicted> history;            // inputs not yet acknowledged, with where they left the player
    bool haveOwn = false; MsgPlayerState own;    // the newest state of our player, not yet reconciled
    int states = 0, corrections = 0;             // own states received; how many moved the player back
    bool aboardLast = false; // (#3701) the last step sent was a rider's pose: the next on-foot step carries the exit spot's pose
    uint32_t exitTick = 0;   // (#3701) that step's tick: the fallback ignores host states from before it (still the seat's)
    double followUntil = -1.0;    // (#3701) prediction is off until then (GetTime)
    int fallbacks = 0;            // ...and how often it was switched off
    double fixWindowStart = -1.0; int fixWindow = 0; // corrections since fixWindowStart
    // #769 snapshots: the newest received and the 32 before it (acked back in each MsgInputs), each player's last 32 states
    // received (bases for the deltas that follow), and counters.
    uint32_t snapNewest = 0, snapMask = 0;
    std::unordered_map<uint32_t, std::deque<std::pair<uint32_t, PlayerStateQ>>> snapHistory;
    int snapshots = 0, snapUndecodable = 0;
    int animalMsgs = 0;                          // (#334) animal snapshots heard
    std::unordered_map<uint64_t, uint8_t> animalFlags; // (#3622) the last MsgAnimals flags per netId heard: the elite bits and the wind-up bit (net/elite-tells reads them; recorded even when this process also hosts)
    int creatureFxMsgs = 0;                      // (#1343, #1364) creature shot and event messages heard
    int playerShotsHeard = 0;                    // (#1222) players' shots among them (kinds past the creature rows)
    int damageTaken = 0; float lastDamage = 0.0f; bool lastDamageBlocked = false; // (#334) hits on our player from the server
    float lastDamageDealt = 0.0f; uint8_t lastDamageType = 0, lastDamageExtraType = 0; float lastDamageExtraAmount = 0.0f; uint8_t lastDamageOutcome = 0; // (#3907) the server's roll of the last hit
    uint8_t lastDamageShot = 0; int missesHeard = 0; // (#3907) the shot that hit; creature strikes that missed us
    MsgVitals vitals; int vitalsMsgs = 0;        // (#337) our player's survival as the server last said
    MsgTeamState team; int teamMsgs = 0;      // (#604) our team as the server last said (members, health, an invite waiting)
    int gravesMsgs = 0, lastGraves = 0;          // (#804) Graves lists heard, and the size of the last
    int graveEntries = 0;                        // (#3700) graves in all those lists together (tests: what the host sent)
    int questBooks = 0, questTeam = 0;          // (#338) team quest books heard, and our team
    int teamStores = 0, teamStoreTeam = 0;      // (#1886) team progression stores heard, and the team of the last one
    std::string teamStoreText;                  // ...and its text
    int mapPinsSent = 0;                        // (#1886) map pins added or removed for the team (NetClient_SendMapPin)
    int machineViews = 0, machineStates = 0;    // (#332) machine views and working lists heard
    BeltClient belts;                           // (#1735) the near plots' belts, replayed from the server's (beltsync.h)
    MsgMachineView lastMachineView;             // (#2181) the last one, as sent (tests: a cache's lock charge from the host)
    MsgMachineStates lastMachineStates;  // (#3907) the last MachineStates as sent (tests: a plot's stalled and unpowered lists)
    int plantLists = 0, plantsRemoved = 0, farmLists = 0; // (#335) plant removals and farm field lists heard
    int claimLists = 0;                          // (#343) claims lists heard
    SkillState skills;                           // (#920) this player's skills as the server keeps them (main.cpp applies gJoin's)
    int skillStates = 0;                         // (#920) SkillState messages heard
    MagicPlayerState magic;                      // (#2400) this player's magic state as the server keeps it (main.cpp applies gJoin's)
    PotionState potions;                         // (#2400) and its potions
    int magicStates = 0;                         // (#2400) MagicState messages heard
    ArmourWorn worn; // (#3345) the server's worn set (mirror of the owner's)
    // (#2597) casts: the gate, the server's answers not yet shown (the HUD pops them for its toasts; at most 64 kept), counters
    CastGate cast;
    std::deque<MsgCastResult> castResults;
    MsgCastResult lastCastResult; MsgSpellFx lastSpellFx;
    std::deque<MsgTradeResult> trades; // (#4032) the host's answers to our trade commands, oldest first (at most 8 kept)
    std::deque<MsgBarterResult> barters; // (#3781) the host's answers to our barter clicks, oldest first (at most 8 kept)
    MsgBarterResult lastBarter;
    int caravanMsgs = 0; // (#3781) CaravanState messages heard
    MsgCaravanState lastCaravan; // (#3700) the last one, as sent
    int settlerMsgs = 0, recruitResults = 0; // (#5576) SettlerState and RecruitResult messages heard
    MsgSettlerState lastSettlers; MsgRecruitResult lastRecruit; // the last of each, as sent
    int rockTugMsgs = 0; MsgRockTugState lastRockTug;  // (#1279) the host's held rocks
    MsgTradeResult lastTrade; // (#4032) the latest trade answer
    int hitResults = 0; MsgHitResult lastHitResult; // (#3391) the host's answers to our hits on creatures
    MsgWallet wallet; int wallets = 0; // (#5643) our copper and the traders' purses as the host has them; messages heard
    int ritualResults = 0; MsgRitualResult lastRitual; // (#5443) the server's ritual answers heard, and the latest
    bool glyphPending = false; double glyphSentAt = 0.0; MsgRitualResult lastGlyph; // (#5443) one glyph cast in flight; its latest answer
    // (#3859) rift gates: what the server last said of each built end (RiftState, key body and end), and its answers to
    // RiftRequest (and others' repairs nearby), not yet shown (buildtool pops them; at most 8 kept)
    std::map<std::pair<uint64_t, uint8_t>, NetRiftEnd> riftEnds; int riftStates = 0;
    std::deque<MsgRiftResult> riftResults; MsgRiftResult lastRift; int riftResultMsgs = 0; uint32_t riftSeq = 0;
    int forgeStates = 0; MsgForgeState lastForge; // (#1613) the host's forge sessions heard (counted), and the latest
    int castsSent = 0, castResultMsgs = 0, spellFxMsgs = 0, trapFxMsgs = 0;
    int chargeFxMsgs = 0; MsgChargeFx lastChargeFx; // (#4235) ChargeFx heard (counted), and the latest
    MsgFocusSlot lastFocusSlot; // (#2597 tests) the last FocusSlot heard
    int spellLibraryMsgs = 0; std::string spellLibraryText; // (#2920) SpellLibrary heard, and the last one's text
    std::set<uint32_t> focusBooksHeard; // (#3050 tests) every book id a FocusSlot has named
    int focusSlotMsgs = 0; // (#2595) FocusSlot heard: a focus book's slot as the server keeps it (mirrored into FocusBooks)
    int treePlantMsgs = 0; // (#4325) TreePlants messages heard
    int tomePageMsgs = 0; uint32_t tomeVersion = 0; std::vector<std::string> tomePages; // (#2592) TomePages heard, and the team's set as the server last sent it (an older version is ignored)
    double worstError = 0.0, lastError = 0.0;    // m: the prediction against the server at the acknowledged input
    double respawnGraceUntil = -1.0;             // (#828) dead, or just respawned: the server moved us (not a miss); errors are not counted
    // (#797) One-shot diagnostic: the first correction over kBigCorrection is printed, with the acknowledged state before it.
    bool bigCorrectionLogged = false;
    uint32_t prevAckInput = 0, prevAckTick = 0; DVec3 prevAckHost{}, prevAckPredicted{};
    std::map<uint32_t, std::deque<MsgPlayerState>> others; // other sessions' recent states (newest last)
    std::map<uint32_t, double> viewTicks;        // per other player: the step of theirs drawn now (NetClient_Update)
    // Who is playing and what they hold (#750)
    std::map<uint32_t, std::string> roster;      // everyone online by session (us too), from the server's roster
    std::map<uint32_t, std::string> rosterPublicIds; // public id by session, from the server's roster (never the uuid)
    std::map<uint32_t, MsgLoadout> loadouts;     // the others' held item, headlamp, suit tier
    int rosters = 0;                             // rosters received
    MsgLoadout loadout; bool loadoutSent = false; // ours, as last sent (NetClient_SetLoadout sends a change)
    uint32_t suitColor = 0;                      // 0xRRGGBB picked when joining (#341; 0: the default suit), sent with the loadout
    int action = 0; float actionPhase = 0.0f;    // our hands now (the game sets them; sent with every input packet)
    // Terrain edits (#329)
    class Inventory* inventory = nullptr;        // follows the server's copy (InventoryDelta); the game's: the local one
    std::vector<MsgInventoryDelta> pendingInventory; // (#803) deltas heard before `inventory` was attached, applied then
    bool hasPendingLayout = false; // (#6929) a layout heard before `inventory` was attached, applied then
    MsgInvLayout pendingLayout;
    // (#5637) Pickup rules: the host sends what it has saved at the join; after that a change of ours goes to it.
    std::unordered_map<std::string, int> pickupSent; // the set both sides have
    bool pickupSynced = false, pickupPending = false; // heard from the host; heard before `inventory` was attached
    double pickupSentAt = -1e9;
    std::string layoutSent; double layoutSentAt = -1e9; // (#6929) the cell layout fingerprint last sent
    uint32_t editSeq = 0;                        // our requests so far
    int editsSeen = 0, editsOwn = 0, editsRefused = 0, inventoryDeltas = 0;
    int placesSeen = 0;                          // edits that placed ground (the soft brush)
    NetEditRefusal lastRefusal = NetEditRefusal::Count;
    uint32_t refusedWhy = 0;                     // a bit per NetEditRefusal seen
    uint64_t editOrder = 14695981039346656037ull; // a hash of every edit's (session, seq) in the order applied
    // Building (#330)
    uint32_t partSeq = 0;                        // our part requests so far
    std::vector<Part> bpQueue; uint64_t bpBody = 0; uint32_t bpPlot = 0; double bpNext = 0.0;
    int plotEdits = 0, plotEditsOwn = 0, partsRefused = 0;
    uint32_t partRefusedWhy = 0;                 // a bit per NetPartRefusal seen
    uint32_t lastNewPlot = 0;                    // the id of the last plot the server made for us
    bool keepPlotLog = false; std::vector<MsgPlotEdit> plotLog; // tests: every plot edit received, to replay elsewhere
    std::vector<MsgTerrainEdit> terrainLog;                     // tests (#5621): with keepPlotLog, every terrain edit received
    uint64_t groundBody = 0; std::vector<TerrainEdit> ground;   // (#5621) TerrainEdits received in a row, not yet applied (one fold)
    uint64_t plotOrder = 14695981039346656037ull; // a hash of every plot edit in the order applied
    // Join sync (#776): from the Welcome until SyncDone the world's edits stream in; live edits wait (applied after, in
    // order). Entries whose hash matches what we hold (a cached client save) are not fetched.
    bool syncing = false;
    bool resyncAsked = false, resyncing = false; // (#3699) /resync: asked, then comparing
    double resyncAskedAt = 0.0;                  // an unanswered ask is forgotten after 10 s
    bool resyncQuiet = false;                    // the running one is automatic: no chat line
    bool resyncWanted = false;                   // its SyncWant is sent: what it fetches is chosen
    bool resyncAgain = false;                    // /resync typed after that: a full one follows
    int resyncDiffered = 0;                      // regions the last resync found different (each in saves/desync_dump.txt)
    std::future<NetResyncHashes> resyncHashes;   // valid: a resync's compare waits for it
    // (body, region) -> (ours, the server's) when last refetched: the same pair again is a difference refetching does not
    // cure (an oil seep's basin, cut on this side only), which the automatic compare then leaves alone.
    std::map<std::pair<uint64_t, uint64_t>, std::pair<uint64_t, uint64_t>> resyncSeen;
    bool syncAssumeEmpty = false;                // tests: ask for everything, as a client with nothing cached
    // A joining game holds the sync's messages until its world is generated (they arrive with the Welcome, before the
    // bodies exist: installing then found no body); clear it when ready and they are handled, in order.
    bool syncHold = false;
    std::vector<NetMessage> syncHeld;
    uint32_t syncSnapshot = 0;
    int syncPages = 0, syncPagesGot = 0;
    std::vector<NetSyncEntry> syncIndex;
    std::vector<uint8_t> syncWanted;             // per entry: 1 asked for and not complete yet
    std::map<uint32_t, std::vector<uint8_t>> syncBuf;
    std::map<uint32_t, uint32_t> syncGot;        // bytes received per entry
    std::vector<NetMessage> syncQueue;           // live edits held during the sync
    class Scene* scene = nullptr;                // (#3839) the world the host's lifted contraption bodies are made in
    bool keepContraptionLog = false; std::vector<MsgContraption> contraptionLog; // tests
    int contraptionDropped = 0; // (#5967) Contraption messages dropped silently
    int syncEntriesWanted = 0, syncEntriesDone = 0, syncHashBad = 0, syncInstalled = 0, syncCleared = 0, syncQueued = 0;
    uint64_t syncBytes = 0, syncBytesWanted = 0;
    double syncStartedAt = 0.0, syncDoneAt = -1.0;
    // The erosion bake from the server (#998): NetClient_FetchBake asks; its pieces stream into a temp file, renamed to
    // bakePath once whole (and its header's hash checked). Failed: the server could not send it, or the link ended.
    enum class Bake { None, Fetching, Done, Failed };
    Bake bake = Bake::None;
    std::string bakePath, bakeTmp;
    FILE* bakeFile = nullptr;
    uint64_t bakeGot = 0, bakeTotal = 0;
};
constexpr double kSlowLoopSeconds = 5.0; // (#2720) a joined client's iteration over this gets one log line
bool SlowLoop_IsSlow(double totalSeconds);
// Prior iteration durations in seconds, so a slow-loop line can say how unusual it is.
struct SlowLoopStats {
    long long count = 0;
    double total = 0.0;
    double maxUnder = 0.0;
    void Add(double seconds) {
        ++count; total += seconds;
        if (!SlowLoop_IsSlow(seconds)) maxUnder = std::max(maxUnder, seconds);
    }
    double Average() const { return count ? total / (double)count : 0.0; }
};
std::string SlowLoop_Phase(NetClient::State state, NetClient::Bake bake, bool loading, bool inGame, bool paused = false);
std::string SlowLoop_Summary(const SlowLoopStats&);
double SlowLoop_LoadAvg1();
std::string SlowLoop_Line(const std::string& phase, double total, double net, double world, double drawCmd, double endDrawing, const SlowLoopStats& prior, double loadAvg);
// (#998) Ask the server for its erosion bake (the Welcome's bakeHash), into `path`; false if it has none to send.
bool NetClient_FetchBake(NetClient& c, const std::string& path);

// One sim step of the joined client's own player: send the input, predict with it (in its own frame), and reconcile
// with the newest authoritative state first. `self` is the predicted player (the local player in a game).
void NetClient_Step(NetClient& c, Scene& world, Player& self, const PlayerInput& in);
// (#3701) Aboard a craft (ship pilot seat, rocket cockpit): the craft moves the player, so no prediction here.
// Each step sends the seat pose (the fly pose fields, flagged aboard) so the host's copy rides with the craft, and
// the first on-foot NetClient_Step after one carries the exit spot's pose, so the host reconciles there.
void NetClient_AboardStep(NetClient& c, Scene& world, Player& self, const PlayerInput& in);
// Another session's player as drawn: body-local feet kInterpDelay behind the newest state (false: none known yet).
bool NetClient_OtherView(const NetClient& c, uint32_t session, uint64_t& body, DVec3& local);
// The same, the whole state: position, velocity and view interpolated; flags, posture and hands from the later state.
bool NetClient_OtherState(const NetClient& c, uint32_t session, MsgPlayerState& out);
// Every other player as an avatar to draw (#328/#750): interpolated, named from the roster, with their loadout.
void NetClient_FillAvatars(const NetClient& c, Scene& world, std::vector<AvatarState>& out);
// Our held item, headlamp and suit tier; sent (reliable) only when they change.
void NetClient_SetLoadout(NetClient& c, const std::string& held, bool headlamp, int suitTier);
// Ask the server for a dig or place stroke (#329; the terrain tool's gTerrainToolNetEdit while joined). Returns its
// seq (0: not joined). The edit comes back as a TerrainEdit with it, or an EditRefused.
uint32_t NetClient_RequestEdit(NetClient& c, NetEditKind kind, const class Planetoid& body, Vector3 hit, Vector3 centre, float radius, const std::string& item);
// Ask the server to place a part (#330; the build tool's gBuildToolNetEdit while joined) into `plot` (null: a new plot
// anchored at `anchor`, body-local), or to break `plot`'s part partIndex. Returns its seq (0: not sent). The change comes
// back as PlotEdits with it, or a PartRefused.
uint32_t NetClient_RequestPart(NetClient& c, const class Planetoid& body, const class Plot* plot, Vector3 anchor, const struct Part& part, bool remove, int partIndex, Vector3 facing = {}); // facing: a new plot's heading (#5128)
int NetClient_QueueBlueprintParts(NetClient& c, const class Planetoid& body, const class Plot& plot, const std::vector<Part>& parts, Int3 origin);
// (#1429 PR 3) Ask the server to form (the wrench) or unform a multiblock controller. Returns its seq (0: not sent). The verdict
// comes back as a PlotEdit (op Form) to everyone, or a chat line with the problem.
uint32_t NetClient_RequestTubeFilter(NetClient& c, const Planetoid& body, const Plot& plot, int runId, const std::vector<std::string>& filter); // (#1695)
uint32_t NetClient_RequestForm(NetClient& c, const class Planetoid& body, const class Plot& plot, int partIndex, bool formed);
// (#3405) a microblock edit request (boxes of bits, or a stamp name); 0 if not joined or empty
uint32_t NetClient_RequestMicro(NetClient& c, const class Planetoid& body, const class Plot& plot, const struct NetMicro& m);
// (#2054) Ask the server to lay a belt run (removeId 0) or take up belt removeId. Returns its seq (0: not sent). It comes
// back as a PlotEdit (BeltAdd / BeltRemove) to everyone, or a PartRefused (and a chat line when the run doesn't fit).
uint32_t NetClient_RequestBelt(NetClient& c, const class Planetoid& body, const class Plot& plot, const struct ConduitRun& run, int removeId);
// A BeltAdd or BeltRemove PlotEdit applied to a plot as a client applies it (the server's belt id kept). False: nothing changed.
bool NetClient_ApplyBeltEdit(class Plot& plot, const MsgPlotEdit& e);
TerrainEdit NetClient_ToEdit(const MsgTerrainEdit& t); // the edit a TerrainEdit message stands for
// (#5621) A plot made, or a structure's part whose ground comes as TerrainEdits (kPlotEditGroundSent): placed as sent.
// False: another kind of plot edit, left to the caller.
bool NetClient_ApplyBuilt(class Planetoid& body, const MsgPlotEdit& e);
// Join sync (#776): a body's plots as bytes (the save's text), and back onto a body (replacing its plots); the server
// sends the first, a client installs with the second.
std::vector<uint8_t> Plots_Blob(const class PlotSet& plots, uint64_t bodyNetId = 0); // bodyNetId: whose contraption lines (0: by plot id)
bool Plots_Install(class Planetoid& body, const std::vector<uint8_t>& blob);
// (#3839) The host's word about one drive's lifted body, on this world.
void NetClient_ApplyContraption(class Scene& world, const MsgContraption& m);
// The terrain's fingerprint (every body's region hashes, combined): equal on a server and a synced client.
uint64_t NetSync_TerrainFingerprint(class Scene& world);
// The same fold over sync entries (Region entries only, in entry order): the host's fingerprint of the snapshot it sent.
uint64_t NetSync_TerrainFingerprintOf(const std::vector<NetSyncEntry>& entries);
// The client's cache of the server's terrain edits, beside its client save (`save`: its path): loaded at a join when it
// is of the same world (seed, bodies fingerprint), saved when a sync is done. Return the regions loaded / written.
int NetClient_LoadCache(class Scene& world, const std::string& save, uint32_t seed, uint64_t fingerprint);
int NetClient_SaveCache(class Scene& world, const std::string& save, uint32_t seed, uint64_t fingerprint);
// Tests (#776): scatter `strokes` dig strokes (1.5-2.5 m) over 600 m around a planet's start, seeded: a world with many
// edits to sync. Returns the strokes applied (0: no planet).
int NetSync_ScatterStrokes(class Scene& world, int strokes, uint32_t seed);
// The game's client (null: not connected to a server). main.cpp draws its other players.
extern NetClient* gNetClient;
// (#3859) Asks the server to repair rift end `end` of the body with net id `body`, or to travel from it. False: not joined.
bool NetClient_SendRift(NetClient& c, NetRiftOp op, uint64_t body, uint8_t end);
// A player's state on the wire and back (#327; server and client use the same).
MsgPlayerState NetClient_ToMsg(const Player::NetState& n);
Player::NetState NetClient_FromMsg(const MsgPlayerState& s);

constexpr double kClientConnectTimeout = 10.0, kClientSilentTimeout = 10.0;

bool NetClient_Connect(NetClient& c, const char* address, const std::string& name, const std::string& password = "");
void NetClient_Update(NetClient& c);     // per frame: poll (unless a host here does), handle messages, ping, time out
void NetClient_Disconnect(NetClient& c); // a clean Bye(quit)
void NetClient_SendChat(NetClient& c, const std::string& text); // (#326) a chat line; "/command" lines go to ops' commands on the server
// (#2708) The --test-join start barrier: start the walk when no peer is wanted, when the peer is ready, or after the deadline.
bool TestJoin_ShouldStart(bool wantPeer, bool peerReady, double waitedSeconds, double deadlineSeconds);
// (#3699) Compare the terrain's region checksums with the server's and fetch the regions that differ ("/resync";
// NetClient_Update also does it every 10 minutes, without the chat line).
void NetClient_Resync(NetClient& c);
// (#3134) One Opus frame, unreliable; talk: kNetVoiceContinue, Start or End. Main thread only (the capture callback runs on
// the device's thread: queue there). false: not joined, or len outside 1..kNetVoiceOpusMax.
bool NetClient_SendVoice(NetClient& c, const uint8_t* opus, int len, uint8_t talk = kNetVoiceContinue);
bool NetClient_SessionBlocked(const NetClient& c, uint32_t session); // (#3134) blocked by public id via rosterPublicIds; no public id = not blocked
MsgMapPin NetClient_MakeMapPin(bool add, const std::string& body, Vector3 dir, const std::string& name); // (#3105) the message NetClient_SendMapPin sends, with the name cleaned by Nav_PinName
// (#1886) a map pin placed (add) or removed, for the team's shared pins; false when not joined (it stays a local waypoint)
bool NetClient_SendMapPin(NetClient& c, bool add, const std::string& body, Vector3 dir, const std::string& name);
// (#1886) a research queue change (op: ResearchQueueOp 1 add, 2 remove, 3 up); the host's next team store shows the result
bool NetClient_SendResearchQueue(NetClient& c, uint8_t op, const std::string& node);
// (#2920) keep (op 0) or remove (op 1) a spell in the personal library (scope 0) or the team spellbook (1). The server
// answers with SpellLibrary (personal), the team store (team) or a chat line (refused).
bool NetClient_SendSpellLibraryEdit(NetClient& c, int scope, int op, const std::string& name, const std::string& program);
bool NetClient_SendFocusEdit(NetClient& c, const std::string& item, uint32_t book, int slot, const std::string& program); // (#2595) inscribe a spell program ("" clears the slot): the server decides, FocusSlot answers
bool NetClient_SendTomeUnlock(NetClient& c, const std::string& page);
// (#2597) A press of the cast key: `slot` of the focus copy with `book` (0: a plain copy), aimed at creature `hint` (0 none).
// Sends a CastRequest when the gate allows it and starts the wind-up bar; returns the request's seq, 0 when nothing was sent
// (not joined, a bad slot, a wind-up shown, the server's wait not over).
uint32_t NetClient_Cast(NetClient& c, uint32_t book, int slot, uint64_t hint, int predictedWindupMs = kCastPredictedWindupMs);
// Tests: one CastRequest as given, below the gate (the server's Busy and NetGuard are reached this way).
bool NetClient_SendCastRaw(NetClient& c, const MsgCastRequest& m); // (#2592) write a tome page for the team: the server decides, TomePages answers
void NetClient_HitAnimal(NetClient& c, uint64_t netId, int flags = 0, const std::string& item = std::string(), const std::string& data = std::string()); // (#334) a swing at an animal: the server checks and applies it; flags (#1509): 1 heavy, 2 from behind
void NetClient_Fire(NetClient& c, const MsgFire& f); // (#1222) a throw or shot: the server makes it from what it keeps for us
void NetClient_UseAnimal(NetClient& c, uint64_t netId, int action); // (#334) 1 feed, 2 take its product (the server checks and applies)
void NetClient_UseItem(NetClient& c, const std::string& item);       // (#337) eat or use an item: the server applies it to its copy
void NetClient_Study(NetClient& c, const MsgStudy& m);               // (#5327) a finished study: the server checks and counts it
void NetClient_SpendItem(NetClient& c, const std::string& item);     // (#5327) a research-table spend: the server validates and pays
void NetClient_Ritual(NetClient& c, const std::string& id);           // (#5443) start a ritual: the server judges and runs it
// (#5443) Cast a drawn or picked glyph. False, nothing sent: not joined, or the last one is still unanswered (10 s).
bool NetClient_CastGlyph(NetClient& c, const MsgGlyphCast& m);
void NetClient_UseBed(NetClient& c, const std::string& body, uint32_t plot, const int cell[3]); // (#800) make that bed my spawn
void NetClient_Craft(NetClient& c, int index, const std::string& output, int count, bool useChests = false, bool recursive = false); // (#338) craft on the server
void NetClient_SkillSpend(NetClient& c, const std::string& perk);                   // (#920) a perk point, as the server checks it
void NetClient_Assemble(NetClient& c, const std::string& cls, const AssemblySlots& slots); // (#5589) assemble on the server
void NetClient_SkillSlot(NetClient& c, const std::string& perk, bool slot);         // (#3377) slot or unslot a keystone, as the server checks it
void NetClient_Barter(NetClient& c, uint32_t reqId, uint8_t side, const std::string& item, int64_t qty); // (#3781) a joined player's caravan barter click, to the host (side 0 buys, 1 sells)
void NetClient_Recruit(NetClient& c, uint64_t netId); // (#5576) ask a waiting survivor to join
void NetClient_Trade(NetClient& c, uint32_t reqId, uint8_t side, const std::string& item, int64_t qty, int64_t price); // (#4032) a joined player's accepted trade, to the host
void NetClient_GearBench(NetClient& c, int op, const std::string& item, const std::string& data, const std::string& affix, const std::string& item2 = "", const std::string& data2 = ""); // (#3353) salvage (op 1) or bench affix (op 2); the server answers with inventory deltas or a chat line
void NetClient_SendArmourOp(NetClient& c, uint8_t op, uint8_t slot, const std::string& item = "", const std::string& data = ""); // (#3345)
void NetClient_DropItems(NetClient& c, const std::string& item, int64_t centi, const std::string& data = {}); // (#865) a pile at the feet, made by the server; data (#1446): that one item
void NetClient_CreativeGive(NetClient& c, const std::string& item, int count);         // (#866) creative items ("" clears the inventory)
void NetClient_SetGem(NetClient& c, const std::string& item, const std::string& data, const std::string& gem); // (#1219)
void NetClient_MachineAction(NetClient& c, uint64_t bodyNetId, uint32_t plot, int part, int action, const std::string& item, int count, int slot, int which, const std::string& data = {}, int centi = 0); // (#332; #1446 data; #1324 centi)
void NetClient_ForgeAction(NetClient& c, uint64_t bodyNetId, uint32_t plot, int part, int op, int stroke = 0, int x = 0, int y = 0, int dx = 0, int dy = 0); // (#1613) a stroke (op 1), finish (2), Quick forge on / off (3, 4) or a strike (5) at an anvil
void NetClient_PlantAction(NetClient& c, int action, uint64_t bodyNetId, uint64_t plant, Vector3 ground, const std::string& seed); // (#335) 1 fell, 2 sow, 3 harvest (#1085: at the body-local ground)
const char* NetClient_StateName(NetClient::State s);
class Inventory;
// (#1446) An InventoryDelta applied to an inventory: plain items by amount, an item with data one at a time (by its record).
void ApplyInventoryDelta(Inventory& inv, const MsgInventoryDelta& d);

#endif
