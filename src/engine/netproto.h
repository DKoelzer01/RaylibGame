#ifndef NETPROTO_H
#define NETPROTO_H
// The multiplayer wire protocol (#320, phase 2 of #303; decisions in docs/multiplayer.md and the ADR #309).
//
// Every message is one GameNetworkingSockets message: a byte with its id (NetMsg), then its fields, written by
// NetWriter and read back by NetReader. Integers are little-endian or LEB128 varints (zigzag for signed); positions
// are body-local doubles relative to a body's NetId (ADR: never render or world space), quantised to 1 mm; angles and
// unit vectors are quantised to 16 bits. NetReader never reads past the end: a short or garbled message sets ok to
// false and every later read returns 0, so a bad packet is dropped, never a crash (fuzz-checked by --test-netproto).
//
// kNetProtocol changes whenever any message's layout does; the handshake (Hello) refuses a mismatch with a clear reason.

#include "dvec3.h"
#include "factory.h" // MachineView (#332)
#include <array>
#include <cstdint>
#include <string>
#include <utility>
#include <functional>
#include <vector>

// (#5619) kNetProtocol is generated, not numbered by hand: cmake/net_protocol.cmake writes it from the file names in
// src/engine/protocol/ (one file per wire change) as ((164 + files) << 20) | a 20-bit hash of the names, so two branches
// that changed the wire differently never share a value. Each file's text says what that change was.
#include "net_protocol_gen.h"

// "166 (1a2b3)": the count (later is newer) and the hash. A value from before #5619 is a plain number: "157".
std::string NetProtocolText(uint32_t v);
// The refusal a player reads: both values and which side is older, or "different build" when the counts are equal.
std::string NetProtocolRefusalText(uint32_t server, uint32_t client);
enum class NetMsg : uint8_t {
    Hello = 1,     // client -> server: protocol, build, player name, password
    Welcome,       // server -> client: the session, the world to regenerate (JoinInfo), server settings
    Reject,        // server -> client: why not (then the connection closes)
    Bye,           // either way: a clean disconnect, with the reason
    Ping,          // client -> server: sequence and the client's time (keepalive, round trip)
    Pong,          // server -> client: the ping echoed, with the server's sim tick
    Input,         // client -> server: one sim step's PlayerInput (#327)
    PlayerState,   // server -> client: a player's authoritative state at a tick (#327)
    TerrainEdit,   // either way: a terrain edit (carve/fill, sphere/box) on a body (#320's first mapped command)
    Shower,        // server -> client: the meteor shower now (#316; was #311's "S" text line)
    Roster,        // server -> client: who is playing (session, name), sent on every join and leave (#750)
    Loadout,       // either way: a player's held item, headlamp, suit tier, sent when it changes (#750; to clients with the session)
    EditRequest,   // client -> server: dig or place at an aimed point (#329); the server validates, applies, pays
    EditRefused,   // server -> client: that request was refused (why)
    InventoryDelta, // server -> client: an item added to or taken from that player's inventory (the server's is the truth)
    Chat,          // either way (#326): a chat line; from the server (session 0: "say", replies to ops' commands) or a player
    PartRequest,   // client -> server: place a part (into a plot, or a new one) or break one (#330)
    PartRefused,   // server -> client: that request was refused (why)
    PlotEdit,      // server -> client: a plot made, a part placed or removed, in the server's order (#330)
    SyncIndex,     // server -> client: the join snapshot's entries (regions, plots) with hashes, in pages (#776)
    SyncWant,      // client -> server: which of them it needs
    SyncData,      // server -> client: a piece of an entry
    SyncDone,      // server -> client: all wanted entries sent; queued live edits apply now
    PlayerSnapshot = 24, // server -> client (#769): the player states of one snapshot in one message, each delta-coded against one
                   // the client acknowledged (20-23 are #776's)
    Animals = 25,  // server -> client (#334): the animals near the client (state, health), and the ones gone from its view
    AnimalHit = 26, // client -> server (#334): a swing at an animal, or feed / take its product (the server checks reach and cooldown)
    Damage = 27,   // server -> client (#334): a hit on the client's player (an animal's bite): the hit's effect (the health is in Vitals)
    Vitals = 28,   // server -> client (#337): its player's survival numbers (health, food, oxygen, power, temperature, dead), 5 a second
    UseItem = 29,  // client -> server (#337): eat or use an item (oxygen canister, power cell) from its inventory as the server keeps it
    BedUse = 30,   // client -> server (#800): make the bed at (body, plot, cell) this player's spawn
    Graves = 31,   // server -> client (#804): the world's graves (who, where, which stone), resent when they change
    QuestBook = 32, // server -> client (#338): the player's team's quest book (its save lines), when it changes and on join
    CraftRequest = 33, // client -> server (#338): craft a recipe (count times) from its inventory as the server keeps it
    MachineAction = 34, // client -> server (#332): insert, extract, take a slot, fuel; watch / unwatch a machine's screen
    MachineView = 35,   // server -> client (#332): the full view of a machine it watches, a few times a second
    MachineStates = 36, // server -> client (#332): which machines of a plot work now (animations, smoke), when it changes
    TeamState = 37,     // server -> client (#604): the player's team (name, members online with their health) and an invite waiting
    PlantAction = 38,   // client -> server (#335): fell a plant (tree, bush, loose stone), plant or harvest a farmland part, plant a sapling
    Plants = 39,        // server -> client (#335): plants removed (id, world time: regrowth runs on the shared clock), at the join and as they go
    FarmFields = 40,    // server -> client (#335): the crops on farmland near the client (crop, growth), when they change
    Claims = 41,        // server -> client (#343): the land claims (team, colour, where, how far; ours / allowed), when they change
    DropItems = 42,     // client -> server (#865): drop some of an item at the feet (the server makes the pile; 41 is #343's Claims)
    CreativeGive = 43,  // client -> server (#866): creative items into the inventory the server keeps ("" clears it)
    SkillState = 44,    // server -> client (#920): the player's skills (XP and perks) as the save's lines, when they change
    SkillSpend = 45,    // client -> server (#920): spend a point on a perk (the server checks it and answers with SkillState)
    CreatureFx = 46,    // server -> client (#1343, #1364): creature projectiles launched and ended, and creature events (calls, telegraphs,
                        // hurt, death) near the client, for its own flights and sounds
    SetGem = 47,        // client -> server (#1219): set a gem from the inventory in a free socket of one composed copy (item + record)
    TeamStore = 48,     // server -> client (#1886): the player's team's progression store (research, explored map, blueprint
                        // library) as TeamStore_Text, on join, on a team change and when it changes (47 is the ladder's SetGem)
    MapPin = 49,        // client -> server (#1886): a pin placed on (or removed from) the map, for the player's team's shared pins
    ResearchQueue = 50, // client -> server (#1886): a change to the team's research queue (add, remove, up), from the research tab
    BeltSnapshot = 51,  // server -> client (#1735): one near plot's belts (lines, ends, items) at a belt step, to replay from
    BeltSteps = 52,     // server -> client (#1735): the next belt steps of a plot (wakes, loads, takes) and the checksum after them
    BeltResync = 53,    // client -> server (#1735): its replica of a plot's belts drifted: send a snapshot
    BakeWant = 54,      // client -> server (#998): send me your erosion bake (the Welcome's hash; 51-53 are the ladder's belt messages)
    BakeData = 55,      // server -> client (#998): a piece of the erosion bake file (total 0: the server can't send it)
    MagicState = 56,    // server -> client (#2400): the player's magic state (magic_ and potion lines of its record), when it changes
    Fire = 57,          // client -> server (#1222): a throw or shot with the held ranged weapon (the server checks it, pays the
                        // ammo from the inventory it keeps, flies the shot and judges its hits)
    TomeUnlock = 58,    // client -> server (#2592): write a tome page for the team (the server checks the cost and prerequisites)
    TomePages = 59,     // server -> client (#2592): the team's whole set of written tome pages and its version (62-63 are held for the spell grammar's later PRs)
    FocusEdit = 60,     // client -> server (#2595): inscribe a spell program into a slot of a focus (the server checks and answers FocusSlot)
    FocusSlot = 61,     // server -> one player (#2595): one slot of a focus book: the program, as the server keeps it ("", an empty slot)
    CastRequest = 62,   // client -> server (#2597): a press of the cast key: the focus book, its slot and the creature aimed at (never a program, never an aim)
    CastResult = 63,    // server -> the caster (#2597): what became of a request: the wind-up began, the cast, a fizzle, a refusal, a refund
    SpellFx = 64,       // server -> players within 150 m and the caster (#2597): an effect delivered (its particles) or a light, to show
    SkillSlot = 65,     // client -> server (#3377): slot or unslot a keystone (the server checks it and answers with SkillState)
    GearBench = 66,     // client -> server (#3353): salvage a gear copy (op 1) or add a chosen affix to a plain copy (op 2) at the bench; the server checks the anvil, the shards and the copy and answers with inventory deltas or a chat line
    TrapFx = 67,       // server -> players on the same body (#3945): a dungeon trap event, to animate
    ArmourOp = 68,   // client -> server (#3345): wear (op 1, item + record) or take off (op 2, slot) armour; the server checks it and answers with ArmourWorn
    ArmourWorn = 69,  // server -> owner (#3345): the whole worn set (kNetArmourSlots slots, "" = empty); sent at join and after every accepted op
    CaveGasBlast = 70, // server -> joined players within 150 m (#3907): a methane pocket was set off; they burn it off and show its blast
    TradeRequest = 71, // client -> server (#4032): a trade command; side 0 = the trader sells, 1 = the trader buys; reqId is the client's counter, the host refuses a reqId it has seen
    TradeResult = 72,  // server -> client (#4032): the host's answer to a trade command
    FluidStamp = 73,    // host -> clients (#333): the host's fluid tick and its Fluid::StateHash() at that tick, about 1/s and at join; clients step their fluid to it
    FluidMismatch,      // client -> host (#333): the client's own hash at the stamped tick differs: the two fluid sims diverged
    FluidResyncWant,    // client -> host (#333): the client is more than 2 s behind the stamp: send it the resync payload
    FluidState,         // host -> client (#333): one piece of one body's resync payload (its water brick blocks), in order
    FluidAction,        // either way (#333): a tick-stamped water action (edit, take, pour, source or sink, factory), its encoded payload
    TreePlants = 78,    // host -> clients (#4325): planted trees (treeplants.h): a snapshot piece (clear first) at join, then each change
    FlareThrow = 79,    // host -> clients (#2079): a flare thrown on `body`; body-local from and vel
    BarterRequest = 80, // client -> server (#3781): buy or sell one caravan good; the host validates against the caravan, the ledger and the inventory
    BarterResult = 81,  // server -> client (#3781): the host's answer, with the player's copper ledger after it
    CaravanState = 82,  // server -> clients (#3781): the visiting caravan (visit active, end, stand, stock); at join and on every change
    ForgeAction = 83,   // client -> server (#1613): a stroke, the finish, the Quick forge switch or a Quick strike at an anvil; the host checks reach, claims and the hammer, and replays it
    ForgeState = 84,    // server -> the player watching an anvil (#1613): its forge session (grid, heat, strokes), or none, when it changes
    RockTugState = 85,  // host -> clients (#1279): every rock a rock tug holds (the whole set), on change, once a second and at join
    HitResult = 86,     // server -> the attacking client (#3391): what its own hit on a creature dealt, as the host resolved it
    VoiceChat = 87,     // either way (#3134): one 20 ms Opus frame, unreliable; the host relays it to players within kNetVoiceRangeM (85 is another open PR's)
    Study = 88,         // client -> server (#5327): a finished study with the magic sight; the server finds the target itself and counts it (85 is another open PR's)
    RitualRequest = 89, // client -> server (#5443): start a ritual; the server takes the site, the cost and the gates from its own copy of the player
    RitualResult = 90,  // server -> client (#5443): its answer, done or refused, with the line to show
    Resync = 91,       // either way (#3699): client -> server: compare my terrain again; server -> client: snapshot taken, hold live edits until SyncDone
    GlyphCast = 92,     // client -> server (#5443): a drawn or picked glyph; the server reads it and answers with RitualResult (91 is Resync's)
    ChargeFx = 93,      // server -> joined players within 150 m (#4235): an explosion (later a lit fuse) to show and hear
    RiftRequest = 94,  // client -> server (#3859): repair a rift end, or travel from it
    RiftResult = 95,   // server -> client (#3859): its answer
    RiftState = 96,    // server -> client (#3859): the rift ends whose arch was built, and which are repaired
    AssembleRequest = 97, // client -> server (#5589): the assembly window's Assemble (class and part item ids); changes come back as InventoryDelta (93 is ChargeFx's, 94 to 96 are #3859's)
    Wallet = 100,       // server -> owner (#5643): their copper, both trader purses and their best trade prices; at join and on change (94-99 and 102 are other numbers'; 103-105 are #5576's)
    PickupRules = 102,  // client -> server (#5637): a joined player's whole set of pickup rules; server -> owner once at join: the set it has saved (101 is another branch's)
    SettlerState = 103,  // server -> clients (#5576): every settler near the player on its body, the whole list; unreliable
    Recruit = 104,       // client -> server (#5576): ask a waiting survivor to join; the host checks state, body and distance
    RecruitResult = 105, // server -> the asker (#5576): the line to show and where it was asked
    Contraption = 106,  // server -> joined clients (#3839): a lifted contraption body: its lift, progress or landing (101, 102 are other branches'; 103-105 are #5576's)
    LeyGrid = 107,      // server -> client (#6727): a body's ley grid strength in permille (0-1000) and its anchor count
    InvLayout = 108,    // both ways (#6929): a joined player's whole inventory cell layout
    ResearchSpend = 109, // client -> server (#5327): spend a carried item at the research table for its aspects
    SpellLibraryEdit = 110, // client -> server (#2920): keep or remove a spell in the personal library or the team spellbook
    SpellLibrary = 111, // server -> one player (#2920): their personal library, at the join and after each change (the team's is in TeamStore)
    Count
};
const char* NetMsgName(NetMsg m);

class NetWriter {
public:
    std::vector<uint8_t> bytes;
    void u8(uint8_t v) { bytes.push_back(v); }
    void u16(uint16_t v) { u8((uint8_t)v); u8((uint8_t)(v >> 8)); }
    void u32(uint32_t v) { for (int i = 0; i < 4; ++i) u8((uint8_t)(v >> (8 * i))); }
    void u64(uint64_t v) { for (int i = 0; i < 8; ++i) u8((uint8_t)(v >> (8 * i))); }
    void varu(uint64_t v) { while (v >= 0x80) { u8((uint8_t)(v | 0x80)); v >>= 7; } u8((uint8_t)v); }
    void vari(int64_t v) { varu(((uint64_t)v << 1) ^ (uint64_t)(v >> 63)); } // zigzag
    void f32(float v);
    void f64(double v);
    void str(const std::string& s) { varu(s.size()); bytes.insert(bytes.end(), s.begin(), s.end()); }
    void boolean(bool b) { u8(b ? 1 : 0); }
    void blob(const uint8_t* data, size_t n) { varu(n); bytes.insert(bytes.end(), data, data + n); } // length, then the bytes
    void pos(const DVec3& p);           // body-local, metres, quantised to 1 mm (varint per axis)
    void unit(float x, float y, float z); // a unit vector, 3 x int16
    void angle(float radians);          // uint16 over a full turn
    void speed(float v);                // m/s, quantised to 1 cm/s, int32 varint
};

class NetReader {
public:
    NetReader(const uint8_t* data, size_t size) : p(data), end(data + size) {}
    explicit NetReader(const std::vector<uint8_t>& b) : NetReader(b.data(), b.size()) {}
    bool ok = true;                     // false once anything was missing or malformed (then every read gives 0)
    bool atEnd() const { return p == end; }
    uint8_t u8() { if (!need(1)) return 0; return *p++; }
    uint16_t u16() { const uint16_t a = u8(); return (uint16_t)(a | (u8() << 8)); }
    uint32_t u32() { uint32_t v = 0; for (int i = 0; i < 4; ++i) v |= (uint32_t)u8() << (8 * i); return v; }
    uint64_t u64() { uint64_t v = 0; for (int i = 0; i < 8; ++i) v |= (uint64_t)u8() << (8 * i); return v; }
    uint64_t varu();
    int64_t vari() { const uint64_t z = varu(); return (int64_t)(z >> 1) ^ -(int64_t)(z & 1); }
    float f32();
    double f64();
    std::string str(size_t maxLen = 4096);
    bool boolean() { const uint8_t b = u8(); if (b > 1) ok = false; return b == 1; }
    std::vector<uint8_t> blob(size_t maxLen) { // length, then the bytes (longer than maxLen: malformed)
        const uint64_t n = varu();
        if (n > maxLen || !need((size_t)n)) { ok = false; return {}; }
        std::vector<uint8_t> out(p, p + n); p += n;
        return out;
    }
    DVec3 pos();
    void unit(float& x, float& y, float& z);
    float angle();
    float speed();
private:
    bool need(size_t n) { if (!ok || (size_t)(end - p) < n) { ok = false; p = end; return false; } return true; }
    const uint8_t* p;
    const uint8_t* end;
};

// ---- Messages (each: its fields, Write appends id + fields, Read parses the bytes after the id) ----

struct MsgHello {
    uint32_t protocol = kNetProtocol;
    std::string build;    // the client's build (kGameVersion's commit): a different build may simulate differently
    std::string name;     // the player's name (IP joins); a reconnect under the same name gets its session back
    std::string password; // "" none
    std::string uuid;     // (#346) the player's id (a UUID): their record on this server; the name is only what others see
};
struct NetServerSettings { uint8_t difficulty = 1; bool pvp = false, claims = false; uint8_t maxPlayers = 8; };
struct MsgWelcome {
    uint32_t protocol = kNetProtocol;
    uint32_t session = 0;            // the player's session id on this server (stable across reconnects by name)
    bool reconnected = false;        // the session existed: position and inventory kept
    uint32_t seed = 0;               // JoinInfo: regenerate the world from these, then compare the fingerprint
    std::vector<std::string> bodies;
    uint64_t fingerprint = 0;
    uint32_t serverTick = 0;         // the server's sim tick when it sent this (the client's clock starts here)
    double worldTime = 0.0;          // the server's WorldTime() when it sent this (#339: spin, orbits, sun, weather)
    std::string worldgen;            // #757: the world's generation settings (WorldGenParams_ToText: the sidecar's lines)
    bool sandbox = false;            // #757: --sandbox (#662): the start planet is the flat test plane
    std::string motd;                // #326: the server's message of the day ("" none), shown on join
    NetServerSettings settings;
    // #998: the server's erosion bake (the planet's .erosion cache file): its hash (the file header's) and size in bytes,
    // 0 when it has none to send. A client whose cache holds another hash asks for it (BakeWant) instead of baking ~5 min.
    uint64_t bakeHash = 0, bakeBytes = 0;
};
enum class NetReject : uint8_t { Protocol = 1, Build, Password, Full, Banned, NameTaken, Malformed, Starting }; // Starting (#2824): not ready for joins yet; the client retries
const char* NetRejectText(NetReject r);
struct MsgReject { NetReject reason = NetReject::Malformed; std::string detail; };
enum class NetBye : uint8_t { Quit = 1, ServerClosed, TimedOut, Kicked };
const char* NetByeText(NetBye r);
struct MsgBye { NetBye reason = NetBye::Quit; };
struct MsgPing { uint32_t seq = 0; double clientTime = 0.0; };
struct MsgPong { uint32_t seq = 0; double clientTime = 0.0; uint32_t serverTick = 0; double worldTime = 0.0; }; // worldTime: #339
struct MsgInput {                    // one sim step of a client's PlayerInput (#327)
    uint32_t tick = 0;               // the client's sim tick it was sampled for
    uint64_t held = 0, pressed = 0;  // Act bits
    float fx = 0.0f, fy = 0.0f, fz = 1.0f; // the view direction after this step's look, body-local (unit; the frame turns with the body)
    // (#1922) Creative flight: the client's own state after this step. The server can't step a flying remote itself (the
    // fly camera is the server's world.camera), so a creative player's server copy takes it from here instead.
    bool fly = false;
    bool aboard = false;             // (#3701) a rider's seat pose: the fly pose fields below carry it, fly stays false
    uint64_t flyBody = 0;            // NetId the pose is relative to
    DVec3 flyLocal{};                // feet, body-local (1 mm)
    float fvx = 0, fvy = 0, fvz = 0; // velocity on the body's axes, m/s (1 cm/s)
};
// The input packet (NetMsg::Input): the newest few steps (consecutive ticks, newest first), sent unreliable every step,
// so a lost packet is covered by the next one instead of stalling the rest behind a resend; the server keeps the ticks
// it hasn't seen.
constexpr int kInputRedundancy = 4;
struct MsgInputs {
    std::vector<MsgInput> steps;
    uint32_t ackSnap = 0, ackMask = 0; // #769: the newest player snapshot received (its sequence) and the 32 before it (bit i: ackSnap-1-i)
    uint8_t action = 0;              // what the hands do now (avatars, #750): 0 none, 1 dig / mine, 2 chop, 3 place / use
    float actionPhase = 0.0f;        // 0..1 within the swing
};
struct MsgPlayerState {              // a player's authoritative state (#327)
    uint32_t session = 0, tick = 0;
    uint32_t ackInput = 0;           // the last input tick the server applied (the owner replays the ones after it)
    uint64_t body = 0;               // the body's NetId the position is relative to
    DVec3 local{};                   // feet, body-local
    float vx = 0, vy = 0, vz = 0;    // velocity relative to the surface under the feet, on the body's axes
    float jumpBuffer = 0, coyote = 0, jumpLock = 0; // s (sent in ms, at most 0.255)
    float jetpackFuel = 1.0f;        // 0..1
    float yaw = 0.0f, pitch = 0.0f;  // the view direction, body-local: yaw about the body's y from +z, pitch from its xz plane
    uint8_t flags = 0;               // bit 0 grounded, 1 fly mode, 2 dead, 3 in water, 4 hovering, 5-6 posture, 7 jetpack firing
    uint8_t action = 0; float actionPhase = 0.0f; // the hands (relayed from the input, #750)
};
// #769 player snapshots. A player state as its quantised wire values (exactly what a PlayerState message carries:
// mm, cm/s, 1/65536 turn, ...): deltas are taken between these, so a decoded state is bit-identical to a full message's.
struct PlayerStateQ {
    uint32_t session = 0, ackInput = 0; uint64_t body = 0;
    int64_t p[3]{}; int64_t v[3]{};
    uint16_t yaw = 0, pitch = 0;
    uint8_t flags = 0, jumpBuffer = 0, coyote = 0, jumpLock = 0, fuel = 0, action = 0, phase = 0;
    bool operator==(const PlayerStateQ& o) const;
};
PlayerStateQ NetQuantize(const MsgPlayerState& m);
MsgPlayerState NetDequantize(const PlayerStateQ& q, uint32_t tick);
// One snapshot to one client: a sequence number (per client, acked back in MsgInputs), the server tick, and the states the
// client's interest picked. Each entry is full (baseSeq 0) or the fields that changed against the state of that player the
// client acknowledged in snapshot baseSeq (the writer fills `base`; the reader looks it up in what it received).
struct MsgPlayerSnapshot {
    uint32_t seq = 0, tick = 0;
    struct Entry { PlayerStateQ s; uint32_t baseSeq = 0; PlayerStateQ base; };
    std::vector<Entry> entries;
};
// #334 animals: the server's states of the ones near a client (position body-local to 1 mm, heading, state, health), and
// the ones that left its view or died. Sent 10 a second, unreliable (the client also drops one not heard of for 3 s).
struct MsgAnimals {
    uint32_t tick = 0;
    struct Entry { uint64_t netId = 0; uint8_t species = 0; uint64_t body = 0; DVec3 pos{}; float heading = 0.0f; uint8_t state = 0; float health = 0.0f, age = 1.0f; uint8_t flags = 0; };
    std::vector<Entry> entries;
    std::vector<uint64_t> removed;
};
// item + data (#3472, a hit): the held copy as its record (as MsgSetGem and MsgGearBench), so the host swings the copy the
// client swung, not the first with that id; empty = no record (the server then takes the first copy with the held id).
struct MsgAnimalHit { uint64_t netId = 0; uint8_t action = 0; uint8_t flags = 0; std::string item, data; }; // 0 hit, 1 feed, 2 take its product; flags (#1509, a hit): 1 heavy, 2 from behind
struct MsgVitals { float health = 100.0f, food = 100.0f, oxygen = 100.0f, power = 100.0f, temperature = 20.0f; uint8_t flags = 0; uint16_t deaths = 0; }; // flags: 1 dead, 2 breathable, 4 vacuum, 8 underwater, 16 life support, 32 sick, 64 headlamp
struct MsgUseItem { std::string item; };
// (#5327) kind 0: a creature, id its net id; 1: a mana node, id the node's id, at its direction; 2: rock, at the body-local point
struct MsgStudy { uint8_t kind = 0; uint64_t id = 0; float at[3] = { 0, 0, 0 }; };
struct MsgRitualRequest { std::string id; };                                   // (#5443) rituals.txt's id, nothing else
struct MsgRitualResult { bool done = false; std::string id, text; bool glyph = false; }; // (#5443) glyph: it answers a GlyphCast
// (#5443) A glyph cast: the drawing as quantised points (0..255 a side), or quick picks (sign codes, glyphs.h), one of
// the two. No precision: the server reads the drawing itself. The reader refuses anything past these bounds.
constexpr size_t kNetGlyphMaxStrokes = 12, kNetGlyphMaxStrokePoints = 500, kNetGlyphMaxPoints = 1500, kNetGlyphMaxPicks = 8;
using NetGlyphStroke = std::vector<std::array<uint8_t, 2>>;
struct MsgGlyphCast { std::vector<NetGlyphStroke> strokes; std::vector<uint8_t> picks; };
struct MsgBedUse { std::string body; uint32_t plot = 0; int32_t cell[3] = { 0, 0, 0 }; }; // #800: the bed's origin cell
struct MsgQuestBook { uint32_t team = 0; std::string text; }; // #338 (at most 64 KB)
struct MsgTeamStore { // #1886: the team's TeamStore_Text
    static constexpr size_t kMaxText = 480 * 1024; // bytes: under GameNetworkingSockets' 512 KB reliable message
    uint32_t team = 0;
    std::string text;
};
struct MsgMapPin { // #1886: the team's pins come back in the store's "pins" section
    static constexpr size_t kMaxName = 48; // bytes
    bool add = true;                       // false: remove the team's pin of this name on this body
    std::string body, name;
    float dir[3] = { 0, 1, 0 };            // body-local unit direction (f32: a unit vector's int16 is ~2 m on a 60 km planet)
};
struct MsgResearchQueue { uint8_t op = 1; std::string node; }; // #1886: op as ResearchQueueOp (1 add, 2 remove, 3 up); the store answers
struct MsgAssembleRequest { std::string cls, head, handle, binding; }; // (#5589) binding "" = the class default
struct MsgCraftRequest { uint32_t recipe = 0; std::string output; uint8_t count = 1; bool useChests = false; bool recursive = false; }; // recursive (#946): the server plans and crafts the missing intermediates first (#928) // useChests (#854): what the inventory lacks, from the chests near the player // #338 (output: a check that both sides mean the same recipe)
// #332. action: 1 insert item (count), 2 insert all it takes, 3 insert fuel (item, count), 4 extract the outputs,
// 5 take one slot (slot, which: 0 inputs, 1 outputs, 2 fuel), 6 watch (its screen opened), 7 unwatch.
// The highest action the reader takes (8-16: machineact.h, which asserts its codes fit; 14 is staging's alternate recipe, #2169; #2326: 11/12 were both the assembler's and the dungeon's; 19: a milestone hand-in at a lab, #3770).
constexpr int kNetMachineActionMax = 21;
struct MsgMachineAction { uint64_t body = 0; uint32_t plot = 0; int32_t part = -1; uint8_t action = 0; std::string item; uint16_t count = 0; uint8_t slot = 0, which = 0; std::string data; uint8_t centi = 0; }; // data (#1446 2b): insert that one item (actions 1, 8); centi (#1324): hundredths more, into a chest (1, 8)
struct MsgMachineView { uint64_t body = 0; uint32_t plot = 0; int32_t part = -1; MachineView view; };
struct MsgMachineStates { uint64_t body = 0; uint32_t plot = 0; std::vector<int32_t> working; std::vector<std::pair<int32_t, std::string>> anvils; std::vector<int32_t> stalled, unpowered; std::vector<uint8_t> rates;  bool hasSpeeds = false; std::vector<std::pair<int32_t, int32_t>> speeds; }; // (#3913) anvils: (part, the item name of the piece the anvil shows); (#3914) stalled: parts stopped for a reason (not idle, not working, not no-load), unpowered: those of them stopped for no power; (#4211) rates: working parts' percents (0..100), parallel to working; (#1311) speeds: the plot's turning parts as (part, signed tenths of RPM), the whole list, only in a message where it changed (hasSpeeds)
// (#1735) Belts replayed on clients (beltsync.h). Item ids are the server's (the checksums cover them); names: each id's
// item name, for the ids in the message the client hasn't been told yet (drawing).
struct MsgBeltSnapshot { uint64_t body = 0; uint32_t plot = 0; BeltSyncSnapshot snap; std::vector<std::pair<int32_t, std::string>> names; };
struct MsgBeltSteps { uint64_t body = 0; uint32_t plot = 0; uint32_t epoch = 0; int64_t first = 0; std::vector<BeltSyncStep> steps; uint32_t checksum = 0; std::vector<std::pair<int32_t, std::string>> names; };
struct MsgBeltResync { uint64_t body = 0; uint32_t plot = 0; };
struct MsgTeamState { // #604: at most 16 members
    struct Member { std::string name; bool online = false, owner = false, you = false; float health = 0.0f;
                    uint32_t session = 0;  // (#828) online: theirs (where they are: the avatars); 0 offline
                    uint32_t lastSeen = 0; // (#828) offline: seconds since they left (0: not known)
    };
    int32_t team = 0; std::string name; std::vector<Member> members; std::string invite; // invite: the team inviting us ("" none)
    int claimBudget = 0; std::vector<std::string> allies; // (#828) claims the team may hold; the teams it lets into its claims
};
// (#335) plants and farming
// 1 fell (plant), 2 sow (x y z: the body-local ground, seed), 3 harvest (x y z: the crop's ground) (#1085: crops by position)
struct MsgPlantAction { uint8_t action = 0; uint64_t body = 0; uint64_t plant = 0; float x = 0, y = 0, z = 0; std::string seed; };
struct MsgPlants { uint64_t body = 0; uint32_t session = 0; std::vector<std::pair<uint64_t, double>> removed; }; // session: who felled them (0: the join's list)
struct NetFarmField { float x = 0, y = 0, z = 0; std::string crop; float growth = 0.0f; }; // x y z: body-local, the crop's ground (#1085)
struct MsgFarmFields { uint64_t body = 0; std::vector<NetFarmField> fields; }; // every field on the body near the client (the full list: replaces)
struct MsgDropItems { std::string item; int64_t centi = 0; std::string data; }; // #865: hundredths of a unit; data (#1446): that one item (centi 100)
struct MsgCreativeGive { std::string item; uint32_t count = 0; };   // #866: "" = clear the inventory
struct MsgSetGem { std::string item, data, gem; };                  // #1219: the copy (its class and record) and the gem to set
struct NetClaim { uint32_t id = 0; int32_t team = 0; std::string teamName; uint32_t colour = 0; uint64_t body = 0; float centre[3] = {}; float radius = 0.0f; uint8_t flags = 0; }; // flags: 1 ours, 2 we may build there (ours or an ally's)
struct MsgClaims { std::vector<NetClaim> claims; }; // (#343) every claim (the full list: replaces)
struct MsgSkillState { std::string text; }; // (#920) Skills_SaveText of the player's skills (the whole state: replaces the client's)
struct MsgMagicState { std::string text; }; // (#2400) MagicSight_SaveText + Potion_SaveText of the player (the whole state: replaces the client's)
struct MsgSkillSpend { std::string perk; }; // (#920) a perk id (skills.txt), or (#5648) "retrain:<skill id>"
struct MsgSkillSlot { std::string perk; bool slot = true; }; // (#3377) a keystone's id: slot it (true) or take it out (false); the server's SkillState answers
struct MsgGearBench { uint8_t op = 0; std::string item, data, affix, item2, data2; }; // (#3353) op 1 salvage, 2 add affix, 3 reroll the affixes, 4 raise the rarity by one, 5 transfer the copy's affixes onto the plain same-or-higher-tier copy item2 + data2 (sent only for op 5; #3354); the copy as item class + record (as MsgSetGem); affix is the affix id for op 2 (empty for the others)
struct MsgTrapFx {
    uint8_t kind = 0;   // 0 falling block, 1 dart
    uint64_t body = 0;  // planet netId
    uint32_t plot = 0;  // plot id
    int32_t part = -1;  // the plate's part index
    DVec3 at{};         // kind 0: the plate's top middle, plot-space metres
    float top = 0.0f;   // kind 0: fall height, metres
    DVec3 from{};       // kind 1: dart start, plot-space metres
    DVec3 to{};         // kind 1: dart end, plot-space metres
};
constexpr int kNetArmourSlots = 4; // (#3345) mirrors kArmourSlots in armour.h
struct MsgArmourOp { uint8_t op = 0; uint8_t slot = 0; std::string item, data; }; // (#3345) op 1 wear: item class + record (as MsgSetGem); op 2 take off: slot (0 head, 1 chest, 2 legs, 3 feet)
struct MsgArmourWorn { std::string item[kNetArmourSlots], data[kNetArmourSlots]; }; // (#3345) the whole worn set; "" = nothing worn
constexpr size_t kNetPickupRulesMax = 64, kNetPickupItemMax = 48; // (#5637) 64 rules of 48 characters stay under a client message's 4096 bytes
struct MsgPickupRules { std::vector<std::pair<std::string, uint32_t>> rules; }; // (#5637) item -> the most to hold (0 = leave); the whole set
constexpr size_t kMaxTomePageId = 32, kMaxTomePages = 128; // (#2592) a page id's length, and the pages one TomePages carries
constexpr size_t kMaxFocusItemId = 32, kMaxFocusProgram = 400, kFocusSlots = 6; // (#2595) focus item id, program length, and slots
struct MsgTomeUnlock { std::string page; }; // (#2592) a page id (tome.txt), at most kMaxTomePageId characters
struct MsgTomePages { uint32_t version = 0; std::vector<std::string> pages; }; // (#2592) the team's whole set of written pages, and the set's version
struct MsgResearchSpend { std::string item; }; // client -> server (#5327): an item id, at most 48 characters, as MsgUseItem
struct MsgFocusEdit { std::string item; uint32_t book = 0; uint8_t slot = 0; std::string program; }; // (#2595) inscribe a spell program into a slot of a focus
struct MsgFocusSlot { uint32_t book = 0; uint8_t slot = 0; std::string program; }; // (#2595) one slot of a focus book: the program, as the server keeps it
constexpr size_t kMaxSpellEntryName = 48, kMaxSpellLibraryText = 32 * 1024; // (#2920) bytes: 32 entries are under 17 KB
// (#2920) scope 0 the sender's library, 1 their team's spellbook; op 0 keeps `program` under `name`, 1 removes `name`.
struct MsgSpellLibraryEdit { uint8_t scope = 0, op = 0; std::string name, program; };
struct MsgSpellLibrary { std::string text; }; // (#2920) SpellLibrary_Text of the player's own list
// (#2597, the spell grammar #2578; spec section 5.1) A cast over the wire. The client sends the focus book, the slot and the
// creature it aims at (a NetId, 0 none): never a program, never an aim. `seq` is the client's request number, echoed in every
// CastResult that request leads to (the wind-up, the cast or its refusal, later refunds).
struct MsgCastRequest { uint32_t seq = 0; uint32_t book = 0; uint8_t slot = 0; uint64_t hint = 0; };
enum class NetCastOutcome : uint8_t { WindupStarted = 0, Cast = 1, Fizzled = 2, NoMana = 3, Refused = 4, Interrupted = 5, Refunded = 6, Count };
// reason: for Refused 1 Dead, 2 NoFocus, 3 EmptySlot, 4 Busy, 5 Invalid (DeckReason); for Refunded 1 Miss, 2 Ended, 3 Branch.
enum : uint8_t { kNetRefundMiss = 1, kNetRefundEnded = 2, kNetRefundBranch = 3, kNetCastReasons = 6 };
// flags: bit 0 backlash; bit 1 (NoMana) the spell fits a full pool only without the burden surcharge.
enum : uint8_t { kNetCastBacklash = 1, kNetCastBurden = 2 };
// waitMs: the wind-up (WindupStarted), else the time until the next cast is accepted. pos: the deck step, of `steps`.
struct MsgCastResult {
    uint32_t seq = 0; uint8_t outcome = 0, reason = 0; uint16_t spentTenths = 0, refundTenths = 0;
    uint8_t pos = 0, steps = 0; uint16_t waitMs = 0; uint8_t flags = 0;
};
// kind 0 Deliver: the particles of effect `code` (a spell token's 2-letter code) at x, y, z (body-local on `body`), on `target`
// (a creature NetId or a session, 0 none). kind 1 Light: a light there of radius `a` decimetres for `b` tenths of a second, in
// the colour of the token `code`'s mana kind. kind 2 Burst (#2808): a ring there growing to radius `a` decimetres, in the colour
// of `code`'s mana kind (code: the burst's first effect; none: white); `b` and `target` unused. An unknown kind or code is
// ignored by the client, so a new kind in these fields needs no protocol number (a peer without it shows nothing).
enum : uint8_t { kNetSpellFxDeliver = 0, kNetSpellFxLight = 1, kNetSpellFxBurst = 2 };
struct MsgSpellFx {
    uint32_t castId = 0; uint8_t kind = 0; char code[2] = { 0, 0 }; uint64_t body = 0;
    double x = 0.0, y = 0.0, z = 0.0; uint64_t target = 0; uint16_t a = 0, b = 0;
};
// (#3907) a methane pocket set off on the host, to the clients near it: there it burns off and its blast shows.
// id: the pocket's id; body: the planetoid's NetId; local: the centre, body-local (m); radius (m).
struct MsgCaveGasBlast { uint32_t id = 0; uint64_t body = 0; DVec3 local{}; float radius = 0.0f; };
// (#4235) an explosive charge's event on the host, to the clients near it. kind: kChargeFxFuse (a fuse was lit; no
// sender yet) or kChargeFxBlast; a client ignores a kind it doesn't know. body: the planetoid's NetId; local: the
// centre, body-local (m); radius: the blast radius (m); fuseTenths: the fuse left, in tenths of a second (0 for a blast).
constexpr uint8_t kChargeFxFuse = 0, kChargeFxBlast = 1;
struct MsgChargeFx { uint8_t kind = kChargeFxBlast; uint64_t body = 0; DVec3 local{}; float radius = 0.0f; uint16_t fuseTenths = 0; };
// (#4032) Trade: a joined client's accepted trade goes to the host as a command; the host re-validates
// it against the trader's stock and answers.
struct MsgTradeRequest { uint32_t reqId = 0; uint8_t side = 0; std::string item; int64_t qty = 0; int64_t price = 0; };
struct MsgTradeResult { uint32_t reqId = 0; bool applied = false; std::string reason; int64_t filled = 0, purse = 0; }; // reason empty when applied; (#5643) filled: units moved (a short trader takes part of a sale), purse: the trader's copper after
// (#5643) The player's copper, what the two traders can still pay, and the relationship's best prices with the stand-in
// trader in % of list (0: unknown).
struct MsgWallet { int64_t copper = 0, caravanPurse = 0, traderPurse = 0; uint16_t payPct = 0, receivePct = 0; };
// (#333) the fluid lockstep wire (docs/notes/water-lockstep-netcode-plan.md): the host owns the fluid clock and its state
// hash; clients step to the stamped tick and compare hashes, and a diverged or lagging client asks for a resync.
// An unknown FluidAction kind is ignored by the receiver, like SpellFx, so new kinds need no protocol number.
struct MsgFluidStamp { uint32_t tick = 0; uint64_t hash = 0; };
struct MsgFluidMismatch { uint32_t tick = 0; uint64_t localHash = 0; };
struct MsgFluidResyncWant { uint32_t tick = 0; };
constexpr size_t kNetFluidStatePiece = 64 * 1024; // bytes of resync payload in one FluidState message
struct MsgFluidState { uint64_t body = 0; uint32_t tick = 0; uint64_t offset = 0, total = 0; std::vector<uint8_t> bytes; };
constexpr uint64_t kNetFluidStateTotalMax = 64ull * 1024 * 1024; // (#333) largest resync payload total a peer may announce: 64 MiB, 1024x the 64 KiB per-message piece cap kNetFluidStatePiece
constexpr size_t kNetFluidActionPayloadMax = 4096; // bytes of encoded action in one FluidAction
struct MsgFluidAction { uint32_t tick = 0; uint32_t seq = 0; uint8_t kind = 0; std::vector<uint8_t> payload; };
// (#4325) Planted trees. A snapshot is one or more messages, the first with clear set (the client drops its set first);
// a later change is one message without it, added false for a removal. At most kNetTreePlantsMax entries a message.
constexpr size_t kNetTreePlantsMax = 2048;
struct NetTreePlant { uint64_t body = 0, id = 0; int32_t variant = 0; double plantedAt = 0.0; bool added = true; };
struct MsgTreePlants { bool clear = false; std::vector<NetTreePlant> plants; };
struct MsgBarterRequest { uint32_t reqId = 0; uint8_t side = 0; std::string item; int64_t qty = 0; }; // (#3781) side 0 = the player buys from the caravan, 1 = sells to it
// (#3781) The caravan as the host holds it: a client mirrors it so it can open the panel near the stand. `seq` rises with each
// send (an older one that arrives late is ignored); goods are (item, stock), the prices come from the client's own table.
constexpr size_t kNetCaravanGoodsMax = 32;
struct NetCaravanGood { std::string item; int64_t stock = 0; };
struct MsgCaravanState { uint32_t seq = 0; bool active = false; uint32_t visitId = 0; double visitEnd = 0.0; uint64_t body = 0; DVec3 stand{}; std::vector<NetCaravanGood> goods; };
struct MsgBarterResult { uint32_t reqId = 0; bool applied = false; std::string reason; int64_t copper = 0, filled = 0, purse = 0; }; // (#3781) copper: the player's wallet after; (#5643) filled, purse as MsgTradeResult
// (#1613 slice 4) A joined smith at an anvil. op 1: one stroke (stroke 0..4 = ForgeStroke, x 0..11, y 0..7, dx and dy -1..1);
// 2: the piece is done; 3: Quick forge on, 4: off; 5: one strike of a Quick forge. Never a skill cap or a hammer: the host reads
// the player's own Smithing level and held hammer. ForgeState: active 0 = no session on that anvil (the grid fields are then 0).
constexpr int kNetForgeCells = 96; // kForgeW * kForgeH (forge.h)
struct MsgForgeAction { uint64_t body = 0; uint32_t plot = 0; int32_t part = -1; uint8_t op = 0, stroke = 0; int8_t x = 0, y = 0, dx = 0, dy = 0; };
// (#1279) Every rock the host's rock tugs hold (the whole set): a client releases any held rock not listed. pos and vel are
// absolute (world m, m/s) at world time `worldTime`.
constexpr size_t kNetRockTugMax = 256;
struct NetTugRock { uint64_t id = 0; DVec3 pos{}; Vector3 vel{}; bool tethered = false; };
struct MsgRockTugState { double worldTime = 0.0; std::vector<NetTugRock> rocks; };
struct MsgForgeState {
    uint64_t body = 0; uint32_t plot = 0; int32_t part = -1;
    bool active = false, quick = false, finished = false;
    std::string pattern;                  // the pattern's id (forge_patterns.txt)
    std::vector<uint8_t> h;               // kNetForgeCells heights 0..3 when active
    uint16_t heat = 0;                    // permille 0..1000
    uint32_t tick = 0, strokes = 0, waste = 0, reheats = 0, inputUnits = 0;
    uint8_t anvilCap = 0, metalTier = 1;  // anvilCap 75..130
};
// (#5576) The settlers as the host runs them, positions body-local. The list is whole: a settler not in it is gone (or out of
// view). `seq` rises with each send; an older one that arrives late is ignored.
constexpr size_t kNetSettlersMax = 12; // kSettlerCap (settlerbody.cpp asserts it)
struct NetSettler { uint64_t netId = 0, body = 0; DVec3 pos{}; float heading = 0.0f, moveSpeed = 0.0f; bool waiting = false; };
struct MsgSettlerState { uint32_t seq = 0; std::vector<NetSettler> settlers; };
struct MsgRecruit { uint64_t netId = 0; };
enum : uint8_t { kNetRecruitJoined = 1, kNetRecruitNoBaseHere = 2, kNetRecruitNoBase = 3 };
struct MsgRecruitResult { uint8_t code = kNetRecruitJoined; uint64_t body = 0; DVec3 pos{}; };
// (#3391) Host -> the attacking client only: what its own hit on a creature did. The host decides, the client only displays.
// dealt / extraDealt: the damage applied, split over the two components (DamageNumbers_Split, as a solo hit shows it);
// a hit that dealt nothing carries 0 (resistance alone leaves the 10% floor). source: kNetHit*. flags: kNetHitCrit, kNetHitResisted (the creature has a
// resistance to a component's type). body and pos: where to float the number (body-local, the creature's centre).
constexpr uint8_t kNetHitMelee = 0, kNetHitShot = 1, kNetHitSpell = 2;
constexpr uint8_t kNetHitCrit = 1, kNetHitResisted = 2;
struct MsgHitResult {
    uint64_t netId = 0, body = 0;
    DVec3 pos{};
    float dealt = 0.0f, extraDealt = 0.0f;
    uint8_t type = 0, extraType = 0, source = kNetHitMelee, flags = 0;
};
struct MsgFlareThrow { // (#2079) host -> clients: a flare thrown on `body`; positions body-local
    uint32_t id = 0;   // the thrower's session
    uint64_t body = 0; // netId of the body
    DVec3 from{};      // body-local start
    Vector3 vel{};     // body-local m/s
};
struct MsgGraves { // #804 (at most 256: the nearest matter, and a world with more has bigger problems)
    struct Entry { uint32_t id = 0; std::string body; DVec3 local{}; std::string owner, name; uint8_t style = 0; int64_t diedAt = 0;
                    bool dropped = false; std::vector<std::string> items; }; // (#865) a dropped pile: what it holds, up to 3 ids (its bundle's colours)
    std::vector<Entry> graves;
};
struct MsgDamage { float amount = 0.0f; uint8_t kind = 0; bool hasSource = false; uint64_t body = 0; DVec3 local{}; float knockback = 0.0f; uint64_t sourceId = 0;
    // (#3907) trailing, defaulted: what the hit dealt, its types, and how it went (outcome bits: 1 parried,
    // 2 dodged, 4 blocked). type/extraType: DamageType (damage.h).
    float dealt = 0.0f; uint8_t type = 0, extraType = 0; float extraAmount = 0.0f; uint8_t outcome = 0;
    // (#3907) knockX/Y/Z: the shove Combat_DamageFor applied, m/s, in the victim's body-local frame; 0 0 0 none (parried, dodged,
    // flying). hitFx: 0 legacy (no new feel), 1 landed, 2 blocked, 3 parried or dodged, 4 missed (a caption only: no hit).
    float knockX = 0.0f, knockY = 0.0f, knockZ = 0.0f; uint8_t hitFx = 0;
    uint8_t status = 0; // (#4021) the StatusKind the hit brings (damage.h); 0: none
    uint8_t shot = 0; // (#3907) a creature's shot: 1 stone, 2 spear, 3 dart; 0 not a shot
    uint8_t stagger = 0; // (#5840) 1: this hit broke the victim's poise (host-set from DamageResult::staggered); 0: no stagger
};
// (#1343, #1364) What a client needs to see and hear creatures: shots launched (it flies them itself: start, velocity, kind: a
// projectiles.txt row, 0 stone, 1 spear, 2 dart, then the players' shots since #1222), shots ended (hit or stopped), and creature
// events (CreatureEvent: 0 idle, 1 alert, 2 telegraph, 3 hurt, 4 death; the creature, its species index, where). Sent each tick
// there is any, unreliable (lost ones only cost a sound or a flight). Players' shots (#1222) come here too: one flight path.
constexpr uint8_t kNetShotKinds = 64; // projectiles.txt rows a shot's kind may name
struct MsgCreatureFx {
    struct Shot { uint32_t id = 0; uint64_t body = 0; DVec3 pos{}; Vector3 vel{}; uint8_t kind = 0; uint64_t owner = 0; };
    struct Event { uint64_t netId = 0; uint8_t kind = 0; uint8_t species = 0; uint64_t body = 0; DVec3 pos{}; };
    std::vector<Shot> shots;
    std::vector<uint32_t> ended;
    std::vector<Event> events;
};
// (#3773) Replication range (m) of a MsgCreatureFx shot (GUESS): spell carriers - shots of a projectiles.txt row past the
// three creature rows (kind > 2) with owner 0, because the host launches the shot (spellcarriers.cpp SpellCarriers_Launch) -
// fly further than creature shots (kind 0..2) and players' shots (owner = the player's session).
constexpr float kNetFxRangeM = 80.0f;
constexpr float kNetSpellFxRangeM = 128.0f;
inline float NetFxRangeM(uint8_t kind, uint64_t owner) {
    return (kind > 2 && owner == 0) ? kNetSpellFxRangeM : kNetFxRangeM;
}
// (#1222) A throw or shot: where it leaves the hand (body-local, the client's eye half a metre out along the aim), the aim
// (a unit vector, body-local) and a bow's draw (0..1). What flies (the kind, the ammo, its damage) the server decides from
// what the player holds and carries as the server keeps it. item + data (#3472, replaces the cell of #3397): the copy fired as
// its record, which of two same-id copies; the server finds it with findInstance in its own copy of the inventory (the grid
// layouts of client and server differ), else takes the first copy with that id. Empty item = no record.
struct MsgFire { uint64_t body = 0; DVec3 pos{}; Vector3 dir{ 0, 0, 1 }; float draw = 0.0f; std::string item, data; };
struct MsgShower { double start = 0.0, end = 0.0; uint32_t id = 0; }; // world seconds; id 0 none (events.h)

// SHA-256 of fixed label "raylibgame/public-id/v1:" plus uuid, first 16 bytes as 32 lowercase hex chars; empty uuid gives "", and so does
// a build without GameNetworkingSockets (no networking, no roster).
std::string PlayerPublicId(const std::string& uuid);
struct MsgRoster { struct Entry { uint32_t session = 0; std::string name; std::string publicId; }; std::vector<Entry> players; }; // everyone online
// Fills one roster entry, deriving publicId from uuid via PlayerPublicId; the uuid itself is never copied into the entry.
MsgRoster::Entry RosterEntryFor(uint32_t session, const std::string& name, const std::string& uuid);
struct MsgLoadout { // session: 0 from a client
    uint32_t session = 0; std::string held; bool headlamp = false; uint8_t suitTier = 0;
    uint32_t suitColor = 0;          // 0xRRGGBB, picked when joining (#341); 0: the default suit
};
struct MsgTerrainEdit {
    uint64_t body = 0;               // NetId
    DVec3 center{};                  // body-local
    float radius = 0.0f;
    uint8_t flags = 0;               // bit 0 carve, 1 fill, 2 box, 3 soft only, 4 till (#1085), 5 unfill (#2789)
    float hx = 0, hy = 0, hz = 0;    // box half extents (box only), along the body axes of ax/ay/az
    float ax[3] = { 1, 0, 0 }, ay[3] = { 0, 1, 0 };
    int8_t paint = -1;
    uint8_t maxTier = 0;             // (#2788) carve only ground of this pickaxe tier or lower (0: no limit; at most 4)
    float strength = 0.0f;           // the soft brush (neither carve nor fill): density added (> 0) or taken
    uint32_t session = 0, seq = 0;   // whose request it applied (0: the server's own) and its number (#329)
    uint32_t fluidTick = 0;           // (#333) the host's fluid tick this edit applies at (clients queue it to that tick; 0: unstamped)
};
// Terrain edits by players (#329): the client asks; the server checks it (reach from its own player, the tool in the
// player's loadout and its dig rule, the stroke rate, the cost) and applies it in its order, credits or charges that
// player's inventory (InventoryDelta to them), and sends the TerrainEdit to everyone (the asker too: it applies there,
// so every client gets the same edits in the same order). Refused: EditRefused to the asker, nothing changes.
enum class NetEditKind : uint8_t { Dig = 0, Place = 1, Till = 2, Count }; // Till (#1085): paint soil farmland (a shovel or hoe)
struct MsgEditRequest {
    uint32_t seq = 0;                // the client's request number (echoed in the TerrainEdit or the refusal)
    NetEditKind kind = NetEditKind::Dig;
    uint64_t body = 0;               // NetId
    DVec3 hit{};                     // the aimed surface point, body-local
    DVec3 center{};                  // the sphere (dig: sunk along the view; place: out along the normal), body-local
    float radius = 0.0f;
    std::string item;                // place: the filler that pays (dig: unused; the tool comes from the loadout)
};
enum class NetEditRefusal : uint8_t { Reach, Rate, Tool, Cost, Body, Mantle, Shape, Claim, Count }; // Claim: inside another team's claim (#343)
const char* NetEditRefusalText(NetEditRefusal r);
struct MsgEditRefused { uint32_t seq = 0; NetEditRefusal why = NetEditRefusal::Reach; };
// > 0 added, < 0 taken (fractional, as the inventory). (#1446) With data: one item with its own record (itemdata.h): +1 added,
// -1 taken (the cell holding that record), 0 its record changed to newData (wear, sockets).
struct MsgInventoryDelta { std::string item; double amount = 0.0; std::string data, newData; int64_t fresh = -1; /* (#3906) ticks the server's stacks of a plain item stay fresh, by amount (Inventory::freshOf); -1: untracked or none held */ };
// Building (#330): as terrain edits. The client asks to place a part (into a plot, or a new plot anchored at a body-local
// point) or to break one; the server checks reach, the part, its room and its cost on that player's inventory, applies
// it, refunds or charges (InventoryDelta), and sends PlotEdits to everyone in its order. A new plot comes first as its
// own PlotEdit with the server's id and the exact float anchor, so every client makes the same plot.
struct NetPart { uint8_t type = 0; int32_t x = 0, y = 0, z = 0; uint8_t orient = 0, material = 0; }; // a Part (plots.h)
// (#1429 PR 3) Form: a multiblock controller (partIndex) is formed (formed = 1) or unformed (0). As a request the wrench's
// ask (formed = 1; the server checks the structure); as a PlotEdit the server's verdict, for everyone.
// (#2054) BeltAdd: a belt run laid in the plot (the request's id is 0; the PlotEdit carries the id the server gave it);
// BeltRemove: the belt with that id taken up.
// (#1695) TubeFilter: the item filter of the tube run with that id (empty: any item). As a request the player's ask.
enum class NetPartOp : uint8_t { Place = 0, Remove = 1, NewPlot = 2, Form = 3, BeltAdd = 4, BeltRemove = 5, Micro = 6, TubeFilter = 7, Count };
// (#3405) Micro: bits of 1/16 cell. mode 0 Add (of `material`, the build material index), 1 Remove (every material in the boxes; `material` is ignored), 2 Stamp
// (a request only: the host expands `stamp` itself). Boxes are [off, off + size) in plot bits from the origin (x, y, z, plot
// bits = cell * 16 + bit); a request carries 1..kNetMicroBoxesMax boxes (or a stamp name), a PlotEdit the expanded boxes.
struct NetMicroBox { uint8_t ox = 0, oy = 0, oz = 0, sx = 1, sy = 1, sz = 1; }; // off 0..255, size 1..64
constexpr size_t kNetMicroBoxesMax = 64;
struct NetMicro {
    uint8_t mode = 0, material = 0, orient = 0; // orient 0..23, bit 7 mirror (Stamp only)
    int32_t x = 0, y = 0, z = 0;
    std::vector<NetMicroBox> boxes;
    std::string stamp;                            // Stamp, up to 32 chars
};
// A belt run (conduit.h ConduitRun): its id, material (conduits.txt) and centreline corners in plot slots (1/8 cell),
// x, y, z per point. BeltRemove carries the id only.
struct NetBelt { uint32_t id = 0; std::string material; std::vector<int32_t> points; std::vector<std::string> filter; }; // filter: TubeFilter only
constexpr size_t kNetTubeFilterMax = 16; // = kTubeFilterMax (conduit.h)
constexpr size_t kNetBeltPointsMax = 64; // corners in one run (a run is at most 32 cells each way)
struct MsgPartRequest {
    uint32_t seq = 0;
    NetPartOp op = NetPartOp::Place;  // Place, Remove or Form
    uint64_t body = 0;                // NetId
    uint32_t plot = 0;                // 0: place into a new plot at `anchor`
    float anchor[3] = { 0, 0, 0 };    // the new plot's body-local anchor (exact floats: the plot frame is built from them)
    float facing[3] = { 0, 0, 0 };    // (#5128) the new plot's heading, a body-local unit vector; all zero: the cardinal frame
    NetPart part;                     // Place
    uint32_t partIndex = 0;           // Remove, Form
    uint8_t formed = 1;               // Form (written only for it)
    NetBelt belt;                     // BeltAdd, BeltRemove (#2054), TubeFilter (#1695)
    NetMicro micro;                   // Micro (#3405)
};
enum class NetPartRefusal : uint8_t { Reach, Cost, Blocked, NoPlot, NoPart, Body, Kind, Rate, Claim, Count }; // Claim (#343)
const char* NetPartRefusalText(NetPartRefusal r);
struct MsgPartRefused { uint32_t seq = 0; NetPartRefusal why = NetPartRefusal::Reach; };
// (#5621) A Place with session 0 and seq kPlotEditGroundSent is a part of a world structure the server built: its ground,
// foundation included, comes as TerrainEdits, so the client places the part as sent and lays no foundation. A build that
// does not know the marker lays its own and its ground differs from the server's.
constexpr uint32_t kPlotEditGroundSent = 1;
struct MsgPlotEdit {
    uint32_t session = 0, seq = 0;    // whose request (0: the server's own; then seq 0, or kPlotEditGroundSent)
    NetPartOp op = NetPartOp::Place;
    uint64_t body = 0;
    uint32_t plot = 0;
    float anchor[3] = { 0, 0, 0 };    // NewPlot
    float facing[3] = { 0, 0, 0 };    // NewPlot (#5128)
    NetPart part;                     // Place
    uint32_t partIndex = 0;           // Remove, Form
    uint8_t formed = 0;               // Form: 1 formed, 0 unformed (written only for it)
    NetBelt belt;                     // BeltAdd, BeltRemove (#2054), TubeFilter (#1695)
    NetMicro micro;                   // Micro (#3405)
};
struct MsgChat { uint32_t from = 0; std::string text; }; // #326: from = the sender's session (0 the server; a client's own is ignored)
// (#3134) Proximity voice: one Opus frame. from = the speaker's session (a client's own is ignored); seq rises per speaker;
// talk 0 continue, 1 start, 2 end. No position: listeners use the speaker's replicated one.
constexpr size_t kNetVoiceOpusMax = 400;  // bytes of Opus in one message (= kVoiceOutCap, voicechat.h)
constexpr float kNetVoiceRangeM = 50.0f;  // the host relays to players this near the speaker (ruling 2026-12-17)
enum : uint8_t { kNetVoiceContinue = 0, kNetVoiceStart = 1, kNetVoiceEnd = 2 };
struct MsgVoiceChat { uint32_t from = 0, seq = 0; uint8_t talk = kNetVoiceContinue; std::vector<uint8_t> opus; };
// Join-in-progress sync (#776): at a join the server takes a snapshot of the world's edits (terrain regions, plots) and
// sends its index in pages; the client answers with the entries it lacks (it compares each region's hash with its own:
// a rejoin with a cached client save fetches only what changed); the server streams those, nearest first, in pieces
// within a byte budget, then SyncDone. Live edits after the snapshot follow as usual (the client applies them after).
// (#3859) A rift gate for a joined player: ids only, the server judges the player's place, cost and charge from its own copy.
enum class NetRiftOp : uint8_t { Complete = 0, Travel = 1, Count };
struct MsgRiftRequest { uint32_t reqId = 0; NetRiftOp op = NetRiftOp::Complete; uint64_t body = 0; uint8_t end = 0; };
// KeystoneDropped and `part` are for the construction puzzle (not built yet); Unfilled: something in the way of the arch.
enum class NetRiftCode : uint8_t { Repaired = 0, Travelled, KeystoneDropped, Unfilled, NeedPieces, NotNear, NotRepaired, NoCharge, AlreadyRepaired, Count };
struct MsgRiftResult { NetRiftCode code = NetRiftCode::NotNear; uint32_t session = 0, reqId = 0; uint64_t body = 0; uint8_t end = 0; NetPart part; }; // session, reqId: whose request
constexpr size_t kNetRiftEndsMax = 64;
struct NetRiftEnd { uint64_t body = 0; uint8_t end = 0; uint32_t plot = 0; bool repaired = false; }; // plot 0: none stands
struct MsgRiftState { bool clear = false; std::vector<NetRiftEnd> ends; }; // clear: forget what was known first

enum class NetSyncKind : uint8_t { Region = 0, Plots = 1, Count };
struct NetSyncEntry { NetSyncKind kind = NetSyncKind::Region; uint64_t body = 0, key = 0, hash = 0; uint32_t size = 0; }; // key: the region (Plots: 0)
constexpr size_t kSyncIndexPage = 256;      // entries a page
constexpr size_t kSyncPiece = 16 * 1024;    // bytes a data message
constexpr uint32_t kSyncMaxEntries = 1u << 20;
struct MsgSyncIndex { uint32_t snapshot = 0; uint16_t page = 0, pages = 1; uint32_t total = 0; std::vector<NetSyncEntry> entries; };
struct MsgSyncWant { uint32_t snapshot = 0; uint32_t total = 0; std::vector<uint8_t> bits; }; // bit i: entry i is wanted
struct MsgSyncData { uint32_t snapshot = 0, entry = 0, offset = 0, size = 0; std::vector<uint8_t> bytes; };
struct MsgSyncDone { uint32_t snapshot = 0, entries = 0; uint64_t bytes = 0; };
struct MsgResync {};
// (#3839 slice c) One drive's lifted body as the host has it. `parts` (ascending) and `blob` (the moving plot set as the save
// writes it) come with a lift and at a join; progress and landing messages leave both empty. `state` 1 extending,
// 2 retracting, 3 turning, 4 sliding (contraption.h; a gantry, whose `progress` is its signed distance from the lift, an
// int32 in the unsigned field, within +-kNetContraptionReachMax); `rate` the signed milli-RPM it moves at (0: held).
constexpr size_t kNetContraptionPartsMax = 512, kNetContraptionBlobMax = 256 * 1024;
constexpr uint32_t kNetContraptionStrokeMax = 2048, kNetContraptionTurnMax = 3600000; // progress: a piston's last, one past a bearing's
constexpr int32_t kNetContraptionRateMax = 256000, kNetContraptionReachMax = 1048576; // reach: a gantry's progress, signed, sent in `progress`
struct MsgContraption {
    uint8_t landed = 0;
    uint64_t body = 0;
    uint32_t plot = 0, anchor = 0;
    uint8_t axis = 1, forward = 1, state = 1;
    uint32_t progress = 0, from = 0;
    int32_t rate = 0;
    uint64_t vehicle = 0;
    std::vector<uint32_t> parts;
    std::vector<uint8_t> blob;
};
// #998: the erosion bake file, shipped to a joining client in order on the reliable channel.
constexpr size_t kBakePiece = 64 * 1024;             // bytes a data message
constexpr uint64_t kBakeMaxBytes = 256ull << 20;     // a larger "bake" is refused (a real one is ~40 MB)
struct MsgBakeWant { uint64_t hash = 0; };
struct MsgBakeData { uint64_t hash = 0, offset = 0, total = 0; std::vector<uint8_t> bytes; };
// (#6727) A body's ley grid: strength in permille (0-1000) and how many anchor stones link on it.
struct MsgLeyGrid { uint64_t body = 0; uint32_t permille = 0, anchorCount = 0; };
// (#6929) A joined player's whole inventory cell layout: Inventory::kCells, 50 grid + 10 hotbar + off-hand.
constexpr int kNetInvCells = 61;
constexpr size_t kNetInvItemMax = 64, kNetInvDataMax = 255;
struct MsgInvLayout { struct Cell { std::string id; int64_t centi = 0; std::string data; }; std::vector<Cell> cells; };

void NetWrite(NetWriter& w, const MsgHello& m);
void NetWrite(NetWriter& w, const MsgWelcome& m);
void NetWrite(NetWriter& w, const MsgReject& m);
void NetWrite(NetWriter& w, const MsgBye& m);
void NetWrite(NetWriter& w, const MsgPing& m);
void NetWrite(NetWriter& w, const MsgPong& m);
void NetWrite(NetWriter& w, const MsgInputs& m);
void NetWrite(NetWriter& w, const MsgPlayerState& m);
void NetWrite(NetWriter& w, const MsgTerrainEdit& m);
void NetWrite(NetWriter& w, const MsgShower& m);
void NetWrite(NetWriter& w, const MsgRoster& m);
void NetWrite(NetWriter& w, const MsgLoadout& m);
void NetWrite(NetWriter& w, const MsgEditRequest& m);
void NetWrite(NetWriter& w, const MsgEditRefused& m);
void NetWrite(NetWriter& w, const MsgInventoryDelta& m);
void NetWrite(NetWriter& w, const MsgPartRequest& m);
void NetWrite(NetWriter& w, const MsgPartRefused& m);
void NetWrite(NetWriter& w, const MsgPlotEdit& m);
void NetWrite(NetWriter& w, const MsgChat& m);
void NetWrite(NetWriter& w, const MsgVoiceChat& m); // (#3134)
void NetWrite(NetWriter& w, const MsgSyncIndex& m);
void NetWrite(NetWriter& w, const MsgSyncWant& m);
void NetWrite(NetWriter& w, const MsgSyncData& m);
void NetWrite(NetWriter& w, const MsgSyncDone& m);
void NetWrite(NetWriter& w, const MsgResync& m);
void NetWrite(NetWriter& w, const MsgContraption& m);
bool NetRead(NetReader& r, MsgHello& m);
bool NetRead(NetReader& r, MsgWelcome& m);
bool NetRead(NetReader& r, MsgReject& m);
bool NetRead(NetReader& r, MsgBye& m);
bool NetRead(NetReader& r, MsgPing& m);
bool NetRead(NetReader& r, MsgPong& m);
bool NetRead(NetReader& r, MsgInputs& m);
bool NetRead(NetReader& r, MsgPlayerState& m);
bool NetRead(NetReader& r, MsgTerrainEdit& m);
bool NetRead(NetReader& r, MsgShower& m);
bool NetRead(NetReader& r, MsgRoster& m);
bool NetRead(NetReader& r, MsgLoadout& m);
bool NetRead(NetReader& r, MsgEditRequest& m);
bool NetRead(NetReader& r, MsgEditRefused& m);
bool NetRead(NetReader& r, MsgInventoryDelta& m);
bool NetRead(NetReader& r, MsgPartRequest& m);
bool NetRead(NetReader& r, MsgPartRefused& m);
bool NetRead(NetReader& r, MsgPlotEdit& m);
bool NetRead(NetReader& r, MsgChat& m);
bool NetRead(NetReader& r, MsgVoiceChat& m);
bool NetRead(NetReader& r, MsgSyncIndex& m);
bool NetRead(NetReader& r, MsgSyncWant& m);
bool NetRead(NetReader& r, MsgSyncData& m);
bool NetRead(NetReader& r, MsgSyncDone& m);
bool NetRead(NetReader& r, MsgResync& m);
bool NetRead(NetReader& r, MsgContraption& m);
void NetWrite(NetWriter& w, const MsgBakeWant& m);
bool NetRead(NetReader& r, MsgBakeWant& m);
void NetWrite(NetWriter& w, const MsgBakeData& m);
bool NetRead(NetReader& r, MsgBakeData& m);
void NetWrite(NetWriter& w, const MsgLeyGrid& m);
bool NetRead(NetReader& r, MsgLeyGrid& m);
void NetWrite(NetWriter& w, const MsgAnimals& m);
bool NetRead(NetReader& r, MsgAnimals& m);
void NetWrite(NetWriter& w, const MsgAnimalHit& m);
bool NetRead(NetReader& r, MsgAnimalHit& m);
void NetWrite(NetWriter& w, const MsgDamage& m);
void NetWrite(NetWriter& w, const MsgCreatureFx& m);
bool NetRead(NetReader& r, MsgCreatureFx& m);
void NetWrite(NetWriter& w, const MsgFire& m);
bool NetRead(NetReader& r, MsgFire& m);
bool NetRead(NetReader& r, MsgDamage& m);
void NetWrite(NetWriter& w, const MsgTrapFx& m);   // (#3945)
bool NetRead(NetReader& r, MsgTrapFx& m);
void NetWrite(NetWriter& w, const MsgVitals& m);
bool NetRead(NetReader& r, MsgVitals& m);
void NetWrite(NetWriter& w, const MsgUseItem& m);
bool NetRead(NetReader& r, MsgUseItem& m);
void NetWrite(NetWriter& w, const MsgStudy& m);
bool NetRead(NetReader& r, MsgStudy& m);
void NetWrite(NetWriter& w, const MsgRiftRequest& m);
bool NetRead(NetReader& r, MsgRiftRequest& m);
void NetWrite(NetWriter& w, const MsgRiftResult& m);
bool NetRead(NetReader& r, MsgRiftResult& m);
void NetWrite(NetWriter& w, const MsgRiftState& m);
bool NetRead(NetReader& r, MsgRiftState& m);
void NetWrite(NetWriter& w, const MsgRitualRequest& m);
bool NetRead(NetReader& r, MsgRitualRequest& m);
void NetWrite(NetWriter& w, const MsgRitualResult& m);
bool NetRead(NetReader& r, MsgRitualResult& m);
void NetWrite(NetWriter& w, const MsgGlyphCast& m);
bool NetRead(NetReader& r, MsgGlyphCast& m);
void NetWrite(NetWriter& w, const MsgBedUse& m);
bool NetRead(NetReader& r, MsgBedUse& m);
void NetWrite(NetWriter& w, const MsgGraves& m);
void NetWrite(NetWriter& w, const MsgQuestBook& m);
bool NetRead(NetReader& r, MsgQuestBook& m);
void NetWrite(NetWriter& w, const MsgTeamStore& m);
bool NetRead(NetReader& r, MsgTeamStore& m);
void NetWrite(NetWriter& w, const MsgMapPin& m);
bool NetRead(NetReader& r, MsgMapPin& m);
void NetWrite(NetWriter& w, const MsgResearchQueue& m);
bool NetRead(NetReader& r, MsgResearchQueue& m);
void NetWrite(NetWriter& w, const MsgAssembleRequest& m);
bool NetRead(NetReader& r, MsgAssembleRequest& m);
void NetWrite(NetWriter& w, const MsgCraftRequest& m);
bool NetRead(NetReader& r, MsgCraftRequest& m);
void NetWrite(NetWriter& w, const MsgMachineAction& m);
bool NetRead(NetReader& r, MsgMachineAction& m);
void NetWrite(NetWriter& w, const MsgMachineView& m);
bool NetRead(NetReader& r, MsgMachineView& m);
void NetWrite(NetWriter& w, const MsgMachineStates& m);
bool NetRead(NetReader& r, MsgMachineStates& m);
void NetWrite(NetWriter& w, const MsgBeltSnapshot& m);
bool NetRead(NetReader& r, MsgBeltSnapshot& m);
void NetWrite(NetWriter& w, const MsgBeltSteps& m);
bool NetRead(NetReader& r, MsgBeltSteps& m);
void NetWrite(NetWriter& w, const MsgBeltResync& m);
bool NetRead(NetReader& r, MsgBeltResync& m);
void NetWrite(NetWriter& w, const MsgTeamState& m);
bool NetRead(NetReader& r, MsgTeamState& m);
void NetWrite(NetWriter& w, const MsgPlantAction& m);
bool NetRead(NetReader& r, MsgPlantAction& m);
void NetWrite(NetWriter& w, const MsgPlants& m);
bool NetRead(NetReader& r, MsgPlants& m);
void NetWrite(NetWriter& w, const MsgFarmFields& m);
bool NetRead(NetReader& r, MsgFarmFields& m);
void NetWrite(NetWriter& w, const MsgDropItems& m);
bool NetRead(NetReader& r, MsgDropItems& m);
void NetWrite(NetWriter& w, const MsgCreativeGive& m);
bool NetRead(NetReader& r, MsgCreativeGive& m);
void NetWrite(NetWriter& w, const MsgSetGem& m);
bool NetRead(NetReader& r, MsgSetGem& m);
void NetWrite(NetWriter& w, const MsgClaims& m);
bool NetRead(NetReader& r, MsgClaims& m);
void NetWrite(NetWriter& w, const MsgSkillState& m);
bool NetRead(NetReader& r, MsgSkillState& m);
void NetWrite(NetWriter& w, const MsgMagicState& m);
bool NetRead(NetReader& r, MsgMagicState& m);
void NetWrite(NetWriter& w, const MsgSkillSlot& m);
bool NetRead(NetReader& r, MsgSkillSlot& m);
void NetWrite(NetWriter& w, const MsgGearBench& m);
bool NetRead(NetReader& r, MsgGearBench& m);
void NetWrite(NetWriter& w, const MsgArmourOp& m); // (#3345)
bool NetRead(NetReader& r, MsgArmourOp& m);
void NetWrite(NetWriter& w, const MsgArmourWorn& m);
void NetWrite(NetWriter& w, const MsgInvLayout& m); // (#6929)
bool NetRead(NetReader& r, MsgInvLayout& m);
void NetWrite(NetWriter& w, const MsgPickupRules& m); // (#5637)
bool NetRead(NetReader& r, MsgArmourWorn& m);
bool NetRead(NetReader& r, MsgPickupRules& m);
void NetWrite(NetWriter& w, const MsgSkillSpend& m);
bool NetRead(NetReader& r, MsgSkillSpend& m);
void NetWrite(NetWriter& w, const MsgTomeUnlock& m);
bool NetRead(NetReader& r, MsgTomeUnlock& m);
void NetWrite(NetWriter& w, const MsgResearchSpend& m);
bool NetRead(NetReader& r, MsgResearchSpend& m);
void NetWrite(NetWriter& w, const MsgTomePages& m);
bool NetRead(NetReader& r, MsgTomePages& m);
void NetWrite(NetWriter& w, const MsgFocusEdit& m);
bool NetRead(NetReader& r, MsgFocusEdit& m);
void NetWrite(NetWriter& w, const MsgFocusSlot& m);
bool NetRead(NetReader& r, MsgFocusSlot& m);
void NetWrite(NetWriter& w, const MsgSpellLibraryEdit& m);
bool NetRead(NetReader& r, MsgSpellLibraryEdit& m);
void NetWrite(NetWriter& w, const MsgSpellLibrary& m);
bool NetRead(NetReader& r, MsgSpellLibrary& m);
void NetWrite(NetWriter& w, const MsgCastRequest& m);
bool NetRead(NetReader& r, MsgCastRequest& m);
void NetWrite(NetWriter& w, const MsgCastResult& m);
bool NetRead(NetReader& r, MsgCastResult& m);
void NetWrite(NetWriter& w, const MsgSpellFx& m);
bool NetRead(NetReader& r, MsgSpellFx& m);
void NetWrite(NetWriter& w, const MsgCaveGasBlast& m);
bool NetRead(NetReader& r, MsgCaveGasBlast& m);
void NetWrite(NetWriter& w, const MsgChargeFx& m);
bool NetRead(NetReader& r, MsgChargeFx& m);
void NetWrite(NetWriter& w, const MsgTradeRequest& m);
bool NetRead(NetReader& r, MsgTradeRequest& m);
void NetWrite(NetWriter& w, const MsgTradeResult& m);
bool NetRead(NetReader& r, MsgTradeResult& m);
void NetWrite(NetWriter& w, const MsgWallet& m); // (#5643)
bool NetRead(NetReader& r, MsgWallet& m);
void NetWrite(NetWriter& w, const MsgFluidStamp& m); // (#333)
bool NetRead(NetReader& r, MsgFluidStamp& m);
void NetWrite(NetWriter& w, const MsgFluidMismatch& m);
bool NetRead(NetReader& r, MsgFluidMismatch& m);
void NetWrite(NetWriter& w, const MsgFluidResyncWant& m);
bool NetRead(NetReader& r, MsgFluidResyncWant& m);
void NetWrite(NetWriter& w, const MsgFluidState& m);
bool NetRead(NetReader& r, MsgFluidState& m);
void NetWrite(NetWriter& w, const MsgTreePlants& m); // (#4325)
bool NetRead(NetReader& r, MsgTreePlants& m);
void NetWrite(NetWriter& w, const MsgBarterRequest& m);   // (#3781)
bool NetRead(NetReader& r, MsgBarterRequest& m);
void NetWrite(NetWriter& w, const MsgBarterResult& m);
bool NetRead(NetReader& r, MsgBarterResult& m);
void NetWrite(NetWriter& w, const MsgCaravanState& m);  // (#3781)
bool NetRead(NetReader& r, MsgCaravanState& m);
void NetWrite(NetWriter& w, const MsgForgeAction& m);  // (#1613)
bool NetRead(NetReader& r, MsgForgeAction& m);
void NetWrite(NetWriter& w, const MsgForgeState& m);   // (#1613)
bool NetRead(NetReader& r, MsgForgeState& m);
void NetWrite(NetWriter& w, const MsgSettlerState& m);  // (#5576)
bool NetRead(NetReader& r, MsgSettlerState& m);
void NetWrite(NetWriter& w, const MsgRecruit& m);
bool NetRead(NetReader& r, MsgRecruit& m);
void NetWrite(NetWriter& w, const MsgRecruitResult& m);
bool NetRead(NetReader& r, MsgRecruitResult& m);
void NetWrite(NetWriter& w, const MsgHitResult& m);    // (#3391)
bool NetRead(NetReader& r, MsgHitResult& m);
void NetWrite(NetWriter& w, const MsgRockTugState& m); // (#1279)
bool NetRead(NetReader& r, MsgRockTugState& m);
void NetWrite(NetWriter& w, const MsgFlareThrow& m);   // (#2079)
bool NetRead(NetReader& r, MsgFlareThrow& m);
void NetWrite(NetWriter& w, const MsgFluidAction& m);
bool NetRead(NetReader& r, MsgFluidAction& m);
bool NetRead(NetReader& r, MsgGraves& m);
void NetWrite(NetWriter& w, const MsgPlayerSnapshot& m);
// lookup(session, baseSeq, out): the state of that player received in snapshot baseSeq (false: unknown - the entry can't be
// decoded and the read fails). Without one (validation), deltas decode against zeros.
bool NetRead(NetReader& r, MsgPlayerSnapshot& m, const std::function<bool(uint32_t, uint32_t, PlayerStateQ&)>& lookup = nullptr);
// A message's id (the first byte; NetMsg::Count if empty or unknown).
NetMsg NetPeek(const std::vector<uint8_t>& bytes);
bool NetWellFormed(const std::vector<uint8_t>& bytes); // (#349) its reader accepts it (snapshot deltas decode against zeros)

// --test-netproto: every message round-trips field for field; 20000 random and truncated buffers never crash a
// reader and never read as valid when cut short. Prints PASS/FAIL; no network needed.
bool NetProto_Test();

#endif
