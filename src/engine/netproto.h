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
#include <functional>
#include <vector>

constexpr uint32_t kNetProtocol = 172;// 1 was the text "join" of #311; 5: world time in Welcome and Pong (#339); 6 (unused); 7: world-gen settings in Welcome (#757); 8: terrain edit requests, refusals, inventory deltas (#329); 9: chat (#326); 10: building (#330); 11 is #776's; 12: player snapshots, delta-coded against acked states (#769); 13: animals (#334); 14: animal actions, damage to a player (#334); 15 (unused); 16: server-side survival (#337); 17: the suit colour in the loadout (#341); 18: beds (#800); 19: graves (#804); 20: the player id (UUID) in the hello (#346); 21: team quest books (#338); 22: crafting on the server (#338); 23: machines on the server (#332); 24 is #604's; 25: crafting from nearby chests, cursor takes (#854); 26 is #604's; 27: plants and farming (#335); 28: claim refusals (#343); 29: MachineAction 8, insert into one chest slot, 9: take some of an item from a chest (#862, landed after 30); 30: claim banners, the claims list (#343); 31: dropped piles in Graves, DropItems, CreativeGive (#865, #866); 32: recursive flag in CraftRequest (#946); 33: SkillState, the player's skills from the server, and SkillSpend (#920); 34: edit kind Till and the till flag (#1085); 35: a campfire's fire in MachineView (#1103); 36: the research lab part types in NetPart (#1193); 37: the magic machines (research table, mana siphon, mana dynamo) in NetPart (#1252); 38: Act bits LockOn and Dodge before MagicSight (#1216, #1218); 39: CreatureFx, creature shots and events to clients (#1343, #1364); 40: TeamState members' session and last seen, the team's claim budget and allies (#828); 41 is the Ladder part's (UI/UX); 42: the alchemy part types (distillery, essence tank, cauldron) in NetPart (#1254); 43: the Ladder part type, after the alchemy ones (#1105; 41 was its number before alchemy merged first); 44: the ladder (#1271): part types in NetPart, assembler mode in MachineView; 45: per-item data in InventoryDelta (#1446); 46: per-slot data in MachineView, data in MachineAction (#1446 step 2b); 47: output-slot data in MachineView (#1446 step 2c); 48: SetGem, a gem set in a composed copy (#1219); 49: heavy and from-behind flags in AnimalHit (#1509); 50: the lathe and wiremill part types in NetPart (#1614); 51: the multiblock part types (controller, casing, hatch) in NetPart (#1429); 52: multiblock forming (NetPartOp Form, the formed flag) (#1429); 53: a creative flyer's pose in each input step (#1922); 54: the trip hammer and mixer part types in NetPart (#1734); 55: the rotary sieve part type (#1734); 56: the rotary pump part type (#1734); 57: TeamStore, the team's progression store to its members (#1886); 58 (unused, was #2047's first number); 59: belt sync, BeltSnapshot, BeltSteps, BeltResync (#1735); 60: the ruin cache part type in NetPart, MachineAction 13 opens a cache (#2072); 61: staging and ladder merged (sync, #2097); 62: a drill's statuses in MachineView (no deposit, depleted, too close, #2071); 63: the borehole rig part types in NetPart, a drill's units left in MachineView (#2071); 64 (on neither base); 65: MapPin and ResearchQueue, a client's map pins and research queue changes for its team (#1886); 66: MachineAction 14 and the alternate recipe (#2169, staging); 67: staging and ladder merged again (sync, #2103); 68: belt runs laid and taken up from a client, NetPartOp BeltAdd and BeltRemove (#2054, ladder); 69: ladder with #2054 merged into the sync (#2103); 70: staging's erosion bake download (#998); 71: MachineAction 15 an assembler's mode, 16 a recipe pick (were 11, 12: the dungeon's vault and lever codes, #2326); 72: the ladder merged into staging, with the erosion bake download (#2381); 73 is #2169's (ruin caches); 74: MagicState, a player's magic state (sight, pool, studies, potions) to its owner (#2400); 75: a machine's alternate recipe in MachineView, MachineAction 14 chooses it (#2169; its numbers 66 then 73 were taken before it merged); 76-78 are other open PRs'; 79: TomeUnlock and TomePages, the team's tome pages owned by the server (#2592; NetMsg 58, 59); 80: Fire, a joined player's throw or shot, and players' shot kinds in CreatureFx (#1222); 81: the mana mixer and infusion coil part types in NetPart (#2393); 82: MachineAction 17, a phial or full jar used on an alchemy vessel (#1400); 83: the shrine part type in NetPart (#2402; was 76); 84: FocusEdit and FocusSlot, a focus's spell programs inscribed by a client and sent to its owner (#2595); 85: the run line of a watched alchemy vessel in MachineView (#1401; was 78 then 84); 86: VoxelMaterial ManaField (20) in the terrain delta materials (#2581); 87: CastRequest, CastResult and SpellFx, a joined player's spell cast on the server and its effects to the clients (#2597; NetMsg 62-64); 88: the hatch part type in NetPart, its open bit in the part material, MachineAction 18 swings it (#1275); 89: Welcome's difficulty may be 3 (Easy, appended after hard; the layout is unchanged, an older client would refuse the range, #3278); 94: Fire carries the held cell (the launcher copy that fires), so the host picks the right one of two same-id copies (#3397; 90-93 are other open PRs'; 95 was reserved for #3405, which became 101); 96: SkillSlot, a joined player's keystone slot or unslot, checked by the server (#3377; NetMsg 65); 99: GearBench, a joined player's salvage or bench affix, checked by the server (#3353; NetMsg 66); 100: Fire and AnimalHit carry the held copy as its record (item + data) in place of Fire's cell hint, so the host picks the right one of two same-id copies (#3472); 101: NetPartOp Micro, microblock edits as boxes of bits in part requests and plot edits (#3405; was reserved as 93, then 95, 97, 98: 99 and 100 landed first); 102: GearBench ops 3 and 4, a joined player's reforge (reroll the affixes, raise the rarity by one), checked by the server like ops 1 and 2 (#3354); 103: GearBench op 5, affix transfer, carries a second record (the target copy: item2 + data2 after the affix field), checked by the server (#3354); 104: MsgGearBench op 6, one socket added at the gear bench, checked by the server like ops 1 and 2; the range check is the only change, the layout is unchanged (#3354); 105: MachineStates carries the anvil workpieces of a plot (part, item name), so a joined client draws the piece on its anvil (#3913); 107: MachineStates carries the stalled and unpowered parts of a plot, so a joined client shows the same stall and unpowered reasons as the host (#3914); 108: MsgInput.aboard, a rider's seat pose in each input step (the fly pose fields carry it; #3701); 109: the valley roof part type in NetPart (#3727); 110: MsgInventoryDelta.fresh and MachineView.inFresh (food freshness, #3906) and TrapFx, a dungeon trap event (NetMsg 67, #3945; both under #3907); 112: ArmourOp and ArmourWorn (NetMsg 68, 69; armour worn by joined players, #3345), MsgDamage dealt, type, extraType, extraAmount, outcome (#3907) and knockX, knockY, knockZ, hitFx (the shove and the hit feel, #3907), CaveGasBlast (NetMsg 70; a methane pocket set off, #3907); 113: MsgDamage.status, the status effect a creature hit brings to a joined player (#4021; under #3907); 116: MachineAction 19, a milestone hand-in at a lab the host runs on the requester's inventory and team (#3770; under #3907; 114, 115 are other open PRs'); 117: the belt snapshot decoder's bound rises from Belt to Tube, a tube run crosses the wire (encoder and layout unchanged; #1695); 120: MachineStates carries each working part's work-rate percent (0..100) parallel to working (#4211); 121: TradeRequest and TradeResult, a joined player's trade with an NPC trader, validated by the host (#4032; NetMsg 71, 72; under #3907); 123: the five fluid lockstep messages FluidStamp, FluidMismatch, FluidResyncWant, FluidState, FluidAction (NetMsg 73-77) and MsgTerrainEdit.fluidTick (#333; 122 is #3340's); 125: the LaunchPad part type in NetPart (appended before Count; the layout is unchanged) (#4326); 126: Fluid::StateHash is a fold of cached per-brick hashes, so the value in FluidStamp differs from 125's for the same state; no layout change (#4883); 127: TreePlants, the planted trees (NetMsg 78): a full snapshot to a joining client and the changes after (#4325); 129: building-generator part types Slab2..Board in NetPart, before the LaunchPad (#3244; was 124, then 89, then 91, then 97, then 110, then 111, then 112, then 114, then 118, then 119, then 126, then 127, then 128; LaunchPad is 125 and now follows Board); 130: FlareThrow, a host's thrown flare to clients on its body (#2079; NetMsg 79; was 128); 132: BarterRequest and BarterResult (NetMsg 80, 81), a joined player\'s trade with the visiting caravan, checked by the host (#3781; under #3907); 134: CaravanState (NetMsg 82), the visiting caravan's visit, stand and stock to joined clients (#3781; 133 is other open PRs'); 135: ForgeAction and ForgeState (NetMsg 83, 84): a joined player's anvil strokes replayed by the host, and the forge session sent back to the player watching the anvil (#1613); 136: the station module part types (StationHabitat, StationStorage, StationPower, DockingPort) in NetPart, appended before Count (#1275; the layout is unchanged); 139: MachineView carries a rotation machine's RPM, status, speed and stress, for a joined client's look-at panel (#3949; 137, 138 are other open branches'); 141: VoiceChat, proximity voice packets relayed by the host (#3134; NetMsg 87; 137, 138, 140 are other open PRs'); 144: the TreeFarm part type in NetPart, appended before Count (#4325; the layout is unchanged; 137, 138, 142, 143 are other open branches'); 147: MsgDamage.shot, which creature shot hit a joined player, and MsgDamage.hitFx 4, a creature's strike that missed (#3907; was 143 before staging passed it; 145 and 146 are other branches'); 148: PlantAction action 4, a joined player plants a sapling at a ground point, checked by the host (#5305; the range check is the only change, the layout is unchanged; was 145 before staging passed it); 149: Study, a joined player's study with the magic sight, checked and counted by the server (#5327; NetMsg 88; was 142, then 146, before staging passed it); 151: MsgTerrainEdit.maxTier, a spell dig's pickaxe tier limit (#2788; 149 is Study's, 150 is feat/contraption-bearing-3839's); 153: RitualRequest and RitualResult, a joined player's ritual judged and run by the server (#5443; NetMsg 89, 90; 150 and 152 are other open PRs'); 157: GlyphCast (NetMsg 92), a joined player's drawn or picked glyph, read and judged by the server, and MsgRitualResult.glyph (#5443; 154 to 156 and NetMsg 91 are other branches'); 158: a new plot's heading in MsgPartRequest (plot 0) and MsgPlotEdit NewPlot (#5128; 152-157 are other open branches'); 172 (provisional): RiftRequest, RiftResult and RiftState (NetMsg 94-96), a joined player's rift repair and travel (#3859; 159-171 are other branches')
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
    VoiceChat = 87,     // either way (#3134): one 20 ms Opus frame, unreliable; the host relays it to players within kNetVoiceRangeM (85, 86 are other open PRs')
    Study = 88,         // client -> server (#5327): a finished study with the magic sight; the server finds the target itself and counts it (85, 86 are other open PRs')
    RitualRequest = 89, // client -> server (#5443): start a ritual; the server takes the site, the cost and the gates from its own copy of the player
    RitualResult = 90,  // server -> client (#5443): its answer, done or refused, with the line to show
    GlyphCast = 92,     // client -> server (#5443): a drawn or picked glyph; the server reads it and answers with RitualResult (91 is another branch's)
    RiftRequest = 94,  // client -> server (#3859): repair a rift end, or travel from it
    RiftResult = 95,   // server -> client (#3859): its answer
    RiftState = 96,    // server -> client (#3859): the rift ends whose arch was built, and which are repaired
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
enum class NetReject : uint8_t { Protocol = 1, Build, Password, Full, Banned, NameTaken, Malformed };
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
struct MsgCraftRequest { uint32_t recipe = 0; std::string output; uint8_t count = 1; bool useChests = false; bool recursive = false; }; // recursive (#946): the server plans and crafts the missing intermediates first (#928) // useChests (#854): what the inventory lacks, from the chests near the player // #338 (output: a check that both sides mean the same recipe)
// #332. action: 1 insert item (count), 2 insert all it takes, 3 insert fuel (item, count), 4 extract the outputs,
// 5 take one slot (slot, which: 0 inputs, 1 outputs, 2 fuel), 6 watch (its screen opened), 7 unwatch.
// The highest action the reader takes (8-16: machineact.h, which asserts its codes fit; 14 is staging's alternate recipe, #2169; #2326: 11/12 were both the assembler's and the dungeon's; 19: a milestone hand-in at a lab, #3770).
constexpr int kNetMachineActionMax = 19;
struct MsgMachineAction { uint64_t body = 0; uint32_t plot = 0; int32_t part = -1; uint8_t action = 0; std::string item; uint16_t count = 0; uint8_t slot = 0, which = 0; std::string data; }; // data (#1446 2b): insert that one item (actions 1, 8)
struct MsgMachineView { uint64_t body = 0; uint32_t plot = 0; int32_t part = -1; MachineView view; };
struct MsgMachineStates { uint64_t body = 0; uint32_t plot = 0; std::vector<int32_t> working; std::vector<std::pair<int32_t, std::string>> anvils; std::vector<int32_t> stalled, unpowered; std::vector<uint8_t> rates; }; // (#3913) anvils: (part, the item name of the piece the anvil shows); (#3914) stalled: parts stopped for a reason (not idle, not working, not no-load), unpowered: those of them stopped for no power; (#4211) rates: working parts' percents (0..100), parallel to working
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
struct MsgSkillSpend { std::string perk; }; // (#920) a perk id (skills.txt)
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
constexpr size_t kMaxTomePageId = 32, kMaxTomePages = 128; // (#2592) a page id's length, and the pages one TomePages carries
constexpr size_t kMaxFocusItemId = 32, kMaxFocusProgram = 400, kFocusSlots = 6; // (#2595) focus item id, program length, and slots
struct MsgTomeUnlock { std::string page; }; // (#2592) a page id (tome.txt), at most kMaxTomePageId characters
struct MsgTomePages { uint32_t version = 0; std::vector<std::string> pages; }; // (#2592) the team's whole set of written pages, and the set's version
struct MsgFocusEdit { std::string item; uint32_t book = 0; uint8_t slot = 0; std::string program; }; // (#2595) inscribe a spell program into a slot of a focus
struct MsgFocusSlot { uint32_t book = 0; uint8_t slot = 0; std::string program; }; // (#2595) one slot of a focus book: the program, as the server keeps it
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
// (#4032) Trade: a joined client's accepted trade goes to the host as a command; the host re-validates
// it against the trader's stock and answers.
struct MsgTradeRequest { uint32_t reqId = 0; uint8_t side = 0; std::string item; int64_t qty = 0; int64_t price = 0; };
struct MsgTradeResult { uint32_t reqId = 0; bool applied = false; std::string reason; }; // reason empty when applied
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
struct MsgBarterResult { uint32_t reqId = 0; bool applied = false; std::string reason; int64_t copper = 0; }; // (#3781) copper: the player's ledger after
// (#1613 slice 4) A joined smith at an anvil. op 1: one stroke (stroke 0..4 = ForgeStroke, x 0..11, y 0..7, dx and dy -1..1);
// 2: the piece is done; 3: Quick forge on, 4: off; 5: one strike of a Quick forge. Never a skill cap or a hammer: the host reads
// the player's own Smithing level and held hammer. ForgeState: active 0 = no session on that anvil (the grid fields are then 0).
constexpr int kNetForgeCells = 96; // kForgeW * kForgeH (forge.h)
struct MsgForgeAction { uint64_t body = 0; uint32_t plot = 0; int32_t part = -1; uint8_t op = 0, stroke = 0; int8_t x = 0, y = 0, dx = 0, dy = 0; };
struct MsgForgeState {
    uint64_t body = 0; uint32_t plot = 0; int32_t part = -1;
    bool active = false, quick = false, finished = false;
    std::string pattern;                  // the pattern's id (forge_patterns.txt)
    std::vector<uint8_t> h;               // kNetForgeCells heights 0..3 when active
    uint16_t heat = 0;                    // permille 0..1000
    uint32_t tick = 0, strokes = 0, waste = 0, reheats = 0, inputUnits = 0;
    uint8_t anvilCap = 0, metalTier = 1;  // anvilCap 75..130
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

struct MsgRoster { struct Entry { uint32_t session = 0; std::string name; }; std::vector<Entry> players; }; // everyone online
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
struct MsgInventoryDelta { std::string item; double amount = 0.0; std::string data, newData; int64_t fresh = -1; /* (#3906) ticks the added stack stays fresh (Inventory::spoil); -1: untracked, the client computes it from shelf days */ };
// Building (#330): as terrain edits. The client asks to place a part (into a plot, or a new plot anchored at a body-local
// point) or to break one; the server checks reach, the part, its room and its cost on that player's inventory, applies
// it, refunds or charges (InventoryDelta), and sends PlotEdits to everyone in its order. A new plot comes first as its
// own PlotEdit with the server's id and the exact float anchor, so every client makes the same plot.
struct NetPart { uint8_t type = 0; int32_t x = 0, y = 0, z = 0; uint8_t orient = 0, material = 0; }; // a Part (plots.h)
// (#1429 PR 3) Form: a multiblock controller (partIndex) is formed (formed = 1) or unformed (0). As a request the wrench's
// ask (formed = 1; the server checks the structure); as a PlotEdit the server's verdict, for everyone.
// (#2054) BeltAdd: a belt run laid in the plot (the request's id is 0; the PlotEdit carries the id the server gave it);
// BeltRemove: the belt with that id taken up.
enum class NetPartOp : uint8_t { Place = 0, Remove = 1, NewPlot = 2, Form = 3, BeltAdd = 4, BeltRemove = 5, Micro = 6, Count };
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
struct NetBelt { uint32_t id = 0; std::string material; std::vector<int32_t> points; };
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
    NetBelt belt;                     // BeltAdd, BeltRemove (#2054)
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
    NetBelt belt;                     // BeltAdd, BeltRemove (#2054)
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
// #998: the erosion bake file, shipped to a joining client in order on the reliable channel.
constexpr size_t kBakePiece = 64 * 1024;             // bytes a data message
constexpr uint64_t kBakeMaxBytes = 256ull << 20;     // a larger "bake" is refused (a real one is ~40 MB)
struct MsgBakeWant { uint64_t hash = 0; };
struct MsgBakeData { uint64_t hash = 0, offset = 0, total = 0; std::vector<uint8_t> bytes; };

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
void NetWrite(NetWriter& w, const MsgBakeWant& m);
bool NetRead(NetReader& r, MsgBakeWant& m);
void NetWrite(NetWriter& w, const MsgBakeData& m);
bool NetRead(NetReader& r, MsgBakeData& m);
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
bool NetRead(NetReader& r, MsgArmourWorn& m);
void NetWrite(NetWriter& w, const MsgSkillSpend& m);
bool NetRead(NetReader& r, MsgSkillSpend& m);
void NetWrite(NetWriter& w, const MsgTomeUnlock& m);
bool NetRead(NetReader& r, MsgTomeUnlock& m);
void NetWrite(NetWriter& w, const MsgTomePages& m);
bool NetRead(NetReader& r, MsgTomePages& m);
void NetWrite(NetWriter& w, const MsgFocusEdit& m);
bool NetRead(NetReader& r, MsgFocusEdit& m);
void NetWrite(NetWriter& w, const MsgFocusSlot& m);
bool NetRead(NetReader& r, MsgFocusSlot& m);
void NetWrite(NetWriter& w, const MsgCastRequest& m);
bool NetRead(NetReader& r, MsgCastRequest& m);
void NetWrite(NetWriter& w, const MsgCastResult& m);
bool NetRead(NetReader& r, MsgCastResult& m);
void NetWrite(NetWriter& w, const MsgSpellFx& m);
bool NetRead(NetReader& r, MsgSpellFx& m);
void NetWrite(NetWriter& w, const MsgCaveGasBlast& m);
bool NetRead(NetReader& r, MsgCaveGasBlast& m);
void NetWrite(NetWriter& w, const MsgTradeRequest& m);
bool NetRead(NetReader& r, MsgTradeRequest& m);
void NetWrite(NetWriter& w, const MsgTradeResult& m);
bool NetRead(NetReader& r, MsgTradeResult& m);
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
