#pragma once

// A player's actions on a machine (#332): in single player straight into the factory, as before; in a joined game a
// request to the server (gMachineRequest, NetMsg MachineAction), which owns the machines and the player's inventory and
// answers with inventory deltas. The UI calls these instead of Factory::Insert / Extract / TakeSlot / ... for what the
// player does (world generation and tests still call the factory directly).

#include <cstdint>
#include <functional>
#include <string>
#include "netproto.h"

// The caller has already taken `count` of `item` out of the inventory (or off the cursor), as before. Joined: it is
// given back here and the server takes it out of the inventory it keeps (the delta then removes it here too).
void MachineAct_Insert(uint64_t bodyId, uint32_t plotId, int part, const std::string& item, int count, bool fuel = false, int centi = 0, const std::string& data = {}, int64_t fresh = -1); // centi (#1102): a fraction more (a local chest keeps it) // fresh (#3802): ticks the sending stack carries, -1 = untracked
void MachineAct_Extract(uint64_t bodyId, uint32_t plotId, int part);
void MachineAct_SetFire(uint64_t bodyId, uint32_t plotId, int part, bool lit); // (#1103) light or put out a campfire. Joined: action 10.
void MachineAct_SetMode(uint64_t bodyId, uint32_t plotId, int part, int mode); // (#1271 L6c) an assembler: 0 assembles, 1 disassembles. Joined: action 11.
void MachineAct_SetPick(uint64_t bodyId, uint32_t plotId, int part, const std::string& item); // (#1271 L6c) a machine's recipe choice ("": any). Joined: action 12.
// (#862) As Insert, into one storage slot of a chest (a machine routes it as Insert does). Joined: action 8.
void MachineAct_InsertSlot(uint64_t bodyId, uint32_t plotId, int part, const std::string& item, int count, int slot, int centi = 0, const std::string& data = {}, int64_t fresh = -1); // data (#1446): that one item, record and all; fresh (#3802): ticks the stack carries, -1 = untracked
// (#862) `count` of item out of a chest into the inventory (the scroll wheel's pull). Joined: action 9.
void MachineAct_Take(uint64_t bodyId, uint32_t plotId, int part, const std::string& item, int count);
// One slot of a machine's screen: to the inventory, or (cursorCount >= 0) onto the cursor (0: all). Joined: always to the
// inventory for now.
void MachineAct_TakeSlot(uint64_t bodyId, uint32_t plotId, int part, int slot, int which, int cursorCount = -1);
bool MachineAct_Remote();                         // a joined game: actions go to the server
void MachineAct_Update();                        // once a frame (#854: a joined client's cursor takes, once their items arrive)
// (#866) `count` of item is coming into the inventory from the server (a creative take): move it onto the cursor once its
// delta has brought it (as the cursor takes above).
void MachineAct_ExpectOnCursor(const std::string& item, int count);
int MachineAct_CursorMoves();                    // (#854 tests) cursor takes completed (the items moved onto the cursor)

// (#1684) MsgMachineAction codes for a dungeon's parts (not machines): the host unlocks a vault door (taking a dungeon_key
// from the requester) or pulls a lever, and sends the part changes to everyone.
constexpr int kMachineActUnlockVault = 11, kMachineActPullLever = 12;
// (#2072) A ruin cache, its hold done: the host opens it (spending the requester's power cell, as its kind needs), rolls,
// gives the parts, marks it opened for everyone and sends the requester the result lines.
constexpr int kMachineActOpenCache = 13;
// (#2072) The alternate recipe a machine runs first (item: its id, "" the base recipes); the host checks the requester's
// team has it.
constexpr int kMachineActChooseAlt = 14;
void MachineAct_SetAlt(uint64_t bodyId, uint32_t plotId, int part, const std::string& id);
// (#1271 L6c, #2326) An assembler's mode (count: 0 assembles, 1 disassembles) and a machine's recipe pick (item: an output
// one of its recipes makes, "" any). 14 is staging's alternate recipe (#2169).
constexpr int kMachineActAssemblerMode = 15, kMachineActPickRecipe = 16;
// (#1400) A phial or a full jar used on an alchemy vessel (item: what the requester holds): the host fills, pours and sends
// the inventory deltas; its refusal comes back as a chat line.
constexpr int kMachineActPhial = 17;
// (#1275) A station hatch opened or shut: the host flips its open bit (the requester must be within reach) and sends the part edits.
constexpr int kMachineActToggleHatch = 18;
// (#3770/#3907) A milestone hand-in at a lab: the host runs it on the requester's inventory and team and sends the completed lines back as chat.
constexpr int kMachineActHandIn = 19;
// (#3839) E on a contraption drive: the host engages it, or releases it; its answer is a chat line.
constexpr int kMachineActDrive = 20;
// (#1311) A hand crank held: the host keeps it turning (the client repeats it while RMB is down).
constexpr int kMachineActCrank = 21;
// Seconds between a held crank's requests: under the host's 0.3 s hold, and under NetGuard's MachineAction rate (8/s).
constexpr double kCrankSendEvery = 0.2;
static_assert(kMachineActCrank <= kNetMachineActionMax, "widen kNetMachineActionMax (netproto.h) for the new machine action");
// MsgMachineAction's reader refuses an action above kNetMachineActionMax (netproto.h): widen it with a new action.
static_assert(kMachineActHandIn <= kNetMachineActionMax, "widen kNetMachineActionMax (netproto.h) for the new machine action");
static_assert(kMachineActPhial == kMachineActPickRecipe + 1 && kMachineActToggleHatch == kMachineActPhial + 1 && kMachineActHandIn == kMachineActToggleHatch + 1, "machine action codes must not overlap");
static_assert(kMachineActChooseAlt == kMachineActOpenCache + 1 && kMachineActAssemblerMode == kMachineActChooseAlt + 1, "machine action codes must not overlap");

// Set while joined (main.cpp): body is the local Planetoid id; action as MsgMachineAction.
inline std::function<void(uint64_t bodyId, uint32_t plotId, int part, int action, const std::string& item, int count, int slot, int which)> gMachineRequest;
// (#1446 2b) Inserting one item with its own record (action 1: a machine, 8: a chest slot): the server takes exactly that item.
inline std::function<void(uint64_t bodyId, uint32_t plotId, int part, int action, const std::string& item, int slot, const std::string& data)> gMachineInsertData;
// (#1324) an insert with a fraction (hundredths) more, into a chest (actions 1, 8). Set while joined.
inline std::function<void(uint64_t bodyId, uint32_t plotId, int part, int action, const std::string& item, int count, int slot, int centi)> gMachineInsertFraction;
// (#1613 slice 4) Set while joined: a smith's request at an anvil (MsgForgeAction: op 1 stroke (stroke, x, y, dx, dy), 2 finish, 3 / 4 Quick forge on / off, 5 strike).
inline std::function<void(uint64_t bodyId, uint32_t plotId, int part, int op, int stroke, int x, int y, int dx, int dy)> gForgeRequest;
