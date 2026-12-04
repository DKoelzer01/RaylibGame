---
id: ui-ux.net-protocol
title: The wire protocol - NetMsg, NetWriter/NetReader, kNetProtocol, NetId
kind: subsystem
area: ui-ux
topics: [multiplayer, netcode, protocol]
sources: [src/engine/netproto.h, src/engine/netid.h, src/engine/netproto.cpp:ParseAny, src/engine/netproto.cpp:NetMsgName, src/engine/netproto.cpp:NetProto_Test, "#320"]
paths: [src/engine/netproto.h, src/engine/netproto.cpp, src/engine/netid.h, tools/ci/protocol_reservations.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
Every message is one GNS message: one byte id (`enum class NetMsg : uint8_t`) followed by fields written with `NetWriter` and read with `NetReader` (`src/engine/netproto.h`).

**Encoding:** little-endian fixed fields or LEB128 varints (zigzag for signed). Positions are body-local doubles relative to a body's `NetId`, quantised to 1 mm; angles and unit vectors use 16 bits. `NetReader` never reads past the end: it sets `ok = false` and later reads return 0.

**Ids:** `Hello = 1` ... `SpellFx = 64`, then `Count`. Numbers are explicit from `PlayerSnapshot = 24` on. Each enumerator's comment gives its direction. Client-to-server kinds are exactly those with a rate in `netguard.cpp:LimitOf` (`ui-ux.net-guard`).

**Per message:** a `struct MsgX`, `NetWrite(NetWriter&, const MsgX&)`, `NetRead(NetReader&, MsgX&)` (range checks live here), a `NetMsgName` case, and a case in `netproto.cpp:ParseAny`. `NetPeek(bytes)` returns the id (`NetMsg::Count` for an unknown one); `NetWellFormed(bytes)` runs `ParseAny` (a case per `NetMsg`, default false) and is what the host's guard uses to call a message malformed.

**Version:** `constexpr uint32_t kNetProtocol = 88;` with a history comment naming every number (84 FocusEdit/FocusSlot #2595, 87 CastRequest/CastResult/SpellFx #2597, 88 the hatch part type #1275). It changes whenever any message's layout or a replicated id space (part types) changes; `Hello` refuses a mismatch (`NetReject::Protocol`). See `ui-ux.invariant-protocol-bump-reservation`.

**Bounds in the header:** `kInputRedundancy = 4`, `kNetMachineActionMax = 18`, `kMaxTomePageId = 32`, `kMaxTomePages = 128`, `kMaxFocusItemId = 32`, `kMaxFocusProgram = 400`, `kFocusSlots = 6`.

**Tests:** `game.exe --test-netproto` (`NetProto_Test`, no window) and unit tests `NetProto.*` (`ui-ux.test-map-net`).

Adding a message: follow `ui-ux.recipe-add-a-netmsg`.

**Position rule:** every position in a message is body-local with that body's `NetId`; never render-space or global coordinates. Bodies move and spin and the render origin is rebased, so anything else appears at the wrong place for other players or drifts as the planet turns. Spell code follows the same rule (`SpellCtx` in `spellworld.h`, `spellfx.h`). Guards: `NetProto.PlayerStatePositionPrecisionEverywhere`, `NetProto.QuantizeIsIdempotent`.

**Naming things: NetId** (`src/engine/netid.h`): `using NetId = uint64_t`, 0 = none; the top 8 bits hold `NetKind { None, Body = 1, RingRock = 2, Animal = 3, Vehicle = 4, Station = 5, Player = 6 }`. A Body's id is its creation-order index; a RingRock's is a 24-bit hash of the ring's name shifted left 32 plus the rock's index; Animal, Vehicle and Station ids are allocated (`NetId_Allocate`), saved in the world file (`netid_next N`) and never reused; `NetKind::Player` is not used on the wire yet: its only use is the default `NetId_Make(NetKind::Player, 0)` in `playersession.h` (server-issued player ids are planned, #317). Messages name a player by the server's session number (`uint32_t session`, from 1, e.g. `MsgPlayerState::session`; 0 = the server itself in edits). Plots and parts have no NetId: a plot is `(body NetId, plot id)` (`PlotRef`), a part `(plot, part index)` (`PartRef`). Part indexes and part type numbers are therefore wire and save values: new part types append at the end and bump `kNetProtocol`. Never send pointers or indexes of client-only lists.
