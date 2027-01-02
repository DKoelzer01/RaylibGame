#ifndef NETGUARD_H
#define NETGUARD_H

// Per-connection message limits on the server (#349): what a client may send, how big, how often. Each message kind a
// client may send has a token bucket (a steady rate and a burst); others (the server's own kinds) aren't accepted from a
// client at all. Oversized, unexpected, malformed or over-rate messages are dropped and count as violations; violations
// decay (one a second), and past kKickAt the client is kicked ("flooding"). A real client never comes near the limits:
// inputs go out once a sim step (60 a second, in packets carrying the last 8), pings once a second.
// Standalone and testable: --test-net-guard runs a normal client and abusive ones through it without a network.

#include <cstddef>
#include <cstdint>
#include <string>
#include "netproto.h"

constexpr int kGuardKinds = 120; // message kinds the table holds (#3781: to 96, the barter messages end at 81; #2592: grown from 64 to 72; #2597: to 80, the cast messages end at 64; #4032: to 88, the trade messages end at 72; #333: the fluid messages end at 77; #5327: to 104, Study is 88; #3859: to 112, RiftState is 96; #5589: to 112, AssembleRequest is 97; #5643: Wallet is 100; #3839: to 120, Contraption is 106; #5637: PickupRules is 102; #2920: the spell library is 110 and 111)
static_assert((int)NetMsg::Count <= kGuardKinds - 8, "NetGuard's table needs head-room: grow kGuardKinds");

struct NetGuard {
    double tokens[kGuardKinds]; double tokenTime[kGuardKinds]; // per kind: tokens, and when they were last topped up
    double last = -1.0;
    double violations = 0.0;
    uint64_t dropped = 0;
    NetGuard();
};

enum class GuardVerdict { Accept, Drop, Kick };
constexpr size_t kGuardMaxBytes = 4096; // no client message is near this (inputs ~200 bytes, chat 256 + header)
constexpr size_t kGuardMaxInvLayoutBytes = 32768; // 61 cells x (64-byte id + 255-byte data + centi/length prefixes) is under 20 KiB

// One message from a client: `kind` its id, `bytes` its size, `wellFormed` whether its reader accepted it. `why` says what
// was wrong (for the log) when it isn't Accept. `now` is when the message arrived, not when it is processed (#5403): a
// stalled host takes a backlog at once, which by processing time would look like a flood.
GuardVerdict NetGuard_Admit(NetGuard& g, NetMsg kind, size_t bytes, bool wellFormed, double now, std::string& why);
// Something wrong found later (an impossible input, ...): a violation, Kick when past the limit.
GuardVerdict NetGuard_Violation(NetGuard& g, double now);
bool NetGuard_Test();

#endif
