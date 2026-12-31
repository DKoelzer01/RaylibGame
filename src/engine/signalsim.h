#ifndef SIGNALSIM_H
#define SIGNALSIM_H
// (#160) Circuit network signals: integer-only wire networks. Pure data and logic; no game code calls it yet.
// A signal id is a per-plot int; 0 = "no signal". Sub-grid as conduit runs: 8 slots per cell, cell = floor(slot / 8).
#include "conduit.h"
#include "conduitnet.h"
#include <cstdint>
#include <vector>
constexpr int64_t kSignalLimit = 2147483647;
constexpr int kWireJoinSlots = 1;
struct Signal { int id = 0; int64_t value = 0; };
struct WireNode { CInt3 at; int owner = -1, port = -1; };
struct WireRun { int id = 0; std::vector<CInt3> points; };  // >= 2 points, centreline
struct SignalNetwork { int id = 0; std::vector<int> nodes; std::vector<Signal> values; };
struct SignalGraph {
    std::vector<WireNode> nodes;
    std::vector<int> component;  // per node: its network id (0..networks-1), in order of the lowest node index
    int networks = 0;
    std::vector<int> portNode;   // per ConduitPortHit given (same order): its node, -1 if no wire reaches it
};
SignalGraph Signal_BuildGraph(const std::vector<WireRun>& runs, const std::vector<ConduitPortHit>& ports);
int Signal_NetworkOf(const SignalGraph& g, int node);
std::vector<SignalNetwork> Signal_Networks(const SignalGraph& g, const std::vector<Signal>& perNode);
bool Signal_Matches(const SignalNetwork& net, int signalId, int cmp, int64_t threshold);
// op 0 add, 1 sub, 2 mul, 3 div (by 0 gives 0). Every op computes b op c; a is only the result's signal id.
Signal Signal_Arith(const SignalNetwork& net, int a, int op, int b, int c);
std::vector<Signal> Signal_Filter(const SignalNetwork& net, int signalId);
#endif
