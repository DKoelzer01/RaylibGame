#ifndef ROTATION_H
#define ROTATION_H

// Rotation networks (#159, #1268; the Factory and Progression doc, section 5): Create-style mechanical power.
//
// This is the core only: a graph of nodes (shafts, gears, gearboxes, sources, consumers) joined by links that each carry a
// fixed, signed speed ratio, and the solver the factory tick and the summary sim both run on it. No parts, no geometry, no
// rendering: the factory builds a Graph from a plot's parts (step 2, #1269) and reads the speeds and statuses back.
//
// The rules (decided, doc 5.2):
// - A connected set of nodes is one net. Every node's speed is a fixed multiple of the net's reference speed (its ratio,
//   from the links). Links that disagree around a loop, or sources turning opposite ways, jam the net: nothing turns.
// - The fastest source sets the net's speed; each source adds its stress capacity at its own speed (SU per RPM x RPM).
// - Demand = the running consumers' stress per RPM x their RPM. ratio = min(1000, capacity x 1000 / demand), rounded down,
//   one division a tick. Every node turns at its nominal speed x ratio / 1000: an overloaded net turns slower, smoothly.
// - A consumer under its minimum speed is "too slow" (it makes no progress) and still counts toward the demand, so stalling
//   one never speeds the others up within a tick: no oscillation, and no dependence on the order nodes are visited.
// - A part may have a speed limit (#5636). The net turns at the lower of the stress ratio and the least limit / |nominal|
//   over its parts, the latter kept as an exact rational (never rounded to permille for the speeds).
// - Integers only (speeds in milli-RPM), nets and nodes in a fixed order: the same graph gives the same result everywhere,
//   and listing the nodes in another order gives the same speeds.

#include <cstdint>
#include <string>
#include <vector>

namespace Rotation {

// ---- Tuning (the doc's guesses, as named constants; tuned by playtest) ----
constexpr int kMaxRpm = 1024;             // no source turns faster (the steam turbine's speed, #5966); transmission parts carry their own limit (Node::limitRpm)
constexpr int kWoodLimitRpm = 128;        // (#5636) wooden shafts, cogs and gearboxes
constexpr int kIronLimitRpm = 256;        // (#5636) iron ones
constexpr int kSteelLimitRpm = 1024;      // (#5966) steel ones, and the stress gauge (GUESS: it has no metal variants)
constexpr int kMaxRatioSpan = 4096;       // fastest / slowest node of one net; beyond it the net jams (a runaway gear chain)
constexpr int kMaxProgressPermille = 4000; // a consumer above its rated speed works faster, up to 4x

struct SourceSpec { int rpm, suPerRpm; };              // nominal speed, stress capacity per RPM (capacity = suPerRpm x rpm, or leastSu, if more)
struct ConsumerSpec { int stressPerRpm, minRpm, ratedRpm; }; // stress per RPM while working; stalls under minRpm; 1x at ratedRpm
constexpr SourceSpec kHandCrank   { 32, 8 };    // 256 SU while held
constexpr SourceSpec kWaterWheel  { 16, 16 };   // 256 SU at full current (step 3 scales the speed by the flow)
constexpr SourceSpec kWindmillSail{ 16, 16 };   // per sail: 256 SU at full wind (doc: 256 SU a sail, Create's scale); 16 RPM (#1271 L5: 8 was under every machine's minimum)
constexpr int kWindmillSails = 4;               // (#1270) a windmill's sails: 1024 SU at full wind
constexpr SourceSpec kWindmill    { kWindmillSail.rpm, kWindmillSail.suPerRpm * kWindmillSails };
constexpr SourceSpec kSteamEngine { 64, 16 };   // 1024 SU (tier 3)
constexpr ConsumerSpec kMillstone { 4, 16, 32 }; // doc: a millstone needs 16 RPM
constexpr ConsumerSpec kSaw       { 4, 16, 32 };
constexpr ConsumerSpec kPress     { 8, 16, 32 };
constexpr ConsumerSpec kBellows   { 2, 8, 16 };
constexpr ConsumerSpec kMixer     { 4, 32, 64 };
constexpr ConsumerSpec kMechPump  { 4, 8, 32 };
constexpr ConsumerSpec kBearing   { 4, 0, 32 }; // (#3839) a contraption bearing: Create's mechanical bearing, 4 SU per RPM, no minimum
constexpr ConsumerSpec kPiston    { 4, 0, 32 }; // (#5665) a contraption piston: Create's mechanical piston, likewise
// (#1271 L3) between rotation and LV: the dynamo loads its shaft like a machine and makes up to its machines.txt EU a tick at its
// rated speed; the motor draws kMotorEuPerTick and turns its shaft as a source (at full power: its rated speed and capacity).
constexpr ConsumerSpec kDynamo    { 8, 16, 64 };  // 512 SU at 64 RPM
// (#5966) the fast pair (GUESS): the turbine's speed follows its share of the steam in machines.txt; the alternator makes MV
constexpr SourceSpec kSteamTurbine { 1024, 2 };         // 2048 SU
constexpr ConsumerSpec kAlternator { 2, 512, 1024 };    // 2048 SU at 1024 RPM
constexpr ConsumerSpec kSteamLab  { 4, 16, 32 };  // (#1271 L6) the steam lab: a research unit at its rated speed in its recipe's time
constexpr ConsumerSpec kSteamAssembler { 4, 16, 32 }; // (#1271 L6b-2) a steam pack in its recipe's time at 32 RPM
constexpr SourceSpec kMotor       { 64, 4 };      // 256 SU
constexpr int kMotorEuPerTick = 16;
constexpr int kEngineSteamPerTick = 8;           // a boiler's full output (machines.txt): a steam engine at full speed

// ---- The graph (the factory rebuilds it when a plot's layout changes; per tick it updates the sources and `running`) ----
enum class NodeKind : uint8_t { Transmission, Source, Consumer };
// (#5636) A part with a speed limit, as the gauge names it (LimitedName). Sent over the network: append only, before Count.
enum class Limited : uint8_t { None, WoodShaft, WoodCog, WoodLargeCog, WoodGearbox, StressGauge, IronShaft, IronCog, IronLargeCog, IronGearbox, SteelShaft, SteelCog, SteelLargeCog, SteelGearbox, Count };
const char* LimitedName(Limited l); // "", "wooden shaft", ...
// (#5966) What a consumer's aim panel says while its line is under `minRpm`, naming the material that holds the line there:
// "Needs 512 RPM; iron shafts stop at 256". `rpm` is whole RPM, truncated, either sign. `limit` is a LimitedName ("" none). Empty at or over `minRpm`.
std::string SlowHint(int minRpm, int rpm, const char* limit);
struct BearingLines { std::string rpm; std::string slowed;
    operator std::string() const { return slowed.empty() ? rpm : rpm + " - " + slowed; } // (#5711) one-line form for callers that draw a single string
}; // (#5711) drawn on separate lines: the panel is too narrow for both together
// (#5711) rpm: "shaft 32.0 RPM, body 12.0 RPM" from milli-RPM (signs ignored). slowed: "slowed: too big to turn this fast"
// only when the sweep sample budget held the body back and the network is not overloaded (overload has its own line), else empty.
BearingLines BearingReadout(int shaftMilli, int bodyMilli, bool budgetHeld, bool overloaded);
struct Node {
    NodeKind kind = NodeKind::Transmission;
    // Source: its speed now, signed (the sign is its turning direction on the reference axis; 0: not turning: a crank no one
    // holds, a windmill in calm) and its stress capacity per RPM of that speed.
    int sourceRpm = 0, suPerRpm = 0;
    // Consumer: stress per RPM while running, the speed under which it stalls, and whether it has work this tick (an idle
    // consumer adds no stress, decided: only running consumers load the net).
    int stressPerRpm = 0, minRpm = 0;
    bool running = false;
    // (#5636) The fastest this node may turn (RPM; 0: no limit) and what it is. No node is clamped alone: the whole net slows
    // until its most exceeded node is at its limit, so gear ratios hold.
    int limitRpm = 0;
    Limited limited = Limited::None;
    int leastSu = 0; // (#6008) Source: while it turns its capacity is at least this (a water wheel's power from flow and drop)
};
// speed(b) = speed(a) x num / den. A shaft joint is 1/1, meshed cogs of one size -1/1, a small cog driving a large one -1/2,
// a 2:1 gearbox 2/1. num != 0, den > 0.
struct Link { int a = 0, b = 0, num = 1, den = 1; };
struct Graph {
    std::vector<Node> nodes;
    std::vector<Link> links;
    int add(const Node& n) { nodes.push_back(n); return (int)nodes.size() - 1; }
    int addShaft() { return add(Node{}); }
    int addSource(SourceSpec s, int rpm) { Node n; n.kind = NodeKind::Source; n.sourceRpm = rpm; n.suPerRpm = s.suPerRpm; return add(n); }
    int addConsumer(ConsumerSpec c, bool running = true) { Node n; n.kind = NodeKind::Consumer; n.stressPerRpm = c.stressPerRpm; n.minRpm = c.minRpm; n.running = running; return add(n); }
    void link(int a, int b, int num = 1, int den = 1) { links.push_back({ a, b, num, den }); }
};

enum class Jam : uint8_t { None, GearLoop, RatioSpan, Direction };
const char* JamName(Jam j); // "", "gears disagree", "geared too far", "sources turn opposite ways"

// What a layout gives (Build): the nets and each node's ratio to its net's reference. Kept until the layout changes.
struct Layout {
    struct Net {
        std::vector<int> nodes;        // ascending
        Jam jam = Jam::None;           // from the links (a loop that disagrees, a runaway span); Step adds Direction
    };
    std::vector<Net> nets;             // ordered by their lowest node
    std::vector<int> netOf;            // per node
    std::vector<int64_t> num, den;     // per node: speed = reference x num / den (reduced, den > 0)
};
Layout Build(const Graph& g);

enum class Status : uint8_t { Stopped, Running, Slowed, TooSlow, Idle, Jammed };
const char* StatusName(Status s);      // "Stopped", "Running", "Slowed", "Too slow", "Idle", "Jammed"

struct NetResult {
    Jam jam = Jam::None;
    int64_t capacity = 0;              // SU: the turning sources' suPerRpm x |rpm|, or leastSu, if more
    int64_t demandMilli = 0;           // SU x 1000: the running consumers' stressPerRpm x |nominal milli-RPM|
    int ratio = 1000;                  // permille (rounded down): the share of nominal speed every node turns at
    Limited limiting = Limited::None;  // (#5636) the speed limit holding the net back, when it binds harder than stress
    int64_t fastestMilli = 0;          // the fastest node's |effective speed| (milli-RPM), for the tooltip
};
struct Result {
    std::vector<int64_t> nominalMilli; // per node: signed milli-RPM before the stress ratio (0 if jammed or no source turns)
    std::vector<int64_t> speedMilli;   // per node: signed effective milli-RPM (what turns, animates and works)
    std::vector<Status> status;        // per node (transmissions and sources: Stopped / Running / Slowed / Jammed)
    std::vector<NetResult> nets;       // per Layout net
};
// One tick: the sources' speeds and the consumers' `running` as they are now in g. g's links must be the ones Build saw.
void Step(const Graph& g, const Layout& layout, Result& out);

// The formula itself, for the summary sim (#1261) to apply to its rates: permille, rounded down, 1000 when nothing loads it.
int StressRatio(int64_t capacity, int64_t demandMilli);
// What the gauge shows: demand as a percentage of capacity ("stress 140% - running at 71%"); 0 with no demand, and a large
// number when there is demand and no capacity.
int StressPercent(const NetResult& n);
// A consumer's recipe progress this tick, permille of its rated speed (0 when too slow, idle or jammed; up to 4x).
int ProgressPermille(ConsumerSpec spec, int64_t speedMilli, Status status);

} // namespace Rotation

#endif
