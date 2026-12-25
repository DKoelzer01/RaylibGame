#ifndef ROTATIONPLOT_H
#define ROTATIONPLOT_H

// Rotation on a plot (#159, #1269): the bridge between plot parts (PartType, orientation) and the rotation solver
// (rotation.h, rotationparts.h). The main thread describes each rotation part when a plot's layout changes; the factory
// keeps one RotationPlot per simulated plot and steps it each tick before power. Everything here is per plot (no shared
// state), so plots tick on any worker in any order with the same result.
//
// Local axes (before the part's orientation): shafts, cogs, the gearbox, the hand crank and the stress gauge turn about
// their local z (a beam's length); the millstone about its local y (a vertical stone); the saw and the press about their
// local x. A machine takes rotation through every outer face of its cells along that axis; the millstone, steam lab and
// steam assembler (#3016) also take rotation through every outer face across their axis (a side shaft port).

#include "plots.h"
#include "rotationparts.h"
#include <cstdint>
#include <unordered_map>
#include <vector>

// A part as the factory gets it from the layout (built on the main thread).
struct RotationPartMsg {
    int part = -1;                 // plot part index
    PartType type = PartType::Count;
    int axisSign = 1;              // its local axis points along + (1) or - (-1) of the plot axis it lies on
    Rotation::Part geom;
};
// false: not a rotation part.
bool RotationPlot_Describe(const Part& part, int partIndex, RotationPartMsg& out);
// The machine's load (stress per RPM, minimum and rated speed); {0,0,0} for parts that are not rotation consumers.
Rotation::ConsumerSpec RotationPlot_Consumer(PartType t);
// An orientation that turns a part's local z (a shaft's axis) onto `to` (a unit plot axis, either sign); 0 if none.
int RotationPlot_OrientFor(Int3 to);
// The part of that type and orientation whose footprint starts at `cell` (Plot::Footprint turns about the origin corner, so
// a turned one-cell part's origin is not its cell).
Part RotationPlot_PartAt(PartType t, Int3 cell, int orient);
// A source whose speed is set from outside the solver: water wheels and windmills (rotationsources.*), steam engines, steam
// turbines and motors (#1271 L3, #5966: the factory, from their boiler's steam and the EU they get).
inline bool RotationPlot_FedSource(PartType t) { return t == PartType::WaterWheel || t == PartType::Windmill || t == PartType::SteamEngine || t == PartType::SteamTurbine || t == PartType::Motor; }
constexpr int kCrankHoldTicks = 6; // a crank turns this long (0.3 s) after the last "held" from the player

struct RotationPlot {
    std::vector<RotationPartMsg> parts;          // in part order
    std::unordered_map<int, int> byPart;         // plot part -> index in parts
    Rotation::PartGraph pg;
    Rotation::Layout layout;
    Rotation::Result res;
    std::vector<int> crankTicks;                 // per part: ticks left turning (hand cranks)
    std::vector<int> sourceRpm;                  // (#1270) per part: water wheels and windmills, as last sampled (signed RPM)
    std::vector<int> sourceSu;                   // (#6008) per part: a water wheel's least capacity, SU, as last sampled
    // (#4873) Per layout net: running consumers on it (kept as SetRunning flips flags), so NetHasLoad is one lookup. The solve
    // is a pure function of the nodes' sourceRpm and running flags (the rest is fixed by the layout), so Step re-solves only
    // when one of them changed since the last solve (or Set rebuilt the layout); res then already holds the answer.
    std::vector<int> netRunning;
    bool inputsChanged = true;
    bool cacheOff = false;                       // tests: solve every tick (the reference run)
    int solves = 0, skips = 0;                   // counters: full solves done / ticks skipped as unchanged
    bool empty() const { return parts.empty(); }
    // A new layout: rebuilds the graph; cranks still held keep turning.
    void Set(std::vector<RotationPartMsg> msgs);
    void Hold(int part);                         // a player turns this crank (for kCrankHoldTicks)
    void SetSourceRpm(int part, int rpm, int leastSu = 0); // (#1270) a water wheel's or windmill's speed now (from rotationsources.*)
    void SetRunning(int part, bool running);     // a consumer has a recipe this tick (only running ones load the net)
    bool NetHasLoad(int part) const;             // (#1271 L3) a running consumer on this part's network (whatever it turns at now)
    void Step(int dt);                           // dt ticks: cranks count down, then one solve
    bool Has(int part) const { return byPart.count(part) > 0; }
    int64_t SpeedMilli(int part) const;          // signed milli-RPM now (0 if unknown)
    Rotation::Status StatusOf(int part) const;
    const Rotation::NetResult* NetOf(int part) const;
    int ProgressPermille(int part) const;        // a consumer's work rate this tick (permille of its rated speed)
    // (#5975) The work rate each of `loading` would have, all of them loading the shaft, from sources that need nothing
    // (water wheels and windmills, as last sampled) and the `fed` steam engines and turbines (part, rpm): motors and cranks give
    // nothing. Dynamos and alternators load only if listed. Changes no state.
    std::vector<int> FreeSourcePermille(const std::vector<int>& loading, const std::vector<std::pair<int, int>>& fed = {}) const;
    int NetId(int part) const;                   // its rotation network's index (-1 if unknown)
    uint64_t Hash() const;                      // speeds, statuses and crank state (the determinism test)
};

#endif
