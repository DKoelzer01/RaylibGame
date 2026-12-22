#ifndef CONTRAPTION_H
#define CONTRAPTION_H

// (#3839) Contraption assembly core, slice (a): a piston drive lifts the parts in front of it into a moving plot (a vehicle
// body with an EmptyField), carries them 1 m along its facing and places them back under their old part indices. The registry
// here, keyed (source body netId, plot id, drive part), owns the record. Progress is an integer advanced once per sim tick.
// Slice (c): the authority (offline game or host) moves bodies; a joined client is sent them (MsgContraption) and only poses them.
// Slice (b): a bearing is the second drive. It turns the parts in front of it about its facing while powered, and when the
// power goes it runs on to the next quarter turn and places them back there (turned), or after a full turn where they started.

#include <cstdint>
#include <cstdio>
#include <functional>
#include <initializer_list>
#include <memory>
#include <string>
#include <vector>

#include "dvec3.h"

class Planetoid;
class Plot;
class PlotSet;
class Scene;

// (#3839) The part indices connected to `anchor`, sorted ascending; `anchor` is in the result when it
// is live (in range, not removed) and is always expanded. Two parts connect when a cell of one is
// face-adjacent to a cell of the other across a face perpendicular to one of the plot axes in `axes`
// (0 = x, 1 = y, 2 = z; both signs). A neighbour is entered only when every cell of its
// Plot::Footprint is full (CellShape::full); a part that is not full (a turning shaft, a slab, a
// ladder) or removed (PartType::Count) stops the walk, as does part `never`. A dead anchor gives an empty result.
// Breadth-first over pl.partAt(); each part is visited at most once.
std::vector<int> ConnectedParts(const Plot& pl, int anchor, std::initializer_list<int> axes, int never = -1);

constexpr int kContraptionUnit = 1024;       // progress units per plot cell
constexpr int kPistonStroke = 2 * kContraptionUnit; // a piston's travel: 1 m
constexpr int kPistonStep = kContraptionUnit / 60;  // units per sim tick extending (~0.5 m/s); retracting is twice this
constexpr int kContraptionMaxParts = 512;
constexpr int kQuarterTurn = kContraptionUnit; // a bearing's progress units per 90 degrees
constexpr int kFullTurn = 4 * kQuarterTurn;
// GUESS (#3839): a quarter turn in about 4.3 s (~21 degrees a second), untuned.
constexpr int kBearingStep = 4;                // units per sim tick; divides kQuarterTurn
constexpr int kPistonRetryTicks = 30; // a refused or blocked lift is tried again this many sim ticks later (2 a second); unmeasured with several blocked lifts

// (#3839) What the drive would lift with the piston `progress` units out: the parts connected to the cell in front of it
// (1 + progress / 1024 cells along a piston's facing; the next cell for a bearing), all three axes, never through the drive. False with the reason in `why`
// when there is nothing there or something in the walk must not be moved.
bool Contraption_BodyParts(const Plot& pl, uint64_t netId, int drive, int progress, std::vector<int>& out, const char** why = nullptr);

enum ContraptionState : int { kContraptionIdle = 0, kContraptionExtending = 1, kContraptionRetracting = 2, kContraptionTurning = 3 };

// (#3839) One registered drive and, while it moves, the body it carries.
struct Contraption {
    uint32_t plotId = 0;    // Plot::id the drive stands on
    uint64_t netId = 0;     // the owning body's Planetoid::netId: plot ids repeat across bodies
    int anchor = -1;        // the drive's part index in that plot
    std::vector<int> parts; // while moving: the lifted part indices, ascending; empty at rest
    int axis = 1;           // push or turn axis (0=x, 1=y, 2=z)
    int dir = 1;            // sign along axis, from the orientation
    int state = kContraptionIdle;
    int progress = 0;       // piston: distance from retracted, 0..kPistonStroke; bearing: angle since the lift, 0..kFullTurn - 1
    int team = 0;           // (slice c) claims
    uint64_t vehicleNetId = 0; // while moving: the body carrying the parts
    const char* said = nullptr; // runtime only: the last refusal told to the player
    int wait = 0;               // runtime only: ticks until a refused lift is tried again
    double Extension() const { return progress * 0.5 / kContraptionUnit; } // metres (a piston's)
};

// (#3839) Register the piston or bearing at `anchor` as a drive. False, with the reason in `why`, when what stands in front of it
// cannot be moved. Registering an already registered drive returns it.
bool Contraption_Assemble(Plot& pl, uint64_t netId, int anchor, Contraption& out, const char** why = nullptr);
// (#3839) Drop an idle, retracted drive's record. False when there is none, it is moving or it is extended (releasing it
// there would strand the load).
bool Contraption_Disassemble(Plot& pl, Contraption& c);
const Contraption* Contraption_Find(uint64_t netId, uint32_t plotId, int anchor);
const std::vector<Contraption>& Contraption_All(); // in key order (netId, plot, drive)
void Contraption_Reset();                          // a new world or load
// (#3839) One sim tick: every drive in key order lifts, moves (stopping while something is in the way: terrain, parts,
// other bodies, the player) or lands. Main thread only.
void Contraption_UpdateWorld(Scene& world);
// (#3839) Every lifted body put where its parent has turned to. Main calls it each sim step once the bodies and stations
// have moved, before the player or a drive looks at them.
void Contraption_Pose(Scene& world);
// (#3839 c) Set by a host: called when a body has been lifted and, with `landed`, just before its record goes idle (state and
// progress are still the move's).
inline std::function<void(const Contraption&, bool landed)> gContraptionEvent;
// (#3839 c) Set by a host: the feet of every player a body must not move into. Unset: the local player.
inline std::function<std::vector<DVec3>()> gContraptionPlayers;
// (#3839 c) A joined client takes the host's word for one drive: lifts its parts into `moving` (the host's moving plot; only
// needed the first time), moves the body to `s.progress`, or with `landed` puts the parts back. No collision checks.
void Contraption_ApplyNet(Scene& world, const Contraption& s, bool landed, std::unique_ptr<PlotSet> moving);
// (#3839) The plot is about to leave its body (a rocket launch). False while a drive on it holds a lifted load or is
// extended; otherwise its drives are dropped (their keys name a plot that is gone) and true.
bool Contraption_ReleasePlot(uint64_t netId, uint32_t plotId);
// (#3839) Where the player is told why a drive will not lift (set by the game; unset in tests).
inline std::function<void(const char*)> gContraptionNotice;

// (#3839) The "contraption ..." record lines (in the owning body's plot section).
void Contraption_Save(FILE* f);
bool Contraption_LoadLine(const std::string& line);
int Contraption_CountFor(const PlotSet& set, uint64_t bodyNetId = 0);
void Contraption_SaveFor(const PlotSet& set, FILE* f, uint64_t bodyNetId = 0);
// (#3839) The lifted bodies (world extras): "contraption_body <src> <plot> <drive> <vehicle>", the moving plot set and its
// machine contents. LoadBodyLine takes the tag already read; LoadDone adds the bodies to the world once its own are back.
void Contraption_SaveBodies(FILE* f);
bool Contraption_LoadBodyLine(const char* tok, FILE* f);
void Contraption_LoadDone(Scene& world);

#endif
