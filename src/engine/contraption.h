#ifndef CONTRAPTION_H
#define CONTRAPTION_H

// (#3839) Contraption assembly core, slice (a): a piston drive lifts the parts in front of it into a moving plot (a vehicle
// body with an EmptyField), carries them 1 m along its facing and places them back under their old part indices. The registry
// here, keyed (source body netId, plot id, drive part), owns the record. Progress is an integer advanced once per sim tick.
// (slice c) The host (or the offline game) alone lifts, moves and lands. A joined client is told of each lift (with the moving
// plot), its progress and rate, and its landing (NetMsg::Contraption); between messages it moves the body at that rate and
// eases into the host's progress (Contraption_ApplyNet).
// Slice (b): a bearing is the second drive, a consumer in the rotation network with one shaft port on its back. It turns the
// parts in front of it at its shaft's signed speed (6 degrees a second per RPM, up to 256), loads it 4 SU per RPM whether or not
// it carries anything and, when the shaft stops, settles
// to the nearest quarter turn and places them back there, turned (Create's mechanical bearing, "place always").
// (#5665) The piston is a consumer too, with a shaft through two sides (across its facing), 4 SU per RPM. It moves at RPM / 512 m
// per 1/20 s (capped at 0.49 m), extending or retracting by the shaft's direction; a stopped shaft settles the load to the
// nearest cell and places it (Create's mechanical piston, "place always").
// Slice (d): the gantry. A gantry carriage stands on a side of a gantry shaft (the rail), facing away from it. The carriage and
// what is connected to it ride along the rail at the piston's speed per RPM, the way the rail turns; a stopped shaft, the rail's
// end or a removed rail places them on the nearest cell (Create's gantry). The carriage moves with its load, so the record's
// `anchor` part is lifted too, and `progress` is the signed distance from where it was lifted.

#include <raylib.h>
#include <cstdint>
#include <cstdio>
#include <functional>
#include <initializer_list>
#include <memory>
#include <string>
#include <vector>

class Planetoid;
class Plot;
class PlotSet;
class Scene;
struct Plant;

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
constexpr int kPistonMilliPerUnit = 750;     // (#5665) shaft milli-RPM that move a piston 1 unit a sim tick: 1 RPM = 20/512 m/s
constexpr int kPistonMaxMilli = 250880;      // (#5665) fastest travel, 0.49 m per 1/20 s (9.8 m/s), as the shaft speed giving it
constexpr int kPistonSettleStep = kContraptionUnit / 24; // a stopped piston covers at most half a cell in 12 ticks (0.2 s)
constexpr int kContraptionMaxParts = 512;
constexpr int kGantryReach = 1024 * kContraptionUnit; // (#3839 d) a bound on one ride's progress (512 m); the rail is the real limit
// A bearing's progress is its angle in ten-thousandths of a degree, so one 60 Hz sim tick at 1 milli-RPM is exactly 1 unit.
constexpr int kQuarterTurn = 900000;
constexpr int kFullTurn = 4 * kQuarterTurn;
constexpr int kContraptionMaxRpm = 256;        // the drive's own limit, not the network's (#5636 may raise shafts)
constexpr int kBearingSettleStep = kQuarterTurn / 24; // a stopped bearing covers at most half a quarter in 12 ticks (0.2 s)
constexpr int kBearingLoadGrace = 60;          // ticks a loaded turn (bearing or moving piston) waits for its shaft to report before a stop counts
constexpr float kBearingSubstep = 0.2f;        // metres of arc at the farthest cell between two collision checks
constexpr int kBearingSampleBudget = 2048;     // cells x substeps a tick (at least one substep): a bigger, faster body turns slower
constexpr int kPistonRetryTicks = 15; // a refused or blocked lift is tried again this many sim ticks later (4 a second)

// (#3839) What the drive would lift with the piston `progress` units out: the parts connected to the cell in front of it
// (1 + progress / 1024 cells along a piston's facing; the next cell for a bearing), all three axes, never through the drive. False with the reason in `why`
// when there is nothing there or something in the walk must not be moved. A gantry carriage: itself and what is connected to
// it, refused without a rail behind it.
bool Contraption_BodyParts(const Plot& pl, uint64_t netId, int drive, int progress, std::vector<int>& out, const char** why = nullptr);

enum ContraptionState : int { kContraptionIdle = 0, kContraptionExtending = 1, kContraptionRetracting = 2, kContraptionTurning = 3, kContraptionSliding = 4 };

// (#3839) One registered drive and, while it moves, the body it carries.
struct Contraption {
    uint32_t plotId = 0;    // Plot::id the drive stands on
    uint64_t netId = 0;     // the owning body's Planetoid::netId: plot ids repeat across bodies
    int anchor = -1;        // the drive's part index in that plot
    std::vector<int> parts; // while moving: the lifted part indices, ascending; empty at rest
    int axis = 1;           // push or turn axis (0=x, 1=y, 2=z)
    int dir = 1;            // sign along axis, from the orientation
    int state = kContraptionIdle;
    int progress = 0;       // piston: distance from retracted, 0..kPistonStroke; bearing: angle since the lift, 0..kFullTurn - 1; gantry: signed distance since the lift
    int team = 0;           // (slice c) the team of who engaged the drive (0: none): it moves only onto claims that team may build on
    uint64_t vehicleNetId = 0; // while moving: the body carrying the parts
    const char* said = nullptr; // runtime only: the last refusal told to the player
    int wait = 0;               // runtime only: ticks until a refused lift is tried again
    int settle = 0;             // runtime only: a stopped drive that was blocked settles this way (-1 or 1); a load re-derives it
    int barred = 0;             // runtime only, with `settle`: the progress it was blocked at on the other side
    int from = 0;               // (#5665) a moving piston's progress when it lifted the load: a whole number of cells
    int carry = 0;              // runtime only: (#5665) milli-RPM not yet turned into a piston's travel
    int rate = 0;               // runtime only: (slice c) the signed milli-RPM the body moved at last tick (0: held)
    int budgetHeld = 0;         // runtime only: 1 when last sweep ended on budget with done < span, else 0
    int gantryLoaded = -1; // runtime only: the rail segment currently flagged running via Factory::SetGantryRunning (-1: none); not saved, not in the net protocol
    int err = 0;                // runtime only: (slice c) a joined client's progress still to be corrected towards the host's
    double Extension() const { return progress * 0.5 / kContraptionUnit; } // metres (a piston's)
};

// (#6060) The grown trees among `plants` whose trunk a saw head of the moving load reaches while its progress goes from
// `from` by `by` (the path is sampled at most 0.25 m apart): their ids, ascending. Empty without a saw head in the load.
std::vector<uint64_t> Contraption_SawCuts(const Plot& own, const Plot& moving, const Contraption& c, int from, int by, const std::vector<Plant>& plants);
// (#6060) Set by the game: a saw head has felled `plant` (its removal is made; this drops what it gives). Host or offline only.
inline std::function<void(const Planetoid& body, const Plant& plant)> gContraptionFelled;

// (#3839) Register the piston or bearing at `anchor` as a drive. False, with the reason in `why`, when what stands in front of it
// cannot be moved. Registering an already registered drive returns it.
bool Contraption_Assemble(Plot& pl, uint64_t netId, int anchor, Contraption& out, const char** why = nullptr, int team = 0);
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
// (slice c) Set by a host. A lift (`landed` false) or a landing (true), called while the record still holds its parts.
inline std::function<void(const Contraption& c, bool landed)> gContraptionEvent;
// (slice c) Set by a host: every player's feet, in the local space of the body `netId`, that a move must not run into.
// Unset: this machine's player.
inline std::function<std::vector<Vector3>(uint64_t netId)> gContraptionPlayers;
// (slice c) Set by a host: may `team`'s load, on a drive at `drive`, be at `at` (both local to the body) given the claims?
inline std::function<bool(const Planetoid& body, Vector3 drive, Vector3 at, int team)> gContraptionMayEnter;
// (slice c) A joined client's copy of the host's drive `host`: a lift (`moving` is the host's moving plot), progress, or a
// landing. The parts keep their indices. Anything that does not fit this world is ignored.
void Contraption_ApplyNet(Scene& world, const Contraption& host, bool landed, std::unique_ptr<PlotSet> moving);
// (#3839) The plot is about to leave its body (a rocket launch). False while a drive on it holds a lifted load or is
// extended; otherwise its drives are dropped (their keys name a plot that is gone) and true.
bool Contraption_ReleasePlot(uint64_t netId, uint32_t plotId);
// (#4326) Check-only gate for a launch: false while any drive on the plot is moving or extended.
bool Contraption_PlotCanLeave(uint64_t netId, uint32_t plotId);
// (#4326) After a pad split, drop only the records whose anchor is in `moved`; staying drives keep theirs. False (dropping nothing) while any drive on the plot is moving or extended.
bool Contraption_ReleaseMoved(uint64_t netId, uint32_t plotId, const std::vector<int>& moved);
// (#3839) A drive's shaft speed (signed milli-RPM about the plot axis), false while unknown (a far or not yet simulated
// plot: the drive holds). Unset: the factory's (Factory::RotationAt). Unit tests set it.
inline std::function<bool(uint64_t netId, uint32_t plotId, int drive, int& milliRpm)> gContraptionSpeed;
// (#3839) Where the player is told why a drive will not lift (set by the game; unset in tests).
inline std::function<void(const char*)> gContraptionNotice;
// Set by a host: the same reason, with the drive it is about, for the joined players.
inline std::function<void(const Contraption& c, const char* why)> gContraptionRefused;

// (#3839) The "contraption ..." record lines (in the owning body's plot section).
void Contraption_Save(FILE* f);
bool Contraption_LoadLine(const std::string& line);
int Contraption_CountFor(const PlotSet& set, uint64_t bodyNetId = 0);
void Contraption_SaveFor(const PlotSet& set, FILE* f, uint64_t bodyNetId = 0);
// A moving record names this plot, so a save keeps it even with nothing left on it: its load lands back there.
bool Contraption_HoldsPlot(uint64_t bodyNetId, uint32_t plotId);
// (#3839) The lifted bodies (world extras): "contraption_body <src> <plot> <drive> <vehicle>", the moving plot set and its
// machine contents. LoadBodyLine takes the tag already read; LoadDone adds the bodies to the world once its own are back.
void Contraption_SaveBodies(FILE* f);
bool Contraption_LoadBodyLine(const char* tok, FILE* f);
void Contraption_LoadDone(Scene& world);

#endif
