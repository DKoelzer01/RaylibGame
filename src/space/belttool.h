#ifndef BELTTOOL_H
#define BELTTOOL_H

// (#2054, belts #1735) The belt tool: build mode with the conveyor item lays thin belts (Plot::belts) instead of cell
// conveyors (Ctrl/Alt+wheel switches between the two). Hold RMB on a plot's floor (the top of a part, or the ground by a
// plot) and drag: the run goes from where RMB went down to where it comes up, items flowing that way; one corner (R puts
// it on the other side), V reverses the flow. An end on a machine or chest snaps to that cell's side-face item port. LMB
// on a belt takes it up (refunded). Placing checks Conduit_CheckPlace: green can be placed, red says why.
//
// Units: belt points are conduit slots (1/8 cell, relative to the plot origin), x and z even, y a floor layer (cell * 8).

#include "conduit.h"
#include "netproto.h" // NetPartRefusal
#include <functional>
#include <string>
#include <vector>

class Scene;
class Planetoid;
class Plot;
struct PlayerInput;

bool BeltTool_On();      // build mode, the conveyor selected, belts chosen
bool BeltTool_Dragging(); // (#3997) true while a belt drag is in progress
// Once a frame from BuildTool_Update. True while the crosshair is on a belt (or a run is being dragged): LMB is the belt
// tool's then, so the part break is skipped.
bool BeltTool_Update(Scene& world, const PlayerInput& in);
void BeltTool_Draw3D(Scene& world);
void BeltTool_DrawHUD();
void BeltTool_ForgetWorld(); // drop the aim and the drag (pointers into a world being unloaded)
void BeltTool_Cancel();      // drop a drag in progress (the build tool is unusable: a menu, death), without laying it

// ---- the parts below are pure (unit tests, scenarios) ----
// The run from a to b (one floor layer): straight when they line up on x or z, else one corner (xFirst: along x first).
// {} when a == b. With lift the run may climb in y.
// firstAxis / lastAxis (0 x, 2 z, 1 y): the axes of the first and last segment as routed before any snapping.
std::vector<CInt3> BeltTool_Route(CInt3 a, CInt3 b, bool xFirst, int* firstAxis = nullptr, int* lastAxis = nullptr, bool lift = false);
// An end inside a machine (or chest) cell moves to the slot of the side face it crosses: `axis` (0 x, 2 z) and `sign`
// (+1: the belt travels toward +axis at this end) give the face; the cell is the machine's outermost along the travel.
// Any other point comes back as it is.
CInt3 BeltTool_SnapEnd(const Plot& plot, CInt3 p, int axis, int sign, bool start);
// The run planned from the drag's two points: route, snap both ends, route again (a straight run's free end follows the
// snapped one across). With lift and a.y != b.y only the start end snaps to the machine face it crosses; the lifted
// end stays where the drag left it.
std::vector<CInt3> BeltTool_Plan(const Plot& plot, CInt3 a, CInt3 b, bool xFirst, bool lift = false);
// Every outer side-face centre of every machine cell, as the factory wires them (factory.cpp BuildBelts, GUESS in #2052).
std::vector<ConduitPortAt> BeltTool_Ports(const Plot& plot);
// (#2559) Where the plot's conduit ends meet machine ports (BeltTool_Ports), for drawing the mini-port models. Indices in
// each joint refer to the BeltTool_Ports(plot) list.
std::vector<ConduitJoint> BeltTool_Joints(const Plot& plot);
// The placement check against the plot's belts, parts and the terrain (`ground(cell)`: solid terrain at the cell's centre).
ConduitPlaceResult BeltTool_Check(const Plot& plot, const ConduitRun& run, const std::function<bool(CInt3 cell)>& ground);
std::function<bool(CInt3 cell)> BeltTool_Ground(const Planetoid& body, const Plot& plot);
int BeltTool_RunAt(const Plot& plot, CInt3 slot);   // the belt whose slots hold `slot` (or the slot above it), 0 none
constexpr const char* kBeltMaterial = "basic";      // conduits.txt: the belt a run without a material is
constexpr const char* kTubeMaterial = "tube"; // (#1695) the material a tube run is laid with (conduits.txt)
constexpr int kTubeWidth = 2;   // (#1695) a tube run's size in slots
constexpr int kTubeVariant = 1; // (#1695) buildTool.variant when the hotbar's tube item is selected (no PartType is a tube)
// (#1695) The HUD's mode word: "TUBE" when the tube item is armed, "BELT" otherwise.
const char* BeltTool_ModeLabel(bool tubeMode);
int BeltTool_Cost(const ConduitRun& run);           // conveyor items (conduits.txt's basic belt)
const char* BeltTool_Item(const ConduitRun& run);   // the item BeltTool_Cost counts
// (#2054) Joined to a server: the tool asks it to lay `run` (removeId 0) or take up belt `removeId`; the server checks,
// charges and tells everyone (MsgPlotEdit BeltAdd / BeltRemove). Null when not joined (the tool edits the plot itself).
using BeltToolNetEdit = std::function<void(Planetoid& body, Plot& plot, const ConduitRun& run, int removeId)>;
extern BeltToolNetEdit gBeltToolNetEdit;
// Places it (checked, charged unless creative or !charge; research gates the conveyor part); false and `why` when not.
bool BeltTool_Place(Planetoid& body, Plot& plot, ConduitRun run, bool charge, std::string* why);
bool BeltTool_Remove(Planetoid& body, Plot& plot, int id, bool refund);
// (#1695) The tube filter: one per run, at most kTubeFilterMax item ids, empty: any item.
// The host's checks, used for single player too: `runId` is a tube on the plot, the items are known and distinct, some point
// of the run is in reach (`inReach`, body-local) and, if `claimed` is given, none it reaches is in another's claim.
bool TubeFilter_Check(const Plot& plot, int runId, const std::vector<std::string>& filter, const std::function<bool(Vector3)>& inReach,
                      const std::function<bool(Vector3)>& claimed, NetPartRefusal* why);
bool TubeFilter_InReach(Scene& world, const Planetoid& body, const Plot& plot, const ConduitRun& run); // this player's reach
// Ask for `filter` on tube `runId`: joined, the host is asked (true: sent); else checked and applied here (false: refused).
bool TubeFilter_Request(Scene& world, Planetoid& body, Plot& plot, int runId, const std::vector<std::string>& filter);
// Set while joined: the request to the host (MsgPartRequest TubeFilter).
using TubeFilterNetEdit = std::function<void(Planetoid& body, Plot& plot, int runId, const std::vector<std::string>& filter)>;
extern TubeFilterNetEdit gTubeFilterNetEdit;
// A right button that went down on a tube and came up at (about) the same spot opens the filter instead of laying.
bool BeltTool_IsClick(CInt3 a, CInt3 b, int lift);
// (scenarios, captures) A drag held from a to b on `plot` of `body`, planned now: the ghost and the HUD show it as if
// dragged; nothing places. A null plot ends it.
void BeltTool_BenchDrag(Planetoid* body, Plot* plot, CInt3 a, CInt3 b, bool xFirst = true);
// (scenarios, captures) Keep drawing `body`'s belts as build mode does (a scenario's build tool has no input, so it is off).
// Null stops.
void BeltTool_BenchShow(Planetoid* body);
const ConduitRun& BeltTool_Planned();               // the drag's run (empty points without a drag)
const ConduitPlaceResult& BeltTool_PlannedCheck();

#endif
