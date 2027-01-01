#ifndef MACHINEMODELS_H
#define MACHINEMODELS_H

#include "dvec3.h"
#include "forge.h"
#include <raylib.h>
#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

enum class PartType : uint8_t;

// Machine models (Plan 5, after the animals): details built from boxes and cylinders over each machine's
// patterned casing (plots.cpp draws the casing itself): chimneys, hoppers, drums, tanks, pipes, doors,
// coils, drills, dishes - one set per machine type - and a working animation (spinning drums and fans,
// glowing furnace doors, a bobbing hammer, a humming fusion torus) while the factory reports it working.
// Drawn for machines within 32 m of the camera (the patterned casings carry them beyond).

class Scene;
void Machines_Draw3D(Scene& world);
void Machines_SubmitArt(Scene& world); // (#2452) machines drawn by a .glb (models.txt "part:<item>"): from Scene::onSubmitModels
int Machines_AdaptersDrawn(); // (#2558) adapters (models.txt "attach") submitted last frame, for tests
int Machines_WorkpiecesDrawn(); // (#2577) anvil workpieces drawn by a .glb ("workpiece:<shape>") last frame, for tests
// (#5123) The voxel workpiece: one cube per height unit of an anvil's forge grid, on its face (frame metres, centre on the
// floor's centre; `front` the anvil's facing, unit and horizontal; `top` the face's height). Grid x runs along the face
// (left to right seen from the front), grid y (north row first) towards the front.
constexpr float kForgeVoxelM = 0.035f; // GUESS: 12 x 8 cells are 0.42 x 0.28 m on the 0.48 m long face
std::vector<Vector3> Machines_ForgeVoxels(const std::array<uint8_t, kForgeW * kForgeH>& h, Vector3 front, float top);
int Machines_VoxelsDrawn(); // (#5123) workpiece voxels drawn last frame, for tests
// (#5123) The cell (column) of that workpiece a ray hits first; `origin` and `dir` in the same frame. An empty cell is the
// bare face. False: the ray misses the grid (x, y untouched).
bool Machines_ForgeRayCell(const std::array<uint8_t, kForgeW * kForgeH>& h, Vector3 front, float top, Vector3 origin, Vector3 dir, int& x, int& y);
// The same for a placed anvil, the ray body-local (Player::aimRay).
class Plot;
class Planetoid;
bool Machines_ForgeAim(const Plot& plot, int part, const std::array<uint8_t, kForgeW * kForgeH>& h, const DVec3& origin, Vector3 dir, int& x, int& y);
// The marks over the workpiece: the outline of the target shape, and the frame round the cursor's cell (cursor true).
struct ForgeBar { Vector3 at, size; bool cursor; };
std::vector<ForgeBar> Machines_ForgeMarks(const std::array<uint8_t, kForgeW * kForgeH>& h, const std::array<uint8_t, kForgeW * kForgeH>& target,
                                          int cx, int cy, Vector3 front, float top);
// The player's cursor on an anvil: its marks are drawn until cleared (BuildTool sets and clears it each frame).
void Machines_SetForgeCursor(uint64_t bodyId, uint32_t plotId, int part, int cx, int cy, const std::array<uint8_t, kForgeW * kForgeH>& target);
void Machines_ClearForgeCursor();
int Machines_ForgeMarksDrawn(); // marks drawn last frame, for tests
// (#5123) The voxels' colour at a heat (permille): at working heat and over it they glow (unlit, the incandescence ramp of
// Item_GlowOf); under it they are lit like any metal, with a dull red that fades as it cools.
Color Machines_ForgeTint(Color metal, int heat, bool& glows);
Color Machines_VoxelColourDrawn(); // the top layer's tint last frame, before the layer shading, for tests
// A stroke that moved metal at cell (x, y): sparks off its column and a small hammer that rebounds from it.
void Machines_ForgeStrike(Planetoid& body, const Plot& plot, int part, const std::array<uint8_t, kForgeW * kForgeH>& h, int x, int y);
constexpr int kForgeSparks = 18; // GUESS: sparks a stroke
int Machines_ForgeSparksEmitted(); // in all, for tests
int Machines_ForgeHammersDrawn();  // last frame (0 or 1), for tests
int Machines_PortsDrawn();    // (#2559) conduit mini-ports (models.txt "port:belt") submitted last frame, for tests
int Machines_ShaftPortsDrawn(); // (#2749) shaft bearings (models.txt "port:shaft") submitted last frame, for tests
void Machines_ArtChanged();            // (#2465) a .glb loaded or went: rebuild the spot lists (other parts get one only while a model draws them)
int Machines_DrawnCount(); // tests: machines given models last frame
// (#2465) A part type's models.txt id: "part:<cost item>", or "part:<name>" for a part the world places whose cost item
// is the material it breaks into (meteorite, ruin cache, traps). "": none.
std::string Machines_PartArtId(PartType t);
// (#2465) True when a .glb draws this part: "part:<its item>" for a multiblock part or a tiered variant, else its type's.
struct Part;
bool Machines_PartHasArt(const Part& p);
// Where a working machine's smoke comes out (#220): its chimney tops, or the middle of its top (campfire: over the
// flames), body-local. Returns how many (at most max).
class Plot;
int Machine_SmokePoints(const Plot& plot, size_t part, Vector3* outBody, int max);
// The machine details outside the casing's cells (chimneys) along a ray in plot metres (#285): the nearest part hit
// within maxDist.
bool Machine_RaycastDetails(const Plot& plot, Vector3 origin, Vector3 dir, float maxDist, int& part, float& dist);
bool Machines_TestStack(); // --test-machine-stack (#221)

// (#2773) A machine's look on its .glb (the art contract on #2773): working; idle (idle, no load); blocked (stalled: output
// full, no fuel, no water, overvoltage...); unpowered (no power). The model plays its clip of the look's name (or the
// models.txt `clip <look> <name>` line), crossfading over kMachineLookBlendS; every emissive material is scaled by
// MachineLook_Emissive; a material named "mana_glow" shows the machine's mana kind (a siphon: its node's). A joined client
// sees working, stalled and unpowered (MsgMachineStates carries the stalled/unpowered lists, #3914).
enum class MachineLook : uint8_t { Idle, Working, Blocked, Unpowered };
constexpr float kMachineLookBlendS = 0.3f;
const char* MachineLook_Name(MachineLook l);                         // "idle", "working", "blocked", "unpowered"
MachineLook MachineLook_Of(bool working, bool stalled, bool unpowered);
float MachineLook_Emissive(MachineLook l, double t);                 // at game time t (s): working 1, idle 0.3, blocked 0.3..1, unpowered 0
void Machines_TestLook(int look);       // tests: every machine shows MachineLook(look); -1: the factory's
int Machines_LookCount(MachineLook l);  // tests: machines drawn by a .glb in that look last frame
int Machines_PosedCount();              // tests: of them, posed by a look clip

#endif
