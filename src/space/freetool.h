#pragma once
// (#3289 P8) The build tool's free-object mode: place, turn and pick up objects off the grid (free_objects.txt kinds).
//
// In build mode, Ctrl/Alt+wheel steps past the last shape onto the free kinds (and on round to the shapes again): the kind is
// picked as a shape is, from whatever building material is held. Its item (crate: oak planks, lantern: iron plate...) is spent
// on placing and refunded on pickup. Keys while a kind is picked:
//   R / V      turn 15 degrees one way / the other (Shift held: 1 degree)
//   B          snap on / off: the centre on a 0.125 m grid across the aimed face (on by default; off: at the crosshair)
//   N          surface align on / off: the object's up = the aimed face's normal (wall lamps, shelves); off: upright
//   RMB        place (on a part's face, or on the ground within 6 m of a plot)
//   hold LMB   pick one up (the build tool's break, aimed at a free object; works out of build mode too)
// The rules (single player here, a server in OnFreeRequest): the kind exists, the plot's cap, the box enters no part cell by
// more than 2 cm (Plot::freeFits), one of the kind's item. Joined: the request goes to the server (gFreeToolNetEdit).
#include <cstdint>
#include <functional>
#include <string>
#include "plots.h" // FreeObj

class Scene;
class Planetoid;
struct PlayerInput;

bool FreeTool_On(); // build mode with a free kind picked

// The aimed placement (the last FreeTool_Update): valid = there is an aim; ok = it may be placed (else `why`).
struct FreeToolAim {
    bool valid = false, ok = false;
    Planetoid* body = nullptr;
    Plot* plot = nullptr;
    FreeObj obj;      // the object as it would be placed (id 0)
    float normal[3] = { 0.0f, 1.0f, 0.0f }; // the face it rests on (plot axes)
    std::string why;
};
const FreeToolAim& FreeTool_Aim();

// Per frame while FreeTool_On (after the build tool's wheel): the keys, the aim and RMB placing.
void FreeTool_Update(Scene& world, const PlayerInput& in);
void FreeTool_Draw3D(Scene& world); // the ghost (and the free object LMB would pick up)
void FreeTool_DrawHUD();
void FreeTool_ForgetWorld();

// The nearest free object along the ray (body-local origin and unit direction), within maxDist (body-local m).
bool FreeTool_Pick(Planetoid& body, const DVec3& lo, Vector3 ld, float maxDist, Plot*& plot, uint32_t& id, float& dist);
void FreeTool_SetPickAim(Plot* plot, uint32_t id); // the break code's aim (drawn orange in build mode); id 0: none

// Single player and a host's own player: checks, charges one of the kind's item (unless creative or !charge) and adds it.
bool FreeTool_Place(Plot& plot, const FreeObj& o, bool charge, std::string* why);
// Removes it, refunding its item and spilling stored contents into the inventory (unless creative). False if absent.
bool FreeTool_Remove(Plot& plot, uint32_t id);

// Set while joined: placing (removeId 0, `o` the object) or picking up (removeId) is asked of the server.
using FreeToolNetEdit = std::function<void(Planetoid& body, Plot& plot, const FreeObj& o, uint32_t removeId)>;
extern FreeToolNetEdit gFreeToolNetEdit;
