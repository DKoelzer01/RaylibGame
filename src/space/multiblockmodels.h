#ifndef MULTIBLOCKMODELS_H
#define MULTIBLOCKMODELS_H

// Multiblock animation (#1429 PR 6): over the plot mesh's casings, a status lamp on each controller's front (dim red:
// unformed; green: formed, pulsing while it works; blinking amber: stalled), a lamp in the hatch kind's colour on each
// formed hatch's outer face (lit while the structure works), and a seam glow along the formed structure's outer edges.
// The state is the plot's (Multiblock_Looks) and the factory's working and stalled views, so a joined client sees it too.
// Structures within 32 m of the camera, as the machine details.

#include "voxel.h" // Int3
#include <raylib.h>
#include <cstdint>
#include <vector>

class Scene;
void MultiblockModels_Draw3D(Scene& world);
int MultiblockModels_DrawnCount(); // tests: structures (controllers) drawn last frame
// (#2285) The firebox doors (`fire` hatches) of a plot's formed structures, from the draw cache (filled when the plot was
// last drawn: within 300 m of the camera; empty before). Per door: its controller part, the door's centre on the hatch's
// outer face and that face's outward normal (plot metres), and the cells just over the structure's roof where its smoke
// may come out: over the door's column first, then over the middle of its box, then the rest by squared horizontal distance
// to the middle (nearest first); the caller takes the first that is free.
struct MbFireDoor { int controller = -1; Vector3 centre{}, out{}; std::vector<Int3> smoke; };
void MultiblockModels_FireDoors(uint64_t bodyId, uint32_t plotId, std::vector<MbFireDoor>& out);

#endif
