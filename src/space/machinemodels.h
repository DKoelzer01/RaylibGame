#ifndef MACHINEMODELS_H
#define MACHINEMODELS_H

#include <raylib.h>
#include <cstddef>
#include <cstdint>
#include <string>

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

#endif
