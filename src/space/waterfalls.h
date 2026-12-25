#ifndef WATERFALLS_H
#define WATERFALLS_H

// Waterfalls (#540): where a river steps down a cliff (RiverNetwork::waterfalls), a falling sheet of water from the lip
// down a throw arc to the pool, white water at its foot and mist and spray around it (scaled by the fall's power, #614). Near
// the camera the sheets are animated; out to 2.5 km static, fading in (#612). The falls within that range
// are drawn; each is built in the planet's frame (doubles) every frame, so it stays put on the spinning ground.

#include <raylib.h>

class Scene;

void Waterfalls_Update(Scene& world, float dt); // picks the falls near the camera, emits mist and spray
void Waterfalls_Draw3D(Scene& world);           // inside BeginMode3D, after the water (onDraw3D)
int Waterfalls_WindowSheets();                  // (#5985) sheets of the walking S0 window drawn last frame
void Waterfalls_Reset();                        // a new or unloaded world
int Waterfalls_Visible();                       // tests: the falls drawn last frame
// (#6029) Tests: the old effects of the falls with their lip within reachM, over the ground, of dir (body-local): sheets
// (each with its foam disc) drawn last frame, spray and mist at the last emission, falls picked to roar.
struct WaterfallOld { int sheets, sprays, roars; };
WaterfallOld Waterfalls_Old(Vector3 dir, float reachM);

#endif
