#ifndef WATERCAVES_H
#define WATERCAVES_H

// Water and caves (#1242, audio plan #1003 step 6), positional sounds in the world:
//  - rivers: the nearest river near the listener sounds along its course, as loud as its flow (its width, depth and fall,
//    times the share of its natural flow still in it: a diverted river goes quiet, #656);
//  - simulated water (dug channels, pours, released reaches): its flow (Fluid::FlowAt) on an 8 m grid around the listener;
//    where S0 holds the water, these two follow S0's flow instead (s0sound::Around);
//  - waterfalls: their own emitters at the pool (waterfalls.cpp), by the fall's power;
//  - caves: drips from the ceiling underground, wind at the cave mouths near you, a deep rumble under volcanoes, a stream in the wet passages near you (#1357);
//  (the sea's surf is the shore bed, soundscape.cpp; reverb by enclosure is Steam Audio's, #1294.)
// Audio v2 only.

#include "rivers.h"

class PlanetField;
class Planetoid;
class Scene;
struct DVec3;

// Pure helpers (tested).
// 0..1: how loud a river reach is, by its half width and depth (m), its slope (fall per metre) and the share of its
// natural flow left (1 as generated, 0 dammed dry).
float WaterCaves_RiverLoudness(float halfWidth, float depth, float slope, float flowShare);
// 0..1: a simulated water flow's loudness from its discharge (m^3/s, as Fluid::FlowAt reads it).
float WaterCaves_FlowLoudness(float discharge);
// (#6031) A river reach S0 holds: as loud as the record's reach, with S0's flow (m^3/s) as its share: silent dry or still.
float WaterCaves_S0RiverLoudness(float halfWidth, float depth, float slope, float flowM3s);
// S0 water away from a river's course, rated on that river's scale (byRiver) or by its flow alone.
float WaterCaves_S0SideLoudness(bool byRiver, float halfWidth, float depth, float slope, float flowM3s);
// (#6210) A flow slot's loudness where S0 holds the water, from the nearest river (h) and S0's flow there (m^3/s): 0 on
// the river's course (its own emitters sound there), on the river's scale up to 30 m from it, by the flow alone from 60 m
// (or with no river found), blended in between.
float WaterCaves_S0SlotLoudness(const RiverNetwork::Hit& h, float flowM3s);
// Seconds to the next cave drip at this depth below the surface (m; deeper caves drip more, up to a point).
float WaterCaves_DripInterval(float depth, float random01);
// 0..1: a stream in a wet cave passage (#1357): its radius (m), wetness (0-1) and the listener's distance to it (m).
float WaterCaves_StreamLoudness(float radius, float wetness, float dist);

void WaterCaves_Update(Scene& world, float dt);   // once a frame (v2)
void WaterCaves_Reset();                          // a new or unloaded world: drop the emitters
// (#6031) Tests (headless runs no update): scan the river and flow sounds at a body-local listener; the emitters that play.
struct WaterCavesSounding { int river = 0, flow = 0; };
WaterCavesSounding WaterCaves_Scan(Planetoid& p, const PlanetField& pf, const DVec3& local);

#endif
