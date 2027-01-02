#ifndef WATERWORKS_H
#define WATERWORKS_H

// Waterworks (Plan 4, F6): water pumps, pipes and outlets on build plots.
//
// A water pump is a powered LV machine (factory.h): while it has power its recipe fills its outputs
// with water units. Twice a second each pump's units go down its pipe network - pipe parts joined face
// to face, starting next to the pump - to every water outlet the network touches: the water is taken
// from under the pump (a river, a pond, the sea, moving water: fluid.h) and poured out of the outlets,
// split evenly. A pump with no outlet on its network keeps its water (its outputs fill and it stops);
// one with nothing under it pumps air (the units are lost).
// (#3682) The water passes through one integer tank per pipe network: the world is taken from and poured into in whole fill
// units (1/255 of a 0.25 m cell) and machines get whole litres, so nothing is lost to rounding. The sub-litre rest the
// tank keeps is not saved.
// (#6371) A powered pump sends on whole water units only: a short intake stays in the pump (Factory::PumpHeld, saved with
// it) and the next pass asks for the rest.

#include <cstdint>

#include "pipetank.h"
#include "voxel.h"

class Scene;

constexpr float kWaterPerUnit = 0.5f; // m^3 per water unit (a pump makes one a second)

void Waterworks_Update(Scene& world, float dt);
// Hand pump (#280): the player works it (hold RMB on it): dt seconds of pumping, 50 litres a second, sent down its
// pipes at the next pass like a water pump's units (no power; no water under it: nothing).
constexpr float kHandPumpRate = 0.05f; // m^3 a second
void Waterworks_HandPump(uint64_t body, uint32_t plot, int part, float dt);

struct WaterworksStats { int pumps = 0, networks = 0, outlets = 0; double pumped = 0.0; int dry = 0; int64_t pumpedMl = 0; int64_t bucketMl = 0; }; // pumpedMl/bucketMl: ledger causes "pumped"/"bucket" (#3682)
// (#3682) Bucket exchange with the network tank holding pipe cell `cell`: Scoop moves up to wantMl ml tank -> bucket,
// Pour bucket -> tank; 0 when no scanned network holds the cell. Mixed kinds move nothing (PipeTank_Exchange).
// Capacity is cell count * kPipeTankCellMl (never the RunPass pass-through); a never-pumped network gets a fresh entry.
int64_t Waterworks_BucketScoop(uint64_t body, uint32_t plot, Int3 cell, int64_t wantMl, PipeTankBucket& bucket);
int64_t Waterworks_BucketPour(uint64_t body, uint32_t plot, Int3 cell, int64_t wantMl, PipeTankBucket& bucket);
// (#5253) Whether a pump on that plot moved water lately (the pipes' running sound): a pump delivers only once a cycle, so
// each delivery holds for a cycle plus a margin. A joined client runs no pumps.
bool Waterworks_Flowing(uint64_t body, uint32_t plot);
void Waterworks_ResetFlow(); // (#5253) a new world: forget the old one's deliveries
WaterworksStats Waterworks_Stats(); // totals since the start (pumped m^3), and the last pass (pumps, networks, outlets, dry)

// (#3564) part-scan counter: only grows; reader zeroes it (main thread).
struct WaterworksScanStats { long waterworksPartsScanned = 0; };
WaterworksScanStats& Waterworks_ScanStats();

#endif
