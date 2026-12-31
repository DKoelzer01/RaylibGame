#pragma once

// Magic machines (#1252, #1327; the magic doc sections 1 and 3.2), behind RAYLIBGAME_MAGIC:
// - the mana siphon: set on a ley node (within 8 m), it fills empty mana jars with the node's kind; anywhere else it idles;
// - the mana dynamo: an LV generator that burns jars of mana (machines.txt; nothing to steer);
// - the research table: not a machine; standing by it (6 m) lets the Tome tab spend items for their aspects.

#include <string>
#include <cstdint>

class Scene;
class ManaField;
#include <raylib.h>

// The jar a siphon at this body-local point fills: "jar_<kind>" of the nearest node within 8 m (a compound outside the
// first slice gives its first base kind's jar), or "jar_none" (it idles).
constexpr double kSiphonSlotSeconds = 36.0; // (#1347) GUESS: a jar takes 30 s
std::string MagicMachines_SiphonJar(const ManaField& f, Vector3 local);
uint32_t MagicMachines_SiphonNode(const ManaField& f, Vector3 local);
// (#6727) True iff a ley node is within 8 m of the body-local point (the anchor stone's placement gate).
bool MagicMachines_NearLeyNode(const ManaField& f, Vector3 local);
bool MagicMachines_SiphonsTurn(int ordinal, int count, double now);
void MagicMachines_Update(Scene& world, double now); // siphons steered, the research table's reach (twice a second)
bool MagicMachines_NearResearchTable();              // the local player stood within 6 m of one at the last update

// (#2772) Magic sight shows mana flowing into a siphon: a line of motes from its node's glow to the siphon, arcing up,
// in the node's kind's colour, brighter on the siphon's turn. The siphons are the ones the last update found.
constexpr int kSiphonMotes = 10;          // per stream
constexpr float kSiphonMoteSpeed = 0.5f;  // of the path per second (2 s from the node to the siphon)
constexpr float kSiphonArcM = 1.2f;       // m the path rises over its middle
// Where a mote is along a stream at game time `t` (0 at the node, 1 at the siphon) and how bright (0..1: fading in
// at the node and out at the siphon).
float MagicMachines_MoteAlong(int mote, double t);
float MagicMachines_MoteAlpha(float along);
void MagicMachines_DrawStreams(Scene& world);
int MagicMachines_StreamsDrawn(); // streams drawn by the last MagicMachines_DrawStreams
