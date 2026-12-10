#pragma once

// (#3353) The gear bench in play: the glue between the bench engine (gearbench.h: salvage a copy into shards, add a chosen
// affix to a plain copy) and the game. The bench is the anvil: an action only goes through within kGearBenchRange of one.
// An offline or hosting player's UI applies it to its own inventory; a joined player's request goes to the server.

#include <cstdint>
#include <functional>
#include <string>
#include <raylib.h>

#include "gearbench.h"

class Inventory;
class Planetoid;
class Scene;

constexpr double kGearBenchRange = 4.0; // m from the player's feet to an anvil

double GearBenchPlay_AnvilDistanceAt(const Planetoid& body, Vector3 bodyLocal); // m from bodyLocal (body-local) to the nearest anvil on body; -1 when none
double GearBenchPlay_AnvilDistance(Scene& world); // m from the local player's feet to the nearest anvil on the body they are on; -1 when none

// op 1 salvages, 2 adds the affix, 3 rerolls the affixes, 4 raises the rarity by one; the copy is found by its class and
// record; anvilDist < 0 or > kGearBenchRange refuses with "Needs an anvil within 4 m". Used by an offline or hosting player's
// UI (the local inventory) and by the host for a joined player's request.
GearBenchResult GearBenchPlay_Apply(Inventory& inv, int op, const std::string& item, const std::string& data, const std::string& affix, double anvilDist, uint64_t seed);

// Set while joined (main.cpp): the bench is a request to the server.
inline std::function<void(int op, const std::string& item, const std::string& data, const std::string& affix)> gGearBenchRequest;

// (#3353) A bench click by the local player. Joined (gGearBenchRequest set): sends the request, the server decides and
// answers (inventory deltas or a chat line). Otherwise (offline or hosting): applies it to the local `inventory` at the
// local anvil distance with a random seed, and toasts the result.
void GearBenchPlay_Do(Scene& world, int op, const std::string& item, const std::string& data, const std::string& affix);

// (#3353) The gear bench section of the Crafting tab (ImGui): shards held, Salvage on a copy above Common, the affixes a plain
// copy may take. Nothing is drawn when the bag has no gear the bench could work on.
void GearBenchPlay_DrawUI(Scene& world);
