#pragma once

// Ruin caches (#2072): sealed containers that ruin sets place (a `cache <kind> x y z` line in resources/structures/*.st).
// They are never broken: aimed at, E held for kCacheHoldSeconds opens one if the opener has what its kind needs
// (CacheNeed). The authority (single player, a host's own player, or the host for a joined client as a machine action)
// rolls the rewards (Caches_Roll, caches.h) and applies them; the cache's part material then carries kCacheOpened, so the
// opened state saves with the plot and reaches every peer as a part edit: a cache opens once per world (user, 2026-11-27).

#include <cstdint>
#include <string>
#include <vector>
#include "caches.h"
#include "cacheopeners.h" // kCacheOpened, CacheOpened (the factory reads them too)
#include "inventory.h"    // InvSlot: the gear copies a cache rolls out
#include "plots.h"

class Planetoid;
class Inventory;
struct PartEdit;

constexpr float kCacheHoldSeconds = 3.0f;   // how long E is held to open one (the user confirmed 3 s, #2072)
constexpr float kCacheReach = 4.0f;         // m: the host's reach check (as machine actions)
constexpr float kCacheShareRadius = 24.0f;  // m, GUESS (#3421): every player this near an opening cache rolls their own gear

inline CacheKind CacheKindOf(const Part& p) { const int k = p.material & 3; return k > 2 ? CacheKind::Small : (CacheKind)k; }
const char* CacheKindName(CacheKind k);     // "sealed cache", "sealed vault", "deep vault"

// What the cache needs is its opener (cacheopeners.h, resources/data/cache_openers.txt): power charged into its lock from a
// grid or a battery bank, a tool (kept) or a part (spent); or any one of the other routes' openers (`also`, #3669). The line the prompt shows while it can't open ("" when it can):
// "Sealed: ..." or, while its lock charges, "Charging 40%: ...".
std::string CacheMissing(const Planetoid& body, const Plot& plot, int part, const Inventory& inv);
// What opening would use now: its own opener when that is there (a jar is never spent on a charged lock), else the first
// `also` opener in `inv`; null while it can't open.
const CacheOpener* CacheOpenerUsable(const Planetoid& body, const Plot& plot, int part, const Inventory& inv);
// The prompt's line while it can open: what the hold spends, and a part-charged lock's "Charging 40%: ".
std::string CacheReadyText(const Planetoid& body, const Plot& plot, int part, const Inventory& inv);

// The cache's id: the world's seed and where the cache is on its body (a ruin is built in the same place on every peer).
uint64_t CacheId(const Planetoid& body, const Plot& plot, const Part& p);
// The opening team's progress, as the roll takes it: its research, and its tier as the highest tier of its done nodes.
CacheTeam CacheTeamOf(int team);

// (#3352) The gear a cache rolls for its opener: the opener's id (0 = the local or host player, else the session id) and
// combat level in; the copies it rolled out (not added to the inventory: the caller adds them as instances, after its
// inventory deltas).
struct CacheGear { uint32_t player = 0; int combatLevel = 0; std::vector<InvSlot> found; };

// The authority opens it: checks it is sealed and the need, spends it, rolls, applies the parts to `inv` (what doesn't fit
// goes to `overflow`) and the team rewards, and marks the part opened (the edits for the clients). False + why: nothing done.
// `gear` (nullptr: no gear is rolled, as before) takes the gear drop, and adds its line to `rolls`.
// `others` (#3421): the other players near it; each takes their own roll (their copies in `found`, no line in `rolls`).
bool Cache_Open(Planetoid& body, Plot& plot, int part, Inventory& inv, int team, std::vector<CacheRoll>& rolls,
                std::vector<std::pair<std::string, int>>& overflow, std::vector<PartEdit>* edits, std::string* why,
                CacheGear* gear = nullptr, std::vector<CacheGear>* others = nullptr);

// The opener's screen: the rolls' lines for a few seconds, and the hold ring while E is held (progress 0..1, <0 none).
void RuinCache_ShowResult(CacheKind kind, const std::vector<std::string>& lines);
void RuinCache_SetHold(float progress);
void RuinCache_DrawHUD();
const std::vector<std::string>& RuinCache_LastResult(); // tests: the lines last shown
// A joined client: a chat line from the host, which sends a cache's result as "Opened the <kind>:" and "  <reward>" lines.
// True when it was one (the result panel shows it; the chat still lists it).
bool RuinCache_TakeHostLine(const std::string& text);
