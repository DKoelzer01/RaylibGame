#ifndef STRATA_H
#define STRATA_H

// Rock strata (Plan 9 step 3, #587, folds in #581). One data source for the rock under a place: the erosion bake reads
// its hardness and erodibility (cliff bands where a resistant layer crops out, caprock mesas, buttes, talus), the mesher
// its surface material where rock shows (cliffs, scree, cave walls), and digging its item (with its gem).
//
// A column (StrataColumn, from region-scale fields only, so the bake's cells and the mesher's vertices agree) holds the
// province and how its layers lie; Strata_RockAt gives the rock at a height. Heights are in the bake's simulation units
// (the bake rescales its result by PlanetErosion::heightScale: divide a final height by it first).
#include "rockseq.h"
#include <raylib.h>
#include <algorithm>
#include <cstdint>
#include <string>
#include <vector>

enum class RockType : uint8_t { Soft = 0, Granite, Basalt, Sandstone, Limestone, Marble, Shale, Count };

struct StrataColumn {
    uint8_t province = 0;   // 0 layered sedimentary rock, 1 a granite core (mountains), 2 basalt (sea floor, volcanic), 3 karst limestone
    uint8_t hardShare = 115; // of 255: the share of resistant layers (sedimentary / basalt flows)
    float offset = 0.0f;    // m: the layers' warp and tilt here (added to the height before layering)
    float thick = 80.0f;    // m: layer thickness
    // (#1990) The biome's bake multipliers here (BiomeVariantTable::BakeMul; 1 = as before): only the erosion bake reads
    // them, from its own strata callback (PlanetField::bakeStrataColumn).
    float kMul = 1.0f, talusMul = 1.0f, creepMul = 1.0f, glacialMul = 1.0f;
    float upliftMul = 1.0f; // (#2524) 0 in a swamp: its floor stays where the bake's input put it
    float pinch = 0.5f;     // (#2064) 0..1 a lateral value (~3.5 km): lenticular beds pinch out where it is under their own threshold
    float caprock = 0.0f;   // (#1990 step 4) 0..1 aridity: resistant beds thicken over the soft ones (mesas and buttes)
};

// (#2064) The bed at a height: its index (which picks its rock), where in it the height lies (0 at its base, 1 at its
// top), its thickness (m) and whether it is a resistant one. Beds come in sets of four nominal layers whose thicknesses
// are skewed (many thin beds, a few thick ones), some lenticular; RAYLIBGAME_STRATA_BEDS=0: the even layers of #587.
struct StrataBed { int32_t index; float frac, thick; bool hard; };
StrataBed Strata_BedAt(const StrataColumn& c, float h, unsigned int seed);

// Province and layer geometry from the field's continent value at this place (c: < 0 ocean, > 0.3 well inland) and the
// surface point s (m). `seed` = the planet's terrain seed.
StrataColumn Strata_Column(Vector3 s, float continent, unsigned int seed);
RockType Strata_RockAt(const StrataColumn& c, float h, unsigned int seed);
// (#3678) Rock sequences (rockseq.h): a column that also knows its sequence. Only runtime readers build one
// (PlanetField::rockColumn); the erosion bake keeps plain StrataColumns, so it never changes with the switch. With `seq`
// false (the switch off, or not layered rock) every overload below is the plain column's.
struct RockColumn : StrataColumn {
    bool seq = false;
    float shatter = 0.0f;   // 0..1 on a canyon line (Strata_Shatter): the same beds, weaker (ledges lower, river bed softer)
    bool baked = false;     // within ~200 m of a granite core: harder, limestone is marble
    rockseq::Column q;
};
StrataBed Strata_BedAt(const RockColumn& c, float h, unsigned int seed); // seq: the whole member (no interbeds)
RockType Strata_RockAt(const RockColumn& c, float h, unsigned int seed); // seq: members and interbeds
// RockColumn::shatter from the canyon fault value: a ramp, so the ground never steps across a canyon line's edge.
inline float Strata_Shatter(float fault) {
    const float t = std::clamp((fault - 0.2f) / 0.2f, 0.0f, 1.0f);
    return t * t * (3.0f - 2.0f * t);
}
// The rock's hardness at h. seq: the sequence's (weak caps, the baked zone, shattered canyon rock), else its type's.
float Strata_HardnessAt(const RockColumn& c, float h, unsigned int seed);
// seq: how much of a ledge the member at h makes: 1 a cemented cap, 0.5 a weak one, 0 soft rock.
float Strata_LedgeAt(const RockColumn& c, float h);
RockType Strata_RockAtDepth(const RockColumn& c, Vector3 p, float h, float depth, float hScale, unsigned int seed);
RockType Strata_FineRock(const RockColumn& c, float h, RockType r); // seq: the fine beds' sibling rock, else r

// (#2517) The rock at body-local point p (m), h as for Strata_RockAt, `depth` m under the ground and hScale the bake's
// height scale (metres per h unit). Within 15 m of the ground it is Strata_RockAt (the surface, the bake and the cliffs keep
// theirs); deeper, a 3D field takes over by 40 m: sedimentary beds warp and carry lenses, and under the sediment pile
// (200-500 m) the crystalline basement is blobs of granite, plain rock and marble cut by thin basalt dykes. Underground
// rock was flat sheets by height alone. RAYLIBGAME_STRATA_DEEP=0: Strata_RockAt at every depth.
RockType Strata_RockAtDepth(const StrataColumn& c, Vector3 p, float h, float depth, float hScale, unsigned int seed);
// (#3678 slice 1, ruled 2026-12-11) The shared rock province field: which rock province a place belongs to, a pure
// function of (seed, unit direction dir, depth m under the surface) only - no continent, no elevation, no erosion bake
// (it is generated before the bake and will feed it). Ids are StrataColumn::province's (0 layered sedimentary,
// 1 granite core, 2 basalt volcanic, 3 karst limestone). Integer cell hashes + double interpolation: bit-identical on
// every run. Not wired into any consumer yet; `depth` is pinned for the wiring slices (the basement under the
// sediment pile), the surface province does not read it yet.
uint8_t Strata_RockProvince(Vector3 dir, unsigned int seed, float depth = 0.0f);
float Strata_Hardness(RockType r);     // 0 soft .. 1 hardest: the bake's talus limit
float Strata_Erodibility(RockType r);  // the stream-power multiplier (soft ~1.5, granite 0.15)
// (#3678 step 1 groundwork, RAYLIBGAME_RIVER_REACHES) The river rock: hardness 0..1 at surface point s (m) and height h
// (as for Strata_RockAt), with a seeded hardness per bed and thin sub-beds, some of them interbeds (share 0.32), varying
// sideways over ~3.5 km; in a granite core, fracture zones instead. hScale: metres per h unit; canyon: a canyon column has
// no sub-beds. A second rock model beside Strata_RockAt until step 2: the erosion bake must NEVER call it (it would change
// the bake without a term in ErosionParamsKey). Values are the falls census's (column B).
float Strata_ReachHardness(const StrataColumn& c, Vector3 s, float h, float hScale, bool canyon, unsigned int seed);
const char* Strata_Item(RockType r);   // its items.txt id ("stone" for soft rock)
// Fault scarps (#590): metres a few long curved faults raise the land at surface point s (0 off them; the bake input).
float Strata_FaultUplift(Vector3 s, unsigned int seed);
// The fault field itself (#1248: Earth ley lines follow the faults): the signed value whose zero crossing is the fault line
// (> 0 on the raised side; ~4e-5 per metre across it), and the region weight (0 outside the rare fault regions).
float Strata_FaultValue(Vector3 s, unsigned int seed, float* region);
// Folded strata (#591): 0..1, the weight of the fold regions (cuestas, hogbacks) at surface point s.
float Strata_FoldWeight(Vector3 s, unsigned int seed);
// #591: 0..1 across a resistant sedimentary layer at height h (0 in soft beds): a ridge profile for the bake input.
float Strata_OutcropBump(const StrataColumn& c, float h, unsigned int seed);
// Karst (#592): 0..1 weight of the karst regions (~10 km), and the towers (+) and dolines (-) there, in metres.
float Strata_KarstWeight(Vector3 s, unsigned int seed);
float Strata_KarstRelief(Vector3 s, unsigned int seed);
// #1052: the dolines whose surface centre (on the sphere of radius R) lies in the box [lo, hi): centre direction, bowl
// radius and depth there (before the karst weight), and a stable id.
struct KarstDoline { Vector3 dir; float radius, depth; uint32_t id; };
void Strata_KarstDolines(Vector3 lo, Vector3 hi, float R, unsigned int seed, std::vector<KarstDoline>& out);
// Volcanoes (#593): metres a volcano adds at surface point s (cones 1-3 km, craters/calderas), 0 off them; weight =
// 0..1 proximity to the vent (the cone's basalt-and-ash province).
float Strata_Volcano(Vector3 s, float planetRadius, unsigned int seed, float* weight = nullptr);
inline bool gStrataFolds = true; // #591; RAYLIBGAME_FOLDS=0 for A/B (its own bake cache)
inline bool gStrataBeds = true;  // #2064: skewed, lenticular beds and fault throw; RAYLIBGAME_STRATA_BEDS=0 for A/B (its own bake cache)
inline bool gStrataDeep = true;  // #2517: the underground rock from a 3D field; RAYLIBGAME_STRATA_DEEP=0 for A/B (mesh only, no bake)
inline bool gStrataSeq = false;    // #3678: rock sequences; RAYLIBGAME_ROCKSEQ=1 (never read by the bake)
// The switch changes the ground, so host and client must match: a host with it on adds this line to the Welcome's
// worldgen text (WorldGenParams_FromText skips it).
constexpr const char* kRockSeqJoinLine = "rockSeq 1\n";
// What a joining player reads when the host's text and this game's switch differ; "" when they agree.
std::string Strata_JoinRefusal(const std::string& worldgen, bool on);
inline bool gStrataClimate = true; // #1990 step 4: caprock where dry, karst where humid; RAYLIBGAME_STRATA_CLIMATE=0 for A/B

#endif
