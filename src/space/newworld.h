#ifndef NEWWORLD_H
#define NEWWORLD_H

// The New World screen (#504): a seed (random by default), the terrain parameters (worldgenparams.h) and a slowly
// turning preview of the planet made from the base noise only (no erosion bake: the menu has no world, #503). The
// main menu opens it for New Game and calls NewWorld_Draw each frame (immediate mode, inside BeginDrawing) until the
// player creates the world or cancels; NewWorld_Apply then sets the seed and writes the parameters beside the save,
// right before the world is generated.
#include "worldgenparams.h"
#include "skills.h"
#include "s0world.h"
#include <cstdint>

struct NewWorldChoice {
    enum Kind { None, Create, Cancel } kind = None;
    unsigned int seed = 0;
    WorldGenParams params;
    int difficulty = 1; // 0 peaceful, 1 normal, 2 hard, 3 easy (appended after hard so old saves keep their numbers): chosen here and kept by the world for good (#526, #3278)
    float xpRate = 1.0f; // (#883) the world's skill XP rate: 0.5, 1, 2 or 5
    WorldLength length = WorldLength::Normal; // (#4284) the world's length preset: chosen here, kept by the world
    bool s0Water = s0world::kNewWorldS0; // (#6067) the Water row (hidden until the go): new (S0) water, else old
};
inline constexpr float kXpRates[4] = { 0.5f, 1.0f, 2.0f, 5.0f }; // (#883) the XP rates the New World screen offers

void NewWorld_Open(bool forServer = false); // a random seed, default parameters, the preview starts building; a server's world has no Water row (old water)
NewWorldChoice NewWorld_Draw();     // each frame while the screen is up; None until a button is pressed
void NewWorld_Apply(const NewWorldChoice& c); // worldGen.seed, and <WorldSavePath()>.worldgen
void NewWorld_Shutdown();           // waits for a preview build in flight (program exit)
void NewWorld_TestCreate(uint32_t seed); // (#2279) tests: the New World screen's next frame returns Create with this seed and its current parameters, as if "Create World" was clicked
// Tests (--test-newworld): the last preview build's time (s, < 0: none yet), and set the parameters as the sliders do.
double NewWorld_PreviewBuildSeconds();
void NewWorld_TestSetParams(const WorldGenParams& p);
// --seed-survey (#532): the preview's map (same sampling and colours) at w x h for a terrain seed, no GL; the
// elevations too when `heights` is given.
#include <raylib.h>
#include <vector>
void NewWorld_RenderMap(unsigned int terrainSeed, float radius, const WorldGenParams& p, int w, int h, std::vector<Color>& out, std::vector<float>* heights);

#endif
