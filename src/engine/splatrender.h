#pragma once
#include <cstdint>
#include <vector>
#include <raylib.h>
#include "splat.h"

// Prototype Gaussian splat renderer (#3834 step 2): uploads a splat cloud to one SSBO and draws it
// unsorted, one instanced quad per splat. Off unless RAYLIBGAME_SPLATS is set.
bool SplatRender_Enabled();
bool SplatRender_Init(); // false when disabled or GL < 4.3 (no GL calls in those cases)
void SplatRender_Shutdown();
void SplatRender_Upload(const std::vector<Splat>& splats); // no-op unless initialised
void SplatRender_Draw(Matrix view, Matrix projection, Vector3 renderOrigin);
int SplatRender_LastCount(); // splats drawn in the last Draw call, else 0

// `count` deterministic test splats in a ball of radius 2 m around `center` (tests only).
std::vector<Splat> SplatTestCloud(int count, uint32_t seed, Vector3 center);
