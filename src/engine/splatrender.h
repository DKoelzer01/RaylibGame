#pragma once
#include <cstdint>
#include <vector>
#include <raylib.h>
#include "splat.h"

// Prototype Gaussian splat renderer (#3834): uploads a splat cloud to one SSBO and draws one instanced quad per splat.
// Step 3: each frame splat_keys.comp writes a depth key per splat and splat_sort.comp radix-sorts the indices, so the quads
// draw back to front through the index buffer (binding 23); RAYLIBGAME_SPLAT_SORT=0 skips both passes. Off unless RAYLIBGAME_SPLATS is set.
bool SplatRender_Enabled();
// RAYLIBGAME_SPLAT_SORT (default on): =0 skips the per-frame sort, which the additive blend does not need.
bool SplatRender_SortEnabled();
int SplatRender_TestCount(); // size of the scene's test cloud: RAYLIBGAME_SPLAT_COUNT, default 3000 (bench hook)
bool SplatRender_Init(); // false when disabled or GL < 4.3 (no GL calls in those cases)
void SplatRender_Shutdown();
void SplatRender_Upload(const std::vector<Splat>& splats); // no-op unless initialised
void SplatRender_Draw(Matrix view, Matrix projection, Vector3 renderOrigin);
int SplatRender_SortedCount(); // splats sorted on the GPU in the last Draw call (0: unsorted or compute unavailable)
int SplatRender_LastCount(); // splats drawn in the last Draw call, else 0

// `count` deterministic test splats in a ball of radius 2 m around `center` (tests only).
std::vector<Splat> SplatTestCloud(int count, uint32_t seed, Vector3 center);

// The sortable key of a view-space depth (what splat_keys.comp computes): ascending key order is ascending float order, so
// negative floats (farther, the camera looks down -z) sort first and a draw in key order is back to front.
uint32_t SplatDepthKey(float viewZ);
// The CPU reference for the GPU sort: splat indices in back-to-front order (stable: ties keep index order).
std::vector<uint32_t> SplatSortOrder(const std::vector<Splat>& splats, Matrix view, Vector3 renderOrigin);
