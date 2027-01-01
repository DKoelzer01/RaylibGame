#pragma once

#include <cstdint>
#include <raylib.h>

#include "historydb.h"

// A sampler never returns biome 0 for a land (non-ocean) sample; biome 0
// means exactly "ocean region". db must hold no regions on entry: neighbour
// ids assume ids start at 0.
struct RegionSample { float heightM = 0; int biome = 0; bool ocean = false; int riverSize = 0; };
using RegionSampler = RegionSample (*)(Vector3 unitDir, const void* ctx);
void BuildHistoryRegions(HistoryDb& db, float radius, RegionSampler sample, const void* ctx);
