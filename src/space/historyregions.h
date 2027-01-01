#pragma once

#include <cstdint>
#include <raylib.h>

#include "historydb.h"

struct RegionSample { float heightM = 0; int biome = 0; bool ocean = false; int riverSize = 0; };
using RegionSampler = RegionSample (*)(Vector3 unitDir, const void* ctx);
void BuildHistoryRegions(HistoryDb& db, float radius, RegionSampler sample, const void* ctx);
