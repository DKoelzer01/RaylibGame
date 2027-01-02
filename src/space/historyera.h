#pragma once

#include <cstdint>

#include "historydb.h"

// Era A site kinds.
constexpr int32_t kHistSiteTown = 0;
constexpr int32_t kHistSiteTemple = 1;

// Era A fact kinds.
constexpr int32_t kHistFactFounding = 0;
constexpr int32_t kHistFactTempleFounding = 1;
constexpr int32_t kHistFactDisaster = 2;
constexpr int32_t kHistFactWar = 3;
constexpr int32_t kHistFactRuin = 4;

uint32_t History_Roll(uint64_t seed, int32_t tick, uint32_t entity, uint32_t rule);
void History_RunEraA(HistoryDb& db, uint64_t seed);
