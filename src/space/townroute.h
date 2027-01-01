#pragma once
#include "town.h"
#include <cstdint>

constexpr float kTownCaravanSpeed = 1.5f; // m/s
constexpr float kTownCaravanWaitSeconds = 1800.0f;

struct TownRouteState { Vector3 dir; bool waiting; int atTown; }; // 0=a, 1=b waiting, -1 travelling

float TownRoute_LegSeconds(const TownSite& a, const TownSite& b, float radius);
bool TownRoute_At(const TownSite& a, const TownSite& b, float radius, double worldTime, TownRouteState* out);
