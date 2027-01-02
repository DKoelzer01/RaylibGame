#pragma once

#include "historyregions.h"

class PlanetField;

// ctx is const PlanetField*.
RegionSample PlanetFieldRegionSample(Vector3 unitDir, const void* ctx);
// db must be empty on entry (BuildHistoryRegions contract).
void BuildHistoryRegionsForPlanet(HistoryDb& db, const PlanetField& field);
