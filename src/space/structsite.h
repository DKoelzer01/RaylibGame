#pragma once
// The shared site stage (#3980, docs/project/design/buildgen-plan-stack.md section 2): data and pure functions that say
// which terrain edit a plot needs. Nothing here writes the world: the caller queues the edits.
#include <map>
#include <string>
#include <vector>
#include "voxel.h" // TerrainEdit
#include "structplan.h" // SpRole, Part

enum class SiteMode : uint8_t { Surface, Embedded, Hanging, CaveWall, Underground }; // how a plot sits against the ground

// The plot cells a building takes: x, z over all its parts; y from the lowest roof cell to the highest (all inclusive).
struct SiteRoof { Int3 lo, hi; };

constexpr float kSiteClearMargin = 1.0f; // m round the footprint, as the ground pad

// "roof metres" lines ('#' comments) -> roof type to clear height.
std::map<std::string, float> Site_ParseRoofClear(const std::string& text);
// Metres to clear above the roof, 0 = off. Only Surface clears: the other modes keep their overburden. styleClear (a
// style's clear_above) wins when it is 0 or more, else the roof type's default in resources/data/roof_clear.txt
// (a roof type not listed there: off).
float Site_ClearAbove(SiteMode mode, const std::string& roof, float styleClear);
// False when no part has the Roof role (roles are filled by the v2 shell only) or roles and parts don't match.
bool Site_RoofExtent(const std::vector<Part>& parts, const std::vector<SpRole>& roles, SiteRoof& out);
// The carve that clears the ground from the eaves to `height` m over the top of the roof, `margin` m round the
// footprint, in body coords. `roof` is in plot cells (parts already turned and shifted). False: height 0, no edit.
bool Site_ClearAboveEdit(const Plot& plot, const SiteRoof& roof, float height, TerrainEdit& out, float margin = kSiteClearMargin);
