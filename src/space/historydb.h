#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

struct HistoryNeighbour { uint32_t region = 0; int32_t travelCost = 0; };
struct HistoryRegion { uint32_t face = 0; int32_t cellX = 0, cellY = 0; int32_t biome = 0; int32_t meanHeight = 0; int32_t slopeClass = 0; bool coast = false; int32_t riverSize = 0; int32_t oreHint = 0; int32_t fertility = 0; std::vector<HistoryNeighbour> neighbours; };
struct HistoryCulture { uint32_t nameGenerator = 0; int32_t values[6] = {}; uint32_t religion = 0; uint32_t lawTable = 0; uint32_t buildingStyle = 0; int32_t era = 0; };
struct HistoryRelation { uint32_t other = 0; int32_t value = 0; };
struct HistoryFaction { uint32_t culture = 0; int32_t kind = 0; uint32_t capitalSite = 0; uint32_t leaderFigure = 0; int32_t goals[3] = {}; std::vector<HistoryRelation> relations; std::vector<uint32_t> grievanceFacts; int32_t wealth = 0; int32_t strength = 0; };
struct HistorySite { uint32_t region = 0; int32_t kind = 0; uint32_t ownerFaction = 0; int32_t population = 0; int32_t prosperity = 0; int32_t defence = 0; int32_t stock[5] = {}; int32_t founded = 0; bool ruined = false; int32_t era = 0; };
struct HistoryFigure { uint32_t culture = 0; uint32_t faction = 0; int32_t born = 0; int32_t died = 0; int32_t role = 0; int32_t traits[4] = {}; bool notable = false; };
struct HistoryFact { uint32_t id = 0; int32_t date = 0; int32_t kind = 0; uint32_t actors[3] = {}; uint32_t site = 0; uint32_t region = 0; uint32_t object = 0; int32_t magnitude = 0; uint32_t causeFact = 0; int32_t era = 0; uint32_t flags = 0; };
constexpr uint32_t kHistFactPublic = 1, kHistFactSecret = 2, kHistFactLegend = 4;

class HistoryDb {
 public:
  uint32_t AddRegion(const HistoryRegion&); uint32_t AddCulture(const HistoryCulture&); uint32_t AddFaction(const HistoryFaction&); uint32_t AddSite(const HistorySite&); uint32_t AddFigure(const HistoryFigure&); uint32_t AddFact(const HistoryFact&);
  const HistoryRegion* Region(uint32_t) const; const HistoryCulture* Culture(uint32_t) const; const HistoryFaction* Faction(uint32_t) const; const HistorySite* Site(uint32_t) const; const HistoryFigure* Figure(uint32_t) const; const HistoryFact* Fact(uint32_t) const;
  bool PruneFact(uint32_t);
  size_t RegionCount() const; size_t CultureCount() const; size_t FactionCount() const; size_t SiteCount() const; size_t FigureCount() const; size_t FactCount() const;
  uint64_t ContentHash() const;
 private:
  std::vector<HistoryRegion> regions_; std::vector<HistoryCulture> cultures_; std::vector<HistoryFaction> factions_; std::vector<HistorySite> sites_; std::vector<HistoryFigure> figures_; std::vector<HistoryFact> facts_; std::vector<char> factTombstones_; // 1 = pruned, index = fact id
};
