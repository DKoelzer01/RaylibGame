#ifndef WIRENET_H
#define WIRENET_H
// (#160 part 2) Wire runs between machine connectors on the conduit sub-grid; pure data and logic.
#include "signalsim.h"
#include <functional>
#include <map>
#include <string>
#include <vector>

struct WireConnector { CInt3 slot; int owner = -1; int port = -1; };
struct WirePlaceResult { bool ok = false; std::string why; std::vector<int> joinsRuns; std::vector<int> portIdx; std::vector<CInt3> blocked; };
bool Wire_ValidRun(const WireRun& run, std::string* why);
std::vector<CInt3> Wire_Slots(const WireRun& run);
WirePlaceResult Wire_CheckPlace(const WireRun& run, const ConduitOccupancy& occ, const std::map<int, WireRun>& runs, const std::function<bool(CInt3 cell)>& solidCell, const std::vector<WireConnector>& connectors);
std::string Wire_SaveRuns(const std::vector<WireRun>& runs);
bool Wire_LoadRuns(const std::string& text, std::vector<WireRun>& out, std::string* why);
std::vector<ConduitPortHit> Wire_ConnectorHits(const std::vector<WireRun>& runs, const std::vector<WireConnector>& connectors);
SignalGraph Wire_Graph(const std::vector<WireRun>& runs, const std::vector<WireConnector>& connectors);
#endif
