#pragma once
#include <array>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "envflag.h"

namespace s0record {

// Debug recorder: off unless S0_RECORD is set; writes go to S0_RECORD_FILE (default s0record.txt).
bool Enabled();
std::string Path();
void AppendLine(const std::string& line);
void AppendBlock(const std::vector<std::string>& lines);

// One s0sites::Column snapshot plus the drawn ground height, in integer units.
struct ColumnRec {
    int i = 0, j = 0;
    int64_t bedUm = 0;
    int32_t depthUm = 0;
    int16_t roofK0 = 0, roofK1 = 0;
    int64_t riverMm3s = 0;
    uint8_t flow = 0, cross = 0; // (uint8_t)swe / s0sites::Flow values
    int32_t widthMm = 0, carvedUm = 0, slopeE6 = 0, cutUm = 0, naturalDepthUm = -1;
    bool head = false, underSea = false;
    int64_t groundUm = -1;
};

struct FootRec {
    std::array<int64_t, 4> x{}, y{};
    int64_t z0 = 0, z1 = 0;
};

struct RockRec {
    int i = 0, j = 0;
    bool placed = false, underSea = false;
    int32_t cutTopUm = INT32_MIN;
    std::array<uint16_t, 16> cutMask{};
    std::array<uint16_t, 4> cutEdge{};
    std::vector<std::pair<int64_t, int64_t>> solid, whole; // z spans [z0, z1)
    std::vector<FootRec> cells;
};

struct PosRec { uint64_t tick = 0; int px = 0, py = 0; };
struct HashRec { uint64_t tick = 0; uint64_t hash = 0; };
struct CmdRec { int kind = 0; uint64_t who = 0; int64_t um = 0; int what = 0; std::vector<RockRec> rocks; };

bool WriteColumns(const std::string& path, const std::vector<ColumnRec>& columns, const std::vector<RockRec>& rocks);
bool ReadColumns(const std::string& path, std::vector<ColumnRec>& columns, std::vector<RockRec>& rocks);
bool ReadColumns(const std::string& path, std::vector<ColumnRec>& columns, std::vector<RockRec>& rocks, std::vector<PosRec>& positions, std::vector<HashRec>& hashes, std::vector<CmdRec>& cmds);

} // namespace s0record
