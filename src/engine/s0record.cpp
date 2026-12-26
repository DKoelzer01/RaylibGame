#include "s0record.h"

#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <mutex>
#include <sstream>
#include <type_traits>

namespace s0record {

bool Enabled() { return EnvFlag("S0_RECORD"); }

std::string Path() {
    const char* e = std::getenv("S0_RECORD_FILE");
    return (e && e[0]) ? std::string(e) : std::string("s0record.txt");
}

namespace {
// One mutex for all appends so lines/blocks from different threads stay whole, and the last path written so
// the first write to a new path truncates a stale file instead of appending to it.
std::mutex& AppendMutex() { static std::mutex m; return m; }
std::string& LastAppendPath() { static std::string p; return p; }
std::ofstream OpenAppend() {
    std::string path = Path();
    std::ios::openmode mode = (path != LastAppendPath()) ? std::ios::trunc : std::ios::app;
    LastAppendPath() = path;
    return std::ofstream(path, mode);
}
} // namespace

void AppendLine(const std::string& line) {
    if (!Enabled()) return;
    std::lock_guard<std::mutex> lock(AppendMutex());
    std::ofstream out = OpenAppend();
    if (!out) return;
    out << line << '\n';
}

void AppendBlock(const std::vector<std::string>& lines) {
    if (!Enabled()) return;
    std::lock_guard<std::mutex> lock(AppendMutex());
    std::ofstream out = OpenAppend();
    if (!out) return;
    for (const auto& line : lines) out << line << '\n';
}

namespace {

// Parse one integer token strictly (whole token, in range) so a malformed line is rejected, not silently truncated.
template <typename T>
bool ParseInt(const std::string& tok, T& out) {
    try {
        size_t used = 0;
        if constexpr (std::is_signed<T>::value) {
            long long v = std::stoll(tok, &used);
            if (used != tok.size()) return false;
            if (v < static_cast<long long>(std::numeric_limits<T>::min()) || v > static_cast<long long>(std::numeric_limits<T>::max()))
                return false;
            out = static_cast<T>(v);
        } else {
            unsigned long long v = std::stoull(tok, &used);
            if (used != tok.size()) return false;
            if (v > static_cast<unsigned long long>(std::numeric_limits<T>::max())) return false;
            out = static_cast<T>(v);
        }
        return true;
    } catch (...) {
        return false;
    }
}

bool ParseBool(const std::string& tok, bool& out) {
    if (tok == "0") { out = false; return true; }
    if (tok == "1") { out = true; return true; }
    return false;
}

std::vector<std::string> Split(const std::string& line) {
    std::vector<std::string> toks;
    std::istringstream in(line);
    std::string t;
    while (in >> t) toks.push_back(t);
    return toks;
}

} // namespace

bool WriteColumns(const std::string& path, const std::vector<ColumnRec>& columns, const std::vector<RockRec>& rocks) {
    std::ofstream out(path, std::ios::trunc);
    if (!out) return false;
    for (const auto& c : columns) {
        out << "COL " << c.i << ' ' << c.j << ' ' << c.bedUm << ' ' << c.depthUm << ' ' << c.roofK0 << ' ' << c.roofK1 << ' '
            << c.riverMm3s << ' ' << static_cast<int>(c.flow) << ' ' << static_cast<int>(c.cross) << ' ' << c.widthMm << ' '
            << c.carvedUm << ' ' << c.slopeE6 << ' ' << c.cutUm << ' ' << c.naturalDepthUm << ' ' << (c.head ? 1 : 0) << ' '
            << (c.underSea ? 1 : 0) << ' ' << c.groundUm << '\n';
    }
    for (const auto& r : rocks) {
        out << "ROCK " << r.i << ' ' << r.j << ' ' << (r.placed ? 1 : 0) << ' ' << (r.underSea ? 1 : 0) << ' ' << r.cutTopUm;
        for (uint16_t v : r.cutMask) out << ' ' << v;
        for (uint16_t v : r.cutEdge) out << ' ' << v;
        out << '\n';
        for (const auto& s : r.solid) out << "SPAN " << r.i << ' ' << r.j << " solid " << s.first << ' ' << s.second << '\n';
        for (const auto& s : r.whole) out << "SPAN " << r.i << ' ' << r.j << " whole " << s.first << ' ' << s.second << '\n';
        for (const auto& f : r.cells) {
            out << "CELL " << r.i << ' ' << r.j;
            for (int64_t v : f.x) out << ' ' << v;
            for (int64_t v : f.y) out << ' ' << v;
            out << ' ' << f.z0 << ' ' << f.z1 << '\n';
        }
    }
    return static_cast<bool>(out);
}

bool ReadColumns(const std::string& path, std::vector<ColumnRec>& columns, std::vector<RockRec>& rocks) {
    std::vector<PosRec> positions;
    std::vector<HashRec> hashes;
    std::vector<CmdRec> cmds;
    return ReadColumns(path, columns, rocks, positions, hashes, cmds);
}

bool ReadColumns(const std::string& path, std::vector<ColumnRec>& columns, std::vector<RockRec>& rocks, std::vector<PosRec>& positions, std::vector<HashRec>& hashes, std::vector<CmdRec>& cmds) {
    columns.clear();
    rocks.clear();
    positions.clear();
    hashes.clear();
    cmds.clear();
    // Rocks parsed since the previous CMD belong to that CmdRec; flushed on the next CMD or at EOF.
    std::size_t pendingCmd = cmds.size(); // index into cmds, valid only when pendingCmd < cmds.size()
    std::size_t pendingRockStart = 0;
    std::ifstream in(path);
    if (!in) return false;
    std::string line;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        auto t = Split(line);
        if (t.empty()) return false;
        // Recorder-written lines that are not column/rock data: skip, not parse, so a recorded file reads back.
        if (t[0] == "HEADER" || t[0] == "TICK" || t[0] == "WINDOW" || t[0] == "SPRING" ||
            t[0] == "SAVED" || t[0] == "EXTRA" || t[0] == "WORDS" || t[0] == "WET" || t[0] == "PARTS" ||
            t[0] == "POUR" || t[0] == "TAKE") {
            if (t.size() < 2) return false;
            continue;
        }
        if (t[0] == "POS") {
            if (t.size() != 4) return false;
            PosRec p;
            if (!ParseInt(t[1], p.tick) || !ParseInt(t[2], p.px) || !ParseInt(t[3], p.py)) return false;
            positions.push_back(p);
        } else if (t[0] == "HASH") {
            if (t.size() != 3) return false;
            HashRec h;
            if (!ParseInt(t[1], h.tick) || !ParseInt(t[2], h.hash)) return false;
            hashes.push_back(h);
        } else if (t[0] == "CMD") {
            if (t.size() != 13) return false;
            CmdRec c;
            if (!ParseInt(t[1], c.kind) || !ParseInt(t[2], c.who) || !ParseInt(t[7], c.um) || !ParseInt(t[12], c.what)) return false;
            // Validate the float tokens strictly (whole token), discarding their values.
            for (int idx : {3, 4, 5, 6, 9, 10, 11}) {
                const std::string& tok = t[idx];
                try {
                    size_t used = 0;
                    (void)std::stod(tok, &used);
                    if (used != tok.size()) return false;
                } catch (...) {
                    return false;
                }
            }
            // Flush rocks belonging to the previous CMD, then remember the start for this one.
            if (pendingCmd < cmds.size())
                cmds[pendingCmd].rocks.assign(rocks.begin() + static_cast<std::ptrdiff_t>(pendingRockStart), rocks.end());
            cmds.push_back(c);
            pendingCmd = cmds.size() - 1;
            pendingRockStart = rocks.size();
        } else if (t[0] == "COL") {
            if (t.size() != 18) return false;
            ColumnRec c;
            if (!ParseInt(t[1], c.i) || !ParseInt(t[2], c.j) || !ParseInt(t[3], c.bedUm) || !ParseInt(t[4], c.depthUm) ||
                !ParseInt(t[5], c.roofK0) || !ParseInt(t[6], c.roofK1) || !ParseInt(t[7], c.riverMm3s) ||
                !ParseInt(t[8], c.flow) || !ParseInt(t[9], c.cross) || !ParseInt(t[10], c.widthMm) ||
                !ParseInt(t[11], c.carvedUm) || !ParseInt(t[12], c.slopeE6) || !ParseInt(t[13], c.cutUm) ||
                !ParseInt(t[14], c.naturalDepthUm) || !ParseBool(t[15], c.head) || !ParseBool(t[16], c.underSea) ||
                !ParseInt(t[17], c.groundUm))
                return false;
            columns.push_back(c);
        } else if (t[0] == "ROCK") {
            if (t.size() != 26) return false;
            RockRec r;
            if (!ParseInt(t[1], r.i) || !ParseInt(t[2], r.j) || !ParseBool(t[3], r.placed) || !ParseBool(t[4], r.underSea) ||
                !ParseInt(t[5], r.cutTopUm))
                return false;
            for (int k = 0; k < 16; ++k)
                if (!ParseInt(t[6 + k], r.cutMask[k])) return false;
            for (int k = 0; k < 4; ++k)
                if (!ParseInt(t[22 + k], r.cutEdge[k])) return false;
            rocks.push_back(r);
        } else if (t[0] == "SPAN") {
            if (t.size() != 6 || rocks.empty()) return false;
            int i, j;
            int64_t z0, z1;
            if (!ParseInt(t[1], i) || !ParseInt(t[2], j) || !ParseInt(t[4], z0) || !ParseInt(t[5], z1)) return false;
            RockRec* r = nullptr;
            for (auto& cand : rocks)
                if (cand.i == i && cand.j == j) r = &cand;
            if (!r) return false;
            if (t[3] == "solid") r->solid.emplace_back(z0, z1);
            else if (t[3] == "whole") r->whole.emplace_back(z0, z1);
            else return false;
        } else if (t[0] == "CELL") {
            if (t.size() != 13 || rocks.empty()) return false;
            int i, j;
            if (!ParseInt(t[1], i) || !ParseInt(t[2], j)) return false;
            RockRec* r = nullptr;
            for (auto& cand : rocks)
                if (cand.i == i && cand.j == j) r = &cand;
            if (!r) return false;
            FootRec f;
            for (int k = 0; k < 4; ++k)
                if (!ParseInt(t[3 + k], f.x[k])) return false;
            for (int k = 0; k < 4; ++k)
                if (!ParseInt(t[7 + k], f.y[k])) return false;
            if (!ParseInt(t[11], f.z0) || !ParseInt(t[12], f.z1)) return false;
            r->cells.push_back(f);
        } else {
            return false;
        }
    }
    if (pendingCmd < cmds.size())
        cmds[pendingCmd].rocks.assign(rocks.begin() + static_cast<std::ptrdiff_t>(pendingRockStart), rocks.end());
    return !in.bad();
}

} // namespace s0record

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <filesystem>

using namespace s0record;

namespace {
// Same helper as cavekinds.cpp: w64devkit (MinGW) has _putenv_s but no setenv/unsetenv.
void SetEnvVar(const char* name, const char* value) { // value nullptr removes the variable
#ifdef _WIN32
    _putenv_s(name, value ? value : ""); // an empty value removes it on Windows
#else
    if (value) setenv(name, value, 1);
    else unsetenv(name);
#endif
}
} // namespace

TEST(S0Record, ColumnsRoundTrip) {
    ColumnRec c;
    c.i = 3; c.j = -5; c.bedUm = 1234567; c.depthUm = 890; c.roofK0 = 11; c.roofK1 = 22;
    c.riverMm3s = 987654321; c.flow = 2; c.cross = 3; c.widthMm = 456; c.carvedUm = 78;
    c.slopeE6 = 12345; c.cutUm = 67; c.naturalDepthUm = 4321; c.head = true; c.underSea = true; c.groundUm = 7654321;

    RockRec r;
    r.i = 3; r.j = -5; r.placed = true; r.underSea = true; r.cutTopUm = -1234;
    for (int k = 0; k < 16; ++k) r.cutMask[k] = static_cast<uint16_t>(100 + k);
    for (int k = 0; k < 4; ++k) r.cutEdge[k] = static_cast<uint16_t>(200 + k);
    r.solid.emplace_back(-100, 50);
    r.solid.emplace_back(60, 70);
    r.whole.emplace_back(-200, -100);
    FootRec f;
    f.x = {1, 2, 3, 4}; f.y = {-5, -6, -7, -8}; f.z0 = -50; f.z1 = 60;
    r.cells.push_back(f);

    std::string path = (std::filesystem::temp_directory_path() / "s0record_test.txt").string();
    ASSERT_TRUE(WriteColumns(path, {c}, {r}));
    std::vector<ColumnRec> cols;
    std::vector<RockRec> rocks;
    ASSERT_TRUE(ReadColumns(path, cols, rocks));
    ASSERT_EQ(cols.size(), 1u);
    ASSERT_EQ(rocks.size(), 1u);
    const ColumnRec& g = cols[0];
    EXPECT_EQ(g.i, c.i); EXPECT_EQ(g.j, c.j); EXPECT_EQ(g.bedUm, c.bedUm); EXPECT_EQ(g.depthUm, c.depthUm);
    EXPECT_EQ(g.roofK0, c.roofK0); EXPECT_EQ(g.roofK1, c.roofK1); EXPECT_EQ(g.riverMm3s, c.riverMm3s);
    EXPECT_EQ(g.flow, c.flow); EXPECT_EQ(g.cross, c.cross); EXPECT_EQ(g.widthMm, c.widthMm);
    EXPECT_EQ(g.carvedUm, c.carvedUm); EXPECT_EQ(g.slopeE6, c.slopeE6); EXPECT_EQ(g.cutUm, c.cutUm);
    EXPECT_EQ(g.naturalDepthUm, c.naturalDepthUm); EXPECT_EQ(g.head, c.head); EXPECT_EQ(g.underSea, c.underSea);
    EXPECT_EQ(g.groundUm, c.groundUm);
    const RockRec& q = rocks[0];
    EXPECT_EQ(q.i, r.i); EXPECT_EQ(q.j, r.j); EXPECT_EQ(q.placed, r.placed); EXPECT_EQ(q.underSea, r.underSea);
    EXPECT_EQ(q.cutTopUm, r.cutTopUm);
    EXPECT_EQ(q.cutMask, r.cutMask); EXPECT_EQ(q.cutEdge, r.cutEdge);
    EXPECT_EQ(q.solid, r.solid); EXPECT_EQ(q.whole, r.whole);
    ASSERT_EQ(q.cells.size(), 1u);
    EXPECT_EQ(q.cells[0].x, f.x); EXPECT_EQ(q.cells[0].y, f.y);
    EXPECT_EQ(q.cells[0].z0, f.z0); EXPECT_EQ(q.cells[0].z1, f.z1);
}

TEST(S0Record, DisabledByDefault) {
    SetEnvVar("S0_RECORD", nullptr);
    EXPECT_FALSE(Enabled());
}

TEST(S0Record, AllRecordTypesRoundTrip) {
    std::string path = (std::filesystem::temp_directory_path() / "s0record_all_types_test.txt").string();
    SetEnvVar("S0_RECORD", "1");
    SetEnvVar("S0_RECORD_FILE", path.c_str());
    AppendLine("HEADER 1 2");
    AppendLine("SPRING 1 2 3 0");
    AppendLine("SAVED 0 0 1 2 0 0");
    AppendLine("CMD 0 1 2 3 4 5 6 7 8 9 10 0");
    AppendLine("TICK 1 2 3 4 5");
    AppendLine("WINDOW 1 2 3 4");
    AppendLine("EXTRA 1 2 3 4");
    AppendLine("WORDS 0");
    AppendLine("WET 7");
    // One COL line in WriteColumns format.
    ColumnRec c;
    c.i = 3; c.j = -5; c.bedUm = 1234567; c.depthUm = 890; c.roofK0 = 11; c.roofK1 = 22;
    c.riverMm3s = 987654321; c.flow = 2; c.cross = 3; c.widthMm = 456; c.carvedUm = 78;
    c.slopeE6 = 12345; c.cutUm = 67; c.naturalDepthUm = 4321; c.head = true; c.underSea = true; c.groundUm = 7654321;
    std::ostringstream col;
    col << "COL " << c.i << ' ' << c.j << ' ' << c.bedUm << ' ' << c.depthUm << ' ' << c.roofK0 << ' ' << c.roofK1 << ' '
        << c.riverMm3s << ' ' << static_cast<int>(c.flow) << ' ' << static_cast<int>(c.cross) << ' ' << c.widthMm << ' '
        << c.carvedUm << ' ' << c.slopeE6 << ' ' << c.cutUm << ' ' << c.naturalDepthUm << ' ' << (c.head ? 1 : 0) << ' '
        << (c.underSea ? 1 : 0) << ' ' << c.groundUm;
    AppendLine(col.str());
    AppendLine("PARTS 1");
    AppendLine("POUR 1 2 300");
    AppendLine("TAKE 1 2 300 200");
    AppendLine("ROCK 3 -5 1 1 -1234 100 101 102 103 104 105 106 107 108 109 110 111 112 113 114 115 200 201 202 203");
    AppendLine("SPAN 3 -5 solid -100 50");
    AppendLine("CELL 3 -5 1 2 3 4 -5 -6 -7 -8 -50 60");
    AppendLine("POS 60 10 20");
    AppendLine("HASH 60 123456789");
    std::vector<ColumnRec> cols;
    std::vector<RockRec> rocks;
    std::vector<PosRec> positions;
    std::vector<HashRec> hashes;
    std::vector<CmdRec> cmds;
    ASSERT_TRUE(ReadColumns(path, cols, rocks, positions, hashes, cmds));
    ASSERT_EQ(positions.size(), 1u);
    EXPECT_EQ(positions[0].tick, 60u);
    EXPECT_EQ(positions[0].px, 10);
    EXPECT_EQ(positions[0].py, 20);
    ASSERT_EQ(hashes.size(), 1u);
    EXPECT_EQ(hashes[0].tick, 60u);
    EXPECT_EQ(hashes[0].hash, 123456789u);
    ASSERT_EQ(cmds.size(), 1u);
    EXPECT_EQ(cmds[0].kind, 0);
    EXPECT_EQ(cmds[0].who, 1u);
    EXPECT_EQ(cmds[0].um, 6);
    EXPECT_EQ(cmds[0].what, 0);
    ASSERT_EQ(cmds[0].rocks.size(), 1u);
    ASSERT_EQ(cols.size(), 1u);
    ASSERT_EQ(rocks.size(), 1u);
    EXPECT_EQ(rocks[0].i, 3);
    EXPECT_EQ(rocks[0].j, -5);
    ASSERT_EQ(rocks[0].solid.size(), 1u);
    ASSERT_EQ(rocks[0].cells.size(), 1u);
    const ColumnRec& g = cols[0];
    EXPECT_EQ(g.i, c.i); EXPECT_EQ(g.j, c.j); EXPECT_EQ(g.bedUm, c.bedUm); EXPECT_EQ(g.depthUm, c.depthUm);
    EXPECT_EQ(g.roofK0, c.roofK0); EXPECT_EQ(g.roofK1, c.roofK1); EXPECT_EQ(g.riverMm3s, c.riverMm3s);
    EXPECT_EQ(g.flow, c.flow); EXPECT_EQ(g.cross, c.cross); EXPECT_EQ(g.widthMm, c.widthMm);
    EXPECT_EQ(g.carvedUm, c.carvedUm); EXPECT_EQ(g.slopeE6, c.slopeE6); EXPECT_EQ(g.cutUm, c.cutUm);
    EXPECT_EQ(g.naturalDepthUm, c.naturalDepthUm); EXPECT_EQ(g.head, c.head); EXPECT_EQ(g.underSea, c.underSea);
    EXPECT_EQ(g.groundUm, c.groundUm);
    SetEnvVar("S0_RECORD", nullptr);
    SetEnvVar("S0_RECORD_FILE", nullptr);
}

TEST(S0Record, AppendBlockWritesAllLines) {
    std::string path = (std::filesystem::temp_directory_path() / "s0record_block_test.txt").string();
    SetEnvVar("S0_RECORD", "1");
    SetEnvVar("S0_RECORD_FILE", path.c_str());
    AppendBlock({"alpha 1", "beta 2", "gamma 3"});
    std::ifstream in(path);
    ASSERT_TRUE(in.good());
    std::vector<std::string> got;
    std::string line;
    while (std::getline(in, line)) got.push_back(line);
    ASSERT_EQ(got.size(), 3u);
    EXPECT_EQ(got[0], "alpha 1");
    EXPECT_EQ(got[1], "beta 2");
    EXPECT_EQ(got[2], "gamma 3");
    SetEnvVar("S0_RECORD", nullptr);
    SetEnvVar("S0_RECORD_FILE", nullptr);
}
#endif // RAYLIBGAME_UNIT_TESTS
