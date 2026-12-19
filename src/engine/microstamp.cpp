// (#3405) Microblock stamps: named shapes of boxes of bits, from resources/data/micro_stamps.txt. See microstamp.h.
#include "microstamp.h"

#include "netproto.h"
#include "plots.h"

#include <algorithm>
#include <climits>
#include <fstream>
#include <sstream>

namespace {
// The shared list (the game loads it once before the factory runs; read-only afterwards).
std::vector<MicroStamp> gStamps;

// A decimal token as an integer in [0, 64]; rejects signs, spaces and overflow.
bool ParseCoord(const std::string& s, int& out) {
    if (s.empty()) return false;
    long v = 0;
    for (char c : s) {
        if (c < '0' || c > '9') return false;
        v = v * 10 + (c - '0');
        if (v > 64) return false; // a stamp stays within four cells (4 x 16 bits per axis)
    }
    out = (int)v;
    return true;
}
} // namespace

int MicroStamps_Parse(const std::string& text, std::vector<MicroStamp>& out, int* bad) {
    int skipped = 0, good = 0;
    std::istringstream in(text);
    std::string line;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back(); // CRLF files
        std::istringstream ls(line);
        std::string word;
        if (!(ls >> word)) continue; // blank line
        if (word[0] == '#') continue;
        MicroStamp s;
        bool ok = false;
        if (word == "stamp" && (ls >> s.name)) {
            std::vector<MicroStampBox> boxes;
            while (ls >> word) {
                if (word.rfind("cat=", 0) == 0) { // cat=<value>: one token, the value glued to the key
                    s.cat = word.substr(4);
                    if (s.cat.empty()) break;
                    continue;
                }
                if (word != "box") break; // unknown word
                int c[6];
                bool boxOk = true;
                for (int k = 0; k < 6 && boxOk; ++k) boxOk = (ls >> word) && ParseCoord(word, c[k]);
                if (boxOk) for (int k = 0; k < 3; ++k) if (c[k] >= c[k + 3]) { boxOk = false; break; } // hi > lo on every axis
                if (!boxOk) break;
                MicroStampBox b;
                for (int k = 0; k < 3; ++k) { b.lo[k] = c[k]; b.hi[k] = c[k + 3]; }
                boxes.push_back(b);
            }
            bool dup = false;
            for (const MicroStamp& e : out) if (e.name == s.name) dup = true;
            ok = !boxes.empty() && !dup;
            if (ok) { s.boxes = boxes; out.push_back(s); }
        }
        if (ok) ++good; else ++skipped;
    }
    if (bad) *bad = skipped;
    return good;
}

bool MicroStamps_Load(const std::string& path) {
    std::ifstream f(path);
    if (!f) return false;
    std::stringstream ss;
    ss << f.rdbuf();
    gStamps.clear();
    MicroStamps_Parse(ss.str(), gStamps);
    return true;
}

const MicroStamp* MicroStamps_Find(const std::string& name) {
    for (const MicroStamp& s : gStamps) if (s.name == name) return &s;
    return nullptr;
}

const std::vector<MicroStamp>& MicroStamps_All() { return gStamps; }

bool MicroStamp_Expand(const MicroStamp& s, int orient, bool mirror, std::vector<NetMicroBox>& out) {
    if (orient < 0 || orient > 23 || s.boxes.empty()) return false;
    const int* M = Orientation(orient);
    int W = 0; // the stamp's x extent in bits: the mirror plane sits at its far face
    for (const MicroStampBox& b : s.boxes) W = std::max(W, b.hi[0]);
    // Mirror then turn: both corners of every box, per box min/max (the turn may swap axes and flip signs).
    std::vector<NetMicroBox> t(s.boxes.size());
    int lo[3] = { INT_MAX, INT_MAX, INT_MAX }, hi[3] = { INT_MIN, INT_MIN, INT_MIN };
    for (size_t i = 0; i < s.boxes.size(); ++i) {
        const MicroStampBox& b = s.boxes[i];
        int c[2][3]; // the two corners, lo <= hi on every axis
        for (int e = 0; e < 2; ++e) {
            int v[3] = { e ? b.hi[0] : b.lo[0], e ? b.hi[1] : b.lo[1], e ? b.hi[2] : b.lo[2] };
            if (mirror) v[0] = W - v[0]; // x -> W - x: the corners swap so lo < hi
            for (int a = 0; a < 3; ++a) c[e][a] = M[a * 3] * v[0] + M[a * 3 + 1] * v[1] + M[a * 3 + 2] * v[2];
        }
        for (int a = 0; a < 3; ++a) { // the box spans the whole rotated extent on this axis
            const int mn = std::min(c[0][a], c[1][a]), mx = std::max(c[0][a], c[1][a]);
            c[0][a] = mn;
            c[1][a] = mx;
        }
        NetMicroBox nb;
        nb.ox = (uint8_t)c[0][0]; nb.oy = (uint8_t)c[0][1]; nb.oz = (uint8_t)c[0][2];
        nb.sx = (uint8_t)(c[1][0] - c[0][0]); nb.sy = (uint8_t)(c[1][1] - c[0][1]); nb.sz = (uint8_t)(c[1][2] - c[0][2]);
        t[i] = nb;
        for (int a = 0; a < 3; ++a) { lo[a] = std::min(lo[a], (int)nb.ox); hi[a] = std::max(hi[a], (int)(nb.ox + nb.sx)); }
    }
    out.clear();
    for (const NetMicroBox& nb : t) { // move the global minimum corner to 0 on every axis
        NetMicroBox b = nb;
        b.ox = (uint8_t)(nb.ox - lo[0]); b.oy = (uint8_t)(nb.oy - lo[1]); b.oz = (uint8_t)(nb.oz - lo[2]);
        out.push_back(b);
    }
    for (const NetMicroBox& b : out) // an extent over 64 bits does not fit the wire
        if (b.sx > 64 || b.sy > 64 || b.sz > 64) return false;
    return true;
}

bool MicroStamp_ToBoxes(const NetMicro& req, NetMicro& out) {
    const MicroStamp* s = MicroStamps_Find(req.stamp);
    if (!s) return false;
    std::vector<NetMicroBox> boxes;
    if (!MicroStamp_Expand(*s, req.orient & 31, (req.orient & 128) != 0, boxes)) return false;
    out = NetMicro();
    out.mode = 0; // Add
    out.material = req.material;
    out.x = req.x;
    out.y = req.y;
    out.z = req.z;
    out.boxes = boxes;
    return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(MicroStamps, ParseSkipsBad) {
    std::vector<MicroStamp> out;
    const std::string text =
        std::string("# a comment\n") +
        "stamp good cat=a box 0 0 0 8 8 8\n" +
        "stamp empty cat=a box 0 0 0 0 1 1\n" + // hi == lo on x: no bits
        "stamp good cat=b box 0 0 0 4 4 4\n" +  // duplicate name
        "stamp x cat=a\n" +                     // no box
        "\n";
    int bad = -1;
    EXPECT_EQ(MicroStamps_Parse(text, out, &bad), 1);
    EXPECT_EQ(bad, 3);
    ASSERT_EQ(out.size(), 1u);
    EXPECT_EQ(out[0].name, "good");
}

TEST(MicroStamps, Loads) {
    ASSERT_TRUE(MicroStamps_Load());
    EXPECT_GE(MicroStamps_All().size(), 4u);
    const MicroStamp* shutter = MicroStamps_Find("shutter");
    ASSERT_NE(shutter, nullptr);
    EXPECT_EQ(shutter->boxes.size(), 3u);
    EXPECT_EQ(shutter->cat, "windows");
    const MicroStamp* sill = MicroStamps_Find("sill");
    ASSERT_NE(sill, nullptr);
    EXPECT_EQ(sill->boxes.size(), 1u);
    EXPECT_EQ(MicroStamps_Find("nope"), nullptr);
}
#endif // RAYLIBGAME_UNIT_TESTS
