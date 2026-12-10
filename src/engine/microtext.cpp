// (#microtext) Encode/decode the save text of one MicroCell's layers. See microtext.h.
#include "microtext.h"

#include <sstream>
#include <vector>

namespace {

// Encode one layer as a box-list string "b <n> <token1> <token2> ..."
std::string EncodeLayerBoxes(const MicroCell& single) {
    const std::vector<MicroBox>& boxes = single.getBoxes();
    std::ostringstream os;
    os << "b " << boxes.size();
    for (const MicroBox& b : boxes) {
        // 6 hex chars: lox loy loz (sx-1) (sy-1) (sz-1), one nibble each
        const unsigned nibbles[6] = {
            b.lo[0], b.lo[1], b.lo[2],
            (unsigned)(b.hi[0] - b.lo[0] - 1), (unsigned)(b.hi[1] - b.lo[1] - 1), (unsigned)(b.hi[2] - b.lo[2] - 1)
        };
        os << ' ';
        for (int k = 0; k < 6; ++k) {
            static const char hex[] = "0123456789abcdef";
            os << hex[nibbles[k] & 0xF];
        }
    }
    return os.str();
}

// Encode one layer as a raw-row string "r <n> <token1> <token2> ..."
// 256 rows in order y then z. Each token is either a 4-hex-char row word or "zK" (run of K zero rows).
std::string EncodeLayerRaw(const MicroLayer& layer) {
    std::ostringstream os;
    // First pass: count tokens needed (greedy zero-run compression)
    int tokenCount = 0;
    int i = 0;
    while (i < 256) {
        // rows are indexed [y][z], linearized as y*16+z
        if (layer.rows[i / 16][i % 16] == 0) {
            // count consecutive zero rows
            int run = 0;
            while (i + run < 256 && layer.rows[(i + run) / 16][(i + run) % 16] == 0) ++run;
            tokenCount++;
            i += run;
        } else {
            tokenCount++;
            ++i;
        }
    }
    os << "r " << tokenCount;
    i = 0;
    while (i < 256) {
        if (layer.rows[i / 16][i % 16] == 0) {
            int run = 0;
            while (i + run < 256 && layer.rows[(i + run) / 16][(i + run) % 16] == 0) ++run;
            os << ' ' << "z" << run;
            i += run;
        } else {
            const uint16_t row = layer.rows[i / 16][i % 16];
            os << ' ';
            static const char hex[] = "0123456789abcdef";
            os << hex[(row >> 12) & 0xF] << hex[(row >> 8) & 0xF]
               << hex[(row >> 4) & 0xF] << hex[row & 0xF];
            ++i;
        }
    }
    return os.str();
}

} // namespace

std::string MicroCell_Encode(const MicroCell& c) {
    if (c.empty()) return "";
    std::ostringstream os;
    os << c.layers.size();
    for (const MicroLayer& layer : c.layers) {
        // Build a temporary MicroCell holding only this layer to get boxes
        MicroCell single;
        single.layers.push_back(layer);
        const std::string boxStr = EncodeLayerBoxes(single);
        const std::string rawStr = EncodeLayerRaw(layer);
        // Emit whichever has fewer characters (b on a tie)
        if (boxStr.size() <= rawStr.size()) {
            os << ' ' << (int)layer.material << ' ' << boxStr;
        } else {
            os << ' ' << (int)layer.material << ' ' << rawStr;
        }
    }
    return os.str();
}

bool MicroCell_Decode(const std::string& text, MicroCell& out) {
    out = MicroCell{}; // clear first
    if (text.empty()) return true; // empty text = empty cell, valid
    return true; // placeholder: actual decode is implemented in a later chunk
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(MicroText, EncodeBoard) {
    MicroCell c;
    c.setBox(0, 0, 0, 16, 16, 2, 3);
    EXPECT_EQ(MicroCell_Encode(c), "1 3 b 1 000ff1");
}

TEST(MicroText, EncodeEmptyIsEmpty) {
    MicroCell c;
    EXPECT_EQ(MicroCell_Encode(c), "");
}

TEST(MicroText, EncodeTwoLayers) {
    MicroCell c;
    c.setBox(0, 0, 0, 1, 1, 1, 5);
    c.setBox(4, 4, 4, 6, 5, 5, 9);
    EXPECT_EQ(MicroCell_Encode(c), "2 5 b 1 000000 9 b 1 444100");
}

TEST(MicroText, EncodeDenseUsesRaw) {
    // 2000 LCG-random single bits of one material: dense enough that raw encoding is shorter
    MicroCell c;
    uint32_t lcg = 0xDEADBEEFu;
    for (int i = 0; i < 2000; ++i) {
        lcg = lcg * 1664525u + 1013904223u;
        const int x = (int)(lcg >> 24) & 15;
        lcg = lcg * 1664525u + 1013904223u;
        const int y = (int)(lcg >> 24) & 15;
        lcg = lcg * 1664525u + 1013904223u;
        const int z = (int)(lcg >> 24) & 15;
        c.setBox(x, y, z, x + 1, y + 1, z + 1, 7);
    }
    const std::string text = MicroCell_Encode(c);
    // Should use raw encoding (" r ") and not box encoding (" b ")
    EXPECT_NE(text.find(" r "), std::string::npos);
    EXPECT_EQ(text.find(" b "), std::string::npos);
}

#endif // RAYLIBGAME_UNIT_TESTS
