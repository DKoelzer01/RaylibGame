// (#microtext) Encode/decode the save text of one MicroCell's layers. See microtext.h.
#include "microtext.h"

#include <sstream>
#include <vector>

namespace {

uint16_t DecodeRowMask(int x0, int x1) { // bits x0..x1-1 of a row; x1-x0 == 16 -> 0xFFFF
    if (x1 - x0 == 16) return 0xFFFF;
    return (uint16_t)(((1u << (x1 - x0)) - 1u) << x0);
}

// Parse a decimal token as an integer in [0, limit]; reject signs, spaces and overflow.
bool ParseNonNegativeInt(const std::string& s, long limit, long& out) {
    if (s.empty()) return false;
    long value = 0;
    for (char c : s) {
        if (c < '0' || c > '9') return false;
        value = value * 10 + (c - '0');
        if (value > limit) return false;
    }
    out = value;
    return true;
}

int HexValue(char c) {
    if (c >= '0' && c <= '9') return c - '0';
    if (c >= 'a' && c <= 'f') return c - 'a' + 10;
    if (c >= 'A' && c <= 'F') return c - 'A' + 10;
    return -1;
}

bool ParseHexNibble(const std::string& s, int& out) {
    if (s.size() != 1) return false;
    const int v = HexValue(s[0]);
    if (v < 0) return false;
    out = v;
    return true;
}

bool ParseHexWord16(const std::string& s, uint16_t& out) {
    if (s.size() != 4) return false;
    uint32_t value = 0;
    for (char c : s) {
        const int v = HexValue(c);
        if (v < 0) return false;
        value = (value << 4) | (uint32_t)v;
    }
    out = (uint16_t)value;
    return true;
}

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

static bool LayerOverlaps(const MicroCell& c, const MicroLayer& l) {
    for (const MicroLayer& prev : c.layers) {
        for (int y = 0; y < kMicroBits; ++y) {
            for (int z = 0; z < kMicroBits; ++z) {
                if ((prev.rows[y][z] & l.rows[y][z]) != 0) return true;
            }
        }
    }
    return false;
}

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

    std::vector<std::string> tokens;
    {
        std::istringstream is(text);
        std::string token;
        while (is >> token) tokens.push_back(token);
    }
    if (tokens.empty()) {
        out = MicroCell{};
        return false;
    }
    long nLayers = 0;
    if (!ParseNonNegativeInt(tokens[0], kMicroLayersMax, nLayers)) {
        out = MicroCell{};
        return false;
    }
    if (nLayers < 1 || nLayers > kMicroLayersMax) {
        out = MicroCell{};
        return false;
    }

    size_t pos = 1;
    auto next = [&](std::string& dst) -> bool {
        if (pos >= tokens.size()) return false;
        dst = tokens[pos++];
        return true;
    };

    for (long layerIndex = 0; layerIndex < nLayers; ++layerIndex) {
        std::string materialToken, enc;
        if (!next(materialToken) || !next(enc)) {
            out = MicroCell{};
            return false;
        }
        long material = 0;
        if (!ParseNonNegativeInt(materialToken, 255, material)) {
            out = MicroCell{};
            return false;
        }
        for (long i = 0; i < layerIndex; ++i) {
            if (out.layers[(size_t)i].material == (uint8_t)material) {
                out = MicroCell{};
                return false;
            }
        }

        long n = 0;
        if (enc == "b") {
            std::string countToken;
            if (!next(countToken) || !ParseNonNegativeInt(countToken, 4096, n)) {
                out = MicroCell{};
                return false;
            }
            MicroLayer layer;
            layer.material = (uint8_t)material;
            for (long i = 0; i < n; ++i) {
                std::string boxToken;
                if (!next(boxToken) || boxToken.size() != 6) {
                    out = MicroCell{};
                    return false;
                }
                int nibble[6];
                for (int k = 0; k < 6; ++k) {
                    if (!ParseHexNibble(boxToken.substr((size_t)k, 1), nibble[k])) {
                        out = MicroCell{};
                        return false;
                    }
                }
                const int lo[3] = {nibble[0], nibble[1], nibble[2]};
                const int size[3] = {nibble[3] + 1, nibble[4] + 1, nibble[5] + 1};
                if (lo[0] + size[0] > kMicroBits || lo[1] + size[1] > kMicroBits || lo[2] + size[2] > kMicroBits) {
                    out = MicroCell{};
                    return false;
                }
                const uint16_t mask = DecodeRowMask(lo[0], lo[0] + size[0]);
                for (int y = lo[1]; y < lo[1] + size[1]; ++y) {
                    for (int z = lo[2]; z < lo[2] + size[2]; ++z) {
                        layer.rows[y][z] = (uint16_t)(layer.rows[y][z] | mask);
                    }
                }
            }
            bool hasBits = false;
            for (int y = 0; y < kMicroBits && !hasBits; ++y)
                for (int z = 0; z < kMicroBits && !hasBits; ++z)
                    if (layer.rows[y][z]) hasBits = true;
            if (!hasBits) {
                out = MicroCell{};
                return false;
            }
            if (LayerOverlaps(out, layer)) {
                out = MicroCell{};
                return false;
            }
            out.layers.push_back(layer);
        } else if (enc == "r") {
            std::string countToken;
            if (!next(countToken) || !ParseNonNegativeInt(countToken, 4096, n)) {
                out = MicroCell{};
                return false;
            }
            MicroLayer layer;
            layer.material = (uint8_t)material;
            long row = 0;
            for (long i = 0; i < n; ++i) {
                std::string rowToken;
                if (!next(rowToken) || rowToken.empty()) {
                    out = MicroCell{};
                    return false;
                }
                if (rowToken[0] == 'z') {
                    long run = 0;
                    if (rowToken.size() < 2 || !ParseNonNegativeInt(rowToken.substr(1), 256, run) || run < 1 || run > 256) {
                        out = MicroCell{};
                        return false;
                    }
                    if (row + run > 256) {
                        out = MicroCell{};
                        return false;
                    }
                    row += run;
                } else {
                    uint16_t value = 0;
                    if (!ParseHexWord16(rowToken, value)) {
                        out = MicroCell{};
                        return false;
                    }
                    if (row >= 256) {
                        out = MicroCell{};
                        return false;
                    }
                    layer.rows[(size_t)(row / kMicroBits)][(size_t)(row % kMicroBits)] = value;
                    ++row;
                }
            }
            if (row != 256) {
                out = MicroCell{};
                return false;
            }
            bool hasBits = false;
            for (int y = 0; y < kMicroBits && !hasBits; ++y)
                for (int z = 0; z < kMicroBits && !hasBits; ++z)
                    if (layer.rows[y][z]) hasBits = true;
            if (!hasBits) {
                out = MicroCell{};
                return false;
            }
            if (LayerOverlaps(out, layer)) {
                out = MicroCell{};
                return false;
            }
            out.layers.push_back(layer);
        } else {
            out = MicroCell{};
            return false;
        }
    }

    if (pos != tokens.size()) {
        out = MicroCell{};
        return false;
    }
    out.boxesValid = false;
    return true;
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

TEST(MicroText, RoundTripBoard) {
    MicroCell c;
    c.setBox(0, 0, 0, 16, 16, 2, 3);
    const std::string text = MicroCell_Encode(c);

    MicroCell d;
    ASSERT_TRUE(MicroCell_Decode(text, d));
    ASSERT_EQ(d.layers.size(), c.layers.size());
    for (size_t i = 0; i < c.layers.size(); ++i) {
        EXPECT_EQ(d.layers[i].material, c.layers[i].material);
        for (int y = 0; y < 16; ++y) {
            for (int z = 0; z < 16; ++z) {
                EXPECT_EQ(d.layers[i].rows[y][z], c.layers[i].rows[y][z]);
            }
        }
    }
}

TEST(MicroText, RoundTripRandomDense) {
    MicroCell c;
    uint32_t lcg = 0xDEADBEEFu;
    for (int i = 0; i < 2000; ++i) {
        lcg = lcg * 1664525u + 1013904223u;
        const int x = (int)(lcg >> 24) & 15;
        lcg = lcg * 1664525u + 1013904223u;
        const int y = (int)(lcg >> 24) & 15;
        lcg = lcg * 1664525u + 1013904223u;
        const int z = (int)(lcg >> 24) & 15;
        lcg = lcg * 1664525u + 1013904223u;
        const int material = 1 + (int)(lcg & 2u);
        c.setBox(x, y, z, x + 1, y + 1, z + 1, (uint8_t)material);
    }

    const std::string text = MicroCell_Encode(c);
    EXPECT_NE(text.find(" r "), std::string::npos);

    MicroCell d;
    ASSERT_TRUE(MicroCell_Decode(text, d));
    ASSERT_EQ(d.layers.size(), c.layers.size());
    for (size_t i = 0; i < c.layers.size(); ++i) {
        EXPECT_EQ(d.layers[i].material, c.layers[i].material);
        for (int y = 0; y < 16; ++y) {
            for (int z = 0; z < 16; ++z) {
                EXPECT_EQ(d.layers[i].rows[y][z], c.layers[i].rows[y][z]);
            }
        }
    }
}

TEST(MicroText, RoundTripTwoLayers) {
    MicroCell d;
    ASSERT_TRUE(MicroCell_Decode("2 5 b 1 000000 9 b 1 444100", d));
    ASSERT_EQ(d.layers.size(), 2u);
    EXPECT_EQ(d.layers[0].material, 5);
    EXPECT_EQ(d.layers[1].material, 9);
    EXPECT_TRUE(d.get(0, 0, 0));
    EXPECT_EQ(d.materialAt(0, 0, 0), 5);
    for (int x = 4; x < 6; ++x) {
        for (int z = 4; z < 5; ++z) {
            EXPECT_TRUE(d.get(x, 4, z));
            EXPECT_EQ(d.materialAt(x, 4, z), 9);
        }
    }
    EXPECT_FALSE(d.get(0, 0, 1));
    EXPECT_FALSE(d.get(1, 0, 0));
    EXPECT_FALSE(d.get(4, 5, 4));
}

TEST(MicroText, DecodeRejectsGarbage) {
    const char* garbage[] = {
        "9 1 b 0",
        "1 1 b 1 zzzzzz",
        "1 1 r 3 0000",
        "1 1 b 1 f00fff",
        "1 3 b 1 000ff1 extra",
        "2 1 b 1 000000 1 b 1 111000",
        "0"
    };
    for (const char* text : garbage) {
        MicroCell out;
        out.setBox(0, 0, 0, 1, 1, 1, 1);
        EXPECT_FALSE(MicroCell_Decode(text, out)) << text;
        EXPECT_TRUE(out.empty()) << text;
    }
}

TEST(MicroText, DecodeRejectsOverlappingLayers) {
    MicroCell out;
    out.setBox(0, 0, 0, 1, 1, 1, 1);
    EXPECT_FALSE(MicroCell_Decode("2 1 b 1 000111 2 b 1 000111", out));
    EXPECT_TRUE(out.empty());
    EXPECT_TRUE(MicroCell_Decode("2 1 b 1 000000 2 b 1 111000", out));
    EXPECT_EQ(out.layers.size(), 2u);
}

#endif // RAYLIBGAME_UNIT_TESTS
