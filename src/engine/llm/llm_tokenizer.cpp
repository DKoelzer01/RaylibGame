#include "llm/llm_tokenizer.h"

// ---- GPT-2 byte-to-unicode mapping ----

uint32_t Tok_ByteToCp(uint8_t b) {
    static const uint32_t* table = []() {
        uint32_t* t = new uint32_t[256];
        uint32_t next = 256;
        for (int i = 0; i < 256; ++i) {
            uint8_t b = (uint8_t)i;
            if ((b >= 33 && b <= 126) || (b >= 161 && b <= 172) || (b >= 174 && b <= 255))
                t[i] = b;
            else
                t[i] = next++;
        }
        return t;
    }();
    return table[b];
}

int Tok_CpToByte(uint32_t cp) {
    // Linear search over the 256 stored-form code points.
    for (int b = 0; b < 256; ++b) {
        if (Tok_ByteToCp((uint8_t)b) == cp) return b;
    }
    return -1;
}

// ---- UTF-8 encoding ----

void Tok_AppendUtf8(std::string* out, uint32_t cp) {
    if (cp > 0x10FFFF || (cp >= 0xD800 && cp <= 0xDFFF)) {
        out->push_back('\xEF');
        out->push_back('\xBF');
        out->push_back('\xBD');
        return;
    }
    if (cp < 0x80) {
        out->push_back((char)cp);
    } else if (cp < 0x800) {
        out->push_back((char)(0xC0 | (cp >> 6)));
        out->push_back((char)(0x80 | (cp & 0x3F)));
    } else if (cp < 0x10000) {
        out->push_back((char)(0xE0 | (cp >> 12)));
        out->push_back((char)(0x80 | ((cp >> 6) & 0x3F)));
        out->push_back((char)(0x80 | (cp & 0x3F)));
    } else {
        out->push_back((char)(0xF0 | (cp >> 18)));
        out->push_back((char)(0x80 | ((cp >> 12) & 0x3F)));
        out->push_back((char)(0x80 | ((cp >> 6) & 0x3F)));
        out->push_back((char)(0x80 | (cp & 0x3F)));
    }
}

// ---- UTF-8 decoding ----

bool Tok_NextCp(const std::string& s, size_t* pos, uint32_t* cp) {
    if (*pos >= s.size()) return false;
    size_t p = *pos;
    uint8_t b0 = (uint8_t)s[p];

    if (b0 < 0x80) {
        *cp = b0;
        *pos = p + 1;
        return true;
    }

    int len;
    uint32_t val;

    if (b0 >= 0xC2 && b0 <= 0xDF) {
        if (p + 1 >= s.size()) goto invalid;
        uint8_t b1 = (uint8_t)s[p + 1];
        if (b1 < 0x80 || b1 > 0xBF) goto invalid;
        val = ((uint32_t)(b0 & 0x1F) << 6) | (uint32_t)(b1 & 0x3F);
        len = 2;
    } else if (b0 >= 0xE0 && b0 <= 0xEF) {
        if (p + 2 >= s.size()) goto invalid;
        uint8_t b1 = (uint8_t)s[p + 1];
        uint8_t b2 = (uint8_t)s[p + 2];
        if (b1 < 0x80 || b1 > 0xBF || b2 < 0x80 || b2 > 0xBF) goto invalid;
        if (b0 == 0xE0 && b1 < 0xA0) goto invalid;
        if (b0 == 0xED && b1 >= 0xA0) goto invalid;
        val = ((uint32_t)(b0 & 0x0F) << 12) | ((uint32_t)(b1 & 0x3F) << 6) | (uint32_t)(b2 & 0x3F);
        len = 3;
    } else if (b0 >= 0xF0 && b0 <= 0xF4) {
        if (p + 3 >= s.size()) goto invalid;
        uint8_t b1 = (uint8_t)s[p + 1];
        uint8_t b2 = (uint8_t)s[p + 2];
        uint8_t b3 = (uint8_t)s[p + 3];
        if (b1 < 0x80 || b1 > 0xBF || b2 < 0x80 || b2 > 0xBF || b3 < 0x80 || b3 > 0xBF) goto invalid;
        if (b0 == 0xF0 && b1 < 0x90) goto invalid;
        if (b0 == 0xF4 && b1 >= 0x90) goto invalid;
        val = ((uint32_t)(b0 & 0x07) << 18) | ((uint32_t)(b1 & 0x3F) << 12) |
              ((uint32_t)(b2 & 0x3F) << 6) | (uint32_t)(b3 & 0x3F);
        len = 4;
    } else {
        goto invalid;
    }

    *cp = val;
    *pos = p + len;
    return true;

invalid:
    *cp = 0xFFFD;
    *pos = p + 1;
    return true;
}
#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <set>

TEST(TokHelpers, ByteMap) {
    EXPECT_EQ(Tok_ByteToCp(32), 0x120u);
    EXPECT_EQ(Tok_ByteToCp(0), 256u);
    EXPECT_EQ(Tok_ByteToCp(33), (uint32_t)'!');
    EXPECT_EQ(Tok_ByteToCp(0xA1), 0xA1u);
    EXPECT_NE(Tok_ByteToCp(0xAD), 0xADu);

    std::set<uint32_t> cps;
    for (int b = 0; b < 256; ++b) {
        uint32_t cp = Tok_ByteToCp((uint8_t)b);
        EXPECT_EQ(Tok_CpToByte(cp), b);
        cps.insert(cp);
    }
    EXPECT_EQ(cps.size(), 256u);

    EXPECT_EQ(Tok_CpToByte(0x41), 0x41);
    EXPECT_EQ(Tok_CpToByte(0x4E00), -1);
}

TEST(TokHelpers, Utf8) {
    uint32_t testCps[] = {0x24, 0xA2, 0x20AC, 0x1F600};
    for (uint32_t cp : testCps) {
        std::string s;
        Tok_AppendUtf8(&s, cp);
        size_t pos = 0;
        uint32_t decoded;
        ASSERT_TRUE(Tok_NextCp(s, &pos, &decoded));
        EXPECT_EQ(decoded, cp);
        EXPECT_EQ(pos, s.size());
    }

    {
        std::string s;
        Tok_AppendUtf8(&s, 0xD800);
        EXPECT_EQ(s, "\xEF\xBF\xBD");
    }

    {
        std::string s = "\xC0\x80";
        size_t pos = 0;
        uint32_t cp;
        EXPECT_TRUE(Tok_NextCp(s, &pos, &cp));
        EXPECT_EQ(cp, 0xFFFDu);
        EXPECT_EQ(pos, 1u);
        EXPECT_TRUE(Tok_NextCp(s, &pos, &cp));
        EXPECT_EQ(cp, 0xFFFDu);
        EXPECT_EQ(pos, 2u);
    }

    {
        std::string s = "\xE2\x82";
        size_t pos = 0;
        uint32_t cp;
        EXPECT_TRUE(Tok_NextCp(s, &pos, &cp));
        EXPECT_EQ(cp, 0xFFFDu);
        EXPECT_EQ(pos, 1u);
        EXPECT_TRUE(Tok_NextCp(s, &pos, &cp));
        EXPECT_EQ(cp, 0xFFFDu);
        EXPECT_EQ(pos, 2u);
    }

    {
        std::string s = "\xED\xA0\x80";
        size_t pos = 0;
        uint32_t cp;
        EXPECT_TRUE(Tok_NextCp(s, &pos, &cp));
        EXPECT_EQ(cp, 0xFFFDu);
        EXPECT_EQ(pos, 1u);
        EXPECT_TRUE(Tok_NextCp(s, &pos, &cp));
        EXPECT_EQ(cp, 0xFFFDu);
        EXPECT_EQ(pos, 2u);
        EXPECT_TRUE(Tok_NextCp(s, &pos, &cp));
        EXPECT_EQ(cp, 0xFFFDu);
        EXPECT_EQ(pos, 3u);
    }

    {
        std::string s;
        size_t pos = 0;
        uint32_t cp;
        EXPECT_FALSE(Tok_NextCp(s, &pos, &cp));
    }
}
#endif // RAYLIBGAME_UNIT_TESTS
