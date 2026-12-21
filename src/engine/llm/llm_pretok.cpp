#include "llm/llm_tokenizer.h"
#include "llm/llm_unicode.h"

std::string Tok_SanitizeUtf8(const std::string& s) {
    std::string out;
    size_t p = 0;
    while (p < s.size()) {
        uint32_t cp;
        Tok_NextCp(s, &p, &cp);
        Tok_AppendUtf8(&out, cp);
    }
    return out;
}

void Tok_PreSplit(const std::string& utf8, bool marks, std::vector<std::pair<size_t, size_t>>* pieces, bool digitGroups) {
    pieces->clear();

    std::vector<size_t> off;
    std::vector<uint32_t> cp;
    size_t p = 0;
    while (p < utf8.size()) {
        off.push_back(p);
        uint32_t c;
        Tok_NextCp(utf8, &p, &c);
        cp.push_back(c);
    }
    off.push_back(utf8.size());

    size_t n = cp.size();
    size_t i = 0;
    while (i < n) {
        size_t e = i + 1; // fallback

        // 1 contraction
        if (cp[i] == 0x27) {
            if (i + 1 < n) {
                uint32_t c1 = cp[i + 1];
                bool ok = c1 == 's' || c1 == 'S' || c1 == 't' || c1 == 'T' ||
                          c1 == 'm' || c1 == 'M' || c1 == 'd' || c1 == 'D';
                if (ok) {
                    e = i + 2;
                } else if (i + 2 < n) {
                    uint32_t c2 = cp[i + 2];
                    bool re = (c1 == 'r' || c1 == 'R') && (c2 == 'e' || c2 == 'E');
                    bool ve = (c1 == 'v' || c1 == 'V') && (c2 == 'e' || c2 == 'E');
                    bool ll = (c1 == 'l' || c1 == 'L') && (c2 == 'l' || c2 == 'L');
                    if (re || ve || ll) e = i + 3;
                }
            }
        }

        // A one-cp match (a lone letter, digit or punctuation) leaves e == i + 1, so "matched" is tracked apart from e:
        // a later alternative must never override an earlier one that matched (a lone mark with marks=true, then "!").
        bool done = (e != i + 1);

        // 2 optional prefix then letters
        if (!done) {
            auto isNL = [](uint32_t c) { return c == 0x0D || c == 0x0A; };
            auto L = [&](uint32_t c) { return Uni_IsLetter(c) || (marks && Uni_IsMark(c)); };
            auto N = [&](uint32_t c) { return Uni_IsNumber(c); };
            auto P = [&](uint32_t c) { return !isNL(c) && !Uni_IsLetter(c) && !N(c); };

            bool matched = false;
            size_t start = i;
            if (i + 1 < n && P(cp[i]) && L(cp[i + 1])) {
                start = i + 1;
                matched = true;
            } else if (L(cp[i])) {
                start = i;
                matched = true;
            }

            if (matched) {
                size_t ext = start;
                while (ext < n && L(cp[ext])) ext++;
                e = ext;
                done = true;
            }
        }
        // 3 N(cp[i])
        if (!done && Uni_IsNumber(cp[i])) {
            size_t e2 = i + 1;
            if (digitGroups) {
                while (e2 < n && e2 - i < 3 && Uni_IsNumber(cp[e2])) e2++;
            }
            e = e2;
            done = true;
        }

        // 4 let k = i; if cp[i] == 0x20 then k = i+1; let first = k; while k < n && !S(cp[k]) && !Uni_IsLetter(cp[k]) && !N(cp[k]) k++ (marks are NOT excluded here); if k > first: while k < n && isNL(cp[k]) k++; e = k. Otherwise alternative 4 fails.
        if (!done) {
            size_t k = i;
            if (cp[i] == 0x20) k = i + 1;
            size_t first = k;
            while (k < n && !Uni_IsSpace(cp[k]) && !Uni_IsLetter(cp[k]) && !Uni_IsNumber(cp[k])) k++;
            if (k > first) {
                while (k < n && (cp[k] == 0x0D || cp[k] == 0x0A)) k++;
                e = k;
                done = true;
            }
        }

        // 5 whitespace run: j = i; while j < n && S(cp[j]) j++ (only reached when S(cp[i]) holds here, so j > i); let last = -1 (an int, NOT 0) and for k in [i,j) if isNL(cp[k]) last = k; if last >= 0: e = last+1.
        if (!done && Uni_IsSpace(cp[i])) {
            size_t j = i;
            while (j < n && Uni_IsSpace(cp[j])) j++;
            
            // 5: whitespace run with newlines
            int last = -1;
            for (size_t k = i; k < j; k++) {
                if (cp[k] == 0x0D || cp[k] == 0x0A) last = (int)k;
            }
            
            if (last >= 0) {
                e = last + 1;
            } else if (j == n) {
                // 6: else if j == n: e = j
                e = j;
            } else if (j - i >= 2) {
                // 6: else if j - i >= 2: e = j-1
                e = j - 1;
            } else {
                // 7: else e = j (a single space followed by a non-space)
                e = j;
            }
        }

        // 8 fallback (never expected): e = i+1.
        if (e == i + 1) {
            // ensure we don't loop infinitely if fallback is reached
            // but wait, spec says e = i+1 is the fallback.
        }

        pieces->push_back({off[i], off[e]});
        i = e;
    }
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <sstream>

static std::vector<std::string> Split(const std::string& str, bool marks, bool digitGroups = false) {
    std::vector<std::pair<size_t, size_t>> pieces;
    Tok_PreSplit(str, marks, &pieces, digitGroups);
    
    std::vector<std::string> result;
    std::string concat;
    for (auto& p : pieces) {
        EXPECT_GE(p.first, 0u);
        EXPECT_LE(p.second, str.size());
        EXPECT_LT(p.first, p.second);
        result.push_back(str.substr(p.first, p.second - p.first));
        concat += str.substr(p.first, p.second - p.first);
    }
    EXPECT_EQ(concat, str);
    if (!pieces.empty()) {
        EXPECT_EQ(pieces.front().first, 0u);
        EXPECT_EQ(pieces.back().second, str.size());
    }
    return result;
}

TEST(TokPre, Basic) {
    EXPECT_EQ(Split("Hello world", false), (std::vector<std::string>{"Hello", " world"}));
    EXPECT_EQ(Split("I'm 123 fine", false), (std::vector<std::string>{"I", "'m", " ", "1", "2", "3", " fine"}));
    EXPECT_EQ(Split("DON'T", false), (std::vector<std::string>{"DON", "'T"}));
    EXPECT_EQ(Split("we've", false), (std::vector<std::string>{"we", "'ve"}));
    EXPECT_EQ(Split("a  b", false), (std::vector<std::string>{"a", " ", " b"}));
    EXPECT_EQ(Split("x\n\ny", false), (std::vector<std::string>{"x", "\n\n", "y"}));
    EXPECT_EQ(Split("\n\n", false), (std::vector<std::string>{"\n\n"}));
    EXPECT_EQ(Split("foo!!\n", false), (std::vector<std::string>{"foo", "!!\n"}));
    EXPECT_EQ(Split("  \n  x", false), (std::vector<std::string>{"  \n", " ", " x"}));
    EXPECT_EQ(Split("price: $5", false), (std::vector<std::string>{"price", ":", " $", "5"}));
    EXPECT_EQ(Split("5", false), (std::vector<std::string>{"5"}));
    EXPECT_EQ(Split("a1", false), (std::vector<std::string>{"a", "1"}));
}

TEST(TokPre, Unicode) {
    // CJK
    std::string cjk = "\xE6\x97\xA5" "\xE6\x9C\xAC" "\xE8\xAA\x9E";
    EXPECT_EQ(Split(cjk + "123", false), (std::vector<std::string>{cjk, "1", "2", "3"}));
    
    // Marks
    std::string mark = "e" "\xCC\x81";
    EXPECT_EQ(Split(mark, false), (std::vector<std::string>{"e", "\xCC\x81"}));
    EXPECT_EQ(Split(mark, true), (std::vector<std::string>{"e" "\xCC\x81"}));
    // A lone mark: with marks it is a letter run of its own (alternative 2 wins), without it alternative 4 takes it with the "!".
    EXPECT_EQ(Split("\xCC\x81" "!", true), (std::vector<std::string>{"\xCC\x81", "!"}));
    EXPECT_EQ(Split("\xCC\x81" "!", false), (std::vector<std::string>{"\xCC\x81" "!"}));
}

TEST(TokPre, Edge) {
    EXPECT_EQ(Split("", false), (std::vector<std::string>{}));
    EXPECT_EQ(Split("   ", false), (std::vector<std::string>{"   "}));
    EXPECT_EQ(Split("a   b", false), (std::vector<std::string>{"a", "  ", " b"}));
    
    // Emoji
    std::string emoji = "\xF0\x9F\x98\x80" "\xF0\x9F\x98\x80";
    EXPECT_EQ(Split(emoji, false), (std::vector<std::string>{emoji}));
}

TEST(TokPre, DbrxDigitGroups) {
    EXPECT_EQ(Split("1234567", false, true), (std::vector<std::string>{"123", "456", "7"}));
    EXPECT_EQ(Split("1234", false, true), (std::vector<std::string>{"123", "4"}));
    EXPECT_EQ(Split("abc123def", false, true), (std::vector<std::string>{"abc", "123", "def"}));
    EXPECT_EQ(Split("a 12 345", false, true), (std::vector<std::string>{"a", " ", "12", " ", "345"}));
    // Without digitGroups the qwen2 rule is unchanged: every digit is its own piece.
    EXPECT_EQ(Split("1234567", false), (std::vector<std::string>{"1", "2", "3", "4", "5", "6", "7"}));
}

TEST(TokPre, Sanitize) {
    EXPECT_EQ(Tok_SanitizeUtf8("a" "\xFF" "b"), "a" "\xEF\xBF\xBD" "b");
    EXPECT_EQ(Tok_SanitizeUtf8("\xE2\x82"), "\xEF\xBF\xBD" "\xEF\xBF\xBD");
    EXPECT_EQ(Tok_SanitizeUtf8("\xC0\x80"), "\xEF\xBF\xBD" "\xEF\xBF\xBD");
    EXPECT_EQ(Tok_SanitizeUtf8("Hello"), "Hello");
}
#endif
