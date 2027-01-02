#include "playertext.h"
#include "headless.h"
#include <algorithm>
#include <cstring>

namespace PlayerText {
namespace {
// Advance of one code point in font, scaled from the font's base size; -1 when the font lacks it or font is null.
int GlyphAdvance(const Font* font, int codepoint, int fontSize) {
    if (!font || fontSize <= 0) return -1;
    // Linear scan by value: GetGlyphIndex binary-searches glyphs sorted by code point, which hand-built
    // (and not necessarily sorted) glyph tables would violate.
    int idx = -1;
    for (int i = 0; i < font->glyphCount; ++i)
        if (font->glyphs && font->glyphs[i].value == codepoint) { idx = i; break; }
    if (idx < 0 || idx >= font->glyphCount || !font->glyphs) return -1;
    if (font->baseSize <= 0) return -1;
    // raylib's default font has advanceX 0 and keeps the advance in the glyph rect width instead.
    float w = font->glyphs[idx].advanceX;
    if (w == 0 && font->recs) w = font->recs[idx].width;
    if (w <= 0) return -1; // both advanceX and rec width 0: glyph the font lacks
    // fontSize / 10 px is DrawText's inter-letter spacing, added per glyph so Layout x and Measure agree.
    return (int)(w * (float)fontSize / (float)font->baseSize) + fontSize / 10;
}
int BoxAdvance(int fontSize) { return fontSize > 0 ? (fontSize * 3) / 5 : 0; }
// Decode one UTF-8 code point at s (NUL-terminated). Returns its byte length, or 0 when the byte is invalid
// (bad lead, bad/truncated continuation, overlong, surrogate, or above U+10FFFF); caller consumes 1 byte then.
int Decode(const unsigned char* s, int& codepoint) {
    const unsigned char c = s[0];
    if (c < 0x80) { codepoint = c; return 1; }
    int len = 0, cp = 0, min = 0;
    if (c >= 0xC2 && c <= 0xDF) { len = 2; cp = c & 0x1F; min = 0x80; }
    else if (c >= 0xE0 && c <= 0xEF) { len = 3; cp = c & 0x0F; min = 0x800; }
    else if (c >= 0xF0 && c <= 0xF4) { len = 4; cp = c & 0x07; min = 0x10000; }
    else return 0;
    for (int i = 1; i < len; ++i) {
        if ((s[i] & 0xC0) != 0x80) return 0;
        cp = (cp << 6) | (s[i] & 0x3F);
    }
    if (cp < min || cp > 0x10FFFF || (cp >= 0xD800 && cp <= 0xDFFF)) return 0;
    codepoint = cp; return len;
}
} // namespace

std::vector<Cell> Layout(const char* text, int fontSize, const Font* primary, const Font* fallback) {
    std::vector<Cell> cells;
    if (!text || fontSize <= 0) return cells;
    const unsigned char* s = (const unsigned char*)text;
    int x = 0;
    while (*s) {
        int cp = -1;
        const int len = Decode(s, cp);
        Cell cell; cell.x = x;
        if (len == 0) { // invalid byte: one box, advance one byte, never hang
            cell.codepoint = -1; cell.advance = BoxAdvance(fontSize); cell.font = -1; cell.bytes = 1;
        } else {
            cell.codepoint = cp; cell.bytes = len;
            int adv = GlyphAdvance(primary, cp, fontSize);
            if (adv >= 0) { cell.advance = adv; cell.font = 0; }
            else if ((adv = GlyphAdvance(fallback, cp, fontSize)) >= 0) { cell.advance = adv; cell.font = 1; }
            else { cell.advance = BoxAdvance(fontSize); cell.font = -1; }
        }
        x += cell.advance;
        cells.push_back(cell);
        s += cell.bytes;
    }
    return cells;
}

int Measure(const char* text, int fontSize, const Font* primary, const Font* fallback) {
    int total = 0;
    for (const Cell& c : Layout(text, fontSize, primary, fallback)) total += c.advance;
    return total;
}

std::string Truncate(const char* text, int maxWidth, int fontSize, const Font* primary, const Font* fallback) {
    if (!text || maxWidth <= 0) return {};
    int used = 0, bytes = 0;
    for (const Cell& c : Layout(text, fontSize, primary, fallback)) {
        if (used + c.advance > maxWidth) break;
        used += c.advance; bytes += c.bytes;
    }
    return std::string(text, (size_t)bytes);
}

std::vector<std::string> Wrap(const char* text, int maxWidth, int fontSize, const Font* primary, const Font* fallback) {
    std::vector<std::string> lines;
    if (!text || maxWidth <= 0) return lines;
    std::string current;
    size_t start = 0;
    for (size_t i = 0; i <= std::strlen(text); ++i) {
        if (text[i] != ' ' && text[i] != '\0') continue;
        std::string word(text + start, i - start);
        if (!word.empty()) {
            const std::string cand = current.empty() ? word : current + " " + word;
            if (Measure(cand.c_str(), fontSize, primary, fallback) <= maxWidth) current = cand;
            else {
                if (!current.empty()) { lines.push_back(current); current.clear(); }
                if (Measure(word.c_str(), fontSize, primary, fallback) > maxWidth)
                    lines.push_back(Truncate(word.c_str(), maxWidth, fontSize, primary, fallback));
                else current = word;
            }
        }
        start = i + 1;
    }
    if (!current.empty()) lines.push_back(current);
    return lines;
}

void Draw(const char* text, int x, int y, int fontSize, Color color, const Font* primary, const Font* fallback) {
    const Font* fonts[2] = { primary, fallback };
    for (const Cell& c : Layout(text, fontSize, primary, fallback)) {
        if (c.font >= 0) DrawTextCodepoint(*fonts[c.font], c.codepoint, Vector2{ (float)(x + c.x), (float)y }, (float)fontSize, color);
        else DrawRectangleLines(x + c.x, y, c.advance, fontSize, color); // empty box, never "?"
    }
}

std::vector<int> FallbackCodepoints() {
    // LoadFontEx takes a list of codepoints, not ranges: enumerate Latin Ext-A, Greek and Cyrillic.
    std::vector<int> codepoints;
    for (int cp = 0x0100; cp <= 0x024F; ++cp) codepoints.push_back(cp);
    for (int cp = 0x0370; cp <= 0x03FF; ++cp) codepoints.push_back(cp);
    for (int cp = 0x0400; cp <= 0x04FF; ++cp) codepoints.push_back(cp);
    return codepoints;
}

Font* LoadFallback(const char* path) {
    if (!FileExists(path)) {
        TraceLog(LOG_WARNING, "playertext: fallback font %s not found; using built-in font only", path);
        return nullptr;
    }
    const std::vector<int> codepoints = FallbackCodepoints();
    Font font = LoadFontEx(path, 32, const_cast<int*>(codepoints.data()), (int)codepoints.size());
    if (!font.texture.id) {
        TraceLog(LOG_WARNING, "playertext: fallback font %s failed to load; using built-in font only", path);
        return nullptr;
    }
    return new Font(font);
}

const Font* Fallback() {
    static Font* cached = nullptr;
    static bool tried = false;
    if (tried) return cached;
    tried = true;
    if (Headless()) return nullptr; // the headless server never loads it
    cached = LoadFallback("resources/fonts/playertext.ttf");
    return cached;
}
} // namespace PlayerText

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"
#include <tuple>
namespace {
Font MakeFont(std::initializer_list<std::pair<int, int>> glyphs, std::vector<GlyphInfo>& store) {
    store.clear();
    for (auto [value, adv] : glyphs) { GlyphInfo g{}; g.value = value; g.advanceX = adv; store.push_back(g); }
    Font f{}; f.baseSize = 10; f.glyphCount = (int)store.size(); f.glyphs = store.data(); return f;
}
Font MakeFontRecs(std::initializer_list<std::tuple<int, int, float>> glyphs, std::vector<GlyphInfo>& store, std::vector<Rectangle>& recs) {
    store.clear(); recs.clear();
    for (auto [value, adv, width] : glyphs) {
        GlyphInfo g{}; g.value = value; g.advanceX = adv; store.push_back(g);
        recs.push_back(Rectangle{ 0, 0, width, 0 });
    }
    Font f{}; f.baseSize = 10; f.glyphCount = (int)store.size(); f.glyphs = store.data(); f.recs = recs.data(); return f;
}
} // namespace
TEST(PlayerText, MeasureEqualsLayoutAdvance) {
    std::vector<GlyphInfo> pStore, fStore;
    Font primary = MakeFont({ { 'A', 10 }, { 'B', 10 }, { ' ', 5 } }, pStore);
    Font fallback = MakeFont({ { 0x0416, 10 }, { 0x03B1, 10 } }, fStore);
    const char* line = "A\xD0\x96\xCE\xB1 B"; // A, Zhe, alpha, space, B
    const auto cells = PlayerText::Layout(line, 10, &primary, &fallback);
    ASSERT_EQ(cells.size(), 5u);
    EXPECT_EQ(cells[0].font, 0); EXPECT_EQ(cells[1].font, 1); EXPECT_EQ(cells[2].font, 1);
    int sum = 0; for (const auto& c : cells) sum += c.advance;
    EXPECT_EQ(PlayerText::Measure(line, 10, &primary, &fallback), sum);
    EXPECT_EQ(sum, 50); // 4 x 11 + 6; spec's 55 was inconsistent with cells[4].x = 39
    EXPECT_EQ(cells[4].x, 39);
}
TEST(PlayerText, RecWidthUsedWhenAdvanceZero) {
    std::vector<GlyphInfo> pStore; std::vector<Rectangle> pRecs;
    Font primary = MakeFontRecs({ { 'A', 0, 10.0f }, { ' ', 0, 5.0f } }, pStore, pRecs);
    const auto cells = PlayerText::Layout("A A", 10, &primary, nullptr);
    ASSERT_EQ(cells.size(), 3u);
    EXPECT_EQ(cells[0].advance, 11); EXPECT_EQ(cells[1].advance, 6); EXPECT_EQ(cells[2].advance, 11);
    EXPECT_EQ(PlayerText::Measure("A A", 10, &primary, nullptr), 28);
}
TEST(PlayerText, EmptyGlyphIsMissing) {
    std::vector<GlyphInfo> pStore; std::vector<Rectangle> pRecs;
    Font primary = MakeFontRecs({ { 'A', 0, 0.0f } }, pStore, pRecs);
    const auto cells = PlayerText::Layout("A", 10, &primary, nullptr);
    ASSERT_EQ(cells.size(), 1u);
    EXPECT_EQ(cells[0].font, -1);
    EXPECT_EQ(cells[0].advance, 6); // BoxAdvance(10)
}
TEST(PlayerText, TruncateCutsLongCyrillicInsideBox) {
    std::vector<GlyphInfo> pStore, fStore;
    Font primary = MakeFont({ { 'A', 10 } }, pStore);
    Font fallback = MakeFont({ { 0x0416, 10 } }, fStore);
    std::string name;
    for (int i = 0; i < 8; ++i) name += "\xD0\x96"; // 8 Zhe, 80 px at fontSize 10
    const std::string cut = PlayerText::Truncate(name.c_str(), 35, 10, &primary, &fallback);
    EXPECT_EQ(cut.size(), 6u); // 3 whole letters (30 px), never a split UTF-8 sequence
    EXPECT_LE(PlayerText::Measure(cut.c_str(), 10, &primary, &fallback), 35);
}
TEST(PlayerText, BadUtf8NeitherCrashesNorHangs) {
    std::vector<GlyphInfo> pStore, fStore;
    Font primary = MakeFont({ { 'A', 10 } }, pStore);
    Font fallback = MakeFont({}, fStore);
    const auto cells = PlayerText::Layout("\xFF" "A" "\xC3", 10, &primary, &fallback); // bad byte, A, truncated lead
    ASSERT_EQ(cells.size(), 3u);
    EXPECT_EQ(cells[0].codepoint, -1); EXPECT_EQ(cells[0].font, -1);
    EXPECT_EQ(cells[1].codepoint, 'A'); EXPECT_EQ(cells[1].font, 0);
    EXPECT_EQ(cells[2].codepoint, -1);
    EXPECT_EQ(PlayerText::Measure("\xFF" "A" "\xC3", 10, &primary, &fallback), 6 + 11 + 6);
}
TEST(PlayerText, WrapUsesSameMeasure) {
    std::vector<GlyphInfo> pStore, fStore;
    Font primary = MakeFont({ { 'A', 10 }, { 'B', 10 }, { ' ', 5 } }, pStore);
    Font fallback = MakeFont({}, fStore);
    const auto lines = PlayerText::Wrap("AA BB", 35, 10, &primary, &fallback); // "AA BB" is 45 px
    ASSERT_EQ(lines.size(), 2u);
    EXPECT_EQ(lines[0], "AA"); EXPECT_EQ(lines[1], "BB");
}
TEST(PlayerText, WrapCutsLongWordAfterShortLine) {
    std::vector<GlyphInfo> pStore, fStore;
    Font primary = MakeFont({ { 'A', 10 }, { ' ', 5 } }, pStore);
    Font fallback = MakeFont({}, fStore);
    const auto lines = PlayerText::Wrap("AA AAAAAAAAAA", 35, 10, &primary, &fallback); // 'A' = 11 px, so "AA" = 22 px, the 10-A word = 110 px
    ASSERT_EQ(lines.size(), 2u);
    EXPECT_EQ(lines[0], "AA");
    EXPECT_EQ(lines[1], "AAA"); // 3 A's = 33 px <= 35; 4 would be 44 px
}
TEST(PlayerText, FallbackCodepointsCoverCyrillic) {
    const std::vector<int> codepoints = PlayerText::FallbackCodepoints();
    ASSERT_EQ(codepoints.size(), 736u);
    EXPECT_NE(std::find(codepoints.begin(), codepoints.end(), 0x0410), codepoints.end());
    EXPECT_EQ(codepoints.front(), 0x0100);
    EXPECT_EQ(codepoints.back(), 0x04FF);
    for (size_t i = 1; i < codepoints.size(); ++i) EXPECT_LT(codepoints[i - 1], codepoints[i]);
}
TEST(PlayerText, LoadFallbackMissingPathReturnsNull) {
    EXPECT_EQ(PlayerText::LoadFallback("resources/fonts/no-such-playertext-6706.ttf"), nullptr);
}
#endif
