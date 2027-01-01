#include "playertext.h"
#include <cstring>

namespace PlayerText {
namespace {
// Advance of one code point in font, scaled from the font's base size; -1 when the font lacks it or font is null.
int GlyphAdvance(const Font* font, int codepoint, int fontSize) {
    if (!font || fontSize <= 0) return -1;
    const int idx = GetGlyphIndex(*font, codepoint);
    if (idx < 0 || idx >= font->glyphCount || !font->glyphs) return -1;
    const int adv = (int)((float)font->glyphs[idx].advanceX * (float)fontSize / (float)font->baseSize);
    return adv > 0 ? adv : 1;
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
            if (current.empty() && Measure(word.c_str(), fontSize, primary, fallback) > maxWidth)
                lines.push_back(Truncate(word.c_str(), maxWidth, fontSize, primary, fallback));
            else if (Measure(cand.c_str(), fontSize, primary, fallback) <= maxWidth) current = cand;
            else { lines.push_back(current); current = word; }
        }
        start = i + 1;
    }
    if (!current.empty()) lines.push_back(current);
    return lines;
}
}
