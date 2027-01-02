#pragma once
// (#6706) Player-written text: one measure and one draw, letter by letter, built-in font first and an optional
// fallback font for letters it lacks, on one baseline at one height. Truncation and wrapping use Layout, so they
// can never disagree with Measure or Draw.
#include <raylib.h>
#include <string>
#include <vector>

namespace PlayerText {
// One laid-out letter. font: 0 = primary, 1 = fallback, -1 = neither font has it (drawn as an empty box).
// codepoint: -1 for one invalid UTF-8 byte. x/advance in pixels at fontSize; bytes = UTF-8 bytes consumed.
struct Cell { int codepoint = -1; int x = 0; int advance = 0; int font = -1; int bytes = 1; };
std::vector<Cell> Layout(const char* text, int fontSize, const Font* primary, const Font* fallback);
int Measure(const char* text, int fontSize, const Font* primary, const Font* fallback);
std::string Truncate(const char* text, int maxWidth, int fontSize, const Font* primary, const Font* fallback);
std::vector<std::string> Wrap(const char* text, int maxWidth, int fontSize, const Font* primary, const Font* fallback);
void Draw(const char* text, int x, int y, int fontSize, Color color, const Font* primary, const Font* fallback);
std::vector<int> FallbackCodepoints();
Font* LoadFallback(const char* path);
const Font* Fallback(); // loads once; nullptr when headless or the file is missing
}
