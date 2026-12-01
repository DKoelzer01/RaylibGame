#ifndef SPELLICONS_H
#define SPELLICONS_H

// (#2779) The spell UI's ink icons (plan: https://claude.ai/artifact/SWphKXfftHGiy3UezoLz5k): class seals, free pins, one
// per token, toasts, the lock. Drawn from resources/data/spellicons.txt (SVG-style paths on a 16-unit grid) into one
// mipmapped atlas at startup, white on transparent: tint them (SpellStyle::kInk on parchment, white on the dark canvas).
// Keys: "class:R" .. "class:K", "pin:flow" / "pin:deliver" / "pin:event", a token id ("burn"), "toast:<kind>", "lock".
// A key with no line draws the "fallback" cell.

#include <raylib.h>
#include <string>

bool SpellIcons_LoadText(const std::string& text, std::string& error); // parse and paint; the atlas is replaced only on success
bool SpellIcons_Init(const char* path = "resources/data/spellicons.txt"); // after InitWindow; false (and no atlas) on an error
void SpellIcons_Unload();
bool SpellIcons_Has(const std::string& key);       // a line of its own (not the fallback)
Texture2D SpellIcons_Texture();
Rectangle SpellIcons_Source(const std::string& key); // the cell in the atlas (pixels); the fallback's for an unknown key
void SpellIcons_UV(const std::string& key, float uv0[2], float uv1[2]); // for ImGui::Image / ImDrawList::AddImage
void SpellIcons_Draw(const std::string& key, Rectangle dst, Color tint);  // raylib 2D
bool SpellIcons_SaveSheet(const char* path, Color ground, Color ink); // tests: every icon on a ground, in one PNG

#endif
