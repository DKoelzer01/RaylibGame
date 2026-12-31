#pragma once
// Glyph drawing window (#3793): the draw key opens a freehand canvas and a quick-pick panel; either one
// starts the matching ritual through Ritual_StartFromGlyph.
#include <string>
#include "glyphs.h" // GlyphReading

class Scene;

constexpr int kGlyphCircleTier = 2; // GUESS (#3793): the circle tier a glyph is read at until circles carry one

// Add one quick-pick entry (a Glyphs_Unlocked id) to the glyph being composed. A sigil or verb replaces the
// earlier one; a modifier is appended. False with `why` when the entry is unknown or over the tier's ring cap.
bool GlyphCompose_Add(GlyphReading& g, const std::string& entry, int tier, std::string& why);

void GlyphUI_Update(Scene& world, bool playable); // once a frame: the draw key; closes when not playable
void GlyphUI_Draw();                              // inside the ImGui frame
bool GlyphUI_IsOpen();                            // the cursor is free and game input is off
void GlyphUI_Close();

// Scenario hooks (magic/glyph-window): the key and the mouse are raylib's, which scripted input does not reach.
void GlyphUI_TestOpen();
Rectangle GlyphUI_TestCanvas();                  // the canvas on screen, as last drawn
Rectangle GlyphUI_TestWindow();                  // the whole window, as last drawn
void GlyphUI_TestStroke(const Stroke& s);        // one stroke in canvas pixels
bool GlyphUI_TestPick(const std::string& entry); // one quick pick
void GlyphUI_TestCastDrawing();                  // the "Cast drawing" button
