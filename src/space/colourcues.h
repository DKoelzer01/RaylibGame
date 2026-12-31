#ifndef COLOURCUES_H
#define COLOURCUES_H

#include <raylib.h>
#include <array>
#include <vector>

// Shape cues (#1017): a state shown by colour is also shown by a shape, in every colour vision mode, so the colours
// themselves (uipalette.h) need not change. These are the decisions; the drawing is where the element is.

// The minimap's mark for a creature: hostile a triangle (pointing down, unlike the player's arrow), wild a diamond (a
// waypoint is an upright square), tame a dot.
enum class MiniMark { Dot, Diamond, Triangle };
MiniMark UiCue_MiniMarkOf(bool hostile, bool wild);

// Pips on an inventory cell: one per step above Common (1..5), none for Common.
int UiCue_RarityPips(int rarity);

// The "on" stretches, in [0, length], of a segment that starts `travelled` px along a dashed line: `on` px drawn, `off`
// px left out, carried from one segment of a polyline to the next.
struct UiDash { float from, to; };
std::vector<UiDash> UiCue_Dashes(float travelled, float length, float on = 6.0f, float off = 5.0f);

// The shadow under a white bar label: the label drawn first in this colour at each of these offsets (scaled by the HUD
// size), so it has a dark edge on every side whatever the bar under it (#5306: the white "O2" on a white bar).
Color UiCue_LabelShadow();
std::array<Vector2, 8> UiCue_LabelShadowOffsets();

#endif
