#pragma once

// (#4888) Quality knobs that are env only until each is measured and joins a preset. Read once at start; unset, empty
// or not a number: the default. Out of range: clamped.
//   RAYLIBGAME_SHADOW_MAP  texels a side of each sun shadow cascade (256..4096, default 2048)
//   RAYLIBGAME_TREE_DIST   tree draw distance in metres (100..10000, default 2000); --tree-dist wins
//   RAYLIBGAME_GRASS_DIST  grass draw distance in metres (10..200, default 100); --grass-dist wins

float PresetKnob_Parse(const char* text, float def, float lo, float hi);
int PresetKnob_ShadowMapSize();
void PresetKnobs_ApplyEnv(); // sets kTreeDrawDistance and kGrassDrawDistance; logs the values if any knob is set
