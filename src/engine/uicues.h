#ifndef UICUES_H
#define UICUES_H

// (#5256) The interface's sounds: one table row each (uicues.cpp), synthesised from the row's notes, on the UI bus. A file
// in resources/audio with the row's name replaces it. Audio v2 only (every event here was silent in the old engine). The
// character is a GUESS, to be judged in a listening playtest.

#include <cstdint>
#include <string>
#include <vector>

enum class UiCue {
    Hover, Click, Slider, InventoryOpen, InventoryClose, Tab, Hotbar,
    LevelUp, QuestTask, Research, Chat, Invite, Trade,
    Count
};

const char* UiCue_Name(UiCue c);
// Plays the cue (2D), at most once per the row's gap.
void UiCue_Play(UiCue c);
// The repeat guard, pure: true (and `last` moves) when `gap` s have passed since the last play.
bool UiCue_Allow(double& last, double now, double gap);
// Which cue a chat line raises: a team invite, another player's words, or none (Count: our own line, the server's notices).
UiCue UiCue_ForChat(uint32_t from, uint32_t ownSession, const std::string& text);

// The pointer coming onto a button, pure: true once per arrival (not every frame it rests there).
struct UiHover {
    uint64_t key = 0;
    double seen = -1e9;
    bool update(uint64_t k, double now);
};

// The synth behind a cue's name (audio.cpp's procedural dispatch). False: not a UI cue.
bool AudioSynth_UiCue(const std::string& name, unsigned seed, std::vector<float>& out);

#endif
