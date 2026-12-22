#ifndef UISOUNDS_H
#define UISOUNDS_H

// (#5256) The interface sounds that follow from state rather than from one call (the game window, a level, a quest task,
// a research line) and the discovery sting for places (a body first walked on, the first ruin, the first dungeon). Watched
// once a frame, so joined players' server-sent progress needs no hooks of its own.

#include "uicues.h"

#include <set>
#include <string>
#include <vector>

class Scene;

struct UiSoundSample {
    bool inWorld = false;            // playing, not behind a menu or loading screen
    bool windowOpen = false;         // the game window (inventory)
    int screen = 0;
    bool database = false;
    int skillLevels = 0;             // the sum over every skill
    int tier = 0, tasksDone = 0;     // the quest book
    int team = 0, milestones = 0;    // the research team and its met milestone lines
};

// The decisions, pure: the cues one sample raises after the last. Progress is taken as the baseline, silently, for
// kSettleSeconds after entering (a save's or server's state arrives).
struct UiSoundTracker {
    static constexpr double kSettleSeconds = 3.0;
    bool known = false;
    double settledAt = 0.0;
    UiSoundSample last;
    void update(const UiSoundSample& s, double now, std::vector<UiCue>& out);
};

// The sting once per place: true the first time `key` comes up and the save has not marked it (saved).
struct UiDiscoveries {
    std::set<std::string> heard;
    bool first(const std::string& key, bool saved) { return heard.insert(key).second && !saved; }
};

// entering: a world is being loaded or joined, or there is none.
void UiSounds_Update(Scene& world, bool inWorld, bool entering);

#endif
