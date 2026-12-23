#ifndef UISOUNDS_H
#define UISOUNDS_H

// (#5256) The interface sounds that follow from state rather than from one call (the game window, a level, a quest task,
// a research line) and the discovery sting (a body first walked on, the first ruin, the first dungeon, the first magic
// find). Watched once a frame, so joined players' server-sent progress needs no hooks of its own.

#include "uicues.h"

#include <set>
#include <string>
#include <vector>

class Scene;

struct UiSoundSample {
    bool entering = false;           // a world is being loaded or joined, or there is none: the baseline is dropped
    bool inWorld = false;            // playing, not behind a pause menu or loading screen
    bool windowOpen = false;         // the game window (inventory)
    int screen = 0;
    bool database = false;
    int skillLevels = 0;             // the sum over every skill
    int tier = 0, tasksDone = 0;     // the quest book
    int team = 0, milestones = 0;    // the research team and its met milestone lines
    bool magicFound = false;         // the player has found magic (a joined player's flag comes from the server)
};

// The decisions, pure: the cues one sample raises after the last. Progress is taken as the baseline, silently, for
// kSettleSeconds after entering (a save's or server's state arrives). While not in the world (paused, a respawn or
// teleport loading) the last sample is held, so what changed meanwhile sounds on return.
struct UiSoundTracker {
    static constexpr double kSettleSeconds = 3.0;
    bool known = false;
    double settledAt = 0.0;
    UiSoundSample last;
    bool foundMagic = false;         // set by the update that saw the first magic find: the discovery sting
    void update(const UiSoundSample& s, double now, std::vector<UiCue>& out);
};

// The sting once per place. A joined client's quest book comes from the server, which does not keep the mark, so there it
// is once per join.
struct UiDiscoveries {
    std::set<std::string> heard;
    // saved: the book has the mark. play: sounds the sting, false if it was dropped (asked again later). True: mark it.
    template <class Play> bool hear(const std::string& key, bool saved, Play play) {
        if (saved || heard.count(key) || !play()) return false;
        heard.insert(key);
        return true;
    }
};

// entering: a world is being loaded or joined, or there is none.
void UiSounds_Update(Scene& world, bool inWorld, bool entering);

#endif
