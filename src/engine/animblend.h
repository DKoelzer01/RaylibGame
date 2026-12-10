// Animation blending (#3276): per-channel inertial transitions between animation states; pure maths, no GL, never the sim.
#pragma once

#include <string>
#include <unordered_map>

namespace animblend {

constexpr int kChannels = 12; // how many animation channels a transition carries

struct Transition {
    float blend = 0.12f;      // settle time (s): a slow animation cross-fade
    bool interrupt = false;   // hard cut to `blend`, instead of easing off the blend in progress
};

struct Table {
    std::unordered_map<std::string, Transition> rows; // per event name: the transition that event asks for
    Transition fallback;                              // anything the table does not name
};

// ---- Table text (implemented elsewhere; declared here so callers can ship their own table) ----
bool ParseTable(const std::string& text, Table& out, std::string* err = nullptr); // "name blend interrupt" per line
Transition Lookup(const Table& t, const std::string& key);                        // rows[key], else t.fallback
const Table& GameTable();                                                         // the game's table, parsed once
Table BuiltinTable();                                                             // the defaults the game starts from

// ---- Inertial transition maths ----
float OmegaFor(float blend);                                  // natural frequency (1/s) the settle time asks for
void DecayStep(float& x, float& v, float w, float dt);        // one exact exponential-spring step (x = offset, v = its speed)

struct Inertializer {
    float x[kChannels] = {};          // current offset from the target (render space)
    float v[kChannels] = {};          // speed of that offset (units/s)
    float prev[kChannels] = {};       // last frame's output (render space)
    float prevVel[kChannels] = {};    // last frame's measured speed (units/s)
    float blend = 0.12f;              // current settle time (s)
    float age = 1e9f;                 // seconds since the last event: past `blend` a new event may take over
    bool primed = false;              // false until the first frame, which snaps straight to the target
};

// One frame: eases `target` in, restarting every channel's offset around an event.
// `events`/`nEvents` are the events this frame; `out` gets the blended values.
void Update(Inertializer& s, const float target[kChannels], float dt, const Transition* events, int nEvents,
            float out[kChannels]);

} // namespace animblend
