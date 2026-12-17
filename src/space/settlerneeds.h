#ifndef SETTLERNEEDS_H
#define SETTLERNEEDS_H

// Settler needs core (#3777): per-settler needs state, mood rules, leaving rule.
// Pure logic: no bodies, no world, no drawing, no I/O. Derived state, never saved.

struct SettlerNeeds {
    double hunger = 0.0;   // seconds since the last meal
    double mood = 1.0;     // 0..1
    double lowMoodFor = 0; // seconds mood stayed below the leaving threshold
    bool leaving = false;  // set by SettlerNeeds_Tick only
};

struct NeedsEnv {
    bool bedMet;
    bool mealMet;
    bool safeMet;
    bool restMet;
};

void SettlerNeeds_Tick(SettlerNeeds& n, const NeedsEnv& env, double dt, double dayLengthSeconds);

#endif // SETTLERNEEDS_H
