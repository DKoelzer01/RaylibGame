#ifndef STATIONAIR_H
#define STATIONAIR_H

// Plan 13 step 3 (#1275), first slice: the cabin air of a station as a pure, deterministic model. Modules hold air;
// modules joined by an open door share it at once (one pressure for the group); a breach lets a group's air out. A closed
// door isolates a module, so a hole vents only its own group. No game coupling yet (module parts, doors and breaches
// come from the station's plots in the next slice).

#include <algorithm>
#include <vector>

struct AirModule { int id = 0; float volume = 30.0f; /* m^3 */ float pressure = 1.0f; /* atm */ };
struct AirDoor { int a = 0, b = 0; bool open = true; };   // between module ids
struct AirBreach { int module = 0; float hole = 0.01f; /* m^2 */ };

struct StationAir {
    std::vector<AirModule> modules;
    std::vector<AirDoor> doors;
    std::vector<AirBreach> breaches;
    static constexpr float kLeak = 40.0f; // m/s: the speed air leaves through a hole (a made-up round number, GUESS)

    // A breach takes kLeak * hole * pressure * dt of air (atm * m^3) out of its group, so the pressure of a group of volume V
    // decays with the time constant V / (kLeak * hole): 30 m^3 and a 0.05 m^2 hole empty to 1/e in 15 s.
    void step(float dt) {
        const int n = (int)modules.size();
        std::vector<int> parent(n);
        for (int i = 0; i < n; ++i) parent[i] = i;
        auto indexOf = [&](int id) { for (int i = 0; i < n; ++i) if (modules[i].id == id) return i; return -1; };
        auto find = [&](int x) { while (parent[x] != x) { parent[x] = parent[parent[x]]; x = parent[x]; } return x; };
        for (const AirDoor& d : doors) { // groups: modules joined by open doors (a door naming an unknown id is ignored)
            if (!d.open) continue;
            const int a = indexOf(d.a), b = indexOf(d.b);
            if (a < 0 || b < 0) continue;
            parent[find(a)] = find(b);
        }
        std::vector<float> air(n, 0.0f), vol(n, 0.0f); // per group root: air (atm * m^3) and volume (m^3)
        for (int i = 0; i < n; ++i) { const int r = find(i); air[r] += modules[i].pressure * modules[i].volume; vol[r] += modules[i].volume; }
        for (const AirBreach& b : breaches) { // in vector order, so a run repeats exactly
            const int m = indexOf(b.module);
            if (m < 0) continue;
            const int r = find(m);
            if (vol[r] <= 0.0f) continue;
            const float p = air[r] / vol[r];
            air[r] = std::max(0.0f, air[r] - kLeak * b.hole * p * dt);
        }
        for (int i = 0; i < n; ++i) { const int r = find(i); if (vol[r] > 0.0f) modules[i].pressure = air[r] / vol[r]; }
    }

    float pressureOf(int moduleId) const {
        for (const AirModule& m : modules) if (m.id == moduleId) return m.pressure;
        return 0.0f;
    }
};

#endif
