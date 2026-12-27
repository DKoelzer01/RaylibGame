#ifndef S0EARLY_H
#define S0EARLY_H

// (#5854) "S0 only", where no S0 window stands (spawn, load, far teleport, a window that fails to build, or a point beyond
// it): the generated water answers (#5991: where a window has been, the water it stored there, see World::FarThere), and
// what buckets and pumps take from it or pour is booked here, in column micrometres.
// s0world::World hands each entry to the site once a window covers the player and holds its point; until then it is saved
// with the S0 water. Water is exact: the site's water plus sum() (a take is negative) is the world's less what was carried off.

#include <raylib.h>
#include <cstdint>
#include <vector>

class Planetoid;

namespace s0world {

// Metres between two body-local points along the ground: the height between them does not count.
float LevelDistance(Vector3 a, Vector3 b);

struct EarlyBook {
    struct Entry {
        uint64_t body = 0;  // Planetoid::netId
        Vector3 at{};       // body-local
        int64_t um = 0;     // poured in (+), or taken out (-)
        uint64_t tried = 0; // the window generation that could not take all of it: not asked again until another one (not saved)
    };
    std::vector<Entry> list;
    bool used = false; // something was ever booked: a save writes the sidecar even when the book is empty again

    void add(uint64_t body, Vector3 at, int64_t um, uint64_t tried = 0); // one entry a place; a place at 0 is dropped
    int64_t near(uint64_t body, Vector3 at, float rangeM) const;         // the entries within rangeM along the ground, added up
    int64_t sum() const;
};

// The generated water (sea, river, lake, pond) in the 1 m columns within reachM of body-local `local`, um; 0: none.
// Natural ground: terrain edits are not looked at.
int64_t GeneratedUm(const Planetoid& body, Vector3 local, float reachM);

} // namespace s0world

#endif
