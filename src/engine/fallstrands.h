#ifndef FALLSTRANDS_H
#define FALLSTRANDS_H

// (#5655 step 4) Fall strand geometry from an S0 snapshot: CPU only, no GL, pure (the same snapshot gives the same
// vertices). Drawing only shows the simulated water: one strand per wet drop face, none on a dry one. Vertices are in
// the snapshot's box frame, metres. No smoothing of q over time and no drawn-ground clearance yet.

#include "s0snapshot.h"

#include <array>
#include <vector>

namespace fallstrands {

constexpr int kRows = 8;            // strand segments from lip to landing
constexpr float kFringeM = 0.4f;    // soft edge past each end of the face: it overlaps the neighbour and fades to nothing
constexpr float kMaxLeanM = 0.5f;   // drawn lean away from the lip face: the foot stays in S0's landing column
constexpr float kJoinM = 0.25f;     // wet faces meeting at a corner share its lip vertex if their heights are this near

struct Vertex {
    float x = 0, y = 0, z = 0;
};

struct Strand {
    uint16_t i = 0, j = 0; // the drop's id (lip column and face)
    uint8_t face = s0snap::kWest;
    // rows from the lip (0) to the landing (kRows), two vertices each: [2r] at the face's lower x or y end, [2r + 1] at
    // the other. Every row is as wide as the lip cell's face; row 0 is the lip edge, where the surface mesh has to end.
    std::array<Vertex, 2 * (kRows + 1)> v;
    // as v, kFringeM further out along the face: transparent there, opaque at v
    std::array<Vertex, 2 * (kRows + 1)> fringe;
};

// In the order of the snapshot's drops. groundUm (nx * ny, um above the box floor) is the drawn ground: lips and feet
// are that plus the water's depth. Empty: the snapshot's beds are the drawn ground.
std::vector<Strand> Build(const s0snap::Snapshot& s, const std::vector<int64_t>& groundUm = {});

// (#5756) Whether the strands show the river record's fall with its lip at box (x, y), so its old sheet is not drawn too:
// the lip is over the box, and a strand starts within reach m of it and lands below midZ, the fall's mid height.
bool ShowsFall(const s0snap::Snapshot& s, const std::vector<Strand>& strands, float x, float y, float reach, float midZ);

} // namespace fallstrands

#endif
