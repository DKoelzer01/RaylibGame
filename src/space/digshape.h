#ifndef DIGSHAPE_H
#define DIGSHAPE_H

#include <cstdint>

#include <raylib.h>
#include "dvec3.h"

// Grid-aligned dig shape on a planet's cubic surface: an aim point maps to a
// tile (face, i, j, depth layer, size) and a box fitted to that tile's
// spherical quad, so neighbouring tiles share edges without widening.
namespace digshape {

struct Id {
    uint8_t face = 0;
    uint32_t i = 0;
    uint32_t j = 0;
    int32_t depth = 0;
    uint8_t size = 1;

    bool operator==(const Id& o) const {
        return face == o.face && i == o.i && j == o.j && depth == o.depth && size == o.size;
    }
};

struct Box {
    DVec3 centre{};
    Vector3 axisU{1.0f, 0.0f, 0.0f};
    Vector3 axisV{0.0f, 1.0f, 0.0f};
    Vector3 axisUp{0.0f, 0.0f, 1.0f};
    double halfU = 0.0;   // metres along axisU
    double halfV = 0.0;   // metres along axisV
    double halfUp = 0.25; // metres along axisUp: half the 0.5 m layer plus the bottom-corner sag
};

int TilesPerEdge(double radius);
Id AimToId(double radius, const DVec3& aim, int size);
Box BoxFromId(double radius, const Id& id);
Box AimBox(double radius, const DVec3& aim, int size);
bool Contains(const Box& box, const DVec3& p, double eps = 0.0);

} // namespace digshape

#endif
