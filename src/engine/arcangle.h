#ifndef ARCANGLE_H
#define ARCANGLE_H

// (#5799) The angle between two directions, for distances along the surface of a body (times its radius). Not acos of the
// dot: in float, a dot near 1 moves in steps of 6e-8, so on a 60 km body the distance reads 0 or at least 21 m (#5573).
// atan2(|cross|, dot) in double, through det::Atan: the same bits on every platform, so placement decided by it agrees
// between a server and its clients. The inputs need not be normalised.
#include "detmath.h"
#include <raylib.h>

inline double ArcAngle(Vector3 a, Vector3 b) { // radians, 0..pi; 0 for a zero input
    const double x = (double)a.x * b.x + (double)a.y * b.y + (double)a.z * b.z;
    const double cx = (double)a.y * b.z - (double)a.z * b.y, cy = (double)a.z * b.x - (double)a.x * b.z, cz = (double)a.x * b.y - (double)a.y * b.x;
    const double y = std::sqrt(cx * cx + cy * cy + cz * cz);
    if (x > 0.0) return det::Atan(y / x);
    if (x < 0.0) return 3.14159265358979323846 + det::Atan(y / x);
    return y > 0.0 ? 1.57079632679489661923 : 0.0;
}

#endif
