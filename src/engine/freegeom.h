#pragma once
// (#3289 P4/P5) Free-object geometry: the box tests (sphere contact, ray pick) and the rotation codec. Pure maths on
// render-space floats (relative to world.renderOrigin), no Plot, no raylib, no GL: the same numbers serve the build
// preview, the pick and the factory's placement checks.
#include <cstdint>

// A sphere of radius `r` (m) at `p` (m) against the box at centre `c` with half extents `h` (m) and orientation `q`
// (x, y, z, w, unit). push (m) is what moves the sphere out along the shortest way; false when the two are apart.
bool FreeBox_SphereContact(const float c[3], const float h[3], const float q[4], const float p[3], float r, float push[3]);

// The nearest hit of the ray o + t*d (m) with the box, t in [0, maxT] (m); false when it misses or the hit is beyond it.
bool FreeBox_Ray(const float c[3], const float h[3], const float q[4], const float o[3], const float d[3], float maxT, float& t);

// FreeObj.rot codec: three int16 (scale 32767) <-> unit quaternion, w >= 0 canonical (fixed-slot variant; smallest-three
// would need 2 index bits - #3289).
void FreeRot_Decode(const int16_t r[3], float q[4]);
void FreeRot_Encode(const float q[4], int16_t r[3]);
