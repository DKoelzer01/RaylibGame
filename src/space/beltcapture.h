#pragma once
#include "dvec3.h"

// (#1279 part 3) Belt rock capture: the pure maths of the rock tug. Capture = the tug matches the
// rock's velocity to its body's (the caller does that) when the rock is within kRange and its
// relative speed is at most kMaxRelSpeed. Units: metres, m/s.
namespace BeltCapture {
constexpr double kRange = 100.0;      // m: capture range from the tug's body
constexpr double kMaxRelSpeed = 5.0;  // m/s: relative speed limit at capture
bool CanCapture(double range, double relSpeed);  // range <= kRange && relSpeed <= kMaxRelSpeed
double CircularSpeed(double mu, double r);       // sqrt(mu / r); 0 when mu <= 0 or r <= 0
// Circular orbit velocity at radius |rel| about the parent's centre, prograde in the parent's XZ
// plane (as world.cpp PlaceBodyOnOrbit: along cross(rel, (0,1,0)) = (-rel.z, 0, rel.x)); the zero
// vector when mu <= 0, |rel| <= 0, or rel is on the axis (rel.x == rel.z == 0).
DVec3 AnchorVelocity(double mu, const DVec3& rel);
}
