#pragma once
#include "dvec3.h"

// (#1012) Rendezvous readout for a selected target: if neither craft accelerates, how close
// they get and when. Straight-line relative motion (the same first-slice model as DockAid).
struct Rendezvous {
    double range = 0.0;          // m between the two craft now
    double relativeSpeed = 0.0;  // m/s: magnitude of the relative velocity
    double closingSpeed = 0.0;   // m/s along the line between them, positive when closing
    double closestApproach = 0.0;// m: smallest range if neither accelerates (0 or more)
    double timeToClosest = 0.0;  // s until then (0 when already closest, moving apart, or not moving)
    bool propagated = false;     // true only when closestApproach/timeToClosest came from orbit propagation
};

// ourPos/ourVel and targetPos/targetVel in the same frame (world, m and m/s).
Rendezvous ComputeRendezvous(DVec3 ourPos, DVec3 ourVel, DVec3 targetPos, DVec3 targetVel);

// Both states parent-relative (positions m, velocities m/s, doubles) about a body with gravity parameter mu.
// Instantaneous range, relativeSpeed and closingSpeed (positive when closing) are always filled.
// If either state is unbound, propagated stays false and closestApproach/timeToClosest stay 0.
Rendezvous ComputeRendezvousOrbit(double mu, DVec3 ourRel, DVec3 ourVelRel, DVec3 targetRel, DVec3 targetVelRel);
