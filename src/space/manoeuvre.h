#pragma once
#include "dvec3.h"

// (#1279) Two-body orbit elements of a state around mu, the orbit after a planned prograde/retrograde
// burn, and a Hohmann-style transfer between two circular radii. Pure maths; the orbit map draws these.
struct OrbitElements {
    double mu = 0.0;          // m^3/s^2 of the central body
    DVec3 r{}, v{};           // the state these came from (m, m/s, relative to the body centre, non-rotating)
    double e = 0.0;           // eccentricity
    double semiLatus = 0.0;   // m
    DVec3 P{1, 0, 0};         // unit: toward periapsis; the radial direction when e <= 1e-6
    DVec3 Q{0, 0, 1};         // unit, in plane: Q = h_hat x P
    double ra = -1.0;         // apoapsis radius m; negative when e >= 1 (not closed)
    double rp = 0.0;          // periapsis radius m
    OrbitElements() = default;
    OrbitElements(double mu, const DVec3& r, const DVec3& v);
};

// The orbit after an instantaneous burn of dvPrograde m/s along the current velocity direction
// (+ prograde, - retrograde) at el's state. |el.v| < 1e-9: el unchanged.
OrbitElements PredictedConic(const OrbitElements& el, double dvPrograde);

struct HohmannResult {
    double a = 0.0;              // transfer semi-major axis m: (r1 + r2) / 2
    double tof = 0.0;            // time of flight s: PI * sqrt(a^3 / mu)
    double departureAngle = 0.0; // true anomaly rad at departure: 0 when r2 >= r1 (periapsis), PI when r2 < r1
    double arrivalAngle = 0.0;   // true anomaly rad at arrival: departureAngle + PI
};

// Hohmann-style transfer between circular coplanar radii r1, r2 (m) around mu. Any input <= 0: all-zero result.
HohmannResult HohmannTransfer(double mu, double r1, double r2);
