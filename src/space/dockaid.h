#ifndef DOCKAID_H
#define DOCKAID_H

#include "dvec3.h"
#include <algorithm>
#include <cmath>

// Docking aids (Plan 13 step 3, #1275): what the target display shows while a ship closes on a port.
struct DockAid {
    double range = 0.0;          // m between the two ports
    double closingSpeed = 0.0;   // m/s along the line between them, positive when closing
    double lateralSpeed = 0.0;   // m/s across that line
    double closestApproach = 0.0;// m: the smallest range if neither accelerates (0 or more)
    double timeToClosest = 0.0;  // s until then (0 when moving apart or not moving)
    double alignmentDeg = 0.0;   // degrees the ports are off facing each other (0 = axes exactly opposed)
};

// relPos: the target port's position minus ours (m). relVel: the target's velocity minus ours (m/s).
// ourAxis / targetAxis: unit vectors out of each port's face. The ports face each other when the axes are opposed.
inline DockAid ComputeDockAid(DVec3 relPos, DVec3 relVel, DVec3 ourAxis, DVec3 targetAxis) {
    DockAid aid;
    const double range = relPos.length();
    if (range < 1e-9) {
        aid.range = range;
        aid.closingSpeed = 0.0;
        aid.lateralSpeed = relVel.length();
    } else {
        aid.range = range;
        const DVec3 hat = relPos * (1.0 / range);
        const double dotRelVelHat = relVel.x * hat.x + relVel.y * hat.y + relVel.z * hat.z;
        aid.closingSpeed = -dotRelVelHat;
        const DVec3 relVelParallel = DVec3(hat.x * dotRelVelHat, hat.y * dotRelVelHat, hat.z * dotRelVelHat);
        const DVec3 relVelPerp = DVec3(relVel.x - relVelParallel.x, relVel.y - relVelParallel.y, relVel.z - relVelParallel.z);
        aid.lateralSpeed = relVelPerp.length();
    }
    const double v2 = relVel.x * relVel.x + relVel.y * relVel.y + relVel.z * relVel.z;
    aid.timeToClosest = (v2 > 1e-12) ? std::max(0.0, -(relPos.x * relVel.x + relPos.y * relVel.y + relPos.z * relVel.z) / v2) : 0.0;
    const double ttc = aid.timeToClosest;
    const DVec3 relPosAtClosest = DVec3(relPos.x + relVel.x * ttc, relPos.y + relVel.y * ttc, relPos.z + relVel.z * ttc);
    aid.closestApproach = relPosAtClosest.length();
    const double dotAxes = ourAxis.x * targetAxis.x + ourAxis.y * targetAxis.y + ourAxis.z * targetAxis.z;
    const double clamped = std::max(-1.0, std::min(1.0, dotAxes * -1.0));
    aid.alignmentDeg = std::acos(clamped) * (180.0 / 3.14159265358979323846);
    return aid;
}

// True when range <= maxRange m, closingSpeed in [0, maxClosing] m/s, lateralSpeed <= maxLateral m/s and alignmentDeg <= maxAlignDeg.
inline bool DockWithinTolerance(const DockAid& a, double maxRange, double maxClosing, double maxLateral, double maxAlignDeg) {
    return a.range <= maxRange && a.closingSpeed >= 0.0 && a.closingSpeed <= maxClosing && a.lateralSpeed <= maxLateral && a.alignmentDeg <= maxAlignDeg;
}

#endif
