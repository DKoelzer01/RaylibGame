---
id: core.gotcha-dvec3-no-vector-ops
title: DVec3 has no dot, cross or normalize, and Vector3 converts only explicitly
kind: gotcha
area: core
topics: [precision, planet-scale]
sources: ["src/engine/dvec3.h:DVec3", "src/engine/worldtypes.h:Planetoid::toLocalD"]
paths: [src/engine/dvec3.h, src/engine/worldtypes.h]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
`DVec3` (src/engine/dvec3.h) has +, -, *(double), +=, -=, `length()`, `toFloat()`, a constexpr (x,y,z) constructor and an EXPLICIT `DVec3(Vector3)`. No dot, cross or normalize,
no implicit conversion either way. `operator*` is member-only (`DVec3::operator*(double)`, src/engine/dvec3.h): there is no free `operator*(double, DVec3)`, so the scalar goes on the right: `v * 2.0`, never `2.0 * v`. Consequences: `body->toLocalD(player.position)` does not compile, write `toLocalD(DVec3{ player.position })`; vector algebra on planet-scale
values needs local double helpers (dot/cross/normalize returning DVec3; the playtester collector src/space/ptobserve.cpp has an anonymous-namespace set). Do not fall back to float
Vector3 maths for planet-scale values: authoritative positions stay double.

East/north at a body-local point p (the buildtool pattern, src/space/buildtool.cpp, unverified): up = normalize(p), east = normalize(cross({0,1,0}, up)) with a near-pole fallback
(length(east) < 0.1 gives east = {1,0,0}), north = cross(up, east); the east/north metres of q are dot(q-p, east) and dot(q-p, north). Body-local +X/+Z are not east/north on a sphere.
