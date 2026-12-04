---
id: space.gotcha-plot-left-handed
title: A plot's frame is left-handed: Launch flips z
kind: gotcha
area: space
topics: [rocket, plots, axes, orientation]
sources: [src/space/rocket.cpp:Launch, src/space/rocket.cpp:Land]
paths: [src/space/rocket.cpp, src/engine/plots.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 e4296734 space-verify
status: draft
---
**Trap:** a build plot's local axes are x, y = up, z = minus north: a left-handed frame. A rotation (quaternion)
needs a right-handed one.

**What the code does:** `Launch` builds the vehicle's rotation from the plot axes as x, y, -z, and the plot rides the
vehicle with that flip. `Land` puts the plot back on the body upright. The centre of mass is kept in plot-local
coordinates (`comLocal`) and turned into world space as `origin + rot x comLocal`.

**How a mistake shows:** parts drawn mirrored front to back in flight, thrust or steering reversed about one axis, or
a rocket that lands rotated 180 degrees from how it left.

**What to do:** convert between plot cells and world space only through the existing helpers in rocket.cpp; do not
build a second transform from the plot's axes. Check with the capture scenario `visual/art-rocket-flight`.
