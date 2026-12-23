---
id: space.gotcha-plot-left-handed
title: A plot's frame is left-handed; Launch flips z
kind: gotcha
area: space
topics: [rocket, plots, axes, orientation]
sources: [src/space/rocket.cpp:Launch, src/space/rocket.cpp:Land]
paths: [src/space/rocket.cpp, src/engine/plots.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 coordinator-15 fact-check
status: reviewed
---
**Trap:** a build plot's local axes are x = `east`, y = `up`, z = `north` (`Plot::toBody`): a left-handed frame. A
rotation (quaternion) needs a right-handed one.

**What the code does:** `Launch` builds the vehicle's rotation from the plot axes as x, y, -z, and the plot rides the
vehicle with that flip (`north = {0,0,-1}`). The centre of mass `comLocal` is in that flipped vehicle frame, not in
plot cell coordinates (its z is negated). `ToWorld` takes the flipped frame too: pass `{x, y, -z}` for a plot point.
`Land` puts the plot back on the body upright, with the standard east and north of that spot: the heading it left
with is not kept.

**How a mistake shows:** parts drawn mirrored front to back in flight, or thrust or steering reversed about one axis.

**What to do:** convert between plot cells and world space only through the existing helpers in rocket.cpp; do not
build a second transform from the plot's axes. Check with the capture scenario `visual/art-rocket-flight`.
