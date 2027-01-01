---
id: water.frames-doubles-netid
title: Frame state is double precision and names bodies by NetId
kind: invariant
area: water
topics: [frames, doubles, netid, plan-11]
sources: [src/engine/frames.h:FramePos, src/engine/frames.h:FrameRef, src/engine/frames.h:BodyPose, src/engine/frames.cpp:Frames_PoseOf, src/engine/world.cpp:AnglesOf, src/engine/fluid.cpp:Site, "#667"]
paths: [src/engine/frames.h, src/engine/frames.cpp, src/engine/world.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1d40db8b kb-factcheck-3893-g1
status: reviewed
---
In `src/engine/frames.h`: positions, velocities and body poses are `DVec3` / `double` (`FramePos`, `BodyPose`); a frame
names its body by NetId (`FrameRef::body`, uint64_t), "never a pointer or a runtime id"; the floating render origin
never enters frame code.

Why: a float spin angle near 360 degrees steps by up to ~3 cm at Terra's surface; `frames/still` saw a standing player
jump 13-31 mm in single steps (comment above world.cpp `AnglesOf`). A frame must also survive its body being demoted
to a ring-rock instance: `Frames_PoseOf` then answers from the clock.

Not a model: the fluid sim keys bodies by the runtime `Planetoid::id` (`Site::body`, `Fluid::Save(FILE*, uint64_t
bodyId)`).

If broken: jitter on a body's surface, or a dangling frame when a rock unloads. Multiplayer desync is likely too
(unverified).
