---
id: art.gotcha-blender-script-traps
title: Blender build scripts: one model per run, bone +z is up, previews cut at the ground
kind: gotcha
area: art
topics: [blender, rig, export, share]
sources: ["Z:/art-sources/lib/artkit.py:finish", "Z:/art-sources/lib/creaturekit.py", "C:/Users/dewey/RaylibGame-art/build/session-handoff.md 2026-11-29 21:00, 2026-11-30 00:45, 01:00", "#2632"]
paths: [tools/art/build_model.sh]
confidence: session-claim
supersedes: []
verified: 2026-12-04 0f04f969 Art
status: reviewed
---
Three traps of the scripts on the share, each hit once by the Art session (not re-run for this card):

- `artkit.finish(name, objs, ...)` joins the objects it is given and exports one `.glb`. A script that makes several
  models runs once per model, picked by an env var (`MODEL=`, `SPECIES=`, `WORKPIECE=`), with one manifest line each
  in `tools/art/rebuild_all.sh`.
- A bone built pointing forward with roll 0 has its local +z **up**. A rest or crouch clip that moves the body along
  the wrong local axis lifts it off the ground (#2632, the woolback's rest pose). `creaturekit.py` takes clip
  rotations in game axes and converts them per bone: use it for a new creature.
- The preview render has a ground plane at z = 0: a model whose origin is mid-body (a port, a held tool) looks cut in
  half. Lift it for the preview only, and rebuild without the lift before committing.

Also: write `Z:\art-sources\...` paths with the Edit tool; a shell `printf` turns `\a` and `\t` into control
characters.
