---
id: art.gotcha-plot-mirror
title: Plot parts draw their .glb through a mirror: off-centre models come out flipped
kind: gotcha
area: art
topics: [mirror, plots, blender, orientation]
sources: [src/space/machinemodels.cpp:Machines_SubmitArt, docs/art/style-guide.md, "C:/Users/dewey/RaylibGame-art/build/session-handoff.md 2026-11-30 ~10:30", "#2672"]
paths: [src/space/machinemodels.cpp, docs/art/style-guide.md]
confidence: code-verified
supersedes: []
verified: 2026-12-04 e4296734 art-verify
status: draft
---
Symptom: a model with something off-centre (a kiln's chimney, a ladder against one face, a banner's flag, a snare)
shows it on the wrong side in game, though the Blender preview is right.

Cause: the plot frame (east, up, north) is left-handed. `Machines_SubmitArt` multiplies a machine's model by
`MatrixScale(1, 1, -1)` after its yaw, and a non-machine part's by `MatrixScale(-1, 1, 1)` before its orientation.
The renderer fixes the winding, not the layout.

What to do: build off-centre features mirrored in the script. The Art session's rule (handoff, not re-derived here):
plot x = -Blender x, plot z = -Blender y; the batch scripts take all x "in plot terms" and mirror in a wrapper
(`early_build.py` GAME_X, `steam_build.py`). Then check a scenario shot with a turned part, not only the default
facing.
