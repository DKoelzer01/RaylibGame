---
id: art.gotcha-tiles-read-dark
title: Models read darker in game than in Blender; metallic above 0.4 goes near black
kind: gotcha
area: art
topics: [materials, tiles, lighting, blender]
sources: [docs/art/style-guide.md, "C:/Users/dewey/RaylibGame-art/build/session-handoff.md 2026-11-29 19:50, 21:40", "#2550"]
paths: [docs/art/style-guide.md, resources/art.fs]
confidence: session-claim
supersedes: []
verified: 2026-12-04 e4296734 art-verify
status: draft
---
Symptom: a model that looks right in the Blender preview is dull or almost black in a scenario shot.

Causes reported by the Art session (not re-measured; `resources/art.fs` was not read for this card):
- Metallic above about 0.4 renders black in game. The style guide's rule: metallic 0.4 or less, the tile carries
  the shading, no normal maps, no painted lighting.
- Pixel tiles read much darker under the game's lighting than in the preview: keep base colours mid-tone.
- A shot from the shadow side hides everything. In the sandbox spot the sun side of a plot is toward (-x, -z).

What to do: judge a model from an in-game shot on the sun side, never from the preview alone. If the object looks
like its old code model instead, the load was refused (a texture over 512 px, or not PNG): read the log line.
