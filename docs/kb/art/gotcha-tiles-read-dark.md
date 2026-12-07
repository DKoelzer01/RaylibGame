---
id: art.gotcha-tiles-read-dark
title: Models read darker in game than in Blender; a metallic material loses its diffuse light
kind: gotcha
area: art
topics: [materials, tiles, lighting, blender]
sources: [resources/art.fs, docs/art/style-guide.md, "C:/Users/dewey/RaylibGame-art/build/session-handoff.md 2026-11-29 19:50, 21:40", "#2550"]
paths: [docs/art/style-guide.md, resources/art.fs]
confidence: code-verified
supersedes: []
verified: 2026-12-04 0f04f969 Art
status: reviewed
---
Symptom: a model that looks right in the Blender preview is dull or almost black in a scenario shot.

Causes:
- Metal (code, `resources/art.fs`): diffuse = albedo x (1 - metallic), and nothing reflects the sky. A fully
  metallic surface gets half the ambient and a narrow sun highlight, so it reads black. The Art rule: metallic 0.4 or
  less; the tile carries the shading, no normal maps, no painted lighting (style guide).
- Pixel tiles read much darker under the game's lighting than in the preview: keep base colours mid-tone (seen in
  the Art session's shots, not measured).
- A shot from the shadow side hides everything. In the sandbox spot the sun side of a plot is toward (-x, -z)
  (Art session; e.g. camera (-1.5, 1.3, -1.5) for a 1 m part).

What to do: judge a model from an in-game shot on the sun side, never from the preview alone. If the object looks
like its old code model instead, the load was refused (a texture over 512 px, or not PNG): read the log line.
