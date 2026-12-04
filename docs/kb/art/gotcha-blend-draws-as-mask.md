---
id: art.gotcha-blend-draws-as-mask
title: A glTF BLEND material is drawn as an alpha test, not translucent
kind: gotcha
area: art
topics: [materials, alpha, translucent, shade]
sources: [src/engine/artdraw.cpp:DrawAll, resources/art.fs, resources/art_depth.fs, resources/data/models.txt, "#2774", "#2863"]
paths: [src/engine/artdraw.cpp, resources/art.fs]
confidence: code-verified
supersedes: []
verified: 2026-12-04 e4296734 art-verify
status: draft
---
Symptom: a material exported with Blender blend mode BLEND (the shade's robe "ghost", models.txt says
"alpha-blended") shows as solid or cut out, never see-through.

Cause: `DrawAll` sends `alphaCutoff` = -1 for `Alpha::Opaque` and the material's cutoff for both `Mask` and `Blend`
(the code comment: "Blend draws as Mask for now"). `art.fs` and `art_depth.fs` only `discard` below the cutoff; there
is no blending and no translucent queue for art models.

What to do: do not promise translucency in a spec for a model. The loader keeps `Material::alpha == Blend`, so the
data is ready; drawing it belongs to Lighting and Graphics (#2774 (magical creature rendering), still open, Backlog).
Until then pick the cutoff and base alpha so the alpha test gives the wanted silhouette. How the shade's 0.55 alpha
looks in game today was not checked here (no capture read).
