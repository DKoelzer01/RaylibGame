---
id: ui-ux.test-map-aim-preview
title: magic/aim-preview: what the spell aim preview scenario asserts
kind: test-map
area: ui-ux
topics: [spells, scenarios]
sources: ["tests/scenarios/magic_aim_preview.cpp", "src/space/spellworld.cpp:SpellWorld_AimCtx", "src/space/spellfx.cpp:SpellFx_AimDots", "#2918"]
paths: [tests/scenarios/magic_aim_preview.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
`magic/aim-preview` (tests/scenarios/magic_aim_preview.cpp, #2918; on staging) previews the spell bolt's flight path with
`SpellWorld_AimCtx` (eye origin and direction, body-local) and `SpellCarriers_PreviewArc`; the aim dots are drawn by
`SpellFx_AimDots`. Steps: settle (spawn the player, `S.at = GroundAhead(c, 15, right)`, reset tables and focus books),
stand, aim at the ground, check the preview, hold for the capture. Checks as measured on 2026-12-05: the aim context builds;
at least 8 preview points (10); the first point is within 1.5 m of the eye (0.60 m); the preview hits something; it lands
within 4 m of the aimed ground point (2.27 m).
Traps: `S.at` must be set in the settle step before any `Aim`, or the scenario aims near the planet centre and means nothing.
`Aim(c, heightM)` raises the target along up: with `heightM = 4` the bolt flies a ballistic arc and lands about 102 m from the
eye, so anchor a landing check to the aimed ground point (both are body-local, comparable), never to the eye.
