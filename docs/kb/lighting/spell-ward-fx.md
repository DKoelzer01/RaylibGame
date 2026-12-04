---
id: lighting.spell-ward-fx
title: Spell FX and ward FX: data-driven magic visuals
kind: subsystem
area: lighting
topics: [magic, fx, particles, rendering]
sources: [src/space/spellfx.h:SpellFx_Deliver, src/space/spellfx.h:SpellFx_Draw3D, src/space/wardfx.h:WardFxAt, src/space/wardfx.h:WardFx_Dome, src/space/wardfx.h:WardFx_Rune, resources/data/spellfx.txt, "#2703", "#2770", "#2776", "#2769"]
paths: [src/space/spellfx.cpp, src/space/spellfx.h, src/space/wardfx.cpp, src/space/wardfx.h, resources/data/spellfx.txt, resources/ward.fs]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
The looks of magic are Lighting's; what a spell does is Progression's and UI/UX's. Tracking issue: #2769.

**SpellFx (src/space/spellfx.*).** Table `resources/data/spellfx.txt`: rows `burst <code> | kind | colour | count | size | life | speed | spread | sprite` (several per code), `mark <code> | ...` (one ground mark per code) and `trail <projectile row id or default> | life | width | alpha`.
- `SpellFx_Deliver(code, body, Vector3 local)`: plays a code's bursts and mark at a body-local point; false for a code with no row (e.g. `"zz"`).
- `SpellFx_Light(body, local, radiusDm, tenths, colour)`: a light lasting tenths x 0.1 s that fades over its last second, added to `world.localLights` by `SpellFx_AddLights`.
- `SpellFx_Ring`: a burst ring (grows 0.3 s, from the spell spec; gone at 0.45 s, GUESS).
- `SpellFx_WindUp(fraction, glyphs)`: the caster's glyph ring; `SpellFx_CastFlash` (0.25 s, GUESS).
- `SpellTrail {life 0.15 s, width 0.12 m, alpha 0.5}`, life capped at 0.25 s.
- `SpellFx_Update(dt)` in game time; `SpellFx_Draw3D(world)` once a frame from `onDraw3DLate` (marks, rings, the wind-up ring).
- Limits: 300 spell particles emitted per frame for all codes (`kSpellParticlesPerFrame`), 32 marks alive (`kMaxMarks`, oldest goes first). Marks sit 6 cm over the ground, runes 0.15 m (`lighting.gotcha-ground-mark-lift`).

**WardFx (src/space/wardfx.*, #2776).**
- `WardFx_Dome(id, at, up, radiusM, colour)`, `WardFx_Hit` (a ripple: 1.2 s, 2.6 rad/s, up to 4 at once).
- `WardFx_Rune(id, at, normal, glyph, sizeM, colour)`, `WardFx_RuneTrigger` (pulse 0.8 s).
- `WardFxAt` is either a render-space `Matrix` built during this frame's draw, or a body plus a body-local `DVec3`. From gameplay or a scenario step always use the body form (`lighting.inv-render-matrix-at-draw`).
- `WardFx_Update(dt)`, `WardFx_Draw3D(world)` from `onDraw3DLate`.

**Other pieces.** Mana field shells go through the translucent queue; ley glow and the siphon stream have their own scenarios; machine glow is in `lighting.machine-looks`.

**GUESS values** (ring times, flash time, particle budget, mark looks, trail values) are posted on #2479 (Decisions for review). By 2026-12-04 the user had neither confirmed nor reverted any of them: they stand as revertible defaults, not rulings.

**Tests.** Unit: `SpellFx.LoadsTheBurstTableAndRejectsBadLines`, `.LoadsMarksAndListsEveryCode`, `.TrailsByRowElseTheDefault`, `.LightsLastTheirTimeAndFade`, `.BurstRingsGrowFadeAndEnd`, `.WindUpGlyphsLightInTurnAndTheFlashEnds` and `WardFx.RipplesRunOutFadeAndEnd`, `WardFx.RunesBreatheAndFlashOnTrigger`. Scenarios: `visual/spellfx-table`, `visual/spellfx`, `visual/spell-windup`, `visual/ward-dome`, `visual/ley-glow`, `visual/siphon-stream` (PC only by their tags), and `visual/mana-field` (tag `world`: also on the runner). What each asserts: `lighting.test-map-magic-visual`.

**Do not:** add a hard-coded effect in code when a `spellfx.txt` row can carry it; time an effect with `GetTime()` (`lighting.gotcha-gettime-visuals-runner`).
