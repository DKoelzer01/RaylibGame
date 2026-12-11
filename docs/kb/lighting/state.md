---
id: lighting.state
title: Lighting and Graphics: where the area stands (2026-12-04)
kind: state
area: lighting
topics: [state, open-issues]
sources: ["handoff 2026-12-01 Lighting", "issue_search 2026-12-04", tools/ci/known_failures.txt, tools/ci/render_origin_baseline.txt, "#2769", "#1703"]
paths: []
confidence: doc-derived
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
Dated 2026-12-04, from the issue index and the session's handoff of 2026-12-01, read by the area session on 2026-12-04 (sessions were parked after 2026-12-01; what other sessions merged since was not checked). Issues labelled "fixed in open PR" have their fix merged to staging and wait for develop.

**In progress: graphics for magic** (tracking #2769, "Graphics for the magic system, magic machines and magical creatures").
- Landed on staging: spell FX from data, bolt trails, wind-up ring and cast flash, mana field draw and rim, ley glow and siphon stream, ward domes and runes, machine looks, the terrain material table.
- Open, not started or partly done:
  - #2771 (World taint visual tells: mana distortion, terrain scarring, plant and creature tells). Depends on #2879 (World taint: automation's strain and burden go into the world).
  - #2774 (Magical creature rendering: emissive parts, auras, translucent and dissolving bodies). Needs art models in the translucent queue.
  - #2772 (Ley lines and mana flow visuals; labelled "fixed in open PR" for the part done) second part, blocked on #2864 (Mana supply parts) (the blocking is from the handoff).
  - #2868 (Mana field per-kind tint: needs the conjure spell to pass a kind).
- Many magic FX numbers are GUESS values posted on #2479 (Decisions for review); by 2026-12-04 the user had neither confirmed nor reverted any of Lighting's.
- From the area session (review, 2026-12-04): #2771's first slice is designed, not started (colour only; Progression's cell API, src/space/worktaint.h, is on staging: `lighting.contract-progression`). The session's last finished work was the projectile bounce (#2786, Projectile core: ProjNext::Bounce with the hit normal, and a plan-node tag on ProjSpawn), which is on staging (`lighting.projectiles`).

**Open rendering work.**
- #1703 (Plan 11 rendering track: shadows, particles, creatures, wind and network interest in body-local space) and #1412 (Plan 11 F4: cameras in frames and the render-only origin).
- #2581 (Full translucency render path: terrain, parts and models; "fixed in open PR"): terrain and glass done; models not.
- #2140 (Culling audit: frustum and Hi-Z occlusion culling for every draw path).
- #1576 (Point lights cast no shadows) and #1765 (Light grid: sky light through cave mouths, deferred).
- #2454 (Art overhaul 4: model pipeline), shared with Art.

**Open problems.**
- #2822 (Depth-less draws in Scene::onDraw3D never reach the screen): not reproduced, `needs repro`.
- #1924 (Low-end laptop: 20-30 fps even at Low settings): blocked on a profile from that hardware.
- #1996 (Blender refinement pass over the existing models): waits for the user's style pick.

**Anvil.** The forging minigame's core is in src/engine/forge.cpp but play does not call it: #1613 (Anvil forging: tier-gated materials, smithing skill, a forging minigame, named quality grades, re-forging) is open, Progression's (`lighting.forge-disassembly`).

**Stale comments and notes** found by the card review (two cascades, far/mid/near passes, old headers): `lighting.gotcha-stale-comments`; nobody has fixed them yet.

**Combat and creatures.** Steps 1-4 and 7 are in with A/B switches; #1221 (Combat 7: projectiles and the first ranged weapons) is open; #1222 (Combat 8: multiplayer resolution) and #1650 (Creature simulation architecture) are open with "fixed in open PR" (which slices remain: unverified).

**Known flaky tests (tools/ci/known_failures.txt).** `creatures/arena-scavenger` (#2601, the thief sometimes never takes the dropped pile); `perf/creatures-crowd` and `-200` (#2586, loading-screen timeout on a loaded runner). Both lines carry "until 2026-12-03": expired on the card date, so static check 8 warns until they are fixed or renewed.

**Baseline drift (checked 2026-12-04):** `tools/ci/render_origin_baseline.txt` lists 14 for src/space/machinemodels.cpp; the file has 17 whole-word uses of `renderOrigin` (the 8 read are draw-side `localModel` arguments). Static check 4 warns until the baseline is refreshed.
