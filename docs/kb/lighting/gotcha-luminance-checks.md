---
id: lighting.gotcha-luminance-checks
title: A luminance check in a visual scenario reads more than the effect
kind: gotcha
area: lighting
topics: [scenarios, captures, exposure, weather, fx]
sources: [tests/scenarios/visual_wardfx.cpp, tests/scenarios/visual_spellfx.cpp, src/engine/scenetarget.cpp:SceneTarget_End, src/space/weather.cpp:Weather_Update, "handoff 2026-12-01 Lighting", "#2776"]
paths: [tests/scenarios/visual_wardfx.cpp, tests/scenarios/visual_spellfx.cpp, src/engine/scenetarget.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
**Symptom:** "the effect brightens the ground" passes with no effect on screen, or fails with it plainly there. The asserted differences are 1 to 4 of 255.

**Causes met (ward domes and runes, #2776):**
- The "before" sample was a loading screen or a frame still fading in. `visual/ward-dome` waits until bare daylit ground reads at least 30 (it is about 90).
- Auto-exposure and weather move the whole frame: cloud dims the sun, rain streaks cross the box (`lighting.hdr-scene-target`, `lighting.weather`).
- A fresnel dome is nearly clear face-on: measure near its silhouette.
- Grass hid a ground rune.
- The mark was not where the box was (`lighting.inv-render-matrix-at-draw`, `lighting.gotcha-ground-mark-lift`).

**What to do:** take both samples a few frames apart under the same light, force the weather (`RAYLIBGAME_WEATHER_FORCE=0`), pair the luminance check with a draw counter, and look at the capture.
