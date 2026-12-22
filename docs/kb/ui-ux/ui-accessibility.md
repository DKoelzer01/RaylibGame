---
id: ui-ux.ui-accessibility
title: Accessibility - colour vision palette, second cues, motion and flashing settings
kind: subsystem
area: ui-ux
topics: [ui, accessibility]
sources: [src/space/uipalette.h, src/space/uipalette.cpp, src/space/menus.h:GameSettings, "#1017", "#1432", "#1162", "#2923", "decisions.md Accessibility (#1017)", src/space/gameui.cpp]
paths: [src/space/uipalette.h, src/space/uipalette.cpp, src/space/menus.h, src/space/gameui.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
**Colours with a meaning** come from one palette (`src/space/uipalette.h`): `struct UiPalette { good, bad, warn, info }`, read with `Ui()`. `enum class ColorVision { Normal, RedGreen, BlueYellow, Count }` is chosen by the setting `colorVision` (0, 1, 2; #1432) through `UiPalette_Set`; `UiPalette_Mode()`, `UiPaletteFor(mode)`, `UiPalette_Lerp`, `ColorVisionName`. The colours follow the Okabe-Ito set. Unit tests `UiPalette.GoodAndBadStayApartForTheVisionTheyAreFor`, `UiPalette.BadIsApartFromWarnToo`, `UiPalette.TheModeSwitchesTheColours`.

**Rule:** UI code never hard-codes red or green for "bad" or "good"; it uses `Ui().bad` / `Ui().good`. And colour is never the only cue: the header's rule is a second cue (shape, icon, text). Example: a build ghost that cannot be placed is crossed, not only red.

**In the game window** (`src/space/gameui.cpp`), status text goes through the file-local helpers `UiGood()`, `UiWarn()`, `UiBad()` (`ImVec4` wrappers over `Ui()`, for `ImGui::TextColored`; `ImDrawList` calls need `ImU32` and are not covered by them). Test: `GameUiPalette.StatusColoursFollowTheColourVisionMode`.

**Other accessibility settings** in `GameSettings` (`ui-ux.ui-menus-settings`): `reduceMotion`, `speedVignette`, `cameraSmoothing`, `handBob`, `showHands`, `fov` (all motion sickness), `reduceFlashing` (#1162, lightning as a soft glow), `fireFlicker`, `subtitles` (sound subtitles, v2 audio only: 0 off, 1 important, 2 all), `holdToCast` (#2923, default off), `doubleTapDodge`, `uiScale`, key rebinding (`bind` lines).

**Order decided (#1017):** colour-vision setting and cues (#1432) first, then #1433 (decisions.md calls it a simulated colour-blindness check; the closed issue is "World colours for colour vision: ores, crops, fluids get a texture or shape difference"), then controllers, which wait for Steam Input (#1434, parked until the Steam build). There is no controller support on staging.

When you add a status colour, a warning, a telegraph or a flashing effect: take the colour from `Ui()`, add a non-colour cue, and respect `reduceFlashing`/`reduceMotion` where the effect flashes or moves the camera.
