---
id: ui-ux.subsystem-recipe-page-popup
title: "The recipe page pop-up: anchored beside the clicked grid cell, follows the scroll"
kind: subsystem
area: ui-ux
topics: [ui, crafting, recipes]
sources: [src/space/gameui.cpp, "#921"]
paths: [src/space/gameui.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 4ecf5285 kb-uiux-triage-3893f
status: draft
---
**What it is:** DrawCrafting in src/space/gameui.cpp opens a recipe's page as an ImGui pop-up ("##recipepage") anchored beside the clicked grid cell, so the page reads next to the recipe instead of at a fixed corner.

**Open:** a cell click (an InvisibleButton "recipe" in the "recipes" child grid) sets selectedRecipe and recipePageOpen and records the cell rect in the file-scope recipeAnchorMin/recipeAnchorMax. While the page is open those anchors are refreshed every frame from the cell, so the pop-up follows the grid as it scrolls. GameUI_SelectRecipe(index) opens the page without recording an anchor. GameUI_ClosePopout closes the pop-up before the window on Esc.

**Placement:** the width is estimated as GetFontSize() times 24 characters with an 8px margin: right of the cell, flipping to the cell's left when it would not fit inside the crafting column; y is clamped into the display.

**Tests:** unit tests in the same file drive clicks through a file-local HeadlessImGui context (a 1280x720 display with the mouse injected per frame) and record draw positions in the file-local recipeTest struct (firstCell/firstRecipe, pageMin/pageMax, craft1). In creative mode (terrainTool.creative) crafting costs nothing and canMake accepts every recipe.
