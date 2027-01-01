---
id: lighting.item-icons-viewmodel
title: Item icons (painted atlas) and the first-person hands
kind: subsystem
area: lighting
topics: [icons, ui, viewmodel, held-items, art]
sources: [src/space/itemicons.h, src/space/itemicons.cpp:ItemIcons_Init, src/space/itemicons.cpp:ItemIcons_Key, src/space/itemicons.cpp:PaintItem, src/space/viewmodel.h, src/space/viewmodel.cpp:Viewmodel_Draw, src/space/main.cpp, tests/scenarios/visual_held_items.cpp]
paths: [src/space/itemicons.cpp, src/space/itemicons.h, src/space/viewmodel.cpp, src/space/viewmodel.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
**Item icons (src/space/itemicons.*).** No image files: every icon is painted in code at start-up from anti-aliased shapes, into one mipmapped atlas texture.
- `ItemIcons_Init()` runs after `InitWindow` and `itemDB.load` (main.cpp). It paints one icon per item in the item table, plus one per composed class and head material keyed `<class>@<material>` (the head in the material's colour), plus `<id>#inscribed` for wand, staff and scepter.
- Size: 64 design units at 2 px per unit = 128 px a cell (`kIcon`, `kRes`, `kPx`), 16 cells a row (`kCols`). Painting runs on up to 8 threads; each writes only its own cell.
- `PaintItem` picks the painter from the item id by suffix, prefix or exact name (`_ore`, `_ingot`, `_plate`, `_dust`, `_log`, `weapon_`, machine items by `IsMachineItem` with a symbol, ...), coloured by `ItemDef::color`. An id that matches nothing falls back to a shape by kind (a cube for blocks, a lump for resources).
- Use: `ItemIcons_Key(id, data)` first (it returns the per-copy key for a composed item or an inscribed focus, else the id), then `ItemIcons_Draw(key, dst, tint)` (raylib 2D) or `ItemIcons_UV(key, uv0, uv1)` with `ItemIcons_Texture().id` (ImGui). `ItemIcons_Has`, `ItemIcons_Source`, `ItemIcons_SaveSheet(path)` (tests: all icons in one PNG).
- **A new item** gets an icon without code if its id follows a known naming pattern and its colour is set; otherwise it shows the fallback shape until `PaintItem` gets a branch. A new part material gets its `@material` icons automatically.

**The hands (src/space/viewmodel.*).** A gloved hand with the selected item, low right.
- `Viewmodel_Update(world, dt)`; `Viewmodel_Draw(world)` is called from main.cpp after `world.drawScene(...)` and before the HUD, not from a scene hook, and not with `--no-hud`, headless or no-render. So it casts no shadow and is not in `onDraw3D`; it is drawn after the scene composite, so it is not tonemapped (inferred from the call order, not checked on screen).
- Its own pass: depth cleared, clip planes 0.01-10 m, a fixed camera at the origin with 55 degrees FOV, back-face culling off. It never clips into walls.
- Hidden when `settings.showHands` is off, in fly mode, aboard the rocket, in the telescope or dead (`Viewmodel_Visible()`).
- Light is computed on the CPU, one eased number 0..1 (`Viewmodel_Light()`): baked sky at the eye, one ray toward the sun, the headlamp (at least 0.8), local lights at the eye; a held torch lights its own hand (at least 0.55).
- What is drawn per held item: an art model through `ArtDraw_DrawNow` for a focus (`item:wand|staff|scepter`, runes tinted by `FocusRunesTint`), the bow, sling and throwing stone (`item:<id>`, nocked `proj:arrow`); code-drawn boxes for torches (with an additive flame), composed weapons by `WeaponClass` (head in the head material's colour), and a coloured cube for a plain item; the tool branch was not read (unverified).
- Bob follows distance walked (about 1.5 cm up, 1 cm across per step); the camera never bobs.

**Tests.** `visual/held-items` and `visual/held-items-lamp` (the pickaxe and sword are in hand; the hand's light is finite and > 0.3 by day, and at night by the lamp), `visual/art-viewmodel`, `visual/art-held-tools`, `visual/spell-icons`, `visual/shot-icons`. All PC only. Unit: `TEST(ItemIcons, ...)` at the end of itemicons.cpp calls `PaintItem` on a `Canvas` (a float pixel buffer, no raylib) and compares pixels, e.g. a new id against an unknown id of the same colour to prove it does not fall to the fallback shape.

**Do not:** add icon image files; pass a bare id where a copy's data exists (the head material and the inscribed look are lost); draw the viewmodel through `ArtDraw_Submit` (it would land in the world pass and its shadow maps); let the eased light become NaN (it stays black for good: both inputs are guarded).
