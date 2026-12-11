# Interface, map and accessibility

State: row in features.md ("Interface, map and accessibility (#810, #1017)", Shipped; checked 2026-12-11). The game window slices (#821-#828) and accessibility parts 1-2 (#1432,
#1433) are closed; the map zoom levels (#1725) and POI pointers (#1692) are designed with no build found.
Area: ui-ux. Flag: none found. Tracking: #810 (UI overhaul), #1017 (accessibility), #1725 (map zoom levels),
#1692 (POI pointers).

Sources (condensed here on 2026-12-08; the originals stay where they are):
- Planetoid Interface Plan (#810): https://claude.ai/artifact/4hK2iK7rsVtQm5acYraoNy (sections 1-8; decisions in
  section 8)
- #810 comments (user direction and answers, 2026-11-18); #821-#828 states and merged PRs
- #1017 with its two comments (2026-11-21); #1432, #1433, #1434, #1244, #1464
- #1725 with its design comment and ruling (2026-11-23)
- #1692 with its design comment, ruling (2026-11-23) and research notes (2026-11-26, 2026-11-27)
- Knowledge card ui-ux.ui-accessibility (code-verified, 2026-12-04)

## What it is

Ringbound's interface: one full-window screen with large tabs across the top (Inventory, Crafting, Quests, Skills,
Team), a separate full-screen map, a Database pop-up and a HUD. Accessibility work adds a colour-vision setting,
second cues wherever colour carries meaning, motion and flashing settings, sound subtitles and, later, controllers.
The map is to zoom out from the local area to the whole planet, the star system and the local galaxy, and players
get in-game pointers to dungeons and other sites.

## Design

Game window (#810, as approved)
- Tabs: Inventory, Crafting, Quests, Skills, Team. Each switches the whole window. Tabs by click or direct key; no
  tab stepping.
- Keys: Tab or E opens the inventory; C crafting, M map, K skills. Every key is rebindable in Settings.
- Inventory: the 45-cell grid and the hotbar, a turning player preview, suit and module slots and an off-hand slot.
  The old Suit tab is gone. Chests and machines open beside your items on the Inventory tab.
- Off hand: shield and torch now; lantern and a block stack later; tools and consumables (bucket, food, oxygen
  canister) for quick use.
- Creative is a game mode set by `/gamemode` (ops only in multiplayer, #345); a Catalog tab shows only in creative.
- Crafting: categories, search, "can make", craft 1, 5 or all, a queue and "used by".
- Quests: list and tree in one tab; pin up to 3 to the HUD; team progress shown.
- Database: a pop-up opened by Alt-clicking any item, straight at that item's page, then browsable (like
  Factoriopedia).
- HUD: compass, minimap, vitals, hotbar, pickup feed and toasts stay; up to 3 pinned quests; the off-hand slot left
  of the hotbar; a team strip in multiplayer; key hints that fade after the first hours and return on F1; an
  interface size setting (1080p is 100%) inside a safe area.
- Multiplayer: moving items stays server-checked (#331), so screens behave the same offline and online.

Accessibility (#1017; card ui-ux.ui-accessibility)
- Colour vision setting: Normal, Red-green, Blue-yellow. Meaningful colours come from one Okabe-Ito palette
  (`src/space/uipalette.h`: good, bad, warn, info).
- Rule: UI code never hard-codes red or green for good or bad, and colour is never the only cue (a build ghost that
  cannot be placed is crossed, not only red).
- World colours: look-alike ores, crops and fluids get a pattern or shape difference; ores have a pattern per kind
  (#1464). A full-screen daltonize filter stays a maybe-later option.
- Motion and comfort settings: reduce motion, speed vignette, camera smoothing, hand bob, show hands, FOV, reduce
  flashing (#1162, lightning as a soft glow), fire flicker, hold to cast (#2923, off by default), double-tap dodge,
  interface scale.
- Sound subtitles (#1244): off, important or all; on for important sounds by default. The card says they work with
  v2 audio only.
- Controllers wait for Steam Input (#1434): move, look, jump, use, a radial hotbar and menus, with bindings beside the
  keyboard ones.

Map zoom levels (#1725)
- One map with four levels and smooth wheel zoom: Local (flat, hillshaded, 50 m to 5 km, fog of war), Planet (a
  rotatable globe of the whole body with its full silhouette always drawn), System (once discovered: the star,
  planets and moons on log-scaled orbits) and Galaxy (much later, locked until Plan 13 gives it data).
- Between 5 and 15 km the flat image wraps onto the sphere, so there is no hard switch.
- Unexplored ground is a dark sphere showing the silhouette and day and night. Ground seen through the telescope or
  from high ground is "sketched" (biome colour, no relief).
- A body is discovered through the telescope or from orbit; the moon and ring count from the start. The system is
  discovered with the first other body.
- Markers at every level, each kind filterable: home or bed, claims, waypoints, POI pointers, team players, your own
  position, vehicles or a landed ship.
- Team maps are shared in multiplayer; the host keeps the team set and sends tile deltas.
- The full map still needs a Map item, and the system level needs a star chart.
- Needs from Plan 13 (#1262): a list of bodies with orbit data, radius, icon type, a stable id and a landable flag;
  a seeded list of nearby stars for the galaxy level.

POI pointers (#1692)
- Treasure maps as loot in camp, ruin and dungeon chests. Using one reveals tiles around an unfound site and marks a
  search circle about 150 m across that shrinks as you close in. Dungeon loot holds the map to the next dungeon.
- Rumours: notes in ruins, camps and on graves give a bearing and rough distance to a real unfound site and add a
  faint waypoint. The text is filled in from the site's kind and landmarks named from biomes and heights.
- Quest hints: an Explorer quest line with a `find <site kind>` task, rewarding maps and a compass upgrade.
- Seen from afar: a dungeon's entrance ruin gets a landmark above the trees (a broken tower, a smoke plume at dusk).
- A late-game "survey map" (blank map plus compass) points at the nearest unfound site of a chosen kind, after the
  ladder's cartography tier.
- `/locate` and `/tp` stay as commands, available in survival.
- Build order: maps and rumours first, quests next, landmarks last.

## Decisions

- 2026-11-18 (#810): plan approved with changes. The map stays its own window on M (the plan's mockups had it as a
  tab); the Database is an Alt-click pop-up (it was a tab); Tab or E opens the window and there is no Q/E tab
  stepping (the plan had Q/E stepping); every key is rebindable; the off hand also takes tools and consumables; tab
  order Inventory, Crafting, Quests, Skills, Team.
- 2026-11-21 (#1017): order colour vision (#1432), then world colours (#1433), then controllers. Controllers wait for
  Steam Input; no raylib gamepad layer now (this replaced the proposal of raylib gamepads first).
- 2026-11-22 (#1464): ores get a pattern per kind as well as a colour.
- 2026-11-23 (#1725): all 6 questions accepted as recommended: a rotatable globe; unexplored ground as a dark sphere
  with silhouette and day and night; telescope sketching; bodies discovered by telescope or orbit; team maps shared;
  the Map item still required, plus a star chart for the system level.
- 2026-11-23 (#1692): all 5 questions accepted as recommended: all four pointers (maps and rumours first); a search
  circle about 150 m across; chains from dungeon loot; the survey map after the cartography tier; `/locate` left in
  survival.

## Build status and steps

| Step | State |
|---|---|
| #821 window and tabs, rebindable keys, interface size | Closed; PR #835 merged |
| #822 inventory screen, preview, suit, modules, off hand | Closed; PR #838 merged |
| #823 creative as a game mode, Catalog | Closed; PR #843 merged |
| #824 Crafting tab | Closed; PR #846 merged |
| #825 Quests tab, pins | Closed; PR #848 merged |
| #826 Database pop-up | Closed; PR #850 merged |
| #827 HUD pass | Closed; PR #852 merged |
| #828 Team and Skills tabs, graves on the map | Closed; PRs #1379, #1383, #1385 merged |
| #1432 colour vision setting and palette | Closed; code-verified by the card |
| #1433 world colours, #1464 ore patterns | Closed |
| #1244 sound subtitles | Closed |
| #1434 controllers via Steam Input | Open, parked until a Steam build |
| #1725 map zoom levels | Open; no PR found that names it; build unknown |
| #1692 POI pointers | Open; no PR found that names it; build unknown |

#810 itself is still open although all eight slices are closed (unknown why; guess: left as the umbrella).

## Open questions

- What the Map item or star chart costs and where it comes from (not stated).
- When the galaxy level unlocks: a late "deep sky survey" step was proposed, waiting on Plan 13 data.
- A map fragment item (`map_fragment`) already exists and reveals a cave site (#1692 comment, 2026-11-27); how it
  fits with treasure maps is not settled.
- Controller support depends on the Steam build, which has no date here.

## Not reached

- Research digests r-b45f2d0d (UI) and r-bb17d926 (onboarding), on the share: not read from here
  (\\DEWEYSERVER\files\claude-media\research\).
