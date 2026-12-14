# Playtest checklist: build 59c5517 (m84-integration), with multiplayer (GNS)

Since your last playtest (build 604ab7f). The previous exe is kept as game.exe.daad14a-backup (this morning's unplayed build); 604ab7f is game.exe.604ab7f-backup.

## Also new since 604ab7f (merged before this morning)
- Graph caves on by default with natural mouths; wet lowlands keep their roofs (#988).
- AO 2x on parts and foliage (#986); room bounce light (#989); far forest stronger and on (#1005).
- Off hand: RMB places the off hand's blocks with a tool held (#977); lantern, a steady light in either hand (#979); bucket scoops/pours where you aim (#980).
- Hotbar: no-use items are held; telescope by RMB or the off hand (#983). Tree hover names size and species (#975).
- Tier reached: banner, fanfare, sparkles (#226). Bug reports: resending outbox, a notice that stays, a count on the pause menu (#974).
- Multiplayer skills: the server counts XP and checks perk spends (#985, #990, #992); protocol 33.
- Water currents show real flow (#981).

## Caves (#1022, #1052, #1058, #1037, #1055)
- **New walls** (#1056): big ~9 m rock forms with hard-edged creases, solid behind (your pick between W3 and W4). RAYLIBGAME_CAVE_WALLS=0 = this morning's look.
- **Karst river caves** (#1052): in karst country, dolines become sinks: a shaft 10-30 m down, then a river passage following the drainage, side mazes, and a resurgence where it meets a valley side.
- **Chambers** (#1061): wide, low, domed rooms with a flat floor, breakdown boulders and a few columns, at deep passage junctions (2%, 10% in karst), 15-45 m across. Look and feel inside one?
- Joined clients see the same caves as the host (#1057).

## Water (#1049)
- Dams spill properly over the crest (the old under-spill is mostly gone; the pool stands about 0.4 m over a crest).
- Slowly filling dug channels settle ("sleep") instead of running forever.
- The old noise caverns are gone in graph mode.

## Multiplayer (#1044, #1046, #1048)
- The server applies joined players' perks: wider and faster strokes accepted; ore, stone, gem, log, fibre, crop and seed yields.
- Team XP share: teammates within 64 m get 10% of the XP.
- A loading joiner gets 120 s before the server drops it.
- Joining a 60x time-scale host no longer kills you on arrival.

## Gameplay
- **Dusk stalkers fear any light** (#1051): campfires, torches, lamp blocks, burning fire machines, a carried torch or lantern. The headlamp does NOT count (your call: OK?).
- **Campfire fuels** (#1050): coal, coke and fibre burn too (fibre 5 s is a guess).

## Not in this build
- Lava tubes (#1063): in testing; next build.

## Known
- A cold shader cache (first run after a driver update) can freeze the first loading frame for a few seconds (#1047, fix planned).
