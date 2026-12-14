# Playtest checklist - 2026-11-22 evening (build 9e013cfb)

Backup of the previous exe: game.exe.5d0137f3-backup.

## Your findings from this afternoon (please confirm fixed)
- [ ] Ring asteroid: fly out to the large ring asteroid; no crash (#1560)
- [ ] Held items lit by lamps/torches at night and in caves, not black (#1588)
- [ ] Sword/greatsword/knife: the edge leads the swing (#1587)
- [ ] Cave creatures only spawn under rock; they give up the chase at the cave mouth; the Lost Miner may come out near cave mouths at night only (#1592, #1227)
- [ ] Combat: parry window easier (x2, GUESS); sideways dodge while locked on circles the target; heavy hits stagger (no freeze/flee, 1.5 s immunity); lock-on holds while strafing; the Lost Miner holds its facing during wind-up (#1218, #1216, #1227)
- [ ] Weapons never dig or place terrain (#1573)
- [ ] Tunnel Lurker drops with a rattle when you walk under it (#1224)
- [ ] Volcanoes (/locate volcano): ash cone, no snow, glowing lava crust, walkable but burns (#1591)
- [ ] Telescope at 8x/64x: no big FPS drop (#1579)
- [ ] Shore holes: no jagged teeth along the waterline (#1590 partial: shards at the exact waterline and a sheet in dry pits are known)
- [ ] Creative: invulnerable (#1561); double-tap Space toggles fly (#1562)
- [ ] Chat history kept in singleplayer, scrollable (#1563)
- [ ] No terrain preview/text while aiming at a creature or part (#1564)
- [ ] Multi-cell parts (chest, kiln) sit flush on every face (#1574)
- [ ] RMB with an empty hand or a lone tool never places ground; tool + ground in the off hand still does (#1577)
- [ ] E on a campfire lights it / puts it out (#1103); ladders face their climbing side to you (#1578)
- [ ] Placed dirt no longer whitens the ground next to it (#1157); quest tier popup stays on screen (#1558)

## New things to try
- [ ] Settings > Anti-aliasing: Off / FXAA / MSAA 2x / 4x (default 4x). FXAA is about +20% FPS at 1440p (#1617).
- [ ] Settings > Terrain detail: "High (lighter)" (+4-7% FPS vs High; name is a GUESS) (#1618)
- [ ] Frame cap at 144: a steady 144 FPS (was 139) (#1609)
- [ ] New ores: /locate ore:<kind>; vein shapes; smelting recipes + tooltips; byproducts and alloys (#1559, #1616, #1619)
- [ ] Memory: lower RAM/VRAM after the streaming fix (#1603)

## Performance (optional)
Launch with: $env:RAYLIBGAME_PROFILE=1; .\game.exe   then quit from the menu; the profile lands in saves\logs\.
