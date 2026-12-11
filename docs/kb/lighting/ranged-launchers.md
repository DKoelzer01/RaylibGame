---
id: lighting.ranged-launchers
title: Ranged launchers are rows of ranged_weapons.txt (rangedweapons.h)
kind: subsystem
area: lighting
topics: [ranged, data, creatures]
sources: [src/space/rangedweapons.cpp:Launcher_ForItem, resources/data/ranged_weapons.txt, "#3291"]
paths: [src/space/rangedweapons.cpp, src/space/rangedweapons.h, src/space/ranged.cpp, resources/data/ranged_weapons.txt, resources/data/creatures.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
`ranged_weapons.txt` is the launcher table: key=value rows (id, class, tier, item, ammo = carried items in priority order or `self`, kind = projectiles.txt id, dry, draw, drawmin, speed = min..full, rate, stamina, damage scale, zoom, aimrmb, noammo; parsed but unused: heat, power, mag, reload, spread, parry, block, noise, tell, turret mount). Loader: `Launcher_Parse`, `Launchers`, `Launcher_Find`, `Launcher_ForItem`, `Launcher_Speed`, `Launcher_DamageShare`; an unknown key or bad value is a load error (row skipped, stderr). `ranged.cpp:ShotFor` looks the held item up with `Launcher_ForItem`; no item-name chains remain (viewmodel.cpp and avatar.cpp still name weapon_bow/sling/throwing_stone for poses). Creature shots: `creatures.txt` `ranged=<launcher id>` fills the throw fields from the row; `class=turret` also sets ranged; the old keys (throw=, dart=, ranged=1) still parse and override. Creature launcher rows: sentinel_dart, scav_stone. `projectiles.txt` stays the ammo table. Which copy fires and how its added element reaches the hit: `lighting.projectiles`. A new .cpp written by code_worker must not be asked for CRLF (it wrote the literal characters backslash-r).
