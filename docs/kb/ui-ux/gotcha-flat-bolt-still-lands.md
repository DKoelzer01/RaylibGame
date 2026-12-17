---
id: ui-ux.gotcha-flat-bolt-still-lands
title: A flat bolt still lands when the aim descends, because flat zeroes gravity only
kind: gotcha
area: ui-ux
topics: [spells, projectiles, scenarios]
sources: ["src/space/spellcarriers.cpp:SpellCarriers_Spawn", "src/space/projectiles.cpp:Projectiles_Step", "src/space/spellcompile.cpp:ExpandCarrier", "src/space/spellrun.cpp", "resources/data/projectiles.txt"]
paths: [src/space/spellcarriers.cpp, src/space/projectiles.cpp, src/space/spellcompile.cpp, src/space/spellrun.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-uiux-cards-3893zn
status: draft
---
`flat` on a carrier sets `gravityScale` to 0 in `SpellCarriers_Spawn` (src/space/spellcarriers.cpp); it does not level the
direction - the velocity stays the normalised aim direction times the speed, so a downward aim keeps descending. In
`Projectiles_Step` (src/space/projectiles.cpp) the terrain test is `body->densityAt(b) >= ISO_LEVEL` at the sub-step's end
point, with no radius. A Terrain or Part hit is hard - it bounces only when the listener returns Bounce and `bounces > 0`,
else the shot is erased and `SpellCarriers_MapEvent` reports `CarrierEnd::Solid`. A bolt's own end is the interpreter's
`lifeTicks` (src/space/spellcompile.cpp), an `Event::Timeout` at tick + lifeTicks (src/space/spellrun.cpp); the
projectiles.txt `life` column is a backstop, checked as `gClock - p.born > spec.life`.
