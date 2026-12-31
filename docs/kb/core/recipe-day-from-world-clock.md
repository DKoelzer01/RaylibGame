---
id: core.recipe-day-from-world-clock
title: "Day number and time of day from WorldTime(): the Potion_Day pattern"
kind: recipe
area: core
topics: [time, worlds]
sources: ["src/space/potions.cpp:Potion_Day", "src/engine/world.h:WorldTime", "src/engine/world.cpp:BodyDaySeconds"]
paths: [src/space/potions.cpp, src/engine/world.h, src/engine/world.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-factcheck-5495
status: draft
---
Day length is the nearest body's spin: `spin = max(|spin.x|,|spin.y|,|spin.z|)` degrees per second of `player.nearest`; `dayLength = spin > 1e-6 ? 360 / spin : 1200` seconds;
`day = floor(WorldTime() / dayLength)` (`Potion_DayOn`, src/space/potions.cpp; `Potion_Day()` is it for `player.nearest`). Time of day: `within = WorldTime()/dayLength - day` (0..1), `hour = floor(within*24)`,
`minute = floor(within*1440) - hour*60`. Use the same formula for any readout so it agrees with Potion_Day.

`BodyDaySeconds(world)` (src/engine/world.h) is the shared helper for the nearest body's rotation period; it returns 0
with no body or no spin, so the caller picks the fallback (burdensymptoms.cpp uses 3600 s, `Potion_DayOn` computes inline
with 1200 s). `BodyHourSeconds` is that / 24.
