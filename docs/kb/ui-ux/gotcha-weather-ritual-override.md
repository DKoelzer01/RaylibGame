---
id: ui-ux.gotcha-weather-ritual-override
title: "Weather_At leaves out the weather a ritual called"
kind: gotcha
area: ui-ux
topics: [weather, magic]
sources: ["src/space/weather.cpp:Weather_ApplyRitual", "src/space/magic.cpp:Magic_EnvAt", "src/space/survival.cpp", "#1259"]
paths: [src/space/weather.h, src/space/weather.cpp, src/space/survival.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 714cae09 coordinator-19
status: draft
---
`Weather_At(world, dir, time)` returns the natural weather. A ritual's called weather is applied on top by `Weather_ApplyRitual(WeatherState&)`, which `Weather_Update` and `Magic_EnvAt` call.

**Do:** a new consumer of current weather at a position calls `Weather_At` and then `Weather_ApplyRitual`.

**Open in the code:** the temperature step in src/space/survival.cpp calls `Weather_At` without it for a player who is not the local one, so by reading the code a called rain or snow does not chill them (not run).
