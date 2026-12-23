---
id: ui-ux.subsystem-soundscape
title: Soundscape - how the biome ambience beds are picked and mixed
kind: subsystem
area: ui-ux
topics: [audio, ambience, biomes]
sources: [src/space/soundscape.cpp:Gather, src/space/soundscape.cpp:Ambience_Targets, src/space/soundscape.cpp:Ambience_Parse, resources/data/ambience.txt, "#1241", "#1987"]
paths: [src/space/soundscape.cpp, src/space/soundscape.h, resources/data/ambience.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 714cae09 coordinator-19
status: draft
---
Ambient sound is `src/space/soundscape.*` with `resources/data/ambience.txt`. `src/space/ambience.*` is weather particles, not sound. Audio v2 only (`ui-ux.audio`).

1. **Gather** (soundscape.cpp) reads the listener's surroundings. Every 0.5 s it samples `PlanetField::biomeAt` at the listener and at 6 points 80 m around (the listener counts double, sum / 8) into `biomeWeight`, so neighbouring beds blend near a border. It also sets the biome variant under the listener (`variantAt`, -1 off a planet).
2. **Ambience_Targets** (pure) turns that into bed volumes: biome weight x bed volume x a gain that falls underground, high up, in thin air, underwater and in snow; day and night beds split by sun elevation (`Smooth(-8, 4)` degrees). Rain, leaves and wind layers follow the weather.
3. **Update** moves each bed's volume toward its target over about 1.5 s, so changes crossfade without extra code.

**Variant beds (#1987):** a line in ambience.txt whose key contains a dot ("forest.old_growth day night volume") replaces that biome type's bed while the listener stands in the variant. The key must be a variant in `resources/data/biomes.txt`; an unknown one is a parse error. Procedural bed names are in `AudioSynth_BedRecipe` (src/engine/audiosynth.cpp).

Tests are in the unit-test block of soundscape.cpp.
