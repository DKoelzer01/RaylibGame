# Audio #1987: biome-variant ambience - what exists, and the starter lines

## 1. What PR #4741 shipped (on staging)
- ambience.txt gained a line kind: `variant-key day night volume`. The key is any BiomeVariants key (a `variant <key>` line of resources/data/biomes.txt). src/space/soundscape.cpp `Ambience_Parse` resolves it with `BiomeVariants().find`; an unknown key is a parse error ("unknown variant '<key>'"); the volume is clamped to 0.0..2.0.
- Table: `AmbienceTable::VariantBed { int variant; int type; std::string day, night; float volume; }` and the vector `AmbienceTable::variant`, one entry per variant line in file order (src/space/soundscape.h).
- Listener: `AmbienceInputs.variant` comes from `PlanetField::variantAt` in `Soundscape::Gather`; -1 off a planet.
- Mixing: in `Ambience_Targets`, a variant line matching the listener's variant replaces its biome-type bed (day/night names and volume); otherwise the type bed plays.
- Tests already in src/space/soundscape.cpp: `Soundscape.VariantLineParsesAndRejectsUnknownKey`, `Soundscape.VariantBedReplacesTypeBed`.

## 2. What is not shipped
resources/data/ambience.txt has no variant lines on staging (7c813e68): the format is implemented but unused.

## 3. Chunk 3 (open): starter variant lines
Add 3-5 lines reusing existing bed names at tweaked volumes. Proposed, the user confirmed these as starting values (2026-12-21), to be tuned by ear:
- `forest.old_growth bed_forest_day bed_forest_night 0.85` (old growth is denser than mixed forest's 0.7)
- `taiga.burnt bed_taiga bed_taiga_night 0.35` (a burnt stand is sparse)
- `desert.salt_flats bed_desert bed_desert_night 0.6`
- `jungle.cloud_forest bed_jungle_day bed_jungle_night 0.65`
- `swamp.reed_marsh bed_swamp_day bed_swamp_night 0.55`
All five keys exist in resources/data/biomes.txt; every bed name exists in AudioSynth_BedRecipe (src/engine/audiosynth.cpp).

## 4. Guard test for chunk 3
`Soundscape.ShippedVariantLinesResolve`: parse the shipped resources/data/ambience.txt text and assert every variant line resolves - key found via `BiomeVariants().find`, day/night names non-empty, volume in 0.0..2.0. How it reads the shipped file gets pinned when chunk 3 is specced.

Out of scope: UI/display names for variants (coordinator-18); music.txt.
