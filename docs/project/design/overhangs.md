# Overhangs and arches

State: Designed (features.md, 2026-12-08). Area: terrain.
Flag: `RAYLIBGAME_OVERHANGS=0` planned until the first step is playtested; `RAYLIBGAME_FINS=0` planned for fins.
Tracking: #999 (overhangs and arches study), #1231 (overhang field O), #1232 (face-aligned term), #1233 (lighting under
overhangs), #1234 (fins, spires, arches), #1235 (coasts), #1236 (placed bridges and landmark arches), #1237 (retire the
3D band); #2528 (placed alcoves, in surface-model.md).

Sources (condensed here on 2026-12-08; the originals stay where they are):
- Overhangs and Arches Study: https://claude.ai/artifact/8nKfS1yZy41f2i2HXsqthH
- #999 (overhangs and arches study) issue body and comments, including the 2026-11-29 placed-overhang amendment
- #1231-#1237 titles and states; #899, #908 (lighting under roofs) states
- docs/notes/decisions.md, "Earlier rulings behind #2516"; #2516 comments (for the amendment)

## What it is
Buildable natural overhangs (rock shelters, alcoves), fins, arches up to ~100 m, sea notches, stacks and sea arches,
made by a Minecraft-style noise field: a per-column control field decides where (geology, steepness, biome, rarity,
the "Cliffs and canyons" slider) and a face-aligned 3D noise decides the shape. The term may only move a rock face,
never split it, so it cannot leave floating crumbs, shells or lids. It replaces the old isotropic 3D band (#268, #546)
and the removed cliff lips (#357, #543). Since 2026-11-29, placed alcoves from the surface model may exist beside it.

## Design

### Principles
- A control field decides where; a noise decides the shape (as Minecraft's factor and jaggedness scale its 3D noise).
- One rock surface with solid rock behind it: the term pushes a face out or in, never opens a second surface.
- Column data on the CPU (any cost), per-sample math on both CPU and GPU (small, bit-exact).
- Rare and worth finding. No map markers.

### Overhang field O (per height-grid node, CPU only, cached in `GridNodeCache`)
O in 0..1 is the product of:
- Geology: a resistant layer within ~40 m of the surface with a soft layer under it gives 1 (hard roof, soft back
  wall); uniform hard rock 0.4 (sea cliffs, tafoni); soft only 0; canyon fault lines (`canyonFault` > 0.3) 0.2. Read
  from `strataColumn` / `Strata_RockAt`. `hardShare` already scales with the slider, so slider 0 gives no overhangs.
- Steepness: smoothstep(0.6, 1.2, |grad|) of the elevation after `cliffFace`, or the ridge value on fins. Flat ground
  and valley floors get 0 (no pits on plains).
- Biome (guess): badlands, mesas, desert 1.0; alpine, tundra, taiga 0.6; temperate forest, savanna 0.4; meadow, jungle,
  swamp 0. Hard-rock coasts 1.0 in the waterline band.
- Rarity patches: regional noise with 3-5 km features (guess), thresholded so ~15% of steep hard land is in a patch at
  slider 1.0 (guess); about double the area at 2.0, amplitude up to x1.3. Outside patches O = 0 exactly.
- Water: 0 within a river channel and its banks, except the sea notch band. (The surface model reverses this for
  placed alcoves only; see Decisions.)
- Target density (guess, tuned with `--find-overhang`): at slider 1.0, about one shelter (recess >= 10 m wide and
  >= 3 m deep with a roof) per 3-5 km^2 of cliff country, none on gentle land.

### Shape: face-aligned noise with a strata bias
- Near the surface (band -20 m < depth < +40 m, guess), with node values interpolated as today:
  - n = the column's horizontal downhill face normal (two components in the block's tangent frame);
  - q = p - n (p . n), the sample projected onto the face plane;
  - s(p) = amp * O * clamp(N(q) + B(h), -1, 1), a lateral offset in metres.
- N(q): 2-octave simplex, vertical wavelength ~12 m, along-face 80-160 m (guess): wide, low shelves and alcoves.
- B(h), strata bias: +0.5 inside the nearest resistant layer [hb, ht] (the roof protrudes), -0.6 in the soft rock
  under it down to hb - recessHeight (the alcove recedes), 0 elsewhere, 1.5 m smooth edges (guess). The roof layer is
  the nearest resistant layer at least 3 m thick (guess). hb and ht come from the CPU per node.
- amp: 8 m ordinary (recesses up to ~8 m deep, roofs out up to ~4 m), up to 20 m on fins.
- Density term: v += G * k * clamp(N(q) + B(h), -1, 1) with k = amp * O * slope per node (G = `DENSITY_GRADIENT`). On a
  face whose density falls by G * slope per metre along n this moves the face by exactly s along n.
- Why it stays clean: N and B do not vary along n, so along any line into the face density is the height map plus a
  constant and crosses zero once; |s| <= amp * O bounds added and removed rock; k carries the slope, so the term
  vanishes on flat ground. Where node normals disagree by more than ~45 degrees (spur noses, fin ends) amp is lowered
  (guess); `--test-overhang-solid` counts any crumbs.

### Fins, spires and arches (jaggedness)
- A ridge term on the height, CPU only (into the node elevation like `cliffFace`, so GPU parity is free).
- Where: local ridges across ~60 m (higher than points ~30 m to either side, guess), inside an O patch, in badlands,
  desert or alpine, at least ~20 m above the nearest drainage.
- What: a ridged noise along the ridge lowers its flanks, narrowing a 50-100 m bake ridge into a 15-40 m fin (spires on
  alpine peaks). It only lowers, by at most ~30 m (guess).
- Arches: on a fin both faces get the overhang term with k from the flank steepness; where the soft band's recesses
  meet (deeper than half the fin), a window opens under the resistant layer. Span up to ~100 m (N's along-face
  wavelength), height the soft band (10-40 m, guess), lintel the resistant layer. Shallower recesses give an alcove on
  each side. Arches are rarer than shelters.

### Coasts
- Sea notch: on hard-rock cliff coasts B gets a recess band at sea level +-2 m (guess); sea caves where N deepens it.
- Sea stacks and stumps: a 2.5D term on hard-rock headlands raises cellular columns 8-25 m across, up to cliff height,
  on the shallow shelf (CPU only, into the elevation). The notch undercuts them.
- Sea arches: a headland fin whose waterline notch meets from both sides.

### Placed shapes (optional)
Natural bridges over canyons or rivers and landmark arches of 100-300 m (#1008) cannot come from the bounded term; they
would be placed slabs on the cave-segment channel. Decided only after the fin arches are seen in a playtest.

### Fit with the rest
- The bake stays 2.5D and unchanged (no cache bump). Order in `densityNear`: height map (with `cliffFace`, ridge,
  stacks), overhang term, crag noise, `rockFeature` (max), `caveDistance` (min), floating islands (max). Caves may
  breach shelter walls.
- Plants, loose stones and the spawn finder probe density once where k > 0, so nothing hangs in a recess.
- Node channel: 5 floats per node (k, normal x2, hb, ht) in the 4 spare floats plus the band's f; overhangs and the old
  band are exclusive (`RAYLIBGAME_3D=1` turns overhangs off). Blocks whose nodes all have k = 0 skip the term.
- Cost (guess): +3-6% near-pass density time in overhang country, ~0 elsewhere.
- LOD: amp fades with footprint like `cliffFace` (full to 16 m, gone by 32 m) for shelters, to 64 m for fins and arches
  (amp > 12 m), with the same fade on both sides.
- Look: undersides are the strata rock (sandstone, limestone, basalt), never grass; dirt or sand floor with sparse dry
  grass at the mouth; the back wall darkens through the openness probe; stacks get a wet dark waterline band. Needs the
  lighting fixes under roofs (#899, #908) first.
- Gameplay: buildable like any ground, roofs block rain and lower sky light, diggable with no collapse, nothing extra
  to send in multiplayer (the field comes from seed and generation settings), no save changes.

## Decisions
- 2026-11-19 (#999): buildable overhangs wanted; the earlier cliffs and overhangs were "well below my standards"; study
  Minecraft first. Method: a Minecraft-style noise field (factor and jaggedness), not placed geological features; rare,
  scaled by "Cliffs and canyons"; arches bigger (ordinary up to ~100 m); retire the old 3D band after; no collapse when
  undermined; no map markers for natural features, landmarks included; floating islands stay for now.
- 2026-11-20 (all shape recommendations accepted): the strata bias B(h) stays (still a field, no sites); amp 8 m
  ordinary and 20 m on fins, tuned from captures within the crumb check; fins may reshape badland and alpine ridges at
  runtime, at least 20 m above drainage; slider 0 means no overhangs, arches or stacks (the New World tooltip says so);
  plants probe density where k > 0; biome weights as proposed; natural bridges and landmark arches wait until the fin
  arches have been seen in a playtest.
- 2026-11-29 (amendment, #2516 and #999 comments): "For the cliff and overhang research, both should exist if needed.
  Go with the plan we just made for now, and if overhangs still aren't generating as I would like, we can place them as
  features later." Both noise-driven and placed overhangs may exist: the surface model places alcoves at falls, cliff
  bands, river bends and sea notches (#2528), and the face-aligned term (#1232) stays, fed by the surface model's
  cliff-band field (#2527) instead of the noise-driven O of #1231. The no-overhangs-at-rivers rule is reversed for
  placed alcoves only. decisions.md still lists this answer as unrecorded; this is the amendment features.md asks to
  record.

## Build status and steps
Planned behind `RAYLIBGAME_OVERHANGS=0` until step 1 is playtested. None of the steps has shipped.
1. Overhang field O, k, normal and strata band per node (CPU only), `--shot-overhang-field` debug view and
   `--find-overhang`; tune rarity per biome and slider on two seeds: #1231 open. The surface model plans to replace its
   noise-driven O with the cliff-band field (#2527).
2. Face-aligned term in `densityNear` and `terrain.glsl`; tests `--test-terrain-gpu` exact, new `--test-overhang-solid`
   (no unjoined solid pieces or roofs under 2 m beyond a few voxels), `--test-dig-shape`, `--test-ledge`,
   `--test-planet-walk`, a `--shot-overhang` capture and a quiet frame-time check: #1232 open (step 8 of #2516).
3. Lighting under overhangs with captures, `RAYLIBGAME_SKY_PROBES=0/1`: #1233 open; its prerequisites #899 and #908 are
   closed.
4. Fins and arches, `RAYLIBGAME_FINS=0`, `--find-arch`, `--shot-arch`: #1234 open.
5. Coasts: notches, stacks, sea arches, `--shot-sea-stack`: #1235 open. The surface model's step 7 lists #1235's
   separate sea-notch mechanism as retired by placed alcoves.
6. Optional placed natural bridges and landmark arches: #1236 open, decided after the step 4 playtest.
7. Retire the 3D band (`terrain3D`, `terrain3DColumn`, `RAYLIBGAME_3D`, its node slots) after the user's OK on 2-5:
   #1237 open.
Sizes (guess): step 1 S, step 2 M, steps 3-5 S-M each, step 6 M.

## Open questions
- Natural bridges and landmark arches over 100 m (#1236): decided after the fin-arch playtest (study decision 14).
- Whether the join payload carries the world generation settings the field needs (the study marks it a guess to check).
- How #1231's O and #1235's notches fit with the surface model's cliff-band field and placed alcoves: the 2026-11-29
  ruling says "both", and the issues have not been rewritten to match.

## Not reached
Nothing; all listed sources were read.
