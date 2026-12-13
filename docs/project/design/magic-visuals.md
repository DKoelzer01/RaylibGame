# Magic visuals and translucency

State: Building (features.md, 2026-12-08). Area: lighting.
Flag: magic visuals ride RAYLIBGAME_MAGIC (on by default since #3792, 2026-12-11; =0 turns them off); translucency is on by default, RAYLIBGAME_TRANSLUCENT=0 draws translucent
materials opaque (A/B switch). Tracking: #2769 (graphics for the magic system, tracking), #2581 (full translucency render
path), #2771 (world taint tells), #2772 (ley lines and mana flow), #2774 (magical creature rendering), #2776 (wards and
runes).

Sources (condensed here on 2026-12-08; the originals stay where they are):
- Translucency Render Plan (web page): https://claude.ai/artifact/DPtC2GnBuFZCo9GmJiNKwY
- #2769 (magic graphics tracking), #2581 (translucency), #2771, #2772, #2774, #2776 issue bodies; #2581's 2026-11-30
  plan comment; merged PRs found by gh search
- #2578 (spell grammar) ruling comments, rounds 1 and 6 (2026-11-30)
- docs/notes/decisions.md, "Translucent ground"

## What it is
Two linked pieces of rendering work owned by Lighting and Graphics. First, a general translucency path: one sorted
queue that draws glass parts, a translucent terrain material (the mana field that spells conjure), glTF Blend models and
build ghosts. Second, the visuals the magic system needs: spell looks per mana kind, ley lines and mana flow, world
taint, magical creatures, wards and runes, and mana-field polish. Dewey's rule is that every magic effect has a visual
tell. The spell editor's look is in spells.md.

## Design
Translucent queue (source: Translucency Render Plan)
- One queue, drawn far to near each frame after the opaque scene, the water and the art models' opaque flush;
  premultiplied blending, no depth write, alpha = coverage. Particles and additive glow move to a new `onDraw3DLate`
  after it. Depth stays opaque-only, so SSAO, contact shadows and the next frame's Hi-Z cull never see a translucent
  surface.
- Pass order: opaque (trees, terrain arena, parts, grass) -> resolve (opaque copy for water reflections) -> water ->
  onDraw3D (animals, machines, effects) -> art flush (Opaque, Mask) -> translucent queue -> onDraw3DLate -> end
  (SSAO, contact shadows, bloom, tonemap).
- Each item draws twice, back faces then front faces (correct for convex fields, panes and blocks).
- SSAO: the scene alpha is cleared before the flush, translucents add coverage, the composite uses
  `ao = mix(ao, 1, alpha)` (about 0.05 ms). Fog and lighting use the parts shader's uniforms and `shadow.glsl`.
  Emission above 1 survives in RGBA16F and blooms.
- Rejected: weighted blended OIT (about 83 MB more at 1080p 4x MSAA, two outputs in every shader, wrong for
  near-opaque glass, assumes a finite far plane); dither as the main path (4 levels at 4x MSAA). Dither stays only for
  optional field shadows. The queue API leaves room for OIT later.

Translucent terrain (the mana field)
- A new terrain id `ManaField`, appended before `Count`, from the delta channel only; the generator never returns it,
  so GPU/CPU density parity is untouched (a unit test asserts it).
- Lattice classes: O (opaque solid), T (solid painted with a translucent id), A (air). Chunks without T pay nothing.
  The opaque mesher counts T as air (AO, sky probes and grass too); `materialAtOpaque` stops the field's colour
  bleeding onto ground beside it. A second per-chunk mesh holds the field/air shell (marching cubes on "T or not");
  faces between field and solid ground are dropped, so nothing z-fights.
- Near LODs only (stride up to 2 m), no skirts; farther out a per-material far mode: hide (fields fade out by about
  150 m) or opaque (later, spell ice).
- Collision, fluids and digging are unchanged: fields are ordinary density, they hold weight and dam water.
- The field only fills air: the ground under and beside it keeps its shape and material (ruling below).
- One field material, tinted by mana kind; the tint and fade come from the replicated field-job list (a render buffer
  of up to 64 boxes), because the voxel material byte has no room. Fields last 10 s by default.

Parts, models, ghosts
- One data table, `resources/data/render_materials.txt`, keyed `part:glass`, `terrain:mana_field`,
  `art:model/material`; columns opacity, tint, emission, fresnel, shadow mode, far mode.
- Plot sections get a second mesh; glass no longer hides the face behind it, glass casts no shadow, and stained glass
  no longer counts as solid in the light grid. glTF Blend materials (drawn as Mask before) go into the queue. Build
  and blueprint ghosts become queue items, later real part meshes with a ghost material.

Budget (estimates; a perf scenario enforces them)
| Case | RTX 5070, 1080p, 4x MSAA | GL 4.3 low end |
|---|---|---|
| Nothing translucent on screen | 0.00 ms | 0.00 ms |
| Typical: glass house, 3 fields, a few Blend models | <= 0.3 ms | <= 1.2 ms |
| Worst: 3 field layers and a glass wall | <= 1.0 ms | <= 4 ms |
| CPU sort, up to 300 items | <= 0.05 ms | <= 0.15 ms |
| Meshing a chunk with a field | +25% on those chunks only | same |
Tests: `perf/translucency` (a glass wall and 12 overlapping fields on a fixed path) and `visual/translucency` (a glass
hut by a pond, fields against air, ground and water, one Blend model, one ghost, the camera ending inside a field),
compared against RAYLIBGAME_TRANSLUCENT=0.

Magic graphics (source: #2769 and its sub-issues; each ships with a visual scenario and a capture)
1. Spell looks per mana kind (#2770, Art's side #2782): particles, lights, trails and impacts from data
   (`resources/data/spellfx.txt`). In-world spells use the element's mana.txt colour (fire e8642c, water 3f8fd8, earth
   9a7b4f...), never the editor's class colours. A bolt is a stretched octahedron core with a ribbon trail; an impact a
   ring decal and 6-10 square sparks; a burst a 20-face shell that grows and fades; 4 shared 32 px sprites (spark,
   puff, ring, rune); during wind-up a ring of the step's ink glyphs at the focus tip (Spell UI Look page).
2. World taint tells (#2771): a taint channel the terrain and foliage shaders read (tint, scarring), a screen-space
   shimmer near strong taint, plant wilt, a cleansing effect; temperature tells for Fire and Frost.
3. Ley lines and mana flow (#2772): a faint ground glow (stronger at night, seen through magic sight), animated flows
   along mana links between machines, fill level on batteries and storage, an extractor drawing from the line.
4. Machine visual states for the art pipeline: working, idle, blocked and powered emissive and animation hooks a .glb
   machine plugs into (with #2454, #2558).
5. Magical creatures (#2774): emissive masks, an aura or rim glow, translucent bodies through the queue, dissolve on
   death and spawn, shield bubbles; works with skinned .glb (#2454).
6. Mana field polish (#2775): expiry fade, per-kind tints, a clean rim at the ground.
7. Wards and runes (#2776): rune decals on terrain and parts that pulse when triggered, paired sending stones linked by
   a faint thread, translucent ward domes that ripple when hit.
Proposed order (#2769): 6 and 1 first, then 4 (unblocks Art), 5, 3, 2, 7.

## Decisions
- 2026-11-30 (#2578, ruling round 1): one mana-field material, tinted by element family; translucency is a full general
  render path for terrain, building parts and models, not only the spell material; temporary terrain lasts 10 s by
  default, extended by a duration modifier.
- 2026-11-30 (#2578, round 6, quoted in #2771): automation's strain and burden go into the world as taint; it shows as
  mana-field distortion, creature and plant effects, terrain scarring, burden to anyone standing there (cleansable) and
  temporary effects by magic type (Fire and Ice change temperature); only Void and Rot taint is permanent; every effect
  has a visual tell.
- 2026-11-30 (#2578, round 4, quoted in #2776): runes are 8 per caster, unlimited on a ley line or in a shrine.
- 2026-11-30 (decisions.md, "Translucent ground", #2581): a mana field does not blend with the real terrain it meets; it
  only fills air, and the ground under and beside it keeps its shape and material (the first version raised the ground
  a few cm and bared it to dirt).
- Plan question 1 (glass casts no shadows) was taken as recommended by the Lighting session and marked GUESS on #2479;
  it is not a recorded ruling of Dewey's.

## Build status and steps
Translucency (nine PRs planned; gh api, 2026-12-08):
| PR | Work | State |
|---|---|---|
| 1 | Queue and glass parts, render_materials.txt, section split, opaque-only shadows | merged (#2697) |
| 2 | Coverage mask in the composite; onDraw3DLate; particles and ghosts moved | merged (#2699, #2702, #2721) |
| 3 | Terrain id and mesher split; protocol bump | merged (#2747) |
| 4 | Terrain translucent draw and the field shader | merged (#2765) |
| 5 | Light: fields don't block light; one glow per field | unknown |
| 6 | Art Blend materials into the queue | unknown |
| 7 | Ghost blueprints as translucent part meshes | unknown |
| 8 | Optional dithered partial shadows for fields | unknown |
| 9 | Tint by kind and fade from the replicated field-job list | partly: field jobs timed and replicated (#2795), game-time dissolve (#2845); per-kind tint unknown |
#2581 stays open, labelled "fixed in open PR".

Magic graphics (#2769 sub-issues, all open as issues):
- 1 spell looks (#2770): data-driven ground marks and particle budget (#2821), bolt trails, core, blot and burst shell
  (#2836), sprite atlas particles (#2850), wind-up glyph ring and cast flash (#2853), Art's atlas and meshes (#2814),
  all merged.
- 2 world taint (#2771): the per-body taint field and read API merged (#2892, gameplay issue #2879); shader tells unknown.
- 3 ley lines (#2772): ground glow under ley lines and motes into siphons merged (#2874, PR 1); flows between machines
  and storage fill unknown.
- 4 machine visual states: no sub-issue number found.
- 5 creatures (#2774): Art's shade model with a translucent robe merged (#2885, #2863); the rendering hooks unknown.
- 6 mana field polish (#2775): clean rim at the ground merged (#2867); expiry fade and kind tints unknown.
- 7 wards and runes (#2776): WardFx draw API and the shrine's ward in magic sight merged (#2891).

## Open questions
Translucency Render Plan questions 2-7 (asked on the page and on #2581, 2026-11-30; each with a recommendation, no
recorded answer found; the session proceeded on the recommendations):
2. Refraction: not now (the cheap source would hide water and models behind glass).
3. Kind tint from the replicated field-job list (render buffer of up to 64 boxes).
4. Fields fade out by about 150 m; permanent translucent ground (spell ice) would draw opaque far away.
5. A field under water is hidden when seen from above in v1.
6. Skip the spell research's "dither first" step.
7. An older build loading a save with a field shows it as lava (unknown ids clamp); accept it.

## Not reached
- build/research-spell-grammar.md section 3.1.1 (cited by #2581): only in a worktree on Dewey's PC.
