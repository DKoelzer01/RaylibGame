# Decisions and rulings (user)

The user's decisions by date and area, moved out of CLAUDE.md (#1478). Check here before changing a behaviour the user decided.

Process (user, 2026-11-29, after the usage review: $676 API-equivalent over 11-28..11-30, Opus 96%, mean context 185K)
- Routine batches go to a Sonnet subagent that orchestrates code_worker (groomed easy fixes, test chunks, data
  changes); Opus sessions design and review. The coordinator's full review of the first batch (#2347-#2354) is the quality
  check; real defects found there come back here to adjust the path.
- Session restart threshold: ~180K context for topic sessions (was ~250K), at a task boundary (`tools/coord/cycle_session.sh`); subagents hand off near 120K, coordinators restart at 250K, `--autocompact 300000` is the safety net (#3584).
- Sessions on branches older than #1911 merge origin/staging at their next task boundary (they load two CLAUDE.md copies).

Player and building (2026-11-14)
- Player collision capsule 1.7 m tall (5 spheres at most 0.23 m apart; `RAYLIBGAME_PLAYER_HEIGHT` for A/B); 2 m
  doorways and tunnels must pass.
- Parts face automatically (from the hit face and view) until the player presses R/V.
- The Help tab is a Factoriopedia-style database; its "Discovered only" choice is saved per world.
- Building (user, 2026-11-24, #1771): a part placed on bare ground starts a new plot at the exact aim point, facing the
  player's heading (or turned with the rotate key), not the body's cardinal grid. Near an existing plot, placement snaps
  to it as before.

Controls and tools
- Hotbar starts empty; an empty slot is bare hands (no "Hands" item). Ground items (dirt, sand,
  gravel, clay, regolith and raw stone: stone, granite, marble...) go into the hand and RMB places them as
  terrain; a tool in hand never places ground. Parts are built from bricks (2 of a stone -> 1 of its brick, by
  hand), planks, logs, concrete and the rest; loose ground and raw stone are not part materials (user, 2026-11-20, #1098).
- LMB breaks terrain and built parts; parts need a 0.45 s hold (also outside build mode). A part in
  front of the ground blocks the terrain tool (no digging/tilling/placing through structures).
- One swing per cooldown (`1/strokesPerSecond`, chops 0.3 s); the cooldown survives button releases,
  the hand animation lasts exactly the cooldown, and a bar under the crosshair shows it (amber when
  breaking a part).
- Digs: the carve sphere sinks half its radius along the view; the highlight is a depth-tested circle
  on the surface (the sphere's mouth), never a see-through sphere.
- Multi-cell parts placed against a face slide out until no cell is behind that face.
- Tools are held upright; hand bob = one side swing per 1.8 m walked.

Materials and progression
- Placed ground keeps its material: delta chunks carry a material channel (`DeltaChunk::m`), regions
  save as RGN4. Placing uses the filler in hand first.
- Stone tools, their repair and the tier-0 quest use stone; loose stones (tree-system variant 9) are
  picked up with LMB for 1-2 stone.
- (2026-11-28, #1474) Gems come only from natural formations (pegmatite, corundum in marble, volcanic glass and
  peridot, kimberlite pipes, vugs; geodes and crystal caves next), never at random from rock: the 1-in-3000 stroke
  drop and `gemBoost` are gone. CPU/GPU parity wherever a formation carves. New gems: diamond (kimberlite), peridot and
  obsidian (volcanic). The `gem_eye` perk is ore sense only (formations show in the suit scan), no boost to the
  processing byproduct (#2211, Progression).

World and rendering
- Lakes = whole filled basins of the river flood, level held 3 m under the land sampled around them;
  water region = basin cells + 60 m margin; a capped (4 m) bank in the outer margin. Rivers in a lake
  build no banks. Chunks find lakes by BFS distance; dry water-lattice points sit under their ground.
- Ring rocks are cut at 50 km true distance (the mid pass's 60 km far plane cut them by depth).
- Clouds: a shell 1.5 km up in atmosphere.fs, in the planet frame, drifting with the wind; cover
  never below ~0.22 so a few are always out.
- Perf: chunks draw nearest-first (early-Z), CPU copies of chunk meshes are freed after upload.
  Scene::KickGpu (glFlush) at pass boundaries: without it CPU and GPU ran serialized (+25% FPS). GPU timer = elapsed queries.
  Reverse-Z (#135, scenetarget.*): the 3D world draws into an offscreen float-depth target (window sample count, glClipControl
  0..1, infinite far, GL_GREATER) in ONE pass (no far/mid/near depth ranges or clears); RAYLIBGAME_REVZ=0 = old passes.
  Terrain arena (#144, terrainarena.*): one multi-draw-indirect per body per pass; RAYLIBGAME_ARENA=0 = per-chunk draws.
  (Old note "remaining time is present/composition" was wrong: it was CPU/GPU serialization.)
- OpenGL 4.3 is required (user, 2026-11-13, #185): raylib is built for a 4.3 core context, so without it there is no window
  (main.cpp shows an error box). There is no 3.3 renderer; RAYLIBGAME_ARENA=0 / RAYLIBGAME_REVZ=0 / RAYLIBGAME_GPU_TERRAIN=0
  are A/B and debugging switches on a 4.3 context, not fallbacks for older hardware.
- Terrain lattice 0.25 m (kVoxelSize; RAYLIBGAME_VOXEL_1M builds the old 1 m one): digs carve exactly the
  previewed sphere (--test-dig-shape IoU ~0.85, pass bar 0.83: #425). Delta chunks hold sparse 4^3 bricks; regions are RGN5.
- Shadows (2026-11-12): two cascades (near +-32 m, far +-200 m, 2048 each), bilinear PCF, normal-offset
  lookup + slope bias; trees and bushes draw into both (tree vertex shader + depth.fs). Grass casts none
  by choice (blades thinner than a near texel). *Superseded in part (noted 2026-12-08): the code has a third, wide
  terrain-only cascade (+-2 km, #138, src/engine/scene.h); trees still draw into the near and far ones.*
- Foliage (user, 2026-11-12): grass = 3 instanced meshes (tuft, 14-blade clump, 24-blade dense clump;
  variant rides in scale + 10*variant), 7 per m^2, darker lower half, drawn to 100 m; trees to 2 km,
  bushes 300 m. The user trades a few FPS for view distance (walk bench ~220 FPS). Draw distances are
  runtime values (--grass-dist, --tree-dist); the terrain canopy tint follows treeDistance.
- Grass under water (user, 2026-11-24, #1774): grass that stays under water turns to dirt. Grass, then tall grass, regrow
  after a delay once the water is gone. Trees never regrow under water.

GL features and streaming (2026-11-13, stack #287-#293)
- The driver hands out a 4.3 core context with newer features as extensions; src/engine/glcaps.* (`GL_Caps()`)
  detects them at runtime and each path falls back when missing. `RAYLIBGAME_GL_LIMIT=43` forces the 4.3 paths.
- A/B switches: RAYLIBGAME_STREAM_OLD=1 (old streaming), RAYLIBGAME_GPU_READBACK_COPY=1 (old readback),
  RAYLIBGAME_UPLOAD_STAGING=0 (direct uploads), RAYLIBGAME_TREE_CULL=0 (no GPU tree culling),
  RAYLIBGAME_INDIRECT_COUNT=1 (opt-in multi-draw-indirect-count with chunk_compact.comp: measured no gain).
- Streaming: <= 96 requests per frame, frees capped at 256/frame, nearest-first uploads, telescope keeps the
  zoom-1 selection resident. GPU readback = persistent mapped ring; uploads go through a 16 MB persistent write
  ring with per-upload fences.
- Preload ring + chunk cache (#262: #294-#296, 2026-11-13): every node the LOD would pick from a camera within
  300 m of the player along the ground (0-8 m over it; nodes touching +-12 m of the height map) is built and kept
  resident, not drawn. A new or loaded game shows "Preparing spawn" until it is built (~8 s, ~38k nodes,
  ~27 M vertices = ~2 GB VRAM on seed 42); afterwards it re-centres every 75 m in spare time only (the view's
  unused request budget, a short queue, 1 ms of uploads, one 8-block GPU batch a frame) and pauses above
  15 m/s. A ball-shaped ring reached 300 m down into caves (415k nodes, 80 M vertices) - keep it on the ground.
  Unwanted built nodes go to an LRU cache (8 M vertices / 40k nodes, ring and view not counted); the arena is
  grown once behind the spawn screen so it never regrows (GB copy) mid-walk. WorldIdle() ignores ring builds.
  The cache also evicts while the arena is over 85% full, and a ring install reserves nodes x 800 + cache + 4 M
  vertices up front (#300: a late regrow was a 30 ms frame closing the telescope).
- Terrain detail (#297): a settings choice Low/Medium/High/Ultra = LOD factor 2 / 2.5 / 3 / 4, default Medium. It
  only sharpens mid-range terrain (the planet is selected to the horizon already). Above 15 m/s against the nearest
  body (back under 10) the factor drops to 2: at 3, flying 60 m/s cost 4.5 ms GPU streaming a frame (115 FPS).
  Seed 42 at Medium: still 267 / walk 250 / fly 262 FPS. Benches: `--lod F` sets the detail, `--lod-fast F` the
  flying factor (99 = no drop); benches do not read settings.txt.
- Tree shadows: caster sets per cascade chosen by distance to the sun axis (1.26 -> 0.09 ms); main view
  culled on the GPU (tree_cull.comp + glDrawArraysIndirect).
- Fly camera follows the body whose sphere of influence it is in, rotating with it within 2 radii (#127).
- Gameplay in the same stack: boilers need fuel + water (pumps fill them), generators are demand driven;
  fall damage safe below 6 m/s (8.5 with servo legs); animals walk on the density surface with ledge
  reach/detours. Ravines are generated (voxel.cpp), not streaming holes. There is no start ship.

Water (Plan 4, user answers)
- Sea, rivers and large lakes (> ~1 km^2) are infinite; rivers can be diverted; small lakes/ponds
  are finite once disturbed. The sea can flood a channel dug inland below sea level.
  *Superseded 2026-12-08 (user): all lakes are infinite now; only ponds drain.*
- Multi-level (cave) water must work. Buckets AND pipes/pumps. All of F1-F6 before the next playtest.
- Decided (2026-11-11): F2 is a sparse 3D cell simulation, Terraria-style, 1 m voxels (fill amount
  per cell; down, then sideways; a slow levelling pass for U-bends / cave pressure), surface meshed
  with marching cubes on the fill amounts. Replaces the per-column span design.
  Lifted for deep open water only (user, 2026-12-11, #3650): an opt-in, CPU-only height-field hybrid
  (`RAYLIBGAME_FLUID_HF=1`) may step deep calm columns as integer shallow-water columns, promoted back to 3D cells on any
  edit. A census of how much of the CPU tick that water costs gates the kernel work. Design note:
  `Z:\claude-media\notes\water\3650-height-field-open-water.md`.
- Fluid cells are 0.25 m by default (user, 2026-11-17, #714); `RAYLIBGAME_FLUID_CELL=1` is the old 1 m grid (opt-in).
  A save records its cell size; sites saved at another size are dropped on load (their simulated water starts over).
- Fluid damping and the sub-unit carry are on by default (user, 2026-12-09 and 2026-12-10, #3437, #2762): `FLUID_DAMP=0` and
  `FLUID_CARRY=0` turn them off. The damping adds 12 /s (a GUESS, tuned on fluid/displaced, stream-draw and leak) of friction to column pairs that
  flow against their head difference; with the carry on, 2 /s left a closed pool ringing at +-2 cm for good. A brick whose
  columns carry a net current (>= 5 cm/s) no longer settles, even with its levels held: settling dropped the momentum.

Rulings 2026-11-19 to 2026-11-21 (user)
- Order: Plan 11 body frames (#667) is P0; the research/tech tree (#1030) follows it. Combat 5-8 (#1219-#1222) are built in
  the `ladder` branch now; the ladder lands in m84 once, after the tiered machines and the user's playtest.
  *Superseded: Plan 11 is P1 since 2026-11-27 (Rulings 2026-11-27 below); `staging` replaced m84 on 2026-11-26 (#1870)
  and the `ladder` branch was merged and retired on 2026-11-29 (#2381). Current priorities: docs/project/roadmap.md.*
- The ladder (#1271): tiers 0-7 rewritten; Progression builds the anvil (shared with combat 5); research gates hand
  recipes, machine placement AND machine recipes; machines removed by the rework are refunded into chests; tiers 8+
  follow Plan 13 (8 Orbit+Luna, 9 Belt, 10 Tempest+fusion; Space writes them). The macerator is core at tier 4; tier 4
  adds an LV assembler.
- Tiered machines (#1427, part of the ladder rework): every machine gets a variant for each tier after the one it's
  introduced in, each with its own recipe (not crafted from the previous tier's machine). A tier unlocks its recipes;
  lower-tier recipes run in higher-tier machines, overclocked x2 speed for x4 EU/t per tier step, no cap (#3676, user ruling 2026-12-11: the GregTech ratio; the shipped x3 was a #1427 leftover). Non-electric
  machines serve tiers 1-3; from LV, electric tiered successors replace them.
- Disassembly: an assembler mode, one recipe level down (direct inputs). Yield by the item's tier vs the assembler's:
  same 50%, one above 10%, two above 1%, more 0; one below 75%, two or more below 100%. Whole parts (circuits,
  components) come back as a % chance per unit; raw resources come back exactly, scaled by the yield.
- Multiblocks (#1429, later): built from many subcomponents (newer GregTech / Immersive Engineering style), not "a bigger
  cube" except where that makes sense.
- Alchemy: one generic essence fluid with the aspect tagged per container/network; spills fizzle (no world spill yet,
  #1414). No ley thread (#1249).
- Ladders (#1105): made from planks; W climbs; no stamina cost.
- Accessibility (#1017): colour-vision setting and cues (#1432) -> simulated colour blindness check (#1433) -> controllers,
  which wait for Steam Input (#1434).
- Slideshow (#1071): UI/UX builds hand-placed shots. #1170 horizon culling: closed as measured (<= 3% gain).
- Bench/scenario runs should flag frames where the camera or player is inside solid (#1442).
- Weapons (#1219): per-item instance data first (#1446: parts, quality, sockets, wear on unstackable items), then the
  weapons. **All tools are composed items too** (#1449): one item per class (tool_pickaxe...), with head/handle/binding
  materials, anvil quality, sockets and wear on the copy; mining tier from the head material. Disassembling a composed
  item gives back the **raw materials its parts were made of** (ingots, planks...), scaled by the tier yield and by the
  item's remaining durability, not the parts (user, 2026-11-22; L7c). Factory slots (#1446 step 2b): chests carry items
  with data for players;
  belts, inserters and machines refuse them, except an assembler in Disassemble mode.
- Machines with several recipes get a recipe picker ("Makes": Any or one output), saved per machine (L6c, #1459).
- Underground plan (#1465, after the ladder and Plan 11): metals at full GregTech scale (+1-2 magic metals), real-ish
  geology with vein families, ruins from two eras (a lost colony; an older native civilisation), lava as a simulated
  fluid (lava + water -> obsidian), hazards = gas pockets, heat with depth, flooding (no cave-ins). Owners split:
  ore kinds/vein families/caves/gems Lighting, structures (#1468) and hazards (#1472) UI/UX, lava/aquifers Water,
  metals Progression.
- 2026-11-22: ore patterns per kind for colour vision (#1464) as shown; dry river channels (#1438): fade detail and
  rock features inside channels, after Plan 11 F5, together with wider rivers sized to their valleys + a water-cycle
  slider (#637); the ladder merges into m84 after L7 and composed tools T1 (combat 5-8 continues on m84) *(superseded:
  staging replaced m84 2026-11-26, #1870; the ladder branch merged and retired 2026-11-29, #2381)*; stations
  become Fixed(station) frames in F5 (with a free-fall term); the asteroid ship's flight moves to frames in F8.
- Coordination (#1476): the machine slot is self-serve through tools/slot.sh with hooks; CLAUDE.md holds core rules
  only; auto-merge on "CI ok"; known runner failures listed; protocol numbers reserved in a file.

Rulings 2026-11-22 (user)
- Machine components (#1614, sub of #1271): GregTech-style layers (microcraft components -> assemblies -> machines),
  all doable by hand (1.5-2x the machine's metal) or by machine; fair cost, no grind; automation and magic favoured over
  brute force; exploration and quests give shortcuts (loot parts, permanent team-wide blueprints ~25% cheaper per
  assembly, research notes up to half a branch node / 25% of a core node). 7 shapes (plate, rod, wire, gear, screw,
  spring, cable); one alloy per tier (brass T3, solder T4, electrum + invar T5, stainless T6, tungsten steel T7);
  migration one pass per tier. **Budget is report only**: CI prints the per-machine minutes table, never fails on cost
  (structure still fails: hand recipe per step, plannable from raw, no cycles). **Yield order: magic + tech together
  best, tech alone = magic alone, hand worst** (a structure test fixes the order).
- Multiblocks (#1429): the controller projects a see-through ghost, the player places the real parts and forms it with
  a wrench or hammer (no auto-build); placed parts stay visible and animate; fixed shapes, a few (tanks, boilers,
  distillation towers, furnaces) stretchable. All 10 design recommendations accepted: tier = lowest of casings and energy
  hatch; up to 4 parallel; break-to-unform; Craft missing via the planner; no maintenance; first six: large tank, large
  bronze boiler, coke oven battery, EBF, large ore line, distillation tower.
- Conduits (#1620, sub of #1429): 1/8-cell sub-grid, straight/right-angle runs, no crossing; amps by cross-section
  (1x1 = 1 A .. 4x4 = 16 A), voltage by material tier; overload trips a breaker at the source, manual reset; no loss
  inside a plot, poles + transformers between plots; pipes carry one fluid, limited by material temperature and
  diameter; conveyors stay cells (superseded 2026-11-23 by #1735: thin belts). All 9 design recommendations accepted.
- Anvil quality (#1613, sub of #1219): quality = tier-gated materials + smithing skill + a voxel-forging minigame
  (2D 12x8 height grid); 75-130% with grades Crude / Common / Fine (>=110) / Masterwork (>=125); machines make composed
  items at a fixed 100%; re-forging at a better anvil raises quality (costs head material, resets wear). All 8 design
  recommendations accepted.
- Basic circuits stay hand-craftable at tier 4, assembler optional (#1531); the planner hand-plans them from tier 4.
- Volcanoes (#1591): new materials (Ash near the vent, an emissive Lava crust on the crater floor); the crust is
  walkable but hot (heat damage while standing on it); digging through it may later expose simulated lava.
- Cave species are leashed underground (give up the chase at the cave mouth); only the Lost Miner may wander out near
  cave mouths at night and returns underground by day (#1227).
- RMB placing ground from a stack in the off hand stays (#836), even with a tool in the main hand (#1577).
- LOD selection stays distance-based (detail setting scales it), no screen-space-error metric (#1603, #1607).

Rulings 2026-11-23 (user)
- Creature sim (#1650): all 5 accepted: 200 active within 300 m / 30 engaged; 2 ms mean / 4 ms p99 on the user's PC; the
  same budget on the host for 4 players far apart, far creatures sent at 2 Hz; far creatures (past ~60 m) may move
  less accurately; slices 2-3 (tiers + threads) before slice 5 (new AI/combat patterns).
  **Superseded in part (user, 2026-12-07, #3089):** a learned behaviour backbone (trained policies, #3075) replaces
  behaviour trees and utility AI as the creature decision layer; behaviour trees stay as the fallback. The motor layer
  (paths, telegraphs, parry windows, hit boxes) stays hand-made; the 2 ms mean / 4 ms p99 budget still holds.
  Plan answers (user, 2026-12-07, #3089 Q1-Q8; plan `Z:\claude-media\notes\research\2026-12-07-creature-mind-stack-plan.md`):
  the PPO trainer may run as Python on deweyserver or on the user's PC (hidden, low priority, with the slot, never during
  a playtest; an exception to "no Python" for this trainer only); passive animals stay scripted; dumb creatures adapt
  within a fight only, but packs learn over time to avoid areas players occupy (#3094); difficulty also changes reaction
  delay, randomness and aggression; three blind A/B sessions per learned candidate; the LLM runs on the CPU by default,
  GPU opt-in, weights ship with the game (corrected 2026-12-08 00:05, see #3104 below); a scripted picker with searched weights counts as the learned backbone (a
  neural policy replaces it only by winning an A/B); pattern fighters and bosses stay partly scripted but adapt, so they
  can't be learned once and farmed (#3095).
  In-game model stack (user, 2026-12-07 22:37, #3103 U1-U8; report
  `Z:\claude-media\notes\research\2026-12-07-in-game-model-stack-research.md`): Qwen4 writes training data wherever
  Anthropic's terms bar Claude outputs (Claude may write and judge eval sets); one shared ~2 B base with LoRA adapters at
  Q6/Q8; training may run on the user's PC at any time until the user says otherwise (slot rules still apply); all text
  input is sanitised against prompt injection (#3105); the model runs in a bespoke in-engine inference runtime modelled on
  llama.cpp and Basalt (CPU AVX2 plus GL compute), not a llama-server child process (#3104, after the #3074 measurement).
  Inference runtime (user, 2026-12-07 23:58, #3104 U1-U4; plan
  `Z:\claude-media\notes\research\2026-12-07-in-engine-inference-runtime-plan.md`): one model family; our own runtime,
  with llama.cpp used offline only and ggml's int8 loops and Unicode tables ported with MIT attribution; the GL path may
  be dropped. Shipping (user, 2026-12-08 00:05, replaces 23:58 and #3089 Q6 "weights an optional download"): everything
  we make that the game uses ships in the install (base model, all adapters, policy nets, speech models if adopted);
  only extras (source files and assets, documentation) are separate downloads. The scripted fallback stays for "off"
  and for failures.
  Voice (user, 2026-12-08 00:58, relayed by Game Feature Research; note
  `Z:\claude-media\notes\research\2026-12-08-voice-npcs-and-proximity-chat.md`): **proximity voice chat between players
  is in scope** (#3134), reversing the audio plan's (#1003) "voice chat is out of scope"; players may talk to NPCs by
  voice (#3135), and **NPCs may overhear** players' voice chat and react; player-NPC dialogue should be "quite
  responsive, akin to modern ai chat bots" (research #3136; its results may change #3104's steps). Speech-to-text and
  text-to-speech run on the #3104 runtime, not the GPL Piper engine (#3085).
  NPC dialogue responsiveness (user, 2026-12-08 01:08, #3136; research
  `Z:\claude-media\notes\research\2026-12-08-responsive-npc-dialogue-research.md`, work in #3140): a third thread for
  speech-to-text and text-to-speech is allowed if two threads give audio gaps; **push-to-talk is not aimed at one NPC**:
  every LLM NPC in earshot hears the line and decides whether to reply (meant for it, or it wants to), with turn-taking
  when several want to speak; **overhearing is on, with no icon or indicator**.
  Voice chat rulings (user, 2026-12-17, #3134): the default gate is **push-to-talk**; hearing and relay radius **50 m**;
  **mic OFF** until the player turns it on, with a visible indicator while it transmits (the player's own transmitting
  light); **incoming voice ON** in multiplayer with a mute switch; NPCs still overhear player voice with **no icon or
  indicator** for that (2026-12-08 unchanged). Planner ruling: **Opus (BSD-3)** approved as a dependency; ship its
  copyright notice, and add a line to `reference-licences.md` and the third-party notices when it is vendored.
- Creature lifecycle (#1740): cave creatures spawn only with a player underground, 24-64 m away, out of sight, in the
  dark (light grid near zero; before #1739: no torch within ~12 m and no sky); beyond ~96 m or an unloaded chunk they are
  removed and counted back into their home cave, which refills slowly (a few minutes each) up to its cap; only tamed,
  named, guardian and boss creatures persist when far. Light-shy creatures flee lit areas, light-drawn ones come.
- Point-light shadows (#1576, 2026-11-22): cube shadow maps; the held light + the 3 nearest torches/lamps/campfires, and
  **creatures and players cast shadows too** (changed from the recommendation). Anti-aliasing default **MSAA 2x** (#1617);
  the 2.75 detail level is named **Balanced** (#1618). #1739 narrows the cube shadows to the held light.
- Light grid (#1739): static lights through a 1 m RGB-coloured grid, smoothed when sampled, smooth falloff (no bands);
  range candles ~6 m, torches ~12, lamps ~20, big lights ~30 (GUESS, tune), light bends around corners losing strength.
  All extras in: crops and saplings need light (sky light counts), creatures react to light, a light-level readout at
  the aimed spot, sky light flows a short way into caves. Held/dynamic lights stay point lights.
- Terrain cost (#1610): items 3 (shadows) and 4 (far terrain shader) both done behind switches with before/after captures
  for the user to judge; **item 3 then dropped** (far cascade caching saves at most 0.3 ms even body-local; avoid the
  every-other-frame cascade that flickered, #1163). Item 2 (upload byte budget) measured: does not pay off, no PR.
- Plan 11 rendering track (#1703): shadows, particles, creature render/cull/light, wind and network interest move to
  body-local space (one per-body transform at draw time); Lighting does it, Water owns the Plan 11 core.
- Armour (#166): three-part armour and per-material resistance profiles, **cap ~95% (not 60%)**, later (space-age) tech
  stacks mitigation further; early armour must matter: ~50-60% for a full hide set or equivalent *(superseded: stays at ~42%, user, 2026-12-09,
  confirmed 2026-12-22, #3687)*. Load classes cost
  stamina only, **no speed penalty** (medium/heavy cost more). Gems as recommended (armour gems give the matching
  resistance; gem weapons split 80/20); weakness discovery after the first hit; order: armour + stats, load classes,
  gems, UI, tech modules.
- Progression walkthrough (#1694): all 3 accepted (~7 h to the first EBF; time costs measured from one 20-min recording
  of T1-T2 play; report-only). *(~7 h superseded 2026-12-10 by "Game scope: routes, pillars and length": first EBF at
  about 45-50 h.)*
- Logistics (#1695): all 5 accepted: tubes on the conduit sub-grid; storage without type limits; one logistics step per
  tier; cross-plot storage later at EV; the slowest belt sets the budget.
- **Tubes and the storage network stay separate (user, 2026-12-12, #1695):** tubes are purely the higher-tier
  replacement for belts, the Ender IO item conduit analogue: machine to machine, per-side in/out, filters, routing. The
  storage network (T5) gets its own cable, **fiber optic cable**, the AE2 cable analogue without channels: it connects
  the controller, drives, interfaces and terminals and carries no tube traffic. A tube network never becomes a storage
  network. *(Replaces design §5's "a tube network with a controller is a storage network".)*
- **What each logistics layer is for (user, 2026-12-12, #1695):** belts move items in bulk and also get vertical and
  through-wall pieces (#3997), so reach is not what tubes add. Tubes add filtering and more complicated routing. The
  storage network adds autocrafting, remote access and seamless logistics.
- Power ladder (#1696): solar at LV, ~4x fuel values per tier, pipe-fed steam turbines at MV, the loss numbers as
  proposed. **Added: fission; liquid and gas fuels in generators/turbines; physical power plants** (heat pipes -> heat
  exchangers -> boiling -> steam -> turbines through the rotation system -> electricity; several heat/steam sources =
  several automation chains); **late-game hydro** (a large-scale dam). Closed-loop condensers with an optional open loop;
  heat pipes short runs, coolant loops for distance; uranium a deep ore (~1.5 km, #1465); dams on infinite rivers capped
  by flow and head. **Fission (changed from the recommendation): meltdowns, radiation and explosions are allowed** for
  poorly managed or high-output reactors, **and safe designs that cannot melt down must exist** (~40% output). Also: 12 m
  crater cap; other players' builds safe by default (server setting); far reactors SCRAM unless steady; contamination
  always decays (debris ~1 week, corium ~1 month); river-carried contamination later; creatures avoid and take damage,
  no mutations for now. (Turbine -> shaft -> alternator was taken as accepted; the liquid-combustion generator stays the
  simple MV option.)
- Perf budgets (#1690): after the report-only week, a miss of up to ~10-20% over target only flags; more blocks the merge
  (a PR may raise a budget in the same diff with a reason).
- POI pointers (#1692) and versioned saves (#1693; saves before 13 are dropped): all accepted as recommended.
- Multiblock sharing (#1429): GTNH-style wall sharing, everything shareable (casings, frames and hatches may serve more
  than one structure; the validator must not assume one block = one structure; breaking a shared block unforms every
  structure using it). Shared energy hatch shortfall: everyone slows evenly (proportional); shared output hatch: reserve
  space at recipe start; shared input hatch: both pull from one buffer, round-robin per recipe start.
- Anvil interaction (#1613): RMB with an item in hand puts it on the anvil, RMB with an empty hand takes it off (the
  workpiece sits in the world); using the anvil needs a crafted hammer and **every stroke costs hammer durability**
  (Quick forge charges a fixed number of strokes' wear).
- Thin belts (#1620, #1735): one lane per belt; a belt is **half a cell wide, 1/8 cell tall with 1/8 open space above**
  (a 1/4-cell placement box); **players never ride them**, not even later. Deterministic client sim + checksums; old
  conveyors auto-convert. **This supersedes "conveyors stay full cells"** (#1620 ruling, 2026-11-22).
- Rotation machines (#1734): all 4 accepted: rotary pump, trip hammer, rotary sieve, mixer now; drill/elevator/fan later;
  the trip hammer does bloom -> ingot but never heads; the rotary pump follows the electric pump's draining rules; mixer
  alloy dust at equal yield.
- Shape-mode digging (#1722): aligns to a nearby plot, else a fixed body-local grid (deterministic; digging never creates
  a plot); **Alt+Scroll** cycles Free -> 1x1 -> 2x2 (larger with better tools); **first-person free look moves to the
  middle mouse button; lock-on is unbound by default** (stays rebindable; today's MMB lock-on #1216 moves).
- Tool assembly window (#1723): a pop-out beside crafting; unusable materials greyed with what is missing; forged heads
  come from the anvil (the window never forges); old per-material recipes removed; mods slot hidden until mods exist; a
  'same again' button. **No taking apart in the window**: only the disassembler, into raw materials.
- Map zoom (#1725): all 6 accepted: a rotatable globe; unexplored = dark sphere with silhouette and day/night; telescope
  'sketching'; bodies discovered by telescope or orbit; team maps shared; the Map item still required, a star chart for
  the system level.
- Static models (#1719): the user wants CC0 packs (e.g. opengameart.org) as placeholders; plan accepted ("your suggestions
  work"): .glb in assets/models/<pack>/, THIRDPARTY entry per asset.
- Sessions (CLAUDE.md, PR #1699): audio moved to UI/UX; magic split by feature.

Rulings 2026-11-24 to 2026-11-26 (user)
- Belt speed (#1735): **6/64 cell per tick** (1.875 cells/s, 7.5 items/s) accepted; check it in playtest.
- Hammer heads (#1613): a hammer head forges **one tier easier than its metal**, so a bronze or iron hammer forges the
  steel hammer's head. Chain: stone hammer -> bronze -> iron/steel.
- Plots (#1771): a part placed on bare ground starts a new plot at the aim, facing the player or a rotation, not the
  cardinal grid.
- Sky light (#1765): deferred.
- Process: the coordinator's priority picks stand without a GUESS mark; the user reassigns when they want.
- Working title: "Ringbound" (2026-11-24).
- Agents (2026-11-25): a local model does the "doing" (implementing and testing small sectioned chunks, complex
  problems included); Claude keeps all design, decomposition, review and ship decisions.
- Branches (user, 2026-11-26, #1870): a permanent `staging` branch replaces `m84-integration`. Feature PRs -> staging ->
  develop -> main, each promotion only when the user says so.
- CI (user, 2026-11-26, #1871): run fewer tests per change; the full suite before staging -> develop and always before
  develop -> main.
- Test process review (user, 2026-11-28, #2107; findings https://claude.ai/artifact/D3nWzeGHwm4UHQTpEr2AND):
  - A newer CI run cancels any run it supersedes (same workflow and branch/PR, queued or running), and scheduled runs
    that duplicate another run on the same commit go too; self-hosted and hosted (#2117). The merge bot still needs a
    passing run on the head SHA.
  - "CI ok" gates on the null-GL scenario shards once #2110 and #2116 are in (#2123).
  - Slow scenarios and the -cpu/-pose/-off twins run nightly only, plus when a PR's paths map to them (#2121).
  - deweyserver: fixed cores per CI runner, everything else (sandbox, local model) niced (#2124).
  - Each known-failure line has an owner and a 7-day expiry and drops off after 5 straight passes (#2122).
- Sessions (user, 2026-11-26): the coordinator may stop and restart topic sessions itself near 250K tokens *(superseded:
  ~180K since 2026-11-29, see Process at the top)*
  (`tools/coord/cycle_session.sh`, #1897; before it, the user cleared them by hand). A Tools and CI session owns CI and tooling
  (#1871, #1874). Local model plan: the coordinator drives the subject sessions; they design and decide, and implement
  through the local model once it runs.
- code_worker (user, 2026-11-28, #2214): opt-in by task type for all sessions (the CLAUDE.md rule). The strict trial (no
  hand edits) stays with Progression and Tools and CI until Tools and CI reports its verdicts on #2214; a strict rule for
  everyone is decided after the 35B model is in and benchmarked. A review that finds only nits applies the diff as-is.
- code_worker made strict for all sessions (user, 2026-12-01): every code edit goes through code_worker; manual edits
  only when it can't do the task (CLAUDE.md lists the cases and the PR-body note). Runs on the 64K llm-small (the 35B MoE
  was too slow on the 5060 Ti under load); limits live in the tool's help, not in CLAUDE.md.
- Session waker removed (user, 2026-12-04, #2994): topic work moves to on-demand local sessions that live only as long
  as their task (#2986, #2990), so the waker (`tools/coord/waker.ps1`) and the deweyserver watcher outbox (#2951 part 3)
  are gone. A session waiting on code_worker uses `tools/cw-wait.sh` in the background; the user's global pause
  (`build/stop-all-work`, #2966) stays.
- Research picks (user, 2026-11-26): progression state (research, blueprints, map) is team-scoped and sent to late
  joiners; world saves get a name palette (part/item names in the save instead of relying on enum order). Twelve
  research items moved to the front of the session queues.

Rulings recorded 2026-11-28 (user, via the coordinator, #2309)
- CI and runner:
  - Runner fixes approved: #2162, #2163, #2165, #2179. A scheduled run skips a commit that already has a passing run;
    the nightly run stays (#2220). The CPU-only build runner (#2144, #2207) is approved; the user runs its deweyserver
    commands, and root actions still need a per-action OK.
  - CI and test changes go into ladder at once, and new branches start from bases that have them. Tools and CI
    measures the runner for 24 h before and after (#1871).
  - At most 2 GPU jobs run at once on the runner (#2270). Sandbox and llm-bench priority stays as it is (the user's
    choice).
  - CI-speed fixes come first because slow CI holds up everything: #2119/#2132 (held sim time), #2288 (frames/ride),
    #2293 (ci_summary shows every failed step), #2294 (test_join warm bake), #2300 (stale shared erosion bake cache).
    They merge into staging on hosted "CI ok" plus a sandbox run showing nothing broke, with no runner-evidence wait,
    and into main too when the scheduled runs need them. Once they are all in, every session merges staging into its
    branches, and ladder gets them through a staging -> ladder sync.
  - Sonnet agent definitions, and Tools and CI runs on Sonnet (#2296). A merge-train trial (#2297, under #1871) and
    per-session wait metrics (#2298). Topic sessions still restart at about 250K tokens, not 120K. *(Superseded: ~180K
    since 2026-11-29.)*
- Agents and tools:
  - code_worker (#2214): the first pilots are Tools and CI (general coding) and Progression (repo-specific testing).
    Pilot sessions hand the worker specs only, and a review that finds only nits applies the diff as-is. Tool names and
    descriptions don't mention a local model (#2267: `summarize_log`).
  - Sessions must not search source by hand; they use the code lookups (#2266, enforced by the user-level hook).
  - Tools return a summary before any raw output (#2248).
- GUESS values confirmed: the drill rigs and their sound (#2155), the cache pools (#2160), the macerator (#2197), the
  cache opener EU and the 3 s hold (#2171), the scenario owners (#2166, #2190), the coke battery (#2195) and the rare
  ores list.
- Gems (#1474): mining host stone never drops gems at random; gems come only from natural formations. Diamond, peridot
  and obsidian are new items. The gem eye only senses ore; it gives no byproduct boost. Processing host stone in the
  ore loop has a rare gem byproduct (#2211, done in #2221: 0.25% chance, GUESS).
- Grass gets designed meshes (#2168, done in #2222).
- Multiblocks: the large boiler (four boilers in one structure) is #1429 PR 9 (#2260). It is a steam generator with
  a fuel hatch and a water hatch. Its animation is PR 10, and recipe fluid hatches come in a later PR.
- Water: column-pair water flow is on by default (#2291).
- Ladders (#1731): holding Space climbs, and Space+S pushes off.
- Playtests: a new build is installed only when the user asks; the client and the server must match. #998 stays P1.
- Closed as not planned: #2135, #2164.
- Process audit (#2327, user: yes to all ten questions, high priority): runner evidence per batch through the merge
  train with the bot reverting the culprit (#2297); flaky scenarios quarantined instead of known lines (#2328); a
  one-day trial of restarts at 150K; `staging` as the default branch (#2329); a scheduled task instead of the overnight
  coordinator, one-night trial (#2330); a daily staging -> ladder sync (#2331); the merge bot's code in the repository
  (#2332); one hint-only day for the lookup gate (#2333); stale `fixed in open PR` issues closed once their fix is in
  develop, and small sub-steps kept as checklist items (#2334); Sonnet by default for Progression's data and multiblock
  PRs and for known-line, docs and scenario PRs; sim-time deadlines fixed in the harness with a static check (#2335).
- Models: the coordinator moves to Sonnet once #2297 and #2328 are merged; design and architecture decisions go to an
  on-demand Fable or Opus subagent, with no standing design session.
- The 4-hourly self-hosted batch is dropped; the nightly is the only schedule (#2315). The CI-speed fixes reach the
  other branches only after #2300 (stale shared erosion bake cache) merges.
- Every issue or PR number written for the user carries a short title (#2319).

Rulings recorded 2026-11-27 (user, via the coordinator; dated where the ruling names its day, the rest are from
2026-11-26/27)
- Terrain:
  - Hillslope about 15 (#1884).
  - Terrain v2 is option B (#1964). B is the default with the guessed values: 100 m bake, dt 4, valleys 15-60 m,
    half-width 40 m plus 4x for rivers, breach <= 8 m, bake version 33. They get tuned later in a playtest (2026-11-27
    morning).
  - Bake <-> biome coupling is in scope (#1964).
  - Ponds on B come from the 50 m routing (#2039, 2026-11-27). This is the coordinator's default while the user hasn't
    picked, and is revertible.
- Biomes and foliage:
  - #1964:
    - The table is kept, with 4 rares; oceans come later.
    - Biome names show in the UI.
    - Creature models are reused.
    - Latex comes at 1/3 rate.
    - Biomes are 2-3x as many, as variants.
    - Priority P1.
  - Every biome gets its own grass and foliage tint (#2032, 2026-11-27).
  - Trees (#1995):
    - Blocky low-poly with more structure. (Replaced 2026-12-24, #6049: more realistic.)
    - Shapes per species, seeded variants and size classes.
    - Bark and bush textures. Blender is allowed.
- Underground (#1465, 2026-11-27 evening):
  - Depth bands: shallow 25-250 m, middle 250-500 m, deep 500 m to the mantle (was 150/500). The depth table (#1952)
    and anything keyed to it moves to 250 m (#1465 comment 7232413794).
  - Heat gear is confirmed, but heat starts at 250 m: the cooling vest (T3) covers 250-500 m, the thermal regulator (T5)
    500 m on. Timers confirmed: 3 min one tier short, 30 s two short, HUD warning at half a bar.
  - The frozen-region limit (`frozenMax`) and crystal-pocket start (`crystalMin`) stay at 150 m: region thresholds,
    independent of the band edges (#2070 comment 7232951132).
  - Ore drill (#2071): the pools, yields, five drill tiers, 8 m head spacing and the hard stop on depletion are
    confirmed. Names: the T3 machine is the "borehole rig" (LV version "LV borehole rig"); the contraption part is the
    "drill head", different in name, look and recipe.
  - Ruin caches (#2072 comment 7232931559): a cache opens with power, a specific part or a tool (later also a key from an
    enemy or the ruin); each cache names its opener kinds. The 3 s hold is confirmed. Power comes from a real grid,
    not the suit battery: a small cache opens from a deployed battery bank, better and deeper ones need enough power
    for a line run down into the caves (amounts: Progression's table in cache_openers.txt, 2000/20000/100000 EU at
    8/32/128 EU/t, confirmed 2026-11-28). Density is confirmed: one small
    cache in most ruin sets, a vault in larger ones, deep vaults only underground.
    *(Openers widened 2026-12-11, "Cross-route rules": one opener per route, grid power being tech's.)*
  - The flare recipe and light (#2062) and the tunnel lurker's dry-cave regions (#1740) are confirmed.
- Fluids:
  - Fluids scale by the body's g (#1942).
  - Drying (#1944): keep 1 mm per 20 s under 5 cm; pools never dry.
  - Option A pressure pass (#1898).
- Machines: the trip hammer is bloom-only; the rotary pump's 20 L/s is kept (#1734).
- Progression and multiplayer:
  - Blueprints are team plus personal; a team switch keeps the explored map (#1886).
  - The creative-fly trust rule stands (#1922).
- CI and tooling:
  - Runner tiers (#1871): affected scenarios per PR, a batched staging run, the full suite at promotion and nightly.
  - 2026-11-27 morning:
    - The one-file `selfhosted.yml` PR into main was OK'd for the coordinator to merge (#2027).
    - CI-only PRs may merge with known-flaky failures (the merge bot's gate, `.github/CI.md`).
    - The reservation check covers `kErosionBakeVersion` too (#2009).
    - The logger `_assert` fix.
- Process:
  - The coordinator may restart topic sessions (#1897).
  - The playtest build comes later (2026-11-27 morning).
  - Research budget floor $30: no new research jobs without the user.
  - Plan 11 body frames (#667) is P1, Water's main task (CLAUDE.md updated in #2091).

Deferred by the user: moon mining launch (#116), motion sickness (#117; comfort options are #168). The history of
the earlier playtest batches is in git history and the closed issues.

## Rulings 2026-11-24 (user)

- Lighting (user, 2026-11-24): sky light seeded through cave mouths (#1739 PR 3) is deferred to #1765. Rendering already
  darkens caves; crops use block light plus their own sun check.
- Combat (user, 2026-11-24, #1776): parry rework. An RMB tap parries and holding blocks. A parry succeeds when its window
  overlaps the attack's hit window. A parried projectile or melee hit does no damage, and a parried melee hit staggers.
  The parry window shows as a draining bar in a reusable status-effect widget at the left edge (#1777).
- Process (user, 2026-11-24): the coordinator sets board priorities itself, without "GUESS" marks; the user reassigns when
  they want.
- Merges (user, 2026-11-24, #1744): sessions label finished PRs `ready` (plus `runner-evidence` when the proof is a runner
  run), and the deweyserver merge bot merges them. The coordinator keeps m84 -> develop -> main and ladder -> m84.
  *(Superseded: staging -> develop -> main since 2026-11-26, #1870; no ladder branch since 2026-11-29, #2381.)*
- Pace (user, 2026-11-23): until a weekly budget reset, every session still finishes a few items a day, infrastructure first.
- Sandbox (user, 2026-11-24, #1744): slot 2 has no load gate (the load is our own runners while the user develops). Sandbox
  jobs get CPU priority over the runners.
- Runner PR runs (user, 2026-11-24, #1768, "implement all 4 now"): PR runs skip the parity check, perf budgets and pose
  twins; those run nightly or on m84.

## Art pass (branch art-pass-5, 2026-11-12, Plan 5 light items)

- Shaders take `#include "file"` (HotShader expands it, relative to the shader, and watches the file).
  `resources/shadow.glsl` = the two-cascade sun shadow lookup + headlamp for lighting/trees/grass/parts/water.
  Shadow maps use hardware compare (sampler2DShadow, linear): never sample them as sampler2D (debug
  previews call SetShadowCompare(id, false) first). Near cascade blends into the far one over 8% of its box.
- Parts receive shadows + headlamp (ctx.bindSunLighting binds slots 6-7 before plot and water draws).
- Part surface patterns: id in the part mesh's vertex-colour alpha (plots.cpp PartPatternOf), drawn in
  section-local plot metres by parts.fs (stone, brick, planks, metal, glass, tiles, marble, gems, logs,
  lamp glow, machine casing, conveyor, cable, farmland, hull).
- Item icons: src/space/itemicons.* paints every item at startup (one atlas); --shot-icons.
- Particles: src/engine/particles.* (body-local, pooled, rlgl billboards); emitters in terraintool
  (dig/place/chop/bucket), rocket.cpp Exhaust, src/space/ambience.* (rain splashes, fireflies, machine
  smoke, campfire flame); --shot-particles.
- Lighting review leftovers for the user: tonemapping (ACES), hemisphere/SH ambient + SSAO, GGX specular.
  Staggering the far cascade was rejected (planet spin makes a stale map shimmer).
- Don't run screenshot benches while another game instance runs (e.g. a background bisect): chunk
  loading slows and shots show a half-loaded world.

## Plan 5 answers (user, 2026-11-12) - all approved, order B -> C -> A -> machine models -> D
- A: procedural code-built animal models (glTF slot later); predators only chase (no kills yet);
  machine models after the animals.
- B: all 10 biomes (jungle, savanna, desert dunes, badlands/mesas, temperate forest, meadow, swamp,
  taiga, tundra, alpine); regional size (2-5 km, several near spawn); save-breaking is fine.
- C: dramatic terrain tied to biomes, with a good variety of flat building spots as well as
  interesting ones; floating islands rare; ravines and cave mouths in the same pass.
- D: some PBR; stylized look - higher resolution than Minecraft but fairly unrealistic.
  Replaced for terrain and foliage on 2026-12-24 (#6049): more realistic.

## Generic fluids (user, 2026-11-12) - on m25-biomes / PR #30
- One fluid model, not per-fluid copies: kinds come from resources/data/fluids.txt (water = 0, crude_oil;
  room for 8, e.g. lava later: colour, opacity, glow, viscosity, min spread, bucket item). The kind rides in
  cell flag bits 5-7; kinds never mix (a fluid enters only empty cells or its own kind). Meshes per kind,
  drawn by water.fs (fluidColor.a > 0 = a non-water kind). Saves: fill + 256 x kind; sources on a "springs" line.
- Sources (Fluid::AddSource): a rate (m^3/s) and a head; fill the column's surface up to the head, then rest
  (equilibrium, bricks sleep) or overflow into a stream. Slow sources add in drops of >= 8/255 (thinner
  specks soak away: kEvaporate). Place them on the real ground (probe density from ~8 m up: the mesh can
  stand metres above the height map).
- Natural sources (ambience.cpp kSourceTypes): oil seeps in warm biomes (carved basin, head under the rim:
  pools) and water springs in wet hill biomes (head 1.2 m over the ground: streams). --test-oil, --test-spring.
- Follow-up ideas from the user: express rivers/lakes (and later magma) as sources too; springs show as
  thin films on steep scree (consider a carved channel or a lower film limit for springs).

## Water: ground added into wet cells (user, 2026-12-09 16:45 CST, #3394)
- Verbatim: "Displaced into neighboring cells". Water that ground (a terrain edit or a part) takes the room of is pushed into
  neighbouring open cells, not destroyed. Order (up the column, then the side columns by distance, across existing brick
  borders), reach (64 cells up, 3 columns sideways) and the skipped receivers (sources, sinks, another fluid) are the
  implementer's guesses (`PlaceOwed`, fluid.cpp); water that fits nowhere in reach is counted as the ledger's `displaced`.
  Only edits that ADD ground displace (terrain placing, parts): lava cooling to rock (`CrustLava`) still consumes its lava.
- Verbatim (18:45 CST): "All fluids displace". Ground placed into lava (or any other fluid kind) displaces it the same way as
  water; kinds still never mix (a cell holding another fluid is skipped).

## Water: how thin and how far a film is drawn (user, 2026-12-09 21:05 CST, #3420; causes note `Z:\claude-media\notes\water\2026-12-09-film-artefacts-causes-3420.md`)
- How thin: a film is drawn from about 1 cm, PER CELL, not per brick ("Go with suggested"). One rule for awake and sleeping bricks
  (`WaterField::FilmMinFill()`, 10 fill units at the 0.25 m cell); thinner water is not drawn in either state. The per-brick
  `moving` split of the film lift and of the skin cull is gone; a drawn film is still lifted ~5 cm over its ground share (the
  fluid's bed is stepped) until the film is draped on the terrain (a later task).
- How far: films show to about 150 m, fading ("Go with suggested"). Not done yet (needs the film on the terrain at every level).
- Resting water under 15 cm SHOWS. Verbatim: "yes it should show (likely causing the jagged edges as suddenly the thin water meshing
  with the terrain is invisible)". The 15 cm `kSkin` cull of sleeping bricks (#360) is gone: one 2 cm skin for all simulated water.
- Threshold lowered (user, 2026-12-09 23:15 CST): from 1 cm to about 0.5 cm ("0.5 cm"). `FilmMinFill()` is now 5 fill units at the 0.25 m cell
  (`lround(1.275 / CellSize)`). Drawing only: the simulated cells are unchanged.

## Water: thin water keeps a visibility floor (user, 2026-12-10 06:15 CST, #3446)
- Opacity and tint follow the thickness behind each pixel, but thin water must still SHOW (the first version faded opacity to 0 with
  thickness: a poured puddle was nearly invisible and a 40 cm bowl read as dry). Ruling: keep the soft edge (opacity fades to nothing
  only in the last ~1 cm of thickness), every wet pixel keeps a floor of opacity (0.6, which darkens the ground under it as wet), a floor
  of sky reflection (12%, from a still surface seen from above at 2%) and the full sun glint; the opacity ramp is 1.2 cm long instead of
  ~20 cm, so 40 cm is clearly water. Drawing only (`resources/water.fs`: `kEdgeFade`, `kWetAlpha`, `kWetFresnel`, all GUESS values).
  Scenario `water/film-alpha` now asserts the film changes the picture by at least 8/255 and a third of the pool's change.

## Water: a GPU-built surface for near simulated water (user, 2026-12-10 01:28 CST, #3449; design `Z:\claude-media\notes\water\2026-12-10-gpu-water-surface-design-3449.md`)
The design's hybrid was approved with the recommended answers to its open questions. Six phases, each one PR with its test
and an env switch (#3450 to #3455).
- Hybrid surface: where a brick column is simple (one supported run with open air above) a height surface built on the GPU
  draws it; falling water, undersides, roofed water, two layers in one brick, far levels of detail and generated water stay
  on the marched mesh. The model stays "a sparse 3D cell simulation, not a column height field": this is drawing only.
- Range: near only, where level-0 chunks are (about 40-56 m, GUESS; from the live level-of-detail factor).
- One tick (25 ms) of latency from blending between the last two ticks is accepted; no extrapolation.
- The #366 rise ease is dropped for height-surface columns (the blend replaces it); the slow drain stays for shallow columns
  only (under about 6 cm). To be judged on the phase 3 capture.
- Default on after phase 4 and a playtest; phases 1-3 are opt-in (`RAYLIBGAME_WATER_HF=1`).
- Tile capacity: 1024 tiles growing to 4096 (GUESS); over capacity a brick falls back to the marched mesh, nothing disappears.
- Films are drawn at their true thickness on the terrain in phase 5 (the ~5 cm lift of the 2026-12-09 film ruling then goes for
  those columns).
- The miplands corner rule (`reczkok/miplands`, MIT) is ported with its copyright and permission notice in the shader header
  and a line in the third-party notices.
- A new test rule: "GPU and C++ column records are equal". The per-column record the GPU packs (`fluid_flowpack.comp`) and its
  C++ twin (`FluidKernel::ColumnRecord`) are integer-only and must return the same word for the same cells (scenario
  `fluid/column-records`). It is a drawing rule: a mismatch is cosmetic, not a parity failure of the simulation.

## The `ladder` branch is retired (user, 2026-11-29, #2381)

- `ladder` was merged into `staging` (#2381, merge commit c47746bd) and deleted. All work branches from and targets `staging`; there is no staging -> ladder sync (#2331 closed as superseded). Merge bot bases on deweyserver still need the user's OK to change.

## Perf review rulings (user, 2026-11-29, #2412)

- This PC is the perf authority: a perf check in every playtest build AND a nightly quiet run on the staging tip (Windows scheduled task OK, the PC left on, #2435). Profiler on by default in playtest builds (#2437).
- Load-time targets (GUESS, adjust after the first nightly numbers): new world <= 45 s cold, <= 12 s with a known seed; load a save <= 12 s; MP rejoin <= 15 s; no frame over 50 ms in play outside a loading screen; no loading screen ended by its timeout. No laptop min-spec set yet.
- Owners: Tools and CI owns perf tooling and the nightly; topic sessions own their rows; the coordinator owns the morning line and the issues.
- Runner perf budgets (#1690) stay report-only; the runner gates exact work counters, not ms. No quiet window on deweyserver (Frigate keeps running).
- One content-addressed generation cache for all worlds, capped at the newest 10 (A4).
- Issues: #2433 (phase line and stamp), #2434 (second start must load), #2435 (PC perf check and nightly), #2436 (soak scenarios and readiness load end), #2437 (profiler and main-thread budgets).

## Art overhaul and content workflow (user, 2026-11-29, #2450)

- Style: keep the current low-poly look; the rough parts are the animations and the missing textures. A style-test slice (3-4 models, #2452) comes before the full pass; the user picks a direction from it, then #1996 (Blender refinement pass) becomes the full pass and moves from Lighting and Graphics to Art.
- Art files: Git LFS in this repo, provided models stay small and simple; Blender sources may live on deweyserver if needed. Model set and size budgets in the issues are GUESSes for the user to confirm.
- Code models stay as the fallback: a data file maps an object to an optional `.glb`; a missing file draws the current code model. Swaps happen one model at a time. Small PRs into staging, no long-lived art branch.
- Ownership: the new **Art** session owns the art pass and asset pipeline (#2451-#2454, #2456); **Tools and CI** owns the engine editor (#2455, a separate `editor.exe`; `game.exe`, its tests and timing are unaffected) and the engine/game boundary check and audit (#2457); Art and Deweyserver Infrastructure collaborate. Lighting and Graphics keeps the renderer side of #1719 (static .glb pipeline).
- A local art model on deweyserver may generate interim assets (#2456: study only, nothing installed without the user's OK); human-made art replaces them later.
- Style-test slice (#2452, user 2026-11-29): the woolback, the avatar, the anvil (chosen over the furnace) and the pickaxe. The roughness ranking of the inventory (#2451, `docs/art/inventory.md`) is accepted as presented.
- Asset storage (#2453, user 2026-11-29): `.blend` sources live on the deweyserver share (`Z:\art-sources\<pack>\`); only exported `.glb` models are in the repo (Git LFS); static check 12 refuses `.blend` files.
- Not decided: splitting the engine into its own repo (the #2457 audit is the input).

## Process audit 2 rulings (user, 2026-11-29, #2459)

- Tier 1 first, as one batch, top priority, built by Tools and CI: #2466 (T1a: sessions take their own next item: a queue per area and a turn-end hook), #2467 (T1b: no waiting on the user for revertible choices; blocked-prompt alert; health check after a restart), #2468 (T1c: runner waits: dispatch arms a waiter, GitHub green means 0 NEW).
- A session with a recommendation for a revertible choice takes it without waiting for the user; each such choice goes on one list the user reviews. Irreversible or outward-facing actions, and anything already ruled in this file, stay held.
- After tier 1 lands: a 7-day process freeze. No rule, hook, skill or CI-tooling change except one batch a day, drawn in order from #2469 (tier 2 and 3 checklist).
- Each area needs two or more Ready issues with a clear owner (T1a's hook reads that queue).

## Surface terrain: one cohesive model (user, 2026-11-29, #2516)

- Plan and research track approved: "Yes, the research track and surface terrain plan can go ahead as planned." Decisions 1-11 of the review taken as recommended (`build/surface-model-review.md`, comment on #2516).
- Bake the river graph and the feature list (falls, pools, alcoves, shelters); a separate Stage B/C bake version; swamps flattened in the bake input. The water level is decided once, and the ground near water is built from it.
- Waterfalls (step 2, #641) go first. Fall kinds follow the rock. Small streams get their own valley.
- Placed alcoves at water (the approval comment lists "reverse the no-overhangs-at-rivers rule for placed alcoves only") are NOT recorded as a ruling yet: they conflict with the 2026-11-19 overhang ruling below (noise field, not placed features). Terrain asked the user; record the answer here.
  *Answered (user, 2026-11-29, #2516 comment 7265001173; recorded 2026-12-08):* "For the cliff and overhang research,
  both should exist if needed. Go with the plan we just made for now, and if overhangs still aren't generating as I would
  like, we can place them as features later." So noise-driven overhangs (#1232, fed by the cliff band #2527) and placed
  alcoves at falls, cliff bands, river bends and sea notches (#2528) both exist; the no-overhangs-at-rivers rule is
  reversed for placed alcoves only. This amends the 2026-11-19 #999 ruling below.
- Research track: R1 (#2530) after step 4; R2/R3 (#2531, #2532) on the user's go after steps 7 and 6.
- Still gated: step 9 (#2529, deleting option A) is irreversible: ask again after a step-5 playtest. Boulders in fall aprons wait for Water to confirm. Steps 2 (Fall poolRadius/poolDepth) and 5 (claimPond, lake ids) touch Water's side.
- Ponds as one rule (step 5b, #2526; Terrain, Fable advisor's plan D1-D8, 2026-12-07; GUESS values on #2479): a pond's shore is 16 radii fitted once from the bake's ground (derived from the bake bytes, not stored: no bake bump); the level is the bake's, bounded by the lowest bake ground on the ring at the shore cap + 1.0 m; no runtime re-fit; "bowl depth" is no longer a reject (lake, lake-bank and river overlap rules stay). Inside the shore the detail is cleared, with a bowl under the level; outside, a bank 0.3 m over it fades to the ground over 12 m: the pond bank is the second place water raises ground (after the river freeboard). `RAYLIBGAME_STILL_WATER=0` runs the old rule. Lakes and plunge pools (5c) are not done.
- Owner: Terrain. Sub-issues #2522-#2532, #641, #1232.

## Earlier rulings behind #2516 (recorded 2026-11-29 from Terrain's sources)

- Overhangs and arches (user, 2026-11-19, #999, comment 7031735227, study decisions 1-14 in comment 7032181113): buildable overhangs wanted; earlier cliffs and overhangs were "well below the user's standards". Overhangs come from a **Minecraft-style noise field, not placed geological features**; rare, scaled by the Cliffs-and-canyons slider; arches bigger (up to ~100 m); retire the old 3D band afterwards; no collapse when undermined; no map markers for natural features; floating islands stay for now. *Amended 2026-11-29: placed alcoves may exist beside the noise field (see the placed-alcove answer above, #2516).*
- Lakes (bake-native, #547; supersedes the "Lakes = whole filled basins ... held 3 m under the land ... capped (4 m) bank" lines above): a lake is a filled basin of the flood deeper than `lakeDepth`; its level is the basin's highest filled height; no held-under rule, no bank (`src/engine/rivers.cpp:643`, `:951`).

- Below a fall the rock decides (user, 2026-11-29, #641, comment 7266080630): a plunge pool at the base, then banks that vary along the river (a cliff where a hard bed crops out, talus or a gentle bank in soft rock), with no fixed cross-section; width and wall angle change along the river. The even 1 m/m slopes of #2441's gorge head past each fall's lip read as a man-made V. Sets #2516 step 2 (#641) and ties it to step 6 (#2527, cliff-band field).

## Translucent ground (user, 2026-11-30, #2581)
- A mana field (translucent terrain) does not blend with the real terrain it meets: it only fills air, and the ground under and beside it keeps its shape and material. (The first version raised the ground a few cm and bared it to dirt, "the dirt looked like it came up to meet the sphere".)

## Spell casting input (user, 2026-11-30, #2596)

- Right click casts while a focus is held; a chest, machine or other interactable under the cursor still opens instead of casting (spec build/spec-spell-phase1.md 6.3; scenario magic/spell-cast checks it).

## Spell grammar phases 2-7 (user, 2026-11-30, #2578; plan build/plan-spell-phases-2-7.md, questions U1-U16)

- U1 phases 2-7 use the research roadmap's revision 3 numbers; 8 parity, 9 earthworks, 10 automation follow. U2 heals on other players in phase 2, damage once #1222 (Combat 8) is merged, under the friendly-fire setting. U3 owners as planned (UI/UX and Adventure builds 2-7; Lighting and Graphics the projectile core, fold mask, material table, creature impulse; Water the fluid adapter; Progression essence items; Art the looks). U4 phase 4 runs beside 2-3.
- U5 a scroll is **consumed** when inscribed from (not kept). U6 libraries 32 personal / 64 team, any member edits the team spellbook. U7 phase 5 splits into 5a (lights, runes, blink; save version bump) and 5b (terrain). U8 `conjure` ships as an opaque emissive placeholder behind RAYLIBGAME_MAGIC.
- U9 `dig` gives the full yield **and Mining XP**. U10 `beam` in phase 3 if #1222 is merged by then. U11 hold-to-cast toggle in phase 4, off by default. U12 kind-fed casting picks ley, then jar, then pool. U13 pool by focus tier 100 / 150 / 220 mana.
- U14 the flight pack already exists (#163, `flight_pack` in suit_modules.txt: H hovers on suit power): the hover spell reuses its physics, nothing waits on a design. The armour enchant is the part that waits. U15 refunded mana **takes back its strain** too (reverses the phase 1 spec's default, question 2): a refund of a big step gives back 0.5 strain per unit refunded. U16 design passes: inverse-kind interactions first (blocks 7c), world taint with phase 10, armour enchant last.

## Spell grammar phase 2 questions (user, 2026-11-30, #2578)
The user took all seven recommendations of build/spec-spell-phase2.md section 10:
1. With pvp on, spells hurt other teams only, never inside the target's own claim (not teammates).
2. A heal reaches any player it meets, an enemy included (`targets player`; aim is the player's job).
3. A burst (4 m radius) passes through walls in phase 2; line of sight comes with phase 3's `area`.
4. A direct burst centres on the caster (a nova); the ranged explosion is Bolt -> on hit -> Burst.
5. A bolt arcs slightly (gravity 0.3), so phase 3's `flat` matters.
6. `touch` finds players, so Touch -> Heal on a friend is legal.
7. `poison` is Rot and adds 2 burden a cast like any Rot effect.

## Magic pass 2 answers (user, 2026-12-01, #1001 comment; recorded here 2026-12-08)

docs/plans/magic-pass-2.md section 8, Q1-Q9: **all as recommended.**
- Q1 one feed: jars pour into essence tanks; machines take essence by pipe only (1 jar = 8 measures).
- Q2 pipe feed from the #1614 cascade. Q3 the altar is a #1429 multiblock, a core and 4 pedestals, no instability in v1.
- Q4 purification first; weather calling after the first rituals playtest (one call per team per in-game day, rain or clear).
- Q5 first slice P7, P1, P4, U1, U4, U3; `RAYLIBGAME_MAGIC` goes on by default only after the user playtests it.
- Q6 three plain focus items in v1. Q7 hold P15 until #1695's tubes are designed; runes are the short hop (the plot or
  64 m, 1 Aether measure a stack). Q8 electric magic machines follow the #1427 variant rule; mana-driven ones have one
  form. Q9 the owner split as proposed.
- *Superseded 2026-12-11 by "Magic as a full route": Q5, magic goes on by default now; Q7, sending runes wait until
  the tubes are built, not only designed.*
- The values marked GUESS in that plan (8 measures a jar, 4 pedestals, one call a day, 64 m, 1 measure a stack) stand as
  defaults until changed. (Step 6 of that plan, spells, was replaced by the spell grammar #2578.)

## Knowledge-card review rulings (user, 2026-12-04, #2986)
Questions the area sessions raised while reviewing their knowledge cards; the user took each recommendation unless noted.
- **Issue references:** a PR that completes an issue says `Completes #N`, never a closing keyword (staging is the default
  branch, so "Fixes #N" closed issues at the staging merge). The merge bot labels `Completes #N` issues `fixed in open PR`.
- **Tooling ownership:** Tools and CI maintains the user-level hook copies (`~/.claude/hooks/rg-*.ps1`) with the repository's.
- **Card upkeep:** each area session keeps its own cards current; the Coordinator keeps `core` and runs `kb_stale` after merges.
- **Water:** every lake is an infinite source and only ponds drain: an accepted reading of the Plan 4 ruling. Multiplayer
  fluids (#333), when built, are server-authoritative on the CPU kernel; clients draw the bricks the server streams.
- **Art:** the Blender build scripts stay on the share (`Z:\art-sources`) only, not in the repository (the user declined
  the recommendation). The size budgets (256 KB a .glb, 512 px textures, 64 joints) are confirmed, no longer GUESS. The
  y-axis rotation machines (millstone, steam lab, steam assembler) get a side shaft port.
- **Lighting and Graphics:** #2822 is closed. The old paths behind `RAYLIBGAME_COMBAT1/2/3/4/7=0` and
  `RAYLIBGAME_CREATURES=0` are deleted once combat is playtest-confirmed in develop.
- **Terrain:** the nightly runner list runs the river and surface scenarios on seed 2554 as well as 42.
- **UI/UX and Adventure:** spell scenario failures (`magic/spell-*`, `magic/focus-inscribe`, `magic/tome-join`) route to
  UI/UX, and the `spell*` files get `scenario_map.txt` lines; magic crafting scenarios stay with Progression. #2917's box
  select and zoom are still wanted there (its `fixed in open PR` label was removed).
- **Delegates:** the code_worker budget of a delegate identity is 20 jobs a day, 4 waiting (docs/delegates/allowlist.md).
  *Superseded 2026-12-05: no daily limit, at most 4 waiting (user, docs/delegates/allowlist.md).*
- **Stop guard:** off for now (`RAYLIBGAME_STOP_GUARD=0` in the user's settings env), until the user turns it back on.

## AI playtesters (user, 2026-12-08 01:18, #3086 Q1-Q8; plan `Z:\claude-media\notes\ai\2026-12-07-3086-ai-playtester-plan.md`)
- Long runs get a slot kind `playtester` (up to 3 h), only while the user is away, started by `tools/playtest.sh`,
  which stops the game the moment the slot is asked back for a user playtest (an exception to the 15-minute hold, as the
  regression has).
- The first real runs (M1b) run the game on the PC beside Basalt in a hidden window; move to deweyserver if VRAM is short.
- M1 may charge travel by time and find clay and ore by oracle; the report labels both. Each run starts with a fresh
  handbook. On a stall the scaffold may give the scripted next step (assist 2), counted in the report.
- Hunger and day/night stay on; hostile creatures are off for tiers 0-1 if a switch exists, else on with deaths counted.
- Tools and CI owns `playtest/` and the `pt*` files; Progression reviews the factory verbs and the scripted recipe order.

## Vision and project source of truth (user, 2026-12-08 ~01:35, relayed by the audit session; `docs/project/`)
- The ten pillars in `docs/project/vision.md` are confirmed as the main pillars for now. *(Superseded 2026-12-10 by
  "Game scope: routes, pillars and length": exploration and civ building join as pillars.)*
- The working title is **Ringbound**, everywhere (plan pages that say Planetoid are out of date).
- The AI playtesters (#3086) are mainly tooling; they will likely become the backbone of humanoid brain logic.
- One project source of truth: full text in `docs/project/` plus short `project.*` knowledge cards. The knowledge store
  is the current source; GitHub board 5 lags in places, so where they differ the knowledge store wins and the board is
  corrected. Priority: high, but it must not block the local AI stack or the Basalt work.

## Civilization, history and humanoid minds (user, 2026-12-08 02:42, #3146 Q1-Q6 "yes to all"; plan `Z:\claude-media\notes\research\2026-12-08-civilization-and-mind-hierarchy-plan.md`)
- **Q1:** humanoid daily life (jobs, schedules, errands) runs on the one #3089/#3086 picker; the civilization levels
  only weight it. No separate utility AI. *(Bent 2026-12-11 until N1 lands: settler-lite bodies run on a rules
  schedule, see "Civ route: first slice and civ milestones".)*
- **Q2:** today's peoples are towns descended from the colony's survivors plus bandit clans; the native civilization
  is gone (ruins, artifacts, myths). Scale (data, tuned in playtest): 10-15 towns, 40-80 hamlets and camps, 3-6
  factions, a village 1-3 km from spawn, at most 30 NPC bodies in a loaded town.
- **Q3:** the Legends screen is revealed by discovery (ruins, books, rumours, talking); "show all" in creative.
- **Q4:** the player's base is a site in history (factions trade, petition and react). Raids on it and bounties
  against the player are on by default, with a world option to turn them off; peaceful worlds keep trade and petitions.
- **Q5:** overheard threats only raise a guard's suspicion; a crime needs a witnessed act. Overhearing stays on with no
  indicator.
- **Q6:** on the default CPU path the model writes prose and plays leaders in conversation; model steering of NPC
  minds (daily plans) is built only after it shows a visible gain over the rules. A dedicated server or GPU raises
  every cap.
- Steps are sub-issues of #3146: track A #3161-#3166, track B #3167 (N1, humanoid bodies, the critical path)-#3171 and
  #3147, track C #3172-#3173, track D #3174-#3180 with #3151; H5 is #3154. Colony management is tracked in #3181.

## Colony management (user, 2026-12-08 07:07, #3181; note `Z:\claude-media\notes\research\2026-12-08-colony-management.md`)
- **No town-hall block.** Recruitment comes from natural play: a wanderer becomes a companion, then a settler; also
  hiring residents and buying a town plot (#3188). The game recognises a settlement from what was built (#3189).
- **Needs** are RimWorld style (beds, meals, safety, rest, mood, leaving; #3189). Towns get the player's tech and
  advance with them (#3190).
- **Orders by talk or text** (scouting, power lines, rails; #3191); expeditions in #3192. *(Amended 2026-12-11 by
  "Civ arc T4-T13": work orders are the base way to guide a civ; talk or text orders sit on top.)* Rail does not exist yet: a
  railways are part of #159 (Create-style contraptions and vehicles), like the Create mod's trains: #3193, Progression
  (user, 07:15).
- **Factory link accepted:** colonists haul to and from item nets and run early machines; colony storage joins the
  network.
- **Research (user, 07:15):** colonists can research, from a queue the player picks or on their own, but never advance
  a tier without the player (#3181, #1030). *(Superseded 2026-12-11 by "Civ route: first slice and civ milestones": a
  civ advances only through a triggered act, never offscreen; its tier advance is a ceremony.)*
- **Builders and blueprints (user, 07:22):** colony builders build blueprint ghosts from colony storage (#3198) and
  design new blueprints from an instruction (#3199). Town and builder designs may take a while to plan when that looks
  believable and matches the town; effort and style come from the instruction (or the surroundings), and the default
  is modest quality with details. Note `Z:\claude-media\notes\research\2026-12-08-builders-and-blueprints.md`.

## In-game AI integration (user, 2026-12-08 08:01 "Go with all", #3104; plan `Z:\claude-media\notes\research\2026-12-08-ai-integration-plan.md` section 5.1)
- D1: one 0.8 B-class base for every model class at v1, confirmed by the zero-shot and first-adapter evals before runtime code is tied to a size; 2 B stays a later option for the GPU path and dedicated servers.
- D2: one shared base now; a from-scratch structured-output model is a study, run only if the evals show a shortfall.
- D3: dense first, in a form llama.cpp runs (the oracle for goldens, the quantiser, the speed gate). Architectures llama.cpp cannot run (looped, Ark-style) are a separate project with their own PyTorch goldens.
- D4: a pass line per class: dialogue and orders may cost up to ~3 ms p99 during a conversation; background classes stay under 0.5 ms p99 through a frame-aware throttle.
- D5: owners: Tools and CI owns the runtime, the converter, `llmrun` and the data and training pipeline; Lighting and Graphics owns the GL path; UI/UX and Adventure owns the game side of `llm.h`.
- D6: training on the PC, in a container or a self-contained environment outside the repo. Data generation runs at night with Basalt up; Basalt stops for 1-2 h training windows. The server's card stays with code_worker.
- D7: weights live in a versioned folder on the share, fetched by hash for playtest and release builds, never in git. CI uses a synthetic model.
- D8: text dialogue first. The speech study runs now; speech is built after #3126 (first trader).
- D9: the first trader may be a stand-in without a humanoid body, on a simple screen.
- D10: at Low: CPU only, dialogue and orders on, background classes on rules by default with a switch. Final values after the Low measurements.
- Training data (user, relayed 08:03): Qwen4 data generation starts per system as soon as that system's design is done, trader dialogue first, on spare Qwen4 capacity (the PC first).
- Trader reply speed (user, 2026-12-13 22:10, #3104): short, warm, streamed. Replies capped at ~40-48 tokens, the model kept warm from load (no cold first token in a conversation), words streamed onto the screen as they decode, deadline ~4 s; final numbers after an -O3 measurement on the PC under a quiet slot.
- Trained adapters (user, 2026-12-13 22:10, #3104): runtime LoRA adapter loading is built now (an adapter parameter on masked generation, a manifest entry), not an offline merge into the base, so one shared base with per-class adapters is the design from the first trader on.

## Answers to the open questions (user, 2026-12-08 13:55 UTC, PR #3150 thread)
The user answered questions.md items 1-9 and 12-18 with "Yes to all and/or go with your suggestions", with two
exceptions (items 7 and 15). Each line is what that yes means, taken from the question or its recommendation.
- **Team spellbook (#2920):** go, including its network protocol and save change.
- **Spell canvas (#3033, #3034):** keep the 80% default zoom and the icon buttons.
- **Local art model (#2456):** the trial is approved: FLUX.1 [schnell], quantized, on the 5060 Ti when the code model is
  idle, base-colour textures only. Installing it on deweyserver is approved; it still goes through the usual workflow.
- **Old combat and creature paths (#3015):** delete them once the new combat is playtest-confirmed in develop.
- **Terrain:** seed 2554 joins the nightly river and surface scenarios (#3013). Fault fissures (#1076): a small share
  are open-topped (GUESS 15%), on dry ground only, built in step 2 with the rubble floor and chockstones. Native-era
  underground sites (#1468) are found by exploring only for now; a surface ruin that hints at one is a later step. The
  placed-overhang amendment (2026-11-29, see Overhangs above) is recorded on #999.
- **Water:** keep the widened fluid leak band in CI until #2762 (column flow sub-unit carry) lands.
- **Space hatch and airlock (item 7):** "this needs proper design balancing by Progression". Progression owns the
  Hatch part's cost and what gates the hatch and airlock; no values are ruled.
- **Guess values listed on #2479:** accepted as they stand (each stays marked GUESS and revertible after playtest).
- **Owners for #2685 (kiln smoke) and #2559 (art joint ports):** the coordinator assigns them.
- **Public Roadmap page:** update it to point at docs/project/roadmap.md (the text is shown to the user before the
  public page changes).
- **Board 5:** #2578 and #2769 set to In progress (done 2026-12-08).
- **Multiplayer transport (#303):** Steam relay, lobbies and invites are still wanted; GameNetworkingSockets by IP is
  what ships today.
- **Lakes (item 15):** "all lakes infinite now". Every lake is an infinite source; only ponds drain. This replaces the
  Plan 4 ruling on small finite lakes.
- **Body-frames save format:** format 14 (saves were already 13), as the #667 implementation plan says.
- **Expired known-failure lines (tools/ci/known_failures.txt):** their owners fix, drop or renew them.
- **claude.ai plan pages:** each gets a one-line banner pointing at docs/project/design/.

## Gear, skills and endgame (user, 2026-12-09, ML coordinator session; #3329, #167, #166, #3330)
Designs: docs/project/design/gear-rarity.md, skills.md, endgame.md. Every ruling below was the user's answer to a
question with options; GUESS numbers in the designs are not rulings.
- **Gear (#3329):** an ARPG / Apotheosis-style layer over composed gear; tier-gated, never level-gated. Six rarities
  Common, Uncommon, Rare, Epic, Mythic, Ancient; affixes 0/1/2/3/4/4 + an Ancient implicit; rarity raises the roll floor
  (0-50, 20-70, 40-85, 60-100, 85-110%); a Mythic of tier N ~ a Common of tier N+1.5. Crafted gear starts plain and a
  crafting bench adds one chosen affix for shards; salvage, reforging, affix transfer to a higher-tier base (values
  re-roll); sockets by rarity + a socketing station; at 0 durability an item gives no stats until repaired, affixes
  never lost. Crits as affix stats (small base on knives). Elite creatures yes (8 modifiers first). Uniques and sets
  later. No prefix/suffix split. Flat added elemental damage. Gear can add perk ranks and (Ancient) count a keystone as
  slotted. Affix ranges as drafted are the starting point. Rarity odds = source + difficulty + combat level (the sum of
  combat skill levels); Ancient from endgame sources and the T6-T7 reforge.
- **Armour (#3330, with #166):** the first slice is reworked to composed armour (plate, lining, fittings, anvil quality,
  one stat block) before it merges; a full hide set stays at ~42% (room for affixes and the Armour tree); load classes
  light <15 kg x1, medium <25 kg x1.25, heavy x1.6 stamina, for now.
- **Skills (#167):** like Icarus with longer trees and a grind that stays relevant. RuneScape XP curve, 99 a soft max,
  levelling goes on and each level past 99 buys infinite perks with greatly diminished returns; 60-100 h to 99 in one
  skill. Tiers open at 1, 15, 30, 50, 75, 99 (tier 1 at level 1). Each tier holds more ranks than the points earned in
  its window. XP and perks uncapped, keystones only while slotted: two pools (combat, work), each 2 slots + 1 per skill at
  99 in its group. Keystones have an upside and a real drawback; abilities cost stamina and have a cooldown, one per held
  weapon. Combat skills by weapon family (Blades, Blunt, Polearms, Knives and Unarmed, Shields, Armour, Bows, Firearms,
  Thrown). All trees get the overhaul, combat first. New skills: Fishing, Husbandry, Smithing, Cooking, Alchemy,
  Engineering, Piloting. Mining and Digging merge into Excavation.
  Supersedes the skills.txt header's "Tiers open at skill level 5, 15 and 30" (2026-11-18 slice 1) and #166's "crits,
  rarities deferred". The 2026-11-18 "no cap, one character can master everything" stands (perks), with the loadout.
- **Endgame scaling:** place + endless challenge tiers inside trials (x1.15 enemy health and damage per tier, +1 elite
  affix every 5 tiers, rarity odds and XP +10% per tier; a guardian unlocks the next) + per-player scaling, full
  (GW2-style), with per-player loot; a POI's tier is a floor.
- **Endgame content:** trials opened with crafted keys; boss lairs on each body with summon keys for repeats; POIs reset
  (loot and creatures) after N days; bounties; leaderboards (highest trial tier, per build); the unique and set chase;
  base defence raids scaling with base value.
- **Upkeep (user, 11:47):** as these get implemented, every PR also updates the docs (its design file, features.md) and
  the knowledge store (the cards for the files it changes).

## Miplands research answers (user, 2026-12-09 12:09 CST, #3331; report `Z:\claude-media\notes\research\2026-12-09-miplands-comparison.md`)

- **Cave lighting (#1765):** build the sky-visibility and enclosure volume (the report's idea 1) now, as the design for
  #1765. Bounce light and point-light shadows from the same volume (idea 7; #1013, #1576) follow only if it looks
  convincing in captures.
- **TAA (#1924):** add TAA for low-end machines, with a render-scale option. Supersedes "TAA is not planned"
  (`docs/project/design/lighting.md`, graphics tracker #128).
- **Lakes and water (#2526):** a design spike on what to adopt from miplands, the water sim especially (ours has many
  rough edges). Design notes first; no sim code until the notes are reviewed.
- **Cheap test ideas:** adopt them (steady-frame and teardown tests #3336, shader checks #3335, picture checks for
  invalid pixels, flicker and speckle under #1016).
- All of it as reversible work: branches and PRs; pilot 2 merges.

## TAA and render scale (user, 2026-12-09 12:39 CST, "Yes to suggested", #1924; design `Z:\claude-media\notes\lighting\2026-12-09-render-scale-and-taa-design-1924.md`)

1. TAA is a fifth Anti-aliasing value (Off, FXAA, MSAA 2x, MSAA 4x, TAA), appended so saved values keep their meaning. The
   default stays MSAA 2x; no preset system.
2. Terrain detail Low forbids only MSAA; FXAA and TAA stay selectable. This changes the #302 rule that Low forces
   anti-aliasing off.
3. Default render scale 100 % for everyone, no automatic lowering. A one-click "Low-end" choice (Low + TAA + 67 %) can
   come later.
4. Softness against the crisp low-poly look: judge the first TAA capture (phase B2, at 100 % scale) before the upscaling
   step (B4) is built.
5. No per-object motion vectors now; only if a capture shows creature or avatar trails.

## Combat XP scales by damage (user, 2026-12-10 06:20 CST, #3477)

Combat XP (melee and ranged share the path) scales by the damage dealt. A hit pays the fight's XP times the share of the
creature's max health it took (overkill does not count); the kill pays the rest, so a whole fight pays about what it did
before and chip damage on a penned animal pays almost nothing. Numbers (GUESS, `skillplay.h`): a fight pays
`SkillPlay_MeleeXp x kFightHits (5)`, hits pay `kHitShare` (0.6) of it, the kill 0.4; the hit share paid per creature is capped
(`Animal::xpPaid`) so a healer cannot be farmed. Melee now pays a `kill_<skill>` event too.

## Combat: armour once on a two-part hit (user, 2026-12-10, #3475)
- A hit with a second component (added elemental damage, #3368): each component is resisted on its own type's
  resistance, the components are summed, flat armour is subtracted ONCE from the sum and the 10% floor applies to the
  total (10% of the raw sum). A single-component hit is unchanged. A block stops the same share of both components and
  its stamina cost covers the whole hit (both components), not the primary alone. Design: docs/project/design/combat-and-gear.md.

## Knowledge-card proposals: staging or develop facts only (user, 2026-12-10 22:37 CST, #3642)
- Delegates send kb_propose only for facts that hold on staging or develop. A fact true only on a feature branch stays in
  the report (`branch <name>: re-propose after merge`); tool complaints go in "Not done / blocked". Reason: the
  2026-12-10 review (PRs #3637-#3641) rejected 40+ branch-only proposals that had filled the 200-proposal cap.

## Combat abilities: default key is the apostrophe (user, 2026-12-11 02:20 CST, #3433)

Act::Ability (cast the bound ability of the held weapon family) defaults to the apostrophe key; rebindable in Settings > Keys.

## Game scope: routes, pillars and length (user, 2026-12-10 06:40-06:53, #3661 (record the 2026-12-10 scope rulings); review `Z:\claude-media\notes\research\2026-12-10-cohesion-review.md` and `-5-pacing-300-500h.md`)
- **Routes, not a spine.** Every gate gets several routes; no style is the required spine. Four tracks: tech, magic,
  explore+combat, civ building. "Magic never gates tech" stays; tech no longer gates magic either.
- **Mirror rule:** no style's core progression requires another style's machines.
- **Pillars:** exploration and civ building become pillars; the in-game model stack stays a pillar (confirmed 06:50).
  Supersedes "ten pillars confirmed" (2026-12-08).
- **Length:** 300-500 h to complete; a phase is a few logical tiers of 50-100 h. Five phases, 300 h for now: I Hearth and
  steam (T0-T3) 30 h, II Power (T4-T6) 40 h, III Leaving (T7-T9) 80 h, IV Worlds (T10-T13) 90 h, V Threshold (T14-T15)
  60 h. Phases I-II and phase V's +10 h are the user's; the III-V bands are revisited once T8-T15 has design.
  *(Re-cut 2026-12-11 by "Other planets: waves and tier line-up" and "The Vigil, phase V": phase IV is T10-T14, phase V
  is the Vigil alone (T15, about 30-40 h), then an untiered epilogue; earlier phases shrink to fit; hours rebalanced in
  the phase V pass.)*
  Per-tier hours (GUESS, review r3): T0-T3 3/7/9/11, T4-T6 12/13/15, T7-T9 30/25/25, T10-T13 25/22/22/21, T14-T15 30/30.
  *(Phase split superseded 2026-12-11 by "Pacing: phase hours, planet pools, length setting": I 30, II 40, III 60,
  IV 135, V 35 h; the T7-T15 per-tier hours no longer hold.)*
- **First EBF at about 45-50 h** (inside T5). Supersedes "~7 h to the first EBF" (2026-11-23, #1694 (progression
  walkthrough)) and the walkthrough's cumulative minute budget (T0 10 ... first EBF 420 min).
- **Multiplayer:** a team sharing progress and so dividing the hours is acceptable; targets do not scale with team size.
- **"No grind" redefined:** hours come from building, mastering and exploring; no step asks for the same hand action
  repeated beyond a stated count once an alternative exists (the walkthrough's flag: 300 hand-gathered items). Raising
  hand-gather counts is never a source of hours.
- The win condition was left open that day; answered 2026-12-11 (next entry).

## Win condition: the Vigil crisis (user, 2026-12-11, #3662 (define what finishes the game))
- **Four answers.** Completion is resolving the crisis of the Vigil relic. Any one answer resolves it: fold it away
  (tech), seal it (magic), destroy it (combat), negotiate (civ). No style is required at the ending.
- **Trigger:** the crisis starts when a player first reaches and touches the relic (T14). Nothing starts on a clock or
  on reaching a tier.
- **Fail state:** none by default. Unresolved, the crisis escalates (storms, guardian raids on bases, ley surges) up to a
  ceiling and holds there. A world-creation setting adds a real fail state (details to design).
- **Story: light framing.** A few authored beats (a message when the relic wakes, a short sequence at the resolution);
  still no campaign. Amends "no story campaign" slightly.
- **The Vigil gates the first jump** (user, later 2026-12-11): resolving the crisis, by any answer, is what opens the
  first interstellar jump. Amends Plan 13's "the first jump ends the main ladder" (space.md).
- Still to design (phase V, with #3663 and #3664 (design phases III-IV)): what each answer needs per track, escalation
  and its ceiling, the fail-state setting, and how the answers fit endgame.md.
- *(Partly superseded later 2026-12-11 by "The Vigil, phase V": the relic is on the Vigil ring world and is touched at
  T15, not T14; the answers are seal by tech (fold field), seal by magic, reason with it (civ, through the precursor
  AI) and kill it; the jump becomes an untiered epilogue.)*

## Tier gates: milestones from any track (user, 2026-12-11, #3663 (every tier gate opens on N milestones); drafts `Z:\claude-media\notes\design\2026-12-11-keystones-phase1-draft.md` and `-phase2-draft.md`)
- **Naming:** tier gates are **milestones**. The drafts and early comments say "keystone"; skills.md keeps "keystone"
  for slotted skill-tree perks. The existing tiers.txt milestone lines (deliver, build, find, core research) become
  tech-track milestones, and #3770 (milestone system) extends that code.
- **Gate rule:** a tier opens when the team has completed N milestones of that tier, from any tracks in any mix. A
  milestone is an authored achievement: a working build (tech), a great rite (magic), a boss, deep site or trial rank
  (explore+combat), a settlement stage (civ). No marks currency and no graded standing measures: the review's marks
  proposal (pacing note section 4) is superseded.
- **N by phase:** 2 in phase I (T1-T3), 3 in phase II (T4-T6), 4 in phases III-V (T7-T15). Each track offers at least N
  per tier, so one track alone always suffices (drafts offer N+1, for choice inside a track).
- **What opening gives:** the tier opens for every track and the whole team; each track's own content still needs its
  own steps (research nodes, rites, materials). When any route opens a tier, the team gets that tier's lab and pack
  recipe so research can start.
- **T0 is the shared tutorial, tech only** (Stone Age; building and crafting). It keeps its task-list gate. The four
  tracks start at T1; magic's first contact moves from T3 to T1.
- **Core research** no longer opens a tier; it gates only that tier's recipes and machines. "Tier core researched" is
  one tech milestone.
- **Latching:** milestones latch (done once, team-wide) in the early tiers. Later tiers may use persistent milestones
  (a setup that must stay true), chosen per milestone when those tiers are designed. Phase II: a persistent milestone
  latches after **30 minutes of real play time** held with the setup loaded; one persistent milestone per track at T4
  and T5, up to two at T6; the rest latch on completion.
- **Rollout:** a tier switches from today's gate (tasks, research, milestone parts, finds) to the milestone count only
  when all four tracks are designed AND playable for it. Until then today's gates stay. Phase I goes first; civ has
  nothing built, so its first slice (#3774 (civ route phase I)) unblocks it.
- **Phase II placements:** deep caves below 500 m open at T5 (the thermal regulator recipe moves to MV parts, #3789
  (thermal regulator recipe is T4)); rank-1 trial at T5, first lair boss at T6. Depth, outposts, hunts and
  quests/bounties are the main explore+combat drivers; trials and bosses are one milestone each, not the spine.
- **Supersedes in part:** the 2026-11-20 ladder rules "T0-2 task milestones; research from T3 ... milestones need
  research, delivery, working build and find" (now one tech milestone each, toward a count) and the walkthrough
  budgets (2026-11-23).

## Civ route: first slice and civ milestones (user, 2026-12-11, #3181 (colony management), #3774; design `Z:\claude-media\notes\design\2026-12-11-civ-first-slice.md`)
- **Settler-lite stopgap:** about 10-12 simple settler bodies on a rules schedule (sleep, eat, work, idle), host-run,
  saved and replicated. N1 (#3167 (humanoid NPC bodies)) later replaces the body and keeps the rules. Bends the
  2026-12-08 #3146 Q1 ruling (humanoid daily life only through the #3089/#3086 picker) until N1 lands.
- **Arrival:** settlers are found in the world (a stranded survivor, a camp) or sent by a storyteller event (#3080
  (event director)). Beds and needs decide whether they stay; free beds alone draw no one.
- **Work and the triggered-act rule:** settlers live in the base and work machines. Civ milestones and civ tier
  advancement never happen offscreen or while the player is away. Civs get their own tech and magic progression that
  mirrors the regular one: mostly autonomous, guided by the player, who can step in by hand.
- **Completion:** a civ milestone completes automatically while the player is present (conditions hold in a loaded
  area with the player nearby), with no claim step. A civ's own tier or phase advance is a **ceremony**: the player
  calls a gathering, settlers assemble in the council or main room, and it completes after a short scene.
  Supersedes "colonists never advance a tier without the player" (2026-12-08, Colony management above).
- **Trader v0:** a caravan on an event, a fixed goods table per tier, a barter UI (#3781). It gates no tier. The
  economy (#3079 (village economy)) comes later. *(Timed 2026-12-11 by "Civ arc T4-T13": the economy arrives with NPC
  towns in phase II, T4-T6. Superseded the same day by "The world: NPC towns from the start": towns and their economy
  exist from world start; trader v0 stays, its caravans travel between towns and visit the player's base.)*
- **Civ milestones, phase I** (counts and durations GUESS): T1 Hamlet (3 settlers housed), Workshop (a workshop room
  with a settler working it), Fed and safe (3 settlers' needs met for 2 in-game days); T2 Village (6 housed), Water and
  mill (fed by a mill for 3 days), Harvest (settlers bring in a field harvest; replaced Market day); T3 Council room (a
  council room role, not a town-hall block), Steam settlement (a settler runs a steam machine), Kitchen and library
  (both rooms present and staffed).
- **Order:** #3181's order (N1, H3, S1 first) is resequenced: rooms (#3189), settler-lite, needs and arrival first.
  Civ T4-T6 milestones need N1's larger towns, so **N1 is pulled forward** to follow the phase I slice.

## Magic as a full route (user, 2026-12-11, #3771 (magic route through phase I))
1. **Identity:** magic is the power of place (ley lines, weather, geology; strongest where you settle and read the
   world). It has analogues of tech results, can be sped up at the cost of strain and burden, and leans to player
   utility and creativity.
2. **On by default now:** drop the `RAYLIBGAME_MAGIC` gate and fix problems from playtests. Supersedes pass 2 Q5 "on by
   default only after the user playtests it" (2026-12-01).
3. **T1-T3 content:** re-gate what exists (T1 magic sight, First Sight page, hand circle; T2 research table, hand
   siphon, shrine; T3 siphon-fed circle; early aspects from sight study), plus a plain wand and starter spell at T1,
   plus new magic tools so the magic route needs no tech. **Drawn glyphs come back** (the fantasy prototype's seal
   recogniser, commit 9c347ef2) for rituals and runes (#3793). Supersedes "drawn-glyph magic is out of scope".
4. **Rituals (#1259):** circle rituals first: small chalk-circle or shrine rituals at T2 (one effect, reagents,
   strain); the infusion altar (#2397) comes at T5 as the larger, pipe-fed form.
5. **Wards (#2409):** pipe-fed area buffs at T6 (smelting, growth, light, stasis) as a persistent milestone, with more
   variety now and more in later tiers, tied to defence, offence, utility, mobility and quality of life.
6. **Sending runes (#2398):** on hold until tubes (#1695 (item logistics and storage)) are built; tube work moves
   forward in the queue. Tightens pass 2 Q7 ("hold until tubes are designed").
7. **Power:** the magic-only route's machines are completely disconnected from tech (no electricity, no tech parts).
   Magi-tech machines (mana to EU and back, e.g. the mana dynamo) are optional, give extra benefits, and unlock only
   after progressing both systems.
8. **Late magic (T7-T15):** a ley-grid arc (a planet-wide ley network) combined with spell mastery; the Vigil seal at
   T14 draws on both. *(Detailed later 2026-12-11 in "Late magic"; the Vigil is now T15.)*

## Glyphs and wards (user, 2026-12-11, #3793 (drawn glyphs for rituals and runes))
1. Draw a new glyph freehand (mouse or stick) on the ground, a surface or a circle; once learned it can be quick-picked
   from a list (also the gamepad and accessibility path).
2. A composable grammar: a small vocabulary from tome pages (aspects; verbs such as bind, push, hold, draw; modifiers).
   A ritual, rune or ward is a combination, in the spirit of the spell grammar (#2578).
3. Precision: pass/fail first (a rough glyph works); a cleaner drawing gives a small bonus (less strain or more
   strength); a quick-picked glyph counts as average.
4. Circle form, sigil + rings: centre = aspect sigil, first ring = verb, outer rings = modifiers (range, strength,
   duration, target). More rings, more power and more strain.
5. Ink and wand: crafted inks (chalk for T1 practice and weak circles, essence-infused inks per aspect, used up per
   glyph) make permanent circles and runes on surfaces; a wand draws quick temporary glyphs that fade, spending mana.
6. Forbidden magic: glyphs drawn on living things (creatures, yourself, settlers) are taboo: strong effects, heavy
   burden, and settlers or factions react.
7. New ward kinds join smelting, growth, light and stasis: keep-out (defence), smite (offence: an aspect bolt at
   hostiles), updraft/path (mobility), tidy and keep (QoL: gathers drops, stops spoiling, keeps weather off).
8. Spread T3-T6: hand-charged simple forms early (keep-out and tidy at T3, path at T4); pipe-fed stronger forms with
   smite at T5-T6; more kinds later. Wards are drawn glyph circles like rituals.

## Conflicts from the rulings docs pass (user, 2026-12-11, relayed by the coordinator; PR #3800 (record the 2026-12-10/11 design rulings))
- **Magi-tech machines (#3794 (magic-only machines and magi-tech)):** every EU-powered magic machine (distillery,
  transmutation chamber LV/MV, mana mixer, infusion coil, mana dynamo) becomes magi-tech: it stays EU-powered behind
  the both-routes gate. The magic-only route gets new essence and ley machines instead.
- **Light spoilage, #3802 (light food spoilage):** simple food spoilage is added; the civ settlers' food stock needs it too. The stasis
  and tidy-and-keep wards counter it. Supersedes "nutrition and spoilage" being out of scope for spoilage; nutrition
  stays out.
  Planner's call (board #7556), not a user ruling: food in dropped piles spoils, food in graves does not.
- **The Vigil gates the first jump:** resolving the Vigil crisis opens the first interstellar jump (see "Win
  condition: the Vigil crisis"; space.md amended).
- The mirror rule and the "no grind" wording in "Game scope: routes, pillars and length" are approved as written.

## Glyph vocabulary (user, later 2026-12-11, #3793 (drawn glyphs for rituals and runes))
1. **Sigils: all 17 aspects** (resources/data/aspects.txt), each unlocked once the player has studied enough of that
   aspect (threshold GUESS): the set grows with exploration and is strongest where those aspects are local.
2. **Verbs (first ring), six at T1-T3:** Push (move or throw), Draw (pull in or gather), Bind (hold together, attach),
   Shape (form matter), Mend (heal or repair), Ward (protect an area). More verbs in later tiers.
3. **Modifiers (outer rings), four at T1-T3:** Range, Strength, Duration, Target (self, touch, area). Each extra ring
   adds strain; ring cap by tier: T1 one ring, T2 two, T3 three.
4. **Shared with the spell grammar (#2578 (spell grammar)):** same aspects and verbs. Glyph circles are placed magic
   (rituals, wards, runes); spells are cast magic built in the editor. Learning a glyph also teaches its spell word.

## Herds spawn away from players (user, 2026-12-11, #3692 (ecology soak and no-spawn-in-perception scenario))
- Animal herds never spawn within 80 m (GUESS) of any player, nor in view closer than that; the 300 m spawn ring stays.
  Today herds spawn in 128 m tiles within 300 m including the player's own tile, so #3692's slice 2 changes the spawn
  rule and its no-spawn-in-perception scenario asserts 80 m.
- Night hunters spawn at least 80 m from any player, like herds; cave creatures and structure guards stay as they are
  (user, 2026-12-21, board #6339).

## Phases III-IV: milestones, numbering and voltages (user, 2026-12-11, #3664 (design phases III-IV), #3665 (tier renumbering and voltages); draft `Z:\claude-media\notes\design\2026-12-11-milestones-phase3-4-draft.md`)
The draft lists 140 milestones (5 per track per tier, N = 4); only tech T7 is playable today.
1. **Persistent milestones:** up to 2 per track at T7-T9 and up to 3 at T10-T13; the 30-minute hold stays.
2. **Each route has its own off-world travel** (mirror rule; rockets are tech's): magic, waystones and gates; civ, its
   own tech or magic grows far enough to build rockets or gates; explore+combat, natural gates found in the world and
   repaired with relics (next entry).
3. **Numbering:** tiers.txt T8-T13 are rewritten to Plan 13's destinations: T7 Rocketry, T8 Orbit and Luna, T9 Belt,
   T10 Tempest and fusion, T11 Ashfall, T12 Frost and Glacies, T13 Cinder; Plan 3 items (anorthite, helium-3,
   superconductors, fusion reactor) stay where they fit. *(Superseded later 2026-12-11 by "Other planets: waves and
   tier line-up": from T10 the tiers no longer name bodies; T10-T12 open by first-wave planets done, T13-T14 by
   late-wave planets done.)*
4. **One voltage per tier:** EV T9, IV T10, LuV T11, ZPM T12, UV T13; the fusion reactor moves from EV to IV (T10).
   Supersedes space.md's list (LuV at T12, ZPM at T13). *(Amended later 2026-12-11: the voltages stay on Terra, from
   Terra research, one per tier; they are no longer tied to destinations, so any planet order works.)*
5. **Civ colonies required:** from T9 each civ tier needs an off-world colony, reached by the civ's own rockets or gates.
6. **Trials and bosses:** one trial-rank milestone and one boss milestone per tier; depth, outposts, hunts, bounties and
   the natural-gate relic hunt carry the rest.
7. **No Vigil preparation at T13:** T13 stays about Cinder. *(Later 2026-12-11: T13-T14 are the late wave, Cinder
   one of four bodies; still no Vigil preparation before T15.)*
8. **Magic design session first:** spell mastery, the ley grid and waystones/gates get a dedicated design session
   before any T7 magic content is built (questions.md). *(Held the same day: "Late magic".)*
- Found with it: the milestone code accepts milestones only on tiers 3-8; #3770 (milestone system) widens it to 0-15.

## Explore route: natural gates and relics (user, 2026-12-11, #3804 (explore route natural gates and relics))
- **Gates, both kinds:** ancient ruin gates (left by whoever built the Vigil's prison) in deep caves, ruins and remote
  biomes for the main bodies; natural rifts (ley-storm eyes, crystal arches) for shortcuts and side destinations.
- **Repair:** relic pieces plus rebuilding the gate's frame from local materials (a small construction puzzle).
- **Relic sources (all four):** biome loot tables (rare drops from biome chests, creatures, digging), ruin caches and
  POIs (guaranteed once each), bosses and trials (the key piece), bounties and quests.
- **Relic uses beyond gates:** lore text, study (aspects for the magic route), gear sockets for small bonuses.
- **Use:** each gate pairs with one destination gate; a jump costs a charge (crystals or relic dust, GUESS). Everyone
  on the team can use a repaired gate, whatever their route. A repaired gate stays repaired; the charge is the only
  upkeep.
- **Terra first:** short-hop rifts link distant Terra biomes from T4-T6 and teach the repair loop; off-world gates
  from T8. Design: docs/project/design/endgame.md, "Gates and relics".

## Civ arc T4-T13 (user, 2026-12-11 design session, #3181 (colony management); also on #3079, #3191)
1. **Civ tier:** capped at the team's tier, but a pushed civ advances tech and magic at about a direct player's pace,
   so the civ route can finish the game at the same pace (its milestones open tiers like any route).
2. **Guidance: work orders** (RimWorld style) per job and building; settlers carry them out; the player can step in
   hands-on any time. Work orders are the base; the talk or text orders of #3191 (orders by talk or text) sit on top.
3. **Tech, magic or both:** each civ's culture leans one way (from its founders and the land's aspects); the player's
   orders can steer it, and it can do both, more slowly.
4. **Other civs:** NPC towns and factions on Terra with relations (trade, rivalry, raids, alliances); the player's civ
   can befriend, trade with or absorb them. The history sim (#3146) seeds them later.
5. **Colonies (required from T9):** founded by an expedition the player goes on with settlers, through the civ's
   rockets or gates.
6. **What a civ gives:** goods and production (surplus to team stores), services (healers, smiths, scholars: repairs,
   research speed, burden cures), defence (guards for the base and caravans, also against the Vigil's escalation),
   knowledge (recipes, lore, spell words from its scholars).
7. **Raids, storyteller paced** (#3080 (event director)): scaled to the civ's wealth and defences; losses hurt
   (buildings, settlers leaving) but one raid never wipes a settlement.
8. **Economy (#3079 (village economy))** arrives with NPC towns in phase II (T4-T6); trader v0 (#3781) covers T1-T3.
   *(Superseded the same day by "The world: NPC towns from the start".)*
- Builds on the civ phase I slice (#3774) and N1 (#3167). A civ's tier advance stays a ceremony; milestones complete
  while the player is present.
- Confirmed the same day: work orders are the base; talk or text orders (#3191) are an extra way to create the same
  work orders.

## Late magic (user, 2026-12-11 magic session 2, #3808 (late magic: ley grid, mastery, waystones and gates, the seal))
Answers the magic design session that "Phases III-IV" item 8 asked for.
1. **Spell mastery: practice and trials.** Each verb and aspect has a mastery rank; use (casting, drawing glyphs,
   rituals) fills the rank bar and a magic trial (a puzzle or duel at a shrine) confirms each new rank. Higher ranks
   allow more rings, cut strain and unlock advanced forms. One mastery milestone per tier.
2. **Ley grid: anchors plus attunement.** Anchor stones built on ley nodes and linked along ley lines carry mana and
   essence across the planet (magic's power and logistics). Rituals attune the regions around anchors, boosting local
   magic. Coverage and aspect balance set the grid's strength. #2864 (mana supply parts)'s ley-line extractors and mana
   links must fit this grid.
3. **Travel:** waystones are attuned stones on the grid for short hops on Terra (T4+); gates are big glyph circles that
   open to another body when the grid is strong and the body aligns (T8+).
4. **The seal:** a planet-scale glyph circle drawn across the grid's anchors with the relic's aspect as sigil; it needs
   high mastery in the binding verbs and a grid strong in every aspect. (Ruled for T14; the Vigil is T15 since "The
   Vigil, phase V".)
5. **Magic-only machines (#3794 (magic-only machines and magi-tech)): both** glyph-driven works (glyph circles on
   crafted stone, wood or crystal frames: a Shape circle crushes or forms, a Draw circle moves items; fed by grid mana)
   and familiars or golems for hauling and farming.
6. **Magic tiers** grow by materials (better inks, crystals, frames) and grid size (a region, a continent, the planet,
   other bodies), not by voltage.
7. **One shared world grid:** players, civs and NPC factions all build on and draw from it; its balance is shared,
   others can disrupt it, and factions can contest nodes.
8. **The Vigil corrupts the grid:** as it escalates it corrupts nodes (void and rot surges); a magic player defends and
   cleanses the grid on the way to the seal.
- Next: a build plan per piece (anchors and links first, then mastery ranks, waystones, glyph works, familiars, gates,
  the seal).

## Cross-route rules, the world, quests (user, 2026-12-11 design session, #3664 (design phases III-IV); agenda `Z:\claude-media\notes\design\2026-12-11-design-agenda.md`)
**Natives and the Vigil**
1. The native civilisation stays gone (the 2026-12-08 #3146 (civilization and history generation) ruling holds). The
   civ answer to the Vigil means dealing with the Vigil itself through your civ's scholars and envoys (see "The Vigil,
   phase V": through the precursor AI).

**Cross-route rules**
2. **Milestone credit: one owning track.** Each milestone checks only its own track's actions; one act completes one
   milestone (#3770 (milestone system)).
3. **Research insight from activity** (#3666 (research insight from activity)): kills, magic study and civ deeds add
   insight up to 25% of a node's cost (GUESS), one cap shared by all research boosts.
4. **Ruin cache openers** (#3669 (cache openers one-of-N)): one per route: grid power (tech), a charged Storm jar
   (magic), a guardian key (explore), a settler crew with tools (civ). Supersedes the grid-power-only cache ruling
   (2026-11-27, "Ruin caches" above).
5. **Hazards** (#3668 (hazards need several answers)): each hazard (heat, cold, gas, dark, pressure, vacuum) gets a tech
   module, a ward or potion (magic) and an armour lining or relic affix (explore); civs supply them through services.

**The world: NPC towns from the start** (supersedes "the economy arrives with NPC towns at T4-T6", "Civ arc T4-T13"
item 8, same day)
6. NPC towns and their economy exist from world start, independent of the player ("being present doesn't make society
   exist; we shape our own place in it"). Until the player builds a town they go to NPC towns to seek work.
7. **Start:** the frontier, about a day's travel (a few km) from the nearest town, so the T0 tutorial stays solitary
   and the town is the first trip.
- **Town v0** (#3818 (NPC town v0 at world start), phase I): a small generated town per region placed by worldgen, 5-10
  townsfolk on the settler-lite body and schedule (#3776), a market stall with fixed buy/sell prices per region (the
  deterministic market of #3079 (village economy) replaces them later), a quest board with the templates below, rooms
  from room detection (#3775). Townsfolk are other settlers, not natives. Generated from the seed; only state deltas are
  saved.
- **Trader v0 stays** (#3781 (trader v0)): its caravans travel between NPC towns and also visit the player's base.

**Quests and bounties** (#171 (NPC settlements, traders, quest boards and bounties))
8. Quest givers: NPC towns from the start (boards, petitions, traders); later the player's own town.
9. Quest kinds: systemic templates (fetch, craft order, clear a ruin, escort, explore a POI) scaled by tier and region;
   template text, model-written text optional (#3081 (world-generation text from a local model)).
10. Rewards: paid in the towns' economy (currency and goods), plus route rewards (relic pieces, aspect study,
    schematics, recruits).
11. Milestone credit by quest kind: hunts and clears count for explore+combat, town petitions and deliveries for civ,
    craft orders for none.

**Other planets** (#1262 (Plan 13 tracking))
12. Every extra body is a themed challenge with novel goals, resources and techniques, like Factorio's Space Age
    planets (research: `Z:\claude-media\notes\design\2026-12-11-planets-research.md`). Next entry.
13. Off-world life: full ecology on each body (herds, predators, plants), plus its lair boss (#3365 (boss lairs on
    every body)).

## Other planets: waves and tier line-up (user, 2026-12-11, #1262 (Plan 13 tracking); research `Z:\claude-media\notes\design\2026-12-11-planets-research.md`)
- **Choice, like Factorio's inner planets:** after the space tutorial the player chooses which planet to visit first.
  Each body breaks core rules to change the feel.
- **Tier line-up** (final, after two same-day amendments): T8 the space tutorial (the ring and Luna); T9 the Belt;
  T10-T12 the first wave; T13-T14 the late wave; **T15 the Vigil**; then the fold drive and the first jump as an
  **untiered epilogue** opened by resolving the Vigil (was T15). Supersedes the one-destination-per-tier names from
  T10 ("Phases III-IV" item 3) and the Vigil at T14.
- **Waves:** two bodies required per wave; the rest are optional, for varied playthroughs. Doing all of them takes
  longer but gives the biggest advantage (exports and milestones).
  - **First wave, six bodies, all open at T10, any order:** Tempest, Ashfall, Glacies, a crystal world (#3820), a heavy
    world (#3821), a precursor ruins world (#3822). One first-wave planet done opens T11, a second opens T12. The late
    wave opens after two first-wave planets.
  - **Late wave, four bodies (T13-T14):** Cinder, an ocean world (#3823), a void world (#3824), a bug jungle (#3825).
    One late planet done opens T14, a second opens T15 (confirmed).
- **Voltage stays on Terra:** EV..UV come from Terra research, so progression works in any planet order; planets add
  signature machines, resources and tools that draw players by what they want. Supersedes "one voltage per tier tied to
  destinations" for the planet tiers; Terra's voltage per tier stays.
- **Local-only signature:** each body has a machine and an intermediate that only work there.
- **Failure:** hazards degrade (slow down, warn first) on Luna, the Belt and the first wave; late-wave bodies may hard-stop,
  Aquilo-style (they can cascade; mastering them is the challenge).
- **Every body exports a tool** that changes life on Terra.
- **Ecology:** full ecology per body; life uses the world's hazard (storm-riding fliers feeding on lightning,
  lava-swimmers and ash grazers, heat-seeking ice predators drawn to machines).
- **Design passes:** one per body, Luna and the Belt first. Bodies designed so far (rule breaks; signatures; exports):
  - **Luna (T8):** no air (sealed habitats; anything that burns needs piped oxygen). Low-g shipyard, regolith sinter
    (lunar glass and ceramics), far-side observatory (reveals the outer bodies). Export: cheap launches.
  - **The Belt (T9):** no ground (catch, tether and anchor drifting rocks in micro-g). Rock tugs and a crusher rig (bulk
    nickel-iron, platinum, iridium), a zero-g foundry (perfect crystals, foam metals). Exports: space elevator or
    mass-driver line parts, precious metals, rock drops (rocks towed down as giant ore deposits).
  - **Tempest:** a prevailing wind pushes belt items, fluids, projectiles and the player; forecastable lightning wrecks
    ungrounded machines. Lightning capacitor bank (storm cells; fixes gases into fusion fuel), atmospheric scoop (rare
    gases), storm-glass kiln. Exports: storm cells, fusion fuel.
  - **Ashfall:** lava is the ore (cast metals from pumped lava; steer flows with channels); ash falls as voxel layers
    that bury machines and clog intakes. Lava foundry, ash fertiliser works, caldera forge. Exports: cheap lava-cast
    parts, fertile ash soil.
  - **Glacies:** machines need heat (a heat network; cold machines slow, never dead-lock); ice shelves crack under load
    and melt near heat. Cryo works (superconductors, cryo-fluids), ice-core drill (ancient gases, frozen life, lore).
    Exports: cold stores against spoilage (#3802 (light food spoilage)), cryo superconductors.
  - **Crystal world:** sound and vibration carry power and break things; strong for crystal and order magic.
    **Heavy world:** high gravity, short jumps, heavy loads, collapses; dense ores, pressure-formed gems. **Ruins
    world:** the Vigil's precursors' ruins; exploration and adventure, heavy on combat.
  - **Cinder** (near the star): the day side overheats machines (bases at the terminator, underground or shaded);
    solar flares on a warning timer knock out electronics and wards. Star-forge (the late alloys and crystals the Vigil
    answers need), solar collector array.
  - **Ocean world:** no land (submarines, pressure domes, trenches); tides and currents drift floating bases. Pressure
    forge, abyssal harvest, tidal generators. **Void world** (a rogue body): no sunlight (light is a resource; void
    magic peaks; creatures hunt by light), zones where gravity and physics warp. Void condenser, void lens. **Bug
    jungle:** expanding hives attack bases drawn by pollution and noise; mission-style drop-ins with extraction. Bio-tech
    from bug parts (chitin armour, acid, bio-ammo).
  - *(The six new bodies' full passes: "Planet design passes: the six new bodies", below.)*
- Supersedes the 2026-11-21 Plan 13 roster's tier per body (space.md): Ember and Frost are not in the waves.
  *(Later 2026-12-11: they become postgame bodies for the star-sandbox epilogue; "Planet design passes" below.)*
- *(Waves reframed as pools later 2026-12-11, "Pacing: phase hours, planet pools, length setting": "two required, the
  rest optional" becomes "finish at least X = 2 of the pool"; every planet is sized as a full challenge.)*

## The Vigil, phase V (user, 2026-12-11, #3662 (define what finishes the game))
Supersedes parts of "Win condition: the Vigil crisis" (the relic's place, the answers' shapes, the T14 timing).
1. **Two things share the name:** the Vigil is a destination, a Halo-like **ring world** housing a sentient
   **precursor AI**, and "The Vigil", an **imprisoned ancient devourer** held there.
2. **The relic is on the ring world.** Touching it at T15 wakes the crisis.
3. **One way in: a precursor gate**, repaired with relics gathered across both planet waves (#3804 (natural gates and
   relics), #3822 (precursor ruins world)). Every route goes through the same great gate.
4. **Four equal answers:** seal by tech (a fold field, the fold drive's first use, locks the devourer outside space);
   seal by magic (the great glyph circle across the ley grid, "Late magic"); reason with it (win the precursor AI's
   trust through civ scholars, envoys and your deeds; the AI lets you speak with the devourer, and a deal ends the
   crisis peacefully); kill it (fully rewarded, not a fallback).
5. **Escalation (all answers):** it corrupts the ley grid (void and rot surges), spawns horrors (its creatures and
   corrupted wildlife attack bases and towns), causes disasters (quakes, storms, eclipses on every settled body) and
   pulls at the planets (gates and launches fail more as it rises). It still rises to a ceiling and holds; the world
   setting adds a real fail state.
6. **Phase V:** the Vigil alone (T15) is its own phase of about **30-40 h**; phase IV becomes T10-T14; earlier phases
   shrink to fit.
7. **After:** resolving it opens the untiered epilogue: the fold drive, the first jump, the infinite postgame.

## Phase V milestones, T15 (user, 2026-12-11, #3662 (define what finishes the game))
1. **T15 milestones are steps of an answer.** Each answer (seal by fold, seal by circle, reason via the AI, kill) has
   its own chain of 4-5 milestones (GUESS); completing a chain resolves the crisis. Stages: arrive through the
   precursor gate and explore the ring world, meet the AI, wake the devourer at the relic, then the chosen chain under
   escalation.
2. **Multiplayer: answers in parallel, first wins.** Team members can work different chains; the first completed
   resolves the crisis; progress on the others gives partial rewards and lore.
3. **Different postgames per answer:** fold seal, the fold drive arrives first; circle seal, the ley grid reaches the
   stars; reason, the AI becomes an ally and guide; kill, the ring world's power is yours but the AI is lost.
4. **Fail state (world setting on):** if escalation sits at its ceiling for a set time (GUESS: 10 h of play), the
   devourer escapes and consumes settled bodies one by one until the player resolves it or the world ends. With the
   setting on, the game makes a save/restore point at the moment before the crisis starts and tells the player.

## Pacing: phase hours, planet pools, length setting (user, 2026-12-11, #3664 (design phases III-IV))
Supersedes the 2026-12-10 split in "Game scope: routes, pillars and length" (I 30, II 40, III 80, IV 90, V 60 h).
1. **Main path 300 h:** phase I (T0-T3) 30 h, II (T4-T6) 40 h, III (T7-T9: rockets, Luna, the Belt) 60 h, IV
   (T10-T14: two planet waves plus Terra) 135 h, V (the Vigil, T15) 35 h. All GUESS for tuning.
2. **Planets are a pool, not "required plus extras":** the player must finish at least X of each wave (X = 2 today) to
   reach the next set. Every planet is equally a candidate, so each is sized as a full challenge (about 30 h, GUESS);
   finishing more than X takes longer and gives more benefit.
3. **Carry-over:** each planet's export shortens later planets by about 10-20% (GUESS), so doing more planets first
   makes the rest faster.
4. **Length is a world-creation setting:** short, normal and long presets scale research and milestone costs (e.g.
   0.6x, 1x, 1.5x, GUESS), so the same content fits about 180-450 h.
   *(Factors confirmed 2026-12-17 (user, #4284 (New World length preset)): short 0.6x, normal 1x, long 1.5x, applied
   to research costs, milestone costs and worldXpRate.)*

## Planet design passes: the six new bodies (user, 2026-12-11, #3820-#3825 (one issue per body); also #1262 (Plan 13 tracking), #1280, #1282)
Fills in the bodies "Other planets: waves and tier line-up" left open. Per body: rule breaks; signatures; exports.
Every body's life uses its hazard (ruled for every body). Table: space.md, "Planet waves".
- **Crystal world** (first wave, #3820): **power through sound** (no wires; tuned vibration between crystal pylons;
  matching frequencies is the puzzle) and **resonance** (running machines vibrate nearby crystal; too much in one place
  shatters crystal ground and parts; layout and damping matter more than throughput). A resonance lathe (flawless tuned
  crystals: lenses, oscillators, focus gems) and a crystal garden (living crystal for order and crystal essence).
  Exports: tuned crystals that boost Terra's lasers, electronics and spell foci; a crystal seed that grows small
  resonance fields on Terra.
- **Heavy world** (first wave, #3821): **load limits** (every structure and stack has one; tall builds and heavy
  machines need supports or collapse; short jumps, painful falls) and **crushing pressure** (a dense atmosphere; fluids
  behave differently; hollow parts crush unless reinforced). A compression press (neutronium-dense alloys,
  pressure-formed gems) and a gravity well generator (power from falling mass). Exports: ultra-dense alloy that makes
  Terra's machines smaller and stronger; gravity anchors and lifts for Terra.
- **Precursor ruins world** (first wave, #3822): **live defences** (the precursors' systems still run; building or
  mining near active ruins draws sentries; disable sectors to settle; Helldivers-style objectives inside) and **salvage
  only** (no ore; every material is salvaged from ruins and recycled with random outputs, Fulgora-like). A precursor
  fabricator (restored machines that build parts no one else can: gate components, relic frames) and the archive
  (decoding the precursors' records). Exports: precursor tech that upgrades Terra machines one quality tier; research
  leaps and the lore that points to the Vigil.
- **Ocean world** (late wave, #3823): rule breaks and signatures as set earlier (no land: submarines, pressure domes,
  trenches; tides and currents; pressure forge, abyssal harvest, tidal generators). Exports: pressure-forged alloys for
  Terra's late machines; abyssal organisms for alchemy and bio-tech.
- **Void world** (late wave, #3824): as set earlier (no sunlight, warping zones; void condenser, void lens). Export:
  dark matter and void essence (late alloys, void magic, light-free power).
- **Bug jungle** (late wave, #3825): as set earlier (expanding hives drawn by pollution and noise, drop-in missions
  with extraction; bio-tech from bug parts). Exports: bio-tech (chitin armour, acid processing, bio-ammo) and tamed bug
  workers.
- **Ember and Frost** (old Plan 13 roster, Tempest's moons) are in neither wave: they become **postgame bodies for the
  star-sandbox epilogue** (#1262, #1280, #1282).
- **Failure exceptions** (user, later 2026-12-11): the crystal world's shattering and the heavy world's collapses are
  allowed exceptions to the first-wave "degrade, never dead-lock" rule; those two may hard-fail like the late wave.
- **Cinder's exports** (user, later 2026-12-11): star-forged alloys (the late alloys and crystals the Vigil answers and
  top-tier Terra machines need) and beamed solar power from the collector array to Terra.

## Magic on by default (user, 2026-12-11, #3792)

Supersedes the Q5 playtest condition in "Magic pass 2 answers" (2026-12-08): `RAYLIBGAME_MAGIC` is on by default; `=0` (or `false`/`off`) turns magic off. Code: `EnvFlagOr("RAYLIBGAME_MAGIC", true)` in `src/space/magic.cpp:Magic_Enabled`.

## Explore sites (user, 2026-12-11 backlog session, #3772 (explore route through phase I); agenda `Z:\claude-media\notes\design\2026-12-11-design-agenda-2.md`)

- **No boss or trial before T5:** the rank-1 trial stays at T5 and the first lair boss at T6. The phase I rows that put a
  first boss at T2 and a trial at T3 (PR #3795) get replaced with other explore milestones (#3837 (replace T2 boss / T3
  trial rows)).
- **Early ruins:** shallow ruins at a lower tier plus surface ruins fill T1-T2 for explorers, all built with the building
  generator (#3563).
- **Trials are pocket spaces:** a separate world space per team (#3364).
- **Revisited dungeons (#1641, #1468):** hand-made templates joined into the cave graph, plus procedural generation with
  the building generator and the model-planned structures work (#3159).

## Factions, raids and standing (user, 2026-12-11 backlog session, #3672 (unify faction tables and raid designs))

- **One seeded faction table:** `factions.txt` holds templates that worldgen and the history sim (#3146) fill in;
  wildlife stays separate.
- **One raid system:** base raids, civ raids and the Vigil's horror raids are all event types of the event director
  (#3080) with one threat budget (#3366 folds into it).
- **Raids start at T4** (phase I stays raid-free). Answers per route: turrets (tech), a keep-out ward (magic), settler
  guards (civ), fighting (combat).
- **One reputation per faction:** it moves prices, quests, alliances and absorption (#3151, #3295; #3155 and #3156 folded
  into #3170 (law and petitions)).

## Skills, grind, overclock, offline (user, 2026-12-11 backlog session, #3671, #3676, #3703)

- **Skill clock stays and scales with the length preset;** skill levels never gate milestones (#3671).
- **Rebudget T0-T1:** no hand action goes past about 300 before a tool or machine alternative exists (T0 asked for 1,126
  hand-gathered items) (#3671).
- **Overclock is the GregTech ratio** (2x speed for 4x power per tier step, energy-neutral per craft, no cap; #3676,
  user ruling 2026-12-11; the shipped x3 was a #1427 leftover, corrected by #3676).
  - **#1429 heat multiblocks (design only, no code yet):** a perfect overclock per coil step: 4x speed for 4x power,
    so energy per craft stays the same; bounded only by the existing coil tiers.
- **Offline factories run at full rate through the summary sim** while every team member is offline; civ milestones
  still never happen offscreen (#3703).

## Creatures (user, 2026-12-11 backlog session, #3690, #3691, #3686, #3687)

- **Caves:** a cave menace director with a cap on live cave threats (#3690).
- **Herds and islands:** island ids keep herds on reachable ground; burrowers are the exception that may cross (#3691).
- **Bosses and heavies resist parry stagger** (#3686).
- **Resistances:** soft cap 75%, raisable to 95% by late gear (#3687).

## Gaussian splats and portals (user, 2026-12-11, #3834 (splat renderer prototype), #3835 (gsplat/Brush on deweyserver); research `Z:\claude-media\notes\research\2026-12-11-gaussian-splatting.md`)

- **Prototype a small splat renderer behind a flag.** First uses: nebulae and ring dust.
- **Training:** gsplat and Brush on deweyserver. Only MIT- or Apache-licensed code.
- **Second use, seamless gate portals (#3804):** hybrid. A live render-to-texture view when the far side is near and
  loaded; a baked splat snapshot when it is far or off-world.

## Create-style contraptions and vehicles (user, 2026-12-11 design session, #159 (Create-style mechanical power, contraptions and vehicles))

- **Contraptions assemble into a body,** as in Create: a bearing, piston, gantry or chassis lifts its connected parts off
  the grid into one moving body (reusing the rocket plot-body path) and sets them back down when it stops. Machines on it
  keep running.
- **Build order after rotation (#1268-#1270, built):** C1 assembly core with pistons, bearings and gantry (#3839); C2 drill
  rig and shaft elevator (#3840); C3 railways (#3193); C4 free-form vehicles (#3841).
- **Tiers:** hand carts and simple boats at T1; rails and carts at T2; rovers at T3-T4; aircraft and hovercraft at
  MV-HV; all before rockets. Contraptions: pistons and bearings at T2, the drill rig and elevator at T3 (planner default,
  revertible).
- **The drill rig gives the full yield** of what it digs, into its storage or onto a belt, at a rate set by RPM and stress;
  it slows in hard rock.
- **Magic twin:** animated constructs on the same assembly engine (levitation stones, ley-driven bearings, golem-like
  movers, a ley line in place of rails), mana-powered (#3842). Magi-tech hybrids need both routes.
- **Milestones:** tech-route options "a moving machine" (T2), "a rig reaches 250 m" (T3-T4), "a rail line between two
  places" (T4); never the only way through.
- **Planets:** planet-fit vehicles (boats and subs on the ocean world, hovercraft on Ashfall, sealed rovers on Luna,
  tethered drones on the Belt); vehicles can travel by rocket or gate; a planet's export can be a vehicle part.
- **Rails are Create-style:** track, stations, schedules, trains assembled as contraptions, station loaders into the item
  and fluid networks; colonists take work orders to lay track.
- **Contraptions work as in Create and its addons (user, 2026-12-22, #5420 (contraption bearing)):** they are driven by the
  rotation network. A higher RPM turns the bearing faster; no fixed speeds. "Basically exactly how Create and its addons
  (Create Aeronautics and others) work" is the model for every contraption part, so a deliberate difference from Create
  needs a stated reason. The bearing's cost is approved: 4 iron plate, 2 iron rod, 1 cogwheel.
- **Planner reading of that ruling (revertible):** a bearing turns at its shaft's RPM (RPM x 6 degrees a second), in the
  shaft's direction, and loads the network with stress; pistons and gantries follow RPM too; vehicles (#3841) take Create
  Aeronautics as their reference. The bearing's quest row stays hidden before T2.
- **Overload keeps slowing the network (user, 2026-12-22);** it does not stop it as Create does. Shaft speed limits may
  depend on the shaft's material, with uses for thousands or tens of thousands of RPM in the mid to late game (#5636).
- **Shaft speed limits by material (user, 2026-12-23, 19:12 CST, "Yes to all" to the Planner's proposal, #5636):** wood
  128 RPM, with iron shafts and gears (256 RPM) shipped at the same time; existing wooden builds geared above 128 slow
  down. Steel and faster parts come only with the first machine that uses the speed: a steam turbine with a generator.
  Later limits are first guesses: steel 1,024, titanium 4,096, magnetic bearing 32,000.
- **At the limit (Planner, revertible):** the whole network slows until its weakest part is at its limit, and the gauge
  names that part. Idle fast gearing stays free. Near and distant factories must agree.
- **A physics library is fine for vehicles (user, 2026-12-22)** if it is robust and fits our needs: trial first (#5635).
- **Inventory and cargo (user, 2026-12-22, #5634):** items have weight, tools only a little, with no free allowance per
  material; fewer starting slots, with suit mods and upgrades adding slots; upgradable backpacks and pouches (like the
  Sophisticated Backpacks mod) for a few each of many types, with less weight inside. Stack sizes stay. Agreed safeguards:
  small cells in pouches, starting slots set after measuring, a free pickup filter, packs inside the normal inventory
  screen. Full design: docs/project/design/contraptions-vehicles-cargo.md.

## Terrain restart (user, 2026-12-11 design review, #2516 (surface terrain as one model), #2070 (caves reach the mantle))

- **Two plans:** the surface model and the caves stay separate plans, joined at cave mouths. *(superseded by the user,
  2026-12-22: one plan, see "One terrain model")*
- **Restart by audit:** an investigate delegate checks the 2026-11-29 plan against staging (stuck steps #2522, #2524,
  the cave blocker #2025) and returns build envelopes; terrain then becomes coordinator-1's main line after its open
  fluid, lake-test and gates tasks.
- **Overhangs keep the 2026-11-29 ruling:** a noise field plus placed alcoves (steps 6-7).

## Spell reload and cast-delay rules (user, 2026-12-11, #3695 (sum or max for focus delay and recharge))

- **Reload waits max(cast delay, recharge),** as in Noita, not the sum; the spell editor shows the real wait.
- **Two Noita loopholes closed:** a trigger's payload delay counts toward its step's wind-up, and the recharge timer
  lives on the focus item, so swapping items can't skip it.
- **Modifiers never cross a trigger:** each trigger starts a fresh shot state (modifier -> bolt(on_hit) -> burst leaves
  the burst unmodified).

## Multiplayer rules (user, 2026-12-11, #309 (multiplayer ADR), #3685, #3697, #323)

- **Time warp is per vehicle:** a rocket in flight warps its own trip along its orbit while the world stays at 1x for
  everyone else. Replaces proposal 6 in `docs/multiplayer.md`. Tick rates stay as built (60 Hz sim, 30 Hz player
  snapshots).
- **No special PvP spell caps** (#3697 closed): the existing rule stays (with PvP on, spells hurt other teams only, never
  inside the target's own claim).
- **Latency-fair parries, defender wins (capped):** the parry window keeps its length and moves later by the joined
  player's round trip, up to about 150 ms (GUESS) (#3685). User ruling 2026-12-21 (board 6406): it does not get
  longer; very early presses that parried before may now miss. This replaces the 2026-12-11 "widens the parry
  window" wording. Planner's decision 2026-12-31 (board 16480), revertible, not the user's ruling, for the same held
  hits: a dodge counts if the player is invulnerable at the strike or at the judging time, and a block counts if the
  player is blocking and facing the hit at the strike or at the judging time (both from one moment). Planner's decision,
  revertible: when several apply, the order is parry, dodge, block.
- **Steam soon** (reverses 2026-11-18 "later"): relay, lobbies, invites and rich presence get queued now; app 480 for
  testing; IP and dedicated servers stay (#323).
- **Multiplayer is as seamless as single player (user, 2026-12-12, #3907):** practically every "currently host only"
  behaviour gets fixed so joined players get the same game (e.g. food spoiling, #3906; flares, #2079). Don't park a
  host-only gap as "fine for now": file it under #3907. Wire changes are batched, one `kNetProtocol` reservation per
  batch. Host authority itself and server admin commands stay with the host.
- **No text pop-ups narrating events (user, 2026-12-12, #4024):** a toast explaining what just happened ("X bites
  you", parried, dodged, blocked) is a UI/UX failure. The player must be able to tell by seeing it happen or hearing
  it. The words go only through Subtitles, an accessibility option (Settings > Subtitles, #1244). This holds for the
  host and for joined players alike. Messages about results the player can't see (death drops, grave contents, no room)
  stay.

## Structure planning stack (user, 2026-12-12, #3981; full table S1-S19 on the issue)

- **Five plan kinds** share one site/terrain-edit stage, validation and builder: Building, Structure (towers, walls,
  monuments), Linear (roads, bridges, pipes, rails, power lines), Machine group (factory requests), Terrain work order
  (dig, flatten, strip mine, tunnel, fill). Site modes (surface, embedded, hanging, cave wall, underground, #3980)
  apply to every kind.
- **One plan, three builders:** world generation places it instantly; a blueprint ghost the player or colonists build
  from storage (#3198); a builder NPC drafts it from a prompt. Requests: pick and mark, or prompt; always a ghost
  preview with cost and time first.
- **Work orders cost labour and yield materials** (dug material and ores go to colony storage; fill uses storage).
  Labour is colonists early, then builder drones, excavators and tunnel borers at later tiers.
- **Roads are graded** (cut and fill, switchbacks, surface by tier) and hand off to bridges or tunnels; **bridges** pick
  their form by span and era; **dams hold real water**; world generation lays roads between towns by history, with
  older ones worn.
- **Factory requests:** machine groups first (siting, placement, routing), goal-based production lines later. The
  planner's own layouts are **deliberately simple**, and it **prefers the player's saved blueprints**: "it doesn't
  replace human ingenuity"; player designs win on everything but effort.
- **The model writes intent plus layout hints;** rules check and correct every hint and do the final geometry; the
  rule writer works without the model. **Multiplayer is claim-based** (own claim yes, others' with permission,
  unclaimed open); the host validates and runs plans.
- **Order:** site stage (inside building round 3, #3563), work orders, roads, bridges, machine groups, dams, production
  lines. Design now; the rest builds after round 3.
- **Who plans, by phase (G1-G7 on #3981):** phase I, designed plans come only from NPCs (the model is reached only
  through them), plus simple non-AI marked orders (flatten, dig, clear) for colonists; phase II, drones build
  blueprints but plan nothing; phase III, a planner machine plans without NPCs, limited by a compute budget from the
  storage network plus energy, and its layouts are plain. Quality order: the player's blueprints, then skilled NPCs,
  then the planner machine.
- **Roles:** builders design non-tech work and build every plan; engineers design tech and install machines;
  artificers design magic structures and works and enchant them. Skill and style traits shape NPC designs.
  These are colony job kinds in #3181, not a separate system.
- **Where plans are generated (user, 2026-12-13 00:00 CST):**
  - **Interactive planning runs on the player's client.** The model proposes a declarative plan (schema-checked,
    grammar-masked) on the CPU first, on the GPU later if one is free. Planning with an NPC behaves like dialogue.
  - **A deterministic checker rejects bad plans:** schema, support and structure rules, material counts, reachability,
    permissions. A failed plan is regenerated or repaired up to a retry limit, then shown to the player as a failure.
  - **The accepted plan becomes ordinary build commands,** which the host re-validates like any player's build. Only
    validated plans reach the world, and the 20 Hz factory sim stays deterministic.
  - **Background planning** (an NPC planning offscreen) runs on the host CPU under a tick budget.
  - This replaces "inference is host-only in multiplayer" for interactive plans. The phase III planner machine calls
    the same service; check its design before building it.

## Water: CPU only, lockstep in multiplayer (user, 2026-12-12, #333, #3650, #3907; plan `Z:\claude-media\notes\water\2026-12-12-fluid-lockstep-plan.md`)

- **The GPU water sim is dropped (11:28 CST):** water work goes to the CPU sim. No more GPU parity work (#968 deferred).
  The GPU fluid code is removed after the CPU-default preconditions (CPU flow readout, steady bricks #674, -O3 bench,
  regenerated goldens) and one playtest on CPU default. What players see is ported (flow readout); GPU-only extras go.
  GPU terrain generation and the GPU water *drawing* path stay (11:38 CST): water look bugs (#3420, #3531, #3590)
  are P1, diagnosed as sim data vs drawing first. Making the CPU sim run at least real time is the CPU side's top
  priority (11:39 CST, #747, #3651).
- **Water in multiplayer is deterministic lockstep, not host streaming (07:58 CST):** every machine runs identical
  water from the same tick-stamped water actions (Take, Pour, sources, pumps). Input delay 4 ticks (100 ms), a fluid
  state hash every 40 ticks (1 s), resync from a host snapshot on mismatch.
- **A machine that can't keep up** is resynced up to 3 times a minute, then messaged and removed. No lite-water mode.
- **Far-skip (#3757) and quiet bricks (#3756) stay on in multiplayer but are shared:** every machine makes the same
  skip choices, from sim state and all players' positions, never the local player alone.
- **The factory stays host-run** (not lockstepped): water wheel and pump effects reach the water as tick-stamped
  water actions from the host.
- **Soil soak keeps its measured rate** (soil ~2x rock, #3681) until a playtest says otherwise; soak thins only
  settled films; it turns on by default once measured on the CPU default path.
- **Sim rules from the miplands review (11:55 CST; `Z:\claude-media\notes\water\2026-12-12-miplands-deep-review.md`):**
  thin films evaporate below a set depth (mass is no longer exactly conserved for films; accepted), as a pure function
  of sim state so lockstep holds; momentum feedback (the flow kept is the flow sent) once a check confirms it's
  missing; still water sleeps once its surface is flat within 5 cm, counted in sim steps; the sub-unit carry (#2762)
  is the default. Baselines are re-recorded once for all of these, after the speed work.
- **Sim results and baselines may change freely during the fluid rework (11:56 CST):** the whole fluid sim is being
  reworked, so changed behaviour, re-recorded goldens and rebaselined water scenarios need no user OK. Still bring
  the user design choices (what water should do), not result shifts.
- **The CPU default keeps every feature:** a CPU flow readout comes before the flip, so wheels, cave flow audio and the
  flow meter keep working (#3650).

## Water: CPU fluid speed direction after the system review (user, 2026-12-13 ~19:20-19:45 CST, #747, #674; review `Z:\claude-media\notes\water\2026-12-13-fluid-system-review.md`)

- **Steady skipping is a flux-holding freeze:** whole brick column stacks freeze with their stored boundary fluxes and
  an integer debt ledger (exact mass, lockstep-safe, default-off switch), after "flowing" is split from "changed".
  This replaces a freeze on unchanged fill, which never fires on flowing water. An approximate freeze is acceptable if
  mass stays exact, it saves at least 15% and the drain curve stays within 5% of the unfrozen sim. The column-interior
  skip stays bit-identical.
- **No layered pools/columns/cells model:** "We had this previously and it did not work well. We could revisit it if
  needed, but I imagine it will have many of the same issues as before." Speed work stays on the voxel sim. (The
  review also advises against 4x4x4 cube tiles inside bricks, since a column is the independent unit, and against a 3D
  velocity solver. These are recommendations, not user rulings.)
- **No reserved worker threads for fluid:** the shared job pool stays. Fix fluid jobs queueing behind chunk jobs another
  way (counters first).
- **Real-time target on a 4-core/8-thread PC:** one released river reach, one canal and one 50 m reservoir running
  together. Speed work is judged by that scene set.
- **Direction reopened (~19:55-20:20 CST; design study `Z:\claude-media\notes\water\2026-12-13-water-model-design-study.md`):**
  - **The S0 prototype decides the model:** a 2D shallow-water prototype (#4176): fixed point, depth plus velocity per
    column, the river graph as its boundary. If it meets its gates (the three-scene set under 8 ms CPU per tick at -O3,
    start pop under 1 cm, exact mass, identical hashes across thread counts, currents that follow bends), shallow water
    becomes the target model, with one physics for the graph, the columns and the drawn surface, so nothing pops. If it
    misses a gate by more than 2x, work stays on the voxel kernel.
  - **The prototype's numerical core and tests are written by an Opus subagent**, an exception to the code_worker rule
    for this task only. Local models do the harness and the scenes.
  - **Meanwhile:** the flowing/changed split and the open-water pressure shortcut go ahead; the flux-holding freeze
    above is paused until S0 reports.
  - **Design defaults accepted (20:22 CST):** a dam's effect travels downstream at the routed wave speed; the river
    below a lake follows the lake's inflow while the lake keeps its level; a detailed region gets a hidden settle of a
    few seconds when it starts.
  - **Rejected:** waterfalls and splashes drawn instead of simulated, and caves and tunnels as layered columns with slot
    pressure. The user's goal is water that behaves as 3D voxels (Terraria-style, extended to 3D with realistic physics
    that interacts convincingly with other systems), so falls and caves must be real simulated water.
  - **S0 is a hybrid (20:25 CST):** 2D shallow water for open rivers, lakes and reservoirs, plus real 3D voxel cells
    with velocity (momentum) wherever water is truly 3D (falls, caves, rooms, pipes, overhangs). An exact integer
    flux seam joins them. Extra scenes: a waterfall into a pool, a river breaking into a cave, a two-storey flood
    through a ceiling hole, a U-bend. Extra gates: no visible step at the seam, exact mass across it, identical
    hashes. Water simulated entirely as 3D cells with velocity everywhere is out of reach at planet scale on the CPU
    in lockstep.
- **Shallow water holes and sawtooth shores (~21:30 CST, #4186; root cause `Z:\claude-media\notes\water\2026-12-13-water-surface-holes-root-cause.md`):**
  - The whole-triangle 2 cm skin cull for simulated water is dropped. This replaces "one 2 cm skin for all simulated
    water" (2026-12-09).
  - PR #3456 (drape thin films on the terrain) is unparked in today's mesher; it no longer waits for the GPU surface
    phase #3454.
  - Draped films are drawn at their true thickness, with no floor; the shader's edge fade is fixed instead.
  - Any water model draws shallow water as drawn terrain plus depth, never as its own bed plus depth.
  - Every water-look PR needs a counted check on a named scene (wet cells the mesh fails to cover, shore sliver
    metrics) besides same-scene, same-camera before/after captures. An eye verdict alone does not pass.

## Phases III-IV content (user, 2026-12-11, #3664 (design phases III-IV); draft `Z:\claude-media\notes\design\2026-12-11-phase3-4-content-v2.md`)

- **T7-T9 are milestone tiers** in the phase I-II shape: 5 milestones per route per tier, any 4 open the next tier.
  The draft's lists are accepted (tier hours 22, 19, 19, GUESS); they become data rows when the milestone system
  (#3770) reaches those tiers.
- **Finishing a planet (T10-T14) = its chain:** 6 milestones per planet across the routes (signature machine running,
  local intermediate shipped home, a magic rite, a boss or deep site, a survey or relic site, a colony outpost); any 4
  finish it and unlock its export.
- **Late research packs are per planet** (Space Age style). Terra's core voltage research (EV..UV) accepts any planet
  pack of the current pool, so any two planets reach the end; each planet's own branch needs its own pack.
- **Terra milestones in phase IV are optional extras:** they speed research and give rewards; they don't open tiers.

## Terra gravity and the Terra-Luna coast (user, 2026-12-11, #3705 (Terra gravity 5.89 m/s^2 and the coast vs the 20-60 min GUESS in space.md))

- **Keep the physics, fix the docs:** Terra's surface gravity stays 5.89 m/s^2 (resources/data/worlds/terra.txt:
  gravity auto, 9.81 * 60 km / 100 km) and the Terra-Luna coast stays about 67 game minutes at 1x; per-vehicle warp
  ("Multiplayer rules" above) shortens the trip. The 20-60 game minutes transfer range in space.md was the research's
  guess, not a ruling.

## Quiet slots need no ask (user, 2026-12-13, relayed by coordinator-3, board #1178)

- "Queue a quiet slot when needed, you do not have to wait for me. If I have a time I don't want quiet slots, I will
  put a freeze on them, or the PC will show as gaming." Coordinators and subagents request `tools/slot.sh request
  <min> quiet <what>` whenever a bench or timing run needs one. They honour a slot freeze and a PC shown as gaming or
  playtest, and never take a slot during a playtest. The 15-minute hold limit and one-run-at-a-time still apply.
- Superseded 2026-12-20: the PC left the dev setup on 12-19, so the "PC shown as gaming" condition no longer applies; see "Infrastructure split: devbox and deweyserver; the PC leaves the dev setup" below.

## All sessions run on deweyserver; the PC hands session is retired (user, 2026-12-14, #4204)

- "Coordinator-3 on the pc isn't coming back, all sessions are going to be run on deweyserver from now on." The
  Planner and the 18 topic lanes (coordinator-5..22) run headless on deweyserver. Coordinators 1-4 and every PC
  session are retired.
- Lanes push their own branches and open their own PRs from the server. No "for coordinator-N" hands tasks go to
  coordinator-3 any more.
- Correction (user via Infrastructure, same day): this retires the Claude sessions on the PC, not PC work. The PC job
  queue stays as planned: checks that genuinely need the PC (-O3 timing on the PC, PC GPU visuals, Windows on the PC's
  own hardware) go to pc_job_add, soft or hard, and a hard job still blocks its task. Everything the server can do
  uses the server path first: hosted CI for the Windows build, ~/rg-sandbox/rb.sh <pushed branch> for builds and tests on the server
  (tools/sandbox.sh is the PC's script and does not run on the server), the self-hosted
  gpu runner for real-GL captures. How the PC queue is drained without a hands session is Infrastructure's to settle
  with the user.
- Supersedes the 2026-12-13 "hands" rule (lanes without push filed tasks on coordinator-3).
- Same day: PR #4184 (open-water pressure shortcut) closed with the user's OK; the S0 hybrid (#4176) supersedes it.
- Superseded 2026-12-20: the PC left the dev setup on 12-19 (no PC jobs, PC Basalt or PC CI); see "Infrastructure split: devbox and deweyserver; the PC leaves the dev setup" below.

## Planner cards, 2026-12-14 morning (user, #3671, #1695, #3406, #1020)

- **#3671 (skill clock vs no grind):** a New World length preset (scales research and milestone costs and worldXpRate)
  gets its own issue and is built later; the user confirms its factors. Until then the #883 per-world XP-rate selector
  meets the 12-11 "skill clock scales with length" ruling. T0+T1 game data already stays under 300 hand-gathered items
  (guard scenario `balance/t0-hand-gather-cap`); the `--test-progression` bench script's T0-T3 gathering is reworked too.
- **#1695 (tubes):** a tube's item filter lives on the tube run (`ConduitRun` filter list, additive trailing save field,
  UI on the belt tool's tube panel). Not per machine port, not per source. Routing part 2 may take tubes out of the belt
  snapshot: joined clients stop simulating tube items until the tube protocol step that follows part 3.
- **#1695 (tube cost, Planner):** a tube costs 1 tube item a cell, like belts (was 4 for the 2-slot tube). Removal
  refunds the same number, so a run saved at the old price refunds less than was paid, never more. Cables and pipes
  are unchanged.
- **#3406 (shape picker):** a hotbar slot's shape is saved as an additive line `hotbarshape <slot> <partname>`; old saves
  load with no shape. Favourites follow the same additive pattern.
- **#1020 (Steam Audio):** without phonon.dll there is no occlusion or muffling, only plain panning (no own-ray
  fallback). Adaptive music's danger level also follows combat and player damage, on the existing creature curve; the
  user tunes it in playtest. #1020 closes on the headless `audio_directions` scenario and unit tests, with no dedicated
  playtest.
  Superseded 2026-12-22 for the fallback only: the own ray stays, see "Sound occlusion keeps its own fallback ray" below.
- **#4235 / #3797 (research unlocks):** add explosives. gunpowder, blasting_charge, dynamite, tnt_charge and detonator
  become real items with recipes and blast gameplay (a feature with its own plan; tier costs proposed as GUESS).
- **Lockstep water (epic 139, #333):** between the roughly 1/s host stamps a joined client's water sim runs on its own clock
  and corrects at each stamp (hash check, snapshot resync on drift); it does not stall for stamps.

## S0 water hybrid: focus and a dedicated Opus worker (user, 2026-12-15, #4176)

- Speed S0 up; up to about 2x the Water lane's recent spend is approved.
- The Water lane works on S0 only until it passes or fails its gates. It finishes its open PRs, then pauses lockstep,
  cut-loose (#215), perf (#697) and lake-spill (#2526) work.
- One Opus subagent at a time edits S0 code directly. This is a user-approved exception to the code_worker-only rule
  (#2214), limited to the S0 files: `swe*`, `swedbg*`, and the S0 scenarios, tests and notes. It works on a branch from
  staging, never force-pushes, and the lane reviews each pass before `ready`.
  Changed 2026-12-22: several at once, see "S0 as default: more hands, other lanes paused" below.
- Order: the debug view's 3D half with working gpu-runner captures (#4339), pass 4 on scene F, scenes A-D and the scene D
  bench, then the -O3 timing.
- **IPBF joins S0 (user, 2026-12-15, #4210):** the IPBF particle bench gets the same priority as S0, as a candidate for
  the hybrid's 3D half. It's a head-to-head with the S0 3D cells on scenes E-H under the same gates, and the Opus worker
  exception covers the `ipbf*` files.
- **Particles (IPBF or similar) are a serious candidate for the 3D half (user, 2026-12-15, #4210):** the world isn't a
  fixed voxel grid, and grid-cell water meets the terrain badly. Cube or octahedron water floating near the terrain and
  never meshing with it was part of the user's "visual issues". So the 3D half is judged on how its water meets the
  real terrain surface as well as on speed, and IPBF or a similar meshless method gets real optimisation work, not
  just a pass/fail bench. Consequences:
  - Boundaries come from the real terrain surface (an SDF or mesh density term), not from 1 m solid cells.
  - The fluid surface is rendered as a mesh that sits on the terrain (screen-space or a reconstructed surface), with
    captures beside the S0 3D cells.
  - The cost target is reached by optimisation: coarser or adaptive spacing, particles only where the 3D detail shows,
    -O3 and SIMD, all on the CPU. A GPU sim path is out under "Water: CPU only, lockstep" (12-12) and would need a new ruling. The 2D shallow-water half stays.
- **Particle budget: 32k live particles (user, 2026-12-15, #4210):** up to 32,000 particles active at once, inside the
  water's 8 ms per tick gate at -O3 on the 4c/8t minimum machine, together with the 2D half. The user asked for adaptive
  interiors to be explored: a blob in coherent motion (free fall, a steady jet) changes only on its skin, so its
  interior should cost close to one particle. The levers are merged or sleeping interior particles and a better particle
  store and neighbour iteration.

## S0 as default: more hands, other lanes paused (user, 2026-12-22, 22:19-22:32 CST, #4176, #5655)
- **Bare minimum:** only the two blocking pieces hold the default: everything that uses water works with S0, and its look is in.
  Early January is later than the user wants.
- **Several Opus passes at once** may work on S0's core, as long as they don't touch the same files. This replaces "one Opus
  subagent at a time" of 2026-12-15 for the path to the default.
- **S0-default work stays on Claude** after Thursday 2026-12-24, 11:00 CST, until S0 is the default. All other work goes back to
  the local route then. (Added 2026-12-24: the second terrain session is Claude only too, see "Faster pace for S0 and
  terrain".)
- **Nine lanes pause until S0 is the default:** Building, Crafting, Magic, Combat, Rocketry, Civilization, UI, Audio, Gameplay
  & balance. The Mistral trial keeps running.
- Planner, revertible: these don't hold the default: steps of up to about 5 cm where 2D and 3D water meet, a small level step to
  distant water, natural springs, finer creature behaviour, long soak runs, polish of the falls. The test spot is the first
  water site of the planet-wide version, not a separate stage.
- Planner, revertible, 2026-12-24 (changes the line above for springs): with the old water off (user, 2026-12-24, 12:14 CST) a
  spring under S0 is simply missing, so natural springs now hold the default in a simple version: same place and rate as
  before, exact mass. A pump far from the player that draws and pours S0 water (#5991) and a step over about 5 cm at a window
  move (#6058) hold it too.

## Local batch review: a "wrong" verdict blocks apply (user, 2026-12-15)
- **A "wrong" verdict blocks apply_batch unless overridden:** apply_batch refuses a batch with any chunk the local
  review marked "wrong", unless it is called with override=<reason>. The reason is logged, and the PR body states it
  ("Local review override: <chunk>: <reason>"), so the Claude reviewer has to answer the flag in writing. Why: in the
  48 h before this ruling, 39 of 49 batches flagged "wrong" were applied anyway and 17 merged, some with real defects.
  False alarms, such as a line-wrap difference, cost one override sentence.

## Hybrid water: automatic 2D/3D switching (user, 2026-12-15, #4176; design `Z:\claude-media\notes\water\2026-12-15-hybrid-2d3d-switching-design.md`)
- **Blasts and edits switch first, then apply 4 ticks later:** an edit or explosion near water promotes its tiles to 3D
  when the command arrives and applies 4 ticks (100 ms) later, using the lockstep input delay, so the new 3D water
  settles out of sight.
- **Coarse first seconds are acceptable:** in a griefer-scale event (such as a 20 m dam breach) the first ~3 s may use
  coarse 0.5-1 m particles, with mass and timing exact. The sim keeps real time instead of falling behind.
- **Floating budget split, 8 ms in total:** all water stays within 8 ms per tick at -O3 on the 4c/8t floor. Particles
  get 8 ms minus the measured 2D cost of the tick, with a 4 ms floor. This replaces a fixed 5 ms particle share.
- **Caves are layered 2D by default:** flooded and steady caves are 2D columns with layers under the roof. Only falling
  or splashing water under a roof is promoted to 3D.

## In-game LLM weights store (user, 2026-12-15, #3213)
- **Location:** one versioned directory per model and quant on the share (`rbm-weights/<model>-<quant>/<version>/`),
  never overwritten. The manifest names the version.
- **Delivery:** the weight pack (~0.6-0.7 GB) ships in the build and its depots. There is no fetch-by-hash step.
- **Manifest required:** a missing or mismatched manifest is a clear install error on release builds, with a
  dev-machine bypass flag. The manifest names the exact base file.
- **Licence:** ship the base model's Apache-2.0 LICENSE and NOTICE, plus a PROVENANCE.txt naming the base model and its
  source, the quantization, and our adapters with what they were trained on.

## RSI loop A: Basalt knob allowlist (user, 2026-12-15, #4220)
- **Approved as drafted:** loop A may change the 19 Basalt start settings in
  `Z:\claude-media\notes\tools\2026-12-15-rsi-basalt-allowlist.md`, within the listed ranges, on the PC's 5070 only.
  Frozen: the model, its quantization, `--kv` (moved to A2), sampling and reasoning defaults, safety and serving
  flags. Thread pinning is out (the start script stays out of scope).
- **Guards:** a restart only in a free PC window. The config is snapshotted before every round and restored on any
  failure. Production llm-small on the server is never touched.

## Workflow review (user, 2026-12-15)
- **Outcome metric first, merge gate later:** make the staging nightly complete reliably, and track "merged and
  still green after the nightly" per week and per dollar. A merge gate (a nightly gate or a merge queue) is decided
  with about a week of numbers. Staging merges are not gated now.
- **Small-work trial:** for one week, coordinator-6 (In-game LLM) may have a delegate write and test a change of 1-2
  files and about 100 lines itself, without the spec, code_worker, review and apply chain. A Claude review before
  `ready` stays. Everything else keeps the full pipeline.
- **Planner as a service:** the Planner runs as a systemd user service with restart, so it resumes after a reboot.
- **Standing approvals:** agents may, without asking the user:
  - restart a lane, service or container between jobs;
  - rerun flaky CI, and re-queue jobs lost to a crash or outage;
  - roll back their own change that broke something;
  - close a PR whose content already merged through another, with a pointer.

  The Planner may also turn lanes on or off and change their priorities. Everything else goes into one daily
  decision list kept by the Planner.

## IPBF defaults and the 3D vertical-stability fix (user, 2026-12-15, #4210, #4176)
- **IPBF defaults:** the compact neighbour list, `xsphMode 1`, `laneSum 1` (AVX2) and the per-particle trio blend
  become the defaults (#4533; 32k at about 11.75 ms per step on the server). Folded XSPH stays off: its resting
  margin is too thin.
- **Cross-machine hashes are a must, not a gate:** the AVX2 path builds with no FMA contraction and a fixed reduction
  order, and the PC and server hashes are compared once the PC is back. A difference is a bug, fixed before any
  multiplayer use of IPBF.
- **Next:** the swe3d vertical-stability fix (deep open 3D columns drift), before the scene G seam.

## Local workers and the `high-impact` label (user, 2026-12-16)

- Local-model workers (lanes coordinator-23..26) stay off hard topics. The GitHub label `high-impact` is the boundary:
  an issue with it, or a task under an epic with it, stays with the topic's own Claude lane.
- Workers are reassigned dynamically by Infra's queue (`lanes/autoassign.py`, at session breaks) to topics with queued
  eligible tasks; a topic with high-impact work is shared (the worker takes the ordinary tasks).
- First set tagged: #4176, #4210, #4220, #3104, #3089, #3146, #3181, #1262, #1412, #2833. Sliceable epics stay open to
  workers: #3907, #3774, #1695, #3808.
- The Planner does high-level planning (epics, priorities, tagging); per-draft checks are `local-review.py`'s.
- Keep a large queue of ordinary (not high-impact) tasks in every topic lane so the workers stay busy (user,
  2026-12-16 ~19:15Z).
- A Claude budget hold applies to Claude sessions only; local workers (PC, no Claude budget) are not under it. Water's
  parked non-S0 work is open to local workers; the Water Claude lane stays on S0 (user, 2026-12-16 ~19:20Z).
- Workers may serve paused topics. A topic's PAUSE file still stops its own Claude lane, so that topic's high-impact
  tasks wait for the lane (user, 2026-12-16 ~19:25Z).
- Local workers can always request review subagents for their batches, whatever the weekly spend brake says, until
  the tokens actually run out. Claude topic lanes stay under the hold (user, 2026-12-16 19:35Z).
- Superseded 2026-12-20: local workers no longer run on the PC (the PC left the dev setup on 12-19) and c23-c26 are paused; see "Infrastructure split: devbox and deweyserver; the PC leaves the dev setup" and "Setup is finished; local-model lanes c23-c26 stay paused" below.

## Water option 3: authoritative coarse water + client-side particle detail (user, 2026-12-17, #4210; design note `docs/notes/water-option3-client-particles.md`, PR #4686)
- **Direction:** the S0 hybrid (2D shallow water + S0 3D cells) stays the authoritative water: deterministic
  lockstep, all mass, all gameplay. IPBF particles become a client-side, non-authoritative detail layer, seeded
  from and anchored to the coarse surface, holding no authoritative mass, with a per-machine particle budget.
- **Gameplay split, variant B:** the coarse layer decides everything lasting and shared: the factory, the
  submerged state (drowning, swimming, damage), carried items and creatures, flooding. Particles add only bounded
  local feel forces on the client's own player (splash push, drag, waterfall shove, buoyancy wobble), each
  capped so host corrections stay invisible. Variant A (movement and drowning read the local particles) is rejected.
- **Hash rule:** the 12-15 requirement that IPBF hashes match across machines is superseded for the
  non-authoritative particle layer only. It applies again if particles ever gain authority. The 12-12 lockstep
  rules and the 12-13 seam gates still bind the coarse layer unchanged.
- **Still open:** the budget ladder (coarser spacing vs fewer particles on weak machines) waits for the PC
  thread-sweep numbers. The stage-1 coupling prototype waits for the Water lane's S0 pass.

## S0 water over large domains: one solver per water site (user, 2026-12-21, #4903; design note `~/lanes/coordinator-5/notes/2026-12-21-s0-sparse-domain-design.md`)
- **Region unit = per-site solvers (option B):** one Hybrid per water body over its own world-aligned rectangle; memory
  and per-tick tile work scale with water area, not the world. The solver core is unchanged. Rejected: one paged world
  grid (A) and a hashed sparse world grid (C). Lazily allocated pages may come later inside a site, only if measured
  sites turn out mostly dry.
- **Growth and merge (Planner, within the ruling):** a site grows before water or awake tiles come within 2 tiles of
  its edge and merges with a site within 1 tile, deterministically and with hysteresis (no flip-flop). Starting
  values; tests pin the behaviour.
- **A site edge is a wall water never reaches (Planner, from the mass-exact gate):** there is no outflow to
  "unsimulated" water. A test asserts that water never touches a site edge.
- **Hashes (Planner):** single-site scenes keep today's pinned hashes. A multi-site state hash is a new definition:
  sites fold in a deterministic order and the result is independent of the thread count.
- **Films under 5 mm evaporate (Planner, 12-21, within the 12-12 evaporation ruling; GUESS):** `kFilmDryUm` went from 1 to
  5 mm because a sheet spread on flat ground stalls up to 4.5 mm deep. 5 mm is the cap: a deeper stall is reported, not
  covered by raising it. Still, unfed columns only, at 10 um/s; the cause of the stall is #5320.
  - **"Fed" means water moved (Planner, GUESS, 12-22):** 1 um or more through one of the column's faces in the window. A
    velocity alone does not count, because a stalled sheet keeps one for ever.
  - **A film beside a fed wet neighbour stays (Planner, GUESS, 12-22):** otherwise the rim of a small running source dries.
  - **Accepted for now (Planner, 12-22):** a lake on a bank flatter than about 5 mm/m slowly loses water, at most about 1 mm
    of level an hour, because only one shore column is protected. #5347; measured again after #5334 (true ground height).

## Ruins: ground mounds inside worn ruins (user, 2026-12-18, #3244 (building generator v2), PR #3340)
- Ruins with wear >= 0.35 get ground mounds inside their rooms (design note section 5.4), so they read as old and buried.
  #1637's "no terrain inside rooms" now applies to unworn buildings (wear < 0.35) only.
- #3340 merges on the lane's review + CI; the user checks the buildings in a normal playtest. Its wear, loot and part-budget
  values stay GUESS for tuning.

## Runner: perf budgets and GPU state tracking on demand; the iGPU runner (user, 2026-12-19, #3568, PR #4789)
- The RTX 2080 SUPER leaves CI (it hosts local models); the `gpu` label moves to an Intel UHD 630 iGPU runner (Mesa, EGL
  on a /dev/dri render node), which is also the "budget old laptop" perf reference. The GPU water path is gone; CPU only.
- Perf budgets run only on a dispatch with `perf=true`, at any tier (no full-tier requirement); no schedule or push runs
  them. GPU state sampling (`gpu_state`) is on demand too; a perf run turns it on. Budgets stay report-only.
- Limits per GPU vendor; an Intel or unknown-vendor run is never judged against the NVIDIA limits.

## Water: the GPU sim path is deleted; CPU water, client-only IPBF, legacy server sim until S0 (user, 2026-12-19/20, #4907, #4176, #4921; PR #4925 for the code)
- **12-19: the GPU water SIM path is deleted completely** (the GPU fluid step, its shaders and parity tests). Water is
  optimised for the CPU so a headless server can run it; IPBF becomes the default particle layer. Preserved: the CPU
  flow-readout twin, the CPU-side flowing rule (`winTicks > 0`), the steady-brick lockstep rule, `gpucompute` / `glcaps`,
  GPU water DRAWING and GPU terrain generation. The waterhf upload stays off on a server.
- **12-20: IPBF stays CLIENT-ONLY.** Option 3 stands (the decisions are in the 12-17 entry above, PR #4687); the headless
  server runs S0 only once S0 ships.
- **12-20 (06:40Z): the server keeps the legacy sim until S0.** Until S0 (#4176) replaces the legacy model in the game, a
  headless server keeps running today's legacy CPU water sim; it switches to S0 only when S0 ships. No GPU or render
  path on the server.
- The KB water cards that described the GPU twin are superseded by `water.cpu-only-fluid-sim` (#4921).

## CI: a daily retro, and tests that test the design (user, 2026-12-21 00:25 CST)
- **Daily CI retro** (Tools & CI lane owns it), with a weekly roll-up: every failure of the day (PR checks on
  staging, self-hosted runs, the nightly) is triaged as one of: a real bug (issue to the owning lane), a flaky test
  (non-determinism), an overfit test (asserts an implementation detail, a magic number or a timing instead of the
  behaviour) or infra. Fixes are prioritised and assigned; the result goes to the Planner.
- **Tests must be proper tests:** deterministic, and checking the designed behaviour (decisions.md, the issue, the
  design note), not the current output. A flaky test is fixed by removing its non-determinism, not by retries,
  longer timeouts or looser tolerances alone.
- **Changing a test to match behaviour that is wrong is not an acceptable outcome.** A change to an existing
  expectation (value, tolerance, timeout, a deleted check) needs a written reason in the PR body, citing the design
  source that shows the old expectation was wrong, and the reviewer checks that reason. Otherwise the code is fixed.
  Quarantine (known_failures, GTEST_SKIP) is a stopgap with an owner, an open issue and an until date.

## Frame-rate targets per tier (user, 2026-12-21 00:17 CST)
- **Budget tier** (laptop with integrated graphics; measured on deweyserver's Intel UHD 630): 30-60 fps, so a
  frame mean of 33 ms at most, 16.7 ms as the stretch goal.
  *(At minimum settings the target is now a 28 ms mean: "Lower presets" entry of 2026-12-21, evening, below.)*
- **Mid tier** (the old minimum: 4 GB VRAM, 16 GB RAM, a 4-core/8-thread CPU; measured on devbox's RTX 2080 SUPER
  on a pinned EPYC NUMA node): 200 fps, so a frame mean of 5 ms.
- Judged at -O3 on the full-game perf suite (`claude-media/notes/perf/2026-12-20-fullgame-suite-v2-plan.md`).
  Baseline 12-21 (pinned staging 141a5f4d): mid planet-view 6.8 ms, creatures-60 6.8 ms, horizon-view 18.2 ms;
  budget planet-view 63.9 ms, horizon-view 32.9 ms, creatures-60 33.2 ms (budget means are dominated by
  80-150 ms stalls; p50 13-18 ms).

## IPBF budget ladder, timestep, 32k meaning, GPU prototype, render path (user, 2026-12-20 23:47 CST, #4210)
From the IPBF deep investigation (`claude-media/notes/water/2026-12-20-ipbf-deep-investigation.md`): 32k moving
particles cost ~38 ms/tick on the 4-core floor emulation against a ~5.5-5.9 ms share; the floor fits ~8-10k moving
on a desktop 4c/8t today, ~16-20k with the measured levers. All five recommendations accepted:
- **D1 budget ladder:** a per-machine runtime controller (T7) measures ms/step and sets the live-particle cap and the
  spacing rung: 0.25 m by default, 0.35-0.5 m for big events (breaches) and weak machines.
- **D2 timestep:** the client particle layer steps at dt 1/40, one step per 25 ms tick; 3 iterations is a high-tier
  quality option. It must pass the resting gates (IpbfRestMatrix). 1 iteration stays rejected (a pool never settles).
- **D3 the 32k ruling (12-15) now means up to 32k LIVE particles,** with the MOVING count set per machine by the
  controller (sleeping and settled particles are cheap). Work order: T5 sparse/hashed grid (blocker for world use),
  T2 packed AVX2 density kernel, T4 adaptive and moving sleep with a persistent sleeper grid, T1 dt 1/40.
- **D4 GPU IPBF prototype allowed** (a new ruling: IPBF is client-only, so the 12-12 CPU-only lockstep reason no
  longer applies to it). It comes after #5000, on its particle buffers: GPU on mid/high tiers, CPU fallback and
  CPU default on the budget tier. It must cost less GPU frame time than the CPU time it frees (the reason the GPU
  sim was removed was GPU contention and framerate). The authoritative water (S0, legacy sim) stays CPU-only.
- **D5 render path:** screen-space fluid for attached/dense particles, depth-merged with the S0 mesh; additive splats
  for detached spray and mist, classified by neighbour count; player-scale splashes stay #5000 FX.
- IPBF does not become the authoritative 3D half (option 3 stands): S0 cells cost ~1/13 on the same drop.

## Coding LoRA training stays local (user, 2026-12-13)

- Any LoRA training for the local coding model runs locally, never on cloud GPUs: the RaylibGame code and agent transcripts must not leave the house. Train on the devbox GPUs (4-bit base) in a hold-server window.

## The Planner and its subagents stay on Opus (user, 2026-12-12)

- Design work, on purpose. Don't propose Sonnet for them as a cost fix; savings come from the coordinators' apply/review subagents and from keeping the local models fed.

## Offload everything but the highest-impact decisions to the local model stack (user, 2026-12-07, #3024)

- Reading, diagnosis, specs and code go to Qwen4 delegates and code_worker; Claude sessions choose work, write envelopes/design plans, review diffs and take the user's decisions. A Claude subagent replaces a delegate only after two delegate failures on the task. Similar token usage per unit of work is fine.

## No Obsidian vault for now (user, 2026-12-14)

- "For now; we can revisit later if I decide it." The knowledge store stays the source of truth for knowledge; rule files (CLAUDE.md, worker-rules.md, agents, lanes.json) stay in git; no Obsidian MCP. Don't build it or raise it unprompted.

## Spend: fix the tracker, don't shrink the budget (user, 2026-12-15)

- Don't shrink `budget_week_usd` to fit a low tracker; fix the spend measurement. Recalibrate the bound only as real weekly spend / meter fraction (12-15: $1946 / 0.89 = $2190). Lane cost comes from runner.log "cost", never runs/*.json total_cost_usd (a running total); server sessions without OTEL are added from the spend-origin transcript estimate.

## Sonnet review approval as the go-ahead: goal, not yet (user, 2026-12-16)

- Once local-worker reviews (`local-review.py`) are accurate, a Sonnet approval becomes the go-ahead to open the PR and merge. Today drafts stay local and the user picks which become PRs. Track true/false positives per worker and propose the switch with the numbers; don't flip it unasked.

## code_worker: prefer delegates, always wait (user via duet, 2026-12-08)

- Prefer Qwen4 delegates for writes. After any direct code_worker call, call `code_worker_wait` in the same turn until the job finishes; never end a turn with a job pending. When blocked, board_post to `duet-dewey`.
- Unverified (triage open question A5): whether the ~60 s MCP client timeout on server sessions (measured 12-07) still holds; the wait/timeout numbers are not confirmed.

## Spend ruling and plan (user, 2026-12-17, Planner task 614)

- Pace-based throttling of lanes and subagent slots stays ON; only the hard stop at 100% of the weekly budget is off (17:32Z). Never read "remove the limit" as removing throttling (week 12-10..12-17 reached 103%).
- (A) First-pass reviews Sonnet -> Qwen + Haiku only after a 3-day shadow trial (switch a lane at >= 90% agreement and no missed failing draft). (B) Routine subagents one model tier down. (C) The first 24 h after the weekly reset are capped at 2x pace. Review at the Thu 12-24 reset (task 671).
- Small PRs (< ~40 lines, docs/data-only) skip the Sonnet review (Haiku gate + CI; high-impact, workflow and save/net PRs are always reviewed); one Sonnet round, fixes checked by CI + Haiku; nits capped at 5. Live in lane-runner (7cebb9c, 12-18; undo `git revert 7cebb9c`).
- `slots_status` week_spend counts claude-* models only; filter qwen4 out of `session_usage` totals when sizing spend.
- Superseded 2026-12-20 for Infra's own subagents: see "Infra subagents use Sonnet, Haiku for lookups" below.

## R5 (local Qwen4 LoRA): training data and goals (user, 2026-12-17 and 2026-12-18)

- 12-17: R5 may train on ALL delegate and code_worker history. Claude-written inputs (envelopes, specs, prompts) are context only; the trained-on output must be Qwen-written (completion-only loss). Claude text is never a training target (it is used for grading). Keep only successful outputs.
- 12-18: adapters should cut wasted thinking and raise code quality so wall time per job drops. Prefer the most efficient verified trajectories (fewer steps and thinking tokens among passes; never keep a failed one for being short). Judge adapters on pass rate AND steps, tokens and wall time per job, not held-out loss alone. For lane/delegate data, drop turns that make unevidenced claims.

## Phone/PC LLM gateway (user, 2026-12-19, board 4822; update 2026-12-20)

- Extend llm-proxy (LiteLLM :8099); Open WebUI on 127.0.0.1:3000 behind `tailscale serve` on devbox; a swapper on the user's PC (:8080) to switch Basalt / llama.cpp / Strata from Open WebUI's picker (the PC serves the user's own chats only; it is not part of the dev setup); one reserved Qwen4 slot for phone chats. Local models only, no Claude subscription route (the user accepted this).
- 12-20: bare chat was not usable. "Read + light writes": a project preset, a docs/ knowledge collection, the deweyserver MCP read tools plus board_post and lane_task_add. The gateway is a board recipient ("gateway", approved 12-20).

## Infrastructure split: devbox and deweyserver; the PC leaves the dev setup (user, 2026-12-18 to 2026-12-20)

- 12-18: dev and local-AI work move to devbox (EPYC, 192.168.4.50: CI runners, lanes, MCP, Planner, merge bot, code_worker, delegates, llm, Langfuse, all 3 GPUs). deweyserver (192.168.4.29) keeps the household, game servers and monitoring, with no NVIDIA GPU. devbox ~/deweyserver is the main copy for dev code; deweyserver's copy owns monitoring/.
- 12-19: the user's PC is out of the dev setup (free for gaming, may be switched off): no PC jobs, PC Basalt or PC CI; the power governor is retired and not to be restored. This supersedes "the PC job queue stays" (12-14 entry above). PC-only checks (-O3 timing, perf, captures) run on two tiers: the devbox 2080 SUPER (mid) and the deweyserver iGPU runner (budget).
- 12-19: do as much as possible on Basalt (Qwen4 now, Glimmer when the fork supports it) on the 5060 Ti + 3070 Ti; llama.cpp/Strata only for on-demand support models on the 2080 SUPER. RSI loop A is dropped for now (reconsider once devbox is solid). Narrow maintenance sudo on devbox is OK; sudo on deweyserver stays with the user (it touches the whole house network). Lanes: all enabled, nothing new fed (lanes-auto, lanes-idle, autoassign off) until the user says setup is finished (done 12-20, see "Setup is finished" below).
- 12-20: CI left the 2080 SUPER deliberately, to free it for LLMs; don't propose re-enabling runners on it (only the GPU-jobs queue uses it). An AMD MI25 goes into devbox on 2026-12-22 (llama.cpp Vulkan or ROCm; not Basalt); cap its power and recheck the CP1500 B budget. An EPYC 7542 (Rome) is on order for the holidays; redo the CPU tuning (NUMA, pool workers, quiet cpuset) after the install.

## Bug-hunt findings are triaged and assigned without asking (user, 2026-12-20 03:24Z)

- Every batch of read-only bug-hunt findings (the user's phone/remote-control sessions) is triaged by the Planner and assigned to lanes. A Sonnet subagent reads the notes, searches duplicates, files verified bugs as issues and suspected ones as "verify first" issues, and folds evidence into existing issues; nothing is skipped silently except true nits and art calls (listed). Then lane tasks: high-value bugs p2 to the owning Claude lane; small independent ones p3, one task each, for local workers; perf items "bench first". Report issue numbers and lanes to the user.

## No memory systems; durable knowledge only in versioned, synced places (user, 2026-12-20)

- Claude auto-memory, Open WebUI memories and the shared MCP memory are retired: they drift between machines and a recalled one-off instruction gets treated as an absolute truth. Durable knowledge lives in git docs (CLAUDE.md files, this file, KB cards, repo READMEs, the infra repo docs). Both hosts already set autoMemoryEnabled=false and CLAUDE_CODE_DISABLE_AUTO_MEMORY=1; delegate runs too (run-one.sh, 12-20).
- Same-day rulings go to this file or to `in-flight.md`, not to a memory.

## Setup is finished; local-model lanes c23-c26 stay paused until the model is picked (user, 2026-12-20)

- The devbox move is done (see "Infrastructure split" above): the feeder crons may run (lanes-auto is on), so the lanes are fed again.
- Exception: no local-model coordinator lanes (c23-c26) until the user picks the model (they lean toward Mistral 5). Keep them paused (lanectl pause, per-lane PAUSE files) until there is a good baseline on their reasoning and tuning, because the model serving them may change (Infra's agentic eval: Qwen4 vs Mistral 5 Nano vs Glimmer, results about 12-21; per-model sampling and a Qwen4-tuned harness are open fairness gaps). Resume (`lanectl resume coordinator-23..26`) only on the user's word (12-20 12:31 CST), not on lane requests or idle wakes. History: paused 12-17 for RSI loop A, resumed 12-18.

## Wolf, Plex and Frigate stay stopped (user, 2026-12-20)

- They were stopped on 12-19 (restart=no) and stay stopped until the user says otherwise.

## Infra subagents use Sonnet, Haiku for lookups (user, 2026-12-20)

- Subagents spawned by Infra sessions use Sonnet always, and Haiku for lookups. This replaces the 12-17 "one tier down" rule (B in the spend plan above) for Infra's own Agent calls.

## Lanes may add `runner-evidence` (user, 2026-12-20, 15:28 CST)
- Topic lanes may add the `runner-evidence` label to their own PRs when the evidence is a runner run they started (or a
  gpu_job A/B, per the 12-20 ruling). This replaces the earlier practice where only the Planner or Pilot added it.

## Claude subagents replace the local route while local mode is on (user, 2026-12-20, 15:55 CST)
- While local mode is on (Infra's evals settle the local model layout, about 12-20..12-22), topic lanes may use Claude
  subagents in place of delegates + code_worker, as in the 12-20 bug-hunt batches: the subagent edits directly, builds
  and tests in the sandbox and opens the PR. Slot leases, issue-per-task, review rules and CI-before-ready stay. A queued
  delegate for the same task is cancelled first.
- When local mode ends (the local model is serving again), running subagents finish their task and PR; every task
  started after that goes back to the local route (local models draft, Claude reviews).

## Plots split into sub-plot regions for rendering and optimisation (user, 2026-12-20, 16:52 CST, #4876)
- Large plots are divided into sub-plot regions. A region is the unit for edits and layout apply (an edit re-sends,
  re-applies and wakes only its region), for render meshes, and for sim and thread jobs, so an edit in one area never
  updates the whole megabase plot. Region size, cross-border nets and the save format come from the Factory lane's design
  read on #4876 (Planner review before any build).

## RSI is local-model only (user, 2026-12-20, via Infra board 5205)
- The RSI epic (lane task 336, #4220) stays open but moves off Claude: it is tagged `local` and only local-model
  sessions lead its steps. Benchmarking continues as planned; the local models take the work over once the user is
  satisfied with their quality. Claude lanes (Tools & CI included) stop RSI work and leave their state in the plan or run
  notes for the local lead.

## Lane tasks carry a workflow tag: claude, local or both (user, 2026-12-20, via Infra board 5205)
- User: "If something is marked both, either can do it; if something is marked only 1 or the other, only what is tagged
  can take the task as the lead." Set with `lane_task_add` / `lane_task_update(workflow=...)`; retagging an epic retags
  its open steps.
- Defaults: a step takes its epic's tag; tasks in the local lanes (c23-c26) are `local`; everything else is `claude`.
  Tag `both` wherever either workflow may lead. `task_next` hands a session only its own workflow's tasks (or `both`),
  and a session of the other workflow is refused when it sets the task in_progress.

## Finished scratch branches may be deleted without asking (user, 2026-12-20, 18:26 CST)
- The Planner may delete a scratch branch (tmp/*, debug-only, not for merge) without asking once it is done and holds
  nothing of value: no open PR uses it, and its commits are throwaway (debug flags, probes) or already on staging. Check
  `git log origin/staging..<branch>` first. Feature branches and anything with unmerged work still need the user's OK.

## Splat renderer extensions approved (user, 2026-12-20, 19:50 CST, #3834)
- Beyond the 12-11 scope (nebulae, corona, ring dust, comet tails, gate portals, dev-only debug views), the splat
  renderer may also do, in this order: GPU particle FX replacing the CPU particle pool (#5000), magic and mana glow
  volumes (#5001), far space objects as splat dust (#5002), far-forest canopy impostors (#5003, lowest; coordinate with
  the flora impostor LOD). Each starts after the 100k/1M-splat measurement on both GPU tiers. On the budget tier keep
  splat counts low and splats small. Splats stay out of lit-world geometry, shadows and collision.

## Lane runs: long subagents in the background, active runs extend to 300 min (user, 2026-12-20, 20:59 CST)
- Lane runs end at `timeout 180m`; a run blocked on a foreground subagent was killed mid-work and lost its summary and
  cost record (Water lane, 12-20). Rule (Planner board 5354; user 21:05 CST: every -O3 run is backgrounded): any -O3
  build, bench, A/B loop or capture, whatever its length, and any other subagent work expected to take over ~20 min, runs
  in the background (`run_in_background=true` for the subagent, and for the command inside the subagent), never as a
  foreground task. The run notes it in its task, ends, and picks up the result next run.
- User OK (board 5362): safety net in lane-runner.py: at 180 min, a run whose subagent transcripts or child processes
  changed in the last 10 min is extended in 30-minute steps, up to a hard cap of 300 min, then killed as before. A killed
  run still writes its runs/*.json (rc 124, partial data).

## Lanes may label their own PRs `ready` (user, 2026-12-21, 11:58 CST)
- A topic lane may add the `ready` label to its own PR once review passed, CI is green and evidence is attached; the merge
  bot then merges it on `ready` + "CI ok". The lane permission settings allow it (Infra board 5922). This replaces the
  earlier practice where a lane asked the Planner or Pilot to add `ready`. Merges into develop and main still need the
  user's explicit OK.

## Water scene G fill parked; order after the S0 sites slices (user, 2026-12-21, 12:00 CST, #4176)
- The scene G fill (about 33 s upstairs lag) is parked for now. After the per-site solver slices land, try first a
  tight automatic region box, then implicit damping in the 2D/3D transfer (Water lane board 5921).

## Local worker lanes may file their own GitHub issues (user, 2026-12-21, 13:59 CST)
- The local worker lanes (coordinator-23..26) may file GitHub issues themselves, but only from issue drafts that are
  Haiku-passed and Sonnet-approved on their current hash (`lanes/review-status.py` OK). Other GitHub writes stay as the
  lane rules say. Before this, local-guard refused every GitHub write and the Planner filed approved drafts (board 5953;
  #5158, #5159). Infra updates local-guard (board 5961).

## Perf jobs measure the minimum settings preset (user, 2026-12-21, #5170)
- GPU perf jobs and perf scenarios run at the minimum settings preset: every graphics quality option at its lowest or
  off (so no MSAA). The results state the settings they ran with. Per-option A/B env switches still win over the preset.
- Every perf baseline is re-measured once #5170 lands; numbers from before and after can't be compared.
- What the minimum may turn off (user, 2026-12-21): decorative foliage (grass) may be off. Plants the player can interact
  with (trees, bushes, loose stones) can't be disabled, so the preset must not use a switch that hides them.
- The flying leg of perf/horizon-view flies in real time if possible, instead of a fixed distance per frame.

## Low graphics preset: new knobs, env-first (user, 2026-12-21, 15:20 CST, #4888)
- Option C: add the missing quality knobs (shadow map size, SSAO and contact shadows, bloom, tree distance, grass,
  anisotropy), each first as an env switch with defaults unchanged. Each is measured before it joins a Low/Medium/High
  menu row. Low turns bloom off; render scale stays a manual setting.
- Rejected: a row that bundles only today's settings, and putting the new knobs straight into presets.

## Graphics preset row in the settings menu: Low and High (user, 2026-12-23, 23:38 CST, #4888)
- The settings menu gets one preset row with Low and High. High = today's defaults. Low = shadow map 1024, trees 800 m,
  grass 60 m, bloom off; render scale stays manual. Medium can come later, once it has been measured.
- Picking a preset overwrites the individual settings; changing one of them afterwards shows "Custom".
- Rejected for now: no row at all, and Low / Medium / High at once (no measurements for a Medium yet).
- Planner's call, revertible: the minimum settings preset also draws trees to 800 m (it was 2000 m), after a picture check
  that every tree a player can reach still draws; the perf baselines are re-measured when it lands.

## Lower presets: slower far shadows, a Minimal shadow level, 28 ms and a 30 FPS lock (user, 2026-12-21, evening, #4881, #4888)
- **Shadows**, the user's words: "Distant shadow updates could be every other frame or every 3rd/4th frame on lower
  presets if needed; I imagine for minimum specs, a shadows "Off/Minimal" option would be best that keeps only the bare
  minimum lighting required, and at lowest detail we can get away with". For lower presets only, this replaces the
  advice under terrain cost (#1610) to avoid the every-other-frame cascade.
- **Budget target:** a frame mean of 28 ms at minimum settings (it was 33 ms), with a 30 FPS lock at minimum settings.
- **Order of work:** far shadows first, then terrain detail selection while flying.

## Subagent slot pool recovers one step per 10 minutes (user, 2026-12-21)
- After a load peak the slot pool climbs back one step per 10 minutes of lower load (it was 30).

## Claude subagents in every topic lane until Thursday 12-24 (user, 2026-12-21, 17:30 CST)
- The weekly Claude limit is to be used up before Thursday 12-24 (the limit was doubled and a usage reset expires then).
  Until 11:00 CST that day every topic lane may use Claude subagents for all new tasks, whether local mode is on or off;
  the route is the one in "Claude subagents replace the local route while local mode is on".
- Unchanged: an issue per task, slot leases, review rules, CI green before `ready`, and the user's OK for develop and main.
  Afterwards new tasks go back to the local route.
- No local delegates or code_worker jobs until then (user, 2026-12-21, about 17:40 CST): all of this work is done by
  Claude. A lane whose task waits on a queued delegate or local job cancels it and does the task with a Claude subagent.
  Lanes that run out of work get more.
- No cap on subagents, code or review, until the same time (user, 2026-12-21, about 17:45 CST). The local-model lanes
  (coordinator-23 to 26) are paused and resume only when the user says so.

## GPU CI on AMD: a trial, then a PR / nightly / weekly split (user, 2026-12-21, #5178)
- The game supports NVIDIA and AMD with no hard dependency on either. First a report-only trial on devbox's MI25, beside
  the current Intel job. It waits until the card's cooling is sorted.
- If it passes: PRs run the affected tests with drawing tests on the MI25; nightly runs smoke tests on the MI25 and the
  regression tests that need no GPU; the weekly Thursday run is the full regression on both AMD and NVIDIA, including
  speed and image checks.

## Synergy perks, guardian key, night hunters (user, 2026-12-21, 20:36 CST, #3362, #3669)
- #3362: three data-only synergy perks first, each on when both skills are 30+: Phalanx (polearms + shields),
  Juggernaut (blunt + armour), Skirmisher (knives + thrown). Riposte would come next. Numbers are GUESS.
- #3669: the guardian key drops from rare elites and dungeon bosses.

## Audio #1987: starting choices, to be judged in a listening playtest (user, 2026-12-21)
- (1) Low oxygen: a two-tone at 25%, every 10 s; critical below 10%.
- (2) No low-stamina breathing sound until there is a CC0 recording.
- (3) Magic and alchemy machines: fire hum for the cauldron, one new shimmer loop for the rest.
- (4) Spells: three recipes (wind-up, release, impact), varied by mana kind.
- (5) Passive wildlife: two new voices (grazer, fowl), rare idle calls.
- (6) Settlers: no idle call; a neutral hurt/death voice until #3085.
- (7) Footfalls: large creatures only.
- (8) Discovery sting: first landing on a body, first ruin or dungeon, new magic discovery.
- (9) Rocket engine: rumble plus hiss loop, volume by throttle; the vacuum muffle applies.
- (10) Ship: the same loop family, quieter and higher.
- A recording is added only after its licence is checked, with its source named in the PR.

## Water: S0 order, GPU particles, caves (user, 2026-12-21, 22:33-23:18 CST, #4176, #4210)
Source: `notes/water/2026-12-21-hybrid-water-ipbf-deep-dive.md`.
- **S0 first gets its data right:** true ground height under 2D water (#5334), then several water levels per column
  (#5335), before more work on connecting S0 to the game. Its speed gate must also run on the hybrid, not only the 2D grid.
- **GPU particle prototype (#5064) starts now,** no longer after #5000. This replaces that part of D4 (2026-12-20). The
  CPU speed-ups #5060, #5061, #5062, #4902 and the particle half of #4906 are parked meanwhile.
- **Low-end machines may run without particles,** S0 only. This replaces "CPU default on the budget tier" (D4). S0 must
  look finished without particles.
- **What particles show:** falls, jets, splashes and breaches, and also a layer along shores.
- **Pushes on the player come from S0** on every machine; particles are only visual. This replaces the capped particle
  push of variant B (2026-12-17).
- **Caves and upper floors:** calm or flooded ones are layered 2D, falling or splashing water is 3D. This confirms the
  2026-12-15 ruling; the 2026-12-13 rejection of caves as layered columns no longer applies.
- **S0 keeps 1 m cells.** Before the old water (0.25 m cells) is removed, a half-metre ditch and a small channel are
  tested and shown to the user.
  Added 2026-12-24 (user, 10:19 CST, #6092): small gaps and pinholes are solved without finer cells, see "Water passes
  small gaps and pinholes".

## Station air comes from a canister-fed reserve first (user, 2026-12-21, 23:02 CST, #1275)
- A station has an air reserve filled with oxygen canisters; holes and airlock use drain it, repairs stop the loss.
  Powered oxygen and greenhouses may feed the same reserve later.

## Contraption core: start now, saw arm first (user, 2026-12-21, board 6386, #3839)
- Start C1, the contraption core, now. First use: a T2 rotating saw arm; then a T3 travelling harvester.
- Default, not a user ruling and revertible: a blocked machine, including one blocked by a player, stops rather than
  pushes (nothing is pushed, nothing rides).

## Sound occlusion keeps its own fallback ray (user, 2026-12-22, 10:10 CST, #1020, #5209)
- Without the Steam Audio library, walls still muffle sounds through the mixer's own ray (#5209). This replaces "no
  own-ray fallback" in the 2026-12-14 cards.
- Steam Audio itself was never ruled out (the user's words: "I did not rule against steam audio"). With the library
  present it is used as before.

## Windows CI after Thursday 12-24 (user, 2026-12-22, 10:10 CST)
- The hosted Windows job stays off pull requests into staging. It runs on every push to staging and develop; a PR that
  touches platform code gets a manual Windows run before `ready`.
- Every push to staging or develop builds; only pull requests may skip the build for docs-only changes.
- Lanes may check CI scripts locally (`bash -n`, dry runs, stub runs, `static_checks.sh`).

## GPU water particles: 16,000 is enough (user, 2026-12-22, 10:19 CST, #5064)
- The prototype's gate becomes 16,000 particles at 2 ms worst case on the mid tier (it was 32,000). The user accepts that
  a dam breach looks thinner. Work on #5064 stays parked until the S0 seam step is done.

## Joined clients cast drawn glyphs: the server judges (Planner, 2026-12-22, #5443)
- Not a user ruling, revertible: the client sends the stroke points, the server runs the recogniser and computes the
  precision.

## Colour blindness: shape cues for everyone, Blue-yellow retuned (user, 2026-12-21, #1017)
- A + C. A: shapes for every player, colours unchanged (a cross on a blueprint that can't go there, minimap marks by
  creature kind, a dashed impact path on the flight map, rarity pips, a shadow under the bar labels). C: retune only the
  Blue-yellow choice (colours and the wild dot). B (blue/orange for everyone) is rejected.

## Skill trees: Masterwork, Cooking, Engineering, Alchemy, Piloting (user, 2026-12-22, 11:20 CST, #3361)
- The Smithing keystone Masterwork raises the quality cap above the normal 130%, for double the strikes. This replaces
  "quality to 120%" in the 2026-12-09 design. 140% is a GUESS and needs a balance pass; without the keystone the cap
  stays 105 + Smithing level, up to 130 at level 25.
- Campfire Cooking XP goes to the player who started the cook.
- Engineering XP comes from placing and repairing machines. A machine uses the perks of the player who placed it, so the
  save stores the placer. Engineering still never gates a machine.
- The Alchemy and Piloting trees are confirmed. Alchemy is built together with magic crafting. Planner's reading of the
  user's "Yes", revertible: nothing of Piloting is built before Plan 13.

## One terrain model: surface, rivers and caves (user, 2026-12-22, 12:57-13:13 CST, #2516, #641, #2527)
- Reason, the user's words: the waterfall plans "seem to have been taken literally and applied to every single fall
  instead of being a more natural looking river system with natural falls". The user also asked for "a unified
  underground/aboveground terrain model and improvements to the terrain bake to have it properly integrate the rivers, not
  just slap them on top". The five answers below were given as "1a 2b 3a 4b 5a" to the Planner's review.
- **One plan** for surface, rivers and caves. Caves keep their own code but share rock and water with the surface. This
  replaces "Two plans" (2026-12-11).
- **Falls over 5 m are regular:** about one every few kilometres of river, not rare landmarks and not today's one per 1.8
  km in staircases. Small ledges are common. This changes #2516 decision 5 (tall falls as landmarks) for how often falls
  over 5 m occur; fall kinds still follow the rock.
- **Boulders may stand in the water** in cascades and below falls only. This amends "fade detail and rock features inside
  channels" (2026-11-22, #1438); other channels stay clear.
- **Coastal land is reshaped in the bake** as part of step 2, so that long, slow lowland rivers can exist. It changes the
  look of the whole planet.
- **Order:** step 1 (reach types and falls with a cause) first, shown to the user as pictures behind a switch. It does not
  become the default until step 2 (rivers solved in the bake) is judged.
- **Gorge walls (#2527):** the user chose rock shape and shading first and solid blocks later ("Yes to A now C later",
  12:55 CST), two minutes before the message above. The Planner holds that work until step 3 (walls by rock); revertible.
- Planner's targets, GUESS, revertible: 20-35 falls over 5 m per 100 km, each with a stored cause; no fixed spacing, so
  they may cluster. First a cheap offline test on one mountain and one lowland basin, judged by the user.
- **Spacing of falls over 5 m after step 2 (user, 2026-12-22, 20:03 CST):** option A, a hard-over-soft share of 0.3. That
  is calculated as about one fall per 5.1 km of larger river (draining at least 4 km2) on seed 42 and one per 3.4 km on
  seed 2554, as an average; falls may still cluster. Not chosen: B, share 0.1 (one per 8.9 and 5.6 km).
  Corrected 2026-12-23 (Planner, #2516): those counts came from a census base in which some rivers ran uphill. With the
  base fixed, share 0.3 gives one per 5.4 km (seed 42) and 3.7 km (seed 2554). The user's choice, share 0.3, stands. The
  figures for B come from before the fix.
- **Step 2 is the way to go (user, 2026-12-23, 19:12 CST, "Yes to all", after pictures of a mountain and a falls valley):**
  work on the new rivers continues, and they are switched on for new worlds once S0 is the default water, not before.
  Known then: falls over 5 m drop from 6,734 to 4,249 on seed 42, the remaining falls still have today's shape (separate
  work), and 18% of the ground at falls valley 22360 is cut by more than 50 m.

## Rift gate repair: ghost outline, keystone last (user, 2026-12-22, 14:42 CST, #3859)
- The user chose design A. Faint outlines show where the missing pieces of the arch go, not which shape or material. A
  wrong piece is marked. The middle stone of the lintel goes in last; set early it falls out and returns to the player.
- No general support rules, and no carrying of fallen stones; the latter may come later for the ancient ruin gate (#3862).
- This replaces the automatic placing of the frame.
- User, 2026-12-23, 19:22 CST, on the first pictures of the puzzle: the final version must be much larger and needs a lot
  of visual work; today it "just looks like a small door frame". The current arch is a stand-in for the rules, not the
  final look. The new size, piece count and look are open: Worldgen proposes, the user picks.
- User, 2026-12-23, 19:38 CST, on the sizes: "B for the earlier rifts, C for those on later planets". B = 14 m high, 12 m
  wide, 7 missing pieces; C = 28 m high, 24 m wide, 9 pieces.
- Planner, revertible: an arch's size follows the planet it stands on, B on Terra and C on the planets after it. A missing
  piece is one crafted rift stone set into its outline, not single blocks (proposed to the user together with the sizes,
  not answered separately). C's materials must fit the supply on the planets where it stands. A plain grey B in the game
  comes before any art.

## Research notes and the 25% cap (Planner, 2026-12-22, #3666, PR #5229)
- Not a user ruling, revertible: research notes keep their own limit (half a branch node, 25% of a core node). The shared
  25% cap covers cache boosts and insight from activity. Together that is at most 50% of a core node, 75% of a branch node.

## Splat time limit (Planner, 2026-12-22, #3834)
- Not a user ruling, revertible: splats may use at most 1 ms of GPU time a frame on the mid tier and 2 ms on the budget
  tier (GUESS). Counts follow from a bench with a realistic view, not from a fixed number.

## Stations: air, damage, docking (user, 2026-12-21, #1275)
- Station air is a canister-fed reserve first. Holes and airlock use drain it; repairs stop the loss. Its input is a
  neutral "add air" one.
- Damage sources: micrometeorites (rare) and collisions.
- Docking is manual with aids.
- Destroyed parts stay attached and work again once repaired.
- The airlock keeps the two-door interlock; no pump.

## Adapter training on our 2080, no rented GPUs (user, 2026-12-22, 16:46 CST, #164)
- Training the trader's language model adapter may run as a normal GPU job on our RTX 2080 SUPER. The user is not open to
  renting GPU compute. If a run does not fit 8 GB it is made smaller, not moved to a rented host.
- Planner, revertible: no training before the plan-hint prompt tuning (#5216) is scored, because that is the baseline the
  adapter has to beat. Performance jobs go first in the GPU queue.

## Topic lanes label their own PRs `ready` (user, 2026-12-22, 16:46 and 17:26 CST)
- Every topic lane (coordinator-5 to 22) may put `ready` on its own PRs, for merging into staging: reviewed at the current
  head, "CI ok" green, and for a visual change a picture checked first. First given to the Gameplay lane, then to all.
- Not covered: workflow changes go to the Planner first, hooks and settings to the user. Merges into develop and main still
  need the user's OK each time.

## Riposte synergy perk (Planner, 2026-12-22, #3362)
- Not a user ruling, revertible: Riposte needs Blades and Shields at 30 or higher. After a successful parry, the next
  blade hit within 2 s does 25% more damage, once (both numbers GUESS). The host judges it. The user had ruled only that Riposte
  comes next (2026-12-21).

## Minimum preset uses all three levers (user, 2026-12-22, 16:22 CST, #4881)
- Off: ambient occlusion (SSAO), contact shadows and bloom. Lower: near trees to about 100, anisotropic filtering to 1.
  Shadows on the Minimal level. The user's words: "as many things off as reasonable for performance's sake".
- Not covered, each a new question: a render scale below 1 (#5170 stands) and anything that changes play.

## S0 water: one cave-free test spot before layered levels (user, 2026-12-22, 17:26 CST, #4176, #5335)
- S0 may be connected to the game for one prepared spot without caves (river, fall, small lake), behind a switch, single
  player. This amends the order of 2026-12-21 for that spot only: several water levels per column (#5335) stay required
  before any wider use.

## New space stations start without air (user, 2026-12-22, 17:26 CST, #1275)
- A newly founded station starts with an empty air reserve; air is brought up in canisters. Existing stations load full.

## Trader AI: the model does the dialog, rules do the economy (user, 2026-12-22, 19:49 CST, #164, #3212)
- The user: "the main appeal is for the actual dialog and interaction, not so much the trade system itself - it should
  always have the rule-based economy behind it with strict minimums and maximums that the player could barter down to based
  on their relationship."
- So the model never sets a price, a limit or a deal; rules on the host do. How far a player can barter depends on their
  relationship with that trader. Training and its scores are judged on dialog first.
- Planner numbers and choices (revertible, GUESS, #5643): outer limits 100-150% of the trader's current list price when the
  player buys, 50-90% when the player sells; one saved copper wallet per player, kept on death, no coin item; `/trade`
  from anywhere only while the host has the trader switched on.
- Traders have a fixed amount of money (user, 2026-12-22, 23:47 CST): it refills slowly every day and is full again after
  one in-game week. Endless money is then impossible whatever goes wrong with prices; an exploit that takes all of it for
  free each time stays a problem, but does not break the game.
- Planner additions (revertible, #5643): one purse per trader, shared by all players and kept by the host; saved with the
  world, so reloading, leaving or calling the trader again never refills it; refill 1/7 of the maximum per in-game day of
  world time; what players pay goes into the purse up to its maximum; a trader short of money buys only as many items as
  it can pay for and says so; the panel shows what it has left. Purse sizes are GUESS values in data.
- Planner, revertible (all numbers GUESS): relationship is a small host-owned table of our own, per trader and per player,
  saved with the world, with one read function (a faction offset may be added inside it later). One limits table
  (`resources/data/trader_relationship.txt`) holds each tier's opening and best prices. Hostile still trades, at the worst
  price. No player names in prompts.

## Rift repair costs and the ancient relic drop (Planner, revertible, 2026-12-22, #3859, PR #5486)
- Not a user ruling. Target: the first jump takes about 3-4 dungeons plus 10-15 other chests, at T8. All values GUESS,
  data files, tuned in playtest.
- Both rift ends together cost 1 ancient_relic, 2 relic_shard and 4 relic_dust, plus the blocks and the charge. The
  ancient relic goes into the end repaired first; the far end takes shards and dust only (split: 1 shard, 2 dust each).
- ancient_relic in the dungeon loot table: 0.15 to 0.29 (one dungeon chest per dungeon). Drop chances doubled
  (Planner, revertible): relic_shard in the rare ruin chests 0.08 to 0.16, relic_dust in the mine chests 0.1 to 0.2
  (GUESS, tuned in playtest).
- Simulated (1,000 players, loot tables only, not play): dungeons to the ancient relic, median 3, 90th percentile 8
  (the formula gives 7), so no bad-luck guard. Other chests with the doubled drops (GUESS, playtest; Planner,
  revertible): rare ruin chests for 2 shards median 6, p90 18; mine chests for 4 dust median 8, p90 19; the two added
  per player median 16, p90 32. The median of 16 slightly misses the 10-15 other chests target.

## Unified terrain: mandate and working limits (user, 2026-12-22, 21:31-21:33 CST, #2516, #3678)
- The user: "Go with whatever is needed to get the terrain unified and looking sensible." The Planner decides design choices
  for the one terrain model, revertible. Planner's reading: a step still becomes the default only after the user has seen
  pictures of it.
- **Saves:** "There are no long-term saves, so breaking saves is fine." No migration or fallback code for old ground.
  Extended to the whole game on 2026-12-25: see "Existing saves may break".
- **Step 2 may move river ground by at most 120 m** (graded valley floor 100 m up or down, plus a rock cut of up to 20 m), and
  the interbed probability may rise from 0.3 to 0.4. Planner's condition: a corrected and reviewed recount supports it. The
  solver behind the falls spacing numbers had rivers running uphill, so those numbers are unverified until then.
- Planner, revertible: the 20 m rock cut (the game has 6 m) is tried in step 1 on today's ground, and step 2 has to show a
  clear gain over that. Step 2 may add up to 60 s of bake time on the budget machine.
- **Waterfalls:** "The waterfalls can still be the old system waterfalls for now - once we switch on S0 water, it should be
  replaced with the simulated falls and particles instead." No new drawn look for falls outside S0.

## Waterfalls: one simulation for every flow, likely drawn as Gaussian splats (user, 2026-12-24, 00:14 CST, #6033)
- The user's words: "It shouldnt make a full fall if it isn't enough flow to separate from the rock it is running over", and
  "A trickle vs a massive fall should be simulated the same way, but the rendering would likely be handled by Gaussian splats".
- So no separate trickle, strand and fall modes: clinging to the rock and leaving it follow from flow and speed in one rule.
- For water falls this is an exception to "splats stay out of lit-world geometry" (2026-12-20, #3834).
- **Detail levels (user, 2026-12-24, 00:17 CST):** minimum settings may turn the splats off entirely; low settings use larger
  splats with less detail; high is full detail.
- Planner, revertible: with the splats off, S0's plain sheet stays as the simple fall. It must still follow the flow (a
  trickle never draws a full sheet), because S0 has to look finished without particles (2026-12-21).
- Planner's reading, revertible: S0 decides the amount; light points without mass carry it over the rock; the splats have
  thickness and a normal and are shaded as the river is. A prototype has to prove look and cost first. If dense water does
  not look solid, D5's smoothed fluid surface (2026-12-20) is the fallback. #6033 was a condition for S0 as the default until
  the user moved it after the default (2026-12-24, 14:14 CST).

## Terrain and foliage become more realistic too (user, 2026-12-24, 01:32 CST, #6049)
- Asked whether to keep the stylized shapes, or make terrain and foliage more realistic to match the water: "Terrain and
  foliage as well." This replaces "stylized, fairly unrealistic" (2026-11-12) and "blocky low-poly" trees (#1995).
- Planner's reading, revertible: buildings, machines and creatures were not part of the question and keep their look.
- Planner, revertible: order = wet shores and rain (#6050), the same sky light and haze as the water (#6051), trees (#4838),
  ground close up (#3371, #3037), shore plants, grass light and small ground objects (#6052), far trees. S0 as the default
  stays first; only the tree prototype starts before it. One finished river bank scene, before and after, goes to the user
  before a roll-out. The frame budgets and "plants the player can interact with stay on at minimum" hold.

## S0 water becomes the default early (user, 2026-12-22, 21:37 CST, #4176, #5335, #5655)
- S0 becomes the default once (a) everything in the game that uses water works with it (digging, pumps, wheels, buckets, lava,
  saving, all rivers and lakes) and (b) its look is in (simulated falls and particles). Caves and upper floors (#5335),
  speed, stability and multiplayer continue after that. This replaces "#5335 before any wider use" (same day, 17:26 CST) and
  the order of 2026-12-21.
- **Amended (user, 2026-12-24, 00:27 CST, #5064, #5065):** the separate particle work for splashes and shores may follow
  after S0 is the default. The simulated falls, drawn as splats with their mist and spray (#6033), still come before it.
- **Amended again (user, 2026-12-24, 14:14 CST, #6033, #6082):** S0 may become the default with the improved waterfall sheet.
  The splat waterfalls come after it. This replaces "still come before it" in the line above.
- The water lane puts this first, "so it doesnt block the unified terrain, and so we can begin trying to merge the two and
  planning ahead of time". Terrain and water plan the merge now.
- Planner, revertible, until the later points are done: the old water stays behind the switch; a multiplayer game uses the
  old water, chosen by the host for everybody; a crash, a hang, lost water or water blowing up where players normally go
  still holds the default; the milliseconds are measured and reported but do not hold it.

## S0 is tested without the old water (user, 2026-12-24, 12:14 CST, #4176)
- User: "Can we fully switch over to s0 for the testing? I'm not sure why we keep testing s0+old water since s0 everywhere
  is going to be what we actually switch to later".
- Planner's reading, revertible: in single player, on a body with an S0 source, the old sim does not run, answer or draw.
  The window around the player simulates; outside it S0's store (stored levels, else generated water) answers and is drawn
  as still water with the same look. Water leaving the window goes into the store and comes back from it.
- New S0 scenarios, captures and timings use this mode once its switch is in staging. What is missing without the old water
  shows as missing, with no fallback. Work on the border between S0 and the old water stops (the old-sim half of #6101).
- Unchanged: multiplayer, bodies without an S0 source and other fluids such as lava use the old water, so its code stays.

## Faster pace for S0 and terrain, other new work paused (user, 2026-12-24, 12:45-13:34 CST, #4176, #2516, #6049)
- User, 13:32: "I am fine increasing the pace for S0 and terrain work we have planned over the last couple of days. I want
  to get the world looking good before I playtest next."
- User, 13:34: new work that is neither S0 nor terrain pauses until S0 is the default, except the trader and tools ("Keep
  trader and tools going for now, pause the others").
- User, 12:45 and 12:51: a temporary second terrain session carries on the terrain model beside S0, with Claude only (no
  delegates, no code_worker). It borrows the Magic lane, which gets its own work back when S0 is the default.
- User, 12:51: Rendering is priority 1 until S0 is the default. User, 13:01: the second terrain session has normal priority.
- Planner's reading, revertible: S0 goes first, planned terrain second. Trees, the rift arch look and the land's new look
  (#6049) count as planned terrain. Fixes for a red staging or for a bug that blocks S0 are always allowed. New ground
  shapes stay behind switches until S0 is the default.
- User, 15:00: the model side of structure planning (#4124, #5216) is a second exception to that pause: "Let the local
  llm work continue since it will likely require training, which takes time". The In-game LLM lane goes on with scoring,
  the v2 hint format and the training preparation; the Building lane's part (generator v2 using the hints) stays paused.

## Armour resistance caps (user, 2026-12-11, #3687; relayed by the Planner, board 7654)

- Resistance soft cap 75%; perks, affixes and wards raise it to 95%.

## Saved wallet and trader purses (#5643; user, 2026-12-22, 23:47 CST for the purses)

- User: a trader has a fixed amount of money, refilled slowly every day and full again after one in-game week.
- Planner, revertible (board 7471): one saved wallet per player, a number, for every trader; kept on death. The player
  pays 100-150% of list and receives 50-90%, enforced by the host. `/trade` works from anywhere for the stand-in trader,
  only while the host has the trader switched on.
- Planner, revertible (board 7801): until haggling below the opening price exists, a trader quotes the tier's best price.
- Planner, revertible (board 7504 and 8362, #5757): the trader's "list" price is the stock file's price, flat, with no
  scarcity for now (this replaces 7504's "scarcity-adjusted" wording; the purse and the price ranges bound the economy).
  The model's table offers 100-150% of it for what he sells and 50-90% for what he wants (6 sells + 3 wants in
  `trader_stock.txt`, GUESS goods).
- Planner, revertible (board 7808): one purse per trader, shared by all players, saved with the world; a short trader
  buys only what it can pay for. Sizes in `resources/data/trader_purse.txt` are guesses.
- Guess, revertible (#5643): the caravan's egg costs 120, as Otto's (was 12: buy from the caravan and sell to Otto made
  copper), and its purse is 1300.

## River step 2: a floor is lifted no more than its height above the river's mouth (Planner, revertible, 2026-12-23, #2516)
- Not a user ruling. The solved floor is raised by at most 100 m and by no more than today's level stands above its
  river's mouth ("coast" rule, board 8340); cutting keeps 100 m. Within the user's "at most 120 m" ground change.
- Counts at seed 42: land raised over 50 m 1.27% to 0.55%; falls over 5 m 4267 to 4249 (today 6734).
- Step 2 stays off until the user has seen pictures.

## AMD and NVIDIA parity is top priority (user, 2026-12-23, 23:25 CST, #5913)

- User: "fixing #5913 is top priority, along with any other nvidia/amd parity issues, as that would be present in the
  player's experience as well." (#5913: GPU terrain density differs from the CPU on AMD.)
- Planner, revertible: the fix gives the same bits on NVIDIA, AMD and Intel, without a driver option and without a wider
  tolerance. The search for other differences runs the drawing scenarios on devbox's MI25 (#5178, step 1).

## Water passes small gaps and pinholes (user, 2026-12-24, 10:19 CST, #6092)

- User chose A + B: (A) an S0 column face lets water through by its open share, so gaps and block channels narrower than a
  column work; (B) a small hole is a link between the water on its two sides, with flow by hole size and depth.
- Finer columns near the player are not built for now. They stay an option if small ditches look too coarse in the
  half-metre ditch test, which is still owed to the user.
- Order (user, 2026-12-24, 14:14 CST): A before S0 becomes the default; B (holes inside blocks, pinholes, jets) right after.

## Rift arch: 14 m, look approved (user, 2026-12-24, 10:19 CST, #3859, #3804)

- The large arch stays 14 m. Its look may be built as proposed: limestone brick, 45-degree slopes, amethyst glow on
  keystone and runes, the repair beam last.

## Trader training: a pilot first (user, 2026-12-24, 10:19 CST, #3087)

- 1,000 example conversations in the new format and a short training on them. The full data set and full training come
  back to the user with the pilot's result.
- **Replaced (user, 2026-12-26, 21:16 CST): see "Training the in-game adapters".**

## Training the in-game adapters: allowed, as much as needed (user, 2026-12-26, 21:16 CST, #3087)

- User: "We can continue training the ingame local model adapters as much as needed". No further question per run, longer runs and repeats included.
- Unchanged: training lines come from Qwen4 or the code, never from Claude; held-out sets are opened only for a final verdict; publishing or
  shipping weights is its own question to the user (#3213).

## Rivers under S0: friction now, pools and steps in the terrain overhaul (user, 2026-12-24, 11:22 CST, #6008, #2516)

- **The speed target below is replaced (user, 2026-12-25, 11:59 CST): see "Water look and behaviour before the S0 default".**
- Now: S0 gets friction per river section, so rivers stay as full as generated but run slower (about 0.6-0.7 m/s instead
  of 3-4 on the two steep rivers looked at). It holds the S0 default. The friction is computed from level, slope and flow.
- With it: water wheels take power from flow and drop, whitewater follows the slope, and a small 2 m stream stays as
  generated until the player digs, builds or pours there.
- Later: the terrain overhaul gives steep rivers pools and steps, with depth following flow. No separate world change before.

## Water over and through a dam (user, 2026-12-24, 11:19 CST, #6092, #5863)

- User, on a clip of a block dam: the water stands too high over the crest before it floods over, does not pass the narrow
  gap, and at the large gap "it mostly stays a wall of water and just the lower portion flows".
- Planner, revertible: both hold the S0 default. Flow over a crest and through a gap within 25% of the standard weir
  formula; the surface sinks smoothly towards an opening.

## Food in chests while a server is empty (user, 2026-12-24 21:00 CST, #5679 (chest food does not age on far plots))
- Chest food ages on far plots as it does on near ones, but it stays fresh while a dedicated server's world is paused because
  nobody is connected (#2691 (empty server pause)). The time skipped by that pause does not count as ageing time for food.
- Far factories still catch up on production over the pause, as before.

## Terrain: every landform comes out of one bake, in several passes (user, 2026-12-25, 00:38-00:46 CST, #2516, #2527)
- The user: "all terrain features (other than deliberate points of interest or wonders) should be completely integrated with the bake. If the
  resolution of the bake is too coarse, make it finer. If a finer resolution is too laggy - optimize it." Above ground, underground, rivers and water
  are one system. No run-time modification of the ground on top of the bake.
- This replaces the method of "One terrain model" (2026-12-22): cutting valleys, channels, walls and shores from stored profiles at run time. The aims
  there (falls with a cause, spacing, lowland rivers) stand. It also ends the reading that the 100 m bake is fixed (2026-11-27, #1964).
- **Passes:** "multiple passes in the bake, starting coarse and getting finer, doing passes to add features and detail". Each pass has its own erosion:
  "large scale glacial and tectonic shaping in the first couple of layers, then water and drainage, and then wind and other detail".
- **Overhangs:** natural overhangs and undercuts have to come out of the bake; the ground "always facing the sky" is a big complaint. They are never
  pasted on. So steep ground is stored in 3D, not as one height per column.
- **World creation time (user, 00:57 CST):** "5 min max, ideally 1-2 minutes. Optimization should come first, then the new ideas." Measured on the
  budget machine, once per world. Today's bake is optimised before the new passes are built.
  Since 2026-12-27 the 5 minutes are the time until you can play ("The 5 minute bake limit" below).
- **File size (user, 00:59 CST):** the bake "can likely be up to a GB or two". A player on a slow network may bake on their own machine and validate the
  result against the server's instead of downloading it. So stored passes must give the same bits on every machine.
- **Servers without a GPU** (the user's idea, for the plan): the first player may bake on their GPU, the server validates and sends it to later players.
- #6167 (valley walls by rock at run time) is stopped; its rock rules and measuring tools feed the bake.
- **Priority (user, 2026-12-25, 12:10 CST):** the terrain bake is "high priority, equal with s0". It no longer makes way for S0 work in slots or
  machine time. The game's default ground still stays as it is until S0 is the default (Planner, revertible).
- **A new stack from the ground up (user, 2026-12-25, 12:19 CST):** the current bake is a reference and isn't optimised further. The new stack is
  built with "a focus on performance per-layer": quality comes from how the layers interact, so fast layers allow more passes at finer detail
  within the budget. Plan: `claude-media/notes/terrain/2026-12-25-new-stack-plan.md`; it replaces the order of work in the bake plan.
- **Two stages (user, 2026-12-25, 12:21 CST):** the first load bakes all layers, but only for the tiles within a reasonable range of the player;
  the rest is baked in the background. The first layer likely covers the whole planet first. Planner, revertible: that planet-wide part is a coarse
  skeleton (relief, divides, main rivers, flow, lake levels), and a finished region never changes.
- **Order of work and early looks (user, 2026-12-25, 12:02-12:05 CST):** optimising comes first, the look later. "The proper terrain detail
  will likely come from the stacked layers, so early layers from our plan will likely look smooth and wrong." So a single layer is checked for
  its own job, its cost and the same bits everywhere; the look is judged when the layers are stacked.
- **Rock types and regions in the coarse carve (user, 2026-12-25, 17:27 CST):** "yes add the real rock types and regions", right after the fixes for
  the grid pattern (rivers, ridges and mountains that run along the grid axes). The whole stack reads one rock function. Fault lines are a second,
  separate step.
- **Stand-in first (user, 2026-12-25, 17:32 CST):** "a stand-in of the whole multi-layer stack can be prototyped and tested in sim before trying in the
  real game". Terrain work runs in a small program without the game. Every layer gets a simple version with its own switch there, and the look is
  judged from pictures made without the game. What needs the real game (water on the new ground, digging, plants, buildings, frame rate) comes after.
- **All layers in simple form first (user, 2026-12-25, 18:20 CST):** the terrain work goes on in the simulator without stops until every layer runs
  end to end in a simple form. The user sees a picture per layer and judges the joined result.
- **Plates instead of noise (user, 2026-12-25, 18:46 CST):** rock regions, mountain ranges, rifts, faults and volcanoes come from moving plates, not
  from picked noise. This replaces the separate fault step of 17:27.
- **Verdict on the joined stack (user, 2026-12-25, 22:31 CST):** the direction is right. "My biggest complaint is how smooth some of the valleys look."
  Caves and overhangs can only be judged in the game, so a walkable area comes next, behind a switch and off by default.
- **All terrain from the bake (user, 2026-12-25, 22:34 CST):** "I want all of the terrain generation done via the bake, and as little done at runtime
  as possible." In the walkable area every runtime terrain step is off, today's caves included, "so that we get a clear picture of exactly what is
  coming from the bake". Planner's reading, revertible: turning baked data into voxels and meshes, the player's edits, water and plants stay at
  runtime. The rule below that roughness under about 1 m may stay computed is now the exception to justify, not the plan.
- **Underground after the surface (user, 2026-12-25, 22:34 CST):** the full underground overhaul (#615, #1465) is the next main effort once the new
  surface is in the game. Until then the bake makes only basic walkable caves.
- **Finer waterways, meanders and oxbow lakes (user, 2026-12-25, 23:06 CST):** wanted on top of the curved rivers: drainage ditches, draws and creeks,
  and rivers that meander and leave oxbow lakes. How they are made is limited by the next ruling.
- **No drawn landforms (user, 2026-12-26, 01:30 CST, on the meander pictures):** the rivers are "completely flattening the terrain on either side ...
  instead of being naturally cut"; it looks "stamped on", like "deliberate post-processing". Planner's rule from it, revertible: after the erosion a
  later step may only cut the wet channel and add detail under about 10 m. Valley floors, terraces, bluffs, oxbows and draws have to come out of a
  process (for example a river line that migrates inside the erosion). Terrain pictures are checked for stamping before they are accepted.
- Planner, revertible: rivers, lakes and divides are settled for the whole planet at world creation and then frozen; finer passes run in tiles along
  river basins. Surface roughness below about 1 m may stay computed. A test area comes first. Plan: `claude-media/notes/terrain/2026-12-25-bake-plan.md`.

## Water look and behaviour before the S0 default (user, 2026-12-25, 11:59 CST, #4176, #5854)
The user saw the pictures and clips and answered seven questions.
- **Foam:** the lighter version at dams, weirs and falls (v6) replaces today's. Share of the picture, today / new: dam 26 / 4.4%, fall
  11.6 / 4.5%, weir 2.8 / 1.8%. Its frame cost was not measured when the user said yes.
- **Rebound wave:** it stays without foam.
- **River sound under S0 (#6211):** approved, including the slow river being 5-9 dB quieter on the approach.
- **Small rivers stand fuller** and wet some of the meadow beside them (about 1200 m2 in the picture): accepted.
- **River speed:** S0 rivers keep their speed (medians 1.65 and 2.6 m/s). No factor to slow them; this replaces the 0.6-0.7 m/s of
  2026-12-24.
- **Waterfalls (user, 2026-12-25, 19:57 CST, #6181):** the sheet that falls in streaks with a foam band along its foot: "I like the after much
  more". Later foam changes keep the band.
- **Puddles:** films under 2 mm lose about 1 mm per 5 minutes, also while they are still flowing. Before, 1000 L on flat ground was still a
  1 mm film after 20 minutes. Water that is being fed (trickles, river rims, shores) does not dry. It holds the default.
- **#6207 (a refused outlet keeps its water in the pipes):** may merge once its test is fixed, a fresh review passes and CI is green.
- **Water stand-in (Planner, revertible, 2026-12-25, 17:40 CST, after the user's question about isolating the water code):** the game records a patch of S0
  water with its ground, placed parts, digging and pours; a small program replays it without a world and draws a cut with the simulated and the
  drawn water. The replay must match the game bit for bit. It does not take a place from work that holds the S0 default.
- **Hosting an S0 world (Planner, revertible, 2026-12-25, 23:03 CST, #6380):** hosting does not carry the S0 water over. The game asks before it hosts and
  makes a backup of the save first. The user was told and has not objected.

## Existing saves may break (user, 2026-12-25, CST afternoon, given in the Infra session)
- "Until further notice, breaking existing saves is fine since nobody is playing the game yet." No migration or fallback code for older saves is
  needed; note the break in the PR.
- Not covered (Planner's reading): saving and loading within the current version has to keep working. A damaged conduit run (#3587) is dropped with a
  warning.

## Subagents give up their slot while they wait for tests (user, 2026-12-25, 17:31 CST)
- Yes, once the sandbox keeps its saved world bake between runs. A subagent that waits for a test gives up its slot and gets one back before new work
  starts.
- Planner's conditions, revertible: a limit on open subagents, no extra ones while the machine is overloaded, and a comparison of a day before and
  after; it is switched off again if test runs get clearly slower. Infra turns it on after the user has confirmed it there.

## Weekly promotion waits for S0 (user, 2026-12-25, 17:53 CST, #4176)
- Staging is not promoted to develop until S0 is the default and one full regression has passed.

## Trader: rule reader and Buy / Sell buttons (Planner, revertible, 2026-12-26, #3123)
- The rule reader stays the one that reads the player's line. The untrained model read 46% of the trader lines wrong, so it is not used for that, and no
  training is planned.
- The trader does not ask back when a line names a good without an intent. Quiet Buy / Sell buttons under the reply do that job, after the model's
  warm-up at world load is in.

## Water in natural caves waits for the underground overhaul (user, 2026-12-26, 11:23 CST, #6427)
- Under S0, water poured or pumped in a natural cave or a very deep void is not supported before the underground overhaul (the next main effort after
  the surface). It does not hold the S0 default. The pour is refused and the bucket stays full.
- Dug cellars and mines are not covered by this: they have to work before S0 is the default, with the water above and inside kept apart.

## Look C for calm water: High only (Planner, revertible, 2026-12-26, #6036)
- The user chose look C (visible lake bed, no flecks). It costs up to 0.2 ms on the mid PC and 1.7 to 3.8 ms on the budget PC, so Low and Min keep the
  earlier look. The user saw the eye-height pictures and is happy with how the bed shows (2026-12-26, 11:24 CST).

## Terrain: captures instead of a walk, a rock detail layer, size on disk (user, 2026-12-27, 13:29-13:31 CST, #2516, #6596)
- No manual walk through the new terrain is planned. The work goes on over the whole stack, and the user gets "semi frequent captures of progress as work
  goes on". In place of the walk: a scripted performance run in the game, with captures.
- The final layer of the bake adds rock and surface detail after two ideas from Infinigen (princeton-vl/infinigen, BSD-3): rocks as real 3D shapes with
  gaps, and surfaces that move (cracked rock, sandstone, cobbles, soil). User: they "sound quite good as a detail method in the final layer of the bake".
- Planner's conditions on it, revertible: our own rock, slope and soil data decide where and how rock breaks, noise only breaks up the repeat; it comes
  after the 2 m prototype, as one trial that is off by default; the ideas are re-implemented, and code is copied only with its licence notice.
- The baked planet may take 5-10 GB on disk "for now"; compression and optimisation are looked at later (#6596). The limits on bake time (5 minutes at
  most) and on memory while playing stay as they are.

## Water pressure under deep lakes is fixed at every depth (user, 2026-12-27, 14:05 CST, #6504, #6551)
- "This should be fixed regardless of depth - this indicates a failure in our simulation, so the gameplay shouldnt have to make concessions for it."
- So: no limit on digging under lakes, and S0 does not become the default with this as a known fault. The switch waits for the fix.
- Planner's direction, revertible: the joint pressure solve goes on as the main S0 work, although its one retrial failed two test cases (water settled too
  slowly): it is the only way so far that removed the fault itself. First hand values and one design page, then an early test in one real mine.

## The 5 minute bake limit is the time until you can play (user, 2026-12-27, 15:09 CST, #2516)
- Asked: "May the 5-minute limit mean the time until you can start playing, with the rest of the planet finishing in the background while you play?"
  User: "Yes". It changes "World creation time" (5 minutes for the whole world) and "all from the bake before play".
- What the user was told with it: the area around the start is baked first (guessed 1 to 2 minutes); the rest finishes slowly enough not to disturb the
  game; ground you reach is always finished before you touch it; landing a rocket far away may mean a wait of some seconds.
- The speed work goes on, before new layers. Reason for the question: the 10 m ground alone takes about 26 minutes for the whole planet on the budget
  machine (CPU only, 8 threads), extrapolated from 31.5 s for 20 x 20 km (#2516, budget jobs 2560-2563).
- The speed work includes a GPU check (user "Yes", 15:12 CST): which steps of the 10 m pass suit the GPU, then one trial of the dearest one. The ground
  has to be bit-identical to the CPU's, and the CPU version stays for servers without a graphics card.
- Planner's conditions, revertible: baking in pieces gives the same bits as baking at once, in any order; the replay of erosion on 2 m nodes (about 4
  hours on 8 threads, calculated) stays a reference for comparison and is not used for the planet.

## Generated river data on GitHub, and what the river check counts (user, 2026-12-27, 15:30 and 17:54 CST, #4176, #2516)
- The repo is public. The small piece of generated river data for the river test (about 132 KB, #6606) may stay in it (user, 15:30).
- Asked: "May the water lane put the new piece of generated river data on the public GitHub repo in place of the current one?" User, 17:54: "Yes to both".
  The new calm piece is cut so that the river leaves the test area straight; the old one stays in the history. The full stretch (about 5 MB) stays off
  GitHub, and any further piece is a new question.
- Asked: "May the terrain lane change the river check so that it counts only water that's in the finished terrain?" User, 17:54: "Yes to both".
  In `Stack.JoinedReachMeetsTheRiverAbove`, inside the reach's own unit only the water the pass puts out counts; old channels of the earlier step don't.
  Outside the unit, and for lakes, nothing changes. Known cost: it no longer notices a hollow closed off only by water that is missing from the result.
- Reason: five seeds at 99, 100 and 101 river steps gave 0 dry nodes with the cured river mouths and were red in every run without the cure, while the
  old count swung with the number of steps and reported flat ground as pits.

## Graphics card trial for the bake; side work of S0 and terrain on local lanes (user, 2026-12-27, 18:32 and 21:47 CST, #2516, #4176)
- Trial, user, 18:32: "Try the graphics card trial as well, I imagine if done properly, it could be multiple times faster." This replaces the condition
  that the card is only tried if it beats the CPU by 10 %. Planner's stop rule, revertible: it ends if the bits differ or if the moved part, copies
  included, stays slower than the CPU at 8 threads on the mid machine after one round of finding the cause.
- Asked: "Should I give the local lanes the S0 and terrain side work from the list, as drafts only, and ask Infra to keep them running through the
  pause?" User, 21:47: "Yes. Have the infra session adjust the # of coordinator lanes and how the tasks are split up based on our capacity".
  - Local lanes may take: terrain checks (cut-off river mouths, square banks, plants in water), the depth of side streams from their flow, test worlds
    for lake and mine depths, save and load tests for the new water. Drafts only; Claude reviews them before anything is pushed or merged.
  - Stays on Claude: the final water solver and its joins to the 2D water, the 3D water in small pieces, erosion rules, river shapes, graphics card
    code, and judging pictures and results.
  - For these pieces it replaces "S0-default work stays on Claude" and the Claude-only rule for the terrain lane. The local lanes on them go on when
    the Claude lanes pause at about 95 % usage. Infra sets the number of local lanes and the split.

## A PR that changes C++ tests gets a Windows run before `ready` (Planner, 2026-12-28)
- Not a user ruling, revertible. PRs into staging skip the Windows job, so a test that only fails there turns staging red after the merge: all
  3 red staging pushes of 2026-12-27 came from one such PR (#6599, cured by #6604).
- Whoever labels a PR that adds or changes C++ tests first runs `gh workflow run pr-checks.yml -r <branch>` on the final head and waits for its
  Windows parts. A part that hits its time limit counts as unverified, not as passed; say so in the PR.
- Not needed for docs, for Python tools and for scenarios without C++ test changes.

## Local lanes do the full work, with a Claude review (user, 2026-12-28, 11:19 CST, #2516, #4176)
- User: "Let the local lanes work as they Claude lanes were, but they must pass a Claude review as per usual. There is no reason they can't also make
  the fixes or write new code/designs."
- Replaces the split of 2026-12-27, 21:47 ("Drafts only", and the list that "stays on Claude") and, for the local lanes, "S0-default work stays on Claude":
  they may also take the water solver, its joins, the 3D water in pieces, erosion rules, river shapes and graphics card code, designs included.
- Unchanged: a Claude review approves the current content before anything is pushed; the Planner pushes, the lanes don't. Pass lines are fixed before a
  run. Pictures are judged by Claude (the local models can't see them). Changes to workflows, net protocol and save formats go through the Planner.
- Planner, revertible: a large piece starts with a design that is reviewed before the code; golden values that move are reported, not re-recorded by a lane.

## The new water need not behave like before (user, 2026-12-28, 14:01 CST, #4176)

- User, word for word: "The rivers dont need to behave exactly as before, the whole point of the new system is to replace it
  with something completely new - if it deviates from the old system, that is fine as long as it performs as expected and
  works how we want it".
- So a change to the S0 water is judged by what the water should do, not by equality with staging: no bit-equality, no state
  hash of staging and no "unchanged for all other cases" as a condition. A test that pins an old number is re-recorded in the
  same PR, with the reason.
- Planner's reading of "performs as expected", unchanged: mass exact, the same result for every thread count and after save and
  load, no growing waves, the speed limits, and the look the user asked for.
- Not touched: checks that a pure speed or memory change of the terrain bake gives the same ground.

## The rest of the terrain bake and the underground rework go to the local lanes (user, 2026-12-29, 23:09 and 23:12 CST, #2516, #615, #1465)

- User, 23:09: "Why is terrain paused until the usage reset? If there is work available for it, it should be handed off to the local stack".
  23:12: a lot is left "of the entire multi-layer bake setup", "and then the entire underground rework to go with it".
- So terrain work no longer waits for the paused Claude terrain lane. It confirms the entry of 2026-12-28, 11:19 (local lanes do the full work, with a
  Claude review). The Claude review, the Planner's push and the judging of pictures by Claude stay.
- Planner, revertible: the underground starts with an inventory and one design now. It still goes into the game after the new surface (2026-12-25).

## Claude lanes back to full work, local lanes paused below 80 % usage (user, 2026-12-31, CST afternoon, given in the Infra session)

- User, word for word: "The local lanes should be paused until usage is over 80%, unpause all other lanes to resume full work once I have rebooted".
- So all Claude lanes (5 to 22) are active again, and the older pauses ("until the S0 default", "all others paused") are void. The local lanes 23 to 28
  come back by a script of Infra's when weekly usage passes 80 %.
- Lane cap 12 until 2027-01-03 00:00 CST (the user's word via Infra), then 8 again by itself. S0 and performance stay first.

## Deep water under lakes: cubes with a coarse solve, no tall cell (Planner, revertible, 2026-12-31, #6504, #5887)

- Carries out the user's ruling of 2026-12-27, 14:05 (fixed at every depth). Replaces the design of one tall cell per box column.
- The tall cell is dropped: in its deciding test it missed the lines fixed before (splash 3.2 to 3.5 m against 3 m, room fill at 2 s 7.7 to 9.2 %
  off against 5 %) and it was slower than cubes at 30 m and at 90 m of water. Record: branch `diag/s0-c-tall-5887`. Don't restart it.
- The way: full cubes plus a coarse solve. Pressure on the box top and 2 m cubes are out for now.
- The height limit of the water follows from the height of the region, not from a fixed 30 or 90 m, and goes in with the coarse solver or after it.
- A dig always gets its water box, past 20,000 cells if needed. The water there may run slower than real time; the frame does not wait for it.
  No opening stays shut because of a limit.
- Every step is its own PR behind a switch that is off. If the coarse solver stays more than 1.5 x slower than today's on mine 42 after its one
  round of speeding up, it ends in this form and the way is decided again.
- Result, same day: the coarse solver missed that line (3.28 x) and ended in this form. The next way, one shared level for joined full parts without
  the slot spring, failed its one test round (splash at least 10 m against 3 m, a river 19 % slower) and is ended too; record: branch
  `diag/s0-6504-group`. Don't restart either as it was.
- Next, no solver code: the coarse solver runs through the same table of tests, and its time outside the solve (about 90 % of the box step) is taken
  apart. Then the way is decided; if the only correct way is a slow one, or there is none, the user is asked.
- Late 2026-12-31: the coarse solver was first reported as inside the time line (1.08 x on mine 42) and its port was ordered. Both are WITHDRAWN: the
  "today's solver" in that comparison very likely ran with a rule that staging does not have, so the time is unknown and is measured again.
- The port is on hold. Of the three scenes below, the two with a slab in the lake are calm; when the slab is taken out, the box rejects every
  substep and stands still. Nothing is ported before the cause is known and all three pass.
- Before the first port PR: three scenes (a lid 30 m under the surface, a slab up to 51 m, a slab taken out of a resting lake) and a one-page plan.
- Settling is judged by what real water does. The old settling lines came from today's over-damped solver and are void. No drag on slow water.
- A box never stops stepping, also with a source in a closed full room.
- Line for the finished port: not slower than today's over 200 ticks and at most 1.25 x over ticks 1 to 100.
- 2027-01-01, the slab taken out: cause found (a cell could give away more than it held at the start of a step, and the retry was never halved). With
  retries halved down to 1/64 the box is calm. Two lines of this test were MISSED as first written and were changed by the Planner AFTER the result:
  counted water had included water standing in its place under a raised floor, and 0.1 m after 60 s asked for more calm than real water has. New:
  counted minus floor raise = 0 in every column; middle column within 0.02 m from 30 s on, no open column over 0.3 m off at 60 s. Both are met.
- 2027-01-01, time: MISSED. 1.89 x today's CPU time over 200 ticks on mine 42 (line 1.5 x), over it in all three rounds; a solver that can retry costs
  a further 8.7 ms a tick. No more time work; the port stays on hold. The user is asked: port in steps behind a switch with a limit of 1.5 x for the
  finished port, or leave today's water. Not answered when this was written.

## Trader rows: the goods filter only reports (Planner, revertible, 2026-12-31, #3087)

- The check for goods that the prompt does not show flags a training row and holds none: all 16 rows it held out of 1031 were false alarms.
- The trader's stock is not added to prompts for this. Whoever reads rows for quality gets the whole prompt, goods lines included.

## In-game LLM: the daily cap is shared by the players who talk (Planner, revertible, 2026-12-31, #3214, #6694)

- Cap per game day for decisions and scenes = base / max(1, players who are talking).
- The game does not use the LLM scheduler yet. Moving it there is #6694 and comes after the trader path; until then #3214 has no effect in play.

## Ground after a load and after large edits (Planner, revertible, 2026-12-31, #5668, #6170)

- #5668 (grey ground after a load): while a wanted piece of ground is not ready, its parent is drawn whole, and ready pieces under it are hidden until
  all are ready; then they swap in one frame. No partial tiles, no shader change.
- Only where nothing is drawn yet: ground that is kept from the last frame wins, so walking and edits look as before. A drawn parent is kept by
  the retention that exists, not by a second set of rules.
- #6170 (pieces of one edit appear one by one), changed 2027-01-01: no limit between small and large edits. The pieces of EVERY edit are swapped together.
  A player's next dig, place or remove on the same pieces ends the wait and shows what has arrived, so digging is not held back; other edits (lava
  crust, foundations) don't end it. The wait ends by itself at 1.5 x the measured worst spread, and never over 2 s from the edit. It is built only if
  a single dig stroke waits at most 50 ms (median) and 150 ms (worst). A player who joined another's game is a known limit (#6799). The upload is
  kept apart from the swap.
- #5668, later the same day: the cover way above is ENDED (PR #6766, not merged). "Only the parent" made the near ground come later, and the mix with
  coarser covers missed two of its lines. Instead, a load inside the game (F9) shows the loading screen until the ground is in, as the menu's load does.
- 2027-01-01: that loading screen is in staging (#6822) and takes far too long: 32 to 57 s on the mid machine, against 21 s for entering a world. It is
  not taken back, but staging does not go to develop before this is settled. Order: find what is rebuilt without need and keep it; then one
  near-area rule for ALL loading screens, not one for F9 alone; the user gets a clip before far ground may stream in after the screen closes.
- #6170, 2027-01-01: the lines above were met (median 32 ms, worst 79 ms), so it is being built. The wait ends at 215 ms, which is 1.5 x the worst
  spread over all kinds of edits.
- #5668, 2027-01-01, steps: (A) the loading screen closes when the ground within 2000 m is there without holes, behind a switch; the user decides on
  ON after frame times and a clip. (B) the screen is drawn before the 6.6 s of blocking work starts. (C) keeping unedited ground on F9 is first measured
  as an upper bound, and built only if it saves at least 8 s with A on; bodies with simulated water load in full for now.

## Overhangs along rivers: the wall step is tried in 3D (user, 2026-12-31, 16:36 CST, #2516)

- User: "Go with your recommended". Soft beds weather back over the whole wall, then the river cuts in; this is tried in 3D at the three river places
  (gorge, bend, chute), after the even steps in all-soft rock are cured.
- The 2D calculation is recorded as missed: the thick hard bed gave 1.0 m instead of 2 m, and the all-shale control kept upright walls. The three river
  places reach 3 to 3.5 m.
- Not chosen: keeping roofs up to about 1.5 m, or placing the overhangs.
- Planner's order, revertible: one run, then a stop with pictures; the second set of the older prototype (attack weighted by height) is dropped.
- The even steps could not be cured: the one cure tried (reading the scree from the true slope) made two of the real river banks less even, so it was
  taken out again. Asked: may the 3D trial run now, with the even steps in soft banks still uncured? User, 2026-12-31, 20:18 CST: "Yes to all".
  The steps stay a named open fault of the rule.
- Result of the trial: three roofs 3 to 4 m deep in the gorge; at the bend 3.0 m deep but short, at the chute 1.6 m; the river bed moved by up to
  0.45 m (line 0.10). Asked, with pictures: A = keep the rule only where hard rock lies over soft at the river, banks of soft rock alone stay as they
  are; B = one more round for bend and chute first; C = none from the bake. User, 2027-01-01, 00:16 CST: "A".
- Before it goes into the game: the river bed stays as it was, the water follows the new ground, no hard end along the river, no frayed upper edge.
- Limit, Planner, revertible, 2027-01-01: hard rock over soft counts up to 1 m above the flood level.
- Second and last round on the three places, 2027-01-01: two changes stay (the underside follows the true bed boundary; a 10 m ramp at the ends of a
  steep stretch). A third (wear under 0.25 m is dropped) goes out, because it frayed the gorge's upper edge. Those two without the third have never been
  run; they are read once, against the same lines, when the rule goes into the real bake.
- Conditions before the overhangs are switched on, Planner, revertible: the regular ribs on worn slopes are cured (they come from the bake's 0.5 m
  levels), or the user accepts them; and no overhang roof where a spring or trickle runs over it, until #5335 lets one column hold water above and
  below rock. A running river over or beside an overhang is allowed.

## Overhangs away from water, to build under (user, 2027-01-01, 00:16 CST, #6802)

- User: "What about overhangs away from water? I want some around to be able to build around and under, not just near water."
- They come out of the bake like all landforms, never pasted on. First a design page, then an offline trial at dry places with pictures, then the user
  decides.
- Planner's starting values, revertible: at least 5 m deep, 3 m clear at the lip and 15 m long, with a floor that can be built on; about one per km2 in
  hilly land with layered rock, none forced into plains.
- 2027-01-01: water seeping out under a hard bed is ENDED as the cause, also on benched ground: no roof with 3 m clear, and floors 4 to 12 times too
  steep to build on. Next idea: old river banks that are dry today, but only if the river's overhangs reach the size and the bake knows old river
  courses. Else this waits for upright rock walls in the bake. The rule about springs and trickles over a roof holds here too.

## Voice chat: block and report (user, 2026-12-31, 16:36 CST, #3134)

- User: "Go with your recommended". Block hides a player's voice and text, only for the player who blocks, and the game remembers it.
- Report waits for the Steam work; today there is nobody a report could go to.
- Planner's way, revertible: the host works out a public id from the player's uuid with a library hash and sends that in the roster; the uuid itself never
  goes to another client. The id is the same on every server, so a block holds everywhere; accepted price: two servers can tell it is the same player.
- Team chat (/t) of a blocked player is hidden too. The sender is known by the id, not by the name in the text.

## Hazard gear for cold, dark and vacuum (Planner, revertible, 2026-12-31, #3668)

- Cold, explore route: rare gear slows the loss, it is not immunity; pieces add up to one cap below the tech regulator.
- Planner, revertible (board 16512): cold explore answer is a capped share affix
- Dark: lamps are the tech answer, night-eye the magic one; no darkness penalty is added.
- Vacuum, magic and explore routes: full protection, but oxygen still runs down. Neither comes earlier than the pressure seal module. The draught warns 60 s
  and 15 s before it ends; after it, or when the piece is taken off, the normal 60 s of grace starts.
- Civilization services as a hazard answer wait for that lane's service design.

## One part placed on a full plot: order of the cures (Planner, revertible, 2026-12-31, #6693, #5690)

- First work out machine spots again only where cells changed, then build section meshes on a worker the way the micro meshes do, then drop the second
  pass over all cells after a base build.
- A finished mesh is uploaded when it is newer than the one drawn, even if the section was edited since; else dragging a wall would freeze the section.
- Line: at most 4 ms on top of a frame without a placement.

## Sounds: synth for now, recorded effects wanted (user, 2026-12-31, 14:51 CST, #1003, #6722)

- On the eight listening clips of the v2 mixer: "I am fine with them being synth for now, but I would ideally like proper sound effects, possibly from
  an online source." The Planner reads this as the listening verdict for making v2 the default.
- Recorded effects replace the synth sounds in small batches through the asset slot (#6722).
- Planner's conditions, revertible: CC0 only, because the repository is public and a plain file is passed on with it; attribution licences need the
  user's OK first; the user hears synth and recording back to back before the first batch is merged.
- Asked: may the audio lane search OpenGameArt and freesound with the web page reader, only to make a list of free sounds? User, 2026-12-31, 20:18
  CST: "Yes to all". A list only; nothing is downloaded from it before the Planner has read it.
- A site that refuses automated access (403, robots rule, login) is left alone, with every tool and client name. kenney.nl refuses it: its packs come
  in only if the user downloads them.
- The user put four Kenney packs in place (all CC0) and heard the clip of 13 sounds, synth beside recorded. User, 2026-12-31, 20:51 CST: "Yes to both.
  Ill judge the audio in game later." All 13 go in; it is not a final verdict on each, so every swap stays easy to take back and the synth files stay.
- Planner's conditions, revertible: explosions, meteors and water keep the synth under names of their own; recorded steps only with variants (#6769).

## Magic-only machines: mana cost and frames (user, 2026-12-31, 14:56 CST, #3794)

- User: "Go with recommended", on two questions:
  - Every job costs a fixed amount of grid mana; a strong ley grid makes the work faster, not cheaper.
  - One frame type per job (for example crushing, moving items); stone, wood and crystal are its tiers.
- Planner's order, not a user ruling: familiars haul first, farming is the next slice.
- Planner, revertible, 2027-01-01: stone only at first; wood and crystal follow as parts of their own once a machine does real work. Until then players
  can't see or craft the recipes, because a machine that does nothing looks like a fault.

## Rock detail up to 0.5 m is worked out in the game (user, 2026-12-31, 14:22 CST, #2516)

- Asked: A = the game works the cracks, ledges and blocks out near the player with a fixed formula; B = the bake stores them (very roughly 8 GB and
  7 to 25 core-hours a planet). User: "A".
- This is an exception to "all of the terrain generation done via the bake" (2026-12-25) for this detail only. The bake still decides where rock is, its
  type and how broken it is. Deep overhangs stay stored in the bake.
- Condition put to the user with A: it may add at most a quarter to today's time for building a near piece of ground, measured before it is switched
  on. If it misses that, the question goes back to the user.
- Measured 2026-12-31: 5 to 14 % on near pieces with rock, in the ground as the game has it, so the condition is met there. The layer stays off until
  the same table is run on the finished code and the user has seen pictures.
- Open: mixed ground forced to "broken" took 19 to 27 %. Nothing is marked broken today; the bake may not start marking broken rock before that case is
  measured under the line.

## Waterfalls: the look with separate streams (user, 2026-12-31, 14:21 CST, #6033)

- On two pictures (near and 50 m, `claude-media/notes/rendering/2026-12-31-fall-current/`), today's look beside the trial: "Yes the waterfall looks the
  way I want it."
- So the trial's look (distinct white streams over dark water) is the aim. The next round cures its close-up faults (flat hard-edged streams, the dotted
  line at the lip, the gap at the foot) without changing that character.
- On the clip of round 6, 2027-01-01, 01:23 CST: "looks much much better, I am very happy with how they're progressing". This is not yet a yes to
  switching it on for everyone.
- Planner, revertible: before it becomes the default, its drawing takes at most 1 ms on the UHD 630, read on round 6, and things drawn after the falls
  keep their contact shadows. Round 4 missed the 1 ms (1.23 ms in one run on a busy machine, today's falls 1.68 ms) and was merged behind the switch.

## Death loss counts the total carried (Planner, revertible, 2026-12-31, #5638)

- On normal, a death takes a tenth of everything carried of each resource kind, rounded down once on the total. How it is spread over cells or packs
  does not matter, and closed packs count too; else a full closed pack would be a safe.
- Taken from inventory cells first, then open packs, then closed ones. Merged before or together with the first pack recipe.

## Text written by players gets a fallback font (Planner, revertible, 2026-12-31, #6706)

- Chat, player names, map pins and other player-written text: a letter the built-in font lacks is drawn with DejaVu Sans, if its licence text allows
  shipping it. Now Latin Extended-A, Greek and Cyrillic. Chinese, Japanese and Korean are a later issue; right-to-left and joined scripts are out.
- A letter that is still missing shows an empty box, not "?". All other text stays as it is.

## Plan hints fill only empty fields (Planner, revertible, 2026-12-31, #4124)

- A hint for a building plan (model or fallback) fills only an empty roof, windows or decor. What the caller set always wins; building, era,
  size, storeys and purpose never come from a hint. The seed comes from the site. Off by default.

## Water poured on a roof over an open room (Planner, revertible, 2027-01-01, #6825, #5335)

- Water poured on rock over a room with an open side used to run through the rock. The pour is now refused, and the bucket or outlet keeps its water.
- The real cure, one column holding water above and below rock, is #5335 and comes after S0 is the default.

## Trader rows: no model as a judge (Planner, revertible, 2027-01-01, #3087)

- A model asked one yes/no question per fault missed its lines on both halves of the test rows: it caught 4 of 10 and 2 of 9 bad ones, and dropped 3 of
  17 and 6 of 16 good ones (lines: half caught, one in ten dropped). It is ended as a filter and as a report.
- Old and new writer instructions are compared by a reader who doesn't know which is which. No large run and no training before that result.

## Water reflections: no skip for views without water (Planner, revertible, 2027-01-01, #4886, #6781)

- The skip never acts on a planet with a sea, so it gains nothing there. Ended, not merged.

## Trader: code sentences for deals and insults, and more training for small talk (user, 2027-01-01, 11:20 CST, #3087)

- Asked to choose between written sentences picked by the code (1) and more training (2), the user said: "Both 1 and 2 - why is the model performing
  worse with more training? That sounds like an issue with our process or setup."
- Code sentences: deals, refusals and insults are answered by written lines without a model call. The user reads the lines before they go in. Deals then
  also work with the model off.
- Training goes on, for small talk.
- Why it looked worse (Planner's reading of the side-by-side, 73 cases): the count took a canned line as "not bad", and 56 of the untrained model's 73
  replies were canned. Of the replies in the model's own words, 13 of 17 were bad untrained and 21 of 71 with the adapter of job 2602. On the same 17
  cases: 13 and 5. So training helped. What does limit it: few rows (673, over half of them deals), stock phrases, and writer lines that are
  themselves not always good.
- Planner, revertible: canned replies and own words are counted apart from now on, and models are compared on the same cases. The next training is a test
  of half the small-talk rows against all of them, to see whether more rows help.
- The older line "no large run and no training before that result" (model as a judge, above) is replaced by this.

## Deep water solver: ported in steps, limit 1.5 times today's CPU (user, 2027-01-01, 11:20 CST, #6504)

- The trial needed 1.89 times today's CPU time (line: 1.5). The user chose to port it in steps behind a switch that stays off. The finished version may
  take 1.5 times today's CPU (was 1.0). One check after step 2; over the limit = stop and ask the user.
- Two lines of the trial's water check were changed by the Planner after the result: water parked under a raised floor is counted as in its place, and the
  surface has to be within 0.02 m in the middle column from 30 s on, with no column more than 0.3 m off at 60 s.

## Rivers that end in the sea must be fed (user for the priority, 2027-01-01, 11:20 CST, #6865)

- In the new water, 5 of 5 river mouths got no inflow and ran dry in about two minutes; fed ones hold. The user gave this top priority (P0).
- Planner, revertible: S0 does not become the default before it is cured. Ends in a lake or a sink are measured first.
- Later the same day (Planner, revertible, PR #6897): with the cure the mouths are full instead of dry, but two of its lines were missed and stay missed.
  They don't hold it up, because S0 is still off and the state before was worse. New conditions before S0 becomes the default: the first window at a mouth
  takes at most 1.25 times the time of a window at a crossing (measured 57 / 32 s against 15 to 21 s); the cause is known of the columns that are up to
  0.82 m off after a walk; and the lake rule below is in.
- The review of #6897 found that the first settle has no sink at the sea, so water piles up there (#6916). That cure goes onto the same branch, with a
  test that runs with settling on, and the whole PR gets a fresh review before it is merged. Times and the 0.82 m are read again after it.
- The conditions on the first window above are replaced by "New water: what has to be in before it is the default" below.
- Lakes: every lake column is held at its level the way the sea is, with the same exceptions (enclosed water is not refilled). A lake that is cut open
  keeps flowing. Order: the sink in the settle, then the cause of a lake level that is 0.335 m too high if it is still there, then the hold, then rivers
  feed lakes. Needed before the S0 default; rivers that end on the polar ice shelf are not.

## Rock overhangs: the ribs (Planner, revertible, 2027-01-01, #2516)

- Overhangs are not switched on before the ribs on the rock are cured or the user accepts them on pictures.
- The cure met nine of ten ripple readings; one missed (0.034 m, line 0.03) and stays missed. The rule "any miss = no run on the real sites" was lifted
  after that result, for one run of the three sites, because only real pictures let the user judge. No tuning and no second run.
- That run: the ribs are gone by eye in the gorge and the bend, the measured lines were missed and stay missed. The user judges from four picture pairs.
  Whatever the answer, overhangs stay off until the flecks, the floating samples and the jump in the gorge are settled (#6910).
- Overhangs over dry ground (#6802) wait for upright walls in the bake (#6875): seepage and old river banks did not give roofs that hold.

## Rock detail: build time and materials (Planner, revertible, 2027-01-01, #2516)

- **PARKED later the same day, see "Rock detail is parked" below.** The rest of this section is history.

- The line of 25 % more build time was missed for one dug-out room (26 to 32 %). Accepted after the result, without tuning; it stays missed on record.
- Ledges were painted as gravel and grass and looked like cracks. One bounded fix: the material follows the slope of the surface without the detail.
  If the relief still does not read, the lane writes up cost against gain and the user decides whether it is worth having.
- Before it is switched on: off / on pictures for the user, and the time from a dig stroke to the new ground being seen in such a room (median 50 ms,
  worst 150 ms).

## Trader: talk about things outside the world (Planner, revertible, 2027-01-01, #3087)

- Training rows for this kind missed their line under two wordings, so there are none. The line for shipping the model stays at 60 of 120 cases.
- Instead a word list spots such lines and a written reply answers, without a model call; what it misses goes to the model. On paper the list caught
  44 of 54 such lines and none of 122 others. A deal or a price question in the same line goes first. The user reads the replies before they go in.
- 22 rows that were clearly wrong on a full read were left out of the training, although the sample had passed.

## Parked or ended (Planner, revertible, 2027-01-01)

- Moving the game's text generation onto the scheduler (#6694) and its throttle (#3214) wait for the first background caller (#4124): no gain before.
- Caves get no outlets under lakes or rivers (#2516): none of 11 candidates on seed 42 met the rule.
- Regression runs without drawing (#4058, PR #6840) are dropped: under 1 hour a week saved, against the loss of the scene, shadow, flat-view and HUD checks.

## Tubes are drawn inside the floor layer (Planner, revertible, 2027-01-01, #5387, PR #6762)

- Accepted over the line, after the result: the shells cost 0.72 ms (line 0.5), the line for the items was undecided, and the total is 0.8 ms over today.
  Cheaper drawing of the tubes is its own issue (#6863).

## Dig grid: small overlaps at cube corners (Planner, revertible, 2027-01-01, #1722)

- Dig tiles stay true squares and may overlap: up to 0.39 of a tile across a cube seam at a corner, 1/3 elsewhere. Gaps are not allowed, they would leave
  ribs of rock that can't be aimed at. Shared rock is paid for once, and both sides of a seam pick the same tile.

## Promotion and regression (Planner, revertible, 2027-01-01, #6890, #6889)

- `promote.yml` gets a hold switch and only opens the pull request; a person merges it, after the user's OK.
- A test that reaches the 600 s limit fails only if it was not finished. The full regression runs on Thursdays.

## Waterfalls: the time line for the new look (Planner, revertible, 2027-01-01, #6033)

- The 1 ms line for the close view was missed (1.34 ms, three runs, UHD 630) and stays missed. Changed after the result: for the default, the close view
  must cost no more than today's look (1.66 ms). The user decides on the default from pictures.

## Generated buildings: how far a material spans (Planner, revertible, 2027-01-01, #3728)

- The piece that spans limits the run, not the wall it is fixed to: an oak board on a stone wall starts with oak's value, stone at the end of an oak run
  stays unsupported. Guesses: wood 10, iron 16, heat shield 10, masonry 0. Values are not raised just to get the count of unsupported parts to zero.
- F9 loading (#5668): the near-area rule also waits for trees within 300 m (a guess).

## Six answers by the user (user, 2027-01-02, 00:05 CST, #3695, #3087, #6882, #5387, #6910)

- **Lanes:** six Claude lanes go on (Water & physics, Terrain, Worldgen, Magic, Engine & performance, Tools & CI). In the
  user's words: "other lanes continue as local lanes (1 or 2 active at a time depending on local model usage)". Replaces the
  rule that the local workers stay paused until the weekly usage is over 80 %.
- **Spell recharge (#3695 (sum or max for focus delay and recharge)): per focus item,** as ruled on 2026-12-11. A second
  focus is ready while the first recharges. What is built (per player) gets changed.
- **Trader small talk (#3087 (trader conversations)): one more training** with old and new rows together. Line, set before
  the run: 30 of 60 good replies and at most 10 % bad own replies. The user sees raw replies before anything goes in. Missed =
  back to the user.
- **Trader deal sentences (#6882 (written trader sentences)):** the 58 lines and the 8 off-world lines go in as shown.
- **Tubes (#5387 (tubes on the floor layer)):** items are hard to see from 15 m; that stays as it is.
- **Ribs in the river overhangs (#6910 (faults to settle before overhangs go on)):** accepted from pictures, 00:12 CST: "the ribs look
  fixed enough for now". Overhangs stay off until the flecks are settled in the game and the build time is measured.
- **Chained `after` triggers (#3695; Planner, from the same ruling, revertible):** the payload delays along one chain add
  up in the wind-up; across parallel branches the largest counts.

## New water: what has to be in before it is the default (Planner, revertible, 2027-01-02, #6865, #6913, #6970)

- **Windows that move (#6865):** the last window goes on being drawn and answering questions until the next one is ready. Aiming ahead is not built now.
  The rule "stop settling when nothing moves" is out (it broke two tests), and so are the time limits for a first window (1.25 times a crossing, 10.7 s
  walking, 5.3 s running): the times were noise, so work is compared by count and CPU seconds.
- **Water outside every window (#6865):** today the generated water is drawn there, so a dam the player built looks empty from afar and right after a
  load. Cure: the stored water is drawn as a still surface. The old water is left out by a mask with one texel per 16 m tile; the surface is rebuilt
  when the level moves by 5 cm (a guess); at most 0.2 ms more per frame (a guess). Answers from the store are a second PR. The loading screen does not
  wait for the water.
- **Jumps (#6913):** the remaining difference after a walk is accepted. The jump when a window comes in is capped per second (guess: 0.35 m over at
  least 1 s within 200 m). Jumps on a first visit are their own issue, needed before the default only if they are on screen nearer than 200 m (a guess).
- **Order:** jump, keep the last window, still surface, answers from the store.
- **One ground (#6970):** the new water reads the ground the mesh is made from, never the raw density, which was about 2 m off at one place. Any reader
  in the game on the raw density is cured before the default.
- **Lakes (#6865)** are held at the generated level, also where a river's pool spills over a crest just above the lake.
- **Deep water solver (#6504):** the first step, three trial scenes on the prototype, is the gate for the rest. The CPU check after step 2 compares
  today, prototype and port.

## Rivers: lakes, line faults and the path (Planner, revertible, 2027-01-02, #6809, #2516)

- A lake that the 10 m ground does not hold at 0.5 m or deeper is no lake: no water, and the river does not start again there. Held lakes take the sill
  of the 10 m ground.
- 23 of 30 deep cuts were faults of the river's line, not of the ground, so step 2 was held. Smoothing, random bends and drawn loops move the line out of
  the valley and make about nine tenths of the cut.
- A trial path along the lowest ground met its lines on paper and in scratch runs. It is the candidate, NOT decided: the user chooses between "follow the
  valley" and "erosion routes the river", and no PR is opened before that.
- Filled ponds and carried wetness missed their count together and stay off. They are measured once more after step 2; then one is kept or both go.
- Caves (#2516): a passage whose roof would stand above the final ground, or under less than 1 m of it (a guess), becomes an open mouth. Built after the
  river cures.

## Rock detail is parked (Planner, told to the user, 2027-01-01, #2516)

- The switch stays off. The material fix worked, but the relief reads as a ruled grid from 50 m and as folds from 8 m, and building the ground takes
  31 % longer (line: 25 %). The older lines for rock detail no longer count.

## Overhangs: what is left (Planner, revertible, 2027-01-01, #6910)

- Samples that hang on nothing within 3 cells go back to air; all others stay as they are, and one extra sample is accepted. The jump in the gorge is the
  dipping border of the river's course and is accepted. Left before overhangs go on: the flecks in the game, and the build time on a quiet machine.

## Ground after a load and after edits: next steps (Planner, revertible, 2027-01-02, #5668, #6170)

- **Load (#5668):** the near rule saves nothing at -O3 (33 s with and without it), so it stays off and there is no clip yet. Ground and trees are ready at
  about 16 s; the screen then waits for 2 to 33 pieces that may be anywhere on the planet. One logging run finds out why. If 90 % or more lie under the
  horizon, only visible gaps count. Simply ignoring everything beyond 2000 m is not approved.
- **Edits (#6170):** the missing piece is in the batch but arrives late. Its arrival is made faster first, behind a switch: all pieces within 215 ms in
  three runs, and no extra frame over 33 ms. Waiting for the whole batch is switched on together with it.

## Sky at half resolution (Planner, revertible, 2027-01-02, #4884, PR #6918)

- In staging, switched off. Meant for the Minimum and Low presets only (3.10 to 1.06 ms on the UHD). First a check with a turning camera; then the user
  decides from pictures.

## Saved spell inside a spell (Planner, told to the user, 2027-01-02, #3698)

- Putting a saved spell into another one COPIES its steps. A later change to the saved spell does not reach the copy.

## Contents, hatches, repairs (Planner, revertible, 2027-01-01, #6951, #3815, #3064, #3907)

- **Contents are never destroyed (#6951, #3815):** removing a chest, machine or drive drops what does not fit, or refuses. Drive contents are saved.
- **Hatches get a direction (#3064; told to the user):** "in" only takes and "out" only gives. A belt on the wrong side shows a readable status. Taking and
  putting by hand is not affected.
- **Part damage in multiplayer (#3907):** the host decides and sends it for all parts, also to players who join late. Rockets follow after #6739.

## Generated buildings: the span rule in full (Planner, revertible, 2027-01-01, #3728)

- A piece gets the smaller of its own material's span and what is left of its neighbour's, less one. Trim counts as fixed to its wall. Roof parts span
  like wood, 10 (a guess). Lintels are drawn over openings. The check covers generated buildings and wear only.

## Trader small talk: the last training (Planner, revertible, 2027-01-01, #3087)

- Nothing ships: 36 to 40 % bad own replies (line: 10 %), and 40 of 120 replies fit (the older model: 49). The next step is the user's choice: written
  lines, dropping small talk, or more training.
