# Option 3: authoritative coarse water + a client-side IPBF particle layer (design note)

Issue #4210; user ruling 2026-12-17 14:02Z (board 3799). Design only, no code. Base: staging 23fc6e58.
Sources: `docs/notes/decisions.md` water rulings (12-12 :1449, 12-13 :1478, 12-15 :1588/:1624/:1669), the
2.8c Option A recommendation (#4210 comment 2026-12-17 06:29; its full note lives at
`Z:\claude-media\notes\water\2026-12-17-ipbf-28c-design.md`, unreachable from this run), the narrow-band
delegate report (run ipbf-narrow-band-4210), `src/engine/swe_tier.h`, `src/engine/ipbf.h`,
`src/engine/ipbf_solver.h`.

## 0. What Option 3 is

Two water layers, one truth:

- **Authoritative coarse water** - the S0 hybrid as it exists on staging: 2D shallow water (`swe.h`) for open
  rivers/lakes, S0 3D voxel cells with momentum (`swe3d.h`) where water is truly 3D, joined by the exact integer
  seam (`Ledger::seam`, `Ledger3::ports`), with `TierMask` D2/D3 switching (`swe_tier.h:4-67`, "no particles").
  It runs in deterministic lockstep exactly as ruled 12-12 and holds **all** the mass.
- **Client-side IPBF detail layer** - `Ipbf::Solver` (`ipbf_solver.*`) run per machine, **non-authoritative**:
  really simulated (IPBF, Diaz et al. SIGGRAPH Asia 2025; `kSpacing` 0.25 m, `kDt` 1/60 s, `kMass` =
  rho0*0.25^3, `ipbf.h:9-13`), spawned from and anchored to the authoritative surface, holding no authoritative
  mass, with a per-machine particle budget that scales with CPU. Particle code needs **no cross-machine
  determinism**: it never feeds lockstep state and never enters the fluid state hash.

Contrast with 2.8c Option A (recommended 12-17 06:29): Option A keeps every attached body, impact included, on
S0 cells/2D and gives particles only detached water (splash/spray/small jets). Option 3 instead keeps the
*coarse* layer authoritative everywhere and lets particles carry all the visual detail on top; the coarse layer
remains the mass and gameplay truth.

## 1. Coupling: seeding, anchoring, resync

**Seeding** - particles are spawned where the coarse layer says water moves or breaks, and their mass is
*borrowed* from the parent column and repaid when the particle dies, so the authoritative volume never changes
because of a particle:

- **Falls**: when `TierMask` promotes a tile on the G2 fall trigger (bed step-down, water >1 m under the upwind
  surface, throw and q thresholds, `swe_tier.h:16-17`) or a D3 box reports airborne water
  (`ColumnProbe::airborne`), spawn along the fall face at a rate tied to the seam flux q (m^2/s).
- **Impacts**: where seeded fall water meets a pool surface (`ColumnProbe::surfUm`), spawn a splash crown sized
  by impact speed.
- **Terrain-contact band**: columns/cells whose water lies within ~1 m of the real terrain surface (the SDF/mesh
  density term of `ipbf_terrain.*`, per the 12-15 ruling) get particles, so the meshless boundary replaces the
  "cubes floating near the terrain" look.
- **Splash/events**: E1 event promotions and K2 jumps seed short-lived particles.

**Pull-back** - particles must never drift visibly from the authoritative volume:

- Each particle keeps its parent column. A pull toward the column's surface (`surfUm`) and depth-averaged
  velocity (`uMmS`/`vMmS`) engages when the particle leaves the column's wet range by more than ~0.5-1 m, or
  when the column changes tier or demotes.
- Borrowed mass per column is capped (<= the column's depth x footprint); at the cap seeding stops and existing
  particles are faded out faster.
- The coarse surface is still *drawn* under the particles; particles add detail (sheets, spray, crowns), they do
  not replace the surface mesh. Drift is therefore bounded by construction: worst case the particles vanish and
  the coarse look remains - today's shipping look.

**Resync** - on a fluid-hash mismatch (hash every 40 ticks) or a host snapshot resync, the particle layer is
*reset, not corrected*: particles are released (or snapped to the corrected surface) and reseeded over the next
few ticks. No ledger repair is needed because particles hold no mass; the visual cost is a brief thinning of
detail, masked by motion. Late join and region load seed only from loaded authoritative columns: no particle
exists without a parent.

## 2. Gameplay split

**Variant A - coarse authoritative only; movement and drowning read local particles.** Rejected.
Consequences: *rubber-banding* - a slow machine has fewer/different particles, so its player floats and sinks
differently and host corrections move the body between two water states; *cheat surface* - a modified client
spawns itself particles (free lift, never drowning) and no server ever disagrees, because particles are local;
*hardware fairness* - a 4c/8t minimum machine literally plays a different game than a 16-thread machine. This
breaks the spirit of 12-12 ("no lite-water mode", every machine runs identical water) even though the mass stays
authoritative.

**Variant B (recommended) - coarse for lasting/shared outcomes; particles only for local feel.**
The authoritative coarse layer decides everything lasting and shared: factory effects (water wheels, pumps, via
tick-stamped water actions from the host), submerged state -> drowning/swim/damage thresholds, carried items and
creatures, flooding, spread and drying. All of these read columns and cells (`ColumnProbe` depth, D3 fills),
never particles. The particle layer contributes only **bounded local feel forces on the own player's client**:
splash push on impact, extra drag in aerated water, waterfall shove, buoyancy wobble near a moving surface.
Every force is clamped (an impulse cap per tick) and is not simulated into position: it perturbs the client's
predicted motion only, and any host position correction stays below the cap, so corrections remain invisible -
the same rule as every other client-side feel effect.
Consequences: rubber-banding is bounded by the caps (a correction can never exceed what the feel forces could
have done); the cheat surface is cosmetic (a cheater makes their own screen splashier, never gains reach or
survival, because drowning and damage read the coarse layer); hardware fairness becomes a *visual* difference
only - a slow machine runs fewer particles (section 3), the same gameplay.
Cost: two readers of "am I in water" must agree at the boundary (thin films, the 1 cm `wetUm` floor,
`swe_tier.h:101`) or the player sees splash without drag. Rule: feel forces fade to zero when the parent column
is below the film threshold.

## 3. What Option 3 frees, and the budget ladder

Without a bit-identity requirement on particle code:

- **Looser neighbour lists**: the fixed-order sums and fixed reduction order exist for cross-machine hashes
  (`ipbf.h:46-48`, decisions.md 12-15 :1673). Option 3 lifts them for the particle path: spatial-hash ordering,
  skin reuse and list caching become free wins.
- **Timestep tricks**: particle `kDt` (1/60 s) can decouple from the 25 ms sim tick - substep when the budget
  allows, skip or sleep when not (`sleepMode`, #4586, opt-in). The coarse tick never waits for particles. (The
  bench's one-particle-step-per-tick conversion is a bench artifact, not a requirement.)
- **A later GPU path**: a GPU particle sim would still violate "Water: CPU only" (12-12) and needs a new
  ruling - but Option 3 is the only variant where such a ruling is low-risk: non-authoritative particles cannot
  desync the game. Noted, not assumed.
- Per-machine spacing (0.25 m floor machine, coarser 0.5-1 m on weak hardware, consistent with 12-15's "coarse
  first seconds are acceptable" for grief events, decisions.md :1628) and adaptive interiors/sleep without hash
  risk.

Budget ladder. The 12-15 floating split stands: all water stays within 8 ms per tick at -O3 on the 4c/8t floor;
particles get 8 ms minus the tick's measured 2D cost, with a 4 ms floor (decisions.md :1630). The 32k live
particle cap (#4210, 12-15) is the ceiling, not the target: measured 32k is ~11.75 ms per step on the server
with the #4533 defaults, i.e. over the 8 ms gate.

| Machine | Threads | Live particles | Spacing | Notes |
|---|---|---|---|---|
| Minimum | 4c/8t | ~8-12k | 0.25-0.5 m | scene E measured ~15 ms per 1/60 s step on 4 threads (water_swe_debug_3d.cpp) |
| Mid | 8c/16t | ~16-24k | 0.25 m | |
| High | 16t | up to 32k | 0.25 m | full #4210 budget |
| PC sweep | TBD | TBD | TBD | **table left for the PC thread-sweep numbers; PC job pending** |

The rungs are gates to measure on the PC sweep, not promises.

## 4. What changes in the 12-12 and 12-13 rulings

**12-12 (CPU only, deterministic lockstep; decisions.md :1449).** Unchanged: authoritative water stays
deterministic lockstep - tick-stamped water actions, 4-tick input delay, fluid state hash every 40 ticks, resync
from a host snapshot, shared far-skip/quiet choices, host-run factory, no lite-water mode, all mass in the
coarse layer. Changed: "identical water on every machine" becomes "identical *authoritative* water on every
machine; the same detail *class* (budget rung), not the same particles". The 12-15 requirement that IPBF hashes
match across machines before any multiplayer use (:1673) is superseded **for the particle layer only**: particle
code leaves no trace in lockstep state, so there is nothing to hash. It still applies if particles are ever
promoted toward authority.

**12-13 (falls must be real simulated water; decisions.md :1506-1514).** The ruling rejected waterfalls and
splashes *drawn instead of simulated*, and required falls and caves to be real simulated water with momentum.
Option 3 keeps that: falls are simulated twice over - the coarse D3 cells carry the momentum and the mass, and
the particle layer simulates the same fall really (IPBF, gravity, terrain SDF), not drawn. What changes is
*which* simulation is authoritative: the pixel-level fall the player sees up close can come from particles,
while the ledger-exact fall (flux, timing, mass, seam gates) stays on the cells. The 12-13 seam gates (no
visible step, exact mass across the seam, identical hashes) still bind the coarse layer unchanged.

## 5. What the narrow-band prototype and the same-camera captures feed - and what this note assumes instead

The narrow-band prototype (run ipbf-narrow-band-4210) **cannot be built as specified**: there is no IPBF/S0
coupling on staging. `Cells::exchangeTierUm` (swe3d.cpp:116) is the 2D-to-3D tier exchange inside
`Hybrid::rebuild`, not a particle exchange; `Ipbf::Solver` is standalone (bench `water/swe-bench-ipbf`, debug
view `water/swe-debug-e-ipbf` via `swedbg::LoadParticles`, head-to-head unit tests - mass never moves between
the two); the game water never references `Ipbf`. Option 3 therefore assumes the coupling is **built new**, in
the direction of section 1: a particle store owned beside `swe::Hybrid`, seeded from `ColumnProbe`/box state,
with borrowed-mass accounting - not an extension of an existing hybrid.

The same-camera captures feed Option 3 directly as its acceptance evidence: `water/swe-debug-e-ipbf` already
draws IPBF particles in place of the S0 box at the scene E camera (`swedbg::LoadParticles`,
tests/scenarios/water_swe_debug_3d.cpp), and the 12-13 rule requires counted checks plus same-scene,
same-camera before/after captures for every water-look change. The A/B captures (default vs damping trio,
`RAYLIBGAME_IPBF_TRIO`) are the template for the Option 3 gate: coarse-only vs coarse+particles, same camera,
counted metrics (particle count exact, jet speed, pool hold) plus the eye verdict.

## 6. Staged plan, gates, and questions for the user

1. **Coupling prototype (env-gated, off by default).** A particle store beside `swe::Hybrid` seeded from
   D3 boxes and G2/K2/E1 columns, borrowed-mass ledger, pull-back. Gate: mass exactness of the coarse layer
   unchanged (lake-at-rest bit-exact round-trip still passes), particle count exact (added - removed == count),
   scene E capture beside coarse-only at the same camera. This is the chunk the narrow-band envelope could not
   run; it needs Owns over `swe_tier.*`, `ipbf_solver.*` and the S0/IPBF tests.
2. **Feel forces, variant B, single player.** Clamped splash push / drag / shove / wobble reading the coarse
   column for thresholds. Gate: a scripted swimmer under a waterfall gets the same drowning and damage outcome
   with particles on and off; only the feel differs.
3. **Budget ladder + PC thread sweep.** Fill the section 3 table with measured ms/step and particle counts at
   4/8/16 threads on the PC; set the rung thresholds. Gate: 8 ms floating split holds on 4c/8t.
4. **Multiplayer.** Particle layer per machine, reset on resync; coarse lockstep untouched. Gate: two machines
   at different budget rungs reach identical authoritative outcomes (factory, flooding, drowning) over a
   scripted session; hash mismatch rate unchanged.

Questions for the user:

- Q1: Confirm variant B (section 2) as the gameplay split; variant A is rejected here for the reasons listed.
- Q2: The 12-15 cross-machine-hash ruling for IPBF (:1673) - confirm it is superseded for the non-authoritative
  particle layer as section 4 states, and still applies if particles ever gain authority.
- Q3: May the coupling prototype (stage 1) take Owns over `swe_tier.*`/`ipbf_solver.*` while the S0 Opus-worker
  exception is active, or does it wait for the Water lane?
- Q4: Budget rungs (section 3) are estimates until the PC sweep lands; confirm the ladder shape (spacing
  coarsening on weak machines) or prefer a fixed 0.25 m with fewer particles everywhere.