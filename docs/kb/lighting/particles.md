---
id: lighting.particles
title: "Particles: body-local, pooled, lit, drawn late"
kind: subsystem
area: lighting
topics: [particles, fx, rendering]
sources: [src/engine/particles.h:Particles_Emit, src/engine/particles.h:ParticleBurst, src/engine/particles.h:Particles_DrawLate, src/space/main.cpp, "#1126", "#2087"]
paths: [src/engine/particles.cpp, src/engine/particles.h, resources/particles.fs]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
One pooled array of billboards (src/engine/particles.*), simulated in a body's local frame so they ride the planet's motion. Main thread only. They test depth but never write it.

**Kinds:** Smoke, Fire, Dust, Debris, Spark, Splash, Firefly.

**Emitting.** `Particles_Emit(body, local, burst)` (body-local position) or `Particles_EmitWorld`. `ParticleBurst` defaults: `count` 8, `size` 0.15 m, `life` 1 s; also `speed`, `spread`, `dir` (body-local; zero means away from the body centre), `baseVel`, `sprite` (-1 = the kind's plain look).

**Sprites.** `ParticleSprite`: `kSpriteSpark` 0, `kSpritePuff` 1, `kSpriteRing` 2, `kSpriteRune` 3 (`kSpriteCells` 4 is the count, not a sprite). The atlas is `resources/textures/fx/spell_sprites.png`, four 32 px cells in a row; while it is missing the round sprite is used. `Particles_Preload` loads it up front.

**Update and draw.** `Particles_Update(world, dt)` each frame; `Particles_Draw(world)` once a frame, in two batches: alpha-blended and sorted far to near, then additive glow for fire, sparks and fireflies. The pool replaces its oldest particle when full. When `Particles_DrawLate()` is true (default) it runs from `onDraw3DLate`, after the translucent queue; `RAYLIBGAME_PARTICLES_LATE=0` moves it back into `onDraw3D`.

**GPU sparks (#5000), off by default.** `RAYLIBGAME_SPLAT_FX=1` (GL 4.3) sends round `Spark` particles to `src/engine/splatfx.*` instead of the pool: up to 4096 splats, moved by `splat_fx.comp`, drawn after the pool. They are not in `Particles_Count` or `Particles_DrawnCount`.

**Lighting (#2087).** Each burst records how much sky it sees, and the shader (`particles.fs`, includes `shadow.glsl`) applies local lights: smoke in a sealed cave is dark until a lamp shines on it. `RAYLIBGAME_PARTICLE_LIGHT=0` gives the old sun-angle shading.

**Near fade (#1126).** Particles fade out close to the eye so dig dust cannot fill the screen (`Particles_NearFade`). `RAYLIBGAME_PARTICLE_NEAR_FADE=0` for A/B. (The three particle switches are plain `getenv`: off only when the value starts with `0`.)

**Soft edges (#4860).** Smoke and dust puffs fade over the last 0.35 m in front of the opaque scene, read from `SceneTarget_ResolveOpaque`'s depth copy; debris, splashes, the additive kinds and the unlit path stay hard. `RAYLIBGAME_SOFT_PARTICLES=0` for A/B.

**Culling.** Particles outside the main view are skipped (`render/frustum-paths`).

**Budgets.** Spell effects emit at most 300 particles a frame for all spells together (`kSpellParticlesPerFrame` in spellfx.cpp; past it a burst shrinks).

**Test getters:** `Particles_Count`, `Particles_SkyAt`, `Particles_LastDrawLit`, `Particles_DrawnCount`, `Particles_SpritesDrawn`.

**Tests:** unit `Particles.NearTheEyeTheyFadeOut`; scenarios `fx/splat-sparks`, `fx/dust-near-eye`, `light/particles-cave`, `render/frustum-paths`, `visual/dust-burst`.

**Do not:** give `dir` in render or world space; emit from a worker thread.
