---
id: lighting.projectiles
title: The projectile core and ranged weapons
kind: subsystem
area: lighting
topics: [combat, projectiles, ranged, magic, multiplayer]
sources: [src/space/projectiles.h:Projectiles_Spawn, src/space/projectiles.h:ProjSpawn, src/space/projectiles.h:Projectiles_SetListener, src/space/projectiles.h:Proj_Integrate, src/space/ranged.h, resources/data/projectiles.txt, "#1221", "#1222", "#2711", "#2786", "#2899", "#2918"]
paths: [src/space/projectiles.cpp, src/space/projectiles.h, src/space/ranged.cpp, src/space/ranged.h, resources/data/projectiles.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
One module flies every shot: creature throws and darts, the player's thrown stones and spears, sling and bow shots, spell bolts (src/space/projectiles.*).

**Positions** are body-local doubles, never render space. A step is cut into sub-steps of at most 0.25 m (`kProjSubstep`, one terrain cell), up to 8 per tick (`kProjMaxSubsteps`), so a shot up to 120 m/s cannot skip a thin wall. Gravity is the body's own.

**Kinds** are rows of `resources/data/projectiles.txt` (`ProjKindSpec`: gravity, drag, radius, life 6 s, speed 16 m/s, type, damage, knockback, `recover`, `breakChance`, `look`, colour). `Proj_Kind(k)`, `Proj_KindNamed(id, out)`. The first three rows are fixed: `lighting.inv-proj-kind-order`. Looks: `ProjLook {Stone, Spear, Dart, Arrow, Bolt}`.

**Spawning.** `Projectiles_Spawn(const ProjSpawn&)` returns the id. Fields that matter: `body` (NetId), `pos`, `vel`, `kind`, `owner`, `damage`, `listener`, `targets` (`kProjHitsPlayers` 1, `kProjHitsCreatures` 2), `authoritative`, `skipSession` (a caster the shot never hits), `pierce`, `gravityScale`, `bounces`, `tag`, `item`, `itemData`, and (#3386) `addedAmount` / `addedType` (a launcher copy's added heat, cold or energy damage, flat points on top of `damage`; `ProjHit` carries them; `ShotDamage` puts them in the `DamageEvent`'s second component; set only by `Ranged_MakeShot`, so creature and spell shots carry none).

**Listeners.** What a hit does is the listener's business: `Projectiles_SetListener(listener, fn)`; `fn(const ProjHit&)` returns `ProjNext {Stop, Continue, Bounce}`. Listener 0 = creature shots, 2 = the player's weapons, 3 = server-made shots for joined players. Events: `ProjEvent {Terrain, Part, Creature, Player, Expire}`. `ProjHit` carries `normal`, `bouncesLeft`, `pierceLeft`, `tag`, `rest` (where a recoverable shot lies).

**Authority.** Hits are tested only where the shot is authoritative (Offline or Host). A client's copies fly for looks and end by `Projectiles_End(id)` or their lifetime.

**Per frame.** `Projectiles_Step(world, dt)` (sim), `Projectiles_SubmitArt` (arrow model), `Projectiles_Draw`, `Projectiles_AddLights` (bolts). Lookups for spell carriers: `Projectiles_Where(id, pos)`, `Projectiles_BodyOf`, `Projectiles_Steer`.

**Not saved.** The module has no save or load functions: shots in flight are gone after a load.

**Pure helpers (tests, previews).** `Proj_Integrate`, `Proj_PreviewPath`, `Proj_PreviewShot`, `Proj_Reflect`, `Proj_DensityNormal`.

**Ranged weapons (ranged.h).** Speeds: stone 15 m/s, spear 20, sling 30, bow 45-60 (0.8 s draw). `gFireRequest(MsgFire)` sends a client's shot; `ShotPredictor` shows it at once (waits 1.5 s for the server's copy, GUESS). `RAYLIBGAME_COMBAT7=0` turns ranged weapons off.

**Tests.** `combat/throw`, `combat/projectile-wall`, `combat/bow-arc`, `combat/proj-bounce`, `combat/spell-bolt`, `combat/arrow-recover`; 17 `Projectiles.*` and 3 `ShotPredictor.*` unit tests (`lighting.test-map-unit-tests-combat`).

**Do not:** move a shot in render space; resolve a hit on a non-authoritative copy.

**Which launcher copy fires, and its added element (#3397, #3386).** A client `NetMsg::Fire` (`MsgFire`) carries `cell`, the inventory cell of the fired launcher (wire: varint cell+1, 0 = none). `hostserver.cpp:OnFire` passes it to `Ranged_MakeShot`, which turns a cell that is out of range or holds a different id than the held item into -1; then `LauncherData` (ranged.cpp) or the thrown-spear search takes the first carried copy of the id (first with a record for a launcher). The copy record goes through `Weapon_AddedDamage` (a bow or sling is not composed: it uses `Gear_ModsOf("ranged", data)`, `Gear_KindsOf("ranged")`) into `ProjSpawn::addedAmount/addedType`, scaled by `Launcher_DamageShare` (a quick bow shot gets less; GUESS); `Tell()` copies them into `ProjHit`, `ShotDamage` into `DamageEvent::extraAmount/extraType`. A host builds a joined player shot itself from the remote inventory (cell -1, copy found by id). Creature (listener 0) and spell shots set none. Caveat: the host keeps its own copy of a joined inventory, so cell numbers match only if the grid layout does; a mismatch picks another same-id copy, never a different item. Trap: a host with two bows of one id picks the first with a record, not the one held. Tests: `Ranged.FireCellPicksTheCopy`, `Ranged.AddedDamage*`, `Melee.AddedElementOnALauncherCopy`, NetProto self-test "fire".
