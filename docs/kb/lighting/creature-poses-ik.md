---
id: lighting.creature-poses-ik
title: Creature foot IK, humanoid combat poses and pose transitions (visual only)
kind: subsystem
area: lighting
topics: [creatures, animation, avatar]
sources: [src/space/creaturelegs.cpp:legs::Solve, src/engine/animblend.cpp, src/space/avatar.cpp, "#3088", "#3240", "#3276"]
paths: [src/space/creaturelegs.cpp, src/engine/legik.cpp, src/engine/animblend.cpp, src/engine/animblend.h, src/space/avatar.cpp, resources/data/anim_transitions.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
**Foot IK (#3088).** `src/engine/legik` (SolveTwoBone, StrideCycle, QuadGait; pure maths, `LegIk.*` tests) and `creaturelegs` (`legs::Solve` per creature, keyed by net id, solved once per GameClock value). The visual stride is sized from the leg and advanced by distance walked, so stance feet do not slide; the sim gait is untouched. Within `legs::kNearRange` 35 m (GUESS): ground probes on the density surface at each foot lift-off, planted feet locked body-local, body pitch/roll/drop from the feet (draw the body through `Result.figure`; foot targets are in the pre-figure frame). .glb rigs: any 'shin*' node under 'leg*'/'thigh*' is a leg; code models use `CodeLegLayout`. `RAYLIBGAME_FOOT_IK=0` disables. Cost 0.04 ms/frame for 60 creatures at -O3.

**Combat poses (#3240).** `avatar.cpp:CombatOf` builds a whole-body pose from `AvatarState`'s visual-only fields (combat, combatT, heavy, guard, hitAge, hitSide, parryAge, stagger, wary), filled by `HumanoidOf` and the gym replay. Never sent over the net, so remote players show only the arm swing. `RAYLIBGAME_COMBAT_POSE=0` gives the old arm-only swing.

**Transitions (#3276).** `CombatNow(an, a, now)` once per avatar per frame (after Animate, even out of view) calls `BlendCombat`, which packs 12 channels and runs `animblend::Update`. A state change (phase from->to, guard/wary/stagger on/off, a new hit or parry) starts a transition: offset = last output - new target, decayed critically damped with w = 5.83/blend. Several changes in one frame = one transition (the longest time; interrupting if any is). Table `resources/data/anim_transitions.txt` (`<key> <blend s> <interrupt 0|1>`); the built-in copy `kBuiltin` in animblend.cpp must match the file (`AnimBlendTable.GameFileMatchesBuiltin`). `RAYLIBGAME_ANIM_BLEND=0` turns it off. Gotcha: blend times are 2 % points, so 0.06-0.08 s reads as a 2-3 frame whip; interrupt rows were tuned to 0.10-0.15 s. Non-humanoid .glb creatures have no combat clips, so nothing blends there.
