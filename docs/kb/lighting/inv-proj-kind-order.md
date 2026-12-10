---
id: lighting.inv-proj-kind-order
title: The first three projectiles.txt rows are Stone, Spear, Dart
kind: invariant
area: lighting
topics: [projectiles, protocol, data]
sources: [src/space/projectiles.h:ProjKind, src/space/projectiles.h:Proj_KindNamed, resources/data/projectiles.txt]
paths: [resources/data/projectiles.txt, src/space/projectiles.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
**Invariant:** rows 1-3 of `resources/data/projectiles.txt` are the creature shots stone, spear, dart, in that order, matching `enum class ProjKind : uint16_t { Stone, Spear, Dart }`. New kinds are appended after them and found by name with `Proj_KindNamed(id, out)`.

**Why:** creature-shot network messages send the kind as the number 0, 1 or 2, and code refers to the three by enum value.

**If broken:** a host and a client with the same build still agree, but creature throws show and behave as another kind (a dart flying as a stone, wrong damage and gravity); a mixed-version pair disagrees. `Proj_Kind(k)` returns the first row for an unknown kind, so errors are silent.

**In a spec:** "append a row to projectiles.txt; look it up with `Proj_KindNamed`". Never insert or reorder. The same append-only rule holds for part types (CLAUDE.md).

**Tests:** unit `Projectiles.KindsComeFromTheDataFileWithTheCreatureShotsFirst`; `combat/spell-bolt` checks that the named rows `spell_bolt_fire` and `spell_bolt_frost` load.
