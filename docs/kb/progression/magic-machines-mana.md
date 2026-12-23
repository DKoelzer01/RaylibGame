---
id: progression.magic-machines-mana
title: Magic machines (siphon, dynamo, mixer, coil, transmutation) and the mana algebra
kind: subsystem
area: progression
topics: [magic, mana, machines]
sources: [docs/notes/sessions.md, src/space/magicmachines.h, src/space/mana.h, resources/data/mana.txt, src/space/transmute.h, resources/data/transmute.txt, src/engine/plots.h:PartType, "#1252", "#1347", "#2388", "#2393", "#2389", "#2392"]
paths: [src/space/magicmachines.cpp, src/space/magicmachines.h, src/space/mana.cpp, src/space/mana.h, src/space/transmute.cpp, resources/data/mana.txt, resources/data/transmute.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 591525d98 kb-factcheck-3893
status: reviewed
---
Magic is on by default; `RAYLIBGAME_MAGIC=0` turns it off. Progression owns magic crafting, machines and essence logistics; UI/UX and Adventure owns
spells, rituals and the adventure side (split of 2026-11-23, docs/notes/sessions.md).

**Mana siphon.** With a ley node near it (`nodesNear(dir, 8.0f)` in `magicmachines.cpp`; 8 m) it fills empty jars with the node's kind (`MagicMachines_SiphonJar` returns
`jar_<kind>`, for a compound outside the first slice its first base kind's jar; with no node `jar_none` and it idles). The main thread steers it: `MagicMachines_Update` (every 0.5 s; steering only on the
host) sets the machine's variant with `Factory::SetVariant`. Siphons on one node share its rate by taking turns (`MagicMachines_SiphonsTurn(ordinal, count, now)`,
slots of `kSiphonSlotSeconds` = 36.0 s; GUESS: a jar takes 30 s; #1347 (siphons on one ley node share its rate)).

**Mana dynamo.** An LV generator burning jars of mana (`machines.txt`); nothing to steer.

**Research table.** Not a machine: once the team has the Research Table page, standing within 6 m lets the Tome tab spend items for their aspects.

**Mana mixer and infusion coil** (#2393; both are **MV**: `machines.txt` gives them 128 V and their
`magic_items.txt` recipes take `mv_hull`; the "on LV" comment in `plots.h` is stale): part types
`ManaMixer` and `InfusionCoil`; on a pipe run they are members with
roles `RunRole::Mixer` and `RunRole::Coil` (`src/space/alchemy.h`).

**Mana algebra** (`src/space/mana.h`, `resources/data/mana.txt`): at most `kManaMaxKinds` (16) kinds; ops Base, Combine,
Invert, Cancel (A + ~A gives Aether). The original functions (`Mana_CombineAmounts`, `Mana_InvertAmount`, `Mana_ToAether`, `Mana_FromAether`,
`Mana_Split`) are float. Anything the factory uses must go through the
integer versions `Mana_CombineMeasures`, `Mana_InvertMeasures`, `Mana_ToAetherMeasures`, `Mana_FromAetherMeasures`
(permille; #2388 (integer mana algebra in permille)).

**Transmutation** (`src/space/transmute.h`, `transmute.txt`; #2389): rates are permille and never above 850 (`set circle 400`,
`chamber_lv 750`, `chamber_mv 850`, `gem_cap 500`); part types `TransmutationCircle` (by hand, strain from
`Transmute_HandStrain`), `TransmutationChamberLv`, `TransmutationChamberMv` (no strain). All
numbers are GUESS.

**Do not** call the float mana functions from sim-thread code, and do not make siphons faster by adding more on one node.
Scenarios: `magic/machines`, `magic/mixer`, `magic/mixer-pipes`, `magic/transmute`, `magic/chamber`.
