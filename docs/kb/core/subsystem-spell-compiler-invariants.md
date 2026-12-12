---
id: core.subsystem-spell-compiler-invariants
title: Spell-compiler invariants: node provenance, trigger timing, the duplicated skip predicate
kind: subsystem
area: core
topics: [spells, spell-compiler, determinism]
sources: ["src/space/spellcompile.cpp", "src/space/spelleditor.cpp", "#427", "#428"]
paths: [src/space/spellcompile.cpp, src/space/spelleditor.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 2689f298 kb-cards-ui-core-inv
status: draft
---
spellcompile.cpp holds three invariants. (1) Each plan node records the graph node it came from (`pn.graphNode = node`, with `pn.parent = ctx.scope`) when the node is processed. (2) Trigger timing: rounds = `tt.eachBounce ? pn.bounces : max(1, tt.pulses)`; when `tt.pulses > 0` each round's `pulseTick = tt.pulseTicks * (k + 1)` for 0-based k, and an each-bounce trigger gets `bounceIdx = k + 1`. (3) A trigger is skipped when its pulseTick is beyond its token's pulseTicks or its bounceIdx > 1 (#2898); the same predicate appears in spellcompile.cpp and again in spelleditor.cpp.

Why: the editor previews the same timing the compiler emits; a divergence between the two copies shows up as an editor/compile mismatch (#2898). Do not edit the skip predicate in one file only - change spellcompile.cpp and spelleditor.cpp together.
