---
id: core.gotcha-positional-data-tables
title: "In some data tables the line order is identity (saves, the network, the world seed): append, never insert or reorder"
kind: gotcha
area: core
areas: [core, progression, water, space, ui-ux, lighting]
topics: [data, saves, protocol, order]
sources: [resources/data/fluids.txt, resources/data/ores.txt, resources/data/bodies.txt, resources/data/bodies_asteroids.txt, resources/data/projectiles.txt, resources/data/multiblocks.txt, resources/data/cache_openers.txt, resources/data/spelltokens.txt, resources/data/machine_tiers.txt, resources/data/foci.txt, src/engine/netid.h]
paths: [resources/data/fluids.txt, resources/data/ores.txt, resources/data/bodies.txt, resources/data/bodies_asteroids.txt, resources/data/projectiles.txt, resources/data/multiblocks.txt, resources/data/cache_openers.txt, resources/data/spelltokens.txt, resources/data/machine_tiers.txt, resources/data/foci.txt]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
Symptom: after a "tidy-up" of a data file, old saves show the wrong fluid, ore or casing; a client sees another shot
than the host; or the same seed makes another world.

Cause: most tables are keyed by a string id, but these say in their own header comments that position or a code is
what gets stored or sent (headers read at b86e3ffe; the loaders were not read):

| file | what the order or code is |
|---|---|
| `fluids.txt` | the kind = line position; saves and the GPU kind table index by it (`water.contract-saves`) |
| `ores.txt` | row order = the kind index sent to the shader (at most 255 kinds); deposits and pockets also roll in row order |
| `bodies.txt`, `bodies_asteroids.txt` | bodies draw from the world seed in file order, and a Body NetId is its creation order (`core.netid-not-pointers`): reordering changes the world, saves and joins |
| `projectiles.txt` | the first three rows are the creature shots; net messages send 0, 1, 2 |
| `multiblocks.txt` | `Part::material` of a casing, hatch or controller = its index in the file's lists |
| `cache_openers.txt` | `n` (1-7) is saved in the cache part |
| `spelltokens.txt` | the 2-letter code is what saved spell programs store: never reused or renamed |
| `machine_tiers.txt`, `foci.txt` | tiers are numbered from 0 in file order |

What to do:
- New entries go at the end of their list; never insert, reorder, renumber or delete a shipped line.
- A data spec for one of these files says "append after the last entry" and names that entry.
- `spelltokens.txt`: the unit test `SpellTokens.LoadsTheShippedTable` (src/space/spelltokens.cpp) asserts the row count, so
  the change that appends a token updates that number too. Tests there also pin some token indices.
- For any other table, read its header and its loader before changing the order (`core.data-files`).
- A change that does alter stored meaning is a save or protocol change (`core.versioned-numbers`).
