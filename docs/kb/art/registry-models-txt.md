---
id: art.registry-models-txt
title: models.txt and the registry: line grammar, ArtModelFor, hot reload
kind: subsystem
area: art
topics: [models-txt, registry, hot-reload, data]
sources: [src/engine/artregistry.h, src/engine/artregistry.cpp:ParseModelTable, src/engine/artregistry.cpp:ArtModelFor, src/engine/artregistry.cpp:ArtModels_Poll, src/engine/artregistry.cpp:LoadTable, src/engine/artregistry.cpp:StartLoad, resources/data/models.txt, "#2454", "#2558"]
paths: [src/engine/artregistry.cpp, src/engine/artregistry.h, resources/data/models.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 e4296734 art-verify
status: draft
---
**Lines** (`ParseModelTable`; `#` starts a comment anywhere on a line):
- `model <kind>:<name> <file>.glb [scale <s>] [yaw <degrees>] [offset <x> <y> <z>]`: the file is under
  `assets/models/`. The id must contain `:`; the file must end in `.glb`; scale must be > 0. A repeated id: the later
  line wins. `ModelEntry::placement()` = scale, then yaw about +Y, then offset (metres).
- `clip <game state> <clip name>`: belongs to the model line above it. A state with no line plays the clip of its own
  name (`art::ClipFor` returns -1 when neither exists).
- `attach <attached id> <host id> <adapter id> <x> <y> <z>`: an adapter model drawn where two parts touch (`art.machine-part-art`).
- Any other first word, or a bad option, is an error: parsing **stops at that line**, logs a warning with the line
  number, and only the entries before it are used.

**Ids in use** (the callers build them as strings): `part:<item>`, `creature:<species id>`, `avatar:player`,
`item:<item or tool type>`, `proj:arrow`, `port:belt|pipe|cable|shaft|tuyere`, `workpiece:bloom|bar|head`.

**Lookup.** `art::ArtModelFor(id, &entry)`: null when the id has no line, the load has not finished, or it failed.
The first call for an id starts its load (`StartLoad`: a job at priority 5.0 on `WorldJobs()`, or inline when the
registry was initialised with `jobs = null`, as the unit tests do). So the first frames after start draw code models.
Without an `ArtModels_Init` call the first use takes `resources/data/models.txt` and `assets/models/`.

**Poll.** `art::ArtModels_Poll(nowSeconds)`, once a frame: swaps in finished loads and returns how many. Every 0.5 s
(`kCheckEvery`) it compares modification times: a changed models.txt is re-read (`LoadTable` keeps slots whose id and
file are unchanged), a changed `.glb` that was requested is reloaded. A reload that fails logs a warning and **keeps
the model already shown**; a first load that fails logs "draws its code model".

**Tests.** `art::ArtModels_TestEntry(id, file)` adds an entry as if models.txt ended with it; it survives table
reloads until `ArtModels_Init` or `ArtModels_Shutdown`.

Do not: put a typo'd line in the middle of models.txt (every model after it silently falls back to code; the unit
test `ArtRegistry.ShippedModelsLoad` catches a parse error); hold a `ModelEntry*` across a poll (`art.invariant-registry-main-thread`).
