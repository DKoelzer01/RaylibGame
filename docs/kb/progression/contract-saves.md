---
id: progression.contract-saves
title: The factory and research in saves
kind: contract
area: progression
areas: [progression, core]
topics: [saves, factory, research]
sources: [src/engine/factory.cpp:Factory::Save, src/engine/factory.cpp:Factory::LoadSaved, src/engine/saveversion.h:kSaveVersion, src/engine/plots.h:PartSaveName, src/engine/inventory.h:RetiredItem, src/space/research.h:ResearchState, tools/ci/protocol_reservations.txt, "#1881", "#1933", "#1302", "#1693", "#3770"]
paths: [src/engine/factory.cpp, src/engine/saveversion.h, src/engine/plots.h, src/space/research.cpp, src/space/researchgate.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 37dbf6d2b coordinator-15-kbp1
status: reviewed
---
`kSaveVersion` is 17 (`src/engine/saveversion.h`). A new version is reserved first as a `save <n>` line in
`tools/ci/protocol_reservations.txt` (static check, #1881 (save-version reservations, name palette)). Save-breaking
changes are noted in the PR (#1693 (versioned saves with migration steps)).

**The factory writes** (`Factory::Save`, text, per body): `machines N`, then
- `d 0 0 <deposit id> <units left>` per touched deposit;
- `b <plot> <run id> <item> <gap> ...` belt contents, 64 items a line;
- `m <plot> <part> <recipe index> <progress> <energy> <fuelEU> <n inputs> ... <n outputs> ...` plus optional tokens:
  `f` fuel, `w` water, `h` heat, `fire`, `alt`, `mode`, `pick`, `rn`, `dis`, `drng`, `dc`, `cc`, `fr`, `mbjob`, `mbluck`,
  `sum`, `cap`, `ecap`.

**Promises.**
- Items go by **name** (`name|record 1` with data, `2.50` for fractions). `LoadSaved` maps every word through
  `RetiredItem`: add a mapping when you rename or remove an item.
- A machine is matched by **plot and part index**. Loaded lines wait in `pendingStates` / `pendingBelts` until the plot
  reaches the sim; `Save` writes waiting ones back unchanged (#1933 (a save right after a load drops every machine)).
- A far plot in summary is advanced to now before it is written; mode and caps are saved (`sum`, `cap`, `ecap`; #1302).
- Part types are saved by name through the part palette (`PartSaveName`, `PartPalette_*`), not by enum number.
- A new optional token on the `m` line is backward compatible; a new positional field is not.
- Save writes a `machines N` header and the load reads exactly N machine lines after it: a new per-machine line type must count into N before the header is written (the `b` belt lines did the same). Additive tokens need no `kSaveVersion` bump.

**Recipe index:** the main recipe is saved as an index (`progression.gotcha-saved-recipe-index`), and `rn` carries its
first output's name (#3001). `ApplyLayout` drops an index that is out of range or another machine's, and with `rn` one
that now names another output. `mbjob` and `cap` write the index with its first output's name.

**Research** is per team: `team_research <id> ... team_research_end` (`ResearchState::Text` / `FromText`), with a
`ladder_migrated` line so the migration runs once. Each latched milestone writes one `milestone <tier> <line>` line;
when the `gMilestoneSaveFields` hook (src/space/research.h, installed by `ResearchGate_LoadMilestonesText`, #3770) is set
it appends ` T<tier>-<track>-<n>` plus ` latch` or ` persistent` - the milestone data line's track column (TEC, MAG, EXP
or CIV, default TEC) and its latch flag. The fields are additive trailing text: `FromText` loads an old two-field line
unchanged, a well-formed id wins over the fields and an unparseable id leaves the fields, and no `kSaveVersion` bump is
needed. In play `Mark` latches a line when it completes; a `persistent` line does not latch on its first pass (#3770).

**Magic** adds no factory save format: essence is a stack named `essence_<aspect>`; pipe runs' aspects and siphon and lab
variants are recomputed by the main thread.

Water's side: `water.contract-saves`.
