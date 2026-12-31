---
id: space.subsystem-plot-section-ring
title: "Plot::readSections ring: lost rule, wrap, what raises ringFloor, and the version bump sites"
kind: subsystem
area: space
topics: [plots, fluids, snapshots]
sources: [src/engine/plots.h:Plot::readSections, src/engine/plots.cpp:touchSection, "#3652"]
paths: [src/engine/plots.cpp, src/engine/plots.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 coordinator-15 kbpilot
status: draft
---
The plot's section ring (`src/engine/plots.cpp`, types in `plots.h`) feeds the fluid snapshot reader in `src/engine/fluid.cpp`.
- **Ring:** `kSectionRingCapacity` = 1024 `SectionChange{plotVersion, key}` entries; `touchSection` appends one per section
  touched per version bump and, once full, overwrites slot `ringCount % 1024` (`ringCount` keeps counting).
- **Lost rule (`readSections`):** lost when `c.seen == 0` (fresh) or `c.seen < ringFloor`; when wrapped (`ringCount > 1024`)
  also lost when `c.seen` is older than the oldest held entry. A lost read still sets `c.seen = version` and visits nothing.
- **`markDirty`** touches the cell's section plus its six neighbours' sections: an interior cell touches 1 section; a cell
  on a section face, edge or corner (local coord 0 or 15 on one, two or three axes) touches 2, 3 or 4. Never expect 7.
- **`addBelt`/`removeBelt`:** `++version`, then `ringFloor = version`; they touch no section and add no cells. `removeBelt`
  with an unknown id returns false before any bump.
- **`retype`** refuses a retype to the part's own type before the version bump and needs identical footprint cells (Cube ->
  Ladder is valid: both are one cell). **`PlotSet::adopt`** assigns a fresh id, bumps the version and sets `ringFloor`.
- **`Plot::version` is bumped at seven sites:** `restore` (the body of `place` and `putAt`), `moveDecor` (a turn or nudge inside
  its cell), `remove`, `retype` (these iterate cells), `addRun` (belt and tube runs; `addBelt` calls it), `removeBelt`
  and `PlotSet::adopt`. Micro edits do not bump it. So "version unchanged" means cells unchanged, but "version changed" does NOT
  mean cells changed: a change-log consumer must accept an empty list for a bumped version.
- `restore`/`moveDecor`/`remove`/`retype` bump before touching sections, so one read delivers all sections they touched.
Tests: suite `PlotSectionRing` in `plots.cpp` (`FreshCursorReadsLost`, `WrappedRingLosesCursorOlderThanOldest`,
`RemoveDeliversTouchedSections`, `RetypeDeliversTouchedSections`, `BeltEditsRaiseRingFloor`, `AdoptRaisesRingFloor`).
