---
id: art.gotcha-blender-quiet-window
title: Headless Blender is a heavy run the slot guard does not see
kind: gotcha
area: art
topics: [blender, slot, quiet, process]
sources: [tools/art/build_model.sh, tools/art/rebuild_all.sh, "docs/notes/incidents.md 2026-11-29"]
paths: [tools/art/build_model.sh, tools/art/rebuild_all.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-04 e4296734 art-verify
status: draft
---
Symptom (incident 2026-11-29): Art ran a Blender export, about a minute of CPU, during the Lighting session's quiet
slot and spoiled its timing run.

Cause: the machine-slot hook guards game and test launches only. Blender, like any other CPU-heavy tool, starts
unchecked.

What to do: never call `blender.exe` directly. `tools/art/build_model.sh` runs `tools/slot.sh wait-quiet` first,
then Blender with `nice -n 10` and a 900 s timeout; `tools/art/rebuild_all.sh` goes through it for each of its 116
manifest lines (so a full re-export is long: use its filter argument or `FROM=`/`TO=`). A run only needs the slot
itself when it starts the game (the scenario afterwards), not for the export.
