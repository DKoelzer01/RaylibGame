---
id: art.decision-art-rulings
title: The art overhaul rulings: low-poly, LFS exports, code fallback, sources on the share
kind: decision
area: art
topics: [style, lfs, fallback, ownership]
sources: ["docs/notes/decisions.md Art overhaul and content workflow (user, 2026-11-29, #2450)"]
paths: []
confidence: doc-derived
supersedes: []
verified: 2026-12-04 e4296734 art-verify
status: draft
---
Keep the low-poly look; `.glb` exports in Git LFS in this repo, `.blend` sources on the share only; code models stay as the fallback, swapped one model at a time, small PRs into staging; Art owns the pipeline, Tools and CI the editor (#2455), Lighting the renderer side; budgets are GUESSes; the style-test slice was woolback, avatar, anvil, pickaxe.
Where: docs/notes/decisions.md, "Art overhaul and content workflow (user, 2026-11-29, #2450)".
Not decided there: splitting the engine into its own repo (#2457).
