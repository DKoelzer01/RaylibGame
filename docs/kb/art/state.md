---
id: art.state
title: Where the art pass stands: coverage, open issues, blocked items (2026-12-04)
kind: state
area: art
topics: [status, open-problems, coverage]
sources: ["#2450", "#2452", "#2453", "#2454", "#2456", "#2465", "#2545", "#2557", "#2559", "#2672", "#2685", "#2774", "#1996", "#2882", resources/data/models.txt, tools/art/rebuild_all.sh, src/space/machinemodels.cpp:SubmitBeltPorts, "C:/Users/dewey/RaylibGame-art/build/session-handoff.md 2026-12-01 08:05"]
paths: [resources/data/models.txt, tools/art/rebuild_all.sh]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 e4296734 art-verify
status: draft
---
Issue states read 2026-12-04; check `issue_get`. The Art session paused on 2026-12-01; its handoff is from then.

**Done on staging.** The pipeline (loader, registry, hot reload, GPU draw, skinning, tints, machine looks) and a
first-pass model for nearly everything: 128 models.txt lines, 131 `.glb` files. The user accepted the first pass on
2026-11-30 and asked for full coverage (#2672 (art coverage), batches A-H; all merged per the handoff,
unverified). Most art issues stay open with `fixed in open PR` because nothing has reached develop.

**Open and unfinished**
- #2559 (conduit mini-ports), under #2557 (dynamic attachment ports): staging draws belt chutes only
  and shaft bearings (`SubmitBeltPorts`, `SubmitShaftPorts`). `port:pipe` and `port:cable` have models and table lines
  but no draw call; no `SubmitConduitPorts` exists on staging (the handoff puts it on an unmerged branch, unverified).
- #2685 (smoke from the wrong corner of a turned .glb machine): not fixed on staging, though merged PR #2678
  claims it (`art.gotcha-smoke-not-turned`).
- #2454 (model pipeline): glTF-Validator and gltfpack are not installed (a download was refused; the user's call);
  no LOD (with Lighting).
- #2774 (magical creature rendering, Lighting): translucent bodies; until then BLEND is an alpha test.
- Y-axis rotation machines (millstone, steam lab, steam assembler) take shafts top and bottom, which clashes with
  their top details: an open design question for the user (handoff; no issue found).

**Waiting on the user**
- #2456 (local art model on deweyserver): the handoff says the study recommends a FLUX.1 schnell trial for
  textures (unverified: the issue's last comment, 2026-11-30, says not started).
- #1996 (Blender refinement pass): Backlog; the second pass "comes later".
- Budgets (256 KB, 512 px) are still GUESSes (`art.switch-budget-guesses`).

**Things a spec writer should distrust**
- docs/art/assets.md: "Not wired yet" for the runner's LFS pull (it is wired, `art.contract-ci-lfs`); the example
  pack `ship` does not exist.
- docs/art/style-guide.md: "One tint per draw today" (`ArtTint` takes four materials); its z-mirror line
  (`art.gotcha-plot-mirror`); "riveted, bevelled plates" (#2839 removed rivets from tools and components).
- `tools/art/rebuild_all.sh` says it re-exports every model, but its manifest has no line for the rigged creatures
  (woolback, avatar, quadrupeds, clucker, lurker, shade), the fx meshes or the test model: a tile change does not
  rebuild those.

**Not in git:** every build script and tile lives on `Z:\art-sources\` only. Whether that folder is backed up is not
known here.
