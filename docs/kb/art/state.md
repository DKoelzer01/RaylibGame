---
id: art.state
title: Where the art pass stands: coverage, open issues, blocked items (2026-12-04)
kind: state
area: art
topics: [status, open-problems, coverage]
sources: ["#2450", "#2452", "#2453", "#2454", "#2456", "#2465", "#2545", "#2557", "#2559", "#2672", "#2685", "#2774", "#1996", "#2882", "#2678", "origin/art-2559-joint-ports aad8447f", resources/data/models.txt, tools/art/rebuild_all.sh, src/space/machinemodels.cpp:SubmitBeltPorts, "C:/Users/dewey/RaylibGame-art/build/session-handoff.md 2026-12-01 08:05"]
paths: [resources/data/models.txt, tools/art/rebuild_all.sh]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 0f04f969 Art
status: reviewed
---
Issue states read 2026-12-04; check `issue_get`. The Art session paused on 2026-12-01.

**Done on staging.** The pipeline (loader, registry, hot reload, GPU draw, skinning, tints, machine looks) and a
first-pass model for nearly everything: 128 models.txt lines, 131 `.glb` files. The user accepted the first pass on
2026-11-30 and asked for full coverage (#2672 (art coverage): batches A-H, all eight PRs merged). Most art issues
stay open with `fixed in open PR` because nothing has reached develop.

**Open and unfinished**
- #2559 (conduit mini-ports), under #2557 (dynamic attachment ports): staging draws belt chutes and shaft bearings
  only (`SubmitBeltPorts`, `SubmitShaftPorts`). `port:pipe` and `port:cable` have models and no draw call. The
  rewrite (`SubmitConduitPorts`: ports from `Conduit_Joints`, a model per run kind, on the run's centreline) is a WIP
  commit on `origin/art-2559-joint-ports`: it builds, its scenario was never run, no PR.
- #2685 (smoke from the wrong corner of a turned .glb machine): not on staging; its fix commit missed the merge of
  PR #2678 and waits on that branch (`art.gotcha-smoke-not-turned`). Ready.
- #2454 (model pipeline): glTF-Validator and gltfpack are not installed (the download was refused; the user's
  call); no LOD (with Lighting).
- #2774 (magical creature rendering, Lighting): translucent bodies; until then BLEND is an alpha test.
- Y-axis rotation machines (millstone, steam lab, steam assembler) take shafts top and bottom, which clashes with
  their top details. No issue yet; a question for the user. Art recommends a side shaft port for those three.

**Waiting on the user**
- #2456 (local art model on deweyserver): study done (its comment of 2026-11-30 00:00): keep scripted Blender for
  meshes, rigs and clips; trial FLUX.1 schnell for base-colour textures; skip mesh and motion generation. The trial
  needs the user's yes. The file that comment names, docs/art/local-model-study.md, is not on staging.
- #1996 (Blender refinement pass): Backlog; the second pass "comes later".
- Budgets (256 KB, 512 px) are still GUESSes (`art.switch-budget-guesses`).

**Things a spec writer should distrust**
- docs/art/assets.md: "Not wired yet" for the runner's LFS pull (it is wired, `art.contract-ci-lfs`); the example
  pack `ship` does not exist.
- docs/art/style-guide.md: "One tint per draw today" (`ArtTint` takes four materials); its z-mirror line
  (`art.gotcha-plot-mirror`); "riveted, bevelled plates" (#2839 removed rivets from tools and components).
- `tools/art/rebuild_all.sh` says it re-exports every model; its manifest lacks the rigged creatures (woolback,
  avatar, quadrupeds, clucker, lurker, shade), the fx meshes and the test model. No reason is recorded: an omission.
- Issue labels: check that a "fixed" commit is on staging (`art.gotcha-commit-after-merge`).

**Not in git:** every build script and tile lives on `Z:\art-sources\` only; whether it is backed up is not known
here. Art recommends keeping the `.py` scripts in the repo (the ruling bars `.blend` files, not scripts): the user's call.
