---
id: tools-and-ci.gotcha-busybox-bash
title: bash on the PC may be busybox - gate scripts fail quietly
kind: gotcha
area: tools-and-ci
topics: [shell, busybox, slot, scripts]
sources: [tools/slot.sh, tools/sandbox.sh, docs/notes/incidents.md, "#1477", "#1488"]
paths: [tools/slot.sh, tools/sandbox.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 tools-and-ci-verify
status: draft
---
**Symptom:** on 2026-11-21 a session ran the game without the machine slot. `tools/slot.sh` had failed, and nothing
showed it.

**Cause:** the build needs `/c/raylib/w64devkit/bin` on PATH, and that folder has a `bash` that is busybox, not GNU
bash. Scripts that use bash features failed under it. The call was written `slot.sh ... | tail && game.exe`, and a
pipe hides the left side's exit code.

**Fix (#1488):** the gate scripts (`tools/slot.sh`, `tools/sandbox.sh`) re-run themselves under Git's bash when they
detect busybox.

**For new scripts and specs:**
- a script that guards something starts with the same re-exec lines (copy them from `tools/slot.sh`);
- never put a pipe between a gate and `&&`: `a | tail && b` runs `b` whatever `a` did. Use `tools/quiet.sh -- a && b`;
- test a new tools script once with the w64devkit PATH set.
