---
id: tools-and-ci.invariant-agent-runs-leave-the-desktop-alone
title: Nothing a tool or agent runs may take focus or send real input on the user's PC
kind: invariant
area: tools-and-ci
topics: [machine, desktop, windows, input, scripts]
sources: [CLAUDE.md#The machine slot, docs/notes/incidents.md, "#2589", "#387", "#2065"]
paths: [CLAUDE.md, tools/slot.sh]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 b86e3ffe Tools and CI
status: reviewed
---
The PC is the user's home machine (user, 2026-11-30). A script, hook, bench or helper that an agent starts must:
- open game windows unfocused (benches and `--play-new` already do, #387);
- never send real keyboard or mouse input to the desktop: no computer-use or desktop-control tools, no SendKeys or
  SendInput. Scenario input is synthetic, inside the game;
- start helper processes hidden (`-WindowStyle Hidden`, no new console window);
- keep run output off C: (captures and bench output go to `Z:\claude-media\...`; #2065).

If broken: spike S6 (#2589) typed and clicked into the user's own session. A window that steals focus is an incident:
add a line to `docs/notes/incidents.md`.

The machine slot does not cover this: it guards session against session, not the user
(`tools-and-ci.machine-slot`). An unfocused window that leaves the user's work alone needs no consent (user,
2026-12-01, session-claim); anything else that opens a window while the user is at the PC is asked first.

For a spec: a new tool script that launches a process on the PC states how it stays hidden and unfocused.
