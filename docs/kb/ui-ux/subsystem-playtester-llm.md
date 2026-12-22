---
id: ui-ux.subsystem-playtester-llm
title: AI playtester LLM policy - env switches, look verb, goto targets
kind: subsystem
area: ui-ux
topics: [playtester, llm, scenarios]
sources: ["tests/scenarios/playtest_tier0_llm.cpp", "src/space/ptpolicyllm.cpp:PtPolicy_IsLook", "src/space/ptframe.cpp:PtFrame_GrabBase64", "src/space/ptllm.cpp", "src/space/ptparse.cpp", "docs/project/design/ai-playtester.md", "#3201", "#3218", "#3229"]
paths: [tests/scenarios/playtest_tier0_llm.cpp, src/space/ptpolicyllm.cpp, src/space/ptpolicyllm.h, src/space/ptllm.cpp, src/space/ptframe.cpp, src/space/ptparse.cpp, src/space/ptaction.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 e832bc73 kb-review
status: draft
---
The LLM-driven playtester (scenario `playtest/tier0-llm`) has no command-line flags: its knobs are env switches read in
the scenario's first step (tests/scenarios/playtest_tier0_llm.cpp): `RAYLIBGAME_PLAYTEST_LLM_URL` (model server; unset
means the scenario skips), `_OUT` (report dir), `_TURNS` (max turns, 300 when unset or <= 0), `_MODEL`, `_LOOK` (turns
on frame grabs and the "look" verb) and `_LOOK_EVERY` (every Nth model turn the prompt carries the frame without being
asked; 0 = off; needs `_LOOK` too). A task that says "add a flag next to the other --pt- flags" has no such place:
follow the env style.

**Command override.** `RAYLIBGAME_PLAYTEST_LLM_CMD` (raw getenv in `PtLlm_Call`, src/space/ptllm.cpp) replaces the whole
HTTP call with a command whose stdout is the reply body, so a unit test can fake a model with no server. The API key still
travels only in the bodyFile + ".authheader" file, never on the command line.

**Look verb.** Handled entirely in `PtPolicy_Llm::Next` (src/space/ptpolicyllm.cpp), not ptaction.cpp:
`PtPolicy_IsLook` spots a reply whose last `ACT:` line is "look"; Next calls `cfg.frameGrab` and retries once with the
base64 PNG as the chat request's image. The grab (`PtFrame_GrabBase64`, uses `LoadImageFromScreen`) must run on the main
thread; Next runs there, inside a scenario step. One look per turn.

**Goto targets.** `src/space/ptparse.cpp` validates only the verb list; the target word is passed through to the runtime
(`gAct.verb == "goto"` in src/space/ptaction.cpp). A new goto target needs ptaction.cpp only. But the LLM system prompt
in ptpolicyllm.cpp lists the valid targets in prose and is not generated from the runtime: edit it by hand, or the model
never learns the target (it missed "spot" before #3201). The file holds two such prompt texts; keep them in step.

"stone" means two things: `goto stone` walks to a loose stone pickup (a plant, within 400 m), while `mine stone` digs
Rock voxels found by the ore-grid search. `mine clay` and `mine dirt` use the shallow ring search instead. "Rock is far
away after goto stone" is this split, not a bug.
