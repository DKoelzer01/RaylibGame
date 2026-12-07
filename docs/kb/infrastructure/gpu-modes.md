---
id: infrastructure.gpu-modes
title: Normal, bench and local mode: who gets the GPUs
kind: subsystem
area: infrastructure
confidence: code-verified
sources: ["deweyserver ~/llm/local-mode.sh", "deweyserver ~/llm/bench/bench-mode.sh", "#2929", "#2974"]
paths: []
verified: 2026-12-04 dbee6a5e Deweyserver Infrastructure
status: draft
---
Three states decide what the two GPUs do.

| Mode | 5060 Ti | 3070 Ti | code_worker | CI GPU jobs |
|---|---|---|---|---|
| normal | llm-small + embed + rerank | CI | runs | run |
| bench (`~/llm/bench/bench-mode.sh on`) | a bench server (llm-small stopped) | CI | waits | run |
| local (`~/llm/local-mode.sh on [model]`) | llm-router, both cards | llm-router | waits | paused |

- **local mode** refuses while llm-small is answering (unless `--force`), writes `~/runner-stack/PAUSE` and waits up
  to 30 min for the running CI job, writes `~/llm/LOCAL_MODE` (code_worker starts no job; the watchdog leaves llm-small
  stopped), stops llm-small and ComfyUI, starts llm-router. `off` reverses it. The 30-min CI drain is the slow part of
  any both-card swap.
- **bench mode** (since 2026-12-03) is local mode for code_worker only: CI keeps the 3070 Ti, so bench wall times are
  noisier (CI builds take CPU). `off` is the same as local mode off.
- `~/llm/LOCAL_HOLD` (a file) is set by long bench scripts so nothing else turns local mode off under them.
- Art mode (`~/llm/art-mode.sh`) gives the 5060 Ti to ComfyUI; the watchdog ends it after ART_MAX_MIN.

Scripts that switch modes restore in a `trap` (INT TERM HUP), and the last line of their log says what they restored.
Check the current state with `cat ~/llm/LOCAL_MODE` and `ls ~/runner-stack/PAUSE`.

Do not: stop embed/rerank without restarting them (notes_search, code_search and issue_similar fail); start a
both-card server without local mode (CI's GPU jobs would OOM); turn a mode off while another script holds LOCAL_HOLD.
