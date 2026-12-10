---
id: infrastructure.benches
title: How to run the local-model benches (coder, diagnoser, ops, speed)
kind: recipe
area: infrastructure
confidence: code-verified
sources: [tools/llm-bench/README.md, "deweyserver ~/llm/bench/overnight-2975.sh", "deweyserver ~/llm/bench/ops-2985.sh", "#2095", "#2973", "#2984", "#2982"]
paths: [tools/llm-bench/README.md, tools/llm-bench/mktask.py]
verified: 2026-12-04 dbee6a5e Deweyserver Infrastructure
status: draft
---
All benches live in `~/llm/bench` on deweyserver; helpers are in `overnight-2975.sh` (source it). Results and progress
go to `~/llm/bench/bake2-2970.log` (one line per event, `say`).

- **Coder** (9 real code_worker tasks, `$TASKS9`): `mkagent <name> '<sampling fragment>'` makes a copy of the agent
  with that sampling, then `bench <lane> <port> $B/run-<name>.sh <label> $TASKS9`; one JSON line per task (pass,
  hidden_pass, steps, wall_s, gen_tok_s). 100 steps a task, 45 min timeout (a timeout writes no row, #2982).
  From the PC: `pcbench-2974.sh` on deweyserver through an ssh reverse tunnel (PC :8081 -> server 127.0.0.1:18080).
- **Diagnoser** (#2973, failed code_worker jobs: find the fault, guess the cause): `mkdiag2 <name> '{json}'`, then
  `diagrep <lane> <port> <name> <rep>`; results in `diag2-results.tsv` (model, case, rep, truth, answer). Three reps.
- **Ops** (#2984): Claude Code driven by a local model in a throwaway container, 6 tasks (t1 logs, t2 crash loop,
  t3 compose change, t4-t6 audits): `ops-2985.sh <executor>`; t1-t3 scored by rubric, t4-t6 by review.
  `ops-pc-2985.sh` uses a model served by the PC (tunnel 18081 + relay.py on the docker bridge).
- **Speed**: `tput <port> <n> <label>` (n parallel requests); `loadgen.py` for 1-8 sessions with long prompts.

Run benches in bench mode (5060 Ti) or local mode (both cards); see infrastructure.gpu-modes. Queue scripts wait for
each other with `pgrep -f` and restore modes in a trap; one script per hold.

Do not: compare runs across llama.cpp images without saying so; leave a bench server running (`keep <name>` removes it).
