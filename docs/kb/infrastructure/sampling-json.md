---
id: infrastructure.sampling-json
title: Sampling settings passed as JSON must be a whole object
kind: gotcha
area: infrastructure
topics: [benches, diagnoser]
sources: ["#2973", "diag2-results.tsv rows -VOID-sampling"]
paths: []
confidence: code-verified
verified: 2026-12-04 dbee6a5e Deweyserver Infrastructure
status: draft
---
`DIAG_SAMPLING` (diag_agent.py) is parsed with json.loads and merged into the request; a bare fragment such as `"temperature": 0.6` raised at step 1 and every diagnoser run of night3 was void (2026-12-04). Pass `{"temperature":0.6,"top_p":0.95,"top_k":20}`. The coder agent's sampling (mkagent) is the opposite: a fragment spliced into a Python dict literal.
