---
id: tools-and-ci.recipe-recover-card-body-from-proposal
title: "Recover a redo run's card body from the kb_proposals text field"
kind: recipe
area: tools-and-ci
topics: [delegates, knowledge-base, specs]
sources: [docs/delegates/protocol.md, infrastructure.gotcha-spec-lint-feature-branch, "kb_proposals output, proposal 1334, run kb-sentinel-flake-card-redo2-3893", "#3893"]
paths: [docs/delegates/protocol.md]
confidence: session-claim
supersedes: []
verified: 2026-12-15 a4925c38 kb-recover-card-fix-3893
status: draft
---
A redo envelope that tells a delegate to rebuild a card "from the last saved spec in <sibling run folder>" cannot be honoured as written: the delegate protocol lets a delegate read only its own run folder and never another run's (docs/delegates/protocol.md). The body is still recoverable: kb_proposals(status=all, area=<area>, full=true) returns every proposal's text field, and for a card-writing proposal that text is the full proposed card body; its sources and paths name the files and issues behind it. Rebuild the card from that text plus the envelope's correction list, then verify every symbol and path it cites against the base branch with code_grep or code_body before writing the spec: a proposal can cite a symbol that never reached staging.
After rebuilding, check the recovered body against the envelope's correction list: apply every correction it names before writing the spec. A saved spec can still be passed by name (spec_file '<task>/<chunk>' resolves across runs), but its text cannot be read or amended. If kb_proposals returns no matching proposal, stop and escalate to the coordinator instead of reconstructing the card from memory.
