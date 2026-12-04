---
id: core.state-owner-answers
title: The Coordinator's answers to the extraction and verify passes' conflicts (2026-12-04)
kind: state
area: core
topics: [state, conflicts, stale-docs, saves, parts, static-checks]
sources: ["#2986", src/engine/saveversion.h:kSaveVersion, src/engine/netproto.h:kNetProtocol, src/space/netclient.cpp, src/engine/net.cpp:Net_Poll, tools/ci/static_checks.sh, tools/ci/reservation_clash.sh, .github/workflows/selfhosted.yml, "docs/notes/decisions.md OpenGL 4.3 is required (user, 2026-11-13)"]
paths: [CLAUDE.md, docs/notes/architecture.md, docs/notes/decisions.md, tools/ci/static_checks.sh, tools/ci/reservation_clash.sh, CMakeLists.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
Where code and text differed, which stands (area review, staging b86e3ffe). The stale texts are listed on #2986 for
a docs fix; until then trust this card.

1. **Save version:** the code stands: `kSaveVersion` 14, `kOldestSaveVersion` 13, the table `kWorldStepTable`.
   architecture.md ("Saves and migrations": 13, "reads up to 13", `kWorldSteps`) is stale.
2. **Part order:** the append rule stands, for `NetPart::type` and the range predicates. Its reason in CLAUDE.md
   ("saves ... depend on it") and the enum comments at `LvLab` and `Lever` are stale since save 14.
3. **`kNetProtocol`:** read netproto.h (88 at this commit). CLAUDE.md's "staging = 43" is history, not the value.
4. **argv loops:** main.cpp's big flag loop is braced; the trap is the early and one-line loops
   (`core.gotcha-main-argv-loop`). CLAUDE.md's wording is too broad; the caution holds.
5. **GL 3.3:** the ruling stands (4.3 required, no fallback). The CMakeLists.txt comment about "3.3-only GPUs" is stale.
6. **Static check numbers:** the script body stands (`core.test-map-static-checks`): every error row fails the job.
   Stale: the header's list (8 twice, no 13) and exit-code line; "check 7" in .github/CI.md and reservation_clash.sh.
7. **Client part types:** a client applies a `PlotEdit`'s part type unchecked (the host refuses `>= Count`); today
   the equal protocol number is the only guard. A client-side `>= Count` refusal would be a small hardening; no
   issue is filed for it yet.
8. **Network callbacks** run on the thread that calls `Net_Poll` (`core.threads`).
9. **New background work** goes to `WorldJobs()` unless it must outlive the world or block on I/O: the Coordinator's
   recommendation, not a user ruling (session-claim).

Open, for the user: who keeps the core cards current. Recommendation: the Coordinator, with `kb_stale` for core
paths checked when a PR that touches them merges.

Not answered here: `PlanetField::claimPond` (water's card owns it); decisions.md lacks the art rulings of #2550 and
#2839 (the Art session's to add).
