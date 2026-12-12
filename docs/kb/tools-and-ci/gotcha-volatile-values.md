---
id: tools-and-ci.gotcha-volatile-values
title: Cards never state volatile values (protocol numbers, tier bounds); they cite the source file and line instead
kind: gotcha
area: tools-and-ci
topics: [kb, cards, protocol]
sources: [docs/notes/sessions.md, src/space/researchgate.h]
paths: [docs/notes/sessions.md, src/space/researchgate.h]
confidence: code-verified
verified: 2026-12-12 aa99a59b Tools and CI
status: draft
---
**Rule:** a value that changes often - the current kNetProtocol number, the research tier-bound constants, the save
version, a known-failures line - is never stated as a number or value inside a knowledge card. The card cites the
source file and line where the value lives and tells the reader to read it there. A stated value goes stale within
one merge cycle; a citation does not.

**Verified sources on staging:**
- `docs/notes/sessions.md:166` - the kNetProtocol bullet: the current number is read from `src/engine/netproto.h`
  (the bullet says to read it there, never from the notes), and the next number is reserved in
  `tools/ci/protocol_reservations.txt` before it is used.
- `src/space/researchgate.h:56` - the tier milestone constants `kFirstMilestoneTier`, `kLastMilestoneTier` and
  `kRequiredMilestoneTier` live there (the path is `src/space/`, not `src/engine/`). A card that needs a tier bound
  cites this line; it does not restate the numbers.
