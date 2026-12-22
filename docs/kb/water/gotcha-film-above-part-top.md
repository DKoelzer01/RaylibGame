---
id: water.gotcha-film-above-part-top
title: A film on a placed block can float up to 12.5 cm over its top
kind: gotcha
area: water
topics: [films, parts]
sources: [src/engine/fluid.cpp:PartSolid, src/engine/fluid.cpp:SiteFor, "#4186"]
paths: [src/engine/fluid.cpp, src/engine/waterfield.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kbw-factcheck
status: draft
---
The fluid grid (0.25 m, per site) is not aligned with plot cells (0.5 m). When a part's top lies above a fluid cell's
centre, that cell is solid (`PartSolid::solidAt`), so water stands on the next cell's floor, up to 12.5 cm over the
part, with ground share 0; `kFilmLift` adds to this with drape off. A height gate for film on a placed pad therefore
depends on where the pad falls in the grid. The ground share (#1772) only helps while the cell stays open.
