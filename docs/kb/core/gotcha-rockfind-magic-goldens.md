---
id: core.gotcha-rockfind-magic-goldens
title: Magic-on can shift determinism golden hashes via the gRockFind hook
kind: gotcha
area: core
topics: [determinism, goldens, magic, rng]
sources: ["#3792", src/space/magicdiscovery.cpp:MagicDiscovery_Install, src/engine/terraintool.cpp, src/engine/terraintool.h, tests/scenarios/determinism_state_hash.cpp, tests/scenarios/golden_hashes.txt]
paths: [src/space/magicdiscovery.cpp, src/engine/terraintool.cpp, tests/scenarios/determinism_state_hash.cpp, tests/scenarios/golden_hashes.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-12 2514bd7c kb-core-gotchas-redo
status: draft
---
With RAYLIBGAME_MAGIC on (the default since the user ruling of 2026-12-11, #3792), MagicDiscovery_Install (src/space/magicdiscovery.cpp:112, called at :130) sets the gRockFind hook (declared src/engine/terraintool.h:94, assigned at magicdiscovery.cpp:117) that terraintool.cpp:614 queries when mining stone; on a strong ley line that path consumes one extra GameRng_Int.

Any scenario whose RNG stream reaches stone mining on a ley line can therefore produce different hashes once the flag default flips. tests/scenarios/determinism_state_hash.cpp:32 sets only RAYLIBGAME_FACTORY_LOCKSTEP and RAYLIBGAME_FLUID_LOCKSTEP - no MAGIC env var - so the determinism/state-hash lines in tests/scenarios/golden_hashes.txt:5-7 (cranked edits, cranked factory, flowing water) are the ones at risk.

Do not edit golden_hashes.txt by hand: re-pin with RAYLIBGAME_GOLDEN_UPDATE=1 after checking the diff is only the extra rock-find roll.

Related card: core.test-map-determinism.
