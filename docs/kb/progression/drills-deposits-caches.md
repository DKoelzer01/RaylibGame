---
id: progression.drills-deposits-caches
title: Drills on finite deposits, and ruin cache power locks
kind: subsystem
area: progression
topics: [factory, drills, deposits, caches, terrain]
sources: [src/engine/deposits.h, resources/data/deposits.txt, src/engine/factory.cpp:GrantDeposits, src/engine/caches.h, resources/data/cache_openers.txt, src/engine/factory.h:InstallCachePower, "#2071", "#2072", "decisions.md 2026-11-28"]
paths: [src/engine/deposits.cpp, src/engine/factory.cpp, src/engine/caches.cpp, resources/data/deposits.txt, resources/data/cache_openers.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 591525d98 kb-factcheck-3893
status: reviewed
---
**Drills** (#2071 (ore drill)). A borehole rig (`borehole_rig`, rotation, 32 m reach), an LV borehole rig (64 m) or a
miner (128 m) set over an ore deposit drills it (`deposits.txt`: `drill <part> <reach m> <spacing m>`; the rate is the
drill's `machine_recipes.txt` rows). `Factory::Sync` resolves each drill's deposit on the main thread (`Deposits_Drill`,
`PlanetField::depositBelow`); the generator says where deposits are (terrain's side: `oreveins.h`, `ore_families.txt`),
`deposits.txt` says how big: a deposit is one 96 m vein cell with a pool of ore units by depth band (shallow 25-250 m,
middle 250-500 m, deep 500 m+) and size class, and a grade (ore out per unit; `rare 0.25 <ores>` deposits hold a quarter of the pool).
- The factory keeps what is left of every touched deposit (`depositLeft`, saved as `d` lines, part of `Factory::StateHash`).
- `GrantDeposits()` runs serially before the plots, drills sorted by body, plot, part, because several plots can share
  one deposit.
- Status `NoDeposit`, `Depleted` (hard stop, by ruling), `TooClose` (drill heads need 8 m spacing).
- Tests: `Factory.DrillsShareAFiniteDepositPayItsGradeAndStopDepleted`,
  `Factory.TheLvBoreholeRigDrillsOneOreEveryTwoSeconds`; scenarios `factory/drill-deposit`, `factory/borehole-rig`.

**Ruin cache locks** (#2072 (ruin caches)). A sealed cache whose opener is `power` (`cache_openers.txt`:
`opener <n> <id> power <EU> <cap EU/t> <min V>`) is sent to the factory as a machine; the lock charges from a real power
net (cables, or a battery bank touching the cache) at up to its cap, at its voltage or more (`Factory::CacheCharged`, `CacheSpend`, `InstallCachePower`). The reward
roll (`src/engine/caches.h`) is pure and deterministic (seed, cache, kind, band, team progress). Progression owns the
pool, alternate recipes and the research boost; UI/UX owns the open flow (`src/space/ruincache.*`).
- Tests: `Factory.ACachesLockChargesAtItsCapAndVoltage`, `Factory.AJoinedClientReadsACachesChargeFromTheHostsView`;
  scenarios `factory/cache-power`, `factory/alt-recipe`.

**Do not** let a drill take ore inside the parallel plot tick, or use a random generator for cache rolls.
