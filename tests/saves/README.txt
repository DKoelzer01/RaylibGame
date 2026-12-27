Golden saves (#1693): one directory per save version, tests/saves/v<N>/, each a copy of a save made by that version (world.sav,
world.sav.players/, world.sav.regions/) with facts.txt (what the world holds). The scenario saves/golden-load loads each through the
migration chain and checks the facts. Make a new one with saves/golden-write (see tests/scenarios/saves_golden.cpp).
No v13 yet: produced on the sandbox and committed.
s0/: S0 water sidecars written by older code, loaded by S0Sites unit tests. v6-room-under-lake.s0: staging at be11a9ec2. v6-world-no-cellar-water.s0:
staging at be11a9ec2, from the steps of S0World.ASaveWithoutCellarWaterIsStagingsByteForByte, serial 1.
