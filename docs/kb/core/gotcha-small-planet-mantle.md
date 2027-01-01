---
id: core.gotcha-small-planet-mantle
title: A small test planet cuts off deep ore bands, the mantle is at 0.985 x radius
kind: gotcha
area: core
topics: [tests, ore, terrain]
sources: [src/engine/voxel.cpp:PlanetField::PlanetField, src/engine/rockfield.cpp:DepositHostFollowsProvince, resources/data/ore_families.txt]
paths: [src/engine/voxel.cpp, src/engine/rockfield.cpp, resources/data/ore_families.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 kb-batch-9
status: draft
---
`mantleRadius` is `radius * 0.985`: on a unit-test `PlanetField(42u, 32000.0f, false)` the mantle is 480 m below the
reference radius, so `480 + elevation` m below the original surface (the depth ore bands use). A band that starts at
500 m (`chromite_podiform`) has no room there unless the ground stands over about 20 m high, and a sweep over it can
pass vacuously or fail for the wrong reason. Sweep depths up to about 400 m, as `RockField.DepositHostFollowsProvince`
does, assert a minimum number of hits, or use a larger planet. `depositOf` itself does not reject a cell below the
mantle (only gem geodes are dropped), so a returned deposit does not show that its ore is in diggable rock.
