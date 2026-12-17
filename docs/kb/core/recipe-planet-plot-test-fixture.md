---
id: core.recipe-planet-plot-test-fixture
title: Recipe: build a planet + plot test fixture in a unit test
kind: recipe
area: core
topics: [tests, plots]
sources: ["src/engine/world.cpp:Planetoid::Planetoid", "src/engine/plots.h:PlotSet"]
paths: [src/engine/world.cpp, src/engine/plots.h, src/engine/voxel.h]
confidence: code-verified
verified: 2026-12-12 879ace52 kb-core-cards-redo
status: draft
---
Planetoid(std::string name, DVec3 worldPos, Vector3 rotation, float scale, unsigned int seed, float radius)
(src/engine/worldtypes.h:Planetoid, impl src/engine/world.cpp:Planetoid) already builds
field = make_shared<PlanetoidField>(seed, radius) and edits = TerrainDeltas, sets the gravity fields and
rootLevel, and registers in planetoidRegistry. Precedent: src/engine/player.cpp Planetoid("unit",
DVec3{0,0,0}, Vector3{0,40,0}, 1.0f, 42u, 60000.0f).

If the code under test needs a real PlanetField (elevation, waterElevation, material), replace the default
one: auto pf = std::make_shared<PlanetField>(7u, 60000.0f, false); body.field = pf;
(src/space/structures.cpp:1948-1950). PlanetField(unsigned seed, float radius, bool moon) is
src/engine/voxel.h:PlanetField; a bare PlanetField defaults foliageSeed to 0 - set it when the code reads it
(structures.cpp:1949). See also core.recipe-planetfield-in-unit-tests.

Plots: body->plots is null by default. With a planet:
body->plots = std::make_unique<PlotSet>();
Plot* plot = body->plots->plotFor(Vector3Scale(dir, pf->radius + pf->elevation(dir)), 0.0f, true);
PlotSet::plotFor(Vector3 bodyLocal, float reach, bool create) (src/engine/plots.h:PlotSet::plotFor, impl
src/engine/plots.cpp:PlotSet::plotFor) returns the plot containing that point; it creates one when create is
true. Without a planet: PlotSet::createAt(uint32_t id, Vector3 bodyLocal) (src/engine/plots.h:PlotSet::createAt,
precedent src/engine/plots.cpp PlotSet::createAt at plots.cpp:2041).

Unit tests live in #ifdef RAYLIBGAME_UNIT_TESTS blocks inside src/; helpers: tests/unit/unit_helpers.h
(plots.cpp:2021-2023).
