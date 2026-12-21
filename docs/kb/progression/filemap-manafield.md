---
id: progression.filemap-manafield
title: "ManaField: types, queries and tuning constants"
kind: filemap
area: progression
topics: [mana, manafield, worldgen]
sources: [src/space/manafield.h, src/space/manafield.cpp, "#1248"]
paths: [src/space/manafield.h, src/space/manafield.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-progression-cards-3893zzi
status: draft
---

src/space/manafield.h declares the mana field (#1248): per-base ley lines and their crossing nodes, pure and seeded from the world seed and the planet radius (header comment). ManaBase: kManaEarth, kManaWater, kManaFire, kManaAir, then kManaBases (the enumerator after kManaAir).

ManaFieldParams: seed (the planet's terrain seed), radius (sea level, default 47000.0f m), volcanoes and karst (world generation switches), meanTempC (annual mean surface temperature, std::function<float(Vector3 dir)>; optional: without it no Fire line makes an Aether node). ManaNode: dir (unit, body-local), a and b (the crossing lines' base kinds), kind (a mana.txt index: the compound of a and b, or Aether; -1 if the table lacks it), strength (0..1, the weaker line's strength there), id (stable for the seed). ManaEnv: elevation, depth, tempC, night, wind, storm, biome, water - the query-time inputs the game fills from the planet and the weather.

class ManaField queries: strength(int base, Vector3 dir) gives the seed-pure regional strength 0..1; lineFlow(int base, Vector3 dir) gives strength x the line profile (1 on a full-strength line); nodesNear(Vector3 dir, float range, std::vector<ManaNode>& out) gives the nodes within range metres along the surface, tiles built per 4 km tile on first use and cached; density(Vector3 dir, const ManaEnv& env) gives a ManaSample: flow per kind (mana.txt index, 0..2). Class constants: kLineWidth 30.0f m (a line's core half-width; the header marks it "(guess)"), kTileSize 4000.0f m (node tiles), kNodeMinStrength 0.3f, kNodeReach 60.0f m (a node's glow in the density; also marked "(guess)").
