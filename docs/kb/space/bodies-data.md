---
id: space.bodies-data
title: "bodies.txt and world files: how the system is defined"
kind: subsystem
area: space
topics: [bodies, data, worldprofile, planet, moon, ring, star]
sources: [src/engine/bodies.h:BodyDef, src/engine/bodies.cpp:ParseBodyDef, src/engine/bodies.cpp:LoadSystemDef, src/engine/bodies.cpp:AutoSurfaceGravity, src/engine/worldprofile.h:WorldProfile, resources/data/bodies.txt, resources/data/worlds/terra.txt, resources/data/worlds/luna.txt, "#1274", "#1298"]
paths: [src/engine/bodies.cpp, src/engine/bodies.h, src/engine/worldprofile.cpp, src/engine/worldprofile.h, resources/data/bodies.txt, resources/data/worlds/terra.txt, resources/data/worlds/luna.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-factcheck
status: reviewed
---
**The file.** `resources/data/bodies.txt`, one body per line: `<kind> <name> key=value...`. Kinds:
`enum class BodyKind { Asteroid, Planet, Moon, Ring, Star }`. Keys read by `ParseBodyDef(line, out, error)`:
`radius`, `position=x,y,z`, `orbit=parent,altitude,phase`, `spin` (deg/s), `day` (s; spin = 360 / day),
`gravity=auto|value`, `seed`, `ores=id:weight,...` (weights 1-100, sum 100); used by rings (accepted on any kind): `count`, `size=min,max`, `extent`, `flatten`,
`thickness`, `maxspin`; star only (an error elsewhere): `luminosity`, `distance`, `year`. An unknown key is an error. `position` and `orbit` together are an error
(except on a ring).

**Loading.** `LoadSystemDef(path, out)` rejects duplicate names and an `orbit` parent that is not defined on an
earlier line or is a ring. On any error it returns false and leaves `out` unchanged; `ReloadSystemDef` (world.cpp) then keeps
the system already loaded, or with none loaded falls back to `LegacySystemDef`. A star passes the parent check, but
`generateWorld` finds no body for it. `FormatBodyDef` writes a line back.

`ParseBodyDef` is the only function every body line passes: `LoadSystemDef` calls it, and the save load calls it directly
(world.cpp, the `bodies` block), as does a join (joininfo.cpp, main.cpp), skipping `LoadSystemDef`. Per-body side data
(`gOreProfiles` for `ores=`) is registered there. The item-id check is skipped while `itemDB` is empty.

**World files.** A planet or moon line without `radius=` / `gravity=` takes them from
`WorldProfile_For(name, kind)`: `resources/data/worlds/<name>.txt` over the kind's default. A radius is required from
one of the two. Keys: radius, gravity, terrain (earthlike | airless), newworld, erosion, foliage, palette, air, sky,
biomes, resources, hazards, creatures, about, aerial. Unknown keys are logged and skipped. Asteroids and rings have no
profile.

**Gravity `auto`** (`AutoSurfaceGravity`): planet or moon 9.81 x radius / 100 km; asteroid min(9.81, 3 + 0.03 x
radius) m/s^2.

**The current system:**
- `planet terra`: at 0,0,0, day 3,600 s; 60 km radius, 5.9 m/s^2, air to 35 km.
- `moon luna`: orbit 500,000 m above Terra, phase 30 degrees, day 86,400 s; 10 km, 0.98 m/s^2, airless, no creatures.
- `ring rock`: 60,000 rocks 50,000 m above Terra, size 0.1-1 x radius 25 m, extent 3,000 m, thickness 60 m.
- asteroids `goliath` (330 m), `bastion` (420 m), `pebble` (220 m) on orbits near the ring.
- `star sol`: radius 1,000,000 m, distance 200,000,000 m, year 345,600 s (96 game days of 3600 s, four 24-day
  seasons, #3328; size and distance are GUESS).
- the Belt: `ring belt` (300 rocks, 4,000,000 m above Terra) and asteroids `cinder`, `hollow`, `anvil`, `quarry`, `reach`,
  `haven` with `ores=` profiles.

The old asteroid start system is `resources/data/bodies_asteroids.txt` (`space.switch-bodies-file`).

Why two files: bodies.txt says where a body is; the world file says what it is. The resolved values are saved and
sent to joining players, so a save keeps its size.

Do not: reorder lines (`space.invariant-bodies-file-order`); reuse a name; put the air numbers only in the world file
(rocket.cpp has its own, `space.rocket-flight`).
