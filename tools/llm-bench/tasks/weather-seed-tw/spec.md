# Write a unit test: the weather fields follow the world seed

`src/space/weather.cpp` builds its noise fields in `Init(unsigned int seed)` (anonymous namespace; the fields are in the
file-scope `Fields fields`, e.g. `fields.cloud`, a `SimplexNoise`). `Init` rebuilds them when called with a different
seed than last time, and keeps them for the same seed. Before this was fixed, a second world loaded in the same session
kept the first world's weather.

**Write the GoogleTest `TEST(Weather, FieldsFollowTheWorldSeed)`** at the end of `src/space/weather.cpp`, inside a new
`#ifdef RAYLIBGAME_UNIT_TESTS` block that includes `<gtest/gtest.h>` (the same file can see the anonymous namespace).
It must check: the cloud field's value at one fixed point (e.g. `fields.cloud.fractal(4, x, y, z)`) differs between
seed 1 and seed 2, and is the same again for seed 1 after seed 2. Don't change any code outside the test.
