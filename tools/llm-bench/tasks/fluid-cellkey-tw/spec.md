# Write a unit test: fluid cell keys stay apart past the brick keys' range

`src/engine/fluid.cpp` has two key functions (file scope, inline): `Key(int i, int j, int k)` packs brick coordinates
into 11-bit fields (+-1024), and `CellKey(int i, int j, int k)` packs cell coordinates into 21-bit fields. Cells of a
256 m site reach past +-1024, where `Key`'s fields overflow into each other: `Key(0, 0, 1030) == Key(0, 1, -1018)`.
The levelling pass used to key cells with `Key` and merged unrelated cells; it now uses `CellKey`.

**Write the GoogleTest `TEST(Fluid, CellKeysStayApartPastTheBrickKeysRange)`** at the end of `src/engine/fluid.cpp`,
inside a new `#ifdef RAYLIBGAME_UNIT_TESTS` block that includes `<gtest/gtest.h>`. Show the old collision with `Key`
(the two coordinates above give equal keys), that `CellKey` keeps those two apart, and two more pairs past +-1024 that
must differ (e.g. differing only in j, or only in the sign of k at large values). The file is big: grep for
`CellKey` and the end of the file. Don't change any code outside the test.
