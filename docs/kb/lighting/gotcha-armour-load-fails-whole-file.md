---
id: lighting.gotcha-armour-load-fails-whole-file
title: One bad armour.txt row fails the whole load, it is not skipped
kind: gotcha
area: lighting
topics: [armour, data-files, part-materials]
sources: ["src/space/armour.cpp:Armour_LoadText", "src/space/armour.cpp:Armour_ParseLine", "#434"]
paths: [src/space/armour.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 kbcards-lighting-3c
status: draft
---
Armour_LoadText (src/space/armour.cpp) returns false on the first bad line: a row whose material is missing from part_materials.txt fails the whole load, the table stays empty, and EnsureLoaded re-reads the file on every later access. It is not "row skipped with a warning". TEST(Armour, DefaultFileLoadsFourSets) asserts 5 sets despite its name: leather, bronze, iron, steel, chitin. Armour_Sets lists plate-role rows in file order.
