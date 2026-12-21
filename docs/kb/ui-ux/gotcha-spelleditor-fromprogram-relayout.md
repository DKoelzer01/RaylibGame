---
id: ui-ux.gotcha-spelleditor-fromprogram-relayout
title: SpellEditor_FromProgram re-lays out overlapping nodes: written @x_y cells are lost
kind: gotcha
area: ui-ux
topics: [spells, tests]
sources: ["src/space/spelleditor.cpp:SpellEditor_FromProgram", "src/space/spelleditor.cpp:SpellEditor_Layout", "src/space/spellgraph.cpp:SpellGraph_Parse", "#2917"]
paths: [src/space/spelleditor.cpp, src/space/spellgraph.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
`SpellEditor_FromProgram` parses a program and checks every node pair with `Overlap` (strict on both axes; nodes are
`kEditorNodeW` = 9 cells wide, `HeightOf` tall). If ANY two overlap it resets ALL node positions and calls `SpellEditor_Layout`
(root at (1,4), others at x = 1 + 11*depth, pushed down until clear). Written `@x_y` cells survive only when nodes are at
least 9 cells apart (10 or more is safe). Example: `g1/rt@1_4,to@8_4,bu@15_4/0.0-1,1.0-2` keeps nothing (root spans x 1..10)
and comes out (1,4), (12,4), (23,4). `SpellGraph_Parse` keeps `@x_y` exactly, so a test that asserts exact cell coordinates
uses `SpellGraph_Parse` (as the Undo/Redo unit tests do), not `SpellEditor_FromProgram`. The root token has 8 pins: height 10.
Scenario recipe (#2917): call `SpellEditor_Draft("staff"|"wand", book, slot, programText)` BEFORE the tab selects the slot (it
makes the draft from `SpellEditor_FromProgram`; a dirty draft keeps its graph); program grammar
`g1/rt@1_4,to@14_4,bu@28_4/0.0-1,1.0-2` (node@x_y, wires pin.pin-node.pin after the second `/`); then `SpellTab_TestSelect(item,
book, slot)`, `GameUI_ShowTab("Spells")` and read `SpellTab_TestGraph()`. Setup as `tests/scenarios/ui_spell_editor.cpp`
(RAYLIBGAME_MAGIC=1, MAGIC_ALL=1).
