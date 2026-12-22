---
id: core.gotcha-shared-test-scene
title: UnitTest::FieldOnlyScene() is one shared object, so bodies a test leaves in it reach later tests
kind: gotcha
area: core
topics: [tests, unit-tests]
sources: ["tests/unit/unit_helpers.cpp:FieldOnlyScene", "src/space/waterworks.cpp", "#3564", "#4138", "kb proposal 1869"]
paths: [tests/unit/unit_helpers.cpp, src/space/waterworks.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 222c0466 kb-batch-6
status: draft
---
`UnitTest::FieldOnlyScene()` returns the same process-wide storage to every test (zeroed bytes read as a `Scene`; no constructor runs). A test that pushes bodies into `world.objects` and does not take them out leaves them for every later test that walks the list.

Symptom: a test that counts work over `world.objects` passes alone and fails in the full suite.

Do: move the list aside at the start and put it back at the end (`auto saved = std::move(world.objects);` ... `world.objects = std::move(saved);`, as the tests in src/space/waterworks.cpp do), or assert a difference instead of an absolute count.
