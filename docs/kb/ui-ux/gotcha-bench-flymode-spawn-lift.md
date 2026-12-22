---
id: ui-ux.gotcha-bench-flymode-spawn-lift
title: "Every scenario runs --bench: flyMode pins the player ~38.4 m over the spawn"
kind: gotcha
area: ui-ux
topics: [scenarios, camera, player, testing]
sources: [src/space/scenario.cpp:Scenario_PrepareArgs, src/space/main.cpp:main, src/engine/player.cpp:Player::update, src/engine/player.h, src/space/commandline.cpp:LocateCommand, "#3133"]
paths: [src/space/scenario.cpp, src/space/main.cpp, src/engine/player.cpp, src/space/commandline.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-17 d1cae81e lw23-kb-card-1708
status: draft
---
Every scenario run injects `--bench 0.1` (scenario.cpp:Scenario_PrepareArgs), so main.cpp's bench startup block always runs: on a planet field it places the camera at feet + up * benchViewHeight (default 40 m) and sets player.flyMode = benchWalkSeconds <= 0.0 && !benchWalkMode - scenarios pass neither --test-walk nor --bench-walk, so flyMode is true. Player::update's fly branch then pins position = renderOrigin + camera.position - up * eyeHeight (eyeHeight 1.6 m, player.h) and returns before the gravity path: the player floats ~38.4 m (40 m - 1.6 m) above the spawn, grounded false, never falling; flyMode toggles by input in Player::update and is also set directly elsewhere (/locate, combat bench, host server). The one-time lift happens on the first Player::update after the loading hold releases (the built flag in main.cpp). Do: a scenario measuring the player against the ground waits out the lift - the 3 s stillness pattern (tests/scenarios/playtest_act_gather.cpp).
