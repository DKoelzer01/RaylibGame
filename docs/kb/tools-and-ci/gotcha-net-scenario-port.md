---
id: tools-and-ci.gotcha-net-scenario-port
title: New net scenarios must pick an unused port: grep tests/scenarios for kPort first
kind: gotcha
area: tools-and-ci
topics: [scenarios, netcode, testing]
sources: ["tests/scenarios", "#3701"]
paths: ["tests/scenarios"]
confidence: code-verified
verified: 2026-12-13 8d1bcd14 Tools and CI
status: draft
---
Net scenarios bind a fixed kPort constant in their .cpp (tests/scenarios/net_*.cpp and the magic_*_join scenarios); the runner and local joins connect to that port. A new net scenario must pick a port no other scenario binds: grep every .cpp under tests/scenarios for kPort, not only net_* - non-net scenarios hold net-style ports too, and a collision between two scenarios has existed, so neither a comment nor a "range is taken" note is reliable (net_rider_pose.cpp's comment lags the constants).
