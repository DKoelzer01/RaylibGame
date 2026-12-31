---
id: space.gotcha-windows-rename-no-replace
title: C rename() does not replace an existing file on Windows
kind: gotcha
area: space
topics: [saves, windows, rename]
sources: [src/engine/erosion.cpp, src/engine/rivers.cpp, src/space/netclient.cpp, src/engine/world.cpp, src/space/playerrecord.cpp, "#6244"]
paths: [src/engine/erosion.cpp, src/engine/rivers.cpp, src/space/netclient.cpp, src/engine/world.cpp, src/space/playerrecord.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-27 028d0a58 coordinator-24
status: draft
---
Temp-then-rename save sites using C `rename()` must `remove()` the destination first on Windows, or the rename fails over an existing file: `src/engine/erosion.cpp`, `src/engine/rivers.cpp` and `src/space/netclient.cpp` all do this. Sites using `std::filesystem::rename` (e.g. `src/engine/world.cpp`, `src/space/playerrecord.cpp`) rely on the library's MoveFileEx-with-replace behaviour on Windows, noted in `playerrecord.cpp`. Prefer `std::filesystem::rename` for new save sites; if C `rename()` is unavoidable, remove the destination first.
