---
id: ui-ux.deadend-slim-phonon-not-in-repo
title: "A smaller phonon.dll cannot be had from this repo: it only downloads Valve's prebuilt release"
kind: deadend
area: ui-ux
topics: [audio, build]
sources: [tools/fetch_steamaudio.sh, CMakeLists.txt, "#1319"]
paths: [tools/fetch_steamaudio.sh, CMakeLists.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 f2a87f10 coordinator-22
status: draft
---
Do not look for a repo-side switch that shrinks `phonon.dll` (53 MB). Checked 2026-12-22:

- The only source of `phonon.dll` and `libphonon.so` is `tools/fetch_steamaudio.sh`, which downloads Valve's prebuilt
  4.8.1 zip (URL and SHA-256 pinned there).
- `CMakeLists.txt` only copies the DLL next to the game exe (Windows, if present at configure time). It has no source
  build, FetchContent or variant option for Steam Audio.

The DLL statically links Embree and IPP (#1319, open). A slimmer one means building steam-audio from source outside this
repo, hosting the result and re-pinning the script's URL and SHA-256, as #1319 plans.
