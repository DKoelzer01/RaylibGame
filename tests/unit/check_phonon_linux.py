#!/usr/bin/env python3
import os, subprocess, sys
src = open(sys.argv[1]).read()
need = [
    'set(STEAMAUDIO_SO "${CMAKE_SOURCE_DIR}/deps/steamaudio/lib/linux-x64/libphonon.so")',
    'function(add_phonon_linux target)',
    'if(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND EXISTS "${STEAMAUDIO_SO}")',
    '"-Wl,-rpath,\\$ORIGIN"',
    'copy_if_different "${STEAMAUDIO_SO}" "${GAME_OUTPUT_DIR}/libphonon.so"',
    'add_phonon_linux(${target})',
    'add_phonon_linux(game_tests)',
    'add_phonon_linux(game_tests_san)',
]
missing = [n for n in need if n not in src]
if missing:
    sys.exit("missing in CMakeLists.txt: " + "; ".join(missing))
if len(sys.argv) > 2:  # optional: verify a built binary and its neighbour
    exe = sys.argv[2]
    out = subprocess.run(["readelf", "-d", exe], capture_output=True, text=True).stdout
    if "$ORIGIN" not in out:
        sys.exit("no $ORIGIN RUNPATH in " + exe)
    if not os.path.isfile(os.path.join(os.path.dirname(os.path.abspath(exe)), "libphonon.so")):
        sys.exit("libphonon.so not next to " + exe)
print("phonon linux copy check ok")
