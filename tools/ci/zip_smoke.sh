#!/bin/bash
# (#5746) Starts the Windows game.exe from a folder laid out like the playtest zip (tools/playtest_zip.py): game.exe,
# phonon.dll, resources/. A dedicated server with a new sandbox world, "stop" on stdin, the final save, a clean exit.
#
#   tools/ci/zip_smoke.sh build/ci/bin/game.exe      (from the repo root; Windows: Git bash with curl, 7z)
#
# If Mesa or Steam Audio cannot be downloaded, it warns, prints "zip_smoke: SKIPPED (download)" and exits 0.
#
# The hosted runner has no OpenGL 4.3, so Mesa's software opengl32.dll goes next to this copy of the exe. It is not
# part of the zip. The download is pinned by version and SHA-256 (the release asset's own digest); only the two DLLs
# are extracted, and nothing from it runs except as DLLs the game loads.
# Without a GL context the game shows a message box and waits for a click: the timeout below ends that.
set -euo pipefail

MESA_VERSION=26.3.2
MESA_URL="https://github.com/pal1000/mesa-dist-win/releases/download/${MESA_VERSION}/mesa3d-${MESA_VERSION}-release-msvc.7z"
MESA_SHA256=c84f03ab5732298821e9d72c9d459f5301a1f1a98ce9a195f0e5fabfc8056d08

exe="${1:?usage: tools/ci/zip_smoke.sh <game.exe>}"
work="$(mktemp -d)"
game="$work/game"
mkdir -p "$game" "$work/dl" "$work/mesa"

skip_download() {
    echo "::warning::zip_smoke: the $1 download failed; the game was not started"
    echo "=== zip_smoke: SKIPPED (download)"
    exit 0
}

cp "$exe" "$game/game.exe"
rc=0
"$BASH" tools/fetch_steamaudio.sh "$work/steamaudio" || rc=$?
if [ "$rc" -eq 75 ]; then skip_download "Steam Audio"; elif [ "$rc" -ne 0 ]; then exit "$rc"; fi
cp "$work/steamaudio/lib/windows-x64/phonon.dll" "$game/"
# The committed bytes, as the zip made on Linux has them (no CRLF conversion).
git -c core.autocrlf=false -c core.eol=lf archive HEAD resources | tar -x -C "$game"

curl -fsSL --retry 3 -o "$work/dl/mesa.7z" "$MESA_URL" || skip_download Mesa
echo "$MESA_SHA256  $work/dl/mesa.7z" | sha256sum -c -
7z e -y -bd -o"$(cygpath -w "$work/mesa")" "$(cygpath -w "$work/dl/mesa.7z")" x64/opengl32.dll x64/libgallium_wgl.dll > /dev/null
cp "$work/mesa/opengl32.dll" "$work/mesa/libgallium_wgl.dll" "$game/"
export GALLIUM_DRIVER=llvmpipe

cat > "$game/server.cfg" <<EOF
# zip_smoke.sh
save = world/world.sav
port = 27971
autosave_minutes = 0
seed = 42
log = logs/server.log
EOF

out="$work/out.txt"
rc=0
cd "$game"
# "stop" goes in 5 s after the ready line, so the world has run; the loop also ends when the game has already exited.
( until grep -q "server: ready" "$out" 2>/dev/null || [ -f "$work/exited" ]; do sleep 1; done
  sleep 5; echo stop ) \
    | { r=0; timeout 480 ./game.exe --server server.cfg --sandbox > "$out" 2>&1 || r=$?; touch "$work/exited"; exit "$r"; } \
    || rc=$?

cat "$out"
ok=1
need() { if grep -q "$1" "$out"; then echo "  ok: $2"; else echo "  MISSING: $2"; ok=0; fi; }
need "server: ready" "ready line"
need "host: saved on shutdown to .* done" "final save on stop"
need "server: stopped" "clean stop"
if [ -f world/world.sav ]; then echo "  ok: save on disk"; else echo "  MISSING: save on disk"; ok=0; fi
if [ "$rc" -eq 0 ]; then echo "  ok: exit code 0"; else echo "  MISSING: exit code 0 (got $rc; 124 = timed out)"; ok=0; fi
if [ "$ok" -ne 1 ]; then
    echo "--- log.txt (last 60 lines)"
    tail -n 60 log.txt 2>/dev/null || echo "no log.txt"
    echo "=== zip_smoke: FAIL"
    exit 1
fi
echo "=== zip_smoke: PASS"
