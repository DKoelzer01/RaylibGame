#!/bin/bash
# (#2457) Tests for tools/ci/engine_boundary.sh: a planted include must fail, a clean tree and an engine-only include must pass.
#   bash tools/ci/test_engine_boundary.sh      exit 0 = every case behaved
root=$(cd "$(dirname "$0")/../.." && pwd)
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
fail=0
mk() { rm -rf "$tmp/t"; mkdir -p "$tmp/t/src/engine/sub" "$tmp/t/src/space" "$tmp/t/src/editor"; echo "// engine" > "$tmp/t/src/engine/world.h"
       echo "// game" > "$tmp/t/src/space/gameui.h"; echo "// editor" > "$tmp/t/src/editor/panel.h"; }
expect() { # name, wanted exit code
    bash "$root/tools/ci/engine_boundary.sh" "$tmp/t" > "$tmp/out.txt" 2>&1; local rc=$?
    if [ $rc -eq $2 ]; then echo "ok   $1"; else echo "FAIL $1: exit $rc, wanted $2"; sed 's/^/     /' "$tmp/out.txt"; fail=1; fi
}
mk; printf '#include "world.h"\n#include <vector>\n' > "$tmp/t/src/engine/a.cpp"
expect "a clean engine tree -> pass" 0
mk; printf '#include "../space/gameui.h"\n' > "$tmp/t/src/engine/a.cpp"
expect "planted include of ../space/ -> fail" 1
mk; printf '#include "gameui.h"\n' > "$tmp/t/src/engine/a.cpp"
expect "planted bare include of a game-only header -> fail" 1
mk; printf '#include "panel.h"\n' > "$tmp/t/src/engine/sub/b.h"
expect "bare include of an editor-only header in a subfolder -> fail" 1
mk; printf '#include "src/space/gameui.h"\n' > "$tmp/t/src/engine/a.cpp"
expect "include by src/space/ path -> fail" 1
mk; echo "// both" > "$tmp/t/src/space/world.h"; printf '#include "world.h"\n' > "$tmp/t/src/engine/a.cpp"
expect "a header name present in engine and game is the engine's -> pass" 0
mk; printf '  # include "../editor/panel.h"\r\n' > "$tmp/t/src/engine/a.cpp"
expect "spaces and CRLF around the include are seen -> fail" 1
# the real tree today
bash "$root/tools/ci/engine_boundary.sh" "$root" > "$tmp/real.txt" 2>&1 && echo "ok   this checkout's src/engine is clean" || { echo "FAIL this checkout's src/engine has violations"; cat "$tmp/real.txt"; fail=1; }
exit $fail
