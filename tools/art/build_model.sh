#!/usr/bin/env bash
# Run a model build script (Z:\art-sources\<pack>\<name>_build.py) in headless Blender: it writes
# assets/models/<pack>/<name>.glb and preview renders. Waits out another session's quiet window first (a Blender run
# is minutes of CPU, which spoils their timing; docs/notes/incidents.md 2026-11-29) and runs at low priority.
# Usage: tools/art/build_model.sh <script.py> [preview dir, default build/art]
set -euo pipefail
script=${1:?usage: tools/art/build_model.sh <script.py> [preview dir]}
repo=$(cd "$(dirname "$0")/../.." && pwd -W 2>/dev/null || pwd)
preview=${2:-$repo/build/art}
blender=${BLENDER:-"/c/Program Files/Blender Foundation/Blender 5.3/blender.exe"}
mkdir -p "$preview" "$repo/build/logs"
"$repo/tools/slot.sh" wait-quiet
log="$repo/build/logs/blender-$(basename "$script" .py).log"
nice -n 10 timeout 900 "$blender" --background --factory-startup --python "$script" -- "$repo" "$preview" > "$log" 2>&1 \
  || { echo "blender failed; log: $log" >&2; grep -E 'Error|Traceback' -A4 "$log" | head -20 >&2; exit 1; }
grep -E '^[A-Z]+ triangles=|^ROUNDTRIP' "$log" || true
echo "log: $log"
