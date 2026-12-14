#!/bin/bash
# busybox (w64devkit on PATH) is not bash: re-run under Git's bash (#1477)
if [ -z "${BASH_VERSINFO:-}" ]; then for b in "C:/Program Files/Git/bin/bash.exe" "/c/Program Files/Git/bin/bash.exe" "/usr/bin/bash"; do [ -x "$b" ] && exec "$b" "$0" "$@"; done; echo "needs bash" >&2; exit 2; fi
# AI playtester nightly entry point (#3086): runs scenario playtest/tier0-llm in a hidden window under the
# playtester slot. Yields the machine if a user playtest requests it mid-run.
#
# Usage:
#   tools/playtest.sh [--minutes N] [--exe PATH] [--turns N]
#                     [--url URL] [--model MODEL] [--dry-run]
#
#   --minutes N   hold duration in minutes (1-180, default 180)
#   --exe PATH    game executable path
#   --turns N     max LLM turns (default 300)
#   --url URL     LLM endpoint URL
#   --model MODEL model name
#   --dry-run     print what would run, exit 0

set -u

here=$(cd "$(dirname "$0")/.." && pwd)

# --- defaults ---
minutes=180
exe="$here/build/check/bin/game.exe"
turns=300
url="${RAYLIBGAME_PLAYTEST_LLM_URL:-}"
model="${RAYLIBGAME_PLAYTEST_MODEL:-}"
dry=0

# --- out dir ---
media=/z/claude-media
[ -d "$media" ] || media=Z:/claude-media
out="$media/playtest/$(date +%Y-%m-%d)"

# --- parse flags ---
while [ $# -gt 0 ]; do
  case "$1" in
    --dry-run)
      dry=1; shift ;;
    --minutes)
      [ $# -ge 2 ] || { echo "usage: $1 requires an argument" >&2; exit 2; }
      minutes="$2"; shift 2 ;;
    --exe)
      [ $# -ge 2 ] || { echo "usage: $1 requires an argument" >&2; exit 2; }
      exe="$2"; shift 2 ;;
    --turns)
      [ $# -ge 2 ] || { echo "usage: $1 requires an argument" >&2; exit 2; }
      turns="$2"; shift 2 ;;
    --url)
      [ $# -ge 2 ] || { echo "usage: $1 requires an argument" >&2; exit 2; }
      url="$2"; shift 2 ;;
    --model)
      [ $# -ge 2 ] || { echo "usage: $1 requires an argument" >&2; exit 2; }
      model="$2"; shift 2 ;;
    *)
      echo "usage: $0 [--minutes N] [--exe PATH] [--turns N] [--url URL] [--model MODEL] [--dry-run]" >&2
      exit 2 ;;
  esac
done

# validate minutes: 1-180 (#3086)
if ! echo "$minutes" | grep -Eq '^[0-9]+$' || [ "$minutes" -lt 1 ] || [ "$minutes" -gt 180 ]; then
  echo "playtest: minutes must be 1-180 (#3086)" >&2
  exit 2
fi

# --- export environment for the game ---
export SLOT_NAME=playtester
export RAYLIBGAME_BENCH_HIDDEN=1
export RAYLIBGAME_PLAYTEST_OUT="$out"
export RAYLIBGAME_PLAYTEST_TURNS="$turns"
[ -n "$url" ] && export RAYLIBGAME_PLAYTEST_LLM_URL="$url"
[ -n "$model" ] && export RAYLIBGAME_PLAYTEST_MODEL="$model"

# --- dry-run: print and exit ---
if [ "$dry" -eq 1 ]; then
  echo "playtest: dry-run"
  echo "SLOT_NAME=playtester tools/slot.sh request $minutes \"AI playtester nightly (#3086)\""
  echo "\"$exe\" --scenario playtest/tier0-llm --scenario-no-record"
  echo "out=$out turns=$turns url=${url:-(unset)}"
  [ -z "$url" ] && echo "warning: RAYLIBGAME_PLAYTEST_LLM_URL not set (use --url)" >&2
  exit 0
fi

# --- real run: validate prerequisites ---
if [ -z "$url" ]; then
  echo "warning: RAYLIBGAME_PLAYTEST_LLM_URL not set (use --url)" >&2
  exit 2
fi
if [ ! -x "$exe" ]; then
  echo "playtest: no game at $exe (build first)" >&2
  exit 1
fi

mkdir -p "$out"

# --- acquire the playtester slot (blocks until GO) ---
SLOT_NAME=playtester tools/slot.sh request "$minutes" "AI playtester nightly (#3086)" || exit $?

# --- launch the game in background ---
"$exe" --scenario playtest/tier0-llm --scenario-no-record > "$out/run.log" 2>&1 &
gtpid=$!

# --- monitor: yield if a user playtest takes the machine ---
while kill -0 "$gtpid" 2>/dev/null; do
  sleep 30
  if SLOT_NAME=playtester tools/slot.sh status | grep -Eq '^ +[0-9]+\. playtest ' ||
     ! SLOT_NAME=playtester tools/slot.sh holds playtester; then
    echo "playtest: yielding to user playtest" >&2
    kill "$gtpid" 2>/dev/null
    wait "$gtpid" 2>/dev/null
    SLOT_NAME=playtester tools/slot.sh free
    exit 1
  fi
done

# --- normal exit ---
wait "$gtpid"; rc=$?
SLOT_NAME=playtester tools/slot.sh free
echo "playtest: report in $out"
exit $rc
