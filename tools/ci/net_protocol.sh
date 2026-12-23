#!/bin/bash
# (#5619) Prints the network protocol of the work tree, or of a git ref: "158 (1a2b3)", the same value
# cmake/net_protocol.cmake builds into the game (see there), without cmake. A ref from before #5619 prints its
# hand-written number. Exit 1 on a badly named protocol file or none.
#
#   tools/ci/net_protocol.sh [REF]
set -uo pipefail
export LC_ALL=C
cd "$(dirname "$0")/../.." || exit 1
ref="${1:-}"
dir=src/engine/protocol
script=cmake/net_protocol.cmake
shopt -s nullglob dotglob

if [ -n "$ref" ]; then
    names=$(git ls-tree --name-only "$ref:$dir" 2>/dev/null | grep '\.txt$')
    if [ -z "$names" ]; then
        old=$(git show "$ref:src/engine/netproto.h" 2>/dev/null | tr -d '\r' | grep -oE 'kNetProtocol = [0-9]+' | head -1 | grep -oE '[0-9]+$')
        [ -n "$old" ] || { echo "net_protocol: no protocol in $ref" >&2; exit 1; }
        echo "$old"; exit 0
    fi
    base=$(git show "$ref:$script" | tr -d '\r' | sed -nE 's/^set\(NET_PROTOCOL_BASE ([0-9]+)\).*/\1/p')
else
    names=$(for f in "$dir"/*.txt; do printf '%s\n' "${f##*/}"; done)
    base=$(tr -d '\r' < "$script" | sed -nE 's/^set\(NET_PROTOCOL_BASE ([0-9]+)\).*/\1/p')
fi
[ -n "$base" ] || { echo "net_protocol: NET_PROTOCOL_BASE not found in $script" >&2; exit 1; }
[ -n "$names" ] || { echo "net_protocol: no protocol files in $dir" >&2; exit 1; }
names=$(printf '%s\n' "$names" | sort)
bad=$(printf '%s\n' "$names" | grep -vE '^[0-9]+-[a-z0-9]+(-[a-z0-9]+)*\.txt$')
[ -z "$bad" ] || { echo "net_protocol: not named <issue>-<slug>.txt (digits, then a-z, 0-9 and '-'): $(echo $bad)" >&2; exit 1; }
count=$((base + $(printf '%s\n' "$names" | wc -l)))
hash=$(printf '%s' "$names" | sha256sum | cut -c1-5) # $(...) dropped the last newline: the names joined with "\n"
echo "$count ($hash)"
