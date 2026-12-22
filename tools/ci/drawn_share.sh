#!/bin/bash
# (#3902, #2130) The scenarios a night draws: of the names on stdin (one a line), those whose name's CRC (cksum) modulo 7
# equals the weekday modulo 7. A name keeps its night when others are added or removed; seven nights cover every name once.
#
#   tools/ci/drawn_share.sh WEEKDAY     WEEKDAY as `date -u +%u` prints it (1..7)
set -eu
day=${1:?usage: drawn_share.sh WEEKDAY}
while IFS= read -r name; do
    [ -n "$name" ] || continue
    read -r crc _ < <(printf '%s' "$name" | cksum)
    if [ $((crc % 7)) -eq $((day % 7)) ]; then echo "$name"; fi
done
