#!/bin/bash
# (#3902, #2130) The scenarios a night draws: of the names on stdin (one a line), those whose name's CRC (cksum) modulo 14
# equals the day number modulo 14. A name keeps its night when others are added or removed; each name is in one night of 14.
#
#   tools/ci/drawn_share.sh DAY     DAY = days since 1970, $(($(date -u +%s) / 86400))
set -eu
day=${1:?usage: drawn_share.sh DAY}
while IFS= read -r name; do
    [ -n "$name" ] || continue
    read -r crc _ < <(printf '%s' "$name" | cksum)
    if [ $((crc % 14)) -eq $((day % 14)) ]; then echo "$name"; fi
done
