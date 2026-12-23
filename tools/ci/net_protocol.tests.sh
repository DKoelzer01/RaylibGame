#!/bin/bash
# (#5619) Tests of the generated network protocol (cmake/net_protocol.cmake, tools/ci/net_protocol.sh) and of static
# check 1's "a NetMsg change needs a new protocol file". Throwaway folders and repos; exit 0 = all held. The cmake cases
# are skipped (one line) where there is no cmake.
set -u
root=$(cd "$(dirname "$0")/../.." && pwd)
fails=0
ok()  { echo "ok   $1"; }
bad() { echo "FAIL $1: $2"; fails=$((fails + 1)); }
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

# repo NAME FILE...: a copy of the two scripts with these protocol files; sets $repo
repo() {
    repo=$tmp/$1; shift
    mkdir -p "$repo/tools/ci" "$repo/cmake" "$repo/src/engine/protocol"
    cp "$root/tools/ci/net_protocol.sh" "$root/tools/ci/static_checks.sh" "$repo/tools/ci/"
    cp "$root/cmake/net_protocol.cmake" "$repo/cmake/"
    local f
    for f in "$@"; do echo "text of $f" > "$repo/src/engine/protocol/$f"; done
}
sh_value() { "$BASH" "$repo/tools/ci/net_protocol.sh" 2>&1; }
cm_value() { cmake -DDIR="$repo/src/engine/protocol" -DOUT="$repo/gen.h" -P "$repo/cmake/net_protocol.cmake" 2>&1 | sed -n 's/^net protocol: //p'; }

repo a 1-base.txt 20-two.txt 3-three.txt; a=$(sh_value)
repo order 3-three.txt 1-base.txt 20-two.txt; o=$(sh_value)
[ "$a" = "$o" ] && ok "creation order does not change the value" || bad "creation order" "$a / $o"
repo crlf 1-base.txt 20-two.txt 3-three.txt
printf 'other text\r\nwith CRLF\r\n' > "$repo/src/engine/protocol/1-base.txt"; c=$(sh_value)
[ "$a" = "$c" ] && ok "CRLF and file text do not change the value" || bad "CRLF" "$a / $c"
repo loc 1-a-c.txt 1-ab.txt # C sorts a-c first; en_US skips the hyphen and sorts ab first
lc=$(LC_ALL=C "$BASH" "$repo/tools/ci/net_protocol.sh" 2>/dev/null)
l=$(LC_ALL=en_US.UTF-8 "$BASH" "$repo/tools/ci/net_protocol.sh" 2>/dev/null)
[ "$lc" = "$l" ] && ok "locale does not change the value" || bad "locale" "$lc / $l"
repo b 1-base.txt 20-two.txt 4-four.txt; b=$(sh_value)
[ "${a%% *}" = "${b%% *}" ] && [ "$a" != "$b" ] && ok "equal count, different names: different values" || bad "equal count" "$a / $b"
repo n Bad_Name.txt
sh_value > /dev/null && bad "bad file name" "accepted" || ok "a bad file name is refused"

if command -v cmake > /dev/null 2>&1; then
    for r in a b crlf; do
        repo=$tmp/$r
        s=$(sh_value); m=$(cm_value)
        [ "$s" = "$m" ] && ok "cmake and shell agree ($r: $m)" || bad "cmake and shell ($r)" "$s / $m"
    done
    repo=$tmp/loc; l=$(LC_ALL=en_US.UTF-8 cmake -DDIR="$repo/src/engine/protocol" -P "$repo/cmake/net_protocol.cmake" 2>/dev/null | sed -n 's/^net protocol: //p')
    [ "$lc" = "$l" ] && ok "cmake: locale does not change the value" || bad "cmake locale" "$lc / $l"
    n=${a%% *}; h=${a#*\(}; h=${h%\)}
    want=$(printf 'constexpr uint32_t kNetProtocol = 0x%x' $(((n << 20) | 16#$h)))
    repo=$tmp/a; cm_value > /dev/null
    grep -qiF "${want}u;" "$repo/gen.h" && ok "the header holds (count << 20) | hash" || bad "header value" "$want not in gen.h"
    repo=$tmp/n
    cmake -DDIR="$repo/src/engine/protocol" -P "$repo/cmake/net_protocol.cmake" > /dev/null 2>&1 && bad "cmake bad name" "accepted" || ok "cmake refuses a bad file name"
else
    echo "ok   cmake cases skipped: no cmake here"
fi

# Static check 1: a NetMsg change against the base needs an added protocol file (a revert removes one instead).
header() { # NetMsg enumerators...
    { echo 'enum class NetMsg : uint8_t {'; printf '    %s,\n' "$@"; echo '    Count'; echo '};'; } > "$repo/src/engine/netproto.h"
}
commit() { git -C "$repo" add -A && git -C "$repo" commit -qm "$1"; }
guard() { # the check's ::error lines about NetMsg against HEAD~1
    (cd "$repo" && env BASH="$BASH" STATIC_SKIP_SELFTESTS=1 RESERVATION_CLASH=0 GITHUB_STEP_SUMMARY=/dev/null \
        "$BASH" tools/ci/static_checks.sh HEAD~1 2>&1 | grep '^::error.*NetMsg ids changed')
}
start() { # NAME: a repo with two messages and one protocol file, committed
    repo "$1" 1-base.txt
    header "Hello = 1" Welcome
    git -C "$repo" init -q
    git -C "$repo" config user.email ci@example.invalid
    git -C "$repo" config user.name "net protocol test"
    commit base
}
start g1; header "Hello = 1" Welcome Reject; commit msg
[ -n "$(guard)" ] && ok "a NetMsg change without a new file is an error" || bad "guard: no file" "no error"
start g2; header "Hello = 1" Welcome Reject; echo edited >> "$repo/src/engine/protocol/1-base.txt"; commit msg
[ -n "$(guard)" ] && ok "editing an old file is not enough" || bad "guard: edited file" "no error"
start g3; header "Hello = 1" Welcome Reject; echo new > "$repo/src/engine/protocol/2-reject.txt"; commit msg
[ -z "$(guard)" ] && ok "a NetMsg change with a new file passes" || bad "guard: new file" "$(guard)"
git -C "$repo" rm -q src/engine/protocol/2-reject.txt; header "Hello = 1" Welcome; commit revert
[ -z "$(guard)" ] && ok "a revert that removes the message and its file passes" || bad "guard: revert" "$(guard)"
exit $((fails > 0))
