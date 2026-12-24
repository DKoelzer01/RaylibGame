#!/usr/bin/env bash
set -u

SCRIPT="$(cd "$(dirname "$0")" && pwd)/fetch_deps.sh"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

fails=0
cases=0

sha() {
  if command -v sha256sum >/dev/null 2>&1; then
    sha256sum "$1" | awk '{print $1}'
  else
    shasum -a 256 "$1" | awk '{print $1}'
  fi
}

# Fixture: tarball whose top folder is opus-1.5.2/ containing a CMakeLists.txt.
mkdir -p "$tmp/src/opus-1.5.2"
printf 'cmake_minimum_required(VERSION 3.10)\n' > "$tmp/src/opus-1.5.2/CMakeLists.txt"
tar -czf "$tmp/opus-1.5.2.tar.gz" -C "$tmp/src" opus-1.5.2
real_hash="$(sha "$tmp/opus-1.5.2.tar.gz")"

# file:// URL for the tarball (cygpath -m on Windows, as test_fetch_weights.sh does).
p="$tmp/opus-1.5.2.tar.gz"
command -v cygpath >/dev/null 2>&1 && p="$(cygpath -m "$p")"
case "$p" in
  [A-Za-z]:*) url="file:///$p" ;;
  *) url="file://$p" ;;
esac

cat > "$tmp/CMakeLists.txt" <<EOF
FetchContent_Declare(opus
    URL $url
    URL_HASH SHA256=$real_hash)
EOF

# Case 1: fetch
cases=$((cases + 1))
if FETCH_DEPS_CMAKE="$tmp/CMakeLists.txt" FETCH_DEPS_NAMES=opus bash "$SCRIPT" "$tmp/deps" > /dev/null 2>&1; then
  if [ -f "$tmp/deps/opus/CMakeLists.txt" ]; then
    echo "ok   fetch"
  else
    echo "FAIL fetch (missing opus/CMakeLists.txt)"
    fails=$((fails + 1))
  fi
else
  echo "FAIL fetch (exit code)"
  fails=$((fails + 1))
fi

# Case 2: cached (source tarball gone, rerun must succeed from cache)
cases=$((cases + 1))
rm -f "$tmp/opus-1.5.2.tar.gz"
if FETCH_DEPS_CMAKE="$tmp/CMakeLists.txt" FETCH_DEPS_NAMES=opus bash "$SCRIPT" "$tmp/deps" > /dev/null 2>&1; then
  if [ -f "$tmp/deps/opus/CMakeLists.txt" ]; then
    echo "ok   cached"
  else
    echo "FAIL cached (missing opus/CMakeLists.txt)"
    fails=$((fails + 1))
  fi
else
  echo "FAIL cached (exit code)"
  fails=$((fails + 1))
fi

# Case 3: wrong-hash (fresh DIR, must fail and leave no opus)
cases=$((cases + 1))
tar -czf "$tmp/opus-1.5.2.tar.gz" -C "$tmp/src" opus-1.5.2
zeros="$(printf '0%.0s' {1..64})"
cat > "$tmp/CMakeLists-bad.txt" <<EOF
FetchContent_Declare(opus
    URL $url
    URL_HASH SHA256=$zeros)
EOF
rm -rf "$tmp/deps-bad"
if FETCH_DEPS_CMAKE="$tmp/CMakeLists-bad.txt" FETCH_DEPS_NAMES=opus bash "$SCRIPT" "$tmp/deps-bad" > /dev/null 2>&1; then
  echo "FAIL wrong-hash (should have failed)"
  fails=$((fails + 1))
elif [ -e "$tmp/deps-bad/opus" ]; then
  echo "FAIL wrong-hash (leftover opus)"
  fails=$((fails + 1))
else
  echo "ok   wrong-hash"
fi

# Case 4: concurrent (4 parallel fetches into fresh DIR must all succeed, no nesting)
cases=$((cases + 1))
rm -rf "$tmp/deps-par"
pids=()
for i in 1 2 3 4; do
  FETCH_DEPS_CMAKE="$tmp/CMakeLists.txt" FETCH_DEPS_NAMES=opus bash "$SCRIPT" "$tmp/deps-par" > /dev/null 2>&1 &
  pids+=($!)
done
all_ok=1
for pid in "${pids[@]}"; do wait "$pid" || all_ok=0; done
if [ "$all_ok" = 1 ] && [ -f "$tmp/deps-par/opus/CMakeLists.txt" ] && [ ! -e "$tmp/deps-par/opus/opus" ] && [ -f "$tmp/deps-par/opus/.ci-tag" ] && [ "$(cat "$tmp/deps-par/opus/.ci-tag")" = "$url $real_hash" ]; then
  echo "ok   concurrent"
else
  echo "FAIL concurrent (exit code, nesting, or .ci-tag)"
  fails=$((fails + 1))
fi

echo "test_fetch_opus: $cases cases, $fails failures"
exit $fails
