#!/usr/bin/env bash
set -u

SCRIPT="$(cd "$(dirname "$0")" && pwd)/fetch_deps.sh"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

fails=0
cases=0

sha256_of() {
  if command -v sha256sum >/dev/null 2>&1; then
    sha256sum "$1" | awk '{print $1}'
  else
    shasum -a 256 "$1" | awk '{print $1}'
  fi
}

# Local source repo: two commits, version.txt first then second.
repo="$tmp/repo"
mkdir -p "$repo"
git -C "$repo" init -q
git -C "$repo" config user.email ci@example.invalid
git -C "$repo" config user.name CI
git -C "$repo" config commit.gpgsign false
printf 'first\n' > "$repo/version.txt"
git -C "$repo" add version.txt
git -C "$repo" commit -qm first
sha1="$(git -C "$repo" rev-parse HEAD)"
printf 'second\n' > "$repo/version.txt"
git -C "$repo" add version.txt
git -C "$repo" commit -qm second
sha2="$(git -C "$repo" rev-parse HEAD)"

# Local opus tarball so the opus stage of fetch_deps succeeds offline.
mkdir -p "$tmp/src/opus-1.5.2"
printf 'cmake_minimum_required(VERSION 3.10)\n' > "$tmp/src/opus-1.5.2/CMakeLists.txt"
tar -czf "$tmp/opus-1.5.2.tar.gz" -C "$tmp/src" opus-1.5.2
opus_hash="$(sha256_of "$tmp/opus-1.5.2.tar.gz")"
p="$tmp/opus-1.5.2.tar.gz"
command -v cygpath >/dev/null 2>&1 && p="$(cygpath -m "$p")"
case "$p" in
  [A-Za-z]:*) opus_url="file:///$p" ;;
  *) opus_url="file://$p" ;;
esac

write_fixture() {
  cat > "$1" <<EOF
FetchContent_Declare(demo
    GIT_REPOSITORY $repo
    GIT_TAG $sha1)
FetchContent_Declare(opus
    URL $opus_url
    URL_HASH SHA256=$opus_hash)
EOF
}
write_fixture "$tmp/CMakeLists.txt"

head_is() { [ "$(git -C "$1" rev-parse HEAD 2>/dev/null || true)" = "$2" ]; }
version_is() { [ -f "$1/version.txt" ] && [ "$(cat "$1/version.txt")" = "$2" ]; }
run_fetch() { FETCH_DEPS_CMAKE="$tmp/CMakeLists.txt" FETCH_DEPS_NAMES=demo bash "$SCRIPT" "$1" > /dev/null 2>&1; }

# Case 1: fetch
cases=$((cases + 1))
rm -rf "$tmp/deps"
if run_fetch "$tmp/deps" && version_is "$tmp/deps/demo" first && head_is "$tmp/deps/demo" "$sha1" && [ -f "$tmp/deps/demo/.ci-tag" ] && [ "$(cat "$tmp/deps/demo/.ci-tag")" = "$repo $sha1" ]; then
  echo "ok   fetch"
else
  echo "FAIL fetch"
  fails=$((fails + 1))
fi

# Case 2: cached-offline (source repo gone, rerun must succeed from cache)
cases=$((cases + 1))
mv "$repo" "$tmp/repo-hidden"
if run_fetch "$tmp/deps" && version_is "$tmp/deps/demo" first; then
  echo "ok   cached-offline"
else
  echo "FAIL cached-offline"
  fails=$((fails + 1))
fi
mv "$tmp/repo-hidden" "$repo"

# Case 3: wrong-commit (lying .ci-tag at sha2 must be refetched)
cases=$((cases + 1))
rm -rf "$tmp/deps-wrong"
mkdir -p "$tmp/deps-wrong"
git -c advice.detachedHead=false clone -q "$repo" "$tmp/deps-wrong/demo"
git -C "$tmp/deps-wrong/demo" checkout -q "$sha2"
echo "$repo $sha1" > "$tmp/deps-wrong/demo/.ci-tag"
if run_fetch "$tmp/deps-wrong" && version_is "$tmp/deps-wrong/demo" first && head_is "$tmp/deps-wrong/demo" "$sha1"; then
  echo "ok   wrong-commit"
else
  echo "FAIL wrong-commit"
  fails=$((fails + 1))
fi

# Case 4: wrong-tag-refused (seeded at sha2 with correct .ci-tag for sha2, fixture wants sha1)
cases=$((cases + 1))
rm -rf "$tmp/deps-refused"
mkdir -p "$tmp/deps-refused"
git -c advice.detachedHead=false clone -q "$repo" "$tmp/deps-refused/demo"
git -C "$tmp/deps-refused/demo" checkout -q "$sha2"
echo "$repo $sha2" > "$tmp/deps-refused/demo/.ci-tag"
if run_fetch "$tmp/deps-refused" && head_is "$tmp/deps-refused/demo" "$sha1" && version_is "$tmp/deps-refused/demo" first; then
  echo "ok   wrong-tag-refused"
else
  echo "FAIL wrong-tag-refused"
  fails=$((fails + 1))
fi

# Case 5: shallow fetch (one commit) and real --key has no ")"
cases=$((cases + 1))
real_key="$(bash "$SCRIPT" --key 2>/dev/null || true)"
if [ "$(git -C "$tmp/deps/demo" rev-list --count HEAD 2>/dev/null || true)" = "1" ] && [ -n "$real_key" ] && ! grep -q ')' <<< "$real_key"; then
  echo "ok   shallow-and-key"
else
  echo "FAIL shallow-and-key"
  fails=$((fails + 1))
fi

echo "test_fetch_git: $cases cases, $fails failures"
exit $fails
