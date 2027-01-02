#!/bin/bash
# CI (#1016): the FetchContent sources (raylib, googletest, tracy) cloned once into a cacheable folder, so a build passes
# -DFETCHCONTENT_SOURCE_DIR_<NAME>=DIR/<name> and downloads nothing. Repositories and commit SHAs are read from CMakeLists.txt,
# so a version bump there changes the cache key and the clone. Clones are by commit SHA, HEAD-verified against the commit SHA.
#
#   tools/ci/fetch_deps.sh --key        prints "raylib@<commit SHA> googletest@<commit SHA> tracy@<commit SHA>" (the cache key's input)
#   tools/ci/fetch_deps.sh DIR          clones each one missing or at another commit SHA into DIR/<name>
#   tools/ci/fetch_deps.sh --cmake DIR  prints the -DFETCHCONTENT_SOURCE_DIR_... arguments for DIR
set -euo pipefail
REPO="$(cd "$(dirname "$0")/../.." && pwd)"
CMAKE_FILE="${FETCH_DEPS_CMAKE:-$REPO/CMakeLists.txt}"
NAMES="${FETCH_DEPS_NAMES:-raylib googletest tracy}"

# "name repo tag" for the first FetchContent_Declare of each name.
decls() {
    tr -d '\r' < "$CMAKE_FILE" | awk '
        /FetchContent_Declare\(/ { s = $0; sub(/.*FetchContent_Declare\(/, "", s); split(s, w, /[ \t)]/); cur = w[1]; next }
        cur != "" && /GIT_REPOSITORY/ { if (!(cur in repo)) repo[cur] = $2 }
        cur != "" && /GIT_TAG/ { if (!(cur in tag)) { t = $2; sub(/\)$/, "", t); tag[cur] = t } }
        /\)/ { cur = "" }
        END { for (n in repo) print n, repo[n], tag[n] }'
}

# "url hash" for the opus FetchContent_Declare (URL / URL_HASH, unlike the git entries).
opus_decl() {
    local out
    out="$(tr -d '\r' < "$CMAKE_FILE" | awk '
        /FetchContent_Declare\(/ { s = $0; sub(/.*FetchContent_Declare\(/, "", s); split(s, w, /[ \t)]/); cur = w[1]; next }
        cur == "opus" && /URL / { if (url == "") { url = $2; sub(/\)$/, "", url) } }
        cur == "opus" && /URL_HASH/ { h = $2; sub(/^SHA256=/, "", h); sub(/\)$/, "", h); if (hash == "") hash = h }
        /\)/ { cur = "" }
        END { if (url != "" && hash != "") print url, hash }')"
    [ -n "$out" ] || { echo "fetch_deps: no FetchContent_Declare(opus ...) with URL/URL_HASH in CMakeLists.txt"; exit 1; }
    echo "$out"
}

case "${1:-}" in
    --key)
        out=""
        for n in $NAMES; do t="$(decls | awk -v n="$n" '$1 == n { print $3 }')"; out="$out $n@$t"; done
        read -r opus_url opus_hash < <(opus_decl) || true
        [ -n "${opus_url:-}" ] && [ -n "${opus_hash:-}" ] || { echo "fetch_deps: no FetchContent_Declare(opus ...) with URL/URL_HASH in CMakeLists.txt"; exit 1; }
        out="$out opus@$opus_hash"
        echo "${out# }" ;;
    --cmake)
        DIR="$2"
        for n in $NAMES; do printf -- '-DFETCHCONTENT_SOURCE_DIR_%s=%s/%s ' "$(echo "$n" | tr a-z A-Z)" "$DIR" "$n"; done
        printf -- '-DFETCHCONTENT_SOURCE_DIR_OPUS=%s/opus ' "$DIR"
        echo ;;
    ""|-h|--help) sed -n '2,9p' "$0" ;;
    *)
        DIR="$1"; mkdir -p "$DIR"
        for n in $NAMES; do
            [ "$n" = "opus" ] && continue # tarball, fetched after the git loop
            read -r _ url tag < <(decls | awk -v n="$n" '$1 == n')
            [ -n "${url:-}" ] && [ -n "${tag:-}" ] || { echo "fetch_deps: no FetchContent_Declare($n ...) with GIT_REPOSITORY/GIT_TAG in CMakeLists.txt"; exit 1; }
            if [ -f "$DIR/$n/.ci-tag" ] && [ "$(cat "$DIR/$n/.ci-tag")" = "$url $tag" ] && [ "$(git -C "$DIR/$n" rev-parse HEAD 2>/dev/null || true)" = "$tag" ]; then
                echo "fetch_deps: $n $tag cached"
                continue
            fi
            echo "fetch_deps: cloning $n $tag"
            ok=0
            for attempt in 1 2 3; do
                rm -rf "$DIR/$n"
                if git init -q "$DIR/$n" && git -C "$DIR/$n" fetch -q --depth 1 "$url" "$tag" && git -c advice.detachedHead=false -C "$DIR/$n" checkout -q FETCH_HEAD && [ "$(git -C "$DIR/$n" rev-parse HEAD 2>/dev/null || true)" = "$tag" ]; then
                    echo "$url $tag" > "$DIR/$n/.ci-tag"
                    ok=1
                    break
                fi
                rm -rf "$DIR/$n"
            done
            if [ "$ok" != 1 ]; then
                rm -rf "$DIR/$n"
                echo "fetch_deps: $n $tag clone failed"
                exit 1
            fi
        done
        # opus is a tarball, not a git clone: hash-check the download and cache by "url hash".
        read -r url hash < <(opus_decl) || true
        [ -n "${url:-}" ] && [ -n "${hash:-}" ] || { echo "fetch_deps: no FetchContent_Declare(opus ...) with URL/URL_HASH in CMakeLists.txt"; exit 1; }
        if [ -f "$DIR/opus/CMakeLists.txt" ] && [ -f "$DIR/opus/.ci-tag" ] && [ "$(cat "$DIR/opus/.ci-tag")" = "$url $hash" ]; then
            echo "fetch_deps: opus cached"
        else
            rm -rf "$DIR/opus"
            part="$DIR/.opus.tar.gz.part.$$"
            rm -f "$part"
            # A failed download must leave no $DIR/opus and no .ci-tag.
            if ! curl -fL --retry 3 --retry-all-errors -o "$part" "$url"; then
                rm -f "$part"
                echo "fetch_deps: opus download failed"
                exit 1
            fi
            if command -v sha256sum >/dev/null 2>&1; then actual="$(sha256sum "$part" | awk '{print $1}')"
            else actual="$(shasum -a 256 "$part" | awk '{print $1}')"; fi
            if [ "$actual" != "$hash" ]; then
                rm -f "$part"
                echo "fetch_deps: opus hash mismatch"
                exit 1
            fi
            extract="$(mktemp -d "$DIR/.opus-extract.XXXXXX")"
            if ! tar --force-local -xzf "$part" -C "$extract" --strip-components=1; then
                rm -rf "$extract"
                rm -f "$part"
                echo "fetch_deps: opus extract failed"
                exit 1
            fi
            rm -f "$part"
            echo "$url $hash" > "$extract/.ci-tag"
            if mv -T "$extract" "$DIR/opus" 2>/dev/null; then :; else rm -rf "$extract"; [ -f "$DIR/opus/.ci-tag" ] && [ "$(cat "$DIR/opus/.ci-tag")" = "$url $hash" ] || { echo "fetch_deps: opus install race lost"; exit 1; }; fi
        fi ;;
esac
