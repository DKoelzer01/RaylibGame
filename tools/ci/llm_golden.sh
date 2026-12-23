#!/bin/bash
# (#3119) The llama.cpp golden tests (last-token logits) on the real Qwen3-0.6B Q8_0 weights, for
# .github/workflows/llm-golden.yml. Red on missing or wrong weights and on a skipped test: never a green skip.
#
#   tools/ci/llm_golden.sh fetch DIR               DIR/Qwen3-0.6B-Q8_0.gguf: the cached copy, else a download
#   tools/ci/llm_golden.sh run GAME_TESTS MODEL    checks MODEL's SHA-256, then runs the golden tests on it
#
# The model is pinned to one Hugging Face revision and SHA-256 (the one in tests/golden/llamacpp/PROVENANCE.txt).
set -euo pipefail
name=Qwen3-0.6B-Q8_0.gguf
revision=23749fefcc72300e3a2ad315e1317431b06b590a
sha=9465e63a22add5354d9bb4b99e90117043c7124007664907259bd16d043bb031
url="https://huggingface.co/Qwen/Qwen3-0.6B-GGUF/resolve/$revision/$name"
filter='LlmLlamaCppGolden.*:LlmLoraGolden.*'
atLeast=3 # tests the filter has to find: two base prompts and the adapter

fail() { echo "::error::llm_golden: $*"; exit 1; }
sha_ok() { echo "$sha  $1" | sha256sum -c --status -; }

case "${1:-}" in
    fetch)
        dir=${2:?usage: llm_golden.sh fetch DIR}
        mkdir -p "$dir"
        model="$dir/$name"
        if [ -f "$model" ] && sha_ok "$model"; then echo "llm_golden: cached $model, SHA-256 ok"; exit 0; fi
        [ -e "$model" ] && echo "llm_golden: cached $model has the wrong SHA-256: downloading again" && rm -f "$model"
        tmp=$(mktemp "$model.XXXXXX") # its own name: two jobs may share DIR
        trap 'rm -f "$tmp"' EXIT
        echo "llm_golden: downloading $url"
        curl -fsSL --retry 3 --max-time 900 -o "$tmp" "$url" || fail "download failed: $url"
        sha_ok "$tmp" || fail "downloaded file has SHA-256 $(sha256sum "$tmp" | cut -d' ' -f1), expected $sha"
        mv "$tmp" "$model"
        echo "llm_golden: downloaded $model, SHA-256 ok" ;;
    run)
        tests=$(readlink -f "${2:?usage: llm_golden.sh run GAME_TESTS MODEL}")
        model=${3:?usage: llm_golden.sh run GAME_TESTS MODEL}
        [ -x "$tests" ] || fail "no game_tests binary: $2"
        [ -f "$model" ] || fail "model missing: $model"
        model=$(readlink -f "$model")
        sha_ok "$model" || fail "model has SHA-256 $(sha256sum "$model" | cut -d' ' -f1), expected $sha: $model"
        cd "$(dirname "$0")/../.." # the tests read tests/golden/ from the repo root
        # test lines of --gtest_list_tests are indented, suite lines are not
        listed=$("$tests" --gtest_list_tests --gtest_filter="$filter" | grep -c '^  ') || fail "no test matches $filter"
        [ "$listed" -ge "$atLeast" ] || fail "only $listed tests match $filter, expected at least $atLeast"
        log=$(mktemp)
        trap 'rm -f "$log"' EXIT
        rc=0
        RAYLIBGAME_QWEN3_GGUF="$model" "$tests" --gtest_filter="$filter" 2>&1 | tee "$log" || rc=$?
        [ "$rc" -eq 0 ] || fail "game_tests exit $rc"
        if grep -q '^\[  SKIPPED \]' "$log"; then fail "a golden test was skipped"; fi
        passed=$(sed -n 's/^\[  PASSED  \] \([0-9]*\) tests\{0,1\}\.$/\1/p' "$log")
        [ "$passed" = "$listed" ] || fail "${passed:-0} of $listed golden tests passed"
        echo "llm_golden: all $listed golden tests passed on $model" ;;
    *)
        echo "usage: $0 fetch DIR | run GAME_TESTS MODEL" >&2
        exit 2 ;;
esac
