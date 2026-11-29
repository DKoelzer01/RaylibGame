#!/bin/bash
# must_fail_on_base (#2214): the chunk's new tests must fail without its fix. Runs in the container in /work after the
# final test passed: applies only the test hunks (split_tests.py) to the base, runs the test, then restores the full
# change. Exit: 0 the test fails on the base; 10 it fails only to build (it calls code the fix adds; the reviewer
# decides); 11 it passes on the base (it doesn't test the fix); 12 no test hunks found; 13 setup error.
git add -N -- . 2>/dev/null
git diff --binary HEAD > /run/full.diff
python3 /bench/split_tests.py /run/full.diff > /run/test-only.diff || exit 13
[ -s /run/test-only.diff ] || exit 12
restore() { git reset -q --hard HEAD && git clean -qfd && git apply --whitespace=nowarn /run/full.diff; }
git reset -q --hard HEAD && git clean -qfd
if ! git apply --whitespace=nowarn /run/test-only.diff; then restore; exit 13; fi
bash /bench/testcmd.sh basefail > /run/basefail.out; rc=$?
restore || exit 13
case $rc in
  0) exit 11 ;;
  2) exit 10 ;;
  *) exit 0 ;;
esac
