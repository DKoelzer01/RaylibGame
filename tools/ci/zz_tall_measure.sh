# runs inside the sandbox
R="--gtest_filter=S0World.ZzTallMeasure6427"
AT="S0_DIR=-0.137848,0.985191,0.101962"
run() { echo "=== $1"; shift; env "$@" timeout 800 $TESTS $R 2>&1 | grep -E "^TM|^s0: |FAIL|OK \]|Failure" ; }
for L in $LAYERS; do run "river forced $L" $AT S0_ANCHOR=-0.137848,0.985191,0.101962 S0_LAYERS=$L; done
for n in $NATURAL; do run "river from high anchor, fitted layers" $AT S0_ANCHOR=-0.142707,0.983731,0.109129; done
