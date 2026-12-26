# #6352 diag, never merged: run6352.sh <name> [VAR=val...]
N=$1; shift
export RAYLIBGAME_WATER_S0=1 S0_SOAK_CHAIN=$N S0_SOAK_DIR=/tmp/soak6352 S0_SOAK_MIN=0.5 S0_DIAG_DIR=/tmp/diag6352/$N "$@"
rm -rf /tmp/diag6352/$N; mkdir -p /tmp/diag6352/$N
for L in 1 2; do S0_SOAK_LEG=$L timeout 600 $GAME --scenario world/s0-window-soak > /tmp/$N$L.log 2>&1; echo "== $N leg $L rc $?"; grep -E "plotframe|as at the save|FAIL" /tmp/$N$L.log | sort -u | cut -c1-330; done
python3 -I diag6352.py /tmp/diag6352/$N save,stored,swap,tick0,check | grep -E "^===|^ (water|bed|ground):|columns [0-9]"
