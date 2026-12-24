#!/bin/bash
# Print the network protocol, "158 (1a2b3)", of each given remote branch (fetches each first; #5619).
for b in "$@"; do
  git fetch -q origin "$b" 2>/dev/null || { echo "$b: (no branch)"; continue; }
  echo "$b: $("$BASH" "$(dirname "$0")/../ci/net_protocol.sh" "origin/$b" 2>&1)"
done
