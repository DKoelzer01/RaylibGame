#!/bin/bash
# Read-only inventory probe for the deweyserver host (code_worker job environment).
# Prints which model weights are reachable there so the trader-v1 zero-shot eval
# for D1 (#3210) can be decided without the home PC. Never downloads, never
# writes files, never runs a model; inventory mode always exits 0.
set -u

# is_candidate <basename>: true for the 0.8B-class weights D1 may run here.
is_candidate() {
	local name
	name=$(printf '%s' "$1" | tr '[:upper:]' '[:lower:]')
	case "$name" in
	*qwen3-0.6b*|*smollm2-360m*|*qwen2.5-0.5b*|*qwen2.5-1.5b*) return 0 ;;
	*) return 1 ;;
	esac
}

if [ "${1:-}" = "--selftest" ]; then
	fail=0
	for name in Qwen3-0.6B-Q8_0.gguf Qwen3-0.6B-Instruct-Q4_K_M.gguf SmolLM2-360M-Instruct-Q8_0.gguf Qwen2.5-1.5B-Instruct-Q4_K_M.gguf; do
		if ! is_candidate "$name"; then
			echo "FAIL: $name should match"
			fail=1
		fi
	done
	for name in Qwen3-1.7B-Q8_0.gguf Qwen3.5-9B-Q4_K_M.gguf Qwen3.6-35B-A3B-UD-IQ4_XS.gguf Bonsai-2.5-27B-Q2_K_M.gguf; do
		if is_candidate "$name"; then
			echo "FAIL: $name should not match"
			fail=1
		fi
	done
	if [ "$fail" -ne 0 ]; then
		exit 1
	fi
	echo "selftest ok"
	exit 0
fi

echo "host: $(hostname)"
echo "user: $(whoami)"
echo "date: $(date -u +%FT%TZ)"

# Roots to sweep: the job user's home, every home directory, and /root.
roots=()
if [ -d "${HOME:-}" ] && [ -r "${HOME:-}" ]; then
	roots+=("$HOME")
fi
for dir in /home/*; do
	if [ -d "$dir" ] && [ -r "$dir" ]; then
		roots+=("$dir")
	fi
done
if [ -d /root ] && [ -r /root ]; then
	roots+=("/root")
fi

candidates=0
for root in "${roots[@]}"; do
	while read -r bytes path; do
		[ -n "$path" ] || continue
		label=""
		if is_candidate "$(basename "$path")"; then
			label="CANDIDATE: "
			candidates=$((candidates + 1))
		fi
		echo "${label}${bytes} ${path}"
	done < <(find "$root" -maxdepth 4 \( -name '*.gguf' -o -name '*.rbm' \) -printf '%s %p\n' 2>/dev/null | sort -k2)

	# models/ layout markers: tell a fetched cache apart from a half-populated one.
	if [ -d "$root/models" ]; then
		if [ -f "$root/models/SHA256SUMS" ]; then
			echo "models/SHA256SUMS: present ($root/models)"
		else
			echo "models/SHA256SUMS: absent ($root/models)"
		fi
		if [ -f "$root/models/fetch.sh" ]; then
			echo "models/fetch.sh: present ($root/models)"
		else
			echo "models/fetch.sh: absent ($root/models)"
		fi
	fi
done

# HEAD request only: the probe must not download weights.
if curl -sI --max-time 8 https://huggingface.co | head -n 1 | grep -q '^HTTP'; then
	echo "huggingface: reachable"
else
	echo "huggingface: unreachable"
fi

echo "candidates found: $candidates"
if [ "$candidates" -eq 0 ]; then
	echo "escalate: no 0.8B-class candidate weights reachable from this host"
fi
exit 0
