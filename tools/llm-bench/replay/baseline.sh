#!/bin/bash
# baseline.sh <out.json> - write a versioned replay baseline record as one compact JSON object.
# Inputs come from the environment (REPLAY_ENDPOINT, REPLAY_MODEL, REPLAY_QUANT) and, for the
# hardware props, from REPLAY_PROPS_JSON or, when that is unset, the endpoint's /props endpoint.
# The record is built with jq -n so the file on disk is always valid JSON.

set -u

out=${1:-}
if [ -z "$out" ]; then
	echo "usage: baseline.sh <out.json>" >&2
	exit 1
fi

endpoint=${REPLAY_ENDPOINT:-}
model=${REPLAY_MODEL:-}
quant=${REPLAY_QUANT:-}

# Refusal first, before any file is touched: a baseline built against a small test endpoint
# would be recorded as if it described the production rig.
lower_endpoint=$(printf '%s' "$endpoint" | tr '[:upper:]' '[:lower:]')
lower_model=$(printf '%s' "$model" | tr '[:upper:]' '[:lower:]')
case $lower_endpoint in
*llm-small*)
	echo "refusing production endpoint" >&2
	exit 2
	;;
esac
case $lower_model in
*llm-small*)
	echo "refusing production endpoint" >&2
	exit 2
	;;
esac

for name in REPLAY_ENDPOINT REPLAY_MODEL REPLAY_QUANT; do
	if [ -z "${!name:-}" ]; then
		echo "missing $name" >&2
		exit 1
	fi
done

if [ -n "${REPLAY_PROPS_JSON:-}" ]; then
	props=$REPLAY_PROPS_JSON
else
	props=$(curl -sf "$endpoint/props") || {
		echo "props query failed" >&2
		exit 1
	}
fi

basalt_build=$(jq -r '.basalt_build // empty' <<<"$props")
[ -n "$basalt_build" ] || {
	echo "missing field basalt_build" >&2
	exit 1
}
gpu=$(jq -r '.gpu // empty' <<<"$props")
[ -n "$gpu" ] || {
	echo "missing field gpu" >&2
	exit 1
}
driver=$(jq -r '.driver // empty' <<<"$props")
[ -n "$driver" ] || {
	echo "missing field driver" >&2
	exit 1
}
cuda=$(jq -r '.cuda // empty' <<<"$props")
[ -n "$cuda" ] || {
	echo "missing field cuda" >&2
	exit 1
}

# Hash of the exact config that produced the record, so a later run can tell whether the
# baseline was taken under the same endpoint/model/quantization.
config_hash=$(printf '%s' "$endpoint|$model|$quant" | sha256sum)
config_hash=${config_hash%% *}

created_utc=$(date -u +%FT%TZ)

jq -cn \
	--argjson schema 1 \
	--arg created_utc "$created_utc" \
	--arg endpoint "$endpoint" \
	--arg model "$model" \
	--arg quantization "$quant" \
	--arg basalt_build "$basalt_build" \
	--arg gpu "$gpu" \
	--arg driver "$driver" \
	--arg cuda "$cuda" \
	--arg config_hash "$config_hash" \
	'{schema: $schema, created_utc: $created_utc, endpoint: $endpoint, model: $model, quantization: $quantization, basalt_build: $basalt_build, gpu: $gpu, driver: $driver, cuda: $cuda, config_hash: $config_hash}' \
	>"$out" || exit 1

printf '%s\n' "$out"
