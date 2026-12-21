#!/usr/bin/env bash
# Generate llama.cpp REFERENCE fixtures for #3119 (per-layer hidden states + final logits of
# Qwen3-0.6B Q8_0) on CPU only, 4 threads. Offline tool; output is not shipped.
# Usage: tools/llm/gen_llamacpp_fixtures.sh [OUTDIR]
set -eu
LCPP="${LCPP:-$HOME/llm/r5/llama.cpp}"
MODEL="${MODEL:-$HOME/models/Qwen3-0.6B-Q8_0.gguf}"
OUT="${1:-tests/golden/llamacpp}"
BUILD="$LCPP/build-cpu"
THREADS=4
PROMPT="${PROMPT:-Hello my name is}"
mkdir -p "$OUT"; OUT="$(cd "$OUT" && pwd)"

if [ ! -x "$BUILD/bin/llama-debug" ]; then
  nice -n 10 cmake -S "$LCPP" -B "$BUILD" -DCMAKE_BUILD_TYPE=Release -DGGML_CUDA=OFF \
    -DGGML_VULKAN=OFF -DGGML_METAL=OFF -DGGML_NATIVE=ON -DLLAMA_CURL=OFF -DLLAMA_BUILD_TESTS=OFF
  nice -n 10 cmake --build "$BUILD" -j 4 --target llama-debug
fi
BIN="$BUILD/bin/llama-debug"

# Per-layer tensors: inp_embd, l_out-N (hidden state after layer N), result_norm, result_output.
FILTER='^(inp_embd|l_out-[0-9]+|result_norm|result_output)$'
CMD=(nice -n 10 "$BIN" -m "$MODEL" -p "$PROMPT" -t "$THREADS" -ngl 0 --no-warmup -c 512 \
     --save-logits --logits-output-dir "$OUT" --verbose --tensor-filter "$FILTER")
"${CMD[@]}" > "$OUT/layers.log" 2>&1

{
  echo "llama.cpp_commit=$(git -C "$LCPP" rev-parse HEAD)"
  echo "model=$MODEL"
  echo "model_sha256=$(sha256sum "$MODEL" | awk '{print $1}')"
  echo "prompt=$PROMPT"
  echo "threads=$THREADS (CPU only, -ngl 0)"
  echo "date=$(date -u +%FT%TZ)"
  echo "command=${CMD[*]}"
  echo "files: llamacpp-*.bin (f32 logits), *-tokens.bin (int32 token ids), *-prompt.txt, layers.log (per-layer tensor dumps)"
  echo "adapter: NOT generated (no Qwen3-0.6B LoRA adapter exists; see #3124)"
} > "$OUT/PROVENANCE.txt"
echo "FIXTURES_DONE $OUT"
