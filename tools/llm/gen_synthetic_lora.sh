#!/usr/bin/env bash
# SYNTHETIC seeded LoRA adapter for Qwen3-0.6B + llama.cpp --lora reference logits (#3124). Offline tool, CPU only, 4 threads.
# NOT a trained adapter. Needs: venv with torch/transformers/numpy/safetensors/gguf (VENV), HF Qwen3-0.6B config/tokenizer dir (HFDIR).
# Usage: tools/llm/gen_synthetic_lora.sh [OUTDIR]
set -eu
HERE="$(cd "$(dirname "$0")" && pwd)"
LCPP="${LCPP:-$HOME/llm/r5/llama.cpp}"
MODEL="${MODEL:-$HOME/models/Qwen3-0.6B-Q8_0.gguf}"
VENV="${VENV:-$HOME/lanes/coordinator-6/venv-702}"
HFDIR="${HFDIR:-$HOME/lanes/coordinator-6/hf-qwen3-0.6b}"
SEED="${SEED:-702}"
OUT="${1:-tests/golden/llamacpp_lora}"
THREADS=4
PROMPT="${PROMPT:-Hello my name is}"
BIN="$LCPP/build-cpu/bin/llama-debug"
mkdir -p "$OUT"; OUT="$(cd "$OUT" && pwd)"
PEFT="$(mktemp -d)"; trap 'rm -rf "$PEFT"' EXIT

python3 "$HERE/synth_lora_peft.py" "$PEFT" "$SEED"
CONV=("$VENV/bin/python" "$LCPP/convert_lora_to_gguf.py" --base "$HFDIR" --outtype f16 --outfile "$OUT/synthetic-lora-qwen3-0.6b-r4.gguf" "$PEFT")
nice -n 10 "${CONV[@]}" > "$OUT/convert.log" 2>&1

# Optional .rba (our runtime format): RBMCONVERT=<built rbmconvert> BASE_RBM=<rbmconvert Qwen3-0.6B-Q8_0.gguf output>
if [ -n "${RBMCONVERT:-}" ] && [ -n "${BASE_RBM:-}" ]; then
  "$RBMCONVERT" --lora "$OUT/synthetic-lora-qwen3-0.6b-r4.gguf" --base "$BASE_RBM" "$OUT/synthetic-lora-qwen3-0.6b-r4.rba"
fi

FILTER='^(inp_embd|l_out-[0-9]+|result_norm|result_output)$'
CMD=(nice -n 10 "$BIN" -m "$MODEL" --lora "$OUT/synthetic-lora-qwen3-0.6b-r4.gguf" -p "$PROMPT" -t "$THREADS" -ngl 0 --no-warmup -c 512 \
     --save-logits --logits-output-dir "$OUT" --verbose --tensor-filter "$FILTER")
"${CMD[@]}" > "$OUT/layers.log" 2>&1

{
  echo "SYNTHETIC, not a trained trader adapter. Random seeded values; only purpose is to compare adapter forward vs llama.cpp --lora (#3124)."
  echo "seed=$SEED rank=4 alpha=8 (scale 2) targets=q_proj,v_proj on all 28 layers; A~U(-0.05,0.05) [r,in], B~U(-0.02,0.02) [out,r]; stored f16 in gguf (generated f32)"
  echo "peft generator=tools/llm/synth_lora_peft.py (pure python), converter=convert_lora_to_gguf.py --outtype f16 (base config from Qwen/Qwen3-0.6B HF)"
  echo "llama.cpp_commit=$(git -C "$LCPP" rev-parse HEAD)"
  echo "model=$MODEL"
  echo "model_sha256=$(sha256sum "$MODEL" | awk '{print $1}')"
  echo "adapter_gguf_sha256=$(sha256sum "$OUT/synthetic-lora-qwen3-0.6b-r4.gguf" | awk '{print $1}')"
  echo "prompt=$PROMPT"
  echo "threads=$THREADS (CPU only, -ngl 0)"
  echo "date=$(date -u +%FT%TZ)"
  echo "convert_command=${CONV[*]}"
  echo "command=${CMD[*]}"
  [ -f "$OUT/synthetic-lora-qwen3-0.6b-r4.rba" ] && echo "rba_command=rbmconvert --lora synthetic-lora-qwen3-0.6b-r4.gguf --base base.rbm synthetic-lora-qwen3-0.6b-r4.rba (base.rbm = rbmconvert Qwen3-0.6B-Q8_0.gguf base.rbm)"
  echo "files: synthetic-lora-qwen3-0.6b-r4.gguf (adapter), synthetic-lora-qwen3-0.6b-r4.rba (same adapter, our format, if built), llamacpp-*.bin (f32 logits with --lora), *-tokens.bin, *-prompt.txt, layers.log, convert.log"
} > "$OUT/PROVENANCE.txt"
echo "LORA_FIXTURES_DONE $OUT"
