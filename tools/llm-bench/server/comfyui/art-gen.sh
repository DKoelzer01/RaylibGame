#!/bin/bash
# art-gen.sh "<prompt>" [name] [width] [height] [steps] [seed] (#2895): one SDXL text-to-image through ComfyUI's API
# (art mode must be on). Writes Z:\claude-media\art-gen\<name>_NNNNN_.png and prints its path. Negative prompt:
# NEG env (default below). Deployed as ~/llm/art-gen.sh.
set -eu
P="$1"; NAME="${2:-art}"; W="${3:-1024}"; H="${4:-1024}"; STEPS="${5:-30}"; SEED="${6:-$RANDOM$RANDOM}"
NEG="${NEG:-blurry, low quality, watermark, text, signature}"
CK="${CKPT:-sd_xl_base_1.0.safetensors}"
curl -s -m 5 localhost:8188/system_stats >/dev/null || { echo "ComfyUI is not running: ~/llm/art-mode.sh on"; exit 1; }
wf=$(jq -nc --arg p "$P" --arg n "$NEG" --arg name "$NAME" --arg ck "$CK" --argjson w "$W" --argjson h "$H" \
      --argjson steps "$STEPS" --argjson seed "$SEED" '{
  "1": {class_type: "CheckpointLoaderSimple", inputs: {ckpt_name: $ck}},
  "2": {class_type: "CLIPTextEncode", inputs: {text: $p, clip: ["1", 1]}},
  "3": {class_type: "CLIPTextEncode", inputs: {text: $n, clip: ["1", 1]}},
  "4": {class_type: "EmptyLatentImage", inputs: {width: $w, height: $h, batch_size: 1}},
  "5": {class_type: "KSampler", inputs: {model: ["1", 0], positive: ["2", 0], negative: ["3", 0], latent_image: ["4", 0],
        seed: $seed, steps: $steps, cfg: 7, sampler_name: "dpmpp_2m", scheduler: "karras", denoise: 1}},
  "6": {class_type: "VAEDecode", inputs: {samples: ["5", 0], vae: ["1", 2]}},
  "7": {class_type: "SaveImage", inputs: {images: ["6", 0], filename_prefix: $name}}}')
id=$(curl -s -m 30 localhost:8188/prompt -H "Content-Type: application/json" -d "{\"prompt\": $wf}" | jq -r .prompt_id)
[ -n "$id" ] && [ "$id" != null ] || { echo "ComfyUI refused the workflow"; exit 1; }
for i in $(seq 1 120); do
  f=$(curl -s -m 10 "localhost:8188/history/$id" | jq -r --arg id "$id" '.[$id].outputs["7"].images[0].filename // empty')
  [ -n "$f" ] && { echo "/mnt/storage/files/claude-media/art-gen/$f (Z:\\claude-media\\art-gen\\$f), seed $SEED"; exit 0; }
  sleep 2
done
echo "timed out waiting for $id"; exit 1
