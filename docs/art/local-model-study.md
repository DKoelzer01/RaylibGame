# Study: a local art model on deweyserver (#2456)

The question (user, 2026-11-29): could a local generative model iterate on the assets quickly, to be replaced by
human-made art later? Study only: nothing is installed; the user decides. Sources checked 2026-11-29.

## Baseline: scripted Blender (what the style-test slice used)

An agent writes a Blender Python script per model; `tools/art/build_model.sh` runs it headless (about 1 minute).
The four slice models (#2452) came out at 86-416 triangles, 128-256 px textures, clean rigs (13-14 joints) and 5-6 clips
each, already in the game's frames and budgets. The avatar was reworked to the user's "more blocky" note in one script
edit and one rebuild (about 10 minutes, capture included). Strengths: deterministic, reviewable as text, low-poly by
construction, rigged and animated in the same step. Weakness: colour and surface detail are flat (a baked noise),
and organic shapes take effort.

## Candidates by kind

| kind | candidate (open weights) | licence | VRAM | fit for this game |
|---|---|---|---|---|
| Textures, palettes, reference images | FLUX.1 [schnell], 12B | Apache-2.0 (gated download) | ~9 GB quantized; 16 GB comfortable | **Good**: surface colour for the baked textures, tileable ground/rock/bark, concept shots per model |
| Image/text to 3D mesh | TRELLIS.2-4B (Microsoft) | MIT weights; its nvdiffrast dependency is NVIDIA research-only | 24 GB floor on the model card | **Poor**: dense meshes (~5k faces after clean-up vs our 100-400), unrigged, smooth, so they need retopology to look blocky |
| | Hunyuan3D 2.x (Tencent) | community licence, not for the EU, UK, South Korea | ~16-24 GB | as above, with a regional licence limit |
| Text to motion | NVIDIA Kimodo; Tencent HY-Motion 1.0 | Apache code; NVIDIA open/R&D model licences; HY-Motion research release | 8-24 GB | **Poor now**: human skeletons only (SMPL/SOMA); our clips are short, stylised and on 13-joint rigs; retargeting each would cost more than scripting it |

Pipelines such as AssetFurnace or openmeshy wrap TRELLIS.2, Hunyuan3D and SF3D with auto-rigging and low-poly clean-up,
but they still start from the dense mesh and inherit each model's licence.

## Hardware

deweyserver's cards (shared memory notes): the RTX 2080 SUPER (8 GB) runs CI and must stay free of other loads (timing
tests). The RTX 5060 Ti (16 GB) and 3070 Ti (8 GB) are planned for the local language model (#1834, #2124) as one 24 GB
llama.cpp split. An image model would time-share the 5060 Ti with it (one at a time, scheduled when the code model is
idle). A 24 GB mesh model doesn't fit on any single card.

## Recommendation

1. **Keep scripted Blender as the way models are made** (mesh, rig, clips). It already meets the style and the budgets,
   and an edit-rebuild loop takes minutes.
2. **Trial an image model for colour only**: FLUX.1 [schnell] (Apache-2.0), quantized, on the 5060 Ti in a window when
   the code model is idle. The trial: about 1 hour making base-colour textures and palettes for the anvil and
   woolback, baked through the existing scripts; compare with the current noise bake in game (before/after shots).
   Its output is ours to use (Apache-2.0). Install only on the user's OK.
3. **Skip mesh and motion generation for now.** Their output fights the blocky low-poly look and the budgets, the mesh
   models need more VRAM than one card has, and two of them carry licence limits. Look again if a model produces
   low-poly rigged output directly.

Not tried: no model was installed or run (the issue's trial on the slice models needs the user's OK first). The
numbers above are from the model cards and press, not from our hardware.

## Sources

- TRELLIS.2-4B model card: https://huggingface.co/microsoft/TRELLIS.2-4B
- TRELLIS.2 dependency licences (nvdiffrast): https://cgworld.jp/flashnews/01-202601-TRELLIS2.html
- FLUX.1 [schnell] model card: https://huggingface.co/black-forest-labs/FLUX.1-schnell
- FLUX.1 [schnell] memory estimate: https://apxml.com/models/flux-1-schnell
- AssetFurnace (TRELLIS.2, Hunyuan3D, SF3D pipeline and licence notes): https://github.com/matteodante/AssetFurnace
- openmeshy: https://github.com/grumpyburton/openmeshy
- NVIDIA Kimodo: https://rits.shanghai.nyu.edu/ai/nvidia-releases-kimodo-controllable-text-to-motion-for-characters-and-humanoid-robots/
- HY-Motion 1.0: https://arxiv.org/abs/2512.23464
