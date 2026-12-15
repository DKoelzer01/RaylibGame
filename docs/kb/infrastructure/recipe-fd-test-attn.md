---
id: infrastructure.recipe-fd-test-attn
title: Finite-difference test rules anchored in AttnTestFdR
kind: recipe
area: infrastructure
topics: [llm, training, testing, finite-difference]
sources: ["src/engine/llm/llm_train.cpp:AttnTestFdR", "src/engine/llm/llm_train.cpp:AttnTestLossD", "src/engine/llm/llm_train.cpp:AttnSeqFiniteDiff", "#3205"]
paths: [src/engine/llm/llm_train.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-infra-cards-3893m
status: draft
---
AttnTestFdR (llm_train.cpp) is the gradient-check helper: given lossAt(h) it returns a Richardson estimate — fd1 = (loss(+2e-3) - loss(-2e-3)) / 4e-3, fd2 = (loss(+1e-3) - loss(-1e-3)) / 2e-3, fdR = (4*fd2 - fd1) / 3 — cancelling the O(h^2) term of each central difference. The loss it differentiates, AttnTestLossD, recomputes the attention half in double from the hIn rows (weights cast through Llm_DequantRow, never read from the float cache) and returns dot(dhOut, h_t + residScale * o_t) at one position; AttnSeqFiniteDiff sums it over positions 0..2 with no clamp or saturation guard (comment). Rules the checks follow:
- The perturbation is one float entry: hv[tt*H + j] += d for d = ±1e-3 and ±2e-3; adapter weights a[k]/b[k] are perturbed the same way and restored after reading.
- Upstream gradients come from a fixed-seed LCG (x = x*6364136223846793005 + 1442695040888963407, draw = amp * int32(x >> 33) / 2^31): dhOut at 0.2f in the half checks, the summed w at 0.05f in AttnSeqFiniteDiff, LoRA's B filled at 0.005f so the adapter is not hidden (comment).
- The loss is linear in dhOut, so the draw amplitude scales the loss — and hence both the analytic gradient and fdR — identically; amplitude changes magnitude, not the checked ratio.
- Checks are plain EXPECT_NEAR(analytic, fdR, 5e-3 * (1 + |fdR|)), and the failure message names position, slot, index and prints both the analytic value and fdR. AttnSeqFiniteDiff skips an entry only when both sides are negligible (< 1e-6) — a two-sided guard.
- The summed loss carries no clamp (comment); a clamp would flatten it, fdR would be exactly 0, and the check would pass vacuously for small analytic values.
