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
AttnTestFdR (llm_train.cpp) is the gradient-check helper: given lossAt(h) it returns a Richardson estimate — fd1 = (loss(+2e-3) - loss(-2e-3)) / 4e-3, fd2 = (loss(+1e-3) - loss(-1e-3)) / 2e-3, fdR = (4*fd2 - fd1) / 3 — cancelling the O(h^2) term of each central difference. The loss it differentiates, AttnTestLossD, recomputes the attention half in double from the hIn rows (base matrices dequantized with Llm_DequantRow into double accumulators; LoRA a and b read from the float state and cast to double) and returns dot(dhOut, h_t + residScale * o_t) at one position; AttnSeqFiniteDiff sums it over positions 0..2 in double. Rules the checks follow:
- The perturbation is one float entry: hv[p*H + j] += d for position p and d = ±1e-3 and ±2e-3; adapter weights a[k]/b[k] are perturbed the same way and restored after reading.
- Upstream gradients come from a fixed-seed LCG (x = x*6364136223846793005 + 1442695040888963407, draw = amp * int32(x >> 33) / 2^31): dhOut at 0.2f in the half checks, the summed w at 0.05f in AttnSeqFiniteDiff, LoRA's B filled at 0.005f so the adapter's contribution is visible to the check (comment).
- The loss is linear in dhOut, so the draw amplitude scales the analytic gradient and fdR by the same factor.
- Checks are plain EXPECT_NEAR(analytic, fdR, 5e-3 * (1 + |fdR|)), and the failure message names position, slot, index and prints both the analytic value and fdR. AttnSeqFiniteDiff skips an entry when both sides are negligible (< 1e-6) — a two-sided guard.
- If the summed loss were clamped, it would flatten and fdR would read 0; the both-negligible skip would then pass small analytic values without comparing them.

End-to-end check (unit test LlmTrain.BackwardFiniteDiffEndToEnd): no double forward replica is needed there. Perturb an adapter weight by h = 2e-3, re-run the float Llm_TrainForward, average the cross-entropy over the trained positions in double from the cache logits (max-shifted log-sum-exp), restore the weight, and compare with EXPECT_NEAR at 1e-2 * (1 + |fd|). The tighter attention checks above use the double replica and Richardson.
