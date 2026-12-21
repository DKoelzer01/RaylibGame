---
id: infrastructure.gotcha-lora-backward
title: "LoRA backward: B-transpose dy has length rank, and dx must accumulate A-transpose e"
kind: gotcha
area: infrastructure
topics: [llm, lora, trainer]
sources: ["src/engine/llm/llm_train.cpp:TrainLoraGrad", "src/engine/llm/llm_lora.cpp:Llm_LoraAdd", "src/engine/llm/llm_train.h:LlmTrainMat", "#3205"]
paths: [src/engine/llm/llm_train.cpp, src/engine/llm/llm_lora.cpp, src/engine/llm/llm_train.h]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-infra-cards-3893zb
status: draft
---
Forward is y += scale*B(A x) (Llm_LoraAdd, llm_lora.cpp; TrainLoraFwd in llm_train.cpp mirrors it in the same operation order). Layouts (LlmTrainMat, llm_train.h): A is rank x inDim stored a[i*inDim+c]; B is outDim x rank stored b[o*rank+i].

Two backward traps in the #3205 trainer: (1) e[i] = sum over o of b[o*rank+i]*dy[o] (the gradient at the rank-sized t = A x) has length RANK, not outDim; (2) dx[c] += scale * sum over i of a[i*inDim+c]*e[i] must ACCUMULATE into a caller-provided dx buffer, not be returned or ignored. The full rule also adds gb[o*rank+i] += scale*dy[o]*t[i] and ga[i*inDim+c] += scale*e[i]*x[c], with t = A x. TrainLoraGrad (static helper, llm_train.cpp) does all three with +=; the unit test LlmTrain.LoraGradHelper calls it twice and expects every value doubled (EXPECT_FLOAT_EQ). One accumulating helper keeps the 7 slots per layer (q k v o gate up down) correct. Llm_TrainBackward (llm_train.cpp) is defined: it does the head and outNorm backward (the outNorm backward reads the last layer's cached hOut rows), then the layer loop down to layer 0 with TrainFfnHalfBackward per position and one TrainAttnSeqBackward per layer over all positions; it returns false when any layer carries qNorm or kNorm (those have no backward path) or on bad input. Llm_TrainStep (llm_train.cpp) is defined: it validates inputs, runs Llm_TrainForward, sums Llm_TrainCrossEntropy over the masked positions, calls Llm_TrainBackward, then updates every slot's a and b with Llm_TrainAdam; src/engine/llm/llm_trainfit.cpp calls it per example. The attention backward is written (TrainAttnSeqBackward and TrainAttnHalfBackward in llm_train.cpp); only the per-head qNorm/kNorm case has no backward path and is refused.
