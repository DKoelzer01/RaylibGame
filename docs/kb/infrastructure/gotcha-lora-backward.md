---
id: infrastructure.gotcha-lora-backward
title: LoRA backward: B-transpose dy has length rank, and dx must accumulate A-transpose e
kind: gotcha
area: infrastructure
topics: [llm, lora, trainer]
sources: ["src/engine/llm/llm_train.cpp:TrainLoraGrad", "src/engine/llm/llm_lora.cpp:Llm_LoraAdd", "src/engine/llm/llm_train.h:LlmTrainMat", "#3205"]
paths: [src/engine/llm/llm_train.cpp, src/engine/llm/llm_lora.cpp, src/engine/llm/llm_train.h]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-space-cards-3893x
status: draft
---
Forward is y += scale*B(A x) (Llm_LoraAdd, llm_lora.cpp; TrainLoraFwd in llm_train.cpp mirrors it in the same operation order). Layouts (LlmTrainMat, llm_train.h): A is rank x inDim stored a[i*inDim+c]; B is outDim x rank stored b[o*rank+i].

Two backward traps in the #3205 trainer: (1) e[i] = sum over o of b[o*rank+i]*dy[o] (the gradient at the rank-sized t = A x) has length RANK, not outDim; (2) dx[c] += scale * sum over i of a[i*inDim+c]*e[i] must ACCUMULATE into a caller-provided dx buffer, not be returned or ignored. The full rule also adds gb[o*rank+i] += scale*dy[o]*t[i] and ga[i*inDim+c] += scale*e[i]*x[c], with t = A x. TrainLoraGrad (static helper, llm_train.cpp) does all three with +=; the unit test LlmTrain.LoraGradHelper calls it twice and expects every value doubled (EXPECT_FLOAT_EQ). One accumulating helper keeps the 7 slots per layer (q k v o gate up down) correct. Llm_TrainBackward and Llm_TrainStep are defined in llm_train.cpp: Llm_TrainBackward is the full backward of Llm_TrainForward (head and outNorm backward, then TrainFfnHalfBackward per position and one TrainAttnSeqBackward per layer, rejecting any layer that carries qNorm or kNorm), and Llm_TrainStep runs validation, forward, masked loss, backward and the Llm_TrainAdam update.
