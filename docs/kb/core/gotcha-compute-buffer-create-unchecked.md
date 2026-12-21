---
id: core.gotcha-compute-buffer-create-unchecked
title: ComputeBuffer::create assigns rlLoadShaderBuffer's result without checking it; Compute_Available checks the GL version and one GL function pointer
kind: gotcha
area: core
topics: [gpu, compute, buffers]
sources: ["src/engine/gpucompute.cpp:ComputeBuffer::create", "src/engine/gpucompute.cpp:Compute_Available", "src/engine/gpucompute.h"]
paths: [src/engine/gpucompute.cpp, src/engine/gpucompute.h]
confidence: code-verified
supersedes: []
verified: 2026-12-15 976d6569 kb-core-cards-3893h
status: draft
---
ComputeBuffer::create (src/engine/gpucompute.cpp) calls destroy() (rlUnloadShaderBuffer when id is nonzero), then rlLoadShaderBuffer(size, data, RL_DYNAMIC_COPY or RL_STATIC_DRAW), and assigns the returned value to id and size to bytes, with no branch on that value. The stored id is what the later bind, upload and download calls use. Compute_Available() (same file) gates the GPU compute path on rlGetVersion() == RL_OPENGL_43 and glad_glMemoryBarrier != nullptr; under RAYLIBGAME_HEADLESS_PLATFORM it also returns false when RaylibHeadless_GLMode() is 2. It takes no size argument, so its checks cover the GL version and one function pointer.
