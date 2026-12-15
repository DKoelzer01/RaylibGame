---
id: core.gotcha-compute-buffer-create-unchecked
title: ComputeBuffer::create assigns rlLoadShaderBuffer's result without checking it; Compute_Available checks the GL version only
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
ComputeBuffer::create (src/engine/gpucompute.cpp) calls destroy() (rlUnloadShaderBuffer when id is nonzero), then rlLoadShaderBuffer(size, data, RL_DYNAMIC_COPY or RL_STATIC_DRAW), and assigns the result to id and size to bytes. It inspects neither the returned id nor a GL error and performs no size check: the id rlLoadShaderBuffer returns is assigned to ComputeBuffer::id unconditionally, and the later bind, upload, download and dispatch calls use it, with no signal at creation. Compute_Available() (same file) gates the GPU compute path on rlGetVersion() == RL_OPENGL_43 and glad_glMemoryBarrier != nullptr (in headless builds RaylibHeadless_GLMode() == 2 returns false): it checks the GL version and one function pointer, not the size limits the buffers face.
