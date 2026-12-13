---
id: tools-and-ci.gotcha-pclose-exit-status
title: pclose returns the exit code on Windows but the raw wait status on POSIX
kind: gotcha
area: tools-and-ci
topics: [portability, processes]
sources: ["src/space/bugreport.cpp (_popen shim)", "src/space/ptllm.cpp (PtLlm_Call)", "#3101"]
paths: [src/space/bugreport.cpp, src/space/ptllm.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
`bugreport.cpp` runs curl through `_popen`/`_pclose` (a shim maps the POSIX names) and tests only `rc != 0`, which hides a
difference: on Windows `_pclose` returns the command's exit code, on POSIX `pclose` returns the wait status, so exit 3 gives 768.
Code that must report the real number decodes on POSIX: `code = (rc != -1 && WIFEXITED(rc)) ? WEXITSTATUS(rc) : rc`
(`<sys/wait.h>`; `ptllm.cpp` does) and uses rc as-is on _WIN32. Windows popen runs the command through cmd.exe, so a test
command must work in both cmd.exe and sh (`echo {"choices":[]}`, `exit 3`, `exit 0` do; anything with | & < > ^ does not).
