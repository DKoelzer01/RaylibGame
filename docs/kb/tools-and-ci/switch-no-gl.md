---
id: tools-and-ci.switch-no-gl
title: RAYLIBGAME_NO_GL=1 - force the null GL on a headless build
kind: switch
area: tools-and-ci
topics: [headless, env, null-gl, hosted-ci]
sources: [src/platform/rcore_headless.c, tools/ci/nogl_scenarios.sh, .github/workflows/selfhosted.yml, "#1960"]
paths: [src/platform/rcore_headless.c, tools/ci/nogl_scenarios.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Tools and CI
status: reviewed
---
Read in `src/platform/rcore_headless.c` with an exact compare to `"1"` (not an `EnvFlag`: `true` or `on` do nothing).
**Default: unset.** The file exists only in the headless Linux build (`RAYLIBGAME_HEADLESS` in `CMakeLists.txt`); the
variable does nothing in the Windows game.

When `1`, the headless backend skips looking for an EGL device and uses the null GL: no context, nothing drawn, GPU
compute paths unavailable. Without it the backend tries the GPU and falls back to the null GL only when none is
found.

Who sets it: `tools/ci/nogl_scenarios.sh` (hosted shards) and the hosted Linux job's server and join tests, so results do not depend on what a hosted machine offers.
The runner must **not** end up on the null GL: its GPU check step fails when the log says "null GL".

For a spec: code that needs the GPU must have a CPU path or be skipped cleanly under the null GL, or the scenario
goes into `tools/ci/nogl_exclude.txt`. The null-GL stubs return `GL_FRAMEBUFFER_COMPLETE` from
`glCheckFramebufferStatus` and `glCheckNamedFramebufferStatus` (`src/platform/rcore_headless.c`), so a defensive
framebuffer-completeness check never fires headless: it cannot be verified in unit tests or nogl scenarios (#3043).
Related: `water.switch-fluid-cpu`, `infrastructure.gpu-modes`.
