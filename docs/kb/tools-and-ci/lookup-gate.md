---
id: tools-and-ci.lookup-gate
title: The lookup gate hook - why grep of src/ is refused
kind: subsystem
area: tools-and-ci
topics: [hooks, lookup-gate, code-lookups, PreToolUse]
sources: [.claude/hooks/lookup-hint.ps1, .claude/hooks/lookups-first.ps1, .claude/hooks/lookup-gate.tests.ps1, .claude/settings.json, "#1958", "#2266", "#2333"]
paths: [.claude/hooks/lookup-hint.ps1, .claude/hooks/lookups-first.ps1, .claude/settings.json]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Tools and CI
status: reviewed
---
`.claude/hooks/lookup-hint.ps1` is registered in the user settings by the installer (#3742 removed the project-settings
PreToolUse entry for Bash and PowerShell): PreToolUse for Bash, PowerShell and Grep; PostToolUse and PostToolUseFailure
for the deweyserver `code_find`, `code_grep`, `code_outline`, `code_refs`, `code_body`, `code_search` tools (there it
only logs a miss: telemetry; since #2266 an empty lookup no longer opens shell searches). The project file keeps the
PostToolUse/PostToolUseFailure telemetry entries.

**What it refuses** (a PreToolUse answer with `permissionDecision: deny`, text "LOOKUP REQUIRED"): a shell command or
Grep call that reads or searches under `src/`, `tests/` or `resources/`, or searches a whole checkout recursively
(for the Grep tool: type cpp, c, h or glsl, or the repository root without a non-source glob).
`ls`, `cat`, `sed -n`, `grep`, `find -exec` and pipes into them all count.

**What stays open**
- the Read tool (use `offset` and `limit`);
- files your branch changed, named exactly (changed = different from the merge base with `origin/staging`; the hook also still tries the deleted
  `origin/ladder`, #2976);
- in-place edits (`sed -i`, `perl -pi`);
- everything, while the lookup server does not answer (the hook probes the MCP URL and caches the answer for 60 s);
- everything with `RAYLIBGAME_LOOKUP_GATE=0` (the user's switch).

Log: `~/.claude/lookup-gate.log`. Tests: `.claude/hooks/lookup-gate.tests.ps1`.

The guard for Bash and PowerShell calls now runs only through the user-level runner (`tools-and-ci.hooks-user-level-runner`);
the old hand copy `~/.claude/hooks/rg-lookup-gate.ps1` is meant to be deleted (#3584).

`.claude/hooks/lookups-first.ps1` is the SessionStart note that tells a session to load the lookup tools.

Why: one grep of `src/` put thousands of lines into a session's context; the lookups answer in a few lines from an
index of staging, ladder and develop refreshed every 15 minutes (user, 2026-11-28).

For a spec writer: quote code from `code_body` or a ranged Read, never from a shell dump. The index is staging, so
for code your own branch changed, read the work tree.

Do not: retry the same search in another shell or through a subagent; turn the gate off for speed. Whether the gate
stays as is waits on the user (#2333, a day in hint-only mode to measure the gate).
