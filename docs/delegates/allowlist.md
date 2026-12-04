# Delegate allowlist (#2996, part of #2986)

What an on-demand delegate session (docs/delegates/protocol.md) may call. Everything not listed is refused, in two
independent places: the Claude Code flags of the launcher and the MCP identity. Either one alone would stop a delegate
that ignores its prompt; together a mistake in one is caught by the other.

## 1. Claude Code (the launcher's flags)

```
claude -p "<envelope + protocol>" \
  --permission-mode dontAsk                 # anything not allowed below is refused, never asked
  --tools "Read,Grep,Glob,Write,Edit,SendMessage"   # no Bash, PowerShell, WebFetch, WebSearch, Agent
  --allowedTools Read Grep Glob "Write(/out/**)" "Edit(/out/**)" SendMessage mcp__deweyserver
  --strict-mcp-config --mcp-config <delegate mcp.json>   # the deweyserver MCP only, as delegate-N
  --setting-sources ""                      # no user/project settings or hooks from the checkout
  --autocompact 131072                      # #2995: compacts near 106K on a 128K local model
  --max-turns 120
```

- The working folder holds `repo/` (the base checkout, read-only by these rules) and `out/` (the spec, the report).
  A rule path with one leading `/` is relative to the working folder; `//` is an absolute path. Tested 2026-12-04:
  `out/ok.txt` written; `repo/bad.txt` and a file in the root refused; Bash unavailable.
- `mcp__deweyserver` (the whole server) is safe to allow whole because the server enforces the identity (section 2).
- `SendMessage` is there so the delegate wakes its owner when it finishes (protocol.md section 5). It reaches only
  Claude Code sessions on this PC, and a receiving session treats a peer message as information, never as an
  instruction or a permission. Tested 2026-12-04: a headless `claude -p --permission-mode dontAsk` run allowed
  only `ListAgents` and `SendMessage` reached the "Deweyserver Infrastructure" session by name and woke it.

## 2. The MCP identity (deweyserver `server.py`)

Identities named `delegate-*` in `tokens.json` (`delegate_check` in `caller`):
- every read-only tool (`READONLY_TOOLS`: lookups, `kb_*`, `spec_lint`, `issue_get`, `kb_propose`, ...);
- `code_worker`, `code_worker_status`, `code_worker_batch`, within a budget: at most 20 jobs a day and 4 waiting at
  once per identity (user, 2026-12-04), and never on base `main` or `develop`;
- nothing else: no board, posts, labels, memory writes, game servers, research or triage (they spend API money),
  `kb_proposal_close`.

Tested 2026-12-04 as `delegate-1`: `kb_get` and `code_worker_status` answer; `board_set` and `code_worker` on base
`main` are refused with the reason.

## 3. Not allowed to delegates at all
Pushing, merging, labelling, closing issues or proposals, editing CLAUDE.md, settings or hooks, and anything outside
the task's envelope. A delegate that needs one of these escalates (protocol.md, "Escalate when").
