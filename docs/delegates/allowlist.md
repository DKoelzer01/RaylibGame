# Delegate allowlist (#2996, part of #2986)

What an on-demand delegate session (docs/delegates/protocol.md) may call. Everything not listed is refused, in two
independent places: the Claude Code flags of the launcher and the MCP identity. Either one alone would stop a delegate
that ignores its prompt; together a mistake in one is caught by the other.

## 1. Claude Code (the launcher's flags)

```
claude -p "<envelope + protocol>" \
  --permission-mode dontAsk                 # anything not allowed below is refused, never asked
  --tools "Read,Grep,Glob,Write,Edit"       # no Bash, PowerShell, WebFetch, WebSearch, Agent
  --allowedTools Read Grep Glob "Write(/out/**)" "Edit(/out/**)" mcp__deweyserver
  --strict-mcp-config --mcp-config <delegate mcp.json>   # the deweyserver MCP only, as delegate-N
  --setting-sources ""                      # no user/project settings or hooks from the checkout
  --autocompact 110000                      # #2995: the CLI compacts at about 80.6K (110000 - 16384 output reserve - 13000)
```

- No `--max-turns`: neither launcher caps turns. A wall-time cap is `DELEGATE_MINUTES=N` (0 or unset = none).
  Both launchers (`tools/delegate.sh` on the PC, `~/deweyserver/delegate-runner/runner.sh` on deweyserver) use the
  flags above; keep this section in step with them (checked 2026-12-08, #3232). A larger `--autocompact` made failed
  compactions worse (delegate-pipeline review, 2026-12-08), so do not raise it without checking that first.
- The working folder holds `docs/` (this protocol, worker-rules.md, this file), `out/` (the envelope, the specs, the
  report) and, on deweyserver's runner, `repo/`: a read-only copy of the envelope's `base:` branch (dewey-server,
  2026-12-08 20:00 UTC; the `code_*` lookups index staging, ladder and develop only). The PC launcher
  (`tools/delegate.sh`) has no `repo/` yet. A rule path with one leading `/` is relative to the working folder; `//` is
  an absolute path. Tested 2026-12-04: `out/ok.txt` written; a file in the root refused; Bash unavailable.
- Reads are scoped to the run folder on the runner (smoke test 2026-12-08: `/etc/hostname` refused; no jobwork tree, no
  `~/mcp-stack`, no token config). The PC launcher does not scope them yet: protocol.md section 2 still tells the
  delegate to read only its own folder.
- `mcp__deweyserver` (the whole server) is safe to allow whole because the server enforces the identity (section 2).

## 2. The MCP identity (deweyserver `server.py`)

Identities named `delegate-*` in `tokens.json` (`delegate_check` in `caller`):
- every read-only tool (`READONLY_TOOLS`: lookups, `kb_*`, `spec_lint`, `issue_get`, `kb_propose`, ...);
- `code_worker`, `code_worker_status`, `code_worker_batch`, no daily limit (user, 2026-12-05), at most 6 waiting per
  batch and 10 over all of a delegate's batches (2026-12-08; was 4 over all, which cut runs short), and never on base
  `main` or `develop`. `spec_lint` and `code_worker` take `spec_file="<task>/<chunk>"`, so a spec is sent once;
- nothing else: no board, posts, labels, memory writes, game servers, research or triage (they spend API money),
  `kb_proposal_close`.

Tested 2026-12-04 as `delegate-1`: `kb_get` and `code_worker_status` answer; `board_set` and `code_worker` on base
`main` are refused with the reason.

## 3. Not allowed to delegates at all
Pushing, merging, labelling, closing issues or proposals, editing CLAUDE.md, settings or hooks, and anything outside
the task's envelope. A delegate that needs one of these escalates (protocol.md, "Escalate when").
