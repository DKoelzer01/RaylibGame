---
id: infrastructure.filemap-patch-mcp-context
title: patch_mcp_context.py - how the lookup and capture tools get into server.py
kind: filemap
area: infrastructure
topics: [mcp, tooling, capture, code-body]
sources: [tools/llm-bench/server/mcp-patches/patch_mcp_context.py, "#2650", "#3716", "kb proposal 625"]
paths: [tools/llm-bench/server/mcp-patches/patch_mcp_context.py]
confidence: code-verified
verified: 2026-12-12 5113a7d1 kb-deferred-new-3893
status: draft
---
There is no standalone capture_stats script: the lookup and capture tools are replacement text inside
tools/llm-bench/server/mcp-patches/patch_mcp_context.py, which rewrites server.py and rglib.py in place (#2650).
Line numbers below are that file's.

- Usage: python3 patch_mcp_context.py server.py rglib.py; the two paths are sys.argv[1] and sys.argv[2] (:8),
  read at :9 and written back in place (:177, :329).
- Idempotency guards: a section runs only when the string "def code_body(" is absent from its file (rglib :12,
  server :183).
- Every replacement is an anchored string replace guarded by assert s.count(old) == 1 (:14-39, :189, :322, :327),
  so a drifted anchor fails loudly instead of patching twice.
- The server section adds the tool-list entries code_body, docs_section, issue_get and capture_stats (:321-323,
  anchored on the existing gh_ci_summary / my_queue list), bumps the version string (:324), and injects the source
  of capture_gate.py (gate verdict + baseline diff, #3716) before the capture_stats anchor (:325-328).
  test_capture_gate.py sits beside it.
- capture_stats (:257-320): captures live under the media store at raylib-captures/<YYYY-MM-DD>/<name>/
  (_capture_dir, :241-254); frames are frame_*.png files (:269) numbered by int(name[6:10]) (:292); sheet.png is
  checked for existence (:314); Pillow is imported lazily inside the tool (:266).
