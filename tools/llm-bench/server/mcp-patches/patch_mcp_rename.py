"""MCP: model-agnostic tool names (user, 2026-11-28): local_code -> code_worker, local_code_status ->
code_worker_status, local_code_batch -> code_worker_batch, local_summarize -> summarize_log; no mention of a local
model in what sessions see. Idempotent."""
import sys
p = sys.argv[1]; s = open(p).read()
if "def code_worker(" in s:
    print("already patched"); sys.exit(0)
R = [
    ("async def local_summarize(", "async def summarize_log("),
    ('caller(ctx, "local_summarize"', 'caller(ctx, "summarize_log"'),
    ("file:line) with the local model on deweyserver, before it enters your context.",
     "file:line), before it enters your context."),
    ("(/ci/1..3 runner summaries, /sandbox-logs/ build-sandbox logs, /llm-runs/ local-model runs, /hoststorage/files/ the",
     "(/ci/1..3 runner summaries, /sandbox-logs/ build-sandbox logs, /llm-runs/ code-worker runs, /hoststorage/files/ the"),
    ("share) or `text`. Falls back to Claude Haiku when the local model is busy or down.",
     "share) or `text`. Falls back to Claude Haiku when the summarizer is busy or down."),
    ("For a log on your own PC, run tools/local_summarize.sh <file> instead.",
     "For a log on your own PC, run tools/summarize_log.sh <file> instead."),
    ('"by": "local model (deweyserver)"', '"by": "summarizer (deweyserver)"'),
    ('f"claude-haiku-5-5 (fallback; local model: {why})"', 'f"claude-haiku-5-5 (fallback; summarizer: {why})"'),
    ('f"local model failed ({why}) and so did the fallback', 'f"the summarizer failed ({why}) and so did the fallback'),
    ("def local_code(", "def code_worker("),
    ("PILOT (#2214): queue a small, fully specified implementation chunk for the local model on deweyserver. It works",
     "PILOT (#2214): queue a small, fully specified implementation chunk for the code worker on deweyserver. It works"),
    ("local_code_batch(batch) gives every chunk", "code_worker_batch(batch) gives every chunk"),
    ("Returns the job id; poll local_code_status(job)", "Returns the job id; poll code_worker_status(job)"),
    ('caller(ctx, "local_code",', 'caller(ctx, "code_worker",'),
    ('"next": "local_code_status(job) in a few minutes"', '"next": "code_worker_status(job) in a few minutes"'),
    ("def local_code_status(", "def code_worker_status("),
    ('"""The state of a local_code job:', '"""The state of a code_worker job:'),
    ('caller(ctx, "local_code_status"', 'caller(ctx, "code_worker_status"'),
    ("def local_code_batch(", "def code_worker_batch("),
    ('"""A local_code batch:', '"""A code_worker batch:'),
    ("Review each chunk's diff (local_code_status).", "Review each chunk's diff (code_worker_status)."),
    ('caller(ctx, "local_code_batch"', 'caller(ctx, "code_worker_batch"'),
    ("deweyserver:srv/raylibgame/local-code/batch-{batch}.bundle", "deweyserver:srv/raylibgame/code-worker/batch-{batch}.bundle"),
]
for a, b in R:
    assert s.count(a) == 1, f"not exactly once: {a[:70]}"
    s = s.replace(a, b, 1)
s = s.replace('version="0.9.0"', 'version="0.10.0"', 1)
open(p, "w").write(s); print("patched")
