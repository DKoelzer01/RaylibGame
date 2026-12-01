---
name: day-report
description: Coordinator only. Build the end-of-day or overnight summary the user reads - an Artifact with an overview page (executive summary, token spend) and one tab per agent (what it did, screenshots, numbers, design decisions, token chart). Use when the user asks for an end-of-day, overnight or "since the morning report" summary of everything all agents did.
---

# Day report (coordinator, #2828)

Runs in four steps. Only the summaries cost real tokens (one Sonnet subagent per agent, ~80-100K each).

1. **Period.** Start = the last morning report (`grep -i "morning report" build/coordinator-handoff.md | tail`), end = now.
   Use ISO times with an offset (`2026-11-30T09:03:00-06:00`): this shell runs in UTC, so a bare time is read as UTC.
2. **Digest** (no model, ~90 s, jq only):
   `bash tools/coord/day_digest.sh "<since>" now build/dayreport/<date>[-night]`
   Writes `tokens.json` (per agent: new tokens by category, model, tool group and hour; subagent list; main vs subagent),
   `digest/<agent>.md` (prompts, long reports, messages, commits, capture paths) and `all.json`. Transcripts come from
   `~/.claude/projects` (sessions and `subagents/`, subagents counted to their parent; one turn per API message id).
   Then fetch PR data once: for every PR number in tokens.json, `gh pr view <n> --json number,title,state,mergedAt,additions,deletions,changedFiles`,
   `jq -s` into `<run>/prs.json` (strip `\r` from the number list: Windows jq output has CRLF).
3. **Summaries, cheap default (no Anthropic usage, ~45 s each, #2834):** only agents with real activity (several PRs or
   a long digest; one line from the digest for the tiny ones). Run, one after another (the local model has 2 slots shared with code_worker):
   `bash tools/coord/local_summarize.sh <run> <slug> "<Agent name>"` (llm-small on deweyserver; trims the digest to ~55K chars;
   `images` is always []). Then read each result: the 9B confuses issue numbers with PRs (calls a still-open issue "fixed"),
   pads with filler work items, and misses incidents. Fix wrong or filler lines in the JSON with jq. Add 1-3 images yourself
   from the capture paths in the digest (rule 6 of the brief) for the visual agents.
   **Fallback / better prose:** one `Agent` call per agent, `model: haiku` (about 120K tokens each in practice), all in one message.
   Sonnet only when the user asks for it. Prompt for the Agent calls: "Read
   .claude/skills/day-report/summarize-brief.md and follow it. Substitutions: AGENT=..., SLUG=..., RUN=..., SINCE=..., UNTIL=...".
   The brief makes each agent write `<run>/summary/<slug>.json` and downscaled images under `<run>/out/img/<slug>/`.
   Do not start game windows for screenshots: use existing captures only (home-PC rule, CLAUDE.md).
   Then write `<run>/summary/_exec.json` yourself from the agents' headlines: `headline`, `summary`, `highlights[{title,agents,detail}]`,
   `spend_notes[]` (what the token numbers mean; no dollar figures, the transcripts hold none), `decisions_for_user[{question,recommendation}]`.
   Check the percentages and counts you write against `tokens.json`.
4. **Build and publish**: `bash tools/coord/day_report_build.sh <run> "Day Report" "<period label>"` writes `<run>/out/index.html`,
   `data.json`, `files.json`. Publish `out/index.html` with the Artifact tool and `files` = the content of `out/files.json`
   (icon `chart`). Re-publishing the same path keeps the URL. Look at 1-2 of the images yourself before you call it done.

Notes
- Agents are named by their session's `agent-name`; a session that restarted (several transcripts) is one agent. The user's own
  shared sessions (e.g. "model art overhaul") appear only if they wrote under a name; check the agent list for strays.
- New tokens = fresh input + cache writes + output. Cache reads (the context re-read each turn) are shown apart: they dwarf the rest.
- The page is a static template (`template.html`, vanilla JS, inline SVG, no libraries) that fetches `data.json`; change the look there.
- For the overnight report: same flow, period from the last day report to the morning, run folder `build/dayreport/<date>-night`.
