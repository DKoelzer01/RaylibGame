# Brief for one agent's summary (the day-report skill hands this to a Sonnet subagent, one per agent)

Replace `{AGENT}`, `{SLUG}`, `{RUN}` (the run folder, e.g. build/dayreport/2026-11-30), `{SINCE}`, `{UNTIL}` before sending.

---

You write the end-of-day summary of one agent of the RaylibGame project (a C++ raylib planet survival game) for the user, who
reads it as one tab of a report. Period: {SINCE} to {UNTIL}. Agent: **{AGENT}**.

Inputs (read them, do not search the source tree):
- `{RUN}/digest/{SLUG}.md`: what the agent was asked, the long reports it wrote, the messages it sent, its commits, the
  capture paths it mentioned. It is raw material: reports repeat each other, and a report may describe work from before the period.
- `{RUN}/prs.json`: title, state, merged time, +/- lines for every PR number in the digest. Use it for titles and sizes.
- `{RUN}/tokens.json`: this agent's token numbers (do not re-add them; copy at most one or two into `numbers`).
- Optional, when the digest leaves a question open: `gh pr view <n> --json title,body,files`, `gh issue view <n>`.

Write `{RUN}/summary/{SLUG}.json`, valid JSON, exactly this shape:

```json
{
  "agent": "{AGENT}",
  "headline": "One sentence: the single most important thing this agent did.",
  "summary": "3-5 sentences for the page header: the high-level work in the period, what changed for the player or the project.",
  "work": [
    {"title": "Short title of one piece of work", "detail": "2-4 sentences: what changed, how it was verified, the result.",
     "prs": [2806], "merged": true}
  ],
  "numbers": [
    {"label": "Cave walk to the mantle", "value": "43 s -> 9 s", "note": "scenario caves/walk-to-mantle"}
  ],
  "decisions": [
    {"decision": "What was decided or designed", "why": "The reason, and the alternative that was rejected.", "by": "agent | user | coordinator"}
  ],
  "images": [
    {"file": "img/{SLUG}/name.jpg", "caption": "What the picture shows and what to look at in it.", "pr": 2806}
  ],
  "open": ["What is still in progress or blocked, and on what."],
  "incidents": ["Anything that went wrong (red merge, rule broken, lost work) and the fix. Empty list if none."]
}
```

Rules:
1. **Only what the evidence supports.** Every item comes from the digest, `prs.json` or a command you ran. No invented numbers. If
   the digest has no number for something, leave it out. If you cannot tell whether a PR merged, read `prs.json` (`state`).
2. **Every PR or issue number carries a short title in parentheses** in prose fields: "#2806 (transmutation circle strain)",
   never a bare "#2806". In `prs` arrays use bare integers. Titles come from `prs.json` or the digest.
3. **Group the PRs into pieces of work** (usually 4-12 entries in `work`, biggest first); do not list 14 PRs as 14 entries when
   three belong to one feature. Mention merged vs open. Include what was verified and how (scenario names, bench numbers).
4. **`numbers`**: only figures that matter to the user (perf ms and FPS, before/after values, counts of tests or scenarios,
   sizes, pass rates). 3-10 entries, each with its source in `note`. Put units in `value`.
5. **`decisions`**: design decisions and rulings made in the period (by the agent, the user or the coordinator), each with the
   reason. The user's rulings quote their words when the digest has them. 2-8 entries; an empty list is fine if there were none.
6. **`images`**: for anything graphical (rendering, shaders, UI, terrain, models, effects), pick 1-5 images from the capture
   paths in the digest. Read each candidate with the Read tool (the share `Z:\claude-media\...` reads without prompts; use `Z:\`,
   never `\\DEWEYSERVER\`), and keep only frames that actually show the result. Downscale the kept ones to at most 1100 px wide,
   JPEG: `mkdir -p {RUN}/out/img/{SLUG}` then `ffmpeg -y -loglevel error -i "<src>" -vf "scale='min(1100,iw)':-2" -q:v 4 "{RUN}/out/img/{SLUG}/<name>.jpg"`.
   For a contact sheet (sheet.png) keep it as one image. The caption says what is visible, from what you saw, not from the
   agent's claims. If an image looks wrong (clipped, black, the wrong scene), say so in the caption. No graphical work: `"images": []`.
7. **Tone:** plain, concrete, short sentences, no filler, no em-dash asides. The reader is the project owner who wants to know what
   happened and whether to worry.
8. Do not edit any file except `{RUN}/summary/{SLUG}.json` and the images under `{RUN}/out/img/{SLUG}/`. Never start the game.
   Validate with `jq . {RUN}/summary/{SLUG}.json` before you finish.

Final reply: one line, "wrote {RUN}/summary/{SLUG}.json (N work items, M images)". Nothing else.
