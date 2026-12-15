#!/usr/bin/env python3
"""check_rule_numbers.py (#4510): the workflow's numbers live in docs/rules/limits.json; the prose that states them
(protocol.md, sessions.md, the requester checklist, the allowlist, CLAUDE.md) must agree. Static check 19.

Each rule below is a sentence pattern in one file and the limits.json keys its numbers must equal, in order.
  - a pattern that matches with different numbers: an error (the doc and limits.json disagree; change both in one PR)
  - a pattern that no longer matches: a warning (the sentence was reworded: update its rule here)
Exit 1 on any error. Prints ::error / ::warning annotations for GitHub Actions.

  python3 tools/ci/check_rule_numbers.py [repo root, default .]
"""
import json, os, re, sys

ROOT = sys.argv[1] if len(sys.argv) > 1 else "."
LIMITS = "docs/rules/limits.json"
P, S, RC, AL, CL = ("docs/delegates/protocol.md", "docs/notes/sessions.md", "docs/delegates/requester-checklist.md",
                    "docs/delegates/allowlist.md", "CLAUDE.md")
# (file, pattern with one group per number, keys in limits.json in group order, transform of each limits value)
RULES = [
    (P, r"one batch holds \*\*at most (\d+) chunks\*\*", ["envelope.chunks_per_batch_cap"]),
    (P, r"`budget:` is the job cap, default (\d+)", ["envelope.budget_default"]),
    (P, r"\(`status: split`, (\d+)-(\d+) parts\)", [None, "envelope.split_parts_max"]),
    (P, r"a chunk spec is at most \*\*([\d,]+) characters\*\*", ["chunk.spec_chars_target"]),
    (P, r"a diff of about (\d+) lines \(code_worker refuses over (\d+)\)", ["chunk.diff_lines_target", "chunk.diff_lines_refused"]),
    (P, r"chunk; ([\d,]+)\s+is refused", ["chunk.spec_chars_refused"]),
    (P, r"`<job id> (\w+) \\\| (\w+) \\\| (\w+) \\\| (\w+):", ["review.verdicts.0", "review.verdicts.1", "review.verdicts.2", "review.verdicts.3"]),
    (P, r"the code reads `unclear` as `unsure` until (\d{4}-\d\d-\d\d)", ["review.verdict_aliases_until"]),
    (P, r"needs `## Owns` \((\d+)-(\d+) files\)", [None, "direct.owns_files_max"]),
    (P, r"at most (\d+) tries, about (\d+) changed lines", ["direct.tries_max", "direct.diff_lines_max"]),
    (RC, r"refuses a budget over (\d+) jobs \((\d+)-(\d+) warn until (\d{4}-\d\d-\d\d)\)",
     ["envelope.budget_cap", None, "jobs.waiting_per_batch_cap", "envelope.budget_warn_until"]),
    (RC, r"aims to keep (\d+)-(\d+) delegates queued\s+ahead", ["queue.lane_ahead_target_min", "queue.lane_ahead_target_max"]),
    (RC, r"caps it at (\d+) queued or running per lane, (\d+) for a focus", ["queue.lane_cap", "queue.focus_lane_cap"]),
    (AL, r"at most (\d+) waiting per\s+batch and (\d+) over all delegate batches", ["jobs.waiting_per_batch_cap", "jobs.waiting_total_cap"]),
    (S, r"queue cap \((\d+) per lane, (\d+) for a focus lane\)", ["queue.lane_cap", "queue.focus_lane_cap"]),
    (S, r"headless lane sessions start with `claude --autocompact (\d+)`", ["context.headless_autocompact_tokens"]),
    (S, r"\(the Planner, Infra\) restart at (\d+)K", ["context.interactive_restart_tokens/1000"]),
    (CL, r"\(the Planner, Infra\) restart at (\d+)K, between tasks only; headless lane sessions compact in\s+place at (\d+)K",
     ["context.interactive_restart_tokens/1000", "context.headless_autocompact_tokens/1000"]),
    (CL, r"subagent (\d+)K handoff", ["context.subagent_handoff_tokens/1000"]),
    (AL, r"--autocompact (\d+)\s", ["context.delegate_autocompact_tokens"]),
]


def value(limits, key):
    path, _, div = key.partition("/")
    v = limits
    for part in path.split("."):
        v = v[int(part)] if isinstance(v, list) else v[part]
    return str(v // int(div)) if div else str(v)


def main():
    try:
        limits = json.load(open(os.path.join(ROOT, LIMITS)))
    except (OSError, ValueError) as e:
        print(f"::error file={LIMITS}::static check 19: {LIMITS} unreadable: {e}")
        return 1
    errors = warnings = 0
    for f, pat, keys in RULES:
        try:
            text = open(os.path.join(ROOT, f), encoding="utf-8").read()
        except OSError:
            print(f"::warning file={f}::static check 19: {f} missing"); warnings += 1
            continue
        m = re.search(pat, text)
        if not m:
            print(f"::warning file={f}::static check 19: no longer states the rule /{pat[:60]}/ - update tools/ci/check_rule_numbers.py")
            warnings += 1
            continue
        line = text.count("\n", 0, m.start()) + 1
        for i, k in enumerate(keys, 1):
            if not k:
                continue
            got, want = m.group(i).replace(",", ""), value(limits, k)
            if got != want:
                print(f"::error file={f},line={line}::static check 19: says {got} where {LIMITS} {k.split('/')[0]} is {want}: "
                      f"change both in one PR")
                errors += 1
    print(f"check_rule_numbers: {len(RULES)} rules, {errors} error(s), {warnings} warning(s)")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
