"""Helpers for the plan-reader trial: grammar, prompt, and answer parsing."""

import json
import os
import subprocess
import sys
import tempfile
import time

import plan_rule as pr

FIELDS = ["purpose", "size", "storeys", "roof", "windows", "decor"]
FIELD_KEYS = {"purpose": "purposes", "size": "sizes", "roof": "roofs", "windows": "windows", "decor": "decor"}
STOREYS_VALUES = ["1", "2", "3", "4", "5", "6"]
NOT_SAID = "not said"
EOS_TOKENS = ("<|im_end|>", "<|endoftext|>")


def allowed_values(field, offered):
    if field == "storeys":
        return list(STOREYS_VALUES)
    return list(offered.get(FIELD_KEYS[field], []))


def missing_fields(rule_filled, offered):
    return [f for f in FIELDS if f not in rule_filled and allowed_values(f, offered)]


def _lit(w):
    return '"' + w.replace('\\', '\\\\').replace('"', '\\"').replace('\n', '\\n') + '"'


def cut_at_eos(text):
    cut = None
    for token in EOS_TOKENS:
        index = text.find(token)
        if index != -1 and (cut is None or index < cut):
            cut = index
    return text[:cut] if cut is not None else text


def _ordered(asked):
    return [f for f in FIELDS if f in asked]


def build_grammar(asked, offered):
    ordered = _ordered(asked)
    if not ordered:
        return 'root ::= ""\n'
    lines = []
    first = ordered[0]
    lines.append(f'root ::= {_lit(first + " ")} {first} {_lit(chr(10))} tail1')
    for field in ordered:
        values = allowed_values(field, offered) + [NOT_SAID]
        lines.append(f'{field} ::= ' + ' | '.join(_lit(v) for v in values))
    for index, field in enumerate(ordered[:-1]):
        nxt = ordered[index + 1]
        lines.append(f'tail{index + 1} ::= {_lit(nxt + " ")} {nxt} {_lit(chr(10))} tail{index + 2}')
    lines.append(f'tail{len(ordered)} ::= {_lit("")}')
    return '\n'.join(lines) + '\n'


def build_prompt(sentence, asked, offered, rule_filled):
    # Qwen3 ChatML with thinking off: empty think block pre-fills the
    # assistant turn so generation starts directly with the answer.
    system = ('Fill one "field value" line per asked field from the request. '
              '"not said" is the usual and correct answer: give a value only when the request\'s words state it. '
              'Do not guess, infer from context, or fill a field because it seems likely.')
    # Worked examples, fixed so the model sees "not said" as the default
    # before the real request (including indirect and typo requests).
    example_values = {"purpose": "house, farm", "size": "small, large",
                      "storeys": "1, 2, 3, 4, 5, 6", "roof": "gable, flat",
                      "windows": "low, high", "decor": "low, high"}
    examples = [
        ("I want a house, that's all for now.", {"purpose": "house"}),
        ("Build me something small with a flat roof.", {"size": "small", "roof": "flat"}),
        ("Make it tall enough for two floors, with the windows high up.", {"storeys": "2", "windows": "high"}),
        ("a famr with a gable roof, please", {"purpose": "farm", "roof": "gable"}),
        ("I need a building.", {}),
    ]
    parts = [f"<|im_start|>system\n{system}<|im_end|>\n"]
    for request, answer in examples:
        user_lines = ["request: " + request]
        user_lines += [f"{field}: {example_values[field]}, {NOT_SAID}" for field in FIELDS]
        # One trailing newline here; chr(10).join adds the second, so each
        # assistant turn has exactly "<think>\n\n</think>\n\n" before its
        # first field.
        answer_lines = ["<think>\n\n</think>\n"]
        answer_lines += [f"{field} {answer.get(field, NOT_SAID)}" for field in FIELDS]
        parts.append(f"<|im_start|>user\n{chr(10).join(user_lines)}<|im_end|>\n")
        parts.append(f"<|im_start|>assistant\n{chr(10).join(answer_lines)}\n<|im_end|>\n")
    lines = ["request: " + sentence]
    for field in FIELDS:
        if field in rule_filled:
            lines.append(f"already: {field} {rule_filled[field]}")
    for field in _ordered(asked):
        values = allowed_values(field, offered) + [NOT_SAID]
        lines.append(f"{field}: {', '.join(values)}")
    parts.append(f"<|im_start|>user\n{chr(10).join(lines)}<|im_end|>\n"
                 "<|im_start|>assistant\n"
                 "<think>\n\n</think>\n\n")
    return "".join(parts)


def _first_values(text, asked):
    seen = {}
    for line in cut_at_eos(text).splitlines():
        parts = line.strip().split(None, 1)
        if len(parts) != 2:
            continue
        field, value = parts[0], parts[1].strip()
        if field in asked and field not in seen:
            seen[field] = value
    return seen


def parse_answer(text, asked, offered):
    result = {}
    for field, value in _first_values(text, asked).items():
        if value == NOT_SAID:
            result[field] = value
        elif value in allowed_values(field, offered):
            result[field] = int(value) if field == "storeys" else value
    return result


def invalid_fields(text, asked, offered):
    first = _first_values(text, asked)
    return [f for f in FIELDS
            if f in first and first[f] != NOT_SAID and first[f] not in allowed_values(f, offered)]


def default_runner(argv):
    result = subprocess.run(argv, capture_output=True, text=True)
    return (result.returncode, result.stdout)


def extract_text(stdout):
    lines = stdout.splitlines()
    for index, line in enumerate(lines):
        if line.startswith("text: "):
            rest = [line[len("text: "):]] + lines[index + 1:]
            return "\n".join(rest)
    return None


def _unfinished(stdout):
    # llmrun prints `finished: 0|1`; rc stays 0 when max-new cuts output.
    for line in stdout.splitlines():
        if line.startswith("finished:"):
            parts = line.split(None, 1)
            if len(parts) == 2 and parts[1].strip() != "1":
                return True
    return False


def run_one(row, model, runner, threads, max_new):
    case = row["case"]
    offered = case.get("offered", {})
    sentence = row["sentence"]
    rule_filled = pr.predict(sentence, offered)
    asked = missing_fields(rule_filled, offered)
    if not asked:
        return {"id": row["id"], "style": case.get("style", "unknown"),
                "sentence": sentence, "rule_filled": rule_filled,
                "asked": [], "raw": None, "parsed": {}, "failed": False,
                "elapsed": 0.0}
    tmp = tempfile.NamedTemporaryFile(mode="w", delete=False)
    path = tmp.name
    try:
        with tmp as handle:
            handle.write(build_grammar(asked, offered))
        argv = ["llmrun", "gen", model,
                build_prompt(sentence, asked, offered, rule_filled),
                str(max_new), "twin", "--special", "--grammar-file", path,
                "--threads", str(threads)]
        start = time.monotonic()
        rc, stdout = runner(argv)
        elapsed = time.monotonic() - start
    finally:
        os.unlink(path)
    extracted = extract_text(stdout) if rc == 0 else None
    failed = (rc != 0 or extracted is None
              or _unfinished(stdout)
              or any(field not in _first_values(extracted, asked) for field in asked)
              or bool(invalid_fields(extracted, asked, offered)))
    parsed = parse_answer(extracted, asked, offered) if not failed else {}
    return {"id": row["id"], "style": case.get("style", "unknown"),
            "sentence": sentence, "rule_filled": rule_filled,
            "asked": asked, "raw": extracted, "parsed": parsed,
            "failed": failed, "elapsed": elapsed}


def score_record(rec, case):
    if rec["failed"]:
        return {}
    outcomes = {}
    for field in rec["asked"]:
        value = rec["parsed"].get(field)
        truth = case.get(field)
        if truth is not None and value == truth:
            outcomes[field] = "rescued"
        elif value is not None and value != NOT_SAID and value != truth:
            outcomes[field] = "wrong"
        elif truth is not None and (value is None or value == NOT_SAID):
            outcomes[field] = "missed"
    return outcomes


def _tally(pairs):
    counts = {"rescued": 0, "wrong": 0, "missed": 0, "failed": 0,
              "asked": 0, "with_truth": 0, "without_truth": 0,
              "not_said_correct": 0}
    fields = {}

    def field_counts(field):
        return fields.setdefault(field, {"rescued": 0, "wrong": 0, "missed": 0,
                                         "failed": 0, "asked": 0,
                                         "with_truth": 0, "without_truth": 0,
                                         "not_said_correct": 0})
    for rec, case in pairs:
        if rec["failed"]:
            # Count once per asked field, not once per record.
            for field in rec["asked"]:
                counts["failed"] += 1
                field_counts(field)["failed"] += 1
            continue
        for field in rec["asked"]:
            fc = field_counts(field)
            counts["asked"] += 1
            fc["asked"] += 1
            if case.get(field) is not None:
                counts["with_truth"] += 1
                fc["with_truth"] += 1
            else:
                counts["without_truth"] += 1
                fc["without_truth"] += 1
            outcome = score_record(rec, case).get(field)
            if outcome:
                counts[outcome] += 1
                fc[outcome] += 1
            if rec["parsed"].get(field) == NOT_SAID and case.get(field) is None:
                counts["not_said_correct"] += 1
                fc["not_said_correct"] += 1
    counts["fields"] = fields
    return counts


def run_trial(rows, model, runner=None, threads=4, max_new=64, out_path=None):
    runner = runner or default_runner
    records = [run_one(row, model, runner, threads, max_new) for row in rows]
    pairs = [(rec, row["case"]) for rec, row in zip(records, rows)]
    if out_path:
        with open(out_path, "w") as handle:
            for rec, row in zip(records, rows):
                line = dict(rec)
                line["outcomes"] = score_record(rec, row["case"])
                handle.write(json.dumps(line, sort_keys=True) + "\n")
    by_style = {}
    for style in sorted({rec["style"] for rec in records}):
        by_style[style] = _tally([(rec, row["case"]) for rec, row in zip(records, rows)
                                  if rec["style"] == style])
    elapsed = sorted(rec["elapsed"] for rec in records if rec["asked"])
    if elapsed:
        mean = sum(elapsed) / len(elapsed)
        rank = -(-len(elapsed) * 95 // 100)  # nearest-rank: ceil(0.95 * n), 1-based
        p95 = elapsed[max(0, min(len(elapsed) - 1, rank - 1))]
    else:
        mean = p95 = 0.0
    report = {"overall": _tally(pairs), "by_field": _tally(pairs),
              "by_style": by_style,
              "seconds": {"mean": mean, "p95": p95, "n": len(elapsed)}}
    return report, records


def render_report(report):
    def fmt(label, tally):
        rescued_rate = (tally['rescued'] / tally['with_truth']
                        if tally['with_truth'] else 0.0)
        wrong_rate = (tally['wrong'] / tally['asked'] if tally['asked'] else 0.0)
        return (f"{label}: rescued {tally['rescued']} wrong {tally['wrong']} "
                f"missed {tally['missed']} failed {tally['failed']} "
                f"asked {tally['asked']} with_truth {tally['with_truth']} "
                f"without_truth {tally['without_truth']} "
                f"rescued/with_truth {tally['rescued']}/{tally['with_truth']} ({rescued_rate:.3f}) "
                f"wrong/asked {tally['wrong']}/{tally['asked']} ({wrong_rate:.3f}) "
                f"not_said_correct {tally['not_said_correct']}")
    lines = [fmt("overall", report["overall"]),
             f"seconds: mean {report['seconds']['mean']} "
             f"p95 {report['seconds']['p95']} (n={report['seconds']['n']})"]
    for field in sorted(report["by_field"]["fields"]):
        lines.append(fmt(field, report["by_field"]["fields"][field]))
    lines.append("by style:")
    for style in sorted(report["by_style"]):
        lines.append(fmt(style, report["by_style"][style]))
    return "\n".join(lines)


def main(argv, runner=None):
    positionals = []
    threads = 4
    max_new = 64
    index = 0
    while index < len(argv):
        arg = argv[index]
        if arg == "--threads" or arg == "--max-new":
            if index + 1 >= len(argv):
                return 2
            try:
                value = int(argv[index + 1])
            except ValueError:
                return 2
            if arg == "--threads":
                threads = value
            else:
                max_new = value
            index += 2
        elif arg.startswith("--"):
            return 2
        else:
            positionals.append(arg)
            index += 1
    if len(positionals) < 3:
        return 2
    kept_path, model, out_path = positionals[:3]
    rows = []
    with open(kept_path) as handle:
        for line in handle:
            if line.strip():
                rows.append(json.loads(line))
    report, records = run_trial(rows, model, runner=runner or default_runner,
                                threads=threads, max_new=max_new, out_path=out_path)
    print(render_report(report))
    return 1 if any(rec["failed"] for rec in records) else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
