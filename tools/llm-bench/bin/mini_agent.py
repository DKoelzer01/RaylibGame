#!/usr/bin/env python3
"""A small coding agent for the local-model benchmark (#2095), stdlib only.

It works like Claude Code on big files: search, read a range of lines, edit by exact replacement, build and test. The
game's source files are 27-70K tokens, more than a 32K slot holds, so whole-file agents (Aider) can't do most chunks.

    mini_agent.py --task /task --run /run --api http://host:8095/v1 [--model NAME] [--max-tests 4] [--max-steps 60]

Reads /task/task.json and /task/spec.md, works in the current directory (the repo), runs /bench/testcmd.sh for the
`test` tool, writes /run/agent.json (stats) and /run/transcript.jsonl.
"""
import argparse, hashlib, json, os, re, subprocess, time, urllib.request, urllib.error

SYSTEM = """You are a careful C++ engineer implementing one small, fully specified change in the RaylibGame repository
(a C++17 raylib planet game). Claude designed the change; you implement exactly the spec, nothing more.

Tools: find (where a symbol is defined), body (one definition's full text: a struct's fields, a function's signature),
outline (a file's symbols with line numbers), grep (search), read (a range of lines; files are big, read only what you
need), edit (replace an exact unique snippet), write (create a new file, in parts for a long one), test (builds and runs
the task's test; a limited number of runs), done (finish with a one-line summary).
Workflow: look up every type, field and function you use with find/body (never guess a name or a field: guessed names
are the most common build failure), outline + read only the part of a file you will edit, make the smallest edits that
satisfy the spec, call test, fix what fails, call done when the test passes (or when you can't make progress).
Rules:
- Edit only the files the task allows. Keep the existing style: comments say why, numbers carry units.
- No debug prints, no commented-out code, no unrelated changes. Don't change the test.
- Planet-scale positions stay double (DVec3); GL calls only on the main thread; the factory sim stays deterministic.
- `edit.old` must match the file exactly (indentation included) and only once: read the lines first."""

TOOLS = [
    {"type": "function", "function": {"name": "grep", "description": "Search the repo with an extended regex. Returns up to 60 matching lines as path:line:text.",
        "parameters": {"type": "object", "properties": {"pattern": {"type": "string"}, "path": {"type": "string", "description": "file or folder, default src"}}, "required": ["pattern"]}}},
    {"type": "function", "function": {"name": "read", "description": "Read lines start..end (1-based, at most 250 lines) of a file, numbered.",
        "parameters": {"type": "object", "properties": {"path": {"type": "string"}, "start": {"type": "integer"}, "end": {"type": "integer"}}, "required": ["path", "start", "end"]}}},
    {"type": "function", "function": {"name": "edit", "description": "Replace the exact text `old` (must occur once) with `new` in an existing file the task allows.",
        "parameters": {"type": "object", "properties": {"path": {"type": "string"}, "old": {"type": "string"}, "new": {"type": "string"}}, "required": ["path", "old", "new"]}}},
    {"type": "function", "function": {"name": "write", "description": "Create a NEW file the task allows with `content`. For a file over ~60 lines, write it in parts of at most ~60 lines: the first call creates it, then call again with append=true for each next part, in order.",
        "parameters": {"type": "object", "properties": {"path": {"type": "string"}, "content": {"type": "string"}, "append": {"type": "boolean"}}, "required": ["path", "content"]}}},
    {"type": "function", "function": {"name": "find", "description": "Where a symbol (function, type, field, enum value, macro; a name or Scope::name) is defined or declared: one line each, path:line kind and signature. Much cheaper than reading a header.",
        "parameters": {"type": "object", "properties": {"symbol": {"type": "string"}}, "required": ["symbol"]}}},
    {"type": "function", "function": {"name": "body", "description": "The full text of ONE definition by name (a function, struct/class with its fields, enum, macro), with the comment above it. Use it to see a type's exact fields or a function's exact signature.",
        "parameters": {"type": "object", "properties": {"symbol": {"type": "string"}, "path": {"type": "string", "description": "optional: narrows same-named definitions to one file"}}, "required": ["symbol"]}}},
    {"type": "function", "function": {"name": "outline", "description": "A file's symbols in order (line, kind, name and signature): find where to look before reading.",
        "parameters": {"type": "object", "properties": {"path": {"type": "string"}}, "required": ["path"]}}},
    {"type": "function", "function": {"name": "test", "description": "Build the game and run the task's test. Returns build errors or the test output. Limited runs.",
        "parameters": {"type": "object", "properties": {}}}},
    {"type": "function", "function": {"name": "done", "description": "Finish. Give a one-line summary of the change.",
        "parameters": {"type": "object", "properties": {"summary": {"type": "string"}}, "required": ["summary"]}}},
]

TEMPERATURE = 0.2
MAX_TOKENS = 6144
LOG_DELTA_CAP = 100000
TOOL_LOG_CAP = 60000
TOOL_CUT = 4000
TOOLS_SCHEMA = hashlib.sha256(json.dumps(TOOLS, sort_keys=True).encode()).hexdigest()[:16]


def file_sha(path, n=16):
    """(#4061) sha256 hex of the file bytes, first n digits; None on OSError."""
    try:
        return hashlib.sha256(open(path, "rb").read()).hexdigest()[:n]
    except OSError:
        return None


def quant_of(model):
    """(#4061) extract the quantisation string from the model name (e.g. q4_k_m)."""
    m = re.search(r"(?i)\b(?:iq\d+[a-z0-9_]*|q\d+[a-z0-9_]*)\b", model or "")
    return m.group(0).lower() if m else None


def rules_block(spec):
    """(#4061) extract the model-rules block from the spec (between start/end markers)."""
    m = re.search(r"<!-- model-rules:start -->(.*?)<!-- model-rules:end -->", spec, re.S)
    return m.group(1).strip() if m else ""


def sampling_params(env=None):
    """(#2972) the sampling the agent sends: temperature TEMPERATURE, unless LLM_SAMPLING holds a JSON object, whose
    keys (temperature, top_p, top_k, min_p, presence_penalty, ...) replace or add to it. The caller picks the settings
    for its model; invalid JSON or a non-object keeps the default."""
    env = os.environ if env is None else env
    params = {"temperature": TEMPERATURE}
    try:
        extra = json.loads(env.get("LLM_SAMPLING", ""))
    except ValueError:
        extra = None
    if isinstance(extra, dict):
        params.update(extra)
    return params


class Agent:
    def __init__(self, a):
        self.a = a
        self.task = json.load(open(f"{a.task}/task.json"))
        self.spec = open(f"{a.task}/spec.md").read()
        # (#2971) worker-rules.md: the tests the spec asks for must be in the change (STRICT_TESTS=0 turns it off)
        self.strict = os.environ.get("STRICT_TESTS", "1") != "0"
        # (#3943) the rules block worker.sh appends is harness text, not the spec asking for tests: drop it before extracting
        spec = self.spec
        try:
            rules = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "worker-rules.md"),
                         errors="replace").read().replace("\r", "")
            spec = spec.replace(rules.split("<!-- model-rules:start -->")[1].split("<!-- model-rules:end -->")[0].strip(), "")
        except (OSError, IndexError):
            pass
        named = sorted({m for m in re.findall(r"TEST(?:_F)?\((\w+),\s*(\w+)\)", spec) if m[1] != "Name"})
        scen = sorted({n for n in re.findall(r'SCENARIO\("([^"]+)"\)', spec) if n != "area/name"})
        self.req_tests = [(s, n) for s, n in named if not self.in_base(rf"TEST(_F)?\({s}, *{n}\)")]
        self.req_scen = [n for n in scen if not self.in_base(f'SCENARIO\\("{n}"')]
        self.wants_new = bool(self.req_tests or self.req_scen) or (
            not named and not scen and bool(re.search(r"TEST|SCENARIO|\bdef test_|unittest", spec)))
        self.stats = {"steps": 0, "tests": 0, "edits": 0, "edit_errors": 0, "out_of_scope": 0, "tool_errors": 0,
                      "prompt_tokens": 0, "completion_tokens": 0, "model_s": 0.0, "test_s": 0.0, "finished": False,
                      "summary": "", "stop": ""}
        self.log = open(f"{a.run}/transcript.jsonl", "a")
        self.reads = {}  # (#2777) path -> [(step, start, end)] of every read
        self._prev_msgs = None

    # ---------------------------------------------------------------- tools
    def t_grep(self, pattern, path="src"):
        p = subprocess.run(["grep", "-rnE", "--include=*.cpp", "--include=*.h", "--include=*.txt", "--include=*.glsl",
                            pattern, path or "src"], capture_output=True, text=True, errors="replace")
        lines = [l[:220] for l in p.stdout.splitlines()]
        return "\n".join(lines[:60]) + (f"\n[{len(lines)} matches, first 60 shown]" if len(lines) > 60 else "") or "no matches"

    # (#2777) Symbol lookups: the MCP code index Claude sessions use (rglib.py, mounted at /rg), over a ctags index of this
    # job's own checkout made before the run (run.sh: RG_CODE_ROOT=/run/rgidx, branch "job"). Line numbers are the base's:
    # after an edit to the same file they can be a few lines off.
    def _rg(self):
        if not hasattr(self, "_rglib"):
            self._rglib = None
            try:
                import sys
                sys.path.insert(0, "/rg")
                import rglib
                if os.path.exists(os.path.join(rglib.CODE_ROOT, "job.tags.json")):
                    self._rglib = rglib
            except Exception:
                pass
        return self._rglib

    @staticmethod
    def _fmt(d):
        if d.get("body") is not None:
            out = f"{d.get('at', '')} {d.get('kind', '')}\n{d['body']}"
            if d.get("note"): out += f"\n[{d['note']}]"
            if d.get("others"): out += "\nother definitions: " + "; ".join(d["others"])
            return out
        rows = d.get("matches") or d.get("symbols") or []
        out = "\n".join(rows) if rows else "not found"
        if d.get("did_you_mean"): out += "\ndid you mean: " + ", ".join(d["did_you_mean"])
        if d.get("note"): out += f"\n[{d['note']}]"
        return out

    def t_find(self, symbol):
        rg = self._rg()
        if not rg: return "find is unavailable in this run: use grep"
        return self._fmt(rg.code_find(symbol, "job", "", 15))

    def t_body(self, symbol, path=""):
        rg = self._rg()
        if not rg: return "body is unavailable in this run: use grep and read"
        return self._fmt(rg.code_body(symbol, "job", path or "", 150))

    def t_outline(self, path):
        rg = self._rg()
        if not rg: return "outline is unavailable in this run: use grep"
        return self._fmt(rg.code_outline(path, "job", "", 200))

    def t_read(self, path, start, end):
        start, end = max(1, int(start)), int(end)
        end = min(end, start + 249)
        # (#2777) Reading in circles: trim() shortens old reads, the model reads them again, and that pushes out the next
        # ones (one job read the same 5 headers 4-5 times each and spent its 60 steps without an edit). The third read of
        # a range already read is refused: what it needs is in the spec, or it should edit with what it has.
        key = os.path.normpath(path)
        seen = self.reads.setdefault(key, [])
        again = [s for (s, a, b) in seen if a <= start and end <= b]
        if len(again) >= 2:
            self.stats["reads_refused"] = self.stats.get("reads_refused", 0) + 1
            return (f"refused: you already read lines {start}-{end} of {path} {len(again)} times (steps "
                    f"{', '.join(map(str, again))}). Reading it again pushes other context out. Use the declarations "
                    f"the spec gives, and make the edit now (or read a different part).")
        seen.append((self.stats["steps"], start, end))
        with open(path, errors="replace", newline="") as f:
            lines = f.read().split("\n")
        part = lines[start - 1:end]
        return "\n".join(f"{start + i}\t{l.rstrip(chr(13))}" for i, l in enumerate(part)) + f"\n[{len(lines)} lines in file]"

    def t_edit(self, path, old, new):
        if os.path.normpath(path) not in [os.path.normpath(f) for f in self.task["files"]]:
            self.stats["out_of_scope"] += 1
            return f"refused: {path} is not one of the files this task allows ({', '.join(self.task['files'])})"
        if not os.path.exists(path):
            if old.strip():
                self.stats["edit_errors"] += 1
                return f"{path} doesn't exist: create it with write (in parts of ~60 lines for a long file)."
            return self.t_write(path, new)
        if not old:
            self.stats["edit_errors"] += 1
            return "edit failed: `old` is empty. Copy the exact lines to replace (read them first)."
        data = open(path, "rb").read().decode("utf-8", "replace")
        crlf = "\r\n" in data
        if crlf:
            old = old.replace("\r\n", "\n").replace("\n", "\r\n")
            new = new.replace("\r\n", "\n").replace("\n", "\r\n")
        n = data.count(old)
        if n != 1:
            self.stats["edit_errors"] += 1
            return f"edit failed: `old` occurs {n} times (it must occur exactly once). Read the lines and copy them exactly."
        open(path, "wb").write(data.replace(old, new, 1).encode("utf-8"))
        self.stats["edits"] += 1
        return "ok"

    def t_write(self, path, content, append=False):
        """A new file (#2214: the pilot's 130-line scenario never got written in one edit call). Appending is allowed
        only to a file this run created, so existing files still go through edit."""
        if os.path.normpath(path) not in [os.path.normpath(f) for f in self.task["files"]]:
            self.stats["out_of_scope"] += 1
            return f"refused: {path} is not one of the files this task allows ({', '.join(self.task['files'])})"
        created = self.stats.setdefault("created", [])
        if os.path.exists(path) and path not in created:
            self.stats["edit_errors"] += 1
            return f"{path} already exists: change it with edit."
        if append and path not in created:
            self.stats["edit_errors"] += 1
            return "append=true needs a file you created with write first."
        if not content.strip():
            self.stats["edit_errors"] += 1
            return "write failed: `content` is empty."
        os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
        with open(path, "a" if append else "w", newline="") as f:
            f.write(content if content.endswith("\n") else content + "\n")
        if path not in created:
            created.append(path)
        self.stats["edits"] += 1
        n = sum(1 for _ in open(path, errors="replace"))
        return f"{'appended' if append else 'created'}: {path} now has {n} lines"

    @staticmethod
    def in_base(pattern):
        """(#2971) the extended regex is already in the base commit (a fix job edits that test, it doesn't add it)."""
        return subprocess.run(["git", "grep", "-qE", pattern, "HEAD", "--", "src", "tests", "tools"],
                              capture_output=True).returncode == 0

    def missing_tests(self):
        """(#2971) what the spec asks for that the change doesn't add yet ([] when strict is off)."""
        if not self.strict:
            return []
        subprocess.run(["git", "add", "-N", "--", "."], capture_output=True)
        diff = subprocess.run(["git", "diff", "HEAD"], capture_output=True, text=True, errors="replace").stdout
        added = [l for l in diff.splitlines() if l.startswith("+") and not l.startswith("+++")]
        miss = [f"TEST({s}, {n})" for s, n in self.req_tests
                if not any(re.search(rf"TEST(_F)?\({s},\s*{n}\)", l) for l in added)]
        miss += [f'SCENARIO("{n}")' for n in self.req_scen if not any(f'SCENARIO("{n}"' in l for l in added)]
        if self.wants_new and not miss and not any(re.search(r"TEST(_F)?\(|SCENARIO\(|def test_", l) for l in added):
            miss.append("at least one new test (the spec asks for tests; the existing ones passing is not enough)")
        return miss

    def t_test(self):
        if self.stats["tests"] >= self.a.max_tests:
            return f"no test runs left ({self.a.max_tests} used): call done."
        self.stats["tests"] += 1
        t0 = time.time()
        p = subprocess.run(["bash", "/bench/testcmd.sh", f"test-{self.stats['tests']}"], capture_output=True, text=True, errors="replace")
        self.stats["test_s"] += time.time() - t0
        out = (p.stdout + p.stderr)[-3500:]
        if p.returncode == 0 and (miss := self.missing_tests()):
            return (f"FAIL (run {self.stats['tests']} of {self.a.max_tests}): the test command passes, but the tests the "
                    f"spec asks for are not in your change yet: missing {'; '.join(miss)}. Write them as the spec "
                    f"describes, then test again.\n{out}")
        return f"{'PASS' if p.returncode == 0 else 'FAIL'} (run {self.stats['tests']} of {self.a.max_tests})\n{out}"

    # ---------------------------------------------------------------- model
    def log_call(self, messages):
        rec = {"step": self.stats["steps"], "tools_schema": TOOLS_SCHEMA,
               "messages_sha256": hashlib.sha256(json.dumps(messages).encode()).hexdigest()}
        prev = self._prev_msgs
        full = prev is None
        if full:
            rec["delta"] = messages
        else:
            rec["delta"] = [{"i": i, "m": m} for i, m in enumerate(messages)
                            if i >= len(prev) or m != prev[i]]
        if len(json.dumps(rec["delta"])) > LOG_DELTA_CAP:
            rec["truncated"] = True
            logged = json.loads(json.dumps(rec["delta"]))  # deep copy: never cut the live messages
            for d in logged:
                m = d if full else d["m"]  # first call: raw message; later: {"i","m"} dict
                c = m.get("content")
                if isinstance(c, str) and len(c) > TOOL_CUT:
                    sha = hashlib.sha256(c.encode()).hexdigest()
                    m["content"] = c[:TOOL_CUT] + f"\n[log truncated: {len(c)} chars, sha256 {sha}]"
            rec["delta"] = logged
        self.log.write(json.dumps(rec) + "\n")
        self._prev_msgs = json.loads(json.dumps(messages))  # deep copy so later edits show in the delta

    def tool_rec(self, name, args, out):
        """(#4061) build a tool-call transcript record, truncating very large outputs."""
        sha = hashlib.sha256(out.encode()).hexdigest()
        rec = {"step": self.stats["steps"], "tool": name, "args": args, "out": out, "out_len": len(out), "out_sha256": sha, "t": time.time()}
        if len(out) > TOOL_LOG_CAP:
            rec["truncated"] = True
            rec["out"] = out[:TOOL_CUT] + f"\n[log truncated: {len(out)} chars, sha256 {sha}]"
        return rec

    def prompt_version(self):
        """(#4061) identify the prompt version (invariants block + agent file hash + base commit)."""
        block = rules_block(self.spec)
        return {"mini_agent": file_sha(__file__), "invariants": hashlib.sha256(block.encode()).hexdigest()[:16] if block else None, "base": self.task.get("base")}

    def chat(self, messages):
        self.log_call(messages)
        # 6144: room for a ~60-line write or edit plus the model's thinking (2048 cut long tool calls off, #2214)
        body = {**sampling_params(), "model": self.a.model, "messages": messages, "tools": TOOLS, "max_tokens": MAX_TOKENS}
        if self.a.no_think:
            body["chat_template_kwargs"] = {"enable_thinking": False}
        req = urllib.request.Request(f"{self.a.api}/chat/completions", json.dumps(body).encode(),
                                     {"Content-Type": "application/json",
                                      "Authorization": f"Bearer {os.environ.get('LLM_API_KEY', 'x')}"})
        t0 = time.time()
        with urllib.request.urlopen(req, timeout=600) as r:
            j = json.load(r)
        self.stats["model_s"] += time.time() - t0
        u = j.get("usage", {})
        self.stats["prompt_tokens"] += u.get("prompt_tokens", 0)
        self.stats["completion_tokens"] += u.get("completion_tokens", 0)
        # (#2810) per-call times and tokens for the transcript (Langfuse traces); not sent back to the model
        self.last_call = {"t0": t0, "t1": time.time(), "usage": {k: u.get(k, 0) for k in ("prompt_tokens", "completion_tokens")},
                          "messages": len(messages)}
        msg = j["choices"][0]["message"]
        if j["choices"][0].get("finish_reason") == "length":
            self.stats["cut_off"] = self.stats.get("cut_off", 0) + 1
            msg["_cut_off"] = True
        return msg

    def chat_fit(self, messages):
        """chat(), but a prompt over the slot's context (llama.cpp: HTTP 400 "exceeds the available context size",
        #2926) is trimmed to half the budget and sent once more, instead of ending the job."""
        try:
            return self.chat(messages)
        except urllib.error.HTTPError as e:
            body = e.read().decode("utf-8", "replace") if e.fp else ""
            if e.code != 400 or "exceeds the available context" not in body:
                raise
            self.stats["ctx_retries"] = self.stats.get("ctx_retries", 0) + 1
            self.trim(messages, self.a.ctx_chars // 2)
            return self.chat(messages)

    def trim(self, messages, budget_chars):
        """Keep the conversation under the slot's context: shorten the oldest tool results first. Only when over the
        budget, and then down to 60 % of it in one go: every edit to an early message makes llama.cpp re-process the
        prompt from there (hybrid Qwen models restore from context checkpoints), so rare large cuts keep the cache."""
        size = lambda: sum(len(json.dumps(m)) for m in messages)
        if size() <= budget_chars:
            return
        i = 2
        while size() > 0.6 * budget_chars and i < len(messages) - 4:
            m = messages[i]
            if m["role"] == "tool" and len(m["content"]) > 200:
                # (#2777) say what was dropped, so the model knows it read this and doesn't take the stub for the file
                m["content"] = m["content"][:120] + "\n[older output trimmed to save context: rely on the spec and your notes, don't re-read it all]"
            elif m["role"] == "assistant" and m.get("tool_calls"):
                for c in m["tool_calls"]:
                    fn = c.get("function", {})
                    if len(fn.get("arguments", "")) > 400:
                        fn["arguments"] = json.dumps({"_trimmed": "older tool call arguments trimmed to save context; the change is in the file"})
            i += 1

    def run(self):
        files = ", ".join(self.task["files"])
        user = (f"{self.spec}\n\nFiles you may edit: {files}\nThe test: {self.task['test_cmd']} "
                f"(already in the tree; the `test` tool builds and runs it).")
        if self.strict and (self.req_tests or self.req_scen or self.wants_new):
            user += ("\nThe change passes only when the tests this spec asks for are in your change and pass; "
                     "the existing tests passing is not enough.")
        messages = [{"role": "system", "content": SYSTEM}, {"role": "user", "content": user}]
        tools = {"find": self.t_find, "body": self.t_body, "outline": self.t_outline, "grep": self.t_grep, "read": self.t_read, "edit": self.t_edit, "write": self.t_write, "test": self.t_test}
        while self.stats["steps"] < self.a.max_steps:
            self.stats["steps"] += 1
            if self.stats["steps"] == 21 and self.stats["edits"] == 0:
                # (#2777) the no_change jobs of 2026-11-30 were still reading at step 60; most passing jobs edit by step 15
                messages.append({"role": "user", "content": (
                    f"20 steps and no change yet ({self.a.max_steps - 20} left). Stop exploring: the spec gives the "
                    "declarations you need. Make the edit now (a new file: write, in parts of ~60 lines), then call test.")})
            if self.a.max_steps - self.stats["steps"] == 15 and self.stats["tests"] == 0:
                # (#2214) a nudge before the step cap: make the change and test it, rather than keep reading
                messages.append({"role": "user", "content": (
                    "15 steps left. Call test now." if self.stats["edits"] else
                    "15 steps left and no change made yet: make the edit now (a new file: write, in parts of ~60 "
                    "lines), then call test.")})
            self.trim(messages, self.a.ctx_chars)
            try:
                msg = self.chat_fit(messages)
            except Exception as e:
                self.stats["stop"] = f"model error: {e}"
                break
            messages.append({k: v for k, v in msg.items() if k in ("role", "content", "tool_calls") and v})
            self.log.write(json.dumps({"step": self.stats["steps"], "assistant": msg, "call": getattr(self, "last_call", None)}) + "\n")
            calls = msg.get("tool_calls") or []
            if msg.get("_cut_off"):
                # a reply over max_tokens: its tool call is incomplete, so don't run it (and don't keep it, or the
                # chat template expects a tool result for it)
                messages[-1].pop("tool_calls", None)
                messages[-1]["content"] = messages[-1].get("content") or "(reply cut off)"
                messages.append({"role": "user", "content": (
                    "Your last reply was cut off (too long), so its tool call did not run. Send smaller pieces: write a "
                    "new file in parts of ~60 lines (append=true after the first), and keep each edit to a few lines.")})
                continue
            if not calls:
                messages.append({"role": "user", "content": "Use the tools: continue, or call done."})
                continue
            for c in calls:
                name = c["function"]["name"]
                try:
                    args = json.loads(c["function"].get("arguments") or "{}")
                except json.JSONDecodeError:
                    args = None
                if name in ("read", "grep", "outline") and self.stats["steps"] > 30 and self.stats["edits"] == 0:
                    # (#2777) the step-21 nudge alone did not stop the f1-world retest: it re-read the same headers
                    # until step 60. Past step 30 with no edit, only the short lookups and the edit tools answer.
                    self.stats["reads_refused"] = self.stats.get("reads_refused", 0) + 1
                    messages.append({"role": "tool", "tool_call_id": c.get("id", name), "content": (
                        "refused: 30 steps without an edit. No more reading until you change something: make the edit "
                        "the spec asks for now (edit, or write for a new file). For one exact declaration use "
                        "body(name) or find(name).")})
                    continue
                if name == "done":
                    # (#2214) a change is not done before its test ran: the pilot's worst job edited for 60 steps and
                    # never tested, so it had nothing to fix from
                    # (#2214) nor before any change: three pilot chunks stopped with no edit at all. After 3 refusals
                    # done is accepted (the model may truly be stuck; the session sees no_change and re-specs).
                    miss = self.missing_tests() if self.stats["edits"] else []
                    if (self.stats["edits"] == 0 or self.stats["tests"] == 0 or miss) and self.stats.get("done_refused", 0) < 3:
                        self.stats["done_refused"] = self.stats.get("done_refused", 0) + 1
                        why = ("you haven't changed anything yet. Make the change the spec asks for (edit, or write for "
                               "a new file), then call test." if self.stats["edits"] == 0 else
                               f"the tests the spec asks for are missing: {'; '.join(miss)}. Write them, then call test." if miss else
                               "you changed files but never ran the test. Call test, fix what fails, then done.")
                        messages.append({"role": "tool", "tool_call_id": c.get("id", name), "content": f"Not done yet: {why}"})
                        continue
                    self.stats["finished"], self.stats["summary"] = True, (args or {}).get("summary", "")
                    self.stats["stop"] = "done"
                    break
                try:
                    out = tools[name](**args) if args is not None else "bad arguments: send valid JSON"
                except Exception as e:
                    self.stats["tool_errors"] += 1
                    out = f"tool error: {e}"
                self.log.write(json.dumps(self.tool_rec(name, args, out)) + "\n")
                messages.append({"role": "tool", "tool_call_id": c.get("id", name), "content": out})
            if self.stats["finished"]:
                break
        else:
            self.stats["stop"] = "max steps"
        if self.strict:   # (#2971) the strict verdict: the test passes AND nothing is missing here
            self.stats["missing_tests"] = self.missing_tests()
        self.stats["meta"] = {"prompt_version": self.prompt_version(), "model": self.a.model, "quant": quant_of(self.a.model), "host": self.a.api,
                              "sampling": {**sampling_params(), "max_tokens": MAX_TOKENS, "no_think": self.a.no_think},
                              "caps": {"max_steps": self.a.max_steps, "max_tests": self.a.max_tests, "ctx_chars": self.a.ctx_chars},
                              "tools_schema": TOOLS_SCHEMA}
        json.dump(self.stats, open(f"{self.a.run}/agent.json", "w"), indent=2)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--task", default="/task"); p.add_argument("--run", default="/run")
    p.add_argument("--api", required=True); p.add_argument("--model", default="local")
    p.add_argument("--max-tests", type=int, default=4); p.add_argument("--max-steps", type=int, default=60)
    p.add_argument("--ctx-chars", type=int, default=80000, help="conversation budget in characters (~4 per token)")
    p.add_argument("--no-think", action="store_true", default=True)
    Agent(p.parse_args()).run()
