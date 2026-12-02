#!/usr/bin/env python3
"""Upload one local-model run to Langfuse (#2810), so each step of what the model did can be read per session.

    lf_upload.py <run dir> [<run dir> ...]       (run.sh calls it at the end of every run; also for a backfill)

A run (~/llm/bench/runs/<time>-<task>-<label>) becomes one trace: session = the Claude session that sent the
code_worker job (job.json `session`), or `bench:<label>` for a benchmark run. Each model call is a generation (what it
was shown since its last call, its reply and tool calls, tokens, time); each tool call is a span under it (args,
output). Langfuse v4 takes traces only over OpenTelemetry, so this posts OTLP/JSON to /api/public/otel/v1/traces.
Ids derive from the run's name, so uploading a run again replaces it. Keys and host:
~/langfuse-stack/secrets/project-keys.env. Standard library only (runs on the host, not in the job container)."""
import base64, hashlib, json, os, re, sys, time, urllib.request
from datetime import datetime, timezone

HOME = os.path.expanduser("~")
BENCH, JOBS = f"{HOME}/llm/bench", f"{HOME}/llm/jobs"


def env():
    e = {}
    with open(f"{HOME}/langfuse-stack/secrets/project-keys.env") as f:
        for line in f:
            k, _, v = line.strip().partition("=")
            if k: e[k] = v
    return e


def iso(t):
    return datetime.fromtimestamp(t, timezone.utc).isoformat().replace("+00:00", "Z")


def load(path, default=None):
    try:
        with open(path) as f:
            return json.load(f)
    except (OSError, ValueError):
        return default


def served_model(e):
    """The model llama.cpp serves now (right after a run, the one the run used)."""
    try:
        key = open(f"{HOME}/llm/secrets/api-key").read().strip()
        req = urllib.request.Request("http://192.168.4.29:8095/v1/models", headers={"Authorization": f"Bearer {key}"})
        with urllib.request.urlopen(req, timeout=5) as r:
            return os.path.basename(json.load(r)["data"][0]["id"])
    except Exception:
        return None


def run_meta(run):
    """(trace name, session, user, input, task kind) for a run folder."""
    name = os.path.basename(run.rstrip("/"))
    m = re.match(r"(\d{8}-\d{6})-(.+)$", name)
    start = time.mktime(time.strptime(m.group(1), "%Y%m%d-%H%M%S")) if m else os.path.getmtime(run)
    rest = m.group(2) if m else name
    # <task>-<label>, and both may contain '-': a code_worker run is job-<id>-job; a benchmark run starts with the
    # longest task folder name that matches
    if rest.startswith("job-") and rest.endswith("-job"):
        tid, label = rest[:-4], "job"
    else:
        tasks = [t for t in os.listdir(f"{BENCH}/tasks") if rest.startswith(t + "-")]
        tid = max(tasks, key=len) if tasks else rest
        label = rest[len(tid) + 1:] or "?"
    jm = re.match(r"job-(.+)$", tid)
    if jm and os.path.isdir(f"{JOBS}/{jm.group(1)}"):
        jid = jm.group(1)
        job = load(f"{JOBS}/{jid}/job.json", {})
        res = load(f"{JOBS}/{jid}/result.json", {})
        inp = {"spec": job.get("spec"), "files": job.get("files"), "base": job.get("base"), "test_cmd": job.get("test_cmd")}
        out = {k: res.get(k) for k in ("status", "summary", "next", "lines_changed", "rounds", "steps", "diff")}
        return (job.get("name") or jid, session_id(job.get("session") or job.get("user") or "code_worker"), job.get("user"), inp, out,
                ["code_worker"] + ([f"batch:{job['batch']}"] if job.get("batch") else []), start, jid)
    task = load(f"{BENCH}/tasks/{tid}/task.json", {})
    try:
        spec = open(f"{BENCH}/tasks/{tid}/spec.md").read()
    except OSError:
        spec = None
    row = {}
    try:
        for line in open(f"{BENCH}/results.jsonl"):
            if f'"run":"{name}"' in line.replace(" ", ""):
                row = json.loads(line)
    except OSError:
        pass
    out = {k: row.get(k) for k in ("pass", "hidden_pass", "rounds", "steps", "wall_s", "gen_tok_s", "lines_changed")}
    return (tid, f"bench:{label}", "bench", {"spec": spec, "files": task.get("files"), "subject": task.get("subject")}, out,
            ["bench", label], start, None)


def hexid(s, n):
    return hashlib.sha256(s.encode()).hexdigest()[:n]


def session_id(s):
    """(#2945) Langfuse's sessions list leaves out an id with '/': 'UI/UX and Adventure' -> 'UI-UX and Adventure'."""
    return (s or "").replace("/", "-")


def ns(t):
    return str(int(t * 1e9))


def attrs(d):
    """OTLP attributes; Langfuse reads JSON strings for input/output/metadata."""
    out = []
    for k, v in d.items():
        if v is None:
            continue
        if isinstance(v, bool):
            out.append({"key": k, "value": {"boolValue": v}})
        elif isinstance(v, int):
            out.append({"key": k, "value": {"intValue": str(v)}})
        elif isinstance(v, list) and all(isinstance(x, str) for x in v):
            out.append({"key": k, "value": {"arrayValue": {"values": [{"stringValue": x} for x in v]}}})
        else:
            out.append({"key": k, "value": {"stringValue": v if isinstance(v, str) else json.dumps(v)}})
    return out


def spans(run, model):
    """The run as OTLP spans: a root span (the trace: session, input, output), a generation per model call, a span
    per tool call under the call that asked for it."""
    name = os.path.basename(run.rstrip("/"))
    tname, session, user, inp, out, tags, start, jid = run_meta(run)
    agent = load(f"{run}/agent.json", {})
    lines = []
    try:
        with open(f"{run}/transcript.jsonl") as f:
            lines = [json.loads(l) for l in f if l.strip()]
    except OSError:
        pass
    tid, root = hexid(name, 32), hexid(name + "/root", 16)
    res, seen, gen, clock = [], [], root, start   # seen: tool results since the last model call (what it reads next)
    for l in lines:
        if "assistant" in l:
            call = l.get("call") or {}
            t0, t1 = call.get("t0") or clock, call.get("t1") or clock + 1
            msg = l["assistant"]
            gen = hexid(f"{name}/g{l['step']}", 16)
            usage = call.get("usage") or {}
            res.append({"traceId": tid, "spanId": gen, "parentSpanId": root, "name": f"step {l['step']}",
                        "startTimeUnixNano": ns(t0), "endTimeUnixNano": ns(t1), "attributes": attrs({
                            "langfuse.observation.type": "generation",
                            "langfuse.observation.model.name": model,
                            "langfuse.observation.input": seen or None,
                            "langfuse.observation.output": {
                                "content": msg.get("content") or None, "reasoning": msg.get("reasoning_content") or None,
                                "tool_calls": [{"name": c["function"]["name"], "arguments": c["function"].get("arguments")}
                                               for c in (msg.get("tool_calls") or [])] or None},
                            "gen_ai.usage.input_tokens": usage.get("prompt_tokens") if usage else None,
                            "gen_ai.usage.output_tokens": usage.get("completion_tokens") if usage else None,
                            "langfuse.observation.level": "WARNING" if msg.get("_cut_off") else None,
                            "langfuse.observation.metadata.messages_in_context": call.get("messages")})})
            seen, clock = [], t1
        elif "tool" in l:
            t = max(l.get("t") or clock + 0.5, clock)
            o = l.get("out")
            refused = isinstance(o, str) and (o.startswith("refused") or o.startswith("tool error"))
            res.append({"traceId": tid, "spanId": hexid(f"{name}/t{l['step']}/{len(seen)}", 16), "parentSpanId": gen,
                        "name": l["tool"], "startTimeUnixNano": ns(clock), "endTimeUnixNano": ns(t),
                        "attributes": attrs({"langfuse.observation.type": "tool",
                                             "langfuse.observation.input": l.get("args"),
                                             "langfuse.observation.output": o,
                                             "langfuse.observation.level": "WARNING" if refused else None})})
            seen.append({"tool": l["tool"], "args": l.get("args"), "out": (o or "")[:1500] if isinstance(o, str) else o})
            clock = t
    # Langfuse v4 keys sessions, users and trace names per span (its SDKs propagate them to every span)
    every = attrs({"langfuse.session.id": session, "langfuse.user.id": user, "langfuse.trace.name": tname})
    for s in res:
        s["attributes"] += every
    res.insert(0, {"traceId": tid, "spanId": root, "name": tname, "startTimeUnixNano": ns(start),
                   "endTimeUnixNano": ns(max(clock, start + 1)), "attributes": attrs({
                       "langfuse.trace.name": tname, "langfuse.session.id": session, "langfuse.user.id": user,
                       "langfuse.trace.input": inp, "langfuse.trace.output": out,
                       "langfuse.trace.tags": tags + ([model] if model else []),
                       "langfuse.observation.input": inp, "langfuse.observation.output": out,
                       "langfuse.trace.metadata.run": name, "langfuse.trace.metadata.job": jid,
                       "langfuse.trace.metadata.model": model, "langfuse.trace.metadata.agent": agent})})
    return res


def post(e, batch):
    auth = base64.b64encode(f"{e['LANGFUSE_PUBLIC_KEY']}:{e['LANGFUSE_SECRET_KEY']}".encode()).decode()
    body = {"resourceSpans": [{"resource": {"attributes": attrs({"service.name": "llm-bench"})},
                               "scopeSpans": [{"scope": {"name": "lf_upload"}, "spans": batch}]}]}
    req = urllib.request.Request(f"{e['LANGFUSE_HOST']}/api/public/otel/v1/traces", json.dumps(body).encode(),
                                 {"Content-Type": "application/json", "Authorization": f"Basic {auth}"})
    with urllib.request.urlopen(req, timeout=30) as r:
        return r.status


def delete_trace(e, name):
    auth = base64.b64encode(f"{e['LANGFUSE_PUBLIC_KEY']}:{e['LANGFUSE_SECRET_KEY']}".encode()).decode()
    req = urllib.request.Request(f"{e['LANGFUSE_HOST']}/api/public/traces/{hexid(name, 32)}", method="DELETE",
                                 headers={"Authorization": f"Basic {auth}"})
    try:
        urllib.request.urlopen(req, timeout=30)
    except Exception:
        pass


def main():
    # Langfuse v4 appends spans (a second upload of a run duplicates it): each run is sent once and marked;
    # --force deletes the run's trace first and sends it again
    args = sys.argv[1:]
    force = "--force" in args
    e = env()
    model = os.environ.get("LF_MODEL") or served_model(e)
    for run in [a for a in args if a != "--force"]:
        mark = os.path.join(run, ".lf_uploaded")
        if os.path.exists(mark) and not force:
            print(f"{os.path.basename(run)}: already uploaded (--force to resend)")
            continue
        if force:
            delete_trace(e, os.path.basename(run.rstrip("/")))
            time.sleep(90)   # the delete runs in Langfuse's worker: ~75 s measured (2026-12-01)
        sp = spans(run, model)
        batch, size, codes = [], 0, set()
        for s in sp:
            n = len(json.dumps(s))
            if batch and size + n > 2_500_000:
                codes.add(post(e, batch)); batch, size = [], 0
            batch.append(s); size += n
        if batch:
            codes.add(post(e, batch))
        if codes == {200}:
            open(mark, "w").write(iso(time.time()) + "\n")
        print(f"{os.path.basename(run)}: {len(sp)} spans, HTTP {sorted(codes)}")


if __name__ == "__main__":
    main()
