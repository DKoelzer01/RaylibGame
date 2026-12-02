#!/usr/bin/env python3
"""Session watcher, server half (#2951 part 3). Runs on deweyserver from cron every 5 minutes, no root, no model:
writes ~/srv/raylibgame/watcher/outbox.json (served on :8787) with what could wake an idle session:
  - jobs:   code_worker jobs that finished in the last 6 hours (id, name, session, status, finished)
  - queues: per area, the first open items of docs/queues/<area>.txt on staging (open = issue open and not labelled
            `fixed in open PR`), as {"n": issue, "line": queue line}
Which sessions are idle is known only on the PC: tools/coord/waker.ps1 joins this file with `claude agents --json`.
  python3 tools/watcher/watcher.py [--out PATH] [--jobs DIR]      env GH_TOKEN_FILE (default the CI fetch token)
"""
import argparse, base64, json, os, re, time, urllib.request, urllib.error

REPO = os.environ.get("REPO", "DKoelzer01/RaylibGame")
API = "https://api.github.com"
FIXED = "fixed in open PR"
MAX_ITEMS = 3      # open items listed per area
MAX_LOOKUPS = 6    # issue lookups per area (each is a REST call)
JOB_HOURS = 6


def gh(path, token):
    r = urllib.request.Request(API + path, headers={
        "Authorization": "Bearer " + token, "Accept": "application/vnd.github+json", "User-Agent": "rg-watcher"})
    with urllib.request.urlopen(r, timeout=20) as f:
        return json.loads(f.read())


def finished_jobs(jobs_dir, now):
    """Jobs with a result.json (or an error status) written in the last JOB_HOURS hours."""
    out = []
    try:
        names = os.listdir(jobs_dir)
    except OSError:
        return out
    for d in names:
        p = os.path.join(jobs_dir, d)
        if not re.match(r"^\d{8}-\d{9}-[0-9a-f]{4}$", d) or not os.path.isdir(p):
            continue
        res, st = os.path.join(p, "result.json"), os.path.join(p, "status.json")
        try:
            if os.path.exists(res):
                at, status = os.path.getmtime(res), json.load(open(res)).get("status", "done")
            elif os.path.exists(st) and json.load(open(st)).get("state") == "error":
                at, status = os.path.getmtime(st), "error"
            else:
                continue
            if now - at > JOB_HOURS * 3600:
                continue
            job = json.load(open(os.path.join(p, "job.json")))
        except (OSError, ValueError):
            continue
        out.append({"id": d, "name": job.get("name", ""), "session": job.get("session", ""), "status": status,
                    "batch": job.get("batch", ""), "finished": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(at))})
    out.sort(key=lambda j: j["finished"])
    return out


def open_items(text, is_open):
    """The first MAX_ITEMS queue lines whose issue is open; lines marked "(blocked" are skipped (as the stop guard does)."""
    items, looked = [], 0
    for line in text.splitlines():
        m = re.match(r"^\s*#(\d+)\b", line)
        if not m or "(blocked" in line:
            continue
        if looked >= MAX_LOOKUPS or len(items) >= MAX_ITEMS:
            break
        looked += 1
        if is_open(int(m.group(1))):
            items.append({"n": int(m.group(1)), "line": line.strip()})
    return items


def queues(token):
    out = {}
    listing = gh("/repos/%s/contents/docs/queues?ref=staging" % REPO, token)
    cache = {}

    def is_open(n):
        if n not in cache:
            try:
                i = gh("/repos/%s/issues/%d" % (REPO, n), token)
                cache[n] = i.get("state") == "open" and FIXED not in {l["name"] for l in i.get("labels", [])}
            except (urllib.error.URLError, ValueError):
                cache[n] = False
        return cache[n]

    for f in listing:
        name = f.get("name", "")
        if not name.endswith(".txt") or name == "areas.txt":
            continue
        body = gh("/repos/%s/contents/docs/queues/%s?ref=staging" % (REPO, name), token)
        text = base64.b64decode(body.get("content", "")).decode("utf-8", "replace")
        out[name[:-4]] = open_items(text, is_open)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.expanduser("~/srv/raylibgame/watcher/outbox.json"))
    ap.add_argument("--jobs", default=os.path.expanduser("~/llm/jobs"))
    a = ap.parse_args()
    token = open(os.path.expanduser(os.environ.get("GH_TOKEN_FILE", "~/.config/raylibgame/gh-actions-token"))).read().strip()
    now = time.time()
    doc = {"at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(now)), "jobs": finished_jobs(a.jobs, now)}
    try:
        doc["queues"] = queues(token)
    except (urllib.error.URLError, ValueError) as e:
        doc["queues"], doc["error"] = {}, "queues: %s" % e
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    with open(a.out + ".tmp", "w") as f:
        json.dump(doc, f, indent=1)
    os.replace(a.out + ".tmp", a.out)


if __name__ == "__main__":
    main()
