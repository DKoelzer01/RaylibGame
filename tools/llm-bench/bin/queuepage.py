"""code_worker queue page (#2939): queued, planning and running jobs plus the last finished ones, written each minute by planjobs.py to ~/srv/raylibgame/code-worker/queue.json and queue.html."""

import hashlib
import html
import json
import os
import re
from datetime import datetime, timezone


def trace_url(run):
    """Return trace URL for run, or empty string if run is empty."""
    return "" if not run else "http://192.168.4.29:3040/project/local-model/traces/" + hashlib.sha256(run.encode()).hexdigest()[:32]


def run_name(jobdir):
    """Read run name from jobdir/run.log. Return empty string if missing or invalid."""
    last_run = ""
    try:
        with open(f"{jobdir}/run.log", "r") as f:
            for line in f:
                if line.startswith('{"time"'):
                    try:
                        data = json.loads(line)
                        last_run = data.get("run", "")
                    except (json.JSONDecodeError, ValueError):
                        continue
    except (FileNotFoundError, OSError):
        pass
    return last_run


def collect(J, now):
    """Collect job data from directory J, return dict with updated, active, and recent."""
    rows = []
    for name in sorted(os.listdir(J)):
        job_path = f"{J}/{name}/job.json"
        if not os.path.isfile(job_path):
            continue
        try:
            job = json.load(open(job_path, "r"))
        except (ValueError, OSError, json.JSONDecodeError):
            continue

        try:
            st = json.load(open(f"{J}/{name}/status.json", "r"))
        except (ValueError, OSError, json.JSONDecodeError):
            st = {}

        try:
            res = json.load(open(f"{J}/{name}/result.json", "r"))
        except (ValueError, OSError, json.JSONDecodeError):
            res = None

        created = job.get("created", "")
        created_dt = None
        if created:
            try:
                created_dt = datetime.strptime(created, "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=timezone.utc)
            except ValueError:
                pass

        children = job.get("children") or []
        chunks_done = 0
        for child_id in children:
            if os.path.isfile(f"{J}/{child_id}/result.json"):
                chunks_done += 1

        lane_match = re.search(r"lane (\d)", st.get("message", ""))
        lane = int(lane_match.group(1)) if lane_match else None

        wait_s = None
        if created_dt:
            wait_s = int((now - created_dt).total_seconds())

        run = run_name(f"{J}/{name}")
        trace = trace_url(run) if st.get("state") == "done" else ""

        row = {
            "id": name,
            "session": job.get("session", ""),
            "name": job.get("name", ""),
            "plan": job.get("plan", "off"),
            "planned": job.get("planned", ""),
            "parent": job.get("parent", ""),
            "batch": job.get("batch") or "",
            "state": st.get("state", "queued"),
            "message": st.get("message", ""),
            "created": job.get("created", ""),
            "status": (res or {}).get("status", ""),
            "wall_s": (res or {}).get("wall_s"),
            "chunks": len(children),
            "chunks_done": chunks_done,
            "lane": lane,
            "wait_s": wait_s,
            "trace": trace,
        }
        rows.append(row)

    active = [r for r in rows if r["state"] in ("queued", "planning", "running")]
    done_rows = [r for r in rows if r["state"] in ("done", "error")]
    done_rows.sort(key=lambda r: r["id"])
    recent = [done_rows[-1 - i] for i in range(20) if i < len(done_rows)]

    return {
        "updated": now.strftime("%Y-%m-%dT%H:%M:%SZ"),
        "active": active,
        "recent": recent,
    }


def render(q):
    """Render queue page as HTML string."""
    active_rows = q["active"]
    recent_rows = q["recent"]

    active_table = ""
    if active_rows:
        active_table = """
        <table>
            <tr><th>job</th><th>session</th><th>name</th><th>plan</th><th>state</th><th>lane</th><th>waited</th><th>chunks</th><th>message</th></tr>
            """
        for row in active_rows:
            waited = ""
            if row["wait_s"] is not None:
                m = row["wait_s"] // 60
                s = row["wait_s"] % 60
                waited = f"{m}m {s}s" if m > 0 else f"{s}s"

            chunks_str = ""
            if row["chunks"] > 0:
                chunks_str = f"{row['chunks_done']}/{row['chunks']}"

            parent_indent = "&nbsp;&nbsp;↳ " if row["parent"] else ""

            if row["parent"]:
                active_table += f"""
                <tr class="chunk">
                    <td>{parent_indent}{html.escape(row['id'])}</td>
                    <td>{html.escape(row['session'])}</td>
                    <td>{html.escape(row['name'])}</td>
                    <td>{html.escape(row['plan'])}</td>
                    <td>{html.escape(row['state'])}</td>
                    <td>{html.escape(str(row['lane'])) if row['lane'] is not None else ''}</td>
                    <td>{html.escape(waited)}</td>
                    <td>{html.escape(chunks_str)}</td>
                    <td>{html.escape(row['message'])}</td>
                </tr>
                """
            else:
                active_table += f"""
                <tr>
                    <td>{parent_indent}{html.escape(row['id'])}</td>
                    <td>{html.escape(row['session'])}</td>
                    <td>{html.escape(row['name'])}</td>
                    <td>{html.escape(row['plan'])}</td>
                    <td>{html.escape(row['state'])}</td>
                    <td>{html.escape(str(row['lane'])) if row['lane'] is not None else ''}</td>
                    <td>{html.escape(waited)}</td>
                    <td>{html.escape(chunks_str)}</td>
                    <td>{html.escape(row['message'])}</td>
                </tr>
                """

    recent_table = ""
    if recent_rows:
        recent_table = """
        <table>
            <tr><th>job</th><th>session</th><th>name</th><th>status</th><th>wall s</th><th>trace</th></tr>
            """
        for row in recent_rows:
            wall_s = ""
            if row["wall_s"] is not None:
                wall_s = str(row["wall_s"])

            trace_html = ""
            if row["trace"]:
                trace_html = f'<a href="{html.escape(row["trace"])}">trace</a>'

            recent_table += f"""
            <tr>
                <td>{html.escape(row['id'])}</td>
                <td>{html.escape(row['session'])}</td>
                <td>{html.escape(row['name'])}</td>
                <td>{html.escape(row['status'])}</td>
                <td>{html.escape(wall_s)}</td>
                <td>{trace_html}</td>
            </tr>
            """

    html_str = f"""<!DOCTYPE html>
<html>
<head>
<meta http-equiv="refresh" content="30">
<title>code_worker queue</title>
<style>
body {{ font-family: system-ui, -apple-system, sans-serif; }}
td {{ padding: 2px 8px; }}
.chunk {{ color: #555; }}
</style>
</head>
<body>
<h1>code_worker queue</h1>
<p>updated {html.escape(q['updated'])} UTC</p>
<h2>Active ({len(active_rows)})</h2>
{active_table}
<h2>Recent</h2>
{recent_table}
</body>
</html>"""
    return html_str


def write(J, out_dir, now):
    """Write queue.json and queue.html to out_dir."""
    q = collect(J, now)
    os.makedirs(out_dir, exist_ok=True)

    queue_json_path = os.path.join(out_dir, "queue.json")
    queue_html_path = os.path.join(out_dir, "queue.html")

    tmp_json = queue_json_path + ".tmp"
    tmp_html = queue_html_path + ".tmp"

    with open(tmp_json, "w") as f:
        json.dump(q, f, indent=1)
    os.replace(tmp_json, queue_json_path)

    with open(tmp_html, "w") as f:
        f.write(render(q))
    os.replace(tmp_html, queue_html_path)
