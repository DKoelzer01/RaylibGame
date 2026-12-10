"""Shell and render MCP for the local model (2026-11-28): runs as the unprivileged Linux user `llm` on deweyserver.

Tools: run, read_file, write_file, list_dir (shell); chart, publish, screenshot, gallery (outputs shown in the llama.cpp
web UI). Linux permissions are the sandbox: `llm` owns /home/llm, has no sudo and no docker, and reads only the parts of
/home/claude it was given (ACLs; never the secrets). Outputs go to /home/llm/www, served read-only by llm-www on WWW_URL.
The code lives in /home/claude/llm/agent (read-only to llm) and uvicorn reloads it on change.
Auth: `Authorization: Bearer <token>` (sha256 in SHELL_MCP_TOKEN_SHA). CORS allows the web UI origins in SHELL_MCP_CORS.
"""
import datetime, hashlib, html, io, json, os, re, signal, subprocess, time, urllib.parse, urllib.request

from mcp.server.mcpserver import Context, Image, MCPServer
from mcp.server.mcpserver.exceptions import ToolError
from mcp.server.transport_security import TransportSecuritySettings

os.environ["TZ"] = os.environ.get("LLM_TZ", "America/Chicago")   # the person's time zone; the server runs on UTC
time.tzset()
HOME = os.path.expanduser("~")
AGENT = os.path.dirname(os.path.abspath(__file__))
TOKEN_SHA = open(os.environ.get("SHELL_MCP_TOKEN_SHA", f"{HOME}/agent/token.sha256")).read().strip()
CORS_ORIGINS = {o.strip() for o in os.environ.get("SHELL_MCP_CORS", "").split(",") if o.strip()}
LOG = f"{HOME}/agent/audit.log"
WWW = f"{HOME}/www"
WWW_URL = os.environ.get("LLM_WWW_URL", "http://192.168.4.29:8767")
PROM = os.environ.get("LLM_PROMETHEUS", "http://127.0.0.1:9091")
GRAFANA = os.environ.get("LLM_GRAFANA", "http://192.168.4.29:3030")
GRAFANA_TOKEN_FILE = f"{AGENT}/grafana.token"   # viewer-only service account token
MAX_OUT = 12000  # characters of output returned per call (the model's context is small)

INSTRUCTIONS = f"""Shell access to deweyserver as the Linux user `llm` (home /home/llm), plus tools that make things the person
sees in the chat. In /home/llm you may do anything. You have no sudo and no docker; you can READ these parts of
/home/claude: models, llm, mcp-stack/code (RaylibGame source: staging, ladder, develop), runner-stack/cache-*/summaries
(CI results), rg-sandbox/logs, gpu-test, monitoring (config and dashboards). Never try to get around a permission limit:
if a task needs a change outside /home/llm, ask the person in the chat. Prometheus: {PROM} (read-only). Logs: journalctl.
Showing results in the chat:
- Charts: call `chart`, then put the markdown image line it returns in your reply.
- Screenshots of web pages (Grafana dashboards too): call `screenshot`, then put its markdown image line in your reply.
- Interactive pages, reports, small apps: write a self-contained ```html code block (the chat has a Preview button for
  it), and call `publish` to keep a copy with a link. Diagrams: a ```mermaid code block renders in the chat.
- Everything published or rendered is listed at {WWW_URL}/"""

mcp = MCPServer("deweyserver-shell", instructions=INSTRUCTIONS, version="0.2.0")


def audit(tool: str, detail: str):
    with open(LOG, "a") as f:
        f.write(f"{time.strftime('%Y-%m-%dT%H:%M:%S')} {tool} {detail[:500]!r}\n")


def clip(s: str) -> str:
    return s if len(s) <= MAX_OUT else s[: MAX_OUT // 3] + f"\n... [{len(s) - MAX_OUT} chars cut] ...\n" + s[-2 * MAX_OUT // 3:]


def resolve(path: str) -> str:
    return os.path.abspath(os.path.join(HOME, os.path.expanduser(path)))


def slug(s: str, n: int = 48) -> str:
    return (re.sub(r"[^a-z0-9]+", "-", s.lower()).strip("-") or "untitled")[:n]


def out_path(kind: str, name: str, ext: str) -> tuple[str, str]:
    """A new file under www/<kind>/ and its URL; names are timestamped so nothing is overwritten."""
    os.makedirs(f"{WWW}/{kind}", exist_ok=True)
    fn = f"{datetime.datetime.now().strftime('%Y%m%d-%H%M%S')}-{slug(name)}.{ext}"
    return f"{WWW}/{kind}/{fn}", f"{WWW_URL}/{kind}/{fn}"


def rebuild_gallery():
    items = []
    for kind in ("charts", "shots", "pages"):
        d = f"{WWW}/{kind}"
        if os.path.isdir(d):
            for fn in os.listdir(d):
                items.append((os.path.getmtime(f"{d}/{fn}"), kind, fn))
    items.sort(reverse=True)
    cards = []
    for mt, kind, fn in items[:300]:
        url = f"{kind}/{urllib.parse.quote(fn)}"
        when = datetime.datetime.fromtimestamp(mt).strftime("%Y-%m-%d %H:%M")
        title = html.escape(fn.rsplit(".", 1)[0][16:].replace("-", " ") or fn)
        thumb = f'<img src="{url}" loading="lazy" alt="">' if fn.endswith(".png") else '<div class="pg">HTML page</div>'
        cards.append(f'<a class="c" href="{url}" target="_blank">{thumb}<b>{title}</b><span>{kind[:-1]} · {when}</span></a>')
    page = f"""<!doctype html><html><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Local model gallery</title><style>
:root{{--bg:#fafafa;--fg:#1a1a1a;--card:#fff;--mut:#666;--bd:#ddd}}
@media (prefers-color-scheme:dark){{:root{{--bg:#151515;--fg:#eee;--card:#1f1f1f;--mut:#999;--bd:#333}}}}
body{{margin:0;padding:16px;background:var(--bg);color:var(--fg);font:14px system-ui,sans-serif}}
h1{{font-size:18px;margin:0 0 12px}}.g{{display:grid;grid-template-columns:repeat(auto-fill,minmax(260px,1fr));gap:12px}}
.c{{display:flex;flex-direction:column;gap:4px;background:var(--card);border:1px solid var(--bd);border-radius:8px;padding:8px;color:inherit;text-decoration:none}}
.c img{{width:100%;height:160px;object-fit:contain;background:#fff;border-radius:4px}}.pg{{height:160px;display:grid;place-items:center;color:var(--mut);border:1px dashed var(--bd);border-radius:4px}}
.c span{{color:var(--mut);font-size:12px}}</style></head><body><h1>Local model gallery ({len(items)})</h1>
<div class="g">{''.join(cards) or '<p>Nothing yet.</p>'}</div></body></html>"""
    os.makedirs(WWW, exist_ok=True)
    with open(f"{WWW}/index.html.tmp", "w") as f:
        f.write(page)
    os.replace(f"{WWW}/index.html.tmp", f"{WWW}/index.html")


# ---------------------------------------------------------------- shell
@mcp.tool()
def run(command: str, ctx: Context, cwd: str = "~", timeout_s: int = 120) -> dict:
    """Run a bash command as user llm. Returns exit code, stdout and stderr (long output is cut in the middle).
    timeout_s: 1-1800 (default 120); the whole process group is killed at the timeout."""
    audit("run", f"[{cwd}] {command}")
    t = max(1, min(int(timeout_s), 1800))
    p = subprocess.Popen(["bash", "-lc", command], cwd=resolve(cwd), stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                         text=True, errors="replace", start_new_session=True)
    try:
        out, err = p.communicate(timeout=t)
        code = p.returncode
    except subprocess.TimeoutExpired:
        os.killpg(p.pid, signal.SIGKILL)
        out, err = p.communicate()
        code = f"timeout after {t}s"
    return {"exit": code, "stdout": clip(out), "stderr": clip(err)}


@mcp.tool()
def read_file(path: str, ctx: Context, offset: int = 0, limit: int = 400) -> str:
    """Read lines [offset, offset+limit) of a text file (relative paths start in /home/llm)."""
    audit("read_file", path)
    try:
        with open(resolve(path), errors="replace") as f:
            lines = f.readlines()
    except OSError as e:
        raise ToolError(str(e))
    part = lines[max(0, offset): max(0, offset) + max(1, min(limit, 2000))]
    return clip("".join(part)) + ("" if offset + limit >= len(lines) else f"\n[{len(lines)} lines total]")


@mcp.tool()
def write_file(path: str, content: str, ctx: Context, append: bool = False) -> dict:
    """Write (or append to) a text file; parent folders are created. Only paths user llm may write succeed."""
    audit("write_file", f"{path} ({len(content)} chars, append={append})")
    p = resolve(path)
    try:
        os.makedirs(os.path.dirname(p), exist_ok=True)
        with open(p, "a" if append else "w") as f:
            f.write(content)
    except OSError as e:
        raise ToolError(str(e))
    return {"path": p, "bytes": len(content.encode())}


@mcp.tool()
def list_dir(ctx: Context, path: str = "~") -> list:
    """List a folder: name, type, size (relative paths start in /home/llm)."""
    audit("list_dir", path)
    p = resolve(path)
    try:
        names = sorted(os.listdir(p))[:300]
    except OSError as e:
        raise ToolError(str(e))
    out = []
    for n in names:
        q = os.path.join(p, n)
        try:
            st = os.lstat(q)
            out.append({"name": n, "type": "dir" if os.path.isdir(q) else "link" if os.path.islink(q) else "file",
                        "size": st.st_size})
        except OSError:
            out.append({"name": n, "type": "?"})
    return out


# ---------------------------------------------------------------- outputs shown in the chat
def prom_range(q: str, hours: float) -> list:
    end = time.time()
    step = max(15, int(hours * 3600 / 400))
    url = f"{PROM}/api/v1/query_range?" + urllib.parse.urlencode({"query": q, "start": end - hours * 3600, "end": end, "step": step})
    with urllib.request.urlopen(url, timeout=30) as r:
        j = json.load(r)
    if j.get("status") != "success":
        raise ToolError(f"prometheus: {j.get('error')}")
    return j["data"]["result"]


def prom_get(path: str, **params) -> dict:
    with urllib.request.urlopen(f"{PROM}{path}?" + urllib.parse.urlencode(params), timeout=20) as r:
        return json.load(r)


def resolve_metric(q: str) -> str | None:
    """A bare metric name with no data (e.g. the model wrote nvidia_smi_utilization_gpu): the real name that starts or
    ends with it (nvidia_smi_utilization_gpu_ratio). None when the query isn't a bare name or nothing matches."""
    if not re.fullmatch(r"[a-zA-Z_:][a-zA-Z0-9_:]*", q):
        return None
    names = prom_get("/api/v1/label/__name__/values").get("data", [])
    hits = sorted((n for n in names if n.startswith(q) or n.endswith(q) or q in n), key=len)
    return hits[0] if hits else None


def data_hours(hours: float) -> float:
    """The window actually covered by data (collection started 2026-11-28), so a 24 h request over 2 h of data
    isn't drawn at 24 h resolution."""
    try:
        r = prom_get("/api/v1/query", query=f'(time()-min_over_time(timestamp(up{{job="node"}})[{int(max(1, hours))}h:1m]))/3600')
        have = float(r["data"]["result"][0]["value"][1])
        return max(0.25, min(hours, have + 0.05))
    except Exception:
        return hours


def gpu_names() -> dict:
    try:
        with urllib.request.urlopen(f"{PROM}/api/v1/query?query=nvidia_smi_gpu_info", timeout=10) as r:
            return {x["metric"].get("uuid"): x["metric"].get("name", "").replace("NVIDIA GeForce ", "") for x in json.load(r)["data"]["result"]}
    except Exception:
        return {}


def series_label(m: dict, names: dict) -> str:
    if "uuid" in m:
        return names.get(m["uuid"]) or m["uuid"][:8]
    keep = [f"{v}" for k, v in m.items() if k not in ("__name__", "instance", "job")]
    return ", ".join(keep) or m.get("__name__", "value")


@mcp.tool()
def chart(ctx: Context, title: str, queries: list[str] | None = None, hours: float = 24, data: dict | None = None,
          kind: str = "line", ylabel: str = "") -> list:
    """Draw a chart as a PNG and show it in the chat. Either `queries` (PromQL, one panel each, over the last `hours`;
    e.g. ["nvidia_smi_temperature_gpu", "nvidia_smi_power_draw_watts", "100*(1-avg(rate(node_cpu_seconds_total{mode=\\"idle\\"}[5m])))"])
    or `data` = {"x": [...], "series": {"name": [values...]}} with kind "line", "bar" or "scatter".
    Returns the image plus a markdown line: put that line in your reply so the chart stays in the chat."""
    audit("chart", f"{title} {queries or ''} hours={hours} data={'yes' if data else 'no'}")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.dates as mdates
    import matplotlib.pyplot as plt

    if not queries and not data:
        raise ToolError("give `queries` (PromQL) or `data`")
    panels = queries[:8] if queries else [None]
    fig, axes = plt.subplots(len(panels), 1, figsize=(10, 2.8 * len(panels) + 0.6), squeeze=False, sharex=bool(queries))
    names = gpu_names() if queries else {}
    notes = []
    if queries:
        asked, hours = hours, data_hours(hours)
        if hours < asked:
            notes.append(f"only {hours:.1f} h of data exists (asked for {asked:g} h)")
    for ax, q in zip(axes[:, 0], panels):
        if q is not None:
            res = prom_range(q, hours)
            fixed = None if res else resolve_metric(q)
            if fixed:
                notes.append(f"{q} does not exist; used {fixed}")
                q, res = fixed, prom_range(fixed, hours)
            if not res:
                notes.append(f"no data for {q}")
                ax.text(0.5, 0.5, f"no data: {q}", ha="center", va="center", transform=ax.transAxes)
            step = max(15, int(hours * 3600 / 400))
            for s in res[:12]:
                xs, ys, prev = [], [], None
                for t, v in s["values"]:
                    t = float(t)
                    if prev is not None and t - prev > 3 * step:   # no data (e.g. server off): break the line
                        xs.append(datetime.datetime.fromtimestamp(prev + step))
                        ys.append(float("nan"))
                    xs.append(datetime.datetime.fromtimestamp(t))
                    ys.append(float(v))
                    prev = t
                ax.plot(xs, ys, linewidth=1.4, label=series_label(s["metric"], names))
            ax.set_title(q if len(q) < 90 else q[:87] + "...", fontsize=9, loc="left")
            ax.xaxis.set_major_formatter(mdates.DateFormatter("%H:%M" if hours <= 48 else "%m-%d"))
        else:
            x = data.get("x") or list(range(len(next(iter(data.get("series", {}).values()), []))))
            for i, (name, ys) in enumerate((data.get("series") or {}).items()):
                if kind == "bar":
                    w = 0.8 / max(1, len(data["series"]))
                    ax.bar([j + i * w for j in range(len(ys))], ys, width=w, label=name)
                    ax.set_xticks([j + 0.4 - w / 2 for j in range(len(x))], [str(v) for v in x], rotation=30, ha="right")
                elif kind == "scatter":
                    ax.scatter(x[: len(ys)], ys, s=12, label=name)
                else:
                    ax.plot(x[: len(ys)], ys, linewidth=1.6, label=name)
        if ylabel:
            ax.set_ylabel(ylabel)
        ax.grid(alpha=0.3)
        if ax.get_legend_handles_labels()[0]:
            ax.legend(fontsize=8, loc="upper left")
    fig.suptitle(title, fontsize=12, x=0.01, ha="left")
    fig.tight_layout()
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=110)
    plt.close(fig)
    path, url = out_path("charts", title, "png")
    with open(path, "wb") as f:
        f.write(buf.getvalue())
    rebuild_gallery()
    note = ("\nNotes for your reply: " + "; ".join(notes)) if notes else ""
    return [Image(data=buf.getvalue(), format="png"),
            f"Chart saved. Put this line in your reply to show it:\n![{title}]({url}){note}"]


@mcp.tool()
def publish(name: str, html_content: str, ctx: Context) -> str:
    """Save a self-contained HTML page (report, interactive chart, small app) and get a link to it. Also show it in
    the chat as a ```html code block so the person can use the Preview button."""
    audit("publish", f"{name} ({len(html_content)} chars)")
    path, url = out_path("pages", name, "html")
    with open(path, "w") as f:
        f.write(html_content)
    rebuild_gallery()
    return f"Published. Link for your reply: [{name}]({url})  (gallery: {WWW_URL}/)"


@mcp.tool()
async def screenshot(url: str, ctx: Context, width: int = 1400, height: int = 900, full_page: bool = False,
                     wait_ms: int = 2500) -> list:
    """Screenshot a web page (LAN pages and Grafana dashboards included; Grafana is opened with a viewer login) and
    show it in the chat. Returns the image plus a markdown line: put that line in your reply."""
    audit("screenshot", url)
    from playwright.async_api import async_playwright

    if not re.match(r"^https?://", url):
        raise ToolError("url must start with http:// or https://")
    gtok = open(GRAFANA_TOKEN_FILE).read().strip() if os.path.exists(GRAFANA_TOKEN_FILE) else None
    async with async_playwright() as p:
        b = await p.chromium.launch(chromium_sandbox=False, args=["--disable-dev-shm-usage"])
        try:
            page = await b.new_page(viewport={"width": max(320, min(width, 2560)), "height": max(240, min(height, 2000))})
            if gtok:
                async def add_auth(route):
                    await route.continue_(headers={**route.request.headers, "authorization": f"Bearer {gtok}"})
                await page.route(GRAFANA + "/**", add_auth)  # the token only goes to Grafana
            await page.goto(url, wait_until="networkidle", timeout=30000)
            await page.wait_for_timeout(max(0, min(wait_ms, 15000)))
            png = await page.screenshot(full_page=full_page)
        finally:
            await b.close()
    path, link = out_path("shots", urllib.parse.urlparse(url).netloc + urllib.parse.urlparse(url).path, "png")
    with open(path, "wb") as f:
        f.write(png)
    rebuild_gallery()
    return [Image(data=png, format="png"), f"Screenshot saved. Put this line in your reply to show it:\n![screenshot of {url}]({link})"]


@mcp.tool()
def gallery(ctx: Context, limit: int = 20) -> list:
    """The newest charts, screenshots and published pages, with their links. The full gallery: WWW_URL/."""
    rebuild_gallery()
    out = []
    for kind in ("charts", "shots", "pages"):
        d = f"{WWW}/{kind}"
        if os.path.isdir(d):
            out += [(os.path.getmtime(f"{d}/{fn}"), f"{WWW_URL}/{kind}/{fn}") for fn in os.listdir(d)]
    return [u for _, u in sorted(out, reverse=True)[: max(1, min(limit, 100))]] + [f"gallery: {WWW_URL}/"]


# ---------------------------------------------------------------- HTTP: bearer token + CORS
class Gate:
    def __init__(self, app):
        self.app = app

    async def __call__(self, scope, receive, send):
        if scope["type"] == "http":
            hdrs = {k.decode().lower(): v.decode() for k, v in scope["headers"]}
            origin = hdrs.get("origin")
            if origin and origin in CORS_ORIGINS:
                cors = [(b"access-control-allow-origin", origin.encode()), (b"vary", b"Origin"),
                        (b"access-control-expose-headers", b"mcp-session-id, mcp-protocol-version")]
                if scope["method"] == "OPTIONS":
                    await send({"type": "http.response.start", "status": 204, "headers": cors + [
                        (b"access-control-allow-methods", b"GET, POST, DELETE, OPTIONS"),
                        (b"access-control-allow-headers", b"authorization, content-type, accept, mcp-session-id, mcp-protocol-version, last-event-id"),
                        (b"access-control-max-age", b"600")]})
                    await send({"type": "http.response.body", "body": b""})
                    return
                inner = send

                async def send(msg, inner=inner, cors=cors):
                    if msg["type"] == "http.response.start":
                        msg = dict(msg, headers=list(msg.get("headers", [])) + cors)
                    await inner(msg)
            auth = hdrs.get("authorization", "")
            tok = auth[7:].strip() if auth.lower().startswith("bearer ") else ""
            if not tok or hashlib.sha256(tok.encode()).hexdigest() != TOKEN_SHA:
                await send({"type": "http.response.start", "status": 401,
                            "headers": [(b"content-type", b"application/json"), (b"www-authenticate", b"Bearer")]})
                await send({"type": "http.response.body", "body": b'{"error":"unauthorized"}'})
                return
        await self.app(scope, receive, send)


# uvicorn imports `app` (llm-shell-mcp.service runs it with --reload so code updates apply without a restart)
app = Gate(mcp.streamable_http_app(stateless_http=True, json_response=True, host="0.0.0.0",
                                   transport_security=TransportSecuritySettings(enable_dns_rebinding_protection=False)))
