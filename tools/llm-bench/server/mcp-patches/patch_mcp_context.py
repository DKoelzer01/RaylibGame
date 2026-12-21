"""MCP context tools (#2650): short server-side answers for what sessions read in full today.
rglib.py: code_body (a definition's text by name, from the ctags end lines), docs_section (a Markdown file's headings or
one section), issue_get (an issue's fields, body and last comments), code_grep files_only and smaller per-file caps.
server.py: the tools code_body, docs_section, issue_get (+ board fields) and capture_stats (numbers per capture frame,
so the image is fetched only when they look wrong). Idempotent.
Usage: python3 patch_mcp_context.py server.py rglib.py"""
import os, sys
sp, lp = sys.argv[1], sys.argv[2]
s, l = open(sp).read(), open(lp).read()

# ---------------------------------------------------------------- rglib.py
if "def code_body(" not in l:
    old = "def _grouped(lines: list[str], limit: int) -> dict:"
    assert l.count(old) == 1
    l = l.replace(old, "def _grouped(lines: list[str], limit: int, per_file: int = 8, files_only: bool = False) -> dict:", 1)
    old = "        take = ls[: max(1, min(len(ls), limit - shown, 12))]"
    assert l.count(old) == 1
    l = l.replace(old, "        take = [] if files_only else ls[: max(1, min(len(ls), limit - shown, per_file))]", 1)
    old = '''        out.append({"file": f, "hits": len(ls), "lines": take})
        shown += len(take)'''
    assert l.count(old) == 1
    l = l.replace(old, '''        out.append({"file": f, "hits": len(ls), **({} if files_only else {"lines": take})})
        shown += len(take) if not files_only else 1''', 1)
    old = '''    return {"total_hits": total, "files": len(files), "results": out,
            **({"note": f"showing {shown} of {total}; narrow with path_glob"} if shown < total else {})}'''
    assert l.count(old) == 1
    l = l.replace(old, '''    more = (len(files) > len(out)) if files_only else (shown < total)
    return {"total_hits": total, "files": len(files), "results": out,
            **({"note": f"showing {len(out) if files_only else shown} of {len(files) if files_only else total}; narrow with path_glob"} if more else {})}''', 1)
    old = '''def code_grep(pattern: str, branch: str = "staging", path_glob: str = "", limit: int = 60, fixed: bool = False) -> dict:'''
    assert l.count(old) == 1
    l = l.replace(old, '''def code_grep(pattern: str, branch: str = "staging", path_glob: str = "", limit: int = 40, fixed: bool = False,
              files_only: bool = False) -> dict:''', 1)
    old = '''    return {**branch_meta(branch), "pattern": pattern, **_grouped(lines, limit)}'''
    assert l.count(old) == 1
    l = l.replace(old, '''    return {**branch_meta(branch), "pattern": pattern, **_grouped(lines, limit, 6, files_only)}''', 1)

    old = "# ---------------------------------------------------------------- issue index"
    assert l.count(old) == 1
    l = l.replace(old, r'''# ---------------------------------------------------------------- code bodies and doc sections (#2650)
BODY_KINDS = {"function", "method", "class", "struct", "enum", "union", "macro", "typedef", "alias"}


def code_body(symbol: str, branch: str = "staging", path: str = "", max_lines: int = 150) -> dict:
    """The full text of one definition (function, method, type, macro) by name, with the comment just above it."""
    d = branch_dir(branch)
    _, by = _tags(branch)
    scope, name = None, symbol.strip()
    if "::" in name:
        scope, name = name.rsplit("::", 1)
        scope = scope.split("::")[-1]
    hits = [t for t in by.get(name, []) if t.get("kind") in BODY_KINDS and t.get("end", 0) >= t.get("line", 0) > 0]
    if scope:
        hits = [t for t in hits if (t.get("scope") or "").split("::")[-1] == scope]
    if path:
        p = path.replace("\\", "/").lstrip("./")
        hits = [t for t in hits if t["path"] == p or t["path"].endswith("/" + p)]
    if not hits:
        found = code_find(symbol, branch, "", 10)
        return {**found, "body": None, "note": "no definition with a body here (a prototype has none): see matches / did_you_mean"}
    # a multi-line definition before a one-liner, .cpp before .h, then by path
    hits.sort(key=lambda t: (t["end"] == t["line"], not t["path"].endswith((".cpp", ".c")), t["path"], t["line"]))
    t = hits[0]
    with open(os.path.join(d, t["path"]), encoding="utf-8", errors="replace") as f:
        src = [x.rstrip("\r\n") for x in f]
    start, end = t["line"], min(t["end"], len(src))
    while start > 1 and start > t["line"] - 12 and re.match(r"\s*(//|/\*|\*|\*/)", src[start - 2]):
        start -= 1  # the comment block right above the definition
    lines = src[start - 1:end]
    cap = max(10, min(max_lines, 400))
    out = {**branch_meta(branch), "at": f"{t['path']}:{t['line']}-{end}", "kind": t.get("kind"), "lines": end - start + 1,
           "body": "\n".join(lines[:cap])}
    if len(lines) > cap:
        out["note"] = f"cut at {cap} of {len(lines)} lines: raise max_lines (up to 400), or Read {t['path']} from line {start + cap}"
    if len(hits) > 1:
        out["others"] = [f"{h['path']}:{h['line']}-{h['end']} {h.get('kind')}" for h in hits[1:8]]
    return out


DOC_ROOTS = ["CLAUDE.md", "docs", "tools", ".github", "tests"]


def _md_files(d: str) -> list[str]:
    out = []
    for root in DOC_ROOTS:
        p = os.path.join(d, root)
        if os.path.isfile(p):
            out.append(root)
        for dp, _, fs in os.walk(p):
            out += [os.path.relpath(os.path.join(dp, f), d).replace(os.sep, "/") for f in fs if f.endswith(".md")]
    return sorted(set(out))


def docs_section(file: str, heading: str = "", branch: str = "staging", max_lines: int = 120) -> dict:
    """A Markdown file's headings (heading "") or one section: from its heading to the next of the same or a higher level."""
    d = branch_dir(branch)
    f = file.replace("\\", "/").lstrip("./")
    files = _md_files(d)
    if f not in files:
        c = [x for x in files if x.endswith("/" + f)]
        if len(c) != 1:
            stem = f.split("/")[-1].rsplit(".", 1)[0].lower()
            return {**branch_meta(branch), "file": file, "did_you_mean": c[:10] or [x for x in files if stem in x.lower()][:10]}
        f = c[0]
    with open(os.path.join(d, f), encoding="utf-8", errors="replace") as fh:
        src = [x.rstrip("\r\n") for x in fh]
    heads, fence = [], False
    for i, x in enumerate(src):
        if x.lstrip().startswith("```"):
            fence = not fence
            continue
        m = None if fence else re.match(r"^(#{1,6})\s+(.*?)\s*#*\s*$", x)
        if m:
            heads.append((i, len(m.group(1)), m.group(2)))
    out = {**branch_meta(branch), "file": f, "file_lines": len(src)}
    listing = [f"{i + 1} {'#' * lv} {t}" for i, lv, t in heads][:200]
    if not heading:
        return {**out, "headings": listing}
    h = heading.strip().lstrip("#").strip().lower()
    pick = [x for x in heads if x[2].lower() == h] or [x for x in heads if h in x[2].lower()]
    if not pick:
        # files that use bold bullets instead of headings (testing.md): the bullet or paragraph containing the text,
        # with its continuation lines (more-indented, until a blank line or the next bullet at its level)
        hit = next((i for i, x in enumerate(src) if h in x.lower()), None)
        if hit is None:
            return {**out, "headings": listing, "note": f"no heading or line matching '{heading}'"}
        ind = len(src[hit]) - len(src[hit].lstrip())
        end = hit + 1
        while end < len(src) and src[end].strip() and not re.match(r"^#{1,6}\s", src[end]) and \
                not (len(src[end]) - len(src[end].lstrip()) <= ind and re.match(r"\s*([-*+]|\d+\.)\s", src[end])):
            end += 1
        cap = max(10, min(max_lines, 400))
        body = src[hit:end]
        out.update(section=f"{hit + 1}-{end} (no heading matched: the block containing '{heading}')", text="\n".join(body[:cap]))
        more = [i + 1 for i, x in enumerate(src) if h in x.lower() and not hit <= i < end][:5]
        if more:
            out["also_at_lines"] = more
        return out
    i, lv, t = pick[0]
    end = next((j for j, l2, _ in heads if j > i and l2 <= lv), len(src))
    body = src[i:end]
    cap = max(10, min(max_lines, 400))
    out.update(section=f"{i + 1}-{end} {'#' * lv} {t}", text="\n".join(body[:cap]))
    if len(body) > cap:
        out["note"] = f"cut at {cap} of {len(body)} lines: raise max_lines (up to 400), or pick a subsection"
    if len(pick) > 1:
        out["also"] = [f"{j + 1} {x}" for j, _, x in pick[1:6]]
    return out


def _short(text: str, cap: int) -> str:
    t = re.sub(r"\n{3,}", "\n\n", (text or "").replace("\r", "")).strip()
    return t if len(t) <= cap else t[:cap].rstrip() + f" ... ({len(t) - cap} more chars)"


def issue_get(token: str, n: int, comments: int = 2) -> dict:
    """An issue's (or PR's) title, state, labels, dates, body (capped) and its last comments (capped)."""
    get = _gh(token)
    it = get(f"/issues/{int(n)}").json()
    out = {"number": n, "title": it["title"], "state": it["state"] + (f" ({it['state_reason']})" if it.get("state_reason") else ""),
           "is_pr": "pull_request" in it, "labels": [x["name"] for x in it.get("labels", [])],
           "created": it["created_at"][:10], "updated": it["updated_at"][:16].replace("T", " "),
           "closed": (it.get("closed_at") or "")[:10] or None, "body": _short(it.get("body") or "", 1500),
           "comments_total": it.get("comments", 0)}
    k = max(0, min(comments, 10))
    if k and it.get("comments"):
        last_page = (it["comments"] - 1) // 100 + 1
        cs = get(f"/issues/{int(n)}/comments", per_page=100, page=last_page).json()
        if len(cs) < k and last_page > 1:
            cs = get(f"/issues/{int(n)}/comments", per_page=100, page=last_page - 1).json() + cs
        out["last_comments"] = [{"by": c["user"]["login"], "at": c["created_at"][:16].replace("T", " "),
                                 "text": _short(c.get("body") or "", 700)} for c in cs[-k:]]
    return out


# ---------------------------------------------------------------- issue index''', 1)
    open(lp, "w").write(l)
    print("rglib patched")
else:
    print("rglib already patched")

# ---------------------------------------------------------------- server.py
if "def code_body(" not in s:
    old = '''def code_grep(pattern: str, ctx: Context, branch: str = "staging", path_glob: str = "", limit: int = 60, fixed: bool = False) -> dict:
    """RaylibGame: ripgrep (Rust regex; fixed=True for a literal) over src, tests, tools, resources, docs and workflows
    of a shared branch, grouped by file, capped (#1875). path_glob narrows it (e.g. 'resources/data/*.txt')."""
    caller(ctx, "code_grep", {"pattern": pattern, "branch": branch, "path_glob": path_glob})
    return _rgcall(rglib.code_grep, pattern, branch, path_glob, max(1, min(limit, 200)), fixed)'''
    assert s.count(old) == 1
    s = s.replace(old, '''def code_grep(pattern: str, ctx: Context, branch: str = "staging", path_glob: str = "", limit: int = 40, fixed: bool = False,
              files_only: bool = False) -> dict:
    """RaylibGame: ripgrep (Rust regex; fixed=True for a literal) over src, tests, tools, resources, docs and workflows
    of a shared branch, grouped by file (most hits first, up to 6 lines a file), capped (#1875). path_glob narrows it
    (e.g. 'resources/data/*.txt'); files_only=True returns only the files and their hit counts. To read what a hit is
    in, use code_body (a function or type by name) instead of a Read around the line."""
    caller(ctx, "code_grep", {"pattern": pattern, "branch": branch, "path_glob": path_glob})
    return _rgcall(rglib.code_grep, pattern, branch, path_glob, max(1, min(limit, 200)), fixed, files_only)


@mcp.tool()
def code_body(symbol: str, ctx: Context, branch: str = "staging", path: str = "", max_lines: int = 150) -> dict:
    """RaylibGame: the full text of ONE definition by name (#2650): a function, method, class/struct/enum or macro,
    with the comment block above it, from a shared branch (staging, develop). Use it instead of Read with offset/limit
    after code_find: symbol = name or Scope::name (World::step); path narrows overloads or same-named functions in
    several files (e.g. 'fluid.cpp'); `others` lists the rest. Bodies over max_lines (default 150, up to 400) are cut
    with a note. Your own branch's changes: read your work tree."""
    caller(ctx, "code_body", {"symbol": symbol, "branch": branch, "path": path})
    return _rgcall(rglib.code_body, symbol, branch, path, max_lines)


@mcp.tool()
def docs_section(file: str, ctx: Context, heading: str = "", branch: str = "staging", max_lines: int = 120) -> dict:
    """RaylibGame: one section of a Markdown file instead of the whole file (#2650): docs/notes/*.md, CLAUDE.md, plans,
    tools/ and .github READMEs, on a shared branch. file = a path or a unique suffix (testing.md, docs/notes/decisions.md).
    heading "" lists the headings with line numbers; a heading (exact, else the first containing it, case-insensitive)
    returns that section up to the next heading of the same or a higher level (cut at max_lines, default 120)."""
    caller(ctx, "docs_section", {"file": file, "heading": heading, "branch": branch})
    return _rgcall(rglib.docs_section, file, heading, branch, max_lines)


@mcp.tool()
async def issue_get(number: int, ctx: Context, comments: int = 2) -> dict:
    """RaylibGame: an issue or PR in ~15 lines instead of `gh issue view` (#2650): title, state, labels, dates, the
    board fields (Status, Priority, Size, Kind), the body (cut at 1500 chars) and the last `comments` comments (default
    2, up to 10; each cut at 700 chars). For searching use issue_search; for a PR's CI use gh_ci_summary."""
    caller(ctx, "issue_get", {"number": number, "comments": comments})
    tok = svc("GITHUB_MERGE_TOKEN")
    if not tok:
        raise ToolError("issue_get needs GITHUB_MERGE_TOKEN in ~/mcp-stack/config/services.env")
    out = _rgcall(rglib.issue_get, tok, number, comments)
    if not out.get("is_pr"):
        try:
            _, item, vals = await _board_item(number)
            vals.pop("title", None)
            out["board"] = vals if item else "not on the board"
        except Exception as e:  # the board token or GraphQL budget: the rest is still useful
            out["board"] = f"? ({str(e)[:80]})"
    return out


def _capture_dir(capture: str) -> str:
    """A capture folder: a media path (raylib-captures/<day>/<name>) or just its name (newest day that has it)."""
    c = (capture or "").replace("\\\\", "/").strip("/")
    for pre in ("Z:/claude-media/", "//DEWEYSERVER/files/claude-media/", "claude-media/"):
        if c.lower().startswith(pre.lower()):
            c = c[len(pre):]
    if "/" in c:
        return _media_path(c)
    root = os.path.join(MEDIA, "raylib-captures")
    for day in sorted(os.listdir(root), reverse=True):
        p = os.path.join(root, day, c)
        if os.path.isdir(p):
            return p
    raise ToolError(f"no capture named {capture} (give raylib-captures/<day>/<name>)")


@mcp.tool()
def capture_stats(capture: str, ctx: Context, max_frames: int = 40) -> dict:
    """Numbers about a capture's frames instead of the images (#2650), to decide whether you need to look at all.
    capture = a media path (raylib-captures/<day>/<name>) or just the capture's name. Per frame: luma mean and spread,
    % near-black / near-white pixels, % magenta (a missing texture or a shader error), top-third vs bottom-third luma
    (sky vs ground), and the change from the previous frame. `flags` lists what looks wrong: a frozen capture, blank or
    near-uniform frames (camera inside terrain, nothing drawn), black or magenta frames, sudden jumps. No flags does
    not prove a visual fix: still look at the contact sheet (media_get) before claiming one; use these numbers to pick
    the frames worth fetching (media_get with frame=N). The gate verdict and the baseline diff against the newest older capture with the same name run by default (#3716)."""
    from PIL import Image as PImage, ImageChops, ImageStat
    caller(ctx, "capture_stats", {"capture": capture})
    d = _capture_dir(capture)
    frames = sorted(n for n in os.listdir(d) if n.startswith("frame_") and n.endswith(".png"))
    if not frames:
        raise ToolError("no frame_*.png in that capture")
    step = max(1, -(-len(frames) // max(2, min(max_frames, 120))))
    pick = frames[::step]
    rows, flags, prev, deltas, stats = [], [], None, [], []
    for name in pick:
        im = PImage.open(os.path.join(d, name)).convert("RGB")
        size = im.size
        im.thumbnail((320, 320))
        g = im.convert("L")
        st = ImageStat.Stat(g)
        hist = g.histogram()
        n = sum(hist) or 1
        black, white = sum(hist[:8]) / n, sum(hist[248:]) / n
        magenta = sum(1 for r, gg, b in im.getdata() if r > 200 and b > 200 and gg < 70) / n
        w, h = g.size
        top = ImageStat.Stat(g.crop((0, 0, w, h // 3))).mean[0]
        bot = ImageStat.Stat(g.crop((0, 2 * h // 3, w, h))).mean[0]
        delta = None if prev is None else ImageStat.Stat(ImageChops.difference(prev, g)).mean[0] / 2.55
        prev = g
        if delta is not None:
            deltas.append(delta)
        f = int(name[6:10])
        stats.append({"mean": st.mean[0], "std": st.stddev[0], "black": black, "white": white, "magenta": magenta})
        rows.append(f"f{f:04d} luma {st.mean[0]:5.1f}±{st.stddev[0]:4.1f} black {100 * black:4.1f}% white {100 * white:4.1f}% "
                    f"magenta {100 * magenta:4.1f}% top/bottom {top:5.1f}/{bot:5.1f}" + ("" if delta is None else f" Δ {delta:4.1f}%"))
        if st.mean[0] < 20:  # a night scene has little spread too: say dark rather than "nothing drawn"
            flags.append(f"f{f:04d} very dark (luma {st.mean[0]:.0f}): night or unlit? (a drawn night scene is normal)")
        elif st.stddev[0] < 6:
            flags.append(f"f{f:04d} near-uniform (luma spread {st.stddev[0]:.1f}): nothing drawn, or the camera inside something")
        if black > 0.6:
            flags.append(f"f{f:04d} {100 * black:.0f}% black")
        if magenta > 0.01:
            flags.append(f"f{f:04d} {100 * magenta:.1f}% magenta: a missing texture or shader error?")
        if delta is not None and delta > 25:
            flags.append(f"f{f:04d} jumps {delta:.0f}% from the previous frame: a cut, a teleport or a flash")
    if len(deltas) >= 3 and max(deltas) < 0.02:  # PNG frames are lossless: a still scene measures 0.00; one small moving object ~0.05+
        flags.insert(0, f"frozen: no frame changes more than {max(deltas):.2f}% (the game stalled, or the camera and scene never moved)")
    gate = capture_gate(stats, deltas)
    rel = os.path.relpath(d, MEDIA).replace(os.sep, "/")
    day, name = rel.split("/", 1)
    base = find_baseline(os.path.join(MEDIA, "raylib-captures"), day, name)
    frac = changed_fraction(d, base) if base else None
    return {"capture": os.path.relpath(d, MEDIA).replace(os.sep, "/"), "frames": len(frames), "sampled": len(pick),
            "frame_size": f"{size[0]}x{size[1]}", "sheet": os.path.exists(os.path.join(d, "sheet.png")),
            "flags": flags[:20] or ["none"],
            "gate": {"pass": not gate, "failures": gate or ["none"]},
            "baseline": ({"compared_to": os.path.relpath(base, MEDIA).replace(os.sep, "/"),
                          "changed_fraction": round(frac, 4) if frac is not None else None} if base else
                         {"compared_to": None, "note": "no earlier capture with this name"}),
            "per_frame": rows}''', 1)
    old = '''"gh_ci_summary", "my_queue",\n}'''
    assert s.count(old) == 1
    s = s.replace(old, '''"gh_ci_summary", "my_queue",\n    "code_body", "docs_section", "issue_get", "capture_stats",\n}''', 1)
    s = s.replace('version="0.12.0"', 'version="0.13.0"', 1)
    gate_src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "capture_gate.py")).read()
    anchor = "@mcp.tool()\ndef capture_stats("
    assert s.count(anchor) == 1
    s = s.replace(anchor, gate_src.rstrip() + "\n\n\n" + anchor, 1)
    open(sp, "w").write(s)
    print("server patched")
else:
    print("server already patched")
