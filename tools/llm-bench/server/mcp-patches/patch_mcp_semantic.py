"""MCP semantic tools (#2895), after patch_mcp_embed.py (#2890). Patches, in ~/mcp-stack:
server.py: issue_similar, notes_search (rgembed.py collections, reranked) and capture_review (the local 9B reads a
capture's contact sheet); rgindex.py: embeds the code, issues and notes collections every cycle and adds the local
model's issue guesses to the daily runner digest; docker-compose.yml: claude-media/notes read-only into rgindex.
Idempotent. Usage: python3 patch_mcp_semantic.py ~/mcp-stack"""
import os, sys

d = sys.argv[1]


def patch(name, old, new, mark):
    p = os.path.join(d, name)
    s = open(p).read()
    if mark in s:
        print(f"{name}: already patched ({mark})")
        return
    assert s.count(old) == 1, f"{name}: anchor not found once: {old[:60]!r}"
    open(p, "w").write(s.replace(old, new, 1))
    print(f"{name}: patched ({mark})")


patch("docker-compose.yml", """      - ./config:/config:ro
      - /home/claude/runner-stack/cache-1/summaries:/ci/1:ro""", """      - ./config:/config:ro
      - /mnt/storage/files/claude-media/notes:/notes:ro   # the share's notes, for the notes_search index (#2895)
      - /home/claude/runner-stack/cache-1/summaries:/ci/1:ro""", ":/notes:ro")

patch("rgindex.py", '''    for b in os.environ.get("RG_EMBED_BRANCHES", "staging").split(","):
        try:
            rgembed.build(b.strip(), log)
        except Exception as e:
            log(f"embed {b}: {e}")''', '''    for name in ("code", "issues", "notes"):  # (#2895) issues and notes too
        try:
            rgembed.build(name, log)
        except Exception as e:
            log(f"embed {name}: {e}")''', 'for name in ("code", "issues", "notes")')
patch("rgindex.py", '''    board_post(f"Runner digest {today}", rglib.digest_text(d))''',
      '''    try:  # (#2895) the local model's guess at the issue behind each NEW failure
        tri = rgembed.triage(d["new_failures"])
    except Exception as e:
        tri = f"Triage failed: {e}"
    board_post(f"Runner digest {today}", rglib.digest_text(d) + (f"\\n{tri}" if tri else ""))''', "rgembed.triage")

patch("server.py", '''@mcp.tool()
def code_refs(''', '''@mcp.tool()
def issue_similar(text: str, ctx: Context, k: int = 8, state: str = "all") -> dict:
    """RaylibGame: issues about the same problem as `text`, by meaning (#2895): a bug description, a title you are
    about to file, a failing test's output. One line each: #N [state] title (labels) (relevance). Use it before filing
    an issue (duplicates) and to find the issue behind a failure; issue_search matches words instead. state: all,
    open or closed. Index refreshed every 15 min. Arg names: text, k, state."""
    caller(ctx, "issue_similar", {"text": text[:200], "state": state})
    if state not in ("all", "open", "closed"):
        raise ToolError("state is all, open or closed")
    try:
        return rgembed.issue_similar(text, max(1, min(k, 30)), state)
    except rgembed.EmbedError as e:
        raise ToolError(str(e))


@mcp.tool()
def notes_search(query: str, ctx: Context, k: int = 8) -> dict:
    """RaylibGame: the notes sections that answer a question, by meaning (#2895). Covers docs/notes/*.md on staging
    (testing, architecture, decisions, plans, board, incidents) and the share's notes (Z:/claude-media/notes/**), one
    result per "## " section: file § heading (relevance). Then docs_section or media_get/Read for the text. Arg names:
    query, k."""
    caller(ctx, "notes_search", {"query": query[:200]})
    try:
        return rgembed.notes_search(query, max(1, min(k, 30)))
    except rgembed.EmbedError as e:
        raise ToolError(str(e))


@mcp.tool()
def code_refs(''', "def issue_similar(")

patch("server.py", '''@mcp.tool()
def runner_digest(''', '''@mcp.tool()
async def capture_review(capture: str, ctx: Context, expect: str = "") -> dict:
    """A first look at a capture by the local vision model (#2895), before you spend tokens on the images. capture = a
    media path (raylib-captures/<day>/<name>) or its name; expect = what the test should show (e.g. "a ward dome
    appears around the player, then the camera looks down at the rune"). Returns the model's reading of the contact
    sheet: ok, problems (frame labels are approximate), and what each row shows. ADVICE ONLY: a 9B model misreads
    detail, so it never proves a visual fix; look at the sheet yourself (media_get) before claiming one. Use it to
    skip captures that are plainly broken (black, inside terrain, magenta) and to pick frames worth fetching."""
    import base64, io
    from PIL import Image as PImage
    caller(ctx, "capture_review", {"capture": capture})
    sheet = os.path.join(_capture_dir(capture), "sheet.png")
    if not os.path.exists(sheet):
        raise ToolError("no sheet.png in that capture")
    im = PImage.open(sheet).convert("RGB")
    im.thumbnail((1280, 1280))
    buf = io.BytesIO()
    im.save(buf, "JPEG", quality=85)
    ask = ("This is a contact sheet of frames (each labelled #N and a time) from an automated test recording of a 3D "
           "planet survival game (voxel terrain, grass, sky, water, machines, spell effects)."
           + (f" The test should show: {expect}." if expect else "") +
           " Report only clear failures: a frame entirely black or blank, a frame filled by one flat colour (the camera "
           "inside terrain), magenta or missing textures, garbled or exploded geometry, unreadable overlapping UI text, "
           "or the expected content missing. A close view of the ground or grass is not a failure unless the expected "
           "content says otherwise; a \\"Building the world\\" loading screen in the first frames is normal. Answer only JSON: {\\"ok\\": true|false, \\"problems\\": [\\"#N: what\\"], "
           "\\"rows\\": [\\"row 1: what it shows\\", ...]}")
    body = {"max_tokens": 600, "temperature": 0.1, "chat_template_kwargs": {"enable_thinking": False},
            "messages": [{"role": "user", "content": [
                {"type": "image_url", "image_url": {"url": "data:image/jpeg;base64," + base64.b64encode(buf.getvalue()).decode()}},
                {"type": "text", "text": ask}]}]}
    headers = {"Authorization": f"Bearer {svc('LOCAL_LLM_KEY') or 'x'}"}
    try:
        async with httpx.AsyncClient(timeout=180) as cl:
            r = await cl.post(f"{LOCAL_LLM}/v1/chat/completions", json=body, headers=headers)
        r.raise_for_status()
        text = r.json()["choices"][0]["message"]["content"] or ""
    except Exception as e:
        raise ToolError(f"local vision model unavailable: {e}")
    t = text.strip().removeprefix("```json").removeprefix("```").removesuffix("```").strip()
    try:
        out = json.loads(t)
    except ValueError:
        out = {"answer": text[:2000]}
    out["advice_only"] = "a 9B model's reading; look at the sheet before claiming a visual fix"
    return out


@mcp.tool()
def runner_digest(''', "def capture_review(")
