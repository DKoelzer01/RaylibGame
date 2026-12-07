"""MCP code_search (#2890): semantic code search over the staging index (rgembed.py). Patches, in ~/mcp-stack:
server.py (the code_search tool, after code_find), rgindex.py (embed after each code refresh), Dockerfile (numpy,
COPY rgembed.py). Idempotent. Usage: python3 patch_mcp_embed.py ~/mcp-stack"""
import os, sys

d = sys.argv[1]


def patch(name, old, new, mark):
    p = os.path.join(d, name)
    s = open(p).read()
    if mark in s:
        print(f"{name}: already patched")
        return
    assert s.count(old) == 1, f"{name}: anchor not found once"
    open(p, "w").write(s.replace(old, new, 1))
    print(f"{name}: patched")


patch("Dockerfile",
      "RUN pip install --no-cache-dir mcp==2.3.0 uvicorn httpx==0.28.1 pillow==11.0.0 anthropic==2.14.0\n",
      "RUN pip install --no-cache-dir mcp==2.3.0 uvicorn httpx==0.28.1 pillow==11.0.0 anthropic==2.14.0\n"
      "# numpy: the semantic code index's vectors (rgembed.py, #2890)\n"
      "RUN pip install --no-cache-dir numpy==2.1.3\n", "numpy==")
patch("Dockerfile", "COPY server.py rglib.py rgindex.py ./\n", "COPY server.py rglib.py rgindex.py rgembed.py ./\n",
      "rgembed.py ./")

patch("rgindex.py", '''    tok = svc("GITHUB_MERGE_TOKEN")
    if tok:
        try:
            n = rglib.sync_issues(tok)''', '''    # (#2890) the semantic code index: embeds what the new commit changed (the embedding server is ~/llm llm-embed)
    for b in os.environ.get("RG_EMBED_BRANCHES", "staging").split(","):
        try:
            rgembed.build(b.strip(), log)
        except Exception as e:
            log(f"embed {b}: {e}")
    tok = svc("GITHUB_MERGE_TOKEN")
    if tok:
        try:
            n = rglib.sync_issues(tok)''', "rgembed.build")
patch("rgindex.py", "import rglib  # noqa: E402\n", "import rglib  # noqa: E402\nimport rgembed  # noqa: E402\n",
      "import rgembed")

patch("server.py", '''@mcp.tool()
def code_refs(''', '''@mcp.tool()
def code_search(query: str, ctx: Context, branch: str = "staging", k: int = 10, path_glob: str = "") -> dict:
    """RaylibGame: find code by what it does, not its name (#2890). query = a question or description, e.g. "where a
    meteor picks its landing site", "the fluid step's pressure solve", "how a chest saves its items". One line each:
    path:line kind name(signature) (similarity). Covers the functions, structs, classes and enums of src/ and tests/
    on staging (re-embedded after each new commit, ~15 min behind). Then code_body or Read the lines it points at;
    for a known name use code_find. path_glob narrows it (e.g. 'src/engine/*'). Arg names: query, branch, k, path_glob."""
    caller(ctx, "code_search", {"query": query[:200], "branch": branch})
    if branch != "staging":
        raise ToolError("code_search covers staging only")
    try:
        return rgembed.code_search(query, branch, max(1, min(k, 30)), path_glob)
    except rgembed.EmbedError as e:
        raise ToolError(str(e))


@mcp.tool()
def code_refs(''', "def code_search(")
patch("server.py", "import rglib\n", "import rglib\nimport rgembed\n", "import rgembed")
