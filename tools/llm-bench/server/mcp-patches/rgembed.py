"""rgembed: semantic search for the RaylibGame MCP tools (#2890, #2895).

Three collections, each a list of chunks (a line shown in results, the text embedded):
  - code (#2890): each function, struct, class and enum in the staging ctags index (CODE_ROOT/staging.tags.json,
    rgindex.py): "path:line kind name(signature)", up to 8 comment lines above it and up to MAX_LINES of its body;
  - issues (#2895): each issue in the index (/data/rg_issues.db): number, state, title, labels and the body's start;
  - notes (#2895): CLAUDE.md and docs/notes/*.md on staging and the share's notes (NOTES_ROOT, claude-media/notes), one chunk per
    "## " or "### " section (a long one in parts of up to RERANK_CHARS).
A small embedding model (Qwen3-Embedding-0.6B, llama.cpp on the 5060 Ti, ~/llm llm-embed :8096) turns each chunk into
a vector; CODE_ROOT/<name>.emb.npy holds them (float16, normalised) and <name>.emb.json their result lines and a key
(the commit, the newest issue update, the notes' mtimes). A vector is cached by its text's hash (CACHE, sqlite), so a
change re-embeds only the chunks it touched. A search takes the CANDIDATES closest chunks and lets the reranker
(Qwen3-Reranker-0.6B, ~/llm llm-rerank :8097) order them; without the reranker the embedding order stands.
triage() (#2895) asks the local chat model which issue each NEW runner failure most likely belongs to.
Copied into the MCP image next to rglib.py (deweyserver ~/mcp-stack, Dockerfile COPY)."""
import fnmatch, glob, hashlib, json, os, re, sqlite3, time, urllib.request

import numpy as np

CODE_ROOT = os.environ.get("RG_CODE_ROOT", "/code")
NOTES_ROOT = os.environ.get("RG_NOTES_ROOT", "/notes")
ISSUES_DB = os.environ.get("RG_ISSUES_DB", "/data/rg_issues.db")
HOST = os.environ.get("RG_LLM_HOST", "http://192.168.4.29")
EMBED_URL, RERANK_URL, CHAT_URL = f"{HOST}:8096", f"{HOST}:8097", f"{HOST}:8095"
CACHE = os.environ.get("RG_EMBED_CACHE", "/data/emb_cache.db")
SERVICES_ENV = os.environ.get("MCP_SERVICES_ENV", "/config/services.env")
KINDS = {"function", "struct", "class", "union", "enum"}
MAX_LINES = 60       # a long function is judged by its head (signature, comments, first steps)
MAX_CHARS = 4000     # ~1,000 tokens: one chunk fits the embedding server's batch
RERANK_CHARS = 1500  # what the reranker reads of each candidate
CANDIDATES = 40
BATCH = 16
QUERY = {
    "code": "Given a question about a C++ game's source code, retrieve the function or type that answers it",
    "issues": "Given a bug report or task description, retrieve GitHub issues about the same problem",
    "notes": "Given a question about a game project's tools, rules or design, retrieve the notes section that answers it",
}


class EmbedError(Exception):
    pass


def _key() -> str:
    try:
        for line in open(SERVICES_ENV):
            k, _, v = line.strip().partition("=")
            if k.strip() == "LOCAL_LLM_KEY" and v.strip():
                return v.strip()
    except OSError:
        pass
    return "x"


def _post(url: str, body: dict, timeout: float = 120) -> dict:
    req = urllib.request.Request(url, json.dumps(body).encode(),
                                 {"Content-Type": "application/json", "Authorization": f"Bearer {_key()}"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.load(r)


def _embed(texts: list[str]) -> np.ndarray:
    try:
        data = _post(f"{EMBED_URL}/v1/embeddings", {"input": texts})["data"]
    except Exception as e:
        raise EmbedError(f"embedding server ({EMBED_URL}): {e}")
    v = np.array([d["embedding"] for d in sorted(data, key=lambda d: d["index"])], dtype=np.float32)
    return v / np.maximum(np.linalg.norm(v, axis=1, keepdims=True), 1e-9)


def _rerank(query: str, docs: list[str]) -> list[float] | None:
    """Relevance per doc, or None when the reranker is down (the caller keeps the embedding order)."""
    try:
        res = _post(f"{RERANK_URL}/v1/rerank", {"query": query, "documents": [d[:RERANK_CHARS] for d in docs]}, 60)
    except Exception:
        return None
    s = [0.0] * len(docs)
    for r in res.get("results", []):
        s[r["index"]] = r["relevance_score"]
    return s


# ---------------------------------------------------------------- the collections

def _code_chunks(branch: str = "staging") -> tuple[str, list[tuple[str, str]]]:
    root = os.path.join(CODE_ROOT, branch)
    key = json.load(open(os.path.join(CODE_ROOT, f"{branch}.meta.json")))["sha"]
    files, out = {}, []
    with open(os.path.join(CODE_ROOT, f"{branch}.tags.json"), encoding="utf-8", errors="replace") as f:
        for line in f:
            try:
                t = json.loads(line)
            except ValueError:
                continue
            if t.get("_type") != "tag" or t.get("kind") not in KINDS or not t.get("end"):
                continue
            p = t["path"]
            if p not in files:
                try:
                    files[p] = open(os.path.join(root, p), encoding="utf-8", errors="replace").read().split("\n")
                except OSError:
                    files[p] = []
            lines = files[p]
            a, b = t["line"] - 1, min(t["end"], t["line"] - 1 + MAX_LINES)
            # the comment block above a definition says what it is for: take up to 8 lines of it
            c = a
            while c > 0 and a - c < 8 and lines[c - 1].lstrip().startswith(("//", "/*", "*")):
                c -= 1
            # ctags names anonymous namespaces __anon<hash>; drop them from what the reader sees
            name = re.sub(r"__anon\w+::", "", (t["scope"] + "::" if t.get("scope") else "") + t["name"])
            head = f"{p}:{t['line']} {t['kind']} {name}{t.get('signature', '')}"
            out.append((head, (head + "\n" + "\n".join(lines[c:b]))[:MAX_CHARS]))
    return key, out


def _issue_chunks() -> tuple[str, list[tuple[str, str]]]:
    db = sqlite3.connect(f"file:{ISSUES_DB}?mode=ro", uri=True)
    rows = db.execute("SELECT number, state, title, labels, body, updated FROM issues ORDER BY number").fetchall()
    key = max((r[5] or "" for r in rows), default="") + f"/{len(rows)}"
    out = []
    for n, state, title, labels, body, _ in rows:
        head = f"#{n} [{state}] {title}" + (f" ({labels})" if labels else "")
        out.append((head, (head + "\n" + (body or ""))[:MAX_CHARS]))
    return key, out


def _md_sections(path: str, shown: str) -> list[tuple[str, str]]:
    try:
        text = open(path, encoding="utf-8", errors="replace").read()
    except OSError:
        return []
    out, head, buf = [], shown, []

    def flush():
        # a long section becomes parts of up to RERANK_CHARS, cut at paragraph or bullet boundaries, so the
        # reranker reads all of each part
        part = ""
        for para in re.split(r"\n(?=\s*\n|- |\d+\. )", "\n".join(buf).strip()):
            if part and len(part) + len(para) > RERANK_CHARS:
                out.append((head, head + "\n" + part.strip()))
                part = ""
            part += "\n" + para
        if part.strip():
            out.append((head, (head + "\n" + part.strip())[:MAX_CHARS]))

    for line in text.split("\n"):
        if line.startswith(("## ", "### ")):
            flush()
            head, buf = f"{shown} § {line.lstrip('#').strip()}", []
        else:
            buf.append(line)
    flush()
    return out


def _note_chunks() -> tuple[str, list[tuple[str, str]]]:
    paths = [os.path.join(CODE_ROOT, "staging", "CLAUDE.md")]
    paths += sorted(glob.glob(os.path.join(CODE_ROOT, "staging", "docs", "notes", "*.md")))
    shares = sorted(glob.glob(os.path.join(NOTES_ROOT, "**", "*.md"), recursive=True))
    sha = json.load(open(os.path.join(CODE_ROOT, "staging.meta.json")))["sha"]
    key = sha + "/" + hashlib.sha1("".join(f"{p}{os.path.getmtime(p)}" for p in shares).encode()).hexdigest()
    out = []
    for p in paths:
        out += _md_sections(p, os.path.relpath(p, os.path.join(CODE_ROOT, "staging")).replace(os.sep, "/"))
    for p in shares:
        out += _md_sections(p, "Z:/claude-media/notes/" + os.path.relpath(p, NOTES_ROOT).replace(os.sep, "/"))
    return key, out


SOURCES = {"code": _code_chunks, "issues": _issue_chunks, "notes": _note_chunks}
FILE = {"code": "staging", "issues": "issues", "notes": "notes"}  # CODE_ROOT/<file>.emb.* (code keeps its #2890 name)


def build(name: str, log=print) -> int:
    """Embed a collection when its key moved; returns how many chunks were embedded (0: up to date)."""
    key, chunks = SOURCES[name]()
    jp = os.path.join(CODE_ROOT, f"{FILE[name]}.emb.json")
    try:
        if json.load(open(jp)).get("sha") == key:
            return 0
    except (OSError, ValueError):
        pass
    t0 = time.time()
    db = sqlite3.connect(CACHE)
    db.execute("CREATE TABLE IF NOT EXISTS v (h TEXT PRIMARY KEY, vec BLOB)")
    hs = [hashlib.sha1(text.encode()).hexdigest() for _, text in chunks]
    have = {}
    for i in range(0, len(hs), 500):
        part = hs[i:i + 500]
        for h, blob in db.execute(f"SELECT h, vec FROM v WHERE h IN ({','.join('?' * len(part))})", part):
            have[h] = np.frombuffer(blob, dtype=np.float16)
    todo = [i for i, h in enumerate(hs) if h not in have]
    for i in range(0, len(todo), BATCH):
        idx = todo[i:i + BATCH]
        vecs = _embed([chunks[j][1] for j in idx]).astype(np.float16)
        db.executemany("INSERT OR REPLACE INTO v VALUES (?, ?)", [(hs[j], vecs[k].tobytes()) for k, j in enumerate(idx)])
        db.commit()
        for k, j in enumerate(idx):
            have[hs[j]] = vecs[k]
    mat = np.stack([have[h] for h in hs]) if hs else np.zeros((0, 1024), np.float16)
    tmp = os.path.join(CODE_ROOT, f".{FILE[name]}.emb.tmp.npy")
    np.save(tmp, mat)
    os.replace(tmp, os.path.join(CODE_ROOT, f"{FILE[name]}.emb.npy"))
    with open(jp + ".tmp", "w") as f:
        json.dump({"sha": key, "indexed": time.strftime("%Y-%m-%d %H:%M UTC", time.gmtime()),
                   "heads": [h for h, _ in chunks], "texts": [t[:RERANK_CHARS] for _, t in chunks]}, f)
    os.replace(jp + ".tmp", jp)
    log(f"embed {name} -> {key[:8]}: {len(chunks)} chunks, {len(todo)} embedded, {time.time() - t0:.0f}s")
    return len(todo)


# ---------------------------------------------------------------- search

_IDX = {}


def _index(name: str):
    f = FILE[name]
    jp, npp = os.path.join(CODE_ROOT, f"{f}.emb.json"), os.path.join(CODE_ROOT, f"{f}.emb.npy")
    try:
        mt = os.path.getmtime(jp)
    except OSError:
        raise EmbedError(f"no semantic index for {name} yet (rgindex builds it every 15 min)")
    hit = _IDX.get(name)
    if hit and hit[0] == mt:
        return hit[1], hit[2]
    meta = json.load(open(jp))
    mat = np.load(npp).astype(np.float32)
    _IDX[name] = (mt, meta, mat)
    return meta, mat


def search(name: str, query: str, k: int = 10, keep=None) -> dict:
    """The k best chunks of a collection for query. keep(head) filters the candidates (path glob, issue state)."""
    meta, mat = _index(name)
    q = _embed([f"Instruct: {QUERY[name]}\nQuery: {query}"])[0]
    scores = mat @ q
    cand = []
    for i in np.argsort(-scores):
        if keep is None or keep(meta["heads"][i]):
            cand.append(int(i))
            if len(cand) >= max(k, CANDIDATES):
                break
    texts = meta.get("texts")
    rr = _rerank(query, [texts[i] for i in cand]) if texts else None
    if rr is not None:
        ranked = sorted(zip(cand, rr), key=lambda x: -x[1])
        how = "reranked"
    else:
        ranked = [(i, float(scores[i])) for i in cand]
        how = "embedding order (reranker down)"
    out, seen = [], set()
    for i, s in ranked:  # a long notes section has several parts: show its heading once, with its best part's score
        h = meta["heads"][i]
        if h not in seen:
            seen.add(h)
            out.append(f"{h[:200]}  ({s:.2f})")
            if len(out) >= k:
                break
    return {"indexed": meta["indexed"], "key": meta["sha"][:8], "order": how, "matches": out}


def code_search(query: str, branch: str = "staging", k: int = 10, path_glob: str = "") -> dict:
    keep = (lambda h: fnmatch.fnmatch(h.split(":", 1)[0], path_glob)) if path_glob else None
    r = search("code", query, k, keep)
    r["branch"] = branch
    return r


def issue_similar(text: str, k: int = 8, state: str = "all") -> dict:
    keep = None if state == "all" else (lambda h: f"[{state}]" in h.split(" ", 2)[1])
    return search("issues", text, k, keep)


def notes_search(query: str, k: int = 8) -> dict:
    return search("notes", query, k)


# ---------------------------------------------------------------- nightly triage (#2895)

def triage(new_failures: list[str], limit: int = 12) -> str:
    """For each NEW runner failure (runner digest lines), the local chat model's guess at the open issue it belongs to,
    picked from the reranked similar issues. Returns text for the digest post ("" when there is nothing)."""
    lines = []
    for f in new_failures[:limit]:
        try:
            cands = issue_similar(f, 5, "open")["matches"]
        except EmbedError as e:
            return f"Triage skipped: {e}"
        prompt = ("A CI scenario failed:\n" + f[:600] + "\n\nOpen issues that may be about it:\n" + "\n".join(cands) +
                  "\n\nWhich issue is this failure most likely about? Answer one line: '#N: why' using only the issues "
                  "above, or 'none: why' when none fits.")
        try:
            r = _post(f"{CHAT_URL}/v1/chat/completions", {
                "messages": [{"role": "user", "content": prompt}], "max_tokens": 80, "temperature": 0.1,
                "chat_template_kwargs": {"enable_thinking": False}}, 120)
            a = (r["choices"][0]["message"]["content"] or "").strip().split("\n")[0][:200]
        except Exception as e:
            a = f"(local model unavailable: {e})"
        lines.append(f"  {f[:120]}\n    -> {a}")
    return ("Local model's guess at the issue for each NEW failure (#2895; advice, check it):\n" + "\n".join(lines)) if lines else ""
