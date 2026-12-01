"""rgembed: semantic code search for the RaylibGame MCP tools (#2890).

Each function, struct, class and enum in the ctags index (CODE_ROOT/<branch>.tags.json, rgindex.py) becomes one chunk:
"path:line kind name(signature)" and up to MAX_LINES lines of its body. A small embedding model (Qwen3-Embedding-0.6B,
llama.cpp on the 5060 Ti, ~/llm llm-embed) turns each chunk into a vector; CODE_ROOT/<branch>.emb.npy holds them
(float16, normalised) and <branch>.emb.json their chunk lines and the commit. A chunk's vector is cached by the hash
of its text (CACHE, sqlite), so a new commit only embeds the functions it changed. code_search() embeds the question
with Qwen3-Embedding's query instruction and returns the closest chunks.
Copied into the MCP image next to rglib.py (deweyserver ~/mcp-stack, Dockerfile COPY)."""
import fnmatch, hashlib, json, os, re, sqlite3, time, urllib.request

import numpy as np

CODE_ROOT = os.environ.get("RG_CODE_ROOT", "/code")
URL = os.environ.get("RG_EMBED_URL", "http://192.168.4.29:8096")
CACHE = os.environ.get("RG_EMBED_CACHE", "/data/emb_cache.db")
SERVICES_ENV = os.environ.get("MCP_SERVICES_ENV", "/config/services.env")
KINDS = {"function", "struct", "class", "union", "enum"}
MAX_LINES = 60       # a long function is judged by its head (signature, comments, first steps)
MAX_CHARS = 4000     # ~1,000 tokens: one chunk fits the embedding server's batch
BATCH = 16
QUERY = ("Instruct: Given a question about a C++ game's source code, retrieve the function or type that answers it\n"
         "Query: ")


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


def _embed(texts: list[str]) -> np.ndarray:
    req = urllib.request.Request(f"{URL}/v1/embeddings", json.dumps({"input": texts}).encode(),
                                 {"Content-Type": "application/json", "Authorization": f"Bearer {_key()}"})
    try:
        with urllib.request.urlopen(req, timeout=120) as r:
            data = json.load(r)["data"]
    except Exception as e:
        raise EmbedError(f"embedding server ({URL}): {e}")
    v = np.array([d["embedding"] for d in sorted(data, key=lambda d: d["index"])], dtype=np.float32)
    return v / np.maximum(np.linalg.norm(v, axis=1, keepdims=True), 1e-9)


def _chunks(branch: str) -> list[tuple[str, str]]:
    """[(line shown in results, text embedded)] for the branch's functions and types."""
    root = os.path.join(CODE_ROOT, branch)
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
    return out


def build(branch: str, log=print) -> int:
    """Embed the branch's chunks when its commit moved; returns how many chunks were embedded (0: up to date)."""
    meta = json.load(open(os.path.join(CODE_ROOT, f"{branch}.meta.json")))
    jp = os.path.join(CODE_ROOT, f"{branch}.emb.json")
    try:
        if json.load(open(jp)).get("sha") == meta["sha"]:
            return 0
    except (OSError, ValueError):
        pass
    t0 = time.time()
    chunks = _chunks(branch)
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
    tmp = os.path.join(CODE_ROOT, f".{branch}.emb.tmp.npy")
    np.save(tmp, mat)
    os.replace(tmp, os.path.join(CODE_ROOT, f"{branch}.emb.npy"))
    with open(jp + ".tmp", "w") as f:
        json.dump({"sha": meta["sha"], "indexed": time.strftime("%Y-%m-%d %H:%M UTC", time.gmtime()),
                   "heads": [h for h, _ in chunks]}, f)
    os.replace(jp + ".tmp", jp)
    log(f"embed {branch} -> {meta['sha'][:8]}: {len(chunks)} chunks, {len(todo)} embedded, {time.time() - t0:.0f}s")
    return len(todo)


_IDX = {}


def _index(branch: str):
    jp, npp = os.path.join(CODE_ROOT, f"{branch}.emb.json"), os.path.join(CODE_ROOT, f"{branch}.emb.npy")
    try:
        mt = os.path.getmtime(jp)
    except OSError:
        raise EmbedError(f"no semantic index for {branch} yet (rgindex builds it after each new commit)")
    hit = _IDX.get(branch)
    if hit and hit[0] == mt:
        return hit[1], hit[2]
    meta = json.load(open(jp))
    mat = np.load(npp).astype(np.float32)
    _IDX[branch] = (mt, meta, mat)
    return meta, mat


def code_search(query: str, branch: str = "staging", k: int = 10, path_glob: str = "") -> dict:
    meta, mat = _index(branch)
    q = _embed([QUERY + query])[0]
    scores = mat @ q
    order = np.argsort(-scores)
    heads, out = meta["heads"], []
    for i in order:
        h = heads[i]
        if path_glob and not fnmatch.fnmatch(h.split(":", 1)[0], path_glob):
            continue
        out.append(f"{h[:200]}  ({scores[i]:.2f})")
        if len(out) >= k:
            break
    return {"branch": branch, "sha": meta["sha"][:8], "indexed": meta["indexed"], "matches": out}
