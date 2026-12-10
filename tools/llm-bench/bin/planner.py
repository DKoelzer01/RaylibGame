"""code_worker planner (#2928): attach the declarations a request names, then let the served model split it into chunks."""

import json, re, sys, urllib.request, urllib.error, os

STOP = {"The", "This", "A", "An", "It", "Do", "Don", "Not", "If", "When", "Add", "Change", "New", "Keep", "Use", "Make", "Return", "Returns", "True", "False", "None", "TODO", "PR", "OK"}

PLAN_PROMPT = """You split one code change request for the RaylibGame repository (C++17, raylib) into small implementation chunks.
Each chunk goes to a junior engineer who sees only that chunk's text and the files it may edit.
Reply with JSON only, no other text:
{"split": false} when the request is already small: one function or one test, at most 2 files, under 1800 characters.
Otherwise {"split": true, "chunks": [{"name": "short-kebab-name", "files": ["path"], "spec": "..."}]} with 2 to 8 chunks, in the order they must be done.
Rules for every chunk:
- One function, one struct with its parser, one data change, or one test. At most 2 files, only files from the request's file list.
- Its spec stands alone: copy every name, signature, struct field, value and declaration it uses from the request exactly. Never invent a name the request does not give.
- Say where the code goes (which function, or after which existing function) and what not to touch.
- A chunk may rely on what earlier chunks add: name those functions and signatures in its spec.
- The last chunk makes the request's test pass; earlier chunks only have to compile.
- Keep each spec under 1500 characters. Do not write the implementation beyond the signatures and values the request gives."""


def build_only_test(files, test_cmd):
    """Return '$TESTS --gtest_filter=-*' if "$TESTS" in test_cmd or any file starts with "tests/" or ends with "_tests.cpp"; else 'test -x "$GAME"'."""
    if "$TESTS" in test_cmd:
        return "$TESTS --gtest_filter=-*"
    for f in files:
        if f.startswith("tests/") or f.endswith("_tests.cpp"):
            return "$TESTS --gtest_filter=-*"
    return "test -x \"$GAME\""


def parse_plan(text, files, test_cmd):
    """Parse the model's reply -> list of chunk dicts {"name", "files", "spec", "test_cmd"}; returns None when there is no usable split."""
    # take the JSON object: the text between the first "{" and the last "}" (None if none)
    start = text.find("{")
    if start == -1:
        return None
    end = text.rfind("}")
    if end == -1:
        return None
    if end <= start:
        return None
    obj_str = text[start:end+1]
    try:
        obj = json.loads(obj_str)
    except ValueError:
        return None
    # if `obj.get("split")` is not True, or `obj.get("chunks")` is not a list of 2 to 5 items: return None
    if obj.get("split") is not True:
        return None
    chunks = obj.get("chunks")
    if not isinstance(chunks, list) or len(chunks) < 2 or len(chunks) > 8:
        return None
    result = []
    for i, c in enumerate(chunks):
        name = re.sub(r"[^a-z0-9-]", "-", str(c.get("name", "")).lower())[:40] or f"part-{i+1}"
        cf = [f for f in c.get("files", []) if f in files]
        spec = str(c.get("spec", "")).strip()
        if not cf or len(cf) > 2 or len(spec) < 40 or len(spec) > 2000:
            return None
        # test_cmd of the last chunk = test_cmd; every earlier chunk's = build_only_test(cf, test_cmd)
        if i == len(chunks) - 1:
            test_cmd_val = test_cmd
        else:
            test_cmd_val = build_only_test(cf, test_cmd)
        result.append({"name": name, "files": cf, "spec": spec, "test_cmd": test_cmd_val})
    return result


def chat(api, key, messages):
    """POST json to f"{api}/chat/completions" with headers Content-Type application/json and Authorization: Bearer {key}, urllib.request.urlopen timeout 600; return j["choices"][0]["message"].get("content") or ""."""
    payload = json.dumps({"model": "planner", "messages": messages, "temperature": 0.2, "max_tokens": 6144}).encode()
    req = urllib.request.Request(f"{api}/chat/completions", data=payload, headers={"Content-Type": "application/json", "Authorization": f"Bearer {key}"})
    resp = urllib.request.urlopen(req, timeout=600)
    j = json.loads(resp.read())
    return j["choices"][0]["message"].get("content") or ""


def plan_request(spec, files, test_cmd, lookup, chat_fn):
    """Split the request into chunks using the chat function."""
    spec2 = attach_decls(spec, lookup)
    messages = [{"role": "system", "content": PLAN_PROMPT}, {"role": "user", "content": f"Request:\n{spec2}\n\nFiles: {', '.join(files)}\nThe request's test: {test_cmd}"}]
    chunks = parse_plan(chat_fn(messages), files, test_cmd)
    if chunks is None:
        return {"split": False, "spec": spec2}
    for chunk in chunks:
        chunk["spec"] = attach_decls(chunk["spec"], lookup)
    return {"split": True, "spec": spec2, "chunks": chunks}


def extract_idents(spec, cap=12):
    """Extract identifiers a spec names, in first-seen order, no repeats, at most cap."""
    result = []
    seen = set()
    for match in re.finditer(r"\b([A-Za-z_]\w*(?:::[A-Za-z_]\w*)+|[A-Z][A-Za-z0-9]*[a-z][A-Za-z0-9]*[A-Z]\w*|[A-Za-z_]\w*(?=\())", spec):
        ident = match.group(1)
        if ident in seen:
            continue
        if ident in STOP:
            continue
        if len(ident) < 3:
            continue
        seen.add(ident)
        result.append(ident)
        if len(result) >= cap:
            break
    return result


def attach_decls(spec, lookup, cap_chars=1500):
    """Attach declarations for identifiers found in spec."""
    idents = extract_idents(spec)
    collected = []
    joined = ""
    for ident in idents:
        d = lookup(ident)
        if not d:
            continue
        d = d.strip()
        if d.strip() in spec:
            continue
        line = f"// {ident}\n{d}"
        test_joined = joined + "\n" + line
        if len(test_joined) > cap_chars:
            break
        collected.append(line)
        joined = test_joined
    if not collected:
        return spec
    return spec + "\n\nDeclarations from the base (exact, do not guess others):\n```\n" + joined + "\n```"


def main(argv):
    """Run the planner on a job.json file."""
    with open(argv[1]) as f: job = json.load(f)
    ctags_folder = argv[2]
    os.environ["RG_CODE_ROOT"] = ctags_folder
    sys.path.insert(0, os.environ.get("RGLIB_DIR", "/rg"))
    import rglib
    def lookup(s):
        rows = rglib.code_find(s, "job", "", 3).get("matches") or []
        return "\n".join(rows[:3]) or None
    if len(argv) > 3 and argv[3] == "--no-split":
        result = {"split": False, "spec": attach_decls(job["spec"], lookup)}
    else:
        result = plan_request(job["spec"], job["files"], job["test_cmd"], lookup, lambda m: chat(os.environ.get("API", "http://localhost:8095/v1"), os.environ.get("LLM_API_KEY", "x"), m))
    print(json.dumps(result, indent=1))


if __name__ == "__main__":
    main(sys.argv)
