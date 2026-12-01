"""code_worker planner (#2928): attach the declarations a request names, then let the served model split it into chunks."""

import json, re, sys, urllib.request, urllib.error

STOP = {"The", "This", "A", "An", "It", "Do", "Don", "Not", "If", "When", "Add", "Change", "New", "Keep", "Use", "Make", "Return", "Returns", "True", "False", "None", "TODO", "PR", "OK"}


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
