"""MCP: the local model's API key (LOCAL_LLM_KEY in services.env, re-read per call) on local_summarize's requests."""
import sys
p = sys.argv[1]; s = open(p).read()
old = '''    async with httpx.AsyncClient(timeout=timeout) as cl:
        r = await cl.post(f"{LOCAL_LLM}/v1/chat/completions", json=body)'''
if "LOCAL_LLM_KEY" in s:
    print("already patched"); sys.exit(0)
assert s.count(old) == 1
s = s.replace(old, '''    headers = {"Authorization": f"Bearer {svc('LOCAL_LLM_KEY') or 'x'}"}  # llama.cpp's --api-key-file (#2213)
    async with httpx.AsyncClient(timeout=timeout) as cl:
        r = await cl.post(f"{LOCAL_LLM}/v1/chat/completions", json=body, headers=headers)''', 1)
open(p, "w").write(s); print("patched")
